"""Short, replicated 1ROB Plain MD checks. Never infer convergence from startup."""

from __future__ import annotations

import argparse
import csv
import math
import random
import time
from pathlib import Path

import gemmi
import numpy as np
from caddforge.core import JobStatus
from caddforge.core.filesystem import atomic_write_json, file_sha256
from case_1rob import checked_inputs, source_options

from cadd_structure.preparation.config import ValidateConfig
from cadd_structure.preparation.model import Model
from cadd_structure.preparation.operations import ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import Output


def _workflow(worker, config, directory):
    output = Output(directory)
    worker(config).execute(config, output)
    return output.paths


def _image(delta, lengths):
    return delta - lengths * np.rint(delta / lengths)


def _distances(xyz, box, ref, ca, ligand, waters, site):
    # The fixture uses cubic TIP3P boxes and an isotropic barostat.
    lengths = np.diag(box)
    if not np.allclose(box, np.diag(lengths), atol=1e-5) or np.min(lengths) <= 0:
        raise ValueError("Expected positive orthorhombic box vectors")
    moving = ref + _image(xyz[: len(ref)] - ref, lengths)
    fit = gemmi.superpose_positions(
        [gemmi.Position(*v) for v in ref[ca]], [gemmi.Position(*v) for v in moving[ca]]
    ).transform
    matrix = np.asarray(fit.mat.tolist())
    translation = np.asarray(fit.vec.tolist())
    delta = moving @ matrix.T + translation - ref

    def rmsd(ids):
        return float(np.sqrt(np.mean(np.sum(delta[ids] ** 2, axis=1))))

    target = (ref[site] - translation) @ matrix
    nearest = np.linalg.norm(_image(xyz[waters] - target, lengths), axis=1)
    original = float(np.linalg.norm(_image(xyz[site] - target, lengths)))
    return {
        "ca_rmsd_angstrom": rmsd(ca),
        "ligand_heavy_rmsd_angstrom": rmsd(ligand),
        "original_water_distance_angstrom": original,
        "nearest_water_distance_angstrom": float(nearest.min()),
        "nearest_water_oxygen_index": int(waters[nearest.argmin()]),
    }


def _read_thermodynamics(path):
    with path.open() as handle:
        rows = csv.DictReader(handle)
        return [
            {
                "step": int(row['#"Step"']),
                "time_ps": float(row["Time (ps)"]),
                "potential_kj_per_mol": float(row["Potential Energy (kJ/mole)"]),
                "temperature_kelvin": float(row["Temperature (K)"]),
                "density_g_ml": float(row["Density (g/mL)"]),
                "volume_nm3": float(row["Box Volume (nm^3)"]),
            }
            for row in rows
        ]


def _partner_distances(xyz, box, original, nearest, partners):
    """Rows track a specific oxygen and the closest oxygen to the fitted site."""
    delta = xyz[[original, nearest], None, :] - xyz[partners]
    return np.linalg.norm(_image(delta, np.diag(box)), axis=-1)


def _contact_summary(partners, limits, samples):
    """Count each residue at most once per frame, even for bidentate contacts."""
    distances = np.asarray(samples)
    low, high = limits
    if (
        not partners
        or not samples
        or distances.shape != (len(samples), 2, len(partners))
        or not np.isfinite(distances).all()
        or not 0 < low < high
    ):
        raise ValueError("Invalid polar contact samples or bounds")
    hits = (distances >= low) & (distances <= high)
    residues = sorted({p["residue"] for p in partners})
    result = {
        "frames": len(samples),
        "inclusive_range_angstrom": limits,
        "scope": "Minimum-image distances to original protein polar partners. No hydrogen-bond assignment.",
    }
    for i, key in enumerate(("original_oxygen", "nearest_oxygen")):
        result[key] = {
            "atoms": [
                {
                    **p,
                    "frames_in_range": int(hits[:, i, j].sum()),
                    "median_angstrom": float(np.median(distances[:, i, j])),
                }
                for j, p in enumerate(partners)
            ],
            "residue_frames_in_range": {
                uid: int(hits[:, i, [p["residue"] == uid for p in partners]].any(axis=1).sum())
                for uid in residues
            },
        }
    return result


def measure(derivative, paths, destination, steps, *, include_contacts=False):
    from mdtraj.formats import XTCTrajectoryFile
    from openmm import app, unit

    verified = _workflow(
        ValidateWorkflow,
        ValidateConfig(
            bundle=derivative["prepared_package"],
            simulation_topology_path=paths["topology"],
            solvated_structure_path=paths["prepared_structure"],
        ),
        destination,
    )
    trace = read_json(verified["validation_report"])["solvation"]
    sites = trace["atom_indices"]
    system = read_json(paths["topology"])
    model = Model.model_validate(read_json(derivative["model"]))
    ref = np.array(app.PDBFile(str(derivative["complex"])).positions.value_in_unit(unit.angstrom))
    ca = [sites[r.by_name["CA"].uid] for r in model.residues if r.kind == "protein"]
    ligand = [sites[a.uid] for a in model.by_id["A:126"].sites if not a.hydrogen]
    waters = np.array(
        [
            row["index"]
            for row in system["atoms"]
            if row["residue_name"] == "HOH" and row["element"] == "O"
        ]
    )
    remote = trace["retained_waters"]["A:130"]["oxygen_index"]
    if include_contacts:
        water = read_json(derivative["water_annotations"])
        site = water["waters"]["A:130"]
        residues, atoms = model.by_id, model.atoms
        partners = [
            {
                "residue": row["residue"],
                "component": residues[row["residue"]].name,
                "atom_id": row["atom"],
                "name": atoms[row["atom"]].name,
                "system_index": sites[row["atom"]],
                "reference_angstrom": row["distance_angstrom"],
            }
            for row in site["contacts"]
            if row["kind"] == "polar_candidate" and residues[row["residue"]].kind == "protein"
        ]
        partner_indices = [p["system_index"] for p in partners]
        if sites[site["oxygen_id"]] != remote or len(set(partner_indices)) != len(partners):
            raise ValueError("Water or polar contact indices differ from prepared inventory")
        samples = []
    if (
        len(trace["retained_waters"]) != 101
        or len(ca) != 124
        or len(ref) != 2194
        or len(waters) != 101 + trace["added_solvent"]["HOH"]
    ):
        raise ValueError("Unexpected simulation inventory")
    frames = _read_thermodynamics(paths["state_data"])
    if [row["step"] for row in frames] != list(range(50, steps + 1, 50)):
        raise ValueError("Incomplete or repeated thermodynamic records")
    count = 0
    with XTCTrajectoryFile(str(paths["trajectory"])) as stream:
        while True:
            xyz, times, indices, boxes = stream.read(n_frames=4)
            if not len(xyz):
                break
            if (
                xyz.shape[1] != trace["system_sites"]
                or not np.isfinite(xyz).all()
                or not np.isfinite(boxes).all()
            ):
                raise ValueError("Invalid coordinates or periodic box in XTC")
            for pos, t, k, box in zip(xyz, times, indices, boxes, strict=True):
                if count >= len(frames):
                    raise ValueError("Additional XTC frames")
                row = frames[count]
                if (
                    int(k) != row["step"]
                    or not math.isclose(row["time_ps"], float(t), abs_tol=1e-5, rel_tol=1e-6)
                    or not math.isclose(row["volume_nm3"], float(np.linalg.det(box)), rel_tol=1e-5)
                ):
                    raise ValueError("State records and XTC frames disagree")
                coords = pos.astype(float) * 10
                vectors = box.astype(float) * 10
                row.update(
                    _distances(
                        coords,
                        vectors,
                        ref,
                        ca,
                        ligand,
                        waters,
                        remote,
                    )
                )
                if not all(math.isfinite(v) for v in row.values()):
                    raise ValueError("Nonfinite trajectory measurement")
                if include_contacts:
                    samples.append(
                        _partner_distances(
                            coords,
                            vectors,
                            remote,
                            row["nearest_water_oxygen_index"],
                            partner_indices,
                        )
                    )
                count += 1
    if count != len(frames):
        raise ValueError("Missing XTC frames")
    result = {
        "solvation": {
            k: trace[k]
            for k in (
                "system_sites",
                "reviewed_sites",
                "added_solvent",
                "maximum_displacement_angstrom",
                "topology_identity",
            )
        },
        "retained_waters": len(trace["retained_waters"]),
        "remote_site": "A:130",
        "oxygen_index": remote,
        "frames": frames,
        "sha256": {
            k: file_sha256(paths[k])
            for k in (
                "simulation_manifest",
                "trajectory",
                "topology",
                "state_data",
                "prepared_structure",
                "minimized_structure",
            )
        },
    }
    if include_contacts:
        result["polar_contacts"] = _contact_summary(
            partners, water["rules"]["polar_contact_angstrom"], samples
        )
    return result


def replica_directory(work, seed, attempt=1):
    if type(seed) is not int or type(attempt) is not int or not 0 < seed < 2**31 or attempt <= 0:
        raise ValueError("Invalid seed or attempt index")
    suffix = "" if attempt == 1 else f"-attempt-{attempt}"
    return work / f"seed-{seed}{suffix}"


def run(root, work, seeds, steps, *, canonical=None):
    work.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    derivative, checked = checked_inputs(root, work, "md/plain-md", canonical=canonical)
    handoff = read_json(checked["handoff_report"])
    report = {
        "schema_version": 1,
        "scope": "Startup only. Short NPT simulations cannot establish equilibrium, hydration thermodynamics or physiological state populations.",
        "fit": "Each frame uses nearest periodic images relative to the start and one unweighted C-alpha fit. No ligand fit. Water distances use the inverse-transformed original site and minimum images.",
        "software": handoff["software"],
        "package_sha256": handoff["source_package_sha256"],
        "canonical_sha256": read_json(derivative["prepared_manifest"])["parent_sha256"],
        "input_seconds": time.monotonic() - started,
        "replicas": [],
    }
    atomic_write_json(work / "report.json", report)
    return simulate(work, derivative, checked, report, seeds, steps)


def simulate(work, derivative, checked, report, seeds, steps):
    from cadd_md.plain_md.workflow import PlainMDConfig, PlainMDWorkflow

    for seed in seeds:
        start = time.monotonic()
        attempt = 1
        directory = replica_directory(work, seed)
        while directory.exists():
            attempt += 1
            directory = replica_directory(work, seed, attempt)
        directory.mkdir()
        print(f"Starting seed {seed}, attempt {attempt}", flush=True)
        config = PlainMDConfig(
            system_pdb_path=checked["complex"],
            protein_states_path=checked["protein_states"],
            protein_links_path=checked["protein_links"],
            molecule_sdf_paths=[checked["reference_ligand"]],
            system_preparation_mode="solvate",
            step_size_fs=2,
            simulation_time_ns=steps * 2 / 1e6,
            report_interval=50,
            checkpoint_interval=250,
            max_restarts=0,
            seed=seed,
            run_directory=directory / "md",
            registry_path=work / "registry.db",
        )
        worker = PlainMDWorkflow(config)
        result_row = {
            "seed": seed,
            "attempt": attempt,
            "steps": steps,
            "step_fs": config.step_size_fs,
        }
        report["replicas"].append(result_row)
        state = random.getstate()
        try:
            # Also seed Python-side solvent ion replacement independently per replica.
            random.seed(seed)
            result = worker.run(worker.prepare_job())
            result_row.update(job_id=result.job_id, md_status=result.status.value)
            if result.status != JobStatus.COMPLETED:
                raise ValueError(result.metrics.get("error", "MD failed"))
            result_row.update(measure(derivative, result.paths, directory / "traced", steps))
        except (OSError, RuntimeError, ValueError) as exc:
            result_row["error"] = str(exc)
        finally:
            random.setstate(state)
            result_row["elapsed_seconds"] = time.monotonic() - start
            atomic_write_json(work / "report.json", report)
            if "frames" in result_row:
                print(seed, result_row["frames"][-1], flush=True)
            elif "error" in result_row:
                print(seed, result_row["error"], flush=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_options(parser)
    parser.add_argument(
        "--work",
        type=Path,
        required=True,
        help="New directory for inputs, trajectories and measurements",
    )
    parser.add_argument("--steps", type=int, default=500)
    parser.add_argument("--seeds", type=int, nargs="+", default=[41, 83, 127])
    args = parser.parse_args()
    if (
        args.steps < 50
        or args.steps % 50
        or len(set(args.seeds)) != len(args.seeds)
        or any(not 0 < s < 2**31 for s in args.seeds)
    ):
        parser.error("Use a positive multiple of 50 steps and distinct positive 32-bit seeds")
    report = run(args.root, args.work.resolve(), args.seeds, args.steps, canonical=args.canonical)
    if any("error" in entry for entry in report["replicas"]):
        raise SystemExit(1)
