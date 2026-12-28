"""Audit the synthetic GaMD control. Only reopen your own trusted checkpoints."""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import time
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from gamd_control import AMBER_FILES, protocol, reviewed_source

from cadd_structure.preparation.gamd import verify_preparation_files
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import digest


def local(directory, name):
    if not name or Path(name).name != name or name in {".", ".."} or "\\" in name:
        raise ValueError("Expected a local GaMD file name")
    path = directory / name
    if (
        path.resolve(strict=True).parent != directory.resolve()
        or not path.is_file()
        or path.is_symlink()
    ):
        raise ValueError("Expected a local GaMD file")
    return path


def _verify_digest(directory, name, sha):
    path = local(directory, name)
    if file_sha256(path) != sha:
        raise ValueError(f"GaMD file changed at {name}")
    return path


def _stage(root, cfg, inventory, name):
    from cadd_md.trajectory_metadata import topology_record
    from openmm import app

    stage = root / "simulation" / name
    meta = read_json(stage / "metadata.json")["metadata"]
    directory = stage / "results" / "gamd" / "preparation"
    summary = read_json(directory / "preparation_summary.json")
    paths = {
        str(path): file_sha256(path)
        for key, path in cfg.model_dump().items()
        if key.endswith("_path") and key != "registry_path" and isinstance(path, Path)
    }
    if (
        meta["role"] != name.split("_")[0]
        or meta["master_seed"] != cfg.seed
        or meta["input_sha256"] != paths
        or summary["commands"]
        or summary["status"] != "completed"
        or any(summary[k] != inventory[k] for k in ("model", "model_hash", "validation"))
    ):
        raise ValueError(f"{name} did not reuse the original physical system and inputs")
    created = verify_preparation_files(directory, summary, inventory)
    topology = app.AmberPrmtopFile(str(directory / AMBER_FILES["amber_topology"])).topology
    if read_json(directory / "topology.json") != topology_record(topology):
        raise ValueError(f"{name} ordered topology differs from the prepared Amber system")
    return topology, created


def _water_reference(root, topology, inventory):
    """Obtain all four particle indices independently from the frozen input files."""
    from cadd_md.structure_contract import read_pdb

    folder = root / "handoff"
    mapping = read_json(folder / "atom_mapping.json")
    source = read_pdb(folder / "complex.pdb")
    model, serials = reviewed_source(root)
    by_index = {k: i for i, k in enumerate(mapping["input_atom_indices"]) if k is not None}
    by_serial = {a.serial: by_index[a.identity.index] for a in source.atoms}
    indices = {uid: by_serial[serial] for uid, serial in serials.items()}
    if len(indices) != 45 or indices != inventory["site_indices"]:
        raise ValueError("Unexpected reviewed atom order")
    water = model.by_id["C:1"]
    o, h1, h2 = (indices[water.by_name[name].uid] for name in ("O", "H1", "H2"))
    extra = inventory["water_indices"]["C:1"]["virtual"]
    particles = list(topology.atoms())
    neighbors = {
        a.index if b.index == o else b.index for a, b in topology.bonds() if o in (a.index, b.index)
    }
    if (
        o != inventory["water_indices"]["C:1"]["oxygen"]
        or neighbors != {h1, h2, extra}
        or extra in indices.values()
        or {a.index for a in particles[o].residue.atoms()} != {o, h1, h2, extra}
        or particles[extra].element is not None
        or [particles[i].element.symbol for i in (o, h1, h2)] != ["O", "H", "H"]
    ):
        raise ValueError("Reviewed water or OPC virtual site changed")
    return [o, h1, h2, extra]


def _volume(journal):
    means = []
    for block in journal["blocks"]:
        values = block["volumes_nm3"]
        if (
            len(values) != 50
            or not all(v > 0 and math.isfinite(v) for v in values)
            or not math.isfinite(block["energy_kj_mol"])
            or not math.isclose(fmean(values), block["volume_nm3"], rel_tol=1e-12)
        ):
            raise ValueError("Invalid pilot volume observations")
        means.append(block["volume_nm3"])
    if len(means) not in {3, 4} or journal["elapsed_ns"] != len(means) / 2:
        raise ValueError("Incomplete NPT volume pilot")
    relative = (max(means[-3:]) - min(means[-3:])) / fmean(means[-3:])
    if relative > 0.01:
        raise ValueError("Pilot volume screen failed")
    return means, relative


def _cpu_threads(record):
    """Read the OpenMM setting that the native worker actually used for this stage."""
    props = record.get("platform_properties")
    value = props.get("Threads") if isinstance(props, dict) else None
    if (
        record.get("platform") != "CPU"
        or not isinstance(value, str)
        or not re.fullmatch(r"[1-9][0-9]*", value)
    ):
        raise ValueError("Expected a recorded OpenMM CPU thread count")
    return int(value)


def _calibration(pilot, cfg, inventory):
    import numpy as np

    journal = read_json(pilot / "pilot_progress.json")
    calibration = read_json(pilot / "calibration.json")
    means, relative = _volume(journal)
    _verify_digest(pilot, journal["checkpoint"], journal["checkpoint_sha256"])
    box = np.asarray(calibration["box_nm"])
    if (
        not calibration["volume_screening_passed"]
        or calibration["pilot_ns"] != journal["elapsed_ns"]
        or calibration["model_hash"] != inventory["model_hash"]
        or calibration["particle_count"] != inventory["validation"]["particle_count"]
        or calibration["temperature_kelvin"] != cfg.temperature_kelvin
        or box.shape != (3, 3)
        or not np.array_equal(box, np.diag(np.diag(box)))
        or not (np.diag(box) > 2 * cfg.cutoff_nm).all()
        or not math.isclose(np.linalg.det(box), fmean(means[-2:]), rel_tol=1e-12)
        or not math.isclose(calibration["volume_nm3"], fmean(means[-2:]), rel_tol=1e-12)
    ):
        raise ValueError("GaMD did not use the calibrated pilot volume")
    return calibration, {
        "cpu_threads": _cpu_threads(calibration),
        "blocks_nm3": means,
        "last_three_relative_range": relative,
    }


def _production_steps(cfg):
    phases = cfg.phases
    start = sum(
        cfg.steps(length * 1000)
        for length in (
            phases.conventional_prep_ns,
            phases.conventional_statistics_ns,
            phases.boost_prep_ns,
            phases.adaptive_ns,
            phases.fixed_bias_relaxation_ns,
        )
    )
    return start, start + cfg.steps(cfg.production_ns * 1000)


def _check_chunks(manifest, cfg, *, complete):
    start, stop = _production_steps(cfg)
    step = 0
    for chunk in manifest["chunks"]:
        if (
            chunk["start"] != step
            or chunk["end"] != step + cfg.steps(cfg.checkpoint_interval_ps)
            or chunk.get("frames", 0)
            != (
                cfg.steps(cfg.checkpoint_interval_ps) // cfg.steps(cfg.report_interval_ps)
                if step >= start
                else 0
            )
        ):
            raise ValueError("Gap or invalid sampling in the GaMD checkpoint journal")
        if step >= start:
            roles = ("bias",) if complete else ("positions", "bias")
            files = {chunk.get(key) for key in roles}
            if len(files) != len(roles) or not files <= chunk["sha256"].keys():
                raise ValueError("Unbound production chunk")
        step = chunk["end"]
    if (
        manifest["step"] != step
        or (step != stop if complete else not start < step < stop)
        or manifest["checkpoint"] != manifest["chunks"][-1]["checkpoint"]
        or manifest["checkpoint"] not in manifest["chunks"][-1]["sha256"]
        or manifest["parameter_id"]
        != digest(json.dumps(manifest["parameters"], sort_keys=True).encode())
    ):
        raise ValueError("Expected a committed checkpoint during or at the end of production")
    return (step - start) // cfg.steps(cfg.report_interval_ps)


def _verified_copy(source, destination, name, sha):
    path = _verify_digest(source, name, sha)
    copy_verified(path, destination / name)
    _verify_digest(destination, name, sha)


def _live_prefix(root, directory, cfg, wait_seconds):
    """Wait only for a production journal. Never read an in-progress chunk."""
    start, stop = _production_steps(cfg)
    deadline = time.monotonic() + wait_seconds
    path = directory / "committed.json"
    metadata = root / "simulation" / "metadata.json"
    while True:
        if path.is_file():
            manifest = read_json(local(directory, path.name))
            if manifest["schema_version"] != 1 or manifest["step"] >= stop:
                raise ValueError("Capture during production, before archive compaction")
            if manifest["step"] > start:
                return manifest
        if not wait_seconds:
            raise ValueError("No committed production prefix yet")
        if metadata.is_file() and read_json(metadata)["status"] in {
            "FAILED",
            "CANCELLED",
            "COMPLETED",
        }:
            raise ValueError("GaMD job ended before a production prefix could be captured")
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError("Timed out waiting for a committed production prefix")
        time.sleep(min(remaining, 5))


def capture(root, *, wait_seconds=0):
    """Snapshot a live, committed production prefix without writing into the original job."""
    destination = root / "restart-input"
    if destination.exists():
        raise FileExistsError(destination)
    cfg = protocol(root)
    directory = root / "simulation" / "replica_0" / "results" / "gamd" / "simulation"
    manifest = _live_prefix(root, directory, cfg, wait_seconds)
    frames = _check_chunks(manifest, cfg, complete=False)
    with TemporaryDirectory(dir=root) as tmp:
        work = Path(tmp) / "snapshot"
        work.mkdir()
        for chunk in manifest["chunks"]:
            for name, sha in chunk["sha256"].items():
                _verified_copy(directory, work, name, sha)
        if read_json(directory / "boost_parameters.json") != manifest["parameters"]:
            raise ValueError("GaMD boost parameters changed at capture")
        atomic_write_json(work / "boost_parameters.json", manifest["parameters"])
        atomic_write_json(work / "committed.json", manifest)
        work.rename(destination)
    return {"captured_frames": frames, "checkpoint": manifest["checkpoint"]}


def _water_geometry(xyz, water, box):
    """Bound XTC rounding error independently of molecular image translations."""
    import numpy as np

    lengths = np.diag(box)
    delta = xyz[:, water[1:]] - xyz[:, water[0], None, :]
    delta -= lengths * np.rint(delta / lengths)
    h1, h2, virtual = delta.transpose(1, 0, 2)
    # MD's OPC geometry and weights, verified in the native parameter reader.
    errors = [abs(np.linalg.norm(h, axis=-1) - 0.087243313) for h in (h1, h2)] + [
        abs(np.linalg.norm(h1 - h2, axis=-1) - 0.137120510),
        np.linalg.norm(virtual - (h1 + h2) * 0.1477206095, axis=-1),
    ]
    maximum = float(np.max(errors))
    # Two 0.001 nm bins per difference, with half-bin rounding per component.
    if not math.isfinite(maximum) or maximum > math.sqrt(3) * 0.001 + 1e-5:
        raise ValueError("Reviewed water geometry or OPC mapping changed in the trajectory")
    return maximum


def _bias(rows, params):
    from cadd_md.gamd.science import Boost, dual_bias

    total, dihedral = (Boost(**params[k]) for k in ("total", "dihedral"))
    for row in rows:
        values = dual_bias(
            float(row["physical_energy_kj_mol"]),
            float(row["dihedral_energy_kj_mol"]),
            total,
            dihedral,
        )
        if not all(
            math.isclose(v, float(row[k]), abs_tol=1e-10, rel_tol=1e-11) for k, v in values.items()
        ):
            raise ValueError("Stored bias differs from the frozen boost parameters")


def _trajectory(directory, cfg, calibration, water):
    """Audit the complete native archive, the reporting clock and every reviewed water frame."""
    import numpy as np
    from cadd_md.gamd.archive import archive_chunks

    record = read_json(directory / "simulation.json")
    if (
        record != read_json(directory / "committed.json")
        or record["schema_version"] != 2
        or not record["production_complete"]
        or record["replica_index"] != 0
        or record["model_hash"] != calibration["model_hash"]
        or record["box_nm"] != calibration["box_nm"]
        or record["production_start_step"] != _production_steps(cfg)[0]
        or record["timestep_fs"] != cfg.timestep_fs
        or record["report_interval_ps"] != cfg.report_interval_ps
        or record["trajectory_format"] != "xtc"
        or record["parameters"] != read_json(directory / "boost_parameters.json")
    ):
        raise ValueError("Replica identity, time or fixed-bias model changed")
    count = _check_chunks(record, cfg, complete=True)
    for chunk in record["chunks"]:
        for name, sha in chunk["sha256"].items():
            _verify_digest(directory, name, sha)
    for key in ("trajectory", "bias", "topology"):
        local(directory, record[key])
    for name in record["coordinate_archive"]["sha256"]:
        local(directory, name)
    chunks, rows = [], []
    for _, xyz, observations in archive_chunks(directory, record, calibration["particle_count"]):
        chunks.append(xyz)
        rows.extend(observations)
    if len(rows) != count:
        raise ValueError("Unexpected number of GaMD production frames")
    _bias(rows, record["parameters"])
    xyz = np.concatenate(chunks)
    error = _water_geometry(xyz, water, record["box_nm"])
    return (
        {
            "frames": count,
            "cpu_threads": _cpu_threads(record),
            "parameter_id": record["parameter_id"],
            "trajectory_sha256": file_sha256(directory / record["trajectory"]),
            "bias_sha256": file_sha256(directory / record["bias"]),
            "max_water_geometry_error_nm": error,
            "quality_flags": record["quality_flags"],
        },
        xyz,
        rows,
    )


def _restart(root, cfg, pilot, calibration, inventory, water, original):
    """Exercise the real checkpoint reader, in a new tree with no producer XML imported."""
    import numpy as np
    from cadd_md.gamd.engine import run_pilot, run_replica
    from cadd_md.gamd.preparation import prepare_system

    source = root / "restart-input"
    manifest = read_json(source / "committed.json")
    frames = _check_chunks(manifest, cfg, complete=False)
    control, xyz, rows = original
    if manifest["parameter_id"] != control["parameter_id"]:
        raise ValueError("Captured GaMD parameters differ from the completed calculation")
    pilot_threads = _cpu_threads(calibration)
    replica_threads = control["cpu_threads"]
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    if available is not None and max(pilot_threads, replica_threads) > available:
        raise ValueError("Restart requires the original OpenMM CPU thread allocation")
    replay = root / "restart"
    replay.mkdir()
    replica = replay / "replica"
    replica.mkdir()
    for chunk in manifest["chunks"]:
        for name, sha in chunk["sha256"].items():
            _verified_copy(source, replica, name, sha)
    if read_json(source / "boost_parameters.json") != manifest["parameters"]:
        raise ValueError("Changed frozen boost parameters in the captured prefix")
    atomic_write_json(replica / "boost_parameters.json", manifest["parameters"])
    atomic_write_json(replica / "committed.json", manifest)
    journal = read_json(pilot / "pilot_progress.json")
    target = replay / "pilot"
    target.mkdir()
    _verified_copy(pilot, target, journal["checkpoint"], journal["checkpoint_sha256"])
    atomic_write_json(target / "pilot_progress.json", journal)

    prepared = prepare_system(cfg, replay / "preparation", cfg.seed)
    if (
        prepared.summary["commands"]
        or prepared.summary["status"] != "completed"
        or any(prepared.summary[k] != inventory[k] for k in ("model", "model_hash", "validation"))
    ):
        raise ValueError("Restart parameters differ from the original physical system")
    created = verify_preparation_files(replay / "preparation", prepared.summary, inventory)
    resumed = protocol(root, resume=True)
    restored = run_pilot(prepared, resumed, target, cfg.seed, pilot_threads)
    if restored != calibration:
        raise ValueError("The resumed pilot returned a different volume calibration")
    run_replica(prepared, resumed, replica, cfg.seed, 0, restored, replica_threads)
    result, other_xyz, other_rows = _trajectory(replica, cfg, restored, water)
    if (
        result["cpu_threads"] != replica_threads
        or result["parameter_id"] != control["parameter_id"]
        or rows[:frames] != other_rows[:frames]
        or not np.array_equal(xyz[:frames], other_xyz[:frames])
    ):
        raise ValueError("GaMD restart changed the committed production prefix")
    delta = xyz[frames:] - other_xyz[frames:]
    lengths = np.diag(calibration["box_nm"])
    delta -= lengths * np.rint(delta / lengths)
    indices = list(inventory["site_indices"].values())
    distance = np.linalg.norm(delta[:, indices], axis=2)
    return {
        **result,
        "topology_pdb_date": created,
        "recovered_frames": frames,
        "continued_frames": len(rows) - frames,
        "identical_archived_coordinates": np.array_equal(xyz, other_xyz),
        "identical_bias_rows": rows == other_rows,
        "max_continued_site_difference_nm": float(distance.max()),
    }


def audit(root, *, restart=False):
    cfg = protocol(root)
    inventory = read_json(root / "handoff" / "gamd_inventory.json")
    job = root / "simulation"
    parent = read_json(job / "metadata.json")
    summary = read_json(root / "completion.json")
    if (
        summary["status"] != "COMPLETED"
        or summary["job_id"] != parent["job_id"]
        or parent["status"] != "COMPLETED"
    ):
        raise ValueError("Expected one completed GaMD control")
    dates = {}
    for name, field in (("pilot", "pilot_job_id"), ("replica_0", "replica_job_ids")):
        meta = read_json(job / name / "metadata.json")
        expected = parent["metadata"][field]
        if meta["status"] != "COMPLETED" or expected != (
            meta["job_id"] if name == "pilot" else [meta["job_id"]]
        ):
            raise ValueError(f"Missing or changed {name} execution")
        topology, dates[name] = _stage(root, cfg, inventory, name)
        # Older inventories lack the writer date. Only an exact pilot digest can supply it.
        if name == "pilot" and "topology_pdb_date" not in inventory:
            inventory = {**inventory, "topology_pdb_date": dates[name]}
        water = _water_reference(root, topology, inventory)
    pilot = job / "pilot" / "results" / "gamd" / "simulation"
    calibration, volumes = _calibration(pilot, cfg, inventory)
    replica = job / "replica_0" / "results" / "gamd" / "simulation"
    production = _trajectory(replica, cfg, calibration, water)
    report = {
        "scope": "Synthetic transport and restart control only. No equilibrium or binding claim.",
        "model_hash": inventory["model_hash"],
        "topology_pdb_dates": {"handoff": inventory["topology_pdb_date"], **dates},
        "water_particles": water,
        "pilot_ns": calibration["pilot_ns"],
        "pilot": volumes,
        "production": production[0],
        "analysis": summary["metrics"].get("analysis_status"),
    }
    if restart:
        report["restart"] = _restart(root, cfg, pilot, calibration, inventory, water, production)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--capture", action="store_true", help="Copy a committed partial production journal"
    )
    mode.add_argument(
        "--restart",
        action="store_true",
        help="Resume your trusted capture on the original CPU worker",
    )
    parser.add_argument(
        "--wait-seconds",
        type=int,
        help="With --capture, wait up to this many seconds for a committed production prefix",
    )
    args = parser.parse_args()
    if args.wait_seconds is not None and (not args.capture or args.wait_seconds <= 0):
        parser.error("--wait-seconds requires --capture and a positive number of seconds")
    root = args.work.resolve(strict=True)
    report = (
        capture(root, wait_seconds=args.wait_seconds or 0)
        if args.capture
        else audit(root, restart=args.restart)
    )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
