"""Independent, non-mutating hydrogen orientation and Probe2 experiments."""

from __future__ import annotations

import math
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import copy_verified, file_sha256

from . import flip_review, md
from .acquisition import read_bytes
from .config import NetworkConfig
from .coordination import coordination
from .formats import project
from .integrity import verify
from .model import PARENTS, load_model
from .orientations import LIMITS, compare, identify
from .package import parse_json, read_json, unpack
from .runtime import Output, ReviewRequired, StructureWorkflow, canonical_json, digest
from .views import Views

NOTICE = (
    "Independent analysis only. Engine PDBs are untrusted proposals. No edits were applied. "
    "Inter-residue N/O/S geometry candidates do not establish chemical acceptor status or energetics. "
    "The presence of a component in the input does not establish engine support for its chemistry."
)
PROBE_NOTICE = (
    "Native Probe2 directed condensed contacts at positive occupancy, including water pairs. "
    "Phantom hydrogens have no original atom ID. These counts are not a MolProbity clashscore."
)


def _options(engine, control):
    if engine == "pdb2pqr":
        return [
            "--ff=AMBER",
            "--keep-chain",
            "--nodebump",
            *(["--noopt"] if control else []),
            "--pdb-output",
            "output.pdb",
            "input.pdb",
            "output.pqr",
        ]
    if engine == "reduce2":
        return [
            "input.pdb",
            "keep_existing_H=True",
            "n_terminal_charge=first_in_chain",
            "add_flip_movers=True",
            "output.filename=output.pdb",
        ]
    if engine == "probe2":
        return [
            "input.pdb",
            "approach=self",
            "source_selection=occupancy > 0",
            "include_water_water=True",
            "output.filename=contacts.json",
            "output.format=json",
            "output.condensed=True",
            "output.report_vdws=False",
        ]
    raise ValueError("Unknown analysis engine")


def _run(engine, root, data, *, control=False):
    env = "CADD_STRUCTURE_" + ("PDB2PQR" if engine == "pdb2pqr" else "CCTBX") + "_PYTHON"
    python = os.environ.get(env, sys.executable)
    if not Path(python).is_absolute():
        raise ValueError(f"{env} must be an absolute path")
    root.mkdir()
    (root / "input.pdb").write_bytes(data)
    worker = Path(__file__).resolve().with_name("_network_worker.py")
    options = _options(engine, control)
    logfile = root / "console.log"
    start = time.monotonic()
    try:
        with logfile.open("wb") as log:
            proc = subprocess.run(
                [python, "-I", str(worker), engine, *options],
                cwd=root,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=1200,
                check=False,
            )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(
            f"Cannot execute the isolated {engine} worker. Check {env}. {exc}"
        ) from exc
    seconds = round(time.monotonic() - start, 3)
    details = (
        read_bytes(logfile, limit=64 * 1024**2).decode(errors="replace")
        if logfile.stat().st_size
        else ""
    )
    result = root / ("contacts.json" if engine == "probe2" else "output.pdb")
    if (
        proc.returncode != 0
        or not (root / "engine.json").is_file()
        or not result.is_file()
        or result.is_symlink()
    ):
        raise RuntimeError(
            f"{engine} analysis unavailable (exit {proc.returncode}). Check {env} and local data. {details[-700:]}"
        )
    record = read_json(root / "engine.json")
    if record["input_sha256"] != digest(data) or record["engine"] != engine:
        raise ValueError("Analysis engine identified a different input or method")
    body = read_bytes(result)
    warnings = [
        line.strip()
        for line in details.splitlines()
        if any(key in line.lower() for key in ("warning", "error:", "not placed", "not found"))
    ]
    record.update(
        options=options,
        elapsed_seconds=seconds,
        output_sha256=digest(body),
        engine_warnings=list(dict.fromkeys(warnings)),
    )
    return record, body


def _probe(raw, before, keys):
    reverse = {v: k for k, v in keys.items()}
    residues = before.by_id

    def endpoint(value):
        insertion = value["iCode"].strip()
        key = f"{value['chainID'].strip()}:{int(value['resID'])}" + (
            ":" + insertion if insertion else ""
        )
        r = residues.get(reverse.get(key))
        if r is None or r.name != value["resName"].strip() or value["alt"].strip():
            raise ValueError(f"Unmapped Probe2 residue at {key}")
        name = value["atomName"].strip()
        atom = r.by_name.get(name)
        if atom is None and not (r.kind == "water" and name == "H?"):
            raise ValueError(f"Unmapped Probe2 atom at {r.uid} {name}")
        if atom and atom.occupancy == 0:
            raise ValueError("Probe2 included a site outside the selected occupancy range")
        return {
            "site": atom.uid if atom else None,
            "residue": r.uid,
            "name": name,
            "phantom": atom is None,
        }

    rows = []
    for entry in raw["flat_results"]:
        gap = float(entry["gap"])
        if not math.isfinite(gap) or type(entry["dotCount"]) is not int or entry["dotCount"] < 1:
            raise ValueError("Invalid Probe2 contact evidence")
        rows.append(
            {
                "source": endpoint(entry["src"]),
                "target": endpoint(entry["target"]),
                "type": entry["type"],
                "gap_angstrom": gap,
                "dots": entry["dotCount"],
            }
        )
    return {
        "scope": PROBE_NOTICE,
        "status": "evaluated" if rows else "no_observations",
        "excluded_zero_occupancy": sorted(
            uid for uid, a in before.atoms.items() if a.occupancy == 0
        ),
        "directed_counts": dict(Counter(r["type"] for r in rows)),
        "contacts": rows,
    }


def _projection(model, decisions, graph, config, paths):
    role = config.scope
    if not {role, role + "_protein_states", role + "_protein_links"} <= paths.keys():
        raise ReviewRequired(
            "Select a verified hydrogenated MD projection with paired state and link records"
        )
    if role == "receptor" and not graph:
        raise ReviewRequired("Choose the complex for a model without a reference ligand")
    exclude = {graph["residue"]} if role == "receptor" else set()
    reference = md.legacy_model(model, decisions)
    aliases = {}
    if config.engine != "pdb2pqr":
        for r in reference.residues:
            if r.kind == "protein" and r.name in PARENTS:
                aliases[r.uid] = [r.name, PARENTS[r.name]]
                r.name = PARENTS[r.name]
    projection = project(reference, exclude=exclude)
    if config.engine == "pdb2pqr" and projection.data != paths[role].read_bytes():
        raise ValueError("Unverified network analysis projection")
    return reference, projection, aliases


def mapped_result(path, info, before, projection, decisions):
    """Map and audit the same way during analysis and offline replay."""
    candidate, names = identify(load_model(path), before, projection.residues)
    return candidate, {
        **compare(before, candidate, decisions),
        "execution": info,
        "atom_aliases": names,
        "serials": {uid: a.source_id for uid, a in candidate.atoms.items()},
    }


def _views(out, report):
    views = Views(out)
    views.scene(out.paths["network_input"], "Reviewed analysis input")
    if rows := report.get("hydroxyl_review", {}).get("candidates"):
        cols = (
            "site",
            "residue",
            "parent",
            "carbon",
            "rotation_degrees",
            "proposal_offset_angstrom",
        )
        views.table(
            "hydroxyl_rotations",
            cols,
            ([row[c] for c in cols] for row in rows),
            numeric={"rotation_degrees", "proposal_offset_angstrom"},
            warning="Review individual generated H sites before deriving a model. Only the rotation around C–O is transferable.",
        )
    if "probe" in report:
        probe = report["probe"]
        views.table(
            "probe",
            (
                "type",
                "source_residue",
                "source_site",
                "source_atom",
                "target_residue",
                "target_site",
                "target_atom",
                "gap_angstrom",
                "dots",
            ),
            (
                (
                    r["type"],
                    r["source"]["residue"],
                    r["source"]["site"],
                    r["source"]["name"],
                    r["target"]["residue"],
                    r["target"]["site"],
                    r["target"]["name"],
                    r["gap_angstrom"],
                    r["dots"],
                )
                for r in probe["contacts"]
            ),
            numeric={"gap_angstrom", "dots"},
            warning=PROBE_NOTICE,
        )
    else:
        views.scene(out.paths["network_proposal"], "Unaccepted engine suggestion")
        outcome = report["proposal"]
        cols = (
            "residue",
            "component",
            "site",
            "atom",
            "group",
            "origin",
            "flags",
            "parent_before",
            "parent_after",
            "displacement_angstrom",
        )
        views.table(
            "changes",
            cols,
            ([change[col] for col in cols] for change in outcome["changes"]),
            numeric={"displacement_angstrom"},
            warning=NOTICE,
        )
        views.table(
            "state_conflicts",
            ("residue", "locked", "before", "after"),
            (
                (r["residue"], r["locked"], r["before"], r["after"])
                for r in outcome["changed_states"]
            ),
            warning=NOTICE,
        )
        candidates = outcome["contact_candidates"]

        def contacts():
            for when in ("only_before", "only_after"):
                for row in candidates[when]:
                    yield when, row
            for pair in candidates["both"]:
                yield from pair.items()

        columns = (
            "donor_residue",
            "donor",
            "hydrogen",
            "acceptor_residue",
            "acceptor",
            "distance_angstrom",
            "angle_degrees",
        )
        views.table(
            "contact_changes",
            ("context", *columns),
            ([label, *(r[c] for c in columns)] for label, r in contacts()),
            numeric={"distance_angstrom", "angle_degrees"},
            warning=NOTICE,
        )
        if report.get("orientation_review"):
            flip_review.views(views, report)
    views.finish()


class NetworkWorkflow(StructureWorkflow):
    tool_name = "hydrogen-network"

    def execute(self, config: NetworkConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            work = Path(tmp)
            bundle = unpack(config.bundle, work / "parent", config.expected_sha256)
            model, _, decisions, graph, _ = verify(bundle)
            reference, projection, aliases = _projection(
                model, decisions, graph, config, bundle.paths
            )
            input_path = out.file("network_input", "network/input.pdb")
            input_path.write_bytes(projection.data)
            before, _ = identify(load_model(input_path), reference, projection.residues)
            if before.atoms.keys() != projection.serials.keys() or before.issues:
                raise ValueError("Incomplete analysis input or unresolved connectivity")
            if not any(a.hydrogen for r in before.residues if r.kind == "protein" for a in r.sites):
                raise ReviewRequired("Hydrogen network analysis requires a hydrogenated protein")
            report = {
                "schema_version": 1,
                "source_package_sha256": bundle.sha256,
                "microstate_sha256": bundle.manifest.microstate_sha256,
                "source_projection_sha256": bundle.manifest.files[config.scope].sha256,
                "scope": config.scope,
                "engine": config.engine,
                "notice": NOTICE,
                "applied_edits": [],
                "projection": projection.record(),
                "component_aliases": aliases,
                "excluded_residues": sorted(model.by_id.keys() - projection.residues.keys()),
                "nonprotein_context": {
                    r.uid: r.name for r in before.residues if r.kind not in {"protein", "water"}
                },
                "reference_ligand": graph["residue"] if graph else None,
                "metal_coordination": coordination(model),
                "water_count": sum(r.kind == "water" for r in before.residues),
                "rules": LIMITS,
            }
            out.metrics.update(engine=config.engine, scope=config.scope, applied_edits=0)
            if config.engine == "probe2":
                details, value = _run(config.engine, work / "probe", projection.data)
                out.file("probe_contacts", "network/probe.json").write_bytes(value)
                probe = _probe(parse_json(value), before, projection.residues)
                report.update(execution=details, probe=probe)
                out.metrics.update(status=probe["status"], directed_contacts=len(probe["contacts"]))
            else:
                self._proposals(config, work, out, report, before, projection, decisions)
                if config.engine == "pdb2pqr":
                    from .rotations import review

                    report["hydroxyl_review"] = review(model, report)
                    if "network_report" in bundle.paths or "refinement_parent" in bundle.paths:
                        report["hydroxyl_review"] = {
                            "status": "unavailable",
                            "reason": "Use an unrotated, unrefined parent.",
                            "candidates": [],
                        }
                    out.metrics["hydroxyl_candidates"] = len(
                        report["hydroxyl_review"]["candidates"]
                    )
                    if out.metrics["hydroxyl_candidates"]:
                        from .waters import Grid

                        # Viewer selections are calculated on the worker.
                        # A 4 Å display shell does not change model membership.
                        grid = Grid(model)
                        atoms = model.atoms
                        report["hydroxyl_shells"] = {
                            candidate["site"]: sorted(
                                {
                                    candidate["residue"],
                                    *(
                                        r.uid
                                        for r, _, _ in grid.near(atoms[candidate["parent"]], 4.0)
                                    ),
                                }
                            )
                            for candidate in report["hydroxyl_review"]["candidates"]
                        }
                        # The GUI action can only refer to committed outputs.
                        # Keep the exact submitted package, never a path to
                        # an unrelated file or an engine-generated model.
                        original = out.file("network_parent", "network/parent.zip")
                        copy_verified(config.bundle, original)
                        if file_sha256(original) != bundle.sha256:
                            raise ValueError("The network parent changed during analysis")
                        report["parent_purpose"] = bundle.manifest.purpose
            report["record_sha256"] = digest(canonical_json(report))
            out.json("network_report", "network/analysis.json", report)
            _views(out, report)

    @staticmethod
    def _proposals(config, work, out, report, before, projection, decisions):
        def run(name):
            info, data = _run(
                config.engine, work / name, projection.data, control=name == "control"
            )
            path = out.file("network_" + name, "network/" + name + ".pdb")
            path.write_bytes(data)
            candidate, report[name] = mapped_result(path, info, before, projection, decisions)
            return candidate

        proposal = run("proposal")
        result = report["proposal"]
        if result["possible_flips"]:
            report["orientation_review"] = flip_review.compare_shells(
                out, before, proposal, result, decisions
            )
        out.metrics.update(
            status=result["status"],
            changed_sites=len(result["changes"]),
            state_conflicts=len(result["changed_states"]),
            possible_flips=len(result["possible_flips"]),
        )
        if config.engine == "pdb2pqr":
            # Differencing the independent --noopt control separates normal
            # read/write behaviour from optimization of the very same input.
            control = run("control")
            for key in ("input_sha256", "version", "data_sha256"):
                if report["control"]["execution"][key] != result["execution"][key]:
                    raise ValueError("PDB2PQR control and optimizer settings differ")
            # Unmatched sites have output-local IDs. Never compare them to
            # like-numbered sites in another proposed file.
            original, left, right = before.atoms, control.atoms, proposal.atoms
            if left.keys() == right.keys() == original.keys() and all(
                left[k].element == a.element == original[k].element for k, a in right.items()
            ):
                report["optimization_delta"] = compare(control, proposal, decisions)
            else:
                report["optimization_delta"] = {"status": "unmatched_inventory"}
