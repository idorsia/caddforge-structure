"""Offline 1ROB handoff and convergence control. Never auto-accept a flagged pose."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from cadd_md.minimize.config import MinimizeConfig
from cadd_md.minimize.inputs import read_inputs
from cadd_md.minimize.workflow import MinimizeWorkflow
from caddforge.core import JobStatus
from caddforge.core.filesystem import atomic_write_json, file_sha256
from case_1rob import prepare, source_options

from cadd_structure.preparation.config import (
    MINIMIZATION_INPUTS,
    AdoptConfig,
)
from cadd_structure.preparation.operations import versions


def run(root, work, mode, tolerance, *, canonical=None):
    work.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    out = prepare(root, work / "prepared", canonical=canonical)
    p = out.paths
    case = {
        "complex_pdb_path": p["complex"],
        "ligand_path": p["reference_ligand"],
        "ligand_atom_map_path": p["ligand_atom_map"],
        "protein_states_path": p["complex_protein_states"],
        "protein_links_path": p["complex_protein_links"],
        "lig_resname": "C2P",
        "ligand_net_charge": 0,
        "mode": mode,
        "tolerance_kj_mol_nm": tolerance,
        "platform": "CPU",
        "cpu_threads": 1,
        "run_directory": work / "md",
        "registry_path": work / "registry.db",
    }
    settings = {}
    if mode == "pocket_restrained":
        inputs = read_inputs(MinimizeConfig(**case), work / "inventory")
        water = {
            i: {"mobility": "restrained", "restraint_strength": "very_strong"}
            for i, kind in inputs.kinds.items()
            if kind == "water"
        }
        if len(water) != out.metrics["waters"]:
            raise ValueError("MD did not classify every retained water")
        settings = {
            "shell_radius_angstrom": 50.0,
            "backbone_restraint_strength": "very_strong",
            "shell_restraint_strength": "very_strong",
            "component_mobility": water,
        }
    config = MinimizeConfig(**case, **settings)
    workflow = MinimizeWorkflow(config)
    result = workflow.run(workflow.prepare_job())
    report = {
        "schema_version": 1,
        "scope": "Transport fixture only. Neither physiological ligand charge nor active-site states established.",
        "software": versions(),
        "prepared": out.metrics,
        "mode": mode,
        "tolerance_kj_mol_nm": tolerance,
        "md_status": result.status.value,
        "md_job_id": result.job_id,
        "elapsed_seconds": time.monotonic() - start,
        "convergence": result.extra.get("convergence"),
        "flags": result.extra.get("quality_flags"),
        "adopt_config": None,
    }
    if result.status != JobStatus.COMPLETED:
        report["failure"] = result.metrics.get("error") or "Check MD logs"
    elif result.metrics.get("convergence_status") == "verified_converged":
        names = {"complex": "minimized_complex", "ligand": "minimized_ligand"}
        draft = AdoptConfig(
            bundle=p["prepared_package"],
            expected_sha256=file_sha256(p["prepared_package"]),
            mode=mode,
            region_settings=settings,
            **{
                field: result.paths[names.get(role, role)]
                for role, (field, _) in MINIMIZATION_INPUTS.items()
            },
        )
        filename = work / "adopt.json"
        atomic_write_json(filename, draft.model_dump(mode="json", exclude_defaults=True))
        report["adopt_config"] = filename.name
    atomic_write_json(work / "report.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_options(parser)
    parser.add_argument(
        "--work", type=Path, required=True, help="New directory for preserved jobs and evidence"
    )
    parser.add_argument(
        "--mode", choices=["ligand_only", "pocket_restrained"], default="ligand_only"
    )
    parser.add_argument("--tolerance", type=float, default=10.0)
    args = parser.parse_args()
    outcome = run(
        args.root, args.work.resolve(), args.mode, args.tolerance, canonical=args.canonical
    )
    print(json.dumps(outcome, indent=2))
    if not outcome["adopt_config"]:
        raise SystemExit(1)
