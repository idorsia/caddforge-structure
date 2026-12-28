"""GaMD transport and checkpoint control for the synthetic peptide and ethanol fixture.

The intentionally abbreviated phases are for engineering checks only.
Run in a new local directory. Only resume your own trusted worker outputs.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from caddforge.core import JobStatus
from caddforge.core.execution import load_result_for_job
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256

from cadd_structure.preparation import consumer
from cadd_structure.preparation.config import DeriveConfig, HandoffConfig, PrepareConfig
from cadd_structure.preparation.gamd import AMBER_FILES
from cadd_structure.preparation.handoff import HandoffWorkflow
from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json, unpack
from cadd_structure.preparation.runtime import Output

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
SETTINGS = {
    "production_ns": 0.01,
    "seed": 41,
    "padding_nm": 1.0,
    "salt_molar": 0.15,
    "cutoff_nm": 0.9,
    "switch_nm": 0.8,
    "ewald_tolerance": 0.0005,
}
PHASES = {
    "pilot_npt_ns": 1.5,
    "pilot_max_ns": 2.0,
    "pilot_extension_ns": 0.5,
    "heating_ns": 0.01,
    "restraint_release_ns": 0.015,
    "nvt_relaxation_ns": 0.01,
    "conventional_prep_ns": 0.005,
    "conventional_statistics_ns": 0.012,
    "boost_prep_ns": 0.006,
    "adaptive_ns": 0.012,
    "fixed_bias_relaxation_ns": 0.005,
}
FILES = {
    **AMBER_FILES,
    "complex": "complex.pdb",
    "protein_states": "complex.protein_states.json",
    "protein_links": "complex.protein_links.json",
    "reference_ligand": "reference.sdf",
    "ligand_atom_map": "ligand_map.json",
    "gamd_inventory": "gamd_inventory.json",
    "consumer_config": "consumer.json",
}


def _execute(worker, cfg, root):
    output = Output(root / worker.tool_name)
    output.root.mkdir()
    worker(cfg).execute(cfg, output)
    return output.paths


def prepare(root):
    root.mkdir(parents=True)
    canonical = _execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=EXAMPLES / "peptide-ethanol.pdb",
            source_kind="modelled",
            selection={"reference_ligand": "B:1"},
            ligand_sdf=EXAMPLES / "ethanol.sdf",
            sdf_mode="same_frame",
            hydrogen_placement="md",
            termini_policy="charged",
            complete_waters=True,
        ),
        root,
    )
    derivative = _execute(
        DeriveWorkflow, DeriveConfig(bundle=canonical["prepared_package"], purpose="md"), root
    )
    _execute(
        HandoffWorkflow,
        HandoffConfig(
            bundle=derivative["prepared_package"],
            consumer="md/gamd",
            gamd=SETTINGS,
        ),
        root,
    )


def checked_inputs(root):
    folder = root / "handoff"
    paths = {key: folder / name for key, name in FILES.items()}
    checked = read_json(folder / "handoff.json")
    if (
        checked["schema_version"] != 1
        or checked["consumer"] != "md/gamd"
        or checked["input_checks"] != "passed"
        or checked["parameter_reuse"] != "verified"
        or checked["gamd"] != SETTINGS
        or checked["lig_resname"] != "LIG"
        or checked["ligand_net_charge"] != 0
        or checked["retained_waters"] != ["C:1"]
        or checked["source_package_sha256"] != file_sha256(root / "derive" / "prepared.zip")
        or checked["artifacts"] != {k: file_sha256(v) for k, v in paths.items()}
        or read_json(paths["consumer_config"]) != consumer.settings("md/gamd", checked, FILES)
    ):
        raise ValueError("GaMD control handoff changed")
    return consumer.settings("md/gamd", checked, paths)


def reviewed_source(root):
    """Reopen the bound MD package, independent of any loose writer files."""
    record = read_json(root / "handoff" / "handoff.json")
    with TemporaryDirectory() as tmp:
        bundle = unpack(
            root / "derive" / "prepared.zip", Path(tmp) / "package", record["source_package_sha256"]
        )
        model, *_ = verify(bundle)
        m = bundle.manifest
        roles = {
            "complex": "complex",
            "protein_states": "complex_protein_states",
            "protein_links": "complex_protein_links",
            "reference_ligand": "reference_ligand",
            "ligand_atom_map": "ligand_atom_map",
        }
        if (
            m.purpose != "md"
            or m.frame != record["frame"]
            or m.microstate_sha256 != record["microstate_sha256"]
            or m.files["complex"].sha256 != record["projection_sha256"]
            or any(m.files[src].sha256 != record["artifacts"][k] for k, src in roles.items())
        ):
            raise ValueError("GaMD handoff does not describe this MD derivative")
        return model, read_json(bundle.paths["projections"])["complex"]["atom_serials"]


def reuse(root, source, handoff_sha256):
    """Stage a fresh run without copying jobs, checkpoints or previous completion markers."""
    receipt = source / "handoff" / "handoff.json"
    if file_sha256(receipt) != handoff_sha256:
        raise ValueError("GaMD handoff differs from the supplied digest")
    if root.exists() or root.is_relative_to(source):
        raise ValueError("Use a new independent work directory")
    root.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root.parent) as tmp:
        pending = Path(tmp) / "control"
        for relative in [
            Path("derive/prepared.zip"),
            *(Path("handoff") / name for name in ("handoff.json", *FILES.values())),
        ]:
            path = source / relative
            if path.resolve(strict=True) != path or not path.is_file():
                raise ValueError("Expected regular files inside the trusted GaMD control")
            copy_verified(path, pending / relative)
        if file_sha256(pending / "handoff" / "handoff.json") != handoff_sha256:
            raise ValueError("GaMD handoff changed during staging")
        checked_inputs(pending)
        reviewed_source(pending)
        pending.rename(root)


def protocol(root, *, resume=False):
    from cadd_md.gamd import GaMDConfig

    return GaMDConfig(
        **checked_inputs(root),
        backend="local",
        run_directory=root / "simulation",
        registry_path=root / "registry.db",
        platform="CPU",
        timestep_fs=2,
        averaging_window_ps=1,
        report_interval_ps=0.1,
        checkpoint_interval_ps=1.0,
        coordinate_storage="trajectory",
        trajectory_format="xtc",
        phases=PHASES,
        resume=resume,
    )


def _save_parent_records(root):
    """Keep the pre-submission records even when Core declines the resume."""
    parent = root / "simulation"
    destination = root / f"before-resume-{uuid4().hex}"
    with TemporaryDirectory(dir=root) as tmp:
        staged = Path(tmp) / "records"
        staged.mkdir(mode=0o700)
        digests = {}
        for name in ("metadata.json", "config.json"):
            source = parent / name
            if name == "config.json" and not source.exists() and not source.is_symlink():
                continue
            if not source.is_file() or source.resolve(strict=True) != source:
                raise ValueError(f"Expected a regular native parent record at {source}")
            copy_verified(source, staged / name)
            digests[name] = file_sha256(staged / name)
        if any(file_sha256(parent / name) != sha for name, sha in digests.items()):
            raise ValueError("Native job records changed during the resume snapshot")
        atomic_write_json(staged / "checksums.json", digests)
        staged.rename(destination)
    return destination


def _quality_flags(root, extra):
    """MD publishes the boost warnings on the replica even when the parent succeeds."""
    path = root / "simulation" / "replica_0" / "results" / "gamd" / "simulation"
    simulation = read_json(path / "simulation.json")
    if simulation["replica_index"] != 0 or simulation["production_complete"] is not True:
        raise ValueError("Expected a completed GaMD control replica")
    flags = []
    for group in (extra.get("quality_flags", []), simulation["quality_flags"]):
        if not isinstance(group, list) or not all(isinstance(f, str) and f for f in group):
            raise ValueError("Invalid GaMD quality flags")
        flags.extend(group)
    return list(dict.fromkeys(flags))


def simulate(root, *, resume=False):
    from cadd_md.gamd.workflow import GaMDWorkflow

    initial = time.monotonic()
    cfg = protocol(root, resume=resume)
    if resume:
        print("Saved original parent records in", _save_parent_records(root), flush=True)
    print("Using verified GaMD inputs. Launching the native local worker.", flush=True)
    job = GaMDWorkflow(cfg).submit()
    result = load_result_for_job(job)
    if result is None or result.status != JobStatus.COMPLETED:
        raise RuntimeError(f"GaMD did not complete. Inspect {cfg.run_directory}")
    atomic_write_json(
        root / "completion.json",
        {
            "job_id": result.job_id,
            "status": result.status.value,
            "resume": resume,
            "invocation_seconds": time.monotonic() - initial,
            "metrics": result.metrics,
            "quality_flags": _quality_flags(root, result.extra),
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument(
        "--simulate", action="store_true", help="Run the full pilot and short production on CPU"
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--inputs-from",
        nargs=2,
        metavar=("CONTROL", "HANDOFF_SHA256"),
        help="Use only verified inputs from a trusted previous control in a new work directory",
    )
    mode.add_argument(
        "--resume", action="store_true", help="Continue your own interrupted simulation"
    )
    args = parser.parse_args()
    root = args.work.resolve()
    if args.resume and not (args.simulate and (root / "simulation" / "metadata.json").is_file()):
        parser.error("Resume requires --simulate and existing native job metadata")
    if args.inputs_from:
        source, sha = args.inputs_from
        reuse(root, Path(source).resolve(strict=True), sha)
    elif not args.resume:
        prepare(root)
    checked_inputs(root)
    print("Verified handoff SHA-256", file_sha256(root / "handoff" / "handoff.json"), flush=True)
    if args.simulate:
        simulate(root, resume=args.resume)


if __name__ == "__main__":
    main()
