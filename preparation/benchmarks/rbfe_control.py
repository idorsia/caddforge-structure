"""Rehearse native Hybrid or SepTop planning and OpenFE file preparation.

Only process trusted local runs. The control never submits an RBFE calculation.
"""

from __future__ import annotations

import argparse
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from caddforge.core import JobStatus
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256

from cadd_structure.preparation import consumer, md, simulation
from cadd_structure.preparation.config import DeriveConfig, HandoffConfig, PrepareConfig
from cadd_structure.preparation.handoff import HandoffWorkflow
from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json, unpack
from cadd_structure.preparation.runtime import Output

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
REVIEW = "Synthetic butanol, C-C-C-O aligned to propanol. Shared heavy RMSD 0.0034 angstrom."


def _execute(workflow, cfg, directory):
    output = Output(directory)
    workflow(cfg).execute(cfg, output)
    return output.paths


def source(root, supplied):
    """Use the same immutable hydrated derivative across the two FEP environments."""
    receptor = EXAMPLES / "peptide-propanol.pdb"
    reference = EXAMPLES / "propanol.sdf"
    if not supplied:
        prepared = _execute(
            PrepareWorkflow,
            PrepareConfig(
                input_path=receptor,
                source_kind="modelled",
                selection={"reference_ligand": "B:1"},
                ligand_sdf=reference,
                sdf_mode="same_frame",
                hydrogen_placement="md",
                termini_policy="charged",
                complete_waters=True,
            ),
            root / "canonical",
        )
        derivative = _execute(
            DeriveWorkflow,
            DeriveConfig(bundle=prepared["prepared_package"], purpose="fep"),
            root / "derivative",
        )
        package = derivative["prepared_package"]
        expected = file_sha256(package)
    else:
        archive, expected = supplied
        package = root / "derivative" / "prepared.zip"
        package.parent.mkdir()
        copy_verified(Path(archive), package)
    with TemporaryDirectory() as tmp:
        checked = unpack(package, Path(tmp) / "verified", expected)
        if (
            checked.manifest.purpose != "fep"
            or file_sha256(checked.paths["original"]) != file_sha256(receptor)
            or file_sha256(checked.paths["ligand_sdf"]) != file_sha256(reference)
        ):
            raise ValueError("Expected the synthetic propanol FEP derivative")
    return package, expected


def _native(reader, folder, **extra):
    from cadd_fep.openfe_rbfe.settings import RbfeConfig
    from cadd_fep.openfe_rbfe_septop.workflow import OpenfeRbfeSeptopConfig

    report = read_json(folder["handoff_report"])
    portable = consumer.settings(reader, report, {k: v.name for k, v in folder.items()})
    if portable != read_json(folder["consumer_config"]) or report["artifacts"] != {
        k: file_sha256(v) for k, v in folder.items() if k != "handoff_report"
    }:
        raise ValueError("Consumer draft changed")
    cfg = RbfeConfig if reader == "fep/rbfe" else OpenfeRbfeSeptopConfig
    return cfg(**consumer.settings(reader, report, folder), **extra)


def _local(cls, config):
    if config.operation_mode not in {"plan", "prepare"}:
        raise ValueError("Only planning and preparation allowed")
    workflow = cls(config)
    job = workflow.prepare_job()
    result = workflow.run(job)
    if result.status != JobStatus.COMPLETED or any(
        result.metrics.get(k, 0) for k in ("reused_edges", "failed_edges", "executed_edges")
    ):
        raise ValueError(f"Unexpected native FEP status in {config.run_directory}")
    return result


def handoffs(root, reader, package, expected):
    from cadd_fep.openfe_rbfe.workflow import RbfeWorkflow
    from cadd_fep.openfe_rbfe_septop.workflow import OpenfeRbfeSeptopWorkflow

    poses = EXAMPLES / "butanol.sdf"
    review = {"ligand_sha256": file_sha256(poses), "frame_review": REVIEW}
    fields = {
        "consumer": reader,
        "bundle": package,
        "expected_sha256": expected,
        "rbfe_ligands": poses,
    }
    plan = _execute(HandoffWorkflow, HandoffConfig(**fields, rbfe=review), root / "plan")
    cfg = _native(
        reader,
        plan,
        backend="local",
        registry_path=root / "registry.db",
        run_directory=root / "planner",
    )
    result = _local(RbfeWorkflow if reader == "fep/rbfe" else OpenfeRbfeSeptopWorkflow, cfg)
    archive = Path(result.paths["network_bundle"])
    approval = HandoffConfig(
        **fields,
        rbfe_network=archive,
        rbfe_plan=plan["handoff_report"],
        rbfe={
            **review,
            "network_sha256": file_sha256(archive),
            "plan_sha256": file_sha256(plan["handoff_report"]),
        },
    )
    return _execute(HandoffWorkflow, approval, root / "reviewed")


def prepare(root, reader, folder, *, hybrid_generate_conformer=False):
    from cadd_fep.openfe_rbfe_septop.workflow import OpenfeRbfeSeptopWorkflow

    transformations = {}
    if reader == "fep/rbfe":
        from cadd_fep.openfe_rbfe.engine import prepare as build
        from cadd_fep.openfe_rbfe.network import load_bundle
        from cadd_fep.openfe_rbfe.settings import native_settings

        overrides = (
            {"settings_overrides": {"partial_charge_settings.number_of_conformers": 1}}
            if hybrid_generate_conformer
            else {}
        )
        cfg = _native(reader, folder, **overrides)
        settings = native_settings(cfg.settings_overrides).partial_charge_settings
        assignment = {
            "method": settings.partial_charge_method,
            "toolkit_backend": settings.off_toolkit_backend,
            "generate_n_conformers": settings.number_of_conformers,
        }
        if hybrid_generate_conformer and settings.number_of_conformers != 1:
            raise ValueError("Hybrid did not accept the requested charge conformer")
        network = load_bundle(cfg.network_bundle)
        (edge,) = network.selected_edges
        # Deliberately call only the native preparation step. Never invoke
        # RbfeWorkflow.submit on a run-mode configuration.
        directory = root / "transformations"
        files = build(network, cfg, directory, cpus=1, previous={})
        for data in files.values():
            if data["edge_id"] != edge.edge_id:
                raise ValueError("Unexpected transformation edge")
            transformations[data["leg"]] = directory / data["file"]
        if set(transformations) != {"complex", "solvent"} or len(files) != 2:
            raise ValueError("Expected one Hybrid edge with two legs")
        labels = [edge.source_id, edge.target_id]
        mapping = edge.atom_map
    else:
        cfg = _native(
            reader,
            folder,
            backend="local",
            registry_path=root / "registry.db",
            run_directory=root / "prepare",
            charge_processors=1,
        )
        if cfg.run_quickrun or cfg.reuse_completed_edges:
            raise ValueError("SepTop must only write the new transformation")
        # SepTop assigns the charges before creating its protocol. The
        # protocol defaults alone do not describe that call.
        assignment = {
            "method": cfg.partial_charge_method,
            "toolkit_backend": cfg.off_toolkit_backend,
            "generate_n_conformers": cfg.charge_n_conformers,
        }
        result = _local(OpenfeRbfeSeptopWorkflow, cfg)
        (item,) = read_json(Path(result.paths["transformation_manifest"]))["edges"]
        if file_sha256(Path(item["representative_protein_pdb"])) != file_sha256(folder["receptor"]):
            raise ValueError("SepTop chose a different receptor")
        transformations["septop"] = Path(item["transformation_json"])
        labels = [item["source_id"], item["target_id"]]
        mapping = None
    if not all(path.resolve().is_relative_to(root) for path in transformations.values()):
        raise ValueError("Transformation outside work directory")
    return (
        {leg: (path, file_sha256(path)) for leg, path in transformations.items()},
        labels,
        mapping,
        assignment,
    )


def molecule_identity(mol):
    from rdkit import Chem

    return (
        Chem.MolToSmiles(Chem.RemoveHs(mol)),
        [(atom.GetAtomicNum(), atom.GetFormalCharge()) for atom in mol.GetAtoms()],
        sorted(
            (
                min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                str(b.GetBondType()),
            )
            for b in mol.GetBonds()
        ),
    )


def _charged(ligand, expected):
    import numpy as np
    from openff.units import unit

    mol = ligand.to_rdkit()
    if molecule_identity(mol) != molecule_identity(expected) or not np.allclose(
        mol.GetConformer().GetPositions(), expected.GetConformer().GetPositions(), rtol=0, atol=1e-5
    ):
        raise ValueError("RBFE changed the indexed ligand, bonds, stereochemistry or pose")
    charges = np.asarray(ligand.to_openff().partial_charges.m_as(unit.elementary_charge))
    if (
        charges.shape != (mol.GetNumAtoms(),)
        or not np.isfinite(charges).all()
        or not np.any(charges)
        or abs(charges.sum()) > 1e-6
    ):
        raise ValueError("Invalid alcohol charge assignment")
    return charges.tolist()


def inspect(package, folder, transformations, labels, mapping, assignment):
    """Reload freshly generated files in a separate process with an empty GUFE object cache."""
    import openfe
    from rdkit import Chem

    report = read_json(folder["handoff_report"])
    if set(report["retained_waters"]) != {"C:1"} or report["excluded_waters"]:
        raise ValueError("Expected the original reviewed water")
    with TemporaryDirectory() as tmp:
        bundle = unpack(package, Path(tmp) / "replay", report["source_package_sha256"])
        model, _, decisions, _, _ = verify(bundle)
        projection = read_json(bundle.paths["projections"])["receptor"]
    expected = {}
    for row, key in zip(report["ligands"], ("reference_ligand", "rbfe_poses"), strict=True):
        name = row["pose_id"] if mapping else row["name"]
        if file_sha256(folder[key]) != report["artifacts"][key]:
            raise ValueError("Ligand artifact changed after setup")
        (expected[name],) = Chem.SDMolSupplier(str(folder[key]), removeHs=False)
    if set(labels) != expected.keys():
        raise ValueError("Selected endpoints changed")
    summary = {}
    charges = {}
    for leg, (path, checksum) in transformations.items():
        if file_sha256(path) != checksum:
            raise ValueError("Transformation changed before replay")
        tx = openfe.Transformation.from_json(path)
        if mapping is None:
            if tx.mapping is not None:
                raise ValueError("Unexpected mapping in SepTop transformation")
        else:
            if (
                tx.mapping.componentA_to_componentB != mapping
                or tx.mapping.componentA != tx.stateA.components["ligand"]
                or tx.mapping.componentB != tx.stateB.components["ligand"]
            ):
                raise ValueError("Hybrid mapping changed after review")
            options = tx.protocol.settings.partial_charge_settings
            if assignment != {
                "method": options.partial_charge_method,
                "toolkit_backend": options.off_toolkit_backend,
                "generate_n_conformers": options.number_of_conformers,
            }:
                raise ValueError("Hybrid charge settings changed during preparation")
        targets = {"solvent", "ligand"} if leg == "solvent" else {"protein", "solvent", "ligand"}
        fields = tx.protocol.settings.forcefield_settings.forcefields
        for state, label in zip((tx.stateA, tx.stateB), labels, strict=True):
            items = state.components
            if (
                set(items) != targets
                or state.name != label
                or items["ligand"].name != label
                or items["solvent"] != tx.stateA.components["solvent"]
            ):
                raise ValueError("Unexpected chemical system or label")
            q = _charged(items["ligand"], expected[label])
            if charges.setdefault(label, q) != q:
                raise ValueError("Complex and solvent ligand charges differ")
            if leg != "solvent":
                protein = items["protein"]
                observed = simulation.audit(
                    SimpleNamespace(
                        topology=protein.to_openmm_topology(),
                        positions=protein.to_openmm_positions(),
                    ),
                    md.legacy_model(model, decisions),
                    projection,
                    fields,
                )
                if observed != report["topology"]:
                    raise ValueError("Unexpected receptor atoms, bonds, templates or water mapping")
        summary[leg] = {
            "sha256": checksum,
            "force_fields": list(fields),
            "protocol": type(tx.protocol).__name__,
        }
    return {"transformations": summary, "partial_charges_e": charges}


def run(args):
    if args.hybrid_generate_conformer and args.protocol != "hybrid":
        raise ValueError("--hybrid-generate-conformer applies only to the Hybrid control")
    root = args.work.resolve()
    start = time.monotonic()
    root.mkdir(parents=True, exist_ok=False)
    package, expected = source(root, args.derivative)
    reader = "fep/rbfe" if args.protocol == "hybrid" else "fep/openfe-rbfe-septop"
    print("Verifying the shared derivative and running the native FEP planner", flush=True)
    folder = handoffs(root, reader, package, expected)
    report = read_json(folder["handoff_report"])
    print("Preparing the checked network without sampling", flush=True)
    files, labels, mapping, assignment = prepare(
        root, reader, folder, hybrid_generate_conformer=args.hybrid_generate_conformer
    )
    with ProcessPoolExecutor(
        max_workers=1, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        data = pool.submit(inspect, package, folder, files, labels, mapping, assignment).result()
    if file_sha256(package) != expected:
        raise ValueError("FEP derivative changed")
    atomic_write_json(
        root / "report.json",
        {
            "reader": reader,
            "source_package_sha256": expected,
            "network_sha256": report["artifacts"]["reviewed_network"],
            "receptor_sites": len(report["topology"]["atom_indices"]),
            "receptor_bonds": report["topology"]["bonds"],
            "water_oxygen_indices": report["topology"]["water_oxygen_indices"],
            "labels": labels,
            "ligands": report["ligands"],
            "charge_assignment": assignment,
            "atom_map": mapping,
            "elapsed_s": time.monotonic() - start,
            "versions": {
                k: version(k) for k in ("openfe", "gufe", "openmm", "caddforge-fep", "rdkit")
            },
            **data,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", choices=("hybrid", "septop"), required=True)
    parser.add_argument(
        "--hybrid-generate-conformer",
        action="store_true",
        help="Request one new charge conformer in the synthetic Hybrid control only.",
    )
    parser.add_argument("--work", type=Path, required=True, help="New local output directory")
    parser.add_argument(
        "--derivative",
        nargs=2,
        metavar=("PACKAGE", "SHA256"),
        help="Reuse the same pinned FEP input",
    )
    run(parser.parse_args())
