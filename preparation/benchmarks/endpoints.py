"""Build and audit 1ROB ABFE endpoints in an isolated OpenFE 1.12 worker.

Only the ABFE worker in this script produces transformations. Never load
untrusted GUFE objects. No production sampling or free energies are requested.
"""

from __future__ import annotations

import argparse
import multiprocessing
import random
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow
from caddforge.core import JobStatus
from caddforge.core.filesystem import atomic_write_json, file_sha256
from case_1rob import checked_inputs, source_options

from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.md import legacy_model
from cadd_structure.preparation.package import read_json, unpack
from cadd_structure.preparation.simulation import audit, check_reader_ligand


def _signature(a):
    r = a.residue
    return (
        a.index,
        a.id,
        a.name,
        a.element.symbol,
        r.index,
        r.name,
        r.id,
        r.insertionCode,
        r.chain.id,
        r.chain.index,
    )


def _system(step, folder, ligand, expected_protein, charges):
    """Exercise the protocol's physical setup up to the equilibration boundary."""
    from openmm import NonbondedForce, unit

    folder.mkdir()
    step._prepare(False, folder, folder)
    _, solvent, protein, molecules = step._get_components()
    if protein != expected_protein or set(molecules) != {ligand}:
        raise ValueError("Unexpected components at ABFE system setup")
    settings = step._get_settings()
    step._assign_partial_charges(settings["charge_settings"], molecules)
    top, system, positions, indices = step._get_omm_objects(
        settings=settings,
        protein_component=protein,
        solvent_component=solvent,
        small_mols=molecules,
    )
    atoms = list(top.atoms())
    xyz = np.asarray(positions.value_in_unit(unit.angstrom))
    n = len(atoms)
    if (
        system.getNumParticles() != n
        or xyz.shape != (n, 3)
        or not np.isfinite(xyz).all()
        or not system.usesPeriodicBoundaryConditions()
    ):
        raise ValueError("Invalid physical system")
    expected = set(range(top.getNumResidues()))
    all_rows = [int(i) for group in indices.values() for i in group]
    if len(all_rows) != len(expected) or set(all_rows) != expected:
        raise ValueError("Incomplete or ambiguous component membership")
    ref = []
    links = []
    if protein is not None:
        receptor = protein.to_openmm_topology()
        original = list(receptor.atoms())
        if list(indices[protein]) != list(range(receptor.getNumResidues())) or list(
            map(_signature, atoms[: len(original)])
        ) != list(map(_signature, original)):
            raise ValueError("OpenFE changed a reviewed receptor site during system setup")
        ref.extend(protein.to_openmm_positions().value_in_unit(unit.angstrom))
        links.extend((a.index, b.index) for a, b in receptor.bonds())

    offset = len(ref)
    mol = ligand.to_rdkit()
    if list(indices[ligand]) != [protein.to_openmm_topology().getNumResidues() if protein else 0]:
        raise ValueError("Unexpected ligand residue index")
    ids = [a.index for a in atoms if a.residue.index == indices[ligand][0]]
    if ids != list(range(offset, offset + mol.GetNumAtoms())) or [
        atoms[i].element.symbol for i in ids
    ] != [a.GetSymbol() for a in mol.GetAtoms()]:
        raise ValueError("Ligand atom order changed")
    ref.extend(mol.GetConformer().GetPositions())
    delta = np.linalg.norm(xyz[: len(ref)] - np.asarray(ref), axis=1)
    if np.max(delta) > 1e-6:
        raise ValueError("Reviewed coordinates changed during parameterization")
    links.extend((offset + b.GetBeginAtomIdx(), offset + b.GetEndAtomIdx()) for b in mol.GetBonds())
    if Counter(tuple(sorted(edge)) for edge in links) != Counter(
        tuple(sorted((a.index, b.index)))
        for a, b in top.bonds()
        if min(a.index, b.index) < len(ref)
    ):
        raise ValueError("Unexpected bond after solvent addition")

    (nonbonded,) = (f for f in system.getForces() if isinstance(f, NonbondedForce))
    q = np.asarray(
        [
            nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(n)
        ]
    )
    if (
        not np.isfinite(q).all()
        or abs(q.sum()) > 1e-4
        or not np.allclose(q[ids], charges, rtol=0, atol=1e-6)
    ):
        raise ValueError("Changed ligand charges or non-neutral solvated system")
    added = set(indices[solvent])
    counts = Counter(r.name for r in top.residues() if r.index in added)
    if not counts["HOH"] or set(counts) - {"HOH", "NA", "CL"}:
        raise ValueError("Unexpected added solvent composition")
    return {
        "particles": n,
        "added_solvent": dict(counts),
        "ligand_indices": ids,
        "maximum_displacement_angstrom": float(delta.max()),
        "max_ligand_charge_difference_e": float(abs(q[ids] - charges).max()),
        "system_charge_e": float(q.sum()),
        "receptor_charge_e": float(q[:offset].sum()) if protein else None,
    }


def measure(package, handoff, path, checksum, work):
    """Read the just-created JSON in a fresh interpreter, outside GUFE's object cache."""
    import openfe
    from openff.units import unit

    if not version("openfe").startswith("1.12."):
        raise ValueError("Verify the engine setup interface before using another OpenFE version")
    if file_sha256(path) != checksum:
        raise ValueError("Transformation changed before verification")
    tx = openfe.Transformation.from_json(path)
    a, b = tx.stateA.components, tx.stateB.components
    if (
        set(a) != {"ligand", "protein", "solvent"}
        or set(b) != {"protein", "solvent"}
        or any(a[k] != b[k] for k in b)
        or tx.mapping is not None
    ):
        raise ValueError("Unexpected ABFE transformation")
    ligand = a["ligand"]
    charges = np.asarray(ligand.to_openff().partial_charges.m_as(unit.elementary_charge))
    mol = ligand.to_rdkit()
    if (
        mol.GetNumAtoms() != 35
        or charges.shape != (35,)
        or not np.isfinite(charges).all()
        or not np.any(charges)
        or abs(charges.sum()) > 1e-6
    ):
        raise ValueError("Unexpected C2P atom inventory or partial charges")
    settings = tx.protocol.settings.forcefield_settings
    expected = handoff["topology"]
    if len(expected["atom_indices"]) != 2159 or len(expected["water_oxygen_indices"]) != 101:
        raise ValueError("Unexpected receptor inventory")
    with TemporaryDirectory() as tmp:
        parent = unpack(package, Path(tmp) / "verified", handoff["source_package_sha256"])
        model, _, decisions, graph, _ = verify(parent)
        comparison = check_reader_ligand(model, graph, mol)
        projection = read_json(parent.paths["projections"])["receptor"]
        for state in (a, b):
            protein = state["protein"]
            obj = SimpleNamespace(
                topology=protein.to_openmm_topology(), positions=protein.to_openmm_positions()
            )
            actual = audit(obj, legacy_model(model, decisions), projection, settings.forcefields)
            if actual != expected:
                raise ValueError("Receptor identity, chemistry or bond map changed at ABFE setup")
    systems = {}
    steps = list(tx.create().protocol_units)
    for step in steps:
        name = type(step).__name__
        if name not in {"ABFEComplexSetupUnit", "ABFESolventSetupUnit"}:
            continue
        label = "complex" if name == "ABFEComplexSetupUnit" else "solvent"
        random.seed(41)
        systems[label] = _system(
            step, work / label, ligand, a["protein"] if label == "complex" else None, charges
        )
    if len(steps) != 6 or set(systems) != {"complex", "solvent"}:
        raise ValueError("Expected one complete pair of ABFE legs")
    return {
        "schema_version": 1,
        "scope": "Neutral CCD control. Serialized endpoints and two physical systems only. No restraint selection, alchemical sampling or free energy.",
        "source_package_sha256": handoff["source_package_sha256"],
        "transformation_sha256": checksum,
        "protocol_units": sorted(type(s).__name__ for s in steps),
        "software": {
            **handoff["software"],
            **{p: version(p) for p in ("openfe", "gufe", "openmmtools", "openff-interchange")},
        },
        "reader_forcefields": handoff["force_fields"],
        "protocol_forcefields": settings.forcefields,
        "small_molecule_forcefield": settings.small_molecule_forcefield,
        "receptor": {
            "atoms": len(expected["atom_indices"]),
            "bonds": expected["bonds"],
            "water_oxygen_indices": expected["water_oxygen_indices"],
            "templates": expected["receptor_templates"],
        },
        "ligand": {
            "reader": comparison,
            "assignments_e": {k: float(charges[i]) for k, i in graph["atom_map"].items()},
            "formal_charge": graph["formal_charge"],
        },
        "systems": systems,
    }


def run(root, work, *, canonical=None):
    work.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    derivative, checked = checked_inputs(root, work, "fep/openfe-abfe", canonical=canonical)
    handoff = read_json(checked["handoff_report"])
    settings = read_json(checked["consumer_config"])
    for role, key in (("protein_pdb", "receptor"), ("ligand_sdf", "reference_ligand")):
        if settings[role] != checked[key].name:
            raise ValueError("Unexpected file in the checked ABFE recipe")
        settings[role] = checked[key]
    cfg = OpenfeAbfeConfig(
        **settings, run_directory=work / "abfe", registry_path=work / "registry.db"
    )
    if cfg.run_quickrun or cfg.fix_protein_pdb or not cfg.require_neutral_ligand:
        raise ValueError("The benchmark requires setup only and no additional preparation")
    worker = OpenfeAbfeWorkflow(cfg)
    result = worker.run(worker.prepare_job())
    if result.status != JobStatus.COMPLETED:
        raise ValueError(result.metrics.get("error", "ABFE transformation failed"))
    path = result.paths["transformation_json"].resolve(strict=True)
    if not path.is_relative_to(work / "abfe"):
        raise ValueError("ABFE transformation outside this run")
    with ProcessPoolExecutor(
        max_workers=1, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        report = pool.submit(
            measure, derivative["prepared_package"], handoff, path, file_sha256(path), work
        ).result()
    if any(file_sha256(checked[k]) != sha for k, sha in handoff["artifacts"].items()):
        raise ValueError("A checked input changed during endpoint construction")
    report.update(
        canonical_sha256=read_json(derivative["prepared_manifest"])["parent_sha256"],
        job_id=result.job_id,
        elapsed_seconds=time.monotonic() - start,
        charge_method=cfg.partial_charge_method,
        charge_backend=cfg.off_toolkit_backend,
    )
    atomic_write_json(work / "report.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_options(parser)
    parser.add_argument("--work", type=Path, required=True, help="New directory for this test")
    args = parser.parse_args()
    report = run(args.root, args.work.resolve(), canonical=args.canonical)
    print({k: v["particles"] for k, v in report["systems"].items()})
