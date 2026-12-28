"""Paired 1ROB receptor-conversion and redocking control, separate from UniDock."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from importlib.metadata import version
from pathlib import Path


def _sites(pdbqt, size):
    """Use only the explicit Meeko source-index map. No fitting or inferred renaming."""
    ids = {}
    positions = {}
    for line in pdbqt.splitlines():
        if line.startswith("REMARK INDEX MAP "):
            values = list(map(int, line.split()[3:]))
            for atom, serial in zip(values[::2], values[1::2], strict=True):
                if atom in ids:
                    raise ValueError("Duplicate ligand source index")
                ids[atom] = serial
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            if serial in positions:
                raise ValueError("Duplicate ligand serial")
            positions[serial] = [float(line[j : j + 8]) for j in (30, 38, 46)]
    expected = set(range(1, size + 1))
    if ids.keys() != expected or set(ids.values()) != expected or positions.keys() != expected:
        raise ValueError("Incomplete ligand correspondence")
    return [positions[ids[i]] for i in range(1, size + 1)]


def _measure(mol, poses, audit):
    """Symmetry-aware heavy-atom RMSD in the receptor frame and residue contacts."""
    import numpy as np
    from rdkit import Chem

    ids = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    heavy = Chem.RemoveHs(mol)
    reference = heavy.GetConformer().GetPositions()
    if not np.array_equal(reference, mol.GetConformer().GetPositions()[ids]):
        raise ValueError("Reference ligand heavy-atom order changed")
    autos = heavy.GetSubstructMatches(heavy, useChirality=True, uniquify=False, maxMatches=10001)
    if not autos or len(autos) > 10000:
        raise ValueError("Cannot enumerate all chemical automorphisms for the reference")
    targets = [
        record
        for record in audit["effective_receptor"]["sites"].values()
        if record["type"] not in {"H", "HD", "HS"}
    ]
    receptor = np.asarray([t["xyz"] for t in targets])
    waters = set(audit["retained_waters"])

    def contacts(xyz):
        close = np.any(
            np.sum((xyz[:, None, :] - receptor[None, :, :]) ** 2, axis=2) <= 16.0, axis=0
        )
        return {t["residue"] for t, flag in zip(targets, close, strict=True) if flag}

    original = contacts(reference)
    rows = []
    for rank, pose in enumerate(poses, 1):
        xyz = np.array(_sites(pose, mol.GetNumAtoms()))[ids]
        moved = Chem.Mol(heavy)
        for idx, point in enumerate(xyz):
            moved.GetConformer().SetAtomPosition(idx, point)
        Chem.AssignStereochemistryFrom3D(moved, replaceExistingTags=True)
        if Chem.MolToSmiles(moved) != Chem.MolToSmiles(heavy):
            raise ValueError(
                f"Reconstructed pose {rank} conflicts with the template stereochemistry"
            )
        rmsd = min(
            float(np.sqrt(np.mean(np.sum((xyz[list(p)] - reference) ** 2, axis=1)))) for p in autos
        )
        after = contacts(xyz)
        rows.append(
            {
                "rank": rank,
                "heavy_rmsd_angstrom": rmsd,
                "protein_contacts_recovered": sorted((after & original) - waters),
                "water_contacts_recovered": sorted(after & original & waters),
                "new_contacts": sorted(after - original),
                "lost_contacts": sorted(original - after),
            }
        )
    return {
        "heavy_atoms": len(ids),
        "automorphisms": len(autos),
        "reference_protein_contacts": sorted(original - waters),
        "reference_water_contacts": sorted(original & waters),
        "poses": rows,
    }


def control(root, seeds, exhaustiveness):
    """Invoked by a separate CPU interpreter with Meeko, RDKit and AutoDock Vina."""
    import numpy as np
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from vina import Vina

    audit = json.loads((root / "handoff.json").read_bytes())
    receptor = root / "receptor.pdbqt"
    ligand = root / "reference.sdf"
    for role, path in (("receptor", receptor), ("reference_ligand", ligand)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != audit["artifacts"][role]:
            raise ValueError(f"Changed input to the CPU control: {role}")
    if audit["input_checks"] != "passed" or audit["converter"] != "meeko":
        raise ValueError("Use only a verified Meeko conversion")
    if version("meeko") != audit["meeko"]["version"]:
        raise ValueError("Ligand and receptor workers have different Meeko versions")
    (mol,) = Chem.SDMolSupplier(str(ligand), removeHs=False)
    if mol is None or Chem.GetFormalCharge(mol) != 0:
        raise ValueError("Expected the neutral C2P transport control")
    (setup,) = MoleculePreparation(merge_these_atom_types=()).prepare(mol)
    pdbqt, ok, error = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    if not ok:
        raise ValueError(error)
    if not np.allclose(
        _sites(pdbqt, mol.GetNumAtoms()), mol.GetConformer().GetPositions(), atol=0.000501, rtol=0
    ):
        raise ValueError("Meeko changed the input ligand coordinates")
    (root.parent / "ligand.pdbqt").write_text(pdbqt, encoding="ascii")
    results = []
    for seed in seeds:
        start = time.monotonic()
        engine = Vina(sf_name="vina", cpu=1, seed=seed, verbosity=0)
        engine.set_receptor(str(receptor))
        engine.set_ligand_from_string(pdbqt)
        engine.compute_vina_maps(
            center=audit["box"]["center_angstrom"], box_size=audit["box"]["size_angstrom"]
        )
        score = float(engine.score()[0])
        engine.dock(exhaustiveness=exhaustiveness, n_poses=9)
        data = engine.poses(n_poses=9, energy_range=3.0)
        (root.parent / f"seed-{seed}.pdbqt").write_text(data, encoding="ascii")
        models = [row for row in data.split("ENDMDL") if row.strip()]
        if not models:
            raise ValueError(f"No poses for seed {seed}")
        result = _measure(mol, models, audit)
        for row, values in zip(
            result["poses"], engine.energies(n_poses=9, energy_range=3.0), strict=True
        ):
            row["vina_score"] = float(values[0])
        result.update(seed=seed, elapsed_s=time.monotonic() - start, reference_score=score)
        results.append(result)
    return {
        "scope": "Independent CPU Vina control on a frozen receptor. Scores are not measured affinities.",
        "versions": {name: version(name) for name in ("vina", "meeko", "rdkit", "numpy")},
        "exhaustiveness": exhaustiveness,
        "cpu": 1,
        "energy_range": 3.0,
        "box": audit["box"],
        "contact_cutoff_angstrom": 4.0,
        "receptor_sha256": audit["artifacts"]["receptor"],
        "reference_sha256": audit["artifacts"]["reference_ligand"],
        "results": results,
    }


def run(root, work, seeds, exhaustiveness, *, canonical=None):
    from caddforge.core.filesystem import atomic_write_json, file_sha256
    from case_1rob import prepare

    from cadd_structure.preparation.config import DeriveConfig, HandoffConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow
    from cadd_structure.preparation.operations import DeriveWorkflow
    from cadd_structure.preparation.package import read_json
    from cadd_structure.preparation.runtime import Output

    work.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    parent = prepare(root, work / "canonical", canonical=canonical)
    package = parent.paths["prepared_package"]
    initial = file_sha256(package)
    waters = read_json(parent.paths["water_annotations"])["waters"]
    python = os.environ.get("CADD_STRUCTURE_MEEKO_PYTHON", sys.executable)
    report = {"package_sha256": initial, "cases": {}}
    for label, remove in (("hydrated", False), ("without_128", True)):
        directory = work / label
        directory.mkdir()
        edits = (
            []
            if not remove
            else [
                {
                    "water_id": "A:128",
                    "action": "remove",
                    "reason": "Paired single-site removal control",
                }
            ]
        )
        derivative = Output(directory / "derivative")
        cfg = DeriveConfig(
            bundle=package, expected_sha256=initial, purpose="docking", water_decisions=edits
        )
        DeriveWorkflow(cfg).execute(cfg, derivative)
        handoff = Output(directory / "check")
        selected = HandoffConfig(
            bundle=derivative.paths["prepared_package"],
            consumer="docking/unidock",
            receptor_net_charge=4,
            receptor_converter="meeko",
        )
        HandoffWorkflow(selected).execute(selected, handoff)
        audit = read_json(handoff.paths["handoff_report"])
        expected = set(waters) - {e["water_id"] for e in edits}
        if (
            set(audit["effective_receptor"]["retained_waters"]) != expected
            or file_sha256(package) != initial
        ):
            raise ValueError("Receptor water policy or original structure changed")
        subprocess.run(
            [
                python,
                "-I",
                str(Path(__file__).resolve()),
                "--work",
                str(directory),
                "--control",
                "--seeds",
                *map(str, seeds),
                "--exhaustiveness",
                str(exhaustiveness),
            ],
            check=True,
            timeout=7200,
        )
        data = read_json(directory / "control.json")
        report["cases"][label] = {
            "retained_waters": len(expected),
            "sites": audit["effective_receptor"]["atom_count"],
            "bonds": audit["meeko"]["bonds"],
            "input_sha256": audit["artifacts"],
            "replicates": [
                {
                    "seed": row["seed"],
                    "top_rmsd": row["poses"][0]["heavy_rmsd_angstrom"],
                    "best_sampled_rmsd": min(x["heavy_rmsd_angstrom"] for x in row["poses"]),
                    "poses": len(row["poses"]),
                    "seconds": row["elapsed_s"],
                }
                for row in data["results"]
            ],
        }
        print(label, report["cases"][label]["replicates"], flush=True)
    wet, dry = report["cases"].values()
    if wet["input_sha256"]["reference_ligand"] != dry["input_sha256"]["reference_ligand"]:
        raise ValueError("Paired controls have different ligands")
    report["elapsed_s"] = time.monotonic() - start
    atomic_write_json(work / "report.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    # The conversion worker runs with -I and has no access to sibling modules.
    if "--control" not in sys.argv[1:]:
        from case_1rob import source_options

        source_options(parser)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--control", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1729, 42, 31415])
    parser.add_argument("--exhaustiveness", type=int, default=4)
    args = parser.parse_args()
    if (
        not 1 <= args.exhaustiveness <= 128
        or len(set(args.seeds)) != len(args.seeds)
        or any(not 0 < x < 2**31 for x in args.seeds)
    ):
        parser.error("Supply distinct positive 32-bit seeds and exhaustiveness between 1 and 128")
    if args.control:
        details = control(args.work / "check", args.seeds, args.exhaustiveness)
        with (args.work / "control.json").open("x") as dest:
            json.dump(details, dest, indent=2, allow_nan=False)
    else:
        run(
            args.root,
            args.work.resolve(),
            args.seeds,
            args.exhaustiveness,
            canonical=args.canonical,
        )
