"""Measure 1ROB hydrogen and atom identity before and after native GNINA score-only runs.

An engineering diagnostic. Do not use the engine output as a prepared model.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import math
from importlib.metadata import version
from pathlib import Path

from caddforge.core.filesystem import atomic_write_json, file_sha256

from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.pdbqt import ELEMENTS


def _heavy_mapping(reference, pose):
    from rdkit import Chem

    heavy = [Chem.RemoveHs(m) for m in (reference, pose)]
    if Chem.MolToSmiles(heavy[0]) != Chem.MolToSmiles(heavy[1]):
        raise ValueError("Ligand chemistry or stereo changed")
    maps = heavy[1].GetSubstructMatches(
        heavy[0], uniquify=False, useChirality=True, maxMatches=1001
    )
    if not maps or len(maps) > 1000:
        raise ValueError("Unsupported heavy atom symmetry")
    source, target = [m.GetConformer() for m in heavy]

    def distance(idx):
        return max(
            math.dist(source.GetAtomPosition(i), target.GetAtomPosition(j))
            for i, j in enumerate(idx)
        )

    best = min(maps, key=distance)
    if distance(best) > 0.0001:
        raise ValueError("Score-only changed heavy atom positions")
    # RDKit RemoveHs preserves relative heavy atom order. Recover the
    # original indices so explicit hydrogens never move between parents.
    a, b = [
        [atom.GetIdx() for atom in m.GetAtoms() if atom.GetAtomicNum() > 1]
        for m in (reference, pose)
    ]
    return {i: b[j] for i, j in zip(a, best, strict=True)}, distance(best)


def ligand_changes(reference, pose):
    """Compare in the input frame. Only permute hydrogens on the same mapped atom."""
    parents, heavy_max = _heavy_mapping(reference, pose)
    distances, lost = [], 0

    def hydrogens(mol, i):
        return [
            mol.GetConformer().GetAtomPosition(a.GetIdx())
            for a in mol.GetAtomWithIdx(i).GetNeighbors()
            if a.GetAtomicNum() == 1
        ]

    for i, j in parents.items():
        source, target = hydrogens(reference, i), hydrogens(pose, j)
        if len(target) > len(source) or len(source) > 4:
            raise ValueError("New proton or unexpected hydrogen inventory in pose")
        lost += len(source) - len(target)
        candidates = (
            [math.dist(p, q) for p, q in zip(order, target, strict=True)]
            for order in itertools.permutations(source, len(target))
        )
        distances.extend(min(candidates, key=lambda row: sum(d * d for d in row)))
    if (
        len(parents) + len(distances) != pose.GetNumAtoms()
        or pose.GetNumAtoms() + lost != reference.GetNumAtoms()
    ):
        raise ValueError("Unmapped hydrogen in ligand")
    return {
        "sites": pose.GetNumAtoms(),
        "missing_explicit_hydrogens": lost,
        "maximum_heavy_displacement_angstrom": heavy_max,
        "moved_hydrogens_over_0.001_angstrom": sum(d > 0.001 for d in distances),
        "maximum_hydrogen_displacement_angstrom": max(distances, default=None),
    }


def _records(path, *, pdbqt=False):
    records = {}
    for line in path.read_text(encoding="ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        key = (line[21], int(line[22:26]), line[17:20].strip(), line[12:16].strip())
        if key in records or line[16].strip() or line[26].strip():
            raise ValueError("Ambiguous 1ROB atom label")
        element = ELEMENTS[line.split()[-1]] if pdbqt else line[76:78].strip()
        position = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        if not all(map(math.isfinite, position)):
            raise ValueError("Invalid coordinate")
        records[key] = (element, position)
    if not records:
        raise ValueError("Empty receptor")
    return records


def engine_receptor(expected, emitted):
    """Check the receptor exported by GNINA, separately from the reconstructed receptor."""
    missing = expected.keys() - emitted.keys()
    if any(expected.get(k) != row for k, row in emitted.items()) or any(
        expected[k][0] != "H" for k in missing
    ):
        raise ValueError("Changed or missing heavy site or changed explicit atom")
    return {
        "sites": len(emitted),
        "water_oxygens": sum(key[2] == "HOH" and value[0] == "O" for key, value in emitted.items()),
        "missing_explicit_hydrogens": len(missing),
        "hid12_protons": sorted(
            key[3]
            for key, value in emitted.items()
            if key[:3] == ("A", 12, "HID") and value[0] == "H"
        ),
    }


def _manifest(folder):
    with (folder / "pose_manifest.csv").open(newline="", encoding="utf-8") as handle:
        (row,) = csv.DictReader(handle)
    if (
        row["scene_error"]
        or row["coordinate_frame"] != "docking_coordinates"
        or row["source_record_index"] != "1"
    ):
        raise ValueError("Expected a single paired pose in the docking frame")
    paths = {}
    for key in ("pose_file", "receptor_file", "complex_file"):
        if row[key]:
            source = Path(row[key]).resolve()
            if not source.is_relative_to(folder) or not source.is_file():
                raise ValueError("Unpublished pose or receptor")
            paths[key] = source
    return paths


def _check_complex(path, expected, mol):
    pairs = _records(path)
    for key, row in expected.items():
        if pairs.pop(key, None) != row:
            raise ValueError("Reconstructed complex changed a receptor site")
    if len(pairs) != mol.GetNumAtoms():
        raise ValueError("Complex ligand atom count changed")
    # Docking's paired PDB uses L:1 and the SDF atom order (one-based).
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        symbol = atom.GetSymbol()
        actual, position = pairs[("L", 1, "C2P", f"{symbol}{i + 1}")]
        if actual != symbol or any(
            abs(a - b) > 0.00056
            for a, b in zip(mol.GetConformer().GetAtomPosition(i), position, strict=True)
        ):
            raise ValueError("Rebuilt ligand PDB differs from its SDF")


def _molecule(path):
    from rdkit import Chem

    (mol,) = Chem.SDMolSupplier(str(path), removeHs=False)
    if not mol:
        raise ValueError("Unreadable ligand")
    return mol


def measure(directory, expected, reference, *, flexible):
    results = directory / "results"
    paths = _manifest(results)
    if _records(paths["receptor_file"]) != expected:
        raise ValueError("Published receptor differs from the reviewed score-only input")
    raw = results / "docked_out" / "C2P_out.sdf"
    if not flexible and (raw != paths["pose_file"] or "complex_file" in paths):
        raise ValueError("Unexpected rigid pose output")
    summary = {
        "engine_ligand": ligand_changes(reference, _molecule(raw)),
        "published_receptor_sites": len(expected),
        "pose_manifest_files": {k: file_sha256(v) for k, v in paths.items()},
    }
    if flexible:
        emitted = _records(results / "flex_receptor_out" / "C2P_flex.pdbqt", pdbqt=True)
        summary["engine_receptor"] = engine_receptor(expected, emitted)
        rebuilt = _molecule(paths["pose_file"])
        _check_complex(paths["complex_file"], expected, rebuilt)
        summary["rebuilt_ligand"] = ligand_changes(reference, rebuilt)
    return summary


def score(child, executable, work, *, flexible):
    from cadd_docking.gnina.workflow import GninaConfig, GninaWorkflow
    from caddforge.core import JobStatus

    receptor = child.paths["receptor"]
    ligand = child.paths["reference_ligand"]
    final_key = read_json(child.paths["projections"])["receptor"]["residue_keys"]["A:12"]
    expected = _records(receptor)
    if final_key != "A:12" or ("A", 12, "HID", "HD1") not in expected:
        raise ValueError("Reviewed HID12 did not reach the projected receptor")
    cfg = GninaConfig(
        gnina_executable=str(executable),
        backend="local",
        run_directory=work,
        registry_path=work.parent / "registry.db",
        receptor_path=receptor,
        ligand_path=ligand,
        autobox_ligand_path=ligand,
        scoring="vina",
        cnn_scoring="none",
        no_gpu=True,
        score_only=True,
        add_hydrogens="off",
        seed=1729,
        cpu=1,
        flexres=[final_key] if flexible else [],
        extra_gnina_args=["--stripH", "off"] + (["--full_flex_output"] if flexible else []),
        flexible_complex_ligand_resname="C2P",
    )
    reader = GninaWorkflow(cfg)
    result = reader.run(reader.prepare_job())
    if result.status != JobStatus.COMPLETED or result.metrics["ligands_failed"] != 0:
        raise ValueError(f"GNINA failed in {work}")
    for role in ("receptor", "reference_ligand"):
        if child.manifest.files[role].sha256 != file_sha256(child.paths[role]):
            raise ValueError("A reader input changed")
    return measure(work, expected, _molecule(ligand), flexible=flexible)


def run(args):
    from case_1rob import prepare
    from transport import redocking_inputs

    binary = args.gnina.resolve()
    if file_sha256(binary) != args.gnina_sha256:
        raise ValueError("Check the trusted GNINA executable and digest")
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    parent = prepare(None, root / "canonical", canonical=args.canonical)
    _, children = redocking_inputs(parent, args.docking, root / "paired")
    info = {
        "gnina_sha256": args.gnina_sha256,
        "canonical_sha256": parent.metrics["package_sha256"],
        "versions": {key: version(key) for key in ("caddforge-docking", "rdkit")},
        "scope": "Score-only PDB input and published output diagnostic. Engine internal typing, scoring and suitability for reuse are unverified.",
        "cases": {},
    }
    for label, child in children.items():
        directory = root / label
        directory.mkdir()
        info["cases"][label] = {
            "derivative_sha256": child.sha256,
            "rigid": score(child, binary, directory / "rigid", flexible=False),
            "flexible": score(child, binary, directory / "flexible", flexible=True),
        }
    atomic_write_json(root / "report.json", info)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", nargs=2, required=True, metavar=("PACKAGE", "SHA256"))
    parser.add_argument("--docking", type=Path, required=True, help="Paired redocking output")
    parser.add_argument("--gnina", type=Path, required=True, help="Trusted GNINA binary")
    parser.add_argument("--gnina-sha256", required=True)
    parser.add_argument("--work", type=Path, required=True, help="New output directory")
    run(parser.parse_args())
