"""Measure what the iDockYa reader infers from the two 1ROB receptor projections.

Read existing paired outputs. Never submit docking or export an approved input.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from importlib.metadata import version
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory


def correspondence(expected, observed):
    """Unique element/position match. Neither converter promises stable atom order."""

    # Match in the original frame. Allow only printed PDB rounding and
    # single precision storage. Do not fit or choose the best of several frames.
    def cell(xyz):
        return tuple(math.floor(1000 * value) for value in xyz)

    grid = defaultdict(list)
    for uid, (element, coords) in expected.items():
        grid[element, cell(coords)].append((uid, coords))
    ids = []
    for element, coords in observed:
        neighbours = product(*(range(v - 1, v + 2) for v in cell(coords)))
        matches = [
            uid
            for key in neighbours
            for uid, source in grid.get((element, key), ())
            if all(abs(a - b) <= 0.00051 for a, b in zip(source, coords, strict=True))
        ]
        if len(matches) != 1:
            raise ValueError("Changed or ambiguous atom position or element")
        ids.append(matches[0])
    if len(ids) != len(expected) or set(ids) != set(expected):
        raise ValueError("Incomplete or repeated atom in reader")
    return ids


def comparison(ids, parents, bonds, charges, expected_edges, expected_charge):
    edges = [frozenset((ids[i], ids[j])) for i, j in bonds]
    if len(set(edges)) != len(edges) or set(edges) != expected_edges:
        raise ValueError("Reader changed connectivity")
    observed = Counter()
    for uid, value in zip(ids, charges, strict=True):
        observed[parents[uid]] += int(value)
    if set(observed) != set(expected_charge):
        raise ValueError("Unexpected residue inventory")
    return {
        "atoms": len(ids),
        "bonds": len(edges),
        "charge": sum(observed.values()),
        "charge_differences": {
            key: {"expected": reference, "observed": observed[key]}
            for key, reference in expected_charge.items()
            if observed[key] != reference
        },
    }


def reader(pyocl, block, reference, parents, edges, charges, *, ligand=None):
    from rdkit import Chem

    from cadd_structure.preparation.integrity import check_molecule

    mol = Chem.MolFromMolBlock(block, sanitize=ligand is not None, removeHs=False)
    if mol is None:
        raise ValueError("The reader generated an unreadable molecule")
    if ligand:
        check_molecule(*ligand, mol)
    ids = correspondence(
        reference,
        [
            (a.GetAtomicNum(), mol.GetConformer().GetAtomPosition(a.GetIdx()))
            for a in mol.GetAtoms()
        ],
    )
    intermediate = comparison(
        ids,
        parents,
        [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()],
        [a.GetFormalCharge() for a in mol.GetAtoms()],
        edges,
        charges,
    )

    parsed = pyocl.convert.mol_to_stereo_molecule(block)
    raw = parsed.get_instance()
    raw.ensureHelperArrays(raw.cHelperCIP)
    atoms = range(raw.getAllAtoms())
    # OpenChemLib rotates the whole input by 180 degrees around X.
    mapped = correspondence(
        reference,
        [
            (raw.getAtomicNo(i), (raw.getAtomX(i), -raw.getAtomY(i), -raw.getAtomZ(i)))
            for i in atoms
        ],
    )
    inventory = comparison(
        mapped,
        parents,
        [(raw.getBondAtom(0, j), raw.getBondAtom(1, j)) for j in range(raw.getAllBonds())],
        [raw.getAtomCharge(i) for i in atoms],
        edges,
        charges,
    )
    implied = {
        mapped[i]: int(raw.getImplicitHydrogens(i))
        for i in range(raw.getAtoms())
        if raw.getImplicitHydrogens(i)
    }
    result = {
        "mol_block": intermediate,
        "openchemlib": inventory,
        "implicit_hydrogens": sum(implied.values()),
        "implicit_by_site": implied,
        "reordered_sites": sum(a != b for a, b in zip(ids, mapped, strict=True)),
    }
    if ligand:
        # This is a copy via the pose writer. It cannot certify the graph
        # used by the engine. Record its hydrogen policy separately.
        back = pyocl.convert.stereo_molecule_to_rdkit(parsed)
        result["return_to_rdkit"] = {
            "atoms": back.GetNumAtoms(),
            "same_isomeric_smiles": Chem.MolToSmiles(Chem.RemoveHs(back)) == ligand[1]["smiles"],
            "charge": Chem.GetFormalCharge(back),
        }
    return result


def control(child):
    import gemmi
    from cadd_docking.idockya.workflow import IDockYaConfig, IDockYaWorkflow
    from openmm import app

    from cadd_structure.preparation import md, simulation
    from cadd_structure.preparation.integrity import verify
    from cadd_structure.preparation.package import read_json

    model, _, decisions, graph, _ = verify(child)
    receptor, ligand = (child.paths[role] for role in ("receptor", "reference_ligand"))
    projection = read_json(child.paths["projections"])["receptor"]
    pdb = app.PDBFile(str(receptor))
    field = app.ForceField(*md.FORCE_FIELDS)
    topo = simulation.audit(
        pdb, md.legacy_model(model, decisions), projection, md.FORCE_FIELDS, field=field
    )
    ids = {i: uid for uid, i in topo["atom_indices"].items()}
    parents = {uid: r.uid for uid, r in model.parents.items()}
    sites = {uid: (gemmi.Element(a.element).atomic_number, a.xyz) for uid, a in model.atoms.items()}
    charges = {}
    for group, template in zip(
        pdb.topology.residues(), field.getMatchingTemplates(pdb.topology), strict=True
    ):
        value = math.fsum(a.parameters["charge"] for a in template.atoms)
        if abs(value - round(value)) > 0.001:
            raise ValueError("Ambiguous reference charge")
        charges[parents[ids[next(group.atoms()).index]]] = round(value)
    if sum(charges.values()) != 4:
        raise ValueError("Unexpected 1ROB charge reference")
    edges = {frozenset((ids[a.index], ids[b.index])) for a, b in pdb.topology.bonds()}
    template = {i: uid for uid, i in graph["atom_map"].items()}
    ligand_edges = {frozenset((template[a], template[b])) for a, b, _ in graph["bonds"]}
    cfg = IDockYaConfig(
        receptor_path=receptor,
        native_ligand_path=ligand,
        ligand_path=ligand,
        num_workers=1,
    )
    workflow = IDockYaWorkflow(cfg)
    pyocl = workflow._load_pyocl()
    return {
        "derivative_sha256": child.sha256,
        "water_ids": sorted(topo["water_oxygen_indices"]),
        "receptor_charge_reference": sum(charges.values()),
        "receptor": reader(
            pyocl,
            workflow._single_moltext_from_path(receptor),
            {uid: sites[uid] for uid in ids.values()},
            parents,
            edges,
            charges,
        ),
        "reference_ligand": reader(
            pyocl,
            workflow._single_moltext_from_path(ligand),
            {uid: sites[uid] for uid in template.values()},
            parents,
            ligand_edges,
            {graph["residue"]: graph["formal_charge"]},
            ligand=(model, graph),
        ),
    }


def run(canonical, docking, root):
    from case_1rob import prepare
    from transport import redocking_inputs

    parent = prepare(None, root / "canonical", canonical=canonical)
    _, children = redocking_inputs(parent, docking, root / "paired")
    report = {
        "canonical_sha256": parent.metrics["package_sha256"],
        "versions": {
            key: version(key) for key in ("caddforge-docking", "pyocl-idor", "rdkit", "openmm")
        },
        "scope": "Reader diagnostic only. No receptor bond-order verification, engine setup or scoring.",
        "cases": {},
    }
    for name, child in children.items():
        report["cases"][name] = control(child)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", nargs=2, required=True, metavar=("PACKAGE", "SHA256"))
    parser.add_argument("--docking", type=Path, required=True, help="Paired redocking output")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        print(json.dumps(run(args.canonical, args.docking, Path(tmp)), indent=2, allow_nan=False))
