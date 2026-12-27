"""Restore a selected component graph without replacing its experimental pose."""

from __future__ import annotations

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import atomic_write_json, file_sha256

from .acquisition import decode, read_bytes
from .formats import project
from .model import Link, Model, Residue, Site, issue, rows
from .runtime import ReviewRequired, digest


def _ccd_pose(path: Path, residue: Residue):
    """Use CCD atom names and bonds. Do not infer connectivity from distances."""
    from rdkit import Chem

    block = gemmi.cif.read_string(decode(read_bytes(path))).sole_block()
    code = gemmi.cif.as_string(block.find_value("_chem_comp.id") or "")
    if code != residue.name:
        raise ReviewRequired(f"CCD {code} does not describe {residue.name}")
    definitions = list(rows(block, "_chem_comp_atom."))
    bonds = list(rows(block, "_chem_comp_bond."))
    by_name = {row["atom_id"]: row for row in definitions}
    if len(by_name) != len(definitions) or not by_name:
        raise ReviewRequired("Missing or duplicate CCD atom identifiers")
    heavy = {name for name, row in by_name.items() if row["type_symbol"] not in {"H", "D", "T"}}
    if heavy != {a.name for a in residue.sites if not a.hydrogen}:
        raise ReviewRequired(
            "CCD and selected component heavy atom names differ. Review the bound chemistry."
        )
    names = {}
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(residue.sites))
    conf.Set3D(True)
    for a in residue.sites:
        row = by_name.get(a.name)
        if not row or row["type_symbol"].title() != a.element or a.element in {"D", "T"}:
            raise ReviewRequired(f"CCD element or isotope conflict at {a.uid}")
        if row.get("charge") in (None, False):
            raise ReviewRequired(f"Unknown CCD charge for {a.name}")
        charge = int(row["charge"])
        if a.charge is not None and a.charge != charge:
            raise ReviewRequired(f"Formal charge conflict at {a.uid}")
        atom = Chem.Atom(a.element)
        atom.SetFormalCharge(charge)
        atom.SetNoImplicit(True)
        names[a.name] = mol.AddAtom(atom)
        conf.SetAtomPosition(names[a.name], a.xyz)
    orders = {
        "SING": Chem.BondType.SINGLE,
        "DOUB": Chem.BondType.DOUBLE,
        "TRIP": Chem.BondType.TRIPLE,
        "AROM": Chem.BondType.AROMATIC,
    }
    for row in bonds:
        a, b = row["atom_id_1"], row["atom_id_2"]
        if a not in by_name or b not in by_name:
            raise ReviewRequired("Unknown CCD bond endpoint")
        if a not in names or b not in names:
            if a not in names and b not in names:
                raise ReviewRequired("Unresolved CCD bond")
            absent, other = (a, b) if a not in names else (b, a)
            if by_name[absent]["type_symbol"] != "H" or row["value_order"] != "SING":
                raise ReviewRequired("Unsupported missing CCD atom")
            atom = mol.GetAtomWithIdx(names[other])
            atom.SetNumExplicitHs(atom.GetNumExplicitHs() + 1)
            continue
        order = orders.get(row["value_order"])
        if not order:
            raise ReviewRequired(f"Unsupported CCD bond order {row['value_order']}")
        mol.AddBond(names[a], names[b], order)
    mol.AddConformer(conf)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    if len(Chem.GetMolFrags(mol)) != 1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ReviewRequired("Reference component needs reviewed chemistry")
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    # Compare the resolved, named CCD graph in its observed coordinates.
    # RDKit's legacy atom ranks can differ from CIP sequence rules. Clear
    # those labels before requesting independent R/S assignments.
    from rdkit.Chem import rdCIPLabeler

    for atom in mol.GetAtoms():
        atom.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(mol, maxRecursiveIterations=1000000)
    conflicts = []
    for name, i in names.items():
        stereo = by_name[name].get("pdbx_stereo_config")
        atom = mol.GetAtomWithIdx(i)
        observed = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None
        if stereo in {"R", "S"} and observed != stereo:
            message = (
                f"Ligand stereochemistry disagrees with CCD at {residue.uid} {name}. "
                f"The named graph gives {observed or 'no assignment'}, expected {stereo}."
            )
            conflicts.append(
                {
                    **issue(
                        "ccd_stereo_conflict", message, [residue.uid, residue.by_name[name].uid]
                    ),
                    "atom": name,
                    "expected": stereo,
                    "observed": observed,
                }
            )
    if conflicts:
        raise ReviewRequired(conflicts[0]["message"], issues=conflicts)
    mol.SetProp("_Name", residue.name)
    mol = Chem.AddHs(mol, addCoords=True)
    _orient_generated_hydrogens(mol, bonds, names)
    return mol, {a.uid: names[a.name] for a in residue.sites}


def _orient_generated_hydrogens(mol, bonds, names):
    """A terminal imine may need an unobserved H to define its CCD E/Z state."""
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    def assign():
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        Chem.AssignStereochemistry(mol, force=True, cleanIt=True)

    assign()
    for row in bonds:
        target = row.get("pdbx_stereo_config")
        if target not in {"E", "Z"}:
            continue
        a, b = row["atom_id_1"], row["atom_id_2"]
        left, right = names[a], names[b]
        bond = mol.GetBondBetweenAtoms(left, right)
        if str(bond.GetStereo()) == "STEREO" + target:
            continue
        for center, axis in ((left, right), (right, left)):
            atom = mol.GetAtomWithIdx(center)
            adjacent = [n for n in atom.GetNeighbors() if n.GetIdx() != axis]
            if (
                atom.GetSymbol() != "N"
                or len(adjacent) != 1
                or adjacent[0].GetAtomicNum() != 1
                or adjacent[0].GetIdx() in names.values()
            ):
                continue
            reference = next(
                (
                    n.GetIdx()
                    for n in mol.GetAtomWithIdx(axis).GetNeighbors()
                    if n.GetIdx() != center and n.GetAtomicNum() > 1
                ),
                None,
            )
            if reference is None:
                continue
            # Rotate just the newly generated terminal H, never an observed substituent.
            torsion = (reference, axis, center, adjacent[0].GetIdx())
            conf = mol.GetConformer()
            angle = rdMolTransforms.GetDihedralDeg(conf, *torsion)
            rdMolTransforms.SetDihedralDeg(conf, *torsion, angle + 180)
            assign()
            break
        if str(bond.GetStereo()) != "STEREO" + target:
            raise ReviewRequired(f"Double-bond geometry disagrees with CCD at {a}–{b}")


def _same_frame(path, structure, residue, mapping):
    """Keep reviewed hydrogen geometry only for an explicit same-frame input.

    Validate the same candidate set and source lineage used by MD. A unique
    coordinate match cannot override graph or declared-map constraints.
    """
    from cadd_md.ligand_binding import bind_template
    from cadd_md.ligand_chemistry import load_authoritative_ligand

    molecule = load_authoritative_ligand(path)
    binding = bind_template(path, structure, residue.name, atom_map_path=mapping)
    conformer = molecule.GetConformer()
    matches = {}
    for atom in structure.atoms:
        candidates = [
            x.GetIdx()
            for x in molecule.GetAtoms()
            if x.GetSymbol() == atom.identity.element
            and math.dist(atom.xyz, conformer.GetAtomPosition(x.GetIdx())) <= 0.002
        ]
        if len(candidates) != 1 or candidates[0] in matches.values():
            raise ValueError("Ambiguous or missing coordinate match for a same-frame SDF")
        matches[atom.identity.index] = candidates[0]
    if (
        not any(candidate.items() <= matches.items() for candidate in binding.mappings)
        or not binding.explicit_pairs.items() <= matches.items()
    ):
        raise ValueError("Same-frame SDF conflicts with chemistry or explicit mapping")
    return molecule, {"complex_atom_mapping": matches}


def _sdf_pose(path: Path, model: Model, residue: Residue, explicit: dict[str, int], mode: str):
    """Use the same bounded mapping, protonation and stereo checks as MD minimization."""
    try:
        from cadd_md.ligand_pose import resolve_ligand
        from cadd_md.structure_contract import read_pdb
    except ImportError as exc:
        raise RuntimeError("Install caddforge-structure[md] for authoritative SDF binding") from exc
    projection = project(model, exclude=set(model.by_id) - {residue.uid})
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        ligand = root / "ligand.pdb"
        ligand.write_bytes(projection.data)
        mapping = None
        if explicit:
            if unknown := explicit.keys() - projection.serials.keys():
                raise ReviewRequired(
                    f"Explicit map addresses unknown ligand sites: {sorted(unknown)}"
                )
            mapping = root / "atom_map.json"
            atomic_write_json(
                mapping,
                {
                    "schema_version": 1,
                    "template_sha256": file_sha256(path),
                    "complex_sha256": digest(projection.data),
                    "atom_pairs": [
                        {"complex_atom_serial": projection.serials[k], "template_atom_index": v}
                        for k, v in explicit.items()
                    ],
                },
            )
        structure = read_pdb(ligand)
        try:
            if mode == "same_frame":
                molecule, evidence = _same_frame(path, structure, residue, mapping)
            else:
                molecule, evidence = resolve_ligand(
                    path, structure, residue.name, root / "binding", atom_map_path=mapping
                )
        except ValueError as exc:
            raise ReviewRequired(f"Review ligand template: {exc}") from exc
        lookup = {v: k for k, v in projection.serials.items()}
        return molecule, {
            lookup[structure.atoms[int(i)].serial]: j
            for i, j in evidence["complex_atom_mapping"].items()
        }


def _check_bonds(mol):
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    conf = mol.GetConformer()
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        length = math.dist(conf.GetAtomPosition(a.GetIdx()), conf.GetAtomPosition(b.GetIdx()))
        if (
            not 0.4
            < length
            <= 1.3 * (table.GetRcovalent(a.GetAtomicNum()) + table.GetRcovalent(b.GetAtomicNum()))
        ):
            raise ReviewRequired(f"Invalid ligand bond length at {a.GetIdx()}–{b.GetIdx()}")


def _integrate(model, residue, mol, mapping, complete, role):
    """Record graph connectivity without using proximity or modifying observed sites."""
    reverse = {i: k for k, i in mapping.items()}
    added = []
    if complete:
        count = 1
        for atom in mol.GetAtoms():
            index = atom.GetIdx()
            if index in reverse:
                continue
            if atom.GetSymbol() != "H" or atom.GetIsotope() != 0:
                raise ReviewRequired("Only unobserved ordinary ligand hydrogens may be added")
            while f"H{count}" in residue.by_name:
                count += 1
            name = f"H{count}"
            key = f"{'cofactor' if role == 'cofactor' else 'reference'}:{residue.uid}:{index}"
            residue.sites.append(
                Site(
                    uid=key,
                    origin="hydrogen",
                    record="HETATM",
                    element="H",
                    source_id=None,
                    name=name,
                    auth_name=name,
                    xyz=tuple(mol.GetConformer().GetAtomPosition(index)),
                )
            )
            mapping[key] = index
            reverse[index] = key
            added.append(key)
    present = {frozenset((e.a, e.b)) for e in model.links}
    for bond in mol.GetBonds():
        a, b = reverse.get(bond.GetBeginAtomIdx()), reverse.get(bond.GetEndAtomIdx())
        if a and b and frozenset((a, b)) not in present:
            order = None if bond.GetIsAromatic() else int(bond.GetBondTypeAsDouble())
            model.links.append(
                Link(a=a, b=b, kind="covale", source="reference_ligand", order=order)
            )
    model.history.append({"operation": role, "residue": residue.uid, "added_sites": added})
    model.integrity()


def ligand_graph(
    model: Model,
    uid: str,
    ccd: Path | None,
    template: Path | None,
    explicit: dict[str, int],
    output: Path,
    *,
    mode="template",
    complete=False,
    role="reference_ligand",
) -> dict:
    from rdkit import Chem

    r = model.by_id[uid]
    sites = {a.uid for a in r.sites}
    for e in model.links:
        if (e.a in sites) != (e.b in sites) and e.kind not in {"metalc", "hydrog", "saltbr"}:
            raise ReviewRequired(
                "A covalently bound ligand requires explicit bound-state chemistry"
            )
    if explicit and not template:
        raise ReviewRequired("An explicit SDF map needs the reference SDF")
    if not ccd and not template:
        raise ReviewRequired("Supply the selected ligand's CCD definition or authoritative SDF")
    ccd_pose = _ccd_pose(ccd, r) if ccd else None
    if template:
        mol, mapping = _sdf_pose(template, model, r, explicit, mode)
        if ccd_pose and Chem.MolToSmiles(Chem.RemoveHs(mol)) != Chem.MolToSmiles(
            Chem.RemoveHs(ccd_pose[0])
        ):
            raise ReviewRequired(
                "The CCD and authoritative SDF disagree. Resolve the chemical state before preparation."
            )
    else:
        mol, mapping = ccd_pose
    if sites != mapping.keys() or len(set(mapping.values())) != len(mapping):
        raise ReviewRequired("Ligand mapping is incomplete or ambiguous")
    for e in model.links:
        if e.a in sites and e.b in sites:
            bond = mol.GetBondBetweenAtoms(mapping[e.a], mapping[e.b])
            if not bond or (
                e.order
                and e.order > 1
                and not bond.GetIsAromatic()
                and e.order != bond.GetBondTypeAsDouble()
            ):
                raise ReviewRequired("Ligand graph contradicts experimental connectivity")
    for a in r.sites:
        atom = mol.GetAtomWithIdx(mapping[a.uid])
        if a.charge is not None and a.charge != atom.GetFormalCharge():
            raise ReviewRequired(f"Charge disagreement at {a.uid}")
        if math.dist(a.xyz, mol.GetConformer().GetAtomPosition(mapping[a.uid])) > 0.002:
            raise ReviewRequired(f"Ligand coordinate mismatch at {a.uid}")
    _check_bonds(mol)
    with Chem.SDWriter(str(output)) as writer:
        writer.write(mol)
    saved = Chem.SDMolSupplier(str(output), removeHs=False)[0]
    if saved is None or Chem.MolToSmiles(saved) != Chem.MolToSmiles(mol):
        raise ReviewRequired("Ligand graph changed during SDF export")
    _integrate(model, r, saved, mapping, complete, role)
    return {
        "residue": uid,
        "source": "sdf" if template else "ccd",
        "atom_map": mapping,
        "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
        "formal_charge": Chem.GetFormalCharge(mol),
        "unobserved_hydrogens": mol.GetNumAtoms() - len(sites),
        "sdf_only_hydrogens": mol.GetNumAtoms() - len(mapping),
        "bonds": [
            [b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType())] for b in mol.GetBonds()
        ],
        "sdf_sha256": file_sha256(output),
    }
