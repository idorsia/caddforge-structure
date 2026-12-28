"""Isolated Meeko adapter. Work on the already repaired receptor only."""

import json
import math
from importlib.metadata import version
from pathlib import Path


def convert(data):
    from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer, ResidueChemTemplates
    from rdkit import Chem

    templates = ResidueChemTemplates.create_from_defaults()
    supported = templates.residue_templates.keys() | templates.ambiguous.keys()
    source = {}
    for line in data.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        # Meeko can fetch CCD templates for unknown names. This workflow
        # only permits built-in templates, even on a networked worker.
        name = line[17:20].strip()
        if name not in supported:
            raise ValueError(f"No local Meeko template for {name}")
        rid = f"{line[21]}:{int(line[22:26])}{line[26].strip()}"
        key = (rid, line[12:16].strip())
        if key in source:
            raise ValueError(f"Duplicate Meeko input site {key}")
        source[key] = int(line[6:11])
    polymer = Polymer.from_pdb_string(
        data,
        chem_templates=templates,
        mk_prep=MoleculePreparation(merge_these_atom_types=(), charge_model="gasteiger"),
        allow_bad_res=False,
    )
    residues = polymer.get_valid_monomers()
    if set(residues) != {rid for rid, name in source}:
        raise ValueError("Meeko changed the residue inventory")

    def site(rid, idx):
        atom = residues[rid].raw_rdkit_mol.GetAtomWithIdx(idx)
        name = atom.GetPDBResidueInfo().GetName().strip()
        return source[rid, name], name

    bonds = []
    atoms = {}
    for rid, monomer in residues.items():
        raw = monomer.raw_rdkit_mol
        mol = monomer.rdkit_mol
        mapping = monomer.mapidx_to_raw
        if set(mapping) != set(range(mol.GetNumAtoms())) or sorted(mapping.values()) != list(
            range(raw.GetNumAtoms())
        ):
            raise ValueError(f"A complete, bijective template assignment is required at {rid}")
        for bond in mol.GetBonds():
            bonds.append(
                [
                    site(rid, mapping[idx])[0]
                    for idx in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
                ]
            )
        for i, atom in enumerate(monomer.molsetup.atoms):
            if atom.is_ignore:  # local padding is excluded
                continue
            idx = mapping[monomer.molsetup_mapidx[i]]
            serial, original = site(rid, idx)
            if (
                serial in atoms
                or math.dist(atom.coord, raw.GetConformer().GetAtomPosition(idx)) > 1e-6
            ):
                raise ValueError(f"Ambiguous or moved Meeko site at {rid} {original}")
            atoms[serial] = {
                "template": monomer.residue_template_key,
                "name": atom.pdbinfo.name,
                "type": atom.atom_type,
                "charge": float(atom.charge),
                "formal": Chem.GetFormalCharge(mol),
            }
            # Retain input labels for symmetric atoms and HOH via the actual
            # template-to-raw map. No positional matching or atom reordering.
            atom.pdbinfo = atom.pdbinfo._replace(name=original)
    if set(atoms) != set(source.values()):
        raise ValueError("Meeko lost or merged sites")
    for (left, right), pairs in polymer.bonds.items():
        bonds.extend([site(left, i)[0], site(right, j)[0]] for i, j in pairs)
    pdbqt, flex = PDBQTWriterLegacy.write_from_polymer(polymer)
    if flex:
        raise ValueError("Flexible PDBQT is outside the rigid receptor contract")
    return pdbqt, {
        "meeko": version("meeko"),
        "rdkit": version("rdkit"),
        "atoms": atoms,
        "bonds": bonds,
    }


if __name__ == "__main__":
    if version("meeko") != "0.9.0":
        raise RuntimeError("The receptor adapter requires Meeko 0.9.0")
    output, evidence = convert(Path("input.pdb").read_text(encoding="ascii"))
    Path("rigid.pdbqt").write_text(output, encoding="ascii")
    Path("binding.json").write_text(json.dumps(evidence, allow_nan=False), encoding="utf-8")
