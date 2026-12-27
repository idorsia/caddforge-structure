"""Separate water origin and active status, using MD's pocket reader when installed."""

from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def control(monkeypatch):
    pytest.importorskip("numpy")
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    import grand_control

    return grand_control


def test_water_partitions_are_disjoint_bijections(control):
    selection = SimpleNamespace(
        retained_water_residue_indices=[5],
        excluded_bulk_water_residue_indices=[3],
        ghost_residue_indices=[8],
        active_total_waters=2,
    )
    result = control.partition({"B:1": 8}, [3], [5], selection)
    assert result["reviewed"] == {"B:1": "inactive"}
    assert result["counts"]["pool"]["in_pocket"] == 1
    for ids in ({"B:1": 5}, {"B:1": 8, "C:1": 8}, {"B:1": 7}):
        with pytest.raises(ValueError, match="identities"):
            control.partition(ids, [3], [5], selection)
    selection.active_total_waters = 3
    with pytest.raises(ValueError, match="identities"):
        control.partition({"B:1": 8}, [3], [5], selection)
    selection.active_total_waters = 2
    selection.ghost_residue_indices = [8, 5]
    with pytest.raises(ValueError, match="identities"):
        control.partition({"B:1": 8}, [3], [5], selection)


def test_activating_a_pool_water_at_the_same_site_does_not_restore_the_original(control):
    pytest.importorskip("cadd_md.grand.pocket")
    import numpy as np

    # Geometry only. All waters intentionally share one PDB-style label.
    residues, atoms, bonds, coords = [], [], [], []
    for r, name in enumerate(["ALA", "LIG"] + ["HOH"] * 12):
        residues.append(SimpleNamespace(name=name, index=r, chain_id="C", number="1"))
        start = len(atoms)
        for symbol in "OHH" if name == "HOH" else "C":
            a = len(atoms)
            atoms.append(SimpleNamespace(index=a, residue_index=r, element=symbol))
            if symbol == "H":
                bonds.append(SimpleNamespace(atoms=(start, a)))
            coords.append([2.0 if r == 2 else 14.0 if r > 2 else 0.0, (a - start) * 0.2, 0])
    record = SimpleNamespace(
        residues=residues,
        atoms=atoms,
        bonds=bonds,
        reference_box_vectors_nm=np.eye(3) * 5,
        ligand_atom_mapping={1: 0},
    )
    inventory = {"water_indices": {"C:1": {"residue": 2, "oxygen": 2}}}
    orig = np.array(coords)
    ghosts = list(range(4, 14))
    result = control.exchange(record, orig, ghosts, inventory, "LIG")
    np.testing.assert_array_equal(orig, coords)
    assert result["initial_selection"]["reviewed"]["C:1"] == "in_pocket"
    after = result["synthetic_exchange_only"]
    assert after["reviewed"]["C:1"] == "inactive"
    assert after["counts"]["pool"] == {"in_pocket": 1, "outside": 0, "inactive": 9}
    assert after["counts"]["solvent"]["outside"] == 1
    with pytest.raises(ValueError, match="oxygen assignment"):
        control.exchange(
            record, orig, ghosts, {"water_indices": {"C:1": {"residue": 2, "oxygen": 5}}}, "LIG"
        )
    with pytest.raises(ValueError, match="overlapping"):
        control.exchange(record, orig, [2, *ghosts[1:]], inventory, "LIG")


def test_grand_export_replay_rejects_exchanged_author_water_numbers(control, pdb, tmp_path):
    import json

    pytest.importorskip("cadd_md")
    from cadd_md.protein_states import residue_key
    from cadd_md.structure_contract import read_pdb, write_pdb_subset

    from cadd_structure.preparation.formats import Projection

    source = read_pdb(pdb)
    target = tmp_path / "input_complex.pdb"
    write_pdb_subset(source, target, list(range(len(source.atoms))), preserve_box=True)
    keys = {residue_key(r): residue_key(r) for r in source.residues}
    projected = Projection(pdb.read_bytes(), {}, keys, [])
    normalized = control.normalized_projection(pdb, tmp_path, projected)
    assert normalized.residues["A:201"] != normalized.residues["A:202"]
    assert normalized.residues["A:201"].startswith("B:")
    assert projected.residues["A:201"] == "A:201"

    manifest = target.with_suffix(".identity.json")
    edited = json.loads(manifest.read_bytes())
    id1, id2 = (str(r.index) for r in source.residues if r.number in {"201", "202"})
    exports = edited["export_residues"]
    exports[id1], exports[id2] = exports[id2], exports[id1]
    manifest.write_text(json.dumps(edited))
    with pytest.raises(ValueError, match="mapping changed"):
        control.normalized_projection(pdb, tmp_path, projected)
