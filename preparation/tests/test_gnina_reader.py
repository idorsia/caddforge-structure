"""Offline checks for the GNINA transport control. No external process required."""

from pathlib import Path

import pytest


@pytest.fixture
def diagnostic(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    import gnina

    return gnina


def test_engine_output_cannot_hide_water_loss_or_coordinate_changes(diagnostic):
    original = {
        ("A", 12, "HID", "HD1"): ("H", (1, 2, 3)),
        ("A", 130, "HOH", "O"): ("O", (2, 3, 4)),
        ("A", 130, "HOH", "H1"): ("H", (2, 3, 5)),
    }
    emitted = dict(original)
    del emitted["A", 130, "HOH", "H1"]
    assert diagnostic.engine_receptor(original, emitted) == {
        "sites": 2,
        "missing_explicit_hydrogens": 1,
        "water_oxygens": 1,
        "hid12_protons": ["HD1"],
    }
    del emitted["A", 130, "HOH", "O"]
    with pytest.raises(ValueError, match="heavy"):
        diagnostic.engine_receptor(original, emitted)
    emitted["A", 130, "HOH", "O"] = ("O", (2, 3.002, 4))
    with pytest.raises(ValueError, match="heavy"):
        diagnostic.engine_receptor(original, emitted)


def test_pose_comparison_respects_attached_hydrogens_and_symmetry(diagnostic):
    chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import AllChem

    m = chem.AddHs(chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(m, randomSeed=1) == 0
    pose = chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    assert diagnostic.ligand_changes(m, pose)["maximum_hydrogen_displacement_angstrom"] == 0
    heavy = chem.RemoveHs(pose)
    inventory = diagnostic.ligand_changes(m, heavy)
    assert inventory["maximum_hydrogen_displacement_angstrom"] is None
    assert inventory["missing_explicit_hydrogens"] == 6
    conf = pose.GetConformer()
    methyl = [
        a.GetIdx()
        for a in pose.GetAtoms()
        if a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetTotalNumHs(includeNeighbors=True) == 3
    ]
    (hydroxyl,) = [
        a.GetIdx()
        for a in pose.GetAtoms()
        if a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetAtomicNum() == 8
    ]

    def exchange(i, j):
        left, right = conf.GetAtomPosition(i), conf.GetAtomPosition(j)
        conf.SetAtomPosition(i, right)
        conf.SetAtomPosition(j, left)

    exchange(methyl[0], methyl[1])
    assert diagnostic.ligand_changes(m, pose)["moved_hydrogens_over_0.001_angstrom"] == 0
    exchange(methyl[0], hydroxyl)
    assert diagnostic.ligand_changes(m, pose)["moved_hydrogens_over_0.001_angstrom"] >= 2
    conf.SetAtomPosition(pose.GetNumAtoms() - 1, (0, 4, 1))
    with pytest.raises(ValueError, match="positions"):
        diagnostic.ligand_changes(m, pose)
    with pytest.raises(ValueError, match="chemistry"):
        diagnostic.ligand_changes(m, chem.MolFromSmiles("CCN"))
