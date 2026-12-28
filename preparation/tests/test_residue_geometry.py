"""The lightweight protein inventory also checks the connectivity of proposed sites."""

from pathlib import Path

import pytest

from cadd_structure.preparation import md, reconstruction
from cadd_structure.preparation.model import Site, load_model
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.validation import (
    STANDARD_BONDS,
    STANDARD_HEAVY,
    residue_geometry,
    validation,
)

FIXTURE = Path(__file__).parents[1] / "examples/aspartate.pdb"


def test_graphs_match_openmm_standard_heavy_bonds():
    app = pytest.importorskip("openmm.app")
    assert len(STANDARD_HEAVY) == 20
    for name, names in STANDARD_HEAVY.items():
        topology = app.Topology()
        residue = topology.addResidue(name, topology.addChain())
        for atom in sorted(names):
            topology.addAtom(atom, app.Element.getBySymbol(atom[0]), residue)
        topology.createStandardBonds()
        actual = {frozenset((a.name, b.name)) for a, b in topology.bonds()}
        assert actual == {frozenset(pair) for pair in STANDARD_BONDS[name]}, name
        assert set().union(*actual) == names


def missing_group():
    model = load_model(FIXTURE)
    res = model.by_id["A:2"]
    removed = []
    for name in ("CG", "OD1", "OD2"):
        old = res.by_name[name]
        res.sites.remove(old)
        site = Site(
            uid=f"rebuilt:A:2:{name}",
            name=name,
            auth_name=name,
            element=old.element,
            source_id=None,
            xyz=old.xyz,
            origin="reconstructed",
        )
        removed.append({"residue": res.uid, "site": site.model_dump(mode="json")})
    return model, removed


def test_reconstruction_cannot_commit_a_gross_overlap_beyond_minimum_separation():
    model, proposed = missing_group()
    child = model.model_copy(deep=True)
    reconstruction.accept(child, proposed, 19)
    x, y, z = child.by_id["A:2"].by_name["OD2"].xyz
    # The former 1.7 Å absolute check alone misses this C-O overlap.
    for target in (model, child):
        target.by_id["A:1"].by_name["CB"].xyz = (x - 1.74, y, z)
    before = model.model_dump()
    for verify in (
        lambda: reconstruction.accept(model, proposed, 19),
        lambda: reconstruction.replay(model, child, 19),
    ):
        with pytest.raises(ReviewRequired, match="OD2.*CB") as error:
            verify()
        (clash,) = error.value.issues
        assert clash["code"] == "reconstruction_overlap"
        assert "rebuilt:A:2:OD2" in clash["ids"]
        assert model.model_dump() == before


def test_detached_group_blocked_at_commit_and_replay():
    model, proposed = missing_group()
    child = model.model_copy(deep=True)
    reconstruction.accept(child, proposed, 19)
    assert not list(residue_geometry(child.by_id["A:2"]))
    # Each reconstructed atom is still near at least one other reconstructed
    # atom. Only the specific CB–CG attachment to the observed branch is gone.
    for row in proposed:
        row["site"]["xyz"][0] += 12.0
        child.atoms[row["site"]["uid"]].xyz = tuple(row["site"]["xyz"])
    before = model.model_dump()
    for verify in (
        lambda: reconstruction.accept(model, proposed, 19),
        lambda: reconstruction.replay(model, child, 19),
    ):
        with pytest.raises(ReviewRequired, match="connectivity") as error:
            verify()
        assert [r["code"] for r in error.value.issues] == ["standard_bond_length"]
        assert error.value.issues[0]["ids"] == [
            "A:2",
            model.by_id["A:2"].by_name["CB"].uid,
            "rebuilt:A:2:CG",
        ]
        assert model.model_dump() == before


def test_incorrect_element_at_anchor_prevents_additions():
    model, proposed = missing_group()
    model.by_id["A:2"].by_name["CB"].element = "S"
    with pytest.raises(ReviewRequired, match="anchors") as error:
        reconstruction.accept(model, proposed, 19)
    assert error.value.issues[0]["code"] == "standard_atom_element"


def test_grossly_distorted_branch_reaches_validation_and_blocks_md():
    model = load_model(FIXTURE)
    model.by_id["A:2"].by_name["OD2"].xyz = (20.0, 20.0, 20.0)
    report = validation(model)
    assert any(row["code"] == "standard_bond_length" for row in report["issues"])
    pytest.importorskip("cadd_md")
    with pytest.raises(ReviewRequired, match="connectivity"):
        md._preflight(model)
