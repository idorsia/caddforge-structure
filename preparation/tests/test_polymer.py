"""Sequence coordinates, terminal omissions and ligand-adjacent gaps."""

import pytest

from cadd_structure.preparation.config import InspectConfig, PrepareConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.polymer import context
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.validation import chain_issues


def test_author_numbering_does_not_create_a_gap(pdb):
    pdb.write_text(pdb.read_text().replace("A  22B", "A  95B"))
    model = load_model(pdb)
    assert "A:95:B" in model.by_id
    assert not list(chain_issues(model))


def test_source_remarks_do_not_become_terminal_chemistry(pdb, execute):
    pdb.write_text(
        "REMARK 465     ARG A    20\nREMARK 470     ALA  A  22B   CB\n" + pdb.read_text()
    )
    row = context(load_model(pdb))["chains"][0]
    assert len(row["unresolved_annotations"]) == 1
    assert row["annotations"][0]["number"] == "20"
    assert row["annotations"][1]["atom"] == "CB"
    assert row["annotations"][1]["matches"] == ["A:22:B"]
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    assert (
        "unresolved_sequence_annotation"
        in read_json(prepared.paths["validation_report"])["readiness"]["md"]["reasons"]
    )


def test_internal_gaps_have_anchors_and_never_fill_silently(cif, execute):
    extra = "ATOM 201 N N . GLY P 1 4 ? 4.4 3.4 3 1 14 73 GLY AB N 1\nATOM 202 C CA . GLY P 1 4 ? 5.7 2 3 1 15 73 GLY AB CA 1\nATOM 203 C C . GLY P 1 4 ? 6 1 3 1 15 73 GLY AB C 1\nATOM 204 O O . GLY P 1 4 ? 6 0 3 1 15 73 GLY AB O 1\nHETATM 205 C C1 . LIG L 3 . ? 2.5 2 6 1 22 120 LIG AB C1 1"
    cif.write_text(
        cif.read_text()
        .replace("1 1 GLY\n", "1 1 GLY\n1 2 TRP\n1 3 ALA\n1 4 GLY\n1 5 TYR\n")
        .replace("HETATM 110", extra + "\nHETATM 110")
    )
    choices = {"assembly": "deposited", "reference_ligand": "AB:120"}
    preview = execute(InspectWorkflow, InspectConfig(input_path=cif, selection=choices))
    row = read_json(preview.paths["inspection"])["polymer_context"]["chains"][0]
    internal, end = row["gaps"]
    assert internal["kind"] == "internal"
    assert [p["components"] for p in internal["positions"]] == [["TRP"], ["ALA"]]
    assert internal["left"] == "AB:72:A" and internal["right"] == "AB:73"
    assert internal["anchor_distance_to_reference_angstrom"] == 3
    assert end["kind"] == "end" and end["right"] is None
    assert (preview.root / "views" / "gaps.csv").is_file()
    prepared = execute(
        PrepareWorkflow, PrepareConfig(input_path=cif, selection={"assembly": "deposited"})
    )
    result = read_json(prepared.paths["validation_report"])
    assert result["inventory"]["atoms"] == 10
    assert result["readiness"]["structural"]["status"] == "blocked"
    assert "sequence_gap" in result["readiness"]["md"]["reasons"]
    pytest.importorskip("cadd_md")
    with pytest.raises(ReviewRequired, match="unobserved residues"):
        execute(
            PrepareWorkflow,
            PrepareConfig(
                input_path=cif,
                selection={"assembly": "deposited"},
                hydrogen_placement="md",
                termini_policy="charged",
            ),
        )
