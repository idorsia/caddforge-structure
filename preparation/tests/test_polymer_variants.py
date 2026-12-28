"""A single polymer position must never contain two simultaneous chemical identities."""

import json

import pytest

from cadd_structure.preparation.config import InspectConfig, PrepareConfig, ValidateConfig
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.runtime import ReviewRequired

from .conftest import atom


def variant_pdb(second="B"):
    lines = []
    for component, alt in [("GLY", "A"), ("ALA", second)]:
        coords = [
            ("N", (0, 0, 0)),
            ("CA", (1.45, 0, 0)),
            ("C", (2, 1.43, 0)),
            ("O", (1.45, 2.42, 0)),
        ]
        if component == "ALA":
            coords.append(("CB", (2, -0.52, -1.33)))
        for name, xyz in coords:
            lines.append(atom(len(lines) + 1, name, component, 21, xyz, name[0], alt=alt, occ=0.5))
    return "\n".join([*lines, "TER", "END", ""])


def inspect(execute, path, selection=None):
    out = execute(InspectWorkflow, InspectConfig(input_path=path, selection=selection or {}))
    return out.paths["inspection"], json.loads(out.paths["inspection"].read_text())


def test_review_one_observed_identity_and_its_conformation(tmp_path, execute):
    path = tmp_path / "variant.pdb"
    path.write_text(variant_pdb())
    old, report = inspect(execute, path)
    (group,) = report["selection_choices"]["polymer_variants"]
    assert group["resolvable"]
    assert any(i["code"] == "polymer_variant" for i in report["issues"])
    assert not {
        "altloc_choice",
        "altloc_overlap",
        "chain_break",
        "heavy_overlap",
        "chirality_outlier",
    }.intersection(i["code"] for i in report["issues"])
    gly, ala = (row["uid"] for row in group["members"])
    reasons = {ala: "Keep the labelled Gly backbone in hypothesis 1"}
    selected = {"exclude": reasons, "alternatives": {gly: "A"}}
    # Resolving the two ordinary altloc controls separately cannot legitimize both.
    for choice in ({}, {"alternatives": {gly: "A", ala: "B"}}):
        with pytest.raises(ReviewRequired, match="one chemical identity"):
            execute(PrepareWorkflow, PrepareConfig(input_path=path, selection=choice))
    with pytest.raises(ReviewRequired, match="excluding all variants"):
        execute(
            PrepareWorkflow,
            PrepareConfig(input_path=path, selection={"exclude": {gly: "a", ala: "b"}}),
        )
    with pytest.raises(ReviewRequired, match="coherent"):
        execute(PrepareWorkflow, PrepareConfig(input_path=path, selection={"exclude": reasons}))
    with pytest.raises(ValueError, match="excluded residue"):
        execute(
            PrepareWorkflow,
            PrepareConfig(input_path=path, selection={**selected, "alternatives": {ala: "B"}}),
        )
    reviewed, revision = inspect(execute, path, selected)
    assert revision["selection_choices"]["polymer_variants"] == [group]
    assert [r["uid"] for r in revision["residues"]] == [gly]
    assert not any(i["code"] == "polymer_variant" for i in revision["issues"])
    with pytest.raises(ReviewRequired, match="Inspection is stale"):
        execute(
            PrepareWorkflow,
            PrepareConfig(
                input_path=path, selection=selected, mode="interactive", inspection_path=old
            ),
        )
    interactive = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=path, selection=selected, mode="interactive", inspection_path=reviewed
        ),
    )
    quick = execute(PrepareWorkflow, PrepareConfig(input_path=path, selection=selected))
    assert (
        quick.paths["prepared_mmcif"].read_bytes()
        == interactive.paths["prepared_mmcif"].read_bytes()
    )
    result = json.loads(quick.paths["model"].read_text())
    assert [s["source_id"] for s in result["residues"][0]["sites"]] == ["1", "2", "3", "4"]
    selection = next(row for row in result["history"] if row["operation"] == "selection")
    assert selection["excluded"] == reasons
    assert selection["discarded_sites"] == ["a5", "a6", "a7", "a8", "a9"]
    execute(ValidateWorkflow, ValidateConfig(bundle=interactive.paths["prepared_package"]))


@pytest.mark.parametrize("second", ["A", ""])
def test_unlabelled_or_overlapping_variants_require_source_review(tmp_path, execute, second):
    path = tmp_path / "ambiguous.pdb"
    path.write_text(variant_pdb(second))
    _, report = inspect(execute, path)
    (group,) = report["selection_choices"]["polymer_variants"]
    assert not group["resolvable"]
    assert any(i["code"] == "ambiguous_polymer_position" for i in report["issues"])
    with pytest.raises(ReviewRequired, match="Conflicting polymer records"):
        execute(PrepareWorkflow, PrepareConfig(input_path=path))
    with pytest.raises(ReviewRequired, match="protected"):
        inspect(execute, path, {"exclude": {group["members"][0]["uid"]: "Discard"}})


def test_alternate_residues_require_independent_choices_per_assembly_instance(cif, execute):
    raw = cif.read_text().splitlines()
    first = next(i for i, line in enumerate(raw) if line.startswith("ATOM 100"))
    gly = [line.replace(" . GLY", " A GLY") for line in raw[first : first + 4]]
    ala = [
        line.replace("ATOM 1", "ATOM 2").replace(" A GLY", " B ALA").replace("72 GLY", "72 ALA")
        for line in gly
    ]
    ala.append("ATOM 210 C CB B ALA P 1 1 A 3.05 1.48 1.67 0.5 14 72 ALA AB CB 1")
    cif.write_text("\n".join([*raw[:first], *gly, *ala, *raw[first + 4 :], ""]))
    _, report = inspect(execute, cif, {"assembly": "1"})
    first_group, second_group = report["selection_choices"]["polymer_variants"]
    assert first_group["chain"] != second_group["chain"]
    one, two = ([r["uid"] for r in g["members"]] for g in [first_group, second_group])
    plan = {"assembly": "1", "alternatives": {one[0]: "A"}, "exclude": {one[1]: "Retain Gly"}}
    with pytest.raises(ReviewRequired, match="one chemical identity"):
        execute(PrepareWorkflow, PrepareConfig(input_path=cif, selection=plan))
    plan["alternatives"][two[1]] = "B"
    plan["exclude"][two[0]] = "Retain Ala in the other copy"
    result = execute(PrepareWorkflow, PrepareConfig(input_path=cif, selection=plan))
    residues = json.loads(result.paths["model"].read_text())["residues"]
    assert {r["uid"] for r in residues if r["kind"] == "protein"} == {one[0], two[1]}
    assert result.metrics["waters"] == 2
