"""Explicit alternatives share the same observed coordinates and reviewed context."""

import json
from pathlib import Path

import pytest
from caddforge.core.artifacts import iter_manifest_paths
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import (
    DeriveConfig,
    Hypothesis,
    MicrostatesConfig,
    PrepareConfig,
)
from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.microstates import MicrostatesWorkflow
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json, unpack
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json, digest

HIS = Path(__file__).parents[1] / "examples" / "histidine.pdb"
EPSILON = {
    "name": "epsilon",
    "reason": "Alternative neutral tautomer",
    "residue_states": {"A:2": "HIE"},
}
CATION = {
    "name": "cation",
    "reason": "Both ring nitrogens protonated",
    "residue_states": {"A:2": "HIP"},
}


def prepare(execute, **kwargs):
    return execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=HIS, source_kind="modelled", residue_states={"A:2": "HID"}, **kwargs
        ),
    ).paths["prepared_package"]


def test_portable_siblings_and_later_derivative(execute, tmp_path):
    parent = prepare(execute)
    original = file_sha256(parent)
    cfg = MicrostatesConfig(bundle=parent, hypotheses=[EPSILON, CATION])
    out = execute(MicrostatesWorkflow, cfg)
    report = read_json(out.paths["microstate_report"])
    assert report.pop("record_sha256") == digest(canonical_json(report))
    assert report["water_ids"] == ["B:1"]
    assert report["manifest_sha256"] == file_sha256(out.paths["members_manifest"])
    assert [m["delta_side_chain_charge"] for m in report["members"]] == [0, 0, 1]
    assert len({m["microstate_sha256"] for m in report["members"]}) == 3
    members = list(iter_manifest_paths(out.paths["members_manifest"], "package"))
    assert len(members) == 3 and file_sha256(members[0]) == file_sha256(parent) == original
    for i, (member, state) in enumerate(zip(members, ["HID", "HIE", "HIP"], strict=True)):
        bundle = unpack(member, tmp_path / f"verify{i}", report["members"][i]["package_sha256"])
        model, plan, assignments, _, _ = verify(bundle)
        assert assignments["A:2"]["state"] == state
        assert bundle.manifest.microstate_sha256 == report["members"][i]["microstate_sha256"]
        assert model.by_id["B:1"].kind == "water"
        if i:
            assert plan["microstate"]["context_sha256"] == report["context_sha256"]
            assert plan["microstate"]["reference_package_sha256"] == original
            assert plan["microstate"]["hypothesis"]["name"] == report["members"][i]["name"]
    derived = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=members[1],
            purpose="docking",
            water_decisions=[
                {"water_id": "B:1", "action": "remove", "reason": "Diagnostic receptor"}
            ],
        ),
    )
    model, _, decisions, _, _ = verify(
        unpack(derived.paths["prepared_package"], tmp_path / "child", None)
    )
    assert decisions["A:2"]["state"] == "HIE" and "B:1" in model.removed_waters


def test_hypothesis_validation_and_duplicate_chemistry(execute):
    parent = prepare(execute)
    for hypotheses in [
        [EPSILON, {**EPSILON, "name": "alias"}],
        [{**EPSILON, "residue_states": {"A:2": "HID"}}],
    ]:
        with pytest.raises(ReviewRequired, match="duplicates"):
            execute(MicrostatesWorkflow, MicrostatesConfig(bundle=parent, hypotheses=hypotheses))
    with pytest.raises(ValueError, match="distinct"):
        MicrostatesConfig(bundle=parent, hypotheses=[EPSILON, {**CATION, "name": "EPSILON"}])
    with pytest.raises(ValueError, match="oxygen"):
        Hypothesis(name="delta", reason="Coupled pair", residue_states={"A:2": "ASH"})
    with pytest.raises(ValueError, match="canonical"):
        child = execute(DeriveWorkflow, DeriveConfig(bundle=parent, purpose="md"))
        execute(
            MicrostatesWorkflow,
            MicrostatesConfig(bundle=child.paths["prepared_package"], hypotheses=[EPSILON]),
        )


def test_explicit_source_tautomer_is_still_protected(tmp_path, execute):
    source = tmp_path / "named.pdb"
    source.write_text(HIS.read_text().replace(" HIS ", " HID "))
    parent = execute(PrepareWorkflow, PrepareConfig(input_path=source)).paths["prepared_package"]
    with pytest.raises(ReviewRequired, match="Contradictory"):
        execute(MicrostatesWorkflow, MicrostatesConfig(bundle=parent, hypotheses=[EPSILON]))


@pytest.mark.parametrize("damage", ["assignments", "context", "reference"])
def test_resealed_incompatible_variant_cannot_be_verified(damage, tmp_path, execute):
    from .test_preparation import repackage

    out = execute(
        MicrostatesWorkflow, MicrostatesConfig(bundle=prepare(execute), hypotheses=[EPSILON])
    )

    def corrupt(files, manifest):
        entry = manifest["files"]["configuration"]
        plan = json.loads(files[entry["path"]])
        branch = plan["microstate"]
        if damage == "assignments":
            branch["hypothesis"]["residue_states"]["A:2"] = "HIP"
        elif damage == "reference":
            branch["reference_assignments"]["A:2"] = "HIP"
        else:
            branch["context_sha256"] = "0" * 64
        raw = canonical_json(plan)
        manifest["plan_sha256"] = digest(raw)
        entry.update(size=len(raw), sha256=digest(raw))
        files[entry["path"]] = raw

    path = tmp_path / "corrupt.zip"
    repackage(out.paths["member_1"], path, corrupt)
    with pytest.raises(ValueError, match="assignments|context|shared heavy"):
        verify(unpack(path, tmp_path / "invalid", None))


def test_md_rebuilds_the_selected_state_and_water_hydrogens(execute, tmp_path):
    pytest.importorskip("cadd_md")
    parent = prepare(
        execute, hydrogen_placement="md", complete_waters=True, termini_policy="charged"
    )
    out = execute(
        MicrostatesWorkflow, MicrostatesConfig(bundle=parent, hypotheses=[EPSILON, CATION])
    )
    for i, expected in enumerate([{"HD1"}, {"HE2"}, {"HD1", "HE2"}]):
        key = f"member_{i}" if i else "reference_package"
        b = unpack(out.paths[key], tmp_path / f"member-{i}", None)
        model, _, _, _, _ = verify(b)
        assert model.by_id["A:2"].by_name.keys() & {"HD1", "HE2"} == expected
        assert len(model.by_id["B:1"].sites) == 3
        paired = read_json(b.paths["complex_protein_states"])
        assert paired["source_sha256"] == file_sha256(b.paths["repair_effective_input"])
        assert paired["output_sha256"] == file_sha256(b.paths["complex"])


@pytest.mark.parametrize("place", [False, True])
def test_neutral_acid_positions_are_distinct_native_sites(execute, tmp_path, place):
    if place:
        pytest.importorskip("cadd_md")
    parent = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=HIS.with_name("aspartate.pdb"),
            source_kind="modelled",
            hydrogen_placement="md" if place else "none",
            termini_policy="charged" if place else "preserve",
        ),
    )
    cfg = MicrostatesConfig(
        bundle=parent.paths["prepared_package"],
        hypotheses=[
            Hypothesis(
                name=oxygen,
                reason="Check oxygen mapping",
                residue_states={"A:2": "ASH"},
                acid_proton_sites={"A:2": oxygen},
            )
            for oxygen in ["OD1", "OD2"]
        ],
    )
    out = execute(MicrostatesWorkflow, cfg)
    report = read_json(out.paths["microstate_report"])
    assert len({m["microstate_sha256"] for m in report["members"]}) == 3
    for i, oxygen in enumerate(["OD1", "OD2"], 1):
        branch = unpack(out.paths[f"member_{i}"], tmp_path / oxygen, None)
        model, _, decisions, _, _ = verify(branch)
        uid = model.by_id["A:2"].by_name[oxygen].uid
        assert decisions["A:2"]["atom_ids"] == [uid]
        assert report["members"][i]["changes"][0]["sites"] == [uid]
        if place:
            from cadd_structure.preparation.model import load_model

            legacy = load_model(branch.paths["complex"])
            assert legacy.by_id["A:2"].by_name["OD2"].xyz == model.atoms[uid].xyz
