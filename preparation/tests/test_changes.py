"""The comparison baseline uses the exact selected model, alternate and assembly."""

import shutil

import gemmi
import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.changes import compare
from cadd_structure.preparation.config import DeriveConfig, PrepareConfig, Selection, ValidateConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.selection import select


def test_assembly_site_removal_and_regeneration_after_relocation(cif, tmp_path, execute):
    original = execute(PrepareWorkflow, PrepareConfig(input_path=cif, selection={"assembly": "1"}))
    initial = read_json(original.paths["source_comparison"])
    assert initial["counts"]["unchanged"] == 10
    assert initial["selected_sites"] == initial["current_sites"] == 10
    assert initial["changes"] == []
    child = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=original.paths["prepared_package"],
            purpose="comparison",
            water_decisions=[
                {"water_id": "AB:102@1.2", "action": "remove", "reason": "assembly control"}
            ],
        ),
    )
    changes = read_json(child.paths["source_comparison"])
    assert changes["counts"] == {
        "unchanged": 9,
        "attributes": 0,
        "moved": 0,
        "added": 0,
        "removed_water": 1,
    }
    assert changes["retained_by_origin"]["source"]["rmsd_angstrom"] == 0
    assert changes["selected_sha256"] == file_sha256(child.paths["selected_source"])
    assert changes["current_sha256"] == file_sha256(child.paths["prepared_mmcif"])
    assert changes["package_sha256"] == file_sha256(child.paths["prepared_package"])
    (water,) = changes["changes"]
    assert (water["site"], water["after"], water["displacement_angstrom"]) == (
        "a110@1.2",
        None,
        None,
    )
    assert water["before"]["xyz"] == pytest.approx([37.3, -7.2, 3.0])
    source = child.paths["selected_source"].read_bytes()
    block = gemmi.cif.read_string(source).sole_block()
    assert len(list(block.find_values("_atom_site.id"))) == 10
    view = read_json(child.paths["gui_analysis_manifest"].parent / "source_changes.json")
    assert [v["path"] for v in view["structures"]] == ["../selected_source.cif", "../prepared.cif"]
    path = tmp_path / "relocated.zip"
    shutil.copyfile(child.paths["prepared_package"], path)
    tables = {
        p.name: p.read_bytes() for p in child.paths["gui_analysis_manifest"].parent.glob("*.csv")
    }
    assert {"water_decisions.csv", "waters.csv", "states.csv", "readiness.csv"} <= tables.keys()
    shutil.rmtree(original.root)
    shutil.rmtree(child.root)
    cif.unlink()
    recovered = execute(ValidateWorkflow, ValidateConfig(bundle=path))
    assert recovered.paths["selected_source"].read_bytes() == source
    assert read_json(recovered.paths["source_comparison"]) == changes
    restored = recovered.paths["gui_analysis_manifest"].parent
    assert {p.name: p.read_bytes() for p in restored.glob("*.csv")} == tables
    for descriptor in restored.glob("*.json"):
        for item in read_json(descriptor)["structures"]:
            assert (restored / item["path"]).resolve().is_relative_to(recovered.root)
            assert (restored / item["path"]).is_file()


def test_changes_preserve_identity_and_distinguish_attributes_from_motion(pdb):
    source = load_model(pdb)
    select(source, Selection())
    after = source.model_copy(deep=True)
    after.atoms["a1"].charge = 1
    after.atoms["a2"].xyz = (1.45, 0, 0.25)
    after.atoms["a3"].name = "alias"
    report = compare(source, after)
    assert report["counts"]["moved"] == 1
    assert report["counts"]["attributes"] == 2
    assert report["retained_by_origin"]["source"]["maximum_site"] == "a2"
    after.atoms["a2"].occupancy = 0
    with pytest.raises(ValueError, match="identity or observations"):
        compare(source, after)
    after.by_id["A:21"].sites.pop(1)
    with pytest.raises(ValueError, match="disappeared"):
        compare(source, after)
    after.assembly = "other"
    with pytest.raises(ValueError, match="frames"):
        compare(source, after)


def test_lost_coordination_is_reported_and_restoration_clears_difference(pdb, execute):
    parent = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    child = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=parent.paths["prepared_package"],
            purpose="comparison",
            water_decisions=[
                {
                    "water_id": "A:203",
                    "action": "remove",
                    "reason": "sensitivity control",
                    "override_protection": True,
                }
            ],
        ),
    )
    changes = read_json(child.paths["source_comparison"])
    (link,) = changes["links_removed"]
    assert link["kind"] == "metalc" and {link["a"], link["b"]} == {"a10", "a13"}
    assert (child.paths["gui_analysis_manifest"].parent / "link_changes.csv").is_file()
    restored = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=child.paths["prepared_package"],
            purpose="comparison",
            water_decisions=[
                {"water_id": "A:203", "action": "restore", "reason": "reverse control"}
            ],
        ),
    )
    report = read_json(restored.paths["source_comparison"])
    assert not report["links_added"] and not report["links_removed"] and not report["changes"]
    assert report["current_sha256"] == report["selected_sha256"]
    assert (
        restored.paths["selected_source"].read_bytes()
        == restored.paths["prepared_mmcif"].read_bytes()
    )
    assert b"_caddforge_site.input_atom_id" in restored.paths["selected_source"].read_bytes()


def test_findings_are_stable_across_water_removal_and_restoration(pdb, execute):
    from cadd_structure.preparation.config import InspectConfig
    from cadd_structure.preparation.operations import InspectWorkflow

    # Move the selected oxygen 0.18 A from a backbone oxygen in the input.
    pdb.write_text(pdb.read_text().replace("   5.250", "   2.600"))
    inspected = execute(InspectWorkflow, InspectConfig(input_path=pdb))
    inspection = read_json(inspected.paths["inspection"])
    guide = inspection["issue_guidance"]["warning/heavy_overlap"]
    assert guide["impact"] == "Blocks checked handoffs"
    first = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))

    def find(out):
        report = read_json(out.paths["source_comparison"])
        return next(
            item for item in report["findings"]["records"] if item["code"] == "heavy_overlap"
        )

    initial = find(first)
    assert initial["status"] == "persistent" and initial["current_guidance"] == guide

    def change(parent, action):
        return execute(
            DeriveWorkflow,
            DeriveConfig(
                bundle=parent.paths["prepared_package"],
                purpose="comparison",
                water_decisions=[
                    {"water_id": "A:201", "action": action, "reason": "Paired overlap control"}
                ],
            ),
        )

    second = change(first, "remove")
    excluded = find(second)
    assert excluded["id"] == initial["id"]
    assert excluded["status"] == "water_excluded" and excluded["after"] == []
    (decision,) = excluded["evidence"]["water_decisions"]["A:201"]
    assert decision["scope"] == "comparison" and decision["reason"] == "Paired overlap control"
    assert decision["action"] == "remove" and excluded["current_guidance"] is None
    assert find(change(second, "restore")) == initial
    assert (second.paths["gui_analysis_manifest"].parent / "finding_changes.csv").is_file()


def test_disulfide_connection_is_distinct_from_a_disappearing_finding(tmp_path):
    from cadd_structure.preparation import findings
    from cadd_structure.preparation.validation import sulfur_links

    from .conftest import atom

    path = tmp_path / "cys.pdb"
    path.write_text(
        "\n".join(
            [
                atom(1, "SG", "CYS", 1, (0, 0, 0), "S"),
                atom(2, "SG", "CYS", 2, (2.05, 0, 0), "S"),
                "END",
                "",
            ]
        )
    )
    source = load_model(path)
    child = source.model_copy(deep=True)
    assert not list(sulfur_links(child, assign=True))

    def candidate():
        return next(
            row
            for row in findings.compare(source, child)["records"]
            if row["code"] == "disulfide_candidate"
        )

    match = candidate()
    assert match["status"] == "link_recorded"
    assert match["evidence"]["link"]["source"] == "geometry"
    child.links.clear()
    child.residues[1].sites[0].xyz = (5, 0, 0)
    assert candidate()["status"] == "no_longer_detected"
