"""The same chemistry and predictions must reach state review and placement."""

from pathlib import Path

import pytest

from cadd_structure.preparation import gui_actions, reconstruction
from cadd_structure.preparation.config import InspectConfig, PrepareConfig, ValidateConfig
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json, digest

EXAMPLES = Path(__file__).parents[1] / "examples"


def prepared_settings(tmp_path):
    source = tmp_path / "missing.pdb"
    data = (EXAMPLES / "peptide-ethanol.pdb").read_text().splitlines()
    source.write_text(
        "\n".join(line for line in data if not line.startswith("ATOM     10 ")) + "\n"
    )
    return {
        "input_path": source,
        "source_kind": "modelled",
        "reconstruct_missing_atoms": True,
        "seed": 22,
    }


def repin(report, directory):
    changed = directory / "changed.json"
    report.pop("record_sha256")
    report["record_sha256"] = digest(canonical_json(report))
    changed.write_bytes(canonical_json(report))
    return changed


def test_original_inspection_does_not_approve_a_reconstruction(execute, tmp_path):
    settings = prepared_settings(tmp_path)
    inspected = execute(
        InspectWorkflow, InspectConfig(**{**settings, "reconstruct_missing_atoms": False})
    )
    assert "chemistry" not in read_json(inspected.paths["inspection"])
    with pytest.raises(ReviewRequired, match="stale"):
        execute(
            PrepareWorkflow,
            PrepareConfig(
                **settings, mode="interactive", inspection_path=inspected.paths["inspection"]
            ),
        )


def test_reconstruction_uses_the_exact_reviewed_sites(execute, tmp_path, monkeypatch):
    pytest.importorskip("pdbfixer")
    settings = prepared_settings(tmp_path)
    inspected = execute(InspectWorkflow, InspectConfig(**settings))
    preview = inspected.paths["inspection"]
    report = read_json(preview)
    additions = report["chemistry"]["reconstruction"]
    assert len(additions) == 1
    site = additions[0]["site"]
    assert site["uid"] == "rebuilt:A:2:CB" and site["origin"] == "reconstructed"
    changed = read_json(inspected.paths["source_comparison"])
    assert changed["counts"]["moved"] == 0
    assert changed["added_by_origin"]["reconstructed"] == 1
    added = next(r for r in changed["changes"] if r["site"] == site["uid"])
    assert added["before"] is None and added["displacement_angstrom"] is None
    index = read_json(inspected.paths["site_environments"])
    assert index["atom_parents"][site["uid"]] == "A:2"

    def forbidden(*args):
        pytest.fail("Re-generated a reviewed PDBFixer proposal")

    monkeypatch.setattr(reconstruction, "rebuild", forbidden)
    options = {**settings, "mode": "interactive", "inspection_path": preview}
    prepared = execute(PrepareWorkflow, PrepareConfig(**options))
    assert (
        read_json(prepared.paths["model"])["residues"]
        == read_json(inspected.paths["model"])["residues"]
    )
    for update in ({"seed": 7}, {"reconstruct_missing_atoms": False}):
        with pytest.raises(ReviewRequired, match="stale"):
            execute(PrepareWorkflow, PrepareConfig(**{**options, **update}))
    site["xyz"][0] += 0.001
    with pytest.raises(ReviewRequired, match="differ from the inspection"):
        execute(
            PrepareWorkflow,
            PrepareConfig(**{**options, "inspection_path": repin(report, tmp_path)}),
        )
    settings["input_path"].unlink()
    preview.unlink()
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=prepared.paths["prepared_package"]))
    assert checked.metrics["integrity"] == "passed"


def test_joint_review_without_a_predictor(tmp_path, execute):
    from .test_gui import committed

    source = EXAMPLES / "aspartate.pdb"
    groups = {"local pair": ["A:2", "A:3"]}
    job, result = committed(tmp_path, source, review_groups=groups)
    report = read_json(result.paths["inspection"])
    assert report["review_groups"] == groups and report["prediction"] is None
    assert gui_actions.site_scene(job, result, "A:3")["name"] == "ALA"
    draft = gui_actions.prepare_draft(job, result)
    draft.pop("__gui_source_job_ids")
    assert draft["review_groups"] == groups
    with pytest.raises(ReviewRequired, match="explicit state") as error:
        execute(PrepareWorkflow, PrepareConfig(**draft))
    assert error.value.issues[0]["ids"] == groups["local pair"]
    draft["residue_states"] = {"A:2": "ASP"}
    with pytest.raises(ReviewRequired, match="existing chemistry"):
        execute(PrepareWorkflow, PrepareConfig(**draft))
    draft["coupled_site_reviews"] = {"A:3": "Preserve the observed alanine neighbour."}
    prepared = execute(PrepareWorkflow, PrepareConfig(**draft))
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=prepared.paths["prepared_package"]))
    assert checked.metrics["integrity"] == "passed"
    with pytest.raises(ReviewRequired, match="stale"):
        execute(
            PrepareWorkflow, PrepareConfig(**{**draft, "review_groups": {"other": ["A:2", "A:3"]}})
        )
    with pytest.raises(ReviewRequired, match="context changed"):
        execute(
            PrepareWorkflow,
            PrepareConfig(**{**draft, "coupled_site_reviews": {"A:2": "Assigned residue"}}),
        )


def test_group_members_must_be_selected_protein_sites(pdb, execute):
    with pytest.raises(ValueError, match="Duplicate residue"):
        InspectConfig(input_path=pdb, review_groups={"pair": ["A:21", "A:21"]})
    for key in ("A:99", "A:203", "A:150"):
        with pytest.raises(ReviewRequired, match="selected protein"):
            execute(InspectWorkflow, InspectConfig(input_path=pdb, review_groups={"group": [key]}))


def test_inspected_ligand_draft_and_evidence(tmp_path, execute):
    pytest.importorskip("rdkit")
    pytest.importorskip("cadd_md")
    from .test_gui import committed

    sdf = tmp_path / "template.sdf"
    sdf.write_bytes((EXAMPLES / "ethanol.sdf").read_bytes())
    job, result = committed(
        tmp_path,
        EXAMPLES / "peptide-ethanol.pdb",
        source_kind="modelled",
        selection={"reference_ligand": "B:1"},
        ligand_sdf=sdf,
        sdf_mode="same_frame",
    )
    report = read_json(result.paths["inspection"])
    assert report["chemistry"]["ligand"] == read_json(result.paths["ligand_graph"])
    assert report["chemistry"]["ligand"]["smiles"] == "CCO"
    draft = gui_actions.prepare_draft(job, result)
    assert Path(draft["ligand_sdf"]) == result.paths["ligand_sdf"]
    assert draft["sdf_mode"] == "same_frame"
    draft.pop("__gui_source_job_ids")
    sdf.write_bytes(sdf.read_bytes() + b"\n")
    with pytest.raises(ReviewRequired, match="stale"):
        execute(PrepareWorkflow, PrepareConfig(**{**draft, "ligand_sdf": sdf}))
    prepared = execute(PrepareWorkflow, PrepareConfig(**draft))
    assert read_json(prepared.paths["ligand_graph"]) == report["chemistry"]["ligand"]
    result.paths["ligand_sdf"].write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed"):
        gui_actions.prepare_draft(job, result)


def test_changed_pka_evidence_requires_inspection(tmp_path, execute):
    pytest.importorskip("propka")
    settings = {"input_path": EXAMPLES / "aspartate.pdb", "predict_pka": True}
    inspected = execute(InspectWorkflow, InspectConfig(**settings))
    path = inspected.paths["inspection"]
    report = read_json(path)
    options = {**settings, "mode": "interactive", "inspection_path": path}
    execute(PrepareWorkflow, PrepareConfig(**options))
    report["prediction"]["groups"][0]["pka"] += 0.2
    with pytest.raises(ReviewRequired, match="pKa input"):
        execute(
            PrepareWorkflow,
            PrepareConfig(**{**options, "inspection_path": repin(report, tmp_path)}),
        )
