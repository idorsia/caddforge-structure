"""Compatibility with Fold v1, including one-based SDF and zero-based heavy-atom maps."""

import csv
import json
from pathlib import Path

import gemmi
import pytest
from caddforge.core import Job, JobStatus

from cadd_structure.preparation import gui_actions
from cadd_structure.preparation.config import (
    ImportPoseConfig,
    InspectConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.poses import ImportPoseWorkflow
from cadd_structure.preparation.runtime import Output, ReviewRequired, digest

EXAMPLES = Path(__file__).parents[1] / "examples"
ID = "ethanol__openfold3__seed7__sample1"
MEMBER = Path("poses/openfold3/ethanol") / ID


def _json(path, data):
    path.write_text(json.dumps(data))


def _csv(path, *rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _table(path):
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle))


def _library(tmp_path, change="", campaign=False):
    folder = tmp_path / "predict"
    member = folder / MEMBER
    member.mkdir(parents=True)
    (folder / "inputs").mkdir()
    structure = gemmi.read_structure(str(EXAMPLES / "peptide-ethanol.pdb"))
    structure.name = "example"
    structure[0].remove_chain("C")
    structure.remove_hydrogens()
    structure.setup_entities()
    structure.make_mmcif_document().write_file(str(member / "complex.cif"))
    structure[0].remove_chain("B")
    if change == "receptor":
        structure[0][0][0][0].pos.x += 0.01
    structure.write_pdb(str(member / "receptor.pdb"))
    authority = (EXAMPLES / "ethanol.sdf").read_text()
    library = folder / "inputs/ligands.sdf"
    library.write_text(authority.replace("Ethanol", "unrelated-record") + authority)
    properties = {
        "pose_id": ID,
        "ligand_id": "ethanol",
        "microstate_id": "ethanol",
        "engine": "openfold3",
        "seed": 7,
        "sample": 1,
    }
    sdf = authority.replace(
        "$$$$", "".join(f">  <{k}>\n{v}\n\n" for k, v in properties.items()) + "$$$$"
    )
    if change == "site":
        sdf = sdf.replace("0.9011", "0.8011")
    if change == "chemistry":
        library.write_text(library.read_text().replace("6.8163 O", "6.8163 N"))
    (member / "ligand.sdf").write_text(sdf)
    _json(
        member / "atom_map.json",
        {
            "authoritative_heavy_atom_to_predicted_atom": {
                "0": 0,
                "1": 0 if change == "mapping" else 1,
                "2": 2,
            },
            "chemistry": {"tautomer_and_protonation": "restored_from_authoritative_template"},
        },
    )
    _json(member / "confidence.json", {"engine": "openfold3", "native": {"rank": 0.3}})
    _json(
        member / "qc.json",
        {
            "qc_class": "plausible",
            "flags": ["posebusters_not_run"],
            "execution_error": "",
            "geometry_qc": "disabled",
        },
    )
    partial = change in {"partial", "partial_denied"}
    row = {
        **properties,
        "parent_id": "",
        "source": "cofold",
        "engine_version": "0.5.1",
        "qc_class": "fatal" if change == "fatal" else "plausible",
        "qc_flags": "posebusters_not_run",
        "execution_error": "",
        "ensemble_complete": int(not partial),
        "native_ranking_metric": "openfold3_rank",
        "native_ranking_score": 0.3,
        "native_confidence_file": str(MEMBER / "confidence.json"),
        "pose_file": str(MEMBER / "ligand.sdf"),
        "source_record_index": 1,
        "receptor_file": str(MEMBER / "receptor.pdb"),
        "complex_file": str(MEMBER / "complex.cif"),
        "atom_map_file": str(MEMBER / "atom_map.json"),
        "qc_file": str(MEMBER / "qc.json"),
        "authoritative_ligand_file": "inputs/ligands.sdf",
        "authoritative_record_index": 2,
    }
    files = {v: digest((folder / v).read_bytes()) for k, v in row.items() if k.endswith("_file")}
    if change == "escape":
        row["pose_file"] = "../ligand.sdf"
        files[row["pose_file"]] = "1" * 64
    _json(folder / "manifest_checksums.json", {"algorithm": "sha256", "files": files})
    _json(
        folder / "pose_manifest.schema.json",
        {
            "schema": "cadd_fold.pose_manifest",
            "version": 1,
            "record_index": "one-based",
            "columns": list(row),
        },
    )
    entry = folder / "usable_pose_manifest.csv"
    _csv(entry, row)
    _csv(
        folder / "pose_manifest.csv",
        {**row, "engine_version": "changed"} if change == "audit" else row,
    )
    asset = {"checkpoint": {"sha256": "f" * 64, "consumed": True}}
    _json(
        folder / "provenance.json",
        {
            "created_at": "2025-01-01T00:00:00+00:00",
            "allow_partial_ensemble": change == "partial",
            "reviewed_inputs": {
                "ligands": {"sha256": digest(library.read_bytes())},
                "engines": [{"engine": "openfold3", "env_pack_sha256": "a" * 64, "assets": asset}],
                "templates": [{"path": "/never/open.cif", "sha256": "b" * 64}],
                "msas": {"/elsewhere/A.a3m": "c" * 64},
            },
            "msa_chains": {"A": {"unpaired_msa": "/elsewhere/A.a3m", "paired_msa": None}},
            "msa_policy": "fail",
            "engines": [
                {
                    "engine": "openfold3",
                    "version": "0.5.1",
                    "seeds": [7],
                    "assets": asset,
                    "environment": {"test": "private-variable"},
                }
            ],
        },
    )
    hypotheses = None
    if campaign:
        root = tmp_path / "campaign"
        root.mkdir()
        hypotheses = root / "hypotheses.csv"
        aliases = {k: "../../cluster/" + v for k, v in row.items() if k.endswith("_file")}
        checks = {"../../cluster/" + k: v for k, v in files.items()}
        if change == "campaign":
            checks[aliases["receptor_file"]] = "2" * 64
        _json(root / "manifest_checksums.json", {"algorithm": "sha256", "files": checks})
        _json(
            root / "hypotheses.schema.json",
            {"schema": "cadd_fold.cofoldia_hypotheses", "version": 1, "record_index": "one-based"},
        )
        _csv(
            hypotheses,
            {
                **row,
                **aliases,
                "source": "gnina" if change == "dock" else "cofold",
                "cluster_pre_docking_id": "c1_test",
                "minimization_status": "minimized",
            },
        )
    return ImportPoseConfig(
        manifest_path=entry,
        hypotheses_path=hypotheses,
        pose_id=ID,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "run",
    )


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("fatal", "nonfatal"),
        ("escape", "published path"),
        ("audit", "audit manifest"),
        ("partial", "incomplete ensemble"),
        ("partial_denied", "incomplete ensemble"),
        ("campaign", "differs from the original"),
        ("dock", "paired original"),
    ],
)
def test_commit_point_and_campaign_selection(tmp_path, change, message):
    config = _library(tmp_path, change, campaign=True)
    if change == "partial_denied":
        config.partial_ensemble_reason = "test"
    with pytest.raises(ValueError, match=message):
        ImportPoseWorkflow(config).prepare_job()
    if change == "partial":
        config.partial_ensemble_reason = "Reviewed subset"
        assert ImportPoseWorkflow(config).prepare_job().metadata["pose_selection_sha256"]


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("receptor", "receptor and paired"),
        ("site", "predicted site"),
        ("mapping", "heavy atom mapping"),
        ("chemistry", "authoritative graph"),
    ],
)
def test_inconsistent_scientific_evidence_rejected_despite_matching_digests(
    tmp_path, change, message
):
    pytest.importorskip("rdkit")
    config = _library(tmp_path, change)
    with pytest.raises(ValueError, match=message):
        ImportPoseWorkflow(config).execute(config, Output(tmp_path / "out"))


def test_digest_and_unique_row(tmp_path):
    cfg = _library(tmp_path)
    pose = cfg.manifest_path.parent / MEMBER / "ligand.sdf"
    pose.write_bytes(b"changed")
    with pytest.raises(ValueError, match="checksum mismatch"):
        ImportPoseWorkflow(cfg).prepare_job()
    row = _table(cfg.manifest_path)
    _csv(cfg.manifest_path, row, row)
    with pytest.raises(ValueError, match="exactly one"):
        ImportPoseWorkflow(cfg).prepare_job()


def test_submitted_pair_rejects_changed_snapshot(tmp_path):
    config = _library(tmp_path)
    w = ImportPoseWorkflow(config)
    job = w.prepare_job()
    path = job.run_directory / "reviewed-poses" / job.id / "complex.cif"
    path.write_bytes(path.read_bytes() + b"\n")
    result = w.run(job)
    assert result.status == JobStatus.FAILED
    assert set(result.paths) == {"diagnostics"}


def _draft(workflow, action):
    job = workflow.prepare_job()
    job = Job.from_metadata_dict(read_json(job.run_directory / "metadata.json"))
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED, result.metrics
    job.status = result.status
    fields = action(job, result)
    assert fields.pop("__gui_source_job_ids") == [job.id]
    return fields


def test_paired_workbench_drafts_and_portable_replay(tmp_path):
    pytest.importorskip("rdkit")
    pytest.importorskip("cadd_md")
    config = _library(tmp_path, campaign=True)
    fields = _draft(ImportPoseWorkflow(config), gui_actions.inspect_draft)
    record = Path(fields["source_record"])
    assert (
        "unrelated-record" not in record.read_text()
        and "private-variable" not in record.read_text()
    )
    pose = read_json(record)["pose"]
    assert pose["coordinates"] == "original_prediction" and pose["cofoldia_selected"]
    assert pose["sequences"] == {"A": "AAA"} and pose["smiles"] == "CCO"
    assert pose["qc"]["geometry_qc"] == "disabled"
    config.manifest_path.parent.rename(tmp_path / "unavailable")
    with pytest.raises(ReviewRequired, match="predicted"):
        wrong = InspectConfig(**{**fields, "source_kind": "experimental"})
        InspectWorkflow(wrong).execute(wrong, Output(tmp_path / "wrong"))
    cfg = InspectConfig(
        **fields, registry_path=config.registry_path, run_directory=tmp_path / "inspect"
    )
    prepare = _draft(InspectWorkflow(cfg), gui_actions.prepare_draft)
    assert prepare["selection"]["reference_ligand"] == "B:1"
    assert prepare["ligand_atom_map"] == {"a17": 0, "a18": 1, "a19": 2}
    assert prepare["sdf_mode"] == "same_frame"
    prep = PrepareConfig(**prepare, complete_ligand=True)
    with pytest.raises(ReviewRequired, match="reviewed ligand atom map"):
        PrepareWorkflow(prep).execute(
            prep.model_copy(update={"ligand_atom_map": {"a17": 2}}), Output(tmp_path / "wrong")
        )
    out = Output(tmp_path / "prepared")
    out.root.mkdir()
    # Pipelines may omit the map. The verified Fold assignment is recorded explicitly.
    prep.ligand_atom_map = {}
    PrepareWorkflow(prep).execute(prep, out)
    assert (
        read_json(out.paths["configuration"])["steps"][0]["settings"]["ligand_atom_map"]
        == pose["ligand_atom_map"]
    )
    assert read_json(out.paths["ligand_graph"])["smiles"] == "CCO"
    check = ValidateConfig(bundle=out.paths["prepared_package"])
    validated = Output(tmp_path / "validated")
    ValidateWorkflow(check).execute(check, validated)
    assert (
        validated.paths["selected_source"].read_bytes() == out.paths["selected_source"].read_bytes()
    )

    # Native engine fields remain available only in the exact original.
    def b_fields(path):
        block = gemmi.cif.read_file(str(path)).sole_block()
        return block.get_mmcif_category("_atom_site.")["B_iso_or_equiv"]

    assert any(b_fields(out.paths["original"]))
    for role in ("selected_source", "prepared_mmcif"):
        assert set(b_fields(out.paths[role])) == {None}
    assert read_json(out.paths["model"])["metadata"]["prediction"]["pose"] == pose
