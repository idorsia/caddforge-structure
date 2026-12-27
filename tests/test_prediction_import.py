"""Read the installed prediction producer's own outputs with the preparation plugin."""

import csv
import json

import pytest
from caddforge.core.job import JobStatus

from cadd_structure.manifest import SCHEMA_NAME
from cadd_structure.preparation import gui_actions
from cadd_structure.preparation.config import ImportPoseConfig, InspectConfig
from cadd_structure.preparation.operations import InspectWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.poses import ImportPoseWorkflow
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.tool import PredictTool


def _prediction(predict_config, *, assess):
    config = predict_config(qc={"run_posebusters": assess, "workers": 1})
    workflow = PredictTool.workflow_cls(config)
    result = workflow.run(workflow.prepare_job())
    assert result.status == JobStatus.COMPLETED, result.metrics
    path = result.paths["usable_pose_manifest"]
    with path.open(newline="") as handle:
        row = next(r for r in csv.DictReader(handle) if r["microstate_id"] == "acetamide_ammonium")
    return ImportPoseConfig(
        manifest_path=path,
        pose_id=row["pose_id"],
        run_directory=config.run_directory.parent / "import",
        registry_path=config.registry_path,
    )


def test_import_current_prediction_and_reopen_after_producer_is_gone(predict_config, tmp_path):
    config = _prediction(predict_config, assess=True)
    workflow = ImportPoseWorkflow(config)
    job = workflow.prepare_job()
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED, result.metrics
    job.status = result.status
    record = read_json(result.paths["source_record"])
    assert record["origin"] == record["pose"]["source"] == "structure/predict"
    assert record["pose"]["qc"]["geometry_qc"] == "assessed"
    assert record["pose"]["formal_charge"] == 1
    assert record["evidence"]["manifest"]["schema"] == SCHEMA_NAME
    counts = record["evidence"]["provenance"]["ensemble"]["engines"]["openfold3"]
    assert counts["produced_members"] == counts["expected_members"] == "2"
    fields = gui_actions.inspect_draft(job, result)
    assert fields.pop("__gui_source_job_ids") == [job.id]
    assert fields["source_kind"] == "predicted"
    summary = config.manifest_path.parent / "microstates.csv"
    with summary.open(newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    next(r for r in rows if r["microstate_id"] == "acetamide_ammonium")["expected_members"] = "3"
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=reader.fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError, match="ensemble counts"):
        workflow.prepare_job()
    config.manifest_path.parent.rename(tmp_path / "retired")
    inspection = InspectWorkflow(
        InspectConfig(
            **fields, run_directory=tmp_path / "inspect", registry_path=config.registry_path
        )
    )
    inspected_job = inspection.prepare_job()
    inspected = inspection.run(inspected_job)
    assert inspected.status == JobStatus.COMPLETED, inspected.metrics
    inspected_job.status = inspected.status
    draft = gui_actions.prepare_draft(inspected_job, inspected)
    assert draft["sdf_mode"] == "same_frame"
    assert draft["ligand_atom_map"] == record["pose"]["ligand_atom_map"]
    assert inspected.paths["cofold_ligand"].read_bytes() == result.paths["ligand_sdf"].read_bytes()


def test_unassessed_prediction_cannot_masquerade_as_assessed(predict_config):
    config = _prediction(predict_config, assess=False)
    with pytest.raises(ReviewRequired, match="qc.run_posebusters"):
        ImportPoseWorkflow(config).prepare_job()
    schema = config.manifest_path.parent / "pose_manifest.schema.json"
    data = json.loads(schema.read_text())
    data["schema"] = "unknown.pose_manifest"
    schema.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Unsupported"):
        ImportPoseWorkflow(config).prepare_job()
