"""Small synthetic monomer with one mapped pLDDT and a 1 x 1 PAE."""

from __future__ import annotations

import json

import gemmi
import pytest

from cadd_structure.preparation import acquisition
from cadd_structure.preparation.acquisition import FetchWorkflow
from cadd_structure.preparation.config import (
    FetchConfig,
    InspectConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.model import Model, load_model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.prediction import HOST
from cadd_structure.preparation.runtime import ReviewRequired, digest


@pytest.fixture
def db(cif, monkeypatch):
    code = "P00001"
    entry = "AF-P00001-F1"
    response = f"{HOST}/api/prediction/{code}"
    file = f"{HOST}/files/{entry}-model_v6.cif"
    error = f"{HOST}/files/{entry}-predicted_aligned_error_v6.json"
    metadata = [
        {
            "modelEntityId": entry,
            "latestVersion": 6,
            "chainId": "P",
            "uniprotAccession": code,
            "sequence": "G",
            "sequenceStart": 1,
            "sequenceEnd": 1,
            "cifUrl": file,
            "paeDocUrl": error,
            "globalMetricValue": 93.25,
        }
    ]
    model = (
        cif.read_text().replace("1XAA", entry).split("HETATM 110")[0]
        + """
#
_database_2.database_id AlphaFoldDB
_database_2.database_code AF-P00001-F1
_pdbx_data_usage.id 1
_pdbx_data_usage.type license
_pdbx_data_usage.name 'Synthetic test notice'
_pdbx_data_usage.url ?
_pdbx_data_usage.details 'Refer to the original fixture.'
_pdbx_audit_revision_history.major_revision 6
_pdbx_audit_revision_history.revision_date 2025-09-01
_ma_target_ref_db_details.db_accession P00001
_ma_target_ref_db_details.seq_db_align_begin 1
_ma_target_ref_db_details.seq_db_align_end 1
loop_
_ma_qa_metric.id
_ma_qa_metric.mode
_ma_qa_metric.type
1 global pLDDT
2 local pLDDT
#
_ma_qa_metric_global.model_id 1
_ma_qa_metric_global.metric_id 1
_ma_qa_metric_global.metric_value 93.25
_ma_qa_metric_local.model_id 1
_ma_qa_metric_local.metric_id 2
_ma_qa_metric_local.metric_value 93.25
_ma_qa_metric_local.label_asym_id P
_ma_qa_metric_local.label_comp_id GLY
_ma_qa_metric_local.label_seq_id 1
"""
    )
    block = gemmi.cif.read_string(model).sole_block()
    atom_b = block.find_values("_atom_site.B_iso_or_equiv")
    for i in range(len(atom_b)):
        atom_b[i] = "93.25"
    matrix = [{"predicted_aligned_error": [[0]], "max_predicted_aligned_error": 31.75}]
    data = {response: metadata, file: block.as_string().encode(), error: matrix}
    calls = []

    def download(url, limit):
        calls.append(url)
        item = data[url]
        return (item if isinstance(item, bytes) else json.dumps(item).encode()), {}

    monkeypatch.setattr(acquisition, "download", download)
    return metadata, matrix, calls


def config(**kwargs):
    return FetchConfig(identifier="p00001", provider="alphafold", include_pae=True, **kwargs)


def test_inspect_previous_download_retains_prediction_evidence(db, tmp_path):
    from cadd_structure.preparation import gui_actions

    from .test_gui import published

    job, result = published(
        FetchWorkflow(
            config(run_directory=tmp_path / "model", registry_path=tmp_path / "jobs.sqlite")
        )
    )
    (option,) = gui_actions.download_options(job, result)
    assert option["label"].startswith("P00001 · AlphaFold DB")
    draft = gui_actions.download_draft_for_inspection(job, result, 0)
    assert draft["input_path"] == option["path"]
    assert draft["source_kind"] == "predicted"
    assert draft["prediction_metadata_path"] == str(result.paths["prediction_metadata"])
    assert draft["pae_path"] == str(result.paths["predicted_error"])
    result.paths["predicted_error"].write_bytes(b"[]")
    with pytest.raises(ValueError, match="changed"):
        gui_actions.download_draft_for_inspection(job, result, 0)


def inputs(paths):
    return {
        "input_path": paths["source"],
        "source_kind": "predicted",
        "source_record": paths["source_record"],
        "prediction_metadata_path": paths["prediction_metadata"],
        "pae_path": paths["predicted_error"],
        "selection": {"assembly": "deposited"},
    }


def test_read_only_prediction_cache_keeps_evidence_together(db, tmp_path, execute):
    _, _, calls = db
    shared = tmp_path / "shared"
    local = tmp_path / "local"
    original = execute(FetchWorkflow, config(cache_dir=shared))
    cfg = config(shared_cache_dir=shared, cache_dir=local, offline=True)
    replay = execute(FetchWorkflow, cfg)
    assert replay.metrics["origin"] == "shared_cache"
    for role in ("prediction_metadata", "predicted_error", "source"):
        assert replay.paths[role].read_bytes() == original.paths[role].read_bytes()
    assert not local.exists() and len(calls) == 3
    # A partial overlay must never borrow a different generation's PAE.
    execute(FetchWorkflow, config(cache_dir=local))
    data = read_json(original.paths["source_record"])
    (local / "objects" / data["prediction_files"]["predicted_error"]["sha256"]).unlink()
    with pytest.raises(FileNotFoundError):
        execute(FetchWorkflow, cfg)
    assert len(calls) == 6


def test_prediction_cache_and_portable_replay(tmp_path, execute, db):
    _, _, calls = db
    cache = tmp_path / "cache"
    fetched = execute(FetchWorkflow, config(cache_dir=cache))
    assert fetched.metrics["origin"] == "alphafold"
    assert len(calls) == 3
    source = fetched.paths["source"]
    offline = execute(
        FetchWorkflow,
        config(offline=True, cache_dir=cache, expected_sha256=digest(source.read_bytes())),
    )
    assert offline.metrics["origin"] == "cache" and len(calls) == 3
    with pytest.raises(ReviewRequired, match="source_kind"):
        load_model(source)
    settings = inputs(offline.paths)
    inspection = execute(InspectWorkflow, InspectConfig(**settings))
    model = Model.model_validate_json(inspection.paths["model"].read_bytes())
    assert model.by_id["AB:72:A"].source_plddt == 93.25
    assert all(a.b_iso is None for a in model.atoms.values())
    assert (inspection.root / "views/confidence.csv").is_file()
    report = read_json(inspection.paths["inspection"])
    assert report["model_confidence"]["pae"]["size"] == 1
    assert report["model_confidence"]["model_version"] == 6
    prepared = execute(
        PrepareWorkflow,
        PrepareConfig(
            **settings, mode="interactive", inspection_path=inspection.paths["inspection"]
        ),
    )
    v = read_json(prepared.paths["validation_report"])
    assert v["readiness"]["experimental"]["status"] == "inapplicable"
    assert v["model_confidence"]["global_plddt"] == 93.25
    usage = v["model_confidence"]["data_usage"]
    assert usage[0]["name"] == "Synthetic test notice"
    block = gemmi.cif.read(str(prepared.paths["prepared_mmcif"])).sole_block()
    notices = block.get_mmcif_category("_caddforge_source_notice.")
    assert notices["entry"] == ["AF-P00001-F1"] and notices["role"] == ["template"]
    assert notices["name"] == ["Synthetic test notice"] and notices["url"] == [None]
    assert (
        prepared.paths["predicted_error"].read_bytes()
        == fetched.paths["predicted_error"].read_bytes()
    )
    validation = execute(
        ValidateWorkflow, ValidateConfig(bundle=prepared.paths["prepared_package"])
    )
    assert validation.metrics["integrity"] == "passed"
    assert len(calls) == 3
    with pytest.raises(ValueError, match="experimental structure"):
        PrepareConfig(**settings, validation_path=source)
    settings["pae_path"].write_bytes(b"[]")
    with pytest.raises(ValueError, match="aligned error"):
        execute(InspectWorkflow, InspectConfig(**settings))
    object_id = report["model_confidence"]["prediction_files"]["prediction_metadata"]["sha256"]
    (cache / "objects" / object_id).write_text("[]")
    with pytest.raises(ReviewRequired):
        execute(FetchWorkflow, config(offline=True, cache_dir=cache))


@pytest.mark.parametrize(
    "case",
    [
        "different_target",
        "wrong_version",
        "bad_location",
        "sequence",
        "shape",
        "nonfinite",
        "confidence",
        "conflicting_id",
    ],
)
def test_prediction_evidence_must_match_exactly(case, db, execute):
    metadata, matrix, calls = db
    if case == "different_target":
        metadata[0]["uniprotAccession"] = "P12345"
    if case == "wrong_version":
        metadata[0]["latestVersion"] = 5
    if case == "bad_location":
        metadata[0]["cifUrl"] = "https://example.org/not-a-coordinate"
    if case == "sequence":
        metadata[0]["sequence"] = "W"
    if case == "shape":
        matrix[0]["predicted_aligned_error"] = [[0, 0]]
    if case == "nonfinite":
        matrix[0]["predicted_aligned_error"] = [[float("nan")]]
    if case == "confidence":
        metadata[0]["globalMetricValue"] = 42
    if case == "conflicting_id":
        metadata[0]["entryId"] = "AF-P12345-F1"
    with pytest.raises(ValueError):
        execute(FetchWorkflow, config())
    assert all(url.startswith(HOST + "/") for url in calls)


def test_require_explicit_fragment_choice(db, execute):
    metadata, _, calls = db
    metadata.append({**metadata[0], "modelEntityId": "AF-P00001-F2"})
    with pytest.raises(ReviewRequired, match="prediction_id"):
        execute(FetchWorkflow, config())
    assert len(calls) == 1
    selected = execute(FetchWorkflow, config(prediction_id="AF-P00001-F1"))
    assert read_json(selected.paths["source_record"])["model_entity"] == "AF-P00001-F1"
    with pytest.raises(ValueError):
        config(prediction_id="AF-P99999-F1")


def test_cluster_worker_reuses_pinned_prediction(tmp_path, db):
    _, _, calls = db
    cfg = config(
        backend="slurm", run_directory=tmp_path / "run", registry_path=tmp_path / "registry.db"
    )
    workflow = FetchWorkflow(cfg)
    job = workflow.prepare_job()
    assert len(calls) == 3
    result = workflow.run(job)
    assert result.metrics["origin"] == "submission_host"
    assert len(calls) == 3
    assert result.paths["predicted_error"].is_file()


def test_metric_review_binds_both_files_and_both_scores(db, execute, tmp_path):
    metadata, _, _ = db
    metadata[0]["globalMetricValue"] = 93.23
    with pytest.raises(ReviewRequired) as blocked:
        execute(FetchWorkflow, config())
    (issue,) = blocked.value.issues
    assert issue["code"] == "confidence_discrepancy"
    assert issue["mean_local_plddt"] == 93.25
    reviewed = issue["confidence_review"]
    assert reviewed["model_plddt"] == 93.25 and reviewed["api_plddt"] == 93.23
    with pytest.raises(ValueError, match="coordinate SHA"):
        config(confidence_review=reviewed)
    pinned = {"confidence_review": reviewed, "expected_sha256": issue["expected_sha256"]}
    cache = tmp_path / "review-cache"
    fetch = execute(FetchWorkflow, config(**pinned, cache_dir=cache))
    record = read_json(fetch.paths["source_record"])
    assert record["confidence_review"] == reviewed
    replay = execute(FetchWorkflow, config(**pinned, cache_dir=cache, offline=True))
    ins = execute(InspectWorkflow, InspectConfig(**inputs(replay.paths)))
    assert read_json(ins.paths["inspection"])["model_confidence"]["confidence_review"] == reviewed
    assert "93.23,93.25" in (ins.root / "views/confidence_review.csv").read_text()
    with pytest.raises(ValueError, match="Offline miss"):
        execute(FetchWorkflow, config(cache_dir=cache, offline=True))
    for key, val in [("metadata_sha256", "0" * 64), ("api_plddt", 33.2), ("model_plddt", 94.2)]:
        with pytest.raises(ReviewRequired):
            execute(
                FetchWorkflow,
                config(
                    expected_sha256=issue["expected_sha256"],
                    confidence_review={**reviewed, key: val},
                ),
            )
    metadata[0]["description"] = "Different metadata"
    with pytest.raises(ReviewRequired):
        execute(FetchWorkflow, config(**pinned))
