import json
import subprocess
import sys

import pytest
from caddforge.core import Job, JobStatus, RuntimeContext

from cadd_structure.preparation import runtime
from cadd_structure.preparation.config import PrepareConfig
from cadd_structure.preparation.operations import PrepareWorkflow
from cadd_structure.preparation.runtime import digest
from cadd_structure.preparation.tools import PrepareTool


def dispatched(tmp_path, pdb):
    config = PrepareConfig(
        input_path=pdb,
        run_directory=tmp_path / "submission",
        registry_path=tmp_path / "registry.sqlite",
    )
    job = PrepareWorkflow(config).prepare_job()
    remote = Job.from_metadata_dict(json.loads((job.run_directory / "metadata.json").read_text()))
    context = RuntimeContext(
        job.run_directory,
        tmp_path / "persistent",
        tmp_path / "out.log",
        tmp_path / "err.log",
        tmp_path / "scratch",
        allocated_runtime=True,
    )
    worker = PrepareConfig.model_validate_json(config.model_dump_json())
    return worker, remote, context


@pytest.mark.parametrize("tamper", ["none", "settings", "bytes", "metadata", "staging"])
def test_dispatch_input_pins(pdb, tmp_path, tamper, monkeypatch):
    config, job, context = dispatched(tmp_path, pdb)
    if tamper == "bytes":
        pdb.write_bytes(pdb.read_bytes() + b"\n")
    if tamper == "settings":
        config.ph = 4.2
    if tamper == "metadata":
        job.metadata.pop("reviewed_inputs")
    if tamper == "staging":
        original = runtime.copy_verified

        def changed(source, target):
            original(source, target)
            target.write_bytes(target.read_bytes() + b"\n")

        monkeypatch.setattr(runtime, "copy_verified", changed)
    result = PrepareWorkflow(config).run(job, context)
    if tamper == "none":
        assert result.status == JobStatus.COMPLETED
        assert all(
            port.result_path_key in result.paths
            for port in PrepareTool.output_ports
            if port.required
        )
        assert {
            key: digest(path.read_bytes()) for key, path in result.paths.items()
        } == result.extra["artifact_sha256"]
        assert all(path.is_relative_to(context.results_dir) for path in result.paths.values())
    else:
        assert result.status == JobStatus.FAILED
        assert result.paths.keys() == {"diagnostics"}
        assert not list(context.results_dir.rglob("prepared.zip"))


def test_copy_failure_in_a_referenced_table_has_no_prepared_port(pdb, tmp_path, monkeypatch):
    config, job, context = dispatched(tmp_path, pdb)
    original = runtime.copy_verified

    def changed(source, target):
        original(source, target)
        if target.name == "source_changes.csv":
            target.write_bytes(b"column\ninvalid\n")

    monkeypatch.setattr(runtime, "copy_verified", changed)
    result = PrepareWorkflow(config).run(job, context)
    assert result.status == JobStatus.FAILED and result.paths.keys() == {"diagnostics"}
    assert "Changed Workbench resource" in result.metrics["error"]
    assert not list(context.results_dir.rglob("prepared.zip"))


def test_copy_failure_publishes_no_prepared_port(pdb, tmp_path, monkeypatch):
    config, job, context = dispatched(tmp_path, pdb)
    original = runtime.copy_verified

    def interrupted(source, target):
        original(source, target)
        if target.name == "prepared.zip":
            raise OSError("simulated interrupted network filesystem copy")

    monkeypatch.setattr(runtime, "copy_verified", interrupted)
    result = PrepareWorkflow(config).run(job, context)
    assert result.status == JobStatus.FAILED
    assert result.paths.keys() == {"diagnostics"}
    assert not list(context.results_dir.rglob("prepared.zip"))
    assert not list(context.results_dir.glob(".*pending*"))
    monkeypatch.setattr(runtime, "copy_verified", original)
    assert PrepareWorkflow(config).run(job, context).status == JobStatus.COMPLETED


def test_scientific_review_fails_closed(pdb, tmp_path):
    pdb.write_text(pdb.read_text().replace("ALA", "HIS"))
    config, job, context = dispatched(tmp_path, pdb)
    result = PrepareWorkflow(config).run(job, context)
    assert result.status == JobStatus.FAILED
    assert result.metrics["outcome"] == "review_required"
    assert result.paths.keys() == {"diagnostics"}
    assert (
        json.loads(result.paths["diagnostics"].read_bytes())["issues"][0]["code"]
        == "histidine_tautomer"
    )


def test_discovery_does_not_import_engines():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from cadd_structure.preparation import tools
assert not {'torch','rdkit','openmm','propka','pdbfixer','cadd_md','cadd_fold'} & sys.modules.keys()
""",
        ],
        check=True,
    )


def test_generated_examples_are_valid(pdb):
    from cadd_structure.preparation import tools

    for name in vars(tools):
        if not name.endswith("Tool"):
            continue
        tool = getattr(tools, name)
        cls = tool.config_cls
        data = cls.example_dict()
        for key in cls.input_fields:
            if data.get(key):
                data[key] = [pdb] * len(data[key]) if isinstance(data[key], list) else pdb
        cls.model_validate(data)
        declared = {p.config_field for p in tool.input_ports}
        assert set(cls.model_fields) & set(cls.input_fields) <= declared
        assert len({p.name for p in tool.output_ports}) == len(tool.output_ports)


def test_slurm_batch_fetch_checks_each_staged_entry(tmp_path, cif, monkeypatch):
    from cadd_structure.preparation import acquisition
    from cadd_structure.preparation.acquisition import FetchWorkflow
    from cadd_structure.preparation.config import FetchConfig

    def download(url, limit):
        code = url.split("/")[-1].split(".")[0]
        return cif.read_text().replace("1XAA", code.upper()).encode(), {}

    monkeypatch.setattr(acquisition, "download", download)
    cfg = FetchConfig(
        identifier="4s0v 6tp3 6tot",
        backend="slurm",
        run_directory=tmp_path / "run",
        registry_path=tmp_path / "jobs.sqlite",
    )
    workflow = FetchWorkflow(cfg)
    submitted = workflow.prepare_job()
    worker = Job.from_metadata_dict(
        json.loads((submitted.run_directory / "metadata.json").read_bytes())
    )
    monkeypatch.setattr(acquisition, "download", lambda *args: pytest.fail("worker network access"))
    result = workflow.run(worker)
    assert result.status == JobStatus.COMPLETED
    assert result.extra["identifiers"] == ["4s0v", "6tp3", "6tot"]
    pinned = worker.metadata["pinned_downloads"]
    directory = worker.run_directory / "reviewed-source" / worker.id / "6tp3"
    (directory / pinned["6tp3"]["source"]["file"]).write_bytes(b"wrong revision")
    assert workflow.run(worker).status == JobStatus.FAILED


def test_slurm_fetch_preserves_reviewed_snapshot_without_submission_mirror(
    tmp_path, cif, monkeypatch
):
    from cadd_structure.preparation import acquisition
    from cadd_structure.preparation.acquisition import FetchWorkflow
    from cadd_structure.preparation.config import FetchConfig

    mirror = tmp_path / "mirror"
    mirror.mkdir()
    path = mirror / "1xaa.cif"
    path.write_bytes(cif.read_bytes())
    cfg = FetchConfig(
        identifier="1xaa",
        mirror_dir=mirror,
        backend="slurm",
        run_directory=tmp_path / "run",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = FetchWorkflow(cfg)
    submitted = workflow.prepare_job()
    worker = Job.from_metadata_dict(
        json.loads((submitted.run_directory / "metadata.json").read_bytes())
    )
    path.unlink()
    mirror.rmdir()
    monkeypatch.setattr(
        acquisition, "download", lambda *_: pytest.fail("Worker used external network")
    )
    result = FetchWorkflow(FetchConfig.model_validate_json(cfg.model_dump_json())).run(worker)
    assert result.status == JobStatus.COMPLETED
    assert result.paths["source"].read_bytes() == cif.read_bytes()
    root = worker.run_directory / "reviewed-source" / worker.id
    (root / worker.metadata["pinned_download"]["source"]["file"]).write_bytes(b"wrong revision")
    assert workflow.run(worker).status == JobStatus.FAILED
