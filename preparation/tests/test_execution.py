"""Run Structure through Core's actual file-only worker without a cluster or a network."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from caddforge.core import JobStatus
from caddforge.core.backends.slurm import SlurmBackend
from caddforge.core.execution import load_result_for_job
from caddforge.core.filesystem import file_sha256
from caddforge.core.job_registry import get_job

from cadd_structure.preparation.acquisition import FetchWorkflow
from cadd_structure.preparation.config import (
    FetchConfig,
    InspectConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json


@pytest.fixture
def dispatch(tmp_path):
    registry = tmp_path / "registry.sqlite"
    backend = SlurmBackend(runs_root=tmp_path, registry_path=registry)

    def run(workflow, config_cls, *, before_run=None, expect=JobStatus.COMPLETED, **settings):
        name = workflow.tool_name
        run_dir = tmp_path / "runs" / name
        scratch = tmp_path / "node" / name
        scratch.mkdir(parents=True)
        config = config_cls(
            **settings, backend="slurm", run_directory=run_dir, registry_path=registry
        )
        worker = workflow(config)
        job = worker.prepare_job()
        payload = run_dir / "payload.pkl"
        backend._write_payload(payload, job, worker.run)
        assert config.registry_path == registry
        if before_run:
            before_run()
        env = os.environ.copy()
        env.pop("SLURM_ARRAY_JOB_ID", None)
        env.pop("SLURM_ARRAY_TASK_ID", None)
        env.update(SLURM_TMPDIR=str(scratch), SLURM_JOB_ID="900006", SLURM_CPUS_PER_TASK="1")
        env["PYTHONPATH"] = os.pathsep.join(
            [str(Path(__file__).resolve().parents[2] / "src"), env.get("PYTHONPATH", "")]
        )
        cmd = [
            sys.executable,
            "-m",
            "caddforge.core.backends.slurm_runner",
            "--payload",
            str(payload),
        ]
        result = subprocess.run(
            cmd, cwd=scratch, env=env, capture_output=True, text=True, timeout=90, check=False
        )
        published = load_result_for_job(job)
        assert published and published.status == expect, result.stderr[-1600:]
        assert (result.returncode == 0) == (expect == JobStatus.COMPLETED)
        assert get_job(job.id, registry_path=registry).status == JobStatus.PENDING
        assert all(
            p.is_file() and (run_dir / "results") in p.parents for p in published.paths.values()
        )
        assert not list(scratch.glob("structure-*"))
        if expect == JobStatus.COMPLETED:
            # Core appends its own result_record after publishing the scientific files.
            assert (
                read_json(published.paths["result_record"])["status"] == JobStatus.COMPLETED.value
            )
            assert published.extra["artifact_sha256"] == {
                k: file_sha256(p) for k, p in published.paths.items() if k != "result_record"
            }
        return published

    return run


def test_worker_mirror_shutdown_and_independent_package(tmp_path, cif, dispatch):
    mirror = tmp_path / "mirror"
    mirror.mkdir()
    source = mirror / "1xaa.cif"
    shutil.copyfile(cif, source)
    original = file_sha256(source)
    fetch = dispatch(
        FetchWorkflow,
        FetchConfig,
        identifier="1xaa",
        mirror_dir=mirror,
        offline=True,
        before_run=lambda: mirror.rename(tmp_path / "offline"),
    )
    assert file_sha256(fetch.paths["source"]) == original
    inputs = {
        "input_path": fetch.paths["source"],
        "source_record": fetch.paths["source_record"],
        "selection": {"assembly": "1"},
    }
    checked = dispatch(InspectWorkflow, InspectConfig, **inputs)
    prepared = dispatch(
        PrepareWorkflow,
        PrepareConfig,
        **inputs,
        mode="interactive",
        inspection_path=checked.paths["inspection"],
    )
    assert prepared.metrics["waters"] == 2
    retained = tmp_path / "relocated.zip"
    shutil.copyfile(prepared.paths["prepared_package"], retained)
    (tmp_path / "runs").rename(tmp_path / "prior-worker")
    result = dispatch(
        ValidateWorkflow,
        ValidateConfig,
        bundle=retained,
        expected_sha256=prepared.metrics["package_sha256"],
        retain_for_reuse=True,
    )
    assert result.metrics["integrity"] == "passed"
    assert result.metrics["waters"] == 2
    assert file_sha256(result.paths["prepared_package"]) == prepared.metrics["package_sha256"]
    assert file_sha256(result.paths["prepared_manifest"]) == prepared.metrics["manifest_sha256"]


def test_worker_rejects_post_submission_edit(pdb, dispatch):
    failed = dispatch(
        PrepareWorkflow,
        PrepareConfig,
        input_path=pdb,
        expect=JobStatus.FAILED,
        before_run=lambda: pdb.write_bytes(pdb.read_bytes() + b"\n"),
    )
    assert set(failed.paths) == {"diagnostics", "result_record"}
    assert "changed" in read_json(failed.paths["diagnostics"])["message"]


def test_pipeline_resume_after_transient_publication_failure(tmp_path, monkeypatch):
    """Recover the shipped pipeline. No successful scientific stage may be repeated."""
    import time
    from importlib.metadata import entry_points

    import yaml
    from caddforge.core.job_resume import plan_job_resume, resume_recorded_job
    from caddforge.pipeline import PipelineRunConfig, PipelineWorkflow

    folder = Path(__file__).resolve().parent
    examples = folder.parent / "examples"
    settings = yaml.safe_load((examples / "local.yaml").read_bytes())
    stages = settings["pipeline"]["stages"]
    # Core quarantines every provider of a duplicate tool ID. Give the simulated
    # outage a private test ID so the installed derivative can handle restoration.
    next(stage for stage in stages if stage["id"] == "derivative")["tool"] = "structure/test-derive"
    stages[0]["config"]["input_path"] = str(examples / stages[0]["config"]["input_path"])
    outage = tmp_path / "outage"
    outage.write_text("test interruption")
    monkeypatch.setenv("CADD_STRUCTURE_TEST_OUTAGE", str(outage))
    monkeypatch.syspath_prepend(str(folder))
    monkeypatch.setenv(
        "PYTHONPATH",
        os.pathsep.join([str(folder.parents[1] / "src"), str(folder), os.getenv("PYTHONPATH", "")]),
    )
    installed = {entry.value for entry in entry_points(group="caddforge.tools")}
    dev = ["structure_copy_fault:FaultInjectionTool"]
    for name in ("Fetch", "Inspect", "Prepare", "Validate", "Derive"):
        target = f"cadd_structure.preparation.tools:{name}Tool"
        if target not in installed:
            dev.append(target)
    monkeypatch.setenv("CADD_FORGE_DEV_PLUGINS", ",".join(dev))
    root = tmp_path / "runs"
    registry = tmp_path / "registry.sqlite"
    config = PipelineRunConfig(
        pipeline=settings["pipeline"],
        run_directory=root / "example",
        registry_path=registry,
        poll_interval_seconds=0.05,
    )
    job = PipelineWorkflow(config).submit(local_async=False)
    result = load_result_for_job(job)
    assert result.status == JobStatus.FAILED, result.metrics
    ledger = Path(job.run_directory) / "pipeline-stages.json"
    before = read_json(ledger)

    def child(row):
        return get_job(row["job_id"], registry_path=registry)

    failed = child(before["derivative"])
    assert "copy interrupted" in load_result_for_job(failed).metrics["error"]
    assert not list(Path(failed.run_directory).rglob("prepared.zip"))
    assert not before.get("validate", {}).get("job_id")
    parent = load_result_for_job(child(before["prepare"]))
    bundle = parent.paths["prepared_package"]
    original = file_sha256(bundle)
    assert parent.metrics["waters"] == 1

    def review():
        return plan_job_resume(job, registry_path=registry, runs_root=root)

    for _ in range(100):
        if review().eligible:
            break
        time.sleep(0.05)
    plan = review()
    assert plan.eligible, plan.blockers

    # Corrupt only this test's prepared output. The same controller must
    # reject reuse. Restore the exact byte stream before asking for recovery.
    saved = bundle.read_bytes()
    bundle.write_bytes(saved + b"corrupted")
    assert not review().eligible
    bundle.write_bytes(saved)
    outage.unlink()
    plan = review()
    assert plan.eligible, plan.blockers
    resumed = resume_recorded_job(
        job,
        registry_path=registry,
        runs_root=root,
        idempotency_key="structure-resume-local-001",
        expected_fingerprint=plan.fingerprint,
        local_async=False,
    )
    assert load_result_for_job(resumed).status == JobStatus.COMPLETED
    after = read_json(ledger)
    for stage in ("acquire", "inspect", "prepare"):
        assert after[stage]["job_id"] == before[stage]["job_id"]
    assert file_sha256(bundle) == original
    assert after["derivative"]["job_id"] != failed.id
    verified = load_result_for_job(child(after["validate"]))
    assert verified.metrics["integrity"] == "passed"
    assert verified.metrics["waters"] == 0
    dry = load_result_for_job(child(after["derivative"]))
    assert file_sha256(verified.paths["prepared_package"]) == dry.metrics["package_sha256"]
    assert file_sha256(verified.paths["prepared_manifest"]) == dry.metrics["manifest_sha256"]
    restored = load_result_for_job(child(after["restore"]))
    assert restored.metrics["waters"] == 1
    assert (
        read_json(restored.paths["prepared_manifest"])["parent_sha256"]
        == dry.metrics["package_sha256"]
    )
    assert (
        read_json(restored.paths["model"])["residues"]
        == read_json(parent.paths["model"])["residues"]
    )
    # Reinstating the same oxygen is an explicit retain decision in the
    # child's history. Geometry and identities agree, the review hash changes.
    current = read_json(restored.paths["water_annotations"])["waters"]["C:1"]
    baseline = read_json(parent.paths["water_annotations"])["waters"]["C:1"]
    assert current.pop("manually_retained") is True
    assert current.pop("evidence_sha256") != baseline.pop("evidence_sha256")
    assert current == baseline
