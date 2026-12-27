"""Core job lifecycle with input pinning and all-or-nothing artifact publication."""

from __future__ import annotations

import hashlib
import json
import logging
import os
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any
from uuid import uuid4

from caddforge.core import Job, JobStatus, Result, RuntimeContext, Workflow, record_job
from caddforge.core.execution import default_run_directory, persist_config
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from caddforge.core.reporting import report_stage, reported_workflow

from .config import Config

logger = logging.getLogger(__name__)


class ReviewRequired(ValueError):
    """A well-formed input needs a scientific decision before it can be published."""

    def __init__(self, message: str, *, issues: list[dict] | None = None):
        super().__init__(message)
        self.issues = issues or []


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()


def artifact_digest(path: Path) -> str:
    if path.is_file():
        return file_sha256(path)
    if not path.is_dir():
        raise FileNotFoundError(path)
    contents = {
        p.relative_to(path).as_posix(): file_sha256(p) for p in path.rglob("*") if p.is_file()
    }
    return digest(canonical_json(contents))


def input_digests(config: Config) -> dict[str, str | list[str]]:
    """Pin every scientific file, including the exact bytes of gzipped sources."""
    return {
        key: [file_sha256(p) for p in path] if isinstance(path, list) else file_sha256(path)
        for key in config.input_fields
        if (path := getattr(config, key, None)) is not None
    }


def review(config: Config) -> dict[str, str | list[str]]:
    # Path names can change when Core retains uploads or stages worker inputs.
    values = config.scientific_config()
    for key in config.input_fields:
        values.pop(key, None)
    return {**input_digests(config), "settings": digest(canonical_json(values))}


@dataclass
class Output:
    root: Path
    paths: dict[str, Path] = field(default_factory=dict)
    metrics: dict[str, str | int | float] = field(default_factory=dict)
    unavailable: dict[str, str] = field(default_factory=dict)
    extra: dict[str, Any] = field(default_factory=dict)
    view_files: set[Path] = field(default_factory=set)

    def file(self, key: str, relative: str) -> Path:
        path = self.root / relative
        if not path.resolve().is_relative_to(self.root.resolve()):
            raise ValueError("Artifact must belong to its job")
        if key in self.paths or path in self.paths.values() or path.exists():
            raise ValueError(f"Conflicting artifact name or role: {key}")
        path.parent.mkdir(parents=True, exist_ok=True)
        self.paths[key] = path
        return path

    def json(self, key: str, relative: str, value: Any) -> None:
        atomic_write_json(self.file(key, relative), value)

    def publish(self, job: Job, results: Path) -> Result:
        report_stage("publication", summary="Verifying persistent structure artifacts")
        pending = results / f".structure-{uuid4().hex}.pending"
        destination = results / f"structure-{uuid4().hex}"
        committed = {}
        hashes = {}
        resources = {}
        # Stage on the destination filesystem. Never publish a partially copied tree.
        with TemporaryDirectory(dir=results, prefix=pending.name) as tmp:
            tree = Path(tmp) / "tree"
            for path in self.root.rglob("*"):
                if path.is_symlink():
                    raise ValueError("Output symlinks are not permitted")
                if path.is_file():
                    copy_verified(path, tree / path.relative_to(self.root))
            for key, path in self.paths.items():
                hashes[key] = artifact_digest(path)
                committed[key] = destination / path.relative_to(self.root)
            named = {path: hashes[key] for key, path in self.paths.items()}
            for source in sorted(self.view_files):
                relative = source.relative_to(self.root)
                target = tree / relative
                sha = named.get(source) or file_sha256(source)
                if file_sha256(target) != sha:
                    raise OSError(f"Changed Workbench resource during publication: {relative}")
                stat = target.stat()
                resources[relative.as_posix()] = {
                    "sha256": sha,
                    "size": stat.st_size,
                    "mtime_ns": stat.st_mtime_ns,
                    "ctime_ns": stat.st_ctime_ns,
                }
            os.rename(tree, destination)
        for key, path in committed.items():
            if artifact_digest(path) != hashes[key]:
                raise OSError(f"Published artifact changed: {key}")
        return Result(
            job.id,
            job.tool_name,
            JobStatus.COMPLETED,
            metrics=self.metrics,
            paths=committed,
            extra={
                **self.extra,
                **({"gui_resources": resources} if resources else {}),
                "artifact_sha256": hashes,
                "unavailable_outputs": self.unavailable,
            },
        )


class StructureWorkflow(Workflow):
    section = "structure"
    tool_name: str

    def __init__(self, config: Config, **_compat):
        self.config = config

    def _default_run_directory(self, job_id: str) -> Path:
        return Path(self.config.run_directory or default_run_directory("runs", job_id)).resolve()

    def prepare_job(self) -> Job:
        job_id = uuid4().hex
        root = self._default_run_directory(job_id)
        metadata = {
            "section": self.section,
            "job_name": self.config.job_name,
            "reviewed_inputs": review(self.config),
        }
        job = Job(job_id, self.tool_name, run_directory=root, metadata=metadata)
        root.mkdir(parents=True, exist_ok=True)
        self.review_submission(job)
        persist_config(self.config, root)
        job.save_metadata(root / "metadata.json")
        record_job(job, self.config.registry_path)
        return job

    def review_submission(self, job: Job) -> None:
        """Optional submission-host work. A worker sees only persisted job metadata."""

    def execute_job(self, job: Job, config: Config, out: Output) -> None:
        self.execute(config, out)

    def execute(self, config: Config, out: Output) -> None:
        raise NotImplementedError

    @reported_workflow("cadd_structure")
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        assert context is not None
        results = context.results_dir
        results.mkdir(parents=True, exist_ok=True)
        context.scratch_dir.mkdir(parents=True, exist_ok=True)
        try:
            report_stage("input_staging", summary="Checking reviewed files and settings")
            reviewed = job.metadata.get("reviewed_inputs")
            if not reviewed or reviewed != review(self.config):
                raise ValueError("Scientific inputs or settings changed after review")
            with TemporaryDirectory(dir=context.scratch_dir, prefix="structure-") as tmp:
                staged = {}
                for key in self.config.input_fields:
                    source = getattr(self.config, key, None)
                    if source is None:
                        continue
                    multiple = isinstance(source, list)
                    files = source if multiple else [source]
                    hashes = reviewed[key] if multiple else [reviewed[key]]
                    paths = []
                    for i, (item, sha) in enumerate(zip(files, hashes, strict=True)):
                        path = Path(tmp) / "inputs" / key / str(i) / item.name
                        copy_verified(item, path)
                        if file_sha256(path) != sha:
                            raise ValueError(f"Changed while staging: {key}")
                        paths.append(path)
                    staged[key] = paths if multiple else paths[0]
                out = Output(Path(tmp) / "published")
                out.root.mkdir()
                self.execute_job(job, self.config.model_copy(update=staged), out)
                return out.publish(job, results)
        except Exception as exc:
            logger.exception("Structure workflow stopped")
            outcome = "review_required" if isinstance(exc, ReviewRequired) else "failed"
            path = results / f"structure-{outcome}-{uuid4().hex}.json"
            atomic_write_json(
                path,
                {"outcome": outcome, "message": str(exc), "issues": getattr(exc, "issues", [])},
            )
            return Result(
                job.id,
                job.tool_name,
                JobStatus.FAILED,
                metrics={"outcome": outcome, "error": str(exc)},
                paths={"diagnostics": path},
            )
