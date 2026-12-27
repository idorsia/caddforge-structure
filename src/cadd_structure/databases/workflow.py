"""``structure/databases``: provision public databases, parameters and coordinate snapshots.

Coordinate actions use a separate snapshot pointer under the database root.
Only a catalogue installation can update the active search and model resources.
"""

from __future__ import annotations

import contextlib
import logging
import shutil
import socket
from collections.abc import Callable, Iterator
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from caddforge.core.env_cache import (
    default_environment_cache_root,
    pack_digest,
    packed_environment,
)
from caddforge.core.filesystem import atomic_write_json
from caddforge.core.job import Job, JobStatus
from caddforge.core.processes import run_streaming
from caddforge.core.reporting import (
    current_reporter,
    report_advance,
    report_stage,
    reported_workflow,
)
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext

from ..preparation.runtime import Output, StructureWorkflow, review
from ..runtime import pack_environment
from .catalog import CatalogEntry
from .config import DatabasesConfig
from .coordinates import execute_coordinates
from .install import (
    MANIFEST_FILE,
    READY_FILE,
    EntryReport,
    InstallError,
    InstallRequest,
    Programs,
    activate,
    check_remote,
    install_entry,
    read_active,
)

LOGGER_NAME = "cadd_structure.databases"
logger = logging.getLogger(LOGGER_NAME)
GIB = 1024**3


class DatabasesWorkflow(StructureWorkflow):
    """Route a single operation to the catalogue or the coordinate store."""

    tool_name = "databases"
    config: DatabasesConfig

    def review_submission(self, job: Job) -> None:
        """Bind the operation, download choices and any reviewed MMseqs2 environment."""
        job.metadata.update(action=self.config.action, dry_run=self.config.preview_only)
        if self.config.action == "install":
            job.metadata["databases"] = [f"{r.name}_{r.version}" for r in self.config.enabled()]
            if self.config.colabfold_env_pack_path is not None:
                job.metadata["reviewed_inputs"]["colabfold_env_pack_sha256"] = pack_digest(
                    self.config.colabfold_env_pack_path
                )

    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        if self.config.action == "install" and job.metadata.get("action", "install") == "install":
            return self._run_install(job, context=context)
        return super().run(job, context=context)

    def execute(self, config: DatabasesConfig, out: Output) -> None:
        execute_coordinates(config, out)

    @reported_workflow(LOGGER_NAME)
    def _run_install(self, job: Job, context: RuntimeContext | None = None) -> Result:
        """Install every enabled entry; a failed entry does not stop the others."""
        assert context is not None
        # Older catalogue jobs only recorded the pack digest. New jobs must
        # also match their reviewed settings before checking or fetching data.
        if "action" in job.metadata and (
            job.metadata.get("reviewed_inputs", {}).get("settings") != review(self.config)["settings"]
        ):
            return Result(job.id, self.tool_name, JobStatus.FAILED, metrics={
                "error": "Database installation settings changed after review"
            })
        run_dir = Path(job.run_directory).resolve()
        results = run_dir / "results" / "databases"
        results.mkdir(parents=True, exist_ok=True)
        owner = {"job_id": job.id, "tool": "structure/databases"}
        requests = [
            InstallRequest(entry=request.entry(), require_gpu=request.gpu_compatible, index=request.index)
            for request in self.config.enabled()
        ]
        for request in requests:
            if request.entry.role == "weights":
                request.require_gpu = False
        if self.config.preview_only:
            report = self._dry_run(requests)
            atomic_write_json(results / "install_report.json", report)
            return Result(
                job.id,
                self.tool_name,
                JobStatus.COMPLETED,
                metrics={"databases_requested": len(requests), "dry_run": "true"},
                paths={"install_report": results / "install_report.json"},
                extra={"plan": report["entries"]},
            )
        reports: list[EntryReport] = []
        activated: dict[str, Any] | None = None
        try:
            with self._programs(job, context, run_dir) as programs:
                for request in requests:
                    reports.append(self._install(request, programs, owner))
        except Exception as error:
            logger.exception("Database provisioning failed")
            reports.append(EntryReport("environment", "failed", error=f"{type(error).__name__}: {error}"))
        installed = [r.entry for r, report in zip(requests, reports) if report.status in {"installed", "present"}]
        if self.config.activate and installed:
            report_stage("activate", summary="Activating verified versions")
            try:
                activated = activate(self.config.databases_dir, installed, owner)
            except Exception as error:
                logger.exception("Activation failed; active.json is unchanged")
                reports.append(EntryReport("activation", "failed", error=f"{type(error).__name__}: {error}"))
        failed = [report for report in reports if report.status == "failed"]
        document = {
            "created_at": datetime.now(timezone.utc).isoformat(),
            "host": socket.gethostname(),
            "databases_dir": str(self.config.databases_dir),
            "archive_dir": str(self.config.archive_dir),
            "entries": [report.to_dict() for report in reports],
            "active": activated if activated is not None else read_active(self.config.databases_dir),
        }
        atomic_write_json(results / "install_report.json", document)
        metrics: dict[str, float | int | str] = {
            "databases_requested": len(requests),
            "databases_installed": sum(1 for r in reports if r.status == "installed"),
            "databases_present": sum(1 for r in reports if r.status == "present"),
            "databases_failed": len(failed),
        }
        if failed:
            metrics["error"] = "; ".join(f"{r.entry_id}: {r.error}" for r in failed)[:2000]
        paths: dict[str, Path] = {"install_report": results / "install_report.json"}
        active_path = self.config.databases_dir / "active.json"
        if active_path.is_file():
            paths["active_databases"] = active_path
        return Result(
            job.id,
            self.tool_name,
            JobStatus.FAILED if failed else JobStatus.COMPLETED,
            metrics=metrics,
            paths=paths,
            extra={"entries": document["entries"]},
        )

    # ------------------------------------------------------------------ helpers
    @contextlib.contextmanager
    def _programs(self, job: Job, context: RuntimeContext, run_dir: Path) -> Iterator[Programs]:
        logs = run_dir / "logs" / "databases"
        logs.mkdir(parents=True, exist_ok=True)
        threads = self.config.threads or context.cpus_per_task
        pack = self.config.colabfold_env_pack_path
        if pack is None:
            yield Programs(mmseqs=None, pigz=shutil.which("pigz"), env={}, threads=threads, logs=logs)
            return
        reviewed = job.metadata.get("reviewed_inputs", {}).get("colabfold_env_pack_sha256")
        cache_root = self.config.engine_env_cache_dir or default_environment_cache_root(
            context.scratch_dir if context.allocated_runtime else None
        )
        report_stage("environment", summary="Acquiring verified ColabFold environment")
        with packed_environment(pack, cache_root, expected_sha256=reviewed) as environment:
            env = pack_environment(environment, threads=threads, offline=True, extra={"MMSEQS_FORCE_MERGE": "1"})
            mmseqs = environment.bin_dir / "mmseqs"
            if not mmseqs.is_file():
                raise InstallError(f"{pack} contains no bin/mmseqs; rebuild it with envs/colabfold-*/build.sh")
            probe = run_streaming(
                [str(mmseqs), "version"], cwd=logs, stdout_path=logs / "mmseqs_version.log",
                stderr_path=logs / "mmseqs_version.err.log", env=env,
            )
            version = probe.stdout.strip().splitlines()[-1] if probe.stdout.strip() else None
            pigz = environment.bin_dir / "pigz"
            yield Programs(
                mmseqs=mmseqs,
                pigz=pigz if pigz.is_file() else shutil.which("pigz"),
                env=env,
                threads=threads,
                logs=logs,
                mmseqs_version=version,
            )

    def _install(self, request: InstallRequest, programs: Programs, owner: dict[str, Any]) -> EntryReport:
        entry = request.entry
        logger.info("Installing %s (%s)", entry.entry_id, entry.recipe)
        try:
            report = install_entry(
                request,
                archive_dir=self.config.archive_dir,
                databases_dir=self.config.databases_dir,
                work_dirs=self.config.work_dirs,
                programs=programs,
                settings=self.config.download.settings(),
                progress=_progress(entry),
                owner=owner,
                keep_archives=self.config.keep_archives,
                reserve_bytes=int(self.config.free_space_reserve_gib * GIB),
            )
        except Exception as error:
            logger.exception("Installation of %s failed; staging retained for resumption", entry.entry_id)
            return EntryReport(
                entry.entry_id,
                "failed",
                error=f"{type(error).__name__}: {error}",
                details={"staging": str(self.config.databases_dir / ".staging" / entry.entry_id)},
            )
        logger.info("%s %s at %s", entry.entry_id, report.status, report.path)
        return report

    def _dry_run(self, requests: list[InstallRequest]) -> dict[str, Any]:
        entries = []
        volumes = {
            "archive_dir": self.config.archive_dir,
            "databases_dir": self.config.databases_dir,
            **{f"work_dirs[{i}]": path for i, path in enumerate(self.config.work_dirs)},
        }
        free = {}
        for label, path in volumes.items():
            existing = next((p for p in (path, *path.parents) if p.exists()), None)
            free[label] = {"path": str(path), "free_bytes": shutil.disk_usage(existing).free if existing else None}
        for request in requests:
            entry = request.entry
            target = self.config.databases_dir / entry.entry_id
            archives = []
            for archive in entry.archives:
                local = self.config.archive_dir / archive.filename
                # Model parameters live in the installation, not in archive_dir.
                installed = entry.recipe == "file" and (target / archive.filename).is_file()
                archives.append(
                    {
                        "filename": archive.filename,
                        "size_bytes": archive.size_bytes,
                        "local": local.is_file() or installed,
                        "local_verified": Path(f"{local}.sha256").is_file()
                        or (installed and Path(f"{target / archive.filename}.sha256").is_file()),
                        "upstream": check_remote(archive, self.config.download.timeout_seconds),
                    }
                )
            entries.append(
                {
                    **_describe(entry),
                    "installed": (target / READY_FILE).is_file(),
                    "manifest": str(target / MANIFEST_FILE),
                    "keep_archive": entry.recipe != "file" and self.config.keep_archives,
                    "archives": archives,
                    "download_bytes": sum(
                        a["size_bytes"] or 0 for a in archives if not a["local"]
                    ),
                }
            )
        logger.info("Dry run: %d entries planned", len(entries))
        return {
            "dry_run": True,
            "created_at": datetime.now(timezone.utc).isoformat(),
            "volumes": free,
            "entries": entries,
            "active": read_active(self.config.databases_dir),
            "note": "Newest versions are those of the installed catalogue; upstream listings are not crawled.",
        }


def _describe(entry: CatalogEntry) -> dict[str, Any]:
    return {key: value for key, value in entry.to_dict().items() if key != "archives"} | {"entry_id": entry.entry_id}


def _progress(entry: CatalogEntry) -> Callable[[str, float | None, str], Callable[[float], None]]:
    """Stage factory reporting measured progress for one entry."""

    def stage(name: str, total: float | None, unit: str) -> Callable[[float], None]:
        report_stage(f"{entry.entry_id}:{name}", total=total, unit=unit, summary=f"{entry.entry_id}: {name}")

        def advance(current: float) -> None:
            if current_reporter() is not None:
                report_advance(current)

        return advance

    return stage
