"""Validated configuration for ``structure/databases``."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Literal

from pydantic import AliasChoices, BaseModel, ConfigDict, Field, field_validator, model_validator

from ..preparation.config import SHA256, Config, ResourceRequest
from ..runtime import EngineEnvCacheDir
from .catalog import (
    CATALOG,
    MMSEQS_RECIPES,
    Archive,
    CatalogEntry,
    find_entry,
    latest,
    names,
)
from .download import DownloadSettings


def _expand(value: Path | str) -> Path:
    """Expand ``~`` and ``${VAR}`` and make the path absolute."""
    return Path(os.path.expandvars(str(value))).expanduser().resolve()


class DatabaseRequest(BaseModel):
    """One database version to install."""

    model_config = ConfigDict(extra="forbid")

    name: str = Field(description=f"Database alias; catalogued: {', '.join(names())}.")
    version: str = Field(description="Catalogue version, or a label for a custom entry.")
    enabled: bool = Field(default=True, description="Install this entry.")
    gpu_compatible: bool = Field(
        default=True,
        description=(
            "Require (prebuilt) or build (FASTA) the padded layout used by MMseqs2-GPU, which "
            "also supports CPU search. Ignored for model parameters."
        ),
    )
    index: Literal["none", "cpu", "gpu"] = Field(
        default="none",
        description=(
            "Precomputed MMseqs2 index: none (search without index), cpu (k-mer index, large) "
            "or gpu (--index-subset; small)."
        ),
    )
    url: str | None = Field(default=None, description="Custom entries only: archive URL.")
    recipe: Literal["mmseqs_prebuilt", "mmseqs_fasta", "file"] | None = Field(
        default=None, description="Custom entries only: installation recipe."
    )
    role: Literal["uniref", "environmental", "templates", "weights"] | None = Field(
        default=None, description="Custom entries only: role of the database."
    )
    db_name: str | None = Field(default=None, description="Custom entries only: MMseqs2 database or file name.")
    size_bytes: int | None = Field(default=None, ge=1, description="Custom entries only: expected size.")
    sha256: str | None = Field(default=None, description="Expected SHA-256 (custom entries; overrides nothing).")

    @field_validator("sha256")
    @classmethod
    def _digest(cls, value: str | None) -> str | None:
        if value is None:
            return None
        value = value.strip().lower()
        if len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
            raise ValueError("sha256 must be 64 hexadecimal characters")
        return value

    @model_validator(mode="after")
    def _resolve(self) -> DatabaseRequest:
        custom = (self.url, self.recipe, self.role, self.db_name)
        catalogued = find_entry(self.name, self.version)
        if catalogued is not None:
            if any(value is not None for value in (*custom, self.size_bytes, self.sha256)):
                raise ValueError(
                    f"{self.name} {self.version} is a catalogue entry; url/recipe/role/db_name/size_bytes/"
                    "sha256 apply only to custom entries"
                )
        elif any(value is None for value in custom):
            known = sorted({f"{e.name} {e.version}" for e in CATALOG})
            raise ValueError(
                f"{self.name} {self.version} is not in the catalogue ({', '.join(known)}); "
                "custom entries need url, recipe, role and db_name"
            )
        return self

    def entry(self) -> CatalogEntry:
        """Catalogue entry, or the custom entry described by this request."""
        catalogued = find_entry(self.name, self.version)
        if catalogued is not None:
            return catalogued
        assert self.url and self.recipe and self.role and self.db_name
        filename = self.url.rstrip("/").rsplit("/", 1)[-1]
        return CatalogEntry(
            name=self.name,
            version=self.version,
            role=self.role,
            recipe=self.recipe,
            archives=(Archive(filename=filename, url=self.url, size_bytes=self.size_bytes, sha256=self.sha256),),
            db_name=self.db_name,
            gpu_compatible=self.gpu_compatible,
            notes="custom entry",
        )

    @property
    def needs_mmseqs(self) -> bool:
        """Whether installation requires MMseqs2."""
        return self.entry().recipe in MMSEQS_RECIPES


class DownloadOptions(BaseModel):
    """Transfer settings for archive downloads."""

    model_config = ConfigDict(extra="forbid")

    connections: int = Field(default=8, ge=1, le=32, description="Parallel ranged connections per archive.")
    segment_mib: int = Field(default=1024, ge=16, description="Resume granularity in MiB.")
    retries: int = Field(default=8, ge=0, description="Retries per segment (exponential backoff).")
    timeout_seconds: float = Field(default=60.0, gt=0, description="Socket timeout.")

    def settings(self) -> DownloadSettings:
        return DownloadSettings(
            connections=self.connections,
            segment_bytes=self.segment_mib * 1024 * 1024,
            retries=self.retries,
            timeout_seconds=self.timeout_seconds,
        )


class DatabasesConfig(Config):
    """Manage installed databases, coordinate snapshots and offline resources."""

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    action: Literal["install", "status", "index", "sync", "activate", "prefetch"] = Field(
        default="status",
        description="Install search databases or model weights, inspect resources, or manage coordinates.",
    )
    archive_dir: Path | None = Field(default=None, description="Downloaded archives, kept permanently (unless keep_archives is false).")
    databases_dir: Path = Field(
        validation_alias=AliasChoices("databases_dir", "database_dir"),
        description="Shared root for installed databases and the separate structure/v1 namespace.",
    )
    work_dirs: list[Path] = Field(
        default_factory=list,
        description="Temporary space for MMseqs2 steps, tried in order; the next is used when one is full.",
    )
    colabfold_env_pack_path: Path | None = Field(
        default=None,
        description="ColabFold environment pack (MMseqs2); required for MMseqs2 databases.",
    )
    engine_env_cache_dir: EngineEnvCacheDir = Field(
        default=None, description="Node-local cache for the unpacked environment pack."
    )
    databases: list[DatabaseRequest] = Field(default_factory=list)
    activate: bool = Field(default=True, description="Activate installed versions in active.json.")
    keep_archives: bool = Field(
        default=True,
        description=(
            "Keep archives in archive_dir after installation. Retention applies to the MMseqs2 "
            "recipes, whose installation is a derived product that would otherwise require "
            "downloading hundreds of gigabytes again. Model parameters are downloaded into their "
            "installation and never occupy archive_dir."
        ),
    )
    dry_run: bool | None = Field(
        default=None,
        description="Preview install, sync or prefetch. Sync and snapshot prefetch default to preview.",
    )
    threads: int | None = Field(default=None, ge=1, description="MMseqs2 threads; defaults to the allocated CPUs.")
    free_space_reserve_gib: float = Field(
        default=20.0, ge=0, description="Stop extraction before a volume has less free space than this."
    )
    download: DownloadOptions = Field(default_factory=DownloadOptions)

    mirror_dir: Path | None = Field(
        None, description="Read-only institutional mmCIF directory for index."
    )
    snapshot: SHA256 | None = Field(
        None,
        description="Select a generation to activate or to prefetch deposited coordinates offline.",
    )
    build_mmseqs: bool = Field(
        False, description="Build an optional MMseqs2 database containing every polymer chain."
    )
    cache_dir: Path | None = None
    prefetch: list[ResourceRequest] = Field(
        default_factory=list, description="Explicit public resources to stage for offline workers."
    )

    @model_validator(mode="before")
    @classmethod
    def _legacy_install(cls, values):
        # Existing catalogue jobs predate the action field.
        if isinstance(values, dict) and "action" not in values and "databases" in values:
            return {**values, "action": "install"}
        return values

    @field_validator("archive_dir", "databases_dir", "colabfold_env_pack_path")
    @classmethod
    def _paths(cls, value: Path | None) -> Path | None:
        return None if value is None else _expand(value)

    @field_validator("work_dirs")
    @classmethod
    def _work_dirs(cls, value: list[Path]) -> list[Path]:
        return [_expand(path) for path in value]

    @property
    def preview_only(self) -> bool:
        """Resolve the action default without turning a draft into an explicit transfer."""
        if self.dry_run is not None:
            return self.dry_run
        return self.action == "sync" or (self.action == "prefetch" and self.snapshot is not None)

    def scientific_config(self) -> dict:
        # Bind the actual operation at submission, including an implicit preview.
        return {**super().scientific_config(), "dry_run": self.preview_only}

    @model_validator(mode="after")
    def _validate(self) -> DatabasesConfig:
        if self.action != "install":
            return self._validate_coordinates()
        if self.mirror_dir or self.snapshot or self.build_mmseqs or self.cache_dir or self.prefetch:
            raise ValueError("Coordinate settings cannot be combined with a catalogue install")
        if self.archive_dir is None or not self.work_dirs or not self.databases:
            raise ValueError("An install requires archive_dir, work_dirs and databases")
        keys = [(request.name, request.version) for request in self.databases]
        if len(set(keys)) != len(keys):
            raise ValueError("Each database version may be listed once")
        enabled = self.enabled()
        if not enabled:
            raise ValueError("No database is enabled")
        if self.activate:
            aliases = [request.name for request in enabled]
            duplicates = sorted({alias for alias in aliases if aliases.count(alias) > 1})
            if duplicates:
                raise ValueError(
                    f"Several enabled versions of {', '.join(duplicates)} cannot all be activated; "
                    "disable all but one or set activate: false"
                )
        if any(request.needs_mmseqs for request in enabled) and self.colabfold_env_pack_path is None:
            raise ValueError("colabfold_env_pack_path is required to install MMseqs2 databases")
        return self

    def _validate_coordinates(self) -> DatabasesConfig:
        if (
            self.databases or self.archive_dir or self.work_dirs or self.colabfold_env_pack_path
            or self.engine_env_cache_dir or self.threads or not self.keep_archives
            or self.download != DownloadOptions() or self.free_space_reserve_gib != 20.0
        ):
            raise ValueError("Catalogue installation options require action=install")
        if self.action not in {"sync", "prefetch"}:
            if self.dry_run:
                raise ValueError("Only install, sync and prefetch support dry_run")
            # Strip inert false values when reopening older inventory drafts.
            self.dry_run = None
        if self.build_mmseqs and self.action not in {"sync", "index"}:
            raise ValueError("Building a sequence index requires index or sync")
        if self.cache_dir and self.action != "prefetch":
            raise ValueError("cache_dir requires action=prefetch")
        if self.action == "activate" and not self.activate:
            raise ValueError("Activation conflicts with activate=false")
        if (self.action == "index") != (self.mirror_dir is not None):
            raise ValueError("Provide mirror_dir only for indexing a read-only mirror")
        if self.action == "activate" and not self.snapshot:
            raise ValueError("Activation requires one verified snapshot ID")
        if self.snapshot and self.action not in {"activate", "prefetch"}:
            raise ValueError("Select a snapshot only for activation or offline prefetch")
        if (self.action == "prefetch") != bool(self.prefetch):
            raise ValueError("Prefetch requires at least one public resource")
        if self.prefetch and not self.cache_dir:
            raise ValueError("Use one cache_dir and public resource identifiers for prefetch")
        if self.snapshot and any(
            req.resource != "coordinates" or req.provider == "alphafold" for req in self.prefetch
        ):
            raise ValueError("Snapshot prefetch accepts only deposited PDB coordinates")
        return self

    def enabled(self) -> list[DatabaseRequest]:
        """Enabled requests in configuration order."""
        return [request for request in self.databases if request.enabled]

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        """Editable example listing the newest catalogue versions."""
        example = super().example_dict()
        databases = []
        for name in names():
            entry = latest(name)
            databases.append(
                DatabaseRequest(
                    name=entry.name,
                    version=entry.version,
                    enabled=entry.role in {"uniref", "environmental"},
                ).model_dump(mode="json")
            )
        example.update(
            {
                "action": "install",
                "archive_dir": "/path/to/colabfold/archives",
                "databases_dir": "/path/to/colabfold/databases",
                "work_dirs": ["/path/to/local_scratch/cadd_structure_work", "/path/to/shared_tmp/cadd_structure_work"],
                "colabfold_env_pack_path": "/path/to/envs/cadd-structure-colabfold-1.6.3.tar.gz",
                "databases": databases,
            }
        )
        return example
