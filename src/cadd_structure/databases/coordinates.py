"""Optional snapshot-bound coordinate and polymer lookup.

All writes use a separate Structure namespace under the database root. Immutable
generations and atomic replacement of a single pointer avoid reader locks and
never require editing a working mirror. PDB100 remains owned by structure/databases.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sqlite3
import subprocess
from collections import defaultdict
from contextlib import ExitStack, closing, contextmanager
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import atomic_write_json, file_sha256
from caddforge.core.reporting import report_stage

from ..locks import exclusive_lock
from ..preparation.acquisition import decode, read_bytes, resolve, resolve_indexed
from ..preparation.config import FetchConfig, accession
from ..preparation.model import rows
from ..preparation.runtime import Output, ReviewRequired, canonical_json, digest
from .config import DatabasesConfig
from .install import ACTIVE_SCHEMA_VERSION, read_active, resolve_installed

WWPDB = "rsync.wwpdb.org::ftp/data/structures/divided/mmCIF/"
ENTRY = re.compile(r"([1-9][a-z0-9]{3}|pdb_[a-z0-9]{8})\.(?:mm)?cif(?:\.gz)?$", re.IGNORECASE)
SQL = """
CREATE TABLE entries (
    id TEXT PRIMARY KEY, relative TEXT, size INTEGER, sha256 TEXT, title TEXT,
    method TEXT, resolution REAL, revision TEXT
);
CREATE TABLE chains (
    id INTEGER PRIMARY KEY, entry_id TEXT, label TEXT, author TEXT, entity TEXT,
    name TEXT, sequence TEXT, organisms TEXT
);
CREATE INDEX chain_entry ON chains(entry_id);
CREATE TABLE ligands (entry_id TEXT, component TEXT, PRIMARY KEY(entry_id,component));
CREATE INDEX by_component ON ligands(component);
CREATE TABLE accessions (entry_id TEXT, entity TEXT, code TEXT, PRIMARY KEY(entry_id,entity,code));
CREATE INDEX by_accession ON accessions(code);
"""


def namespace(root: Path) -> Path:
    return root / "structure" / "v1"


def active(root: Path):
    pointer = namespace(root) / "active.json"
    if not pointer.is_file():
        return None
    data = json.loads(pointer.read_bytes())
    if data.get("schema_version") != 1:
        raise ValueError("Unknown Structure database activation schema")
    return data["snapshot"]


@dataclass(frozen=True)
class IndexedCoordinate:
    snapshot: str
    identifier: str
    path: Path
    sha256: str
    size: int


@dataclass(frozen=True)
class Snapshot:
    directory: Path
    key: str
    manifest: dict

    @property
    def coordinates(self):
        return (
            self.directory / "coordinates"
            if self.manifest["managed"]
            else Path(self.manifest["mirror_dir"])
        )

    def connect(self):
        db = sqlite3.connect(
            (self.directory / "index.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True
        )
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA trusted_schema = OFF")
        return db

    def coordinate(self, db, cfg: FetchConfig) -> IndexedCoordinate:
        code = cfg.identifier
        row = db.execute("SELECT relative,sha256,size FROM entries WHERE id=?", (code,)).fetchone()
        if not row:
            raise ValueError(f"{code} is absent from selected snapshot {self.key}")
        if (
            not isinstance(row["sha256"], str)
            or not re.fullmatch("[0-9a-f]{64}", row["sha256"])
            or not isinstance(row["size"], int)
            or not 0 < row["size"] <= cfg.max_bytes
        ):
            raise ValueError(f"Invalid coordinate digest or size limit exceeded for {code}")
        if cfg.expected_sha256 and cfg.expected_sha256 != row["sha256"]:
            raise ValueError(
                "Requested coordinate digest conflicts with the selected search snapshot"
            )
        parent = self.coordinates
        path = parent / row["relative"]
        if not path.resolve().is_relative_to(parent.resolve()):
            raise ValueError("Coordinate lookup escaped its mirror")
        return IndexedCoordinate(self.key, code, path, row["sha256"], row["size"])

    def verify_sequences(self):
        """Check the complete external sequence index before an MMseqs2 read."""
        files = self.manifest["files"]
        if self.manifest["sequence_index"]["mmseqs_version"] and "chains_db.dbtype" not in files:
            raise ValueError("Missing MMseqs2 index inventory")
        for filename, sha in files.items():
            if filename != "index.sqlite" and file_sha256(self.directory / filename) != sha:
                raise ValueError(f"Corrupt snapshot index: {filename}")


def _manifest(root: Path, key: str | None = None) -> Snapshot:
    key = key or active(root)
    if not key or not re.fullmatch("[0-9a-f]{64}", key):
        raise ValueError(
            "No valid active coordinate snapshot. Run structure/databases index or sync."
        )
    location = namespace(root) / "snapshots" / key
    raw = (location / "install_manifest.json").read_bytes()
    if digest(raw) != key or (location / "READY").read_text().strip() != key:
        raise ValueError("Structure snapshot READY marker or manifest changed")
    manifest = json.loads(raw)
    if manifest.get("schema_version") != 1 or manifest.get("resource") != "pdb_mmcif":
        raise ValueError("Unsupported coordinate snapshot")
    for filename, sha in manifest["files"].items():
        if filename not in {"index.sqlite", "chains.fasta"} and not re.fullmatch(
            "chains_db[.a-zA-Z_0-9]*", filename
        ):
            raise ValueError("Invalid index filename")
        if not isinstance(sha, str) or not re.fullmatch("[0-9a-f]{64}", sha):
            raise ValueError(f"Invalid snapshot digest: {filename}")
    if "index.sqlite" not in manifest["files"]:
        raise ValueError("Missing snapshot index")
    return Snapshot(location, key, manifest)


def snapshot(root: Path, key: str | None = None, *, include_sequences: bool = True) -> Snapshot:
    """Always verify the catalog. Only its consumers need the separate sequence files."""
    chosen = _manifest(root, key)
    if file_sha256(chosen.directory / "index.sqlite") != chosen.manifest["files"]["index.sqlite"]:
        raise ValueError("Corrupt snapshot index: index.sqlite")
    if include_sequences:
        chosen.verify_sequences()
    return chosen


def bind_snapshot(job, config):
    """Resolve a mutable activation pointer once, before dispatch.

    Explicit keys already participate in scientific input review and can point
    at a worker-only database. The worker always verifies the index contents.
    """
    if config.database_dir and not config.snapshot:
        job.metadata["coordinate_snapshot"] = _manifest(config.database_dir).key


def bound_config(job, config):
    if not config.database_dir or config.snapshot:
        return config
    key = job.metadata.get("coordinate_snapshot")
    if not isinstance(key, str) or not re.fullmatch("[0-9a-f]{64}", key):
        raise ValueError("Missing reviewed coordinate snapshot. Submit the job again.")
    return config.model_copy(update={"snapshot": key})


def locate(cfg: FetchConfig) -> IndexedCoordinate:
    chosen = snapshot(cfg.database_dir, cfg.snapshot, include_sequences=False)
    with closing(chosen.connect()) as db:
        return chosen.coordinate(db, cfg)


def _stage_coordinates(config: DatabasesConfig) -> dict:
    """Plan one snapshot in a single verified catalog read, then fill only pinned records."""
    chosen = snapshot(config.databases_dir, config.snapshot, include_sequences=False)
    cache = config.cache_dir.resolve()
    if any(
        cache.is_relative_to(root.resolve())
        for root in (namespace(config.databases_dir), chosen.coordinates)
    ):
        raise ValueError("Choose a cache outside the mirror and Structure database namespace")

    requests = []
    objects = {}
    with closing(chosen.connect()) as db:
        for request in config.prefetch:
            cfg = FetchConfig(
                **request.model_dump(),
                offline=True,
                database_dir=config.databases_dir,
                snapshot=chosen.key,
                cache_dir=config.cache_dir,
            )
            entry = chosen.coordinate(db, cfg)
            requests.append((cfg, entry))
            objects[entry.sha256] = entry.size

    # Presence and length are estimates for planning only. Every actual read
    # still verifies the complete object, index binding and source identity.
    missing = 0
    for sha, size in objects.items():
        path = cache / "objects" / sha
        if not path.is_file() or path.stat().st_size != size:
            missing += size
    report = {
        "snapshot": chosen.key,
        "dry_run": config.preview_only,
        "unique_coordinate_bytes": sum(objects.values()),
        "estimated_new_object_bytes": missing,
        "coordinate_plan": [
            {
                "size": entry.size,
                "fetch": {
                    "identifier": entry.identifier,
                    "provider": cfg.provider,
                    "expected_sha256": entry.sha256,
                    "shared_cache_dir": str(config.cache_dir),
                    "offline": True,
                },
            }
            for cfg, entry in requests
        ],
    }
    if not config.preview_only:
        records = []
        for i, (cfg, entry) in enumerate(requests):
            if i % 100 == 0:
                report_stage("prefetch", summary=f"Verifying coordinate {i + 1} of {len(requests)}")
            records.append(resolve_indexed(cfg, entry)[1])
        report["prefetched"] = records
    return report


def _metadata(db, block, code: str, fasta):
    names = {row["id"]: row.get("pdbx_description") or "" for row in rows(block, "_entity.")}
    organisms = defaultdict(set)
    for category, field in (
        ("entity_src_gen", "pdbx_gene_src_scientific_name"),
        ("entity_src_nat", "pdbx_organism_scientific"),
        ("pdbx_entity_src_syn", "organism_scientific"),
    ):
        for rec in rows(block, "_" + category + "."):
            if rec.get(field):
                organisms[rec["entity_id"]].add(rec[field])
    for row in rows(block, "_struct_ref."):
        if row.get("db_name", "") in {"UNP", "UNIPROT"} and row.get("pdbx_db_accession"):
            db.execute(
                "INSERT OR IGNORE INTO accessions VALUES(?,?,?)",
                (code, row.get("entity_id"), row["pdbx_db_accession"].upper()),
            )
    for row in rows(block, "_pdbx_entity_nonpoly."):
        if row.get("comp_id"):
            db.execute("INSERT OR IGNORE INTO ligands VALUES(?,?)", (code, row["comp_id"]))
    labels = defaultdict(list)
    for row in rows(block, "_struct_asym."):
        labels[row["entity_id"]].append(row["id"])
    author = {}
    for row in rows(block, "_pdbx_poly_seq_scheme."):
        author.setdefault(row.get("asym_id"), row.get("pdb_strand_id") or "")
    for row in rows(block, "_entity_poly."):
        if not str(row.get("type")).startswith("polypeptide"):
            continue
        entity = row["entity_id"]
        sequence = "".join((row.get("pdbx_seq_one_letter_code_can") or "").split()).upper()
        if sequence and not re.fullmatch("[A-Z]+", sequence):
            raise ValueError(f"Invalid canonical protein sequence for {code}, entity {entity}")
        for label in labels[entity]:
            cursor = db.execute(
                "INSERT INTO chains(entry_id,label,author,entity,name,sequence,organisms) VALUES(?,?,?,?,?,?,?)",
                (
                    code,
                    label,
                    author.get(label, ""),
                    entity,
                    names.get(entity, ""),
                    sequence,
                    "; ".join(sorted(organisms[entity])),
                ),
            )
            if sequence:
                fasta.write(f">cf{cursor.lastrowid}\n{sequence}\n")


def _inventory(root: Path):
    if not root.is_dir():
        raise ValueError("Coordinate mirror does not exist")
    result = {}
    for path in sorted(root.rglob("*")):
        m = ENTRY.fullmatch(path.name)
        if not m or not path.is_file():
            continue
        if not path.resolve().is_relative_to(root.resolve()):
            raise ValueError(f"Mirror contains a link outside its root: {path}")
        key = accession(m.group(1))
        if key in result:
            raise ValueError(f"Duplicate entry {key} in mirror. Select a single archive tree.")
        stat = path.stat()
        result[key] = (path.relative_to(root).as_posix(), stat.st_size, stat.st_mtime_ns)
    if not result:
        raise ValueError("No deposited mmCIF files found. PDB100 is a template resource only.")
    return result


def _build(directory: Path, source: Path, config: DatabasesConfig) -> dict:
    records = _inventory(source)
    with (
        closing(sqlite3.connect(directory / "index.sqlite")) as db,
        (directory / "chains.fasta").open("w", encoding="ascii") as fasta,
    ):
        db.executescript(SQL)
        for i, (code, (name, size, _)) in enumerate(sorted(records.items())):
            if i % 500 == 0:
                report_stage(
                    "index",
                    summary=f"Verifying coordinates and indexing entry {i + 1} of {len(records)}",
                )
            raw = read_bytes(source / name)
            if len(raw) != size:
                raise OSError("Coordinate file changed during indexing")
            block = gemmi.cif.read_string(decode(raw)).sole_block()
            observed = gemmi.cif.as_string(block.find_value("_entry.id") or block.name)
            structure = gemmi.make_structure_from_block(block)
            if (
                accession(observed) != code
                or not len(structure)
                or not structure[0].count_atom_sites()
            ):
                raise ValueError(f"Invalid mmCIF identity or coordinates for {code}")
            revisions = block.find_values("_pdbx_audit_revision_history.revision_date")
            method = gemmi.cif.as_string(block.find_value("_exptl.method") or "")
            title = gemmi.cif.as_string(block.find_value("_struct.title") or "")
            db.execute(
                "INSERT INTO entries VALUES(?,?,?,?,?,?,?,?)",
                (
                    code,
                    name,
                    size,
                    digest(raw),
                    title,
                    method,
                    structure.resolution or None,
                    revisions[-1] if len(revisions) else None,
                ),
            )
            _metadata(db, block, code, fasta)
        db.commit()
        counts = {
            table: db.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
            for table in ("entries", "chains", "accessions", "ligands")
        }
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise OSError("Snapshot index verification failed")
    if _inventory(source) != records:
        raise OSError("Mirror changed while creating the index. Retry with a consistent snapshot.")
    build = {
        "schema_version": 1,
        "resource": "pdb_mmcif",
        "managed": config.action == "sync",
        "mirror_dir": str(source) if config.action == "index" else None,
        "source": WWPDB if config.action == "sync" else "institutional",
        "counts": counts,
        "builder": {"version": 1, "gemmi": gemmi.__version__, "sqlite": sqlite3.sqlite_version},
        "sequence_index": {"type": "full_membership", "mmseqs_version": None},
    }
    if config.build_mmseqs:
        program = shutil.which("mmseqs")
        if not program:
            raise RuntimeError(
                "MMseqs2 requested but not installed. Omit build_mmseqs for the built-in sequence index."
            )
        if not (directory / "chains.fasta").stat().st_size:
            raise ValueError("No canonical protein sequences available for MMseqs2")
        report_stage("mmseqs", summary="Building MMseqs2 targets for all indexed protein chains")
        build["sequence_index"]["mmseqs_version"] = subprocess.check_output(
            [program, "version"], text=True
        ).strip()
        subprocess.run(
            [program, "createdb", "chains.fasta", "chains_db", "--shuffle", "0", "--dbtype", "1"],
            cwd=directory,
            check=True,
        )
        if not (directory / "chains_db.dbtype").is_file():
            raise ValueError("MMseqs2 did not publish its database type")
    build["files"] = {f.name: file_sha256(f) for f in sorted(directory.iterdir()) if f.is_file()}
    return build


def _diff(previous: Snapshot | None, current: Snapshot):
    def inventory(chosen):
        if not chosen:
            return {}
        with closing(chosen.connect()) as db:
            return dict(db.execute("SELECT id,sha256 FROM entries"))

    old, new = inventory(previous), inventory(current)
    return {
        "added": sorted(new.keys() - old.keys()),
        "removed": sorted(old.keys() - new.keys()),
        "revised": sorted(k for k in old.keys() & new.keys() if old[k] != new[k]),
    }


@contextmanager
def _writer(root: Path, name: str):
    """Serialize writes without taking a lock on any reader or Fold installation."""
    from caddforge.core.execution_state import ExecutionUncertainError, submission_lock

    locks = namespace(root) / ".locks"
    with ExitStack() as stack:
        # Every Structure writer uses this same lock, including mixed installations.
        try:
            stack.enter_context(submission_lock(locks, lock_name=name + ".lock"))
        except ExecutionUncertainError as exc:
            raise RuntimeError(f"Another Structure database {name} is in progress") from exc
        # The shared O_EXCL lease also protects mounts with only local flock.
        with exclusive_lock(
            locks / (name + ".lease"), {"resource": "pdb_mmcif", "operation": name}
        ):
            yield


def _activate(root: Path, previous: str | None, selected: str):
    """Compare and publish under one short lock after the expensive build."""
    with _writer(root, "activation"):
        current = active(root)
        if current == selected:
            return
        if current != previous:
            message = "The active coordinate snapshot changed during this operation. Review the staged generation before explicitly activating it."
            raise ReviewRequired(
                message,
                issues=[
                    {
                        "code": "activation_changed",
                        "message": message,
                        "previous_snapshot": previous,
                        "active_snapshot": current,
                        "candidate_snapshot": selected,
                    }
                ],
            )
        _manifest(root, selected)
        atomic_write_json(
            namespace(root) / "active.json", {"schema_version": 1, "snapshot": selected}
        )


def sync_command(previous: Snapshot | None, target: Path):
    # No --delete, no user-supplied rsync module, and never a published target.
    args = ["rsync", "-rt", "--port=33444", "--timeout=300", "--contimeout=60"]
    if previous and previous.manifest["managed"]:
        args.append("--link-dest=" + str(previous.coordinates))
    return [*args, WWPDB, str(target) + "/"]


def install(config: DatabasesConfig, previous: Snapshot | None):
    root = namespace(config.databases_dir)
    snapshots = root / "snapshots"
    snapshots.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root, prefix=".staging-") as tmp:
        stage = Path(tmp) / "build"
        stage.mkdir()
        if config.action == "sync":
            source = stage / "coordinates"
            source.mkdir()
            report_stage("mirror", summary="Staging a new wwPDB mmCIF mirror generation")
            subprocess.run(sync_command(previous, source), check=True)
        else:
            source = config.mirror_dir
            if source.resolve().is_relative_to(root.resolve()) or root.resolve().is_relative_to(
                source.resolve()
            ):
                raise ValueError(
                    "Keep the managed database namespace separate from the read-only coordinate tree"
                )
        data = canonical_json(_build(stage, source, config))
        key = digest(data)
        (stage / "install_manifest.json").write_bytes(data)
        (stage / "READY").write_text(key + "\n")
        try:
            os.rename(stage, snapshots / key)
        except OSError:
            # Another indexer may have concurrently published identical content.
            if not (snapshots / key).is_dir():
                raise
        return snapshot(config.databases_dir, key)


def _catalogue(root: Path) -> dict:
    """Report one consistent view of the catalogue without blocking coordinate recovery."""
    try:
        info = read_active(root)
        if (
            not isinstance(info, dict)
            or info.get("schema_version") != ACTIVE_SCHEMA_VERSION
            or not isinstance(info.get("databases"), dict)
            or not all(isinstance(item, dict) for item in info["databases"].values())
        ):
            raise ValueError("Invalid catalogue activation record")
        databases = info["databases"]
    except (OSError, ValueError) as exc:
        return {
            "catalogue_error": str(exc),
            "databases": None,
            "pdb100": {"status": "unavailable", "role": "templates", "reason": str(exc)},
        }
    recorded = databases.get("pdb100")
    if recorded is None:
        return {"databases": databases, "pdb100": {"status": "inactive", "role": "templates"}}
    try:
        version = recorded["version"]
        if not isinstance(version, str) or not re.fullmatch(r"[a-zA-Z0-9_.-]+", version):
            raise ValueError("Invalid PDB100 version")
        if recorded.get("role", "templates") != "templates":
            raise ValueError("PDB100 is activated with a different database role")
        entry = resolve_installed(root, "pdb100", version)
        if recorded.get("manifest_sha256") != entry["manifest_sha256"]:
            raise ValueError("PDB100 activation and installed manifest differ")
        status = {
            "status": "installed",
            "role": "templates",
            "version": version,
            "manifest_sha256": entry["manifest_sha256"],
        }
    except (RuntimeError, ValueError, OSError, KeyError, TypeError) as exc:
        status = {"status": "unavailable", "role": "templates", "reason": str(exc)}
    return {"databases": databases, "pdb100": status}


def execute_coordinates(config: DatabasesConfig, out: Output) -> None:
    """Execute one coordinate operation without altering the catalogue activation."""
    if config.action == "install":
        raise ValueError("Use the catalogue job runner for an installation")
    root = config.databases_dir
    key = active(root)
    report = {
        "schema_version": 1,
        "action": config.action,
        "previous_snapshot": key,
        **_catalogue(root),
    }
    staging = config.action == "prefetch" and config.snapshot is not None
    try:
        previous = snapshot(root, key) if key and not staging else None
    except (ValueError, OSError) as exc:
        if config.action != "activate":
            raise
        # Permit an explicit rollback to a separately verified generation.
        # Never claim a diff against an unreadable or damaged index.
        report["previous_error"] = str(exc)
        previous = None
    selected = None
    if staging:
        report.update(_stage_coordinates(config))
        out.metrics.update(
            prefetch_snapshot=report["snapshot"],
            unique_coordinate_bytes=report["unique_coordinate_bytes"],
            estimated_new_object_bytes=report["estimated_new_object_bytes"],
        )
    elif config.action == "prefetch" and config.preview_only:
        report.update(dry_run=True, requests=[r.model_dump(mode="json") for r in config.prefetch])
    elif config.action == "prefetch":
        items = []
        for request in config.prefetch:
            _, record = resolve(FetchConfig(**request.model_dump(), cache_dir=config.cache_dir))
            items.append(record)
        report["prefetched"] = items
    elif config.action == "sync" and config.preview_only:
        report.update(
            dry_run=True,
            command=sync_command(previous, Path("STAGING/coordinates")),
            scope="Entire wwPDB mmCIF archive. Reserve space for a complete snapshot before synchronization.",
        )
    elif config.action == "sync":
        with _writer(root, "sync"):
            selected = install(config, previous)
    elif config.action == "index":
        selected = install(config, previous)
    elif config.action == "activate":
        selected = snapshot(root, config.snapshot)
    if selected:
        report.update(
            snapshot=selected.key,
            manifest=selected.manifest,
            changes=None if "previous_error" in report else _diff(previous, selected),
        )
        if config.activate or config.action == "activate":
            _activate(root, key, selected.key)
            key = selected.key
    elif previous:
        report.update(snapshot=previous.key, manifest=previous.manifest)
    report["active_snapshot"] = key
    out.json("install_report", "install_report.json", report)
    out.json(
        "active_databases",
        "active.json",
        {"schema_version": 1, "databases": report["databases"], "snapshot": key},
    )
    out.metrics.update(action=config.action, snapshot=key or "none")
