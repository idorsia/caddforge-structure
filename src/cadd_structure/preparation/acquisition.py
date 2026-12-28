"""Pin experimental evidence before interpretation. Network access is explicit."""

from __future__ import annotations

import gzip
import io
import json
import math
import os
import re
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from contextlib import ExitStack, contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING
from uuid import uuid4

import gemmi
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from .config import FetchConfig, accession
from .runtime import Output, StructureWorkflow, digest

if TYPE_CHECKING:
    from ..databases.coordinates import IndexedCoordinate

MAX_BYTES = 256 * 1024 * 1024


def bounded(stream, limit: int) -> bytes:
    data = stream.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"Source exceeds {limit} byte limit")
    if not data:
        raise ValueError("Empty source")
    return data


def read_bytes(path: Path, limit: int = MAX_BYTES) -> bytes:
    with path.open("rb") as stream:
        return bounded(stream, limit)


def decode(data: bytes, limit: int = MAX_BYTES) -> bytes:
    if data.startswith(b"\x1f\x8b"):
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
            return bounded(stream, limit)
    return data


def download(url: str, limit: int, body: bytes | None = None) -> tuple[bytes, dict]:
    """Bounded retries for public endpoints. Never transmit a local file."""
    request = urllib.request.Request(
        url,
        data=body,
        headers={"User-Agent": "CADDForge-Structure/0.1", "Accept-Encoding": "identity"},
    )
    if body is not None:
        request.add_header("Content-Type", "application/json")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                if response.status == 204 and body is not None:
                    return b"", {"url": url, "status": 204}
                size = response.headers.get("Content-Length")
                if size and int(size) > limit:
                    raise ValueError("Download exceeds configured size")
                data = bounded(response, limit)
                if size and len(data) != int(size):
                    raise OSError("Truncated download")
                return data, {
                    "url": url,
                    "status": response.status,
                    "etag": response.headers.get("ETag"),
                    "last_modified": response.headers.get("Last-Modified"),
                }
        except OSError as exc:
            if attempt == 2 or (
                isinstance(exc, urllib.error.HTTPError)
                and exc.code not in (408, 425, 429, 500, 502, 503, 504)
            ):
                raise
            time.sleep(2**attempt)
    raise AssertionError("Unreachable")


def endpoint(config: FetchConfig) -> str:
    code = config.identifier
    assert code
    middle = code[-3:-1]
    if config.resource == "sifts":
        return f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{code}"
    if config.resource == "sifts_residues":
        return f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{code}.xml.gz"
    if config.resource == "validation":
        return f"https://files.wwpdb.org/pub/pdb/validation_reports/{middle}/{code}/{code}_validation.xml.gz"
    if config.resource in {"map_2fo_fc", "map_fo_fc"}:
        name = "2fo-fc" if config.resource == "map_2fo_fc" else "fo-fc"
        return f"https://files.rcsb.org/pub/pdb/validation_reports/{middle}/{code}/{code}_validation_{name}_map_coef.cif.gz"
    if config.provider == "rcsb":
        return {
            "coordinates": f"https://files.rcsb.org/download/{code}.cif.gz",
            "assembly": f"https://files.rcsb.org/download/{code}-assembly{config.assembly_id}.cif.gz",
            "ccd": f"https://files.rcsb.org/ligands/download/{code}.cif",
            "metadata": f"https://data.rcsb.org/rest/v1/core/entry/{code}",
            "structure_factors": f"https://files.rcsb.org/download/{code}-sf.cif.gz",
        }[config.resource]
    return {
        "coordinates": f"https://www.ebi.ac.uk/pdbe/entry-files/download/{code}.cif",
        "assembly": f"https://www.ebi.ac.uk/pdbe/entry-files/download/{code}-assembly-{config.assembly_id}.cif.gz",
        "ccd": f"https://www.ebi.ac.uk/pdbe/static/files/pdbechem_v2/{code}.cif",
        "metadata": f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/{code}",
        "structure_factors": f"https://www.ebi.ac.uk/pdbe/entry-files/download/r{code}sf.ent",
    }[config.resource]


def _verify_identity(code: str | None, observed: str | None, resource: str):
    if not code:
        return
    if not observed:
        raise ValueError(f"{resource} is missing a verifiable identifier")
    matched = observed.upper() == code if resource == "ccd" else accession(observed) == code
    if not matched:
        raise ValueError(f"Expected {code}, received {observed}")


def _assembly_proof(expanded, parent: bytes, cfg: FetchConfig):
    """Some wwPDB assembly files use XXXX and omit all deposited connection records.

    Check the actual coordinates, including alternate sites and waters, against
    the biological operators of the separately identified deposited parent.
    """
    block = gemmi.cif.read_string(decode(parent, cfg.max_bytes)).sole_block()
    entry = gemmi.cif.as_string(block.find_value("_entry.id") or block.name)
    _verify_identity(cfg.identifier, entry, "coordinates")
    st = gemmi.make_structure_from_block(block)
    assembly = next((a for a in st.assemblies if a.name == str(cfg.assembly_id)), None)
    if assembly is None or len(st) != len(expanded):
        raise ValueError("Assembly ID or model inventory does not match deposited parent")
    count = 0
    for original, observed in zip(st, expanded, strict=True):
        expected = gemmi.make_assembly(assembly, original, gemmi.HowToNameCopiedChain.AddNumber)
        positions = defaultdict(list)
        for model, record in ((expected, True), (observed, False)):
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        key = (
                            residue.name,
                            residue.seqid.num,
                            residue.seqid.icode,
                            atom.name,
                            atom.altloc,
                            atom.element.name,
                        )
                        if record:
                            positions[key].append(atom.pos.tolist())
                            continue
                        candidates = positions.get(key, [])
                        match = next(
                            (
                                i
                                for i, xyz in enumerate(candidates)
                                if math.dist(xyz, atom.pos.tolist()) <= 0.002
                            ),
                            None,
                        )
                        if match is None:
                            raise ValueError(
                                "Assembly site differs from the deposited coordinates and operators"
                            )
                        candidates.pop(match)
                        count += 1
        if any(positions.values()):
            raise ValueError("Assembly is missing deposited sites")
    return {
        "entry": entry,
        "assembly_parent_sha256": digest(parent),
        "verified_sites": count,
        "identity_method": "deposited_coordinates_and_operators",
        "tolerance_angstrom": 0.002,
    }


def xml_document(body: bytes):
    if b"<!DOCTYPE" in body or b"<!ENTITY" in body or b"\x00" in body:
        raise ValueError("Expected plain XML without DTD or entity declarations")
    return ET.fromstring(body)


def inspect_bytes(raw: bytes, cfg: FetchConfig, *, parent: bytes | None = None) -> dict:
    """Reject a wrong entry, error page or truncated payload before caching it."""
    body = decode(raw, cfg.max_bytes)
    identifier = cfg.identifier
    resource = cfg.resource
    revision = None
    if resource in ("sifts", "metadata"):
        obj = json.loads(body)
        if not isinstance(obj, dict) or not obj:
            raise ValueError("Missing metadata")
        observed = obj.get("rcsb_id") or next(iter(obj))
        if resource == "sifts" and "UniProt" not in obj.get(observed, {}):
            raise ValueError("SIFTS response has no UniProt mappings")
        fmt = "json"
    elif resource == "sifts_residues":
        root = xml_document(body)
        if (
            root.tag.split("}")[-1] != "entry"
            or root.get("dbSource") != "PDBe"
            or root.find(".//{*}residue") is None
        ):
            raise ValueError("Expected a residue-level SIFTS document")
        observed = root.get("dbAccessionId")
        revision = root.get("date")
        fmt = "xml"
    elif resource == "validation":
        root = xml_document(body)
        entry = root.find(".//Entry")
        if entry is None:
            raise ValueError("Missing wwPDB validation Entry")
        observed = entry.get("pdbid")
        fmt = "xml"
    elif resource == "structure_factors":
        doc = gemmi.cif.read_string(body)
        if not any(len(b.find_values("_refln.index_h")) for b in doc):
            raise ValueError("Missing diffraction reflections")
        observed = doc[0].find_value("_entry.id") or doc[0].name.split("sf")[0]
        fmt = "cif"
    elif resource in {"map_2fo_fc", "map_fo_fc"}:
        from .density import coefficients

        reflections, _ = coefficients(body, resource)
        observed = reflections.entry_id
        fmt = "cif"
    elif resource == "ccd" or body.lstrip().lower().startswith((b"data_", b"#")):
        block = gemmi.cif.read_string(body).sole_block()
        fmt = "cif"
        if resource == "ccd":
            observed = block.find_value("_chem_comp.id")
            if not len(block.find_values("_chem_comp_atom.atom_id")):
                raise ValueError("No CCD atom inventory")
        else:
            observed = block.find_value("_entry.id") or block.name
            table = block.find_values("_pdbx_audit_revision_history.revision_date")
            revision = table[-1] if len(table) else None
            structure = gemmi.make_structure_from_block(block)
            if not len(structure) or not structure[0].count_atom_sites():
                raise ValueError("No coordinate sites")
        if observed:
            observed = gemmi.cif.as_string(observed)
    else:
        if not cfg.input_path:
            raise ValueError("Provider did not return mmCIF coordinates")
        structure = gemmi.read_pdb_string(body)
        if not len(structure) or not structure[0].count_atom_sites():
            raise ValueError("No PDB coordinates")
        observed = dict(structure.info).get("_entry.id")
        fmt = "pdb"
    facts = {}
    if resource == "assembly":
        if parent is None or fmt != "cif":
            raise ValueError("An assembly requires a matching deposited mmCIF parent")
        facts = _assembly_proof(structure, parent, cfg)
        if observed and observed.upper() != "XXXX":
            _verify_identity(facts["entry"].lower(), observed, resource)
        facts["reported_entry"] = observed
        observed = facts["entry"]
    _verify_identity(identifier, observed, resource)
    return {
        "format": fmt,
        "entry": observed,
        "revision": revision,
        "decoded_sha256": digest(body),
        "compressed": raw.startswith(b"\x1f\x8b"),
        **facts,
    }


def mirror_file(root: Path, code: str) -> Path | None:
    """Resolve a read-only coordinate mirror, never a Fold sequence database."""
    if not root.is_dir():
        raise ValueError("Coordinate mirror directory is unavailable")
    for base in (
        root,
        root / "divided" / "mmCIF",
        root / "data" / "structures" / "divided" / "mmCIF",
    ):
        for name in (code, code.upper(), f"pdb_0000{code}" if len(code) == 4 else code):
            for suffix in (".cif.gz", ".cif", ".mmcif.gz", ".mmcif"):
                for directory in (base / code[-3:-1], base):
                    path = directory / (name + suffix)
                    if path.is_file():
                        return path
    return None


def _store(path: Path, raw: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{uuid4().hex}.pending")
    try:
        with tmp.open("xb") as f:
            f.write(raw)
            f.flush()
            os.fsync(f.fileno())
        if digest(read_bytes(tmp, len(raw))) != digest(raw):
            raise OSError("Corrupt cache write")
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _cached(cfg: FetchConfig, key: str, pinned: str | None) -> tuple[Path, bytes, dict] | None:
    """Read one complete generation. An alias never authorizes a different revision."""
    if cfg.refresh:
        return None
    for root, via in ((cfg.cache_dir, "cache"), (cfg.shared_cache_dir, "shared_cache")):
        if root is None:
            continue
        expected = pinned
        if expected is None:
            alias = root / "aliases" / f"{key}.json"
            if not alias.is_file():
                continue
            data = json.loads(read_bytes(alias, 4096))
            expected = data.get("sha256") if isinstance(data, dict) else None
        if not isinstance(expected, str) or not re.fullmatch("[a-f0-9]{64}", expected):
            raise ValueError("Invalid cache alias or digest")
        meta = root / "records" / key / f"{expected}.json"
        if pinned and not meta.is_file():
            continue
        obj = root / "objects" / expected
        if not meta.is_file() or not obj.is_file():
            raise ValueError("Incomplete cached evidence. Restore the selected cache generation.")
        record = json.loads(read_bytes(meta, 1024 * 1024))
        raw = read_bytes(obj, cfg.max_bytes)
        if (
            not isinstance(record, dict)
            or record.get("schema_version") != 1
            or record.get("sha256") != expected
            or record.get("size") != len(raw)
            or record.get("identifier") != cfg.identifier
            or record.get("resource") != cfg.resource
            or digest(raw) != expected
        ):
            raise ValueError("Corrupt cached evidence. Refresh or restore the pinned bytes.")
        record["resolved_via"] = via
        return root, raw, record
    return None


@contextmanager
def cache_request(cfg: FetchConfig, key: str, pinned: str | None):
    """Keep hits lock-free. Serialize cache fills and repeat lookup after waiting."""
    if cfg.input_path:
        yield None
        return
    hit = _cached(cfg, key, pinned)
    if hit or not cfg.cache_dir or (cfg.offline and not (cfg.database_dir or cfg.mirror_dir)):
        yield hit
        return

    from caddforge.core.execution_state import ExecutionUncertainError, submission_lock

    # Bound the number of lock files on shared storage. Parent coordinate
    # requests made inside an assembly lookup use a separate set of locks.
    name = f"{cfg.resource}-{digest(key.encode())[:3]}.lock"
    deadline = time.monotonic() + 120
    delay = 0.05
    with ExitStack() as stack:
        while True:
            try:
                stack.enter_context(submission_lock(cfg.cache_dir / ".locks", lock_name=name))
                break
            except ExecutionUncertainError as exc:
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"Timed out waiting for cache writer for {key}") from exc
                time.sleep(delay)
                delay = min(delay * 2, 1)
        yield _cached(cfg, key, pinned)


def resolve(cfg: FetchConfig, *, parent_output: Output | None = None) -> tuple[bytes, dict]:
    """A cached alias is a hint. Check bytes and resource identity on every read."""
    if len(cfg.identifiers) > 1:
        raise ValueError(
            "Resolve one resource at a time or run the fetch workflow for multiple IDs"
        )
    report_stage("resolve", summary="Resolving source and requested revision")
    if cfg.provider == "alphafold":
        from . import prediction

        return prediction.resolve(cfg, parent_output)
    if cfg.database_dir and cfg.resource == "coordinates" and not cfg.input_path:
        from ..databases.coordinates import locate

        return resolve_indexed(cfg, locate(cfg))
    return _resolve_pdb(cfg, parent_output=parent_output)


def resolve_indexed(cfg: FetchConfig, entry: IndexedCoordinate) -> tuple[bytes, dict]:
    """Use an entry from a verified catalog, shared across a batch or opened for one fetch."""
    if (
        cfg.resource != "coordinates"
        or cfg.input_path
        or cfg.provider == "alphafold"
        or entry.identifier != cfg.identifier
        or (cfg.snapshot and cfg.snapshot != entry.snapshot)
        or (cfg.expected_sha256 and cfg.expected_sha256 != entry.sha256)
    ):
        raise ValueError("Requested coordinate digest conflicts with the selected search snapshot")
    raw, record = _resolve_pdb(cfg, entry=entry)
    record["snapshot"] = entry.snapshot
    return raw, record


def _resolve_pdb(
    cfg: FetchConfig, *, parent_output: Output | None = None, entry: IndexedCoordinate | None = None
) -> tuple[bytes, dict]:
    code = cfg.identifier
    key = f"{cfg.provider}-{cfg.resource}-{code}-{cfg.assembly_id or 0}"
    pinned = entry.sha256 if entry else cfg.expected_sha256

    def inspect(raw, expected_parent=None):
        if entry and len(raw) != entry.size:
            raise ValueError("Coordinate size differs from the selected search snapshot")
        parent = None
        if cfg.resource == "assembly":
            parent, record = resolve(
                FetchConfig(
                    input_path=cfg.assembly_parent_path,
                    identifier=code,
                    provider=cfg.provider,
                    cache_dir=cfg.cache_dir,
                    shared_cache_dir=cfg.shared_cache_dir,
                    mirror_dir=cfg.mirror_dir,
                    database_dir=cfg.database_dir,
                    snapshot=cfg.snapshot,
                    offline=cfg.offline,
                    max_bytes=cfg.max_bytes,
                    refresh=cfg.refresh,
                    expected_sha256=expected_parent,
                )
            )
            if parent_output:
                parent_output.file(
                    "assembly_parent", "deposited.cif" + (".gz" if record["compressed"] else "")
                ).write_bytes(parent)
                parent_output.json("assembly_parent_record", "deposited.json", record)
        return inspect_bytes(raw, cfg, parent=parent)

    with cache_request(cfg, key, pinned) as cached:
        if cached:
            _, raw, record = cached
            facts = inspect(raw, record.get("assembly_parent_sha256"))
            if any(record.get(k) != v for k, v in facts.items()) or (
                record.get("assembly_id") != cfg.assembly_id
            ):
                raise ValueError("Cached metadata does not match the pinned input")
        else:
            raw, record = _acquire(cfg, key, pinned, entry.path if entry else None, inspect)
    return raw, record


def _acquire(cfg: FetchConfig, key, pinned, indexed, inspect):
    code = cfg.identifier
    extra = {}
    if cfg.input_path:
        raw = read_bytes(cfg.input_path, cfg.max_bytes)
        origin = "local"
        extra["filename"] = cfg.input_path.name
    else:
        mirror = indexed or (
            mirror_file(cfg.mirror_dir, code)
            if cfg.resource == "coordinates" and cfg.mirror_dir
            else None
        )
        candidate = read_bytes(mirror, cfg.max_bytes) if mirror and mirror.is_file() else None
        if candidate and (not pinned or digest(candidate) == pinned):
            raw = candidate
            origin = "mirror"
            extra["filename"] = mirror.name
        else:
            if cfg.offline:
                raise ValueError(
                    f"Offline miss for {cfg.resource} {code} ({pinned or 'no matching snapshot'}). Prefetch before dispatch."
                )
            report_stage("download", summary=f"Retrieving {cfg.resource} for {code}")
            raw, extra = download(endpoint(cfg), cfg.max_bytes)
            origin = {"sifts": "pdbe", "sifts_residues": "pdbe", "validation": "wwpdb"}.get(
                cfg.resource, cfg.provider
            )
    sha = digest(raw)
    if pinned and sha != pinned:
        raise ValueError("Source bytes differ from the pinned SHA-256")
    facts = inspect(raw)
    record = {
        "schema_version": 1,
        "origin": origin,
        "resolved_via": origin,
        "resource": cfg.resource,
        "identifier": code,
        "assembly_id": cfg.assembly_id,
        "sha256": sha,
        "size": len(raw),
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        **extra,
        **facts,
    }
    cache = cfg.cache_dir if cfg.input_path is None else None
    if cache:
        obj = cache / "objects" / sha
        if not obj.is_file() or digest(read_bytes(obj, cfg.max_bytes)) != sha:
            _store(obj, raw)
        meta = cache / "records" / key / f"{sha}.json"
        if cfg.refresh or not meta.is_file():
            atomic_write_json(meta, record)
        if not pinned:
            atomic_write_json(cache / "aliases" / f"{key}.json", {"sha256": sha})
    return raw, record


class FetchWorkflow(StructureWorkflow):
    tool_name = "fetch"

    def review_submission(self, job):
        # Slurm workers need neither mirror access nor a network. Do not mutate
        # the Pydantic instance in prepare_job: the serialized worker config can
        # be independently reconstructed by Core.
        if self.config.input_path:
            return
        if self.config.backend != "slurm":
            if self.config.database_dir:
                from ..databases.coordinates import bind_snapshot

                bind_snapshot(job, self.config)
            return
        parent = Path(job.run_directory) / "reviewed-source" / job.id
        if len(self.config.identifiers) > 1:
            config = self.config
            if config.database_dir and not config.snapshot:
                from ..databases.coordinates import bind_snapshot, bound_config

                bind_snapshot(job, config)
                config = bound_config(job, config)
            job.metadata["pinned_downloads"] = {
                code: self._pin(config.model_copy(update={"identifier": code}), parent / code)
                for code in config.identifiers
            }
            return
        job.metadata["pinned_download"] = self._pin(self.config, parent)

    def _pin(self, config, parent):
        parent.mkdir(parents=True, exist_ok=False)
        pinned = Output(parent)
        self.execute(config, pinned)
        return {
            key: {"file": path.name, "sha256": file_sha256(path)}
            for key, path in pinned.paths.items()
        }

    def execute_job(self, job, config, out):
        if config.input_path or config.backend != "slurm":
            if config.database_dir and not config.input_path:
                from ..databases.coordinates import bound_config

                config = bound_config(job, config)
            self.execute(config, out)
            return
        parent = Path(job.run_directory) / "reviewed-source" / job.id
        if len(config.identifiers) > 1:
            retained = job.metadata.get("pinned_downloads", {})
            if set(retained) != set(config.identifiers):
                raise ValueError("Missing pinned submission-host entries")
            self._batch(config, out, parent=parent, retained=retained)
            return
        self._restore(config, out, parent, job.metadata.get("pinned_download", {}))

    def _restore(self, config, out, parent, retained):
        roles = {"source", "source_record"}
        if config.provider == "alphafold":
            roles.add("prediction_metadata")
            if config.include_pae:
                roles.add("predicted_error")
        if config.resource == "assembly":
            roles.update({"assembly_parent", "assembly_parent_record"})
        if retained.keys() != roles:
            raise ValueError("Missing pinned submission-host evidence")
        for key, record in retained.items():
            name = record["file"]
            if name != Path(name).name or name in {"", ".", ".."}:
                raise ValueError("Invalid pinned resource path")
            path = out.file(key, name)
            copy_verified(parent / name, path)
            if file_sha256(path) != record["sha256"]:
                raise ValueError("Downloaded evidence changed after submission")
        meta = json.loads(out.paths["source_record"].read_bytes())
        data = read_bytes(out.paths["source"], config.max_bytes)
        original = (
            read_bytes(out.paths["assembly_parent"], config.max_bytes)
            if config.resource == "assembly"
            else None
        )
        if config.provider == "alphafold":
            from . import prediction

            facts = prediction.verify(
                data,
                config,
                meta,
                {
                    role: read_bytes(out.paths[role], config.max_bytes)
                    for role in prediction.NAMES
                    if role in out.paths
                },
            )
        else:
            facts = inspect_bytes(data, config, parent=original)
        if (
            meta["sha256"] != digest(data)
            or meta["identifier"] != config.identifier
            or meta["resource"] != config.resource
            or any(meta.get(key) != value for key, value in facts.items())
        ):
            raise ValueError("Submission evidence does not match the requested resource")
        out.metrics.update(sha256=meta["sha256"], bytes=len(data), origin="submission_host")
        out.extra["resource"] = config.resource

    def execute(self, config: FetchConfig, out: Output):
        if len(config.identifiers) > 1:
            self._batch(config, out)
            return
        raw, record = resolve(config, parent_output=out)
        name = config.resource + "." + record["format"] + (".gz" if record["compressed"] else "")
        out.file("source", name).write_bytes(raw)
        out.json("source_record", "source.json", record)
        out.metrics.update(sha256=record["sha256"], bytes=len(raw), origin=record["resolved_via"])
        out.extra["resource"] = config.resource

    def _batch(self, config, out, *, parent=None, retained=None):
        """Verify each entry as an ordinary fetch and publish a single ordered collection."""
        from .batch import publish_sources, source_row

        rows = []
        codes = config.identifiers
        for index, code in enumerate(codes):
            report_stage("fetch", summary=f"Fetching {code.upper()} ({index + 1} of {len(codes)})")
            member = config.model_copy(update={"identifier": code})
            child = Output(out.root / "inputs" / code)
            if retained is None:
                self.execute(member, child)
            else:
                self._restore(member, child, parent / code, retained[code])
            source = child.paths["source"]
            out.paths[f"source_{index}"] = source.rename(
                source.with_name(code + "".join(source.suffixes))
            )
            receipt = child.paths["source_record"]
            out.paths[f"receipt_{index}"] = receipt
            rows.append(source_row(out, index, json.loads(receipt.read_bytes())))
        publish_sources(out, rows, downloads=True)
        out.extra["identifiers"] = codes
