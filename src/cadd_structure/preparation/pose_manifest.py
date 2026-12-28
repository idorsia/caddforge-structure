"""Read current and legacy prediction manifests without importing simulation or folding engines."""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path

from caddforge.core.molecule_files import iter_sdf_records_from_lines

from ..manifest import (
    CAMPAIGN_SCHEMA_NAME,
    MICROSTATE_COLUMNS,
    POSE_COLUMNS,
    SCHEMA_NAME,
    SCHEMA_VERSION,
    is_usable,
)
from .acquisition import read_bytes
from .config import ImportPoseConfig
from .package import parse_json
from .runtime import ReviewRequired, canonical_json, digest

# A selection can span two results directories. Never mix generations of
# the file contract, even when both declare version 1 and share a pose ID.
SCHEMAS = {
    SCHEMA_NAME: (CAMPAIGN_SCHEMA_NAME, "structure/predict"),
    "cadd_fold.pose_manifest": ("cadd_fold.cofoldia_hypotheses", "fold/predict"),
}
ORIGINS = frozenset(origin for _, origin in SCHEMAS.values())
MIB = 1024**2
FILES = {
    "complex_file": "complex.cif",
    "receptor_file": "receptor.pdb",
    "pose_file": "ligand.sdf",
    "atom_map_file": "atom_map.json",
    "qc_file": "qc.json",
    "native_confidence_file": "confidence.json",
}
LIBRARY = "authoritative_ligand_file"
CAMPAIGN_FILES = ("pose_file", "receptor_file", "complex_file", "qc_file", "atom_map_file")
IDENTITY = (
    "pose_id",
    "ligand_id",
    "microstate_id",
    "engine",
    "seed",
    "sample",
    "source",
    "source_record_index",
    "qc_class",
    "qc_flags",
)


def _local(directory: Path, name: str, limit=64 * MIB):
    path = directory / name
    if not path.is_relative_to(directory) or path.resolve() != path or not path.is_file():
        raise ValueError(f"Missing or unsafe Fold artifact: {name}")
    return read_bytes(path, limit)


def _checked_hash(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value):
        raise ValueError("Expected a reviewed SHA-256 in the prediction provenance")
    return value


def _one(entries, description):
    entries = list(entries)
    if len(entries) != 1:
        raise ValueError(f"Expected exactly one {description}, found {len(entries)}")
    return entries[0]


def _select(data, name, pose_id, columns=None):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8"), newline=""))
    header = reader.fieldnames or []
    if (
        (columns is not None and columns != header)
        or len(set(header)) != len(header)
        or not set(IDENTITY) <= set(header)
    ):
        raise ValueError(f"Unexpected {name} columns")
    selected = _one(
        (r for r in reader if r["pose_id"] == pose_id), f"record for {pose_id} in {name}"
    )
    if None in selected or None in selected.values():
        raise ValueError(f"Malformed {name} record")
    return selected


def _manifest(path, pose_id, *, campaign=False):
    name = "hypotheses.csv" if campaign else "usable_pose_manifest.csv"
    if path.name != name:
        raise ValueError(f"Select the committed {name} in its published results directory")
    schema_name = "hypotheses.schema.json" if campaign else "pose_manifest.schema.json"
    schema = parse_json(_local(path.parent, schema_name, MIB))
    family = schema.get("schema")
    allowed = {item[0] for item in SCHEMAS.values()} if campaign else SCHEMAS
    if (
        not isinstance(family, str)
        or family not in allowed
        or type(schema.get("version")) is not int
        or schema["version"] != SCHEMA_VERSION
        or schema.get("record_index") != "one-based"
    ):
        raise ValueError(f"Unsupported {name} schema")
    checks = _local(path.parent, "manifest_checksums.json")
    table = parse_json(checks)
    if table.get("algorithm") != "sha256":
        raise ValueError("Expected Fold SHA-256 file checksums")
    data = _local(path.parent, name)
    columns = None if campaign else schema["columns"]
    if family == SCHEMA_NAME and columns != list(POSE_COLUMNS):
        raise ValueError("Prediction columns do not match the published Structure contract")
    row = _select(data, name, pose_id, columns)
    if row["source"] != "cofold" or not row.get("complex_file") or row.get("parent_id"):
        raise ReviewRequired(
            "Select a cofolded pose with a paired original complex. Redocked poses require their own chemistry and coordinate review."
        )
    record = {
        "schema": family,
        "schema_sha256": digest(canonical_json(schema)),
        "version": 1,
        "row": row,
        "sha256": digest(data),
        "checksums_sha256": digest(checks),
    }
    if not campaign:
        audit = _local(path.parent, "pose_manifest.csv")
        if row != _select(audit, "pose_manifest.csv", pose_id, columns):
            raise ValueError("Usable pose and audit manifest disagree")
        record["audit_sha256"] = digest(audit)
    keys = CAMPAIGN_FILES if campaign else (*FILES, LIBRARY)
    record["files"] = {key: _checked_hash(table["files"].get(row[key])) for key in keys}
    return record


def _provenance(data, manifest, reason):
    source = parse_json(data)
    row = manifest["row"]
    reviewed = source["reviewed_inputs"]
    if row["ensemble_complete"] == "0":
        if source.get("allow_partial_ensemble") is not True or not (reason or "").strip():
            raise ReviewRequired(
                "An incomplete ensemble requires Fold approval and a review rationale"
            )
    elif row["ensemble_complete"] != "1" or reason is not None:
        raise ValueError("Ensemble completion flag and review rationale are inconsistent")
    if reviewed["ligands"]["sha256"] != manifest["files"][LIBRARY]:
        raise ValueError("Fold ligand library differs from its reviewed input")

    def engine(items):
        return _one((e for e in items if e["engine"] == row["engine"]), "matching Fold engine")

    pack = engine(reviewed["engines"])
    run = engine(source["engines"])
    if str(run["version"]) != row["engine_version"] or not row["engine_version"]:
        raise ValueError("Engine version differs from the selected prediction")
    assets = {}
    for key, artifact in pack["assets"].items():
        sha = _checked_hash(artifact["sha256"])
        if artifact.get("consumed") and run.get("assets", {}).get(key, {}).get("sha256") != sha:
            raise ValueError(f"Fold engine asset differs from review: {key}")
        assets[key] = {
            k: v
            for k, v in artifact.items()
            if k in {"sha256", "size_bytes", "digest_source", "consumed"}
        }
    # Engine environments and invocation commands can contain private paths and
    # credentials. Keep reviewed digests and settings, never invoke an engine.
    chains = {}
    for group, alignments in source["msa_chains"].items():
        chains[group] = {
            key: _checked_hash(reviewed["msas"].get(value)) if value else None
            for key, value in alignments.items()
        }
    templates = []
    for template in reviewed["templates"]:
        _checked_hash(template["sha256"])
        templates.append({key: value for key, value in template.items() if key != "path"})
    return {
        "sha256": digest(data),
        "created_at": source["created_at"],
        "allow_partial_ensemble": source["allow_partial_ensemble"],
        "msa_policy": source["msa_policy"],
        "msa_chains": chains,
        "msa_manifest_sha256": (reviewed.get("msa_manifest") or {}).get("sha256"),
        "templates": templates,
        "pocket_residues": source.get("pocket_residues"),
        "engine": {
            k: run[k]
            for k in (
                "engine",
                "version",
                "seeds",
                "diffusion_samples",
                "sample_meaning",
                "template_usage",
                "unsupported_inputs",
                "returncode",
            )
            if k in run
        },
        "assets": assets,
        "env_pack_sha256": _checked_hash(pack["env_pack_sha256"]),
    }


def _ensemble(root, manifest, provenance):
    """Cross-check the selected microstate against every requested engine and the audit CSV."""
    selected = manifest["row"]
    engines = provenance["engines"]
    settings = {engine["engine"]: engine for engine in engines}
    reviewed = provenance["reviewed_inputs"]["engines"]
    if (
        not settings
        or len(settings) != len(engines)
        or len(reviewed) != len(engines)
        or set(settings) != {engine["engine"] for engine in reviewed}
        or type(provenance.get("allow_partial_ensemble")) is not bool
    ):
        raise ValueError("Prediction engine inventory differs from the reviewed inputs")
    audit = _local(root, "pose_manifest.csv")
    if digest(audit) != manifest["audit_sha256"]:
        raise ValueError("Prediction audit changed during review")
    summary = _local(root, "microstates.csv")
    reader = csv.DictReader(io.StringIO(summary.decode("utf-8"), newline=""))
    if reader.fieldnames != list(MICROSTATE_COLUMNS):
        raise ValueError("Unsupported prediction microstate summary")
    records = {}
    for row in reader:
        if row["microstate_id"] != selected["microstate_id"]:
            continue
        name = row["engine"]
        if name in records or name not in settings or None in row or None in row.values():
            raise ValueError("Ambiguous prediction microstate summary")
        records[name] = row
    if set(records) != set(settings):
        raise ValueError("Missing prediction microstate summary")
    grouped = {name: {} for name in settings}
    for row in csv.DictReader(io.StringIO(audit.decode("utf-8"), newline="")):
        if row["microstate_id"] != selected["microstate_id"]:
            continue
        name = row["engine"]
        member = (row["seed"], row["sample"])
        if (
            name not in grouped
            or member in grouped[name]
            or None in row
            or None in row.values()
            or row["source"] != "cofold"
            or row["engine_version"] != str(settings[name]["version"])
            or any(
                row[key] != selected[key]
                for key in ("ligand_id", "authoritative_record_index", "ensemble_complete")
            )
        ):
            raise ValueError("Inconsistent prediction member in the ensemble audit")
        grouped[name][member] = row
    complete = True
    for name, rows in grouped.items():
        run, record = settings[name], records[name]
        seeds, samples = run["seeds"], run["diffusion_samples"]
        if (
            not isinstance(seeds, list)
            or not seeds
            or not all(type(seed) is int for seed in seeds)
            or len(set(seeds)) != len(seeds)
            or type(samples) is not int
            or samples < 1
        ):
            raise ValueError("Invalid ensemble seeds or sample count")
        valid_seeds = {str(seed) for seed in seeds}
        if any(
            seed not in valid_seeds
            or not re.fullmatch(r"[1-9][0-9]*", sample)
            or int(sample) > samples
            for seed, sample in rows
        ):
            raise ValueError("Prediction member was not requested in the ensemble")
        expected = len(seeds) * samples
        errors = sum(bool(row["execution_error"]) for row in rows.values())
        produced = len(rows) - errors
        usable = sum(
            is_usable(
                {**row, "ensemble_complete": row["ensemble_complete"] == "1"},
                allow_partial_ensemble=provenance["allow_partial_ensemble"],
            )
            for row in rows.values()
        )
        counts = {
            "expected_members": expected,
            "produced_members": produced,
            "missing_members": expected - produced,
            "execution_errors": errors,
            "execution_complete": int(expected == produced),
            "poses": len(rows),
            "usable_poses": usable,
        }
        if (
            any(record[key] != str(value) for key, value in counts.items())
            or any(
                record[key] != selected[key] for key in ("ligand_id", "authoritative_record_index")
            )
            or record["status"]
            != ("usable" if usable else "no_valid_pose" if produced else "no_output")
        ):
            raise ValueError("Prediction ensemble counts differ from the audit")
        complete &= expected == produced
    if complete != (selected["ensemble_complete"] == "1"):
        raise ValueError("Prediction ensemble completion differs from the audit")
    return {"summary_sha256": digest(summary), "engines": records}


def _library_record(data, index):
    records = iter_sdf_records_from_lines(io.TextIOWrapper(io.BytesIO(data), encoding="utf-8"))
    for i, record in enumerate(records, 1):
        if i == index:
            if len(record) > 2 * MIB:
                raise ValueError("Selected ligand record is too large")
            return record
    raise ValueError("Authoritative ligand record index is outside the Fold library")


def capture(config: ImportPoseConfig, directory: Path):
    """Freeze only the selected prediction before dispatch to an offline worker."""
    root = config.manifest_path.parent
    campaign = (
        _manifest(config.hypotheses_path, config.pose_id, campaign=True)
        if config.hypotheses_path
        else None
    )
    manifest = _manifest(config.manifest_path, config.pose_id)
    row = manifest["row"]
    if row["qc_class"] == "identity_only":
        raise ReviewRequired(
            "Only ligand identity was checked. Import a prediction assessed with qc.run_posebusters enabled."
        )
    if (
        row["qc_class"] not in {"repairable", "plausible"}
        or row["execution_error"]
        or row["source_record_index"] != "1"
    ):
        raise ReviewRequired("A nonfatal, assessed single-record Fold pose is required")
    # Only compare the published digest table. Never resolve campaign paths,
    # which often deliberately refer to ancestors of the results directory.
    if campaign and (
        campaign["schema"] != SCHEMAS[manifest["schema"]][0]
        or any(row[k] != campaign["row"][k] for k in IDENTITY)
        or any(manifest["files"][k] != campaign["files"][k] for k in CAMPAIGN_FILES)
    ):
        raise ValueError("Cofoldia selection differs from the original Fold prediction")
    if config.pose_id != "{microstate_id}__{engine}__seed{seed}__sample{sample}".format(**row):
        raise ValueError("Pose identifier differs from the selected ensemble member")
    directory.mkdir(exist_ok=False, parents=True)
    raw_provenance = _local(root, "provenance.json")
    provenance = _provenance(raw_provenance, manifest, config.partial_ensemble_reason)
    if manifest["schema"] == SCHEMA_NAME:
        provenance["ensemble"] = _ensemble(root, manifest, parse_json(raw_provenance))
    data = {
        "manifest": manifest,
        "campaign": campaign,
        "provenance": provenance,
        "partial_ensemble_reason": config.partial_ensemble_reason,
    }
    for key, filename in {**FILES, LIBRARY: "ligands.sdf"}.items():
        relative = (
            f"poses/{row['engine']}/{row['microstate_id']}/{row['pose_id']}/{filename}"
            if key != LIBRARY
            else "inputs/ligands.sdf"
        )
        if row[key] != relative:
            raise ValueError(f"Unexpected published path for {key}")
        limit = 256 * MIB if key in {LIBRARY, "complex_file", "receptor_file"} else 4 * MIB
        content = _local(root, relative, limit)
        if digest(content) != manifest["files"][key]:
            raise ValueError(f"Fold checksum mismatch: {key}")
        if key == LIBRARY:
            data["authoritative_sdf"] = _library_record(
                content, int(row["authoritative_record_index"])
            )
        elif key in {"complex_file", "receptor_file"}:
            (directory / filename).write_bytes(content)
        else:
            data[key] = content.decode("utf-8")
    payload = canonical_json(data)
    if len(payload) > 14 * MIB:
        raise ValueError("Selected Fold evidence exceeds 14 MiB")
    (directory / "selection.json").write_bytes(payload)
    return digest(payload)
