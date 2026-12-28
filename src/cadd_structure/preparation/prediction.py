"""ModelCIF confidence and source-bound AlphaFold DB monomer evidence.

Quality estimates describe the source prediction. They are not transferred to
new atoms or treated as experimental validation of an edited structure.
"""

from __future__ import annotations

import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

import gemmi
from caddforge.core.filesystem import atomic_write_json
from caddforge.core.reporting import report_stage

from . import acquisition
from .config import PREDICTION_INPUTS, FetchConfig
from .runtime import ReviewRequired, digest

if TYPE_CHECKING:
    from .model import Model

HOST = "https://alphafold.ebi.ac.uk"
NAMES = {"prediction_metadata": "prediction.json", "predicted_error": "pae.json"}
MAX_API = 16 * 1024**2
MAX_PAE = 64 * 1024**2


def _value(value, maximum=100):
    if isinstance(value, bool):
        raise TypeError("Invalid confidence value")
    score = float(value)
    if not math.isfinite(score) or not 0 <= score <= maximum:
        raise ValueError("Out-of-range confidence or error")
    return score


def _metadata(data: bytes, code: str, requested: str | None):
    entries = json.loads(data)
    if not isinstance(entries, list) or any(not isinstance(row, dict) for row in entries):
        raise ValueError("Malformed AlphaFold DB prediction response")
    matched = []
    for row in entries:
        if row.get("isComplex") or row.get("uniprotAccession") != code:
            continue
        key = row.get("modelEntityId") or row.get("entryId", "")
        if not re.fullmatch("AF-" + re.escape(code) + r"-F[1-9]\d{0,5}", key):
            continue
        if requested and key != requested:
            continue
        if row.get("entryId", key) != key:
            raise ValueError("Conflicting AlphaFold DB entity identifiers")
        version = row["latestVersion"]
        if type(version) is not int or version < 1:
            raise ValueError("Invalid AlphaFold DB version")
        matched.append((key, version, row))
    if not matched:
        raise ReviewRequired("No matching AlphaFold DB monomer for this accession and entity")
    if len(matched) > 1:
        raise ReviewRequired(
            "Select a prediction_id from the returned models: "
            + ", ".join(key for key, _, _ in matched)
        )
    return matched[0]


def _url(key, version, row, kind):
    # Only consume the two supported API-provided resource types and the
    # exact versioned public entity. Do not resolve arbitrary metadata URLs.
    field, suffix = {
        "cif": ("cifUrl", "model_v%d.cif"),
        "pae": ("paeDocUrl", "predicted_aligned_error_v%d.json"),
    }[kind]
    expected = f"{HOST}/files/{key}-" + suffix % version
    if row.get(field) != expected:
        raise ValueError(f"Missing or mismatched AlphaFold DB {field} for {key} v{version}")
    return row[field]


def _pae(data: bytes, count: int):
    value = json.loads(data)
    if not isinstance(value, list) or len(value) != 1 or not isinstance(value[0], dict):
        raise ValueError("Malformed predicted aligned error document")
    maximum = _value(value[0]["max_predicted_aligned_error"], maximum=1000)
    matrix = value[0]["predicted_aligned_error"]
    if not maximum or not isinstance(matrix, list) or len(matrix) != count:
        raise ValueError("Predicted aligned error dimensions differ from sequence")
    means = []
    for item in matrix:
        if not isinstance(item, list) or len(item) != count:
            raise ValueError("Expected a square predicted aligned error matrix")
        if any(type(n) not in {int, float} for n in item):
            raise ValueError("Expected numeric predicted errors")
        means.append(math.fsum(_value(n, maximum) for n in item) / count)
    return {
        "size": count,
        "maximum_angstrom": maximum,
        "mean_angstrom": math.fsum(means) / count,
        "axes": "Original sequence order in both dimensions. Directional matrix retained without symmetrization.",
    }


def _facts(raw: bytes, cfg: FetchConfig, files: dict[str, bytes]):
    from .model import rows

    if set(files) != (
        {"prediction_metadata", "predicted_error"} if cfg.include_pae else {"prediction_metadata"}
    ):
        raise ValueError("Missing or unexpected prediction evidence")
    code = cfg.identifier
    key, version, row = _metadata(files["prediction_metadata"], code, cfg.prediction_id)
    model_url = _url(key, version, row, "cif")
    block = gemmi.cif.read_string(acquisition.decode(raw, cfg.max_bytes)).sole_block()
    structures = gemmi.make_structure_from_block(block)
    if (
        block.find_value("_entry.id") != key
        or len(structures) != 1
        or not structures[0].count_atom_sites()
        or not any(
            x.get("database_id") == "AlphaFoldDB" and x.get("database_code") == key
            for x in rows(block, "_database_2.")
        )
    ):
        raise ValueError("Mismatched AlphaFold DB ModelCIF or unexpected model count")
    revisions = list(rows(block, "_pdbx_audit_revision_history."))
    if not revisions or int(revisions[-1]["major_revision"]) != version:
        raise ValueError("AlphaFold DB coordinate revision differs from the API version")
    sequence = row.get("sequence") or row.get("uniprotSequence")
    start = row.get("sequenceStart", row.get("uniprotStart"))
    end = row.get("sequenceEnd", row.get("uniprotEnd"))
    if (
        not isinstance(sequence, str)
        or not re.fullmatch("[A-Z]+", sequence)
        or type(start) is not int
        or type(end) is not int
        or not 1 <= start <= end
    ):
        raise ValueError("Invalid AlphaFold DB target sequence or range")
    polymers = list(rows(block, "_entity_poly."))
    if len(polymers) != 1:
        raise ValueError("Expected one AlphaFold DB polymer")
    observed = "".join(polymers[0]["pdbx_seq_one_letter_code_can"].split())
    if len(observed) != end - start + 1 or observed != (
        sequence if len(sequence) == len(observed) else sequence[start - 1 : end]
    ):
        raise ValueError("AlphaFold DB sequence or range differs from the model")
    details = list(rows(block, "_ma_target_ref_db_details."))
    if (
        len(details) != 1
        or details[0].get("db_accession") not in {code, code.split("-")[0]}
        or int(details[0]["seq_db_align_begin"]) != start
        or int(details[0]["seq_db_align_end"]) != end
    ):
        raise ValueError("AlphaFold DB target accession or modelled range differs from metadata")
    local, global_score = confidence(block, structures[0].num)
    chain = row.get("chainId", "A")
    expected = {(chain, str(i + 1)) for i in range(len(observed))}
    if set(local) != expected or global_score is None:
        raise ValueError("Predicted confidence does not cover exactly one monomer")
    from_api = (
        _value(row["globalMetricValue"]) if row.get("globalMetricValue") is not None else None
    )
    mean = math.fsum(score for _, score in local.values()) / len(local)
    if abs(mean - global_score) > 0.011:
        raise ValueError("Global ModelCIF pLDDT differs from the recorded local scores")
    for atom in rows(block, "_atom_site."):
        key_atom = atom["label_asym_id"], atom["label_seq_id"]
        if (
            key_atom not in local
            or abs(_value(atom["B_iso_or_equiv"]) - local[key_atom][1]) > 0.011
        ):
            raise ValueError("Atom confidence differs from the recorded local pLDDT")
    identities = {
        (r["label_asym_id"], r["label_seq_id"]): r["label_comp_id"]
        for r in rows(block, "_atom_site.")
    }
    if set(identities) != set(local) or any(identities[k] != v[0] for k, v in local.items()):
        raise ValueError("Unmapped AlphaFold DB residue confidence")
    actual_sequence = "".join(
        gemmi.find_tabulated_residue(identities[chain, str(i + 1)]).one_letter_code.upper()
        for i in range(len(observed))
    )
    if actual_sequence != observed:
        raise ValueError("Atomic components do not encode the declared monomer sequence")
    difference = {}
    if from_api is not None and abs(from_api - global_score) > 0.011:
        review = {
            "metadata_sha256": digest(files["prediction_metadata"]),
            "api_plddt": from_api,
            "model_plddt": global_score,
        }
        if (
            cfg.expected_sha256 != digest(raw)
            or not cfg.confidence_review
            or cfg.confidence_review.model_dump() != review
        ):
            message = "AlphaFold DB global prediction confidence disagrees with coordinates"
            raise ReviewRequired(
                f"{message}. Review API {from_api} and ModelCIF {global_score} before pinning both inputs.",
                issues=[
                    {
                        "code": "confidence_discrepancy",
                        "message": message,
                        "mean_local_plddt": mean,
                        "expected_sha256": digest(raw),
                        "confidence_review": review,
                    }
                ],
            )
        difference = {"confidence_review": review, "mean_local_plddt": mean}
    elif cfg.confidence_review:
        raise ValueError("Unexpected review for matching or absent global confidence")
    facts = {
        "resource": "coordinates",
        "identifier": code,
        "source_kind": "predicted",
        "origin": "alphafold",
        "format": "cif",
        "compressed": raw.startswith(b"\x1f\x8b"),
        "sha256": digest(raw),
        "size": len(raw),
        "revision": revisions[-1]["revision_date"],
        "model_entity": key,
        "model_version": version,
        "metadata_url": f"{HOST}/api/prediction/{code}",
        "url": model_url,
        "source_tool": row.get("toolUsed"),
        "sequence_start": start,
        "sequence_end": end,
        "sequence_sha256": digest(observed.encode("ascii")),
        "global_plddt": global_score,
        **difference,
        "source_citation": f"{HOST}/entry/{key}",
        "prediction_files": {k: {"size": len(v), "sha256": digest(v)} for k, v in files.items()},
    }
    if cfg.include_pae:
        facts["pae_url"] = _url(key, version, row, "pae")
        facts["pae"] = _pae(files["predicted_error"], len(observed))
    return facts


def verify(raw, cfg, record, files):
    expected = _facts(raw, cfg, files)
    if cfg.expected_sha256 and expected["sha256"] != cfg.expected_sha256:
        raise ValueError("AlphaFold DB model differs from the pinned source")
    if (
        record.get("confidence_review") != expected.get("confidence_review")
        or record.get("schema_version") != 1
        or any(record.get(key) != value for key, value in expected.items())
    ):
        raise ValueError("Prediction evidence changed or belongs to a different model")
    return expected


def _limit(role, cfg):
    return min(MAX_API if role == "prediction_metadata" else MAX_PAE, cfg.max_bytes)


def resolve(cfg: FetchConfig, out=None):
    """Preserve response, coordinates and optional PAE as one verified cache generation."""
    code = cfg.identifier
    key = f"alphafold-{code}-{cfg.prediction_id or 'single'}-pae{int(cfg.include_pae)}"
    if cfg.confidence_review:
        key += "-review-" + cfg.confidence_review.metadata_sha256
    with acquisition.cache_request(cfg, key, cfg.expected_sha256) as hit:
        raw, record, files = _resolve_generation(cfg, key, hit)
    if out:
        for role, content in files.items():
            out.file(role, NAMES[role]).write_bytes(content)
    return raw, record


def _resolve_generation(cfg, key, hit):
    if hit:
        root, raw, record = hit
        files = {}
        for role, facts in record["prediction_files"].items():
            sha = facts["sha256"]
            if role not in NAMES or not re.fullmatch("[0-9a-f]{64}", sha):
                raise ValueError("Invalid prediction cache evidence")
            files[role] = acquisition.read_bytes(root / "objects" / sha, _limit(role, cfg))
        verify(raw, cfg, record, files)
    else:
        root = cfg.cache_dir
        code = cfg.identifier
        if cfg.offline:
            raise ValueError(
                "Offline miss for AlphaFold DB prediction. Prefetch this model and optional evidence."
            )
        report_stage("download", summary=f"Resolving AlphaFold DB prediction for {code}")
        metadata, _ = acquisition.download(
            f"{HOST}/api/prediction/{code}", _limit("prediction_metadata", cfg)
        )
        model_id, version, row = _metadata(metadata, code, cfg.prediction_id)
        raw, headers = acquisition.download(_url(model_id, version, row, "cif"), cfg.max_bytes)
        if cfg.expected_sha256 and digest(raw) != cfg.expected_sha256:
            raise ValueError("AlphaFold DB model differs from the pinned source")
        files = {"prediction_metadata": metadata}
        if cfg.include_pae:
            files["predicted_error"], _ = acquisition.download(
                _url(model_id, version, row, "pae"), _limit("predicted_error", cfg)
            )
        record = {
            "schema_version": 1,
            "resolved_via": "alphafold",
            "retrieved_at": datetime.now(timezone.utc).isoformat(),
            "response": headers,
            **_facts(raw, cfg, files),
        }
        if root:
            for data in (raw, *files.values()):
                path = root / "objects" / digest(data)
                if not path.exists() or digest(
                    acquisition.read_bytes(path, cfg.max_bytes)
                ) != digest(data):
                    acquisition._store(path, data)
            target = root / "records" / key / (record["sha256"] + ".json")
            target.parent.mkdir(parents=True, exist_ok=True)
            atomic_write_json(target, record)
            if not cfg.expected_sha256:
                alias = root / "aliases" / (key + ".json")
                alias.parent.mkdir(parents=True, exist_ok=True)
                atomic_write_json(alias, {"sha256": record["sha256"]})
    return raw, record, files


def confidence(block, number):
    from .model import rows

    metrics = {
        r["id"]: r["mode"]
        for r in rows(block, "_ma_qa_metric.")
        if (r.get("type") or "").lower() == "plddt" or (r.get("name") or "").lower() == "plddt"
    }
    local = {}
    global_scores = []
    if not metrics:
        return local, None
    for row in rows(block, "_ma_qa_metric_local."):
        if row["model_id"] != str(number) or metrics.get(row["metric_id"]) != "local":
            continue
        key = row["label_asym_id"], row["label_seq_id"]
        if key in local:
            raise ReviewRequired("Ambiguous local confidence for a single residue")
        local[key] = (row["label_comp_id"], _value(row["metric_value"]))
    for row in rows(block, "_ma_qa_metric_global."):
        if row["model_id"] == str(number) and metrics.get(row["metric_id"]) == "global":
            global_scores.append(_value(row["metric_value"]))
    if len(global_scores) > 1:
        raise ReviewRequired("Ambiguous global pLDDT metric")
    return local, global_scores[0] if global_scores else None


def interpret(model: Model, block):
    """Recognise confidence only when the input explicitly declares the metric."""
    from .model import rows

    af = any(r.get("database_id") == "AlphaFoldDB" for r in rows(block, "_database_2."))
    if af and model.source_kind != "predicted":
        raise ReviewRequired("Use source_kind: predicted for AlphaFold DB coordinates")
    if model.source_kind == "experimental":
        if block.find_value("_ma_model_list.model_id") or len(
            block.find_values("_ma_qa_metric.id")
        ):
            raise ReviewRequired(
                "ModelCIF coordinates need an explicit predicted or modelled source kind"
            )
        return
    metrics, global_score = confidence(block, model.model_number)
    if global_score is None and not metrics and not af:
        return
    for r in model.residues:
        item = metrics.get((r.label_chain, r.label_seq))
        if item:
            if r.name != item[0]:
                raise ValueError(f"Predicted confidence component differs at {r.uid}")
            r.source_plddt = item[1]
        if af:
            for a in r.sites:
                if a.b_iso is not None and (item is None or abs(a.b_iso - item[1]) > 0.011):
                    raise ValueError(f"AlphaFold DB confidence disagrees at {a.uid}")
                a.b_iso = None
    model.metadata["prediction"] = {
        "database": "AlphaFoldDB" if af else "ModelCIF",
        "global_plddt": global_score,
        "model": model.model_number,
        "scope": "Original model confidence. Does not describe experimental uncertainty or accuracy after editing.",
    }
    if usage := list(rows(block, "_pdbx_data_usage.")):
        # Carry the terms in the actual source file. Other datasets from
        # the same provider may have different terms.
        model.metadata["prediction"]["data_usage"] = usage
        model.metadata["prediction"]["source_entry"] = model.metadata.get("entry")


def attach(model: Model, paths: dict[str, Path | None], source: Path):
    record = model.metadata["source_record"]
    files = {
        role: acquisition.read_bytes(
            paths[field], MAX_API if role == "prediction_metadata" else MAX_PAE
        )
        for field, role in PREDICTION_INPUTS.items()
        if paths.get(field)
    }
    if record.get("origin") != "alphafold":
        if files:
            raise ValueError("AlphaFold DB evidence needs its source record")
        return
    if model.source_kind != "predicted" or "prediction" not in model.metadata:
        raise ValueError("AlphaFold DB evidence requires predicted ModelCIF")
    options = FetchConfig(
        identifier=record["identifier"],
        provider="alphafold",
        prediction_id=record["model_entity"],
        expected_sha256=model.source_sha256,
        include_pae="pae" in record,
        confidence_review=record.get("confidence_review"),
    )
    facts = verify(acquisition.read_bytes(source), options, record, files)
    model.metadata["prediction"].update(
        {
            key: facts[key]
            for key in (
                "model_entity",
                "model_version",
                "identifier",
                "revision",
                "source_tool",
                "sequence_start",
                "sequence_end",
                "sequence_sha256",
                "prediction_files",
                "confidence_review",
                "mean_local_plddt",
                "source_citation",
                "pae",
            )
            if key in facts
        }
    )
