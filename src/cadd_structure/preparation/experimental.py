"""Interpret archived evidence in deposited numbering, then attach it to selected copies.

A source validation record describes the experiment. A SIFTS segment does
not define individual residue correspondences. Neither author numbers nor
UniProt identifiers are substituted for internal model IDs.
"""

from __future__ import annotations

import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import gemmi

from .acquisition import decode, inspect_bytes, read_bytes, xml_document
from .config import EXPERIMENTAL_INPUTS, FetchConfig, accession
from .model import Model, issue
from .runtime import ReviewRequired, digest

VALIDATION_MEASURES = (
    "rscc",
    "rsr",
    "rsrz",
    "EDIAm",
    "OPIA",
    "owab",
    "avgoccu",
    "NatomsEDS",
    "phi",
    "psi",
    "mogul_bonds_rmsz",
    "mogul_angles_rmsz",
    "rmsz",
    "angle-rmsz",
    "bond-rmsz",
)


def _text(value):
    value = str(value or "").strip()
    return "" if value in {".", "?"} else value


def _date(value):
    date = _text(value)[:10]
    if len(date) == 8 and date.isdecimal():
        date = f"{date[:4]}-{date[4:6]}-{date[6:]}"
    return date or None


def _revision(model, date):
    dates = [
        observed
        for row in model.metadata["pdbx_audit_revision_history"]
        if (observed := _date(row.get("revision_date")))
    ]
    latest = max(dates, default=None)
    if date and latest and latest != date:
        raise ReviewRequired(
            f"Experimental evidence revision {date} differs from the coordinate revision {latest}"
        )
    return {
        "coordinate_revision": latest,
        "evidence_revision": date,
        "comparison": "matched" if latest and date else "not_reported",
    }


def _metadata(model, obj):
    if "rcsb_id" in obj:
        info = obj.get("rcsb_accession_info", {})
        return {
            "provider": "rcsb",
            "title": obj.get("struct", {}).get("title"),
            "release": _date(info.get("initial_release_date")),
            "revision": _revision(model, _date(info.get("revision_date"))),
        }
    entries = next(iter(obj.values()))
    if not isinstance(entries, list) or len(entries) != 1 or not isinstance(entries[0], dict):
        raise ValueError("Expected one PDBe summary")
    entry = entries[0]
    return {
        "provider": "pdbe",
        "title": entry.get("title"),
        "release": _date(entry.get("release_date")),
        "revision": _revision(model, _date(entry.get("revision_date"))),
    }


def _valid_measure(raw):
    if not _text(raw):
        return None
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _validation(model, root):
    entry = root.find(".//Entry")
    index = defaultdict(list)
    for r in model.residues:
        index[r.auth_chain, r.number, r.insertion].append(r)
    records = defaultdict(list)
    unmatched = Counter()
    seen = set()
    for group in root.iter("ModelledSubgroup"):
        key = tuple(_text(group.get(k)) for k in ("chain", "resnum", "icode"))
        name, alt, chain, seq, entity = (
            _text(group.get(k)) for k in ("resname", "altcode", "said", "seq", "ent")
        )
        if _text(group.get("model")) not in ("", str(model.model_number)):
            unmatched["other_model"] += 1
            continue
        possible = []
        for r in index[key]:
            if name not in {r.name, r.auth_name} or (alt and alt not in r.alternatives):
                continue
            if model.source_format == "cif" and (
                (chain and chain != r.label_chain)
                or (seq and seq != r.label_seq)
                or (entity and entity != r.entity)
            ):
                continue
            possible.append(r)
        if not possible:
            unmatched["outside_selection_or_identity_mismatch"] += 1
            continue
        if len({r.operator for r in possible}) != len(possible):
            unmatched["ambiguous"] += 1
            continue
        metrics = {
            name: value
            for name in VALIDATION_MEASURES
            if (value := _valid_measure(group.get(name))) is not None
        }
        row = {
            "altloc": alt,
            "measurements": metrics,
            "classes": {
                name: group.get(name) for name in ("rama", "rota", "flippable") if group.get(name)
            },
            "findings": dict(Counter(child.tag for child in group)),
        }
        for r in possible:
            if (r.uid, alt) in seen:
                raise ReviewRequired(
                    f"Duplicate validation subgroup at {r.uid} alternative {alt!r}"
                )
            seen.add((r.uid, alt))
            records[r.uid].append(row)
    if not records and any(unmatched.values()):
        raise ReviewRequired(
            "No validation records match the selected model and residue identities"
        )
    return {
        "revision": _revision(model, _date(entry.get("PDB-revision-date"))),
        "measurements": "wwPDB source model only. Missing keys mean unavailable measurements.",
        "entry": {
            k: entry.get(k)
            for k in (
                "PDB-resolution",
                "clashscore",
                "percent-rama-outliers",
                "percent-rota-outliers",
                "percent-RSRZ-outliers",
                "PDB-Rfree",
                "PDB-R",
            )
            if entry.get(k)
        },
        "by_residue": dict(records),
        "matched_instances": len(records),
        "unmatched_groups": dict(unmatched),
    }


def _segments(model, obj):
    # REST segments may span gaps, chimeras or engineered constructs. Keep
    # endpoints and chain membership without interpolating UniProt positions.
    result = []
    for uniprot, record in next(iter(obj.values()))["UniProt"].items():
        for m in record["mappings"]:
            matches = sorted(
                {
                    r.chain
                    for r in model.residues
                    if r.polymer
                    and r.auth_chain == m["chain_id"]
                    and (
                        model.source_format == "pdb"
                        or (
                            r.label_chain == m["struct_asym_id"] and r.entity == str(m["entity_id"])
                        )
                    )
                }
            )
            result.append(
                {
                    "accession": uniprot,
                    "name": record.get("name"),
                    "chain_instances": matches,
                    "mapping": m,
                }
            )
    return {
        "level": "segment",
        "segments": result,
        "note": "For explicit UniProt positions fetch sifts_residues. No residue numbering inferred.",
    }


def _residue_map(model, root, code):
    index = defaultdict(list)
    for r in model.residues:
        if r.polymer:
            index[r.auth_chain, r.number + r.insertion].append(r)
    matched = defaultdict(list)
    unmatched = Counter()
    for residue in root.findall(".//{*}residue"):
        refs = residue.findall("{*}crossRefDb")
        uniprot = [
            {
                "accession": item.attrib["dbAccessionId"],
                "number": item.attrib["dbResNum"],
                "name": item.get("dbResName"),
            }
            for item in refs
            if item.get("dbSource") == "UniProt"
        ]
        if not uniprot:
            unmatched["without_uniprot"] += 1
            continue
        annotations = [
            _text(d.text)
            for d in residue.findall("{*}residueDetail")
            if d.get("dbSource") == "PDBe"
        ]
        for pdb in refs:
            if pdb.get("dbSource") != "PDB":
                continue
            if accession(pdb.attrib["dbAccessionId"]) != code:
                raise ValueError("SIFTS file contains a cross-reference to another structure")
            key = (_text(pdb.get("dbChainId")), _text(pdb.get("dbResNum")))
            candidates = [r for r in index[key] if pdb.get("dbResName") in (r.name, r.auth_name)]
            if not candidates:
                unmatched["outside_selection_or_identity_mismatch"] += 1
                continue
            if len({r.operator for r in candidates}) != len(candidates):
                unmatched["ambiguous"] += 1
                continue
            for r in candidates:
                for target in uniprot:
                    row = {
                        **target,
                        "annotations": annotations,
                        "pdbe_number": residue.get("dbResNum"),
                    }
                    if row not in matched[r.uid]:
                        matched[r.uid].append(row)
    versions = {
        item.get("dbSource"): item.get("dbVersion")
        for item in root.findall(".//{*}db")
        if item.get("dbSource") in {"PDB", "UniProt"}
    }
    return {
        "level": "residue",
        "release": root.get("date"),
        "versions": versions,
        "by_residue": dict(matched),
        "matched_instances": len(matched),
        "unmatched": dict(unmatched),
    }


def attach(model: Model, paths: dict[str, Path]):
    """Read evidence against this experiment, selected model and assembly."""
    inputs = {key: path for key, path in paths.items() if key in EXPERIMENTAL_INPUTS and path}
    if not inputs:
        return
    if model.source_kind != "experimental" or not model.metadata.get("entry"):
        raise ReviewRequired(
            "Experimental evidence requires coordinates with a verifiable deposited entry ID"
        )
    code = accession(model.metadata["entry"])
    evidence = {"schema_version": 1, "entry": code, "files": {}}
    for key, path in inputs.items():
        raw = read_bytes(path)
        body = decode(raw)
        resource = key.removesuffix("_path")
        if resource == "sifts" and body.lstrip().startswith(b"<"):
            resource = "sifts_residues"
        facts = inspect_bytes(
            raw, FetchConfig(input_path=path, identifier=code, resource=resource, offline=True)
        )
        evidence["files"][key] = {"sha256": digest(raw), "resource": resource, **facts}
        if resource == "validation":
            evidence["validation"] = _validation(model, xml_document(body))
        elif resource == "sifts":
            evidence["sifts"] = _segments(model, json.loads(body))
        elif resource == "sifts_residues":
            evidence["sifts"] = _residue_map(model, xml_document(body), code)
        elif resource == "metadata":
            evidence["metadata"] = _metadata(model, json.loads(body))
        elif resource == "structure_factors":
            evidence["structure_factors"] = {
                "blocks": [
                    {"name": b.name, "reflections": len(b.find_values("_refln.index_h"))}
                    for b in gemmi.cif.read_string(body)
                ],
                "status": "archived",
                "density_evaluated": False,
            }
    if maps := {k.removesuffix("_path"): p for k, p in inputs.items() if k.startswith("map_")}:
        from .density import sample

        evidence["density"] = sample(model, paths.get("input_path"), maps)
    model.metadata["experimental_evidence"] = evidence


def summary(model: Model):
    evidence = model.metadata.get("experimental_evidence", {})
    return {
        key: (
            {k: v for k, v in value.items() if k != "by_residue"}
            if isinstance(value, dict)
            else value
        )
        for key, value in evidence.items()
    }


def findings(model: Model):
    evidence = model.metadata.get("experimental_evidence", {})
    for uid, groups in evidence.get("validation", {}).get("by_residue", {}).items():
        for group in groups:
            for key, value in group["classes"].items():
                if key in {"rama", "rota"} and value.upper() in {"OUTLIER", "OUTLIERS"}:
                    yield issue(
                        "source_" + key + "_outlier",
                        f"wwPDB reports {key} outlier on deposited observations",
                        [uid],
                        "warning",
                    )
    if evidence.get("sifts", {}).get("matched_instances") == 0:
        yield issue(
            "sifts_no_match",
            "No individual SIFTS positions match the selected coordinates",
            severity="warning",
        )
