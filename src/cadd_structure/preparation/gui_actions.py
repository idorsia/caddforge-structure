"""Result-bound drafts and bounded access to committed worker evidence."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from caddforge.core import JobStatus
from caddforge.core.filesystem import file_sha256

from .config import EXPERIMENTAL_INPUTS, MAX_CANDIDATES, PREDICTION_INPUTS, ROTATION_INPUTS
from .package import MAX_PAYLOAD, Manifest, read_json
from .pose_manifest import ORIGINS
from .review_sites import shell as _shell

MAX_REVIEW = 16 * 1024**2
MAX_SCENE = 32 * 1024**2


def _published_path(job, result, key, maximum):
    """Check ownership and file bounds without reading a whole coordinate file."""
    if (
        not result
        or job.status != JobStatus.COMPLETED
        or result.status != JobStatus.COMPLETED
        or job.metadata.get("section") != "structure"
        or result.job_id != job.id
        or result.tool_name != job.tool_name
    ):
        raise ValueError("A committed successful Structure result is required")
    root = Path(job.run_directory).resolve()
    path = (root / Path(result.paths[key])).resolve(strict=True)
    if root not in path.parents or not path.is_file() or path.stat().st_size > maximum:
        raise ValueError(f"Missing, unowned or oversized result: {key}")
    return path


def owned(job, result, key, maximum=MAX_REVIEW):
    path = _published_path(job, result, key, maximum)
    if result.extra.get("artifact_sha256", {}).get(key) != file_sha256(path):
        raise ValueError(f"Committed artifact changed: {key}")
    return path


@lru_cache(maxsize=1024)
def _resource_hash(path, identity):
    """One streamed hash per changed file revision, shared by paginated requests."""
    return file_sha256(path)


def _check_views(index, resources):
    """Check worker-published tables, descriptors and scenes before indexing.

    Normal browsing only needs file metadata for unchanged large resources.
    Relocation or a rewrite invalidates the worker stamp and checks the bytes.
    """
    root = index.parent.parent
    if resources and index.parent.name != "views":
        raise ValueError("Missing Workbench resource directory")
    for relative, record in resources.items():
        path = root / relative
        if not path.is_relative_to(root) or path.resolve() != path or not path.is_file():
            raise ValueError(f"Missing or unowned Workbench resource: {relative}")
        stat = path.stat()
        if stat.st_size != record["size"]:
            raise ValueError(f"Changed Workbench resource: {relative}")
        stamp = (stat.st_mtime_ns, stat.st_ctime_ns)
        if stat.st_size <= 1024**2 or stamp != (record["mtime_ns"], record["ctime_ns"]):
            identity = (stat.st_dev, stat.st_ino, stat.st_size, *stamp)
            if _resource_hash(path, identity) != record["sha256"]:
                raise ValueError(f"Changed Workbench resource: {relative}")


def indexed(job, result):
    if not result or "gui_analysis_manifest" not in result.paths:
        return {"kind": "metrics", "warnings": ["No indexed analysis for this attempt."]}
    index = owned(job, result, "gui_analysis_manifest")
    _check_views(index, result.extra.get("gui_resources", {}))
    summary = {"kind": "metrics", "view_index": str(index)}
    if job.tool_name == "search" and (
        not result.metrics.get("returned") or result.metrics.get("provider") != "rcsb"
    ):
        summary["disabled_actions"] = ["choose"]
    if job.tool_name == "hydrogen-network" and "network_parent" not in result.paths:
        summary["disabled_actions"] = ["hydroxyl"]
    if job.tool_name == "validate":
        disabled = []
        if "prepared_package" not in result.paths:
            disabled.extend(("derive", "network", "microstates", "handoff"))
        else:
            manifest = Manifest.model_validate(read_json(owned(job, result, "prepared_manifest")))
            if manifest.purpose != "canonical":
                disabled.append("microstates")
            if not {"complex_protein_states", "receptor_protein_states"} & manifest.files.keys():
                disabled.append("network")
            if not any(
                not reasons for reasons in result.extra.get("handoff_requirements", {}).values()
            ):
                disabled.append("handoff")
        summary["disabled_actions"] = disabled
    if "handoff_requirements" in result.extra:
        from .consumer import advisories

        requirements = result.extra["handoff_requirements"]
        summary["warnings"] = advisories(requirements)
        if job.tool_name == "derive" and not any(not reasons for reasons in requirements.values()):
            summary["disabled_actions"] = ["handoff"]
    if job.tool_name == "model":
        summary["disabled_actions"] = [
            f"inspect_{i}"
            for i in range(1, MAX_CANDIDATES + 1)
            if f"candidate_{i}" not in result.paths
        ]
    if job.tool_name == "inspect" and (
        _inspection(job, result).get("modelling") or "cofold_ligand" in result.paths
    ):
        summary["disabled_actions"] = ["model"]
    return summary


def _source(job):
    return {"__gui_source_job_ids": [job.id]}


def _search_context(job, result):
    # Hash the original result without decoding potentially thousands of chain
    # records. The Workbench analysis API already provides verified paged rows.
    owned(job, result, "search_results", maximum=MAX_PAYLOAD)
    query = read_json(owned(job, result, "query"))
    indexed(job, result)
    if not result.metrics["returned"]:
        raise ValueError("No recorded search results to select")
    local = result.metrics["provider"] == "local"
    if local and not (result.extra.get("database_dir") and query.get("snapshot")):
        raise ValueError("Missing coordinate index or snapshot for local search")
    return {
        "kind": "search",
        "provider": result.metrics["provider"],
        "job_name": job.metadata.get("job_name") or job.id,
        "legacy_scores_only": not local and "entry_metadata" not in result.paths,
        "database_dir": result.extra["database_dir"] if local else None,
        "snapshot": query["snapshot"] if local else None,
        "sequence_engine": query.get("sequence_engine")
        if local and query.get("sequence")
        else None,
        "returned": result.metrics["returned"],
        "total": result.metrics["total"],
    }


def search_draft(job, result):
    data = _search_context(job, result)
    return {
        **_source(job),
        "resource": "coordinates",
        "provider": "rcsb",
        "database_dir": data["database_dir"],
        "snapshot": data["snapshot"],
        "offline": data["provider"] == "local",
    }


def download_draft(job, result):
    draft = search_draft(job, result)
    if draft["offline"]:
        raise ValueError("Open local coordinates in Inspect Structure")
    return draft


def download_config(data, **_):
    """Do not silently turn a local configuration or snapshot into a public query."""
    if data.get("offline") or any(
        data.get(name)
        for name in (
            "input_path",
            "assembly_parent_path",
            "database_dir",
            "snapshot",
            "mirror_dir",
            "shared_cache_dir",
            "cache_dir",
        )
    ):
        raise ValueError(
            "PDB Download uses public archives. Open local files in Inspect Structure."
        )
    if data.get("resource", "coordinates") not in {"coordinates", "assembly"}:
        raise ValueError("Choose coordinates or a biological assembly for PDB Download")
    if not str(data.get("identifier") or "").strip():
        if data.get("provider") == "alphafold":
            raise ValueError("Enter a UniProt accession for AlphaFold DB.")
        raise ValueError("Enter a PDB ID or select entries from a previous PDB search.")
    return data


def download_review(config):
    predicted = config.provider == "alphafold"
    rows = {
        "Public archive": {"rcsb": "RCSB PDB", "pdbe": "PDBe", "alphafold": "AlphaFold DB"}[
            config.provider
        ],
        "UniProt ID" if predicted else "PDB IDs": ", ".join(config.identifiers).upper(),
    }
    if predicted:
        rows["Predicted aligned error"] = "Include" if config.include_pae else "Omit"
    elif config.assembly_id:
        rows["Biological assembly"] = config.assembly_id
    else:
        rows["Structures"] = len(config.identifiers)
    return {"rows": rows, "warnings": []}


def public_search_option(job, result):
    """One lightweight choice per committed public search. Verify hashes on selection."""
    if (
        not result
        or job.status != JobStatus.COMPLETED
        or result.status != JobStatus.COMPLETED
        or job.metadata.get("section") != "structure"
        or job.tool_name != "search"
        or result.job_id != job.id
        or result.tool_name != job.tool_name
        or result.metrics.get("provider") != "rcsb"
        or not result.metrics.get("returned")
    ):
        return None
    root = Path(job.run_directory).resolve()
    for key in ("search_results", "query", "gui_analysis_manifest"):
        path = (root / result.paths[key]).resolve(strict=True)
        if root not in path.parents or not path.is_file():
            return None
    return {
        "job_id": job.id,
        "job_name": job.metadata.get("job_name") or job.id,
        "returned": result.metrics["returned"],
    }


def _prediction_draft(job, result, record):
    if record.get("origin") in ORIGINS:
        return {
            "source_kind": "predicted",
            "selection": {"reference_ligand": record["pose"]["reference_ligand"]},
        }
    if record.get("database") != "AlphaFoldDB" and record.get("origin") != "alphafold":
        return {}
    fields = {"source_kind": "predicted"}
    for field, role in PREDICTION_INPUTS.items():
        if facts := record.get("prediction_files", {}).get(role):
            attached = owned(job, result, role, 64 * 1024**2)
            if file_sha256(attached) != facts["sha256"]:
                raise ValueError("Prediction attachment differs from pinned source")
            fields[field] = str(attached)
    return fields


def _download_member(job, result, index):
    """Resolve a coordinate and its receipt by published port, never by user path."""
    if job.tool_name != "fetch" or not result or index < 0:
        raise ValueError("Choose a completed structure download")
    batch = "sources_manifest" in result.paths
    if batch:
        codes = result.extra["identifiers"]
        if index >= len(codes) or len(codes) != result.metrics["members"]:
            raise ValueError("Unknown download member")
        source, receipt = f"source_{index}", f"receipt_{index}"
    elif index == 0:
        source, receipt = "source", "source_record"
    else:
        raise ValueError("Unknown download member")
    record = read_json(owned(job, result, receipt))
    if (
        record.get("schema_version") != 1
        or record.get("origin") not in {"rcsb", "pdbe", "alphafold"}
        or not record.get("identifier")
        or record.get("resource") not in {"coordinates", "assembly"}
    ):
        raise ValueError("Choose a downloaded structure")
    if batch and (record["resource"] != "coordinates" or record["identifier"] != codes[index]):
        raise ValueError("Download member does not match the requested PDB ID")
    return source, receipt, record


def download_options(job, result):
    """List each downloaded entry once. Full coordinate hashes are checked on selection."""
    if not result or job.tool_name != "fetch":
        return
    count = len(result.extra.get("identifiers", [])) if "sources_manifest" in result.paths else 1
    name = job.metadata.get("job_name") or job.id
    for index in range(count):
        try:
            source, _, record = _download_member(job, result, index)
            label = record["identifier"].upper()
            if record["resource"] == "assembly":
                label += f" · assembly {record['assembly_id']}"
                source = "assembly_parent"
                _published_path(job, result, "assembly_parent_record", MAX_REVIEW)
            elif record["origin"] == "alphafold":
                label += " · AlphaFold DB"
            path = _published_path(job, result, source, 256 * 1024**2)
            if result.extra["artifact_sha256"][source] != (
                record["assembly_parent_sha256"]
                if source == "assembly_parent"
                else record["sha256"]
            ):
                continue
            yield {
                "id": f"{job.id}:{index}",
                "label": f"{label} · {name} · {job.id[:8]}",
                "path": str(path),
            }
        except (KeyError, TypeError, ValueError, OSError):
            # A missing member does not invalidate other downloads in the same job.
            continue


def download_draft_for_inspection(job, result, index):
    source, receipt, record = _download_member(job, result, index)
    if source == "source":
        return inspect_draft(job, result)
    report = read_json(owned(job, result, "batch_report"))
    manifest = owned(job, result, "sources_manifest")
    member = report["members"][index]
    coordinates = owned(job, result, source, 256 * 1024**2)
    provenance = owned(job, result, receipt)
    hashes = result.extra["artifact_sha256"]
    if (
        report["schema_version"] != 1
        or report["manifest_sha256"] != hashes["sources_manifest"]
        or member["index"] != index
        or member["source"] != coordinates.relative_to(manifest.parent).as_posix()
        or member["source_record"] != provenance.relative_to(manifest.parent).as_posix()
        or member["sha256"] != hashes[source]
        or member["record_sha256"] != hashes[receipt]
        or record["sha256"] != hashes[source]
    ):
        raise ValueError("Downloaded coordinates differ from the recorded collection")
    return {
        **_source(job),
        "input_path": str(coordinates),
        "source_record": str(provenance),
        "expected_sha256": record["sha256"],
    }


def inspect_draft(job, result):
    record = read_json(owned(job, result, "source_record"))
    if record.get("schema_version") != 1 or record.get("resource") not in {
        "coordinates",
        "assembly",
    }:
        raise ValueError("Select a coordinate source to inspect")
    assembly = record["resource"] == "assembly"
    source = "assembly_parent" if assembly else "source"
    provenance = "assembly_parent_record" if assembly else "source_record"
    path = owned(job, result, source, 256 * 1024**2)
    source_record = owned(job, result, provenance)
    expected = record["assembly_parent_sha256"] if assembly else record["sha256"]
    if expected != file_sha256(path) or read_json(source_record)["sha256"] != expected:
        raise ValueError("Deposited coordinates differ from their source record")
    draft = {
        **_source(job),
        "input_path": str(path),
        "source_record": str(source_record),
        "expected_sha256": expected,
    }
    if assembly:
        draft["selection"] = {"assembly": str(record["assembly_id"])}
    draft.update(_prediction_draft(job, result, record))
    return draft


def _inspection(job, result):
    record = read_json(owned(job, result, "inspection"))
    if (
        record.get("format") != "caddforge.structure.inspection"
        or record.get("schema_version") != 1
    ):
        raise ValueError("Unrecognized inspection record")
    return record


def _chemistry_fields(job, result, preview):
    from .chemistry import INPUTS, OPTIONS

    fields = preview["settings"]
    draft = {k: fields[k] for k in (*OPTIONS, "seed") if k in fields}
    for field, checksum in preview["files"].items():
        if field == "cofactor_paths":
            draft[field] = []
            for i, sha in enumerate(checksum):
                path = owned(job, result, f"cofactor_input_{i:04d}")
                if file_sha256(path) != sha:
                    raise ValueError("Cofactor evidence changed")
                draft[field].append(str(path))
        else:
            path = owned(job, result, INPUTS[field])
            if file_sha256(path) != checksum:
                raise ValueError("Reference ligand evidence changed")
            draft[field] = str(path)
    return draft


def reinspect_draft(job, result):
    return _inspection_draft(job, result, _inspection(job, result))


def _inspection_draft(job, result, record):
    source = owned(job, result, "original", 256 * 1024**2)
    if file_sha256(source) != record["source_sha256"]:
        raise ValueError("Inspection and coordinates have different fingerprints")
    draft = {
        **_source(job),
        "input_path": str(source),
        "expected_sha256": record["source_sha256"],
        **{k: record[k] for k in ("selection", "source_kind", "exposure", "predict_pka", "ph")},
    }
    if "geometry_checks" in record:
        draft["geometry_checks"] = record["geometry_checks"]
    if "crystal_contacts" in record:
        draft["crystal_contact_radius_angstrom"] = record["crystal_contacts"]["radius_angstrom"]
    if "review_groups" in record:
        draft["review_groups"] = record["review_groups"]
    if preview := record.get("chemistry"):
        draft.update(_chemistry_fields(job, result, preview))
    if "source_record" in result.paths:
        draft["source_record"] = str(owned(job, result, "source_record"))
    draft.update(_prediction_draft(job, result, record.get("model_confidence") or {}))
    for key, role in EXPERIMENTAL_INPUTS.items():
        if role in result.paths:
            attachment = owned(job, result, role, 256 * 1024**2)
            if file_sha256(attachment) != record["experimental_evidence"]["files"][key]["sha256"]:
                raise ValueError(f"Experimental evidence changed: {role}")
            draft[key] = str(attachment)
    return draft


def modelling_draft(job, result):
    fields = reinspect_draft(job, result)
    draft = {
        k: fields[k]
        for k in (
            "input_path",
            "source_record",
            *PREDICTION_INPUTS,
            "source_kind",
            "expected_sha256",
            "selection",
            "__gui_source_job_ids",
        )
        if k in fields
    }
    chains = _inspection(job, result)["selected"]["polymer_chains"]
    if len(chains) == 1:
        draft["chain"] = chains[0]
    return draft


def candidate_draft(job, result, *, index):
    report = read_json(owned(job, result, "modelling_report"))
    if job.tool_name != "model" or not 1 <= index <= len(report["members"]):
        raise ValueError("No such candidate")
    member = report["members"][index - 1]
    source = owned(job, result, f"candidate_{index}", 256 * 1024**2)
    receipt = owned(job, result, f"source_record_{index}")
    record = read_json(receipt)
    if (
        member["index"] != index
        or member["sha256"] != file_sha256(source)
        or file_sha256(receipt) != member["record_sha256"]
        or record["sha256"] != member["sha256"]
        or record["modelling"]["index"] != index
        or record["modelling"]["plan"] != report["plan"]
    ):
        raise ValueError("Mismatched modelling record")
    draft = {
        **_source(job),
        "input_path": str(source),
        "source_record": str(receipt),
        "source_kind": "modelled",
        "expected_sha256": member["sha256"],
    }
    if report["plan"]["mode"] != "homology":
        reference = report["plan"]["settings"]["selection"]["reference_ligand"]
        if reference:
            draft["selection"] = {"reference_ligand": reference}
    return draft


def prepare_draft(job, result):
    draft = {
        **reinspect_draft(job, result),
        "mode": "interactive",
        "inspection_path": str(owned(job, result, "inspection")),
    }
    # Geometry here describes the selected input. Check the output separately
    # using structure/validate after preparation or refinement.
    draft.pop("geometry_checks", None)
    draft.pop("crystal_contact_radius_angstrom", None)
    evidence = _inspection(job, result).get("model_confidence") or {}
    if (evidence.get("pose") or {}).get("source") in ORIGINS:
        ligand = owned(job, result, "cofold_ligand")
        pose = evidence["pose"]
        if file_sha256(ligand) != pose["ligand_sdf_sha256"]:
            raise ValueError("Inspection and paired Fold SDF differ")
        draft.update(
            ligand_sdf=str(ligand), ligand_atom_map=pose["ligand_atom_map"], sdf_mode="same_frame"
        )
    return draft


def _parent(job, result):
    if "prepared_package" not in result.paths:
        raise ValueError("Validate with retain_for_reuse to keep this package for new drafts")
    manifest = read_json(owned(job, result, "prepared_manifest"))
    if not {"format", "schema_version", "status", "units"} <= manifest.keys():
        raise ValueError("Incomplete prepared manifest")
    parsed = Manifest.model_validate(manifest)
    path = owned(job, result, "prepared_package", 2 * 1024**3)
    sha = result.extra["artifact_sha256"]["prepared_package"]
    if (
        sha != result.metrics["package_sha256"]
        or result.extra["artifact_sha256"]["prepared_manifest"] != result.metrics["manifest_sha256"]
    ):
        raise ValueError("Prepared revision differs from the committed result")
    return {**_source(job), "bundle": str(path), "expected_sha256": sha}, parsed


def validate_draft(job, result):
    return _parent(job, result)[0]


def handoff_draft(job, result):
    from .consumer import APO_READERS, READERS

    draft, manifest = _parent(job, result)
    if manifest.purpose not in READERS:
        raise ValueError("Choose a docking, MD or FEP derivative before checking inputs")
    requirements = result.extra.get("handoff_requirements")
    for name in READERS[manifest.purpose]:
        if name not in APO_READERS and "reference_ligand" not in manifest.files:
            continue
        if requirements is not None and requirements.get(name) != []:
            continue
        return {**draft, "consumer": name}
    raise ValueError("No supported consumer for this derivative. Review the input requirements.")


# Only targets with a native Workbench descriptor. Minimize is CLI-only
# in MD 0.15 and 0.16, and gets the same portable consumer.json.
CONSUMERS = {
    "plain_md": ("md/plain-md", "Open Plain MD draft"),
    "gamd": ("md/gamd", "Open GaMD draft with verified Amber inputs"),
    "openbpmd": ("md/openbpmd", "Open dry OpenBPMD draft"),
    "unidock": ("docking/unidock", "Redock reference with UniDock"),
    "abfe": ("fep/openfe-abfe", "Prepare ABFE transformation"),
}


def checked_view(job, result):
    enabled = None
    warnings = []
    if result and result.status == JobStatus.COMPLETED and "handoff_report" in result.paths:
        report = read_json(owned(job, result, "handoff_report"))
        warnings.append(report["scope"])
        enabled = report["consumer"]
        if enabled == "md/minimize":
            warnings.append(
                "Review consumer.json in this result. The MD minimizer runs through the CLI or a pipeline."
            )
        elif "network_stage" in report:
            warnings.append(
                "Run the planning draft in consumer.json through the FEP CLI. Keep this report to verify the returned network."
                if report["network_stage"] == "plan"
                else "Review the checked consumer.json and bundle in this result before launching the FEP CLI. A Hybrid run starts simulations."
            )
    return {
        "kind": "metrics",
        "warnings": warnings,
        "disabled_actions": [key for key, (target, _) in CONSUMERS.items() if target != enabled],
    }


def checked_draft(job, result, *, target):
    """Verify both the committed output and its handoff before opening a draft."""
    from .consumer import settings

    if job.tool_name != "handoff":
        raise ValueError("Choose a committed handoff")
    report_file = owned(job, result, "handoff_report")
    report = read_json(report_file)
    if (
        report["schema_version"] != 1
        or report["input_checks"] != "passed"
        or report["consumer"] != target
        or result.metrics.get("consumer") != target
        or set(report["artifacts"]) != set(result.extra["artifact_sha256"]) - {"handoff_report"}
    ):
        raise ValueError("This result does not authorize a draft for the requested consumer")
    # These files are streamed for hashing and bound by path only.
    # A solvated Amber topology can easily exceed the viewer payload cap.
    bound_only = {"amber_topology", "amber_coordinates", "amber_mapping", "gamd_inventory"}
    paths = {}
    for key, sha in report["artifacts"].items():
        path = owned(job, result, key, MAX_PAYLOAD if key in bound_only else MAX_SCENE)
        if sha != result.extra["artifact_sha256"][key] or not path.is_relative_to(
            report_file.parent
        ):
            raise ValueError(f"Consumer handoff changed at {key}")
        paths[key] = path
    relative = {k: path.relative_to(report_file.parent) for k, path in paths.items()}
    if settings(target, report, relative) != read_json(paths["consumer_config"]):
        raise ValueError("Consumer settings disagree with the checked files")
    return {**_source(job), **settings(target, report, paths)}


def derive_draft(job, result):
    draft, parsed = _parent(job, result)
    plan = read_json(owned(job, result, "configuration"))
    draft["exposure"] = plan["steps"][-1]["settings"]["exposure"]
    if parsed.purpose not in {"canonical", "refinement"}:
        draft["purpose"] = parsed.purpose
    return draft


def _hydroxyl_review(job, result):
    from .runtime import canonical_json, digest

    if job.tool_name != "hydrogen-network" or "network_parent" not in result.paths:
        raise ValueError("The analysis has no reviewable full-complex hydroxyl rotations")
    parent = owned(job, result, "network_parent", 2 * 1024**3)
    evidence = {role: str(owned(job, result, role, MAX_SCENE)) for role in ROTATION_INPUTS}
    report = read_json(Path(evidence["network_report"]))
    sha = result.extra["artifact_sha256"]["network_parent"]
    if (
        report.pop("record_sha256", None) != digest(canonical_json(report))
        or report["source_package_sha256"] != sha
        or report["scope"] != "complex"
        or report["engine"] != "pdb2pqr"
        or not report["hydroxyl_review"]["candidates"]
        or any(
            report[name]["execution"]["output_sha256"]
            != result.extra["artifact_sha256"]["network_" + name]
            for name in ("proposal", "control")
        )
    ):
        raise ValueError("Network evidence differs from the committed analysis")
    purpose = report["parent_purpose"]
    draft = {
        **_source(job),
        **evidence,
        "bundle": str(parent),
        "expected_sha256": sha,
        "purpose": "comparison" if purpose == "canonical" else purpose,
    }
    return draft, report


def hydroxyl_draft(job, result):
    return _hydroxyl_review(job, result)[0]


def review_data(job, result):
    """Only committed outputs. Requests never contain local filesystem paths."""
    if job.tool_name == "hydrogen-network":
        draft, report = _hydroxyl_review(job, result)
        return {
            "kind": "hydroxyl",
            "package_sha256": draft["expected_sha256"],
            "report": {
                "candidates": report["hydroxyl_review"]["candidates"],
                "has_shells": bool(report.get("hydroxyl_shells")),
                "warnings": report["proposal"]["execution"]["engine_warnings"],
                "contacts": report["optimization_delta"]["contact_candidates"],
                "inputs": {key: draft[key] for key in ("bundle", *ROTATION_INPUTS)},
            },
        }
    if job.tool_name == "search":
        return _search_context(job, result)
    if job.tool_name == "fetch":
        return {"kind": "download"}
    if job.tool_name == "inspect":
        report = _inspection(job, result)
        draft = _inspection_draft(job, result, report)
        response = {
            "kind": "inspection",
            "inspection_path": str(owned(job, result, "inspection")),
            "source_fields": {
                key: draft.get(key)
                for key in ("input_path", "source_record", *EXPERIMENTAL_INPUTS, *PREDICTION_INPUTS)
            },
            "report": report,
        }
        if preview := report.get("chemistry"):
            response["chemistry_fields"] = {
                k: draft[k] for k in (*preview["settings"], *preview["files"])
            }
        if "site_environments" in result.paths:
            index = _site_index(job, result, report)
            response["site_review"] = {
                "residues": list(index["residues"]),
                "atom_parents": index["atom_parents"],
                "radius_angstrom": index["radius_angstrom"],
            }
        return response
    if job.tool_name in {"prepare", "derive", "adopt", "validate"}:
        from .waters import RULES

        parent, manifest = _parent(job, result)
        plan = read_json(owned(job, result, "configuration"))
        water = read_json(owned(job, result, "water_annotations"))
        preparation = read_json(owned(job, result, "preparation_report", MAX_SCENE))
        actions = [e for e in preparation["history"] if e["operation"] == "water"]
        removed = set(water["removed"])
        water["actions"] = [{k: v for k, v in e.items() if k != "evidence"} for e in actions]
        water["historical"] = {
            e["water_id"]: e["evidence"]
            for e in actions
            if e["action"] == "remove" and e["water_id"] in removed
        }
        if removed != water["historical"].keys():
            raise ValueError("Missing historical water evidence")
        prepared = {"waters": water}
        if manifest.purpose == "canonical":
            prepared["states"] = read_json(owned(job, result, "protonation_states"))
            if "pka_report" in result.paths:
                prepared["prediction"] = read_json(owned(job, result, "pka_report"))
        return {
            "kind": "prepared",
            "package_sha256": parent["expected_sha256"],
            "bundle": parent["bundle"],
            "purpose": manifest.purpose,
            "exposure": plan["steps"][-1]["settings"]["exposure"],
            "water_rule_version": RULES["version"],
            "report": prepared,
        }
    raise ValueError("No interactive source for this job")


def _site_index(job, result, report=None):
    if job.tool_name != "inspect" or "site_environments" not in result.paths:
        raise ValueError("No recorded local environments for this job")
    if report is None:
        report = _inspection(job, result)
    index = read_json(owned(job, result, "site_environments", MAX_SCENE))
    hashes = result.extra["artifact_sha256"]
    if (
        index.get("schema_version") != 1
        or index["inspection_sha256"] != hashes["inspection"]
        or index["model_sha256"] != hashes["model"]
        or index["review_sha256"] != report["review_sha256"]
    ):
        raise ValueError("Mismatched inspection, site environments and observations")
    return index


def site_scene(job, result, site_id):
    """Resolve only IDs in the committed inspection's contact index."""
    from .formats import mmcif

    index = _site_index(job, result)
    rid = index["atom_parents"].get(site_id, site_id)
    if rid not in index["residues"]:
        raise ValueError("Unknown or unavailable site")
    neighbors = index["residues"][rid]
    parent = read_json(owned(job, result, "model", MAX_SCENE))
    full = _shell(parent, {rid, *(key for key, *_ in neighbors)})
    focus = _shell(parent, {rid})
    group = focus.by_id[rid]
    atoms = full.atoms
    by_id = full.by_id
    detail = {
        "review_sha256": index["review_sha256"],
        "focus_id": site_id,
        "residue": rid,
        "name": group.name,
        "identity": group.model_dump(mode="json", exclude={"sites"}),
        "radius_angstrom": index["radius_angstrom"],
        "mmcif": mmcif(full).decode(),
        "focus": mmcif(focus).decode(),
        "sites": [a.model_dump(mode="json") for a in group.sites],
        "partners": [
            {
                "residue": key,
                "name": by_id[key].name,
                "distance_angstrom": distance,
                "from": atoms[s].name,
                "to": atoms[t].name,
                "from_alt": atoms[s].alt,
                "to_alt": atoms[t].alt,
            }
            for key, s, t, distance in neighbors
        ],
    }
    if site_id != rid:
        group.sites = [a for a in group.sites if a.uid == site_id]
        if len(group.sites) != 1 or group.sites[0].uid != site_id:
            raise ValueError("Inspection atom correspondence changed")
        focus.links = []
        detail["atom"] = mmcif(focus).decode()
    return detail


def water_scene(job, result, water_id):
    """Project a recorded water and its listed contact partners for the shared viewer."""
    from .formats import mmcif

    inventory = read_json(owned(job, result, "water_annotations"))
    historical = water_id in inventory["removed"]
    if not historical and water_id not in inventory["waters"]:
        raise ValueError("Unknown water")
    parent = read_json(owned(job, result, "model", MAX_SCENE))
    if historical:
        removed = parent["removed_waters"].get(water_id)
        water = next(
            (
                e["evidence"]
                for e in reversed(parent["history"])
                if e["operation"] == "water"
                and e["water_id"] == water_id
                and e["action"] == "remove"
            ),
            None,
        )
        if not removed or not water or water["id"] != water_id:
            raise ValueError("Missing archived water or decision")
        # Only an in-memory preview. Surviving partners are in their current positions.
        parent["residues"].append(removed)
        parent["links"].extend(parent["removed_links"])
    else:
        water = inventory["waters"][water_id]
    selected = {water_id, *(e["residue"] for e in water["contacts"])}
    absent = (selected & parent["removed_waters"].keys()) - {water_id}
    selected -= absent
    if metals := set(water.get("metals", [])):
        selected.update(
            r["uid"] for r in parent["residues"] if any(a["uid"] in metals for a in r["sites"])
        )
    shell = _shell(parent, selected)
    return {
        "water_id": water_id,
        "historical": historical,
        "absent_partners": sorted(absent),
        "evidence_sha256": water["evidence_sha256"],
        "mmcif": mmcif(shell).decode(),
        "residues": sorted(selected),
        "focus": mmcif(_shell(parent, {water_id})).decode() if len(selected) > 1 else None,
    }


def hydroxyl_scene(job, result, site):
    """Use only the two positions recorded by the worker, in their common frame."""
    from zipfile import BadZipFile, ZipFile

    from .formats import mmcif
    from .package import parse_json

    draft, report = _hydroxyl_review(job, result)
    sites = {c["site"]: c for c in report["hydroxyl_review"]["candidates"]}
    if site not in sites or site not in report.get("hydroxyl_shells", {}):
        raise ValueError("Unknown or unavailable hydroxyl preview")
    # The worker verified and snapshotted the original package. Read one
    # bounded JSON member of the committed copy without extracting files.
    try:
        with ZipFile(draft["bundle"]) as archive:
            if archive.getinfo("model.json").file_size > MAX_SCENE:
                raise ValueError("Model exceeds the preview budget")
            parent = parse_json(archive.read("model.json"))
    except BadZipFile as exc:
        raise ValueError("Invalid network parent") from exc
    shell = _shell(parent, set(report["hydroxyl_shells"][site]))
    atom = shell.atoms[site]
    if atom.origin != "hydrogen" or list(atom.xyz) != sites[site]["xyz_before"]:
        raise ValueError("Hydroxyl preview and source position differ")
    original = mmcif(shell).decode()
    atom.xyz = tuple(sites[site]["xyz_after"])
    return {"site": site, "before": original, "after": mmcif(shell).decode()}
