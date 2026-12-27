"""One scientific path for Quick, Interactive, CLI and pipeline execution."""

from __future__ import annotations

import importlib.metadata
import platform
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from . import (
    changes,
    chemistry,
    cofactors,
    consumer,
    experimental,
    findings,
    isotopes,
    md,
    modelling,
    polymer,
    poses,
    prediction,
)
from .config import (
    EXPERIMENTAL_INPUTS,
    PREDICTION_INPUTS,
    AdoptConfig,
    DeriveConfig,
    InspectConfig,
    PrepareConfig,
    Selection,
    SourceConfig,
    ValidateConfig,
)
from .coordination import coordination
from .formats import ProjectionError, mmcif, project
from .integrity import verify
from .model import Model, load_model
from .package import pack, read_json, unpack
from .protonation import check_couplings, evidence_status, predict, review_groups, states
from .runtime import (
    Output,
    ReviewRequired,
    StructureWorkflow,
    canonical_json,
    digest,
    input_digests,
)
from .selection import select
from .validation import inventory, structural_issues, sulfur_links, validation
from .views import Views, diagnostics, evidence_tables, readiness, structure_views
from .waters import RULES as WATER_RULES
from .waters import annotate, decide


def versions():
    result = {"python": platform.python_version()}
    for distribution in (
        "caddforge-core",
        "caddforge-structure",
        "gemmi",
        "propka",
        "pdbfixer",
        "openmm",
        "rdkit",
        "caddforge-md",
    ):
        try:
            result[distribution] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            continue
    return result


def _step(config, tool):
    settings = config.scientific_config()
    for name in config.input_fields:
        settings.pop(name, None)
    return {
        "tool": tool,
        "coordinate_index_version": 1,
        "water_rule_version": WATER_RULES["version"],
        "settings": settings,
        "files": input_digests(config),
        "software": versions(),
    }


def _load(config: SourceConfig, *, preview=False):
    report_stage("inspection", summary="Reading source evidence and selecting molecular instances")
    model = load_model(
        config.input_path,
        config.source_kind,
        config.selection.model_number,
        config.expected_sha256,
        config.source_record,
        inventory=preview,
    )
    poses.attach(model, config)
    deposited = inventory(model)
    choices = select(model, config.selection, preview=preview)
    experimental.attach(
        model, {key: getattr(config, key) for key in ("input_path", *EXPERIMENTAL_INPUTS)}
    )
    prediction.attach(
        model, {key: getattr(config, key) for key in PREDICTION_INPUTS}, config.input_path
    )
    return model, deposited, choices


def _inspection_key(config, model, *, software=None, chemistry_preview=False):
    active = ["gemmi", "caddforge-structure"]
    if config.predict_pka:
        active.append("propka")
    if config.exposure:
        active.append("rdkit")
    if chemistry_preview:
        if config.reconstruct_missing_atoms:
            active.extend(("pdbfixer", "openmm"))
        if config.ligand_sdf or config.ccd_path or config.cofactors:
            active.extend(("rdkit", "caddforge-md"))
    available = versions() if software is None else software
    reviewed = {
        "policy_version": 1,
        "source_sha256": model.source_sha256,
        "source_record": model.metadata["source_record"],
        "source_kind": config.source_kind,
        "selection": config.selection.model_dump(mode="json"),
        "experimental": model.metadata.get("experimental_evidence", {}).get("files", {}),
        "prediction": model.metadata.get("prediction"),
        "ph": config.ph,
        "predict_pka": config.predict_pka,
        "exposure": config.exposure,
        "software": {p: available.get(p) for p in active},
    }
    if chemistry_preview:
        reviewed["chemistry"] = chemistry.specification(config)
    if config.review_groups:
        reviewed["review_groups"] = config.review_groups
    return digest(canonical_json(reviewed))


def _pka(model, config, out):
    if config.predict_pka:
        report_stage("pka", summary="Collecting PROPKA evidence without changing assignments")
        result = predict(model, out.file("pka", "evidence/propka.pka"), config.ph)
        result["output_sha256"] = file_sha256(out.paths["pka"])
        result["record_sha256"] = digest(canonical_json(result))
        out.json("pka_report", "evidence/propka.json", result)
        return result


def _verified_preview(prior, config, model, *, software=None):
    """A context key alone cannot detect changes to what the reviewer saw."""
    payload = {k: v for k, v in prior.items() if k != "record_sha256"}
    preview = prior.get("chemistry")
    return (
        prior.get("format") == "caddforge.structure.inspection"
        and prior.get("schema_version") == 1
        and prior.get("source_sha256") == model.source_sha256
        and prior.get("review_groups", {}) == config.review_groups
        and prior.get("record_sha256") == digest(canonical_json(payload))
        and (not config.reconstruct_missing_atoms or preview is not None)
        and prior.get("review_sha256")
        == _inspection_key(config, model, software=software, chemistry_preview=preview is not None)
    )


def _review(issues):
    blocking = [v for v in issues if v["severity"] in {"review", "error"}]
    if blocking:
        raise ReviewRequired(blocking[0]["message"], issues=blocking)


def _stats(model, issues, out):
    facts = inventory(model)
    if authorities := model.metadata.get("cofactors"):
        out.metrics["verified_cofactors"] = len(authorities)
    if reviewed := sum(v["code"] == "reviewed_md_flag" for v in issues):
        out.metrics["reviewed_md_flags"] = reviewed
    out.metrics.update(
        atoms=facts["atoms"],
        residues=facts["residues"],
        waters=facts["counts"].get("water", 0),
        issues=len(issues),
        source_sha256=model.source_sha256,
    )


class InspectWorkflow(StructureWorkflow):
    tool_name = "inspect"

    def execute(self, config: InspectConfig, out: Output):
        config = poses.resolve(config)
        model, deposited, choices = _load(config, preview=True)
        _archive_inputs(model, config, out)
        if model.metadata["source_record"].get("origin") in poses.ORIGINS:
            evidence = model.metadata["source_record"]["evidence"]
            out.file("cofold_ligand", "source/cofold.sdf").write_bytes(
                evidence["pose_file"].encode()
            )
        preview = chemistry.requested(config)
        if preview:
            _review(model.issues)
            chemistry.apply(model, config, out)
            _review(list(sulfur_links(model, assign=True)))
        assignments, problems = states(model, {}, preview=True)
        structural = list(structural_issues(model))
        issues = structural + problems
        ligand = config.selection.reference_ligand
        water = annotate(model, ligand, config.exposure)
        pka = None
        if config.predict_pka and any(i["severity"] == "review" for i in model.issues):
            out.unavailable["pka"] = (
                "Resolve model, assembly, alternatives and connectivity before prediction"
            )
            out.unavailable["pka_report"] = out.unavailable["pka"]
        else:
            pka = _pka(model, config, out)
        # Store the complete atom-to-viewer index separately so the wizard
        # can load compact rows without decoding a second coordinate copy.
        out.json("model", "observations.json", model.model_dump(mode="json"))
        out.file("preview_mmcif", "preview.cif").write_bytes(
            mmcif(model, input_path=out.paths["original"])
        )
        out.json("water_annotations", "waters.json", water)
        rows = [
            {
                "uid": r.uid,
                "name": r.name,
                "chain": r.chain,
                "auth_chain": r.auth_chain,
                **({"segment": r.segment} if r.segment else {}),
                "number": r.number,
                "insertion": r.insertion,
                "label_chain": r.label_chain,
                "label_seq": r.label_seq,
                "kind": r.kind,
                "alternatives": [] if isotopes.exchange_pairs(r) else r.alternatives,
                "site_count": len(r.sites),
                "source_plddt": r.source_plddt,
                "metal": any(a.metal for a in r.sites),
            }
            for r in model.residues
        ]
        context = polymer.context(model, ligand)
        record = {
            "format": "caddforge.structure.inspection",
            "schema_version": 1,
            "review_sha256": _inspection_key(config, model, chemistry_preview=preview),
            "source_sha256": model.source_sha256,
            "source_kind": model.source_kind,
            "ph": config.ph,
            "predict_pka": config.predict_pka,
            "exposure": config.exposure,
            "selection": config.selection.model_dump(mode="json"),
            "deposited": deposited,
            "selection_choices": choices,
            "selected": inventory(model),
            "models": model.metadata["models"],
            "assemblies": model.metadata["assemblies"],
            "residues": rows,
            "links": [e.model_dump(mode="json") for e in model.links],
            "issues": issues,
            "issue_guidance": {
                row["severity"] + "/" + row["code"]: findings.guidance(row) for row in issues
            },
            "states": assignments,
            "prediction": pka,
            "waters": water,
            "entry": model.metadata["entry"],
            "method": model.metadata["method"],
            "resolution_angstrom": model.metadata["resolution_angstrom"],
            "experimental_evidence": experimental.summary(model),
            "model_confidence": model.metadata.get("prediction"),
            "modelling": model.metadata["source_record"].get("modelling"),
            "modelling_options": modelling.inspection_options(model, context),
            "polymer_context": context,
            "metal_environments": coordination(model),
        }
        if preview:
            record["chemistry"] = chemistry.describe(model, config, out.paths)
        if config.review_groups:
            record["review_groups"] = review_groups(model, config.review_groups)
        if observed := isotopes.summary(model):
            record["isotopes"] = observed
        if config.crystal_contact_radius_angstrom is not None:
            from . import crystal

            record["crystal_contacts"] = crystal.evaluate(
                out.paths["original"], model, config.crystal_contact_radius_angstrom, out
            )
        if config.geometry_checks:
            from .geometry import evaluate

            report_stage("geometry", summary="Assessing selected protein coordinates with CCTBX")
            record["geometry_checks"] = config.geometry_checks
            record["geometry"] = evaluate(model, config.geometry_checks, out)
        record["record_sha256"] = digest(canonical_json(record))
        out.json("inspection", "inspection.json", record)
        from .review_sites import index

        index(model, record, out)
        _stats(model, issues, out)
        comparison = (
            changes.publish(
                model,
                out.paths,
                config.selection,
                out.paths["preview_mmcif"],
                out,
                issues=structural,
            )
            if preview
            else None
        )
        structure_views(
            out,
            model,
            issues,
            water,
            assignments,
            pka,
            context=context,
            user_groups=config.review_groups,
            geometry=record.get("geometry"),
            comparison=comparison,
        )


def _archive_inputs(model, config, out):
    with config.input_path.open("rb") as f:
        compressed = ".gz" if f.read(2) == b"\x1f\x8b" else ""
    names = {
        "input_path": ("original", "source/original." + model.source_format + compressed),
        "source_record": ("source_record", "source/record.json"),
        **{
            field: (role, "source/" + prediction.NAMES[role])
            for field, role in PREDICTION_INPUTS.items()
        },
        "inspection_path": ("inspection", "source/inspection.json"),
        "ccd_path": ("ccd", "source/ccd.cif"),
        "ligand_sdf": ("ligand_sdf", "source/ligand.sdf"),
    }
    for key, role in EXPERIMENTAL_INPUTS.items():
        if key in model.metadata.get("experimental_evidence", {}).get("files", {}):
            facts = model.metadata["experimental_evidence"]["files"][key]
            names[key] = (
                role,
                "source/"
                + facts["resource"]
                + "."
                + facts["format"]
                + (".gz" if facts["compressed"] else ""),
            )
    for key, (role, path) in names.items():
        if source := getattr(config, key, None):
            copy_verified(source, out.file(role, path))


def _export(model, decisions, graph, settings, out):
    records = {}
    if not settings["export_pdb"]:
        out.unavailable.update(complex="PDB export disabled", receptor="PDB export disabled")
        return records
    projected = md.legacy_model(model, decisions)
    for role in ("complex", "receptor"):
        exclude = {graph["residue"]} if graph and role == "receptor" else set()
        try:
            p = project(projected, exclude=exclude)
        except ProjectionError as exc:
            if settings["hydrogen_placement"] == "md" and role == "complex":
                raise ReviewRequired(f"Cannot verify MD projection: {exc}") from exc
            out.unavailable[role] = str(exc)
            continue
        out.file(role, role + ".pdb").write_bytes(p.data)
        records[role] = p.record()
        if settings["hydrogen_placement"] == "md":
            md.write_pair(model, decisions, p, role, out)
        if role == "complex" and graph:
            out.json(
                "ligand_atom_map",
                "ligand_map.json",
                {
                    "schema_version": 1,
                    "complex_sha256": digest(p.data),
                    "template_sha256": graph["sdf_sha256"],
                    "atom_pairs": [
                        {"complex_atom_serial": p.serials[uid], "template_atom_index": index}
                        for uid, index in graph["atom_map"].items()
                    ],
                },
            )
    return records


def publish(model: Model, plan, decisions, graph, water, out: Output):
    settings = plan["steps"][0]["settings"]
    last = plan["steps"][-1]
    purpose = last["settings"].get("purpose", "canonical")
    parent = last["files"].get("bundle")
    report_stage(
        "validation",
        summary="Checking observations, chemical evidence, waters and projection identities",
    )
    model.integrity()
    out.file("prepared_mmcif", "prepared.cif").write_bytes(
        mmcif(model, input_path=out.paths["original"])
    )
    records = _export(model, decisions, graph, settings, out)
    out.json("projections", "projections.json", records)
    quality = validation(
        model,
        graph=bool(graph),
        ligand=settings["selection"]["reference_ligand"],
        states_verified="complex_protein_states" in out.paths,
    )
    _review(quality["issues"])
    out.json("validation_report", "validation.json", quality)
    out.json("configuration", "configuration.json", plan)
    out.json("model", "model.json", model.model_dump(mode="json"))
    out.json("protonation_states", "states.json", decisions)
    out.json("water_annotations", "waters.json", water)
    out.json("software", "software.json", versions())
    out.json(
        "preparation_report",
        "preparation.json",
        {
            "schema_version": 1,
            "purpose": purpose,
            "parent_sha256": parent,
            "history": model.history,
            "inventory": quality["inventory"],
            "unavailable_outputs": out.unavailable,
            "protonation_evidence": evidence_status(model, out.paths),
            "reference_ligand": settings["selection"]["reference_ligand"],
            "evidence_context": "Predictions apply to the pre-placement preparation context. Reassess after any environment edit.",
            "limitations": [
                "Hydrogen placement in MD operates on the protein separately from the environment.",
                "Structural checks alone do not establish readiness for simulation or docking.",
            ],
        },
    )
    _stats(model, quality["issues"], out)
    pack(
        out,
        model=model,
        plan=plan,
        decisions=decisions,
        graph=graph,
        quality=quality,
        purpose=purpose,
        parent_sha256=parent,
    )
    with TemporaryDirectory(dir=out.root.parent) as tmp:
        check = unpack(
            out.paths["prepared_package"], Path(tmp) / "check", out.metrics["package_sha256"]
        )
        verify(check)
    out.metrics.update(outcome="published", purpose=purpose)
    comparison = changes.publish(
        model,
        out.paths,
        Selection.model_validate(settings["selection"]),
        out.paths["prepared_mmcif"],
        out,
        package=out.metrics["package_sha256"],
        issues=quality["issues"],
    )
    if last["tool"] == "structure/derive":
        consumer.report(
            purpose, model, graph, out.paths, quality, out.metrics["package_sha256"], out
        )
    structure_views(
        out,
        model,
        quality["issues"],
        water,
        decisions,
        read_json(out.paths["pka_report"]) if "pka_report" in out.paths else None,
        context=quality["polymer_context"],
        assessments=quality["readiness"],
        user_groups=plan["steps"][0]["settings"].get("review_groups"),
        retained_sites=plan["steps"][0]["settings"].get("coupled_site_reviews"),
        comparison=comparison,
    )


class PrepareWorkflow(StructureWorkflow):
    tool_name = "prepare"

    def execute(self, config: PrepareConfig, out: Output):
        config = poses.resolve(config)
        model, _, _ = _load(config)
        if model.metadata["source_record"].get("provider") == "promod3" and not (
            config.inspection_path or config.expected_sha256
        ):
            raise ReviewRequired(
                "Select a reviewed modelling candidate by expected_sha256 or inspection_path"
            )
        prior = None
        if config.inspection_path:
            prior = read_json(config.inspection_path)
            if not _verified_preview(prior, config, model):
                raise ReviewRequired(
                    "Inspection is stale. Review the selected context with structure/inspect."
                )
        plan = {
            "schema_version": 1,
            "policy_version": 1,
            "steps": [_step(config, "structure/prepare")],
        }
        _archive_inputs(model, config, out)
        preview = prior.get("chemistry") if prior else None
        graph = chemistry.apply(model, config, out, preview)
        _review(list(sulfur_links(model, assign=True)))
        chemistry.check_preview(model, config, out.paths, preview)
        predictions = _pka(model, config, out)
        chemistry.check_prediction(prior, predictions)
        finish_preparation(config, model, plan, graph, predictions, out)


def finish_preparation(config: PrepareConfig, model: Model, plan, graph, predictions, out: Output):
    """Apply one reviewed set of states to a selected pre-placement model."""
    ligand = config.selection.reference_ligand
    decisions, _ = states(model, config.residue_states, acid_sites=config.acid_proton_sites)
    check_couplings(model, predictions, decisions, config)
    if config.hydrogen_placement == "md":
        report_stage("hydrogens", summary="Running state-locked MD hydrogen repair")
        md.repair(model, decisions, config, out)
        if config.complete_waters:
            report_stage(
                "water_hydrogens",
                summary="Adding water hydrogens while preserving all reviewed coordinates",
            )
            md.hydrate(model, decisions, config, out)
    report_stage("waters", summary="Recording water evidence and applying explicit decisions")
    water = decide(model, config.water_decisions, ligand, config.exposure, "canonical")
    publish(model, plan, decisions, graph, water, out)


class ValidateWorkflow(StructureWorkflow):
    tool_name = "validate"

    def execute(self, config: ValidateConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            bundle = unpack(config.bundle, Path(tmp) / "parent", config.expected_sha256)
            model, plan, decisions, graph, quality = verify(bundle)
            if bundle.manifest.purpose in consumer.READERS:
                quality["consumer_requirements"] = consumer.report(
                    bundle.manifest.purpose, model, graph, bundle.paths, quality, bundle.sha256, out
                )
            views = Views(out)
            prepared = views.directory / "verified.cif"
            copy_verified(bundle.paths["prepared_mmcif"], prepared)
            comparison = changes.publish(
                model,
                bundle.paths,
                Selection.model_validate(plan["steps"][0]["settings"]["selection"]),
                prepared,
                out,
                package=bundle.sha256,
                issues=quality["issues"],
                indexed="coordinate_index_version" in plan["steps"][-1],
            )
            views.scene(out.paths["selected_source"], "Selected source before preparation")
            views.scene(prepared, "Verified model")
            if "reference_ligand" in bundle.paths:
                ligand = views.directory / "reference.sdf"
                copy_verified(bundle.paths["reference_ligand"], ligand)
                views.scene(ligand, "Reference ligand")
            diagnostics(views, quality["issues"], model)
            readiness(views, quality["readiness"])
            changes.display(views, comparison)
            settings = plan["steps"][0]["settings"]
            evidence_tables(
                views,
                model,
                bundle.paths,
                read_json(bundle.paths["water_annotations"]),
                decisions,
                read_json(bundle.paths["pka_report"]) if "pka_report" in bundle.paths else None,
                context=quality["polymer_context"],
                user_groups=settings.get("review_groups"),
                retained_sites=settings.get("coupled_site_reviews"),
            )
            if config.crystal_contact_radius_angstrom is not None:
                from . import crystal

                quality["crystal_contacts"] = crystal.evaluate(
                    bundle.paths["original"], model, config.crystal_contact_radius_angstrom, out
                )
                crystal.display(views, out.paths)
            if config.export_density_maps:
                from .density import export

                report_stage(
                    "density", summary="Reconstructing and checking the archived validation maps"
                )
                quality["density_export"] = export(bundle, model, out)
            if config.probe_path_waters:
                from .probe_paths import display, evaluate

                report_stage(
                    "water_access", summary="Checking static solvent paths for selected waters"
                )
                paths = evaluate(model, config.probe_path_waters, config.probe_grid_angstrom)
                quality["probe_paths"] = paths
                display(paths, views)
            if config.simulation_topology_path:
                from .simulation import trace_solvation

                report_stage("solvation", summary="Tracing reviewed atoms through solvent addition")
                trace = trace_solvation(bundle, model, decisions, graph, config)
                quality["solvation"] = trace
                out.metrics.update(
                    traced_sites=trace["reviewed_sites"],
                    traced_waters=len(trace["retained_waters"]),
                )
                if trace["retained_waters"]:
                    views.table(
                        "solvated_waters",
                        ("water", "oxygen_index", "displacement_angstrom"),
                        (
                            (uid, site["oxygen_index"], site["displacement_angstrom"])
                            for uid, site in trace["retained_waters"].items()
                        ),
                        numeric=("oxygen_index", "displacement_angstrom"),
                        warning="Zero-based atom indices in the Plain MD topology before minimization.",
                    )
            if config.geometry_checks:
                from .geometry import display, evaluate

                report_stage("geometry", summary="Assessing the mapped prepared protein with CCTBX")
                quality["geometry"] = evaluate(model, config.geometry_checks, out)
                display(quality["geometry"], out, views)
            views.finish()
            out.json(
                "validation_report",
                "validation.json",
                {
                    **quality,
                    "package_sha256": bundle.sha256,
                    "integrity": "passed",
                    "purpose": bundle.manifest.purpose,
                },
            )
            _stats(model, quality["issues"], out)
            if config.retain_for_reuse:
                bundle.retain(config.bundle, out)
            out.metrics["integrity"] = "passed"


class DeriveWorkflow(StructureWorkflow):
    tool_name = "derive"

    def execute(self, config: DeriveConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            bundle = unpack(config.bundle, Path(tmp) / "parent", config.expected_sha256)
            model, plan, decisions, graph, _ = verify(bundle)
            if bundle.manifest.purpose not in {"canonical", "refinement", config.purpose}:
                raise ReviewRequired(
                    "Start method-specific revisions from the reviewed canonical parent"
                )
            bundle.inherit(out)
            step = _step(config, "structure/derive")
            if config.hydroxyl_edits:
                from .rotations import apply, archive

                if bundle.manifest.purpose == "refinement" or "refinement_parent" in bundle.paths:
                    raise ReviewRequired("Review hydroxyl orientations before refinement")
                archive(config, out)
                apply(model, decisions, graph, out.paths, step["files"], config.hydroxyl_edits)
                out.metrics["hydroxyl_rotations"] = len(config.hydroxyl_edits)
            plan["steps"].append(step)
            ligand = graph["residue"] if graph else None
            water = decide(model, config.water_decisions, ligand, config.exposure, config.purpose)
            publish(model, plan, decisions, graph, water, out)


class AdoptWorkflow(StructureWorkflow):
    tool_name = "adopt"

    def execute(self, config: AdoptConfig, out: Output):
        from . import refinement

        with TemporaryDirectory(dir=out.root.parent) as tmp:
            work = Path(tmp)
            parent = unpack(config.bundle, work / "parent", config.expected_sha256)
            verified = verify(parent)
            report_stage(
                "refinement",
                summary="Replaying MD topology, mobility, chemistry and coordinate checks",
            )
            refinement.archive(config, out)
            model, plan, decisions, graph, pose, moves, report = refinement.apply(
                parent, verified, config, out.paths, work
            )
            parent.inherit(out, replace_pose=True)
            cofactors.refine(model, parent.paths, out, moves)
            copy_verified(pose, out.file("reference_ligand", "reference.sdf"))
            out.json("ligand_graph", "ligand_graph.json", graph)
            out.json("displacement_report", "displacement.json", moves)
            out.json("refinement_report", "refinement.json", report)
            plan["steps"].append(_step(config, "structure/adopt"))
            water = annotate(model, graph["residue"], config.exposure)
            out.metrics.update(
                refinement_mode=config.mode,
                mapped_bonds=report["connectivity"]["mapped_bonds"],
                heavy_rmsd_angstrom=moves["groups"]["global_heavy"]["raw"]["rmsd"],
            )
            publish(model, plan, decisions, graph, water, out)
