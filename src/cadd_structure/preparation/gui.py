"""Workbench extension. The host owns authentication, drafts, compute and execution."""

from dataclasses import replace
from functools import partial
from importlib import resources
from importlib.metadata import entry_points
from importlib.util import find_spec
from typing import ClassVar

from caddforge.gui import GuiEditorSpec, GuiNavItem, GuiToolSpec
from caddforge.gui import GuiFieldGroup as Group
from caddforge.gui import GuiResultActionSpec as Action
from caddforge.gui import GuiResultView as View

from ..gui_catalog import FOLDING, PREPARATION, catalog_groups, folding_tools
from ..ligandmpnn import gui as ligandmpnn
from . import gui_actions as actions
from .config import EXPERIMENTAL_INPUTS, MAX_CANDIDATES, PREDICTION_INPUTS, RBFE_READERS


def review(config):
    return {
        "rows": {
            "Water policy": "Retain all unless explicitly edited",
            "Explicit water decisions": len(config.water_decisions),
            "Selected hydroxyl rotations": len(getattr(config, "hydroxyl_edits", {})),
            "Reviewed residue states": len(getattr(config, "residue_states", {})),
            "Revision": getattr(config, "purpose", "canonical"),
        },
        "warnings": [
            "Verify the selected model and hydration context. Readiness for each downstream method is assessed separately."
        ],
    }


def database_review(config):
    warnings = []
    if config.action == "sync" and not config.preview_only:
        warnings.append("This transfers the full wwPDB mmCIF archive. Verify free space first.")
    if config.action == "install":
        scope = ", ".join(f"{item.name} {item.version}" for item in config.enabled())
    elif config.action == "prefetch":
        scope = f"{len(config.prefetch)} requests from {config.snapshot or 'public providers'}"
    elif config.action == "sync":
        scope = "Full wwPDB mmCIF archive"
    else:
        scope = str(
            config.mirror_dir or config.snapshot or "Active catalogue and coordinate snapshot"
        )
    rows = {"Operation": config.action, "Root": str(config.databases_dir), "Scope": scope}
    if config.action in {"install", "sync", "prefetch"}:
        rows["Preview only"] = config.preview_only
    if config.action in {"install", "sync", "index"} and not config.preview_only:
        rows["Activate after verification"] = config.activate
    if config.action == "prefetch":
        rows["Cache"] = str(config.cache_dir)
    return {"rows": rows, "warnings": warnings}


def handoff_review(config):
    tasks = {
        "md/minimize": "Check the complex, ligand, cofactors and protein records",
        "md/plain-md": "Check simulation inputs and receptor templates before solvation",
        "md/gamd": "Build and reopen the explicit-solvent Amber system",
        "md/openbpmd": "Verify the dry complex, native ligand map and reference frame",
        "docking/unidock": "Check the rigid receptor, retained waters and docking box",
        "fep/openfe-abfe": "Check the neutral reference and OpenMM receptor templates",
        "fep/rbfe": "Check the Hybrid RBFE receptor and ligand poses",
        "fep/openfe-rbfe-septop": "Check the SepTop receptor and ligand poses",
    }
    rows = {
        "Consumer": config.consumer,
        "Worker task": tasks[config.consumer],
        "Expected package SHA-256": config.expected_sha256 or "No external digest supplied",
    }
    warnings = []
    if config.rbfe:
        rows["Network"] = (
            "Compare the reviewed bundle with the plan"
            if config.rbfe_network
            else "Planning inputs only"
        )
        rows["Pose review"] = config.rbfe.frame_review
        rows["Additional ligand SHA-256"] = config.rbfe.ligand_sha256
        if config.rbfe_network:
            rows["Approved network SHA-256"] = config.rbfe.network_sha256
            rows["Plan report SHA-256"] = config.rbfe.plan_sha256
        warnings.append(
            "Use only a single prepared receptor and same-charge ligands in its original frame. This check does not run edge simulations."
        )
    elif config.gamd:
        rows["Draft production (ns)"] = config.gamd.production_ns
        rows["Master seed"] = str(config.gamd.seed)
        warnings.append(
            "This job runs AmberTools and builds the full solvent box. It does not start dynamics."
        )
    elif config.consumer == "md/openbpmd":
        warnings.append(
            "Requires a dry derivative. This check preserves hydrogens and never removes waters."
        )
    elif config.consumer == "docking/unidock":
        rows["Receptor source"] = (
            "Supplied PDBQT" if config.converted_receptor else config.receptor_converter
        )
        rows["Reviewed receptor charge"] = config.receptor_net_charge
    return {"rows": rows, "warnings": warnings}


def fetch_view(job, result):
    if result and "sources_manifest" in result.paths:
        summary = actions.indexed(job, result)
        summary["disabled_actions"] = ["inspect"]
        summary["downloads"] = [
            {"label": code.upper(), "path": str(result.paths[f"source_{i}"])}
            for i, code in enumerate(result.extra["identifiers"][:10])
        ]
        return summary
    eligible = result and result.extra.get("resource") in {"coordinates", "assembly"}
    view = {"kind": "metrics", "disabled_actions": [] if eligible else ["inspect"]}
    if eligible and job.tool_name == "fetch" and "source_record" in result.paths:
        record = actions.read_json(actions.owned(job, result, "source_record"))
        code = record.get("identifier")
        if code:
            view["metrics"] = {
                "identifier": code.upper(),
                "revision": record.get("revision"),
                **({"model": record["model_entity"]} if record.get("model_entity") else {}),
            }
            view["downloads"] = [
                {"label": code.upper(), "path": str(result.paths["source"])},
            ]
            if "predicted_error" in result.paths:
                view["downloads"].append(
                    {
                        "label": "Predicted aligned error",
                        "path": str(result.paths["predicted_error"]),
                    }
                )
    return view


def spec(
    name,
    title,
    description,
    groups,
    *,
    category=PREPARATION,
    icon,
    editors=(),
    result_actions=(),
    analysis=None,
    review_adapter=None,
    fixed_fields=None,
    config_preparer=None,
):
    return GuiToolSpec(
        "structure/" + name,
        title,
        description,
        category,
        icon,
        groups=tuple(groups),
        editors=tuple(editors),
        analysis_adapter=analysis,
        result_actions=tuple(result_actions),
        review_adapter=review_adapter,
        fixed_fields=fixed_fields or {},
        config_preparer=config_preparer,
        results=(View("metrics"), View("table"), View("structure"))
        if analysis == actions.indexed
        else (View("metrics"),),
    )


def editor(title, *fields):
    return GuiEditorSpec("structure-review", title, "workbench.js", config_fields=fields)


def source_inputs():
    return Group(
        "Source observations",
        ("input_path", "source_record", "expected_sha256", "source_kind"),
        step="inputs",
    )


def tools():
    # Inspect distribution metadata without loading another scientific plugin.
    installed = {entry.name for entry in entry_points(group="caddforge.gui_extensions")}
    consumer_actions = tuple(
        Action(key, title, target, partial(actions.checked_draft, target=target))
        for key, (target, title) in actions.CONSUMERS.items()
        if target.split("/")[0] + "-gui" in installed
    )
    predictions = Group(
        "Prediction attachments",
        tuple(PREDICTION_INPUTS),
        step="inputs",
        description="Raw AlphaFold DB response and optional predicted aligned error for the matching model.",
    )
    attachments = Group(
        "Experimental attachments",
        tuple(EXPERIMENTAL_INPUTS),
        step="inputs",
        description="Optional validation, UniProt mappings, entry metadata and reflections for the deposited observations.",
    )
    components = (
        Group("Ligand", ("sdf_mode", "complete_ligand", "ligand_atom_map")),
        Group("Cofactor residue IDs and file indices", ("cofactors",)),
    )
    reusable_actions = (
        Action("derive", "Create method derivative", "structure/derive", actions.derive_draft),
        Action(
            "network",
            "Inspect hydrogen network",
            "structure/hydrogen-network",
            actions.validate_draft,
        ),
    )
    prepared_actions = (
        Action("ligandmpnn", "Use in LigandMPNN", "structure/ligandmpnn", actions.validate_draft),
        *reusable_actions,
        Action("validate", "Verify package", "structure/validate", actions.validate_draft),
    )
    microstates = Action(
        "microstates", "Review alternative states", "structure/microstates", actions.validate_draft
    )
    handoff = Action(
        "handoff", "Check downstream inputs", "structure/handoff", actions.handoff_draft
    )
    evidence = Group(
        "Evidence",
        ("exposure", "predict_pka", "ph"),
        description="Predictions are evidence for review. Protein chemical states remain explicit.",
    )
    return (
        spec(
            "search",
            "PDB Search",
            "Search RCSB or a local PDB index by protein, UniProt ID, ligand or resolution.",
            [
                Group(
                    "Search location",
                    ("provider", "database_dir", "snapshot"),
                    step="inputs",
                    description="RCSB receives the query including any supplied sequence or ligand representation.",
                ),
                Group(
                    "Entry and target",
                    (
                        "identifier",
                        "uniprot",
                        "protein_name",
                        "organism",
                        "method",
                        "max_resolution",
                    ),
                ),
                Group("Ligand", ("ligand", "similar_ligand_smiles")),
                Group(
                    "Sequence",
                    (
                        "sequence",
                        "sequence_engine",
                        "minimum_identity",
                        "minimum_coverage",
                        "limit",
                    ),
                ),
            ],
            icon="search",
            analysis=actions.indexed,
            result_actions=[
                Action("choose", "Download structures", "structure/fetch", actions.download_draft)
            ],
        ),
        spec(
            "fetch",
            "PDB Download",
            "Download PDB structures by ID or search result, or get an AlphaFold DB model by UniProt ID.",
            [
                Group("Download limits and verification", ("max_bytes", "expected_sha256")),
                Group(
                    "AlphaFold DB confidence review",
                    ("confidence_review",),
                    advanced=True,
                    show_when={"provider": "alphafold"},
                ),
            ],
            icon="download",
            editors=[
                editor(
                    "Download source",
                    "identifier",
                    "provider",
                    "resource",
                    "assembly_id",
                    "prediction_id",
                    "include_pae",
                )
            ],
            fixed_fields={
                "input_path": None,
                "assembly_parent_path": None,
                "database_dir": None,
                "snapshot": None,
                "offline": False,
                "mirror_dir": None,
                "shared_cache_dir": None,
                "cache_dir": None,
                "refresh": False,
            },
            config_preparer=actions.download_config,
            review_adapter=actions.download_review,
            analysis=fetch_view,
            result_actions=[
                Action("inspect", "Inspect coordinates", "structure/inspect", actions.inspect_draft)
            ],
        ),
        spec(
            "inspect",
            "Inspect Structure",
            "Select chains, ligands and alternate conformations. Check missing atoms and waters.",
            [
                Group(
                    "Source observations",
                    ("input_path", "source_kind"),
                    step="inputs",
                    description="Choose a downloaded structure under Previous job, upload a file or enter a server path.",
                ),
                Group(
                    "Source record and checksum",
                    ("source_record", "expected_sha256"),
                    step="inputs",
                    advanced=True,
                    description="Previous job fills these in from the selected download.",
                ),
                replace(attachments, advanced=True),
                replace(predictions, advanced=True),
                Group(
                    "Preview chemical evidence",
                    ("ccd_path", "ligand_sdf", "cofactor_paths"),
                    step="inputs",
                    advanced=True,
                    description="Optional. Resolve selection first. Reuse the checked graphs and proposed coordinates in a preparation draft.",
                ),
                Group("Preview heavy-atom additions", ("reconstruct_missing_atoms", "seed")),
                *components,
                evidence,
                Group("Crystal packing", ("crystal_contact_radius_angstrom",)),
                Group("Optional CCTBX geometry", ("geometry_checks",)),
            ],
            icon="eye",
            analysis=actions.indexed,
            editors=[editor("Selection", "selection", "review_groups")],
            result_actions=[
                Action("select", "Revise selection", "structure/inspect", actions.reinspect_draft),
                Action(
                    "model", "Model from this template", "structure/model", actions.modelling_draft
                ),
                Action(
                    "prepare", "Prepare selected model", "structure/prepare", actions.prepare_draft
                ),
            ],
        ),
        spec(
            "prepare",
            "Prepare Structure",
            "Repair missing atoms, review protonation states and keep experimental waters by default.",
            [
                source_inputs(),
                attachments,
                predictions,
                Group(
                    "Chemical evidence",
                    ("inspection_path", "ccd_path", "ligand_sdf", "cofactor_paths"),
                    step="inputs",
                ),
                Group(
                    "Plan",
                    (
                        "mode",
                        "reconstruct_missing_atoms",
                        "hydrogen_placement",
                        "complete_waters",
                        "termini_policy",
                        "seed",
                        "export_pdb",
                    ),
                ),
                *components,
                evidence,
            ],
            icon="molecule",
            analysis=actions.indexed,
            review_adapter=review,
            editors=[
                editor(
                    "Review sites",
                    "selection",
                    "review_groups",
                    "residue_states",
                    "acid_proton_sites",
                    "coupled_site_reviews",
                    "water_decisions",
                )
            ],
            result_actions=(*prepared_actions, microstates),
        ),
        spec(
            "validate",
            "Validate Structure",
            "Check atom identities, chemical bonds and water retention in a prepared structure.",
            [
                Group("Reviewed model", ("bundle", "expected_sha256"), step="inputs"),
                Group(
                    "Reuse this package",
                    ("retain_for_reuse",),
                    description="Keep the exact verified archive and review records to open new drafts from this result.",
                ),
                Group("Optional CCTBX geometry", ("geometry_checks",)),
                Group("Crystal packing", ("crystal_contact_radius_angstrom",)),
                Group("Archived X-ray evidence", ("export_density_maps",)),
                Group("Water access to bulk solvent", ("probe_path_waters", "probe_grid_angstrom")),
                Group(
                    "Plain MD solvation check",
                    ("simulation_topology_path", "solvated_structure_path"),
                ),
            ],
            icon="circleCheck",
            analysis=actions.indexed,
            result_actions=(*reusable_actions, microstates, handoff),
        ),
        spec(
            "derive",
            "Structure Derivatives",
            "Edit waters or hydroxyl orientations in a separate copy for docking, MD or FEP.",
            [
                Group("Reviewed parent", ("bundle", "expected_sha256", "purpose"), step="inputs"),
                Group("Water evidence", ("exposure",)),
                Group(
                    "Reviewed hydroxyl changes",
                    ("network_report", "network_control", "network_proposal"),
                ),
            ],
            icon="branch",
            analysis=actions.indexed,
            editors=[editor("Reviewed edits", "water_decisions", "hydroxyl_edits")],
            review_adapter=review,
            result_actions=(*prepared_actions, handoff),
        ),
        spec(
            "handoff",
            "Docking, MD & FEP Checks",
            "Check a prepared model against the requirements of a docking, MD or FEP workflow.",
            [
                Group(
                    "Reviewed derivative", ("bundle", "expected_sha256", "consumer"), step="inputs"
                ),
                Group(
                    "Optional UniDock input",
                    ("converted_receptor",),
                    step="inputs",
                    show_when={"consumer": "docking/unidock"},
                ),
                *(
                    Group(
                        "RBFE poses and optional reviewed network",
                        ("rbfe_ligands", "rbfe_network", "rbfe_plan"),
                        step="inputs",
                        show_when={"consumer": target},
                    )
                    for target in RBFE_READERS
                ),
                *(
                    Group(
                        "RBFE review",
                        ("rbfe",),
                        description="Pin the additional SDF and explain the coordinate frame. Supply the network and planning report digests only when returning a reviewed network.",
                        show_when={"consumer": target},
                    )
                    for target in RBFE_READERS
                ),
                Group(
                    "GaMD parameterization",
                    ("gamd",),
                    description="Build and reopen explicit-solvent Amber parameters using MD. No dynamics are run.",
                    show_when={"consumer": "md/gamd"},
                ),
                Group(
                    "UniDock receptor",
                    (
                        "receptor_converter",
                        "receptor_net_charge",
                        "box_center",
                        "box_size",
                    ),
                    show_when={"consumer": "docking/unidock"},
                ),
            ],
            icon="link",
            analysis=actions.checked_view,
            review_adapter=handoff_review,
            result_actions=consumer_actions,
        ),
        spec(
            "microstates",
            "Receptor Microstates",
            "Create alternative protonation states with the same ligand and heavy-atom coordinates.",
            [
                Group("Canonical reference", ("bundle", "expected_sha256"), step="inputs"),
            ],
            icon="layers",
            analysis=actions.indexed,
            editors=[editor("Alternative assignments", "hypotheses")],
        ),
        spec(
            "hydrogen-network",
            "Hydrogen Bond Network",
            "Review hydrogen positions from PDB2PQR or Reduce2, or check contacts with Probe2.",
            [
                Group("Hydrogenated model", ("bundle", "expected_sha256"), step="inputs"),
                Group("Analysis", ("engine", "scope")),
            ],
            icon="network",
            analysis=actions.indexed,
            result_actions=(
                Action(
                    "hydroxyl",
                    "Review hydroxyl rotations",
                    "structure/derive",
                    actions.hydroxyl_draft,
                ),
            ),
        ),
        spec(
            "adopt",
            "Import MD Refinement",
            "Check atomic displacements before accepting coordinates from an MD minimization.",
            [
                Group("Reviewed parent", ("bundle", "expected_sha256"), step="inputs"),
                Group(
                    "Complete MD export",
                    ("candidate_path", "candidate_ligand", "candidate_states", "candidate_links"),
                    step="inputs",
                ),
                Group(
                    "Amber model and positions",
                    (
                        "topology_path",
                        "amber_coordinates_path",
                        "prepared_coordinates_path",
                        "coordinates_path",
                    ),
                    step="inputs",
                ),
                Group(
                    "MD evidence",
                    (
                        "result_path",
                        "preparation_path",
                        "diagnostics_path",
                        "regions_path",
                        "atom_mapping_path",
                        "mapping_path",
                    ),
                    step="inputs",
                ),
                Group(
                    "Approved mobility",
                    (
                        "purpose",
                        "mode",
                        "constraints",
                        "region_settings",
                        "reviewed_flags",
                        "exposure",
                    ),
                ),
            ],
            icon="check",
            analysis=actions.indexed,
            result_actions=prepared_actions,
        ),
        spec(
            "model",
            "ProMod3",
            "Model missing loops, rebuild side chains or create a homology model from a template.",
            [
                Group("Template", ("input_path", "source_record"), step="inputs"),
                predictions,
                Group("Inspected template", ("source_kind", "expected_sha256", "selection")),
                Group(
                    "Optional AlphaFold DB loop guide",
                    (
                        "guide",
                        "guide_path",
                        "guide_record",
                        "guide_metadata_path",
                        "guide_pae_path",
                    ),
                ),
                Group(
                    "Fragment search",
                    ("exclude_entries", "seed", "max_candidates", "cluster_radius_angstrom"),
                ),
            ],
            icon="molecule",
            editors=[editor("Modelling task", "chain", "loop", "sidechains", "homology")],
            analysis=actions.indexed,
            result_actions=[
                Action(
                    f"inspect_{i}",
                    f"Inspect candidate {i}",
                    "structure/inspect",
                    partial(actions.candidate_draft, index=i),
                )
                for i in range(1, MAX_CANDIDATES + 1)
            ],
        ),
        spec(
            "align",
            "Align Structures",
            "Superpose chains with Gemmi, measure Cα RMSD and find shared water sites.",
            [
                Group(
                    "Moving model",
                    ("input_path", "source_record", "prediction_metadata_path", "pae_path"),
                    step="inputs",
                ),
                Group(
                    "Reference model",
                    (
                        "reference_path",
                        "reference_record",
                        "reference_prediction_metadata_path",
                        "reference_pae_path",
                    ),
                    step="inputs",
                ),
                Group(
                    "Correspondence",
                    (
                        "chain_pairs",
                        "selection",
                        "reference_selection",
                        "source_kind",
                        "reference_kind",
                    ),
                ),
                Group(
                    "Criteria", ("minimum_identity", "minimum_coverage", "water_cutoff_angstrom")
                ),
            ],
            icon="layers",
            analysis=actions.indexed,
        ),
        spec(
            "ensemble",
            "Receptor Ensemble",
            "Compare receptor conformations across an ensemble and cluster similar structures.",
            [
                Group("Prepared packages in order", ("member_paths",), step="inputs"),
                Group("Member names, states and paired chains", ("members", "reference")),
                Group("Shared sites", ("minimum_identity", "minimum_coverage", "fit_residues")),
                Group("Clustering", ("cluster_cutoff_angstrom", "write_pose_manifest")),
            ],
            icon="branch",
            analysis=actions.indexed,
        ),
        spec(
            "water-conservation",
            "Water Conservation",
            "Compare water sites and their local networks across aligned crystal structures.",
            [
                Group("Deposited coordinates", ("reference_path", "member_paths"), step="inputs"),
                Group("Selections and state labels", ("reference", "comparisons")),
                Group(
                    "Comparison criteria",
                    (
                        "maximum_resolution_angstrom",
                        "maximum_local_rmsd_angstrom",
                        "minimum_identity",
                        "minimum_coverage",
                        "local_radius_angstrom",
                        "water_cutoff_angstrom",
                    ),
                ),
            ],
            icon="network",
            analysis=actions.indexed,
        ),
        spec(
            "batch-inputs",
            "Batch Inputs",
            "Pair coordinate files with ligand records for a batch of preparation jobs.",
            [
                Group(
                    "Ordered inputs",
                    ("member_paths", "expected_digests", "ccd_paths", "ligand_paths"),
                    step="inputs",
                )
            ],
            icon="folder",
            analysis=actions.indexed,
        ),
        spec(
            "databases",
            "Database Downloads",
            "Download ColabFold databases, PDB templates and model weights. Manage local PDB snapshots.",
            [
                Group(
                    "Operation",
                    ("action", "databases_dir"),
                    step="inputs",
                    description="Status lists active resources without downloading anything.",
                ),
                Group(
                    "Read-only inventory",
                    (),
                    show_when={"action": "status"},
                    description=(
                        "Check active search databases, model parameters and the coordinate snapshot. "
                        "PDB100 provides templates. An experimental coordinate mirror is separate. "
                        "Continue without changing any resources."
                    ),
                ),
                Group(
                    "Index a local mirror",
                    ("mirror_dir", "build_mmseqs", "activate"),
                    show_when={"action": "index"},
                    description="The source mirror stays read-only. Store the index outside it.",
                ),
                Group(
                    "Synchronize the wwPDB archive",
                    ("dry_run", "build_mmseqs", "activate"),
                    show_when={"action": "sync"},
                    description=(
                        "Preview is on by default. Disabling it transfers the complete mmCIF archive. "
                        "Check available space before proceeding."
                    ),
                ),
                Group(
                    "Activate a verified coordinate snapshot",
                    ("snapshot",),
                    show_when={"action": "activate"},
                    description="This leaves the active search databases and model weights unchanged.",
                ),
                Group(
                    "Stage selected resources",
                    ("snapshot", "cache_dir", "prefetch", "dry_run"),
                    show_when={"action": "prefetch"},
                    description=(
                        "Selecting a snapshot previews offline storage by default. Without a snapshot, "
                        "public downloads start on submission unless dry run is enabled."
                    ),
                ),
                Group(
                    "Catalogue installation",
                    ("databases", "archive_dir", "work_dirs", "colabfold_env_pack_path"),
                    show_when={"action": "install"},
                    description="Install search databases, templates or model parameters.",
                ),
                Group(
                    "Installation settings",
                    (
                        "dry_run",
                        "activate",
                        "engine_env_cache_dir",
                        "keep_archives",
                        "threads",
                        "free_space_reserve_gib",
                        "download",
                    ),
                    show_when={"action": "install"},
                ),
            ],
            category=FOLDING,
            icon="server",
            review_adapter=database_review,
        ),
        *folding_tools(),
        spec(
            "import-pose",
            "Import Predicted Pose",
            "Inspect a co-folded pose from Predict or Cofoldia with the matching receptor and ligand.",
            [
                Group(
                    "Published manifests",
                    ("manifest_path", "hypotheses_path"),
                    step="inputs",
                    description=(
                        "Use the original prediction directory. Keep the manifest and its "
                        "companion files together on the submission host."
                    ),
                ),
                Group("Original prediction", ("pose_id", "partial_ensemble_reason")),
            ],
            category=FOLDING,
            icon="upload",
            analysis=fetch_view,
            result_actions=[
                Action("inspect", "Inspect prediction", "structure/inspect", actions.inspect_draft)
            ],
        ),
        ligandmpnn.descriptor(),
    )


def _router():
    from caddforge.core.execution import load_result_for_job
    from caddforge.core.job_registry import get_job, initialize_registry, query_jobs
    from fastapi import APIRouter, HTTPException, Query, Request

    router = APIRouter()
    ligandmpnn.register(router)

    @router.get("/downloads")
    def downloads(
        request: Request,
        search: str = "",
        offset: int = Query(0, ge=0),
        limit: int = Query(100, ge=1, le=200),
    ):
        """Page by coordinate, including individual members of a multi-ID download."""
        registry = request.app.state.workbench.config.registry_path
        initialize_registry(registry)
        term = search.strip().casefold()
        items = []
        cursor = 0
        while True:
            jobs, total = query_jobs(
                registry_path=registry,
                tool="structure/fetch",
                statuses=["COMPLETED"],
                offset=cursor,
                limit=100,
            )
            for job in jobs:
                try:
                    for item in actions.download_options(job, load_result_for_job(job)):
                        if term not in item["label"].casefold():
                            continue
                        if offset:
                            offset -= 1
                        elif len(items) == limit:
                            return {"items": items, "truncated": True}
                        else:
                            items.append(item)
                except (KeyError, TypeError, ValueError, OSError):
                    continue
            cursor += len(jobs)
            if not jobs or cursor >= total:
                return {"items": items, "truncated": False}

    @router.get("/downloads/{choice}")
    def inspect_download(request: Request, choice: str):
        job_id, _, index = choice.partition(":")
        if not job_id or not index.isascii() or not index.isdecimal() or len(index) > 10:
            raise HTTPException(422, "Invalid structure download selection")
        registry = request.app.state.workbench.config.registry_path
        job = get_job(job_id, registry_path=registry)
        if not job or job.metadata.get("section") != "structure" or job.tool_name != "fetch":
            raise HTTPException(404, "Structure download not found")
        try:
            draft = actions.download_draft_for_inspection(job, load_result_for_job(job), int(index))
        except (IndexError, KeyError, TypeError, ValueError, OSError) as exc:
            raise HTTPException(
                422,
                "The downloaded coordinates or matching source record are unavailable or have changed.",
            ) from exc
        return {"config": draft}

    @router.get("/pdb-searches")
    def searches(
        request: Request,
        selected: str | None = None,
        search: str = "",
        offset: int = Query(0, ge=0),
    ):
        """Do not offer arbitrary job files as download requests."""
        registry = request.app.state.workbench.config.registry_path
        initialize_registry(registry)
        jobs, total = query_jobs(
            registry_path=registry,
            tool="structure/search",
            statuses=["COMPLETED"],
            search=search,
            offset=offset,
            limit=100,
        )
        stop = offset + len(jobs)
        if selected and not offset and not any(j.id == selected for j in jobs):
            prior = get_job(selected, registry_path=registry)
            if prior:
                jobs.insert(0, prior)
        options = []
        for job in jobs:
            if job.tool_name != "search" or job.metadata.get("section") != "structure":
                continue
            try:
                item = actions.public_search_option(job, load_result_for_job(job))
                if item:
                    options.append(item)
            except (KeyError, OSError, TypeError, ValueError):
                continue
        return {"items": options, "next_offset": stop if stop < total else None}

    @router.get("/review/{job_id}")
    def recorded(
        job_id: str,
        request: Request,
        water_id: str | None = None,
        hydroxyl_id: str | None = None,
        site_id: str | None = None,
    ):
        registry = request.app.state.workbench.config.registry_path
        job = get_job(job_id, registry_path=registry)
        if not job or job.metadata.get("section") != "structure":
            raise HTTPException(404, "Structure job not found")
        try:
            result = load_result_for_job(job)
            if result is None:
                raise ValueError("The source job has no committed result")
            if sum(key is not None for key in (water_id, hydroxyl_id, site_id)) > 1:
                raise ValueError("Choose one environment")
            if site_id is not None:
                return actions.site_scene(job, result, site_id)
            if hydroxyl_id is not None:
                return actions.hydroxyl_scene(job, result, hydroxyl_id)
            if water_id is not None:
                return actions.water_scene(job, result, water_id)
            return actions.review_data(job, result)
        except (KeyError, ValueError, TypeError, OSError) as exc:
            raise HTTPException(
                422, "The reviewed Structure result is unavailable or inconsistent"
            ) from exc

    return router


class StructureExtension:
    plugin_id = "structure"
    display_name = "Structure"
    api_version = "v1"
    ui_compat_version = "1"
    remote_entry = None
    frontend_dir = str(resources.files(__package__).joinpath("gui_static"))
    tools = tools()
    catalog_groups = catalog_groups()
    catalog_in_workspace = False
    input_editors: ClassVar = {"structure/fetch": "structure-review"}
    previous_job_inputs: ClassVar = {
        "structure/inspect": {
            "input_path": {
                "endpoint": "downloads",
                "label": "Downloaded structure",
                "search_hint": "Filter by PDB ID, UniProt ID or download job…",
                "linked_fields": (
                    "source_record",
                    "expected_sha256",
                    "source_kind",
                    "selection",
                    "review_groups",
                    *EXPERIMENTAL_INPUTS,
                    *PREDICTION_INPUTS,
                    "ccd_path",
                    "ligand_sdf",
                    "ligand_atom_map",
                    "cofactors",
                    "cofactor_paths",
                ),
            },
            # The coordinate selection already supplies these linked provenance files.
            "source_record": False,
            "prediction_metadata_path": False,
            "pae_path": False,
        },
    }

    @staticmethod
    def draft_defaults(tool_id, defaults):
        if tool_id == "structure/cofoldia":
            # Match show-config without copying any of its example inputs.
            from ..cofoldia.config import _preset_decided_phases

            return _preset_decided_phases(defaults)
        return defaults

    def __init__(self):
        self.nav_items = [
            GuiNavItem("/structure", self.display_name, module="catalog", icon="molecule")
        ]
        self.remote_modules = []
        self.router = _router() if find_spec("fastapi") else None
