"""Cross-check the reviewed observations, evidence, chemistry and every projection."""

from __future__ import annotations

import math
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import file_sha256
from pydantic import TypeAdapter

from . import chemistry, experimental, md, poses
from . import prediction as predicted
from .config import EXPERIMENTAL_INPUTS, PREDICTION_INPUTS, SHA256, DeriveSettings, PrepareConfig
from .formats import mmcif, project
from .model import Model, load_model
from .package import Bundle, fingerprint, read_json
from .protonation import check_couplings, prediction_input, states
from .runtime import canonical_json, digest
from .selection import select
from .validation import sulfur_links, validation
from .waters import annotate, decide


def _replay_derivatives(model, steps, ligand, *, paths=None, decisions=None, graph=None):
    from .config import ROTATION_INPUTS

    purpose = None
    rotated = False
    for entry in steps:
        if entry["tool"] != "structure/derive":
            raise ValueError("Unexpected operation or files in method revision history")
        edit = DeriveSettings.model_validate(entry["settings"])
        required = {"bundle"} | (set(ROTATION_INPUTS) if edit.hydroxyl_edits else set())
        if entry["files"].keys() != required:
            raise ValueError("Unexpected evidence for a method revision")
        parent = TypeAdapter(SHA256).validate_python(entry["files"]["bundle"])
        if edit.expected_sha256 and parent != edit.expected_sha256:
            raise ValueError("Derived package parent differs from requested hash")
        if purpose and edit.purpose != purpose:
            raise ValueError("Method-specific derivatives cannot change purpose")
        purpose = edit.purpose
        if edit.hydroxyl_edits:
            from .rotations import apply

            if paths is None or rotated:
                raise ValueError(
                    "Only one reviewed orientation step is supported before refinement"
                )
            apply(model, decisions, graph, paths, entry["files"], edit.hydroxyl_edits)
            rotated = True
        decide(
            model,
            edit.water_decisions,
            ligand,
            edit.exposure,
            edit.purpose,
            version=entry.get("water_rule_version", 2),
        )
    if paths is not None and rotated != ("network_report" in paths):
        raise ValueError("Unexpected or missing hydroxyl rotation evidence")


def placement_context(model: Model, paths: dict[str, Path], plan: dict):
    """Recover the shared chemistry before MD placement and reviewed water edits."""
    from . import cofactors, reconstruction
    from .ligands import ligand_graph
    from .operations import _verified_preview

    if plan["schema_version"] != 1 or plan["policy_version"] != 1:
        raise ValueError("Unsupported preparation plan")
    first = plan["steps"][0]
    if first["tool"] != "structure/prepare":
        raise ValueError("Invalid preparation history")
    files = {
        "input_path": "original",
        "source_record": "source_record",
        "ccd_path": "ccd",
        "ligand_sdf": "ligand_sdf",
        "inspection_path": "inspection",
        **EXPERIMENTAL_INPUTS,
        **PREDICTION_INPUTS,
    }
    inputs = {name: paths[role] for name, role in files.items() if role in paths}
    inputs.update(cofactors.inputs(paths))
    if first["files"] != {
        name: [file_sha256(p) for p in path] if isinstance(path, list) else file_sha256(path)
        for name, path in inputs.items()
    }:
        raise ValueError("Archived source evidence differs from reviewed inputs")
    settings = first["settings"]
    if settings.keys() & set(PrepareConfig.input_fields):
        raise ValueError("A preparation plan must bind evidence by content, not producer paths")
    config = PrepareConfig(**settings, **inputs)
    if config.expected_sha256 and config.expected_sha256 != model.source_sha256:
        raise ValueError("Prepared coordinates differ from requested revision")
    replay = load_model(
        config.input_path,
        config.source_kind,
        config.selection.model_number,
        model.source_sha256,
        config.source_record,
    )
    poses.attach(replay, config)
    if replay.metadata["source_record"].get("provider") == "promod3" and not (
        config.inspection_path or config.expected_sha256
    ):
        raise ValueError("No selected modelling hypothesis in preparation plan")
    select(replay, config.selection)
    experimental.attach(replay, inputs)
    predicted.attach(replay, inputs, config.input_path)
    if config.inspection_path:
        preview = read_json(config.inspection_path)
        if not _verified_preview(preview, config, replay, software=first["software"]):
            raise ValueError("The archived inspection does not describe the reviewed preparation")
    ligand = config.selection.reference_ligand
    if ligand:
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / "reference.sdf"
            expected = ligand_graph(
                replay,
                ligand,
                config.ccd_path,
                config.ligand_sdf,
                config.ligand_atom_map,
                output,
                mode=config.sdf_mode,
                complete=config.complete_ligand,
            )
            if expected != read_json(paths["ligand_graph"]):
                raise ValueError(
                    "Ligand does not reproduce the reviewed mapping and authoritative chemistry"
                )
    cofactors.replay(config, replay, paths)
    if config.reconstruct_missing_atoms:
        reconstruction.replay(replay, model, config.seed)
    if any(sulfur_links(replay, assign=True)):
        raise ValueError("Reviewed sulfur connectivity cannot be reconstructed")
    if config.inspection_path:
        chemistry.check_preview(replay, config, paths, preview.get("chemistry"))
        if config.predict_pka:
            chemistry.check_prediction(preview, read_json(paths["pka_report"]))
    if config.predict_pka != ("pka_report" in paths):
        raise ValueError("Prediction evidence differs from the reviewed configuration")
    return replay, config


def source_check(model: Model, paths: dict[str, Path], plan: dict):
    """Replay each authorized operation in order. Never trust an edit just because it is in the log."""
    replay, config = placement_context(model, paths, plan)
    settings = plan["steps"][0]["settings"]
    ligand = config.selection.reference_ligand
    if "microstate" in plan:
        from .microstates import reference_decisions

        reference = reference_decisions(plan["microstate"], replay, config)
    decisions, _ = states(replay, config.residue_states, acid_sites=config.acid_proton_sites)
    if decisions != read_json(paths["protonation_states"]):
        raise ValueError("Protonation decision evidence changed")
    prediction = None
    if config.predict_pka:
        prediction = read_json(paths["pka_report"])
        projection, policy = prediction_input(replay)
        if (
            prediction.pop("record_sha256", None) != digest(canonical_json(prediction))
            or prediction["ph"] != config.ph
            or prediction["output_sha256"] != file_sha256(paths["pka"])
            or prediction.get("isotope_projection") != policy
            or prediction["input_sha256"] != digest(projection.data)
        ):
            raise ValueError("PROPKA evidence does not describe this preparation context")
    check_couplings(replay, prediction, decisions, config)
    if (config.hydrogen_placement == "md") != ("repair_report" in paths):
        raise ValueError("Missing or unexpected MD repair evidence")
    if config.hydrogen_placement == "md":
        md.replay_repair(replay, decisions, config, paths)
        if config.complete_waters:
            md.hydrate(replay, decisions, config, None, replay_from=model)
    decide(
        replay,
        config.water_decisions,
        ligand,
        config.exposure,
        "canonical",
        version=plan["steps"][0].get("water_rule_version", 2),
    )
    if "microstate" in plan:
        from .microstates import verify_hypothesis

        graph = read_json(paths["ligand_graph"]) if ligand else None
        verify_hypothesis(reference, plan, replay, decisions, graph)
    _replay_derivatives(
        replay,
        plan["steps"][1:],
        ligand,
        paths=paths,
        decisions=decisions,
        graph=read_json(paths["ligand_graph"]) if ligand else None,
    )
    if replay.model_dump(mode="json") != model.model_dump(mode="json"):
        raise ValueError("Unexpected coordinate, identity, chemistry or water edit during replay")
    return settings


def graph_check(model: Model, graph: dict, path: Path):
    from rdkit import Chem

    if graph["sdf_sha256"] != file_sha256(path):
        raise ValueError("Reference ligand differs from the reviewed graph")
    molecules = Chem.SDMolSupplier(str(path), removeHs=False)
    if len(molecules) != 1 or (mol := molecules[0]) is None or not mol.GetConformer().Is3D():
        raise ValueError("Expected a single 3D reference ligand")
    check_molecule(model, graph, mol)


def check_molecule(model: Model, graph: dict, mol):
    """Recheck an actual consumer's molecule, including its atom correspondence."""
    from rdkit import Chem

    from .ligands import _check_bonds

    if mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise ValueError("Expected one 3D ligand conformation")
    _check_bonds(mol)
    if (
        Chem.MolToSmiles(Chem.RemoveHs(mol)) != graph["smiles"]
        or Chem.GetFormalCharge(mol) != graph["formal_charge"]
    ):
        raise ValueError("Ligand graph, stereochemistry or net charge changed")
    mapping = graph["atom_map"]
    r = model.by_id[graph["residue"]]
    if (
        {a.uid for a in r.sites} != mapping.keys()
        or len(set(mapping.values())) != len(mapping)
        or any(type(i) is not int or not 0 <= i < mol.GetNumAtoms() for i in mapping.values())
    ):
        raise ValueError("Reference ligand atom map is no longer bijective")

    def edges(bonds):
        return sorted((min(i, j), max(i, j), kind) for i, j, kind in bonds)

    if edges(graph["bonds"]) != edges(
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType())) for b in mol.GetBonds()
    ):
        raise ValueError("Reference ligand bond orders no longer match the authoritative graph")
    for site in r.sites:
        i = mapping[site.uid]
        atom = mol.GetAtomWithIdx(i)
        if (
            atom.GetSymbol() != site.element
            or (site.charge is not None and site.charge != atom.GetFormalCharge())
            or not math.dist(site.xyz, mol.GetConformer().GetAtomPosition(i)) <= 0.002
        ):
            raise ValueError(f"Reference ligand atom identity changed at {site.uid}")
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1 and atom.GetIdx() not in mapping.values():
            raise ValueError("Unmapped reference ligand heavy atom")
    expected = {
        frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in mapping.values() and b.GetEndAtomIdx() in mapping.values()
    }
    actual = {
        frozenset((mapping[e.a], mapping[e.b]))
        for e in model.links
        if e.a in mapping and e.b in mapping
    }
    if actual != expected:
        raise ValueError("Reference ligand connectivity changed")


def verify(bundle: Bundle):
    """Only return a usable parent after content and scientific cross-checks."""
    manifest, paths = bundle.manifest, bundle.paths
    model = Model.model_validate(read_json(paths["model"]))
    plan = read_json(paths["configuration"])
    if not plan.get("steps") or plan["schema_version"] != 1 or plan["policy_version"] != 1:
        raise ValueError("Unsupported or empty preparation history")
    if (
        manifest.source_sha256 != model.source_sha256
        or digest(canonical_json(plan)) != manifest.plan_sha256
        or manifest.frame
        != {
            "model": model.model_number,
            "assembly": model.assembly,
            "source_kind": model.source_kind,
        }
    ):
        raise ValueError("Prepared manifest describes different settings or coordinates")
    if (
        plan["steps"][-1]["files"].get("bundle") != manifest.parent_sha256
        or plan["steps"][-1]["settings"].get("purpose", "canonical") != manifest.purpose
    ):
        raise ValueError("Revision parent or purpose mismatch")
    if any(step["tool"] == "structure/adopt" for step in plan["steps"]):
        from .refinement import verify_refinement

        settings = verify_refinement(bundle, model, plan)
    else:
        if "refinement_parent" in paths:
            raise ValueError("Unexpected MD refinement evidence")
        settings = source_check(model, paths, plan)
    saved_mmcif = paths["prepared_mmcif"].read_bytes()
    last = plan["steps"][-1]
    indexed = "coordinate_index_version" in last
    if indexed and (
        type(last["coordinate_index_version"]) is not int or last["coordinate_index_version"] != 1
    ):
        raise ValueError("Unsupported prepared coordinate index version")
    source = paths["original"] if indexed else None
    # A v1 development writer emitted an all-null optional confidence
    # column even for experiments. Accept only that exact serialization.
    if saved_mmcif != mmcif(model, input_path=source) and (
        indexed
        or b"_caddforge_site.source_plddt" not in saved_mmcif
        or any(r.source_plddt is not None for r in model.residues)
        or saved_mmcif != mmcif(model, empty_confidence=True)
    ):
        raise ValueError("Prepared mmCIF differs from its canonical model")
    decisions = read_json(paths["protonation_states"])
    graph = read_json(paths["ligand_graph"]) if "ligand_graph" in paths else None
    ligand = settings["selection"]["reference_ligand"]
    if (graph and graph["residue"]) != ligand or fingerprint(
        model, decisions, graph
    ) != manifest.microstate_sha256:
        raise ValueError("Reference ligand or microstate does not match manifest")
    if graph:
        graph_check(model, graph, paths["reference_ligand"])
    if "cofactor_graphs" in paths:
        for entry in read_json(paths["cofactor_graphs"])["graphs"].values():
            graph_check(model, entry, paths[entry["pose_role"]])
    current, _ = states(model, settings["residue_states"], acid_sites=settings["acid_proton_sites"])
    fields = ["state", "side_chain_charge", "proton_sites", "atom_ids", "parent"]
    if current.keys() != decisions.keys() or any(
        current[k][f] != decisions[k][f] for k in current for f in fields
    ):
        raise ValueError("Protonation assignments disagree with prepared sites")
    md_used = settings["hydrogen_placement"] == "md"

    records = read_json(paths["projections"])
    if records.keys() != ({"complex", "receptor"} & paths.keys()):
        raise ValueError("Missing or unexpected coordinate projection")
    if {"complex", "receptor"} - records.keys() != manifest.unavailable_outputs.keys() or (
        records and not settings["export_pdb"]
    ):
        raise ValueError("Coordinate projections differ from the reviewed export policy")
    if md_used and "complex" not in records:
        raise ValueError("Missing complex projection after MD repair")
    projected = md.legacy_model(model, decisions)
    for role, record in records.items():
        exclusion = {ligand} if ligand and role == "receptor" else set()
        projection = project(projected, exclude=exclusion)
        if projection.record() != record or projection.data != paths[role].read_bytes():
            raise ValueError(f"Unexpected {role} projection or identity map")
        if role == "complex" and graph:
            expected = {
                "schema_version": 1,
                "complex_sha256": record["sha256"],
                "template_sha256": graph["sdf_sha256"],
                "atom_pairs": [
                    {"complex_atom_serial": projection.serials[uid], "template_atom_index": index}
                    for uid, index in graph["atom_map"].items()
                ],
            }
            if read_json(paths["ligand_atom_map"]) != expected:
                raise ValueError("Published ligand mapping and reviewed correspondence disagree")
        if md_used:
            md.verify_pair(
                model,
                decisions,
                projection,
                paths[role],
                paths[role + "_protein_states"],
                paths[role + "_protein_links"],
            )
    water = read_json(paths["water_annotations"])
    exposure = plan["steps"][-1]["settings"].get("exposure", False)
    water_version = plan["steps"][-1].get("water_rule_version", 2)
    if canonical_json(water) != canonical_json(
        annotate(model, ligand, exposure, version=water_version)
    ):
        raise ValueError("Water contacts, protection or retained inventory are stale")
    quality = validation(model, graph=bool(graph), ligand=ligand, states_verified=md_used)
    saved_validation = read_json(paths["validation_report"])
    saved_validation.setdefault("model_confidence", None)
    if manifest.readiness != quality["readiness"] or quality != saved_validation:
        raise ValueError("Validation results are stale")
    if read_json(paths["software"]) != plan["steps"][-1]["software"]:
        raise ValueError("Software versions differ from the final operation")
    report = read_json(paths["preparation_report"])
    from .protonation import evidence_status

    expected = {
        "schema_version": 1,
        "purpose": manifest.purpose,
        "parent_sha256": manifest.parent_sha256,
        "inventory": quality["inventory"],
        "unavailable_outputs": manifest.unavailable_outputs,
        "protonation_evidence": evidence_status(model, paths),
        "reference_ligand": ligand,
        "history": model.history,
    }
    if any(
        canonical_json(report.get(key)) != canonical_json(value) for key, value in expected.items()
    ):
        raise ValueError("Preparation report does not match the reviewed revision")
    return model, plan, decisions, graph, quality
