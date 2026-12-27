"""One pre-protonation chemistry path for inspection, preparation and replay."""

from __future__ import annotations

from caddforge.core.filesystem import file_sha256
from caddforge.core.reporting import report_stage

from . import cofactors, reconstruction
from .config import ChemistryConfig
from .ligands import ligand_graph
from .model import Model
from .package import read_json
from .runtime import Output, ReviewRequired, canonical_json, digest

INPUTS = {"ccd_path": "ccd", "ligand_sdf": "ligand_sdf"}
OPTIONS = (
    "sdf_mode",
    "complete_ligand",
    "ligand_atom_map",
    "cofactors",
    "reconstruct_missing_atoms",
)


def requested(config: ChemistryConfig) -> bool:
    """A selected but unassigned component can still be inspected as deposited."""
    return bool(
        config.ligand_sdf
        or config.ccd_path
        or config.ligand_atom_map
        or config.complete_ligand
        or config.cofactors
        or config.reconstruct_missing_atoms
    )


def specification(config: ChemistryConfig) -> dict:
    settings = config.model_dump(mode="json", include=set(OPTIONS))
    if config.reconstruct_missing_atoms:
        settings["seed"] = config.seed
    files = {
        key: file_sha256(source) for key in INPUTS if (source := getattr(config, key)) is not None
    }
    if config.cofactor_paths:
        files["cofactor_paths"] = [file_sha256(source) for source in config.cofactor_paths]
    return {"settings": settings, "files": files}


def apply(model: Model, config: ChemistryConfig, out: Output, preview=None):
    """Rebuild the authoritative graphs, reusing only reviewed PDBFixer additions."""
    graph = None
    if ligand := config.selection.reference_ligand:
        report_stage("ligand", summary="Reconciling reference chemistry with the observed ligand")
        graph = ligand_graph(
            model,
            ligand,
            config.ccd_path,
            config.ligand_sdf,
            config.ligand_atom_map,
            out.file("reference_ligand", "reference.sdf"),
            mode=config.sdf_mode,
            complete=config.complete_ligand,
        )
        out.json("ligand_graph", "ligand_graph.json", graph)
    if config.cofactors:
        report_stage("cofactors", summary="Checking selected cofactor chemistry")
        cofactors.build(config, model, out)
    if config.reconstruct_missing_atoms:
        if preview is None:
            report_stage("reconstruction", summary="Reconstructing missing standard heavy atoms")
            reconstruction.rebuild(model, config.seed)
        else:
            report_stage("reconstruction", summary="Checking reviewed PDBFixer additions")
            reconstruction.accept(model, preview["reconstruction"], config.seed)
    return graph


def describe(model: Model, config: ChemistryConfig, paths: dict) -> dict:
    """Pin the actual input for state review, independently of later hydrogen placement."""
    frame = {
        "residues": [r.model_dump(mode="json") for r in model.residues],
        "links": [link.model_dump(mode="json") for link in model.links],
    }
    return {
        **specification(config),
        "frame_sha256": digest(canonical_json(frame)),
        "reconstruction": [
            {"residue": r.uid, "site": a.model_dump(mode="json")}
            for r in model.residues
            for a in r.sites
            if a.origin == "reconstructed"
        ],
        "ligand": read_json(paths["ligand_graph"]) if "ligand_graph" in paths else None,
        "cofactors": (
            read_json(paths["cofactor_graphs"])["graphs"] if "cofactor_graphs" in paths else {}
        ),
    }


def check_preview(model, config, paths, preview):
    if preview is not None and describe(model, config, paths) != preview:
        raise ReviewRequired(
            "The chemical graphs or reconstructed sites differ from the inspection. "
            "Review this chemistry with structure/inspect."
        )


def _evidence(report):
    # PROPKA's raw output contains presentation metadata. Compare the mapped
    # quantities and pairings, independent of the order of equivalent groups.
    groups = []
    for entry in report["groups"]:
        row = entry.copy()
        row["pairs"] = sorted(zip(row.pop("coupled"), row.pop("coupled_residues"), strict=True))
        groups.append(canonical_json(row))
    return (
        report["ph"],
        report["input_sha256"],
        report.get("isotope_projection"),
        sorted(groups),
        report["networks"],
    )


def check_prediction(inspection, prediction):
    if inspection is None or prediction is None:
        return
    reviewed = inspection.get("prediction")
    if reviewed is None or _evidence(reviewed) != _evidence(prediction):
        raise ReviewRequired(
            "The pKa input, estimates or coupled sites changed. Inspect the same "
            "chemical evidence and reconstruction before assigning states."
        )
