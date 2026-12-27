"""Structure workspace navigation and the existing folding workflows."""

from caddforge.gui import GuiFieldGroup as Group
from caddforge.gui import GuiResultView, GuiToolSpec

from . import _optional

FOLDING = "Folding & co-folding"
PREPARATION = "Structure preparation"


def catalog_groups():
    """Declare the two workspaces without importing any folding engines."""
    folding = "Manage folding data, predict complexes and review individual poses."
    if not _optional.CAMPAIGN_AVAILABLE:
        missing = (
            "Cofoldia requires"
            if _optional.PREDICTION_AVAILABLE
            else "Predict Complexes and Cofoldia require"
        )
        folding = (
            "Manage folding data and review predicted poses. "
            f"{missing} the caddforge-structure[cofoldia] extra."
        )
    return {
        FOLDING: {"summary": folding},
        PREPARATION: {
            "summary": "Start with a PDB entry or a local file, then prepare, validate or align structures.",
            "featured": [
                "structure/search",
                "structure/fetch",
                "structure/inspect",
                "structure/prepare",
                "structure/validate",
                "structure/align",
            ],
        },
    }


def folding_tools():
    """Expose only real configuration models, never the CLI installation stubs."""
    yield GuiToolSpec(
        "structure/colabfold-search",
        "ColabFold Search",
        "Build and cache multiple sequence alignments (MSAs) for each protein chain.",
        category=FOLDING,
        icon="search",
        groups=(
            Group("Sequences", ("queries", "fasta_paths"), step="inputs"),
            Group("ColabFold", ("colabfold_env_pack_path", "databases_dir"), step="inputs"),
            Group("Search", ("msa", "databases", "search", "threads")),
            Group("Cache", ("msa_cache_dir", "engine_env_cache_dir", "lock_wait_minutes")),
        ),
        results=(GuiResultView("metrics"),),
    )
    if _optional.PREDICTION_AVAILABLE:
        yield GuiToolSpec(
            "structure/predict",
            "Predict Complexes",
            "Co-fold a protein with each ligand using Boltz-2, OpenFold3 or RoseTTAFold3.",
            category=FOLDING,
            icon="molecule",
            groups=(
                Group("Protein", ("protein_chains", "pocket_residues"), step="inputs"),
                Group("Ligands", ("ligands_path", "ligand_id_property"), step="inputs"),
                Group("Alignments", ("msa_manifest_path", "msa"), step="inputs"),
                Group("Prediction engines", ("engines", "engine_env_cache_dir")),
                Group(
                    "Quality checks", ("qc", "allow_partial_ensemble", "fail_without_usable_pose")
                ),
                Group("Output", ("keep_engine_outputs",)),
            ),
            results=(GuiResultView("metrics"),),
        )
    if _optional.CAMPAIGN_AVAILABLE:
        yield GuiToolSpec(
            "structure/cofoldia",
            "Cofoldia",
            "Run a co-folding campaign with optional clustering, GNINA docking and minimization.",
            category=FOLDING,
            icon="network",
            groups=(
                Group("Protein", ("protein_chains", "pocket_residues"), step="inputs"),
                Group("Ligands", ("ligands_path", "ligand_id_property"), step="inputs"),
                Group("Campaign", ("preset", "engines", "campaign")),
                Group("Prediction", ("msa", "prediction")),
                Group("Docking", ("clustering_pre_docking", "docking", "clustering_post_docking")),
                Group("Refinement", ("minimization", "clustering_post_minimization")),
                Group("Execution", ("engine_env_cache_dir", "orchestration"), advanced=True),
            ),
            results=(GuiResultView("metrics"),),
        )
