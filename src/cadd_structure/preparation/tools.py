"""CADDForge entry points. Discovery does not import optional scientific engines."""

from caddforge.core import ArtifactKind as Kind
from caddforge.core import InputPort, OutputPort, ToolPlugin
from caddforge.core.artifacts import InputCompressionPolicy

from .acquisition import FetchWorkflow
from .alignment import AlignWorkflow
from .batch import BatchInputsWorkflow
from .config import (
    EXPERIMENTAL_INPUTS,
    GUIDE_INPUTS,
    MINIMIZATION_INPUTS,
    PREDICTION_INPUTS,
    ROTATION_INPUTS,
    AdoptConfig,
    AlignConfig,
    BatchInputsConfig,
    ConservationConfig,
    DeriveConfig,
    EnsembleConfig,
    FetchConfig,
    HandoffConfig,
    ImportPoseConfig,
    InspectConfig,
    MicrostatesConfig,
    ModellingConfig,
    NetworkConfig,
    PrepareConfig,
    SearchConfig,
    ValidateConfig,
)
from .conservation import ConservationWorkflow
from .ensemble import EnsembleWorkflow
from .handoff import HandoffWorkflow
from .microstates import MicrostatesWorkflow
from .modelling import ModellingWorkflow
from .network import NetworkWorkflow
from .operations import (
    AdoptWorkflow,
    DeriveWorkflow,
    InspectWorkflow,
    PrepareWorkflow,
    ValidateWorkflow,
)
from .package import REVIEW_PAYLOADS
from .poses import ImportPoseWorkflow
from .search import SearchWorkflow


def _input(field, *, name=None, required=True, kind=Kind.FILE):
    return InputPort(
        name or field, kind, field, required=required, compression=InputCompressionPolicy.NATIVE
    )


def _output(name, kind=Kind.FILE, *, required=True, description=None):
    return OutputPort(name, kind, name, required=required, description=description)


_SOURCE = (
    _input("input_path", name="source"),
    _input("source_record", required=False),
    *(_input(field, name=port, required=False) for field, port in EXPERIMENTAL_INPUTS.items()),
    *(_input(field, name=port, required=False) for field, port in PREDICTION_INPUTS.items()),
)
_PREDICTIONS = tuple(_output(role, required=False) for role in PREDICTION_INPUTS.values())
_ATTACHMENTS = (
    *_PREDICTIONS,
    *(_output(role, required=False) for role in EXPERIMENTAL_INPUTS.values()),
)
_PARENT = (_input("bundle", name="prepared_package"),)
_PKA = (_output("pka", required=False), _output("pka_report", required=False))
_CHEMISTRY = (
    _input("ccd_path", name="ccd", required=False),
    _input("cofactor_paths", name="cofactor_files", required=False),
    _input("ligand_sdf", kind=Kind.MOLECULE_COLLECTION, required=False),
)
_PREPARED = (
    _output(
        "prepared_package",
        description="Portable reviewed model, source evidence, chemistry, mappings and manifest.",
    ),
    _output("prepared_manifest"),
    _output("prepared_mmcif"),
    _output("selected_source"),
    _output("source_comparison"),
    _output(
        "complex",
        Kind.COMPLEX_STRUCTURE,
        required=False,
        description="Checked PDB projection of the selected complex.",
    ),
    _output(
        "receptor",
        Kind.PROTEIN_STRUCTURE,
        required=False,
        description="PDB projection without the selected reference ligand.",
    ),
    _output("reference_ligand", Kind.MOLECULE_COLLECTION, required=False),
    _output("ligand_atom_map", required=False),
    _output("ligand_graph", required=False),
    _output("cofactor_graphs", required=False),
    _output("cofactor_manifest", required=False),
    OutputPort(
        "cofactor_sdfs",
        Kind.MOLECULE_COLLECTION,
        "cofactor_manifest",
        path_collection_column="sdf",
        required=False,
    ),
    *(
        _output(k)
        for k in (
            "original",
            "projections",
            "protonation_states",
            "water_annotations",
            "configuration",
            "validation_report",
            "preparation_report",
            "software",
            "model",
        )
    ),
    *(
        _output(k, required=False)
        for k in (
            "complex_protein_states",
            "complex_protein_links",
            "receptor_protein_states",
            "receptor_protein_links",
            "repair_input",
            "repair_effective_input",
            "repair_output",
            "repair_protein_states",
            "repair_protein_links",
            "repair_normalization",
            "repair_atom_aliases",
            "repair_report",
            "ccd",
            "ligand_sdf",
            "inspection",
            "source_record",
        )
    ),
    *_PKA,
    *_ATTACHMENTS,
    *(
        _output(role, required=False)
        for role in (
            "displacement_report",
            "refinement_report",
            "refinement_parent",
            *("minimize_" + role for role in MINIMIZATION_INPUTS),
        )
    ),
    _output("gui_analysis_manifest"),
)


class FetchTool(ToolPlugin):
    """Acquire and pin a coordinate file or supplemental experimental evidence."""

    section = "structure"
    name = "fetch"
    config_cls = FetchConfig
    workflow_cls = FetchWorkflow
    input_ports = (
        _input("input_path", name="local_file", required=False),
        _input("assembly_parent_path", required=False),
    )
    output_ports = (
        _output("source", required=False),
        _output("source_record", required=False),
        _output("sources_manifest", required=False),
        _output("batch_report", required=False),
        OutputPort(
            "sources",
            Kind.FILE,
            "sources_manifest",
            required=False,
            path_collection_column="source",
        ),
        OutputPort(
            "source_records",
            Kind.FILE,
            "sources_manifest",
            required=False,
            path_collection_column="source_record",
        ),
        _output("gui_analysis_manifest", required=False),
        _output("assembly_parent", required=False),
        _output("assembly_parent_record", required=False),
        *_PREDICTIONS,
    )


class ImportPoseTool(ToolPlugin):
    """Import one unminimized cofolding hypothesis and verify its chemistry and provenance."""

    section = "structure"
    name = "import-pose"
    config_cls = ImportPoseConfig
    workflow_cls = ImportPoseWorkflow
    input_ports = (
        _input("manifest_path", name="pose_manifest", kind=Kind.POSE_MANIFEST),
        _input("hypotheses_path", name="hypotheses", kind=Kind.POSE_MANIFEST, required=False),
    )
    output_ports = (
        _output("source"),
        _output("source_record"),
        _output("ligand_sdf", Kind.MOLECULE_COLLECTION),
        _output("pose_report"),
    )


class BatchInputsTool(ToolPlugin):
    """Collect ordered local inputs for independent Core preparation jobs."""

    section = "structure"
    name = "batch-inputs"
    config_cls = BatchInputsConfig
    workflow_cls = BatchInputsWorkflow
    input_ports = (
        _input("member_paths", name="members"),
        _input("ccd_paths", required=False),
        _input("ligand_paths", required=False, kind=Kind.MOLECULE_COLLECTION),
    )
    output_ports = (
        _output("sources_manifest"),
        _output("batch_report"),
        OutputPort("sources", Kind.FILE, "sources_manifest", path_collection_column="source"),
        OutputPort(
            "source_records", Kind.FILE, "sources_manifest", path_collection_column="source_record"
        ),
        OutputPort("ccd", Kind.FILE, "ccd_manifest", path_collection_column="ccd", required=False),
        OutputPort(
            "ligand_sdf",
            Kind.MOLECULE_COLLECTION,
            "ligand_manifest",
            path_collection_column="ligand_sdf",
            required=False,
        ),
        _output("gui_analysis_manifest"),
    )


class InspectTool(ToolPlugin):
    """Inspect assemblies, components, alternate sites, chemical states and waters."""

    section = "structure"
    name = "inspect"
    config_cls = InspectConfig
    workflow_cls = InspectWorkflow
    input_ports = (*_SOURCE, *_CHEMISTRY)
    output_ports = (
        _output("inspection"),
        _output("ccd", required=False),
        _output("ligand_sdf", Kind.MOLECULE_COLLECTION, required=False),
        _output("reference_ligand", Kind.MOLECULE_COLLECTION, required=False),
        _output("ligand_graph", required=False),
        _output("cofactor_graphs", required=False),
        _output("cofactor_manifest", required=False),
        _output("site_environments", required=False),
        _output("model"),
        _output("preview_mmcif"),
        _output("selected_source", required=False),
        _output("source_comparison", required=False),
        _output("geometry_input", required=False),
        _output("crystal_contacts", required=False),
        _output(
            "crystal_context",
            required=False,
            description="Crystal packing preview for visualization only.",
        ),
        _output("water_annotations"),
        _output("original"),
        _output("cofold_ligand", Kind.MOLECULE_COLLECTION, required=False),
        _output("source_record", required=False),
        _output("gui_analysis_manifest"),
        *_PKA,
        *_ATTACHMENTS,
    )


class PrepareTool(ToolPlugin):
    """Prepare an explicitly selected structure and verify its portable representation."""

    section = "structure"
    name = "prepare"
    config_cls = PrepareConfig
    workflow_cls = PrepareWorkflow
    input_ports = (
        *_SOURCE,
        _input("inspection_path", name="inspection", required=False),
        *_CHEMISTRY,
    )
    output_ports = _PREPARED


class ValidateTool(ToolPlugin):
    """Recheck a complete prepared package without the original installation or cache."""

    section = "structure"
    name = "validate"
    config_cls = ValidateConfig
    workflow_cls = ValidateWorkflow
    input_ports = (
        *_PARENT,
        _input("simulation_topology_path", name="simulation_topology", required=False),
        _input("solvated_structure_path", name="solvated_structure", required=False),
    )
    output_ports = (
        _output("validation_report"),
        _output("selected_source"),
        _output("source_comparison"),
        _output(
            "prepared_package",
            required=False,
            description="Exact verified input when retain_for_reuse is enabled.",
        ),
        _output("prepared_manifest", required=False),
        *(_output(role, required=False) for role in REVIEW_PAYLOADS),
        _output("consumer_requirements", required=False),
        _output("geometry_input", required=False),
        _output("crystal_contacts", required=False),
        _output(
            "crystal_context",
            required=False,
            description="Crystal packing preview for visualization only.",
        ),
        _output("density_2fo_fc", required=False),
        _output("density_fo_fc", required=False),
        _output("gui_analysis_manifest", required=False),
    )


class MicrostatesTool(ToolPlugin):
    """Branch reviewed state hypotheses from a single canonical heavy-atom context."""

    section = "structure"
    name = "microstates"
    config_cls = MicrostatesConfig
    workflow_cls = MicrostatesWorkflow
    input_ports = _PARENT
    output_ports = (
        _output("reference_package"),
        _output("microstate_report"),
        _output("members_manifest"),
        OutputPort(
            "prepared_packages", Kind.FILE, "members_manifest", path_collection_column="package"
        ),
        _output("gui_analysis_manifest"),
    )


class NetworkTool(ToolPlugin):
    """Examine hydrogen orientations and all-atom contacts without changing the reviewed parent."""

    section = "structure"
    name = "hydrogen-network"
    config_cls = NetworkConfig
    workflow_cls = NetworkWorkflow
    input_ports = _PARENT
    output_ports = (
        _output("network_report"),
        _output("network_input"),
        _output("network_proposal", required=False),
        _output("network_control", required=False),
        _output(
            "network_parent",
            required=False,
            description="Unchanged reviewed input for an eligible hydroxyl decision.",
        ),
        _output("probe_contacts", required=False),
        _output("gui_analysis_manifest"),
    )


class DeriveTool(ToolPlugin):
    """Create a child with reversible water decisions or reviewed hydroxyl rotations."""

    section = "structure"
    name = "derive"
    config_cls = DeriveConfig
    workflow_cls = DeriveWorkflow
    input_ports = (*_PARENT, *(_input(role, required=False) for role in ROTATION_INPUTS))
    output_ports = (*_PREPARED, _output("consumer_requirements"))


class AdoptTool(ToolPlugin):
    """Adopt a verified md/minimize displacement into a child structure revision."""

    section = "structure"
    name = "adopt"
    config_cls = AdoptConfig
    workflow_cls = AdoptWorkflow
    input_ports = (
        *_PARENT,
        *(
            _input(
                field,
                name=port,
                kind={"complex": Kind.COMPLEX_STRUCTURE, "ligand": Kind.MOLECULE_COLLECTION}.get(
                    port, Kind.FILE
                ),
            )
            for port, (field, _) in MINIMIZATION_INPUTS.items()
        ),
    )
    output_ports = _PREPARED


class HandoffTool(ToolPlugin):
    """Check approved inputs at a specific consumer boundary."""

    section = "structure"
    name = "handoff"
    config_cls = HandoffConfig
    workflow_cls = HandoffWorkflow
    input_ports = (
        *_PARENT,
        _input("converted_receptor", kind=Kind.PROTEIN_STRUCTURE, required=False),
        _input("rbfe_ligands", kind=Kind.MOLECULE_COLLECTION, required=False),
        _input("rbfe_network", required=False),
        _input("rbfe_plan", required=False),
    )
    output_ports = (
        _output("handoff_report"),
        _output("consumer_config"),
        _output("md_cofactor_config", required=False),
        _output("rbfe_poses", Kind.MOLECULE_COLLECTION, required=False),
        _output("reviewed_network", required=False),
        _output("planning_handoff", required=False),
        _output("reference_ligand", Kind.MOLECULE_COLLECTION, required=False),
        _output("complex", Kind.COMPLEX_STRUCTURE, required=False),
        _output("receptor", Kind.PROTEIN_STRUCTURE, required=False),
        *(
            _output(name, required=False)
            for name in (
                "protein_states",
                "protein_links",
                "ligand_atom_map",
                "amber_topology",
                "amber_coordinates",
                "amber_mapping",
                "gamd_inventory",
            )
        ),
    )


class SearchTool(ToolPlugin):
    """Find experimental structures on a local snapshot or via the RCSB Search API."""

    section = "structure"
    name = "search"
    config_cls = SearchConfig
    workflow_cls = SearchWorkflow
    input_ports = ()
    output_ports = (
        _output("search_results"),
        _output("query"),
        _output("provider_response", required=False),
        _output(
            "entry_metadata",
            required=False,
            description="RCSB entry metadata requests and responses.",
        ),
        _output("gui_analysis_manifest"),
    )


class ConservationTool(ToolPlugin):
    """Compare local experimental water sites and networks across deposited crystals."""

    section = "structure"
    name = "water-conservation"
    config_cls = ConservationConfig
    workflow_cls = ConservationWorkflow
    input_ports = (
        _input("reference_path", name="reference_structure"),
        _input("member_paths", name="members"),
    )
    output_ports = (_output("conservation_report"), _output("gui_analysis_manifest"))


class ModellingTool(ToolPlugin):
    """Propose loop, side-chain or homology models without editing the template."""

    section = "structure"
    name = "model"
    config_cls = ModellingConfig
    workflow_cls = ModellingWorkflow
    input_ports = (
        _input("input_path", name="source"),
        _input("source_record", required=False),
        *(_input(field, name=port, required=False) for field, port in PREDICTION_INPUTS.items()),
        *(_input(field, name=port, required=False) for field, port in GUIDE_INPUTS.items()),
    )
    output_ports = (
        _output("original"),
        _output("template_record", required=False),
        *(_output(port, required=False) for port in PREDICTION_INPUTS.values()),
        *(_output(port, required=False) for port in GUIDE_INPUTS.values()),
        _output("selected_template"),
        _output("candidates_manifest"),
        _output("modelling_report"),
        OutputPort("sources", Kind.FILE, "candidates_manifest", path_collection_column="source"),
        OutputPort(
            "source_records",
            Kind.FILE,
            "candidates_manifest",
            path_collection_column="source_record",
        ),
        _output("gui_analysis_manifest"),
    )


class EnsembleTool(ToolPlugin):
    """Compare prepared models on a common set of protein sites and preserve native hypotheses."""

    section = "structure"
    name = "ensemble"
    config_cls = EnsembleConfig
    workflow_cls = EnsembleWorkflow
    input_ports = (_input("member_paths", name="prepared_packages"),)
    output_ports = (
        _output("ensemble_report"),
        _output("members_manifest"),
        OutputPort(
            "prepared_packages", Kind.FILE, "members_manifest", path_collection_column="package"
        ),
        OutputPort(
            "aligned_models", Kind.FILE, "members_manifest", path_collection_column="aligned_mmcif"
        ),
        _output("pose_manifest", Kind.POSE_MANIFEST, required=False),
        _output("gui_analysis_manifest"),
    )


class AlignTool(ToolPlugin):
    """Superpose explicit protein chain pairs and compare mapped hydration sites."""

    section = "structure"
    name = "align"
    config_cls = AlignConfig
    workflow_cls = AlignWorkflow
    input_ports = (
        _input("input_path", name="moving"),
        _input("reference_path", name="reference"),
        _input("source_record", required=False),
        _input("reference_record", required=False),
        *(_input(field, name=port, required=False) for field, port in PREDICTION_INPUTS.items()),
        *(
            _input("reference_" + field, name="reference_" + port, required=False)
            for field, port in PREDICTION_INPUTS.items()
        ),
    )
    output_ports = (
        _output("alignment"),
        _output("aligned_mmcif"),
        _output("water_comparison"),
        _output("gui_analysis_manifest"),
    )
