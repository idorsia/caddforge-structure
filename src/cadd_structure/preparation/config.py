"""Shared CLI, workbench and pipeline configuration models."""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Annotated, ClassVar, Literal

from caddforge.config import BaseConfig
from pydantic import AliasChoices, BaseModel, ConfigDict, Field, field_validator, model_validator

SHA256 = Annotated[str, Field(pattern="^[a-f0-9]{64}$")]
RBFE_READERS = ("fep/rbfe", "fep/openfe-rbfe-septop")
ROTATION_INPUTS = {
    "network_report": "network/analysis.json",
    "network_control": "network/control.pdb",
    "network_proposal": "network/proposal.pdb",
}
Resource = Literal[
    "coordinates",
    "assembly",
    "ccd",
    "validation",
    "sifts",
    "sifts_residues",
    "structure_factors",
    "map_2fo_fc",
    "map_fo_fc",
    "metadata",
]
State = Literal[
    "HID", "HIE", "HIP", "HIN", "ASP", "ASH", "GLU", "GLH", "LYS", "LYN", "CYS", "CYM", "CYX"
]
Provider = Literal["rcsb", "pdbe", "alphafold"]
SourceKind = Literal["experimental", "predicted", "modelled", "unknown"]


def accession(value: str) -> str:
    value = value.lower().strip()
    if not re.fullmatch(r"(?:[1-9][a-z0-9]{3}|pdb_[a-z0-9]{8})", value):
        raise ValueError("Expected a PDB accession such as 1crn or pdb_00001crn")
    if re.fullmatch(r"pdb_0000[1-9][a-z0-9]{3}", value):
        return value[-4:]
    return value


def pdb_accessions(value: str) -> list[str]:
    """Normalize PDB IDs once, in first occurrence order, before any public request."""
    ids = []
    for token in re.split(r"[,\s]+", value.strip()):
        if not token:
            continue
        try:
            ids.append(accession(token))
        except ValueError as exc:
            raise ValueError(
                f"Invalid PDB ID {token!r}. Separate IDs with commas or spaces."
            ) from exc
    if not ids:
        raise ValueError("Enter at least one PDB ID")
    return list(dict.fromkeys(ids))


class StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)


# MD port -> (configuration field, archive file). File names and paths in a
# producer's result record are evidence only. Core binds these inputs directly.
MINIMIZATION_INPUTS = {
    "complex": ("candidate_path", "complex.pdb"),
    "ligand": ("candidate_ligand", "ligand.sdf"),
    "protein_states": ("candidate_states", "protein_states.json"),
    "protein_links": ("candidate_links", "protein_links.json"),
    "result_record": ("result_path", "result.json"),
    "regions": ("regions_path", "regions.json"),
    "atom_mapping": ("atom_mapping_path", "atom_mapping.json"),
    "output_mapping": ("mapping_path", "output_mapping.json"),
    "preparation_summary": ("preparation_path", "preparation.json"),
    "diagnostics": ("diagnostics_path", "diagnostics.json"),
    "amber_topology": ("topology_path", "physical.prmtop"),
    "amber_coordinates": ("amber_coordinates_path", "physical.inpcrd"),
    "prepared_positions": ("prepared_coordinates_path", "prepared_nm.npy"),
    "minimized_positions": ("coordinates_path", "minimized_nm.npy"),
}

PREDICTION_INPUTS = {
    "prediction_metadata_path": "prediction_metadata",
    "pae_path": "predicted_error",
}
GUIDE_INPUTS = {
    "guide_path": "guide_source",
    "guide_record": "guide_record",
    "guide_metadata_path": "guide_metadata",
    "guide_pae_path": "guide_pae",
}

EXPERIMENTAL_INPUTS = {
    "validation_path": "validation_evidence",
    "sifts_path": "sifts_evidence",
    "metadata_path": "metadata_evidence",
    "structure_factors_path": "structure_factors",
    "map_2fo_fc_path": "map_2fo_fc",
    "map_fo_fc_path": "map_fo_fc",
}


class Config(BaseConfig):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    input_fields: ClassVar[tuple[str, ...]] = (
        "input_path",
        "assembly_parent_path",
        "source_record",
        "manifest_path",
        "hypotheses_path",
        "ligand_sdf",
        "ccd_path",
        "bundle",
        "reference_path",
        "reference_record",
        "reference_prediction_metadata_path",
        "reference_pae_path",
        "inspection_path",
        "converted_receptor",
        "rbfe_ligands",
        "rbfe_network",
        "rbfe_plan",
        "simulation_topology_path",
        "solvated_structure_path",
        *ROTATION_INPUTS,
        *EXPERIMENTAL_INPUTS,
        *PREDICTION_INPUTS,
        *GUIDE_INPUTS,
        *(field for field, _ in MINIMIZATION_INPUTS.values()),
    )

    @field_validator(*input_fields, check_fields=False)
    @classmethod
    def existing_file(cls, value: Path | None):
        if value is None:
            return value
        path = value.expanduser().resolve()
        if not path.is_file():
            raise ValueError(f"Missing input file: {path}")
        return path

    @field_validator(
        "cache_dir", "shared_cache_dir", "mirror_dir", "database_dir", check_fields=False
    )
    @classmethod
    def absolute(cls, value: Path | None):
        # Node-local symlinks may have different targets on submission and Slurm hosts.
        return Path(os.path.abspath(value.expanduser())) if value else None

    def scientific_config(self) -> dict:
        return self.model_dump(mode="json", exclude=set(BaseConfig.model_fields))

    @classmethod
    def example_dict(cls):
        example = super().example_dict()
        for field, info in cls.model_fields.items():
            if field not in BaseConfig.model_fields and not info.is_required():
                default = info.get_default(call_default_factory=True)
                example[field] = (
                    default.model_dump(mode="json") if isinstance(default, BaseModel) else default
                )
            if (
                field
                in {"input_path", "reference_path", "bundle", "candidate_path", "database_dir"}
                and cls.model_fields[field].is_required()
            ):
                example[field] = {
                    "reference_path": "reference.cif",
                    "bundle": "prepared.zip",
                    "candidate_path": "candidate.pdb",
                    "database_dir": "databases",
                }.get(field, "input.cif")
        return example


class ImportPoseConfig(Config):
    """Import one original prediction, optionally selected by a Cofoldia campaign."""

    manifest_path: Path = Field(
        description="Published usable_pose_manifest.csv in the complete structure/predict result directory."
    )
    pose_id: str = Field(min_length=1, max_length=512, pattern=r"^[A-Za-z0-9_.-]+$")
    hypotheses_path: Path | None = Field(
        None,
        description="Also require selection of this unminimized pose in Cofoldia hypotheses.csv.",
    )
    partial_ensemble_reason: str | None = Field(
        None,
        min_length=1,
        description="Reason to use an incomplete ensemble explicitly allowed by the prediction.",
    )

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            "manifest_path": "predict/usable_pose_manifest.csv",
            "pose_id": "ligand__openfold3__seed3__sample1",
        }


class ConfidenceReview(StrictModel):
    """Acknowledge a particular disagreement without modifying either value."""

    metadata_sha256: SHA256
    api_plddt: float = Field(ge=0, le=100, strict=True)
    model_plddt: float = Field(ge=0, le=100, strict=True)


class CoordinateConfig(Config):
    """Accept the shared root while retaining the keys of reviewed coordinate jobs."""

    database_dir: Path | None = Field(
        None,
        validation_alias=AliasChoices("database_dir", "databases_dir"),
        description="Shared databases_dir containing verified coordinate snapshot indices.",
    )
    snapshot: SHA256 | None = Field(
        None, description="Use this exact snapshot even after another has been activated."
    )


class FetchConfig(CoordinateConfig):
    """Resolve original bytes and revision evidence. Local input always takes precedence."""

    input_path: Path | None = Field(
        None, description="Local file. Never uploaded or placed into the shared cache."
    )
    identifier: str | None = Field(
        None,
        description="PDB IDs separated by commas or spaces, one CCD code or one AlphaFold DB UniProt ID.",
    )
    resource: Resource = "coordinates"
    assembly_id: int | None = Field(None, ge=1)
    assembly_parent_path: Path | None = Field(
        None, description="Matching deposited mmCIF for a local pre-expanded assembly."
    )
    provider: Provider = "rcsb"
    prediction_id: str | None = Field(
        None,
        description="Select an explicit AlphaFold DB model entity when a UniProt accession has multiple predictions.",
    )
    include_pae: bool = Field(
        False,
        description="Also acquire and verify the predicted aligned error matrix for an AlphaFold DB monomer.",
    )
    confidence_review: ConfidenceReview | None = Field(
        None,
        description="Acknowledge an exact AlphaFold DB global metric discrepancy. Pin the coordinate SHA-256 separately.",
    )
    cache_dir: Path | None = Field(
        None, description="Optional writable cache for newly acquired public resources."
    )
    shared_cache_dir: Path | None = Field(
        None, description="Read-only public cache checked after cache_dir. Hits stay in place."
    )
    mirror_dir: Path | None = Field(
        None, description="Read-only wwPDB divided/mmCIF or flat coordinate directory."
    )
    expected_sha256: SHA256 | None = Field(
        None, description="Expected SHA-256 of the exact source bytes, including compression."
    )
    refresh: bool = Field(
        False, description="Bypass the active cache alias and request a new snapshot."
    )
    offline: bool = Field(
        False, description="Use only the selected file, verified cache or institutional mirror."
    )
    max_bytes: int = Field(256 * 1024 * 1024, gt=0, le=2**31)

    @model_validator(mode="after")
    def check(self):
        if not self.input_path and not self.identifier:
            raise ValueError("Provide a local file or an identifier")
        if self.cache_dir and self.shared_cache_dir:
            writable = self.cache_dir.resolve()
            shared = self.shared_cache_dir.resolve()
            if writable.is_relative_to(shared) or shared.is_relative_to(writable):
                raise ValueError("Choose separate, non-overlapping writable and read-only caches")
        if self.snapshot and not self.database_dir:
            raise ValueError("A pinned snapshot requires database_dir")
        if self.database_dir and (
            self.mirror_dir or self.resource not in {"coordinates", "assembly"}
        ):
            raise ValueError("Choose one coordinate mirror or a database snapshot")
        if self.provider == "alphafold":
            if self.confidence_review and not self.expected_sha256:
                raise ValueError("Reviewing confidence provenance requires the coordinate SHA-256")
            if (
                self.input_path
                or not self.identifier
                or self.resource != "coordinates"
                or self.mirror_dir
                or self.database_dir
            ):
                raise ValueError(
                    "AlphaFold DB requires a public UniProt accession. Use local predicted mmCIF directly with inspect."
                )
            code = self.identifier.strip().upper()
            if not re.fullmatch(
                r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]{0,4})?",
                code,
            ):
                raise ValueError("Expected a UniProt accession for AlphaFold DB")
            self.identifier = code
            if self.prediction_id:
                self.prediction_id = self.prediction_id.upper()
                if not re.fullmatch("AF-" + code + "-F[1-9][0-9]{0,5}", self.prediction_id):
                    raise ValueError(
                        "Choose an AlphaFold monomer entity belonging to the requested accession"
                    )
            elif self.prediction_id is not None:
                raise ValueError("Provide a prediction ID or omit the field")
        elif self.prediction_id is not None or self.include_pae or self.confidence_review:
            raise ValueError("Prediction evidence applies only to AlphaFold DB")
        elif self.identifier is not None:
            if self.resource == "ccd":
                if not re.fullmatch("[A-Za-z0-9]{1,8}", self.identifier):
                    raise ValueError("Invalid CCD component ID")
                self.identifier = self.identifier.upper()
            elif self.resource == "coordinates" and not self.input_path:
                ids = pdb_accessions(self.identifier)
                if len(ids) > 1 and self.expected_sha256:
                    raise ValueError("A single expected SHA-256 cannot verify multiple PDB IDs")
                self.identifier = ", ".join(ids)
            else:
                self.identifier = accession(self.identifier)
        if (self.resource == "assembly") != (self.assembly_id is not None):
            raise ValueError("Set assembly_id exactly when requesting a biological assembly")
        if (self.resource == "assembly" and self.input_path is not None) != (
            self.assembly_parent_path is not None
        ):
            raise ValueError("Local assembly inputs require the original deposited mmCIF parent")
        if self.refresh and (self.expected_sha256 or self.input_path):
            raise ValueError("Refresh is incompatible with a pinned digest or local input")
        return self

    @property
    def identifiers(self) -> list[str]:
        return self.identifier.split(", ") if self.identifier else []

    def scientific_config(self) -> dict:
        settings = super().scientific_config()
        if self.shared_cache_dir is None:
            # Preserve the review digest of jobs submitted before overlay support.
            settings.pop("shared_cache_dir", None)
        return settings

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "identifier": "1crn"}


class WaterDecision(StrictModel):
    water_id: str
    action: Literal["retain", "protect", "remove", "restore"]
    reason: str = Field(min_length=1)
    override_protection: bool = False
    selection: str | None = Field(
        None, description="Optional human-readable filter that produced this explicit ID."
    )
    actor: str = Field(
        "user", min_length=1, description="Who made this decision. This is a declared attribution."
    )
    evidence_sha256: SHA256 | None = Field(
        None, description="Fingerprint of reviewed water evidence, checked before a removal."
    )

    @model_validator(mode="after")
    def meaning(self):
        if not self.reason.strip() or not self.actor.strip():
            raise ValueError("A water decision requires a nonempty reason and actor")
        if self.override_protection and self.action != "remove":
            raise ValueError("Only a removal can override protection")
        return self


class Selection(StrictModel):
    model_number: int | None = Field(
        None, description="Deposited model number. Required for multiple models."
    )
    assembly: str | None = Field(
        None, description="Explicit assembly ID or 'deposited'. Required if assemblies are defined."
    )
    chains: list[str] = Field(
        default_factory=list,
        description="Polymer chain instance IDs from inspection. Empty selects all.",
    )
    exclude: dict[str, str] = Field(
        default_factory=dict,
        description="Non-water component IDs or explicitly labelled alternative polymer identities to exclude, with reasons. Retain one identity at each selected polymer position.",
    )
    alternatives: dict[str, str] = Field(
        default_factory=dict, description="Residue instance ID to a coherent alternate identifier."
    )
    reference_ligand: str | None = Field(
        None, description="Selected ligand residue ID from inspection."
    )

    @model_validator(mode="after")
    def check(self):
        if any(not reason.strip() for reason in self.exclude.values()):
            raise ValueError("Every exclusion requires a reason")
        if len(self.chains) != len(set(self.chains)):
            raise ValueError("Duplicate chain selection")
        return self


class SourceConfig(Config):
    input_path: Path = Field(description="PDB or mmCIF, optionally gzip compressed.")
    source_record: Path | None = Field(
        None, description="Optional matching provenance JSON from structure/fetch."
    )
    validation_path: Path | None = Field(
        None, description="Matching wwPDB validation XML, optionally compressed."
    )
    sifts_path: Path | None = Field(
        None, description="PDBe SIFTS residue-level XML or UniProt segment JSON."
    )
    metadata_path: Path | None = Field(
        None, description="Matching RCSB entry or PDBe summary JSON."
    )
    structure_factors_path: Path | None = Field(
        None, description="Matching reflection CIF to preserve for density review."
    )
    map_2fo_fc_path: Path | None = Field(
        None,
        description="wwPDB validation 2Fo–Fc coefficients. Evaluate at deposited X-ray coordinates.",
    )
    map_fo_fc_path: Path | None = Field(
        None,
        description="wwPDB validation Fo–Fc difference coefficients for the same crystal frame.",
    )
    prediction_metadata_path: Path | None = Field(
        None, description="Pinned raw AlphaFold DB prediction response from structure/fetch."
    )
    pae_path: Path | None = Field(
        None, description="Matching AlphaFold DB predicted aligned error JSON from structure/fetch."
    )
    expected_sha256: SHA256 | None = None
    source_kind: SourceKind = "experimental"
    selection: Selection = Field(default_factory=Selection)
    exposure: bool = Field(
        False, description="Measure water oxygen SASA using optional RDKit FreeSASA."
    )
    predict_pka: bool = Field(
        False, description="Calculate PROPKA evidence, without applying assignments."
    )
    ph: float = Field(7.0, ge=0, le=14)

    @model_validator(mode="after")
    def experimental_only(self):
        if self.source_kind != "experimental" and any(
            getattr(self, key) for key in EXPERIMENTAL_INPUTS
        ):
            raise ValueError("Experimental attachments require a deposited experimental structure")
        if any(getattr(self, key) for key in PREDICTION_INPUTS) and (
            self.source_kind != "predicted"
            or not self.source_record
            or not self.prediction_metadata_path
        ):
            raise ValueError(
                "Prediction attachments require predicted coordinates, the matching source record and API response"
            )
        return self


class GeometrySettings(StrictModel):
    crystal_contact_radius_angstrom: float | None = Field(
        None,
        ge=1,
        le=6,
        description="Optional search radius for packing contacts in deposited X-ray or neutron coordinates. Separate from the selected model.",
    )
    geometry_checks: list[Literal["ramachandran", "rotamers", "peptide_omega", "cb_deviation"]] = (
        Field(
            default_factory=list,
            description="Optional independent CCTBX assessments on a mapped copy of the selected protein.",
        )
    )

    @field_validator("geometry_checks")
    @classmethod
    def unique(cls, checks):
        if len(checks) != len(set(checks)):
            raise ValueError("Choose each geometry check once")
        return checks


class Cofactor(StrictModel):
    """Reviewed authority for a retained noncovalent component instance."""

    ccd_index: int | None = Field(None, ge=0, strict=True)
    sdf_index: int | None = Field(None, ge=0, strict=True)
    sdf_mode: Literal["template", "same_frame"] = "template"
    atom_map: dict[str, Annotated[int, Field(strict=True, ge=0)]] = Field(default_factory=dict)
    complete_hydrogens: bool = False

    @model_validator(mode="after")
    def evidence(self):
        if self.ccd_index is None and self.sdf_index is None:
            raise ValueError("Each cofactor requires a CCD or authoritative SDF file index")
        if self.sdf_index is None and (self.atom_map or self.sdf_mode == "same_frame"):
            raise ValueError("A cofactor atom map or same-frame binding requires an SDF")
        return self


class ChemistryConfig(SourceConfig):
    """Shared options for reviewing and applying changes before protonation."""

    input_fields: ClassVar[tuple[str, ...]] = (*SourceConfig.input_fields, "cofactor_paths")
    review_groups: dict[str, list[str]] = Field(
        default_factory=dict,
        description="Named groups of selected protein residue IDs for joint state review, independent of pKa predictions. A single residue is allowed.",
    )

    @field_validator("review_groups")
    @classmethod
    def unique_members(cls, groups):
        for label, members in groups.items():
            if (
                not label
                or label != label.strip()
                or not members
                or not all(s.strip() for s in members)
            ):
                raise ValueError("Each review group needs a name and selected residue IDs")
            if len(members) != len(set(members)):
                raise ValueError("Duplicate residue in a review group")
        return groups

    ligand_sdf: Path | None = Field(
        None, description="Authoritative ligand graph. Keep the experimental pose."
    )
    ccd_path: Path | None = Field(
        None, description="Local reference component CIF from structure/fetch, optionally gzipped."
    )
    ligand_atom_map: dict[str, int] = Field(
        default_factory=dict,
        description="Observed atom ID to zero-based reference graph atom index.",
    )
    sdf_mode: Literal["template", "same_frame"] = Field(
        "template",
        description="Bind an independent template, or verify a complete experimental-frame SDF including hydrogen coordinates.",
    )
    complete_ligand: bool = Field(
        False,
        description="Import missing hydrogens from the resolved reference graph into the complex.",
    )
    cofactor_paths: list[Path] | None = Field(
        None,
        min_length=1,
        description="Additional authoritative CCD CIF or ligand SDF files, in the order indexed by cofactors.",
    )
    cofactors: dict[str, Cofactor] = Field(
        default_factory=dict,
        description="Retained component residue IDs to cofactor chemistry. File indices start at zero and may be reused for identical copies.",
    )

    @field_validator("cofactor_paths", mode="before")
    @classmethod
    def as_list(cls, value):
        return [value] if isinstance(value, (str, Path)) else value

    @field_validator("cofactor_paths")
    @classmethod
    def exist(cls, values):
        return [cls.existing_file(p) for p in values] if values else values

    reconstruct_missing_atoms: bool = Field(
        False,
        description="Add eligible missing heavy atoms to existing standard protein residues only.",
    )
    seed: int = Field(1, ge=1, le=2147483647)

    @model_validator(mode="after")
    def chemistry_choices(self):
        if self.selection.reference_ligand in self.cofactors:
            raise ValueError("The reference ligand cannot also be a cofactor")
        ccd = {item.ccd_index for item in self.cofactors.values() if item.ccd_index is not None}
        sdf = {item.sdf_index for item in self.cofactors.values() if item.sdf_index is not None}
        if ccd & sdf or ccd | sdf != set(range(len(self.cofactor_paths or []))):
            raise ValueError("Use every cofactor file index in range with exactly one file type")
        if self.sdf_mode == "same_frame" and not self.ligand_sdf:
            raise ValueError("Same-frame binding requires an authoritative 3D SDF")
        if self.complete_ligand and not self.selection.reference_ligand:
            raise ValueError("Ligand completion requires a reference ligand")
        if (
            self.ligand_sdf or self.ccd_path or self.ligand_atom_map
        ) and not self.selection.reference_ligand:
            raise ValueError(
                "Select the reference ligand instance before supplying chemical evidence"
            )
        return self


class InspectConfig(ChemistryConfig, GeometrySettings):
    """Inspect a selection and optionally preview chemistry without editing the source."""


class PrepareConfig(ChemistryConfig):
    mode: Literal["quick", "interactive"] = "quick"
    inspection_path: Path | None = Field(
        None, description="Reviewed inspection JSON. Pins source and informs the workbench editor."
    )
    complete_waters: bool = Field(
        False,
        description="Add hydrogens to ordinary oxygen-only waters in the state-locked receptor. Modelled orientations require review.",
    )
    water_decisions: list[WaterDecision] = Field(default_factory=list)
    residue_states: dict[str, State] = Field(
        default_factory=dict, description="Residue instance ID to explicit chemical state."
    )
    acid_proton_sites: dict[str, Literal["OD1", "OD2", "OE1", "OE2"]] = Field(
        default_factory=dict,
        description="Optional oxygen carrying the proton in explicitly assigned ASH or GLH. Uses the source atom names.",
    )
    coupled_site_reviews: dict[str, str] = Field(
        default_factory=dict,
        description="Reason to retain existing chemistry for a member of a user or PROPKA group outside the state editor. Does not assign or change its state.",
    )
    hydrogen_placement: Literal["none", "md"] = Field(
        "none",
        description="Optional pinned-state placement via the installed MD repair implementation.",
    )
    termini_policy: Literal["preserve", "charged"] = "preserve"
    export_pdb: bool = True

    @model_validator(mode="after")
    def scientific_choices(self):
        if self.coupled_site_reviews and (
            not (self.predict_pka or self.review_groups)
            or not all(reason.strip() for reason in self.coupled_site_reviews.values())
        ):
            raise ValueError(
                "Group review requires a named group or pKa evidence and a nonempty rationale"
            )
        for uid, site in self.acid_proton_sites.items():
            if self.residue_states.get(uid) != {"OD": "ASH", "OE": "GLH"}[site[:2]]:
                raise ValueError(
                    f"Choose the matching protonated acid state for {uid} before selecting an oxygen"
                )
        if self.complete_waters and self.hydrogen_placement != "md":
            raise ValueError("Water hydrogen placement requires reviewed MD protein states")
        if self.mode == "interactive" and not self.inspection_path:
            raise ValueError("Interactive preparation requires an inspection record")
        if self.termini_policy != "preserve" and self.hydrogen_placement == "none":
            raise ValueError("Changing terminal chemistry requires explicit hydrogen placement")
        if not self.export_pdb and self.hydrogen_placement == "md":
            raise ValueError("The legacy MD adapter requires a checked PDB projection")
        return self


class PackageInput(Config):
    bundle: Path = Field(
        description="Portable structure package, including its complete reviewed evidence."
    )
    expected_sha256: SHA256 | None = None


class ValidateConfig(PackageInput, GeometrySettings):
    retain_for_reuse: bool = Field(
        False,
        description="Keep a verified copy of this archive and its review records for Workbench and pipeline reuse after the input moves.",
    )
    probe_path_waters: list[str] = Field(
        default_factory=list,
        max_length=24,
        description="Selected water residue IDs for an optional geometric path from oxygen contact to bulk solvent. Requires SciPy.",
    )
    probe_grid_angstrom: float = Field(
        0.75,
        ge=0.4,
        le=1.0,
        description="Spacing in Å for the bounded search around the selected waters. Smaller spacings cover less space at the same search limit.",
    )

    @field_validator("probe_path_waters")
    @classmethod
    def distinct_waters(cls, ids):
        if len(ids) != len(set(ids)) or any(not uid.strip() for uid in ids):
            raise ValueError("Specify each retained water ID once")
        return ids

    export_density_maps: bool = Field(
        False,
        description="Export full-cell CCP4 maps from archived phased validation coefficients.",
    )
    simulation_topology_path: Path | None = Field(
        None, description="Exact topology.json from a single Plain MD result."
    )
    solvated_structure_path: Path | None = Field(
        None, description="Prepared PDB written before Plain MD minimization."
    )

    @model_validator(mode="after")
    def simulation_pair(self):
        if bool(self.simulation_topology_path) != bool(self.solvated_structure_path):
            raise ValueError("Supply the simulation topology and pre-minimization PDB together")
        return self


class Hypothesis(StrictModel):
    name: str = Field(pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
    actor: str = Field(default="user", min_length=1)
    reason: str = Field(min_length=1)
    residue_states: dict[str, State] = Field(min_length=1)
    acid_proton_sites: dict[str, Literal["OD1", "OD2", "OE1", "OE2"]] = Field(default_factory=dict)

    @model_validator(mode="after")
    def reviewed(self):
        if not self.reason.strip() or not self.actor.strip():
            raise ValueError("Record the reviewer and rationale for each hypothesis")
        if self.name.lower() == "reference":
            raise ValueError("The reference label belongs to the original prepared model")
        for uid, state in self.residue_states.items():
            if state in {"ASH", "GLH"} and uid not in self.acid_proton_sites:
                raise ValueError("Choose a proton-bearing oxygen for each alternative acid")
        for uid, oxygen in self.acid_proton_sites.items():
            if self.residue_states.get(uid) != {"OD": "ASH", "OE": "GLH"}[oxygen[:2]]:
                raise ValueError("Each alternative oxygen requires its matching acid state")
        return self


class MicrostatesConfig(PackageInput):
    hypotheses: list[Hypothesis] = Field(
        min_length=1,
        description="Explicit changes relative to the verified reference. The unchanged reference is always included.",
    )

    @model_validator(mode="after")
    def distinct(self):
        if len({h.name.casefold() for h in self.hypotheses}) != len(self.hypotheses):
            raise ValueError("Use a distinct name for each microstate")
        return self

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            "hypotheses": [
                {
                    "name": "epsilon",
                    "reason": "Test the alternate histidine tautomer",
                    "residue_states": {"A:2": "HIE"},
                }
            ],
        }


class NetworkConfig(PackageInput):
    engine: Literal["pdb2pqr", "reduce2", "probe2"] = Field(
        description="One independent orientation proposal or contact analysis. No edits are applied."
    )
    scope: Literal["complex", "receptor"] = Field(
        "complex",
        description="Use the exact reviewed complex or its projection without the reference ligand.",
    )

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "engine": "pdb2pqr"}


class DeriveSettings(StrictModel):
    purpose: Literal["docking", "md", "fep", "comparison"]
    water_decisions: list[WaterDecision] = Field(default_factory=list)
    hydroxyl_edits: dict[str, str] = Field(
        default_factory=dict,
        description="Individual modelled Ser, Thr or Tyr H site IDs and review reasons. Requires an independent PDB2PQR control pair on the same full complex.",
    )
    exposure: bool = False
    expected_sha256: SHA256 | None = None

    @model_validator(mode="after")
    def reviewed_rotations(self):
        if self.hydroxyl_edits and self.water_decisions:
            raise ValueError("Resolve the water inventory first and rerun the network analysis")
        if any(
            not key.strip() or not reason.strip() for key, reason in self.hydroxyl_edits.items()
        ):
            raise ValueError("Every hydroxyl edit requires a site and a review reason")
        return self


class DeriveConfig(PackageInput, DeriveSettings):
    network_report: Path | None = None
    network_control: Path | None = None
    network_proposal: Path | None = None

    @model_validator(mode="after")
    def complete_network(self):
        if any(bool(getattr(self, role)) != bool(self.hydroxyl_edits) for role in ROTATION_INPUTS):
            raise ValueError(
                "Supply the complete PDB2PQR network evidence with reviewed hydroxyl edits"
            )
        return self

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "purpose": "docking"}


class AdoptConfig(PackageInput):
    """Validate a completed md/minimize result before importing coordinate changes."""

    candidate_path: Path
    candidate_ligand: Path
    candidate_states: Path
    candidate_links: Path
    result_path: Path
    regions_path: Path
    atom_mapping_path: Path
    mapping_path: Path
    preparation_path: Path
    diagnostics_path: Path
    topology_path: Path
    amber_coordinates_path: Path
    prepared_coordinates_path: Path
    coordinates_path: Path
    purpose: Literal["refinement"] = "refinement"
    mode: Literal[
        "ligand_only",
        "sidechains_free_backbone_fixed",
        "sidechains_free_backbone_restrained",
        "pocket_restrained",
        "pocket_free_shell_restrained",
    ] = "ligand_only"
    region_settings: dict = Field(
        default_factory=dict,
        description="Explicit non-default MD region settings to replay against the parent.",
    )
    constraints: Literal["none", "mobile_hbonds"] = Field(
        default="none",
        description="Constraint policy used by MD. Required to reproduce projected mobile forces.",
    )
    reviewed_flags: dict[str, str] = Field(
        default_factory=dict,
        description="MD quality flag code to rationale. Convergence is mandatory.",
    )
    exposure: bool = False

    @model_validator(mode="after")
    def reviewed_settings(self):
        allowed = {
            "pocket_radius_angstrom",
            "shell_radius_angstrom",
            "pocket_residues",
            "backbone_restraint_strength",
            "shell_restraint_strength",
            "restrain_hydrogens",
            "component_mobility",
        }
        if unexpected := self.region_settings.keys() - allowed:
            raise ValueError(f"Unknown MD region settings: {sorted(unexpected)}")
        if any(not v.strip() for v in self.reviewed_flags.values()):
            raise ValueError("A reviewed quality flag requires a rationale")
        return self

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            **{field: name for field, name in MINIMIZATION_INPUTS.values()},
        }


class GaMDSettings(StrictModel):
    """Opt in to building explicit solvent with the installed MD worker."""

    production_ns: float = Field(gt=0, strict=True, title="Draft production time (ns)")
    seed: int = Field(ge=0, le=2**63 - 1, strict=True, title="Master seed")
    padding_nm: float | None = Field(None, gt=0, strict=True, title="Solvent padding (nm)")
    salt_molar: float | None = Field(None, ge=0, strict=True, title="Added NaCl (mol/L)")
    cutoff_nm: float | None = Field(None, gt=0, strict=True, title="Nonbonded cutoff (nm)")
    switch_nm: float | None = Field(None, gt=0, strict=True, title="Switching distance (nm)")
    ewald_tolerance: float | None = Field(None, gt=0, lt=1, strict=True)


class RbfeReview(StrictModel):
    """Pin the input poses and, when supplied, the reviewed FEP network."""

    ligand_sha256: SHA256 = Field(title="Additional ligand SDF SHA-256")
    frame_review: str = Field(
        min_length=1,
        max_length=2048,
        title="How were the ligand poses placed and checked in this receptor frame?",
    )
    network_sha256: SHA256 | None = Field(None, title="Reviewed network SHA-256")
    plan_sha256: SHA256 | None = Field(None, title="Planning handoff report SHA-256")

    @field_validator("frame_review")
    @classmethod
    def nonempty(cls, review):
        if not review.strip():
            raise ValueError("Explain the review of all ligand positions in this receptor frame")
        return review.strip()


class HandoffConfig(PackageInput):
    """Validate a method-specific derivative at a named downstream interface."""

    consumer: Literal[
        "docking/unidock",
        "md/minimize",
        "md/plain-md",
        "md/gamd",
        "md/openbpmd",
        "fep/openfe-abfe",
        "fep/rbfe",
        "fep/openfe-rbfe-septop",
    ]
    rbfe_ligands: Path | None = Field(
        None,
        title="Additional ligand poses",
        description="One SDF with distinct reviewed 3D ligands in the receptor frame. The reference is already included.",
    )
    rbfe_network: Path | None = Field(
        None,
        title="Reviewed FEP network",
        description="Leave empty for planning. To return a network, supply the exported FEP bundle and the original planning handoff report.",
    )
    rbfe_plan: Path | None = Field(None, title="Original planning handoff report")
    rbfe: RbfeReview | None = Field(None, title="RBFE pose and network review")
    gamd: GaMDSettings | None = Field(
        None,
        title="GaMD settings",
        description="Enter the duration and seed. Unset options use the MD worker defaults.",
    )
    receptor_converter: Literal["consumer", "meeko"] = Field(
        "consumer",
        description="Use the installed UniDock workflow or the optional all-site Meeko adapter. A supplied PDBQT bypasses conversion.",
    )
    converted_receptor: Path | None = Field(
        None,
        description="Optional independently prepared rigid UniDock PDBQT to audit instead of invoking the installed Docking converter.",
    )
    receptor_net_charge: int | None = Field(
        None,
        strict=True,
        description="Reviewed total receptor charge before rounding to PDBQT precision.",
    )
    box_center: tuple[float, float, float] | None = Field(
        None, description="Docking box centre in angstroms. By default use Docking's ligand centre."
    )
    box_size: tuple[float, float, float] | None = Field(
        None, description="Docking box dimensions in angstroms. By default use Docking's defaults."
    )

    @model_validator(mode="after")
    def reviewed_derivative(self):
        if self.consumer in RBFE_READERS:
            if not self.expected_sha256 or not self.rbfe_ligands or not self.rbfe:
                raise ValueError(
                    "RBFE requires the preparation digest, additional ligand poses and a frame review"
                )
            network = (
                self.rbfe_network,
                self.rbfe_plan,
                self.rbfe.network_sha256,
                self.rbfe.plan_sha256,
            )
            if any(network) and not all(network):
                raise ValueError(
                    "Supply both the network and planning handoff report with their SHA-256 digests, or omit all four for planning"
                )
        elif any((self.rbfe, self.rbfe_network, self.rbfe_plan, self.rbfe_ligands)):
            raise ValueError("Clear RBFE inputs before switching to a different reader")
        if (self.consumer == "md/gamd") != (self.gamd is not None):
            raise ValueError(
                "Supply gamd settings with production_ns and seed only for md/gamd. "
                "Clear the GaMD settings before switching to another reader."
            )
        if self.consumer == "docking/unidock":
            if self.converted_receptor is not None and self.receptor_converter != "consumer":
                raise ValueError("Choose a supplied PDBQT or a Meeko conversion, not both")
            if self.receptor_net_charge is None:
                raise ValueError("Confirm the receptor net charge for PDBQT conversion")
            if self.box_size and min(self.box_size) <= 0:
                raise ValueError("Docking box dimensions must be positive")
        elif self.receptor_converter != "consumer" or any(
            v is not None
            for v in (
                self.converted_receptor,
                self.receptor_net_charge,
                self.box_size,
                self.box_center,
            )
        ):
            raise ValueError(
                "Only UniDock consumes a rigid PDBQT and docking box. "
                "Clear the UniDock fields before switching to another reader."
            )
        return self

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "consumer": "md/minimize"}


class MemberInputs(Config):
    """An ordered list of coordinates or packages bound by a native Core list port."""

    input_fields: ClassVar[tuple[str, ...]] = (*Config.input_fields, "member_paths")
    member_paths: list[Path] = Field(
        min_length=1, description="One file per member in the declared order."
    )

    @field_validator("member_paths", mode="before")
    @classmethod
    def one_or_more(cls, value):
        return [value] if isinstance(value, (Path, str)) else value

    @field_validator("member_paths")
    @classmethod
    def existing_members(cls, paths):
        return [cls.existing_file(p) for p in paths]


class BatchInputsConfig(MemberInputs):
    """One homogeneous batch. No implicit pairing by filename or similarity."""

    input_fields: ClassVar[tuple[str, ...]] = (
        *MemberInputs.input_fields,
        "ligand_paths",
        "ccd_paths",
    )
    ligand_paths: list[Path] | None = Field(
        None,
        min_length=1,
        description="Optional SDF files in exactly the same order as the coordinates.",
    )
    ccd_paths: list[Path] | None = Field(
        None,
        min_length=1,
        description="Optional CCD CIF files in exactly the same order as the coordinates.",
    )
    expected_digests: list[SHA256] | None = Field(
        None,
        min_length=1,
        description="Optional expected SHA-256 for every original coordinate file, in order.",
    )

    @field_validator("ligand_paths", "ccd_paths")
    @classmethod
    def existing_partners(cls, paths):
        return [cls.existing_file(p) for p in paths] if paths is not None else None

    @model_validator(mode="after")
    def lengths(self):
        for items in (self.ligand_paths, self.ccd_paths, self.expected_digests):
            if items is not None and len(items) != len(self.member_paths):
                raise ValueError("Provide exactly one partner or expected digest per batch member")
        return self

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "member_paths": ["a.cif", "b.cif.gz"]}


Sequence = Annotated[str, Field(pattern=r"^[ACDEFGHIKLMNPQRSTVWY]+$")]


class Loop(StrictModel):
    """An internal omission in the declared polymer, identified by its flanking residues."""

    left: str = Field(min_length=1)
    right: str = Field(min_length=1)
    sequence: Sequence


class Homology(StrictModel):
    """A reviewed pairwise alignment for a new, independent protein chain."""

    target_id: str = Field(min_length=1, max_length=256, pattern=r"\S")
    target: Sequence
    template: str = Field(pattern=r"^[ACDEFGHIKLMNPQRSTVWY-]+$")

    @model_validator(mode="after")
    def single_insertion(self):
        if len(self.template) != len(self.target):
            raise ValueError("Supply the aligned template with one column per target position")
        if not re.fullmatch(r"[A-Z]+(?:-+[A-Z]+)?", self.template):
            raise ValueError("Support a gapless alignment or one internal target insertion")
        if self.target == self.template:
            raise ValueError("Identical sequences do not define a new homology target")
        return self


MAX_CANDIDATES = 16


class LoopGuide(StrictModel):
    """Alignment of the reviewed template sequence to one verified AFDB monomer."""

    first_label_seq: int = Field(
        ge=1,
        strict=True,
        description="One-based guide label_seq_id for the first target alignment column.",
    )
    reason: str = Field(
        min_length=1,
        max_length=1000,
        pattern=r"\S",
        description="Why test this model given its sequence, confidence, training overlap and environment?",
    )
    flank_length: int = Field(
        default=2,
        ge=1,
        le=8,
        strict=True,
        description="Observed flanking residues to use on each side of the rigid backbone fit.",
    )


class ModellingConfig(Config):
    input_path: Path
    source_record: Path | None = None
    prediction_metadata_path: Path | None = None
    pae_path: Path | None = None
    expected_sha256: SHA256 | None = None
    source_kind: SourceKind = "experimental"
    selection: Selection = Field(default_factory=Selection)
    chain: str = Field(min_length=1, description="Inspected single template chain instance.")
    loop: Loop | None = Field(
        None, description="Both anchor IDs and the missing one-letter sequence."
    )
    sidechains: list[str] = Field(
        default_factory=list, description="Residues missing a whole side chain beyond CA or CB."
    )
    homology: Homology | None = Field(
        None, description="Explicit target and aligned template for a new protein-only hypothesis."
    )
    guide: LoopGuide | None = Field(
        None,
        description="Use one reviewed AlphaFold DB backbone as the loop seed in a separate study.",
    )
    guide_path: Path | None = None
    guide_record: Path | None = None
    guide_metadata_path: Path | None = None
    guide_pae_path: Path | None = None
    seed: int = Field(1, ge=1, le=2147483647)
    max_candidates: int = Field(4, ge=1, le=MAX_CANDIDATES)
    cluster_radius_angstrom: float = Field(
        0.5,
        gt=0,
        le=10,
        description="ProMod3 fragment clustering distance. Controls diversity only.",
    )
    exclude_entries: list[str] = Field(
        default_factory=list,
        description="Additional PDB donor exclusions. The known template entry is always excluded.",
    )

    @field_validator("exclude_entries")
    @classmethod
    def valid_accessions(cls, entries):
        return sorted({accession(code) for code in entries})

    @model_validator(mode="after")
    def one_task(self):
        if (self.prediction_metadata_path or self.pae_path) and (
            self.source_kind != "predicted"
            or not self.source_record
            or not self.prediction_metadata_path
        ):
            raise ValueError(
                "Template prediction attachments require a predicted source, receipt and metadata"
            )
        if sum(map(bool, (self.loop, self.sidechains, self.homology))) != 1:
            raise ValueError("Choose one loop, a side-chain selection, or a homology target")
        if len(set(self.sidechains)) != len(self.sidechains):
            raise ValueError("Repeated side-chain selection")
        if any(bool(getattr(self, key)) != bool(self.guide) for key in GUIDE_INPUTS):
            raise ValueError(
                "A guided loop requires settings, source, receipt, prediction metadata and aligned errors together"
            )
        if self.guide and (
            not self.loop or self.source_kind != "experimental" or self.exclude_entries
        ):
            raise ValueError(
                "Choose one experimental loop and either an AFDB guide or a library search with exclusions"
            )
        return self

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            "chain": "A",
            "selection": {"assembly": "deposited"},
            "loop": {"left": "A:18", "right": "A:22", "sequence": "PGT"},
        }


class AlignConfig(Config):
    input_path: Path
    reference_path: Path
    source_record: Path | None = None
    reference_record: Path | None = None
    prediction_metadata_path: Path | None = None
    reference_prediction_metadata_path: Path | None = None
    pae_path: Path | None = None
    reference_pae_path: Path | None = None
    selection: Selection = Field(default_factory=Selection)
    reference_selection: Selection = Field(default_factory=Selection)
    source_kind: SourceKind = "experimental"
    reference_kind: SourceKind = "experimental"
    chain_pairs: dict[str, str] = Field(
        description="Moving to reference polymer chain instance IDs."
    )
    minimum_identity: float = Field(0.8, ge=0, le=1)
    minimum_coverage: float = Field(0.7, ge=0, le=1)
    water_cutoff_angstrom: float = Field(1.0, gt=0, le=4)

    @field_validator("chain_pairs")
    @classmethod
    def unique_pairs(cls, value):
        if not value or len(value) != len(set(value.values())):
            raise ValueError("Provide one-to-one chain correspondences")
        return value

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "chain_pairs": {"A": "A"}}


class EnsembleMember(StrictModel):
    name: str = Field(pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,79}$")
    state: str = Field(
        min_length=1,
        max_length=160,
        pattern=r"\S",
        description="Scientific state label for grouping. Distinct labels are never pooled for clustering.",
    )
    chains: list[str] = Field(
        min_length=1,
        description="Prepared polymer chain instances, paired by position with the reference.",
    )
    expected_sha256: SHA256 | None = None
    purpose: Literal["canonical", "docking", "md", "fep", "comparison", "refinement"] = "canonical"

    @field_validator("chains")
    @classmethod
    def distinct(cls, chains):
        if len(set(chains)) != len(chains):
            raise ValueError("Repeated chain in an ensemble member")
        return chains


class EnsembleConfig(MemberInputs):
    """Compare verified models in a single fixed reference frame."""

    members: list[EnsembleMember] = Field(
        min_length=2, description="One reviewed member per package, in input order."
    )
    reference: str = Field(
        description="Member name used for sequence correspondence and the fixed frame."
    )
    minimum_identity: float = Field(0.8, ge=0, le=1)
    minimum_coverage: float = Field(0.7, ge=0, le=1)
    fit_residues: list[str] = Field(
        default_factory=list,
        description="Optional reference residue IDs for the rigid fit. Evaluate every common, matching CA site.",
    )
    cluster_cutoff_angstrom: float | None = Field(
        None,
        gt=0,
        description="Optional complete-linkage cutoff for within-state CA RMSD in the common frame. Requires SciPy.",
    )
    write_pose_manifest: bool = Field(
        False,
        description="Export one chemically matched group of paired native-frame ligands and receptor projections for md/cluster-complexes.",
    )

    @model_validator(mode="after")
    def pairing(self):
        if len(self.members) != len(self.member_paths):
            raise ValueError("Provide one member description per prepared package, in order")
        if len({m.name.casefold() for m in self.members}) != len(self.members):
            raise ValueError("Each ensemble member needs a distinct name")
        if self.reference not in {m.name for m in self.members}:
            raise ValueError("Reference must name a member of this ensemble")
        if len({len(m.chains) for m in self.members}) != 1:
            raise ValueError("Use the same number of paired chains for every member")
        if self.fit_residues and (
            len(self.fit_residues) < 3 or len(set(self.fit_residues)) != len(self.fit_residues)
        ):
            raise ValueError("Select at least three distinct fit residues")
        return self

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            "member_paths": ["first.zip", "second.zip"],
            "reference": "first",
            "members": [
                {"name": name, "state": "apo", "chains": ["A"]} for name in ("first", "second")
            ],
        }


class Crystal(StrictModel):
    """An experimental crystal entry with an independently reviewed state label."""

    entry_id: str
    state: str = Field(min_length=1, max_length=180)
    selection: Selection = Field(default_factory=lambda: Selection(assembly="deposited"))

    @model_validator(mode="after")
    def deposited(self):
        self.entry_id = accession(self.entry_id)
        if (
            not self.state.strip()
            or self.selection.assembly != "deposited"
            or self.selection.exclude
            or self.selection.chains
        ):
            raise ValueError(
                "Use a labelled state and complete deposited crystal including all chains and components"
            )
        return self


class ComparisonCrystal(Crystal):
    chain_pairs: dict[str, str] = Field(
        description="Moving chain instance IDs to reference chains."
    )

    @field_validator("chain_pairs")
    @classmethod
    def pairs(cls, value):
        return AlignConfig.unique_pairs(value)


class ConservationConfig(MemberInputs):
    reference_path: Path
    reference: Crystal
    comparisons: list[ComparisonCrystal]
    maximum_resolution_angstrom: float = Field(
        gt=0, description="Maximum resolution value for counting a deposited site."
    )
    maximum_local_rmsd_angstrom: float = Field(
        gt=0, description="Upper limit for local CA RMSD after the global superposition."
    )
    minimum_identity: float = Field(0.8, ge=0, le=1)
    minimum_coverage: float = Field(0.7, ge=0, le=1)
    water_cutoff_angstrom: float = Field(1.0, gt=0, le=4)
    local_radius_angstrom: float = Field(5.0, ge=3.5, le=12)

    @model_validator(mode="after")
    def group(self):
        if len(self.comparisons) != len(self.member_paths):
            raise ValueError("Supply one comparison description per member path in the same order")
        names = [self.reference.entry_id, *(m.entry_id for m in self.comparisons)]
        if len(set(names)) != len(names):
            raise ValueError("A deposited entry may only occur once in the comparison")
        return self

    @classmethod
    def example_dict(cls):
        return {
            **super().example_dict(),
            "reference_path": "1rob.cif.gz",
            "member_paths": ["1izr.cif.gz"],
            "reference": {
                "entry_id": "1rob",
                "state": "C2P bound",
                "selection": {
                    "assembly": "deposited",
                    "alternatives": {"A:9": "A"},
                    "reference_ligand": "A:126",
                },
            },
            "comparisons": [{"entry_id": "1izr", "state": "F46A apo", "chain_pairs": {"A": "A"}}],
            "maximum_resolution_angstrom": 2.0,
            "maximum_local_rmsd_angstrom": 1.0,
        }


class ResourceRequest(StrictModel):
    identifier: str
    resource: Resource = "coordinates"
    provider: Provider = "rcsb"
    prediction_id: str | None = None
    include_pae: bool = False
    confidence_review: ConfidenceReview | None = None
    assembly_id: int | None = Field(None, ge=1)
    expected_sha256: SHA256 | None = None

    @model_validator(mode="after")
    def validate_public(self):
        verified = FetchConfig(**self.model_dump())
        if len(verified.identifiers) != 1:
            raise ValueError("Use one PDB ID per prefetch request")
        self.identifier = verified.identifier
        self.prediction_id = verified.prediction_id
        return self


class SearchConfig(CoordinateConfig):
    provider: Literal["local", "rcsb"] = "local"
    identifier: str | None = None
    uniprot: str | None = Field(None, pattern=r"^[A-Za-z0-9_-]{3,24}$")
    protein_name: str | None = Field(None, min_length=1, max_length=250)
    organism: str | None = Field(None, min_length=1, max_length=250)
    ligand: str | None = Field(None, pattern=r"^[A-Za-z0-9]{1,8}$")
    similar_ligand_smiles: str | None = Field(None, min_length=1, max_length=2000)
    max_resolution: float | None = Field(None, gt=0)
    method: str | None = Field(None, min_length=1, max_length=80)
    sequence: str | None = Field(
        None, description="One protein sequence. Remote search sends this sequence to RCSB."
    )
    sequence_engine: Literal["auto", "gemmi", "mmseqs"] = "auto"
    minimum_identity: float = Field(0.8, ge=0, le=1)
    minimum_coverage: float | None = Field(
        None,
        ge=0,
        le=1,
        description="Local query coverage fraction, defaults to 0.7 for local sequence searches.",
    )
    limit: int = Field(100, ge=1, le=10000)

    @model_validator(mode="after")
    def validate_query(self):
        if self.identifier:
            self.identifier = accession(self.identifier)
        if self.sequence is not None:
            self.sequence = "".join(self.sequence.split()).upper()
            if not re.fullmatch("[A-Z]{1,20000}", self.sequence):
                raise ValueError("Provide one unaligned amino acid sequence")
        if self.provider == "rcsb":
            if (
                self.database_dir
                or self.snapshot
                or self.sequence_engine != "auto"
                or self.minimum_coverage is not None
            ):
                raise ValueError(
                    "Database snapshots and local sequence engines apply only to local search"
                )
            if self.sequence and len(self.sequence) < 25:
                raise ValueError("RCSB protein sequence search requires at least 25 residues")
        elif not self.database_dir or self.similar_ligand_smiles:
            raise ValueError(
                "Local search requires database_dir. Chemical similarity uses explicit RCSB search."
            )
        if not any(
            (
                self.identifier,
                self.uniprot,
                self.protein_name,
                self.organism,
                self.ligand,
                self.sequence,
                self.similar_ligand_smiles,
                self.max_resolution,
                self.method,
            )
        ):
            raise ValueError("At least one query filter is required")
        return self

    @classmethod
    def example_dict(cls):
        return {**super().example_dict(), "database_dir": "databases", "identifier": "1crn"}
