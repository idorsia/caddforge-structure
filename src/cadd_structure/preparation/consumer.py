"""Reviewable consumer inputs, independent of local run paths or compute settings."""

from __future__ import annotations

import importlib.metadata

from .config import RBFE_READERS
from .package import read_json

READERS = {
    "md": ("md/minimize", "md/plain-md", "md/gamd", "md/openbpmd"),
    "docking": ("docking/unidock",),
    "fep": ("fep/openfe-abfe", *RBFE_READERS),
}


APO_READERS = {"md/plain-md", "md/gamd"}


def projection_for(purpose, reader, graph):
    if reader == "md/gamd" and graph is None:
        return "receptor"
    return "complex" if purpose == "md" else "receptor"


def _version(distribution):
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return None


def _amber_requirements(paths, reader="md/minimize"):
    """Known incompatibilities of the automatic LEaP path. Preserve the original v1 records."""
    if not {"complex_protein_links", "complex_protein_states"} <= paths.keys():
        return
    links = read_json(paths["complex_protein_links"])["links"]
    if not links:
        return
    if any(link["kind"] != "disulfide" for link in links):
        yield "Non-disulfide protein cross-links require prepared Amber parameters."
        return
    version = _version("caddforge-md")
    # OpenBPMD builds its own LEaP script without a second SS command.
    if version == "0.15.0" and reader != "md/openbpmd":
        yield (
            "MD 0.15.0 automatic Amber preparation supplies each disulfide twice to LEaP. "
            "Use a worker with the MD duplicate-bond correction."
        )
    # pdb4amber 1.4.1 writes SS endpoints by one-based atom index. With
    # ParmEd 4.3.1 the serials also count intervening TER records.
    first_chain = min(
        s["residue"]["chain_index"] for s in read_json(paths["complex_protein_states"])["residues"]
    )
    if (
        version in {"0.15.0", "0.16.0"}
        and _version("pdb4amber") == "1.4.1"
        and _version("parmed") == "4.3.1"
        and any(
            link[end]["residue"]["chain_index"] > first_chain
            for link in links
            for end in ("first", "second")
        )
    ):
        yield (
            "pdb4amber 1.4.1 with ParmEd 4.3.1 can misnumber disulfides after a chain "
            "terminator. Verify sulfur connectivity with a corrected worker before parameterization."
        )


def abfe_component_name(molecule):
    """Follow the OpenFE component naming order used for transformation files."""
    name = (
        next((molecule.GetProp(k) for k in ("ofe-name", "_Name") if molecule.HasProp(k)), "")
        or "ligand"
    )
    if (
        not name.strip()
        or any(not c.isprintable() or c in "/\\" for c in name)
        or len((name + ".runtime.json").encode()) > 255
    ):
        raise ValueError(
            "The ABFE transformation needs a single file name. Review the reference SDF "
            "title or supply a short ofe-name property without path separators."
        )
    return name


def requirements(purpose, model, graph, paths, quality):
    """Known input constraints. Even an empty list still requires a real reader check."""
    common = []
    if quality["readiness"]["structural"]["status"] == "blocked":
        common.append("Resolve structural issues before a checked handoff.")
    assigned = set(model.metadata.get("cofactors", {}))
    ligand = graph["residue"] if graph else None
    other = [
        r.uid
        for r in model.residues
        if r.kind == "component" and r.uid != ligand and r.uid not in assigned
    ]
    if other:
        common.append(f"Review additional component chemistry, starting with {other[0]}.")
    incomplete_water = next(
        (
            r.uid
            for r in model.residues
            if r.kind == "water" and sorted(a.element for a in r.sites) != ["H", "H", "O"]
        ),
        None,
    )
    unsupported = next(
        (
            r
            for r in model.residues
            if r.uid != ligand and r.kind not in {"protein", "cap", "water"}
        ),
        None,
    )
    checks = {}
    for name in READERS.get(purpose, ()):
        reasons = list(common)
        role = projection_for(purpose, name, graph)
        pair = {role, role + "_protein_states", role + "_protein_links"}
        if not pair <= paths.keys():
            reasons.append(f"A verified MD state/link pair for the {role} projection is required.")
        if not graph and name not in APO_READERS:
            reasons.append("Select a reference ligand. This reader has no checked apo route.")
        if "cofactor_graphs" in paths and name != "md/minimize":
            reasons.append("The checked cofactor adapter currently requires md/minimize.")
        if purpose == "md" and graph and graph["sdf_only_hydrogens"]:
            reasons.append("First approve a complete ligand in the complex.")
        if name in {"md/plain-md", "md/gamd", "md/openbpmd", "fep/openfe-abfe", *RBFE_READERS}:
            if name == "md/openbpmd" and any(r.kind == "water" for r in model.residues):
                reasons.append(
                    "OpenBPMD requires a native Grand pocket certificate for hydrated input. "
                    "Structure preserves the reviewed waters and cannot certify them as a sampled pocket."
                )
            elif incomplete_water:
                reasons.append(
                    f"Complete and review all water hydrogens before simulation at {incomplete_water}."
                )
            if unsupported and unsupported.uid not in assigned and not other:
                reasons.append(
                    f"Cannot certify simulation parameters for {unsupported.uid} ({unsupported.name})."
                )
        if name in RBFE_READERS and graph and graph["sdf_only_hydrogens"]:
            reasons.append(
                "Approve complete ligand hydrogens in the reference complex before RBFE."
            )
        if name == "fep/openfe-abfe" and graph:
            from rdkit import Chem

            if graph["formal_charge"]:
                reasons.append("The ABFE reader requires a neutral reference ligand.")
            try:
                abfe_component_name(
                    Chem.SDMolSupplier(str(paths["reference_ligand"]), removeHs=False)[0]
                )
            except ValueError as exc:
                reasons.append(str(exc))
        if name in {"md/minimize", "md/gamd", "md/openbpmd"}:
            reasons.extend(_amber_requirements(paths, name))
            if any(c["sdf_only_hydrogens"] for c in model.metadata.get("cofactors", {}).values()):
                reasons.append("First approve complete cofactor hydrogen inventories.")
            if quality.get("metal_environments"):
                reasons.append(
                    "Metal sites require separately reviewed parameters and a prepared system."
                )
        checks[name] = reasons
    return checks


def advisories(requirements):
    if not any(not reasons for reasons in requirements.values()):
        return list(
            dict.fromkeys(reason for reasons in requirements.values() for reason in reasons)
        ) or ["Create an MD, docking or FEP derivative to check downstream inputs."]
    return [f"{name} · {reason}" for name, reasons in requirements.items() for reason in reasons]


def report(purpose, model, graph, paths, quality, package_sha256, out):
    """Report local worker constraints separately from the immutable prepared chemistry."""
    checks = requirements(purpose, model, graph, paths, quality)
    out.extra["handoff_requirements"] = checks
    packages = {"caddforge-structure", "caddforge-md"}
    if purpose == "md":
        packages.update({"pdb4amber", "parmed"})
    elif purpose in {"docking", "fep"}:
        packages.add("caddforge-" + purpose)
    document = {
        "schema_version": 1,
        "package_sha256": package_sha256,
        "purpose": purpose,
        "scope": "Known input constraints on this worker. Run structure/handoff to check a reader.",
        "software": {name: _version(name) for name in sorted(packages)},
        "readers": {
            name: {"status": "blocked" if reasons else "untested", "reasons": reasons}
            for name, reasons in checks.items()
        },
    }
    out.json("consumer_requirements", "consumer_requirements.json", document)
    return document


def amber_inputs(report, paths):
    pair = {
        "protein_states_path": str(paths["protein_states"]),
        "protein_links_path": str(paths["protein_links"]),
    }
    if report["lig_resname"] is None:
        if any(name in paths for name in ("complex", "reference_ligand", "ligand_atom_map")):
            raise ValueError("An apo GaMD draft cannot include a ligand or complex")
        return {**pair, "protein_pdb_path": str(paths["receptor"])}
    if "receptor" in paths:
        raise ValueError("Amber complex inputs cannot substitute a receptor projection")
    return {
        **pair,
        "complex_pdb_path": str(paths["complex"]),
        "ligand_path": str(paths["reference_ligand"]),
        "ligand_atom_map_path": str(paths["ligand_atom_map"]),
        "lig_resname": report["lig_resname"],
        "ligand_net_charge": report["ligand_net_charge"],
    }


def settings(consumer, report, paths):
    """Build a strict set of inputs from a checked handoff and role-bound paths."""

    def path(key):
        return str(paths[key])

    if consumer == "docking/unidock":
        box = report["box"]
        draft = {
            "receptor_path": path("receptor"),
            "ligand_path": path("reference_ligand"),
            "reference_ligand_path": path("reference_ligand"),
            "run_ligandprep": False,
        }
        for key in ("center", "size"):
            for axis, value in zip("xyz", box[key + "_angstrom"], strict=True):
                draft[f"{key}_{axis}"] = value
        return draft
    if consumer in RBFE_READERS:
        if report["network_stage"] == "plan":
            return {
                "operation_mode": "plan",
                "protein_pdb": path("receptor"),
                "ligand_sdfs": [path("reference_ligand"), path("rbfe_poses")],
            }
        if report["network_stage"] != "reviewed":
            raise ValueError("Unknown RBFE handoff stage")
        if consumer == "fep/rbfe":
            return {"operation_mode": "run", "network_bundle": path("reviewed_network")}
        return {
            "operation_mode": "prepare",
            "existing_network_bundle_path": path("reviewed_network"),
            "reuse_completed_edges": False,
            "run_quickrun": False,
        }
    if consumer == "fep/openfe-abfe":
        return {
            "protein_pdb": path("receptor"),
            "ligand_sdf": path("reference_ligand"),
            "fix_protein_pdb": False,
            "require_neutral_ligand": True,
            "run_quickrun": False,
        }
    if consumer == "md/plain-md":
        return {
            "protein_states_path": path("protein_states"),
            "protein_links_path": path("protein_links"),
            "system_pdb_path": path("complex"),
            "molecule_sdf_paths": [path("reference_ligand")] if report["reference_residue"] else [],
            "system_preparation_mode": "solvate",
            "forcefields": report["force_fields"],
        }
    if consumer in {"md/minimize", "md/gamd", "md/openbpmd"}:
        if consumer != "md/gamd" and not report["lig_resname"]:
            raise ValueError("This Amber reader needs a complete complex")
        complex_input = amber_inputs(report, paths)
        if consumer == "md/openbpmd":
            # This reader binds every ligand atom by element and position.
            # Keep the explicit serial map as audit evidence alongside it.
            complex_input.pop("ligand_atom_map_path")
            return {
                **complex_input,
                "input_system_kind": "dry",
                "hydrogen_policy": "preserve",
                "openbpmd_script_path": None,
            }
        if consumer == "md/gamd":
            from .config import GaMDSettings

            return {
                **complex_input,
                **GaMDSettings.model_validate(report["gamd"]).model_dump(exclude_none=True),
                "amber_topology_path": path("amber_topology"),
                "amber_coordinates_path": path("amber_coordinates"),
                "amber_mapping_path": path("amber_mapping"),
            }
        # md_specs numbers files by sorted, persistent cofactor ID.
        indices = report["cofactor_indices"]
        return {
            **complex_input,
            "cofactors": [
                {
                    "residue_index": indices[uid],
                    "chemistry_path": path(f"md_cofactor_chemistry_path_{i:04d}"),
                    "atom_map_path": path(f"md_cofactor_atom_map_path_{i:04d}"),
                }
                for i, uid in enumerate(sorted(indices))
            ],
        }
    raise ValueError("No checked draft for this consumer")
