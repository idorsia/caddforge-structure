"""Verify a native GaMD build and a second, parameter-only read of its published inputs."""

from __future__ import annotations

import hashlib
import math
import re
from collections import Counter
from datetime import date
from pathlib import Path

from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from . import cofactors, consumer, md, simulation
from .config import GaMDSettings
from .formats import project
from .package import read_json
from .runtime import ReviewRequired, canonical_json, digest

AMBER_FILES = {
    "amber_topology": "prepared.prmtop",
    "amber_coordinates": "prepared.inpcrd",
    "amber_mapping": "atom_mapping.json",
}


def _pdb_hashes(path, original_date):
    """Hash the exact file and, in memory only, its original OpenMM creation date."""
    with path.open("rb") as stream:
        header = stream.readline(128)
        match = re.fullmatch(
            rb"REMARK   1 CREATED WITH OPENMM [0-9]+(?:\.[0-9]+)+, (\d{4}-\d{2}-\d{2})\r?\n",
            header,
        )
        created = match[1].decode("ascii") if match else None
        for stamp in (created, original_date):
            if stamp is not None:
                try:
                    if date.fromisoformat(stamp).isoformat() != stamp:
                        raise ValueError
                except (TypeError, ValueError) as exc:
                    raise ReviewRequired("Invalid OpenMM creation date") from exc
        raw = hashlib.sha256(header)
        original = raw
        if match and original_date and original_date != created:
            first = (
                header[: match.start(1)] + original_date.encode("ascii") + header[match.end(1) :]
            )
            original = hashlib.sha256(first)
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            raw.update(block)
            if original is not raw:
                original.update(block)
    return created, raw.hexdigest(), original.hexdigest()


def verify_preparation_files(directory, summary, reference=None):
    """Check all native digests before comparing independently written GaMD files."""
    names = (*AMBER_FILES.values(), "physical_system.xml")
    hashes = summary["file_sha256"]
    if (
        set(hashes) != {*names, "topology.pdb"}
        or summary["topology_sha256"] != hashes["topology.pdb"]
    ):
        raise ReviewRequired("Incomplete or inconsistent GaMD file inventory")
    for name in (*names, "topology.pdb"):
        path = directory / name
        if path.is_symlink() or not path.is_file():
            raise ReviewRequired(f"Expected a regular GaMD file at {name}")
        if name != "topology.pdb" and file_sha256(path) != hashes[name]:
            raise ReviewRequired(f"GaMD file changed at {name}")
    stamp = reference.get("topology_pdb_date") if reference is not None else None
    created, actual, original = _pdb_hashes(directory / "topology.pdb", stamp)
    if actual != hashes["topology.pdb"]:
        raise ReviewRequired("GaMD file changed at topology.pdb")
    if reference is not None and {**hashes, "topology.pdb": original} != reference["file_sha256"]:
        raise ReviewRequired("GaMD preparation differs from the supplied physical system")
    return created


def _mapping(mapping, inputs, prepared, files):
    """Reject missing, duplicate, out-of-range and bool-as-index correspondences."""
    atoms = mapping["input_atom_indices"]
    order = mapping["input_residue_indices"]
    source = inputs.structure
    observed = [i for i in atoms if i is not None]
    if (
        mapping["schema_version"] != 1
        or mapping["model"] != prepared.summary["model"]
        or mapping["input_sha256"] != source.source_sha256
        or mapping["topology_sha256"] != files["prepared.prmtop"]
        or mapping["coordinates_sha256"] != files["prepared.inpcrd"]
        or len(atoms) != prepared.system.getNumParticles()
        or any(type(i) is not int for i in observed + order)
        or sorted(observed) != list(range(len(source.atoms)))
        or sorted(order) != list(range(len(source.residues)))
    ):
        raise ReviewRequired("GaMD input checksums or atom and residue correspondence changed")
    return atoms, order


def _reviewed(model, ligand, projection, inputs, lineage, prepared, amber, source_map, order):
    """Reconcile the Amber topology before OpenMM's normalization of variant names."""
    from cadd_md.charge_normalization import validate_generated_amber_charges
    from openmm import unit

    source = inputs.structure.atoms
    serials = {number: uid for uid, number in projection.serials.items()}
    if sorted(a.serial for a in source) != sorted(serials):
        raise ReviewRequired("GaMD changed projected input serials")
    target = inputs.ligand_residue_index
    if ligand:
        params = prepared.summary["generated_parameters"][str(target)]
        if params["formal_charge"] != ligand["formal_charge"]:
            raise ReviewRequired("GaMD changed the reference formal charge")
        validate_generated_amber_charges(amber.residues[order.index(target)].atoms, params)
    elif target != -1 or inputs.molecules or prepared.summary.get("generated_parameters"):
        raise ReviewRequired("GaMD introduced a ligand on the apo route")
    parents = model.parents
    sites = model.atoms
    indices, residues, additions = {}, {}, []
    coordinates = prepared.positions.value_in_unit(unit.angstrom)
    for atom, raw, xyz, k in zip(
        prepared.topology.atoms(), amber.atoms, coordinates, source_map, strict=True
    ):
        i, n = atom.index, atom.residue.index
        if i != raw.idx or n != raw.residue.idx or not all(math.isfinite(v) for v in xyz):
            raise ReviewRequired(
                "GaMD changed the Amber particle order or returned nonfinite coordinates"
            )
        is_input = n < len(order)
        is_water = atom.residue.name in {"WAT", "HOH"}
        if k is None:
            if is_input and not (is_water and prepared.system.isVirtualSite(i)):
                raise ReviewRequired("GaMD added an unreviewed solute atom")
            additions.append({"index": i, "role": "virtual_site" if is_input else "solvent_or_ion"})
            continue
        record = source[k]
        uid = serials[record.serial]
        residue = parents[uid]
        if (
            not is_input
            or order[n] != record.identity.residue_index
            or residues.setdefault(residue.uid, n) != n
            or atom.element is None
            or atom.element.symbol != sites[uid].element
            or prepared.system.isVirtualSite(i)
            or math.dist(xyz, record.xyz) > 1e-5
            or is_water != (residue.kind == "water")
            or (not is_water and raw.residue.name != residue.name)
        ):
            raise ReviewRequired(f"GaMD changed a reviewed label, element or position at {uid}")
        if ligand and residue.uid == ligand["residue"]:
            resolved = params["mol2_atom_names"].get(raw.name)
            if order[n] != target or lineage.get(resolved) != ligand["atom_map"][uid]:
                raise ReviewRequired(f"GaMD changed the ligand parameter correspondence at {uid}")
        elif raw.name != record.identity.name:
            raise ReviewRequired(f"GaMD changed the Amber atom label at {uid}")
        indices[uid] = i

    if (
        indices.keys() != sites.keys()
        or residues.keys() != model.by_id.keys()
        or sorted(residues.values()) != list(range(len(order)))
    ):
        raise ReviewRequired("GaMD mixed or dropped source residues")
    return indices, residues, additions


def _solvent(prepared, residues):
    """Extend the bond inventory only with the explicit OPC solvent topology.

    MD checks the OPC virtual-site definition, its three parents, weights,
    charges and constraints. We also require a topology bond to the right
    oxygen. The two O-H bonds of each input water are already reviewed.
    """
    reviewed = {i: uid for uid, i in residues.items()}
    waters, bulk, bonds = {}, Counter(), set()
    for group in prepared.topology.residues():
        uid = reviewed.get(group.index)
        if group.name not in {"WAT", "HOH"}:
            if uid is None:
                atoms = list(group.atoms())
                if len(atoms) != 1 or atoms[0].element is None:
                    raise ReviewRequired("Unrecognized bulk solvent component")
                element = atoms[0].element.symbol
                if (group.name, element) not in {("Na+", "Na"), ("Cl-", "Cl")}:
                    raise ReviewRequired("Unrecognized added ion")
                bulk[element] += 1
            continue
        particles = list(group.atoms())
        oxygen = next(a.index for a in particles if a.element and a.element.symbol == "O")
        virtual = next(a.index for a in particles if prepared.system.isVirtualSite(a.index))
        bonds.add(frozenset((oxygen, virtual)))
        if uid is not None:
            waters[uid] = {"oxygen": oxygen, "virtual": virtual}
        else:
            bulk["waters"] += 1
            for a in particles:
                if a.index not in {oxygen, virtual}:
                    bonds.add(frozenset((oxygen, a.index)))
    return waters, bulk, bonds


def _inventory(model, ligand, projection, inputs, lineage, prepared, directory):
    """Map the checked OpenMM particles, Amber labels and effective bonds to reviewed IDs."""
    from parmed.amber import AmberParm

    summary = prepared.summary
    mapping = read_json(directory / AMBER_FILES["amber_mapping"])
    source_map, order = _mapping(mapping, inputs, prepared, summary["file_sha256"])
    amber = AmberParm(str(directory / AMBER_FILES["amber_topology"]))
    indices, residues, additions = _reviewed(
        model, ligand, projection, inputs, lineage, prepared, amber, source_map, order
    )
    waters, bulk, effective = _solvent(prepared, residues)
    ions = summary["ions"]
    if (
        waters.keys() != {r.uid for r in model.residues if r.kind == "water"}
        or canonical_json(additions) != canonical_json(mapping["added_particles"])
        or bulk["Na"] != ions["sodium_count"]
        or bulk["Cl"] != ions["chloride_count"]
        or ions["protected_atom_count"] != len(indices) + len(waters)
    ):
        raise ReviewRequired("GaMD changed the reviewed inventory or solvent additions")
    expected = simulation.reviewed_bonds(model, projection, ligand["residue"] if ligand else None)
    effective.update(frozenset(indices[uid] for uid in pair) for pair in expected)
    actual = [frozenset((a.index, b.index)) for a, b in prepared.topology.bonds()]
    if len(actual) != len(effective) or set(actual) != effective:
        raise ReviewRequired("GaMD changed reviewed bonds or OPC water connectivity")
    return {
        "site_indices": indices,
        "residue_indices": residues,
        "water_indices": waters,
        "mapped_bonds": len(expected),
        "bond_sites_sha256": digest(canonical_json(sorted(sorted(pair) for pair in expected))),
        "bulk_waters": bulk["waters"],
        "sodium": bulk["Na"],
        "chloride": bulk["Cl"],
    }


def _reopen(config, original, work):
    """Use the downstream entry point on precisely the files sent to the next job."""
    from cadd_md.gamd.preparation import prepare_system

    opened = prepare_system(config, work, config.seed)
    result = opened.summary
    same = (
        "model",
        "model_hash",
        "validation",
        "solute_indices",
        "protein_indices",
    )
    if (
        result["status"] != "completed"
        or result["commands"] != []
        or any(result[key] != original[key] for key in same)
    ):
        raise ReviewRequired("GaMD regenerated parameters or changed the supplied physical system")
    verify_preparation_files(work, result, original)


def _evidence(value):
    """Keep scientific diagnostics, omitting transient worker file paths."""
    if isinstance(value, list):
        return [_evidence(item) for item in value]
    if isinstance(value, dict):
        return {k: _evidence(v) for k, v in value.items() if not k.endswith("_path")}
    return value


def build(request, bundle, model, decisions, graph, out, work):
    try:
        return _build(request, bundle, model, decisions, graph, out, work)
    except AttributeError as exc:
        # An MD development snapshot added fields to the minimization
        # reader without forwarding them from GaMD's complex view.
        # Injecting defaults here would still break the real downstream job.
        if graph and exc.name in {"terminal_oxt", "ligand_parameters_path"}:
            raise ReviewRequired(
                f"The installed MD GaMD complex reader does not provide {exc.name}. "
                "Use a compatible MD worker that preserves the reviewed complex."
            ) from exc
        raise


def _build(request, bundle, model, decisions, graph, out, work):
    from cadd_md.gamd import GaMDConfig
    from cadd_md.gamd.preparation import _inputs, prepare_system
    from cadd_md.minimize.preparation import _protein_records

    detail = {
        "lig_resname": model.by_id[graph["residue"]].name if graph else None,
        "ligand_net_charge": graph["formal_charge"] if graph else None,
        "reference_residue": graph["residue"] if graph else None,
    }
    cfg = GaMDConfig(
        **consumer.amber_inputs(detail, out.paths), **request.model_dump(exclude_none=True)
    )
    detail["gamd"] = {k: getattr(cfg, k) for k in GaMDSettings.model_fields}
    inputs, view = _inputs(cfg, work / "inputs")
    lineage = (
        cofactors.check_md_inputs(inputs, {}, graph, bundle.paths, work / "inputs") if graph else {}
    )
    _protein_records(view, inputs)
    reviewed = md.legacy_model(model, decisions)
    projection = project(reviewed)
    role = consumer.projection_for("md", "md/gamd", graph)
    if projection.data != out.paths[role].read_bytes():
        raise ValueError(f"GaMD needs the unchanged reviewed {role} projection")
    directory = work / "build"
    report_stage("parameters", summary="Building the GaMD system with MD and AmberTools")
    prepared = prepare_system(cfg, directory, cfg.seed)
    summary = read_json(directory / "preparation_summary.json")
    if (
        summary["status"] != "completed"
        or summary["model"] != "ff19SB/GAFF2-AM1BCC/OPC"
        or summary["file_sha256"] != prepared.summary["file_sha256"]
        or summary["model_hash"] != prepared.summary["model_hash"]
        or not summary["commands"]
        or any(cmd["status"] != "completed" for cmd in summary["commands"])
    ):
        raise ReviewRequired("GaMD returned incomplete or unexpected Amber parameters")
    summary["topology_pdb_date"] = verify_preparation_files(directory, summary)
    inventory = _inventory(reviewed, graph, projection, inputs, lineage, prepared, directory)
    for key, name in AMBER_FILES.items():
        copy_verified(directory / name, out.file(key, name))
    report_stage(
        "parameters", summary="Reopening the supplied GaMD system without parameter fitting"
    )
    reopened = GaMDConfig(**consumer.settings("md/gamd", detail, out.paths))
    _reopen(reopened, summary, work / "reopened")
    evidence = {
        key: _evidence(summary[key])
        for key in (
            "ions",
            "validation",
            "file_sha256",
            "topology_pdb_date",
            "charge_validation",
            "generated_parameters",
        )
        if graph or key not in {"charge_validation", "generated_parameters"}
    }
    out.json(
        "gamd_inventory",
        "gamd_inventory.json",
        {
            "schema_version": 1,
            "source_package_sha256": bundle.sha256,
            "model": summary["model"],
            "model_hash": summary["model_hash"],
            "index_base": 0,
            **inventory,
            **evidence,
            "software": {k: v for k, v in summary["software"].items() if k != "executables"},
            "commands": [Path(cmd["argv"][0]).name for cmd in summary["commands"]],
        },
    )
    return {
        **detail,
        "model": summary["model"],
        "model_hash": summary["model_hash"],
        "mapped_atoms": len(inventory["site_indices"]),
        "mapped_bonds": inventory["mapped_bonds"],
        "bulk_waters": inventory["bulk_waters"],
        "particles": summary["validation"]["particle_count"],
        "parameter_reuse": "verified",
        "scope": "GaMD built and reopened the exact Amber system. Pilot, production and analysis have not run.",
    }
