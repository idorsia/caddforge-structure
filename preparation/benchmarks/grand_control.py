"""Check MD GRAND construction and water identity without running sampling.

Use an MD derivative of the paired 1ROB control or synthetic GaMD fixture.
Only the synthetic exchange below changes a ghost row, on an independent copy.
No hydrated complex for a downstream calculation is produced.
"""

from __future__ import annotations

import argparse
import random
import time
from collections import defaultdict
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from caddforge.core.filesystem import atomic_write_json, file_sha256

from cadd_structure.preparation import md, simulation
from cadd_structure.preparation.formats import project
from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.package import read_json, unpack


def partition(reviewed, added, pool, selection):
    """Cross-tabulate immutable origins and the independent active/ghost row."""
    origins = {"reviewed": set(reviewed.values()), "solvent": set(added), "pool": set(pool)}
    categories = {
        "in_pocket": selection.retained_water_residue_indices,
        "outside": selection.excluded_bulk_water_residue_indices,
        "inactive": selection.ghost_residue_indices,
    }
    universe = set.union(*origins.values())
    if (
        len(universe) != len(reviewed) + len(added) + len(pool)
        or sum(map(len, categories.values())) != len(universe)
        or set().union(*categories.values()) != universe
        or selection.active_total_waters != len(universe) - len(categories["inactive"])
    ):
        raise ValueError("Incomplete or overlapping water identities or assignments")
    owner = {i: key for key, indices in categories.items() for i in indices}
    return {
        "reviewed": {uid: owner[i] for uid, i in reviewed.items()},
        "counts": {
            key: {k: len(group.intersection(indices)) for k, indices in categories.items()}
            for key, group in origins.items()
        },
    }


def inducia(paths, model, projection):
    """Exercise the Inducia reader and its covalent-link protection on the same receptor."""
    from cadd_md.inducia.clashes import parse_protein_heavy_atoms, protected_flexible_residues
    from cadd_md.protein_links import ProteinLinkRecord
    from cadd_md.protein_states import residue_key

    links = ProteinLinkRecord.model_validate_json(paths["receptor_protein_links"].read_bytes())
    atoms = parse_protein_heavy_atoms(paths["receptor"])
    expected = {
        (projection.residues[r.uid], a.name, a.element): a.xyz
        for r in model.residues
        if r.kind == "protein"
        for a in r.sites
        if a.element != "H"
    }
    actual = {(a.residue.stable_key(), a.atom_name, a.element): (a.x, a.y, a.z) for a in atoms}
    if (
        len(actual) != len(atoms)
        or expected.keys() != actual.keys()
        or any(
            not np.allclose(xyz, actual[k], atol=0.000501, rtol=0) for k, xyz in expected.items()
        )
    ):
        raise ValueError("Inducia changed protein heavy atoms")
    residues = tuple(sorted({a.residue for a in atoms}))
    allowed, excluded = protected_flexible_residues(residues, links)
    protected = {
        residue_key(end.residue) for edge in links.links for end in (edge.first, edge.second)
    }
    if protected.intersection(allowed) or not protected <= excluded.keys():
        raise ValueError("Inducia failed to protect cross-linked residues")
    return {"heavy_atoms": len(actual), "protected_link_endpoints": sorted(protected)}


def normalized_projection(pdb, directory, projection):
    """Replay the MD export to verify renumbering across TER and chain boundaries."""
    from cadd_md.protein_handoff import export_residue_mapping
    from cadd_md.protein_states import residue_key
    from cadd_md.structure_contract import read_pdb, write_pdb_subset

    source = read_pdb(pdb)
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "input_complex.pdb"
        export = write_pdb_subset(source, path, list(range(len(source.atoms))), preserve_box=True)
        if path.read_bytes() != (directory / path.name).read_bytes() or export.model_dump(
            mode="json"
        ) != read_json(directory / "input_complex.identity.json"):
            raise ValueError("GRAND input export or residue mapping changed")
        labels = export_residue_mapping(source.residues, read_pdb(path), export)
    if len(labels) != len(projection.residues):
        raise ValueError("Incomplete or ambiguous GRAND normalization")
    return replace(
        projection,
        residues={uid: residue_key(labels[key]) for uid, key in projection.residues.items()},
    )


def trace(bundle, model, decisions, graph, topology, positions, directory):
    """Map normalized receptor order and explicit template indices to trajectory indices."""
    from cadd_md.grand import gcmc_stage
    from cadd_md.protein_states import residue_key
    from openmm import app

    p = bundle.paths
    original = app.PDBFile(str(p["complex"]))
    fields = [
        gcmc_stage._PROTEIN_FORCEFIELD,
        gcmc_stage._WATER_FORCEFIELD,
        gcmc_stage._ION_FORCEFIELD,
    ]
    reviewed = md.legacy_model(model, decisions)
    projection = project(reviewed)
    ligand = graph["residue"]
    if (
        projection.data != p["complex"].read_bytes()
        or topology.schema_version != 2
        or topology.ligand_template_sha256 != file_sha256(p["reference_ligand"])
        or not topology.protein_states
        or not topology.protein_links
    ):
        raise ValueError("Expected unchanged MD projection and complete GRAND v2 evidence")
    normalized = normalized_projection(p["complex"], directory, projection)
    md._check_chemistry(
        reviewed, normalized, decisions, topology.protein_states, topology.protein_links
    )
    evidence = simulation.audit(
        original, reviewed, read_json(p["projections"])["complex"], fields, ligand
    )
    source = list(original.topology.atoms())
    parents = reviewed.parents
    order = evidence["atom_indices"]
    retained = [uid for uid in sorted(order, key=order.get) if parents[uid].uid != ligand]
    # GRAND deletes just the input ligand, then appends its explicit OpenFF topology.
    indices = {uid: i for i, uid in enumerate(retained)}
    template = {i: uid for uid, i in graph["atom_map"].items()}
    if set(template) != set(topology.ligand_atom_mapping.values()):
        raise ValueError("GRAND ligand atoms do not match the template")
    indices.update({template[t]: i for i, t in topology.ligand_atom_mapping.items()})
    if indices.keys() != order.keys() or sorted(indices.values()) != list(range(len(order))):
        raise ValueError("Incomplete or ambiguous GRAND site mapping")

    waters = {}
    sites = reviewed.atoms
    max_delta = 0.0
    groups = {}
    for uid, index in indices.items():
        a = topology.atoms[index]
        r = topology.residues[a.residue_index]
        parent = parents[uid]
        start = source[order[uid]]
        delta = np.abs(positions[index] - sites[uid].xyz)
        if (
            a.element != sites[uid].element
            or not np.isfinite(delta).all()
            or delta.max() > 0.000501
            or groups.setdefault(parent.uid, r.index) != r.index
            or normalized.residues[parent.uid] != residue_key(r)
            # OpenMM may normalize HID to HIS while parsing. GRAND must
            # restore the exact explicit name from the MD projection.
            or parent.name != r.name
            or (parent.uid != ligand and start.name != a.name)
        ):
            raise ValueError(f"GRAND changed a reviewed atom or residue at {uid}")
        max_delta = max(max_delta, float(delta.max()))
        if parent.kind == "water" and a.element == "O":
            waters[parent.uid] = {
                "residue": r.index,
                "oxygen": index,
                "input": start.index,
                "export": residue_key(r),
            }
    if (
        len(set(groups.values())) != len(groups)
        or waters.keys() != evidence["water_oxygen_indices"].keys()
    ):
        raise ValueError("GRAND residue or water identity changed")
    reverse = {i: uid for uid, i in indices.items()}
    observed = set()
    for edge in topology.bonds:
        a, b = edge.atoms
        if (a in reverse) != (b in reverse):
            raise ValueError("GRAND connected a reviewed atom to new solvent")
        if a in reverse:
            observed.add(frozenset((reverse[a], reverse[b])))
    if observed != simulation.reviewed_bonds(reviewed, projection, ligand):
        raise ValueError("GRAND changed the reviewed connectivity")
    return {
        "atom_indices": indices,
        "index_origin": 0,
        "bonds": len(observed),
        "max_coordinate_difference_angstrom": max_delta,
        "water_indices": waters,
        "inducia": inducia(p, reviewed, projection),
    }


def exchange(topology, pos_angstrom, ghosts, inventory, ligand_resname):
    """Check native selection twice. The synthetic swap is separate from the original data."""
    from cadd_md.grand.pocket import SphereDefinition, select_pocket
    from cadd_md.structure_contract import WATER_NAMES

    reviewed = {uid: row["residue"] for uid, row in inventory["water_indices"].items()}
    waters = {r.index for r in topology.residues if r.name in WATER_NAMES}
    pool = set(ghosts)
    if (
        len(pool) != 10
        or len(ghosts) != 10
        or not pool <= waters
        or not set(reviewed.values()) <= waters
    ):
        raise ValueError("Expected the reviewed waters and ten distinct insertion sites")
    added = waters - pool - set(reviewed.values())
    oxygen = {}
    indices = defaultdict(list)
    for a in topology.atoms:
        indices[a.residue_index].append(a.index)
        if a.residue_index in waters and a.element == "O":
            oxygen[a.residue_index] = a.index
    if any(oxygen[i] != inventory["water_indices"][uid]["oxygen"] for uid, i in reviewed.items()):
        raise ValueError("Incorrect oxygen assignment")
    # The synthetic tripeptide's only reference water is 10.53 A from the ligand.
    # The static audit uses a wider test sphere for that fixture.
    radius = 11.0 if set(reviewed) == {"C:1"} else 6.0
    sphere = SphereDefinition(
        reference_atom_indices=[
            i for i in topology.ligand_atom_mapping if topology.atoms[i].element != "H"
        ],
        radius_angstrom=radius,
    )
    box = np.array(topology.reference_box_vectors_nm)

    def select(xyz, inactive):
        selection = select_pocket(
            topology, xyz, box, inactive, sphere, ligand_resname=ligand_resname
        )
        if set(selection.ghost_residue_indices) != inactive:
            raise ValueError("Pocket reader changed the requested ghost row")
        return selection, partition(reviewed, added, pool, selection)

    raw = pos_angstrom / 10
    selection, before = select(raw, pool)
    inside = [uid for uid in reviewed if before["reviewed"][uid] == "in_pocket"]
    if not inside:
        raise ValueError("The control requires a reviewed water in the test sphere")
    uid = inside[0]
    donor, replacement = reviewed[uid], min(pool)
    # Identical oxygen coordinate, different molecule. Do not make this a trajectory frame.
    copy = raw.copy()
    copy[indices[replacement]] += raw[oxygen[donor]] - raw[oxygen[replacement]]
    result, after = select(copy, (pool - {replacement}) | {donor})
    wanted = (set(selection.retained_water_residue_indices) - {donor}) | {replacement}
    if (
        set(result.retained_water_residue_indices) != wanted
        or after["reviewed"] != {**before["reviewed"], uid: "inactive"}
        or not set(indices[replacement]) <= set(result.selected_atom_indices)
        or set(indices[donor]).intersection(result.selected_atom_indices)
        or selection.active_total_waters != result.active_total_waters
    ):
        raise ValueError("Failed to distinguish water origin from site occupancy")
    return {
        "radius_angstrom": radius,
        "added_waters": len(added),
        "removed_mobile_ions_in_pocket_view": len(selection.removed_mobile_ion_residue_indices),
        "initially_inactive_indices": sorted(pool),
        "initial_selection": before,
        "synthetic_exchange_only": {"reviewed_uid": uid, "replacement": replacement, **after},
    }


def run(root, package, expected):
    from cadd_md.grand import gcmc_stage, topology
    from cadd_md.grand.workflow import GrandConfig

    start = time.monotonic()
    root.mkdir(parents=True)
    bundle = unpack(package, root / "input", expected)
    model, _, decisions, graph, _ = verify(bundle)
    if bundle.manifest.purpose != "md" or not graph or model.removed_waters:
        raise ValueError("Expected an intact hydrated MD derivative with a reference ligand")
    p = bundle.paths
    ligand = model.by_id[graph["residue"]].name
    cfg = GrandConfig(
        complex_pdb_path=p["complex"],
        ligand_resname=ligand,
        ligand_template_sdf=p["reference_ligand"],
        ligand_atom_map_path=p["ligand_atom_map"],
        protein_states_path=p["complex_protein_states"],
        protein_links_path=p["complex_protein_links"],
        n_ghost_waters=10,
        padding_nm=1.0,
    )
    directory = root / "build"
    directory.mkdir()
    runtime = gcmc_stage._import_gcmc_runtime()
    random.seed(41)
    np.random.seed(41)
    result = gcmc_stage._prepare_complex(cfg, directory, runtime)
    path = result["topology_reference_path"]
    record = topology.read_topology(path)
    actual = topology.TrajectoryTopology.from_openmm(result["topology"])
    positions = np.asarray(result["positions"].value_in_unit(runtime["unit"].angstrom))
    if (
        any(
            getattr(actual, key) != getattr(record, key)
            for key in ("chains", "residues", "atoms", "bonds", "reference_box_vectors_nm")
        )
        or len(record.atoms) != result["system"].getNumParticles()
        or result["input_sha256"]
        != {
            "complex": file_sha256(p["complex"]),
            "ligand_template": file_sha256(p["reference_ligand"]),
        }
    ):
        raise ValueError("GRAND v2 topology differs from the built system or inputs")
    inventory = trace(bundle, model, decisions, graph, record, positions, directory)
    inventory["ligand"] = simulation.check_reader_ligand(model, graph, result["ligand"].to_rdkit())
    water = exchange(record, positions, result["ghost_residue_ids"], inventory, ligand)
    if file_sha256(package) != expected:
        raise ValueError("GRAND control changed the source package")
    atomic_write_json(
        root / "report.json",
        {
            "input_sha256": expected,
            "grand_topology_sha256": file_sha256(path),
            "elapsed_s": time.monotonic() - start,
            "particles": len(record.atoms),
            "inventory": inventory,
            "water": water,
            "source_kind": model.source_kind,
            "versions": {
                k: version(k) for k in ("caddforge-md", "openmm", "openmmforcefields", "rdkit")
            },
            "grand_module": getattr(runtime["grand"], "__version__", None),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="New output directory")
    parser.add_argument("--derivative", nargs=2, metavar=("ZIP", "SHA256"), required=True)
    args = parser.parse_args()
    run(args.work.resolve(), Path(args.derivative[0]).resolve(), args.derivative[1])
