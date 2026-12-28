"""Audit the molecular objects actually read by the simulation workers."""

from __future__ import annotations

import math
from itertools import pairwise

from . import md, openmm_data
from .integrity import check_molecule
from .model import PARENTS
from .package import read_json
from .runtime import ReviewRequired, canonical_json, digest


def _sites(model, projection, ligand):
    """Select precisely one supported receptor and optionally its reference pose."""
    serials = projection["atom_serials"]
    residues = projection["residue_keys"]
    selected = [r for r in model.residues if r.uid in residues]
    for r in selected:
        if r.uid == ligand:
            continue
        if r.kind not in {"protein", "cap", "water"}:
            raise ReviewRequired(f"Cannot certify simulation parameters for {r.uid} ({r.name})")
        if r.kind == "water" and sorted(a.element for a in r.sites) != ["H", "H", "O"]:
            raise ReviewRequired(
                f"Complete and review all water hydrogens before simulation at {r.uid}"
            )
    identities = {serials[a.uid]: (r, a) for r in selected for a in r.sites}
    if len(identities) != len(serials) or len(selected) != len(residues):
        raise ValueError("Incomplete projection correspondence")
    return identities, selected


def _edges(model, selected, ligand):
    # Ignore inference of ordinary intra-protein bonds here. Force-field
    # template matching below checks the complete residue graphs.
    sites = {a.uid: r.uid for r in selected for a in r.sites}
    components = {ligand, *model.metadata.get("cofactors", {})}
    expected = {
        frozenset((edge.a, edge.b))
        for edge in model.links
        if edge.kind not in {"metalc", "saltbr", "hydrog"}
        and edge.a in sites
        and edge.b in sites
        and (sites[edge.a] != sites[edge.b] or sites[edge.a] in components)
    }
    for left, right in pairwise(selected):
        if (
            left.kind in {"protein", "cap"}
            and right.kind in {"protein", "cap"}
            and (left.chain, left.label_chain) == (right.chain, right.label_chain)
            and "C" in left.by_name
            and "N" in right.by_name
        ):
            expected.add(frozenset((left.by_name["C"].uid, right.by_name["N"].uid)))
    return expected


def reviewed_bonds(model, projection, ligand):
    """Check OpenMM's input against explicit connectivity and index all bonds by site ID."""
    import io

    from openmm import app

    serials = {number: uid for uid, number in projection.serials.items()}
    source = app.PDBFile(io.StringIO(projection.data.decode("ascii"))).topology
    if sorted(int(a.id) for a in source.atoms()) != sorted(serials):
        raise ReviewRequired("The parent topology has an incomplete or ambiguous atom inventory")
    parents = model.parents
    components = {ligand, *model.metadata.get("cofactors", {})}
    expected, explicit = set(), set()
    for a, b in source.bonds():
        first, second = serials[int(a.id)], serials[int(b.id)]
        pair = frozenset((first, second))
        if len(pair) != 2 or pair in expected:
            raise ReviewRequired("Repeated or self-referential bond in the parent input")
        expected.add(pair)
        if parents[first].uid != parents[second].uid or parents[first].uid in components:
            explicit.add(pair)
    if explicit != _edges(model, model.residues, ligand):
        raise ReviewRequired("The parent reader changed component or inter-residue connectivity")
    return expected


def audit_refinement(model, projection, ligand, topology, input_serials):
    """Compare both OpenMM reader graphs in persistent IDs before importing any MD displacement."""
    from collections import Counter

    expected = reviewed_bonds(model, projection, ligand)
    serials = {number: uid for uid, number in projection.serials.items()}
    parents = model.parents

    observed = list(topology.atoms())
    if len(observed) != len(input_serials) or sorted(
        s for s in input_serials if s is not None
    ) != sorted(serials):
        raise ReviewRequired("The refined topology has an incomplete or ambiguous atom inventory")
    ids = [serials[s] if s is not None else None for s in input_serials]
    additional, actual = Counter(), set()
    sites = model.atoms
    for a, b in topology.bonds():
        first, second = ids[a.index], ids[b.index]
        if first is None or second is None:
            # LEaP can complete reviewed waters. Auxiliary H atoms may have
            # exactly one bond to the parent water's oxygen and no other bonds.
            if first is None:
                first, second, a, b = second, first, b, a
            if (
                first is None
                or parents[first].kind != "water"
                or sites[first].element != "O"
                or a.residue is not b.residue
                or b.element is None
                or b.element.symbol != "H"
            ):
                raise ReviewRequired("Unapproved bond to a simulation-only atom")
            additional[b.index] += 1
            continue
        pair = frozenset((first, second))
        if len(pair) != 2 or pair in actual:
            raise ReviewRequired("Repeated or self-referential bond in the refined topology")
        actual.add(pair)
    if additional != {i: 1 for i, uid in enumerate(ids) if uid is None}:
        raise ReviewRequired("A simulation-only hydrogen lacks a unique water oxygen")
    if actual != expected:
        issues = [
            {
                "code": "refinement_bond_" + kind,
                "message": f"Refined topology {kind} a bond",
                "ids": sorted(pair),
                "severity": "error",
            }
            for kind, delta in (("added", actual - expected), ("lost", expected - actual))
            for pair in sorted(delta, key=sorted)
        ]
        raise ReviewRequired("MD changed the reviewed bond inventory", issues=issues)
    return {
        "mapped_bonds": len(actual),
        "bond_sites_sha256": digest(canonical_json(sorted(sorted(pair) for pair in actual))),
        "simulation_only_water_bonds": len(additional),
    }


def audit(pdb, model, projection, forcefields, ligand=None, *, field=None):
    """Certify identity, frame, ligand connectivity and protein template selections."""
    from openmm import app, unit

    identities, selected = _sites(model, projection, ligand)
    observed = list(pdb.topology.atoms())
    if sorted(int(a.id) for a in observed) != sorted(identities):
        raise ReviewRequired("The simulation reader dropped, duplicated or renumbered atoms")
    positions = pdb.positions.value_in_unit(unit.angstrom)
    indices, waters, aliases, groups = {}, {}, {}, {}
    for atom in observed:
        r, site = identities[int(atom.id)]
        group = atom.residue
        key = f"{group.chain.id}:{group.id}"
        if group.insertionCode.strip():
            key += ":" + group.insertionCode.strip()
        if (
            projection["residue_keys"][r.uid] != key
            or group.name not in {r.name, PARENTS.get(r.name, r.name)}
            or atom.element is None
            or atom.element.symbol != site.element
            or groups.setdefault(r.uid, group) is not group
            or not all(
                math.isclose(a, b, rel_tol=0, abs_tol=0.000501)
                for a, b in zip(positions[atom.index], site.xyz, strict=True)
            )
        ):
            raise ReviewRequired(f"Simulation reader changed a site or coordinate at {site.uid}")
        if atom.name != site.name:
            if site.name != "H1" or atom.name != "H" or r.kind != "protein":
                raise ReviewRequired(f"Unrecognized simulation atom alias for {site.uid}")
            aliases[site.uid] = {"input": site.name, "reader": atom.name}
        indices[site.uid] = atom.index
        if r.kind == "water" and site.element == "O":
            waters[r.uid] = atom.index
    if len(indices) != len(identities) or len(groups) != len(selected):
        raise ReviewRequired("Simulation atom or residue identity is ambiguous")
    actual, bonds = set(), []
    for a, b in pdb.topology.bonds():
        ra, sa = identities[int(a.id)]
        rb, sb = identities[int(b.id)]
        bonds.append(sorted((sa.uid, sb.uid)))
        if ra.uid != rb.uid or ra.uid == ligand:
            actual.add(frozenset((sa.uid, sb.uid)))
    if actual != _edges(model, selected, ligand) or len(bonds) != len(set(map(tuple, bonds))):
        raise ReviewRequired("Simulation reader changed ligand connectivity or inter-residue bonds")

    receptor = app.Modeller(pdb.topology, pdb.positions)
    if ligand:
        receptor.delete([groups[ligand]])
    try:
        if field is None:
            field = app.ForceField(*forcefields)
        matched = field.getMatchingTemplates(receptor.topology)
    except ValueError as exc:
        raise ReviewRequired(f"Unmatched receptor or water template. {exc}") from exc
    templates = {}
    for group, template in zip(receptor.topology.residues(), matched, strict=True):
        r = identities[int(next(group.atoms()).id)][0]
        if template.name not in {r.name, "N" + r.name, "C" + r.name}:
            raise ReviewRequired(
                f"Simulation template {template.name} conflicts with {r.name} at {r.uid}"
            )
        templates[r.uid] = template.name
    if set(templates) != set(groups) - {ligand}:
        raise ValueError("The receptor template map is incomplete")
    return {
        "atom_indices": indices,
        "index_origin": 0,
        "water_oxygen_indices": waters,
        "receptor_templates": templates,
        "atom_aliases": aliases,
        "bonds": len(bonds),
        "bond_sites_sha256": digest(canonical_json(sorted(bonds))),
    }


def check_reader_ligand(model, graph, molecule):
    """Compare under the same RDKit aromaticity convention used for the SDF."""
    from rdkit import Chem

    # OpenFF may represent a conjugated ring using integral bond orders.
    # Do not run a general chemical cleanup or modify the consumer object.
    copy = Chem.Mol(molecule)
    Chem.GetSymmSSSR(copy)
    Chem.SetAromaticity(copy)
    check_molecule(model, graph, copy)
    differences = []
    for before, after in zip(molecule.GetBonds(), copy.GetBonds(), strict=True):
        if before.GetBondType() != after.GetBondType():
            if after.GetBondType() != Chem.BondType.AROMATIC or before.GetBondType() not in {
                Chem.BondType.SINGLE,
                Chem.BondType.DOUBLE,
            }:
                raise ReviewRequired("Non-aromatic ligand bond order changed")
            differences.append(
                {
                    "atoms": [before.GetBeginAtomIdx(), before.GetEndAtomIdx()],
                    "reader": str(before.GetBondType()),
                    "reference": str(after.GetBondType()),
                }
            )
    return {"model": "RDKit", "sdf_index_origin": 0, "aromaticity_differences": differences}


def plain_inputs(bundle, model, decisions, graph):
    """Use the installed Plain MD readers on exactly the inputs to be published."""
    from cadd_md.plain_md.workflow import PlainMDConfig, PlainMDWorkflow, effective_forcefields

    p = bundle.paths
    cfg = PlainMDConfig(
        system_pdb_path=p["complex"],
        protein_states_path=p["complex_protein_states"],
        protein_links_path=p["complex_protein_links"],
        molecule_sdf_paths=[p["reference_ligand"]] if graph else [],
        system_preparation_mode="solvate",
    )
    worker = PlainMDWorkflow(cfg)
    if not worker._protein_chemistry():
        raise ReviewRequired("Plain MD did not receive the preserved state and link files")
    runtime = worker._import_openmm_runtime()
    pdb, molecules = worker._load_files(runtime)
    if len(molecules) != int(bool(graph)):
        raise ReviewRequired("Plain MD read a different number of small molecules")
    comparison = check_reader_ligand(model, graph, molecules[0].to_rdkit()) if graph else None
    fields = effective_forcefields(cfg)
    resources = openmm_data.inventory(fields)
    try:
        field = worker._build_force_field(runtime, molecules)
    except ValueError as exc:
        raise ReviewRequired(
            f"Plain MD could not initialize its force field. Check the installed MD and openmmforcefields versions. {exc}"
        ) from exc
    topology = audit(
        pdb,
        md.legacy_model(model, decisions),
        read_json(p["projections"])["complex"],
        fields,
        graph["residue"] if graph else None,
        field=field,
    )
    return {
        "topology": topology,
        "reference_residue": graph["residue"] if graph else None,
        "ligand_comparison": comparison,
        "system_preparation_mode": cfg.system_preparation_mode,
        "force_fields": fields,
        "openmm_data": resources,
        "scope": "Plain MD readers, matched receptor templates and optional OpenFF ligand. Solvation, small-molecule parameters and dynamics remain untested.",
    }


def trace_solvation(bundle, model, decisions, graph, config):
    """Match measured pre-minimization sites to the exact Plain MD topology."""
    import gemmi
    from cadd_md.protein_links import apply_protein_links
    from cadd_md.protein_states import finalize_protein_states
    from cadd_md.trajectory_metadata import load_topology, topology_record
    from caddforge.core.filesystem import file_sha256
    from openmm import app

    if bundle.manifest.purpose != "md" or "complex_protein_states" not in bundle.paths:
        raise ReviewRequired("Solvation verification needs the repaired MD derivative")
    if graph and graph["sdf_only_hydrogens"]:
        raise ReviewRequired("Cannot trace an incomplete ligand")
    resources = openmm_data.inventory(md.FORCE_FIELDS)
    source = app.PDBFile(str(bundle.paths["complex"]))
    projection = read_json(bundle.paths["projections"])["complex"]
    checked = audit(
        source,
        md.legacy_model(model, decisions),
        projection,
        md.FORCE_FIELDS,
        graph["residue"] if graph else None,
    )
    # OpenMM's PDB reader normalizes e.g. HID to HIS. MD validates the
    # hydrogen inventory against the state record and restores exact names
    # before writing the solvated PDB and topology. Reapply only those checks.
    states, links = md._load_records(
        bundle.paths["complex_protein_states"], bundle.paths["complex_protein_links"]
    )
    apply_protein_links(source.topology, links)
    finalize_protein_states(source.topology, states)
    expected = topology_record(source.topology)
    size = len(expected["atoms"])
    path = config.simulation_topology_path
    if path.suffix.lower() != ".json":
        raise ValueError("Expected the Plain MD topology JSON")
    record = read_json(path)
    if not record.get("identity_sha256"):
        raise ValueError("Missing simulation topology identity")
    result = load_topology(path)
    if record["atoms"][:size] != expected["atoms"] or result.n_atoms <= size:
        raise ReviewRequired("Solvation changed the ordered input sites or did not add solvent")

    def internal(rows):
        return sorted(tuple(sorted(b["atoms"])) for b in rows if min(b["atoms"]) < size)

    if internal(record["bonds"]) != internal(expected["bonds"]):
        raise ReviewRequired("Solvation changed connectivity to a reviewed atom")

    # Check names as written, before any PDB reader can collapse tautomers.
    solvated = gemmi.read_pdb(str(config.solvated_structure_path))
    if len(solvated) != 1 or solvated[0].count_atom_sites() != result.n_atoms:
        raise ReviewRequired("Solvated coordinates and topology have different inventories")
    groups = [r for chain in solvated[0] for r in chain]
    sites = ((i, r.name, a) for i, r in enumerate(groups) for a in r)
    for (i, name, atom), row in zip(sites, record["atoms"], strict=True):
        if (
            atom.name != row["name"]
            or atom.element.name != row["element"]
            or i != row["residue_index"]
            or name != row["residue_name"]
        ):
            raise ReviewRequired(
                f"Solvated coordinates disagree with topology at atom index {row['index']}"
            )

    return _trace_positions(checked, source, groups, size) | {
        "scope": "Site, coordinate and connectivity preservation at solvent addition. No claim about equilibration, ligand charges or stability.",
        "status": "passed",
        "topology_sha256": file_sha256(path),
        "topology_identity": record["identity_sha256"],
        "validation_openmm_data": resources,
        "solvated_structure_sha256": file_sha256(config.solvated_structure_path),
        "atom_indices": checked["atom_indices"],
        "index_origin": 0,
    }


def _trace_positions(checked, source, groups, size):
    from collections import Counter

    from openmm import unit

    source_xyz = source.positions.value_in_unit(unit.angstrom)
    final_xyz = [a.pos.tolist() for group in groups for a in group]
    if any(not math.isfinite(x) for row in final_xyz for x in row):
        raise ValueError("Non-finite solvated coordinates")
    displacement = [math.dist(a, b) for a, b in zip(source_xyz, final_xyz[:size], strict=True)]
    # Both positions come from a 0.001 angstrom PDB grid. They must coincide.
    if max(displacement) > 1e-6:
        raise ReviewRequired("Solvation moved reviewed coordinates before minimization")
    solvent = Counter()
    for group in groups[source.topology.getNumResidues() :]:
        elements = sorted(atom.element.name for atom in group)
        if group.name == "HOH" and elements == ["H", "H", "O"]:
            solvent["HOH"] += 1
        elif elements in (["Na"], ["Cl"]):
            solvent[elements[0]] += 1
        else:
            raise ReviewRequired(f"Unexpected added solvent or ion {group.name}")
    if not solvent["HOH"]:
        raise ReviewRequired("No new solvent waters found")
    return {
        "reviewed_sites": size,
        "system_sites": len(final_xyz),
        "added_solvent": dict(solvent),
        "maximum_displacement_angstrom": max(displacement),
        "retained_waters": {
            uid: {"oxygen_index": i, "displacement_angstrom": displacement[i]}
            for uid, i in checked["water_oxygen_indices"].items()
        },
    }
