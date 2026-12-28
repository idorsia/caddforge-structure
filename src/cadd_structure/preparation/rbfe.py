"""Bind a reviewed Structure derivative to FEP's own planning and network readers.

Structure does not select edges or infer the orientation of an additional ligand.
It audits the precise poses supplied by the reviewer on both sides of planning.
"""

from __future__ import annotations

from pathlib import Path

from caddforge.core.filesystem import copy_verified, file_sha256

from . import consumer, md, openmm_data, simulation
from .integrity import check_molecule
from .package import read_json
from .runtime import ReviewRequired


def _retain(out, source, expected, role, filename):
    from cadd_fep.network_bundle import MAX_NETWORK_BYTES

    if source.stat().st_size > MAX_NETWORK_BYTES:
        raise ValueError(f"Too large for a shared-receptor network input: {filename}")
    target = out.file(role, filename)
    copy_verified(source, target)
    if file_sha256(target) != expected:
        raise ValueError(f"Changed RBFE input: {role}")
    return target


def _inventory(paths, model, graph):
    """Use the strict native reader for both protocols, including rejected SDF records."""
    from cadd_fep.openfe_rbfe.network import read_ligands

    ligand_paths = [paths[key] for key in ("reference_ligand", "rbfe_poses")]
    nodes = read_ligands(ligand_paths)
    if len(nodes) < 2:
        raise ReviewRequired("Supply at least one additional RBFE pose")
    # RDKit's supplier can silently skip trailing text or an empty record.
    for path in ligand_paths:
        blocks = path.read_bytes().splitlines()
        count = sum(line.strip() == b"$$$$" for line in blocks)
        if (
            not count
            or next((line.strip() for line in reversed(blocks) if line.strip()), b"") != b"$$$$"
            or sum(n.source_key == path.name for n in nodes) != count
        ):
            raise ValueError(f"Incomplete SDF record inventory in {path.name}")
    check_molecule(model, graph, nodes[0].molecule())
    if len({n.display_name for n in nodes}) != len(nodes) or len(
        {n.canonical_smiles for n in nodes}
    ) != len(nodes):
        raise ReviewRequired(
            "Supply distinct ligand identities and unambiguous names, excluding the reference"
        )
    records = []
    for node in nodes:
        if node.formal_charge != graph["formal_charge"] or node.partial_charges is not None:
            raise ReviewRequired(
                "Only equal-charge RBFE poses without precomputed partial charges are supported"
            )
        mol = node.molecule()
        if any(a.GetNumExplicitHs() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            raise ReviewRequired("Review radicals and supply every hydrogen as a mapped 3D atom")
        if not node.display_name.isprintable() or any(c in node.display_name for c in "/\\"):
            raise ValueError("Supply a printable ligand title without path separators")
        positions = mol.GetConformer().GetPositions()
        if len({tuple(x) for x in positions}) != mol.GetNumAtoms():
            raise ReviewRequired(f"Overlapping sites in the supplied pose of {node.display_name}")
        records.append(
            {
                "name": node.display_name,
                "smiles": node.canonical_smiles,
                "formal_charge": node.formal_charge,
                "atoms": mol.GetNumAtoms(),
                "pose_id": node.ligand_id,
                "file": node.source_key,
                "record": node.source_record_index,
            }
        )
    return records


def _plan(target, paths, inventory):
    """Check the molecular objects FEP will supply to the selected planner."""
    settings = consumer.settings(target, {"network_stage": "plan"}, paths)
    if target == "fep/rbfe":
        from cadd_fep.openfe_rbfe.settings import RbfeConfig
        from cadd_fep.openfe_rbfe.workflow import _planning_inputs

        network, inherited = _planning_inputs(RbfeConfig(**settings))
        if (
            inherited
            or network.cofactors
            or network.receptor_pdb.encode() != paths["receptor"].read_bytes()
        ):
            raise ValueError("Hybrid RBFE planning input changed")
        if [node.ligand_id for node in network.nodes] != [row["pose_id"] for row in inventory]:
            raise ValueError("Hybrid RBFE dropped or changed a pose")
        # Necessary condition from cadd_fep.openfe_rbfe.planner.validate_mapping.
        # FEP still selects and checks every actual correspondence.
        if any(node.molecule().GetNumHeavyAtoms() < 4 for node in network.nodes):
            raise ReviewRequired("Hybrid RBFE needs at least four mapped heavy atoms per ligand")
        return network.nodes

    from cadd_fep.openfe_rbfe.network import ligand_from_mol
    from cadd_fep.openfe_rbfe_septop.workflow import (
        OpenfeRbfeSeptopConfig,
        OpenfeRbfeSeptopWorkflow,
    )

    reader = OpenfeRbfeSeptopWorkflow(OpenfeRbfeSeptopConfig(**settings))
    records = reader._load_ligand_records()
    for row, item in zip(inventory, records, strict=True):
        ligand = ligand_from_mol(item.mol, item.display_name, row["file"], row["record"])
        if (
            item.protein_pdb != paths["receptor"].resolve()
            or item.ligand_id != row["name"]
            or ligand.ligand_id != row["pose_id"]
            or item.canonical_smiles != row["smiles"]
            or item.formal_charge != row["formal_charge"]
        ):
            raise ReviewRequired(
                "SepTop changed a ligand identifier, pose, chemistry or receptor. Use distinct simple SDF titles."
            )
    return [r.to_node_model() for r in records]


def _review_plan(config, bundle, inventory, out):
    """Bind a returned network to its first handoff, including the exact preparation."""
    recorded = _retain(
        out, config.rbfe_plan, config.rbfe.plan_sha256, "planning_handoff", "planning.json"
    )
    plan = read_json(recorded)
    required = {
        "schema_version": 1,
        "input_checks": "passed",
        "consumer": config.consumer,
        "network_stage": "plan",
        "frame_review": config.rbfe.frame_review,
        "frame": bundle.manifest.frame,
        "source_package_sha256": bundle.sha256,
        "microstate_sha256": bundle.manifest.microstate_sha256,
        "projection": "receptor",
        "projection_sha256": bundle.manifest.files["receptor"].sha256,
        "ligands": inventory,
    }
    if any(plan.get(k) != value for k, value in required.items()):
        raise ValueError("Stale RBFE plan, receptor revision, frame, microstate or poses")
    for key in ("reference_ligand", "receptor", "rbfe_poses", "protein_states", "protein_links"):
        if plan["artifacts"][key] != file_sha256(out.paths[key]):
            raise ValueError(f"RBFE planning input changed: {key}")


def _container(path, protocol, source):
    """Accept only fresh current network bundles with a single exact receptor."""
    from cadd_fep.network_bundle import MAX_NETWORK_BYTES, NETWORK, open_bundle

    with open_bundle(path, protocol) as archive:
        if not archive.hashes or len(archive.hashes) != 2 or NETWORK not in archive.hashes:
            raise ReviewRequired(
                "Supply a current, checksummed FEP network with one receptor and no edge records"
            )
        (asset,) = set(archive.hashes) - {NETWORK}
        if (
            not asset.startswith("proteins/")
            or archive.read(asset, MAX_NETWORK_BYTES) != source.read_bytes()
        ):
            raise ValueError("Network receptor differs from the reviewed PDB or water selection")
        archive.read(NETWORK, MAX_NETWORK_BYTES)


def _hybrid(paths, expected):
    from cadd_fep.network_bundle import HYBRID
    from cadd_fep.openfe_rbfe.network import load_bundle
    from cadd_fep.openfe_rbfe.planner import validate_review
    from cadd_fep.openfe_rbfe.settings import RbfeConfig

    cfg = RbfeConfig(**consumer.settings("fep/rbfe", {"network_stage": "reviewed"}, paths))
    _container(cfg.network_bundle, HYBRID, paths["receptor"])
    network = load_bundle(cfg.network_bundle)
    if network.cofactors or network.allow_charge_change or network.edge_results:
        raise ReviewRequired(
            "Review explicit cofactors, charge changes and reused edges outside this shared-receptor path"
        )
    expected_by_id = {n.ligand_id: n for n in expected}
    if (
        len(network.nodes) != len(expected_by_id)
        or {n.ligand_id for n in network.nodes} != expected_by_id.keys()
    ):
        raise ValueError(
            "Hybrid network changed ligand identity, ordering within a pose or coordinates"
        )
    for node in network.nodes:
        original = expected_by_id[node.ligand_id]
        if (
            node.display_name != original.display_name
            or node.partial_charges != original.partial_charges
            or node.molblock.splitlines()[3:] != original.molblock.splitlines()[3:]
        ):
            raise ValueError("Hybrid network changed a ligand, label or charge")
    # Use the actual execution gate, including protocol version, mapping
    # validity, recomputed scores, and weak-edge acceptance.
    validate_review(network, execution=True)
    return [e.edge_id for e in network.selected_edges]


def _septop(paths, expected, work):
    from cadd_fep.network_bundle import SEPTOP
    from cadd_fep.openfe_rbfe_septop.workflow import (
        OpenfeRbfeSeptopConfig,
        OpenfeRbfeSeptopWorkflow,
    )
    from cadd_fep.rbfe import extract_network_bundle

    cfg = OpenfeRbfeSeptopConfig(
        **consumer.settings("fep/openfe-rbfe-septop", {"network_stage": "reviewed"}, paths)
    )
    source = cfg.existing_network_bundle_path
    _container(source, SEPTOP, paths["receptor"])
    loaded = extract_network_bundle(source, extract_dir=work / "network")
    network = loaded.network
    if (
        network.tool_name != OpenfeRbfeSeptopWorkflow.tool_name
        or network.version != 1
        or loaded.edge_records_dir
        or not network.edges
    ):
        raise ReviewRequired("Expected a fresh exported SepTop network with at least one edge")
    nodes = {n.ligand_id: n for n in expected}
    if len(network.nodes) != len(nodes) or {n.ligand_id for n in network.nodes} != nodes.keys():
        raise ValueError("SepTop network changed the pose inventory")
    for node in network.nodes:
        original = nodes[node.ligand_id]
        if (
            not node.molblock
            or node.molblock.splitlines()[3:] != original.molblock.splitlines()[3:]
            or node.canonical_smiles != original.canonical_smiles
            or node.formal_charge != original.formal_charge
            or node.display_name != original.display_name
            or node.properties != original.properties
        ):
            raise ValueError("SepTop network changed a pose or molecular identity")
    for item in [*network.nodes, *network.edges]:
        if not item.protein_pdb or file_sha256(Path(item.protein_pdb)) != file_sha256(
            paths["receptor"]
        ):
            raise ValueError("Missing or changed SepTop receptor")
    # Native planning and the Workbench editor both use the oriented pair.
    # Edge IDs become directory names and sanitized transformation filenames.
    # Reject stale labels and collisions before FEP can overwrite another edge.
    edges = set()
    pairs = set()
    for edge in network.edges:
        pair = frozenset((edge.source_id, edge.target_id))
        if (
            len(pair) != 2
            or not pair <= nodes.keys()
            or edge.protein_source_id not in pair
            or edge.edge_id in edges
            or pair in pairs
            or edge.edge_id != f"{edge.source_id}__{edge.target_id}"
            or OpenfeRbfeSeptopWorkflow._sanitize_name(edge.edge_id) != edge.edge_id
            or len((edge.edge_id + ".json").encode()) > 255
        ):
            raise ValueError("Invalid SepTop edge or receptor selection")
        edges.add(edge.edge_id)
        pairs.add(pair)
    return sorted(edges)


def preflight(config, bundle, model, decisions, graph, out, work):
    from openmm import app

    _retain(out, config.rbfe_ligands, config.rbfe.ligand_sha256, "rbfe_poses", "poses.sdf")
    paths = out.paths
    receptor = app.PDBFile(str(paths["receptor"]))
    topology = simulation.audit(
        receptor,
        md.legacy_model(model, decisions),
        read_json(bundle.paths["projections"])["receptor"],
        md.FORCE_FIELDS,
    )
    inventory = _inventory(paths, model, graph)
    nodes = _plan(config.consumer, paths, inventory)
    edges = []
    if config.rbfe_network:
        _review_plan(config, bundle, inventory, out)
        _retain(
            out, config.rbfe_network, config.rbfe.network_sha256, "reviewed_network", "network.zip"
        )
        edges = (
            _hybrid(paths, nodes) if config.consumer == "fep/rbfe" else _septop(paths, nodes, work)
        )
    return {
        "network_stage": "reviewed" if config.rbfe_network else "plan",
        "frame_review": config.rbfe.frame_review,
        "ligands": inventory,
        "selected_edges": edges,
        "force_fields": list(md.FORCE_FIELDS),
        "openmm_data": openmm_data.inventory(md.FORCE_FIELDS),
        "topology": topology,
        "scope": "Single reviewed receptor and explicit same-charge input poses. Additional ligand placement is user-reviewed. No edge simulations, free energies or endpoint validation.",
    }
