"""Explicit chemistry for additional, noncovalent, single-residue components."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import copy_verified, file_sha256

from .config import ChemistryConfig
from .ligands import ligand_graph
from .model import Model
from .runtime import Output, ReviewRequired

SUMMARIES = {"cofactor_graphs", "cofactor_manifest"}


def roles(paths):
    return {
        k for k in paths if k in SUMMARIES or re.fullmatch(r"cofactor_(?:input|pose)_[0-9]{4}", k)
    }


def inputs(paths: dict[str, Path]):
    sources = sorted(k for k in roles(paths) if k.startswith("cofactor_input_"))
    if not sources:
        return {}
    return {"cofactor_paths": [paths[k] for k in sources]}


def _source(config, out, index, is_sdf):
    path = config.cofactor_paths[index]
    if is_sdf:
        ext = "sdf"
    else:
        with path.open("rb") as stream:
            ext = "cif.gz" if stream.read(2) == b"\x1f\x8b" else "cif"
    copy_verified(
        path, out.file(f"cofactor_input_{index:04d}", f"cofactors/source_{index:04d}.{ext}")
    )


def build(config: ChemistryConfig, model: Model, out: Output):
    """Use the reference-ligand resolver for every approved instance, without changing its role."""
    if not config.cofactors:
        return
    sdf = {spec.sdf_index for spec in config.cofactors.values()}
    for i in range(len(config.cofactor_paths)):
        _source(config, out, i, i in sdf)

    def path(index):
        return out.paths[f"cofactor_input_{index:04d}"] if index is not None else None

    graphs = {}
    residues = model.by_id
    for i, (uid, spec) in enumerate(sorted(config.cofactors.items())):
        r = residues.get(uid)
        if not r or r.kind != "component":
            raise ReviewRequired(f"Select a retained nonpolymer cofactor instance for {uid}")
        if any(a.metal for a in r.sites):
            raise ReviewRequired(
                f"Metal-containing cofactor {uid} requires a reviewed bound-state model"
            )
        endpoints = {a.uid for a in r.sites}
        if any(
            (link.a in endpoints) != (link.b in endpoints) and link.kind not in {"hydrog", "saltbr"}
            for link in model.links
        ):
            raise ReviewRequired(f"Linked cofactor {uid} requires dedicated bound-state chemistry")
        role = f"cofactor_pose_{i:04d}"
        output = out.file(role, f"cofactors/component_{i:04d}.sdf")
        graph = ligand_graph(
            model,
            uid,
            path(spec.ccd_index),
            path(spec.sdf_index),
            spec.atom_map,
            output,
            mode=spec.sdf_mode,
            complete=spec.complete_hydrogens,
            role="cofactor",
        )
        graphs[uid] = {**graph, "pose_role": role}
    _index(model, graphs, out)


def _index(model, graphs, out):
    summary = {}
    components = model.by_id
    rows = []
    for uid, graph in sorted(graphs.items()):
        r = components[uid]
        filename = out.paths[graph["pose_role"]].name
        summary[uid] = {
            "component": r.name,
            **{
                k: graph[k] for k in ("smiles", "formal_charge", "sdf_only_hydrogens", "sdf_sha256")
            },
        }
        rows.append([uid, r.name, filename, graph["sdf_sha256"], graph["formal_charge"]])
    model.metadata["cofactors"] = summary
    out.json("cofactor_graphs", "cofactors/graphs.json", {"schema_version": 1, "graphs": graphs})
    with out.file("cofactor_manifest", "cofactors/manifest.csv").open(
        "x", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(["residue", "component", "sdf", "sha256", "formal_charge"])
        writer.writerows(rows)


def refine(model, paths, out, moves):
    """Re-export only moved cofactors against the original atom-to-graph mapping."""
    from .package import read_json
    from .refinement import _update_pose

    if "cofactor_graphs" not in paths:
        return
    changed = {row["residue"] for row in moves["sites"] if row["raw"] > 0}
    graphs = read_json(paths["cofactor_graphs"])["graphs"]
    for uid, graph in sorted(graphs.items()):
        role = graph["pose_role"]
        path = out.file(role, "cofactors/" + paths[role].name)
        if uid in changed:
            _update_pose(model, graph, paths[role], path)
        else:
            copy_verified(paths[role], path)
    _index(model, graphs, out)


def replay(config, model, paths):
    """Re-resolve from archived authorities and verify every SDF, graph and collection path."""
    present = roles(paths)
    if not config.cofactors and not present:
        return
    with TemporaryDirectory() as tmp:
        expected = Output(Path(tmp))
        build(config, model, expected)
        if not present or expected.paths.keys() != present:
            raise ValueError("Missing or unexpected cofactor evidence")
        root = paths["cofactor_graphs"].parent
        for key, p in expected.paths.items():
            if paths[key] != root / p.name or file_sha256(paths[key]) != file_sha256(p):
                raise ValueError(
                    f"Cofactor correspondence differs from archived chemistry at {key}"
                )


def md_specs(paths, directory):
    """Bind each authoritative cofactor to MD's actual input indices and serials."""
    if "cofactor_graphs" not in paths:
        return [], {}
    from cadd_md.structure_contract import read_pdb
    from caddforge.core.filesystem import atomic_write_json

    from .package import read_json

    graphs = read_json(paths["cofactor_graphs"])["graphs"]
    projection = read_json(paths["projections"])["complex"]
    complex_pdb = read_pdb(paths["complex"])
    serials = {a.serial: a.identity for a in complex_pdb.atoms}
    specs = []
    reviewed = {}
    directory.mkdir(parents=True, exist_ok=False)
    for i, (uid, graph) in enumerate(sorted(graphs.items())):
        if graph["sdf_only_hydrogens"]:
            raise ReviewRequired(f"Approve a complete cofactor in the complex at {uid}")
        atoms = {projection["atom_serials"][key]: v for key, v in graph["atom_map"].items()}
        indices = {serials[serial].residue_index for serial in atoms}
        if len(indices) != 1 or len(atoms) != len(graph["atom_map"]):
            raise ValueError(f"Ambiguous MD cofactor correspondence at {uid}")
        index = indices.pop()
        if index in reviewed:
            raise ValueError("Cofactor assignments overlap in the MD projection")
        sdf = directory / f"component_{i:04d}.sdf"
        mapping = directory / f"component_{i:04d}.json"
        copy_verified(paths[graph["pose_role"]], sdf)
        atomic_write_json(
            mapping,
            {
                "schema_version": 1,
                "complex_sha256": complex_pdb.source_sha256,
                "template_sha256": graph["sdf_sha256"],
                "atom_pairs": [
                    {"complex_atom_serial": k, "template_atom_index": v}
                    for k, v in sorted(atoms.items())
                ],
            },
        )
        specs.append({"residue_index": index, "chemistry_path": sdf, "atom_map_path": mapping})
        reviewed[index] = {"residue": uid, "graph": graph, "serial_map": atoms}
    return specs, reviewed


def check_md_inputs(inputs, reviewed, ligand, paths, directory):
    """Check both target and cofactors using MD's persisted template correspondence.

    The returned molecules have passed through SDF. Private RDKit atom
    properties do not survive that round trip. File order need not be the
    original graph order. Compare the projection through both recorded maps.
    """
    import math

    from rdkit import Chem

    from .package import read_json

    ligand_index = inputs.ligand_residue_index
    serials = read_json(paths["projections"])["complex"]["atom_serials"]
    target = {
        "residue": ligand["residue"],
        "graph": ligand,
        "serial_map": {serials[k]: n for k, n in ligand["atom_map"].items()},
    }
    records = {**reviewed, ligand_index: target}
    if (
        inputs.molecules.keys() != records.keys()
        or inputs.molecule_input_maps.keys() != records.keys()
    ):
        raise ValueError("The MD organic component inventory differs from the reviewed inputs")
    target_map = {}
    for i, record in records.items():
        uid = record["residue"]
        graph = record["graph"]
        role = "ligand" if i == ligand_index else "cofactor"
        if inputs.kinds[i] != role:
            raise ValueError(f"MD did not recognize the {role} at {uid}")
        molecule = inputs.molecules[i]
        if (
            Chem.MolToSmiles(Chem.RemoveHs(molecule)) != graph["smiles"]
            or Chem.GetFormalCharge(molecule) != graph["formal_charge"]
            or molecule.GetNumAtoms() != len(graph["atom_map"])
        ):
            raise ValueError(f"MD changed identity, charge or stereochemistry at {uid}")
        folder = directory / ("ligand" if i == ligand_index else f"cofactor_{i}")
        report = read_json(folder / "ligand_binding.json")
        lineage = report["original_template_atom_mapping"]
        if (
            report["schema_version"] != 1
            or report["status"] != "completed"
            or report["template_sha256"] != graph["sdf_sha256"]
            or report["resolved_ligand_sha256"] != file_sha256(folder / "resolved_ligand.sdf")
            or report["generated_hydrogens"]
            or set(lineage) != set(map(str, range(molecule.GetNumAtoms())))
            or any(type(v) is not int for v in lineage.values())
        ):
            raise ValueError(f"Unexpected MD binding evidence at {uid}")
        observed = {}
        for source, index in inputs.molecule_input_maps[i].items():
            original = inputs.structure.atoms[source]
            point = molecule.GetConformer().GetAtomPosition(index)
            if math.dist(point, original.xyz) > 0.002 or original.identity.residue_index != i:
                raise ValueError(f"MD changed the reviewed binding pose at {uid}")
            observed[original.serial] = lineage[str(index)]
        if observed != record["serial_map"]:
            raise ValueError(f"MD changed the reviewed atom mapping at {uid}")
        if i == ligand_index:
            target_map = {int(k): v for k, v in lineage.items()}
    return target_map


def publish_md(out, specs):
    """Keep paths relative to the verified handoff, including after relocation."""
    if not specs:
        return
    rows = []
    for i, spec in enumerate(specs):
        entry = {"residue_index": spec["residue_index"]}
        for name in ("chemistry_path", "atom_map_path"):
            source = spec[name]
            relative = "cofactors/" + source.name
            copy_verified(source, out.file(f"md_cofactor_{name}_{i:04d}", relative))
            entry[name] = relative
        rows.append(entry)
    out.json("md_cofactor_config", "cofactors.json", {"cofactors": rows})
