"""Import one verified MD relaxation, preserving all parent chemistry.

No producer paths from a result record are followed. MD rebuilds the system
from the supplied parameters and evaluates the two archived frames. Neither
force-field assignment nor minimization runs here.
"""

from __future__ import annotations

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import copy_verified, file_sha256

from . import cofactors, md, simulation
from .config import MINIMIZATION_INPUTS, AdoptConfig
from .displacement import displacement
from .formats import project
from .package import Bundle, read_json, unpack
from .runtime import Output, ReviewRequired, canonical_json, digest


def archive(config: AdoptConfig, out: Output):
    copy_verified(config.bundle, out.file("refinement_parent", "refinement/parent.zip"))
    for role, (field, name) in MINIMIZATION_INPUTS.items():
        copy_verified(getattr(config, field), out.file("minimize_" + role, "refinement/" + name))


def _positions(path: Path, count: int):
    # Only accept the plain float64 arrays emitted by md/minimize. Check the
    # header and size before allocating and never deserialize Python objects.
    import numpy as np

    with path.open("rb") as f:
        if np.lib.format.read_magic(f) != (1, 0):
            raise ValueError("Expected an MD v1 NumPy coordinate array")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(f)
        if (
            shape != (count, 3)
            or fortran
            or dtype != np.dtype("float64")
            or path.stat().st_size != f.tell() + count * 3 * 8
        ):
            raise ValueError("Invalid coordinate dimensions, precision or length")
        data = np.fromfile(f, dtype=dtype, count=count * 3).reshape(shape)
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite MD coordinates")
    return data


def _evidence(paths: dict[str, Path], parent: Bundle, config: AdoptConfig):
    data = {
        role: read_json(paths[role])
        for role in (
            "result_record",
            "diagnostics",
            "preparation_summary",
            "atom_mapping",
            "regions",
            "output_mapping",
        )
    }
    canonical_json(data)  # Reject NaNs and infinities, including diagnostics.
    result, report, summary = (
        data["result_record"],
        data["diagnostics"],
        data["preparation_summary"],
    )
    if any(rec.get("schema_version") != 1 for key, rec in data.items() if key != "result_record"):
        raise ValueError("Unsupported MD evidence version")
    if (
        result.get("status") != "COMPLETED"
        or result.get("tool_name") != "minimize"
        or not result.get("job_id")
        or report.get("status") != "completed"
        or summary.get("status") != "completed"
    ):
        raise ReviewRequired("Only a successfully published md/minimize result can be adopted")
    convergence = report["convergence"]
    flags = report["quality_flags"]
    extra = result["extra"]
    if (
        report["mode"] != config.mode
        or extra["mode"] != config.mode
        or extra["convergence"] != convergence
        or extra["quality_flags"] != flags
        or extra["physical_model"] != summary["physical_model"]
        or report["preparation"] != summary["validation"]
        or summary["periodic"]
        or summary["solvation_count"]
    ):
        raise ValueError("MD result, preparation, mode or diagnostics disagree")
    if convergence["status"] != "verified_converged" or any(
        convergence[name] != report["final"][name] or not 0 <= convergence[name] <= report[limit]
        for name, limit in [
            ("projected_mobile_force_rms_kj_mol_nm", "tolerance_kj_mol_nm"),
            ("maximum_relative_constraint_error", "constraint_tolerance"),
        ]
    ):
        raise ReviewRequired("MD convergence was not verified")
    if {flag["code"] for flag in flags} != config.reviewed_flags.keys():
        raise ReviewRequired("Review each MD quality flag and supply a rationale before adoption")
    metrics = result["metrics"]
    if (
        report["quality_passed"] is not (not flags)
        or extra.get("strict_quality_failed", False) is not False
        or metrics["quality_flag_count"] != len(flags)
        or metrics["quality_passed"] != int(not flags)
        or metrics["convergence_status"] != convergence["status"]
        or metrics["iterations"] != convergence["iterations"]
        or len(config.reviewed_flags) != len(flags)
    ):
        raise ValueError("The MD result contradicts its convergence or quality diagnostics")
    for phase in ("initial", "final"):
        sample = report[phase]
        if (
            metrics[f"{phase}_maximum_force_kj_mol_nm"]
            != sample["physical_forces"]["all"]["max_kj_mol_nm"]
        ):
            raise ValueError("Inconsistent maximum force in MD result")
        for group, energy in sample["energy_kj_mol"].items():
            if metrics[f"{phase}_{group}_energy_kj_mol"] != energy:
                raise ValueError("Inconsistent energy in MD result")
    if report["energy_changes_kj_mol"] != {
        k: report["final"]["energy_kj_mol"][k] - v
        for k, v in report["initial"]["energy_kj_mol"].items()
    }:
        raise ValueError("Inconsistent energy difference in MD result")
    if sorted(summary["input_files"].values()) != sorted(
        parent.manifest.files[key].sha256 for key in ("complex", "reference_ligand")
    ):
        raise ValueError("MD was run with a different complex or ligand")
    for role, key in [
        ("amber_topology", "topology_sha256"),
        ("amber_coordinates", "coordinates_sha256"),
    ]:
        if file_sha256(paths[role]) != summary[key]:
            raise ValueError(f"MD evidence checksum mismatch for {role}")
    output = data["output_mapping"]
    if (
        file_sha256(paths["complex"]) != output["complex_sha256"]
        or file_sha256(paths["ligand"]) != output["ligand_sha256"]
    ):
        raise ValueError("MD output is not the complete, matched minimized complex and ligand")
    return data


def _verify_snapshots(prepared, regions, options, final, report):
    """Re-evaluate both frames using MD's force groups, restraints and projection.

    No serialized OpenMM XML, arbitrary platform settings or optimizer step is
    consumed. The original worker may have used a GPU. Compare the scientific
    gates across platforms rather than requiring bitwise-identical forces.
    """
    import openmm
    from cadd_md.minimize.diagnostics import quality_flags
    from cadd_md.minimize.engine import _snapshot
    from cadd_md.minimize.regions import build_minimization_system

    system = build_minimization_system(prepared, regions, options)
    integrator = openmm.VerletIntegrator(0.001 * openmm.unit.picosecond)
    integrator.setConstraintTolerance(options.constraint_tolerance)
    integrator.setIntegrationForceGroups({0, 1, 2})
    context = openmm.Context(
        system, integrator, openmm.Platform.getPlatformByName("CPU"), {"Threads": "1"}
    )
    sampled = dict(report)
    try:
        for key, positions in (("initial", prepared.positions_nm), ("final", final)):
            context.setPositions(positions)
            frame, _, _ = _snapshot(context, prepared, regions, options)
            if frame["geometry"] != report[key]["geometry"]:
                raise ValueError(f"MD {key} contacts do not match the archived frame")
            if (
                frame["maximum_relative_constraint_error"]
                != report[key]["maximum_relative_constraint_error"]
            ):
                raise ValueError(f"MD {key} constraint errors disagree with the replay policy")
            sampled[key] = frame
    finally:
        del context
    if (
        sampled["final"]["projected_mobile_force_rms_kj_mol_nm"] > options.tolerance_kj_mol_nm
        or sampled["final"]["maximum_relative_constraint_error"] > options.constraint_tolerance
    ):
        raise ReviewRequired("MD convergence failed independent force and constraint replay")
    recomputed = quality_flags(sampled, options, len(final))
    if {flag["code"] for flag in recomputed} != {flag["code"] for flag in report["quality_flags"]}:
        raise ReviewRequired("Independent energy and force replay changed the MD quality flags")


def _recreate(config, model, graph, parent, data, files, work):
    """Use MD's prepared-Amber route. Never repeat ligand parameterization."""
    import numpy as np
    from cadd_md.minimize.config import MinimizeConfig, PreparedAmberMapping
    from cadd_md.minimize.diagnostics import displacement_metrics, quality_flags
    from cadd_md.minimize.inputs import read_inputs
    from cadd_md.minimize.preparation import prepare_complex
    from cadd_md.minimize.regions import select_regions
    from parmed.amber import AmberAsciiRestart, AmberFormat, NetCDFRestart

    report = data["diagnostics"]
    summary = data["preparation_summary"]
    mapping = data["atom_mapping"]
    paths = parent.paths
    atom_map = mapping["input_atom_indices"]
    residue_map = mapping["input_residue_indices"]
    if any(type(i) is not int for i in residue_map) or any(
        type(i) is not int and i is not None for i in atom_map
    ):
        raise ValueError("Malformed MD mapping index")
    if (
        data["output_mapping"]["input_atom_indices"] != atom_map
        or data["output_mapping"]["ligand_atom_mapping"] != mapping["ligand_atom_mapping"]
    ):
        raise ValueError("Inconsistent input and output atom maps")
    count = len(atom_map)
    before = _positions(files["prepared_positions"], count)
    final = _positions(files["minimized_positions"], count)
    topology = files["amber_topology"]
    coordinates = files["amber_coordinates"]
    if not AmberFormat.id_format(str(topology)) or not (
        NetCDFRestart.id_format(str(coordinates)) or AmberAsciiRestart.id_format(str(coordinates))
    ):
        raise ValueError("Expected an Amber topology and restart coordinates")
    evidence = PreparedAmberMapping(
        input_sha256=file_sha256(paths["complex"]),
        topology_sha256=summary["topology_sha256"],
        coordinates_sha256=summary["coordinates_sha256"],
        input_atom_indices=atom_map,
        input_residue_indices=residue_map,
    )
    mapping_path = work / "amber_mapping.json"
    mapping_path.write_text(evidence.model_dump_json())
    specs, reviewed = cofactors.md_specs(paths, work / "cofactors")
    options = MinimizeConfig(
        complex_pdb_path=paths["complex"],
        ligand_path=paths["reference_ligand"],
        ligand_atom_map_path=paths["ligand_atom_map"],
        lig_resname=model.by_id[graph["residue"]].name,
        protein_states_path=paths["complex_protein_states"],
        protein_links_path=paths["complex_protein_links"],
        cofactors=specs,
        ligand_net_charge=graph["formal_charge"],
        amber_topology_path=topology,
        amber_coordinates_path=coordinates,
        amber_mapping_path=mapping_path,
        mode=config.mode,
        constraints=config.constraints,
        tolerance_kj_mol_nm=report["tolerance_kj_mol_nm"],
        constraint_tolerance=report["constraint_tolerance"],
        quality_thresholds=report["quality_thresholds"],
        **config.region_settings,
    )
    inputs = read_inputs(options, work / "inputs")
    lineage = cofactors.check_md_inputs(inputs, reviewed, graph, paths, work / "inputs")
    if inputs.structure.manifest().model_dump(mode="json") != mapping["input_identity"]:
        raise ValueError("The MD input identity map differs from the parent complex")
    prepared = prepare_complex(options, work / "replay")
    if summary["validation"] != prepared.summary["validation"] or not np.array_equal(
        before, prepared.positions_nm
    ):
        raise ValueError("Prepared MD positions differ from restored parent coordinates")
    if {str(k): v for k, v in prepared.ligand_atom_mapping.items()} != mapping[
        "ligand_atom_mapping"
    ]:
        raise ValueError("Recomputed ligand atom mapping differs from MD")
    if prepared.structure.manifest().model_dump(mode="json") != mapping["prepared_identity"]:
        raise ValueError("Mismatch in the prepared topology's molecular identities")
    if {str(i): v for i, v in prepared.component_kinds.items()} != summary["component_kinds"]:
        raise ValueError("Component roles changed during minimization")
    regions = select_regions(prepared, options)
    if json.loads(canonical_json(regions.record(prepared))) != data["regions"]:
        raise ValueError(
            "MD mobility, restraint or pocket assignments do not match the reviewed region settings"
        )
    if not np.array_equal(before[regions.fixed_indices], final[regions.fixed_indices]):
        raise ValueError("Fixed atoms moved during minimization")
    if (
        report["convergence"]["fixed_atom_count"] != len(regions.fixed_indices)
        or report["convergence"]["mobile_atom_count"] != len(regions.mobile_indices)
        or displacement_metrics(prepared, regions, final) != report["displacement"]
        or quality_flags(report, options, count) != report["quality_flags"]
    ):
        raise ValueError("MD diagnostics do not match the supplied coordinate changes")
    _verify_snapshots(prepared, regions, options, final, report)
    return prepared, inputs, regions, final, lineage


def _verify_export(prepared, final, model, decisions, projection, files, work):
    """Recreate MD's complete export. Subsets and re-derived states never replace the parent."""
    from cadd_md.minimize.outputs import export_structures

    expected = export_structures(prepared, final, work / "export")
    if file_sha256(files["complex"]) != file_sha256(expected["minimized_complex"]) or file_sha256(
        files["ligand"]
    ) != file_sha256(expected["minimized_ligand"]):
        raise ValueError("Exported structures differ from the full-precision minimized coordinates")
    for role in ("output_mapping", "protein_states", "protein_links"):
        if read_json(files[role]) != read_json(expected[role]):
            raise ValueError(f"Replayed MD {role} differs from supplied evidence")
    md.verify_pair(
        model,
        decisions,
        projection,
        files["complex"],
        files["protein_states"],
        files["protein_links"],
    )


def _transfer(model, graph, projection, prepared, inputs, regions, final, export_map, lineage):
    """Apply only allowed full-precision deltas; account for simulation-only water H."""
    sites = model.atoms
    by_serial = {serial: uid for uid, serial in projection.serials.items()}
    initial = {uid: a.xyz for uid, a in sites.items()}
    mapped = {}
    auxiliaries = []
    neighbors = {}
    for a, b, _ in prepared.structure.bonds:
        neighbors.setdefault(a, []).append(b)
        neighbors.setdefault(b, []).append(a)

    def site_id(index):
        source = prepared.input_atom_indices[index]
        return by_serial[inputs.structure.atoms[source].serial] if source is not None else None

    for i, atom in enumerate(prepared.structure.atoms):
        uid = site_id(i)
        row = {
            "prepared_index": i,
            "input_index": prepared.input_atom_indices[i],
            "output_serial": export_map[str(i)],
            "mobility": regions.mobility[i],
            "region": regions.atom_regions[i],
        }
        if uid is None:
            ri = atom.identity.residue_index
            heavy = [
                j
                for j in neighbors.get(i, [])
                if prepared.structure.atoms[j].identity.element != "H"
            ]
            if (
                prepared.component_kinds[ri] != "water"
                or atom.identity.element != "H"
                or len(heavy) != 1
                or prepared.structure.atoms[heavy[0]].identity.residue_index != ri
                or prepared.structure.atoms[heavy[0]].identity.element != "O"
                or not site_id(heavy[0])
            ):
                raise ValueError("Unaccounted additional site in the MD topology")
            auxiliaries.append(
                {**row, "water_oxygen": site_id(heavy[0]), "atom": atom.identity.name}
            )
            continue
        if uid in mapped or sites[uid].element != atom.identity.element:
            raise ValueError("Duplicate or altered site in MD mapping")
        index = prepared.ligand_atom_mapping.get(i)
        if graph["atom_map"].get(uid) != (lineage[index] if index is not None else None):
            raise ValueError("MD changed the reviewed correspondence to the ligand graph")
        mapped[uid] = row
        if row["mobility"] != "fixed":
            delta = 10 * (final[i] - prepared.positions_nm[i])
            sites[uid].xyz = tuple(float(x + d) for x, d in zip(initial[uid], delta, strict=True))
    report = displacement(model, initial, mapped, graph["residue"])
    return report, auxiliaries


def _update_pose(model, graph, template: Path, output: Path):
    from cadd_md.ligand_chemistry import validate_ligand_stereochemistry
    from rdkit import Chem

    mol = Chem.SDMolSupplier(str(template), removeHs=False)[0]
    conformation = mol.GetConformer()
    for a in model.by_id[graph["residue"]].sites:
        conformation.SetAtomPosition(graph["atom_map"][a.uid], a.xyz)
    validate_ligand_stereochemistry(mol)
    with Chem.SDWriter(str(output)) as writer:
        writer.write(mol)
    graph["sdf_sha256"] = file_sha256(output)


def _reviewed_flags(config, diagnostics, moves):
    """Translate MD's reported worst heavy-atom contacts to persistent identities."""
    sites = {row["prepared_index"]: row["site"] for row in moves["sites"]}
    fields = {
        "residual_nonbonded_clashes": "worst_nonbonded_clashes",
        "residual_one_four_overlaps": "worst_one_four_overlaps",
    }
    reviews = []
    for flag in diagnostics["quality_flags"]:
        code = flag["code"]
        row = {**flag, "rationale": config.reviewed_flags[code]}
        if code in fields:
            row["allowed_vdw_overlap_angstrom"] = diagnostics["quality_thresholds"][
                "allowed_vdw_overlap_angstrom"
            ]
            row["worst_contacts"] = [
                {**pair, "sites": [sites[i] for i in pair["atom_indices"]]}
                for pair in diagnostics["final"]["geometry"][fields[code]]
            ]
        reviews.append(row)
    return reviews


def apply(parent: Bundle, verified, config: AdoptConfig, paths: dict[str, Path], work: Path):
    """Rebuild a refinement from the original verified parent and immutable evidence."""
    model, plan, decisions, graph, _ = verified
    if parent.manifest.purpose not in {"canonical", "md"} or "refinement_parent" in parent.paths:
        raise ReviewRequired("Select a canonical or MD parent without a prior refinement")
    if (
        not graph
        or graph["sdf_only_hydrogens"]
        or not {"complex", "complex_protein_states", "complex_protein_links", "ligand_atom_map"}
        <= parent.paths.keys()
    ):
        raise ReviewRequired(
            "Adoption requires a complete mapped ligand and the verified MD state/link pair"
        )
    unsupported = [
        r.uid
        for r in model.residues
        if r.kind not in {"protein", "water", "cap"}
        and r.uid != graph["residue"]
        and r.uid not in model.metadata.get("cofactors", {})
    ]
    if unsupported:
        raise ReviewRequired(
            f"Adoption needs dedicated component or metal parameters for {unsupported}"
        )
    files = {role: paths["minimize_" + role] for role in MINIMIZATION_INPUTS}
    data = _evidence(files, parent, config)
    projection = project(md.legacy_model(model, decisions))
    prepared, inputs, regions, final, lineage = _recreate(
        config, model, graph, parent, data, files, work
    )
    connectivity = simulation.audit_refinement(
        model,
        projection,
        graph["residue"],
        prepared.topology,
        [
            inputs.structure.atoms[i].serial if i is not None else None
            for i in prepared.input_atom_indices
        ],
    )
    _verify_export(prepared, final, model, decisions, projection, files, work)
    moves, auxiliaries = _transfer(
        model,
        graph,
        projection,
        prepared,
        inputs,
        regions,
        final,
        data["output_mapping"]["prepared_to_pdb_serial"],
        lineage,
    )
    updated = work / "reference.sdf"
    _update_pose(model, graph, parent.paths["reference_ligand"], updated)
    event = {
        "operation": "md/minimize",
        "parent_sha256": parent.sha256,
        "mode": config.mode,
        "job_id": data["result_record"]["job_id"],
        "coordinate_changes_sha256": digest(canonical_json(moves)),
    }
    if config.reviewed_flags:
        event["quality_review"] = _reviewed_flags(config, data["diagnostics"], moves)
    model.history.append(event)
    report = {
        **event,
        "schema_version": 1,
        "connectivity": connectivity,
        "convergence": data["diagnostics"]["convergence"],
        "physical_model": data["preparation_summary"]["physical_model"],
        "retained_water_model": data["preparation_summary"]["retained_water_model"],
        "simulation_only_water_hydrogens": auxiliaries,
        "transfer": "Parent coordinates plus allowed MD displacement in angstrom. Fixed sites retain parent precision.",
        "reviewed_flags": config.reviewed_flags,
    }
    return model, plan, decisions, graph, updated, moves, report


def verify_refinement(bundle: Bundle, model, plan):
    """Replay an archived adoption and any later water edits without trusting paths."""
    from .integrity import verify
    from .package import EVIDENCE, REPAIR, ROTATION
    from .runtime import input_digests

    paths = bundle.paths
    if "refinement_parent" not in paths:
        raise ValueError("Missing archived refinement evidence")
    index = next(i for i, s in enumerate(plan["steps"]) if s["tool"] == "structure/adopt")
    step = plan["steps"][index]
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        parent = unpack(paths["refinement_parent"], work / "parent", step["files"]["bundle"])
        if "refinement_parent" in parent.paths or any(
            s["tool"] == "structure/adopt"
            for s in read_json(parent.paths["configuration"])["steps"]
        ):
            raise ValueError("Nested refinements are unsupported")
        state = verify(parent)
        if plan != {**state[1], "steps": state[1]["steps"] + plan["steps"][index:]}:
            raise ValueError("Refinement parent history has been changed")
        for role in EVIDENCE | REPAIR | ROTATION | {"protonation_states"}:
            if parent.manifest.files.get(role) != bundle.manifest.files.get(role):
                raise ValueError(f"Refinement changed inherited evidence: {role}")
        config = AdoptConfig(
            bundle=paths["refinement_parent"],
            **step["settings"],
            **{
                field: paths["minimize_" + role] for role, (field, _) in MINIMIZATION_INPUTS.items()
            },
        )
        if input_digests(config) != step["files"] or (
            config.expected_sha256 and parent.sha256 != config.expected_sha256
        ):
            raise ValueError("MD refinement files disagree with the reviewed plan")
        replay, _, _, graph, pose, moves, report = apply(parent, state, config, paths, work)
        components = Output(work / "updated")
        cofactors.refine(replay, parent.paths, components, moves)
        if cofactors.roles(paths) != cofactors.roles(parent.paths):
            raise ValueError("Refinement changed the cofactor inventory")
        for key in cofactors.roles(paths):
            expected = components.paths.get(key, parent.paths[key])
            if (
                file_sha256(expected) != file_sha256(paths[key])
                or bundle.manifest.files[key].path != parent.manifest.files[key].path
            ):
                raise ValueError(f"Refinement does not reproduce the cofactor evidence at {key}")
        archived = read_json(paths["refinement_report"])
        if "connectivity" not in archived:
            # Earlier v1 reports lack the summary. Replay still checks every bond.
            report.pop("connectivity")
        if (
            graph != read_json(paths["ligand_graph"])
            or file_sha256(pose) != file_sha256(paths["reference_ligand"])
            or canonical_json(moves) != canonical_json(read_json(paths["displacement_report"]))
            or report != archived
        ):
            raise ValueError(
                "Archived refinement report, ligand or displacement differs from replay"
            )
        from .integrity import _replay_derivatives

        _replay_derivatives(replay, plan["steps"][index + 1 :], graph["residue"])
        if replay.model_dump(mode="json") != model.model_dump(mode="json"):
            raise ValueError(
                "Model differs from replayed MD changes and subsequent water decisions"
            )
        return plan["steps"][0]["settings"]
