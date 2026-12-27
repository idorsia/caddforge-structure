"""Consumer-specific input checks without re-preparing the reviewed model."""

from __future__ import annotations

import importlib.metadata
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from . import cofactors, consumer, md, openmm_data, pdbqt, simulation
from .config import HandoffConfig
from .integrity import check_molecule, verify
from .package import read_json, unpack
from .runtime import Output, ReviewRequired, StructureWorkflow


def _copy(out, source, role, name):
    dest = out.file(role, name)
    copy_verified(source, dest)
    return dest


def _unidock(config, bundle, model, decisions, graph, out, work):
    from cadd_docking.unidock.workflow import UniDockConfig, UniDockWorkflow

    paths = bundle.paths
    overrides = {}
    for label, values in (("center", config.box_center), ("size", config.box_size)):
        if values:
            overrides.update({label + "_" + key: v for key, v in zip("xyz", values, strict=True)})
    cfg = UniDockConfig(
        receptor_path=paths["receptor"],
        ligand_path=paths["reference_ligand"],
        reference_ligand_path=paths["reference_ligand"],
        **overrides,
    )
    workflow = UniDockWorkflow(cfg)
    center = workflow._resolve_center()
    size = [cfg.size_x, cfg.size_y, cfg.size_z]
    if not all(math.isfinite(v) for v in center):
        raise ValueError("Invalid docking centre")
    if any(
        any(abs(x - c) > s / 2 for x, c, s in zip(a.xyz, center, size, strict=True))
        for a in model.by_id[graph["residue"]].sites
        if not a.hydrogen
    ):
        raise ReviewRequired(
            "Reference ligand heavy atoms extend outside the requested docking box"
        )
    path = config.converted_receptor
    origin = "provided"
    projection = read_json(paths["projections"])["receptor"]
    receptor_model = md.legacy_model(model, decisions)
    conversion = {}
    if config.receptor_converter == "meeko":
        from .meeko_receptor import convert

        origin = "meeko"
        path, conversion["meeko"] = convert(
            paths["receptor"], receptor_model, projection, config.receptor_net_charge, work
        )
    elif path is None:
        # Delegate the conversion to the installed consumer. Only the resulting
        # PDBQT is passed on, bypassing a second proteinprep call.
        origin = "docking/unidock"
        path = workflow._prepare_receptor_if_needed(work, work / "stdout.log", work / "stderr.log")
    audit = pdbqt.compare(receptor_model, projection, path, config.receptor_net_charge)
    receptor = _copy(out, path, "receptor", "receptor.pdbqt")
    consumer = UniDockWorkflow(cfg.model_copy(update={"receptor_path": receptor}))
    if (
        consumer._prepare_receptor_if_needed(work, work / "stdout.log", work / "stderr.log")
        != receptor.resolve()
    ):
        raise ValueError("Installed UniDock consumer would repeat receptor conversion")
    return {
        "converter": origin,
        **conversion,
        "effective_receptor": audit,
        "box": {"center_angstrom": center, "size_angstrom": size},
        "scope": "Rigid UniDock receptor input and reference box. Docking has not run.",
    }


def _minimize(bundle, model, graph, out, work):
    from cadd_md.minimize.config import MinimizeConfig
    from cadd_md.minimize.inputs import read_inputs
    from cadd_md.minimize.preparation import _protein_records

    p = bundle.paths
    specs, reviewed = cofactors.md_specs(p, work / "cofactors")
    cfg = MinimizeConfig(
        complex_pdb_path=p["complex"],
        ligand_path=p["reference_ligand"],
        ligand_atom_map_path=p["ligand_atom_map"],
        lig_resname=model.by_id[graph["residue"]].name,
        protein_states_path=p["complex_protein_states"],
        protein_links_path=p["complex_protein_links"],
        ligand_net_charge=graph["formal_charge"],
        cofactors=specs,
    )
    inputs = read_inputs(cfg, work / "inputs")
    cofactors.check_md_inputs(inputs, reviewed, graph, p, work / "inputs")
    _protein_records(cfg, inputs)
    cofactors.publish_md(out, specs)
    return {
        "lig_resname": cfg.lig_resname,
        "ligand_net_charge": cfg.ligand_net_charge,
        "cofactor_indices": {record["residue"]: i for i, record in reviewed.items()},
        "scope": "MD complex, component and state/link inputs. Parameterization and energies remain untested.",
    }


def _openbpmd(model, graph, out, work):
    """Bind OpenBPMD's coordinate-based ligand reader to the reviewed serial map."""
    from cadd_md.ligand_chemistry import validate_ligand
    from cadd_md.openbpmd.input_policy import validate_system_input
    from cadd_md.openbpmd.workflow import OpenBPMDConfig
    from cadd_md.protein_links import validate_protein_links
    from cadd_md.protein_states import validate_heavy_inventory
    from cadd_md.structure_contract import read_pdb

    detail = {
        "lig_resname": model.by_id[graph["residue"]].name,
        "ligand_net_charge": graph["formal_charge"],
    }
    cfg = OpenBPMDConfig(**consumer.settings("md/openbpmd", detail, out.paths))
    source = read_pdb(cfg.complex_pdb_path)
    parts = validate_system_input(
        source,
        kind=cfg.input_system_kind,
        manifest_path=cfg.structure_manifest_path,
        ligand_resname=cfg.lig_resname,
        require_ligand=True,
    )
    if (
        parts.water_atoms
        or parts.pocket is not None
        or cfg.input_system_kind != "dry"
        or cfg.openbpmd_script_path is not None
        or cfg.hydrogen_policy != "preserve"
    ):
        raise ReviewRequired(
            "Only the native dry OpenBPMD reader with reviewed hydrogens is supported"
        )
    states, links = md._load_records(cfg.protein_states_path, cfg.protein_links_path)
    if states.output_sha256 != source.source_sha256:
        raise ReviewRequired("OpenBPMD input and protein state record disagree")
    validate_heavy_inventory(source, states)
    validate_protein_links(source, links)
    molecule, binding = validate_ligand(
        cfg.ligand_path,
        asserted_charge=cfg.ligand_net_charge,
        complex_structure=source,
        ligand_resname=cfg.lig_resname,
        report_path=work / "ligand_input.json",
    )
    check_molecule(model, graph, molecule)
    serial_map = read_json(out.paths["ligand_atom_map"])
    expected = {
        row["complex_atom_serial"]: row["template_atom_index"] for row in serial_map["atom_pairs"]
    }
    resolved = {source.atoms[i].serial: j for i, j in binding.complex_atom_mapping.items()}
    if (
        binding.source_sha256 != graph["sdf_sha256"]
        or source.source_sha256 != serial_map["complex_sha256"]
        or set(binding.complex_atom_mapping) != set(parts.ligand_atoms)
        or len(resolved) != molecule.GetNumAtoms()
        or resolved != expected
    ):
        raise ReviewRequired("OpenBPMD changed the reviewed ligand correspondence")
    pose = molecule.GetConformer()
    maximum = max(
        math.dist(source.atoms[i].xyz, pose.GetAtomPosition(j))
        for i, j in binding.complex_atom_mapping.items()
    )
    if not math.isfinite(maximum) or maximum > binding.coordinate_tolerance_angstrom:
        raise ReviewRequired("OpenBPMD changed the reviewed ligand frame")
    return {
        **detail,
        "input_system_kind": cfg.input_system_kind,
        "hydrogen_policy": cfg.hydrogen_policy,
        "protein_atoms": len(parts.protein_atoms),
        "ligand_atoms": len(parts.ligand_atoms),
        "maximum_ligand_residual_angstrom": maximum,
        "scope": "Native dry OpenBPMD complex and pose binding. Keep the supplied state and link files, preserve hydrogens and leave the custom script empty. MD parameterization and metadynamics remain untested.",
    }


def _abfe(bundle, model, decisions, graph, out):
    from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow
    from openmm import app

    paths = bundle.paths
    cfg = OpenfeAbfeConfig(
        protein_pdb=paths["receptor"],
        ligand_sdf=paths["reference_ligand"],
        fix_protein_pdb=False,
        require_neutral_ligand=True,
        run_quickrun=False,
    )
    workflow = OpenfeAbfeWorkflow(cfg)
    mol = workflow._load_ligands()[0]
    workflow._ensure_neutral(mol)
    check_molecule(model, graph, mol)
    if workflow._formal_charge(mol) != graph["formal_charge"]:
        raise ValueError("The ABFE ligand reader changed the formal charge")
    forcefields = workflow._protein_validation_forcefields(cfg)
    resources = openmm_data.inventory(forcefields)
    workflow._validate_protein_pdb(cfg.protein_pdb, forcefields)
    topology = simulation.audit(
        app.PDBFile(str(cfg.protein_pdb)),
        md.legacy_model(model, decisions),
        read_json(paths["projections"])["receptor"],
        forcefields,
    )
    _copy(out, paths["receptor"], "receptor", "receptor.pdb")
    return {
        "force_fields": forcefields,
        "openmm_data": resources,
        "topology": topology,
        "transformation_name": consumer.abfe_component_name(mol),
        "fix_protein_pdb": False,
        "require_neutral_ligand": True,
        "scope": "CADDForge ABFE ligand and OpenMM receptor preflight. No OpenFE endpoint or network was constructed.",
    }


class HandoffWorkflow(StructureWorkflow):
    tool_name = "handoff"

    def execute(self, config: HandoffConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            work = Path(tmp)
            bundle = unpack(config.bundle, work / "parent", config.expected_sha256)
            model, _, decisions, graph, quality = verify(bundle)
            purpose = config.consumer.split("/")[0]
            if purpose != bundle.manifest.purpose:
                raise ReviewRequired(f"Create an explicit {purpose} derivative before this handoff")
            projection = consumer.projection_for(purpose, config.consumer, graph)
            paths = bundle.paths
            reasons = consumer.requirements(purpose, model, graph, paths, quality)[config.consumer]
            if reasons:
                raise ReviewRequired(" ".join(reasons), issues=quality["issues"])
            report_stage("handoff", summary=f"Verifying the {config.consumer} input contract")
            if graph:
                _copy(out, paths["reference_ligand"], "reference_ligand", "reference.sdf")
            if purpose != "docking":
                for name in ("protein_states", "protein_links"):
                    _copy(
                        out, paths[projection + "_" + name], name, projection + "." + name + ".json"
                    )
            if purpose == "md":
                _copy(out, paths[projection], projection, projection + ".pdb")
                if graph:
                    _copy(out, paths["ligand_atom_map"], "ligand_atom_map", "ligand_map.json")
            if config.consumer == "docking/unidock":
                detail = _unidock(config, bundle, model, decisions, graph, out, work)
            elif config.consumer == "md/minimize":
                detail = _minimize(bundle, model, graph, out, work)
            elif config.consumer == "md/plain-md":
                detail = simulation.plain_inputs(bundle, model, decisions, graph)
            elif config.consumer == "md/gamd":
                from .gamd import build

                detail = build(config.gamd, bundle, model, decisions, graph, out, work)
            elif config.consumer == "md/openbpmd":
                detail = _openbpmd(model, graph, out, work)
            elif config.consumer in consumer.RBFE_READERS:
                from .rbfe import preflight

                _copy(out, paths["receptor"], "receptor", "receptor.pdb")
                detail = preflight(config, bundle, model, decisions, graph, out, work)
            else:
                detail = _abfe(bundle, model, decisions, graph, out)
            out.json(
                "consumer_config",
                "consumer.json",
                consumer.settings(
                    config.consumer,
                    detail,
                    {key: path.relative_to(out.root) for key, path in out.paths.items()},
                ),
            )
            software = {}
            for name in (
                "caddforge-structure",
                "caddforge-md",
                "caddforge-docking",
                "caddforge-fep",
                "caddforge-unidock-tools",
                "unidock-tools",
                "rdkit",
                "pdb4amber",
                "parmed",
                "openmm",
                "openff-toolkit",
                "openmmforcefields",
                "openfe",
                "gufe",
            ):
                try:
                    software[name] = importlib.metadata.version(name)
                except importlib.metadata.PackageNotFoundError:
                    pass
            out.json(
                "handoff_report",
                "handoff.json",
                {
                    "schema_version": 1,
                    "consumer": config.consumer,
                    "source_package_sha256": bundle.sha256,
                    "microstate_sha256": bundle.manifest.microstate_sha256,
                    "projection": projection,
                    "projection_sha256": bundle.manifest.files[projection].sha256,
                    "input_checks": "passed",
                    "calculation": "untested",
                    "frame": bundle.manifest.frame,
                    "retained_waters": [r.uid for r in model.residues if r.kind == "water"],
                    "excluded_waters": sorted(model.removed_waters),
                    "software": software,
                    "artifacts": {k: file_sha256(v) for k, v in out.paths.items()},
                    **detail,
                },
            )
            out.metrics.update(
                consumer=config.consumer,
                input_checks="passed",
                calculation="untested",
                waters=sum(r.kind == "water" for r in model.residues),
            )
