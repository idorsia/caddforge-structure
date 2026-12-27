"""Real consumer readers, plus deterministic conversion corruption cases."""

import shutil
from pathlib import Path

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import DeriveConfig, HandoffConfig, PrepareConfig
from cadd_structure.preparation.formats import project
from cadd_structure.preparation.handoff import HandoffWorkflow
from cadd_structure.preparation.model import Model, load_model
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.pdbqt import compare
from cadd_structure.preparation.runtime import ReviewRequired

EXAMPLES = Path(__file__).parents[1] / "examples"


def relocated(result, config_type, destination, monkeypatch):
    """Parse a portable input draft after copying the published directory."""
    shutil.copytree(result.root, destination)
    with monkeypatch.context() as env:
        env.chdir(destination)
        assert str(result.root) not in Path("consumer.json").read_text()
        return config_type.model_validate(read_json(Path("consumer.json")))


def test_pdbqt_requires_the_selected_waters_and_every_site(tmp_path, pdb):
    model = load_model(pdb)
    p = project(model)
    path = tmp_path / "input.pdbqt"
    lines = [
        line[:66] + "    " + f"{0.0:6.3f} " + line[76:78].strip()
        for line in p.data.decode().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]

    def check(rows, charge=0):
        path.write_text("\n".join(rows) + "\n")
        return compare(model, p.record(), path, charge)

    assert len(check(lines)["retained_waters"]) == 4
    with pytest.raises(ReviewRequired, match="water"):
        check(lines[:-1])
    with pytest.raises(ReviewRequired, match="lost sites"):
        check(lines[1:])
    with pytest.raises(ReviewRequired, match="charge"):
        check(lines, 1)
    with pytest.raises(ValueError, match="serial"):
        check(lines + lines[:1])
    changed = lines[0][:30] + "   0.002" + lines[0][38:]
    with pytest.raises(ReviewRequired, match="moved"):
        check([changed] + lines[1:])
    with pytest.raises(ReviewRequired, match="element"):
        check([lines[0][:77] + "C"] + lines[1:])
    with pytest.raises(ValueError, match="nonfinite"):
        check([lines[0][:70] + "   nan N"] + lines[1:])
    with pytest.raises(ValueError, match="rigid"):
        check(["ROOT"] + lines)


@pytest.fixture
def parent(execute):
    return _alcohol_parent(execute, "ethanol")


def _alcohol_parent(execute, name):
    pytest.importorskip("openmm")
    pytest.importorskip("cadd_md")
    return execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=EXAMPLES / f"peptide-{name}.pdb",
            source_kind="modelled",
            selection={"reference_ligand": "B:1"},
            ligand_sdf=EXAMPLES / f"{name}.sdf",
            sdf_mode="same_frame",
            hydrogen_placement="md",
            termini_policy="charged",
            complete_waters=True,
        ),
    )


def derivative(parent, execute, purpose, *, dry=False):
    decisions = (
        [{"water_id": "C:1", "action": "remove", "reason": "dry derivative contract fixture"}]
        if dry
        else []
    )
    return execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=parent.paths["prepared_package"], purpose=purpose, water_decisions=decisions
        ),
    )


def test_hydrated_receptor_is_portable_and_waters_can_be_restored(parent, execute):
    from cadd_structure.preparation.openmm_data import verify

    repair = read_json(parent.paths["repair_report"])
    verify(repair["openmm_data"], repair["force_fields"])
    assert "amber14/protein.ff14SB.xml" in repair["openmm_data"]["files"]
    model = Model.model_validate(read_json(parent.paths["model"]))
    water = model.by_id["C:1"]
    assert [a.origin for a in water.sites] == ["source", "hydrogen", "hydrogen"]
    assert water.by_name["O"].xyz == (9.0, -4.0, 4.0)
    child = derivative(parent, execute, "docking", dry=True)
    requirements = read_json(child.paths["consumer_requirements"])
    assert requirements["readers"]["docking/unidock"] == {"status": "untested", "reasons": []}
    restored = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=child.paths["prepared_package"],
            purpose="docking",
            water_decisions=[
                {"water_id": "C:1", "action": "restore", "reason": "restore full component"}
            ],
        ),
    )
    replay = Model.model_validate(read_json(restored.paths["model"]))
    assert replay.by_id["C:1"] == water
    assert replay.links == model.links
    assert restored.paths["receptor"].read_bytes() == parent.paths["receptor"].read_bytes()


def test_md_and_abfe_consumer_preflight(parent, execute, tmp_path, monkeypatch):
    pytest.importorskip("cadd_fep")
    from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig
    from cadd_md.minimize.config import MinimizeConfig

    for consumer in ("md/minimize", "fep/openfe-abfe"):
        purpose = consumer.split("/")[0]
        derived = derivative(parent, execute, purpose)
        result = execute(
            HandoffWorkflow,
            HandoffConfig(bundle=derived.paths["prepared_package"], consumer=consumer),
        )
        report = read_json(result.paths["handoff_report"])
        assert report["input_checks"] == "passed" and report["calculation"] == "untested"
        assert report["retained_waters"] == ["C:1"]
        role = "complex" if purpose == "md" else "receptor"
        assert file_sha256(result.paths[role]) == report["projection_sha256"]
        assert file_sha256(result.paths["protein_states"]) == file_sha256(
            derived.paths[role + "_protein_states"]
        )
        if purpose == "fep":
            assert report["openmm_data"]["force_fields"] == report["force_fields"]
            assert not report["fix_protein_pdb"] and report["require_neutral_ligand"]
            assert report["transformation_name"] == "Ethanol"
            draft = relocated(result, OpenfeAbfeConfig, tmp_path / "abfe-cli", monkeypatch)
            assert not draft.fix_protein_pdb and not draft.run_quickrun
            assert draft.require_neutral_ligand
        else:
            assert report["lig_resname"] == "LIG" and report["ligand_net_charge"] == 0
            draft = relocated(result, MinimizeConfig, tmp_path / "minimize-cli", monkeypatch)
            assert (
                draft.protein_states_path
                and draft.protein_links_path
                and draft.ligand_atom_map_path
            )
    with pytest.raises(ReviewRequired, match="derivative"):
        execute(
            HandoffWorkflow,
            HandoffConfig(bundle=parent.paths["prepared_package"], consumer="md/minimize"),
        )


@pytest.mark.external
def test_existing_unidock_converter_cannot_silently_delete_water(parent, execute):
    pytest.importorskip("cadd_docking")
    if not shutil.which("unidocktools") or not shutil.which("pdb4amber"):
        pytest.skip("Requires the real CADDForge UniDockTools converter")
    initial = file_sha256(parent.paths["prepared_package"])
    wet = derivative(parent, execute, "docking")
    dry = derivative(parent, execute, "docking", dry=True)

    def handoff(package, **kwargs):
        return execute(
            HandoffWorkflow,
            HandoffConfig(
                bundle=package.paths["prepared_package"],
                consumer="docking/unidock",
                receptor_net_charge=0,
                **kwargs,
            ),
        )

    converted = handoff(dry)
    audit = read_json(converted.paths["handoff_report"])
    assert audit["excluded_waters"] == ["C:1"]
    assert audit["effective_receptor"]["atom_count"] == 33
    assert converted.paths["receptor"].suffix == ".pdbqt"
    with pytest.raises(ReviewRequired, match="water"):
        handoff(wet, converted_receptor=converted.paths["receptor"])
    assert file_sha256(parent.paths["prepared_package"]) == initial
    assert wet.metrics["waters"] == 1
    with pytest.raises(ReviewRequired, match="outside"):
        handoff(dry, box_center=(100.0, 100.0, 100.0))


def test_meeko_converter_is_explicit_and_docking_only(tmp_path):
    (tmp_path / "source.zip").write_bytes(b"unused")
    (tmp_path / "receptor.pdbqt").write_bytes(b"unused")
    opts = {"bundle": tmp_path / "source.zip", "receptor_converter": "meeko"}
    with pytest.raises(ValueError, match="UniDock"):
        HandoffConfig(consumer="md/minimize", **opts)
    with pytest.raises(ValueError, match="supplied PDBQT"):
        HandoffConfig(
            consumer="docking/unidock",
            converted_receptor=tmp_path / "receptor.pdbqt",
            receptor_net_charge=0,
            **opts,
        )


@pytest.mark.external
def test_meeko_hydrated_receptor_has_full_graph(
    parent, execute, meeko_worker, monkeypatch, tmp_path
):
    pytest.importorskip("cadd_docking")
    from copy import deepcopy

    from cadd_structure.preparation import meeko_receptor

    wet = derivative(parent, execute, "docking")
    opts = {
        "bundle": wet.paths["prepared_package"],
        "consumer": "docking/unidock",
        "receptor_net_charge": 0,
        "receptor_converter": "meeko",
    }
    # Keep genuine worker output for adversarial replay without rerunning
    # the external conversion for every one-field corruption.
    real_worker = meeko_receptor._worker
    saved = {}

    def capture(source, work):
        output, info = real_worker(source, work)
        saved["text"] = output.read_bytes()
        saved["evidence"] = info
        return output, info

    monkeypatch.setattr(meeko_receptor, "_worker", capture)
    checked = execute(HandoffWorkflow, HandoffConfig(**opts))
    report = read_json(checked.paths["handoff_report"])
    assert report["converter"] == "meeko" and report["retained_waters"] == ["C:1"]
    from cadd_docking.unidock.workflow import UniDockConfig

    recipe = relocated(checked, UniDockConfig, tmp_path / "unidock-cli", monkeypatch)
    assert not recipe.run_ligandprep and recipe.receptor_path.suffix == ".pdbqt"
    assert [recipe.center_x, recipe.center_y, recipe.center_z] == report["box"]["center_angstrom"]
    assert report["meeko"]["templates"]["C:1"] == {"template": "HOH", "formal_charge": 0}
    assert report["meeko"]["merged_hydrogens"] is False
    assert "amber14/protein.ff14SB.xml" in report["meeko"]["openmm_data"]["files"]
    assert report["effective_receptor"]["atom_count"] == 36
    assert report["effective_receptor"]["partial_charge_sum"] == pytest.approx(0, abs=0.005)
    assert checked.paths["receptor"].read_bytes() == saved["text"]

    def fake(source, work):
        output = tmp_path / "replay.pdbqt"
        output.write_bytes(saved["text"])
        return output, replay

    monkeypatch.setattr(meeko_receptor, "_worker", fake)
    replay = deepcopy(saved["evidence"])
    with pytest.raises(ReviewRequired, match="charge"):
        execute(HandoffWorkflow, HandoffConfig(**{**opts, "receptor_net_charge": 1}))
    replay["bonds"].pop()
    with pytest.raises(ReviewRequired, match="connectivity"):
        execute(HandoffWorkflow, HandoffConfig(**opts))
    replay = deepcopy(saved["evidence"])
    replay["atoms"]["1"]["template"] = "LYS"
    with pytest.raises(ReviewRequired, match="templates or state"):
        execute(HandoffWorkflow, HandoffConfig(**opts))
    replay = deepcopy(saved["evidence"])
    replay["atoms"]["1"]["charge"] += 0.1
    replay["atoms"]["2"]["charge"] -= 0.1
    with pytest.raises(ReviewRequired, match="typed site"):
        execute(HandoffWorkflow, HandoffConfig(**opts))
    replay = deepcopy(saved["evidence"])
    replay["atoms"]["1"]["type"] = "NA"
    with pytest.raises(ReviewRequired, match="typed site"):
        execute(HandoffWorkflow, HandoffConfig(**opts))


def test_simulation_reader_checks_every_site_and_bond(parent):
    from openmm import app, unit

    from cadd_structure.preparation import md, simulation

    model = Model.model_validate(read_json(parent.paths["model"]))
    model = md.legacy_model(model, read_json(parent.paths["protonation_states"]))
    projection = read_json(parent.paths["projections"])["complex"]
    reader = app.PDBFile(str(parent.paths["complex"]))

    def check():
        return simulation.audit(
            reader, model, projection, ["amber14/protein.ff14SB.xml", "amber14/tip3p.xml"], "B:1"
        )

    checked = check()
    assert checked["receptor_templates"]["C:1"] == "HOH"
    assert len(checked["atom_indices"]) == len(model.atoms)
    assert set(checked["water_oxygen_indices"]) == {"C:1"}
    assert set(checked["atom_indices"].values()) == set(range(len(model.atoms)))
    oxygen = checked["water_oxygen_indices"]["C:1"]
    original = reader.positions[oxygen]
    reader.positions[oxygen] = reader.positions[oxygen] + unit.Quantity(
        (0, 0, 0.002), unit.nanometer
    )
    with pytest.raises(ReviewRequired, match="coordinate"):
        check()
    reader.positions[oxygen] = original
    a, b = [
        a for a in reader.topology.atoms() if a.residue.name == "LIG" and a.name in {"C1", "O3"}
    ]
    reader.topology.addBond(a, b)
    with pytest.raises(ReviewRequired, match="connectivity"):
        check()


@pytest.mark.parametrize("complex_model", [True, False])
def test_plain_md_preserved_input_pair_and_optional_pose(
    complex_model, execute, tmp_path, monkeypatch
):
    pytest.importorskip("cadd_md")
    pytest.importorskip("openmmforcefields")
    pytest.importorskip("openff.toolkit")
    opts = (
        {
            "selection": {"reference_ligand": "B:1"},
            "ligand_sdf": EXAMPLES / "ethanol.sdf",
            "sdf_mode": "same_frame",
        }
        if complex_model
        else {"selection": {"exclude": {"B:1": "apo control"}}}
    )
    source = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=EXAMPLES / "peptide-ethanol.pdb",
            source_kind="modelled",
            **opts,
            hydrogen_placement="md",
            termini_policy="charged",
            complete_waters=True,
        ),
    )
    child = derivative(source, execute, "md")
    options = {"bundle": child.paths["prepared_package"]}
    from importlib.metadata import version

    from cadd_md.plain_md.workflow import PlainMDConfig

    if (
        complex_model
        and version("caddforge-md") in {"0.15.0", "0.16.0"}
        and version("openmmforcefields") == "0.16.0"
    ):
        with pytest.raises(ReviewRequired, match="SMIRNOFF"):
            execute(HandoffWorkflow, HandoffConfig(**options, consumer="md/plain-md"))
        return
    checked = execute(HandoffWorkflow, HandoffConfig(**options, consumer="md/plain-md"))
    recipe = relocated(checked, PlainMDConfig, tmp_path / "plain-cli", monkeypatch)
    assert bool(recipe.molecule_sdf_paths) == complex_model
    assert recipe.protein_links_path and recipe.protein_states_path
    report = read_json(checked.paths["handoff_report"])
    assert report["input_checks"] == "passed" and report["calculation"] == "untested"
    assert report["system_preparation_mode"] == "solvate"
    assert report["openmm_data"]["force_fields"] == report["force_fields"]
    assert report["reference_residue"] == ("B:1" if complex_model else None)
    assert len(report["topology"]["atom_indices"]) == (45 if complex_model else 36)
    assert set(report["topology"]["water_oxygen_indices"]) == {"C:1"}
    assert ("reference_ligand" in checked.paths) == complex_model
    assert ("ligand_atom_map" in checked.paths) == complex_model
    for key in ("complex", "protein_states", "protein_links"):
        role = key if key == "complex" else "complex_" + key
        assert file_sha256(checked.paths[key]) == file_sha256(child.paths[role])
    if not complex_model:
        with pytest.raises(ReviewRequired, match="apo"):
            execute(HandoffWorkflow, HandoffConfig(**options, consumer="md/minimize"))


def test_trace_plain_md_before_minimization_and_reject_artifact_substitution(execute, tmp_path):
    import json

    pytest.importorskip("cadd_md")
    pytest.importorskip("mdtraj")
    from cadd_md.trajectory_metadata import topology_record
    from openmm import app

    from cadd_structure.preparation import md
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.operations import ValidateWorkflow

    parent = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=EXAMPLES / "peptide-ethanol.pdb",
            source_kind="modelled",
            selection={"exclude": {"B:1": "Trace the apo model"}},
            hydrogen_placement="md",
            termini_policy="charged",
            complete_waters=True,
        ),
    )
    child = derivative(parent, execute, "md")
    pdb = app.PDBFile(str(child.paths["complex"]))
    solvated = app.Modeller(pdb.topology, pdb.positions)
    solvated.addSolvent(app.ForceField(*md.FORCE_FIELDS), numAdded=8)
    topology = tmp_path / "topology.json"
    record = topology_record(solvated.topology)
    topology.write_text(json.dumps(record))
    prepared = tmp_path / "prepared.pdb"
    with prepared.open("w") as stream:
        app.PDBFile.writeFile(solvated.topology, solvated.positions, stream)
    bundle = child.paths["prepared_package"]
    with pytest.raises(ValueError, match="together"):
        ValidateConfig(bundle=bundle, simulation_topology_path=topology)

    def check(archive=bundle):
        return execute(
            ValidateWorkflow,
            ValidateConfig(
                bundle=archive, simulation_topology_path=topology, solvated_structure_path=prepared
            ),
        )

    result = check()
    trace = read_json(result.paths["validation_report"])["solvation"]
    assert trace["added_solvent"] == {"HOH": 8}
    assert trace["retained_waters"]["C:1"]["oxygen_index"] == 33
    assert trace["reviewed_sites"] == 36 and trace["maximum_displacement_angstrom"] < 1e-10
    assert result.metrics["traced_waters"] == 1
    with pytest.raises(ReviewRequired, match="MD derivative"):
        check(parent.paths["prepared_package"])
    text = prepared.read_text()
    prepared.write_text(text.replace("   9.000  -4.000   4.000", "   9.001  -4.000   4.000"))
    with pytest.raises(ReviewRequired, match="moved"):
        check()
    prepared.write_text(text)
    record["atoms"][33]["residue_name"] = "WAT"
    topology.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="checksum"):
        check()
    del record["identity_sha256"]
    topology.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="identity"):
        check()
    # A genuine new topology fingerprint does not authorize a new bond.
    left, right = list(solvated.topology.atoms())[32:34]
    solvated.topology.addBond(left, right)
    topology.write_text(json.dumps(topology_record(solvated.topology)))
    with pytest.raises(ReviewRequired, match="connectivity"):
        check()


def test_committed_gui_consumer_action_is_scoped_and_checks_every_file(execute, parent, tmp_path):
    pytest.importorskip("cadd_fep")
    from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig
    from caddforge.core import JobStatus
    from caddforge.core.execution import load_result_for_job
    from caddforge.core.lifecycle import execute_job
    from caddforge.core.runtime_context import context_from_job

    from cadd_structure.preparation import gui_actions

    child = derivative(parent, execute, "fep")
    target = "fep/openfe-abfe"
    config = HandoffConfig(
        bundle=child.paths["prepared_package"],
        consumer=target,
        run_directory=tmp_path / "checked-abfe",
        registry_path=tmp_path / "jobs.db",
    )
    worker = HandoffWorkflow(config)
    job = worker.prepare_job()
    terminal = execute_job(
        job, worker.run, context_from_job(job), registry_path=config.registry_path
    )
    job.status = terminal.status
    result = load_result_for_job(job)
    assert result is not None
    assert result.status == JobStatus.COMPLETED
    view = gui_actions.checked_view(job, result)
    assert set(view["disabled_actions"]) == {"plain_md", "unidock", "gamd", "openbpmd"}
    draft = gui_actions.checked_draft(job, result, target=target)
    assert draft.pop("__gui_source_job_ids") == [job.id]
    proposal = OpenfeAbfeConfig(**draft)
    assert proposal.protein_pdb == result.paths["receptor"]
    assert not proposal.fix_protein_pdb and not proposal.run_quickrun
    with pytest.raises(ValueError, match="requested consumer"):
        gui_actions.checked_draft(job, result, target="md/plain-md")
    # The state record is supporting evidence even for an SDF + PDB consumer.
    result.paths["protein_states"].write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        gui_actions.checked_draft(job, result, target=target)


def test_amber_minimizer_does_not_offer_unreliable_disulfide_routes(tmp_path, monkeypatch):
    import json

    from cadd_structure.preparation import consumer

    versions = {"pdb4amber": "1.4.1", "parmed": "4.3.1", "caddforge-md": "0.15.0"}
    monkeypatch.setattr(consumer, "_version", versions.get)
    states = tmp_path / "states.json"
    record = tmp_path / "links.json"
    paths = {"complex_protein_links": record, "complex_protein_states": states}

    def atom(chain):
        return {"residue": {"chain_index": chain}}

    def check(chain):
        record.write_text(
            json.dumps({"links": [{"kind": "disulfide", "first": atom(1), "second": atom(chain)}]})
        )
        return list(consumer._amber_requirements(paths))

    states.write_text(json.dumps({"residues": [atom(1), atom(2)]}))
    assert len(check(2)) == 2
    # The OpenBPMD LEaP script skips the duplicate bond command.
    assert len(list(consumer._amber_requirements(paths, "md/openbpmd"))) == 1
    assert "twice" in check(1)[0]
    assert not list(consumer._amber_requirements(paths, "md/openbpmd"))
    versions["caddforge-md"] = "0.16.0"
    assert not check(1)
    assert "terminator" in check(2)[0]
    versions["pdb4amber"] = "unassessed"
    assert not check(2)
    assert not list(consumer._amber_requirements({}))


def test_abfe_uses_ofe_component_name_without_renaming_reviewed_molecule():
    chem = pytest.importorskip("rdkit.Chem")
    from cadd_structure.preparation.consumer import abfe_component_name

    molecule = chem.MolFromSmiles("CCO")
    assert abfe_component_name(molecule) == "ligand"
    molecule.SetProp("_Name", "EtOH sample 1")
    assert abfe_component_name(molecule) == "EtOH sample 1"
    molecule.SetProp("_Name", "EtOH lot A/B")
    with pytest.raises(ValueError, match="ofe-name"):
        abfe_component_name(molecule)
    molecule.SetProp("ofe-name", "EtOH lot AB")
    assert abfe_component_name(molecule) == "EtOH lot AB"
    assert molecule.GetProp("_Name") == "EtOH lot A/B"
    molecule.SetProp("ofe-name", "E" * 260)
    with pytest.raises(ValueError, match="ofe-name"):
        abfe_component_name(molecule)


def test_openbpmd_requires_a_supported_water_contract_and_validated_pose(
    parent, execute, tmp_path, monkeypatch
):
    from cadd_md import ligand_chemistry
    from cadd_md.openbpmd.workflow import OpenBPMDConfig

    child = derivative(parent, execute, "md")
    wet = child.paths["prepared_package"]
    before = file_sha256(wet)
    assert "Grand" in child.extra["handoff_requirements"]["md/openbpmd"][0]
    with pytest.raises(ReviewRequired, match="pocket certificate"):
        execute(HandoffWorkflow, HandoffConfig(bundle=wet, consumer="md/openbpmd"))
    dry = derivative(child, execute, "md", dry=True)
    assert dry.extra["handoff_requirements"]["md/openbpmd"] == []
    config = HandoffConfig(bundle=dry.paths["prepared_package"], consumer="md/openbpmd")
    prepared = execute(HandoffWorkflow, config)
    draft = relocated(prepared, OpenBPMDConfig, tmp_path / "relocated", monkeypatch)
    report = read_json(prepared.paths["handoff_report"])
    assert report["retained_waters"] == []
    assert report["excluded_waters"] == ["C:1"]
    assert report["calculation"] == "untested"
    assert report["maximum_ligand_residual_angstrom"] <= 0.002
    assert report["protein_atoms"] == 33
    assert report["ligand_atoms"] == 9
    assert draft.hydrogen_policy == "preserve"
    assert draft.openbpmd_script_path is None
    assert draft.input_system_kind == "dry" and draft.structure_manifest_path is None
    assert draft.ligand_net_charge == 0 and draft.lig_resname == "LIG"
    assert file_sha256(draft.complex_pdb_path) == report["projection_sha256"]
    assert file_sha256(draft.protein_states_path) == file_sha256(
        dry.paths["complex_protein_states"]
    )
    assert file_sha256(draft.protein_links_path) == file_sha256(dry.paths["complex_protein_links"])
    assert file_sha256(wet) == before
    original = ligand_chemistry.validate_ligand

    def swapped(*args, **kwargs):
        molecule, binding = original(*args, **kwargs)
        mapping = binding.complex_atom_mapping
        first, second = list(mapping)[:2]
        mapping[first], mapping[second] = mapping[second], mapping[first]
        return molecule, binding

    monkeypatch.setattr(ligand_chemistry, "validate_ligand", swapped)
    with pytest.raises(ReviewRequired, match="ligand correspondence"):
        execute(HandoffWorkflow, config)


@pytest.mark.external
def test_openbpmd_native_preparation_receives_the_same_complex(
    execute, parent, tmp_path, monkeypatch
):
    pytest.importorskip("parmed")
    if not all(
        shutil.which(exe) for exe in ["tleap", "pdb4amber", "antechamber", "parmchk2", "sqm"]
    ):
        pytest.skip("Install AmberTools CPU programs to exercise OpenBPMD")
    from cadd_md.openbpmd.workflow import OpenBPMDConfig, OpenBPMDWorkflow

    dry = derivative(parent, execute, "md", dry=True)
    result = execute(
        HandoffWorkflow,
        HandoffConfig(bundle=dry.paths["prepared_package"], consumer="md/openbpmd"),
    )
    report = read_json(result.paths["handoff_report"])
    cfg = relocated(result, OpenBPMDConfig, tmp_path / "dry", monkeypatch)
    work = tmp_path / "native"
    restart, top = OpenBPMDWorkflow(cfg)._preprocess_system(
        work, tmp_path, tmp_path / "out.log", tmp_path / "err.log"
    )
    summary = read_json(work / "preparation_summary.json")
    assert summary["status"] == "completed"
    assert summary["input_sha256"] == report["projection_sha256"]
    assert summary["input_system_kind"] == "dry"
    assert summary["hydrogen_policy"] == "preserve"
    assert summary["solvation_count"] == 1
    assert summary["output_sha256"] == {
        "topology": file_sha256(top),
        "restart": file_sha256(restart),
    }
    assert summary["ligand"]["source_sha256"] == file_sha256(cfg.ligand_path)
    checks = summary["final_amber_validation"]
    assert checks["protein_atom_count"] == report["protein_atoms"]
    assert checks["ligand_atom_count"] == report["ligand_atoms"]
    assert checks["retained_water_count"] == 0
    assert checks["maximum_coordinate_residual_angstrom"] <= 0.002
    assert checks["removed_tleap_translation_angstrom"] == pytest.approx([0.0] * 3, abs=1e-5)
    assert abs(checks["ligand_charge_e"] - cfg.ligand_net_charge) < 1e-6


@pytest.mark.parametrize("reader", ["fep/rbfe", "fep/openfe-rbfe-septop"])
def test_shared_rbfe_poses_and_returned_network(reader, execute, tmp_path, monkeypatch):
    pytest.importorskip("cadd_fep")
    from cadd_fep.openfe_rbfe.settings import RbfeConfig
    from cadd_fep.openfe_rbfe_septop.workflow import (
        OpenfeRbfeSeptopConfig,
        OpenfeRbfeSeptopWorkflow,
    )
    from cadd_fep.rbfe import save_network_bundle

    child = derivative(_alcohol_parent(execute, "propanol"), execute, "fep")
    bundle = child.paths["prepared_package"]
    poses = EXAMPLES / "butanol.sdf"
    review = {
        "ligand_sha256": file_sha256(poses),
        "frame_review": "Reviewed matched C-C-C-O sites in the reference alcohol frame",
    }
    inputs = {
        "bundle": bundle,
        "expected_sha256": file_sha256(bundle),
        "consumer": reader,
        "rbfe_ligands": poses,
    }
    with pytest.raises(ValueError, match="Changed RBFE input"):
        execute(
            HandoffWorkflow, HandoffConfig(**inputs, rbfe={**review, "ligand_sha256": "0" * 64})
        )
    plan = execute(HandoffWorkflow, HandoffConfig(**inputs, rbfe=review))
    report = plan.paths["handoff_report"]
    info = read_json(report)
    assert info["network_stage"] == "plan" and info["selected_edges"] == []
    assert [row["atoms"] for row in info["ligands"]] == [12, 15]
    assert info["retained_waters"] == ["C:1"]
    assert info["topology"]["water_oxygen_indices"].keys() == {"C:1"}
    directory = tmp_path / "independent"
    hybrid = reader == "fep/rbfe"
    cfg = relocated(plan, RbfeConfig if hybrid else OpenfeRbfeSeptopConfig, directory, monkeypatch)
    assert cfg.operation_mode == "plan"
    if hybrid:
        from cadd_fep.openfe_rbfe.planner import REQUIRED_OPENFE_VERSION, installed_openfe_version

        if installed_openfe_version() != REQUIRED_OPENFE_VERSION:
            pytest.skip(f"Native Hybrid planner requires OpenFE {REQUIRED_OPENFE_VERSION}")
    monkeypatch.chdir(directory)
    archive = tmp_path / "reviewed.zip"
    if hybrid:
        from cadd_fep.openfe_rbfe.network import save_bundle
        from cadd_fep.openfe_rbfe.workflow import plan_network

        network = plan_network(cfg)
        save_bundle(network, archive)
    else:
        workflow = OpenfeRbfeSeptopWorkflow(cfg)
        network = workflow._planner().build_network(
            tool_name=workflow.tool_name,
            records=workflow._load_ligand_records(),
            existing_network=None,
            network_mode="create",
        )
        save_network_bundle(network, bundle_path=archive)

    def check(**overrides):
        fields = {
            **review,
            "plan_sha256": file_sha256(report),
            "network_sha256": file_sha256(archive),
            **overrides,
        }
        return execute(
            HandoffWorkflow,
            HandoffConfig(**inputs, rbfe_plan=report, rbfe_network=archive, rbfe=fields),
        )

    accepted = check()
    assert read_json(accepted.paths["handoff_report"])["selected_edges"] == [
        network.edges[0].edge_id
    ]
    assert accepted.paths["planning_handoff"].read_bytes() == report.read_bytes()
    downstream = relocated(accepted, type(cfg), tmp_path / "ready", monkeypatch)
    assert downstream.operation_mode == ("run" if hybrid else "prepare")
    if not hybrid:
        assert not downstream.run_quickrun and not downstream.reuse_completed_edges
    with pytest.raises(ValueError, match="Stale RBFE plan"):
        check(frame_review="Different coordinate frame")
    with pytest.raises(ValueError, match="Changed RBFE input"):
        check(network_sha256="1" * 64)

    if not hybrid:
        # These bundles have valid checksums and the same receptor. The
        # first mislabels a transformation, the second shifts one pose.
        edge = network.edges[0]
        wrong = edge.model_copy(update={"edge_id": "other__pair"})
        save_network_bundle(network.model_copy(update={"edges": [wrong]}), bundle_path=archive)
        with pytest.raises(ValueError, match="Invalid SepTop edge"):
            check()
        from rdkit import Chem

        node = network.nodes[0]
        mol = Chem.MolFromMolBlock(node.molblock, removeHs=False)
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            x, y, z = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (x + 0.1, y, z))
        shifted = node.model_copy(update={"molblock": Chem.MolToMolBlock(mol)})
        save_network_bundle(
            network.model_copy(update={"nodes": [shifted, *network.nodes[1:]]}),
            bundle_path=archive,
        )
        with pytest.raises(ValueError, match="changed a pose"):
            check()

    # Rebuild a valid native bundle with fresh checksums after losing one water.
    # Valid archive integrity alone must never reauthorize the network.
    receptor = directory / "receptor.pdb"
    lines = receptor.read_text().splitlines(keepends=True)
    receptor.write_text("".join(line for line in lines if "HOH" not in line))
    assert receptor.read_bytes() != plan.paths["receptor"].read_bytes()
    if hybrid:
        network.receptor_pdb = receptor.read_text()
        save_bundle(network, archive)
    else:
        save_network_bundle(network, bundle_path=archive)
    with pytest.raises(ValueError, match="Network receptor differs"):
        check()


def test_rbfe_too_few_heavy_atoms_and_stale_poses(parent, execute, tmp_path):
    pytest.importorskip("cadd_fep")
    bundle = derivative(parent, execute, "fep").paths["prepared_package"]
    poses = tmp_path / "poses.sdf"

    def request(reader):
        return HandoffConfig(
            bundle=bundle,
            expected_sha256=file_sha256(bundle),
            consumer=reader,
            rbfe_ligands=poses,
            rbfe={"ligand_sha256": file_sha256(poses), "frame_review": "Matched C-C-O sites"},
        )

    poses.write_bytes((EXAMPLES / "propanol.sdf").read_bytes())
    with pytest.raises(ReviewRequired, match="four mapped heavy"):
        execute(HandoffWorkflow, request("fep/rbfe"))
    plan = execute(HandoffWorkflow, request("fep/openfe-rbfe-septop"))
    assert read_json(plan.paths["handoff_report"])["ligands"][0]["atoms"] == 9
    poses.write_bytes((EXAMPLES / "ethanol.sdf").read_bytes())
    with pytest.raises(ReviewRequired, match="distinct ligand"):
        execute(HandoffWorkflow, request("fep/openfe-rbfe-septop"))
    poses.write_bytes((EXAMPLES / "propanol.sdf").read_bytes() + b"truncated record")
    with pytest.raises(ValueError, match="SDF record|Invalid molecule"):
        execute(HandoffWorkflow, request("fep/openfe-rbfe-septop"))
