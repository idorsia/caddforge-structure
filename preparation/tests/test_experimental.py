"""Opt-in pinned, offline scientific checks using CADD_STRUCTURE_FIXTURES.

The 3PTB state choices exercise the transport contract. They are not an
assignment recommendation, a binding model or a validation of calcium physics.
"""

import json
import os
import shutil
from importlib.util import find_spec
from pathlib import Path

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import DeriveConfig, PrepareConfig
from cadd_structure.preparation.ligands import ligand_graph
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.protonation import check_couplings, predict, states
from cadd_structure.preparation.reconstruction import rebuild
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.selection import Selection, select
from cadd_structure.preparation.validation import missing_atoms

pytestmark = pytest.mark.external
BENCHMARKS = Path(__file__).parents[1] / "benchmarks"
PANEL = {
    **{
        f["pdb"] + ".cif.gz": f["sha256"]
        for f in json.loads((BENCHMARKS / "pilot.json").read_text())
    },
    **{
        code + ".cif": sha
        for code, sha in json.loads((BENCHMARKS / "components.json").read_text()).items()
    },
}


def panel_file(root, name):
    path = root / name
    if not path.exists():
        pytest.skip(f"Add {name} to the pinned panel for this additional case")
    assert file_sha256(path) == PANEL[name]
    return path


TEST_STATES = {"A:40": "HIE", "A:57": "HID", "A:91": "HIE", "A:70": "GLU", "A:80": "GLU"}


@pytest.fixture(scope="module")
def evidence():
    if not os.environ.get("CADD_STRUCTURE_FIXTURES"):
        pytest.skip("Set CADD_STRUCTURE_FIXTURES to an offline pinned fixture directory")
    root = Path(os.environ["CADD_STRUCTURE_FIXTURES"])
    for name in ("1crn.cif.gz", "3ptb.cif.gz", "BEN.cif"):
        assert file_sha256(root / name) == PANEL[name], f"Unreviewed {name} revision"
    return root


def test_distant_hydration_crystal_comparison(evidence, execute):
    from cadd_structure.preparation.config import ConservationConfig
    from cadd_structure.preparation.conservation import ConservationWorkflow

    cfg = ConservationConfig(
        **{
            **ConservationConfig.example_dict(),
            "reference_path": panel_file(evidence, "1rob.cif.gz"),
            "member_paths": [panel_file(evidence, "1izr.cif.gz")],
        }
    )
    out = execute(ConservationWorkflow, cfg)
    record = read_json(out.paths["conservation_report"])
    remote = record["sites"]["A:130"]
    assert remote["reference"]["site_distance_angstrom"] > 14
    observed = remote["observations"]["1izr"]
    assert observed["status"] == "observed"
    assert observed["matched_site"]["id"] == "A:143"
    assert observed["candidates"][0]["distance_angstrom"] == pytest.approx(0.3492, abs=1e-3)
    assert len(observed["shared_protein_partners"]) == 5
    assert (
        out.metrics["reference_waters"]
        == out.metrics["unevaluable"] + out.metrics["evaluable"]
        == 101
    )
    assert out.metrics["observed"] <= out.metrics["evaluable"] < 101


def test_recovery_retains_observations(evidence):
    pytest.importorskip("pdbfixer")
    model = load_model(evidence / "1crn.cif.gz")
    select(model, Selection(assembly="deposited"))
    residue = model.by_id["A:1"]
    removed = residue.by_name["OG1"]
    residue.sites.remove(removed)
    before = {a.uid: a.xyz for a in model.atoms.values()}
    rebuild(model, seed=1)
    assert not list(missing_atoms(model))
    assert all(model.atoms[key].xyz == xyz for key, xyz in before.items())
    added = residue.by_name["OG1"]
    assert added.origin == "reconstructed" and added.source_id is None
    assert added.element == removed.element and added.uid != removed.uid
    residue.sites.remove(residue.by_name["CA"])
    with pytest.raises(ReviewRequired, match="anchors"):
        rebuild(model, seed=1)


def test_pka_is_evidence_only(evidence, tmp_path):
    pytest.importorskip("propka")
    model = load_model(evidence / "3ptb.cif.gz")
    select(model, Selection(assembly="deposited"))
    original = model.model_dump_json()
    scores = predict(model, tmp_path / "test.pka", 7.0)
    assert all(group["residue"] in model.by_id for group in scores["groups"])
    assert TEST_STATES.keys() <= {group["residue"] for group in scores["groups"]}
    assert model.model_dump_json() == original


def test_coupled_groups_must_be_reviewed_jointly(evidence, tmp_path):
    pytest.importorskip("propka")
    source = panel_file(evidence, "1psn.cif.gz")
    model = load_model(source)
    select(model, Selection(assembly="deposited"))
    scores = predict(model, tmp_path / "dyad.pka", 7.0)
    assert any({"A:32", "A:215"} <= set(sites) for sites in scores["networks"])
    decisions, _ = states(model, {}, preview=True)
    cfg = PrepareConfig(input_path=source, predict_pka=True, residue_states={"A:32": "ASP"})
    with pytest.raises(ReviewRequired) as error:
        check_couplings(model, scores, decisions, cfg)
    assert any("A:215" in row["ids"] and "A:32" in row["ids"] for row in error.value.issues)
    source = panel_file(evidence, "1rob.cif.gz")
    model = load_model(source)
    select(model, Selection(assembly="deposited", alternatives={"A:9": "A"}))
    scores = predict(model, tmp_path / "other.pka", 7.0)
    decisions, _ = states(model, {}, preview=True)
    assert any({"A:73", "A:115"} <= set(group) for group in scores["networks"])
    with pytest.raises(ReviewRequired, match="existing chemistry"):
        check_couplings(
            model, scores, decisions, PrepareConfig(input_path=source, predict_pka=True)
        )


def test_metal_candidates_and_zero_occupancy_are_visible(evidence):
    model = load_model(evidence / "3ptb.cif.gz")
    select(model, Selection(assembly="deposited"))
    decisions, issues = states(model, {}, preview=True)
    assert {row["ids"][0] for row in issues if row["code"] == "sensitive_state"} == {"A:70", "A:80"}
    assert decisions["A:70"]["metal_contacts"][0]["metal"] == "Ca"
    assert decisions["A:80"]["metal_contacts"][0]["link"] == "metalc"
    with pytest.raises(ReviewRequired, match="side-chain"):
        states(model, {k: v for k, v in TEST_STATES.items() if v != "GLU"})


def test_static_probe_access_challenges_straight_ray_screen(evidence):
    pytest.importorskip("scipy")
    from cadd_structure.preparation.probe_paths import evaluate

    model = load_model(evidence / "3ptb.cif.gz")
    select(model, Selection(assembly="deposited"))
    sites = ["A:714", "A:722"]
    before = model.model_dump()
    report = evaluate(model, sites, 0.75)
    for uid in sites:
        row = report["waters"][uid]
        assert row["direct_rays"] == 0 and row["status"] == "grid_path"
        assert row["minimum_nonwater_gap_angstrom"] > 0
        assert row["limiting_atom"] in model.atoms
    assert model.model_dump() == before


def test_ccd_and_same_frame_and_negative_stereo(evidence, tmp_path):
    pytest.importorskip("rdkit")
    pytest.importorskip("cadd_md")
    model = load_model(evidence / "3ptb.cif.gz")
    select(model, Selection(assembly="deposited"))
    ccd = evidence / "BEN.cif"
    output = tmp_path / "original.sdf"
    result = ligand_graph(model.model_copy(deep=True), "A:1", ccd, None, {}, output)
    assert result["unobserved_hydrogens"] == 8
    checked = ligand_graph(
        model.model_copy(deep=True),
        "A:1",
        ccd,
        output,
        {},
        tmp_path / "reexport.sdf",
        mode="same_frame",
    )
    assert result["smiles"] == checked["smiles"]
    moved = model.by_id["A:1"].sites[0]
    moved.xyz = (moved.xyz[0] + 7, *moved.xyz[1:])
    with pytest.raises(ReviewRequired):
        ligand_graph(model, "A:1", ccd, None, {}, tmp_path / "bad.sdf")


def test_real_worker_handoff_and_solvent_trace(evidence, tmp_path, execute):
    pytest.importorskip("rdkit")
    pytest.importorskip("cadd_md")
    from cadd_md.ligand_chemistry import validate_ligand
    from cadd_md.protein_handoff import add_preserved_protein_hydrogens
    from cadd_md.structure_contract import read_pdb
    from openmm import app, unit

    from cadd_structure.preparation.md import _load_records

    prepared = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=evidence / "3ptb.cif.gz",
            ccd_path=evidence / "BEN.cif",
            selection={"assembly": "deposited", "reference_ligand": "A:1"},
            complete_ligand=True,
            residue_states=TEST_STATES,
            exposure=True,
            hydrogen_placement="md",
            termini_policy="charged",
        ),
    )
    assert prepared.metrics["waters"] == 62
    paths = prepared.paths
    assert "zero_occupancy" in read_json(paths["validation_report"])["readiness"]["md"]["reasons"]
    waters = read_json(paths["water_annotations"])["waters"]
    assert waters["A:711"]["protected"] and waters["A:711"]["site_distance_angstrom"] > 20
    assert waters["A:711"]["exposure"]["oxygen_area_angstrom2"] > 0
    _, ligand = validate_ligand(
        paths["reference_ligand"],
        asserted_charge=0,
        complex_structure=read_pdb(paths["complex"]),
        ligand_resname="BEN",
        report_path=tmp_path / "checked-ligand.json",
    )
    assert len(ligand.complex_atom_mapping) == 17
    states, links = _load_records(paths["receptor_protein_states"], paths["receptor_protein_links"])
    assert states.output_sha256 == file_sha256(paths["receptor"]) != file_sha256(paths["complex"])
    assert len(links.links) == 6
    assert all(states.selected_variants[k] == v for k, v in TEST_STATES.items())
    pdb = app.PDBFile(str(paths["receptor"]))
    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    system = app.Modeller(pdb.topology, pdb.positions)

    def sites():
        coords = system.positions.value_in_unit(unit.angstrom)
        return {
            (r.chain.id, r.id, r.insertionCode, a.name): tuple(coords[a.index])
            for r in system.topology.residues()
            for a in r.atoms()
        }

    initial = sites()
    add_preserved_protein_hydrogens(system, ff, states, links)
    added = sites().keys() - initial.keys()
    assert len(added) == 2 * len(waters)
    assert all(name in {"H1", "H2"} for *_, name in added)
    forcefield = ff.createSystem(system.topology, nonbondedMethod=app.NoCutoff)
    assert forcefield.getNumParticles() == len(initial) + 124
    system.addSolvent(ff, model="tip3p", padding=0.5 * unit.nanometer, neutralize=False)
    final = sites()
    assert len(final) > forcefield.getNumParticles()
    assert all(final[key] == value for key, value in initial.items())
    package = tmp_path / "worker.zip"
    shutil.copyfile(paths["prepared_package"], package)
    shutil.rmtree(prepared.root)
    child = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=package,
            purpose="docking",
            water_decisions=[
                {"action": "remove", "water_id": "A:401", "reason": "controlled sensitivity test"}
            ],
        ),
    )
    assert child.metrics["waters"] == 61
    assert file_sha256(package) == prepared.metrics["package_sha256"]
    assert read_json(child.paths["prepared_manifest"])["parent_sha256"] == file_sha256(package)


def _ribonuclease(evidence, execute):
    """CCD C2P neutrality and histidines are fixture choices for transport tests."""
    pytest.importorskip("cadd_md")
    pytest.importorskip("rdkit")
    return execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=panel_file(evidence, "1rob.cif.gz"),
            ccd_path=panel_file(evidence, "C2P.cif"),
            selection={
                "assembly": "deposited",
                "alternatives": {"A:9": "A"},
                "reference_ligand": "A:126",
            },
            residue_states={"A:12": "HID", "A:48": "HIE", "A:105": "HIE", "A:119": "HIE"},
            complete_ligand=True,
            complete_waters=True,
            exposure=True,
            hydrogen_placement="md",
            termini_policy="charged",
        ),
    )


def test_single_water_exclusion_and_consumer_preflights(evidence, tmp_path, execute, monkeypatch):
    pytest.importorskip("cadd_fep")
    pytest.importorskip("openmm")
    from openmm import app, unit

    from cadd_structure.preparation.config import HandoffConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow
    from cadd_structure.preparation.simulation import check_reader_ligand

    canonical = _ribonuclease(evidence, execute)
    p = canonical.paths
    initial = read_json(p["water_annotations"])["waters"]
    assert len(initial) == 101 and initial["A:130"]["site_distance_angstrom"] > 14
    assert initial["A:130"]["direct_access"]["status"] == "no_sampled_path"
    assert initial["A:130"]["exposure"]["oxygen_area_angstrom2"] < 0.1
    changes = read_json(p["source_comparison"])
    assert changes["counts"]["moved"] == 0
    assert changes["counts"]["removed_water"] == 0
    assert changes["selected_sites"] == 1073 and changes["current_sites"] == 2194
    assert changes["added_by_origin"] == {"hydrogen": 1121}
    assert "protein_bridge_candidate" in initial["A:130"]["labels"]
    assert len(read_json(p["complex_protein_links"])["links"]) == 4
    assert read_json(p["protonation_states"])["A:12"]["state"] == "HID"
    assert read_json(p["ligand_graph"])["formal_charge"] == 0
    # C2P's base ring is aromatic in the SDF graph. OpenFF may express
    # the same graph with integral bonds. Compare once, without changing it.
    from rdkit import Chem

    from cadd_structure.preparation.model import Model

    ligand = Chem.SDMolSupplier(str(p["reference_ligand"]), removeHs=False)[0]
    graph = read_json(p["ligand_graph"])
    model = Model.model_validate(read_json(p["model"]))
    Chem.Kekulize(ligand, clearAromaticFlags=True)
    compared = check_reader_ligand(model, graph, ligand)
    assert len(compared["aromaticity_differences"]) == 6
    assert not any(b.GetIsAromatic() for b in ligand.GetBonds())
    center = next(
        a for a in ligand.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
    )
    center.InvertChirality()
    with pytest.raises(ValueError, match="stereochemistry"):
        check_reader_ligand(model, graph, ligand)
    manifest = read_json(p["prepared_manifest"])
    relocated = tmp_path / "worker.zip"
    shutil.copyfile(p["prepared_package"], relocated)
    shutil.rmtree(canonical.root)
    monkeypatch.syspath_prepend(str(BENCHMARKS))
    from case_1rob import prepare

    pinned = (relocated, file_sha256(relocated))
    with monkeypatch.context() as context:
        context.setattr(
            PrepareWorkflow, "execute", lambda *args: pytest.fail("Repeated preparation")
        )
        reused = prepare(None, tmp_path / "reused", canonical=pinned)
    assert reused.metrics["reused"] and reused.metrics["waters"] == 101
    assert file_sha256(reused.paths["complex"]) == manifest["files"]["complex"]["sha256"]
    with pytest.raises(ValueError, match="expected SHA-256"):
        prepare(None, tmp_path / "other", canonical=(relocated, "0" * 64))
    for consumer in ["md/minimize", "fep/openfe-abfe", "docking/unidock"]:
        purpose = consumer.split("/")[0]
        edits = []
        if purpose == "docking":
            edits = [
                {
                    "water_id": "A:128",
                    "action": "remove",
                    "reason": "Controlled single water exclusion",
                }
            ]
        child = execute(
            DeriveWorkflow, DeriveConfig(bundle=relocated, purpose=purpose, water_decisions=edits)
        )
        waters = read_json(child.paths["water_annotations"])["waters"]
        assert set(waters) == initial.keys() - {e["water_id"] for e in edits}
        assert waters["A:130"]["oxygen_id"] == initial["A:130"]["oxygen_id"]
        assert (
            read_json(child.paths["prepared_manifest"])["microstate_sha256"]
            == manifest["microstate_sha256"]
        )
        assert file_sha256(relocated) == canonical.metrics["package_sha256"]
        config = HandoffConfig(
            bundle=child.paths["prepared_package"],
            consumer=consumer,
            receptor_net_charge=4 if purpose == "docking" else None,
        )
        if purpose == "md":
            from importlib.metadata import version

            if version("caddforge-md") == "0.15.0":
                assert child.extra["handoff_requirements"]["md/plain-md"] == []
                with pytest.raises(ReviewRequired, match="each disulfide twice"):
                    execute(HandoffWorkflow, config)
                continue
        if purpose == "docking":
            if shutil.which("unidocktools") and shutil.which("pdb4amber"):
                with pytest.raises(ReviewRequired, match="water") as error:
                    execute(HandoffWorkflow, config)
                lost = next(row for row in error.value.issues if row["code"] == "lost_water")
                assert set(lost["ids"]) == waters.keys()
            continue
        checked = execute(HandoffWorkflow, config)
        audit = read_json(checked.paths["handoff_report"])
        assert (
            audit["calculation"] == "untested" and set(audit["retained_waters"]) == initial.keys()
        )
        assert audit["microstate_sha256"] == manifest["microstate_sha256"]
        if purpose == "fep":
            pdb = app.PDBFile(str(checked.paths["receptor"]))
            forcefield = app.ForceField(*audit["force_fields"])
            box = app.Modeller(pdb.topology, pdb.positions)

            def sites(box):
                coords = box.positions.value_in_unit(unit.angstrom)
                return {
                    (r.chain.id, r.id, r.insertionCode, a.name): tuple(coords[a.index])
                    for r in box.topology.residues()
                    for a in r.atoms()
                }

            before = sites(box)
            box.addSolvent(forcefield, padding=0.5 * unit.nanometer, neutralize=False)
            after = sites(box)
            assert len(after) > len(before)
            assert all(after[key] == value for key, value in before.items())
    assert file_sha256(relocated) == canonical.metrics["package_sha256"]


def test_corrupted_cif_recovery_survives_portable_replay(evidence, tmp_path, execute):
    pytest.importorskip("pdbfixer")
    import gemmi

    from cadd_structure.preparation.acquisition import decode
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.model import Model
    from cadd_structure.preparation.operations import ValidateWorkflow

    original = load_model(evidence / "1crn.cif.gz")
    observed = original.by_id["A:1"].by_name["OG1"]
    block = gemmi.cif.read_string(decode((evidence / "1crn.cif.gz").read_bytes())).sole_block()
    table = block.find_mmcif_category("_atom_site.")
    idx = list(table.column(1)).index(observed.source_id)
    del table[idx]
    input_path = tmp_path / "withheld.cif"
    input_path.write_text(block.as_string())
    parent = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=input_path,
            selection={"assembly": "deposited"},
            reconstruct_missing_atoms=True,
        ),
    )
    model = Model.model_validate_json(parent.paths["model"].read_bytes())
    after = model.atoms
    restored = model.by_id["A:1"].by_name["OG1"]
    assert restored.origin == "reconstructed" and restored.uid != observed.uid
    records = read_json(parent.paths["source_comparison"])["findings"]["records"]
    repaired = next(row for row in records if row["code"] == "missing_heavy_atoms")
    assert repaired["status"] == "sites_reconstructed" and repaired["ids"] == ["A:1"]
    assert repaired["evidence"]["added_sites"] == [restored.uid]
    assert all(
        site.xyz == after[key].xyz for key, site in original.atoms.items() if key != observed.uid
    )
    input_path.unlink()
    result = execute(ValidateWorkflow, ValidateConfig(bundle=parent.paths["prepared_package"]))
    assert result.metrics["integrity"] == "passed"
    assert read_json(result.paths["source_comparison"])["findings"]["records"] == records


def test_independent_hydrogen_network_engines(evidence, execute):
    """Detect unsupported edits. Specific orientations and energies are not targets."""
    if not (
        os.getenv("CADD_STRUCTURE_CCTBX_PYTHON") and os.getenv("CADD_STRUCTURE_PDB2PQR_PYTHON")
    ):
        pytest.skip("Set both trusted hydrogen analysis interpreters to run the comparison")
    from cadd_structure.preparation.config import NetworkConfig
    from cadd_structure.preparation.network import NetworkWorkflow
    from cadd_structure.preparation.runtime import canonical_json, digest

    canonical = _ribonuclease(evidence, execute)
    parent = canonical.paths["prepared_package"]
    expected = file_sha256(parent)
    for engine in ("pdb2pqr", "reduce2", "probe2"):
        cfg = NetworkConfig(
            bundle=parent,
            expected_sha256=expected,
            engine=engine,
            scope="complex" if engine == "pdb2pqr" else "receptor",
        )
        out = execute(NetworkWorkflow, cfg)
        assert file_sha256(parent) == expected
        assert not set(out.paths) & {"prepared_package", "complex", "receptor"}
        report = read_json(out.paths["network_report"])
        assert report.pop("record_sha256") == digest(canonical_json(report))
        assert report["source_package_sha256"] == expected and not report["applied_edits"]
        assert report["water_count"] == 101
        assert report["projection"]["sha256"] == file_sha256(out.paths["network_input"])
        if engine == "pdb2pqr":
            assert report["excluded_residues"] == []
            assert report["proposal"]["links_lost"]
            assert not report["proposal"]["changed_states"]
            assert report["control"]["execution"]["data_sha256"]["HYDROGENS.xml"]
            assert "--noopt" in report["control"]["execution"]["options"]
            assert any("C2P" in line for line in report["proposal"]["execution"]["engine_warnings"])
        else:
            assert report["excluded_residues"] == ["A:126"]
            assert report["component_aliases"]["A:12"] == ["HID", "HIS"]
            if engine == "reduce2":
                result = report["proposal"]
                assert (
                    result["status"] == "incompatible" and "link_inventory" in result["conflicts"]
                )
                assert result["execution"]["restraint_candidates_sha256"]["list/mon_lib_list.cif"]
                if result["possible_flips"]:
                    rows = report["orientation_review"]["rows"]
                    assert [row["residue"] for row in rows] == [
                        flip["residue"] for flip in result["possible_flips"]
                    ]
                    for row in rows:
                        for scene in row["scenes"].values():
                            assert file_sha256(out.paths[scene["role"]]) == scene["sha256"]
                assert any(
                    row["group"] == "water" and "removed" in row["flags"]
                    for row in result["changes"]
                )
            else:
                assert report["probe"]["directed_counts"]["hb"] > 0
                assert report["execution"]["output_sha256"] == file_sha256(
                    out.paths["probe_contacts"]
                )


def test_validation_maps_on_deposited_sites(evidence, execute):
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.operations import ValidateWorkflow

    pins = read_json(BENCHMARKS / "coefficients.json")["3ptb"]
    settings = {}
    for role, pin in pins.items():
        path = evidence / ("3ptb." + role[4:].replace("_", "-") + ".cif.gz")
        if not path.exists():
            pytest.skip("Stage the two additional maps with pilot.py --density")
        assert file_sha256(path) == pin
        settings[role + "_path"] = path
    prepared = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=evidence / "3ptb.cif.gz",
            selection={"assembly": "deposited"},
            residue_states=TEST_STATES,
            **settings,
        ),
    )
    report = read_json(prepared.paths["validation_report"])["experimental_evidence"]["density"]
    assert report["sampled_sites"] == 1615
    assert all(
        x["complete_pairs"] == 17370 and x["missing_pairs"] == 6833 for x in report["maps"].values()
    )
    waters = read_json(prepared.paths["water_annotations"])["waters"]
    assert len(waters) == 62
    sample = waters["A:401"]["source_density"]
    assert sample["site"] == "a1640" and sample["xyz"] == waters["A:401"]["xyz"]
    assert sample["map_2fo_fc"] == pytest.approx(3.0395, abs=0.0002)
    assert sample["map_fo_fc"] == pytest.approx(1.1990, abs=0.0002)
    model = execute(
        ValidateWorkflow,
        ValidateConfig(bundle=prepared.paths["prepared_package"], export_density_maps=True),
    )
    exports = read_json(model.paths["validation_report"])["density_export"]["maps"]
    assert len(exports) == 2
    for name, info in exports.items():
        assert info["map_sha256"] == file_sha256(model.paths[name])
        assert info["coefficients"]["sha256"] == pins[name.replace("density_", "map_")]


def test_enzyme_cofactor_assignments_are_per_copy(evidence, tmp_path, execute):
    """Use the free-component graphs as transport controls, not physiological states."""
    pytest.importorskip("rdkit")
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.operations import ValidateWorkflow

    source = panel_file(evidence, "1i0z.cif.gz")
    ccd = panel_file(evidence, "NAI.cif")
    model = load_model(source)
    cfg = PrepareConfig(
        input_path=source,
        selection={"assembly": "deposited", "reference_ligand": "A:402"},
        residue_states={r.uid: "HIE" for r in model.residues if r.name == "HIS"},
        ccd_path=panel_file(evidence, "OXM.cif"),
        cofactor_paths=[ccd],
        cofactors={"A:401": {"ccd_index": 0}},
    )
    prepared = execute(PrepareWorkflow, cfg)
    archive = tmp_path / "relocated.zip"
    shutil.copyfile(prepared.paths["prepared_package"], archive)
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=archive))
    for result in (prepared, checked):
        data = read_json(result.paths["validation_report"])
        assert data["inventory"]["atoms"] == 5522
        assert data["inventory"]["counts"]["water"] == 318
        assert set(data["cofactors"]) == {"A:401"}
        entry = data["cofactors"]["A:401"]
        assert entry["component"] == "NAI" and entry["sdf_only_hydrogens"] == 29
        assert set(data["unassigned_components"]) == {"B:411", "B:412"}
    assert read_json(prepared.paths["ligand_graph"])["residue"] == "A:402"

    # Both copies have the same CCD code. Named phosphate oxygens produce
    # a different orientation in the second copy. Do not relabel the sites.
    second = cfg.model_dump()
    second["cofactors"]["B:411"] = {"ccd_index": 0}
    with pytest.raises(ReviewRequired, match="B:411") as caught:
        execute(PrepareWorkflow, PrepareConfig(**second))
    assert {(x["atom"], x["expected"], x["observed"]) for x in caught.value.issues} == {
        ("PA", "S", "R"),
        ("PN", "S", "R"),
    }


def test_named_cofactor_centres_are_checked_in_every_instance(evidence, tmp_path):
    pytest.importorskip("rdkit")
    model = load_model(panel_file(evidence, "1i10.cif.gz"))
    ccd = panel_file(evidence, "NAI.cif")
    residues = [r for r in model.residues if r.name == "NAI"]
    assert len(residues) == 8
    for i, r in enumerate(residues):
        output = tmp_path / f"unapproved_{i}.sdf"
        with pytest.raises(ReviewRequired) as caught:
            ligand_graph(model, r.uid, ccd, None, {}, output, role="cofactor")
        assert any(
            issue["code"] == "ccd_stereo_conflict"
            and issue["atom"] == "PN"
            and issue["expected"] == "S"
            and issue["observed"] == "R"
            for issue in caught.value.issues
        )
        assert not output.exists()


def test_meeko_verified_docking_derivative(evidence, execute, meeko_worker):
    pytest.importorskip("cadd_docking")
    from cadd_structure.preparation.config import HandoffConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow

    canonical = _ribonuclease(evidence, execute)
    package = canonical.paths["prepared_package"]
    before = file_sha256(package)
    waters = read_json(canonical.paths["water_annotations"])["waters"]
    derivative = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=package,
            purpose="docking",
            water_decisions=[
                {
                    "water_id": "A:128",
                    "action": "remove",
                    "reason": "Controlled single water exclusion",
                }
            ],
        ),
    )
    checked = execute(
        HandoffWorkflow,
        HandoffConfig(
            bundle=derivative.paths["prepared_package"],
            consumer="docking/unidock",
            receptor_converter="meeko",
            receptor_net_charge=4,
        ),
    )
    audit = read_json(checked.paths["handoff_report"])
    assert audit["excluded_waters"] == ["A:128"]
    effective = audit["effective_receptor"]
    assert set(effective["retained_waters"]) == waters.keys() - {"A:128"}
    assert effective["atom_count"] == len(effective["sites"]) == 2156
    assert effective["sites"][waters["A:130"]["oxygen_id"]]["type"] == "OA"
    assert effective["partial_charge_sum"] == pytest.approx(4, abs=0.005)
    assert audit["meeko"]["bonds"] == 2076
    templates = audit["meeko"]["templates"]
    assert templates["A:12"]["template"] == "HID"
    assert templates["A:119"]["template"] == "HIE"
    assert sum(t["template"] == "CYX" for t in templates.values()) == 8
    assert file_sha256(package) == before


def test_controlled_hydroxyl_draft_and_verified_replay(evidence, execute, tmp_path):
    """A validated rotation can survive removal of the original worker directory."""
    if not os.getenv("CADD_STRUCTURE_PDB2PQR_PYTHON"):
        pytest.skip("Set a trusted PDB2PQR 3.8.0 interpreter")
    from caddforge.core import JobStatus

    from cadd_structure.preparation import gui_actions as actions
    from cadd_structure.preparation.config import NetworkConfig, ValidateConfig
    from cadd_structure.preparation.integrity import verify
    from cadd_structure.preparation.model import Model
    from cadd_structure.preparation.network import NetworkWorkflow
    from cadd_structure.preparation.operations import ValidateWorkflow
    from cadd_structure.preparation.package import unpack

    source = _ribonuclease(evidence, execute)
    package = source.paths["prepared_package"]
    initial = file_sha256(package)
    cfg = NetworkConfig(
        bundle=package,
        engine="pdb2pqr",
        scope="complex",
        run_directory=tmp_path / "paired",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = NetworkWorkflow(cfg)
    job = workflow.prepare_job()
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED
    job.status = result.status
    assert result.metrics["applied_edits"] == 0 and result.metrics["status"] == "incompatible"
    assert result.metrics["hydroxyl_candidates"] > 0
    draft = actions.hydroxyl_draft(job, result)
    assert draft.pop("__gui_source_job_ids") == [job.id]
    assert not draft.get("hydroxyl_edits") and draft["expected_sha256"] == initial
    assert draft["purpose"] == "comparison"
    data = actions.review_data(job, result)
    assert data["package_sha256"] == initial
    assert data["kind"] == "hydroxyl" and data["report"]["warnings"]
    site = "md:A:100:HG1"
    row = next(r for r in data["report"]["candidates"] if r["site"] == site)
    scene = actions.hydroxyl_scene(job, result, site)
    assert scene["before"] != scene["after"] and scene["site"] == site
    with pytest.raises(ValueError, match="Unknown"):
        actions.hydroxyl_scene(job, result, "a1")

    with pytest.raises(ReviewRequired, match="only reviewed"):
        execute(DeriveWorkflow, DeriveConfig(**draft, hydroxyl_edits={"a1": "Unapproved"}))
    child = execute(
        DeriveWorkflow,
        DeriveConfig(
            **draft, hydroxyl_edits={site: "Test transfer of one generated hydrogen orientation"}
        ),
    )
    assert file_sha256(package) == initial
    first = Model.model_validate_json(source.paths["model"].read_bytes())
    second = Model.model_validate_json(child.paths["model"].read_bytes())
    assert second.links == first.links and second.atoms.keys() == first.atoms.keys()
    assert {uid for uid, a in first.atoms.items() if a != second.atoms[uid]} == {site}
    assert list(second.atoms[site].xyz) == row["xyz_after"]
    assert second.history[-1]["operation"] == "hydroxyl_rotations"
    assert child.metrics["waters"] == 101 and child.metrics["hydroxyl_rotations"] == 1
    for role in ("protonation_states", "reference_ligand"):
        assert source.paths[role].read_bytes() == child.paths[role].read_bytes()

    original = Path(draft["network_proposal"])
    original.write_bytes(original.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="artifact changed"):
        actions.hydroxyl_draft(job, result)
    shutil.rmtree(source.root)
    shutil.rmtree(cfg.run_directory)
    check = execute(ValidateWorkflow, ValidateConfig(bundle=child.paths["prepared_package"]))
    assert check.metrics["integrity"] == "passed"
    tampered = unpack(child.paths["prepared_package"], tmp_path / "tampered")
    control = tampered.paths["network_control"]
    control.write_bytes(tampered.paths["network_proposal"].read_bytes())
    with pytest.raises(ValueError, match="Archived PDB2PQR evidence"):
        verify(tampered)


def test_cdk2_guide_uses_pinned_model_and_original_stems(evidence, execute):
    from cadd_structure.preparation.acquisition import FetchWorkflow
    from cadd_structure.preparation.config import FetchConfig, InspectConfig, ModellingConfig
    from cadd_structure.preparation.modelling import ModellingWorkflow
    from cadd_structure.preparation.operations import InspectWorkflow

    if not (cache := os.environ.get("CADD_STRUCTURE_GUIDE_CACHE")) or not os.environ.get(
        "CADD_STRUCTURE_PROMOD3_PYTHON"
    ):
        pytest.skip("Set the offline guide cache and isolated ProMod3 worker")
    pins = read_json(BENCHMARKS / "predictions.json")["P24941"]
    review = {
        "metadata_sha256": pins["prediction_metadata"],
        "api_plddt": pins["api_plddt"],
        "model_plddt": pins["model_plddt"],
    }
    fetched = execute(
        FetchWorkflow,
        FetchConfig(
            provider="alphafold",
            identifier="P24941",
            include_pae=True,
            expected_sha256=pins["source"],
            confidence_review=review,
            cache_dir=cache,
            offline=True,
        ),
    )
    for role in ("source", "prediction_metadata", "predicted_error"):
        assert file_sha256(fetched.paths[role]) == pins[role]
    common = {
        "chain": "A",
        "guide": {
            "first_label_seq": 1,
            "reason": "Retrospective closure test with uncertain donor and possible training overlap.",
        },
        "guide_path": fetched.paths["source"],
        "guide_record": fetched.paths["source_record"],
        "guide_metadata_path": fetched.paths["prediction_metadata"],
        "guide_pae_path": fetched.paths["predicted_error"],
    }
    case = {
        "input_path": panel_file(evidence, "1aq1.cif.gz"),
        "selection": {"assembly": "deposited"},
        "loop": {"left": "A:35", "right": "A:44", "sequence": "RLDTETEG"},
        **common,
    }
    wrong = {**case, "guide_pae_path": common["guide_metadata_path"]}
    with pytest.raises(ValueError, match="PAE|evidence|prediction|error"):
        execute(ModellingWorkflow, ModellingConfig(**wrong))
    result = execute(ModellingWorkflow, ModellingConfig(**case))
    report = read_json(result.paths["modelling_report"])
    assert len(report["members"]) == 1
    guide = report["plan"]["guide"]
    assert guide["source"]["confidence_review"] == review
    assert guide["source"]["data_usage"][0]["name"] == "CC-BY-4.0"
    assert b"CC-BY-4.0" in result.paths["candidate_1"].read_bytes()
    assert guide["pae_label_seq_order"] == list(range(34, 46))
    assert guide["donor"]["entry"] == "AF-P24941-F1"
    assert min(r["source_plddt"] for r in guide["positions"]) < 60
    assert all(file_sha256(result.paths[key]) == sha for key, sha in guide["files"].items())
    assert "frag_db.dat" not in report["software"]["data_sha256"]
    assert report["trials"][0]["guide_displacement"]["backbone_sites"] == 32
    original = load_model(case["input_path"])
    select(original, Selection(**case["selection"]))
    model = load_model(
        result.paths["candidate_1"], "modelled", record=result.paths["source_record_1"]
    )
    before, after = original.atoms, model.atoms
    assert len(after) > len(before) and all(
        site.xyz == after[key].xyz for key, site in before.items()
    )
    assert all(r.source_plddt is None for r in model.residues)
    assert sum(r.kind == "water" for r in model.residues) == 125
    details = execute(
        InspectWorkflow,
        InspectConfig(
            input_path=result.paths["candidate_1"],
            source_record=result.paths["source_record_1"],
            source_kind="modelled",
            geometry_checks=["ramachandran"],
        ),
    )
    inspection = read_json(details.paths["inspection"])
    assert inspection["modelling"]["plan"]["guide"] == guide
    assert "88.44,88.46" in (details.root / "views/confidence_review.csv").read_text()
    assert "AF-P24941-F1" in (details.root / "views/guide.csv").read_text()
    if os.environ.get("CADD_STRUCTURE_CCTBX_PYTHON"):
        glu = inspection["geometry"]["checks"]["ramachandran"]["observations"]["A:42"]
        assert glu["outlier"] and glu["site_origins"] == ["modelled"]

    with pytest.raises(ReviewRequired, match="No candidate met") as exc:
        execute(
            ModellingWorkflow,
            ModellingConfig(
                **common,
                input_path=panel_file(evidence, "1hck.cif.gz"),
                selection={"assembly": "deposited", "alternatives": {"A:131": "A"}},
                loop={"left": "A:36", "right": "A:41", "sequence": "LDTE"},
            ),
        )
    issue = exc.value.issues[0]
    assert issue["guide"]["source"]["confidence_review"] == review
    assert issue["search"]["closed"] == 0 and not issue["trials"]


@pytest.mark.parametrize(
    ("code", "sites", "pairs", "waters"), [("3a1r", 2209, 119, 92), ("4fc1", 805, 37, 42)]
)
def test_neutron_observations_survive_offline_preparation(
    evidence, execute, code, sites, pairs, waters
):
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.model import Model
    from cadd_structure.preparation.operations import ValidateWorkflow

    source = panel_file(evidence, code + ".cif.gz")
    original = load_model(source)
    out = execute(
        PrepareWorkflow, PrepareConfig(input_path=source, selection={"assembly": "deposited"})
    )
    archived = Model.model_validate_json(out.paths["model"].read_bytes())
    assert len(archived.atoms) == sites and archived.atoms == original.atoms
    assert out.metrics["waters"] == waters
    if code == "4fc1":
        import csv

        row = read_json(out.paths["water_annotations"])["waters"]["A:1002"]
        pair = next(p for p in row["directional_pairs"] if p["partners"] == ["A:45", "A:46"])
        incoming, outgoing = pair["directions"]
        assert incoming["isotope"] == outgoing["isotope"] == "D"
        assert incoming["acceptor"] == row["oxygen_id"] == outgoing["donor"]
        assert incoming["hydrogen"] == "a658" and outgoing["hydrogen"] == "a684"
        assert incoming["angle_degrees"] == pytest.approx(161.78, abs=0.01)
        assert outgoing["angle_degrees"] == pytest.approx(170.95, abs=0.01)
        with (out.paths["gui_analysis_manifest"].parent / "water_pairs.csv").open() as stream:
            pairs_view = list(csv.DictReader(stream))
        assert any(
            r["water"] == "A:1002" and r["first_h"] == "a658" and r["second_h"] == "a684"
            for r in pairs_view
        )
    assert "complex" not in out.paths and "H/D" in out.unavailable["complex"]
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=out.paths["prepared_package"]))
    report = read_json(checked.paths["validation_report"])
    assert len(report["isotopes"]["exchange_pairs"]) == pairs
    assert report["readiness"]["md"]["status"] == "blocked"
    if find_spec("cadd_md"):
        with pytest.raises(ReviewRequired, match="isotope|Isotop"):
            execute(
                PrepareWorkflow,
                PrepareConfig(
                    input_path=source,
                    selection={"assembly": "deposited"},
                    hydrogen_placement="md",
                    termini_policy="charged",
                ),
            )


def test_neutron_private_analysis_replays_without_relabelling_source(evidence, execute):
    pytest.importorskip("propka")
    from cadd_structure.preparation.config import ValidateConfig
    from cadd_structure.preparation.operations import ValidateWorkflow

    path = panel_file(evidence, "4fc1.cif.gz")
    prep = execute(
        PrepareWorkflow,
        PrepareConfig(input_path=path, selection={"assembly": "deposited"}, predict_pka=True),
    )
    policy = read_json(prep.paths["pka_report"])["isotope_projection"]
    assert len(policy["omitted_hydrogen_sites"]) == 436
    assert len(policy["water_aliases"]) == 42 and policy["water_aliases"]["A:1001"] == [
        "DOD",
        "HOH",
    ]
    assert b"DOD" in prep.paths["prepared_mmcif"].read_bytes()
    result = execute(
        ValidateWorkflow,
        ValidateConfig(bundle=prep.paths["prepared_package"], geometry_checks=["ramachandran"]),
    )
    validated = read_json(result.paths["validation_report"])
    assert validated["geometry"]["isotope_projection"]["water_aliases"] == {}
    if os.environ.get("CADD_STRUCTURE_CCTBX_PYTHON"):
        assert validated["geometry"]["checks"]["ramachandran"]["examined"] == 44


def test_neutron_negative_occupancy_and_propka_diagnostics(evidence, execute):
    pytest.importorskip("propka")
    from cadd_structure.preparation.config import InspectConfig
    from cadd_structure.preparation.operations import InspectWorkflow

    path = panel_file(evidence, "3kkx.cif.gz")
    settings = {"input_path": path, "selection": {"assembly": "deposited"}}
    out = execute(InspectWorkflow, InspectConfig(**settings, predict_pka=True))
    report = read_json(out.paths["inspection"])
    assert len(report["isotopes"]["negative_occupancy"]) == 111
    assert report["states"]["A:3"]["state"] is None
    assert report["states"]["A:17"]["state"] is None
    assert report["states"]["A:10"]["state"] == "HID"
    assert report["prediction"]["engine_warnings"]
    assert "HIS  96" in (out.root / "views/pka_warnings.csv").read_text()
    with pytest.raises(ReviewRequired, match="attachment"):
        execute(PrepareWorkflow, PrepareConfig(**settings))


@pytest.mark.parametrize(
    ("code", "complete_pairs", "alternatives"), [("8rli", 18, 27), ("8rlh", 9, 20)]
)
def test_mixed_neutron_conformations_remain_under_review(
    evidence, execute, code, complete_pairs, alternatives
):
    from cadd_structure.preparation.config import InspectConfig
    from cadd_structure.preparation.operations import InspectWorkflow

    path = panel_file(evidence, code + ".cif.gz")
    settings = {"input_path": path, "selection": {"assembly": "deposited"}}
    out = execute(InspectWorkflow, InspectConfig(**settings))
    report = read_json(out.paths["inspection"])
    assert len(report["isotopes"]["exchange_pairs"]) == complete_pairs
    assert sum(issue["code"] == "altloc_choice" for issue in report["issues"]) == alternatives
    with pytest.raises(ReviewRequired, match="conformation"):
        execute(PrepareWorkflow, PrepareConfig(**settings))


@pytest.mark.parametrize(
    ("name", "contacts", "water_targets", "self_images"),
    [("1crn", 44, 0, 0), ("3ptb", 64, 13, 0), ("1rob", 124, 38, 0), ("1ake", 337, 165, 5)],
)
def test_explicit_crystal_image_distances(
    evidence, monkeypatch, name, contacts, water_targets, self_images
):
    pytest.importorskip("scipy.spatial")
    monkeypatch.syspath_prepend(str(BENCHMARKS))
    import packing

    path = panel_file(evidence, name + ".cif.gz")
    result = packing.check(path, PANEL[path.name])
    assert result["status"] == "matched"
    assert result["directed_contacts"] == contacts
    assert result["water_targets"] == water_targets
    assert result["own_images"] == self_images
    assert result["max_difference_angstrom"] < 1e-6
