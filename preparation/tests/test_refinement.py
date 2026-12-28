"""MD contract tests on a synthetic alanine tripeptide, ethanol and a water."""

import json
import shutil
from pathlib import Path

import pytest
from caddforge.core import JobStatus
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import (
    MINIMIZATION_INPUTS,
    AdoptConfig,
    DeriveConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.displacement import displacement
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import (
    AdoptWorkflow,
    DeriveWorkflow,
    PrepareWorkflow,
    ValidateWorkflow,
)
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.refinement import _positions
from cadd_structure.preparation.runtime import ReviewRequired

EXAMPLES = Path(__file__).parents[1] / "examples"


def test_displacement_keeps_parent_precision_and_separates_origins(cif):
    model = load_model(cif)
    before = {uid: site.xyz for uid, site in model.atoms.items()}
    mapping = {uid: {"region": "pocket_backbone", "mobility": "free"} for uid in before}
    for site in model.atoms.values():
        site.xyz = (site.xyz[0] + 1, *site.xyz[1:])
    report = displacement(model, before, mapping, None)
    assert report["groups"]["global_heavy"]["raw"]["rmsd"] == pytest.approx(1.0)
    assert report["groups"]["global_heavy"]["fitted"]["max"] < 1e-6
    # The least-squares report never edits the stored frame.
    assert next(iter(model.atoms.values())).xyz[0] == pytest.approx(2.123456)
    mapping[next(iter(before))]["mobility"] = "fixed"
    with pytest.raises(ValueError, match="Fixed site"):
        displacement(model, before, mapping, None)


def test_md_arrays_are_exact_and_finite(tmp_path):
    np = pytest.importorskip("numpy")
    path = tmp_path / "positions.npy"
    for data in [
        np.zeros((3, 3)),
        np.full((2, 3), float("nan")),
        np.zeros((2, 3), np.float32),
        np.empty((2, 3), object),
    ]:
        np.save(path, data)
        with pytest.raises(ValueError):
            _positions(path, 2)
    np.save(path, np.zeros((2, 3)))
    assert _positions(path, 2).shape == (2, 3)
    path.write_bytes(path.read_bytes() + b"extra")
    with pytest.raises(ValueError):
        _positions(path, 2)


def _minimize(tmp_path, execute, mode, *, thresholds=None, constraints="none"):
    pytest.importorskip("cadd_md")
    pytest.importorskip("openmm")
    if not all(
        shutil.which(exe) for exe in ["tleap", "pdb4amber", "antechamber", "parmchk2", "sqm"]
    ):
        pytest.skip("Install the AmberTools CPU executables for an actual minimization")
    from cadd_md.minimize.config import MinimizeConfig
    from cadd_md.minimize.workflow import MinimizeWorkflow

    parent = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=EXAMPLES / "peptide-ethanol.pdb",
            source_kind="modelled",
            selection={"reference_ligand": "B:1"},
            ligand_sdf=EXAMPLES / "ethanol.sdf",
            sdf_mode="same_frame",
            hydrogen_placement="md",
            termini_policy="charged",
        ),
    )
    p = parent.paths
    cfg = MinimizeConfig(
        complex_pdb_path=p["complex"],
        ligand_path=p["reference_ligand"],
        ligand_atom_map_path=p["ligand_atom_map"],
        protein_states_path=p["complex_protein_states"],
        protein_links_path=p["complex_protein_links"],
        ligand_net_charge=0,
        lig_resname="LIG",
        mode=mode,
        constraints=constraints,
        quality_thresholds=thresholds or {},
        run_directory=tmp_path / "md",
        registry_path=tmp_path / "registry.db",
    )
    workflow = MinimizeWorkflow(cfg)
    result = workflow.run(workflow.prepare_job())
    assert result.status == JobStatus.COMPLETED, result.metrics
    if not thresholds:
        assert result.metrics["quality_passed"] == 1, result.extra
    roles = {"complex": "minimized_complex", "ligand": "minimized_ligand"}
    config = AdoptConfig(
        bundle=p["prepared_package"],
        mode=mode,
        constraints=constraints,
        **{
            field: result.paths[roles.get(key, key)]
            for key, (field, _) in MINIMIZATION_INPUTS.items()
        },
    )
    return parent, config, result


@pytest.mark.external
@pytest.mark.parametrize(
    "mode",
    [
        "ligand_only",
        "sidechains_free_backbone_fixed",
        "sidechains_free_backbone_restrained",
        "pocket_restrained",
        "pocket_free_shell_restrained",
    ],
)
def test_minimization_and_replay(mode, tmp_path, execute):
    parent, config, result = _minimize(tmp_path, execute, mode)
    initial = file_sha256(config.bundle)
    child = execute(AdoptWorkflow, config)
    assert child.metrics["atoms"] == parent.metrics["atoms"] == 43
    assert child.metrics["waters"] == 1
    report = read_json(child.paths["refinement_report"])
    assert report["mode"] == mode
    assert report["connectivity"]["mapped_bonds"] == child.metrics["mapped_bonds"] > 0
    assert report["connectivity"]["simulation_only_water_bonds"] == 2
    assert len(report["simulation_only_water_hydrogens"]) == 2
    assert report["parent_sha256"] == initial == file_sha256(config.bundle)
    moves = read_json(child.paths["displacement_report"])
    assert len(moves["sites"]) == 43
    assert all(
        row["before"] == row["after"] for row in moves["sites"] if row["mobility"] == "fixed"
    )
    assert moves["groups"]["ligand"]["raw"]["max"] > 0
    assert moves["groups"]["global_heavy"]["raw"]["rmsd"] == pytest.approx(
        result.metrics["overall_heavy_atom_rmsd_angstrom"]
    )
    for role in ("protonation_states", "original", "repair_protein_links"):
        assert child.paths[role].read_bytes() == parent.paths[role].read_bytes()
    assert (
        read_json(child.paths["prepared_manifest"])["microstate_sha256"]
        == read_json(parent.paths["prepared_manifest"])["microstate_sha256"]
    )
    relocated = tmp_path / "relocated.zip"
    shutil.copyfile(child.paths["prepared_package"], relocated)
    (tmp_path / "md").rename(tmp_path / "unavailable")
    parent.root.rename(tmp_path / "old")
    child.root.rename(tmp_path / "prior")
    assert (
        execute(ValidateWorkflow, ValidateConfig(bundle=relocated)).metrics["integrity"] == "passed"
    )
    docking = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=relocated,
            purpose="docking",
            water_decisions=[
                {"action": "remove", "water_id": "C:1", "reason": "test docking variant"}
            ],
        ),
    )
    assert docking.metrics["waters"] == 0


@pytest.mark.external
def test_failure_injection_blocks_coordinate_transfer(tmp_path, execute):
    np = pytest.importorskip("numpy")
    parent, config, result = _minimize(tmp_path, execute, "ligand_only")
    initial = file_sha256(config.bundle)

    def rejected(field, replacement, match):
        trial = config.model_copy(update={field: replacement})
        with pytest.raises((ReviewRequired, ValueError), match=match):
            execute(AdoptWorkflow, trial)

    rejected("candidate_path", result.paths["minimized_protein"], "complete")
    rejected("mode", "pocket_restrained", "mode")
    rejected("candidate_states", parent.paths["complex_protein_states"], "protein_states")
    rejected("constraints", "mobile_hbonds", "constraint")
    coords = np.load(config.coordinates_path, allow_pickle=False)
    coords[0, 0] += 0.00001
    path = tmp_path / "moved.npy"
    np.save(path, coords)
    rejected("coordinates_path", path, "Fixed atoms")
    for field, edit, match in [
        ("result_path", lambda r: r.update(status="FAILED"), "successfully"),
        ("regions_path", lambda r: r["atoms"][0].update(mobility="free"), "mobility"),
        ("mapping_path", lambda r: r["input_atom_indices"].__setitem__(0, 4), "atom maps"),
        ("preparation_path", lambda r: r.update(topology_sha256="0" * 64), "checksum"),
        ("candidate_links", lambda r: r.update(source_sha256="1" * 64), "protein_links"),
    ]:
        obj = read_json(getattr(config, field))
        edit(obj)
        path = tmp_path / (field + ".json")
        path.write_text(json.dumps(obj))
        rejected(field, path, match)
    assert initial == file_sha256(config.bundle)
    assert not list(tmp_path.glob("adopt*/prepared.zip"))


@pytest.mark.external
def test_reported_convergence_and_contacts_are_independently_checked(tmp_path, execute):
    _, config, _ = _minimize(tmp_path, execute, "ligand_only")
    report = read_json(config.diagnostics_path)
    path = tmp_path / "diagnostics.json"
    report["final"]["geometry"]["closest_nonbonded_contact"] = None
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="contacts"):
        execute(AdoptWorkflow, config.model_copy(update={"diagnostics_path": path}))
    report = read_json(config.diagnostics_path)
    result = read_json(config.result_path)
    report["tolerance_kj_mol_nm"] = 1e-10
    for obj in (report["convergence"], result["extra"]["convergence"], report["final"]):
        obj["projected_mobile_force_rms_kj_mol_nm"] = 0.0
    path.write_text(json.dumps(report))
    result_path = tmp_path / "result.json"
    result_path.write_text(json.dumps(result))
    with pytest.raises(ReviewRequired, match="independent force"):
        execute(
            AdoptWorkflow,
            config.model_copy(update={"diagnostics_path": path, "result_path": result_path}),
        )


@pytest.mark.external
def test_reviewed_quality_flags_remain_visible_on_descendants(tmp_path, execute):
    _, config, result = _minimize(
        tmp_path,
        execute,
        "ligand_only",
        thresholds={"allowed_vdw_overlap_angstrom": 0.0, "ligand_rmsd_angstrom": 1e-5},
    )
    codes = {v["code"] for v in result.extra["quality_flags"]}
    assert "large_ligand_rmsd" in codes and "residual_one_four_overlaps" in codes
    with pytest.raises(ReviewRequired, match="rationale"):
        execute(AdoptWorkflow, config)
    reasons = {
        code: f"Artificially strict threshold for transport test of {code}" for code in codes
    }
    child = execute(AdoptWorkflow, config.model_copy(update={"reviewed_flags": reasons}))
    dry = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=child.paths["prepared_package"],
            purpose="docking",
            water_decisions=[{"action": "remove", "water_id": "C:1", "reason": "test variant"}],
        ),
    )
    verified = execute(ValidateWorkflow, ValidateConfig(bundle=dry.paths["prepared_package"]))
    for seen in (child, dry, verified):
        assert seen.metrics["reviewed_md_flags"] == len(codes)
        issues = read_json(seen.paths["validation_report"])["issues"]
        flags = {v["evidence"]["code"]: v for v in issues if v["code"] == "reviewed_md_flag"}
        assert {k: v["evidence"]["rationale"] for k, v in flags.items()} == reasons
        pairs = flags["residual_one_four_overlaps"]
        assert pairs["ids"] and pairs["severity"] == "warning"
        assert pairs["ids"][0] in (seen.root / "views/md_contacts.csv").read_text()
        assert reasons["large_ligand_rmsd"] in (seen.root / "views/refinement.csv").read_text()
    assert dry.metrics["waters"] == 0


def test_refinement_rejects_extra_or_missing_sulfur_link_by_identity(tmp_path):
    import io

    from .conftest import atom

    app = pytest.importorskip("openmm.app")
    from cadd_structure.preparation.formats import project
    from cadd_structure.preparation.simulation import audit_refinement

    # Two chains with a preceding hydrogen on the second sulfur. A link
    # that uses atom ordinal in place of serial can point at HB3 instead.
    source = tmp_path / "crosslink.pdb"
    source.write_text(
        "\n".join(
            [
                atom(22, "SG", "CYX", 2, (0, 0, 0), "S"),
                "TER",
                atom(55, "HB3", "CYX", 5, (3, 2, 1), "H", chain="B"),
                atom(56, "SG", "CYX", 5, (2.03, 0, 0), "S", chain="B"),
                "CONECT   22   56",
                "END",
                "",
            ]
        )
    )
    model = load_model(source)
    projection = project(model)

    def reader():
        return app.PDBFile(io.StringIO(projection.data.decode())).topology

    topology = reader()
    atoms = list(topology.atoms())
    serials = [int(a.id) for a in atoms]

    def audit():
        return audit_refinement(model, projection, None, topology, serials)

    assert audit()["mapped_bonds"] == 1
    topology.addBond(atoms[0], atoms[1])
    with pytest.raises(ReviewRequired, match="bond inventory") as caught:
        audit()
    extra = caught.value.issues
    assert [(row["code"], row["ids"]) for row in extra] == [
        ("refinement_bond_added", ["a22", "a55"])
    ]
    topology = app.Topology()
    for a in atoms:
        group = topology.addResidue("CYX", topology.addChain())
        topology.addAtom(a.name, a.element, group)
    with pytest.raises(ReviewRequired, match="bond inventory") as caught:
        audit()
    assert caught.value.issues[0]["ids"] == ["a22", "a56"]
    assert caught.value.issues[0]["code"] == "refinement_bond_lost"
