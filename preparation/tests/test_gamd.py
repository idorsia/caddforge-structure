"""The GaMD interface is opt-in. Ordinary discovery requires no MD installation."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation import consumer, gamd
from cadd_structure.preparation.config import HandoffConfig
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired


@pytest.mark.parametrize(
    "settings",
    [
        None,
        {},
        {"seed": 1},
        {"production_ns": 1},
        {"seed": True, "production_ns": 1},
        {"seed": 1, "production_ns": float("nan")},
        {"seed": 1, "production_ns": 1, "amber_mapping_path": "mine.json"},
        {"seed": 1, "production_ns": 1, "resume": True},
        {"seed": 1, "production_ns": 1, "salt_molar": -1},
    ],
)
def test_build_requires_a_typed_explicit_request(tmp_path, settings):
    (tmp_path / "archive.zip").touch()
    with pytest.raises(ValueError, match="gamd"):
        HandoffConfig(bundle=tmp_path / "archive.zip", consumer="md/gamd", gamd=settings)


def test_gamd_request_is_exclusive(tmp_path):
    (tmp_path / "archive.zip").touch()
    opts = {"bundle": tmp_path / "archive.zip", "gamd": {"production_ns": 1, "seed": 0}}
    for other in ("md/minimize", "md/plain-md", "fep/openfe-abfe"):
        with pytest.raises(ValueError, match="only for md/gamd"):
            HandoffConfig(consumer=other, **opts)
    request = HandoffConfig(consumer="md/gamd", **opts)
    assert request.gamd.model_dump(exclude_none=True) == opts["gamd"]
    with pytest.raises(ValueError, match="Only UniDock"):
        HandoffConfig(consumer="md/gamd", receptor_net_charge=0, **opts)


def test_input_and_residue_indices_are_strict_bijections():
    mapping = {
        "schema_version": 1,
        "model": "test",
        "input_sha256": "input",
        "topology_sha256": "top",
        "coordinates_sha256": "coords",
        "input_atom_indices": [2, 1, 0, None],
        "input_residue_indices": [1, 0],
    }
    inputs = SimpleNamespace(
        structure=SimpleNamespace(atoms=range(3), residues=range(2), source_sha256="input")
    )
    prepared = SimpleNamespace(
        summary={"model": "test"}, system=SimpleNamespace(getNumParticles=lambda: 4)
    )
    files = {"prepared.prmtop": "top", "prepared.inpcrd": "coords"}
    assert gamd._mapping(mapping, inputs, prepared, files) == ([2, 1, 0, None], [1, 0])
    for patch in (
        {"input_atom_indices": [2, 1, False, None]},
        {"input_atom_indices": [2, 1, 1, None]},
        {"input_atom_indices": [2, 1, 0]},
        {"input_residue_indices": [True, 0]},
        {"input_residue_indices": [0, 0]},
        {"input_sha256": "different"},
        {"coordinates_sha256": "different"},
        {"topology_sha256": "different"},
    ):
        with pytest.raises(ReviewRequired, match="correspondence"):
            gamd._mapping({**mapping, **patch}, inputs, prepared, files)


@pytest.fixture
def control(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    import gamd_control

    return gamd_control


def test_completion_keeps_replica_warnings_when_parent_has_none(control, tmp_path):
    path = tmp_path / "simulation" / "replica_0" / "results" / "gamd" / "simulation"
    path.mkdir(parents=True)
    record = path / "simulation.json"
    flags = ["unstable_calibration_total", "unstable_calibration_dihedral"]
    replica = {"replica_index": 0, "production_complete": True, "quality_flags": flags}
    record.write_text(json.dumps(replica))
    assert control._quality_flags(tmp_path, {}) == flags
    assert control._quality_flags(tmp_path, {"quality_flags": ["parent", flags[0]]}) == [
        "parent",
        *flags,
    ]
    for patch in ({"production_complete": False}, {"replica_index": 1}, {"quality_flags": "bad"}):
        record.write_text(json.dumps({**replica, **patch}))
        with pytest.raises(ValueError):
            control._quality_flags(tmp_path, {})


def test_declined_resume_preserves_each_attempt_without_rewriting_the_job(
    control, tmp_path, monkeypatch
):
    parent = tmp_path / "simulation"
    parent.mkdir()
    metadata = parent / "metadata.json"
    config = parent / "config.json"
    metadata.write_bytes(b'{"status": "RUNNING", "job_name": "original"}\n')
    config.write_bytes(b'{"resume": false}\n')
    checkpoint = parent / "pilot.chk"
    checkpoint.write_bytes(b"unchanged")
    archived = {}

    def submit():
        assert len(list(tmp_path.glob("before-resume-*"))) == len(archived) + 1
        metadata.write_text(json.dumps({"job_name": f"new-{len(archived)}"}))
        config.write_text('{"resume": true}')
        raise RuntimeError("No acknowledged handle")

    monkeypatch.setattr(control, "protocol", lambda root, resume: SimpleNamespace(resume=resume))
    monkeypatch.setitem(
        sys.modules,
        "cadd_md.gamd.workflow",
        SimpleNamespace(GaMDWorkflow=lambda cfg: SimpleNamespace(submit=submit)),
    )
    for attempt in range(2):
        prior = {p.name: p.read_bytes() for p in (metadata, config)}
        with pytest.raises(RuntimeError, match="No acknowledged handle"):
            control.simulate(tmp_path, resume=True)
        (saved,) = set(tmp_path.glob("before-resume-*")) - archived.keys()
        archived[saved] = prior
        assert json.loads(metadata.read_bytes())["job_name"] == f"new-{attempt}"
        assert json.loads(config.read_bytes())["resume"]
        assert checkpoint.read_bytes() == b"unchanged"
        assert not (tmp_path / "completion.json").exists()
    for saved, prior in archived.items():
        assert {name: (saved / name).read_bytes() for name in prior} == prior
        assert read_json(saved / "checksums.json") == {
            key: file_sha256(saved / key) for key in prior
        }
        assert not (saved / "pilot.chk").exists()


def test_resume_snapshot_rejects_an_inconsistent_parent(control, tmp_path, monkeypatch):
    parent = tmp_path / "simulation"
    parent.mkdir()
    metadata = parent / "metadata.json"
    metadata.write_bytes(b"{}")
    config = parent / "config.json"
    config.symlink_to(tmp_path / "outside.json")
    with pytest.raises(ValueError, match="regular native parent"):
        control._save_parent_records(tmp_path)
    config.unlink()
    saved = control._save_parent_records(tmp_path)
    assert read_json(saved / "checksums.json") == {"metadata.json": file_sha256(metadata)}
    copy = control.copy_verified

    def change_during_copy(source, destination):
        copy(source, destination)
        source.write_bytes(b'{"changed":true}')

    monkeypatch.setattr(control, "copy_verified", change_during_copy)
    with pytest.raises(ValueError, match="changed during"):
        control._save_parent_records(tmp_path)
    assert list(tmp_path.glob("before-resume-*")) == [saved]


def test_settings_only_allow_bound_paths(control):
    report = {"gamd": control.SETTINGS, "ligand_net_charge": 0, "lig_resname": "LIG"}
    draft = consumer.settings("md/gamd", report, control.FILES)
    assert {k for k in draft if k.endswith("_path")} == {
        "complex_pdb_path",
        "ligand_path",
        "ligand_atom_map_path",
        "protein_states_path",
        "protein_links_path",
        "amber_topology_path",
        "amber_coordinates_path",
        "amber_mapping_path",
    }
    report["gamd"] = {**control.SETTINGS, "amber_topology_path": "stale.prmtop"}
    with pytest.raises(ValueError, match="amber_topology_path"):
        consumer.settings("md/gamd", report, control.FILES)


def _native_summary(directory, pdb):
    directory.mkdir(exist_ok=True)
    files = {}
    for name in (*gamd.AMBER_FILES.values(), "physical_system.xml", "topology.pdb"):
        path = directory / name
        path.write_bytes(pdb if name == "topology.pdb" else name.encode())
        files[name] = file_sha256(path)
    return {"file_sha256": files, "topology_sha256": files["topology.pdb"]}


def test_gamd_date_change_requires_a_verified_reference_and_exact_native_files(tmp_path):
    pdb = b"REMARK   1 CREATED WITH OPENMM 8.6.1, 2026-12-31\nATOM      1  N\n"
    later = pdb.replace(b"2026-12-31", b"2027-01-01")
    original = _native_summary(tmp_path, pdb)
    stamp = gamd.verify_preparation_files(tmp_path, original)
    assert stamp == "2026-12-31"
    # Earlier inventories can supply the date only after an exact match.
    assert gamd.verify_preparation_files(tmp_path, original, original) == stamp
    reference = {**original, "topology_pdb_date": stamp}
    other = _native_summary(tmp_path, later)
    with pytest.raises(ReviewRequired, match="differs"):
        gamd.verify_preparation_files(tmp_path, other, original)
    with pytest.raises(ReviewRequired, match="changed at topology"):
        gamd.verify_preparation_files(tmp_path, original, reference)
    assert gamd.verify_preparation_files(tmp_path, other, reference) == "2027-01-01"
    assert (tmp_path / "topology.pdb").read_bytes() == later
    with pytest.raises(ReviewRequired, match="inventory"):
        gamd.verify_preparation_files(tmp_path, {**other, "topology_sha256": "stale"}, reference)
    for bad in (
        later.replace(b"2027-01-01", b"2027-02-29"),
        later.replace(b"8.6.1", b"8.6.2"),
        later.replace(b"REMARK   1", b"REMARK   2"),
        later.replace(b"  N", b"  O"),
        later + b"END\n",
    ):
        with pytest.raises(ReviewRequired, match="date|differs"):
            gamd.verify_preparation_files(tmp_path, _native_summary(tmp_path, bad), reference)
    for name in (*gamd.AMBER_FILES.values(), "physical_system.xml"):
        other = _native_summary(tmp_path, later)
        (tmp_path / name).write_bytes(b"edited")
        with pytest.raises(ReviewRequired, match="file changed"):
            gamd.verify_preparation_files(tmp_path, other, reference)
        other["file_sha256"][name] = file_sha256(tmp_path / name)
        with pytest.raises(ReviewRequired, match="differs"):
            gamd.verify_preparation_files(tmp_path, other, reference)


@pytest.mark.external
def test_native_gamd_build_and_reuse(tmp_path, monkeypatch, control):
    pytest.importorskip("cadd_md")
    pytest.importorskip("openmm")
    pytest.importorskip("parmed")
    if not all(
        shutil.which(exe) for exe in ["tleap", "pdb4amber", "antechamber", "parmchk2", "sqm"]
    ):
        pytest.skip("Install AmberTools CPU executables to build a GaMD system")
    from cadd_md.gamd import GaMDConfig
    from cadd_md.gamd.preparation import prepare_system

    original = tmp_path / "producer"
    control.prepare(original)
    moved = tmp_path / "moved"
    original.rename(moved)
    settings = control.checked_inputs(moved)
    handoff = moved / "handoff"
    inventory = read_json(handoff / "gamd_inventory.json")
    report = read_json(handoff / "handoff.json")
    assert str(tmp_path) not in json.dumps(inventory)
    assert report["calculation"] == "untested"
    assert report["mapped_atoms"] == 45
    assert report["mapped_bonds"] == 42
    assert report["retained_waters"] == ["C:1"]
    assert inventory["water_indices"].keys() == {"C:1"}
    water = inventory["water_indices"]["C:1"]
    assert water["oxygen"] in inventory["site_indices"].values()
    assert water["virtual"] not in inventory["site_indices"].values()
    assert inventory["sodium"] == inventory["chloride"] > 0
    assert inventory["bulk_waters"] > 0
    assert report["particles"] == (
        46 + 4 * inventory["bulk_waters"] + inventory["sodium"] + inventory["chloride"]
    )
    assert report["model_hash"] == inventory["model_hash"]
    sha = file_sha256(handoff / "handoff.json")
    other = tmp_path / "fresh"
    with pytest.raises(ValueError, match="supplied digest"):
        control.reuse(other, moved, "0" * 64)
    assert not other.exists()
    control.reuse(other, moved, sha)
    assert {p.name for p in other.iterdir()} == {"derive", "handoff"}
    assert [p.name for p in (other / "derive").iterdir()] == ["prepared.zip"]
    assert (
        control.reviewed_source(other)[0].source_sha256
        == control.reviewed_source(moved)[0].source_sha256
    )
    assert control.protocol(other).amber_topology_path.parent == other / "handoff"
    with pytest.raises(ValueError, match="independent"):
        control.reuse(other, moved, sha)
    with pytest.raises(ValueError, match="independent"):
        control.reuse(moved / "child", moved, sha)
    with monkeypatch.context() as env:
        env.chdir(handoff)
        cfg = GaMDConfig(**read_json(Path("consumer.json")))
    # Core assigns a random display name to each new configuration.
    assert cfg == GaMDConfig(**settings, job_name=cfg.job_name)
    assert cfg.amber_topology_path.is_relative_to(moved)
    assert cfg.seed == 41
    assert cfg.production_ns == 0.01
    assert control.protocol(moved).phases.pilot_npt_ns == 1.5
    assert file_sha256(cfg.amber_topology_path) == inventory["file_sha256"]["prepared.prmtop"]
    assert file_sha256(cfg.amber_coordinates_path) == inventory["file_sha256"]["prepared.inpcrd"]
    reopened = prepare_system(cfg, tmp_path / "read", cfg.seed)
    assert reopened.summary["commands"] == []
    assert reopened.summary["model_hash"] == inventory["model_hash"]
    assert inventory["topology_pdb_date"]
    assert gamd.verify_preparation_files(tmp_path / "read", reopened.summary, inventory)
    slot = reopened.system.getVirtualSite(water["virtual"])
    assert water["oxygen"] in {slot.getParticle(i) for i in range(slot.getNumParticles())}
    mapping = read_json(cfg.amber_mapping_path)
    indices = mapping["input_atom_indices"]
    indices[1], indices[2] = indices[2], indices[1]
    cfg.amber_mapping_path.write_text(json.dumps(mapping))
    with pytest.raises(ValueError, match="handoff changed"):
        control.reuse(tmp_path / "changed", moved, sha)
    assert not (tmp_path / "changed").exists()
    with pytest.raises(ValueError, match="handoff changed"):
        control.checked_inputs(moved)
    with pytest.raises(ValueError, match="correspondence"):
        prepare_system(cfg, tmp_path / "corrupted", cfg.seed)


def test_apo_and_complex_drafts_cannot_be_interchanged(control):
    receptor = {
        key: value
        for key, value in control.FILES.items()
        if key not in {"complex", "reference_ligand", "ligand_atom_map"}
    }
    receptor["receptor"] = "receptor.pdb"
    record = {"lig_resname": None, "ligand_net_charge": None, "gamd": control.SETTINGS}
    apo = consumer.settings("md/gamd", record, receptor)
    assert apo["protein_pdb_path"] == "receptor.pdb"
    assert {"complex_pdb_path", "ligand_path", "ligand_atom_map_path"}.isdisjoint(apo)
    with pytest.raises(ValueError, match="apo GaMD"):
        consumer.settings("md/gamd", record, control.FILES)
    with pytest.raises(ValueError, match="substitute"):
        consumer.settings("md/gamd", {**record, "lig_resname": "LIG"}, receptor)
    with pytest.raises(ValueError, match="complete complex"):
        consumer.settings("md/openbpmd", record, receptor)


def test_broken_md_config_view_reports_compatibility_problem(monkeypatch):
    def incompatible(*args):
        return SimpleNamespace().terminal_oxt

    monkeypatch.setattr(gamd, "_build", incompatible)
    with pytest.raises(ReviewRequired, match="complex reader does not provide terminal_oxt"):
        gamd.build(None, None, None, {}, {"residue": "B:1"}, None, None)
    # Unrelated programmer errors and other readers must not be hidden.
    with pytest.raises(AttributeError):
        gamd.build(None, None, None, {}, None, None, None)


@pytest.mark.external
def test_apo_system_preserves_the_water_and_uses_protein_input(tmp_path, control):
    pytest.importorskip("cadd_md")
    pytest.importorskip("openmm")
    pytest.importorskip("parmed")
    if not all(shutil.which(exe) for exe in ["tleap", "pdb4amber"]):
        pytest.skip("Install AmberTools CPU executables to build an apo GaMD system")
    from cadd_md.gamd import GaMDConfig

    from cadd_structure.preparation.config import DeriveConfig, PrepareConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow
    from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow

    parent = control._execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=control.EXAMPLES / "peptide-ethanol.pdb",
            selection={"exclude": {"B:1": "Synthetic apo control"}},
            source_kind="modelled",
            hydrogen_placement="md",
            termini_policy="charged",
            complete_waters=True,
        ),
        tmp_path,
    )
    child = control._execute(
        DeriveWorkflow,
        DeriveConfig(bundle=parent["prepared_package"], purpose="md"),
        tmp_path,
    )
    checked = control._execute(
        HandoffWorkflow,
        HandoffConfig(
            bundle=child["prepared_package"],
            consumer="md/gamd",
            gamd={**control.SETTINGS, "salt_molar": 0.0},
        ),
        tmp_path,
    )
    assert {"reference_ligand", "complex", "ligand_atom_map"}.isdisjoint(checked)
    report = read_json(checked["handoff_report"])
    assert report["projection"] == "receptor"
    assert report["parameter_reuse"] == "verified"
    cfg = GaMDConfig(**consumer.settings("md/gamd", report, checked))
    assert cfg.protein_pdb_path == checked["receptor"]
    assert cfg.complex_pdb_path is None and cfg.ligand_path is None
    assert file_sha256(cfg.protein_pdb_path) == file_sha256(child["receptor"])
    assert file_sha256(cfg.protein_states_path) == file_sha256(child["receptor_protein_states"])
    assert file_sha256(cfg.protein_links_path) == file_sha256(child["receptor_protein_links"])
    inventory = read_json(checked["gamd_inventory"])
    assert len(inventory["site_indices"]) == 36
    assert inventory["water_indices"].keys() == {"C:1"}
    assert "generated_parameters" not in inventory
    assert "antechamber" not in inventory["commands"]
    assert inventory["bulk_waters"] > 0
    assert inventory["chloride"] == inventory["sodium"] == 0


@pytest.fixture
def audit(control):
    import audit_gamd

    return audit_gamd


def test_audit_requires_the_native_openmm_cpu_setting(audit):
    record = {"platform": "CPU", "platform_properties": {"Threads": "2"}}
    assert audit._cpu_threads(record) == 2
    for value in (None, 1, True, "", "0", "-2", "3.5", "2 "):
        with pytest.raises(ValueError, match="thread count"):
            audit._cpu_threads({**record, "platform_properties": {"Threads": value}})
    for patch in ({"platform": "CUDA"}, {"platform_properties": {}}, {"platform_properties": []}):
        with pytest.raises(ValueError, match="thread count"):
            audit._cpu_threads({**record, **patch})


def test_restart_restores_separate_pilot_and_replica_thread_counts(audit, tmp_path, monkeypatch):
    np = pytest.importorskip("numpy")
    source = tmp_path / "restart-input"
    source.mkdir()
    manifest = {"parameter_id": "original", "parameters": {}, "chunks": []}
    (source / "committed.json").write_text(json.dumps(manifest))
    (source / "boost_parameters.json").write_text("{}")
    pilot = tmp_path / "pilot"
    pilot.mkdir()
    (pilot / "pilot.chk").write_bytes(b"pilot")
    journal = {"checkpoint": "pilot.chk", "checkpoint_sha256": file_sha256(pilot / "pilot.chk")}
    (pilot / "pilot_progress.json").write_text(json.dumps(journal))
    calibration = {"platform": "CPU", "platform_properties": {"Threads": "2"}, "box_nm": np.eye(3)}
    inventory = {
        "model": "test",
        "model_hash": "model",
        "validation": {},
        "site_indices": {"site": 0},
        **_native_summary(tmp_path / "handoff", b"fixture"),
    }

    def prepare(config, directory, seed):
        summary = {**inventory, **_native_summary(directory, b"fixture")}
        return SimpleNamespace(summary={**summary, "commands": [], "status": "completed"})

    control = {"parameter_id": "original", "cpu_threads": 3}
    original = control, np.zeros((2, 1, 3)), [{}, {}]
    calls = []

    def restore_pilot(*args):
        calls.append(("pilot", args[-1]))
        return calibration

    def restore_replica(*args):
        calls.append(("replica", args[-1]))

    monkeypatch.setitem(
        sys.modules,
        "cadd_md.gamd.engine",
        SimpleNamespace(run_pilot=restore_pilot, run_replica=restore_replica),
    )
    monkeypatch.setitem(
        sys.modules, "cadd_md.gamd.preparation", SimpleNamespace(prepare_system=prepare)
    )
    monkeypatch.setattr(audit, "protocol", lambda *args, **kwargs: SimpleNamespace())
    monkeypatch.setattr(audit, "_trajectory", lambda *_: original)
    monkeypatch.setattr(audit, "_check_chunks", lambda *args, **kwargs: 1)
    args = tmp_path, SimpleNamespace(seed=41), pilot, calibration, inventory, [], original
    monkeypatch.setattr(audit.os, "sched_getaffinity", lambda _: {0, 1}, raising=False)
    with pytest.raises(ValueError, match="thread allocation"):
        audit._restart(*args)
    assert not (tmp_path / "restart").exists()
    monkeypatch.setattr(audit.os, "sched_getaffinity", lambda _: {0, 1, 2})
    assert audit._restart(*args)["recovered_frames"] == 1
    assert calls == [("pilot", 2), ("replica", 3)]


def test_pilot_screen_uses_block_means_and_requires_the_full_window(audit):
    def journal(values):
        return {
            "elapsed_ns": len(values) / 2,
            "blocks": [
                {"volumes_nm3": [v] * 50, "volume_nm3": v, "energy_kj_mol": -5} for v in values
            ],
        }

    assert audit._volume(journal([50, 50, 50])) == ([50, 50, 50], 0.0)
    assert audit._volume(journal([54, 50, 50, 50]))[-1] == 0
    with pytest.raises(ValueError, match="volume screen"):
        audit._volume(journal([54, 50, 50]))
    with pytest.raises(ValueError, match="Incomplete"):
        audit._volume(journal([50, 50]))
    stale = journal([50, 50, 50])
    stale["blocks"][-1]["volumes_nm3"][2] = 30
    with pytest.raises(ValueError, match="observations"):
        audit._volume(stale)


def test_xtc_water_check_tolerates_rounding_and_periodic_images(audit):
    np = pytest.importorskip("numpy")
    x = 0.137120510 / 2
    y = (0.087243313**2 - x**2) ** 0.5
    water = np.array([[0, 0, 0], [x, y, 0], [-x, y, 0], [0, 2 * y * 0.1477206095, 0]])
    frames = np.round(np.array([water, (water + 1.999) % 2]), decimals=3)
    ids = [0, 1, 2, 3]
    assert audit._water_geometry(frames, ids, np.eye(3) * 2) < 0.0018
    with pytest.raises(ValueError, match="OPC"):
        audit._water_geometry(frames, [0, 1, 3, 2], np.eye(3) * 2)
    frames[-1, 3, 2] += 0.004
    with pytest.raises(ValueError, match="OPC"):
        audit._water_geometry(frames, ids, np.eye(3) * 2)


def test_snapshot_requires_an_intact_committed_production_prefix(
    audit, tmp_path, monkeypatch, control
):
    from cadd_structure.preparation.runtime import digest

    cfg = SimpleNamespace(
        steps=lambda ps: round(ps * 500),
        phases=SimpleNamespace(**control.PHASES),
        production_ns=0.01,
        checkpoint_interval_ps=1.0,
        report_interval_ps=0.1,
    )
    source = tmp_path / "simulation" / "replica_0" / "results" / "gamd" / "simulation"
    source.mkdir(parents=True)
    monkeypatch.setattr(audit, "protocol", lambda *_: cfg)
    chunks = []
    params = {"total": {"threshold": 0.5}, "dihedral": None}
    for stop in range(500, 21000 + 1, 500):
        name = f"chunk-{stop}.chk"
        (source / name).write_bytes(str(stop).encode())
        chunk = {
            "start": stop - 500,
            "end": stop,
            "checkpoint": name,
            "sha256": {name: file_sha256(source / name)},
        }
        if stop > 20000:
            for role, extension in (("positions", "npy"), ("bias", "csv")):
                path = source / f"chunk-{stop}.{extension}"
                path.write_bytes(b"fixture")
                chunk[role] = path.name
                chunk["sha256"][path.name] = file_sha256(path)
            chunk["frames"] = 10
        chunks.append(chunk)
    journal = {
        "schema_version": 1,
        "step": 21000,
        "chunks": chunks,
        "checkpoint": chunks[-1]["checkpoint"],
        "parameters": params,
        "parameter_id": digest(json.dumps(params, sort_keys=True).encode()),
    }
    source_record = source / "committed.json"
    source_record.write_text(json.dumps(journal))
    (source / "boost_parameters.json").write_text(json.dumps(params))
    checkpoint = source / journal["checkpoint"]
    checkpoint.write_bytes(b"altered")
    with pytest.raises(ValueError, match="file changed"):
        audit.capture(tmp_path)
    assert not (tmp_path / "restart-input").exists()
    checkpoint.write_bytes(b"21000")
    unbound = json.loads(source_record.read_bytes())
    unbound["chunks"][-1].pop("positions")
    source_record.write_text(json.dumps(unbound))
    with pytest.raises(ValueError, match="Unbound production"):
        audit.capture(tmp_path)
    assert not (tmp_path / "restart-input").exists()
    source_record.write_text(json.dumps({"schema_version": 1, "step": 20000}))
    with pytest.raises(ValueError, match="No committed production"):
        audit.capture(tmp_path)

    def commit(delay):
        assert 0 < delay <= 5
        source_record.write_text(json.dumps(journal))

    monkeypatch.setattr(audit.time, "sleep", commit)
    assert audit.capture(tmp_path, wait_seconds=10)["captured_frames"] == 20
    snapshot = tmp_path / "restart-input" / "committed.json"
    assert read_json(snapshot) == journal and read_json(source_record) == journal
    with pytest.raises(FileExistsError):
        audit.capture(tmp_path)
    with pytest.raises(ValueError, match="local"):
        audit.local(source, "../committed.json")
    with pytest.raises(ValueError, match="committed checkpoint"):
        audit._check_chunks(journal, cfg, complete=True)
    journal["chunks"][5]["start"] = 101
    with pytest.raises(ValueError, match="Gap"):
        audit._check_chunks(journal, cfg, complete=False)


def test_capture_wait_is_bounded_and_never_uses_a_completed_job(audit, tmp_path, monkeypatch):
    sim = tmp_path / "simulation"
    sim.mkdir()
    monkeypatch.setattr(audit, "protocol", lambda *_: None)
    monkeypatch.setattr(audit, "_production_steps", lambda *_: (20000, 25000))
    clock = SimpleNamespace(now=0)
    clock.monotonic = lambda: clock.now
    clock.sleep = lambda dt: setattr(clock, "now", clock.now + dt)
    monkeypatch.setattr(audit, "time", clock)
    with pytest.raises(TimeoutError, match="Timed out"):
        audit.capture(tmp_path, wait_seconds=8)
    assert clock.now == 8
    for status in ("FAILED", "CANCELLED", "COMPLETED"):
        (sim / "metadata.json").write_text(json.dumps({"status": status}))
        with pytest.raises(ValueError, match="job ended"):
            audit.capture(tmp_path, wait_seconds=8)
    target = sim / "replica_0" / "results" / "gamd" / "simulation"
    target.mkdir(parents=True)
    for schema in (1, 2):
        (target / "committed.json").write_text(
            json.dumps({"schema_version": schema, "step": 25000})
        )
        with pytest.raises(ValueError, match="before archive compaction"):
            audit.capture(tmp_path, wait_seconds=8)
    assert clock.now == 8
    assert not (tmp_path / "restart-input").exists()


def test_recomputed_bias_uses_both_frozen_components(audit):
    pytest.importorskip("cadd_md")
    from cadd_md.gamd.science import Boost, dual_bias, parameter_record

    pair = (Boost.calibrate(-30, -10, -23, 3, 1), Boost.calibrate(-9, -2, -5, 1, 0.2))
    params = parameter_record(pair)
    row = {
        "physical_energy_kj_mol": -21,
        "dihedral_energy_kj_mol": -6,
        **dual_bias(-21, -6, *pair),
    }
    audit._bias([row], params)
    with pytest.raises(ValueError, match="bias differs"):
        audit._bias([{**row, "boost_kj_mol": 0.0}], params)
