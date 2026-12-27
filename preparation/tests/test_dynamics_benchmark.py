"""Controls for the independent 1ROB startup analysis, without running dynamics."""

from pathlib import Path

import pytest


@pytest.fixture
def analysis(monkeypatch):
    pytest.importorskip("numpy")
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    import audit_dynamics

    return audit_dynamics


def test_periodic_fit_and_water_identity_are_separate(analysis):
    import numpy as np
    from dynamics import _distances

    reference = np.array(
        [
            [1.0, 1, 1],
            [3.0, 1, 1],
            [1.0, 3, 1],
            [1.0, 1, 3],  # CA fit
            [2.0, 2, 2],
            [3.0, 2, 2],  # ligand
            [1.0, 3, 3],  # original oxygen
        ]
    )
    turn = np.array([[0.0, -1, 0], [1.0, 0, 0], [0.0, 0, 1]])
    box = np.eye(3) * 20
    xyz = reference @ turn.T + [3.0, -2.0, -2.0]
    # A bulk oxygen takes the old site. Translate one ligand atom by 1 A.
    xyz = np.vstack([xyz, xyz[6].copy()])
    xyz[6] += [0.0, 0.0, 3.0]
    xyz[5] += [0.0, 1.0, 0.0]
    xyz %= 20
    args = (reference, [0, 1, 2, 3], [4, 5], np.array([6, 7]), 6)
    result = _distances(xyz, box, *args)
    assert result["ca_rmsd_angstrom"] == pytest.approx(0, abs=1e-8)
    assert result["ligand_heavy_rmsd_angstrom"] == pytest.approx(0.5**0.5)
    assert result["nearest_water_oxygen_index"] == 7
    assert result["nearest_water_distance_angstrom"] == pytest.approx(0, abs=1e-8)
    assert result["original_water_distance_angstrom"] == pytest.approx(3)
    box[0, 1] = 1
    with pytest.raises(ValueError, match="orthorhombic"):
        _distances(xyz, box, *args)


def test_startup_summary_counts_frames_without_inferring_residence(analysis):
    row = {
        "seed": 5,
        "steps": 600,
        "remote_site": "A:130",
        "retained_waters": 101,
        "solvation": {"system_sites": 40000},
        "elapsed_seconds": 1,
        "oxygen_index": 1900,
        "frames": [
            {
                "step": i * 50,
                "time_ps": i * 0.1,
                "temperature_kelvin": 270 + i,
                "density_g_ml": 1.0,
                "ca_rmsd_angstrom": 0.1,
                "ligand_heavy_rmsd_angstrom": 1.0,
                "nearest_water_oxygen_index": 1900 if i != 3 else 128,
                "nearest_water_distance_angstrom": 0.3,
                "original_water_distance_angstrom": 1.2 if i == 3 else 0.3,
            }
            for i in range(1, 13)
        ],
    }
    summary = analysis.describe(row)
    assert summary["original_oxygen_nearest_frames"] == 11
    assert summary["first_other_oxygen_nearest_ps"] == pytest.approx(0.3)
    assert summary["mean_last_window"]["temperature_kelvin"] == 277.5
    assert summary["maximum"]["original_water_distance_angstrom"] == 1.2
    row["frames"][-1]["time_ps"] = 1.1
    with pytest.raises(ValueError, match="frame time"):
        analysis.describe(row)
    row["frames"].pop()
    with pytest.raises(ValueError, match="Missing"):
        analysis.describe(row)


def test_startup_manifest_cannot_substitute_a_seed_or_skip_a_frame(analysis):
    row = {"seed": 41, "steps": 5000, "step_fs": 2, "job_id": "run", "md_status": "COMPLETED"}
    record = {
        "version": 1,
        "seed": 41,
        "job_id": "run",
        "preparation_mode": "solvate",
        "trajectory_format": "xtc",
        "time_unit": "ps",
        "coordinate_unit": "nm",
        "step_size_fs": 2,
        "report_interval_steps": 50,
        "segments": [
            {
                "initial_step": 0,
                "final_step": 5000,
                "frame_start": 0,
                "frame_stop": 100,
                "checkpoint": None,
                "first_time_ps": 0.1,
            }
        ],
        "sources": [
            {
                "source_job_id": "run",
                "trajectory_format": "xtc",
                "frame_time_segments": [
                    {
                        "first_frame": 0,
                        "stop_frame": 100,
                        "first_time_ps": 0.1,
                        "interval_ps": 0.1,
                    }
                ],
            }
        ],
    }
    analysis.check_manifest(record, row, 5000)
    with pytest.raises(ValueError, match="manifest"):
        analysis.check_manifest({**record, "seed": 42}, row, 5000)
    record["sources"][0]["frame_time_segments"][0]["stop_frame"] = 99
    with pytest.raises(ValueError, match="trajectory times"):
        analysis.check_manifest(record, row, 5000)


def test_paired_docking_exclusion_must_archive_the_exact_water_and_its_bonds(analysis):
    from transport import check_selection

    selected = {"uid": "A:128", "kind": "water", "sites": [{"uid": "o"}, {"uid": "h"}]}
    retained = {"uid": "A:130", "kind": "water", "sites": [{"uid": "o2"}, {"uid": "h2"}]}
    lost = {"a": "o", "b": "h"}
    kept = {"a": "o2", "b": "h2"}
    before = {"residues": [selected, retained], "links": [lost, kept]}
    after = {
        "residues": [retained],
        "links": [kept],
        "removed_waters": {"A:128": selected},
        "removed_links": [lost],
    }
    evidence = {"retained_waters": ["A:130"], "excluded_waters": ["A:128"]}
    assert check_selection(before, after, evidence, excludes_128=True) == ["A:130"]
    for key, value in (
        ("removed_links", []),
        ("links", []),
        ("residues", [selected]),
        ("removed_waters", {"A:128": retained}),
        ("removed_links", [kept]),
    ):
        with pytest.raises(ValueError, match="selection"):
            check_selection(before, {**after, key: value}, evidence, excludes_128=True)
    with pytest.raises(ValueError, match="selection"):
        check_selection(before, after, evidence, excludes_128=False)
    with pytest.raises(ValueError, match="selection"):
        check_selection(
            before, after, {**evidence, "retained_waters": ["A:128"]}, excludes_128=True
        )


def test_restart_only_after_a_complete_ordered_prefix(analysis, tmp_path):
    from dynamics import replica_directory
    from resume_dynamics import remaining

    row = {"seed": 41, "steps": 5000, "md_status": "COMPLETED"}
    requested = [41, 83, 127]
    assert remaining({"replicas": []}, requested, 5000) == requested
    assert remaining({"replicas": [row]}, requested, 5000) == [83, 127]
    for changes, seeds, steps in (
        ({"error": "worker failed"}, requested, 5000),
        ({"md_status": "RUNNING"}, requested, 5000),
        ({}, [83, 41, 127], 5000),
        ({}, [41, 41, 127], 5000),
        ({}, requested, 1000),
        ({}, requested, 0),
        ({}, requested, 5010),
    ):
        with pytest.raises(ValueError, match="complete prefix"):
            remaining({"replicas": [{**row, **changes}]}, seeds, steps)
    assert replica_directory(tmp_path, 83) == tmp_path / "seed-83"
    assert replica_directory(tmp_path, 83, 2) == tmp_path / "seed-83-attempt-2"
    for value in (0, False, "../elsewhere", 1.25):
        with pytest.raises(ValueError, match="attempt"):
            replica_directory(tmp_path, 83, value)


def test_polar_partner_history_tracks_exchange_across_pbc(analysis):
    import numpy as np
    from dynamics import _contact_summary, _partner_distances

    # Two atoms from the same residue across the periodic boundary. The
    # third, from a different residue, is close only to the displaced water.
    partners = [{"residue": uid} for uid in ("A:27", "A:27", "A:99")]
    box = np.diag([20.0, 25.0, 22.0])
    xyz = np.array([[1.0, 0, 0], [10.0, 0, 0], [18.0, 0, 0], [1.0, 22, 0], [13.0, 0, 0]])
    samples = [_partner_distances(xyz, box, 0, 0, [2, 3, 4])]
    xyz[[0, 1]] = xyz[[1, 0]]
    samples.append(_partner_distances(xyz, box, 0, 1, [2, 3, 4]))
    out = _contact_summary(partners, [2.3, 3.5], samples)
    assert out["frames"] == 2
    assert out["original_oxygen"]["residue_frames_in_range"] == {"A:27": 1, "A:99": 1}
    assert out["nearest_oxygen"]["residue_frames_in_range"] == {"A:27": 2, "A:99": 0}
    assert [r["frames_in_range"] for r in out["nearest_oxygen"]["atoms"]] == [2, 2, 0]
    assert out["nearest_oxygen"]["atoms"][1]["median_angstrom"] == pytest.approx(3.0)
    with pytest.raises(ValueError, match="polar contact"):
        _contact_summary(partners, [2.3, 3.5], [])


def test_polar_partner_range_is_inclusive(analysis):
    from dynamics import _contact_summary

    samples = [[[2.3, 3.5], [2.299, 3.501]]]
    out = _contact_summary([{"residue": "A:1"}, {"residue": "A:2"}], [2.3, 3.5], samples)
    assert list(out["original_oxygen"]["residue_frames_in_range"].values()) == [1, 1]
    assert list(out["nearest_oxygen"]["residue_frames_in_range"].values()) == [0, 0]
