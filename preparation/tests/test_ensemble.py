"""Cross-state safeguards and common-site superposition of native revisions."""

import csv
import math
import shutil
from pathlib import Path

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import EnsembleConfig, PrepareConfig, ValidateConfig
from cadd_structure.preparation.ensemble import EnsembleWorkflow
from cadd_structure.preparation.operations import PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json, digest

from .conftest import atom

EXAMPLES = Path(__file__).parents[1] / "examples"


def _prepare(execute, path, **kwargs):
    return execute(
        PrepareWorkflow, PrepareConfig(input_path=path, source_kind="modelled", **kwargs)
    ).paths["prepared_package"]


def _ca(tmp_path, execute, name, offset, *, skip=None, chain="A", turn=False):
    points = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (0, 0, 2 + offset)]
    lines = [
        atom(i, "CA", aa, i, (7 - y, x - 4, z) if turn else (x, y, z), "C", chain=chain)
        for i, ((x, y, z), aa) in enumerate(
            zip(points, ["ALA", "GLY", "ASP", "MET", "VAL"], strict=True), 1
        )
        if i != skip
    ]
    path = tmp_path / (name + ".pdb")
    path.write_text("\n".join([*lines, "TER", "END", ""]))
    return _prepare(execute, path)


def _config(paths, **overrides):
    names = [f"m{i}" for i in range(len(paths))]
    config = {
        "member_paths": paths,
        "reference": names[0],
        "members": [{"name": name, "state": "apo", "chains": ["A"]} for name in names],
    }
    return EnsembleConfig(**{**config, **overrides})


def test_intersection_and_relocation(tmp_path, execute):
    paths = [
        _ca(tmp_path, execute, "moved", 1, turn=True, chain="B"),
        _ca(tmp_path, execute, "original", 0),
        _ca(tmp_path, execute, "partial", 0.5, skip=4),
    ]
    members = [
        {"name": name, "state": "open", "chains": [chain], "expected_sha256": file_sha256(p)}
        for name, chain, p in zip(["moved", "original", "partial"], "BAA", paths, strict=True)
    ]
    cfg = _config(paths, reference="original", members=members, fit_residues=["A:1", "A:2", "A:3"])
    result = execute(EnsembleWorkflow, cfg)
    report = read_json(result.paths["ensemble_report"])
    assert report.pop("record_sha256") == digest(canonical_json(report))
    assert report["common_residues"] == ["A:1", "A:2", "A:3", "A:5"]
    assert report["coverage"] == [{"chain": "A", "largest": 5, "common": 4, "coverage": 0.8}]
    assert report["pairs"][0]["rmsd_angstrom"] == pytest.approx(0.5)
    assert report["pairs"][1]["rmsd_angstrom"] == pytest.approx(0.25)
    assert report["dispersion"][-1]["rms_spread_angstrom"] == pytest.approx(math.sqrt(1 / 6))
    assert all(m["fit_rmsd_angstrom"] < 1e-6 for m in report["members"])
    assert report["members"][0]["sites"][-1]["residue"] == "B:5"
    assert report["members"][1]["transform"]["translation_angstrom"] == [0, 0, 0]
    assert not report["clustering"] and "pose_manifest" not in result.paths
    moved = tmp_path / "moved"
    result.root.rename(moved)
    rows = list(csv.DictReader((moved / "members.csv").open()))
    for path, row in zip(paths, rows, strict=True):
        package = moved / row["package"]
        assert file_sha256(package) == row["package_sha256"] == file_sha256(path)
        assert file_sha256(moved / row["aligned_mmcif"]) == row["aligned_sha256"]
        assert (
            execute(ValidateWorkflow, ValidateConfig(bundle=package)).metrics["integrity"]
            == "passed"
        )
    with pytest.raises(ReviewRequired, match="outside the common"):
        execute(EnsembleWorkflow, cfg.model_copy(update={"fit_residues": ["A:1", "A:2", "A:4"]}))


def test_ensemble_rejects_ambiguous_members_and_stale_revisions(tmp_path, execute):
    a = _ca(tmp_path, execute, "a", 0)
    b = _ca(tmp_path, execute, "b", 0.2)
    with pytest.raises(ValueError, match="one member"):
        _config(
            [a, b], members=[{"name": str(i), "state": "open", "chains": ["A"]} for i in range(3)]
        )
    with pytest.raises(ReviewRequired, match="Duplicate package"):
        execute(EnsembleWorkflow, _config([a, a]))
    cfg = _config([a, b])
    cfg.members[1].purpose = "refinement"
    with pytest.raises(ReviewRequired, match="purpose"):
        execute(EnsembleWorkflow, cfg)
    cfg.members[1].purpose = "canonical"
    cfg.members[1].expected_sha256 = file_sha256(a)
    with pytest.raises(ValueError):
        execute(EnsembleWorkflow, cfg)
    with pytest.raises(ReviewRequired, match="authoritative ligand"):
        execute(EnsembleWorkflow, _config([a, b], write_pose_manifest=True))


def test_complete_linkage_same_frame(tmp_path, execute):
    pytest.importorskip("scipy")
    paths = [
        _ca(tmp_path, execute, name, d)
        for name, d in [("first", 0), ("second", 0.2), ("third", 0.55)]
    ]
    cfg = _config(paths, fit_residues=["A:1", "A:2", "A:3"], cluster_cutoff_angstrom=0.18)
    report = read_json(execute(EnsembleWorkflow, cfg).paths["ensemble_report"])
    clusters = report["clustering"]["clusters"]
    # A-B and B-C are within the limit. A-C are not.
    assert [c["members"] for c in clusters] == [["m0", "m1"], ["m2"]]
    assert clusters[0]["medoid"] == "m0"
    assert all(c["maximum_rmsd_angstrom"] <= 0.18 for c in clusters)
    cfg.members[1].state = "closed"
    other = execute(EnsembleWorkflow, cfg)
    assert other.metrics["clusters"] == 3


def test_histidine_states_are_not_pooled(execute):
    pytest.importorskip("scipy")
    paths = [
        _prepare(execute, EXAMPLES / "histidine.pdb", residue_states={"A:2": v})
        for v in ("HID", "HIE")
    ]
    out = execute(EnsembleWorkflow, _config(paths, cluster_cutoff_angstrom=1.0))
    assert out.metrics["groups"] == out.metrics["clusters"] == 2
    assert out.metrics["maximum_rmsd_angstrom"] < 1e-6


def _complexes(tmp_path, execute):
    pytest.importorskip("cadd_md")
    pytest.importorskip("rdkit")
    path = EXAMPLES / "peptide-ethanol.pdb"
    moved = EXAMPLES / "peptide-ethanol-second.pdb"
    # Disturb the second side chain only. Preserve the paired ligand frame.
    assert moved.read_text() == path.read_text().replace("  -3.161", "  -3.061")
    return [
        _prepare(
            execute,
            p,
            selection={"reference_ligand": "B:1"},
            ligand_sdf=EXAMPLES / "ethanol.sdf",
            sdf_mode="same_frame",
        )
        for p in (path, moved)
    ]


def test_pose_manifest_requires_matched_chemistry_and_projection(tmp_path, execute):
    paths = _complexes(tmp_path, execute)
    cfg = _config(paths, write_pose_manifest=True)
    out = execute(EnsembleWorkflow, cfg)
    target = tmp_path / "relocated"
    shutil.copytree(out.root, target)
    rows = list(csv.DictReader((target / "pose_manifest.csv").open()))
    assert len(rows) == 2
    assert rows[0]["ligand_id"] == rows[1]["ligand_id"]
    for p, row in zip(paths, rows, strict=True):
        assert row["package_sha256"] == file_sha256(p)
        assert row["pose_sha256"] == file_sha256(target / row["pose_file"])
        assert row["receptor_sha256"] == file_sha256(target / row["receptor_file"])
        assert row["source_record_index"] == "1"
    cfg.members[1].state = "different"
    with pytest.raises(ReviewRequired, match="one state"):
        execute(EnsembleWorkflow, cfg)


def test_actual_joint_clusterer(tmp_path, execute):
    cfg = pytest.importorskip("cadd_md.cluster_complexes.config")
    engine = pytest.importorskip("cadd_md.cluster_complexes.workflow")
    from caddforge.core import JobStatus

    out = execute(
        EnsembleWorkflow, _config(_complexes(tmp_path, execute), write_pose_manifest=True)
    )
    job = engine.ClusterComplexesWorkflow(
        cfg.ClusterComplexesConfig(
            pose_manifest_paths=[out.paths["pose_manifest"]],
            pocket={"mode": "residues", "residues": ["A:1", "A:2", "A:3"]},
            run_directory=tmp_path / "md",
            registry_path=tmp_path / "registry.sqlite",
        )
    )
    result = job.run(job.prepare_job())
    assert result.status == JobStatus.COMPLETED, result.metrics
    rows = list(csv.DictReader(result.paths["membership"].open()))
    assert len(rows) == 2 and all(not r["exclusion_kind"] for r in rows)
    assert len({r["cluster_id"] for r in rows}) == 1
