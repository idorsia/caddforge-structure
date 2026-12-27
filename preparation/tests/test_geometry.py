import os
import subprocess
import sys

import pytest

from cadd_structure.preparation import geometry
from cadd_structure.preparation.config import InspectConfig, PrepareConfig, ValidateConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import canonical_json, digest


def test_gross_overlap_blocks_readiness_even_when_integrity_passes(pdb, execute):
    pdb.write_text(pdb.read_text().replace("   5.250", "   2.520"))
    parent = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    child = execute(ValidateWorkflow, ValidateConfig(bundle=parent.paths["prepared_package"]))
    report = read_json(child.paths["validation_report"])
    assert report["integrity"] == "passed"
    assert report["readiness"]["structural"]["status"] == "blocked"
    assert "heavy_overlap" in report["readiness"]["md"]["reasons"]
    assert "heavy_overlap" in (child.root / "views/diagnostics.csv").read_text()
    assert "structural,blocked" in (child.root / "views/readiness.csv").read_text()


def test_optional_checks_can_be_unavailable_without_a_false_pass(
    pdb, tmp_path, execute, monkeypatch
):
    monkeypatch.setenv("CADD_STRUCTURE_CCTBX_PYTHON", str(tmp_path / "missing-python"))
    inspected = execute(
        InspectWorkflow, InspectConfig(input_path=pdb, geometry_checks=["ramachandran"])
    )
    record = read_json(inspected.paths["inspection"])
    assert record["geometry_checks"] == ["ramachandran"]
    assert record["geometry"]["checks"]["ramachandran"]["status"] == "untested"
    assert (inspected.root / "views/geometry.csv").exists()
    prepared = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=pdb,
            mode="interactive",
            inspection_path=inspected.paths["inspection"],
        ),
    )
    cfg = ValidateConfig(
        bundle=prepared.paths["prepared_package"], geometry_checks=list(geometry.FIELDS)
    )
    result = execute(ValidateWorkflow, cfg)
    quality = read_json(result.paths["validation_report"])
    assert quality["integrity"] == "passed"
    report = quality["geometry"]
    assert all(r["status"] == "untested" and r["reason"] for r in report["checks"].values())
    assert report["projection"]["sha256"] == digest(result.paths["geometry_input"].read_bytes())
    assert "A:201" in report["excluded_residues"]
    assert report.pop("record_sha256") == digest(canonical_json(report))
    assert "gui_analysis_manifest" in result.paths


def test_cctbx_crash_is_an_untested_check(tmp_path, monkeypatch):
    monkeypatch.delenv("CADD_STRUCTURE_CCTBX_PYTHON", raising=False)

    def crashed(command, **opts):
        assert command[0:2] == [sys.executable, "-I"]
        assert opts["cwd"].is_relative_to(tmp_path) and not opts.get("shell", False)
        return subprocess.CompletedProcess(command, -11, b"", b"library failure")

    monkeypatch.setattr(subprocess, "run", crashed)
    response = geometry._isolated(["ramachandran"], b"source", tmp_path)
    assert "exited -11" in response["unavailable"]


def test_cctbx_maps_insertion_code_and_detects_identity_corruption(cif):
    from cadd_structure.preparation.config import Selection
    from cadd_structure.preparation.selection import select

    model = load_model(cif)
    select(model, Selection(assembly="deposited"))
    projected, _ = geometry._protein(model)
    uid = "AB:72:A"
    chain = projected.residues[uid].split(":")[0]
    row = {
        "chain_id": chain,
        "resname": "GLY",
        "resseq": "  72",
        "icode": "A",
        "outlier": True,
        "altloc": "",
        "phi": -67.1,
        "psi": -50.0,
        "rama_type": "OUTLIER",
        "score": 0.01,
    }
    mapped = geometry._mapped("ramachandran", [row], model.by_id, projected)
    assert mapped["outliers"] == [uid]
    assert mapped["observations"][uid]["site_origins"] == ["source"]
    assert mapped["observations"][uid]["phi"] == -67.1
    for changed in ({"resname": "ALA"}, {"icode": " "}, {"chain_id": "?"}):
        with pytest.raises(ValueError):
            geometry._mapped("ramachandran", [{**row, **changed}], model.by_id, projected)
    with pytest.raises(ValueError, match="Repeated"):
        geometry._mapped("ramachandran", [row, row], model.by_id, projected)


@pytest.mark.external
def test_cctbx_real_crambin_panel(tmp_path, execute):
    from pathlib import Path

    if not os.getenv("CADD_STRUCTURE_CCTBX_PYTHON") or not os.getenv("CADD_STRUCTURE_FIXTURES"):
        pytest.skip("Set the trusted CCTBX interpreter and pinned fixtures to check reference data")
    root = Path(os.environ["CADD_STRUCTURE_FIXTURES"])
    source = root / "1crn.cif.gz"
    panel = read_json(Path(__file__).parents[1] / "benchmarks/pilot.json")
    assert digest(source.read_bytes()) == next(r["sha256"] for r in panel if r["pdb"] == "1crn")
    preview = execute(
        InspectWorkflow,
        InspectConfig(
            input_path=source,
            selection={"assembly": "deposited"},
            geometry_checks=list(geometry.FIELDS),
        ),
    )
    before_checks = read_json(preview.paths["inspection"])["geometry"]
    prep = execute(
        PrepareWorkflow, PrepareConfig(input_path=source, selection={"assembly": "deposited"})
    )
    cfg = ValidateConfig(
        bundle=prep.paths["prepared_package"], geometry_checks=list(geometry.FIELDS)
    )
    before = digest(cfg.bundle.read_bytes())
    output = execute(ValidateWorkflow, cfg)
    assert digest(cfg.bundle.read_bytes()) == before
    report = read_json(output.paths["validation_report"])["geometry"]
    assert before_checks["checks"] == report["checks"]
    assert report["rotamer_reference_sha256"]["rota8000-arg.data"]
    assert {k: v["examined"] for k, v in report["checks"].items()} == {
        "ramachandran": 44,
        "rotamers": 37,
        "peptide_omega": 45,
        "cb_deviation": 42,
    }
    assert report["checks"]["ramachandran"]["unassessed_residues"] == ["A:1", "A:46"]
    assert report["checks"]["peptide_omega"]["observations"]["A:2"]["previous_residue"] == "A:1"
    assert report["checks"]["rotamers"]["observations"]["A:1"]["rotamer_name"] == "m"
    assert report["checks"]["ramachandran"]["observations"]["A:2"]["phi"] == pytest.approx(
        -107.833, abs=0.002
    )
