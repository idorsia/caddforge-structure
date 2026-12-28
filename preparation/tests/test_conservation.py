"""Controls for interpreting recurrent waters as observations with an explicit denominator."""

from pathlib import Path

import pytest
from caddforge.core import JobStatus

from cadd_structure.preparation.config import ConservationConfig
from cadd_structure.preparation.conservation import ConservationWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json, digest

from .conftest import atom


def _crystal(tmp_path, code, condition=""):
    import gemmi

    folder = tmp_path / code
    folder.mkdir()
    coords = folder / "crystal.cif"
    peptide = Path(__file__).parents[1] / "examples/peptide-ethanol.pdb"
    lines = [s for s in peptide.read_text().splitlines() if s.startswith("ATOM")]
    if condition == "incomplete":
        lines.pop(4)
    if condition == "mutation":
        lines[0:5] = [s.replace("ALA", "GLY") for s in lines[:4]]
    waters = [(0, 0, 3.5), (2.9, 0, 3.5)]
    if condition == "unmodeled":
        waters.pop(0)
    if condition == "ambiguous":
        waters.append((0.2, 0, 3.5))
    if condition == "periodic":
        waters.append((30, 0, 3.5))
    if condition == "dry":
        waters = []
    for i, xyz in enumerate(waters):
        lines.append(
            atom(
                21 + i,
                "O",
                "HOH",
                20 + i,
                xyz,
                "O",
                het=True,
                occ=0 if not i and condition == "zero" else 1,
            )
        )
    structure = gemmi.read_pdb_string("\n".join([*lines, "END", ""]))
    structure.name = code.upper()
    structure.cell = gemmi.UnitCell(30, 30, 30, 90, 90, 90)
    structure.spacegroup_hm = "P 1"
    if condition == "rigid_motion":
        for chain in structure[0]:
            for r in chain:
                for site in r:
                    x, y, z = site.pos.tolist()
                    site.pos = gemmi.Position(4 - y, x, z - 3)
    structure.setup_entities()
    document = structure.make_mmcif_document()
    b = document.sole_block()
    b.set_pair("_entry.id", code.upper())
    b.set_pair("_exptl.method", "'X-RAY DIFFRACTION'")
    b.set_pair("_refine.ls_d_res_high", "2.9" if condition == "low_resolution" else "1.50")
    b.set_pair("_refine.pdbx_refine_id", "'X-RAY DIFFRACTION'")
    document.write_file(str(coords))
    return coords


def config(tmp_path, *conditions, reference=""):
    comparisons = []
    members = []
    for i, condition in enumerate(conditions, 1):
        code = f"1xx{i}"
        members.append(_crystal(tmp_path, code, condition))
        comparisons.append(
            {"entry_id": code, "state": "bound" if i < 3 else "apo", "chain_pairs": {"A": "A"}}
        )
    return ConservationConfig(
        reference_path=_crystal(tmp_path, "1xx0", reference),
        reference={"entry_id": "1xx0", "state": "reference"},
        member_paths=members,
        comparisons=comparisons,
        maximum_resolution_angstrom=2.0,
        maximum_local_rmsd_angstrom=0.5,
        minimum_identity=0.6,
        local_radius_angstrom=8.0,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "run",
    )


def test_evaluable_denominator_network_and_same_basenames_after_staging(tmp_path):
    cfg = config(tmp_path, "rigid_motion", "unmodeled", "ambiguous", "dry")
    workflow = ConservationWorkflow(cfg)
    job = workflow.prepare_job()
    assert len(job.metadata["reviewed_inputs"]["member_paths"]) == 4
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED, result.metrics
    record = read_json(result.paths["conservation_report"])
    digest_saved = record.pop("record_sha256")
    assert digest_saved == digest(canonical_json(record))
    first = record["sites"]["A:20"]
    assert first["counts_by_state"] == {
        "bound": {"observed": 1, "evaluable": 2, "unevaluable": 0},
        "apo": {"observed": 0, "evaluable": 0, "unevaluable": 2},
    }
    samples = first["observations"]
    assert samples["1xx1"]["candidates"][0]["distance_angstrom"] < 1.0e-5
    assert "ambiguous_oxygen_match" in samples["1xx3"]["issues"]
    assert "no_positive_occupancy_waters" in samples["1xx4"]["issues"]
    assert len(record["network_edges"]) == 1
    assert record["network_edges"][0]["counts_by_state"] == first["counts_by_state"]
    assert "occurrence" in result.paths["gui_analysis_manifest"].read_text()


@pytest.mark.parametrize(
    ("condition", "reason"),
    [
        ("low_resolution", "resolution_missing_or_outside_limit"),
        ("periodic", "symmetry_or_periodic_contact"),
        ("incomplete", "incomplete_local_protein"),
        ("mutation", "local_residue_changed"),
        ("zero", "uncertain_water_near_site"),
    ],
)
def test_ineligible_local_context(tmp_path, execute, condition, reason):
    out = execute(ConservationWorkflow, config(tmp_path, condition))
    report = read_json(out.paths["conservation_report"])
    row = report["sites"]["A:20"]["observations"]["1xx1"]
    assert row["status"] == "unevaluable"
    assert reason in row["issues"]
    if condition == "periodic":
        assert row["context"]["crystal_contacts"][0]["image"] != "1_555"


def test_crystal_and_state_binding(tmp_path, execute):
    cfg = config(tmp_path, "", "rigid_motion")
    with pytest.raises(ValueError, match="only occur once"):
        ConservationConfig.model_validate(
            {**cfg.model_dump(), "comparisons": [cfg.comparisons[0]] * 2}
        )
    with pytest.raises(ValueError, match="Expected deposited entry"):
        execute(
            ConservationWorkflow, cfg.model_copy(update={"member_paths": cfg.member_paths[::-1]})
        )
    w = ConservationWorkflow(cfg)
    job = w.prepare_job()
    cfg.member_paths.reverse()
    assert w.run(job).status == JobStatus.FAILED


def test_reference_without_any_deposited_water_stops(tmp_path, execute):
    with pytest.raises(ReviewRequired, match="ineligible"):
        execute(ConservationWorkflow, config(tmp_path, "", reference="dry"))
