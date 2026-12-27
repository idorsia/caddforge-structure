"""Packing belongs to the experiment. It must not change the reviewed assembly."""

from __future__ import annotations

import math
from pathlib import Path

import gemmi
import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation import crystal, gui_actions
from cadd_structure.preparation.config import InspectConfig, PrepareConfig, ValidateConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired

from .test_gui import committed

CELL = """_cell.length_a 8
_cell.length_b 8
_cell.length_c 8
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_symmetry.space_group_name_H-M 'P 1'
"""


def test_assembly_copies_use_one_deposited_crystal(cif, execute):
    cif.write_text(cif.read_text() + CELL)
    params = {"input_path": cif, "selection": {"assembly": "1"}}
    plain = execute(InspectWorkflow, InspectConfig(**params))
    checked = execute(InspectWorkflow, InspectConfig(**params, crystal_contact_radius_angstrom=3.0))
    for key in ("original", "model", "water_annotations", "preview_mmcif"):
        assert file_sha256(checked.paths[key]) == file_sha256(plain.paths[key])
    assert "crystal_contacts" not in plain.paths
    assert b"_caddforge_site.input_row" in plain.paths["preview_mmcif"].read_bytes()
    report = read_json(checked.paths["crystal_contacts"])
    assert report["targets"] == 5 and report["directed_contacts"] == 2
    row = next(x for x in report["contacts"] if x["atom"] == "a110")
    assert {v["atom"] for v in row["selected"]} == {"a110@1.1", "a110@1.2"}
    assert row["xyz"] == [2.7, 7.2, 3]
    hit = row["partner"]
    assert hit["atom"] == "a102" and hit["image"] == "1_565"
    assert hit["xyz"] == pytest.approx([2.5, 10, 3])
    assert hit["distance_angstrom"] == pytest.approx(math.sqrt(2.8**2 + 0.2**2))
    assert not row["own_image"]
    view = read_json(checked.root / "views/crystal_contacts.json")
    assert len(view["structures"]) == 1
    assert "crystal_context" in view["structures"][0]["path"]
    assert "crystal_context" not in (checked.root / "views/diagnostics.json").read_text()
    scene = checked.paths["crystal_context"]
    block = gemmi.cif.read(str(scene)).sole_block()
    position = block.get_mmcif_category("_caddforge_site.")["atom_uid"].index("a102@xtal_1_565")
    assert float(block.find_values("_atom_site.Cartn_y")[position]) == pytest.approx(10)
    with pytest.raises(ReviewRequired, match="visualization"):
        load_model(scene)
    # The independent check on a relocated package reconstructs the same observations.
    prepared = execute(
        PrepareWorkflow,
        PrepareConfig(**params, mode="interactive", inspection_path=checked.paths["inspection"]),
    )
    package = prepared.paths["prepared_package"]
    sha = file_sha256(package)
    cif.unlink()
    verified = execute(
        ValidateWorkflow, ValidateConfig(bundle=package, crystal_contact_radius_angstrom=3.0)
    )
    assert file_sha256(package) == sha
    assert read_json(verified.paths["crystal_contacts"]) == report
    assert read_json(verified.paths["validation_report"])["crystal_contacts"][
        "report_sha256"
    ] == file_sha256(checked.paths["crystal_contacts"])


def test_no_images_is_a_result_not_an_unavailable_check(cif, execute):
    cif.write_text(cif.read_text() + CELL)
    out = execute(InspectWorkflow, InspectConfig(input_path=cif, crystal_contact_radius_angstrom=2))
    assert read_json(out.paths["inspection"])["crystal_contacts"]["scene"] == "no_contacts"
    assert "crystal_context" not in out.paths
    assert read_json(out.paths["crystal_contacts"])["contacts"] == []


def test_screw_operation_more_than_one_cell_from_origin(cif, execute):
    # In P 1 21 1 the screw sends (17.25, 3, -3) to (-17.25, 7, 3).
    # Translation by (2, -1, 0) places the image at (-1.25, -1, 3).
    data = cif.read_text().replace("2.7 7.2 3 0.82", "17.25 3 -3 0.82")
    cif.write_text(data + CELL.replace("'P 1'", "'P 1 21 1'"))
    out = execute(InspectWorkflow, InspectConfig(input_path=cif, crystal_contact_radius_angstrom=4))
    contacts = read_json(out.paths["crystal_contacts"])["contacts"]
    matches = [c for c in contacts if c["atom"] == "a100" and c["partner"]["atom"] == "a110"]
    assert {c["partner"]["operator"] for c in matches} == {"x,y,z", "-x,y+1/2,-z"}
    row = next(c for c in matches if c["partner"]["operator"] != "x,y,z")
    assert row["partner"]["operator"] == "-x,y+1/2,-z"
    assert row["partner"]["shift"] == [2, -1, 0]
    assert row["partner"]["xyz"] == pytest.approx([-1.25, -1, 3])
    assert row["partner"]["distance_angstrom"] == pytest.approx(math.hypot(2.373456, 3))
    assert not any(c["partner"]["image"] == "1_555" for c in contacts)


def test_equal_positions_under_twofold_symmetry_are_review_events(cif, execute):
    data = cif.read_text().replace("2.7 7.2 3 0.82", "0 7.2 0 0.5")
    cif.write_text(data + CELL.replace("'P 1'", "'P 1 2 1'"))
    out = execute(InspectWorkflow, InspectConfig(input_path=cif, crystal_contact_radius_angstrom=3))
    report = read_json(out.paths["crystal_contacts"])
    self_images = [c for c in report["contacts"] if c["own_image"] and c["atom"] == "a110"]
    assert len(self_images) == 1 and self_images[0]["partner"][
        "distance_angstrom"
    ] == pytest.approx(0.0)
    assert self_images[0]["partner"]["image"] == "2_555"


def test_bad_frame_and_source_fail_explicitly(cif):
    with pytest.raises(ReviewRequired, match="cell"):
        crystal.Packing(cif, load_model(cif), 3.5)
    text = cif.read_text() + CELL
    cif.write_text(text)
    with pytest.raises(ReviewRequired, match="experimental|deposited"):
        crystal.Packing(cif, load_model(cif, kind="modelled"), 3.5)
    model = load_model(cif)
    cif.write_text(text + "_atom_sites.fract_transf_matrix[1][1] 1\n")
    with pytest.raises(ValueError, match="changed"):
        crystal.Packing(cif, model, 3.5)
    with pytest.raises(ReviewRequired, match="fractional transform"):
        crystal.Packing(cif, load_model(cif), 3.5)
    cif.write_text(text.replace("length_b 8", "length_b 2"))
    with pytest.raises(ReviewRequired, match="smaller"):
        crystal.Packing(cif, load_model(cif), 3.5)


def test_reinspection_restores_lattice_option_only_for_inspection(tmp_path, cif):
    cif.write_text(cif.read_text() + CELL)
    job, result = committed(
        tmp_path, cif, selection={"assembly": "deposited"}, crystal_contact_radius_angstrom=3
    )
    assert gui_actions.reinspect_draft(job, result)["crystal_contact_radius_angstrom"] == 3
    assert "crystal_contact_radius_angstrom" not in gui_actions.prepare_draft(job, result)
    assert Path(job.run_directory, result.paths["crystal_context"]).is_file()


def test_pdb_scale_records_survive_round_trip_only_when_complete(pdb):
    lines = [
        "EXPDTA    X-RAY DIFFRACTION",
        "CRYST1   25.000   25.000   25.000  90.00  90.00  90.00 P 1           1",
        "SCALE1      0.040000  0.000000  0.000000        0.00000",
        "SCALE2      0.000000  0.040000  0.000000        0.00000",
        "SCALE3      0.000000  0.000000  0.040000        0.00000",
    ]
    original = pdb.read_text()
    pdb.write_text("\n".join([*lines, original]))
    crystal.Packing(pdb, load_model(pdb), 3.5)
    for header in [lines[:-1], [*lines, lines[3]]]:
        pdb.write_text("\n".join([*header, original]))
        with pytest.raises(ReviewRequired, match="SCALE|crystallographic"):
            crystal.Packing(pdb, load_model(pdb), 3.5)


def test_analytical_two_images_within_radius_and_zero_occupancy(cif):
    data = cif.read_text().replace("2.7 7.2 3 0.82", "6.5 2 3 0.82")
    cif.write_text(data + CELL)
    model = load_model(cif)
    # Pair a102-a110 is 4 Å apart at two different translations. Only the
    # translated occurrence is a mate, since the other is in the ASU.
    p = crystal.Packing(cif, model, 4.05)
    rows = [m for m in p.mates(model.atoms["a102"]) if m["atom"] == "a110"]
    assert len(rows) == 1 and rows[0]["shift"] == [-1, 0, 0]
    assert rows[0]["distance_angstrom"] == pytest.approx(4.0)
    cif.write_text(data.replace("6.5 2 3 0.82", "6.5 2 3 0") + CELL)
    model = load_model(cif)
    assert not [
        m
        for m in crystal.Packing(cif, model, 4.05).mates(model.atoms["a102"])
        if m["atom"] == "a110"
    ]
