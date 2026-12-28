"""Independent analytic, frame and identity checks for validation maps."""

import gzip
import math

import gemmi
import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation import density
from cadd_structure.preparation.acquisition import endpoint
from cadd_structure.preparation.config import (
    FetchConfig,
    InspectConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.model import Model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.waters import annotate

CELL = """_cell.length_a 8
_cell.length_b 8
_cell.length_c 8
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_symmetry.space_group_name_H-M 'P 1'
"""
FOURIER = (
    "data_1xaa2fo\n_entry.id 1xaa\n"
    + CELL
    + """loop_
_refln.index_h
_refln.index_k
_refln.index_l
_refln.pdbx_FWT
_refln.pdbx_PHWT
1 0 0 512 90
0 1 0 256 0
0 0 1 ? ?
"""
)
FRAME = (gemmi.UnitCell(8, 8, 8, 90, 90, 90), gemmi.find_spacegroup_by_name("P 1"), "")


def test_sine_cosine_analytic_density_and_periodicity():
    # Unit-cell volume is 512 A^3. The Fourier pair h=1 contributes 2*sin;
    # k=1 contributes cos. No l=1 coefficient is available.
    ccp4, info = density._transform(FOURIER.encode(), "map_2fo_fc", FRAME)
    assert info["missing_pairs"] == 1 and info["complete_pairs"] == 2
    assert ccp4.full_cell() and info["axis_order"] == "XYZ"
    assert info["mean"] == pytest.approx(0, abs=1e-6)
    assert info["rms_deviation"] == pytest.approx(math.sqrt(2.5))
    for x in [-2, 0, 2, 4, 6, 8, 10]:
        for y in range(0, 8, 2):
            for z in (0, 1, 4):
                value = ccp4.grid.interpolate_value(gemmi.Position(x, y, z))
                assert value == pytest.approx(
                    2 * math.sin(math.pi * x / 4) + math.cos(math.pi * y / 4), abs=1e-6
                )


@pytest.mark.parametrize(
    "wrong",
    [
        FOURIER.replace("512 90", "? 90"),
        FOURIER.replace("512 90", "-4 90"),
        FOURIER.replace("1 0 0 512 90", "0 1 0 512 90"),
        FOURIER.replace("1 0 0 512 90", "9999999 0 0 512 90"),
        FOURIER.replace("512 90", "? ?").replace("256 0", "? ?"),
        FOURIER.replace("_cell.length_b 8", "_cell.length_b 9"),
        FOURIER.replace("'P 1'", "'P 21 21 21'"),
        FOURIER.replace("_refln.pdbx_PHWT", "_refln.F_meas_au"),
        FOURIER.replace("_entry.id 1xaa", "_entry.id 1xaa\n_cell.entry_id 2abc"),
    ],
)
def test_invalid_reflection_or_frame_refused_before_fft(wrong):
    with pytest.raises(ValueError):
        density._transform(wrong.encode(), "map_2fo_fc", FRAME)


def test_size_and_coefficient_role(monkeypatch):
    with pytest.raises(ValueError, match="pdbx_DELFWT"):
        density.coefficients(FOURIER.encode(), "map_fo_fc")
    monkeypatch.setattr(density, "MAX_POINTS", 63)
    with pytest.raises(ReviewRequired, match="capacity"):
        density._transform(FOURIER.encode(), "map_2fo_fc", FRAME)


@pytest.fixture
def map_config(cif, tmp_path):
    cif.write_text(cif.read_text().replace("_entry.id 1XAA", "_entry.id 1XAA\n" + CELL))
    path = tmp_path / "coeff.cif.gz"
    path.write_bytes(gzip.compress(FOURIER.encode()))
    return {"input_path": cif, "map_2fo_fc_path": path, "selection": {"assembly": "deposited"}}


def test_density_attached_to_original_positions(map_config, execute):
    source = map_config["input_path"]
    source.write_text(source.read_text().replace("1.123456 2 3 1", "1.123456 2 3 0"))
    inspected = execute(InspectWorkflow, InspectConfig(**map_config))
    model = Model.model_validate_json(inspected.paths["model"].read_bytes())
    values = model.metadata["experimental_evidence"]["density"]
    assert values["sampled_sites"] == 4
    assert values["operator"] == "identity" and values["source_sha256"] == file_sha256(source)
    assert "map_2fo_fc" not in values["by_residue"]["AB:72:A"][0]
    row = annotate(model)["waters"]["AB:102"]["source_density"]
    assert row["site"] == "a110" and row["status"] == "sampled" and not row["position_changed"]
    model.by_id["AB:102"].sites[0].xyz = (2.8, 7.2, 3)
    moved = annotate(model)["waters"]["AB:102"]["source_density"]
    assert moved["position_changed"] and moved["xyz"] == row["xyz"]
    assert "source_density" in (inspected.root / "views/index.csv").read_text()
    exported = execute(PrepareWorkflow, PrepareConfig(**map_config))
    result = execute(
        ValidateWorkflow,
        ValidateConfig(bundle=exported.paths["prepared_package"], export_density_maps=True),
    )
    assert "density_fo_fc" not in result.paths
    assert gemmi.read_ccp4_map(str(result.paths["density_2fo_fc"])).full_cell()
    assert file_sha256(exported.paths["map_2fo_fc"]) == file_sha256(map_config["map_2fo_fc_path"])


def test_assembly_transform_method_and_entry_must_match(map_config, execute):
    with pytest.raises(ReviewRequired, match="deposited"):
        execute(InspectWorkflow, InspectConfig(**{**map_config, "selection": {"assembly": "1"}}))
    file = map_config["input_path"]
    base = file.read_text()
    for change, reason in [
        (base.replace("1XAA", "2ABC"), "Expected"),
        (base.replace("X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"), "X-ray"),
        (base.replace(CELL, CELL + "_atom_sites.fract_transf_vector[1] 1\n"), "transform"),
    ]:
        file.write_text(change)
        with pytest.raises(ValueError, match=reason):
            execute(InspectWorkflow, InspectConfig(**map_config))
    with pytest.raises(ValueError, match="Experimental"):
        InspectConfig(**map_config, source_kind="predicted")


def test_structure_factor_alone_does_not_create_a_map(execute, pdb):
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    with pytest.raises(ReviewRequired, match="phased"):
        execute(
            ValidateWorkflow,
            ValidateConfig(bundle=prepared.paths["prepared_package"], export_density_maps=True),
        )
    assert endpoint(FetchConfig(identifier="3ptb", resource="map_fo_fc")).endswith(
        "/pt/3ptb/3ptb_validation_fo-fc_map_coef.cif.gz"
    )
