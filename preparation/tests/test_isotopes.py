"""An H/D exchange is distinct from a proton pair or a heavy atom conformer."""

from pathlib import Path

import pytest

from cadd_structure.preparation.config import (
    InspectConfig,
    PrepareConfig,
    Selection,
    ValidateConfig,
)
from cadd_structure.preparation.formats import ProjectionError, mmcif, project
from cadd_structure.preparation.isotopes import exchange_pairs
from cadd_structure.preparation.model import Model, Site, load_model
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.protonation import prediction_input, states
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.selection import select


@pytest.fixture
def exchanged():
    path = Path(__file__).parents[1] / "examples/histidine.pdb"
    model = load_model(path)
    his = model.by_id["A:2"]
    for i, (element, alt, occupancy) in enumerate([("H", "A", 0.4), ("D", "B", 0.6)], 50):
        his.sites.append(
            Site(
                uid=f"a{i}",
                source_id=str(i),
                element=element,
                name=element + "D1",
                auth_name=element + "D1",
                alt=alt,
                occupancy=occupancy,
                xyz=(1.78, 2.81, -1.72 if element == "H" else -1.68),
            )
        )
    return model


def test_single_proton_two_observations(exchanged, tmp_path, execute):
    his = exchanged.by_id["A:2"]
    (pair,) = exchange_pairs(his)
    assert pair["parent_name"] == "ND1" and pair["name"] == "HD1"
    assert pair["separation_angstrom"] == pytest.approx(0.04)
    with pytest.raises(ReviewRequired, match="both H/D"):
        select(exchanged.model_copy(deep=True), Selection(alternatives={"A:2": "B"}))
    select(exchanged, Selection())
    decision = states(exchanged, {})[0]["A:2"]
    assert decision["state"] == "HID"
    assert len(decision["observed_protons"]) == 1
    assert decision["observed_protons"][0]["exchange"] == pair
    with pytest.raises(ReviewRequired, match="Contradictory"):
        states(exchanged, {"A:2": "HIE"})
    with pytest.raises(ProjectionError, match="exchange"):
        project(exchanged)
    projection, policy = prediction_input(exchanged)
    assert set(policy["omitted_hydrogen_sites"]) == {"a50", "a51"}
    assert "a50" not in projection.serials and "a51" not in projection.serials
    path = tmp_path / "experiment.cif"
    path.write_bytes(mmcif(exchanged))
    preview = execute(InspectWorkflow, InspectConfig(input_path=path))
    record = read_json(preview.paths["inspection"])
    assert record["isotopes"]["observed_counts"] == {"H": 1, "D": 1}
    assert record["residues"][1]["alternatives"] == []
    assert "HD1" in (preview.root / "views/exchange.csv").read_text()
    prepared = execute(
        PrepareWorkflow, PrepareConfig(input_path=path, inspection_path=preview.paths["inspection"])
    )
    assert "complex" not in prepared.paths and "receptor" not in prepared.paths
    saved = Model.model_validate_json(prepared.paths["model"].read_bytes())
    assert [
        (a.element, a.alt, a.occupancy, a.xyz) for a in saved.by_id["A:2"].sites if a.hydrogen
    ] == [(a.element, a.alt, a.occupancy, a.xyz) for a in his.sites if a.hydrogen]
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=prepared.paths["prepared_package"]))
    assert read_json(checked.paths["validation_report"])["isotopes"] == record["isotopes"]


@pytest.mark.parametrize("bad", ["mixed", "occupancy", "name", "parent", "label", "unpaired"])
def test_keep_non_exchange_alternatives_under_review(exchanged, bad):
    his = exchanged.by_id["A:2"]
    if bad == "mixed":
        his.by_name["CB"].alt = "A"
    elif bad == "occupancy":
        his.by_name["DD1"].occupancy = 0.2
    elif bad == "name":
        his.by_name["DD1"].name = "DE2"
    elif bad == "parent":
        his.by_name["DD1"].xyz = (-0.5, 3.5, -4.85)
    elif bad == "label":
        his.by_name["DD1"].alt = "A"
    else:
        his.sites.pop()
    assert not exchange_pairs(his)
    with pytest.raises(ReviewRequired, match="conformation"):
        select(exchanged, Selection())


@pytest.mark.parametrize("value", [-0.56, 0, 0.18, 1.2, None])
def test_unpaired_deuterium_has_no_automatic_assignment(exchanged, value):
    his = exchanged.by_id["A:2"]
    his.sites.remove(his.by_name["HD1"])
    his.by_name["DD1"].alt = ""
    his.by_name["DD1"].occupancy = value
    select(exchanged, Selection())
    decisions, problems = states(exchanged, {}, preview=True)
    assert "hydrogens" not in decisions["A:2"]["evidence"]
    assert decisions["A:2"]["state"] is None
    assert any(p["code"] == "proton_parent" for p in problems)
    with pytest.raises(ReviewRequired, match="attachment"):
        states(exchanged, {"A:2": "HID"})
