"""Geometric checks for SASA, proof of direct access and explicit selection."""

import math

import gemmi
import pytest

from cadd_structure.preparation.config import DeriveConfig, PrepareConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import DeriveWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.waters import RULES, annotate

from .conftest import atom


def oxygen_shell(tmp_path, positions, other_water=False):
    pytest.importorskip("rdkit.Chem.rdFreeSASA")
    path = tmp_path / "water.pdb"
    path.write_text(
        "\n".join(
            [
                atom(1, "O", "HOH", 1, (0, 0, 0), "O", het=True),
                *(
                    atom(i, "O", "HOH" if other_water else "LIG", i, pos, "O", het=True)
                    for i, pos in enumerate(positions, 2)
                ),
                "END",
                "",
            ]
        )
    )
    return annotate(load_model(path), exposure=True)["waters"]["A:1"]


def test_isolated_sphere_and_analytic_cap(tmp_path):
    radius = gemmi.Element("O").vdw_r + RULES["sasa"]["probe_angstrom"]
    area = 4 * math.pi * radius**2
    count = RULES["direct_access"]["directions"]
    for row in (oxygen_shell(tmp_path, []), oxygen_shell(tmp_path, [(0, 0, 3)], other_water=True)):
        assert row["exposure"]["oxygen_area_angstrom2"] == pytest.approx(area, rel=1e-5)
        assert row["exposure"]["fraction"] == pytest.approx(1)
        assert row["direct_access"]["clear_paths"] == count
    cap = oxygen_shell(tmp_path, [(0, 0, 3)])
    fraction = 0.5 + 3 / (4 * radius)
    assert cap["exposure"]["fraction"] == pytest.approx(fraction, abs=0.03)
    assert cap["direct_access"]["clear_paths"] / count == pytest.approx(fraction, abs=1 / count)
    distant = oxygen_shell(tmp_path, [(0, 0, 12)])
    assert distant["exposure"]["fraction"] == pytest.approx(1)
    # A remote blocker reduces the set of open rays, without touching local SASA.
    assert 0 < distant["direct_access"]["clear_paths"] < count


def test_fully_occluded_site(tmp_path):
    row = oxygen_shell(
        tmp_path, [(3, 0, 0), (-3, 0, 0), (0, 3, 0), (0, -3, 0), (0, 0, 3), (0, 0, -3)]
    )
    assert row["exposure"]["oxygen_area_angstrom2"] == pytest.approx(0)
    assert row["direct_access"] == {"status": "no_sampled_path", "clear_paths": 0}
    assert "occluded_candidate" in row["labels"] and "exposed_candidate" not in row["labels"]


def test_assembly_omission_has_distinct_provenance(cif, execute):
    cif.write_text(cif.read_text().replace("1 '(1,2)' P,W", "1 '(1,2)' P"))
    out = execute(PrepareWorkflow, PrepareConfig(input_path=cif, selection={"assembly": "1"}))
    water = read_json(out.paths["water_annotations"])
    assert water["removed"] == [] and water["waters"] == {}
    assert water["inventory"]["outside_assembly"] == ["AB:102"]
    assert water["inventory"]["deposited"]["AB:102"]["sites"] == ["a110"]


def test_water_removal_is_bound_to_reviewed_evidence_and_order(pdb, execute):
    initial = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    water = read_json(initial.paths["water_annotations"])["waters"]["A:201"]
    change = {
        "action": "remove",
        "water_id": "A:201",
        "reason": "audited change",
        "actor": "reviewer",
        "evidence_sha256": water["evidence_sha256"],
    }

    def edit(parent, decision):
        return execute(
            DeriveWorkflow,
            DeriveConfig(
                bundle=parent.paths["prepared_package"],
                purpose="docking",
                water_decisions=[decision],
            ),
        )

    prior = edit(initial, {**change, "water_id": "A:202", "evidence_sha256": None})
    with pytest.raises(ReviewRequired, match="Evidence changed"):
        edit(prior, change)
    dry = edit(initial, change)
    wet = edit(dry, {"action": "restore", "water_id": "A:201", "reason": "restore test"})
    assert wet.paths["complex"].read_bytes() == initial.paths["complex"].read_bytes()
    assert wet.paths["prepared_mmcif"].read_bytes() == initial.paths["prepared_mmcif"].read_bytes()
