"""Regression for the iDockYa diagnostic, without requiring Java or PyOCL."""

from pathlib import Path

import pytest


@pytest.fixture
def diagnostic(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "benchmarks"))
    import idockya

    return idockya


def test_order_and_rounding_do_not_mask_coordinate_changes(diagnostic):
    expected = {"a": (8, [0, 1.000499, 0]), "b": (8, [0, 2.000501, 0])}
    observed = [(8, [0, 2.000999, 0]), (8, [0, 0.999998, 0])]
    assert diagnostic.correspondence(expected, observed) == ["b", "a"]
    for alternative in [
        observed[:1],
        [observed[0]] * 2,
        [observed[0], (7, [0, 1, 0])],
        [observed[0], (8, [0, 1.0012, 0])],
    ]:
        with pytest.raises(ValueError):
            diagnostic.correspondence(expected, alternative)
    with pytest.raises(ValueError, match="ambiguous"):
        diagnostic.correspondence({**expected, "extra": expected["a"]}, observed)


def test_compensated_charge_errors_and_different_bonds(diagnostic):
    ids = ["z", "x", "y"]
    parents = {"x": "r1", "y": "r2", "z": "r2"}
    expected = {frozenset(("x", "y")), frozenset(("y", "z"))}
    reference = {"r1": 1, "r2": -1}
    report = diagnostic.comparison(ids, parents, [(0, 2), (1, 2)], [0, 0, 0], expected, reference)
    assert report["charge"] == 0
    assert report["charge_differences"] == {
        "r1": {"expected": 1, "observed": 0},
        "r2": {"expected": -1, "observed": 0},
    }
    for bonds in [[(0, 1), (1, 2)], [(0, 2), (1, 2), (2, 0)]]:
        with pytest.raises(ValueError, match="connectivity"):
            diagnostic.comparison(ids, parents, bonds, [0, 1, -1], expected, reference)
