"""Geometry controls independent of the biomolecular water annotations."""

import csv
import json
import math
from itertools import product

import gemmi
import pytest

from cadd_structure.preparation.config import PrepareConfig, ValidateConfig
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.probe_paths import Search, distances2, evaluate
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.waters import DirectAccess

from .conftest import atom


def model_at(tmp_path, points):
    path = tmp_path / "case.pdb"
    sites = [atom(1, "O", "HOH", 1, (0, 0, 0), "O", het=True)]
    for i, xyz in enumerate(points, 2):
        sites.append(atom(i, "O", "LIG", i, xyz, "O", het=True))
    path.write_text("\n".join([*sites, "END", ""]))
    return load_model(path)


def walls(opening):
    # A locally exposed oxygen inside six intersecting walls of inflated atoms.
    # The opening faces a second wall. A probe must turn before leaving.
    for x, y, z in product(range(-6, 7, 3), repeat=3):
        if max(abs(x), abs(y), abs(z)) == 6:
            if opening and x == 6 and abs(y) < 6 and abs(z) < 6:
                continue
            yield x, y, z
    if opening:
        for y, z in product(range(-12, 13, 3), repeat=2):
            yield 15, y, z


def closest(point, start, step, infinite):
    # Independent scalar projection, including endpoints and the final ray.
    q = sum((x - b) * d for x, b, d in zip(point, start, step, strict=True))
    norm = sum(d * d for d in step)
    t = max(q / norm, 0) if norm else 0
    t = t if infinite else min(t, 1)
    return math.dist(point, [b + t * d for b, d in zip(start, step, strict=True)])


def check_path(model, report):
    row = report["waters"]["A:1"]
    final = row["outgoing_unit_vector"]
    points = row["points_angstrom"]
    radius = gemmi.Element("O").vdw_r + 1.4
    assert math.dist((0, 0, 0), points[0]) == pytest.approx(radius)
    assert math.hypot(*final) == pytest.approx(1)
    distances = {}
    for i, start in enumerate(points):
        ray = i == len(points) - 1
        step = final if ray else [x - b for x, b in zip(points[i + 1], start, strict=True)]
        for a in model.atoms.values():
            distance = closest(a.xyz, start, step, ray)
            if a.uid == row["oxygen_id"]:
                assert distance >= radius - 1e-9
            else:
                assert distance > radius
                distances[a.uid] = min(distance - radius, distances.get(a.uid, math.inf))
    if distances:
        assert row["minimum_nonwater_gap_angstrom"] == pytest.approx(
            min(distances.values()), abs=1e-10
        )
        assert distances[row["limiting_atom"]] == pytest.approx(min(distances.values()))
    else:
        assert row["limiting_atom"] is None and row["minimum_nonwater_gap_angstrom"] is None


def test_intersections_between_grid_points_and_beyond_the_last_point():
    np = pytest.importorskip("numpy")
    centers = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [-2.0, 0.0, 0.0]])
    starts = np.array([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    steps = np.array([[2.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    assert distances2(starts, steps, centers).tolist() == [[0.0, 16.0, 1.0], [1.0, 26.0, 5.0]]
    assert distances2(starts, steps, centers, ray=True).tolist() == [
        [0.0, 0.0, 1.0],
        [1.0, 26.0, 5.0],
    ]


@pytest.mark.parametrize("spacing", [0.4, 0.75, 1.0])
def test_bent_opening_is_accessible_without_a_straight_sampled_ray(tmp_path, spacing):
    pytest.importorskip("scipy")
    model = model_at(tmp_path, walls(True))
    report = evaluate(model, ["A:1"], spacing)
    row = report["waters"]["A:1"]
    assert row["status"] == "grid_path"
    assert row["direct_rays"] == 0 and row["sampled_contacts"] > 0
    check_path(model, report)
    search = Search(DirectAccess(model), spacing)
    limited = search.measure(model.atoms[row["oxygen_id"]], limit=1)
    assert limited["status"] == "search_limit" and "points_angstrom" not in limited


def test_open_capped_enclosed_and_unknown(tmp_path):
    pytest.importorskip("scipy")
    for sites in ([], [(4, 0, 0)]):
        model = model_at(tmp_path, sites)
        report = evaluate(model, ["A:1"], 0.75)
        assert report["waters"]["A:1"]["status"] == "direct"
        check_path(model, report)
    model = model_at(tmp_path, walls(False))
    row = evaluate(model, ["A:1"], 0.75)["waters"]["A:1"]
    assert row["status"] == "no_sampled_path" and row["sampled_contacts"] == 256
    close = [(3, 0, 0), (-3, 0, 0), (0, 3, 0), (0, -3, 0), (0, 0, 3), (0, 0, -3)]
    model = model_at(tmp_path, close)
    assert evaluate(model, ["A:1"], 0.75)["waters"]["A:1"]["status"] == "no_sampled_contact"
    model.by_id["A:2"].sites[0].element = "X"
    assert evaluate(model, ["A:1"], 0.75)["waters"]["A:1"]["status"] == "unknown_radius"
    model.by_id["A:1"].sites[0].occupancy = 0
    assert evaluate(model, ["A:1"], 0.75)["waters"]["A:1"]["status"] == "ambiguous_site"


def test_validate_reports_paths_without_changing_a_package(pdb, execute):
    pytest.importorskip("scipy")
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    package = prepared.paths["prepared_package"]
    data = package.read_bytes()
    out = execute(ValidateWorkflow, ValidateConfig(bundle=package, probe_path_waters=["A:201"]))
    report = read_json(out.paths["validation_report"])["probe_paths"]
    assert "points_angstrom" in report["waters"]["A:201"]
    points = out.paths["gui_analysis_manifest"].parent / "probe_positions.csv"
    with points.open() as handle:
        rows = list(csv.DictReader(handle))
    assert rows[0]["water"] == "A:201" and rows[-1]["outgoing_unit_vector"]
    saved = report["waters"]["A:201"]
    for row, point in zip(rows, saved["points_angstrom"], strict=True):
        assert [float(row[k]) for k in "xyz"] == pytest.approx(point, abs=0.000051)
    assert json.loads(rows[-1]["outgoing_unit_vector"]) == pytest.approx(
        saved["outgoing_unit_vector"], abs=0.00000051
    )
    assert all(not row["outgoing_unit_vector"] for row in rows[:-1])
    assert package.read_bytes() == data
    with pytest.raises(ReviewRequired, match="retained water"):
        execute(ValidateWorkflow, ValidateConfig(bundle=package, probe_path_waters=["A:2001"]))


def test_reject_duplicate_sites_and_invalid_spacing(tmp_path):
    for fields in (
        {"probe_path_waters": ["A:1", "A:1"]},
        {"probe_path_waters": [" "]},
        {"probe_grid_angstrom": 0.0},
    ):
        with pytest.raises(ValueError):
            ValidateConfig(bundle=tmp_path / "test.zip", **fields)


def test_cached_lattice_matches_scalar_geometry_on_tile_boundaries(tmp_path):
    pytest.importorskip("scipy")
    import random

    import numpy as np

    from cadd_structure.preparation.probe_paths import OFFSETS, _Lattice

    rnd = random.Random(107)
    points = [[rnd.uniform(-12, 12) for _ in range(3)] for _ in range(30)]
    model = model_at(tmp_path, points)
    env = DirectAccess(model)
    centers = env.xyz.tolist()
    origin = np.array([0.45, -2.65, 0.07])
    for spacing in (0.4, 0.75, 1):
        lattice = _Lattice(Search(env, spacing), origin)
        for i in range(450):
            # Include negative nodes and steps crossing arbitrary tile faces.
            node = tuple(rnd.randint(-13, 13) for _ in range(3))
            step = rnd.choice(OFFSETS)
            other = tuple(a + b for a, b in zip(node, step, strict=True))
            point = (origin + spacing * np.asarray(node)).tolist()
            vector = [spacing * x for x in step]
            inside = any(closest(c, point, vector, False) <= lattice.search.radius for c in centers)
            blocked = (
                inside or closest(origin, point, vector, False) < lattice.search.radius - 1e-10
            )
            assert lattice.clear(node, other, step) == (not blocked)


@pytest.mark.parametrize("shift,expected", [(0, False), (-0.0001, False), (0.0001, True)])
def test_near_tangent_crossing_with_both_ends_outside(tmp_path, shift, expected):
    pytest.importorskip("scipy")
    import numpy as np

    from cadd_structure.preparation.probe_paths import _Lattice

    model = model_at(tmp_path, [(4.5, 2.92, 0)])
    model.by_id["A:2"].sites[0].xyz = (4.5, gemmi.Element("O").vdw_r + 1.4 + shift, 0)
    grid = _Lattice(Search(DirectAccess(model), 1), np.zeros(3))
    for vertex in ((4, 0, 0), (5, 0, 0)):
        assert grid.neighbors(vertex) is not None
    assert grid.clear((4, 0, 0), (5, 0, 0), (1, 0, 0)) == expected
    assert grid.clear((5, 0, 0), (4, 0, 0), (-1, 0, 0)) == expected
