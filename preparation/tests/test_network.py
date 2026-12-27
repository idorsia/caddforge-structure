"""Identity-level controls for independent hydrogen network evidence."""

import pytest

from cadd_structure.preparation import network
from cadd_structure.preparation.config import NetworkConfig, PrepareConfig
from cadd_structure.preparation.formats import project
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import PrepareWorkflow
from cadd_structure.preparation.orientations import compare, identify
from cadd_structure.preparation.runtime import ReviewRequired

from .conftest import atom


def _read(tmp_path, rows):
    path = tmp_path / "proposal.pdb"
    path.write_text("\n".join([*rows, "END", ""]))
    return load_model(path)


def test_independent_rotations_observed_isotope_and_metal(tmp_path):
    before = _read(
        tmp_path,
        [
            atom(10, "OG", "SER", 12, (0, 0, 0), "O"),
            atom(11, "HG", "SER", 12, (1, 0, 0), "H"),
            atom(20, "O", "HOH", 19, (2.8, 0, 0), "O", het=True),
            atom(21, "D1", "HOH", 19, (3.8, 0, 0), "D", het=True),
            atom(22, "ZN", "ZN", 21, (2.8, 2.1, 0), "Zn", het=True),
            "CONECT   20   22",
        ],
    )
    h = before.by_id["A:12"].by_name["HG"]
    h.origin = "hydrogen"
    after = before.model_copy(deep=True)
    after.atoms[h.uid].xyz = (0, 1, 0)
    result = compare(before, after, {})
    assert result["status"] == "review"
    assert result["changes"][0]["group"] == "hydroxyl"
    contacts = result["contact_candidates"]
    assert not contacts["only_after"] and contacts["only_before"][0]["hydrogen"] == h.uid
    assert contacts["only_before"][0]["angle_degrees"] == 180
    after.by_id["A:19"].by_name["D1"].xyz = (2.8, 0, 1)
    after.by_id["A:21"].sites[0].xyz = (2.8, 2.101, 0)
    after.links.clear()
    rejected = compare(before, after, {})
    assert rejected["status"] == "incompatible"
    assert {
        "metal",
        "protected_component",
        "heavy_atom",
        "observed_hydrogen",
        "link_inventory",
    } <= set(rejected["conflicts"])
    assert len(rejected["links_lost"]) == 1


def test_preserved_hydrogen_count_does_not_prove_histidine_state(tmp_path):
    before = _read(
        tmp_path,
        [
            atom(1, "ND1", "HIS", 3, (0, 0, 0), "N", ins="A"),
            atom(2, "NE2", "HIS", 3, (2.4, 0, 0), "N", ins="A"),
            atom(3, "HD1", "HIS", 3, (-1, 0, 0), "H", ins="A"),
        ],
    )
    after = before.model_copy(deep=True)
    after.by_id["A:3:A"].by_name["HD1"].xyz = (3.4, 0, 0)
    result = compare(before, after, {"A:3:A": {"state": "HID"}})
    assert result["changed_states"] == [
        {"residue": "A:3:A", "locked": "HID", "before": {"ND1": 1}, "after": {"NE2": 1}}
    ]
    assert {"reviewed_state", "reattached"} <= set(result["conflicts"])
    after.by_id["A:3:A"].by_name["HD1"].xyz = (1.2, 0, 0)
    assert "ambiguous_attachment" in compare(before, after, {})["conflicts"]


def test_output_alias_needs_a_complete_terminal_triplet(tmp_path):
    def rows(name):
        return [
            atom(8, "N", "LYS", 2, (0, 0, 0), "N"),
            atom(1, name, "LYS", 2, (-1, 0, 0), "H"),
            atom(5, "H2", "LYS", 2, (0, 1, 0), "H"),
            atom(4, "H3", "LYS", 2, (0, 0, 1), "H"),
        ]

    original = _read(tmp_path, rows("H1"))
    keys = project(original).residues
    renamed = _read(tmp_path, list(reversed(rows("H"))))
    matched, aliases = identify(renamed, original, keys)
    assert aliases == {original.by_id["A:2"].by_name["H1"].uid: ["H1", "H"]}
    assert compare(original, matched, {})["status"] == "unchanged"
    partial, aliases = identify(_read(tmp_path, rows("H")[:-1]), original, keys)
    assert aliases == {}
    assert compare(original, partial, {})["flags"] == {"added": 1, "removed": 2}


def test_flip_keeps_atom_identity(tmp_path):
    original = _read(
        tmp_path,
        [
            atom(1, "OD1", "ASN", 7, (1, 2, 3), "O"),
            atom(2, "ND2", "ASN", 7, (1, 4, 3), "N"),
        ],
    )
    after = original.model_copy(deep=True)
    first, last = after.residues[0].sites
    first.xyz, last.xyz = last.xyz, first.xyz
    result = compare(original, after, {})
    assert result["possible_flips"] == [
        {"residue": "A:7", "component": "ASN", "exchanged_positions": [[first.uid, last.uid]]}
    ]
    assert "heavy_atom" in result["conflicts"]
    first.element = "N"
    assert not compare(original, after, {})["possible_flips"]
    first.element = "O"
    after.residues[0].name = "ASP"
    assert not compare(original, after, {})["possible_flips"]


def test_probe_endpoints_require_exact_insertions_and_atom_names(pdb):
    model = load_model(pdb)
    keys = project(model).residues
    src = {"chainID": "A", "resID": 22, "iCode": "B", "resName": "ALA", "atomName": "O", "alt": ""}
    target = {
        "chainID": "A",
        "resID": 202,
        "iCode": "",
        "resName": "HOH",
        "atomName": "H?",
        "alt": "",
    }
    data = {
        "flat_results": [{"src": src, "target": target, "type": "hb", "dotCount": 11, "gap": -0.2}]
    }
    probe = network._probe(data, model, keys)
    assert probe["directed_counts"] == {"hb": 1}
    edge = probe["contacts"][0]
    assert edge["source"]["site"] == model.by_id["A:22:B"].by_name["O"].uid
    assert edge["target"]["site"] is None and edge["target"]["phantom"]
    for field, value in [("iCode", ""), ("atomName", "H?"), ("resName", "GLY")]:
        with pytest.raises(ValueError, match="Unmapped"):
            network._probe(
                {"flat_results": [{**data["flat_results"][0], "src": {**src, field: value}}]},
                model,
                keys,
            )
    data["flat_results"][0]["gap"] = float("nan")
    with pytest.raises(ValueError, match="Invalid"):
        network._probe(data, model, keys)


def test_network_analysis_requires_verified_hydrogen_placement(pdb, execute):
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    cfg = NetworkConfig(bundle=prepared.paths["prepared_package"], engine="pdb2pqr")
    with pytest.raises(ReviewRequired, match="hydrogenated MD projection"):
        execute(network.NetworkWorkflow, cfg)


def test_optimizer_parameters_and_missing_environment(tmp_path, monkeypatch):
    args = network._options("pdb2pqr", False)
    control = network._options("pdb2pqr", True)
    assert [x for x in control if x != "--noopt"] == args
    assert "--nodebump" in args and not any("pka" in s for s in args)
    assert "keep_existing_H=True" in network._options("reduce2", False)
    monkeypatch.setenv("CADD_STRUCTURE_CCTBX_PYTHON", str(tmp_path / "absent"))
    with pytest.raises(RuntimeError, match="CADD_STRUCTURE_CCTBX_PYTHON"):
        network._run("reduce2", tmp_path / "isolated", b"END\n")
    monkeypatch.setenv("CADD_STRUCTURE_PDB2PQR_PYTHON", "relative")
    with pytest.raises(ValueError, match="absolute"):
        network._run("pdb2pqr", tmp_path / "isolated", b"END\n")


def test_differential_uses_azimuth_only(tmp_path):
    import math
    from copy import deepcopy

    from cadd_structure.preparation import rotations

    parent = _read(
        tmp_path,
        [
            atom(11, "CB", "THR", 100, (32.310, 7.350, 20.382), "C"),
            atom(12, "OG1", "THR", 100, (32.200, 6.044, 19.874), "O"),
            atom(13, "HG1", "THR", 100, (33.118, 5.727, 19.930), "H"),
            "CONECT   11   12",
            "CONECT   12   13",
        ],
    )
    h = parent.residues[0].by_name["HG1"]
    h.origin = "hydrogen"
    control = parent.model_copy(deep=True)
    control.links.clear()
    proposed = control.model_copy(deep=True)
    proposed.atoms[h.uid].xyz = (31.293, 5.649, 20.081)
    report = {
        "scope": "complex",
        "engine": "pdb2pqr",
        "proposal": compare(parent, proposed, {}),
        "control": compare(parent, control, {}),
        "optimization_delta": compare(control, proposed, {}),
    }
    assert report["proposal"]["conflicts"] == ["link_inventory"]
    (record,) = rotations.review(parent, report)["candidates"]
    assert record["site"] == h.uid and record["proposal_offset_angstrom"] > 0.15
    assert abs(record["rotation_degrees"]) > 140
    for name in ("CB", "OG1"):
        pos = parent.residues[0].by_name[name].xyz
        assert abs(math.dist(h.xyz, pos) - math.dist(record["xyz_after"], pos)) < 1.0e-10
    assert h.xyz == (33.118, 5.727, 19.930)
    for role, field, value in [
        ("proposal", "conflicts", ["reviewed_state"]),
        ("proposal", "links_lost", []),
        ("control", "changes", [{}]),
        ("optimization_delta", "status", "unmatched_inventory"),
    ]:
        bad = deepcopy(report)
        bad[role][field] = value
        assert not rotations.review(parent, bad)["candidates"]
    assert not rotations.review(parent, {**report, "scope": "receptor"})["candidates"]
    h.origin = "source"
    assert not rotations.review(parent, report)["candidates"]


def test_review_choices_require_matched_files_and_an_individual_reason(pdb):
    from cadd_structure.preparation.config import DeriveConfig

    base = {"purpose": "comparison", "bundle": pdb}
    for fields in (
        {"network_report": pdb},
        {"hydroxyl_edits": {"H1": "test"}},
        {"hydroxyl_edits": {"H1": " "}},
    ):
        with pytest.raises(ValueError):
            DeriveConfig(**base, **fields)


def test_local_orientation_views_keep_identity_and_lost_partners(tmp_path):
    import json

    import gemmi
    from caddforge.core.filesystem import file_sha256

    from cadd_structure.preparation import flip_review
    from cadd_structure.preparation.runtime import Output
    from cadd_structure.preparation.views import Views

    before = _read(
        tmp_path,
        [
            atom(1, "OD1", "ASN", 7, (0, 0, 0), "O"),
            atom(2, "ND2", "ASN", 7, (0, 2, 0), "N"),
            atom(3, "HD21", "ASN", 7, (0, 3, 0), "H"),
            atom(4, "O", "HOH", 8, (0, 4.8, 0), "O", het=True),
            atom(5, "O", "HOH", 9, (0, -4.1, 0), "O", het=True),
            atom(6, "O", "HOH", 10, (0, 13, 0), "O", het=True),
        ],
    )
    after = before.model_copy(deep=True)
    after.residues.pop(1)
    after.atoms["a1"].xyz = (0, 2, 0)
    after.atoms["a2"].xyz = (0, -0.2, 0)
    after.atoms["a3"].xyz = (0, -1.2, 0)
    result = compare(before, after, {})
    output = Output(tmp_path / "published")
    review = flip_review.compare_shells(output, before, after, result, {})
    row = review["rows"][0]
    assert row["missing_sites"] == ["a4"]
    assert row["residues"] == ["A:7", "A:8", "A:9"]
    assert row["positions"][1]["contact_deltas"] == [
        {
            "change": "only_before",
            "index": 0,
            "role": "donor",
            "partner": "a4",
            "partner_residue": "A:8",
        }
    ]
    assert row["positions"][1]["to_other_position_angstrom"] == pytest.approx(0.2)
    for label, expected in (
        ("reviewed", ["a1", "a2", "a3", "a4", "a5"]),
        ("suggestion", ["a1", "a2", "a3", "a5"]),
    ):
        scene = row["scenes"][label]
        path = output.paths[scene["role"]]
        assert file_sha256(path) == scene["sha256"]
        block = gemmi.cif.read_file(str(path)).sole_block()
        assert list(block.find_values("_caddforge_site.atom_uid")) == expected
        assert set(block.find_values("_caddforge_site.origin")) == (
            {"modelled"} if label == "suggestion" else {"source"}
        )
    assert all(s.origin == "source" for s in after.atoms.values())
    views = Views(output)
    flip_review.views(views, {"proposal": result, "orientation_review": review})
    views.finish()
    page = json.loads((views.directory / "orientation_001.json").read_text())
    assert len(page["structures"]) == 2
    assert "incompatible" in page["warnings"][0]
    assert "1 missing" in page["warnings"][0]
    assert not {"prepared_package", "receptor", "complex"} & output.paths.keys()
