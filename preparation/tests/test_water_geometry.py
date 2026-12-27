"""Local geometry distinguishes heavy-atom adjacency from explicit water bridges."""

import pytest

from cadd_structure.preparation.config import Selection, WaterDecision
from cadd_structure.preparation.formats import mmcif
from cadd_structure.preparation.model import Link, load_model
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.selection import select
from cadd_structure.preparation.waters import annotate, decide

from .conftest import atom


def water(i, uid, xyz, name="O", element="O", **kw):
    return atom(i, name, "HOH", uid, xyz, element, het=True, **kw)


def environment(tmp_path, *lines, preview=False):
    src = tmp_path / "water.pdb"
    src.write_text("\n".join([*lines, "END", ""]))
    model = load_model(src)
    select(model, Selection(), preview=preview)
    return model


def test_directional_pairs_distinguish_protein_chains_and_reference_ligand(tmp_path):
    model = environment(
        tmp_path,
        atom(1, "O", "GLY", 1, (2.8, 0, 0), "O"),
        atom(2, "O", "GLY", 2, (-0.73, 2.7, 0), "O", chain="B"),
        atom(3, "N1", "LIG", 3, (0, 0, -2.8), "N", het=True),
        atom(4, "H1", "LIG", 3, (0, 0, -1.8), "H", het=True),
        water(5, 4, (0, 0, 0)),
        water(6, 4, (0.96, 0, 0), "H1", "H"),
        water(7, 4, (-0.25, 0.93, 0), "H2", "H"),
    )
    model.atoms["a7"].origin = "hydrogen"
    data = annotate(model, "A:3")
    assert data["rules"]["version"] == 3
    row = data["waters"]["A:4"]
    assert {"directional_interchain_pair", "directional_ligand_pair"} <= set(row["labels"])
    pairs = {tuple(p["partners"]): p for p in row["directional_pairs"]}
    assert len(pairs) == 3
    pair = pairs[("A:1", "B:2")]
    assert pair["kind"] == "interchain"
    assert [h["hydrogen"] for h in pair["directions"]] == ["a6", "a7"]
    assert [h["hydrogen_origin"] for h in pair["directions"]] == ["source", "hydrogen"]
    assert pairs[("A:1", "A:3")]["directions"][1]["acceptor"] == "a5"
    model.metadata["cofactors"] = {"A:3": {}}
    assert "directional_cofactor_pair" in annotate(model)["waters"]["A:4"]["labels"]


@pytest.mark.parametrize("exchange", [False, True])
def test_one_hydrogen_cannot_support_two_directions_simultaneously(tmp_path, exchange):
    directions = [water(4, 4, (0.96, 0, 0), "H1", "H")]
    second = (2.35, 1.39, 0)
    if exchange:
        directions = [
            water(4, 4, (0.96, 0, 0), "H1", "H", alt="A", occ=0.4),
            water(5, 4, (-0.25, 0.93, 0), "D1", "D", alt="B", occ=0.6),
        ]
        second = (-0.73, 2.7, 0)
    model = environment(
        tmp_path,
        atom(1, "O", "GLY", 1, (2.8, 0, 0), "O"),
        atom(2, "O", "GLY", 2, second, "O"),
        water(3, 4, (0, 0, 0)),
        *directions,
    )
    row = annotate(model)["waters"]["A:4"]
    assert "protein_bridge_candidate" in row["labels"]
    assert all(c["directional_evidence"] for c in row["contacts"])
    assert "directional_pairs" not in row


def test_ambiguous_attachment_and_positive_nitrogen_supply_no_direction(tmp_path):
    model = environment(
        tmp_path,
        atom(1, "N", "GLY", 1, (2.8, 0, 0), "N"),
        atom(2, "H", "GLY", 1, (1.8, 0, 0), "H"),
        atom(3, "CA", "GLY", 1, (1.8, 1.1, 0), "C"),
        atom(4, "N1", "LIG", 2, (0, 2.8, 0), "N", het=True),
        water(5, 3, (0, 0, 0)),
        water(6, 3, (0, 0.96, 0), "H1", "H"),
    )
    model.atoms["a4"].charge = 1
    row = annotate(model, "A:2")["waters"]["A:3"]
    assert "ligand_bridge_candidate" in row["labels"]
    assert all(c["basis"] == "heavy_atoms_only" for c in row["contacts"])
    assert "directional_pairs" not in row


def test_unresolved_water_does_not_join_two_components(tmp_path):
    model = environment(
        tmp_path,
        water(1, 1, (0, 0, 0)),
        water(2, 2, (2.8, 0, 0), alt="A", occ=0.5),
        water(3, 2, (2.8, 0.2, 0), alt="B", occ=0.5),
        water(4, 3, (5.6, 0, 0)),
        water(5, 4, (8.4, 0, 0), occ=0),
        water(6, 5, (-2.8, 0, 0)),
        water(7, 6, (5.6, 2.8, 0)),
        preview=True,
    )
    rows = annotate(model)["waters"]
    for uid in ("A:2", "A:4"):
        assert rows[uid]["protected"] and "network_id" not in rows[uid]
    for i, network in [(1, 1), (3, 3), (5, 1), (6, 3)]:
        row = rows[f"A:{i}"]
        assert row["network_id"] == f"A:{network}"
        assert row["network_size"] == 2
    assert any(c["kind"] == "unresolved_polar_neighbor" for c in rows["A:1"]["contacts"])


def edit(model, *entries, version=3):
    return decide(
        model,
        [
            WaterDecision(water_id=uid, action=action, reason="test water controls")
            for uid, action in entries
        ],
        None,
        False,
        "comparison",
        version=version,
    )


def test_rejected_batch_is_atomic_even_when_the_first_edit_is_valid(pdb):
    model = load_model(pdb)
    select(model, Selection())
    before = model.model_dump(mode="json")
    with pytest.raises(ReviewRequired, match="protected"):
        edit(model, ("A:201", "remove"), ("A:203", "remove"))
    assert model.model_dump(mode="json") == before
    model.links.append(Link(a="a11", b="a2", kind="covale", source="control"))
    before = model.model_dump(mode="json")
    with pytest.raises(ReviewRequired, match="covalently linked"):
        edit(model, ("A:204", "remove"), ("A:201", "remove"))
    assert model.model_dump(mode="json") == before
    with pytest.raises(ValueError, match="Unsupported water"):
        edit(model, ("A:201", "remove"), version=4)
    assert model.model_dump(mode="json") == before


def test_restore_subset_of_connected_waters_in_original_order(pdb):
    model = load_model(pdb)
    select(model, Selection())
    model.links.insert(0, Link(a="a4", b="a11", kind="hydrog", source="control"))
    model.links.extend(
        [
            Link(a="a11", b="a12", kind="hydrog", source="control"),
            Link(a="a12", b="a9", kind="hydrog", source="control"),
        ]
    )
    original = mmcif(model)
    saved = model.links.copy()
    edit(model, ("A:202", "remove"), ("A:201", "remove"))
    assert model.metadata["removed_link_indices"] == [0, 2, 3]
    assert model.links == [saved[1]]
    edit(model, ("A:201", "restore"), ("A:204", "remove"))
    assert model.links == saved[:2]
    assert model.removed_links == saved[2:]
    edit(model, ("A:204", "restore"), ("A:202", "restore"))
    assert "removed_link_indices" not in model.metadata
    assert not model.removed_links and model.links == saved
    assert mmcif(model) == original


def test_version_two_replay_can_precede_new_edits(pdb):
    model = load_model(pdb)
    select(model, Selection())
    edit(model, ("A:201", "remove"), version=2)
    assert model.history[-1]["rule_version"] == 2
    assert "partner_kind" not in model.history[-1]["evidence"]["contacts"][0]
    after = edit(model, ("A:201", "restore"))
    assert model.history[-1]["rule_version"] == 3
    assert "partner_kind" in after["waters"]["A:201"]["contacts"][0]


def test_network_view_counts_pairs_once_and_replays_after_removal(tmp_path, execute):
    import csv

    from cadd_structure.preparation.config import DeriveConfig, PrepareConfig, ValidateConfig
    from cadd_structure.preparation.operations import (
        DeriveWorkflow,
        PrepareWorkflow,
        ValidateWorkflow,
    )

    p = tmp_path / "chain.pdb"
    p.write_text(
        "\n".join(
            [
                atom(1, "O1", "LIG", 2, (2.9, 2.9, 0), "O", het=True),
                *[water(10 + i, 100 + i, (i * 2.9, 0, 0)) for i in range(5)],
                atom(42, "ZN", "ZN", 9, (11.6, 2.1, 0), "Zn", het=True),
                "END",
                "",
            ]
        )
    )
    parent = execute(PrepareWorkflow, PrepareConfig(input_path=p, source_kind="modelled"))

    def groups(out):
        folder = out.paths["gui_analysis_manifest"].parent
        with (folder / "water_networks.csv").open() as stream:
            return list(csv.DictReader(stream))

    (network,) = groups(parent)
    assert network["members"] == "A:100, A:101, A:102, A:103, A:104"
    assert network["sites"] == network["area_unavailable"] == "5"
    assert network["oxygen_pairs"] == "4"
    assert network["pairs_with_direction"] == "0"
    assert network["protected"] == "1"
    assert network["polar_partners"] == "component A:2"
    derived = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=parent.paths["prepared_package"],
            purpose="comparison",
            water_decisions=[
                {
                    "water_id": "A:101",
                    "action": "remove",
                    "reason": "Release the central site for this comparison",
                }
            ],
        ),
    )
    (after,) = groups(derived)
    assert after["members"] == "A:102, A:103, A:104"
    assert after["oxygen_pairs"] == "2" and after["polar_partners"] == ""
    assert after["protected"] == "1"
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=derived.paths["prepared_package"]))
    assert groups(checked) == [after] and groups(parent) == [network]
    assert checked.metrics["waters"] == 4
