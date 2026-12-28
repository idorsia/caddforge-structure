import gzip
import json

import gemmi
import pytest

from cadd_structure.preparation.config import (
    InspectConfig,
    PrepareConfig,
    Selection,
    ValidateConfig,
)
from cadd_structure.preparation.formats import ProjectionError, mmcif, project, verify_cif
from cadd_structure.preparation.model import load_model, rows
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.runtime import ReviewRequired
from cadd_structure.preparation.selection import select
from cadd_structure.preparation.validation import inventory

from .conftest import atom


def test_cif_observations_and_operator_instances(cif, execute):
    model = load_model(cif)
    assert model.metadata["entry"] == "1XAA"
    assert "1" in model.metadata["assemblies"]
    assert model.by_id["AB:72:A"].label_seq == "1"
    with pytest.raises(ReviewRequired, match="assembly"):
        select(model, Selection())
    select(model, Selection(assembly="1"))
    assert inventory(model)["counts"] == {"protein": 2, "water": 2}
    assert model.atoms["a100@1.1"].xyz == (1.123456, 2.0, 3.0)
    assert model.atoms["a100@1.2"].xyz == pytest.approx((38.876544, -2.0, 3.0))
    assert model.atoms["a110@1.2"].occupancy == 0.82
    assert len(set(project(model).residues.values())) == 4
    verify_cif(mmcif(model), model)
    out = execute(PrepareWorkflow, PrepareConfig(input_path=cif, selection={"assembly": "1"}))
    assert out.metrics["waters"] == 2
    assert "1.123456" in out.paths["prepared_mmcif"].read_text()


def test_prepared_input_observations_are_shared_by_copies_and_keep_missing_values(
    cif, tmp_path, execute
):
    from caddforge.core.filesystem import file_sha256

    source = tmp_path / "assembly.cif.gz"
    body = cif.read_text().replace("1 14 72 GLY AB N 1", "1 14 72 GLY AB ? 1")
    body = body.replace("1 15 72 GLY AB CA 1", "1 15 72 GLY AB . 1")
    body = body.replace("1 15 72 GLY AB O 1", "1 15 72 GLY AB '?' 1")
    source.write_bytes(gzip.compress(body.encode()))
    out = execute(PrepareWorkflow, PrepareConfig(input_path=source, selection={"assembly": "1"}))
    block = gemmi.cif.read(str(out.paths["prepared_mmcif"])).sole_block()
    (evidence,) = rows(block, "_caddforge_input.")
    assert evidence == {
        "version": "1",
        "sha256": file_sha256(source),
        "kind": "experimental",
        "format": "cif",
        "block": "1XAA",
        "model_number": "1",
        "assembly": "1",
    }
    mapping = {row["atom_uid"]: row for row in rows(block, "_caddforge_site.")}
    raw = list(rows(block, "_caddforge_input_site."))
    assert len(mapping) == 10 and len(raw) == 5
    assert all("pdbx_formal_charge" not in r for r in raw)
    assert raw[0]["auth_atom_id"] is None
    assert raw[1]["auth_atom_id"] is False
    assert raw[3]["auth_atom_id"] == "?"
    assert raw[4]["label_seq_id"] is False and raw[4]["pdbx_PDB_ins_code"] is None
    assert raw[0]["Cartn_x"] == "1.123456"
    assert raw[0]["label_asym_id"] == "P" and raw[0]["auth_asym_id"] == "AB"
    for op in ("1", "2"):
        site = mapping[f"a110@1.{op}"]
        assert site["input_row"] == "5" and site["input_atom_id"] == "110"
        assert site["assembly_operator"] == op
    source.write_bytes(gzip.compress(body.replace("1.123456", "1.125456").encode()))
    with pytest.raises(ValueError, match="differs from the selected source"):
        mmcif(load_model(cif), input_path=source)


def test_model_selection_and_repeated_author_number(pdb, tmp_path):
    content = pdb.read_text().split("CONECT")[0]
    path = tmp_path / "many.pdb.gz"
    path.write_bytes(
        gzip.compress(
            (
                "MODEL        1\n"
                + content
                + "ENDMDL\nMODEL        7\n"
                + content
                + "ENDMDL\nEND\n"
            ).encode()
        )
    )
    with pytest.raises(ReviewRequired, match="deposited models"):
        load_model(path)
    assert load_model(path, inventory=True).issues[0]["code"] == "model_choice"
    assert load_model(path, model_number=7).model_number == 7
    model = load_model(path, model_number=7)
    block = gemmi.cif.read_string(mmcif(model, input_path=path)).sole_block()
    (evidence,) = rows(block, "_caddforge_input.")
    assert evidence["model_number"] == "7" and evidence["block"] is False
    assert not list(rows(block, "_caddforge_input_site."))
    for row in rows(block, "_caddforge_site."):
        assert row["input_row"] is False
        assert row["input_atom_id"] == model.atoms[row["atom_uid"]].source_id
    with pytest.raises(ValueError, match="absent"):
        load_model(path, model_number=3)


def test_projection_overflow_retains_canonical(cif, execute):
    cif.write_text(cif.read_text().replace("72 GLY AB", "10000 GLY AB"))
    model = load_model(cif)
    with pytest.raises(ProjectionError, match="number"):
        project(model)
    out = execute(
        PrepareWorkflow, PrepareConfig(input_path=cif, selection={"assembly": "deposited"})
    )
    assert "complex" not in out.paths and "receptor" not in out.paths
    assert "10000" in out.paths["prepared_mmcif"].read_text()
    assert set(out.unavailable) == {"complex", "receptor"}


def test_coherent_alternatives(pdb, execute):
    body = pdb.read_text().splitlines()
    body[5:7] = [
        atom(6, "CA", "ALA", 22, (4, 2.7, 0), "C", ins="B", alt="A", occ=0.8),
        atom(16, "CA", "ALA", 22, (4, 2.7, 0.2), "C", ins="B", alt="B", occ=0.2),
        atom(7, "CB", "ALA", 22, (5.5, 2.52, 0), "C", ins="B", alt="A", occ=0.2),
        atom(17, "CB", "ALA", 22, (5.5, 2.52, 0.2), "C", ins="B", alt="B", occ=0.8),
    ]
    pdb.write_text("\n".join(body) + "\n")
    preview = execute(
        InspectWorkflow, InspectConfig(input_path=pdb, geometry_checks=["ramachandran"])
    )
    assert "geometry_input" not in preview.paths
    geometry = json.loads(preview.paths["inspection"].read_bytes())["geometry"]
    assert geometry["checks"]["ramachandran"]["status"] == "untested"
    assert "alternative" in geometry["checks"]["ramachandran"]["reason"]
    assert any(
        i["code"] == "altloc_choice"
        for i in json.loads(preview.paths["inspection"].read_bytes())["issues"]
    )
    with pytest.raises(ReviewRequired, match="conformation"):
        execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    model = load_model(pdb)
    select(model, Selection(alternatives={"A:22:B": "A"}))
    sites = model.by_id["A:22:B"].by_name
    assert sites["CA"].alt == sites["CB"].alt == "A"
    assert sites["CB"].uid == "a7"
    assert [(e.a, e.b, e.kind) for e in model.links] == [("a10", "a13", "metalc")]
    assert sites["CA"].occupancy == 0.8 and sites["CB"].occupancy == 0.2
    assert len(sites) == 5
    revised = execute(
        InspectWorkflow,
        InspectConfig(input_path=pdb, selection={"alternatives": {"A:22:B": "A"}}),
    )
    report = json.loads(revised.paths["inspection"].read_bytes())
    assert report["residues"][1]["alternatives"] == ["A"]
    choices = report["selection_choices"]["alternatives"]
    assert len(choices) == 1 and choices[0]["uid"] == "A:22:B"
    assert choices[0]["options"] == [
        {"label": letter, "complete": True, "sites": 2, "occupancy_range": [0.2, 0.8]}
        for letter in "AB"
    ]


def test_reselect_unselected_assembly_chain(cif, execute):
    result = execute(
        InspectWorkflow,
        InspectConfig(input_path=cif, selection={"assembly": "1", "chains": ["AB@1.1"]}),
    )
    report = json.loads(result.paths["inspection"].read_bytes())
    assert report["selected"]["polymer_chains"] == ["AB@1.1"]
    choices = report["selection_choices"]
    assert choices["polymer_chains"] == ["AB@1.1", "AB@1.2"]
    assert report["selected"]["counts"]["water"] == 2


def test_excluded_ligand_can_be_reselected(execute):
    from pathlib import Path

    source = Path(__file__).parents[1] / "examples" / "peptide-ethanol.pdb"
    result = execute(
        InspectWorkflow,
        InspectConfig(input_path=source, selection={"exclude": {"B:1": "Inspect the apo model"}}),
    )
    report = json.loads(result.paths["inspection"].read_bytes())
    assert all(row["uid"] != "B:1" for row in report["residues"])
    assert [r["uid"] for r in report["selection_choices"]["components"]] == ["B:1"]


def test_unreadable_assembly_is_reported(cif):
    cif.write_text(
        cif.read_text()
        .replace("_pdbx_struct_assembly.method_details\n", "")
        .replace(" ? dimeric", " dimeric")
    )
    model = load_model(cif)
    if "1" not in model.metadata["assemblies"]:
        assert model.issues[0]["code"] == "assembly_annotations"
    with pytest.raises(ReviewRequired, match="assembly"):
        select(model, Selection())
    select(model, Selection(assembly="deposited"))


def test_explicit_component_filters_protect_waters_and_metals(pdb):
    for uid in ["A:150", "A:201", "A:21"]:
        with pytest.raises(ReviewRequired, match="protected"):
            select(load_model(pdb), Selection(exclude={uid: "unwanted"}))
    with pytest.raises(ValueError, match="Unknown polymer"):
        select(load_model(pdb), Selection(chains=["not-a-chain"]))


def test_ambiguous_histidine_and_silent_mutation_are_not_automatic(pdb, execute):
    pdb.write_text(pdb.read_text().replace("ALA", "HIS"))
    with pytest.raises(ReviewRequired, match="histidine"):
        execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    pdb.write_text(pdb.read_text().replace("HIS", "HID"))
    with pytest.raises(ReviewRequired, match="Contradictory"):
        execute(PrepareWorkflow, PrepareConfig(input_path=pdb, residue_states={"A:22:B": "HIE"}))


def _with_segment(line, segment):
    return line[:72] + f"{segment:4}" + line[76:]


@pytest.mark.parametrize("segment", ["B2", "A1", ""])
def test_repeated_pdb_chain_after_ter_is_distinct(tmp_path, segment):
    path = tmp_path / "fragments.pdb"
    first = atom(1, "CA", "ALA", 9, (0, 2, 1), "C")
    second = atom(5, "CA", "ALA", 9, (6, 2, 1), "C")
    path.write_text(
        "\n".join(
            [
                _with_segment(first, "A1" if segment else ""),
                "TER",
                _with_segment(second, segment),
                "END",
                "",
            ]
        )
    )
    model = load_model(path)
    a, b = model.residues
    assert a.uid != b.uid and a.chain != b.chain and a.label_chain != b.label_chain
    assert a.entity == b.entity and a.auth_chain == b.auth_chain == "A"
    assert b.segment == segment and b.sites[0].uid == "a5"
    data = project(model)
    assert len(set(data.residues.values())) == 2
    assert data.data.splitlines()[2][72:76].decode().strip() == segment
    if not segment:
        assert "segment" not in b.model_dump(mode="json")
        assert b"_caddforge_site.segment_id" not in mmcif(model)
    path.write_bytes(mmcif(model))
    child = load_model(path)
    assert [(r.chain, r.segment, r.uid) for r in child.residues] == [
        (r.chain, r.segment, r.uid) for r in model.residues
    ]


def test_mixed_segment_requires_explicit_boundary(tmp_path):
    path = tmp_path / "mixed.pdb"
    path.write_text(
        "\n".join(
            [
                _with_segment(atom(1, "N", "ALA", 1, (0, 2, 1), "N"), "A1"),
                _with_segment(atom(2, "CA", "ALA", 1, (1, 2, 1), "C"), "A2"),
                "END",
                "",
            ]
        )
    )
    with pytest.raises(ValueError, match="segment identifiers"):
        load_model(path)


def test_segment_identity_from_pdb_through_review_and_replay(pdb, execute):
    lines = pdb.read_text().splitlines()
    lines[:9] = [_with_segment(line, "PROT") for line in lines[:9]]
    pdb.write_text("\n".join(lines) + "\n")
    inspection = execute(InspectWorkflow, InspectConfig(input_path=pdb))
    report = json.loads(inspection.paths["inspection"].read_bytes())
    assert report["residues"][0]["segment"] == "PROT"
    assert "segment" not in report["residues"][-1]
    result = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    prepared = load_model(result.paths["prepared_mmcif"])
    assert [r.segment for r in prepared.residues] == ["PROT"] * 2 + [""] * 5
    assert load_model(result.paths["complex"]).by_id["A:22:B"].segment == "PROT"
    assert (
        execute(ValidateWorkflow, ValidateConfig(bundle=result.paths["prepared_package"])).metrics[
            "integrity"
        ]
        == "passed"
    )
    with pytest.raises(ValueError, match="mmCIF identity"):
        verify_cif(mmcif(prepared).replace(b"PROT", b"TEST"), prepared)


def test_mmcif_segment_follows_assembly_without_truncation(cif):
    lines = cif.read_text().splitlines()
    lines.insert(lines.index("_atom_site.pdbx_PDB_model_num") + 1, "_atom_site.pdbx_PDB_segment_id")
    cif.write_text(
        "\n".join(
            line
            + (
                " long_segment"
                if line.startswith("ATOM ")
                else " ?"
                if line.startswith("HETATM ")
                else ""
            )
            for line in lines
        )
        + "\n"
    )
    model = load_model(cif)
    select(model, Selection(assembly="1"))
    assert [r.segment for r in model.residues if r.polymer] == ["long_segment"] * 2
    with pytest.raises(ProjectionError, match="segment"):
        project(model)
    cif.write_bytes(mmcif(model))
    assert [r.segment for r in load_model(cif).residues if r.polymer] == ["long_segment"] * 2


@pytest.mark.parametrize("second_number", [1, 2])
def test_ter_disulfide_requires_unique_author_address(tmp_path, second_number):
    path = tmp_path / "disulfide.pdb"
    path.write_text(
        "\n".join(
            [
                "SSBOND   1 CYS A    1    CYS B    2                          1555   1555  2.03",
                atom(1, "SG", "CYS", 1, (1, 2, 3), "S"),
                "TER",
                atom(3, "SG", "CYS", second_number, (2, 5, 3), "S"),
                "TER",
                atom(5, "SG", "CYS", 2, (3, 2, 3), "S", chain="B"),
                "END",
                "",
            ]
        )
    )
    model = load_model(path)
    if second_number == 1:
        assert not model.links
        assert [item["code"] for item in model.issues] == ["ambiguous_link"]
        assert model.issues[0]["ids"] == ["a1", "a3", "a5"]
    else:
        assert not model.issues
        assert [(link.a, link.b, link.kind) for link in model.links] == [("a1", "a5", "disulf")]


def test_segment_follows_reconstructed_and_placed_atoms(tmp_path, execute):
    from pathlib import Path

    pytest.importorskip("pdbfixer")
    pytest.importorskip("cadd_md")
    source = Path(__file__).parents[1] / "examples" / "peptide-ethanol.pdb"
    damaged = tmp_path / "peptide.pdb"
    lines = [
        _with_segment(line, "PEP")
        for line in source.read_text().splitlines()
        if line.startswith("ATOM") and int(line[6:11]) != 10
    ]
    damaged.write_text("\n".join([*lines, "TER", "END", ""]))
    before = load_model(damaged)
    result = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=damaged,
            source_kind="modelled",
            reconstruct_missing_atoms=True,
            hydrogen_placement="md",
            termini_policy="charged",
        ),
    )
    from cadd_structure.preparation.model import Model

    model = Model.model_validate_json(result.paths["model"].read_bytes())
    assert model.by_id["A:2"].by_name["CB"].origin == "reconstructed"
    assert any(a.origin == "hydrogen" for a in model.atoms.values())
    assert all(r.segment == "PEP" for r in model.residues)
    block = gemmi.cif.read(str(result.paths["prepared_mmcif"])).sole_block()
    for row in rows(block, "_caddforge_site."):
        if row["origin"] != "source":
            assert row["input_atom_id"] is False and row["input_row"] is False
        else:
            assert row["input_atom_id"] == before.atoms[row["atom_uid"]].source_id
    atoms = model.atoms
    assert all(atoms[k].xyz == original.xyz for k, original in before.atoms.items())
    for role in ("complex", "prepared_mmcif"):
        assert {r.segment for r in load_model(result.paths[role]).residues} == {"PEP"}
    assert (
        execute(ValidateWorkflow, ValidateConfig(bundle=result.paths["prepared_package"])).metrics[
            "integrity"
        ]
        == "passed"
    )


@pytest.mark.parametrize("use_segments", [True, False])
def test_repeated_water_address_survives_selection_and_restore(tmp_path, execute, use_segments):
    from cadd_structure.preparation.config import DeriveConfig
    from cadd_structure.preparation.operations import DeriveWorkflow
    from cadd_structure.preparation.package import read_json

    source = tmp_path / "solvent.pdb"
    first = atom(1, "O", "HOH", 1, (0, 0, 0), "O", het=True)
    second = atom(7, "O", "HOH", 1, (8, 2, 0), "O", het=True)
    if use_segments:
        first = _with_segment(first, "WAT1")
        second = _with_segment(second, "WAT2")
    source.write_text(f"{first}\nTER\n{second}\nEND\n")
    model = load_model(source)
    a, b = model.residues
    assert a.uid != b.uid and a.chain != b.chain
    parent = execute(PrepareWorkflow, PrepareConfig(input_path=source))
    assert parent.metrics["waters"] == 2
    keys = read_json(parent.paths["projections"])["complex"]["residue_keys"]
    assert keys[a.uid] != keys[b.uid]
    annotations = read_json(parent.paths["water_annotations"])["waters"]
    assert annotations[a.uid]["oxygen_id"] == "a1"
    assert annotations[b.uid]["oxygen_id"] == "a7"

    def revise(package, action):
        return execute(
            DeriveWorkflow,
            DeriveConfig(
                purpose="docking",
                bundle=package.paths["prepared_package"],
                water_decisions=[{"water_id": a.uid, "action": action, "reason": "identity check"}],
            ),
        )

    child = revise(parent, "remove")
    dry = read_json(child.paths["model"])
    assert dry["residues"] == [b.model_dump(mode="json")]
    assert dry["removed_waters"][a.uid] == a.model_dump(mode="json")
    restored = revise(child, "restore")
    assert (
        read_json(restored.paths["model"])["residues"]
        == read_json(parent.paths["model"])["residues"]
    )
    assert (
        restored.paths["prepared_mmcif"].read_bytes() == parent.paths["prepared_mmcif"].read_bytes()
    )
