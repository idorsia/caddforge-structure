"""Observed protons are atoms with a position and a parent, even after label changes."""

import math

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import PrepareConfig
from cadd_structure.preparation.model import Model, load_model
from cadd_structure.preparation.operations import PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired


def peptide(path, letter, atom, h):
    """Small tripeptide with a diagnostic proton at a known position."""
    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSequence("A" + letter + "A"))
    assert AllChem.EmbedMolecule(mol, randomSeed=123) == 0
    AllChem.UFFOptimizeMolecule(mol)
    lines = [s for s in Chem.MolToPDBBlock(Chem.RemoveHs(mol)).splitlines() if s.startswith("ATOM")]
    ids = {s[12:16].strip(): s for s in lines if s[22:26].strip() == "2"}

    def xyz(name):
        return [float(ids[name][i : i + 8]) for i in (30, 38, 46)]

    origin = xyz(atom)
    carbon = xyz({"D": "CG", "E": "CD", "K": "CE"}[letter])
    position = [x + (x - y) / math.dist(origin, carbon) for x, y in zip(origin, carbon)]
    heavy = ids[atom]
    item = (
        heavy[:6]
        + f"{len(lines) + 1:5d} {h:>4s}"
        + heavy[16:30]
        + "".join(f"{v:8.3f}" for v in position)
        + heavy[54:76]
        + " H  "
    )
    lines.insert(lines.index(heavy) + 1, item)
    path.write_text("\n".join(lines + ["END", ""]))
    return path


@pytest.mark.parametrize(
    ("letter", "state", "atom", "hydrogen", "serialized"),
    [
        ("D", "ASH", "OD1", "HD1", "HD2"),
        ("E", "GLH", "OE1", "HE1", "HE2"),
        ("K", "LYN", "NZ", "HZ2", "HZ2"),
        ("K", "LYN", "NZ", "HZ3", "HZ2"),
    ],
)
def test_state_normalization_preserves_source_proton_and_oxygen(
    tmp_path, execute, letter, state, atom, hydrogen, serialized
):
    pytest.importorskip("cadd_md")
    source = peptide(tmp_path / "diagnostic.pdb", letter, atom, hydrogen)
    observed = load_model(source).by_id["A:2"]
    config = PrepareConfig(
        input_path=source,
        residue_states={"A:2": state},
        hydrogen_placement="md",
        termini_policy="charged",
    )
    paths = execute(PrepareWorkflow, config).paths
    decision = read_json(paths["protonation_states"])["A:2"]
    assert decision["proton_sites"] == [atom]
    assert decision["atom_ids"] == [observed.by_name[atom].uid]
    prepared = Model.model_validate_json(paths["model"].read_bytes()).by_id["A:2"]
    assert len(prepared.by_name) == len(prepared.sites)
    for site in observed.sites:
        assert prepared.by_name[site.name] == site
    normalized = file_sha256(paths["repair_effective_input"])
    assert normalized == read_json(paths["repair_protein_states"])["source_sha256"]
    assert normalized != file_sha256(paths["repair_input"])
    assert read_json(paths["repair_normalization"])["source_sha256"] == file_sha256(
        paths["repair_input"]
    )
    exported = load_model(paths["complex"]).by_id["A:2"]
    assert exported.by_name[serialized].xyz == observed.by_name[hydrogen].xyz
    if atom.endswith("1"):
        assert exported.by_name[atom[:2] + "2"].xyz == observed.by_name[atom].xyz
        with pytest.raises(ReviewRequired, match="Contradictory"):
            execute(
                PrepareWorkflow,
                PrepareConfig(input_path=source, residue_states={"A:2": observed.name}),
            )


def test_oxt_addition_retains_normalization_evidence(tmp_path, execute):
    pytest.importorskip("cadd_md")
    path = peptide(tmp_path / "fragment.pdb", "D", "OD1", "HD1")
    path.write_text(
        "".join(s for s in path.read_text().splitlines(keepends=True) if "OXT" not in s)
    )
    paths = execute(
        PrepareWorkflow,
        PrepareConfig(input_path=path, hydrogen_placement="md", termini_policy="charged"),
    ).paths
    result = Model.model_validate_json(paths["model"].read_bytes())
    assert result.by_id["A:3"].by_name["OXT"].origin == "terminal"
    assert read_json(paths["repair_normalization"])["normalization"]["reconstructed_oxt"]


@pytest.mark.parametrize(
    ("letter", "state", "oxygen", "hydrogen"),
    [("D", "ASH", "OD1", "HD1"), ("E", "GLH", "OE1", "HE1")],
)
def test_user_selects_oxygen_before_md_places_the_proton(
    tmp_path, execute, letter, state, oxygen, hydrogen
):
    pytest.importorskip("cadd_md")
    path = peptide(tmp_path / "proton.pdb", letter, oxygen, hydrogen)
    settings = {
        "input_path": path,
        "residue_states": {"A:2": state},
        "hydrogen_placement": "md",
        "termini_policy": "charged",
    }
    with pytest.raises(ReviewRequired, match="conflicts with an observed proton"):
        execute(
            PrepareWorkflow, PrepareConfig(**settings, acid_proton_sites={"A:2": oxygen[:2] + "2"})
        )
    path.write_text(
        "".join(s for s in path.read_text().splitlines(keepends=True) if hydrogen not in s)
    )
    source = load_model(path).by_id["A:2"]
    prepared = execute(
        PrepareWorkflow, PrepareConfig(**settings, acid_proton_sites={"A:2": oxygen})
    )
    paths = prepared.paths
    original = source.by_name[oxygen]
    final = Model.model_validate_json(paths["model"].read_bytes()).by_id["A:2"]
    assert final.by_name[oxygen] == original
    assert math.dist(original.xyz, final.by_name[hydrogen].xyz) < 1.2
    projection = load_model(paths["complex"]).by_id["A:2"]
    assert projection.by_name[oxygen[:2] + "2"].xyz == original.xyz
    assert projection.by_name[hydrogen[:2] + "2"].xyz == final.by_name[hydrogen].xyz
    assert read_json(paths["protonation_states"])["A:2"]["atom_ids"] == [original.uid]
    alternative = execute(
        PrepareWorkflow, PrepareConfig(**settings, acid_proton_sites={"A:2": oxygen[:2] + "2"})
    )
    key = "microstate_sha256"
    assert (
        read_json(paths["prepared_manifest"])[key]
        != read_json(alternative.paths["prepared_manifest"])[key]
    )
