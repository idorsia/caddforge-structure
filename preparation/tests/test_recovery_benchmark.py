"""Independent safeguards for the offline withheld-site scoring protocol."""

from pathlib import Path

import pytest

from cadd_structure.preparation.model import Site, load_model
from cadd_structure.preparation.validation import STANDARD_HEAVY

HERE = Path(__file__).parents[1]


@pytest.fixture()
def scoring(monkeypatch):
    monkeypatch.syspath_prepend(str(HERE / "benchmarks"))
    import recovery

    return recovery


def test_distinct_masks_and_chemical_coverage(scoring):
    identities = [name for entry in scoring.TARGETS.values() for name in entry.values()]
    assert len(identities) == len(set(identities)) == 20
    assert set(identities) == set(STANDARD_HEAVY)
    masks = [spec for code in scoring.TARGETS for spec in scoring.masks(code)]
    assert len(masks) == 41
    for _, name, mode, names in masks:
        if mode in {"sidechain", "distal"}:
            assert names and not names.intersection({"N", "CA", "C", "O"})
            assert ("CB" in names) == (mode == "sidechain")
        assert names <= STANDARD_HEAVY[name] | {"OXT"}


def phenylalanine():
    model = load_model(HERE / "examples" / "peptide-ethanol.pdb", "modelled")
    res = model.by_id["A:2"]
    res.name = "PHE"
    for name, xyz in {
        "CG": (0, 2, 1),
        "CD1": (1, 3, 1),
        "CD2": (-1, 3, 1),
        "CE1": (1, 4, 1),
        "CE2": (-1, 4, 1),
        "CZ": (0, 5, 1),
    }.items():
        res.sites.append(
            Site(uid=name, name=name, auth_name=name, element="C", xyz=xyz, source_id=name)
        )
    return model


def test_permutation_of_the_ring_is_joint_and_restricted_to_new_sites(scoring):
    reference = phenylalanine()
    candidate = reference.model_copy(deep=True)
    sites = candidate.by_id["A:2"].by_name

    def compare():
        return scoring.recovery_errors(reference, candidate, ["A:2"], origin="modelled")

    for group in ("CD", "CE"):
        a, b = sites[group + "1"], sites[group + "2"]
        a.xyz, b.xyz = b.xyz, a.xyz
        a.origin = b.origin = "modelled"
    result = compare()
    assert result["permuted_residues"] == ["A:2"]
    assert result["name_matched_rmsd_angstrom"] == 2
    assert result["symmetry_corrected_rmsd_angstrom"] == 0
    assert result["chi1_absolute_error_degrees"]["A:2"] == 0
    sites["CE1"].origin = "source"
    assert not compare()["permuted_residues"]
    sites["CE1"].origin = "modelled"
    sites["CE1"].charge = 1
    assert not compare()["permuted_residues"]
    sites["CE1"].charge = None
    sites["CE1"].xyz, sites["CE2"].xyz = sites["CE2"].xyz, sites["CE1"].xyz
    assert compare()["symmetry_corrected_rmsd_angstrom"] == pytest.approx(2**0.5, abs=1e-5)
    sites["CE1"].element = "N"
    with pytest.raises(ValueError, match="identity"):
        compare()


def test_alignment_is_not_permitted_to_hide_modified_observations(scoring):
    reference = phenylalanine()
    candidate = reference.model_copy(deep=True)
    site = candidate.by_id["A:2"].by_name["CB"]
    site.source_id = "12"
    with pytest.raises(ValueError, match="observation"):
        scoring._retained(reference, candidate, set())
    assert scoring._retained(reference, candidate, set(), reexported=True) == len(reference.atoms)
    site.occupancy = 0.5
    with pytest.raises(ValueError, match="observation"):
        scoring._retained(reference, candidate, set(), reexported=True)


def test_pair_masks_before_comparing_and_keep_abstentions(scoring):
    from copy import deepcopy

    row = {
        "entry": "1crn",
        "residue": "A:7",
        "component": "ILE",
        "seed": 1,
        "mode": "distal",
        "outcome": "review_required",
        "masked_sha256": "a" * 64,
        "withheld": ["CD1"],
        "retained_sites": 9,
    }
    first = {"engine": "pdbfixer", "sources": {"1crn": "input"}, "trials": [row]}
    second = deepcopy(first)
    second["engine"] = "promod3"
    (matching,) = second["trials"]
    assert scoring.paired(first, second)["distal"]["coverage"] == {"neither": 1}
    matching["outcome"] = "reconstructed"
    assert scoring.paired(first, second)["distal"]["coverage"] == {"promod3_only": 1}
    for key, value in (("masked_sha256", "b" * 64), ("residue", "A:8"), ("seed", 2)):
        changed = deepcopy(second)
        changed["trials"][0][key] = value
        with pytest.raises(ValueError, match="masks"):
            scoring.paired(first, changed)
    second["trials"].append(matching)
    with pytest.raises(ValueError, match="Repeated"):
        scoring.paired(first, second)
