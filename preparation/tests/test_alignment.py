import pytest

from cadd_structure.preparation.alignment import AlignWorkflow
from cadd_structure.preparation.config import AlignConfig
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired

from .conftest import atom


def test_known_transform_and_ambiguous_water_pairs(tmp_path, execute):
    reference = tmp_path / "reference.pdb"
    moving = tmp_path / "moving.pdb"
    points = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)]

    def write(path, chain, transform, waters):
        lines = [
            atom(i, "CA", "GLY", i, transform(*p), "C", chain=chain)
            for i, p in enumerate(points, 1)
        ]
        lines.append("TER")
        lines.extend(
            atom(i, "O", "HOH", i, transform(*p), "O", chain=chain, het=True)
            for i, p in enumerate(waters, 8)
        )
        path.write_text("\n".join([*lines, "END", ""]))

    write(reference, "A", lambda *p: p, [(7, 7, 7), (7, 7, 7.4), (0, 0, 8)])
    write(moving, "B", lambda x, y, z: (4 - y, x, z), [(7, 7, 7.1), (0, 0, 7.9)])
    before = moving.read_bytes()
    output = execute(
        AlignWorkflow,
        AlignConfig(input_path=moving, reference_path=reference, chain_pairs={"B": "A"}),
    )
    data = read_json(output.paths["alignment"])
    assert data["rmsd_angstrom"] < 1e-6
    assert data["translation_angstrom"] == pytest.approx([0, 4, 0], abs=1e-7)
    assert output.metrics["unique_water_pairs"] == 1
    assert [
        row["status"] for row in read_json(output.paths["water_comparison"])["candidates"]
    ].count("ambiguous") == 2
    assert moving.read_bytes() == before


def test_alignment_rejects_underdetermined_mapping(pdb, execute):
    with pytest.raises(ReviewRequired, match="non-collinear"):
        execute(
            AlignWorkflow, AlignConfig(input_path=pdb, reference_path=pdb, chain_pairs={"A": "A"})
        )
    with pytest.raises(ValueError, match="one-to-one"):
        AlignConfig(input_path=pdb, reference_path=pdb, chain_pairs={"A": "A", "B": "A"})
