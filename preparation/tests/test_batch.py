import gzip
from pathlib import Path

import pytest
from caddforge.core.artifacts import iter_manifest_paths
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.batch import BatchInputsWorkflow
from cadd_structure.preparation.config import BatchInputsConfig
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import input_digests
from cadd_structure.preparation.tools import BatchInputsTool

EXAMPLES = Path(__file__).parents[1] / "examples"


def test_pairing_is_ordered_and_independent_of_names(pdb, cif, tmp_path, execute):
    path = tmp_path / "also.pdb"
    path.write_bytes(gzip.compress(cif.read_bytes()))
    templates = []
    components = []
    for index, identity in enumerate(["BEN", "LIG"]):
        folder = tmp_path / str(index)
        folder.mkdir()
        ccd = folder / "same.cif"
        ccd.write_text(f"data_{identity}\n_chem_comp.id {identity}\n_chem_comp_atom.atom_id C1\n")
        mol = folder / "same.sdf"
        mol.write_bytes(
            (EXAMPLES / "ethanol.sdf").read_bytes().replace(b"\n", b"\n" if index else b"\r\n")
        )
        templates.append(mol)
        components.append(ccd)
    files = [path, pdb]
    cfg = BatchInputsConfig(
        member_paths=files,
        ligand_paths=templates,
        ccd_paths=components,
        expected_digests=[file_sha256(p) for p in files],
    )
    out = execute(BatchInputsWorkflow, cfg)
    pinned = input_digests(cfg)
    columns = {
        p.name: list(iter_manifest_paths(out.paths[p.result_path_key], p.path_collection_column))
        for p in BatchInputsTool.output_ports
        if p.path_collection_column
    }
    for port, field in [
        ("sources", "member_paths"),
        ("ccd", "ccd_paths"),
        ("ligand_sdf", "ligand_paths"),
    ]:
        assert [file_sha256(p) for p in columns[port]] == pinned[field]
    assert columns["sources"][0].name == "source.cif.gz"
    assert [read_json(p)["sha256"] for p in columns["source_records"]] == pinned["member_paths"]
    report = read_json(out.paths["batch_report"])
    assert [row["component"] for row in report["members"]] == ["BEN", "LIG"]
    assert [row["index"] for row in report["members"]] == [0, 1]
    assert all(p.is_relative_to(out.root) for rows in columns.values() for p in rows)


@pytest.mark.parametrize("field", ["ligand_paths", "ccd_paths", "expected_digests"])
def test_incomplete_pairs_are_invalid(pdb, cif, field):
    with pytest.raises(ValueError, match="one partner"):
        BatchInputsConfig(
            member_paths=[pdb, cif],
            **{field: [file_sha256(pdb) if field == "expected_digests" else pdb]},
        )


def test_no_unrequested_optional_partners_and_stale_revision(pdb, cif, execute):
    cfg = BatchInputsConfig(member_paths=[pdb, pdb])
    out = execute(BatchInputsWorkflow, cfg)
    assert out.metrics == {"members": 2, "unique_sources": 1}
    assert {"ligand_manifest", "ccd_manifest"}.isdisjoint(out.paths)
    with pytest.raises(ValueError, match="pinned"):
        execute(
            BatchInputsWorkflow,
            BatchInputsConfig(member_paths=[pdb], expected_digests=[file_sha256(cif)]),
        )
