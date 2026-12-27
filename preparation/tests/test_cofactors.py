"""Explicit component evidence, consumer mapping, replay and failure injection."""

import shutil
from pathlib import Path

import pytest
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.config import (
    MINIMIZATION_INPUTS,
    AdoptConfig,
    DeriveConfig,
    HandoffConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.handoff import HandoffWorkflow
from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.model import Model
from cadd_structure.preparation.operations import (
    AdoptWorkflow,
    DeriveWorkflow,
    PrepareWorkflow,
    ValidateWorkflow,
)
from cadd_structure.preparation.package import read_json, unpack
from cadd_structure.preparation.runtime import ReviewRequired

from .conftest import atom

EXAMPLES = Path(__file__).parents[1] / "examples"


@pytest.fixture
def component(tmp_path):
    source = tmp_path / "component.pdb"
    single = (EXAMPLES / "peptide-ethanol.pdb").read_text().splitlines()[:-1]
    # A small synthetic methanol molecule, used only to test the organic
    # cofactor reader, with its hydrogens withheld from the PDB.
    source.write_text(
        "\n".join(
            [
                *single,
                atom(27, "C1", "COF", 2, (-9, 0, 0), "C", chain="D", het=True),
                atom(28, "O1", "COF", 2, (-7.57, 0, 0), "O", chain="D", het=True),
                "END",
                "",
            ]
        )
    )
    ccd = tmp_path / "component.cif"
    ccd.write_text("""data_COF
_chem_comp.id COF
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
C1 C 0
O1 O 0
H1 H 0
H2 H 0
H3 H 0
HO H 0
loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
C1 O1 SING
C1 H1 SING
C1 H2 SING
C1 H3 SING
O1 HO SING
""")
    return {
        "input_path": source,
        "source_kind": "modelled",
        "cofactor_paths": [ccd],
        "cofactors": {"D:2": {"ccd_index": 0}},
    }


def test_unique_cofactor_inputs(component):
    for updates in [
        {"cofactors": {"D:2": {"ccd_index": 1}}},
        {"cofactors": {"D:2": {"sdf_index": 0, "ccd_index": 0}}},
        {"cofactors": {"D:2": {"ccd_index": 0, "sdf_mode": "same_frame"}}},
        {"cofactors": {}},
        {"selection": {"reference_ligand": "D:2"}},
    ]:
        with pytest.raises(ValueError):
            PrepareConfig(**{**component, **updates})


def test_cofactor_identity_and_replayed_files(component, tmp_path, execute):
    pytest.importorskip("rdkit")
    cfg = PrepareConfig(**component)
    parent = execute(PrepareWorkflow, cfg)
    assert parent.metrics["verified_cofactors"] == 1
    assert "reference_ligand" not in parent.paths
    entry = read_json(parent.paths["cofactor_graphs"])["graphs"]["D:2"]
    assert entry["smiles"] == "CO" and entry["sdf_only_hydrogens"] == 4
    assert set(entry["atom_map"]) == {"a27", "a28"}
    unbound = read_json(parent.paths["validation_report"])["unassigned_components"]
    assert unbound == ["B:1"]
    package = parent.paths["prepared_package"]
    child = execute(DeriveWorkflow, DeriveConfig(bundle=package, purpose="comparison"))
    assert (
        child.paths["cofactor_pose_0000"].read_bytes()
        == parent.paths["cofactor_pose_0000"].read_bytes()
    )
    assert (
        child.paths["cofactor_graphs"].read_bytes() == parent.paths["cofactor_graphs"].read_bytes()
    )
    for role in (
        "cofactor_manifest",
        "cofactor_graphs",
        "cofactor_input_0000",
        "cofactor_pose_0000",
    ):
        bundle = unpack(package, tmp_path / ("bad_" + role))
        path = bundle.paths[role]
        path.write_bytes(path.read_bytes() + b"\n")
        with pytest.raises(ValueError, match="(Cofactor|source evidence)"):
            verify(bundle)
    relocated = tmp_path / "independent.zip"
    shutil.copyfile(child.paths["prepared_package"], relocated)
    cfg.cofactor_paths[0].rename(tmp_path / "offline")
    cfg.input_path.rename(tmp_path / "original")
    parent.root.rename(tmp_path / "unavailable")
    assert (
        execute(ValidateWorkflow, ValidateConfig(bundle=relocated)).metrics["verified_cofactors"]
        == 1
    )


def test_disjoint_copies_reuse_one_authority(component, execute):
    pytest.importorskip("rdkit")
    source = component["input_path"]
    source.write_text(
        "\n".join(
            [
                *source.read_text().splitlines()[:-1],
                atom(29, "C1", "COF", 3, (-9, 6, 0), "C", chain="D", het=True),
                atom(30, "O1", "COF", 3, (-7.57, 6, 0), "O", chain="D", het=True),
                "END",
                "",
            ]
        )
    )
    component["cofactors"]["D:3"] = {"ccd_index": 0, "complete_hydrogens": True}
    out = execute(PrepareWorkflow, PrepareConfig(**component))
    assert out.metrics["verified_cofactors"] == 2
    data = read_json(out.paths["cofactor_graphs"])["graphs"]
    assert data["D:2"]["smiles"] == data["D:3"]["smiles"]
    assert not data["D:2"]["atom_map"].keys() & data["D:3"]["atom_map"].keys()
    assert data["D:3"]["sdf_only_hydrogens"] == 0
    assert data["D:2"]["sdf_sha256"] != data["D:3"]["sdf_sha256"]
    assert len([key for key in out.paths if key.startswith("cofactor_input_")]) == 1


def test_protein_and_linked_residues_cannot_be_cofactors(component, execute):
    with pytest.raises(ReviewRequired, match="retained nonpolymer"):
        execute(
            PrepareWorkflow, PrepareConfig(**{**component, "cofactors": {"A:1": {"ccd_index": 0}}})
        )
    path = component["input_path"]
    path.write_text(path.read_text().replace("END", "CONECT    1   27\nEND"))
    with pytest.raises(ReviewRequired, match="Linked cofactor"):
        execute(PrepareWorkflow, PrepareConfig(**component))


def _md_case(component, execute, complete=True):
    pytest.importorskip("cadd_md")
    pytest.importorskip("openmm")
    component["cofactors"]["D:2"]["complete_hydrogens"] = complete
    parent = execute(
        PrepareWorkflow,
        PrepareConfig(
            **component,
            selection={"reference_ligand": "B:1"},
            ligand_sdf=EXAMPLES / "ethanol.sdf",
            sdf_mode="same_frame",
            hydrogen_placement="md",
            termini_policy="charged",
        ),
    )
    child = execute(
        DeriveWorkflow, DeriveConfig(bundle=parent.paths["prepared_package"], purpose="md")
    )
    handoff = execute(
        HandoffWorkflow,
        HandoffConfig(bundle=child.paths["prepared_package"], consumer="md/minimize"),
    )
    return child, handoff


def test_md_requires_complete_cofactor(component, execute):
    with pytest.raises(ReviewRequired, match="complete cofactor"):
        _md_case(component, execute, complete=False)


def test_md_input_reader_preserves_organic_component(component, execute):
    child, out = _md_case(component, execute)
    detail = read_json(out.paths["handoff_report"])
    model = Model.model_validate(read_json(child.paths["model"]))
    ref = model.by_id["D:2"]
    assert len(ref.sites) == 6
    assert model.residues[-1].uid == "D:2"
    projection = read_json(child.paths["projections"])["complex"]["atom_serials"]
    assert projection[ref.sites[-1].uid] < projection[model.by_id["C:1"].sites[0].uid]
    graph = read_json(child.paths["cofactor_graphs"])["graphs"]["D:2"]
    assert len(graph["atom_map"]) == len(ref.sites)
    config = read_json(out.paths["md_cofactor_config"])["cofactors"]
    assert read_json(out.paths["consumer_config"])["cofactors"] == config
    (item,) = config
    assert item["residue_index"] == detail["cofactor_indices"]["D:2"]
    sdf = out.root / item["chemistry_path"]
    mapping = read_json(out.root / item["atom_map_path"])
    assert mapping["template_sha256"] == file_sha256(sdf) == graph["sdf_sha256"]
    assert mapping["complex_sha256"] == file_sha256(out.paths["complex"])
    assert len(mapping["atom_pairs"]) == 6


@pytest.mark.external
@pytest.mark.parametrize("mobility", ["fixed", "restrained"])
def test_md_replays_cofactor_pose(tmp_path, component, execute, mobility):
    if not all(
        shutil.which(exe) for exe in ["tleap", "antechamber", "pdb4amber", "sqm", "parmchk2"]
    ):
        pytest.skip("Requires AmberTools")
    child, out = _md_case(component, execute)
    from cadd_md.minimize.config import MinimizeConfig
    from cadd_md.minimize.workflow import MinimizeWorkflow
    from caddforge.core import JobStatus

    p = out.paths
    spec = read_json(p["md_cofactor_config"])["cofactors"][0]
    index = spec["residue_index"]
    for key in ("chemistry_path", "atom_map_path"):
        spec[key] = out.root / spec[key]
    region = {"component_mobility": {index: {"mobility": mobility}}}
    cfg = MinimizeConfig(
        complex_pdb_path=p["complex"],
        ligand_path=p["reference_ligand"],
        ligand_atom_map_path=p["ligand_atom_map"],
        protein_states_path=p["protein_states"],
        protein_links_path=p["protein_links"],
        ligand_net_charge=0,
        lig_resname="LIG",
        cofactors=[spec],
        **region,
        run_directory=tmp_path / "mdjob",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = MinimizeWorkflow(cfg)
    result = workflow.run(workflow.prepare_job())
    assert result.status == JobStatus.COMPLETED, result.metrics
    assert not result.extra["quality_flags"]
    names = {"complex": "minimized_complex", "ligand": "minimized_ligand"}
    settings = AdoptConfig(
        bundle=child.paths["prepared_package"],
        region_settings=region,
        **{
            field: result.paths[names.get(role, role)]
            for role, (field, _) in MINIMIZATION_INPUTS.items()
        },
    )
    revision = execute(AdoptWorkflow, settings)
    replay = execute(ValidateWorkflow, ValidateConfig(bundle=revision.paths["prepared_package"]))
    assert replay.metrics["verified_cofactors"] == 1
    key = "cofactor_pose_0000"
    assert (file_sha256(revision.paths[key]) == file_sha256(child.paths[key])) == (
        mobility == "fixed"
    )
    poses = read_json(revision.paths["displacement_report"])["sites"]
    assert {r["mobility"] for r in poses if r["residue"] == "D:2"} == {mobility}
    import csv

    filename = "displacement_summary.csv"
    table = revision.paths["gui_analysis_manifest"].parent / filename
    assert (
        replay.paths["gui_analysis_manifest"].parent / filename
    ).read_bytes() == table.read_bytes()
    with table.open() as stream:
        stats = next(
            r
            for r in csv.DictReader(stream)
            if r["selection"] == "cofactor" and r["frame"] == "raw"
        )
    assert stats["group"] == "D:2"
    assert (float(stats["maximum_A"]) == 0) == (mobility == "fixed")


def test_inspection_preserves_cofactor_graph_and_file_bindings(component, tmp_path, execute):
    pytest.importorskip("rdkit")
    from cadd_structure.preparation import gui_actions

    from .test_gui import committed

    source = component.pop("input_path")
    job, result = committed(tmp_path, source, **component)
    preview = read_json(result.paths["inspection"])["chemistry"]
    assert preview["cofactors"]["D:2"]["smiles"] == "CO"
    draft = gui_actions.prepare_draft(job, result)
    assert draft["cofactor_paths"] == [str(result.paths["cofactor_input_0000"])]
    draft.pop("__gui_source_job_ids")
    prepared = execute(PrepareWorkflow, PrepareConfig(**draft))
    assert read_json(prepared.paths["cofactor_graphs"])["graphs"] == preview["cofactors"]
    changed = {**draft, "cofactors": {"D:2": {"ccd_index": 0, "complete_hydrogens": True}}}
    with pytest.raises(ReviewRequired, match="stale"):
        execute(PrepareWorkflow, PrepareConfig(**changed))
