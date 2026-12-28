"""Checked modelling alternatives with an exact synthetic held-out reference."""

import csv
import os
from pathlib import Path

import pytest
from caddforge.core import JobStatus
from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation import gui_actions, modelling
from cadd_structure.preparation.config import (
    Homology,
    InspectConfig,
    ModellingConfig,
    PrepareConfig,
    ValidateConfig,
)
from cadd_structure.preparation.formats import mmcif
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.modelling import ModellingWorkflow, _plan
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow, ValidateWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json
from cadd_structure.preparation.validation import structural_issues

PEPTIDE = Path(__file__).parents[1] / "examples" / "peptide-ethanol.pdb"


@pytest.fixture
def omission(tmp_path, monkeypatch):
    parent = load_model(PEPTIDE, "modelled")
    seq = []
    for i, r in enumerate(parent.residues[:3], 1):
        r.label_seq = str(i)
        seq.append({"entity_id": r.entity, "num": str(i), "mon_id": r.name})
    parent.metadata["entity_poly_seq"] = seq
    held = parent.residues.pop(1)
    path = tmp_path / "gap.cif"
    path.write_bytes(mmcif(parent))
    row = {
        "position": 2,
        "name": held.name,
        "atoms": [[a.name, a.element, list(a.xyz)] for a in held.sites],
    }
    proposal = {
        "donor": {"entry": "1abc"},
        "cluster": 1,
        "initial_stem_rmsd_angstrom": 3.0,
        "n_stem_rmsd_angstrom": 0.024,
        "c_stem_rmsd_angstrom": 0.004,
        "rows": [row],
        "ring_punch": False,
    }
    settings = {
        "input_path": path,
        "source_kind": "modelled",
        "chain": "A",
        "loop": {"left": "A:1", "right": "A:3", "sequence": "A"},
    }

    def engine(request, scratch):
        assert (
            request["template"] == "A-A" and request["target"] == "AAA" and request["emit"] == [2]
        )
        return {
            "search": {"found": 1, "closed": 1},
            "software": {"engine": "test"},
            "link_reference": {
                "bond_data": {"PEPTIDE": {"C_N": [1.33, 0.1]}},
                "angle_data": {"PEPTIDE": {key: [120, 5] for key in ("CA_C_N", "C_N_CA", "O_C_N")}},
            },
            "proposals": [proposal],
        }

    monkeypatch.setattr(modelling, "_engine", engine)
    return settings, proposal


def test_deposited_context_and_candidate_replay(omission, execute):
    from cadd_structure.preparation.alignment import AlignWorkflow
    from cadd_structure.preparation.config import AlignConfig

    options, _ = omission
    original = load_model(options["input_path"], "modelled")
    inspection = execute(
        InspectWorkflow, InspectConfig(input_path=options["input_path"], source_kind="modelled")
    )
    info = read_json(inspection.paths["inspection"])
    (chain,) = info["modelling_options"]["chains"]
    (loop,) = chain["loops"]
    assert loop["request"] == options["loop"]
    assert chain["chain"] == options["chain"] and chain["template_sequence"] == "AA"
    assert loop["first"] == loop["last"] == 2 and not chain["sidechains"]
    result = execute(ModellingWorkflow, ModellingConfig(**options))
    assert file_sha256(result.paths["original"]) == original.source_sha256
    report = read_json(result.paths["modelling_report"])
    assert report["plan"]["template_residue_by_column"] == ["A:1", None, "A:3"]
    trial = report["trials"][0]
    assert len(trial["peptides"]) == 2
    assert trial["numbering"][0]["number_source"] == "provisional_label_sequence"
    with result.paths["candidates_manifest"].open() as stream:
        (member,) = csv.DictReader(stream)
    model_path = result.root / member["source"]
    record = result.root / member["source_record"]
    assert member["sha256"] == file_sha256(model_path)
    model = load_model(model_path, "modelled", record=record)
    assert set(model.atoms) == set(original.atoms) | {a.uid for a in model.by_id["A:2"].sites}
    assert all(
        model.atoms[k].xyz == a.xyz and model.atoms[k].element == a.element
        for k, a in original.atoms.items()
    )
    assert all(
        a.origin == "modelled" and a.occupancy is None and a.b_iso is None
        for a in model.by_id["A:2"].sites
    )
    assert model.by_id["C:1"].kind == "water" and model.by_id["B:1"].kind == "component"
    with pytest.raises(ReviewRequired, match="source_kind"):
        load_model(model_path, record=record)
    with pytest.raises(ReviewRequired, match="source record"):
        load_model(model_path, "modelled")
    inputs = {"input_path": model_path, "source_record": record, "source_kind": "modelled"}
    compared = execute(
        AlignWorkflow,
        AlignConfig(
            **inputs,
            reference_path=model_path,
            reference_record=record,
            reference_kind="modelled",
            chain_pairs={"A": "A"},
        ),
    )
    comparison = read_json(compared.paths["alignment"])
    assert (
        comparison["inputs"]["source_record"]
        == comparison["inputs"]["reference_record"]
        == file_sha256(record)
    )
    assert comparison["site_pairs"][1]["moving_origin"] == "modelled"
    assert comparison["rmsd_angstrom"] < 1e-7
    preview = execute(InspectWorkflow, InspectConfig(**inputs))
    assert read_json(preview.paths["inspection"])["modelling"]["donor"]["entry"] == "1abc"
    with pytest.raises(ReviewRequired, match="reviewed modelling candidate"):
        execute(PrepareWorkflow, PrepareConfig(**inputs))
    prepared = execute(
        PrepareWorkflow, PrepareConfig(**inputs, inspection_path=preview.paths["inspection"])
    )
    assert prepared.metrics["waters"] == 1
    execute(ValidateWorkflow, ValidateConfig(bundle=prepared.paths["prepared_package"]))


@pytest.mark.parametrize("change", ["donor", "sequence", "coordinates", "identity"])
def test_changed_hypothesis_rejected(omission, execute, change):
    settings, _ = omission
    result = execute(ModellingWorkflow, ModellingConfig(**settings))
    path = result.paths["candidate_1"]
    receipt = result.paths["source_record_1"]
    data = read_json(receipt)
    if change == "donor":
        data["modelling"]["donor"]["entry"] = "3xyz"
    elif change == "sequence":
        data["modelling"]["plan"]["target"] = "GGG"
    else:
        original = path.read_bytes()
        if change == "coordinates":
            path.write_bytes(original.replace(b"3.09 ", b"4.09 ", 1))
        else:
            path.write_bytes(original.replace(b"pm2:CA", b"pm4:CA", 1))
        assert path.read_bytes() != original
        data["sha256"] = file_sha256(path)
    receipt.write_bytes(canonical_json(data))
    with pytest.raises(ValueError, match="evidence"):
        load_model(path, "modelled", record=receipt)


@pytest.mark.parametrize(
    "change",
    ["donor", "residue", "element", "extra", "anchor", "sequence", "gap", "punch", "unclosed"],
)
def test_refuse_unreviewed_or_invalid_modelling(omission, execute, change):
    options, q = omission
    row = q["rows"][0]
    if change == "donor":
        options["exclude_entries"] = ["1ABC"]
    elif change == "residue":
        row["name"] = "GLY"
    elif change == "element":
        row["atoms"][0][1] = "O"
    elif change == "extra":
        row["atoms"].append(row["atoms"][0])
    elif change == "anchor":
        options["loop"]["left"] = "A:100"
    elif change == "sequence":
        options["loop"]["sequence"] = "V"
    elif change == "gap":
        options["input_path"] = PEPTIDE
    elif change == "punch":
        q["ring_punch"] = True
    else:
        q["c_stem_rmsd_angstrom"] = -0.15
    with pytest.raises(
        ValueError,
        match="Excluded|Unexpected|wrong element|anchors|sequence|internal gap|ring_punch|Invalid stem",
    ):
        execute(ModellingWorkflow, ModellingConfig(**options))


def test_retained_water_can_disqualify_a_loop(omission, execute):
    options, q = omission
    model = load_model(options["input_path"], "modelled")
    cb = next(a[2] for a in q["rows"][0]["atoms"] if a[0] == "CB")
    model.by_id["C:1"].sites[0].xyz = tuple(cb)
    options["input_path"].write_bytes(mmcif(model))
    sha = file_sha256(options["input_path"])
    with pytest.raises(ReviewRequired, match="heavy_overlap") as error:
        execute(ModellingWorkflow, ModellingConfig(**options))
    assert (
        error.value.issues[0]["trials"][0]["environment_within_4_angstrom"]["C:1"][
            "distance_angstrom"
        ]
        == 0
    )
    assert file_sha256(options["input_path"]) == sha


def test_non_neighbor_peptide_atoms_must_not_be_exempt_from_overlap_checks():
    model = load_model(PEPTIDE, "modelled")
    a = model.by_id["A:1"].by_name["C"]
    b = model.by_id["A:3"].by_name["N"]
    b.xyz = (a.xyz[0] + 1.3, *a.xyz[1:])
    assert any(
        item["code"] == "heavy_overlap" and set(item["ids"]) == {a.uid, b.uid}
        for item in structural_issues(model)
    )


def test_sidechain_cannot_rewrite_backbone(tmp_path, monkeypatch, execute):
    template = load_model(PEPTIDE, "modelled")
    r = template.by_id["A:2"]
    row = {"name": "ALA", "position": 2, "atoms": [[a.name, a.element, a.xyz] for a in r.sites]}
    r.sites.remove(r.by_name["CB"])
    template_path = tmp_path / "truncated.cif"
    template_path.write_bytes(mmcif(template))
    proposal = {"rows": [row], "ring_punch": False}
    monkeypatch.setattr(
        modelling,
        "_engine",
        lambda job, scratch: {
            "search": {},
            "software": {},
            "link_reference": {},
            "proposals": [proposal],
        },
    )
    config = ModellingConfig(input_path=template_path, chain="A", sidechains=["A:2"])
    inspection = execute(InspectWorkflow, InspectConfig(input_path=template_path))
    plan = read_json(inspection.paths["inspection"])["modelling_options"]
    (chain,) = plan["chains"]
    assert chain["sidechains"] == [{"uid": "A:2", "component": "ALA", "missing": ["CB"]}]
    assert not chain["loops"]
    result = execute(ModellingWorkflow, config)
    receipt = read_json(result.paths["source_record_1"])["modelling"]
    assert receipt["modelled_sites"] == 1 and receipt["plan"]["mode"] == "sidechains"
    # Preserve chirality while stretching the single new CA-CB bond.
    cb = next(atom for atom in row["atoms"] if atom[0] == "CB")
    initial = cb[2]
    cb[2] = tuple(y + 3 * (x - y) for x, y in zip(initial, r.by_name["CA"].xyz, strict=True))
    with pytest.raises(ReviewRequired, match="standard_bond_length"):
        execute(ModellingWorkflow, config)
    cb[2] = initial
    row["atoms"][0][2] = (7, 7, 7)
    with pytest.raises(ReviewRequired, match="moving"):
        execute(ModellingWorkflow, config)
    with pytest.raises(ReviewRequired, match="missing side chain"):
        execute(
            ModellingWorkflow, ModellingConfig(input_path=PEPTIDE, chain="A", sidechains=["A:2"])
        )


def test_single_template_alignment_requires_reviewed_sequences(monkeypatch, execute):
    with pytest.raises(ValueError, match="Choose one"):
        ModellingConfig(input_path=PEPTIDE, chain="A")
    for template, target in [
        ("A-A", "AG"),
        ("AA-", "AAA"),
        ("A-A-A", "AAACA"),
        ("AXA", "AGA"),
        ("AAA", "AAA"),
    ]:
        with pytest.raises(ValueError):
            Homology(target_id="test", target=target, template=template)
    cfg = ModellingConfig(
        input_path=PEPTIDE,
        chain="A",
        homology={"target_id": "synthetic", "target": "AGA", "template": "ACA"},
    )
    model = load_model(PEPTIDE)
    with pytest.raises(ReviewRequired, match="template sequence"):
        _plan(model, cfg)
    monkeypatch.delenv("CADD_STRUCTURE_PROMOD3_PYTHON", raising=False)
    approved = cfg.model_copy(
        update={"homology": Homology(target_id="test", target="AGA", template="AAA")}
    )
    with pytest.raises(ValueError, match="CADD_STRUCTURE_PROMOD3_PYTHON"):
        execute(ModellingWorkflow, approved)


def test_modelling_actions_are_bound_to_each_committed_candidate(omission, tmp_path):
    options, _ = omission
    config = ModellingConfig(
        **options, run_directory=tmp_path / "job", registry_path=tmp_path / "jobs.sqlite"
    )
    wf = ModellingWorkflow(config)
    job = wf.prepare_job()
    result = wf.run(job)
    job.status = result.status
    assert result.status == JobStatus.COMPLETED
    disabled = gui_actions.indexed(job, result)["disabled_actions"]
    assert "inspect_1" not in disabled and "inspect_2" in disabled
    draft = gui_actions.candidate_draft(job, result, index=1)
    assert draft.pop("__gui_source_job_ids") == [job.id]
    cfg = InspectConfig(**draft)
    assert cfg.source_kind == "modelled" and cfg.expected_sha256 == file_sha256(cfg.input_path)
    with pytest.raises(ValueError, match="No such"):
        gui_actions.candidate_draft(job, result, index=2)
    result.paths["source_record_1"].write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        gui_actions.candidate_draft(job, result, index=1)


@pytest.mark.external
def test_real_promod3_fragments_preserve_template(tmp_path, execute):
    if not os.getenv("CADD_STRUCTURE_PROMOD3_PYTHON") or not os.getenv("CADD_STRUCTURE_FIXTURES"):
        pytest.skip("Set the ProMod3 interpreter and offline public panel")
    import gemmi

    from .test_experimental import panel_file

    native = panel_file(Path(os.environ["CADD_STRUCTURE_FIXTURES"]), "1crn.cif.gz")
    st = gemmi.read_structure(str(native))
    for idx in (20, 19, 18):
        del st[0][0][idx]
    path = tmp_path / "gap.cif"
    st.make_mmcif_document().write_file(str(path))
    cfg = ModellingConfig(**{**ModellingConfig.example_dict(), "input_path": path})
    original = load_model(path)
    result = execute(ModellingWorkflow, cfg)
    report = read_json(result.paths["modelling_report"])
    assert report["plan"]["excluded_donors"] == ["1crn"]
    assert report["search"]["closed"] >= len(report["members"]) >= 1
    for member in report["members"]:
        tag = member["index"]
        trial = read_json(result.paths[f"source_record_{tag}"])["modelling"]
        assert trial["donor"]["entry"] != "1crn"
        assert 0 <= trial["c_stem_rmsd_angstrom"] < trial["initial_stem_rmsd_angstrom"]
        assert len(trial["peptides"]) == 4 and trial["modelled_sites"] == 18
        assert "frag_db.dat" in trial["software"]["data_sha256"]
        model = load_model(
            result.paths[f"candidate_{tag}"],
            "modelled",
            record=result.paths[f"source_record_{tag}"],
        )
        assert len(model.links) == len(original.links) == 3
        assert {r.uid for r in model.residues if r.uid not in original.by_id} == {
            "A:19",
            "A:20",
            "A:21",
        }
        atoms = model.atoms
        assert all(atoms[k].xyz == a.xyz for k, a in original.atoms.items())


@pytest.mark.external
def test_real_promod3_homology_new_target_and_absent_template_ligand(execute):
    if not os.getenv("CADD_STRUCTURE_PROMOD3_PYTHON"):
        pytest.skip("Set the ProMod3 interpreter")
    args = ModellingConfig(
        input_path=PEPTIDE,
        source_kind="modelled",
        chain="A",
        homology={"target_id": "synthetic", "target": "AGA", "template": "AAA"},
    )
    result = execute(ModellingWorkflow, args)
    receipt = result.paths["source_record_1"]
    original = load_model(result.paths["original"], "modelled")
    assert "C:1" in original.by_id and original.by_id["A:2"].name == "ALA"
    candidate = load_model(result.paths["candidate_1"], "modelled", record=receipt)
    assert [r.name for r in candidate.residues] == ["ALA", "GLY", "ALA"]
    assert all(a.origin == "modelled" for a in candidate.atoms.values())
    assert all(a.occupancy is None and a.b_iso is None for a in candidate.atoms.values())
    checked = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=result.paths["candidate_1"],
            source_record=receipt,
            source_kind="modelled",
            expected_sha256=candidate.source_sha256,
        ),
    )
    execute(ValidateWorkflow, ValidateConfig(bundle=checked.paths["prepared_package"]))


def test_observed_carbonyl_is_fixed_and_bad_join_refused(omission, execute):
    options, _ = omission
    model = load_model(options["input_path"], "modelled")
    # Rotate the oxygen away from its peptide plane without moving a CA.
    r = model.by_id["A:1"]
    cx, cy, cz = r.by_name["C"].xyz
    r.by_name["O"].xyz = (cx + 0.2, cy + 1.2, cz)
    options["input_path"].write_bytes(mmcif(model))
    with pytest.raises(ReviewRequired) as err:
        execute(ModellingWorkflow, ModellingConfig(**options))
    join = err.value.issues[0]["trials"][0]["peptides"][0]
    assert "peptide_geometry" in join["flags"] and abs(join["z"]["O_C_N"]) > 5


def test_author_evidence_cannot_be_overridden_by_label_numbers(omission):
    options, _ = omission
    model = load_model(options["input_path"], "modelled")
    label = model.by_id["A:1"].label_chain
    model.metadata["pdbx_unobs_or_zero_occ_residues"] = [
        {
            "label_asym_id": label,
            "label_seq_id": "2",
            "auth_seq_id": "103",
            "auth_asym_id": "A",
            "label_comp_id": "ALA",
            "PDB_ins_code": "Q",
        }
    ]
    config = ModellingConfig(**options)
    plan, _ = _plan(model, config)
    (pos,) = plan["gap"]["positions"]
    assert (pos["author_number"], pos["insertion"]) == ("103", "Q")
    model.metadata["pdbx_poly_seq_scheme"] = [
        {"asym_id": label, "seq_id": "2", "auth_seq_num": "7"}
    ]
    context = modelling.polymer.context(model)
    option = modelling.inspection_options(model, context)["chains"][0]["loops"][0]
    assert "Conflicting author" in option["blocked"]
    with pytest.raises(ReviewRequired, match="Conflicting author"):
        _plan(model, config)


@pytest.mark.external
@pytest.mark.parametrize("code", ["1b38", "1aq1", "1hck"])
def test_real_gaps_use_reviewed_numbering_and_no_extra_insertion(code):
    from .test_experimental import panel_file

    if not os.getenv("CADD_STRUCTURE_FIXTURES"):
        pytest.skip("Set the public fixture directory")
    source = panel_file(Path(os.environ["CADD_STRUCTURE_FIXTURES"]), code + ".cif.gz")
    alt = {"A:131": "A"} if code == "1hck" else {}
    left, right, seq = (36, 41, "LDTE") if code == "1hck" else (35, 44, "RLDTETEG")
    cfg = ModellingConfig(
        input_path=source,
        chain="A",
        selection={"assembly": "deposited", "alternatives": alt},
        loop={"left": f"A:{left}", "right": f"A:{right}", "sequence": seq},
    )
    model = load_model(source)
    modelling.select(model, cfg.selection)
    plan, request = _plan(model, cfg)
    options = modelling.inspection_options(model, modelling.polymer.context(model))
    chain = next(r for r in options["chains"] if r["chain"] == cfg.chain)
    assert cfg.loop.model_dump() in [
        item["request"] for item in chain["loops"] if "blocked" not in item
    ]
    assert [p["author_number"] for p in plan["gap"]["positions"]] == [
        str(i) for i in range(left + 1, right)
    ]
    assert request["insertion"] == list(range(left + 1, right)) == plan["emit"]
    if code == "1b38":
        assert plan["terminal_caps_outside_projection"] == ["A:0"]
        assert plan["gap"]["positions"][0]["label_seq"] == 37
        assert model.by_id["A:0"].name == "ACE"
    if code == "1aq1":
        assert len(chain["loops"]) == 2
        assert plan["other_omissions"][0]["left"] == "A:148"
        assert request["template"].count("-") == 21 and len(request["emit"]) == 8
        later = cfg.loop.model_copy(
            update={"left": "A:148", "right": "A:162", "sequence": "ARAFGVPVRTYTH"}
        )
        second, _ = _plan(model, cfg.model_copy(update={"loop": later}))
        assert second["emit"] == list(range(149, 162))
        assert second["other_omissions"][0]["left"] == "A:35"


@pytest.fixture
def guided(omission, monkeypatch):
    from cadd_structure.preparation import guides
    from cadd_structure.preparation.config import GUIDE_INPUTS

    options, proposal = omission
    options.update(
        source_kind="experimental",
        selection={"assembly": "deposited"},
        guide={"first_label_seq": 1, "flank_length": 1, "reason": "Known rigid reference"},
        **{key: PEPTIDE for key in GUIDE_INPUTS},
    )
    donor = load_model(PEPTIDE, "modelled")
    donor.residues = donor.residues[:3]
    donor.metadata["prediction"] = {
        "model_entity": "AF-P00001-F1",
        "model_version": 6,
        "data_usage": [{"name": "Source notice", "type": "license"}],
    }
    for i, residue in enumerate(donor.residues, 1):
        residue.label_seq = str(i)
        residue.source_plddt = 50 + i
        for a in residue.sites:
            x, y, z = a.xyz
            a.xyz = (-y + 5, x + 4, z - 6)

    matrix = [[0, 2, 3], [4, 0, 5], [6, 7, 0]]
    monkeypatch.setattr(guides, "_load", lambda *args: (donor, matrix, {}))
    previous = modelling._engine

    def engine(request, scratch):
        assert request["budget"] == 1 and not request["exclude"]
        assert len(request["guide"]["backbone"]) == 3
        if proposal["donor"] == {"entry": "1abc"}:
            proposal["donor"] = request["guide"]["donor"]
        response = previous(request, scratch)
        response["search"].update(origin="alphafold")
        return response

    monkeypatch.setattr(modelling, "_engine", engine)
    return options, donor, proposal


def test_recover_known_rotated_guide_without_transferring_confidence(guided, execute):
    options, _, _ = guided
    result = execute(ModellingWorkflow, ModellingConfig(**options))
    report = read_json(result.paths["modelling_report"])
    guide = report["plan"]["guide"]
    assert guide["pae_label_seq_order"] == [1, 2, 3]
    assert guide["pae_angstrom"][0][2] == 3
    assert guide["pae_angstrom"][2][0] == 6
    assert guide["positions"][1]["source_plddt"] == 52
    assert guide["positions"][1]["template_residue"] is None
    for i in (0, 2):
        assert guide["positions"][i]["fit_rmsd_angstrom"] < 1e-6
    delta = report["trials"][0]["guide_displacement"]
    assert delta["backbone_sites"] == 4 and delta["maximum_angstrom"] < 1e-6
    model = load_model(
        result.paths["candidate_1"], "modelled", record=result.paths["source_record_1"]
    )
    assert all(r.source_plddt is None for r in model.residues)
    assert all(a.origin == "modelled" and a.b_iso is None for a in model.by_id["A:2"].sites)
    check = execute(
        InspectWorkflow,
        InspectConfig(
            input_path=result.paths["candidate_1"],
            source_kind="modelled",
            source_record=result.paths["source_record_1"],
        ),
    )
    assert read_json(check.paths["inspection"])["modelling"]["plan"]["guide"] == guide
    assert b"Source notice" in check.paths["preview_mmcif"].read_bytes()
    path = result.paths["candidate_1"]
    receipt = result.paths["source_record_1"]
    path.write_bytes(path.read_bytes().replace(b"Source notice", b"Different terms"))
    updated = read_json(receipt)
    updated["sha256"] = file_sha256(path)
    receipt.write_bytes(canonical_json(updated))
    with pytest.raises(ValueError, match="source notices"):
        load_model(path, "modelled", record=receipt)


@pytest.mark.parametrize("change", ["donor", "sequence", "offset", "flank", "zero", "modelled"])
def test_guide_mapping_is_checked(guided, execute, change):
    options, donor, proposal = guided
    if change == "donor":
        proposal["donor"] = {"entry": "AF-P99999-F1"}
    elif change == "sequence":
        donor.residues[1].name = "LEU"
    elif change == "offset":
        options["guide"]["first_label_seq"] = 2
    elif change == "flank":
        options["guide"]["flank_length"] = 2
    elif change == "zero":
        donor.residues[1].by_name["N"].occupancy = 0
    else:
        donor.residues[0].by_name["C"].origin = "modelled"
    with pytest.raises(
        ValueError, match="reviewed guide|sequence disagree|observed flanks|unreliable guide"
    ):
        execute(ModellingWorkflow, ModellingConfig(**options))


@pytest.mark.parametrize("change", ["homology", "exclude", "missing", "extra", "kind"])
def test_guide_requires_all_four_files_and_one_experimental_loop(guided, change):
    options, _, _ = guided
    if change == "homology":
        del options["loop"]
        options["homology"] = {"target_id": "tripeptide", "template": "AA", "target": "AG"}
    elif change == "exclude":
        options["exclude_entries"] = ["1abc"]
    elif change == "missing":
        del options["guide_record"]
    elif change == "extra":
        del options["guide"]
    else:
        options["source_kind"] = "modelled"
    with pytest.raises(ValueError, match="guided loop|experimental loop"):
        ModellingConfig(**options)


def test_guide_abstention_includes_search_and_displacements(guided, execute):
    options, _, proposal = guided
    proposal["ring_punch"] = True
    with pytest.raises(ReviewRequired) as info:
        execute(ModellingWorkflow, ModellingConfig(**options))
    issue = info.value.issues[0]
    assert issue["code"] == "no_modelling_candidate" and issue["software"]["engine"] == "test"
    assert issue["trials"][0]["guide_displacement"]["maximum_angstrom"] < 1e-6
    assert issue["guide"]["source"]["model_entity"] == "AF-P00001-F1"
    assert len(issue["projection_sha256"]) == 64
