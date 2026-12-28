"""Synthetic evidence with multi-character auth IDs, an insertion and two copies."""

import gzip
import json

import pytest
from pydantic import ValidationError

from cadd_structure.preparation.config import InspectConfig, PrepareConfig
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired


@pytest.fixture
def attachments(tmp_path, cif):
    with cif.open("a") as file:
        file.write("_pdbx_audit_revision_history.revision_date 2024-08-20\n")
    xml = tmp_path / "report.xml.gz"
    xml.write_bytes(
        gzip.compress(b"""<report><Entry pdbid="1XAA" PDB-revision-date="2024-08-20"/>
      <ModelledSubgroup chain="AB" resnum="72" icode="A" said="P" ent="1" resname="GLY" model="1" seq="1" rama="OUTLIER"/>
      <ModelledSubgroup chain="AB" resnum="102" resname="HOH" said="W" ent="2" model="1" rscc="0.93" rsr="0.10">
        <clash atom="O"/></ModelledSubgroup>
      <ModelledSubgroup chain="AB" resnum="72" resname="GLY" model="1" rscc="0.23"/>
     </report>""")
    )
    sifts = tmp_path / "residues.xml"
    sifts.write_text("""<entry xmlns="http://www.ebi.ac.uk/pdbe/docs/sifts/eFamily.xsd" dbSource="PDBe" dbAccessionId="1xaa" date="2025-05-01">
      <entity entityId="P"><residue dbResNum="1">
      <crossRefDb dbSource="PDB" dbChainId="AB" dbResNum="72A" dbAccessionId="1xaa" dbResName="GLY"/>
      <crossRefDb dbSource="UniProt" dbResNum="73" dbResName="G" dbAccessionId="TEST"/>
      </residue></entity></entry>""")
    meta = tmp_path / "entry.json"
    meta.write_text(
        '{"rcsb_id":"1XAA","rcsb_accession_info":{"revision_date":"2024-08-20"},"struct":{"title":"TEST"}}'
    )
    sf = tmp_path / "reflections.cif"
    sf.write_text("data_1xaa\n_entry.id 1XAA\n_refln.index_h 1\n")
    return {
        "input_path": cif,
        "selection": {"assembly": "1"},
        "validation_path": xml,
        "sifts_path": sifts,
        "metadata_path": meta,
        "structure_factors_path": sf,
    }


def test_experimental_evidence_round_trip(attachments, execute):
    out = execute(InspectWorkflow, InspectConfig(**attachments))
    evidence = read_json(out.paths["model"])["metadata"]["experimental_evidence"]
    assert evidence["metadata"]["revision"]["comparison"] == "matched"
    assert evidence["sifts"]["matched_instances"] == 2
    for suffix in ("@1.1", "@1.2"):
        assert evidence["sifts"]["by_residue"]["AB:72:A" + suffix][0]["number"] == "73"
        water = read_json(out.paths["water_annotations"])["waters"]["AB:102" + suffix]
        assert water["source_validation"][0]["measurements"]["rscc"] == 0.93
    assert evidence["validation"]["matched_instances"] == 4
    assert evidence["validation"]["unmatched_groups"] == {
        "outside_selection_or_identity_mismatch": 1
    }
    assert evidence["structure_factors"]["density_evaluated"] is False
    cfg = PrepareConfig(**attachments, mode="interactive", inspection_path=out.paths["inspection"])
    package = execute(PrepareWorkflow, cfg)
    assert package.metrics["waters"] == 2
    assert (
        package.paths["validation_evidence"].read_bytes()
        == attachments["validation_path"].read_bytes()
    )
    for name in ("uniprot", "source_validation"):
        assert (package.root / "views" / (name + ".csv")).is_file()
    attachments["metadata_path"].write_text('{"rcsb_id":"1XAA","struct":{"title":"NEW"}}')
    with pytest.raises(ReviewRequired, match="stale"):
        execute(PrepareWorkflow, cfg)


def test_revision_wrong_entry_and_predicted_inputs(attachments, execute):
    path = attachments["metadata_path"]
    with pytest.raises(ValidationError, match="Experimental attachments"):
        InspectConfig(**attachments, source_kind="predicted")
    config = InspectConfig(**attachments)
    path.write_text(path.read_text().replace("2024-08-20", "2019-04-25"))
    with pytest.raises(ReviewRequired, match="revision"):
        execute(InspectWorkflow, config)
    path.write_text('{"rcsb_id":"4BBB"}')
    with pytest.raises(ValueError, match="Expected 1xaa"):
        execute(InspectWorkflow, config)


def test_segments_never_invent_per_residue_mappings(attachments, execute):
    attachments["sifts_path"].write_text(
        json.dumps(
            {
                "1xaa": {
                    "UniProt": {
                        "TEST": {
                            "mappings": [
                                {
                                    "chain_id": "AB",
                                    "struct_asym_id": "P",
                                    "entity_id": 1,
                                    "unp_start": 73,
                                    "unp_end": 495,
                                }
                            ]
                        }
                    }
                }
            }
        )
    )
    out = execute(InspectWorkflow, InspectConfig(**attachments))
    sifts = read_json(out.paths["model"])["metadata"]["experimental_evidence"]["sifts"]
    assert sifts["level"] == "segment" and "by_residue" not in sifts
    assert len(sifts["segments"][0]["chain_instances"]) == 2
