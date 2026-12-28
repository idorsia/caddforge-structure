"""Pin the receptor decision, frame approval and native RBFE files as a unit."""

from pathlib import Path

import pytest

from cadd_structure.preparation import consumer
from cadd_structure.preparation.config import RBFE_READERS, HandoffConfig


@pytest.mark.parametrize("reader", RBFE_READERS)
def test_require_bound_input_digests_and_complete_network_pair(tmp_path, reader):
    testfile = tmp_path / "testfile"
    testfile.touch()
    pin = "a" * 64
    fields = {
        "bundle": testfile,
        "consumer": reader,
        "expected_sha256": pin,
        "rbfe_ligands": testfile,
        "rbfe": {"frame_review": "Matched to the reference CCO", "ligand_sha256": pin},
    }
    HandoffConfig(**fields)
    for key in ("rbfe", "expected_sha256", "rbfe_ligands"):
        with pytest.raises(ValueError, match="RBFE requires"):
            HandoffConfig(**{**fields, key: None})
    for changes in (
        {"rbfe_network": testfile},
        {"rbfe_plan": testfile},
        {"rbfe": {**fields["rbfe"], "network_sha256": pin}},
        {
            "rbfe_network": testfile,
            "rbfe_plan": testfile,
            "rbfe": {**fields["rbfe"], "plan_sha256": pin},
        },
    ):
        with pytest.raises(ValueError, match="Supply both"):
            HandoffConfig(**{**fields, **changes})
    with pytest.raises(ValueError, match="Explain"):
        HandoffConfig(**{**fields, "rbfe": {**fields["rbfe"], "frame_review": "  "}})
    with pytest.raises(ValueError, match="Clear RBFE"):
        HandoffConfig(**{**fields, "consumer": "fep/openfe-abfe"})
    reviewed = HandoffConfig(
        **{
            **fields,
            "rbfe_network": testfile,
            "rbfe_plan": testfile,
            "rbfe": {**fields["rbfe"], "plan_sha256": pin, "network_sha256": pin},
        }
    )
    assert {"rbfe_ligands", "rbfe_network", "rbfe_plan"} <= set(reviewed.input_fields)
    with pytest.raises(ValueError, match="Unknown RBFE"):
        consumer.settings(reader, {"network_stage": "invalid"}, {})


def test_returned_network_bound_to_exact_native_bytes(tmp_path):
    pytest.importorskip("cadd_fep")
    from cadd_fep.openfe_rbfe.network import Network, read_ligands, save_bundle

    from cadd_structure.preparation.rbfe import _hybrid

    examples = Path(__file__).parents[1] / "examples"
    ligands = read_ligands([examples / "ethanol.sdf", examples / "propanol.sdf"])
    protein = tmp_path / "protein.pdb"
    protein.write_text("REMARK test payload\n")
    paths = {"reviewed_network": tmp_path / "bundle.zip", "receptor": protein}
    network = Network(receptor_pdb=protein.read_text(), nodes=ligands)
    variants = [
        ({"cofactors": ligands[:1]}, "cofactors"),
        ({"allow_charge_change": True}, "charge changes"),
        ({"nodes": ligands[:1]}, "ligand identity"),
        (
            {"nodes": [ligands[0], ligands[1].model_copy(update={"display_name": "Changed"})]},
            "label",
        ),
    ]
    for changed, error in variants:
        save_bundle(network.model_copy(update=changed), paths["reviewed_network"])
        with pytest.raises(ValueError, match=error):
            _hybrid(paths, ligands)
    save_bundle(network, paths["reviewed_network"])
    with pytest.raises(ValueError, match="at least one transformation"):
        _hybrid(paths, ligands)
    protein.write_text("REMARK different revision\n")
    with pytest.raises(ValueError, match="receptor differs"):
        _hybrid(paths, ligands)
