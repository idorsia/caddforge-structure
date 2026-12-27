"""Pinned transport fixture shared by the independent 1ROB controls.

Only standard-library imports here. The isolated Meeko process can parse
the control arguments without loading Core or any simulation package.
"""

from __future__ import annotations

import re
from pathlib import Path


def source_options(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--root", type=Path, help="Prepare from the pinned 1ROB coordinate and CCD files"
    )
    source.add_argument(
        "--canonical",
        nargs=2,
        metavar=("PACKAGE", "SHA256"),
        help="Reuse this verified canonical 1ROB revision without placing hydrogens again",
    )


def prepare(root, directory, *, canonical=None):
    from caddforge.core.filesystem import copy_verified, file_sha256
    from pilot import COMPONENTS, PANEL

    from cadd_structure.preparation.config import PrepareConfig
    from cadd_structure.preparation.integrity import verify
    from cadd_structure.preparation.operations import PrepareWorkflow
    from cadd_structure.preparation.package import read_json, unpack
    from cadd_structure.preparation.runtime import Output, input_digests

    if (canonical is None) == (root is None):
        raise ValueError("Select either a fixture directory or one pinned canonical archive")
    entry = next(p for p in read_json(PANEL) if p["pdb"] == "1rob")
    out = Output(directory)
    if canonical is not None:
        path, expected = canonical
        if not re.fullmatch(r"[a-f0-9]{64}", expected):
            raise ValueError("Supply the expected SHA-256 of the canonical package")
        package = out.file("prepared_package", "prepared.zip")
        copy_verified(Path(path), package)
        bundle = unpack(package, directory / "inputs", expected)
        if bundle.manifest.purpose != "canonical" or "ccd" not in bundle.paths:
            raise ValueError("Expected the unmodified canonical 1ROB transport fixture")
        source, component = bundle.paths["original"], bundle.paths["ccd"]
    else:
        source = root / "1rob.cif.gz"
        component = root / "C2P.cif"
    if (
        file_sha256(source) != entry["sha256"]
        or file_sha256(component) != read_json(COMPONENTS)["C2P"]
    ):
        raise ValueError("Use the pinned coordinates and CCD entry from the pilot")
    config = PrepareConfig(
        input_path=source,
        ccd_path=component,
        selection={
            "assembly": "deposited",
            "alternatives": {"A:9": "A"},
            "reference_ligand": "A:126",
        },
        residue_states={"A:12": "HID", "A:48": "HIE", "A:105": "HIE", "A:119": "HIE"},
        complete_ligand=True,
        complete_waters=True,
        exposure=True,
        hydrogen_placement="md",
        termini_policy="charged",
    )
    if canonical is None:
        PrepareWorkflow(config).execute(config, out)
    else:
        model, plan, _, _, _ = verify(bundle)
        settings = config.scientific_config()
        for name in config.input_fields:
            settings.pop(name, None)
        first = plan["steps"][0]
        if (
            len(plan["steps"]) != 1
            or "microstate" in plan
            or first["settings"] != settings
            or first["files"] != input_digests(config)
        ):
            raise ValueError("The archived revision does not match the controlled 1ROB plan")
        out.paths.update(bundle.paths)
        out.metrics.update(
            package_sha256=bundle.sha256,
            microstate_sha256=bundle.manifest.microstate_sha256,
            reused=True,
            waters=sum(r.kind == "water" for r in model.residues),
            atoms=len(model.atoms),
        )
    inventory = read_json(out.paths["validation_report"])["inventory"]
    if (
        inventory["links"].get("disulf") != 4
        or out.metrics["waters"] != entry["waters"]
        or read_json(out.paths["ligand_graph"])["formal_charge"] != 0
    ):
        raise ValueError("Unexpected 1ROB fixture chemistry or inventory")
    return out


def checked_inputs(root, work, consumer, *, canonical=None):
    """Run the real derivative and reader on the chosen, unchanged parent."""
    from caddforge.core.filesystem import file_sha256

    from cadd_structure.preparation.config import DeriveConfig, HandoffConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow
    from cadd_structure.preparation.operations import DeriveWorkflow
    from cadd_structure.preparation.runtime import Output

    parent = prepare(root, work / "canonical", canonical=canonical)
    package = parent.paths["prepared_package"]
    before = file_sha256(package)
    config = DeriveConfig(bundle=package, expected_sha256=before, purpose=consumer.split("/")[0])
    derivative = Output(work / "derivative")
    DeriveWorkflow(config).execute(config, derivative)
    handoff = HandoffConfig(bundle=derivative.paths["prepared_package"], consumer=consumer)
    checked = Output(work / "checked")
    HandoffWorkflow(handoff).execute(handoff, checked)
    if file_sha256(package) != before:
        raise ValueError("Canonical package changed during the handoff")
    return derivative.paths, checked.paths
