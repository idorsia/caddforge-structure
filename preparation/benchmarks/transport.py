"""Compare the on-disk 1ROB reader inputs against one trusted prepared revision.

Recheck package and handoff consistency without loading a GUFE transformation
or executing a converter. This cannot authenticate the reported measurements.
"""

from __future__ import annotations

from caddforge.core.filesystem import file_sha256

from cadd_structure.preparation.integrity import verify
from cadd_structure.preparation.package import read_json, unpack

# Explicit file names for the three tested readers. Never resolve paths from a report.
READER_FILES = {
    "md": {
        "complex": "complex.pdb",
        "ligand_atom_map": "ligand_map.json",
        "protein_states": "complex.protein_states.json",
        "protein_links": "complex.protein_links.json",
    },
    "fep": {
        "receptor": "receptor.pdb",
        "protein_states": "receptor.protein_states.json",
        "protein_links": "receptor.protein_links.json",
    },
    "docking": {"receptor": "receptor.pdbqt"},
}


def check_selection(before, after, evidence, *, excludes_128):
    excluded = ["A:128"] if excludes_128 else []
    removed = {r["uid"]: r for r in before["residues"] if r["uid"] in excluded}
    lost = {site["uid"] for r in removed.values() for site in r["sites"]}
    expected = [r for r in before["residues"] if r["uid"] not in excluded]
    waters = [r["uid"] for r in expected if r["kind"] == "water"]
    retained_links, detached = [], []
    for link in before["links"]:
        target = detached if link["a"] in lost or link["b"] in lost else retained_links
        target.append(link)
    if (
        list(removed) != excluded
        or after["residues"] != expected
        or after["removed_waters"] != removed
        or after["links"] != retained_links
        or after["removed_links"] != detached
        or evidence["retained_waters"] != waters
        or evidence["excluded_waters"] != excluded
    ):
        raise ValueError("Unexpected change to 1ROB sites, connectivity or water selection")
    return waters


def check_reader(parent, child, checked, consumer, *, excludes_128=False):
    purpose = consumer.split("/")[0]
    if excludes_128 and purpose != "docking":
        raise ValueError("Only the paired docking control may exclude A:128")
    evidence = read_json(checked / "handoff.json")
    manifest = child.manifest
    if (
        manifest.parent_sha256 != parent.metrics["package_sha256"]
        or manifest.purpose != purpose
        or evidence["consumer"] != consumer
        or evidence["source_package_sha256"] != child.sha256
        or manifest.microstate_sha256 != parent.metrics["microstate_sha256"]
        or evidence["microstate_sha256"] != manifest.microstate_sha256
    ):
        raise ValueError("Unexpected consumer, canonical revision, derivative or microstate")
    unchanged = ["reference_ligand", "ligand_graph", "protonation_states", "repair_protein_links"]
    if not excludes_128:
        unchanged += ["model", "complex", "complex_protein_states", "complex_protein_links"]
    for key in unchanged:
        if file_sha256(parent.paths[key]) != manifest.files[key].sha256:
            raise ValueError(f"Changed prepared input for this control: {key}")

    verify(child)
    before = read_json(parent.paths["model"])
    after = read_json(child.paths["model"])
    waters = check_selection(before, after, evidence, excludes_128=excludes_128)

    projection = "complex" if purpose == "md" else "receptor"
    files = {
        **READER_FILES[purpose],
        "reference_ligand": "reference.sdf",
        "consumer_config": "consumer.json",
    }
    actual = {role: file_sha256(checked / name) for role, name in files.items()}
    if (
        evidence["artifacts"] != actual
        or evidence["projection_sha256"] != manifest.files[projection].sha256
        or actual["reference_ligand"] != manifest.files["reference_ligand"].sha256
    ):
        raise ValueError("Changed reader files or wrong projection")
    if purpose == "docking":
        effective = evidence["effective_receptor"]["retained_waters"]
        if len(effective) != len(waters) or set(effective) != set(waters):
            raise ValueError("Water selection changed during conversion")
    else:
        for role in READER_FILES[purpose]:
            key = f"{projection}_{role}" if role.startswith("protein_") else role
            if actual[role] != manifest.files[key].sha256:
                raise ValueError(f"Reader used different {key}")
    return evidence


def check_abfe(parent, root, scratch):
    report = read_json(root / "report.json")
    child = unpack(root / "derivative" / "prepared.zip", scratch, report["source_package_sha256"])
    handoff = check_reader(parent, child, root / "checked", "fep/openfe-abfe")
    indices = report["receptor"]["water_oxygen_indices"]
    if (
        report["canonical_sha256"] != parent.metrics["package_sha256"]
        or file_sha256(root / "abfe" / "abfe_json" / "C2P.json") != report["transformation_sha256"]
        or set(indices) != set(handoff["retained_waters"])
        or len(set(indices.values())) != len(indices)
        or handoff["fix_protein_pdb"]
    ):
        raise ValueError("ABFE setup changed or does not trace the same water sites")
    return {
        "package_sha256": child.sha256,
        "transformation_sha256": report["transformation_sha256"],
        "waters": len(indices),
    }


def check_redocking(parent, root, scratch):
    summary, _ = redocking_inputs(parent, root, scratch)
    return summary


def redocking_inputs(parent, root, scratch):
    """Verify both branches before returning the exact, unpacked inputs to a reader."""
    report = read_json(root / "report.json")
    if report["package_sha256"] != parent.metrics["package_sha256"] or set(report["cases"]) != {
        "hydrated",
        "without_128",
    }:
        raise ValueError("Expected both docking controls on the same parent")
    summary, children = {}, {}
    for name, case in report["cases"].items():
        path = root / name
        checked = path / "check"
        digest = read_json(checked / "handoff.json")["source_package_sha256"]
        child = unpack(path / "derivative" / "prepared.zip", scratch / name, digest)
        handoff = check_reader(
            parent, child, checked, "docking/unidock", excludes_128=name == "without_128"
        )
        children[name] = child
        control = read_json(path / "control.json")
        seeds = [row["seed"] for row in control["results"]]
        if (
            control["receptor_sha256"] != handoff["artifacts"]["receptor"]
            or control["reference_sha256"] != handoff["artifacts"]["reference_ligand"]
            or case["input_sha256"] != handoff["artifacts"]
            or case["retained_waters"] != len(handoff["retained_waters"])
            or not seeds
            or len(set(seeds)) != len(seeds)
            or [row["seed"] for row in case["replicates"]] != seeds
        ):
            raise ValueError("Inconsistent redocking inputs, seeds or water inventory")
        summary[name] = {
            "package_sha256": digest,
            "waters": case["retained_waters"],
            "seeds": seeds,
        }
    if summary["hydrated"]["seeds"] != summary["without_128"]["seeds"]:
        raise ValueError("Unpaired docking controls")
    return summary, children
