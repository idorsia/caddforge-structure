"""Force-field provenance without an OpenMM runtime or network."""

from copy import deepcopy

import pytest

from cadd_structure.preparation.openmm_data import DEFINITIONS, _inventory, verify
from cadd_structure.preparation.runtime import ReviewRequired, canonical_json, digest


def fixture(tmp_path):
    root = tmp_path / "app"
    provider = tmp_path / "provider"
    child = provider / "amber"
    child.mkdir(parents=True)
    root.mkdir()
    for name in DEFINITIONS:
        (root / name).write_text("<Definitions/>")
    (root / "index.xml").write_text('<ForceField><Include file="amber/child.xml"/></ForceField>')
    (child / "child.xml").write_text('<ForceField><Include file="local.xml"/></ForceField>')
    (child / "local.xml").write_text("<ForceField/>")
    (root / "local.xml").write_text("<Different/>")
    return root, provider


def test_content_closure_includes_parent_relative_files(tmp_path, monkeypatch):
    roots = fixture(tmp_path)
    monkeypatch.chdir(tmp_path)
    first = _inventory(["index.xml"], roots)
    assert set(first["files"]) == {"index.xml", "amber/child.xml", "amber/local.xml"}
    assert str(tmp_path) not in str(first)
    expected = {"index.xml": first["files"]["index.xml"]["sha256"]}
    verify(first, expected)
    (roots[1] / "amber/local.xml").write_text("<ForceField><Info/></ForceField>")
    changed = _inventory(["index.xml"], roots)
    assert changed["files"]["index.xml"] == first["files"]["index.xml"]
    assert changed["sha256"] != first["sha256"]
    (roots[0] / "hydrogens.xml").write_text("<Hydrogens/>")
    assert changed["sha256"] != _inventory(["index.xml"], roots)["sha256"]
    # No dependence on the current workstation for the historical check.
    verify(first, expected)
    edited = deepcopy(first)
    del edited["files"]["amber/local.xml"]
    with pytest.raises(ValueError, match="inventory"):
        verify(edited, expected)
    edited["sha256"] = digest(canonical_json({k: v for k, v in edited.items() if k != "sha256"}))
    with pytest.raises(ValueError, match="include"):
        verify(edited, expected)
    with pytest.raises(ValueError, match="hashes"):
        verify(first, {"index.xml": "1" * 64})


def test_reject_cwd_shadow_and_missing_definition(tmp_path, monkeypatch):
    roots = fixture(tmp_path)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "index.xml").write_text("<Different/>")
    with pytest.raises(ReviewRequired, match="shadows"):
        _inventory(["index.xml"], roots)
    with pytest.raises(ReviewRequired, match="unavailable"):
        _inventory(["missing.xml"], roots)
    for name in ("/index.xml", "../index.xml", "a/../index.xml", "C:/index.xml"):
        with pytest.raises(ValueError, match="resource name"):
            _inventory([name], roots)


@pytest.mark.parametrize(
    "edit",
    [
        lambda record: record.update(schema_version=True),
        lambda record: record.update(definitions=list(DEFINITIONS)),
        lambda record: record.update(files=[]),
        lambda record: record.update(force_fields=[["index.xml"]]),
        lambda record: record["files"].update({"index.xml": ["sha256", "includes"]}),
        lambda record: record["files"]["index.xml"].update(sha256=None),
        lambda record: record["files"]["index.xml"].update(includes=[None]),
        lambda record: record["files"]["index.xml"].update(includes=["..\x00/child.xml"]),
    ],
)
def test_malformed_inventory_cannot_be_used_as_evidence(tmp_path, monkeypatch, edit):
    monkeypatch.chdir(tmp_path)
    record = _inventory(["index.xml"], fixture(tmp_path))
    expected = {"index.xml": record["files"]["index.xml"]["sha256"]}
    del record["sha256"]
    with pytest.raises(ValueError, match="inventory"):
        verify(record, expected)
    edit(record)
    record["sha256"] = digest(canonical_json(record))
    with pytest.raises(ValueError, match="OpenMM"):
        verify(record, expected)
