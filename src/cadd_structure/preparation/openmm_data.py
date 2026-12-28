"""Inventory the installed OpenMM XML resources selected by trusted adapters.

No archived XML or filename is used to load a force field. Verification of a
producer record is a purely structural check on the named files and digests.
"""

from __future__ import annotations

import re
from pathlib import Path, PurePosixPath
from xml.etree import ElementTree

from caddforge.core.filesystem import file_sha256

from .runtime import ReviewRequired, canonical_json, digest

DEFINITIONS = ("pdbNames.xml", "residues.xml", "hydrogens.xml")


def _relative(name):
    if not isinstance(name, str) or not name.isprintable():
        raise ValueError("Expected an installed OpenMM XML resource name")
    path = PurePosixPath(name)
    if (
        path.is_absolute()
        or ".." in path.parts
        or str(path) != name
        or "\\" in name
        or ":" in name
        or path.suffix != ".xml"
    ):
        raise ValueError("Expected an installed OpenMM XML resource name")
    return path


def _inventory(names, roots):
    """Follow OpenMM's ordered data directories and parent-relative includes."""
    files = {}
    locations = {}

    def locate(name, parent=None):
        name = str(_relative(name))
        if parent is not None:
            root, folder = parent
            local = folder / name
            if local.is_file():
                return root, local
        for root in roots:
            path = root / name
            if path.is_file():
                if Path(name).is_file() and not path.samefile(name):
                    raise ReviewRequired(
                        f"A working-directory file shadows installed OpenMM data: {name}"
                    )
                return root, path
        raise ReviewRequired(f"OpenMM XML data unavailable in the worker: {name}")

    def visit(name, parent=None):
        root, path = locate(name, parent)
        key = path.relative_to(root).as_posix()
        if key in locations:
            if locations[key] != path:
                raise ReviewRequired("Ambiguous OpenMM XML resource identity")
            return key
        locations[key] = path
        data = path.read_bytes()
        nested = ElementTree.fromstring(data).findall("Include")
        files[key] = {
            "sha256": digest(data),
            "includes": [visit(entry.attrib["file"], (root, path.parent)) for entry in nested],
        }
        return key

    record = {
        "schema_version": 1,
        "force_fields": [visit(name) for name in names],
        "files": files,
        "definitions": {name: file_sha256(roots[0] / name) for name in DEFINITIONS},
    }
    return {**record, "sha256": digest(canonical_json(record))}


def inventory(names):
    from openmm.app import forcefield

    # Include registered providers such as openmmforcefields. Use precisely
    # the engine's search order, without recording any host directory names.
    roots = [Path(path).resolve() for path in forcefield._getDataDirectories()]
    return _inventory(names, roots)


def verify(record, expected):
    """Verify the archived closure without following any archived paths."""
    if not isinstance(record, dict) or not isinstance(expected, dict) or not expected:
        raise ValueError("Invalid producer OpenMM data inventory")
    data = {k: v for k, v in record.items() if k != "sha256"}
    if (
        set(data) != {"schema_version", "force_fields", "files", "definitions"}
        or type(data["schema_version"]) is not int
        or data["schema_version"] != 1
        or record.get("sha256") != digest(canonical_json(data))
        or not isinstance(data["definitions"], dict)
        or not isinstance(data["files"], dict)
        or not isinstance(data["force_fields"], list)
        or not all(isinstance(name, str) for name in data["force_fields"])
        or set(data["definitions"]) != set(DEFINITIONS)
        or set(data["force_fields"]) != set(expected)
        or len(data["force_fields"]) != len(expected)
    ):
        raise ValueError("Invalid producer OpenMM data inventory")
    files = data["files"]
    seen = set()
    pending = list(data["force_fields"])
    hashes = list(data["definitions"].values())
    while pending:
        key = pending.pop()
        _relative(key)
        if key in seen:
            continue
        item = files.get(key)
        if (
            not isinstance(item, dict)
            or set(item) != {"sha256", "includes"}
            or not isinstance(item["includes"], list)
        ):
            raise ValueError("Missing or inconsistent OpenMM include")
        seen.add(key)
        hashes.append(item["sha256"])
        pending.extend(item["includes"])
    if (
        seen != files.keys()
        or any(not isinstance(sha, str) or not re.fullmatch(r"[0-9a-f]{64}", sha) for sha in hashes)
        or any(files[k]["sha256"] != sha for k, sha in expected.items())
    ):
        raise ValueError("OpenMM data hashes do not cover the selected fields")
