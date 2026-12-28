"""Preserve every reviewed site when converting a rigid protein/water receptor."""

from __future__ import annotations

import math
import os
import subprocess
import sys
from pathlib import Path

from caddforge.core.filesystem import copy_verified

from . import md, openmm_data, pdbqt
from .package import read_json
from .runtime import ReviewRequired, canonical_json, digest

_ENV = "CADD_STRUCTURE_MEEKO_PYTHON"


def _worker(source, root):
    python = os.environ.get(_ENV, sys.executable)
    if not Path(python).is_absolute():
        raise ValueError(f"{_ENV} must be an absolute path")
    root.mkdir()
    copy_verified(source, root / "input.pdb")
    worker = Path(__file__).resolve().with_name("_meeko.py")
    try:
        with (root / "console.log").open("w+b") as log:
            result = subprocess.run(
                [python, "-I", str(worker)],
                cwd=root,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=600,
                check=False,
            )
            if result.returncode:
                log.seek(max(log.tell() - 1500, 0))
                reason = log.read().decode(errors="replace").strip()
                if "PackageNotFoundError" in reason or "ModuleNotFoundError" in reason:
                    raise RuntimeError(f"Install the meeko extra or set {_ENV}. {reason}")
                raise ReviewRequired(f"Meeko could not bind the complete receptor. {reason}")
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"Cannot run the isolated Meeko worker. Check {_ENV}. {exc}") from exc
    return root / "rigid.pdbqt", read_json(root / "binding.json")


def _verify(source, target, model, projection, charge, evidence):
    """Check the typed graph before accepting its less expressive PDBQT."""
    from openmm import app

    resources = openmm_data.inventory(md.FORCE_FIELDS)
    pdb = app.PDBFile(str(source))
    topology = pdb.topology
    serials = projection["atom_serials"]
    residues = projection["residue_keys"]
    identities = {
        serials[a.uid]: (r, a) for r in model.residues if r.uid in residues for a in r.sites
    }
    if (
        evidence["meeko"] != "0.9.0"
        or set(evidence["atoms"]) != {str(k) for k in identities}
        or sorted(int(a.id) for a in topology.atoms()) != sorted(identities)
    ):
        raise ValueError("Unexpected Meeko version or atom correspondence")
    expected = sorted(sorted((int(a.id), int(b.id))) for a, b in topology.bonds())
    if sorted(sorted(bond) for bond in evidence["bonds"]) != expected:
        raise ReviewRequired("Meeko and OpenMM disagree on receptor connectivity")
    # Match only. Do not parameterize a second system or use force-field
    # charges for docking. The integer sums check the reviewed templates.
    try:
        matched = app.ForceField(*md.FORCE_FIELDS).getMatchingTemplates(topology)
    except ValueError as exc:
        raise ReviewRequired(f"Cannot match the receptor to MD templates. {exc}") from exc
    output = {(key, name): row for key, name, row in pdbqt._records(target.read_bytes())}
    templates = {}
    aliases = {}
    for group, template in zip(topology.residues(), matched, strict=True):
        formal = math.fsum(a.parameters["charge"] for a in template.atoms)
        integer = round(formal)
        if abs(formal - integer) > 0.001:
            raise ReviewRequired(f"Uncertain residue charge at {group}")
        partial = []
        rids = set()
        for a in group.atoms():
            r, site = identities[int(a.id)]
            rids.add(r.uid)
            typed = evidence["atoms"][str(a.id)]
            if (
                typed["template"] != template.name
                or typed["formal"] != integer
                or template.name not in (r.name, "N" + r.name, "C" + r.name)
            ):
                raise ReviewRequired(f"Receptor templates or state disagree at {r.uid}")
            row = output.pop((residues[r.uid], site.name), None)
            if (
                row is None
                or row["type"] != typed["type"]
                or not math.isfinite(typed["charge"])
                or abs(row["charge"] - typed["charge"]) > 0.000501
            ):
                raise ReviewRequired(f"PDBQT differs from the typed site at {r.uid} {site.name}")
            if typed["name"] != site.name:
                aliases[site.uid] = {"template": typed["name"], "input": site.name}
            partial.append(row["charge"])
        if len(rids) != 1 or abs(math.fsum(partial) - integer) > len(partial) * 0.000501:
            raise ReviewRequired(f"Residue membership or charge changed at {group}")
        rid = rids.pop()
        if rid in templates:
            raise ValueError("Multiple topology residues mapped to a single reviewed instance")
        templates[rid] = {"template": template.name, "formal_charge": integer}
    if output or templates.keys() != residues.keys():
        raise ReviewRequired("The converted receptor does not cover the reviewed sites exactly")
    if sum(r["formal_charge"] for r in templates.values()) != charge:
        raise ReviewRequired("Reviewed charge differs from the receptor template sum")
    return {
        "version": evidence["meeko"],
        "rdkit": evidence["rdkit"],
        "charge_model": "gasteiger",
        "merged_hydrogens": False,
        "matching_force_fields": list(md.FORCE_FIELDS),
        "openmm_data": resources,
        "templates": templates,
        "bonds": len(expected),
        "bond_serials_sha256": digest(canonical_json(expected)),
        "template_name_map": aliases,
    }


def convert(source, model, projection, charge, work):
    for r in model.residues:
        if r.uid not in projection["residue_keys"]:
            continue
        if r.kind not in {"water", "protein"} or any(a.metal for a in r.sites):
            raise ReviewRequired(f"Meeko requires a protein and water receptor. Review {r.uid}")
        if r.kind == "water" and sorted(a.element for a in r.sites) != ["H", "H", "O"]:
            raise ReviewRequired(f"Complete and review all water hydrogens first at {r.uid}")
        if r.insertion and not r.insertion.isalpha():
            raise ReviewRequired(f"Ambiguous Meeko insertion code at {r.uid}")
    target, evidence = _worker(source, work / "meeko")
    return target, _verify(source, target, model, projection, charge, evidence)
