"""Audit a rigid all-site receptor against a verified PDB projection.

PDBQT cannot encode the reviewed bond graph. We compare each projected
site and carry the authoritative chemistry in the parent, never perceiving
new bonds or treating a scoring type as a protonation assignment.
"""

from __future__ import annotations

import math
from collections import Counter
from pathlib import Path

from .acquisition import read_bytes
from .model import Model, issue
from .runtime import ReviewRequired

# Only unambiguous, supported element labels. Flexible receptor trees,
# pseudo-atoms and implicit/merged hydrogens require different contracts.
ELEMENTS = {
    "C": "C",
    "A": "C",
    "N": "N",
    "NA": "N",
    "NS": "N",
    "H": "H",
    "HD": "H",
    "HS": "H",
    "O": "O",
    "OA": "O",
    "OS": "O",
    "S": "S",
    "SA": "S",
    "P": "P",
    "F": "F",
    "Cl": "Cl",
    "CL": "Cl",
    "Br": "Br",
    "BR": "Br",
    "I": "I",
    "Mg": "Mg",
    "MG": "Mg",
    "Ca": "Ca",
    "CA": "Ca",
    "Fe": "Fe",
    "FE": "Fe",
    "Mn": "Mn",
    "MN": "Mn",
    "Zn": "Zn",
    "ZN": "Zn",
}


def _records(data: bytes):
    seen = set()
    for line in data.decode("ascii").splitlines():
        if (
            not line.strip()
            or line.startswith(("REMARK ", "TER ", "END "))
            or line in ("TER", "END")
        ):
            continue
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 78 or line[16] != " ":
            raise ValueError("Expected a single rigid PDBQT receptor without alternatives")
        serial = int(line[6:11])
        if serial in seen or serial < 1:
            raise ValueError(f"Invalid or reused PDBQT serial {serial}")
        seen.add(serial)
        residue = line[21] + ":" + str(int(line[22:26]))
        if insertion := line[26].strip():
            residue += ":" + insertion
        atom = line[12:16].strip()
        component = line[17:20].strip()
        xyz = [float(line[i : i + 8]) for i in (30, 38, 46)]
        charge = float(line[70:76])
        atom_type = line[77:].strip()
        if (
            not atom
            or not component
            or not all(math.isfinite(v) for v in [charge, *xyz])
            or atom_type not in ELEMENTS
        ):
            raise ValueError(
                f"Unknown PDBQT type, missing name or nonfinite number at serial {serial}"
            )
        yield (
            residue,
            atom,
            {
                "serial": serial,
                "component": component,
                "xyz": xyz,
                "charge": charge,
                "type": atom_type,
            },
        )


def compare(model: Model, projection: dict, path: Path, net_charge: int) -> dict:
    expected = {}
    water_ids = []
    for r in model.residues:
        if r.uid not in projection["residue_keys"]:
            continue
        if r.kind == "water":
            water_ids.append(r.uid)
        for a in r.sites:
            expected[projection["residue_keys"][r.uid], a.name] = (r, a)
    if len(expected) != len(projection["atom_serials"]):
        raise ValueError("Ambiguous receptor atom identities before conversion")
    mapping = {}
    issues = []
    for key, name, row in _records(read_bytes(path)):
        pair = expected.pop((key, name), None)
        if not pair:
            issues.append(
                issue(
                    "unexpected_atom",
                    f"Additional, renamed or duplicate receptor site at {key} {name}",
                )
            )
            continue
        r, site = pair
        if row["component"] != r.name or ELEMENTS[row["type"]] != site.element:
            issues.append(
                issue("changed_identity", "PDBQT component or element changed", [r.uid, site.uid])
            )
        if any(abs(a - b) > 0.000501 for a, b in zip(site.xyz, row["xyz"], strict=True)):
            issues.append(
                issue(
                    "changed_position",
                    "PDBQT site moved outside the reviewed PDB rounding interval",
                    [r.uid, site.uid],
                )
            )
        mapping[site.uid] = {
            **row,
            "residue": r.uid,
            "atom": name,
            "input_serial": projection["atom_serials"][site.uid],
        }
    if expected:
        missing_waters = sorted({r.uid for r, _ in expected.values() if r.kind == "water"})
        if missing_waters:
            issues.insert(
                0,
                issue(
                    "lost_water",
                    "Receptor conversion discarded retained water sites",
                    missing_waters,
                ),
            )
        missing = [a.uid for _, a in expected.values()]
        issues.append(
            issue(
                "lost_atom",
                "Conversion lost sites. Merged hydrogen policies are not enabled.",
                missing,
            )
        )
    total = math.fsum(row["charge"] for row in mapping.values())
    bound = len(mapping) * 0.0005
    # For large proteins the worst-case rounding bound can exceed a unit
    # charge. Never let that bound turn a nearer *different* integer into a pass.
    if abs(total - net_charge) > bound + 1.0e-8 or abs(total - net_charge) >= 0.5:
        issues.append(
            issue(
                "charge_balance",
                f"PDBQT charge sum {total:.5g} disagrees with the reviewed charge {net_charge}",
            )
        )
    if issues:
        raise ReviewRequired(issues[0]["message"], issues=issues)
    return {
        "atom_count": len(mapping),
        "sites": mapping,
        "retained_waters": water_ids,
        "types": dict(Counter(r["type"] for r in mapping.values())),
        "net_charge": net_charge,
        "partial_charge_sum": total,
        "maximum_rounding_error": bound,
        "hydrogen_policy": "one-to-one, no merges",
        "scope": "Rigid PDBQT inventory, frame, element-compatible types, finite charges and charge sum. Scoring accuracy untested.",
    }
