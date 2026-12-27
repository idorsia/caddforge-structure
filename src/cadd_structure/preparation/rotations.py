"""Review only the torsional signal of a matched PDB2PQR experiment.

The engine structures are evidence. Positions, connectivity, proton
assignments and the O-H bond geometry always come from the parent.
"""

from __future__ import annotations

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import copy_verified, file_sha256

from . import md
from .config import ROTATION_INPUTS
from .formats import project
from .model import load_model
from .orientations import LIMITS, _parent, compare, identify
from .package import fingerprint, read_json
from .runtime import ReviewRequired, canonical_json, digest
from .waters import Grid

_GROUPS = {"SER": ("CB", "OG"), "THR": ("CB", "OG1"), "TYR": ("CZ", "OH")}
_MIN_CONTACT = LIMITS["attachment_angstrom"][1]


def archive(config, out):
    if set(ROTATION_INPUTS) & out.paths.keys():
        raise ReviewRequired("Review a single set of hydroxyl choices per branch")
    for role, name in ROTATION_INPUTS.items():
        copy_verified(getattr(config, role), out.file(role, name))


def _differential(report):
    if report["scope"] != "complex" or report["engine"] != "pdb2pqr":
        raise ReviewRequired("A matched full-complex PDB2PQR experiment is required")
    control, proposal = report["control"], report["proposal"]
    # A systematic omission of PDB CONECT records is not an authorization
    # to lose those bonds. Require the same omissions in both arms, and
    # keep the entire parent graph. Never transfer a modified PDB.
    if (
        control["changes"]
        or control["links_lost"] != proposal["links_lost"]
        or any(
            set(arm["conflicts"]) - {"link_inventory"} or arm["links_added"]
            for arm in (control, proposal)
        )
    ):
        raise ReviewRequired("The unoptimized control or proposal changed protected chemistry")
    change = report["optimization_delta"]
    if (
        change["status"] != "review"
        or change["conflicts"]
        or change["changes"] != proposal["changes"]
    ):
        raise ReviewRequired("The paired control did not isolate hydroxyl motion")
    rows = change["changes"]
    for row in rows:
        if not (
            row["origin"] == "hydrogen"
            and row["group"] == "hydroxyl"
            and row["component"] in _GROUPS
            and row["flags"] == ["moved"]
            and row["parent_before"]
            and row["parent_before"] == row["parent_after"]
        ):
            raise ReviewRequired(
                "The optimizer changed sites outside the supported hydroxyl groups"
            )
    return rows


def _scaled(vector, factor):
    # The Gemmi 0.7.5 Python scalar operator rounds the multiplier to a
    # float. Keep double precision for the covalent geometry check.
    return gemmi.Vec3(*(entry * factor for entry in vector))


def _position(residue, h, row):
    """Transfer an azimuth. Preserve the native donor's polar angle and distance."""
    if (
        residue.kind != "protein"
        or residue.name not in _GROUPS
        or h.element != "H"
        or h.origin != "hydrogen"
    ):
        raise ReviewRequired(f"Protected hydrogen or unsupported residue at {h.uid}")
    c, o = (residue.by_name.get(key) for key in _GROUPS[residue.name])
    if (
        not c
        or not o
        or c.element != "C"
        or o.element != "O"
        or o.uid != row["parent_before"]
        or _parent(h, residue) is not o
    ):
        raise ReviewRequired(f"Ambiguous hydroxyl attachment at {h.uid}")
    center = gemmi.Vec3(*o.xyz)
    axis = center - gemmi.Vec3(*c.xyz)
    if axis.length() < 1e-6:
        raise ReviewRequired("Undefined hydroxyl rotation axis")
    axis = axis.normalized()
    v = gemmi.Vec3(*h.xyz) - center
    target = gemmi.Vec3(*row["xyz_after"]) - center
    parallel = _scaled(axis, v.dot(axis))
    plane = v - parallel
    direction = target - _scaled(axis, target.dot(axis))
    if min(plane.length(), direction.length()) < 0.01:
        raise ReviewRequired("Undefined hydroxyl azimuth")
    angle = math.atan2(axis.dot(plane.cross(direction)), plane.dot(direction))
    position = center + parallel + _scaled(direction.normalized(), plane.length())
    xyz = tuple(round(value, 12) for value in position)
    if (
        abs(math.dist(o.xyz, h.xyz) - math.dist(o.xyz, xyz)) > 1e-9
        or abs(math.dist(c.xyz, h.xyz) - math.dist(c.xyz, xyz)) > 1e-9
    ):
        raise ValueError("A hydroxyl rotation changed covalent geometry")
    return {
        "site": h.uid,
        "residue": residue.uid,
        "parent": o.uid,
        "carbon": c.uid,
        "rotation_degrees": round(math.degrees(angle), 6),
        "proposal_offset_angstrom": round(math.dist(xyz, row["xyz_after"]), 6),
        "xyz_before": list(h.xyz),
        "xyz_after": list(xyz),
    }


def review(model, report):
    """Offer sites for explicit review, never a default selection."""
    try:
        rows = _differential(report)
        if any(site.metal for site in model.atoms.values()):
            raise ReviewRequired("Metal-containing environments require a separate review")
        atoms, parents = model.atoms, model.parents
        candidates = []
        for row in rows:
            site = atoms[row["site"]]
            candidates.append(_position(parents[site.uid], site, row))
    except ReviewRequired as exc:
        return {"status": "unavailable", "reason": str(exc), "candidates": []}
    return {"status": "review", "candidates": candidates}


def _verified_report(model, decisions, graph, paths, files):
    from .network import _options, mapped_result

    if any(file_sha256(paths[role]) != files[role] for role in ROTATION_INPUTS):
        raise ValueError("Archived PDB2PQR evidence has changed")
    report = read_json(paths["network_report"])
    reference = md.legacy_model(model, decisions)
    projection = project(reference)
    record_sha = report.pop("record_sha256", None)
    if (
        record_sha != digest(canonical_json(report))
        or report["schema_version"] != 1
        or report["applied_edits"]
        or report["source_package_sha256"] != files["bundle"]
        or report["microstate_sha256"] != fingerprint(model, decisions, graph)
        or report["source_projection_sha256"] != digest(projection.data)
        or report["rules"] != LIMITS
        or report["component_aliases"]
        or report["excluded_residues"]
        or report["projection"] != projection.record()
    ):
        raise ReviewRequired("Network evidence does not match this complete reviewed parent")
    _differential(report)
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "input.pdb"
        path.write_bytes(projection.data)
        before, _ = identify(load_model(path), reference, projection.residues)
    if before.issues or before.atoms.keys() != projection.serials.keys():
        raise ValueError("Unresolved PDB2PQR projection")
    arms = {}
    for name in ("control", "proposal"):
        info = report[name]["execution"]
        path = paths["network_" + name]
        if (
            info["input_sha256"] != digest(projection.data)
            or info["engine"] != "pdb2pqr"
            or info["version"] != "3.8.0"
            or info["output_sha256"] != file_sha256(path)
            or info["options"] != _options("pdb2pqr", name == "control")
            or info["data_sha256"] != report["control"]["execution"]["data_sha256"]
        ):
            raise ValueError(f"Mismatched PDB2PQR evidence in {name}")
        arms[name], verified = mapped_result(path, info, before, projection, decisions)
        if canonical_json(verified) != canonical_json(report[name]):
            raise ValueError(f"PDB2PQR {name} changes differ from its evidence")
    delta = compare(arms["control"], arms["proposal"], decisions)
    if canonical_json(delta) != canonical_json(report["optimization_delta"]):
        raise ValueError("The PDB2PQR optimization difference has changed")
    results = review(model, report)
    if report.get("hydroxyl_review") != results:
        raise ValueError("Regenerate the hydroxyl review for this version of Structure")
    if results["status"] != "review":
        raise ReviewRequired(results["reason"])
    return {row["site"]: row for row in results["candidates"]}


def apply(model, decisions, graph, paths, files, choices):
    candidates = _verified_report(model, decisions, graph, paths, files)
    if unknown := choices.keys() - candidates.keys():
        raise ReviewRequired(f"Select only reviewed modelled hydroxyl sites: {sorted(unknown)}")
    before = model.model_copy(deep=True)
    atoms, parents = model.atoms, model.parents
    edits = []
    for key, reason in sorted(choices.items()):
        row = candidates[key]
        site = atoms[key]
        site.xyz = tuple(row["xyz_after"])
        parent = _parent(site, parents[key])
        if not parent or parent.uid != row["parent"]:
            raise ReviewRequired(f"The approved rotation changed attachment at {key}")
        edits.append({**row, "reason": reason})

    # Include hydrogens and test the combined selection, not each change
    # in isolation. This is a short-distance veto, not a clashscore.
    grid = Grid(model)
    for key, a in atoms.items():
        if a.hydrogen:
            grid.buckets[grid.index(a.xyz)].append((parents[key], a))
    for row in edits:
        key = row["site"]
        for _, neighbor, d in grid.near(atoms[key], _MIN_CONTACT):
            if neighbor.uid != row["parent"]:
                raise ReviewRequired(f"Close contact {key} and {neighbor.uid} at {d:.3f} Å")
    checked = compare(before, model, decisions)
    if checked["status"] != "review" or {c["site"] for c in checked["changes"]} != choices.keys():
        raise ReviewRequired(
            "The chosen rotations did not preserve the parent atom and state inventory"
        )
    model.history.append(
        {
            "operation": "hydroxyl_rotations",
            "source": "pdb2pqr",
            "report_sha256": files["network_report"],
            "edits": edits,
            "min_nonbonded_angstrom": _MIN_CONTACT,
            "contact_candidates": checked["contact_candidates"],
        }
    )
    model.integrity()
