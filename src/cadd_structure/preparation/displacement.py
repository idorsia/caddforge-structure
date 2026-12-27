"""Per-site movement in the original frame and after a descriptive backbone fit."""

from __future__ import annotations

import math
from collections import defaultdict

import gemmi

from .alignment import _noncollinear
from .model import Model, Residue, Site


def _stats(rows: list[dict], field: str) -> dict | None:
    values = sorted((row[field], row["site"]) for row in rows if row[field] is not None)
    if not values:
        return None
    size = len(values)
    return {
        "count": size,
        "rmsd": math.sqrt(math.fsum(d * d for d, _ in values) / size),
        "median": (values[size // 2][0] + values[(size - 1) // 2][0]) / 2,
        "p95_nearest_rank": values[math.ceil(0.95 * size) - 1][0],
        "max": values[-1][0],
        "max_site": values[-1][1],
    }


def _classify(r: Residue, a: Site, ligand: str | None):
    if a.hydrogen:
        return "observed_hydrogen" if a.origin == "source" else "added_hydrogen"
    if a.origin == "modelled":
        return "modelled_heavy"
    if a.origin != "source":
        return "reconstructed_heavy"
    if r.uid == ligand:
        return "ligand"
    if r.kind == "protein":
        return (
            "protein_backbone" if a.name in {"N", "CA", "C", "O", "OXT"} else "protein_side_chain"
        )
    if r.kind == "water":
        return "water_oxygen"
    if a.metal:
        return "metal"
    return "other_environment"


def displacement(
    model: Model, before: dict[str, tuple], mapping: dict[str, dict], ligand: str
) -> dict:
    """Fit only for reporting. Never apply a fitted transform to stored coordinates."""
    sites = model.atoms
    parents = model.parents
    if sites.keys() != before.keys() or sites.keys() != mapping.keys():
        raise ValueError("Refinement requires full atom coverage")
    fit_ids = [
        uid
        for uid, site in sites.items()
        if _classify(parents[uid], site, ligand) == "protein_backbone"
        and site.occupancy != 0
        and site.name != "OXT"
    ]
    reference = [before[uid] for uid in fit_ids]
    final = [sites[uid].xyz for uid in fit_ids]
    transform = None
    if _noncollinear(reference) and _noncollinear(final):
        transform = gemmi.superpose_positions(
            [gemmi.Position(*v) for v in reference], [gemmi.Position(*v) for v in final]
        ).transform
    rows = []
    groups = defaultdict(list)
    for uid, site in sites.items():
        residue = parents[uid]
        category = _classify(residue, site, ligand)
        move = mapping[uid]
        aligned = None
        if transform:
            point = transform.apply(gemmi.Position(*site.xyz))
            aligned = math.dist(before[uid], point.tolist())
        row = {
            "site": uid,
            "residue": residue.uid,
            "atom": site.name,
            "origin": site.origin,
            "category": category,
            "before": before[uid],
            "after": site.xyz,
            "raw": math.dist(before[uid], site.xyz),
            "fitted": aligned,
            **move,
        }
        rows.append(row)
        groups[category].append(row)
        groups["all"].append(row)
        if not site.hydrogen:
            groups["global_heavy"].append(row)
            if move["region"].startswith("pocket_"):
                groups["pocket_heavy"].append(row)
        if move["mobility"] == "fixed" and row["raw"] != 0:
            raise ValueError(f"Fixed site moved: {uid}")
    return {
        "schema_version": 1,
        "units": "angstrom",
        "baseline": "parent prepared model",
        "coverage": {"mapped": len(rows), "total": len(sites)},
        "fit": {
            "sites": fit_ids,
            "description": "Nonzero-occupancy source N, CA, C and O. The same fit is used for every evaluation group.",
            "available": transform is not None,
        },
        "groups": {
            name: {"raw": _stats(group, "raw"), "fitted": _stats(group, "fitted")}
            for name, group in groups.items()
        },
        "sites": rows,
    }


def summary(moves, model):
    """Overlapping evaluation sets for the pre- to post-minimization comparison.

    Use the verified historical observations unchanged, even if a subsequent
    child excludes a water. Every set uses the single recorded backbone fit.
    """
    cofactors = model.metadata.get("cofactors", {})
    by_group = defaultdict(list)
    for row in moves["sites"]:
        if row["category"] in {"observed_hydrogen", "added_hydrogen"}:
            continue
        by_group["region", row["region"]].append(row)
        by_group["mobility", row["mobility"]].append(row)
        uid = row["residue"]
        if uid in cofactors:
            by_group["cofactor", uid].append(row)
    groups = {("recorded", name): values for name, values in moves["groups"].items()}
    for group, rows in by_group.items():
        groups[group] = {field: _stats(rows, field) for field in ("raw", "fitted")}
    for (selection, label), pair in groups.items():
        for frame in ("raw", "fitted"):
            stats = pair[frame]
            if stats is not None:
                yield (
                    selection,
                    label,
                    frame,
                    stats["count"],
                    stats["rmsd"],
                    stats["median"],
                    stats["p95_nearest_rank"],
                    stats["max"],
                    stats["max_site"],
                )
