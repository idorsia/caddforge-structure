"""Read-only comparisons of label-preserving amide and imidazole flip proposals."""

from __future__ import annotations

import math
from collections import defaultdict

from .formats import mmcif
from .review_sites import MAX_RESIDUES, MAX_SITES, RADIUS, shell
from .runtime import digest
from .waters import Grid

MAX_SCENES = 32
NOTICE = (
    "Unaccepted proposal. A position exchange is geometric evidence only. "
    "The complete engine output can change other atoms, waters and reviewed states. "
    "Changed polar contacts need independent chemical review."
)


def _contacts(delta):
    """Index only candidate changes, including changes to retained contacts."""
    rows = defaultdict(list)
    for kind in ("only_before", "only_after", "both"):
        for number, entry in enumerate(delta[kind]):
            sample = entry["before"] if kind == "both" else entry
            for side in ("donor", "acceptor"):
                partner = "acceptor" if side == "donor" else "donor"
                rows[sample[side]].append(
                    {
                        "change": kind,
                        "index": number,
                        "role": side,
                        "partner": sample[partner],
                        "partner_residue": sample[partner + "_residue"],
                    }
                )
    return rows


def _neighbors(sites, atoms, grid):
    return {r.uid for uid in sites for r, _, _ in grid.near(atoms[uid], RADIUS)}


def _scene(out, prefix, parent, ids, *, suggested):
    local = shell(parent, ids)
    if suggested:
        # Even matched sites in the proposed coordinates do not represent new observations.
        for site in local.atoms.values():
            site.origin = "modelled"
    body = mmcif(local)
    out.file(prefix, "network/orientations/" + prefix + ".cif").write_bytes(body)
    return {"role": prefix, "sha256": digest(body)}


def compare_shells(out, before, after, outcome, decisions):
    """Use the union of the two neighbourhoods so a lost partner cannot disappear silently."""
    old, new = before.atoms, after.atoms
    left, right = before.by_id, after.by_id
    contacts = _contacts(outcome["contact_candidates"])
    grids = Grid(before), Grid(after)
    old_view, new_view = before.model_dump(), after.model_dump()
    rows = []
    for index, flip in enumerate(outcome["possible_flips"], 1):
        rid = flip["residue"]
        evidence = []
        for a, b in flip["exchanged_positions"]:
            for uid, other in ((a, b), (b, a)):
                evidence.append(
                    {
                        "site": uid,
                        "atom": old[uid].name,
                        "partner_site": other,
                        "partner_atom": old[other].name,
                        "origin": old[uid].origin,
                        "shift_angstrom": round(math.dist(old[uid].xyz, new[uid].xyz), 5),
                        "to_other_position_angstrom": round(
                            math.dist(old[other].xyz, new[uid].xyz), 5
                        ),
                        "contact_deltas": contacts.get(uid, []),
                    }
                )
        sites = [item["site"] for item in evidence]
        included = {rid} | _neighbors(sites, old, grids[0]) | _neighbors(sites, new, grids[1])
        retained = included & left.keys()
        proposed = included & right.keys()
        old_ids = {site.uid for key in retained for site in left[key].sites}
        new_ids = {site.uid for key in proposed for site in right[key].sites}
        row = {
            "residue": rid,
            "component": flip["component"],
            "locked_state": decisions.get(rid, {}).get("state"),
            "positions": evidence,
            "residues": sorted(included),
            "missing_sites": sorted(old_ids - new_ids),
            "additional_sites": sorted(new_ids - old_ids),
        }
        if index > MAX_SCENES:
            row["unavailable"] = "Local scene limit reached"
        elif len(included) > MAX_RESIDUES or max(len(old_ids), len(new_ids)) > MAX_SITES:
            row["unavailable"] = "Local environment exceeds the preview budget"
        else:
            key = f"orientation_{index:03d}"
            row["scenes"] = {
                "reviewed": _scene(out, key + "_input", old_view, retained, suggested=False),
                "suggestion": _scene(out, key + "_proposal", new_view, proposed, suggested=True),
            }
        rows.append(row)
    return {
        "notice": NOTICE,
        "radius_angstrom": RADIUS,
        "comparator": "analysis_input",
        "rows": rows,
    }


def views(analysis, report):
    rows = report["orientation_review"]["rows"]
    result = report["proposal"]
    warning = (
        f"{NOTICE} Whole proposal status is {result['status']}. "
        f"Conflicts include {', '.join(result['conflicts']) or 'none recorded'}."
    )
    analysis.table(
        "orientation_review",
        ("residue", "component", "locked_state", "missing_sites", "additional_sites", "preview"),
        (
            (
                r["residue"],
                r["component"],
                r["locked_state"],
                len(r["missing_sites"]),
                len(r["additional_sites"]),
                r.get("unavailable", "available"),
            )
            for r in rows
        ),
        numeric={"missing_sites", "additional_sites"},
        warning=warning,
    )
    for i, row in enumerate(rows, 1):
        if "scenes" not in row:
            continue
        title = f"{row['component']} {row['residue']}"
        analysis.structures.clear()
        for key, label in (("reviewed", "Reviewed input"), ("suggestion", "Unaccepted proposal")):
            analysis.scene(analysis.out.paths[row["scenes"][key]["role"]], label + " · " + title)
        columns = (
            "atom",
            "site",
            "origin",
            "partner_atom",
            "partner_site",
            "shift_angstrom",
            "to_other_position_angstrom",
        )
        analysis.table(
            f"orientation_{i:03d}",
            (*columns, "changed_contact_candidates"),
            (
                [
                    *(p[col] for col in columns),
                    ", ".join(
                        f"{d['change']} {d['role']} to {d['partner_residue']} {d['partner']}"
                        for d in p["contact_deltas"]
                    ),
                ]
                for p in row["positions"]
            ),
            numeric={"shift_angstrom", "to_other_position_angstrom"},
            collection="Local orientations",
            label=title + " orientation",
            warning=(
                f"{warning} Local shell includes {len(row['missing_sites'])} missing and "
                f"{len(row['additional_sites'])} additional sites in the proposal."
            ),
        )
