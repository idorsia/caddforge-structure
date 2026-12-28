"""Difference proposals from external hydrogen tools. Never import their topology."""

from __future__ import annotations

import math
from collections import Counter

from .model import PARENTS, Model
from .protonation import DIAGNOSTIC
from .waters import POLAR, RULES, Grid, angle_candidates

LIMITS = {
    "attachment_angstrom": [0.55, 1.30],
    "sulfur_max_angstrom": 1.60,
    "contact_angstrom": RULES["polar_contact_angstrom"],
    "angle_min_degrees": RULES["angle_min_degrees"],
    "coordinate_precision_angstrom": 0.001,
}


def _parent(h, r):
    """A diagnostic covalent-distance check within one resolved residue."""
    low, high = LIMITS["attachment_angstrom"]
    candidates = [
        a
        for a in r.sites
        if not a.hydrogen
        and not a.metal
        and low
        <= math.dist(a.xyz, h.xyz)
        <= (LIMITS["sulfur_max_angstrom"] if a.element == "S" else high)
    ]
    return candidates[0] if len(candidates) == 1 else None


def _terminal_alias(old, new):
    # AMBER H1 can be emitted as H by PDB2PQR. Require an exact bijection
    # across the ammonium group and independently recover its attachment.
    if old.kind != "protein":
        return False
    a, b = old.by_name, new.by_name
    if (
        "H" in a
        or "H1" in b
        or not {"H1", "H2", "H3"} <= a.keys()
        or not {"H", "H2", "H3"} <= b.keys()
    ):
        return False
    return all(
        r.by_name[name].element == "H"
        and (parent := _parent(r.by_name[name], r)) is not None
        and parent.name == "N"
        for r, names in ((old, ["H1", "H2", "H3"]), (new, ["H", "H2", "H3"]))
        for name in names
    )


def identify(raw: Model, reference: Model, keys: dict):
    """Map PDB chain/number/insertion and exact names to the reviewed sites.

    New sites stay in a separate namespace. Serial numbers, nearest positions
    and chemical similarity can never assign an existing identity.
    """
    reverse = {v: k for k, v in keys.items()}
    previous = reference.by_id
    mapped = raw.model_copy(deep=True)
    aliases, sites = {}, {}
    for r in mapped.residues:
        if len(r.sites) != len(r.by_name) or r.alternatives:
            raise ValueError(f"Unresolved output names or alternatives at {r.uid}")
        key = f"{r.chain}:{r.number}" + (":" + r.insertion if r.insertion else "")
        r.uid = reverse.get(key, "unmatched/" + key)
        old = previous.get(r.uid)
        terminal = old is not None and _terminal_alias(old, r)
        original = old.by_name if old else {}
        if old:
            r.kind = old.kind
        for a in r.sites:
            name = "H1" if terminal and a.name == "H" else a.name
            ref = original.get(name)
            sites[a.uid] = ref.uid if ref else "unmatched/" + a.uid
            a.uid = sites[a.uid]
            if ref:
                a.origin = ref.origin
                if a.name != name:
                    aliases[a.uid] = [name, a.name]
    for link in mapped.links:
        link.a, link.b = sites[link.a], sites[link.b]
    mapped.integrity()
    return mapped, aliases


def _geometry(model):
    grid = Grid(model)
    low, high = LIMITS["contact_angstrom"]
    found = {}
    for residue in model.residues:
        attached = {
            h.uid: _parent(h, residue) for h in residue.sites if h.hydrogen and h.occupancy != 0
        }
        for donor in residue.sites:
            if donor.element not in POLAR or donor.occupancy == 0:
                continue
            for partner, acceptor, distance in grid.near(donor, high):
                if (
                    partner.uid == residue.uid
                    or distance < low
                    or acceptor.element not in POLAR
                    or acceptor.occupancy == 0
                ):
                    continue
                for row in angle_candidates(donor, residue, acceptor):
                    hid = row["hydrogen"]
                    if attached.get(hid) is not donor:
                        continue
                    # The engine output is a suggestion even when the same
                    # hydrogen identity was experimentally observed.
                    row.pop("hydrogen_origin")
                    row.update(
                        donor_residue=residue.uid,
                        acceptor_residue=partner.uid,
                        distance_angstrom=round(distance, 4),
                    )
                    found[donor.uid, hid, acceptor.uid] = row
    return found


def _contacts(before, after):
    a, b = _geometry(before), _geometry(after)
    return {
        "only_before": [a[k] for k in sorted(a.keys() - b.keys())],
        "only_after": [b[k] for k in sorted(b.keys() - a.keys())],
        "both": [
            {"before": a[k], "after": b[k]} for k in sorted(a.keys() & b.keys()) if a[k] != b[k]
        ],
        "unchanged": sum(a[k] == b[k] for k in a.keys() & b.keys()),
    }


def _group(r, site, parent):
    if r.kind == "water":
        return "water"
    if r.kind != "protein":
        return r.kind
    name = PARENTS.get(r.name, r.name)
    attached = parent if site.hydrogen else site
    if not attached:
        return "unresolved"
    if name == "HIS" and attached.name in {"CD2", "CE1", "CG", "ND1", "NE2"}:
        return "histidine"
    if name in {"ASN", "GLN"} and attached.name in {"OD1", "ND2", "OE1", "NE2", "CG", "CD"}:
        return "amide"
    if attached.element == "O" and site.hydrogen:
        return "hydroxyl"
    if attached.element == "S" and site.hydrogen:
        return "thiol"
    if attached.element == "N" and site.hydrogen:
        return "nitrogen"
    return "other"


def _links(model):
    return {(*sorted((e.a, e.b)), e.order or 1) for e in model.links}


def _attachment_counts(r, names):
    if r is None:
        return {}
    counts = Counter()
    for h in r.sites:
        if h.hydrogen and (parent := _parent(h, r)) and parent.name in names:
            counts[parent.name] += 1
    return dict(sorted(counts.items()))


def _flips(before, after):
    # Corroborate possible exchanges geometrically. Atom labels always keep
    # their original meaning, including during a candidate exchange.
    pairs = {
        "ASN": [("OD1", "ND2")],
        "GLN": [("OE1", "NE2")],
        "HIS": [("ND1", "CD2"), ("CE1", "NE2")],
    }
    observed = []
    by_id = after.by_id
    for r in before.residues:
        name = PARENTS.get(r.name, r.name)
        if (
            r.kind != "protein"
            or name not in pairs
            or r.uid not in by_id
            or PARENTS.get(by_id[r.uid].name, by_id[r.uid].name) != name
        ):
            continue
        a, b = r.by_name, by_id[r.uid].by_name
        swapped = []
        for left, right in pairs[name]:
            if {left, right} <= a.keys() & b.keys() and all(
                a[x].uid == b[x].uid
                and a[x].element == b[x].element == x[0]
                and max(math.dist(a[x].xyz, b[y].xyz), math.dist(a[y].xyz, b[x].xyz))
                < math.dist(a[x].xyz, b[x].xyz)
                for x, y in ((left, right), (right, left))
            ):
                swapped.append([a[left].uid, a[right].uid])
        if len(swapped) == len(pairs[name]):
            observed.append({"residue": r.uid, "component": name, "exchanged_positions": swapped})
    return observed


def compare(before: Model, after: Model, decisions: dict) -> dict:
    """Audit the whole output. No subset of a failed proposal is a reviewed edit."""
    a, b = before.atoms, after.atoms
    ra, rb = before.by_id, after.by_id
    pa, pb = before.parents, after.parents
    reasons = set()
    changes, states, components = [], [], []
    for key in sorted(ra.keys() | rb.keys()):
        first, last = ra.get(key), rb.get(key)
        if first is None or last is None or first.name != last.name:
            components.append(
                {"residue": key, "before": first and first.name, "after": last and last.name}
            )
            reasons.add("component_inventory")
        if key in decisions and first:
            assigned = decisions[key]["state"]
            names = set(DIAGNOSTIC[PARENTS.get(assigned, assigned)].values())
            counts = _attachment_counts(first, names), _attachment_counts(last, names)
            if counts[0] != counts[1]:
                states.append(
                    {"residue": key, "locked": assigned, "before": counts[0], "after": counts[1]}
                )
                reasons.add("reviewed_state")
    for uid in sorted(a.keys() | b.keys()):
        old, new = a.get(uid), b.get(uid)
        site = old or new
        residue = pa.get(uid) or pb[uid]
        first = _parent(old, pa[uid]) if old and old.hydrogen else None
        last = _parent(new, pb[uid]) if new and new.hydrogen else None
        flags = []
        distance = None
        if old is None or new is None:
            flags.append("added" if old is None else "removed")
        else:
            distance = math.dist(old.xyz, new.xyz)
            if old.element != new.element:
                flags.append("element")
            if old.charge != new.charge:
                flags.append("charge_field")
            if old.hydrogen and (first is None or last is None):
                flags.append("ambiguous_attachment")
            elif first and last and first.uid != last.uid:
                flags.append("reattached")
            if distance:
                flags.append("moved")
        if not flags:
            continue
        if not site.hydrogen:
            reasons.add("heavy_atom")
        if old and old.hydrogen and old.origin == "source":
            reasons.add("observed_hydrogen")
        if residue.kind not in {"protein", "water"}:
            reasons.add("protected_component")
        if site.metal:
            reasons.add("metal")
        reasons.update(set(flags) - {"moved"})
        changes.append(
            {
                "site": uid,
                "residue": residue.uid,
                "component": residue.name,
                "atom": site.name,
                "hydrogen": site.hydrogen,
                "origin": old.origin if old else "proposal",
                "group": _group(residue, site, first or last),
                "flags": flags,
                "parent_before": first.uid if first else None,
                "parent_after": last.uid if last else None,
                "xyz_before": old.xyz if old else None,
                "xyz_after": new.xyz if new else None,
                "displacement_angstrom": round(distance, 6) if distance is not None else None,
            }
        )
    old_links, new_links = _links(before), _links(after)
    if old_links != new_links:
        reasons.add("link_inventory")
    if after.issues:
        reasons.add("projection_diagnostics")
    return {
        "status": "incompatible" if reasons else ("review" if changes else "unchanged"),
        "conflicts": sorted(reasons),
        "flags": dict(Counter(flag for row in changes for flag in row["flags"])),
        "changes": changes,
        "components": components,
        "changed_states": states,
        "possible_flips": _flips(before, after),
        "links_lost": sorted(old_links - new_links),
        "links_added": sorted(new_links - old_links),
        "projection_issues": after.issues,
        "contact_candidates": _contacts(before, after),
    }
