"""Pairwise evidence for explicit water-mediated contacts, without changing chemistry."""

from __future__ import annotations

from itertools import combinations, product

from .isotopes import attached, normalized_name
from .model import PARENTS, Residue, Site

GEOMETRY = {
    "donor_parent": "One compatible nonmetal heavy atom in the same residue.",
    "parent_distance_angstrom": [0.55, 1.3],
    "sulfur_parent_max_angstrom": 1.6,
    "donor_distance_angstrom": [0.55, 1.25],
    "sulfur_donor_max_angstrom": 1.5,
    "hydrogen_acceptor_max_angstrom": 2.6,
    "alternatives": "Unresolved alternatives and known nonpositive or invalid occupancies are excluded from directional pairs and networks.",
    "pair": "One example per distinct residue pair involving protein. Two directions must use distinct chemical H sites, including across isotope exchange.",
    "scope": "Pairwise geometry only. Chemical acceptor eligibility, simultaneous occupancy of all pairs and hydrogen-bond energetics are unverified.",
}


def occupied(a: Site):
    return a.occupancy is None or 0 < a.occupancy <= 1


def compatible(donor: Site, residue: Residue, h: Site, acceptor: Site, partner: Residue):
    """Exclude competing D-H parents and some clear nonacceptors.

    Alternative identifiers are local to a residue. The caller has already
    excluded unresolved conformers. H/D exchange observations remain separate.
    """
    if (acceptor.charge or 0) > 0:
        return False
    if partner.kind == "protein" and acceptor.element == "N":
        name = PARENTS.get(partner.name, partner.name)
        if acceptor.name == "N" or name in {"ASN", "GLN", "ARG", "TRP"}:
            return False
        if name == "HIS" and any(a.hydrogen and attached(acceptor, a) for a in partner.sites):
            return False
        if (
            name == "LYS"
            and len(
                {normalized_name(a) for a in partner.sites if a.hydrogen and attached(acceptor, a)}
            )
            >= 3
        ):
            return False
    parents = [a.uid for a in residue.sites if not a.hydrogen and not a.metal and attached(a, h)]
    return parents == [donor.uid]


def _role(r: Residue, ligand, cofactors):
    if r.kind in {"protein", "modified"}:
        return "protein"
    if r.uid == ligand:
        return "ligand"
    if r.uid in cofactors:
        return "cofactor"
    return r.kind


def annotate_pairs(row, residues, atoms, ligand, cofactors, labels):
    """Keep all individual contacts and one directional witness per partner pair."""
    partners = {}
    for contact in row["contacts"]:
        rid = contact["residue"]
        role = _role(residues[rid], ligand, cofactors)
        contact["partner_kind"] = role
        contact["partner_atom"] = atoms[contact["atom"]].name
        if role not in {"protein", "ligand", "cofactor", "component", "nucleic"}:
            continue
        for d in contact.get("directional_evidence", []):
            partners.setdefault(rid, []).append(d)
    if len(partners) < 2:
        return
    # Cap a pathologically crowded or duplicated input before enumerating pairs.
    if sum(map(len, partners.values())) > 64:
        labels.add("directional_pairs_unavailable")
        return
    for a, b in combinations(sorted(partners), 2):
        left, right = residues[a], residues[b]
        types = {_role(r, ligand, cofactors) for r in (left, right)}
        if "protein" not in types:
            continue
        if len(types) == 1:
            kind = "interchain" if left.chain != right.chain else "protein"
        else:
            kind = (types - {"protein"}).pop()
        for first, second in product(partners[a], partners[b]):
            # One explicit H facing two neighbours is a competing assignment.
            # H and D observed at the same chemical site are alternatives too.
            if first["donor"] == second["donor"] and normalized_name(
                atoms[first["hydrogen"]]
            ) == normalized_name(atoms[second["hydrogen"]]):
                continue
            row.setdefault("directional_pairs", []).append(
                {
                    "kind": kind,
                    "partners": [a, b],
                    "directions": [first, second],
                }
            )
            labels.add(f"directional_{kind}_pair")
            break
