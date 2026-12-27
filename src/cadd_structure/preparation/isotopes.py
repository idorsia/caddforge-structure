"""Conservative recognition of deposited H/D exchange observations."""

from __future__ import annotations

import math
from collections import Counter, defaultdict

from .model import Model, Residue, Site

SCOPE = (
    "Complementary H/D observations share a chemical site. Preserve both isotope records. "
    "Signed neutron occupancies can encode scattering contrast. They are not probabilities "
    "or a direct observation of a missing proton."
)


def normalized_name(site: Site):
    name = site.name
    if site.element in {"D", "T"} and name.startswith(site.element):
        return "H" + name[1:]
    return name


def attached(heavy: Site, proton: Site):
    return 0.55 <= math.dist(heavy.xyz, proton.xyz) <= (1.6 if heavy.element == "S" else 1.3)


def exchange_pairs(residue: Residue) -> list[dict]:
    """Only when every alternate is an unambiguous, complementary H/D pair.

    Local proximity checks the shared heavy parent. A split heavy atom or any
    additional conformer makes the whole residue subject to ordinary review.
    """
    if residue.kind not in {"protein", "water"}:
        return []
    groups = defaultdict(list)
    fixed = set()
    for a in residue.sites:
        if a.alt:
            if a.element not in {"H", "D"} or a.origin != "source":
                return []
            groups[normalized_name(a)].append(a)
        elif a.hydrogen:
            fixed.add(normalized_name(a))
    if not groups or fixed.intersection(groups):
        return []
    heavy = [a for a in residue.sites if not a.hydrogen]
    records = []
    for name, pair in groups.items():
        if len(pair) != 2 or {a.element for a in pair} != {"H", "D"}:
            return []
        h, d = sorted(pair, key=lambda a: a.element == "D")
        if (
            h.alt == d.alt
            or h.name == d.name
            or any(a.occupancy is None or not 0 < a.occupancy < 1 for a in pair)
            or abs(h.occupancy + d.occupancy - 1) > 1e-6
        ):
            return []
        parents = [[b for b in heavy if attached(b, a)] for a in pair]
        if len(parents[0]) != 1 or parents[0] != parents[1]:
            return []
        parent = parents[0][0]
        if (
            parent.element not in {"N", "O", "C", "S"}
            or parent.occupancy != 1
            or parent.origin != "source"
        ):
            return []
        records.append(
            {
                "residue": residue.uid,
                "name": name,
                "parent": parent.uid,
                "parent_name": parent.name,
                "hydrogen": h.uid,
                "deuterium": d.uid,
                "h_alt": h.alt,
                "d_alt": d.alt,
                "h_occupancy": h.occupancy,
                "d_occupancy": d.occupancy,
                "separation_angstrom": math.dist(h.xyz, d.xyz),
            }
        )
    return records


def summary(model: Model):
    isotopic = []
    pairs = []
    counts = Counter()
    for r in model.residues:
        if r.alternatives:
            pairs.extend(exchange_pairs(r))
        for a in r.sites:
            if not a.hydrogen or a.origin != "source":
                continue
            counts[a.element] += 1
            if a.element != "H":
                isotopic.append(
                    {
                        "residue": r.uid,
                        "component": r.name,
                        "site": a.uid,
                        "name": a.name,
                        "isotope": a.element,
                        "alt": a.alt,
                        "occupancy": a.occupancy,
                    }
                )
    if not isotopic:
        return None
    return {
        "scope": SCOPE,
        "observed_counts": dict(counts),
        "exchange_pairs": pairs,
        "isotope_sites": isotopic,
        "negative_occupancy": [
            s["site"] for s in isotopic if s["occupancy"] is not None and s["occupancy"] < 0
        ],
    }


def analysis_copy(model: Model, *, propka=False):
    """Provide a traceable heavy-atom input for isotope-insensitive analysis.

    PROPKA normally ignores H and HOH. Its parser does not give D/T and
    heavy water the same semantics. CCTBX's four geometry checks here use
    heavy atoms only. This private copy is never a simulation derivative.
    """
    if not any(a.element in {"D", "T"} for a in model.atoms.values()) and not (
        propka and any(r.kind == "water" and r.name == "DOD" for r in model.residues)
    ):
        return model, None
    from .runtime import ReviewRequired

    removed = set()
    aliases = {}
    copy = model.model_copy(deep=True)
    for r in copy.residues:
        removed.update(a.uid for a in r.sites if a.hydrogen)
        r.sites = [a for a in r.sites if not a.hydrogen]
        if not r.sites:
            raise ReviewRequired(f"An isotope-only component cannot be projected at {r.uid}")
        if propka and r.kind == "water" and r.name == "DOD":
            aliases[r.uid] = [r.name, "HOH"]
            r.name = "HOH"
    omitted = [e for e in copy.links if e.a in removed or e.b in removed]
    copy.links = [e for e in copy.links if e.a not in removed and e.b not in removed]
    return copy, {
        "omitted_hydrogen_sites": sorted(removed),
        "omitted_links": [e.model_dump(mode="json") for e in omitted],
        "water_aliases": aliases,
        "scope": "Private heavy-atom analysis only. No isotope correction or simulation assignment.",
    }
