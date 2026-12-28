"""Report metal environments without assigning a valence, oxidation state or force field."""

from __future__ import annotations

import math

from .model import Model
from .waters import METAL_SHELL, POLAR, RULES, Grid


def coordination(model: Model) -> list[dict]:
    metals = [(r, a) for r in model.residues for a in r.sites if a.metal]
    if not metals:
        return []
    grid = Grid(model)
    atoms = model.atoms
    parents = model.parents
    result = []
    for residue, metal in metals:
        cutoff = METAL_SHELL.get(metal.element, RULES["other_metal_shell_angstrom"])
        observed = {
            e.b if e.a == metal.uid else e.a: e for e in model.links if metal.uid in {e.a, e.b}
        }
        neighbors = {
            site.uid
            for _, site, _ in grid.near(metal, cutoff)
            if site.element in POLAR | {"Se", "Cl", "Br", "I", "F"}
            and (not site.alt or not metal.alt or site.alt == metal.alt)
        }
        contacts = []
        for uid in sorted(observed.keys() | neighbors):
            site, partner = atoms[uid], parents[uid]
            link = observed.get(uid)
            contacts.append(
                {
                    "site": uid,
                    "name": site.name,
                    "element": site.element,
                    "residue": partner.uid,
                    "component": partner.name,
                    "kind": partner.kind,
                    "distance_angstrom": round(math.dist(site.xyz, metal.xyz), 5),
                    "within_shell": uid in neighbors,
                    "link": link.kind if link else None,
                    "source": link.source if link else None,
                }
            )
        result.append(
            {
                "site": metal.uid,
                "element": metal.element,
                "name": metal.name,
                "residue": residue.uid,
                "component": residue.name,
                "charge": metal.charge,
                "shell_angstrom": cutoff,
                "contacts": contacts,
            }
        )
    return result
