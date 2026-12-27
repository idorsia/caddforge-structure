"""Shared, offline masking and scoring for reconstruction controls."""

from __future__ import annotations

import math

import gemmi

FLIPS = {
    "ASP": (("OD1", "OD2"),),
    "GLU": (("OE1", "OE2"),),
    "PHE": (("CD1", "CD2"), ("CE1", "CE2")),
    "TYR": (("CD1", "CD2"), ("CE1", "CE2")),
}
CHI1 = {"THR": "OG1", "SER": "OG", "ILE": "CG1", "VAL": "CG1", "CYS": "SG"}


def masked_file(path, ids, work):
    if not ids or None in ids:
        raise ValueError("Mask requires experimental site identifiers")
    doc = gemmi.cif.read(str(path))
    block = doc.sole_block()
    for category in ("_atom_site.", "_atom_site_anisotrop."):
        table = block.find_mmcif_category(category)
        if category == "_atom_site." and not ids <= {row[category + "id"] for row in table}:
            raise ValueError("Missing source identifier in mask")
        for i in reversed(range(len(table))):
            if table[i][category + "id"] in ids:
                del table[i]
    masked = work / "masked.cif"
    doc.write_file(str(masked))
    return masked


def _chi(r):
    if r.name in {"GLY", "ALA"}:
        return None
    names = ("N", "CA", "CB", CHI1.get(r.name, "CG"))
    return math.degrees(
        gemmi.calculate_dihedral(*(gemmi.Position(*r.by_name[k].xyz) for k in names))
    )


def _squared(sites, reference, mapping):
    names = reference.by_name
    return [math.dist(a.xyz, names[mapping.get(a.name, a.name)].xyz) ** 2 for a in sites]


def recovery_errors(reference, candidate, labels, *, origin):
    """Compare new heavy sites in the source frame without fitting.

    Equivalent ring labels move together. A permutation is ineligible if
    it would involve a retained site or exchange distinct formal charges.
    The carboxylate convention applies only to these heavy-only controls.
    """
    by_id = candidate.by_id
    original = reference.by_id
    raw = []
    symmetric = []
    backbone = []
    chi = {}
    permuted = []
    for key in labels:
        r, c = original[key], by_id[key]
        if (
            r.name != c.name
            or set(r.by_name) != set(c.by_name)
            or any(a.element != r.by_name[name].element for name, a in c.by_name.items())
        ):
            raise ValueError("Incorrect recovered chemical identity")
        swaps = {key: value for a, b in FLIPS.get(r.name, ()) for key, value in ((a, b), (b, a))}
        sites = [a for a in c.sites if a.origin == origin and not a.hydrogen]
        direct = _squared(sites, r, {})
        raw.extend(direct)
        corrected = direct
        if (
            swaps
            and swaps.keys() <= {a.name for a in sites}
            and all(
                res.by_name[a].charge == res.by_name[b].charge
                for a, b in swaps.items()
                for res in (r, c)
            )
            and not any(site.hydrogen for site in r.sites + c.sites)
        ):
            trial = _squared(sites, r, swaps)
            if math.fsum(trial) < math.fsum(direct):
                corrected = trial
                permuted.append(key)
        symmetric.extend(corrected)
        backbone.extend(
            error for a, error in zip(sites, direct, strict=True) if a.name in {"N", "CA", "C", "O"}
        )
        if (angle := _chi(r)) is not None:
            chi[key] = round(abs(math.remainder(_chi(c) - angle, 360)), 4)

    def rmsd(values):
        return round(math.sqrt(math.fsum(values) / len(values)), 5) if values else None

    return {
        "new_heavy_atoms": len(raw),
        "permuted_residues": permuted,
        "name_matched_rmsd_angstrom": rmsd(raw),
        "symmetry_corrected_rmsd_angstrom": rmsd(symmetric),
        "backbone_rmsd_angstrom": rmsd(backbone),
        "chi1_absolute_error_degrees": chi,
    }
