"""Constrained PDBFixer adapter. Never replace the entire experimental structure."""

from __future__ import annotations

import io
import math

from .formats import project
from .model import Model, Site, issue
from .runtime import ReviewRequired, canonical_json, digest
from .validation import OVERLAP_RADIUS, chirality, gross_overlap, missing_atoms, residue_geometry
from .waters import Grid


def _eligible(model: Model):
    missing = {r.uid: names for r, names in missing_atoms(model)}
    residues = model.by_id
    parents = model.parents
    linked = {parents[i].uid for e in model.links for i in (e.a, e.b)}
    for uid in missing:
        r = residues[uid]
        if (
            uid in linked
            or len(r.sites) != len(r.by_name)
            or not {"N", "CA", "C"} <= r.by_name.keys()
        ):
            raise ReviewRequired(
                f"Reconstruction at {uid} requires unambiguous backbone anchors and no linked site"
            )
        if any(
            a.occupancy is not None and not 0 < a.occupancy <= 1 for a in r.sites if not a.hydrogen
        ):
            raise ReviewRequired(f"Zero-occupancy or invalid anchor at {uid}")
        if problems := list(residue_geometry(r)):
            raise ReviewRequired(f"Review reconstruction anchors at {uid}", issues=problems)
        if any(chirality(r)):
            raise ReviewRequired(f"Review the chirality of reconstruction anchors at {uid}")
    return missing


def _commit(model, missing, additions, seed):
    expected = {(uid, name) for uid, names in missing.items() for name in names}
    if {(uid, site.name) for uid, site in additions} != expected or len(additions) != len(expected):
        raise ReviewRequired("Incomplete or unexpected PDBFixer reconstruction")
    residues = model.by_id
    grid = Grid(model)
    candidates = {uid: residues[uid].model_copy(deep=True) for uid in missing}
    for uid, site in additions:
        if site != Site(
            uid=f"rebuilt:{uid}:{site.name}",
            name=site.name,
            auth_name=site.name,
            element=site.name[0],
            source_id=None,
            origin="reconstructed",
            xyz=site.xyz,
        ):
            raise ReviewRequired(f"Unapproved reconstructed identity at {uid}")
        for r, other, d in grid.near(site, OVERLAP_RADIUS):
            # Explicitly linked targets and backbone endpoints are ineligible.
            # Cross-residue pairs involving these additions are nonbonded.
            if d < 0.9 or (r.uid != uid and (d < 1.7 or gross_overlap(site, other, d))):
                message = f"Reconstruction at {uid} clashes with {r.uid} ({site.name}–{other.name}, {d:.3f} Å)"
                raise ReviewRequired(
                    message,
                    issues=[
                        issue("reconstruction_overlap", message, [uid, r.uid, site.uid, other.uid])
                    ],
                )
        grid.buckets[grid.index(site.xyz)].append((residues[uid], site))
        candidates[uid].sites.append(site)
    for r in candidates.values():
        if any(chirality(r)):
            raise ReviewRequired(f"Reconstruction would invert a stereocenter at {r.uid}")
        if problems := list(residue_geometry(r)):
            raise ReviewRequired(
                f"Reconstructed connectivity at {r.uid} disagrees with the standard residue",
                issues=problems,
            )
    for uid, site in additions:
        residues[uid].sites.append(site)
    model.integrity()
    model.history.append(
        {
            "operation": "reconstruction",
            "method": "PDBFixer",
            "seed": seed,
            "added_sites": [a.uid for _, a in additions],
            "sites_sha256": digest(
                canonical_json([a.model_dump(mode="json") for _, a in additions])
            ),
        }
    )


def replay(model: Model, final: Model, seed: int):
    """Check the actual additions without regenerating stochastic coordinates."""
    missing = _eligible(model)
    if not missing:
        return
    actual = final.by_id
    added = [(uid, a) for uid in missing for a in actual[uid].sites if a.origin == "reconstructed"]
    _commit(model, missing, added, seed)


def accept(model: Model, rows: list, seed: int):
    """Recheck the same proposal against the selected experimental observations."""
    missing = _eligible(model)
    if not isinstance(rows, list) or any(
        not isinstance(row, dict) or set(row) != {"residue", "site"} for row in rows
    ):
        raise ReviewRequired("Invalid inspection reconstruction")
    additions = [(row["residue"], Site.model_validate(row["site"])) for row in rows]
    if additions or missing:
        _commit(model, missing, additions, seed)


def rebuild(model: Model, seed: int) -> None:
    missing = _eligible(model)
    if not missing:
        return
    from openmm import unit
    from pdbfixer import PDBFixer

    pdb = project(model, protein_only=True)
    reverse = {v: k for k, v in pdb.residues.items()}

    def identity(res):
        key = f"{res.chain.id}:{res.id}" + (
            ":" + res.insertionCode.strip() if res.insertionCode.strip() else ""
        )
        if key not in reverse:
            raise ValueError("PDBFixer changed residue identity")
        return reverse[key]

    fixer = PDBFixer(pdbfile=io.StringIO(pdb.data.decode("ascii")))
    fixer.findMissingResidues()
    # Terminal context is controlled separately. A sequence gap never authorizes an insertion.
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.missingTerminals = {}
    fixer.missingAtoms = {
        res: [atom for atom in atoms if atom.name in missing.get(identity(res), [])]
        for res, atoms in fixer.missingAtoms.items()
        if identity(res) in missing
    }
    proposed = {
        (identity(res), atom.name) for res, atoms in fixer.missingAtoms.items() for atom in atoms
    }
    if proposed != {(uid, name) for uid, names in missing.items() for name in names}:
        raise ReviewRequired("PDBFixer templates disagree with the requested missing heavy atoms")
    fixer.addMissingAtoms(seed=seed)
    additions = []
    for atom, position in zip(
        fixer.topology.atoms(), fixer.positions.value_in_unit(unit.angstrom), strict=True
    ):
        uid = identity(atom.residue)
        if (uid, atom.name) not in proposed:
            continue
        xyz = tuple(float(x) for x in position)
        if not all(math.isfinite(v) for v in xyz):
            raise ReviewRequired(f"Invalid reconstructed coordinates at {uid}")
        site = Site(
            uid=f"rebuilt:{uid}:{atom.name}",
            name=atom.name,
            auth_name=atom.name,
            source_id=None,
            element=atom.element.symbol,
            origin="reconstructed",
            xyz=xyz,
        )
        additions.append((uid, site))
    _commit(model, missing, additions, seed)
