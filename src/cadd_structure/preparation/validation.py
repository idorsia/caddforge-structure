"""Conservative structural diagnostics. Readiness is specific to a consuming protocol."""

from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict

import gemmi

from . import experimental, isotopes, polymer
from .coordination import coordination
from .model import PARENTS, Link, Model, issue
from .waters import Grid

# Intra-residue heavy-atom paths for the standard L-amino acids. The
# backbone is common. Commas start a new branch, repeated names close
# rings. Terminal OXT and non-standard chemistry are separate decisions.
# The optional OpenMM conformance test checks all twenty undirected graphs.
_BRANCHES = {
    "ALA": "CA CB",
    "ARG": "CA CB CG CD NE CZ NH1, CZ NH2",
    "ASN": "CA CB CG OD1, CG ND2",
    "ASP": "CA CB CG OD1, CG OD2",
    "CYS": "CA CB SG",
    "GLN": "CA CB CG CD OE1, CD NE2",
    "GLU": "CA CB CG CD OE1, CD OE2",
    "GLY": "",
    "HIS": "CA CB CG ND1 CE1 NE2 CD2 CG",
    "ILE": "CA CB CG1 CD1, CB CG2",
    "LEU": "CA CB CG CD1, CG CD2",
    "LYS": "CA CB CG CD CE NZ",
    "MET": "CA CB CG SD CE",
    "PHE": "CA CB CG CD1 CE1 CZ CE2 CD2 CG",
    "PRO": "CA CB CG CD N",
    "SER": "CA CB OG",
    "THR": "CA CB OG1, CB CG2",
    "TRP": "CA CB CG CD1 NE1 CE2 CD2 CG, CD2 CE3 CZ3 CH2 CZ2 CE2",
    "TYR": "CA CB CG CD1 CE1 CZ CE2 CD2 CG, CZ OH",
    "VAL": "CA CB CG1, CB CG2",
}
STANDARD_BONDS = {
    name: tuple(
        pair
        for path in ("N CA C O", *branches.split(","))
        for pair in itertools.pairwise(path.split())
    )
    for name, branches in _BRANCHES.items()
}
STANDARD_HEAVY = {
    name: frozenset(itertools.chain.from_iterable(bonds)) for name, bonds in STANDARD_BONDS.items()
}


def residue_geometry(r):
    """Gross identity and connectivity errors only, without assigning bond orders."""
    name = PARENTS.get(r.name, r.name)
    if r.kind != "protein" or name not in STANDARD_HEAVY:
        return
    sites = r.by_name
    for site in r.sites:
        if (site.name in STANDARD_HEAVY[name] or site.name == "OXT") and (
            site.element != site.name[0]
        ):
            yield issue(
                "standard_atom_element",
                f"{r.name} {site.name} has element {site.element}, expected {site.name[0]}",
                [r.uid, site.uid],
                "warning",
            )
    # Multiple unresolved conformers can have the same atom name. A
    # name lookup cannot choose a unique pair of sites until selection.
    if len(sites) != len(r.sites):
        return
    for left, right in (*STANDARD_BONDS[name], ("C", "OXT")):
        a, b = sites.get(left), sites.get(right)
        if a is None or b is None:
            continue
        d = math.dist(a.xyz, b.xyz)
        if not 0.9 <= d <= 2.0:
            yield issue(
                "standard_bond_length",
                f"{r.name} {left}–{right} separation {d:.3f} Å outside 0.9–2.0 Å",
                [r.uid, a.uid, b.uid],
                "warning",
            )


def chirality(r):
    """Signed triple products in a fixed atom order for standard L residues."""
    if r.kind != "protein" or PARENTS.get(r.name, r.name) not in STANDARD_HEAVY:
        return
    centers = [("CA", "N", "C", "CB")]
    if r.name == "THR":
        centers.append(("CB", "CA", "OG1", "CG2"))
    if r.name == "ILE":
        centers.append(("CB", "CA", "CG1", "CG2"))
    for order in centers:
        if not set(order) <= r.by_name.keys():
            continue
        sites = [r.by_name[key] for key in order]
        if len({a.alt for a in sites if a.alt}) > 1:
            continue
        center, *others = [gemmi.Position(*a.xyz) for a in sites]
        a, b, c = [v - center for v in others]
        volume = a.dot(b.cross(c))
        if volume <= 0:
            yield issue(
                "chirality_outlier",
                f"{r.name} {order[0]} has inverted or planar geometry",
                [r.uid, *(a.uid for a in sites)],
                "warning",
            )


def missing_atoms(model: Model):
    for r in model.residues:
        parent = PARENTS.get(r.name, r.name)
        if (
            r.kind == "protein"
            and parent in STANDARD_HEAVY
            and (missing := STANDARD_HEAVY[parent] - r.by_name.keys())
        ):
            yield r, sorted(missing)


def _exclusive_positions(model):
    """These inspection rows represent alternatives, never two adjacent residues."""
    return {
        uid: i
        for i, finding in enumerate(model.issues)
        if finding["code"] == "polymer_variant"
        for uid in finding["ids"]
    }


def chain_issues(model: Model):
    yield from polymer.sequence_findings(polymer.context(model))
    variants = _exclusive_positions(model)
    chains = defaultdict(list)
    for r in model.residues:
        if r.polymer:
            chains[r.chain, r.label_chain].append(r)
    for rs in chains.values():
        for left, right in itertools.pairwise(rs):
            if left.uid in variants and variants[left.uid] == variants.get(right.uid):
                continue
            if left.kind != "protein" or right.kind != "protein":
                continue
            c, n = left.by_name.get("C"), right.by_name.get("N")
            if c and n:
                separation = math.dist(c.xyz, n.xyz)
                if separation > 1.8:
                    yield issue(
                        "chain_break",
                        f"Long peptide C–N separation {separation:.3f} Å",
                        [left.uid, right.uid],
                        "warning",
                    )
                elif separation < 1.0:
                    yield issue(
                        "peptide_compression",
                        f"Short peptide C–N separation {separation:.3f} Å",
                        [left.uid, right.uid],
                        "warning",
                    )


def sulfur_links(model: Model, *, assign=False):
    """Check declared pairs and unique 1.8–2.3 Å candidates using MD's detection interval."""
    sulfur = {
        r.by_name["SG"].uid: r
        for r in model.residues
        if r.name in {"CYS", "CYM", "CYX"} and "SG" in r.by_name
    }
    partners = defaultdict(set)
    observed = set()
    for e in model.links:
        if e.kind == "disulf" or (e.a in sulfur and e.b in sulfur):
            if e.order not in (None, 1) or frozenset((e.a, e.b)) in observed:
                yield issue(
                    "duplicate_disulfide", "Duplicate or higher-order sulfur bridge", [e.a, e.b]
                )
                continue
            if e.a not in sulfur or e.b not in sulfur:
                yield issue("invalid_disulfide", "Unrecognized disulfide endpoint", [e.a, e.b])
                continue
            partners[e.a].add(e.b)
            partners[e.b].add(e.a)
            observed.add(frozenset((e.a, e.b)))
    atoms = model.atoms
    for i, a in enumerate(sulfur):
        for b in list(sulfur)[i + 1 :]:
            if 1.8 <= math.dist(atoms[a].xyz, atoms[b].xyz) <= 2.3:
                partners[a].add(b)
                partners[b].add(a)
    for a, neighbors in partners.items():
        if len(neighbors) != 1:
            yield issue(
                "ambiguous_disulfide",
                "Multiple plausible cysteine partners",
                [a, *sorted(neighbors)],
            )
            continue
        b = next(iter(neighbors))
        if a > b or len(partners[b]) != 1:
            continue
        if not 1.7 <= math.dist(atoms[a].xyz, atoms[b].xyz) <= 2.5:
            yield issue(
                "disulfide_distance", "Recorded disulfide outside MD validation interval", [a, b]
            )
        if any(r.name == "CYM" or "HG" in r.by_name for r in (sulfur[a], sulfur[b])):
            yield issue(
                "disulfide_state", "Disulfide conflicts with observed thiol or thiolate", [a, b]
            )
        if frozenset((a, b)) not in observed:
            if assign:
                model.links.append(Link(a=a, b=b, kind="disulf", source="geometry"))
                model.history.append(
                    {
                        "operation": "infer_disulfide",
                        "atoms": [a, b],
                        "distance_angstrom": math.dist(atoms[a].xyz, atoms[b].xyz),
                    }
                )
            else:
                yield issue("disulfide_candidate", "Geometry suggests a disulfide", [a, b], "info")


OVERLAP_RADIUS = 2.0


def gross_overlap(a, b, distance: float) -> bool:
    """Nonbonded heavy-atom screen shared by review and reconstruction."""
    if a.metal or b.metal or a.hydrogen or b.hydrogen:
        return False
    radii = gemmi.Element(a.element).vdw_r + gemmi.Element(b.element).vdw_r
    return distance <= OVERLAP_RADIUS and distance < 0.55 * radii


def structural_issues(model: Model):
    yield from experimental.findings(model)
    yield from model.issues
    for event in model.history:
        if event["operation"] != "md/minimize":
            continue
        for flag in event.get("quality_review", []):
            ids = sorted({uid for row in flag.get("worst_contacts", []) for uid in row["sites"]})
            yield {
                **issue(
                    "reviewed_md_flag",
                    f"MD {flag['code']} at refinement, observed {flag['observed']} "
                    f"(threshold {flag['threshold']}). Review rationale: {flag['rationale']}",
                    ids,
                    "warning",
                ),
                "job_id": event["job_id"],
                "evidence": flag,
            }
    yield from chain_issues(model)
    yield from sulfur_links(model)
    for r, names in missing_atoms(model):
        yield issue("missing_heavy_atoms", f"{r.name} lacks {', '.join(names)}", [r.uid], "warning")
    grid = Grid(model)
    bonds = {frozenset((e.a, e.b)) for e in model.links}
    peptides = set()
    previous = {}
    for r in model.residues:
        if not r.polymer:
            continue
        key = (r.chain, r.label_chain)
        left = previous.get(key)
        previous[key] = r
        if not left or left.kind != "protein" or r.kind != "protein":
            continue
        if left.label_seq and r.label_seq and int(r.label_seq) != int(left.label_seq) + 1:
            continue
        if "C" in left.by_name and "N" in r.by_name:
            peptides.add(frozenset((left.by_name["C"].uid, r.by_name["N"].uid)))
    variants = _exclusive_positions(model)
    unresolved = {
        r.uid for r in model.residues if len(r.alternatives) > 1 and not isotopes.exchange_pairs(r)
    }
    for r in model.residues:
        yield from chirality(r)
        yield from residue_geometry(r)
        if r.kind in {"modified", "polymer"}:
            yield issue(
                "nonstandard_polymer",
                f"Preserved {r.name}. Check templates before simulation.",
                [r.uid],
                "warning",
            )
        if r.kind == "water" and (
            len([a for a in r.sites if not a.hydrogen]) != 1
            or not any(a.element == "O" for a in r.sites)
        ):
            yield issue("water_identity", "Check the water atom inventory", [r.uid])
        for a in r.sites:
            if a.occupancy == 0:
                yield issue(
                    "zero_occupancy",
                    "Zero occupancy. Preserve the site as a provisional coordinate.",
                    [a.uid],
                    "warning",
                )
            elif a.occupancy is not None and not 0 < a.occupancy <= 1.0:
                yield issue("occupancy", "Check occupancy outside (0,1]", [a.uid], "warning")
            if a.element == "X":
                yield issue("element_unknown", "Unknown element", [a.uid], "warning")
            if a.hydrogen:
                continue
            # Gross overlaps only. Do not report this as a calibrated clashscore.
            for other, b, d in grid.near(a, OVERLAP_RADIUS):
                if a.uid >= b.uid or r is other:
                    continue
                if r.uid in variants and variants[r.uid] == variants.get(other.uid):
                    continue
                differing = bool(a.alt and b.alt and a.alt != b.alt)
                if differing and (r.uid in unresolved or other.uid in unresolved):
                    continue
                if frozenset((a.uid, b.uid)) in bonds:
                    continue
                if frozenset((a.uid, b.uid)) in peptides and 1.0 <= d <= 1.8:
                    continue
                if gross_overlap(a, b, d):
                    if differing:
                        yield issue(
                            "altloc_overlap",
                            f"Selected alternative conformations overlap at {d:.3f} Å",
                            [r.uid, other.uid, a.uid, b.uid],
                        )
                    else:
                        yield issue(
                            "heavy_overlap",
                            f"Close heavy-atom contact {d:.3f} Å",
                            [a.uid, b.uid],
                            "warning",
                        )


def inventory(model: Model) -> dict:
    return {
        "model_number": model.model_number,
        "assembly": model.assembly,
        "atoms": len(model.atoms),
        "residues": len(model.residues),
        "polymer_chains": sorted({r.chain for r in model.residues if r.polymer}),
        "counts": dict(Counter(r.kind for r in model.residues)),
        "components": dict(Counter(r.name for r in model.residues)),
        "links": dict(Counter(e.kind for e in model.links)),
        "origins": dict(Counter(a.origin for a in model.atoms.values())),
    }


STRUCTURAL_RISKS = frozenset(
    {
        "chain_break",
        "peptide_compression",
        "sequence_gap",
        "ambiguous_sequence",
        "unresolved_sequence_annotation",
        "missing_heavy_atoms",
        "nonstandard_polymer",
        "element_unknown",
        "chirality_outlier",
        "standard_atom_element",
        "standard_bond_length",
        "heavy_overlap",
        "zero_occupancy",
        "occupancy",
    }
)


def validation(
    model: Model, *, graph: bool = False, ligand: str | None = None, states_verified: bool = False
) -> dict:
    issues = list(structural_issues(model))
    blocked = any(i["severity"] in {"review", "error"} for i in issues)
    risks = [i["code"] for i in issues if i["code"] in STRUCTURAL_RISKS]
    reasons = sorted(set(risks))
    if not states_verified:
        reasons.append("No verified MD state/link pair for this projection")
    if ligand and not graph:
        reasons.append("Reference ligand graph unavailable")
    if any(a.metal for a in model.atoms.values()):
        reasons.append("Verify metal-site chemistry and parameters")
    isotope_evidence = isotopes.summary(model)
    if isotope_evidence:
        reasons.append("Isotope observations require an explicit simulation representation")
    cofactors = model.metadata.get("cofactors", {})
    unassigned = [
        r.uid
        for r in model.residues
        if r.kind == "component" and r.uid != ligand and r.uid not in cofactors
    ]
    if any(c["sdf_only_hydrogens"] for c in cofactors.values()):
        reasons.append("Verify cofactor hydrogen coverage before parameterization")
    if unassigned:
        reasons.append("Additional components lack a reviewed graph: " + ", ".join(unassigned))
    return {
        "schema_version": 1,
        "inventory": inventory(model),
        **({"isotopes": isotope_evidence} if isotope_evidence else {}),
        **(
            {"cofactors": cofactors, "unassigned_components": unassigned}
            if cofactors or unassigned
            else {}
        ),
        "issues": issues,
        "experimental_evidence": experimental.summary(model),
        "model_confidence": model.metadata.get("prediction"),
        "polymer_context": polymer.context(model, ligand),
        "metal_environments": coordination(model),
        "readiness": {
            "experimental": {
                "status": "inapplicable" if model.source_kind != "experimental" else "untested",
                "scope": "Source evidence only. Prepared coordinates have not been fitted to density.",
            },
            "structural": {
                "status": "blocked" if blocked or risks else "passed",
                "scope": "inventory, chain continuity, mapped links and gross overlaps",
            },
            "chemical": {
                "status": "blocked" if blocked or (ligand and not graph) else "untested",
                "authoritative_ligand": graph,
                "md_state_pair_verified": states_verified,
            },
            "md": {
                "status": "blocked" if reasons else "untested",
                "reasons": reasons,
                "requires": "physical system construction",
            },
            "docking": {
                "status": "untested",
                "requires": "engine-specific effective receptor comparison",
            },
            "fep": {"status": "untested", "requires": "endpoint and network checks"},
        },
    }
