"""Water evidence is descriptive and multi-label. Only explicit actions change inventory."""

from __future__ import annotations

import math
from collections import defaultdict
from itertools import product
from statistics import median

import gemmi

from . import water_geometry
from .config import WaterDecision
from .isotopes import normalized_name
from .model import Model, Residue, Site
from .runtime import ReviewRequired, canonical_json, digest

# Inclusive candidate shells for manual review. These are NOT bond or valence assignments.
METAL_SHELL = {
    "Zn": 2.7,
    "Fe": 2.8,
    "Ca": 3.1,
    "Na": 3.2,
    "K": 3.6,
    "Mg": 2.7,
    "Mn": 2.8,
    "Cu": 2.8,
    "Co": 2.8,
    "Ni": 2.8,
}
POLAR = {"N", "O", "S"}
_HISTORICAL = {
    "version": 2,
    "polar_contact_angstrom": [2.3, 3.5],
    "angle_min_degrees": 120,
    "local_b_radius_angstrom": 6.0,
    "metal_shell_angstrom": METAL_SHELL,
    "other_metal_shell_angstrom": 3.6,
    "site_distance": "Minimum oxygen to reference ligand heavy atom distance in angstroms. Descriptive only.",
    "direct_access": {
        "directions": 256,
        "sampling": "Fibonacci sphere",
        "occluders": "selected non-water heavy atoms",
        "path": "Probe centre from oxygen contact to infinity along one outward ray.",
        "limitation": "Absence of a sampled clear ray does not exclude a curved route to bulk solvent.",
    },
    "sasa": {
        "probe_angstrom": 1.4,
        "radii": "Gemmi vdw_r",
        "algorithm": "LeeRichards",
        "occluders": "non-water heavy atoms",
        "exposed_candidate": "positive oxygen area and a sampled unobstructed probe approach",
    },
}
RULES = {
    **_HISTORICAL,
    "version": 3,
    "directional_geometry": water_geometry.GEOMETRY,
    "network": "Undirected polar contacts between resolved water oxygens. Ambiguous sites stay in the inventory.",
}


class Grid:
    """Cartesian neighbor search in the selected instance frame, without crystal mates."""

    def __init__(self, model: Model, cell: float = 4):
        self.cell = cell
        self.buckets = defaultdict(list)
        for r in model.residues:
            for a in r.sites:
                if not a.hydrogen:
                    self.buckets[self.index(a.xyz)].append((r, a))

    def index(self, xyz):
        return tuple(math.floor(x / self.cell) for x in xyz)

    def near(self, site: Site, radius: float):
        n = math.ceil(radius / self.cell)
        for key in product(*(range(i - n, i + n + 1) for i in self.index(site.xyz))):
            for r, other in self.buckets.get(key, ()):
                if site.uid != other.uid and (d := math.dist(site.xyz, other.xyz)) <= radius:
                    yield r, other, d


def angle_candidates(donor: Site, residue: Residue, acceptor: Site):
    """Report compatible explicit D-H...A geometry, with source of H coordinates."""
    for h in residue.sites:
        if not h.hydrogen or any(
            a.occupancy is not None and not 0 < a.occupancy <= 1 for a in (donor, h, acceptor)
        ):
            continue
        dh, ha = math.dist(donor.xyz, h.xyz), math.dist(h.xyz, acceptor.xyz)
        if not 0.55 <= dh <= (1.5 if donor.element == "S" else 1.25) or not 0 < ha <= 2.6:
            continue
        cos = (dh**2 + ha**2 - math.dist(donor.xyz, acceptor.xyz) ** 2) / (2 * dh * ha)
        angle = math.degrees(math.acos(max(-1, min(1, cos))))
        if angle >= RULES["angle_min_degrees"]:
            yield {
                "donor": donor.uid,
                "acceptor": acceptor.uid,
                "hydrogen": h.uid,
                "angle_degrees": round(angle, 2),
                "hydrogen_origin": h.origin,
                **({"isotope": h.element, "occupancy": h.occupancy} if h.element != "H" else {}),
            }


class DirectAccess:
    """A positive result witnesses one approach to the water's accessible surface.

    All heavy occluders are tested against the entire ray. A sampled direction
    blocked further out can have positive local SASA yet no direct bulk access.
    """

    def __init__(self, model):
        import numpy as np

        count = RULES["direct_access"]["directions"]
        i = np.arange(count, dtype=float)
        z = 1 - 2 * (i + 0.5) / count
        r = np.sqrt(1 - z * z)
        angle = math.pi * (3 - math.sqrt(5)) * i
        self.rays = np.column_stack((r * np.cos(angle), r * np.sin(angle), z))
        sites = [
            a
            for residue in model.residues
            if residue.kind != "water"
            for a in residue.sites
            if not a.hydrogen
        ]
        elements = [gemmi.Element(a.element) for a in sites]
        self.site_ids = [a.uid for a in sites]
        self.valid = all(e.atomic_number and e.vdw_r > 0 for e in elements)
        self.xyz = np.asarray([a.xyz for a in sites], dtype=float).reshape(-1, 3)
        self.probe = RULES["sasa"]["probe_angstrom"]
        self.r2 = np.square([e.vdw_r + self.probe for e in elements])

    def measure(self, oxygen):
        import numpy as np

        if not self.valid:
            return {"status": "unknown_radius"}
        start = gemmi.Element(oxygen.element).vdw_r + self.probe
        v = self.xyz - oxygen.xyz
        # A ray t*u, t >= start, intersects an expanded sphere if the minimum
        # of |t*u-v|^2 - R^2 is nonpositive. The minimum is at max(start, u.v).
        q = np.einsum("ij,ij->i", v, v) - self.r2
        cutoff = np.where(q >= start**2, np.sqrt(np.maximum(q, 0)), (q + start**2) / (2 * start))
        rays = self.rays
        # Cull near occluders first and bound peak matrix memory.
        for indices in (np.flatnonzero(q < 64), np.flatnonzero(q >= 64)):
            for offset in range(0, len(indices), 256):
                active = indices[offset : offset + 256]
                projection = np.einsum("ij,kj->ik", rays, v[active])
                rays = rays[(projection < cutoff[active] - 1e-10).all(axis=1)]
                if not len(rays):
                    return {"status": "no_sampled_path", "clear_paths": 0}
        return {
            "status": "direct",
            "clear_paths": len(rays),
            "example_unit_vector": rays[0].tolist(),
        }


def unresolved_sites(model: Model, *, historical=False) -> set[str]:
    """Unresolved conformers and uncertain water identities in the selected model."""
    unresolved = {
        uid
        for issue in model.issues
        if issue["code"] in {"altloc_choice", "polymer_variant", "ambiguous_polymer_position"}
        for uid in issue["ids"]
    }
    if not historical:
        for residue in model.residues:
            if residue.kind != "water":
                continue
            heavy = [a for a in residue.sites if not a.hydrogen]
            if (
                len(heavy) != 1
                or heavy[0].element != "O"
                or not water_geometry.occupied(heavy[0])
                or any(a.charge for a in residue.sites)
                or len({normalized_name(a) for a in residue.sites if a.hydrogen}) > 2
            ):
                unresolved.add(residue.uid)
    return unresolved


def _sasa(oxygen: Site, neighbors):
    try:
        from rdkit import Chem
        from rdkit.Chem import rdFreeSASA
    except ImportError as exc:
        raise RuntimeError("Water exposure requires an RDKit build with rdFreeSASA") from exc
    sites = [oxygen] + [a for r, a, d in neighbors if r.kind != "water"]
    elements = [gemmi.Element(a.element) for a in sites]
    if any(not e.atomic_number or e.vdw_r <= 0 for e in elements):
        return {"status": "unknown_radius"}
    radii = [float(e.vdw_r) for e in elements]
    mol = Chem.RWMol()
    conf = Chem.Conformer(len(sites))
    for i, (a, e) in enumerate(zip(sites, elements)):
        mol.AddAtom(Chem.Atom(e.atomic_number))
        conf.SetAtomPosition(i, a.xyz)
    mol.AddConformer(conf)
    opts = rdFreeSASA.SASAOpts()
    opts.probeRadius = RULES["sasa"]["probe_angstrom"]
    opts.algorithm = rdFreeSASA.SASAAlgorithm.LeeRichards
    rdFreeSASA.CalcSASA(mol, radii, opts=opts)
    area = mol.GetAtomWithIdx(0).GetDoubleProp("SASA")
    if not math.isfinite(area):
        return {"status": "unknown_geometry"}
    return {
        "status": "measured",
        "oxygen_area_angstrom2": area,
        "fraction": area / (4 * math.pi * (radii[0] + opts.probeRadius) ** 2),
    }


def annotate(
    model: Model,
    ligand: str | None = None,
    exposure: bool = False,
    *,
    version: int = RULES["version"],
) -> dict:
    if type(version) is not int or version not in {2, RULES["version"]}:
        raise ValueError("Unsupported water evidence version")
    historical = version == 2
    rules = _HISTORICAL if historical else RULES
    grid = Grid(model)
    access = DirectAccess(model) if exposure else None
    residues = model.by_id
    atoms = model.atoms
    unresolved = unresolved_sites(model, historical=historical)
    ligand_atoms = [a for a in residues[ligand].sites if not a.hydrogen] if ligand else []
    declared = defaultdict(set)
    for link in model.links:
        if link.kind == "metalc":
            declared[link.a].add(link.b)
            declared[link.b].add(link.a)
    result = {}
    graph = defaultdict(set)
    for water in model.residues:
        if water.kind != "water":
            continue
        oxygens = [a for a in water.sites if a.element == "O"]
        data = {
            "id": water.uid,
            "component": water.name,
            "contacts": [],
            "labels": [],
            "protected": False,
        }
        groups = (
            model.metadata.get("experimental_evidence", {})
            .get("validation", {})
            .get("by_residue", {})
        )
        if water.uid in groups:
            data["source_validation"] = groups[water.uid]
        result[water.uid] = data
        if len(oxygens) != 1 or len([a for a in water.sites if not a.hydrogen]) != 1:
            data.update(labels=["ambiguous_identity"], protected=True)
            continue
        oxygen = oxygens[0]
        density = model.metadata.get("experimental_evidence", {}).get("density", {})
        for sample in density.get("by_residue", {}).get(water.uid, []):
            if sample["site"] == oxygen.uid:
                data["source_density"] = {
                    **sample,
                    "position_changed": list(oxygen.xyz) != sample["xyz"],
                }
        data.update(
            oxygen_id=oxygen.uid,
            xyz=oxygen.xyz,
            occupancy=oxygen.occupancy,
            b_iso=oxygen.b_iso,
            altloc=oxygen.alt,
            origin=model.source_kind,
            site_distance_angstrom=min(
                (math.dist(oxygen.xyz, a.xyz) for a in ligand_atoms), default=None
            ),
        )
        labels = set()
        if not historical and water.uid in unresolved:
            labels.add("water_identity_review")
            data["protected"] = True
        if oxygen.occupancy is not None and oxygen.occupancy < 1:
            labels.add("partial_occupancy")
        nearby = list(grid.near(oxygen, 8.0))
        local_b = []
        metals = set(declared[oxygen.uid])
        protein = set()
        ligand_contact = False
        for r, a, distance in nearby:
            if (
                r.kind in {"protein", "modified"}
                and distance <= RULES["local_b_radius_angstrom"]
                and a.b_iso is not None
                and a.occupancy != 0
                and a.origin == "source"
            ):
                local_b.append(a.b_iso)
            if a.metal and distance <= METAL_SHELL.get(
                a.element, RULES["other_metal_shell_angstrom"]
            ):
                metals.add(a.uid)
                data["contacts"].append(
                    {
                        "kind": "coordination_candidate",
                        "atom": a.uid,
                        "residue": r.uid,
                        "distance_angstrom": distance,
                    }
                )
            if a.element not in POLAR or not 2.3 <= distance <= 3.5:
                continue
            if not historical and (
                water.uid in unresolved or r.uid in unresolved or not water_geometry.occupied(a)
            ):
                data["contacts"].append(
                    {
                        "kind": "unresolved_polar_neighbor",
                        "atom": a.uid,
                        "residue": r.uid,
                        "distance_angstrom": distance,
                        "basis": "check_identity_or_occupancy",
                    }
                )
                continue
            angles = [*angle_candidates(a, r, oxygen), *angle_candidates(oxygen, water, a)]
            if not historical:
                angles = [
                    d
                    for d in angles
                    if water_geometry.compatible(
                        atoms[d["donor"]],
                        water if d["donor"] == oxygen.uid else r,
                        atoms[d["hydrogen"]],
                        atoms[d["acceptor"]],
                        r if d["donor"] == oxygen.uid else water,
                    )
                ]
            data["contacts"].append(
                {
                    "kind": "polar_candidate",
                    "atom": a.uid,
                    "residue": r.uid,
                    "distance_angstrom": distance,
                    "directional_evidence": angles,
                    "basis": "hydrogen_geometry" if angles else "heavy_atoms_only",
                }
            )
            if r.kind in {"protein", "modified"}:
                protein.add(r.uid)
            if r.uid == ligand:
                ligand_contact = True
            if r.kind == "water":
                graph[water.uid].add(r.uid)
                if not historical:
                    graph[r.uid].add(water.uid)
        if not historical:
            water_geometry.annotate_pairs(
                data, residues, atoms, ligand, model.metadata.get("cofactors", {}), labels
            )
        data.update(metals=sorted(metals), deposited_coordination=sorted(declared[oxygen.uid]))
        if metals:
            labels.add("metal_coordination" if declared[oxygen.uid] else "metal_candidate")
            data["protected"] = True
        if protein:
            labels.add("protein_contact_candidate")
        if len(protein) > 1:
            labels.add("protein_bridge_candidate")
        if len({residues[uid].chain for uid in protein}) > 1:
            labels.add("interchain_bridge_candidate")
        if protein and ligand_contact:
            labels.add("ligand_bridge_candidate")
        if local_b and model.source_kind == "experimental" and oxygen.b_iso is not None:
            base = median(local_b)
            data["local_b"] = {
                "sample_size": len(local_b),
                "median": base,
                "mad": median(abs(x - base) for x in local_b),
                "difference": oxygen.b_iso - base,
            }
        data["neighborhood"] = {
            "nonwater_heavy_atoms_within_6A": sum(
                1 for r, _, d in nearby if r.kind != "water" and d <= 6.0
            ),
            "polar_protein_residues": sorted(protein),
        }
        if access is not None:
            data["exposure"] = _sasa(oxygen, nearby)
            data["direct_access"] = access.measure(oxygen)
            if data["exposure"]["status"] == "measured":
                if data["exposure"]["oxygen_area_angstrom2"] == 0:
                    labels.add("occluded_candidate")
                elif data["direct_access"]["status"] == "direct":
                    labels.add("exposed_candidate")
                elif data["direct_access"]["status"] == "no_sampled_path":
                    labels.add("no_direct_path_candidate")
        data["labels"] = sorted(labels)
    visited = set()
    for start in sorted(graph):
        if start in visited:
            continue
        queue = [start]
        members = set()
        while queue:
            curr = queue.pop()
            if curr not in members:
                members.add(curr)
                queue.extend(graph[curr] - members)
        visited.update(members)
        for key in members:
            result[key]["network_id"] = start
            result[key]["network_size"] = len(members)
            result[key]["labels"].append("water_network_candidate")
    for event in model.history:
        if event.get("operation") == "water" and event["water_id"] in result:
            water = result[event["water_id"]]
            if event["action"] == "protect":
                water["protected"] = True
                if "user_protected" not in water["labels"]:
                    water["labels"].append("user_protected")
            if event["action"] in {"retain", "restore"}:
                water["manually_retained"] = True
    for row in result.values():
        row["evidence_sha256"] = digest(
            canonical_json(
                {
                    "rules": rules,
                    "site": row,
                    "ligand": ligand,
                    "source_sha256": model.source_sha256,
                    "assembly": model.assembly,
                    "model": model.model_number,
                }
            )
        )
    return {
        "rules": rules,
        "waters": result,
        "removed": sorted(model.removed_waters),
        "inventory": model.metadata.get("water_selection", {}),
    }


def _connections(model, removed, removed_ids, metadata, version):
    """Partition links once. Keep the pre-edit sequence even across partial restorations."""
    ranks = {a.uid: n for n, group in enumerate(removed) for a in group.sites}
    for link in model.links:
        if link.kind in {"metalc", "hydrog", "saltbr"}:
            continue
        if ranks.get(link.a) != ranks.get(link.b):
            group = removed[ranks[link.a] if link.a in ranks else ranks[link.b]]
            raise ReviewRequired(f"Cannot remove covalently linked component {group.uid}")

    def present(link):
        return link.a not in removed_ids and link.b not in removed_ids

    if version == 2:
        # Earlier archives appended detached links by removal order, then
        # appended any restored ones to the end of the active list.
        active, pending = [], []
        for link in model.links:
            (active if present(link) else pending).append(link)
        pending.sort(key=lambda e: min(ranks.get(e.a, len(removed)), ranks.get(e.b, len(removed))))
        for link in model.removed_links:
            if present(link):
                active.append(link)
        return active, [e for e in model.removed_links if not present(e)] + pending

    size = len(model.links) + len(model.removed_links)
    # Older parents lack positions. In that case preserve their replay order.
    positions = metadata.pop("removed_link_indices", range(len(model.links), size))
    if (
        len(positions) != len(model.removed_links)
        or list(positions) != sorted(set(positions))
        or any(type(i) is not int or not 0 <= i < size for i in positions)
    ):
        raise ValueError("Invalid detached link ordering")
    detached = dict(zip(positions, model.removed_links, strict=True))
    current = iter(model.links)
    active, pending, indices = [], [], []
    for index in range(size):
        edge = detached[index] if index in detached else next(current)
        if present(edge):
            active.append(edge)
        else:
            pending.append(edge)
            indices.append(index)
    if indices:
        metadata["removed_link_indices"] = indices
    return active, pending


def decide(
    model: Model,
    decisions: list[WaterDecision],
    ligand: str | None,
    exposure: bool,
    scope: str,
    *,
    version: int = RULES["version"],
) -> dict:
    """Apply a resolved batch atomically. Filters are provenance, never executable."""
    if len({d.water_id for d in decisions}) != len(decisions):
        raise ValueError("Conflicting actions on one water in the same revision")
    evidence = annotate(model, ligand, exposure, version=version)
    if not decisions:
        return evidence
    retained = {
        event["water_id"]
        for event in model.history
        if event.get("operation") == "water" and event["action"] in {"retain", "restore"}
    }
    available = model.by_id
    archived = model.removed_waters.copy()
    restored, removed, events = [], [], []
    for decision in decisions:
        uid = decision.water_id
        action = decision.action
        before = evidence["waters"].get(uid)
        if action == "restore":
            if uid not in archived:
                raise ValueError(f"No previously removed water {uid}")
            restored.append(archived.pop(uid))
        elif before is None:
            raise ValueError(f"Unknown retained water {uid}")
        elif action == "remove":
            if decision.evidence_sha256 and decision.evidence_sha256 != before["evidence_sha256"]:
                raise ReviewRequired(
                    f"Evidence changed for water {uid}. Review the current revision before removing it."
                )
            bulk = bool(decision.selection) if version == 2 else decision.selection is not None
            if bulk and (before["protected"] or uid in retained):
                raise ReviewRequired(
                    f"Bulk operation cannot remove protected or retained water {uid}"
                )
            if before["protected"] and not decision.override_protection:
                raise ReviewRequired(
                    f"Water {uid} is protected. A separate reviewed override is required."
                )
            archived[uid] = available[uid]
            removed.append(available[uid])
        events.append(
            {
                "operation": "water",
                "scope": scope,
                **decision.model_dump(),
                "evidence": before,
                "rule_version": version,
            }
        )
    residues = [r for r in model.residues if r.uid not in archived] + restored
    if restored:
        indices = {uid: i for i, uid in enumerate(model.metadata["residue_order"])}
        residues.sort(key=lambda r: indices[r.uid])
    metadata = model.metadata.copy()
    removed_ids = {a.uid for r in archived.values() for a in r.sites}
    active, pending = _connections(model, removed, removed_ids, metadata, version)
    changes = {
        "residues": residues,
        "removed_waters": archived,
        "links": active,
        "removed_links": pending,
        "metadata": metadata,
        "history": model.history + events,
    }
    candidate = model.model_copy(update=changes)
    candidate.integrity()
    after = annotate(candidate, ligand, exposure, version=version)
    for key, value in changes.items():
        setattr(model, key, value)
    return after
