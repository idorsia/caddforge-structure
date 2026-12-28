"""Positive witnesses for geometric access from a water surface to bulk.

Optional independent check on one verified revision. Each witness is a
contact point, zero or more straight segments and a final ray to infinity.
The moving object is a second probe. The oxygen being inspected stays fixed.
"""

from __future__ import annotations

import heapq
import math
from itertools import product

import gemmi

from . import waters
from .runtime import ReviewRequired

LIMIT = 8192
OFFSETS = [p for p in product((-1, 0, 1), repeat=3) if any(p)]
SCOPE = (
    "One static configuration. A sampled path allows a second probe to approach "
    "the oxygen. A negative search cannot establish enclosure. No exchange, energy "
    "or retention prediction."
)


def distances2(starts, steps, centers, *, ray=False):
    """Squared closest distances from every segment or ray to each center."""
    import numpy as np

    delta = centers[None, :, :] - starts[:, None, :]
    squared = np.einsum("ij,ij->i", steps, steps)[:, None]
    projection = np.einsum("ijk,ik->ij", delta, steps)
    t = np.divide(projection, squared, out=np.zeros_like(projection), where=squared > 0)
    np.maximum(t, 0, out=t)
    if not ray:
        np.minimum(t, 1, out=t)
    delta -= t[:, :, None] * steps[:, None, :]
    return np.einsum("ijk,ijk->ij", delta, delta)


class _Lattice:
    """Classify nearby lattice vertices once and screen the edges between them.

    If a segment of length L crosses a sphere of radius R, at least one
    endpoint lies within sqrt(R² + L²/4) of the center. For an interior
    closest point this follows from the shorter half of the segment. Cache
    only that narrow band of possible collisions at each accessible vertex.
    """

    WIDTH = 5

    def __init__(self, search, origin):
        import numpy as np

        self.search = search
        self.origin = origin
        self.vertices = {}
        self.tile = np.array(list(product(range(self.WIDTH), repeat=3)))
        self.padding2 = search.edge**2 / 4 + 1e-8
        self.reach = math.sqrt(search.radii.max(initial=search.radius) ** 2 + self.padding2)

    def _fill(self, node):
        import numpy as np
        from scipy.spatial.distance import cdist

        s = self.search
        corner = (np.asarray(node) // self.WIDTH) * self.WIDTH
        indices = self.tile + corner
        points = self.origin + s.spacing * indices
        half_width = (self.WIDTH - 1) * s.edge / 2
        ids = s.tree.query_ball_point(points[len(points) // 2], half_width + self.reach + 1e-8)
        blocked = np.zeros(len(points), dtype=bool)
        band = {}
        # Bound temporary arrays even for many coincident atoms.
        for start in range(0, max(1, len(ids)), 256):
            group = ids[start : start + 256]
            centers = s.env.xyz[group]
            cutoff = s.env.r2[group] + 1e-10
            if start == 0:
                centers = np.vstack((centers, self.origin))
                cutoff = np.append(cutoff, s.radius**2 - 1e-10)
            gap2 = cdist(points, centers, "sqeuclidean") - cutoff
            blocked |= (gap2 <= 0).any(axis=1)
            ii, jj = np.nonzero((gap2 <= self.padding2) & ~blocked[:, None])
            for i, j in zip(ii.tolist(), jj.tolist(), strict=True):
                band.setdefault(i, []).append((*centers[j].tolist(), float(cutoff[j])))
        for i, index in enumerate(indices.tolist()):
            self.vertices[tuple(index)] = None if blocked[i] else tuple(band.get(i, ()))

    def neighbors(self, node):
        if node not in self.vertices:
            self._fill(node)
        return self.vertices[node]

    def clear(self, here, there, step):
        first, second = self.neighbors(here), self.neighbors(there)
        if first is None or second is None:
            return False
        if not (first or second):
            return True
        x, y, z = (
            base + k * self.search.spacing
            for base, k in zip(self.origin.tolist(), here, strict=True)
        )
        a, b, c = (k * self.search.spacing for k in step)
        length2 = a * a + b * b + c * c
        for dx, dy, dz, r2 in first + second:
            u, v, w = dx - x, dy - y, dz - z
            t = (u * a + v * b + w * c) / length2
            if 0 < t < 1 and (u - t * a) ** 2 + (v - t * b) ** 2 + (w - t * c) ** 2 <= r2:
                return False
        return True


class Search:
    def __init__(self, environment, spacing):
        import numpy as np
        from scipy.spatial import cKDTree

        self.env = environment
        self.spacing = spacing
        self.tree = cKDTree(environment.xyz)
        self.radii = np.sqrt(environment.r2)
        self.radius = gemmi.Element("O").vdw_r + environment.probe
        self.edge = spacing * math.sqrt(3)
        self.bound = self.edge + self.radii.max(initial=0) + 1e-8
        self.lo = (environment.xyz - self.radii[:, None]).min(axis=0, initial=np.inf)
        self.hi = (environment.xyz + self.radii[:, None]).max(axis=0, initial=-np.inf)

    def _open(self, origin, starts, ends, neighbors):
        """The spatial index only prunes remote centers. Check the entire edge."""

        steps = ends - starts
        # Tangency is allowed at the target oxygen. Keep every other sphere clear.
        ok = distances2(starts, steps, origin[None, :])[:, 0] >= self.radius**2 - 1e-10
        block = max(1, 65536 // len(starts))
        for i in range(0, len(neighbors), block):
            active = neighbors[i : i + block]
            d2 = distances2(starts, steps, self.env.xyz[active])
            ok &= (d2 > self.env.r2[active] + 1e-10).all(axis=1)
            if not ok.any():
                break
        return ok

    def _entries(self, origin):
        """Connect sampled contacts to corners of their enclosing grid cells."""
        import numpy as np

        contacts = origin + self.radius * self.env.rays
        neighbors = self.tree.query_ball_point(origin, self.radius + self.bound)
        exposed = contacts[self._open(origin, contacts, contacts, neighbors)]
        if not len(exposed):
            return 0, {}
        # A contact can start only outwards, including departure along a tangent.
        corners = np.asarray(list(product((0, 1), repeat=3)))
        base = np.floor((exposed - origin) / self.spacing).astype(int)
        indices = (base[:, None, :] + corners).reshape(-1, 3)
        starts = np.repeat(exposed, len(corners), axis=0)
        ends = origin + self.spacing * indices
        ok = np.einsum("ij,ij->i", starts - origin, ends - starts) >= 0
        ok &= self._open(origin, starts, ends, neighbors)
        entries = {}
        for idx, start in zip(indices[ok], starts[ok], strict=True):
            entries.setdefault(tuple(idx.tolist()), start)
        return len(exposed), entries

    def _witness(self, origin, points, direction):
        """Recheck each segment and the unbounded final ray, including the target."""
        import numpy as np

        if not math.isclose(math.dist(points[0], origin), self.radius, abs_tol=1e-8):
            raise ValueError("Invalid oxygen contact")
        best, atom = math.inf, None
        for i, point in enumerate(points):
            ray = i == len(points) - 1
            step = direction if ray else points[i + 1] - point
            start, vector = point[None, :], step[None, :]
            target = distances2(start, vector, origin[None, :], ray=ray)[0, 0]
            if target < self.radius**2 - 1e-10:
                raise ValueError("Path crosses the target oxygen")
            if not len(self.radii):
                continue
            # For a segment, one center at the start provides an upper bound
            # on the nearest sphere gap. A ray must consider the whole model.
            if ray:
                ids = np.arange(len(self.radii))
            else:
                distance, _ = self.tree.query(point)
                ids = np.asarray(self.tree.query_ball_point(point, distance + self.bound))
            gaps = (
                np.sqrt(distances2(start, vector, self.env.xyz[ids], ray=ray)[0]) - self.radii[ids]
            )
            nearest = gaps.argmin()
            if gaps[nearest] <= 0:
                raise ValueError("Probe path intersects a nonwater site")
            if gaps[nearest] < best:
                best, atom = float(gaps[nearest]), self.env.site_ids[ids[nearest]]
        return {
            "points_angstrom": [p.tolist() for p in points],
            "outgoing_unit_vector": direction.tolist(),
            "minimum_nonwater_gap_angstrom": best if atom else None,
            "limiting_atom": atom,
        }

    def measure(self, oxygen, *, limit=LIMIT):
        import numpy as np

        origin = np.asarray(oxygen.xyz, dtype=float)
        direct = self.env.measure(oxygen)
        row = {"oxygen_id": oxygen.uid, "xyz_angstrom": oxygen.xyz, "expanded_nodes": 0}
        if direct["status"] == "unknown_radius":
            return {**row, "status": "unknown_radius"}
        row["direct_rays"] = direct["clear_paths"]
        if direct["status"] == "direct":
            direction = np.asarray(direct["example_unit_vector"])
            points = [origin + self.radius * direction]
            return {**row, "status": "direct", **self._witness(origin, points, direction)}

        count, entries = self._entries(origin)
        row["sampled_contacts"] = count
        if not count:
            return {**row, "status": "no_sampled_contact"}

        # Crossing any face permits continuing outwards along its normal.
        lo = np.minimum(self.lo, origin - self.radius)
        hi = np.maximum(self.hi, origin + self.radius)
        grid = _Lattice(self, origin)
        ox, oy, oz = origin.tolist()
        lx, ly, lz = lo.tolist()
        hx, hy, hz = hi.tolist()
        queue, parents = [], {}

        def add(node, parent):
            x = ox + self.spacing * node[0]
            y = oy + self.spacing * node[1]
            z = oz + self.spacing * node[2]
            margin = min(x - lx, y - ly, z - lz, hx - x, hy - y, hz - z)
            # Best-first only. No shortest or widest path claim.
            heapq.heappush(queue, (margin, node))
            parents[node] = parent

        for node in entries:
            add(node, None)
        while queue and row["expanded_nodes"] < limit:
            margin, node = heapq.heappop(queue)
            row["expanded_nodes"] += 1
            if margin < -1e-8:
                here = origin + self.spacing * np.asarray(node)
                face = np.argmin(np.concatenate((here - lo, hi - here)))
                direction = np.eye(3)[face % 3] * (-1 if face < 3 else 1)
                points = [here]
                while parents[node] is not None:
                    node = parents[node]
                    points.append(origin + self.spacing * np.asarray(node))
                points.append(entries[node])
                return {
                    **row,
                    "status": "grid_path",
                    **self._witness(origin, points[::-1], direction),
                }
            x, y, z = node
            for step in OFFSETS:
                neighbor = (x + step[0], y + step[1], z + step[2])
                if neighbor not in parents and grid.clear(node, neighbor, step):
                    add(neighbor, node)
        return {**row, "status": "search_limit" if queue else "no_sampled_path"}


def evaluate(model, ids, spacing):
    residues = model.by_id
    invalid = [uid for uid in ids if uid not in residues or residues[uid].kind != "water"]
    if invalid:
        raise ReviewRequired("Select retained water IDs in this revision: " + ", ".join(invalid))
    try:
        import numpy
        import scipy

        search = Search(waters.DirectAccess(model), spacing)
    except ImportError as exc:
        raise RuntimeError("Install the comparison extra for solvent probe paths") from exc
    unresolved = waters.unresolved_sites(model)
    results = {}
    for uid in ids:
        if uid in unresolved:
            results[uid] = {"status": "ambiguous_site"}
            continue
        oxygen = next(a for a in residues[uid].sites if a.element == "O")
        results[uid] = search.measure(oxygen)
    return {
        "version": 1,
        "scope": SCOPE,
        "software": {
            "numpy": numpy.__version__,
            "scipy": scipy.__version__,
            "gemmi": gemmi.__version__,
        },
        "probe_radius_angstrom": search.env.probe,
        "contact_radius_angstrom": search.radius,
        "radii": waters.RULES["sasa"]["radii"],
        "occluders": "All selected nonwater heavy sites. No added crystal mates, hydrogens or neighboring waters.",
        "sampling": waters.RULES["direct_access"]["sampling"],
        "directions": len(search.env.rays),
        "mesh": "Cartesian, oxygen-centered, 26 neighbors. Check entire segments and final ray.",
        "spacing_angstrom": spacing,
        "node_limit_per_water": LIMIT,
        "waters": results,
    }


def display(report, views):
    rows = report["waters"]
    keys = (
        "status",
        "oxygen_id",
        "direct_rays",
        "expanded_nodes",
        "limiting_atom",
    )
    views.table(
        "probe_paths",
        ("water", *keys, "minimum_nonwater_gap_angstrom"),
        (
            (uid, *(row.get(key) for key in keys), f"{gap:.5g}" if gap is not None else None)
            for uid, row in rows.items()
            for gap in [row.get("minimum_nonwater_gap_angstrom")]
        ),
        numeric=("direct_rays", "expanded_nodes", "minimum_nonwater_gap_angstrom"),
        warning=report["scope"],
        label="Water access to bulk solvent",
    )
    if any("points_angstrom" in r for r in rows.values()):
        views.table(
            "probe_positions",
            ("water", "point", "x", "y", "z", "outgoing_unit_vector"),
            (
                (
                    uid,
                    i,
                    *(round(x, 4) or 0.0 for x in xyz),
                    [round(v, 6) or 0.0 for v in row["outgoing_unit_vector"]]
                    if i == len(row["points_angstrom"])
                    else None,
                )
                for uid, row in rows.items()
                for i, xyz in enumerate(row.get("points_angstrom", ()), 1)
            ),
            numeric=("point", "x", "y", "z"),
            label="Probe positions",
            warning="Probe centers in Å. Continue along the final unit vector to bulk. Use validation.json for unrounded paths.",
        )
