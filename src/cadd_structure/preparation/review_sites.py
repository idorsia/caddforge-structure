"""Bounded, revision-specific observations for the structural issue editor."""

from __future__ import annotations

from caddforge.core.filesystem import file_sha256

from .model import Model
from .runtime import Output
from .waters import Grid

RADIUS = 4.0
MAX_MODEL_BYTES = 32 * 1024**2
MAX_RESIDUES = 128
MAX_SITES = 3000
MAX_ENVIRONMENTS = 4096


def shell(parent, selected):
    """Filter the committed model to a worker-defined contact shell."""
    if len(selected) > MAX_RESIDUES:
        raise ValueError("Contact shell exceeds the preview budget")
    residues = [r for r in parent["residues"] if r["uid"] in selected]
    ids = {a["uid"] for r in residues for a in r["sites"]}
    if len(ids) > MAX_SITES or {r["uid"] for r in residues} != selected:
        raise ValueError("Incomplete or oversized contact preview")
    return Model.model_validate(
        {
            **parent,
            "residues": residues,
            "metadata": {},
            "history": [],
            "removed_waters": {},
            "removed_links": [],
            "links": [e for e in parent["links"] if e["a"] in ids and e["b"] in ids],
        }
    )


def index(model: Model, report: dict, out: Output):
    """Record the closest heavy-atom pair per neighbouring residue on the worker."""
    if out.paths["model"].stat().st_size > MAX_MODEL_BYTES:
        out.unavailable["site_environments"] = (
            "Use a smaller selection for local molecular previews"
        )
        return
    affected = {key for row in report["issues"] for key in row["ids"]}
    for members in report.get("review_groups", {}).values():
        affected.update(members)
    if preview := report.get("chemistry"):
        affected.update(row["site"]["uid"] for row in preview["reconstruction"])
        for graph in (preview["ligand"], *preview["cofactors"].values()):
            if graph:
                affected.update(graph["atom_map"])
    parents = {key: r.uid for key, r in model.parents.items()}
    focus = set(report["states"]) | affected | {parents[key] for key in affected if key in parents}
    for group in (report.get("prediction") or {}).get("groups", []):
        focus.add(group.get("residue"))
    targets = [
        r
        for r in model.residues
        if r.uid in focus or r.alternatives or r.kind in {"component", "modified", "ion"}
    ]
    # Ordinary sites also need inspection when identifying catalytic groups
    # or interpreting neighbours. Reserve space for issue targets on large inputs.
    ordinary = [r for r in model.residues if r.kind != "water" or r.uid in focus or r.alternatives]
    if len(ordinary) <= MAX_ENVIRONMENTS:
        targets = ordinary
    if not targets:
        return
    if len(targets) > MAX_ENVIRONMENTS:
        out.unavailable["site_environments"] = (
            "Use a smaller selection for local molecular previews"
        )
        return
    lookup = model.by_id
    grid = Grid(model, cell=RADIUS)
    available = {}
    for r in targets:
        nearest = {}
        for a in r.sites:
            if a.hydrogen:
                continue
            for neighbor, b, d in grid.near(a, RADIUS):
                if r.uid == neighbor.uid:
                    continue
                candidate = (d, a.uid, b.uid)
                if neighbor.uid not in nearest or candidate < nearest[neighbor.uid]:
                    nearest[neighbor.uid] = candidate
        size = len(r.sites) + sum(len(lookup[key].sites) for key in nearest)
        if 1 + len(nearest) > MAX_RESIDUES or size > MAX_SITES:
            continue
        available[r.uid] = [
            [other, s, t, round(distance, 4)]
            for other, (distance, s, t) in sorted(nearest.items(), key=lambda row: row[1])
        ]
    out.json(
        "site_environments",
        "site_environments.json",
        {
            "schema_version": 1,
            "inspection_sha256": file_sha256(out.paths["inspection"]),
            "model_sha256": file_sha256(out.paths["model"]),
            "review_sha256": report["review_sha256"],
            "radius_angstrom": RADIUS,
            "atom_parents": {uid: key for uid, key in parents.items() if key in available},
            "residues": available,
        },
    )
