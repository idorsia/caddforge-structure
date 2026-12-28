"""Compare the Gemmi packing index with explicit expansions and a Cartesian KD-tree."""

from __future__ import annotations

import argparse
from itertools import product
from pathlib import Path
from time import monotonic

import gemmi
import numpy as np
import scipy
from caddforge.core.filesystem import atomic_write_json
from scipy.spatial import cKDTree

from cadd_structure.preparation.crystal import Packing
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired

RADIUS = 3.5


def expanded(packing, sites):
    """Apply each space-group operation then enumerate all potentially overlapping cells."""
    cell = packing.cell
    xyz = np.asarray([a.xyz for a in sites])
    # Compare in Cartesian space. The columns of the inverse basis bound
    # the projection of a search sphere along each fractional coordinate.
    basis = np.asarray(cell.orth.mat.tolist()).T
    inverse = np.linalg.inv(basis)
    frac = xyz @ inverse
    margin = np.linalg.norm(inverse, axis=0) * (RADIUS + 1e-8)
    tree = cKDTree(xyz)
    for op in packing.group.operations():
        transformed = (frac @ np.asarray(op.rot).T + np.asarray(op.tran)) / op.DEN
        first = np.ceil(frac.min(0) - transformed.max(0) - margin).astype(int)
        last = np.floor(frac.max(0) - transformed.min(0) + margin).astype(int)
        boxes = [range(i, j + 1) for i, j in zip(first, last, strict=True)]
        for shift in product(*boxes):
            if shift == (0, 0, 0) and op.triplet() == "x,y,z":
                continue
            coords = (transformed + shift) @ basis
            nearby = tree.sparse_distance_matrix(cKDTree(coords), RADIUS + 1e-8, output_type="dict")
            for (i, j), distance in nearby.items():
                yield (sites[i].uid, sites[j].uid, op.triplet(), shift), distance


def check(path, expected):
    start = monotonic()
    model = load_model(path, expected=expected, inventory=True)
    try:
        packing = Packing(path, model, RADIUS)
    except ReviewRequired as exc:
        return {
            "source_sha256": model.source_sha256,
            "status": "review_required",
            "reason": str(exc),
        }
    sites = [a for a in model.atoms.values() if not a.hydrogen and a.occupancy != 0]
    observed = {}
    parents = model.parents
    for a in sites:
        for mate in packing.mates(a):
            key = (a.uid, mate["atom"], mate["operator"], tuple(mate["shift"]))
            if key in observed:
                raise ValueError(f"Repeated image for {key}")
            observed[key] = mate["distance_angstrom"]
    search_s = monotonic() - start
    reference = dict(expanded(packing, sites))
    if observed.keys() != reference.keys():
        raise ValueError(
            f"Disagreement on {path.name} for {next(iter(observed.keys() ^ reference.keys()))}"
        )
    error = max((abs(observed[k] - v) for k, v in reference.items()), default=0.0)
    if not np.isfinite(error) or error > 1e-6:
        raise ValueError(f"Packing distance disagreement of {error} Å on {path.name}")
    return {
        "source_sha256": model.source_sha256,
        "status": "matched",
        "group": packing.group.xhm(),
        "targets": len(sites),
        "directed_contacts": len(observed),
        "water_targets": sum(parents[k[0]].kind == "water" for k in observed),
        "own_images": sum(k[0] == k[1] for k in observed),
        "max_difference_angstrom": error,
        "load_and_search_seconds": search_s,
        "reference_seconds": monotonic() - start - search_s,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if args.report.exists():
        parser.error("Use a new report path")
    items = read_json(Path(__file__).with_name("pilot.json"))
    report = {
        "radius_angstrom": RADIUS,
        "gemmi": gemmi.__version__,
        "scipy": scipy.__version__,
        "numpy": np.__version__,
        "entries": {},
    }
    for item in items:
        entry = item["pdb"]
        report["entries"][entry] = check(args.fixtures / (entry + ".cif.gz"), item["sha256"])
        result = report["entries"][entry]
        print(entry, result.get("directed_contacts", result.get("reason")), flush=True)
    atomic_write_json(args.report, report)


if __name__ == "__main__":
    main()
