"""Static protein alignment with explicit instance pairing and cautious water matching."""

from __future__ import annotations

import math
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import is_zipfile

import gemmi
from caddforge.core.filesystem import file_sha256

from .config import PREDICTION_INPUTS, AlignConfig, InspectConfig, Selection
from .formats import mmcif
from .model import PARENTS, Model
from .runtime import Output, ReviewRequired, StructureWorkflow, input_digests
from .views import alignment_views
from .waters import Grid


def _input(config: AlignConfig, out: Output, *, reference=False):
    from .operations import _load
    from .poses import resolve

    prefix = "reference_" if reference else ""
    path = config.reference_path if reference else config.input_path
    choice = getattr(config, prefix + "selection")
    record = config.reference_record if reference else config.source_record
    evidence = {name: getattr(config, prefix + name) for name in PREDICTION_INPUTS}
    if is_zipfile(path):
        from .integrity import verify
        from .package import unpack

        if choice != Selection() or record or any(evidence.values()):
            raise ValueError(
                "A prepared package already has a reviewed selection and source evidence"
            )
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            return verify(unpack(path, Path(tmp) / "package"))[0]
    inspection = InspectConfig(
        input_path=path,
        selection=choice,
        source_record=record,
        source_kind=config.reference_kind if reference else config.source_kind,
        **evidence,
    )
    return _load(resolve(inspection))[0]


def _chain(model: Model, chain: str):
    values = [r for r in model.residues if r.chain == chain and r.kind in {"protein", "modified"}]
    if not values:
        raise ReviewRequired(f"No protein residues in chain instance {chain}")
    return values


def _pairs(first, second):
    names = lambda chain: [PARENTS.get(r.name, r.name) for r in chain]
    alignment = gemmi.align_string_sequences(names(first), names(second), [])
    a = alignment.add_gaps("X" * len(first), 1)
    b = alignment.add_gaps("X" * len(second), 2)
    left, right = iter(first), iter(second)
    pairs = []
    for ca, cb in zip(a, b, strict=True):
        r1 = next(left) if ca != "-" else None
        r2 = next(right) if cb != "-" else None
        if not r1 or not r2:
            continue
        i, j = r1.by_name.get("CA"), r2.by_name.get("CA")
        if i and j and i.element == j.element == "C" and i.occupancy != 0 and j.occupancy != 0:
            pairs.append((r1, r2, i, j))
    return pairs, alignment.cigar_str()


def _noncollinear(sites):
    if len(sites) < 3:
        return False
    origin = sites[0]
    longest = max(sites, key=lambda v: math.dist(origin, v))
    u = [a - b for a, b in zip(longest, origin)]
    for point in sites:
        v = [a - b for a, b in zip(point, origin)]
        area2 = sum((u[i] * v[j] - u[j] * v[i]) ** 2 for i, j in ((0, 1), (1, 2), (2, 0)))
        if area2 > 1e-8:
            return True
    return False


def match_chains(moving: Model, reference: Model, chain_pairs, minimum_identity, minimum_coverage):
    correspondences = []
    chains = []
    for source, target in sorted(chain_pairs.items()):
        left = _chain(moving, source)
        right = _chain(reference, target)
        pairs, cigar = _pairs(left, right)
        matched = sum(
            PARENTS.get(a.name, a.name) == PARENTS.get(b.name, b.name) for a, b, _, _ in pairs
        )
        identity = matched / len(pairs) if pairs else 0.0
        coverage = len(pairs) / max(len(left), len(right))
        if not pairs or identity < minimum_identity or coverage < minimum_coverage:
            raise ReviewRequired(
                f"Insufficient aligned CA identity or coverage for {source} to {target}"
            )
        chains.append(
            {
                "moving": source,
                "reference": target,
                "identity": identity,
                "coverage": coverage,
                "cigar": cigar,
                "matched_sites": len(pairs),
            }
        )
        correspondences.extend(pairs)
    return correspondences, chains


def superpose(moving: Model, a, b):
    """Apply one proper rigid transform to every site, including environment atoms."""
    if not _noncollinear(a) or not _noncollinear(b):
        raise ReviewRequired("A unique rigid transform needs three non-collinear mapped sites")
    fitted = gemmi.superpose_positions(
        [gemmi.Position(*v) for v in b], [gemmi.Position(*v) for v in a]
    )
    transform = fitted.transform
    for site in moving.atoms.values():
        site.xyz = tuple(transform.apply(gemmi.Position(*site.xyz)).tolist())
        if not all(math.isfinite(v) for v in site.xyz):
            raise ValueError("Invalid rigid transform")
    return {
        "matrix": transform.mat.tolist(),
        "translation_angstrom": transform.vec.tolist(),
        "convention": "reference = matrix @ moving + translation",
    }


def align(moving: Model, reference: Model, config: AlignConfig):
    correspondences, chains = match_chains(
        moving, reference, config.chain_pairs, config.minimum_identity, config.minimum_coverage
    )
    a = [i.xyz for _, _, i, _ in correspondences]
    b = [j.xyz for _, _, _, j in correspondences]
    transform = superpose(moving, a, b)
    sites = [
        {
            "moving_residue": r1.uid,
            "reference_residue": r2.uid,
            "moving_atom": i.uid,
            "reference_atom": j.uid,
            "moving_component": r1.name,
            "reference_component": r2.name,
            "moving_origin": i.origin,
            "reference_origin": j.origin,
            "moving_source_plddt": r1.source_plddt,
            "reference_source_plddt": r2.source_plddt,
            "distance_angstrom": math.dist(i.xyz, j.xyz),
        }
        for r1, r2, i, j in correspondences
    ]
    rmsd = math.sqrt(math.fsum(row["distance_angstrom"] ** 2 for row in sites) / len(sites))
    return {
        "schema_version": 1,
        "method": "Gemmi global polymer alignment and least-squares CA superposition",
        "moving_sha256": file_sha256(config.input_path),
        "reference_sha256": file_sha256(config.reference_path),
        "moving_kind": moving.source_kind,
        "reference_kind": reference.source_kind,
        **transform,
        "rmsd_angstrom": rmsd,
        "chains": chains,
        "site_pairs": sites,
    }


def compare_waters(moving: Model, reference: Model, cutoff: float):
    def inventory(model):
        return {
            r.uid: oxygen[0]
            for r in model.residues
            if r.kind == "water"
            and len(oxygen := [a for a in r.sites if a.element == "O" and a.occupancy != 0]) == 1
        }

    first, second = inventory(moving), inventory(reference)
    grid = Grid(reference)
    edges = []
    for uid, oxygen in first.items():
        for other, site, d in grid.near(
            oxygen.model_copy(update={"uid": "moving:" + oxygen.uid}), cutoff
        ):
            if site is second.get(other.uid):
                edges.append({"moving": uid, "reference": other.uid, "distance_angstrom": d})
    left = Counter(e["moving"] for e in edges)
    right = Counter(e["reference"] for e in edges)
    for e in edges:
        e["status"] = (
            "unique_pair" if left[e["moving"]] == right[e["reference"]] == 1 else "ambiguous"
        )
    return {
        "schema_version": 1,
        "cutoff_angstrom": cutoff,
        "candidates": edges,
        "unpaired_moving": sorted(first.keys() - left.keys()),
        "unpaired_reference": sorted(second.keys() - right.keys()),
        "experimental_pair": moving.source_kind == reference.source_kind == "experimental",
        "limitations": [
            "Pairwise oxygen proximity alone does not establish conservation or energetic importance.",
            "Zero occupancy and ambiguous oxygen inventories are excluded.",
        ],
    }


class AlignWorkflow(StructureWorkflow):
    tool_name = "align"

    def execute(self, config: AlignConfig, out: Output):
        moving = _input(config, out)
        reference = _input(config, out, reference=True)
        record = align(moving, reference, config)
        record["inputs"] = input_digests(config)
        water = compare_waters(moving, reference, config.water_cutoff_angstrom)
        out.file("aligned_mmcif", "aligned.cif").write_bytes(mmcif(moving))
        out.json("alignment", "alignment.json", record)
        out.json("water_comparison", "water_comparison.json", water)
        alignment_views(out, record, water, reference)
        out.metrics.update(
            aligned_sites=len(record["site_pairs"]),
            rmsd_angstrom=record["rmsd_angstrom"],
            unique_water_pairs=sum(r["status"] == "unique_pair" for r in water["candidates"]),
        )
