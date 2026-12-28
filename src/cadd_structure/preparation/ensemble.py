"""Common-frame comparisons of checked Structure revisions.

All geometry is computed on copies. Every member package remains available
unchanged. The optional pose manifest is a native-frame input for MD's joint
clusterer, never an export of fitted coordinates for simulation.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from caddforge.core.reporting import report_advance, report_stage

from .alignment import _chain, match_chains, superpose
from .config import EnsembleConfig
from .formats import mmcif, project
from .integrity import verify
from .model import PARENTS, Model
from .package import unpack
from .runtime import Output, ReviewRequired, StructureWorkflow, canonical_json, digest
from .views import Views

SCOPE = (
    "Unweighted geometric comparisons after a single rigid fit per model. "
    "Dispersion describes this collection, without population or thermodynamic inference."
)


def _write_rows(path, records):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def _pose_files(model, decisions, graph, bundle, folder, member):
    if not graph:
        raise ReviewRequired("A pose manifest needs an authoritative ligand for every member")
    if member["structural_status"] != "passed":
        raise ReviewRequired("Resolve structural issues before making an MD pose manifest")
    selected = set(member["chains"])
    if selected != {r.chain for r in model.residues if r.kind == "protein"}:
        raise ReviewRequired(
            "The MD comparison uses every protein chain. Pair all of them explicitly"
        )
    # Gemmi's amino-acid table ignores some protonation aliases. Use only the
    # exact parent labels in this comparison projection and keep a full map.
    receptor = model.model_copy(deep=True)
    aliases = {}
    for r in receptor.residues:
        if r.kind != "protein":
            continue
        state = decisions[r.uid]["state"] if r.uid in decisions else r.name
        parent = PARENTS.get(r.name, r.name)
        if PARENTS.get(state, state) != parent:
            raise ReviewRequired(f"Incompatible comparison label at {r.uid}")
        if parent != state or parent != r.name:
            aliases[r.uid] = {"component": r.name, "state": state, "comparison": parent}
        r.name = parent
    projection = project(receptor, exclude={graph["residue"]})
    observed = gemmi.read_pdb_string(projection.data)
    observed.remove_alternative_conformations()
    observed.remove_hydrogens()
    observed.remove_waters()
    actual = {}
    for chain in observed[0]:
        for residue in chain:
            if not gemmi.find_tabulated_residue(residue.name).is_amino_acid():
                continue
            k = residue.seqid
            key = f"{chain.name}:{k.num}" + (":" + k.icode.strip() if k.icode.strip() else "")
            if key in actual:
                raise ReviewRequired(f"Ambiguous MD clustering projection at {key}")
            actual[key] = (residue.name, sorted((a.name, a.serial) for a in residue))
    expected = {
        projection.residues[r.uid]: (
            r.name,
            sorted((a.name, projection.serials[a.uid]) for a in r.sites if not a.hydrogen),
        )
        for r in receptor.residues
        if r.kind == "protein"
    }
    if not expected or actual != expected:
        raise ReviewRequired(
            "The projected MD clustering input does not preserve all protein sites"
        )
    (folder / "comparison.pdb").write_bytes(projection.data)
    copy_verified(bundle.paths["reference_ligand"], folder / "ligand.sdf")
    mapping = {
        "schema_version": 1,
        "aliases": aliases,
        "projection": projection.record(),
        "scope": "Comparison only. Protein parent labels ensure coverage in md/cluster-complexes. Keep the package for reviewed chemistry.",
    }
    atomic_write_json(folder / "projection.json", mapping)
    base = member["directory"]
    ligand = digest(canonical_json([graph["smiles"], graph["formal_charge"]]))
    pose = {
        "pose_id": member["name"],
        "pose_file": f"{base}/ligand.sdf",
        "source_record_index": 1,
        "receptor_file": f"{base}/comparison.pdb",
        "source": "structure/ensemble",
        "ligand_id": ligand,
        "microstate_id": member["microstate_sha256"],
        "source_kind": model.source_kind,
        "state": member["state"],
        "package_sha256": bundle.sha256,
        "receptor_sha256": digest(projection.data),
        "pose_sha256": file_sha256(folder / "ligand.sdf"),
        "projection_sha256": file_sha256(folder / "projection.json"),
    }
    # MD's default residue mapping uses projected keys; chain swaps are not
    # recoverable from a sequence-only alignment at the consumer.
    mapping_key = [
        (projection.residues[r.uid], r.name)
        for chain in member["chains"]
        for r in _chain(receptor, chain)
    ]
    return pose, digest(canonical_json(mapping_key))


def _member(config, index, folder, temporary):
    spec = config.members[index]
    package = folder / "prepared.zip"
    copy_verified(config.member_paths[index], package)
    bundle = unpack(package, temporary / "unpacked", spec.expected_sha256)
    if spec.purpose != bundle.manifest.purpose:
        raise ReviewRequired(f"Member {spec.name} has an unexpected revision purpose")
    model, _, decisions, graph, quality = verify(bundle)
    sequences = [[PARENTS.get(r.name, r.name) for r in _chain(model, c)] for c in spec.chains]
    grouping = [spec.state, spec.purpose, bundle.manifest.microstate_sha256, sequences]
    member = {
        "name": spec.name,
        "directory": f"members/{index:04d}",
        "state": spec.state,
        "purpose": spec.purpose,
        "chains": spec.chains,
        "source_kind": model.source_kind,
        "source_sha256": model.source_sha256,
        "source_entry": model.metadata.get("entry"),
        "frame": bundle.manifest.frame,
        "model_number": model.model_number,
        "assembly": model.assembly,
        "package_sha256": bundle.sha256,
        "microstate_sha256": bundle.manifest.microstate_sha256,
        "group": digest(canonical_json(grouping)),
        "waters": quality["inventory"]["counts"].get("water", 0),
        "structural_status": quality["readiness"]["structural"]["status"],
        "issues": len(quality["issues"]),
        "ligand": {k: graph[k] for k in ("residue", "smiles", "formal_charge")} if graph else None,
    }
    if config.write_pose_manifest:
        pose, key = _pose_files(model, decisions, graph, bundle, folder, member)
        member.update(pose=pose, projection_key=key)
    return member, model


def _mapping(model, reference, member, target, config):
    chain_pairs = dict(zip(member["chains"], target["chains"], strict=True))
    pairs, summary = match_chains(
        model, reference, chain_pairs, config.minimum_identity, config.minimum_coverage
    )
    member["alignment"] = summary
    return {
        b.uid: {
            "residue": a.uid,
            "atom": site.uid,
            "origin": site.origin,
            "source_plddt": a.source_plddt,
        }
        for a, b, site, _ in pairs
        if PARENTS.get(a.name, a.name) == PARENTS.get(b.name, b.name)
    }


def _common(reference, target, members, config):
    shared = set.intersection(*(set(m["mapping"]) for m in members))
    common = []
    coverage = []
    for index, chain in enumerate(target["chains"]):
        ids = [r.uid for r in _chain(reference, chain) if r.uid in shared]
        size = max(m["chain_lengths"][index] for m in members)
        if not ids or len(ids) / size < config.minimum_coverage:
            raise ReviewRequired(f"Insufficient common site coverage for reference chain {chain}")
        common.extend(ids)
        coverage.append(
            {"chain": chain, "common": len(ids), "largest": size, "coverage": len(ids) / size}
        )
    if missing := set(config.fit_residues) - shared:
        raise ReviewRequired(
            f"Requested fit residues are outside the common matching sites: {sorted(missing)}"
        )
    return common, coverage


def _rmsd(a, b):
    return math.sqrt(math.fsum(math.dist(x, y) ** 2 for x, y in zip(a, b, strict=True)) / len(a))


def _fit(model, member, reference_xyz, fit, common, path, *, fixed=False):
    atoms = model.atoms
    rows = member.pop("mapping")
    xyz = {k: atoms[rows[k]["atom"]].xyz for k in common}
    if fixed:
        # Check rank even when using the original reference coordinates.
        from .alignment import _noncollinear

        if not _noncollinear([xyz[k] for k in fit]):
            raise ReviewRequired("The reference fit requires three non-collinear sites")
        transform = {
            "matrix": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            "translation_angstrom": [0, 0, 0],
            "convention": "reference = matrix @ moving + translation",
        }
    else:
        transform = superpose(model, [xyz[k] for k in fit], [reference_xyz[k] for k in fit])
    coordinates = [atoms[rows[k]["atom"]].xyz for k in common]
    path.write_bytes(mmcif(model))
    member.update(
        transform=transform,
        aligned_sha256=file_sha256(path),
        fit_rmsd_angstrom=_rmsd(
            [atoms[rows[k]["atom"]].xyz for k in fit], [reference_xyz[k] for k in fit]
        ),
        common_rmsd_angstrom=_rmsd(coordinates, [reference_xyz[k] for k in common]),
        sites=[
            {"reference_residue": k, **rows[k], "xyz_angstrom": p}
            for k, p in zip(common, coordinates, strict=True)
        ],
    )
    return coordinates


def _summaries(common, positions):
    rows = []
    for index, uid in enumerate(common):
        points = [xyz[index] for xyz in positions.values()]
        center = [math.fsum(axis) / len(points) for axis in zip(*points, strict=True)]
        distances = [math.dist(p, center) for p in points]
        rows.append(
            {
                "reference_residue": uid,
                "centroid_angstrom": center,
                "rms_spread_angstrom": math.sqrt(
                    math.fsum(d * d for d in distances) / len(distances)
                ),
                "maximum_deviation_angstrom": max(distances),
            }
        )
    return rows


def _clusters(members, pairs, cutoff):
    """Complete linkage on fixed-frame common CA distances within each state."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.version import version

    groups = defaultdict(list)
    for m in members:
        groups[m["group"]].append(m["name"])
    distances = {
        tuple(sorted([r["first"], r["second"]])): r["rmsd_angstrom"]
        for r in pairs
        if r["same_group"]
    }

    def distance(a, b):
        return 0.0 if a == b else distances[tuple(sorted([a, b]))]

    clusters = []
    for group in sorted(groups):
        names = sorted(groups[group])
        assignments = [1]
        if len(names) > 1:
            vector = [distance(a, b) for a, b in combinations(names, 2)]
            assignments = fcluster(linkage(vector, method="complete"), cutoff, criterion="distance")
        subsets = defaultdict(list)
        for name, index in zip(names, assignments, strict=True):
            subsets[int(index)].append(name)
        for subset in subsets.values():
            maximum = max((distance(a, b) for a, b in combinations(subset, 2)), default=0.0)
            if maximum > cutoff:
                raise ValueError("Complete-linkage cluster exceeds the approved diameter")
            medoid = min(
                subset, key=lambda name: (math.fsum(distance(name, b) for b in subset), name)
            )
            clusters.append(
                {
                    "cluster": len(clusters) + 1,
                    "group": group,
                    "members": subset,
                    "maximum_rmsd_angstrom": maximum,
                    "medoid": medoid,
                }
            )
    return {
        "method": "SciPy complete linkage on common-frame CA RMSD",
        "scipy": version,
        "cutoff_angstrom": cutoff,
        "clusters": clusters,
        "group_by": [
            "declared state",
            "revision purpose",
            "reviewed microstate hash",
            "paired chain sequences",
        ],
        "representative_rule": "Minimum summed intracluster RMSD, then member name. A geometric representative alone has no quality rank.",
    }


def _views(out, report):
    views = Views(out)
    for member in report["members"]:
        views.scene(out.root / member["directory"] / "aligned.cif", member["name"])
    views.table(
        "members",
        (
            "name",
            "state",
            "purpose",
            "source_kind",
            "source_entry",
            "chains",
            "waters",
            "structural_status",
            "issues",
            "fit_A",
            "common_A",
            "microstate_sha256",
            "package_sha256",
        ),
        (
            (
                m["name"],
                m["state"],
                m["purpose"],
                m["source_kind"],
                m["source_entry"],
                ", ".join(m["chains"]),
                m["waters"],
                m["structural_status"],
                m["issues"],
                m["fit_rmsd_angstrom"],
                m["common_rmsd_angstrom"],
                m["microstate_sha256"],
                m["package_sha256"],
            )
            for m in report["members"]
        ),
        numeric={"waters", "issues", "fit_A", "common_A"},
        warning=SCOPE,
    )
    views.table(
        "pairs",
        ("first", "second", "rmsd_A", "same_group"),
        (
            (p["first"], p["second"], p["rmsd_angstrom"], str(p["same_group"]))
            for p in report["pairs"]
        ),
        numeric={"rmsd_A"},
        warning="All pairs use the same sites and reference frame. No additional pairwise fit.",
    )
    views.table(
        "dispersion",
        ("reference_residue", "in_fit", "rms_spread_A", "max_deviation_A"),
        (
            (
                r["reference_residue"],
                str(r["reference_residue"] in report["fit_residues"]),
                r["rms_spread_angstrom"],
                r["maximum_deviation_angstrom"],
            )
            for r in report["dispersion"]
        ),
        numeric={"rms_spread_A", "max_deviation_A"},
        warning=SCOPE,
    )
    if result := report["clustering"]:
        views.table(
            "clusters",
            ("cluster", "medoid", "members", "max_rmsd_A", "group"),
            (
                (
                    c["cluster"],
                    c["medoid"],
                    ", ".join(c["members"]),
                    c["maximum_rmsd_angstrom"],
                    c["group"],
                )
                for c in result["clusters"]
            ),
            numeric={"cluster", "max_rmsd_A"},
            warning=result["representative_rule"],
        )
    views.finish()


def _collect(config, out, work):
    specs = config.members
    ref_index = next(i for i, m in enumerate(specs) if m.name == config.reference)
    records = {}
    seen = set()
    reference = None
    report_stage(
        "members",
        summary="Verifying prepared packages and chemistry",
        total=len(specs),
        unit="packages",
    )
    for i in [ref_index, *(i for i in range(len(specs)) if i != ref_index)]:
        folder = out.root / "members" / f"{i:04d}"
        folder.mkdir(parents=True)
        # Keep only the reference and the current complete model in memory.
        with TemporaryDirectory(dir=work) as tmp:
            record, model = _member(config, i, folder, Path(tmp))
        if record["package_sha256"] in seen:
            raise ReviewRequired(
                "Duplicate package in this ensemble. Do not count a revision twice"
            )
        seen.add(record["package_sha256"])
        (work / f"{i}.json").write_text(model.model_dump_json())
        records[i] = record
        if i == ref_index:
            reference = model
        record["chain_lengths"] = [len(_chain(model, c)) for c in record["chains"]]
        record["mapping"] = _mapping(model, reference, record, records[ref_index], config)
        report_advance(len(records))
    members = [records[i] for i in range(len(records))]
    if config.write_pose_manifest:
        if len({(m["group"], m["projection_key"]) for m in members}) != 1:
            raise ReviewRequired(
                "MD clustering requires one state, purpose, receptor mapping and ligand microstate. Compare distinct groups without a pose manifest"
            )
        _write_rows(out.file("pose_manifest", "pose_manifest.csv"), [m["pose"] for m in members])
    common, coverage = _common(reference, records[ref_index], members, config)
    if len(common) < 3:
        raise ReviewRequired("Fewer than three common CA sites")
    fit = config.fit_residues or common
    ref = reference.by_id
    reference_xyz = {k: ref[k].by_name["CA"].xyz for k in common}
    return members, reference_xyz, common, coverage, fit


class EnsembleWorkflow(StructureWorkflow):
    tool_name = "ensemble"

    def execute(self, config: EnsembleConfig, out: Output):
        out.root.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            work = Path(tmp)
            members, reference_xyz, common, coverage, fit = _collect(config, out, work)
            positions = {}
            manifest = []
            report_stage(
                "superposition",
                summary="Fitting the shared site set in the selected frame",
                total=len(members),
                unit="members",
            )
            for i, m in enumerate(members):
                model = Model.model_validate_json((work / f"{i}.json").read_bytes())
                path = out.root / m["directory"] / "aligned.cif"
                positions[m["name"]] = _fit(
                    model, m, reference_xyz, fit, common, path, fixed=m["name"] == config.reference
                )
                manifest.append(
                    {
                        "name": m["name"],
                        "package": m["directory"] + "/prepared.zip",
                        "package_sha256": m["package_sha256"],
                        "aligned_mmcif": m["directory"] + "/aligned.cif",
                        "aligned_sha256": m["aligned_sha256"],
                    }
                )
                report_advance(i + 1)
        report_stage("comparison", summary="Measuring between-member distances and per-site spread")
        pairs = [
            {
                "first": a["name"],
                "second": b["name"],
                "rmsd_angstrom": _rmsd(positions[a["name"]], positions[b["name"]]),
                "same_group": a["group"] == b["group"],
            }
            for a, b in combinations(members, 2)
        ]
        clustering = None
        if config.cluster_cutoff_angstrom is not None:
            clustering = _clusters(members, pairs, config.cluster_cutoff_angstrom)
            out.metrics["clusters"] = len(clustering["clusters"])
        _write_rows(out.file("members_manifest", "members.csv"), manifest)
        if "pose_manifest" not in out.paths:
            out.unavailable["pose_manifest"] = "Paired complex export was not requested"
        report = {
            "schema_version": 1,
            "scope": SCOPE,
            "reference": config.reference,
            "software": {"gemmi": gemmi.__version__},
            "method": "Sequence matching and Gemmi least-squares CA fit to a fixed reference. Evaluate positions present in all members with the same parent residue and nonzero CA occupancy.",
            "minimum_identity": config.minimum_identity,
            "minimum_coverage": config.minimum_coverage,
            "coverage": coverage,
            "fit_residues": fit,
            "common_residues": common,
            "members": members,
            "pairs": pairs,
            "dispersion": _summaries(common, positions),
            "clustering": clustering,
            "members_sha256": file_sha256(out.paths["members_manifest"]),
            "pose_manifest_sha256": file_sha256(out.paths["pose_manifest"])
            if config.write_pose_manifest
            else None,
        }
        report["record_sha256"] = digest(canonical_json(report))
        out.json("ensemble_report", "ensemble.json", report)
        out.metrics.update(
            members=len(members),
            pairs=len(pairs),
            common_sites=len(common),
            groups=len({m["group"] for m in members}),
            maximum_rmsd_angstrom=max(p["rmsd_angstrom"] for p in pairs),
        )
        _views(out, report)
