"""Descriptive recurrence of experimental water sites across comparable crystals."""

from __future__ import annotations

import math
from collections import Counter, defaultdict

import gemmi
from caddforge.core.reporting import report_stage

from .alignment import _noncollinear, align, compare_waters
from .config import AlignConfig, ConservationConfig, accession
from .crystal import Packing
from .formats import mmcif
from .model import load_model
from .runtime import Output, ReviewRequired, StructureWorkflow, canonical_json, digest
from .selection import select
from .validation import chain_issues, missing_atoms
from .views import Views
from .waters import RULES, Grid, annotate

MATE_RADIUS = 3.5
LIMITS = [
    "An observation is a unique reported oxygen site in the selected crystal, not evidence of residence time or displacement free energy.",
    "A site absent from the deposited coordinates may still be occupied in the experiment.",
    "Counts exclude the reference. Entries and their reported states are not guaranteed to be statistically independent.",
    "Only comparable local contexts are counted. Alternate choices, water labelling, refinement and detection limits affect every result.",
]


def _back_transform(site, fit):
    """Map a reference site back to the native crystal frame for symmetry checks."""
    offset = [x - t for x, t in zip(site.xyz, fit["translation_angstrom"], strict=True)]
    xyz = tuple(
        math.fsum(x * y for x, y in zip(column, offset, strict=True))
        for column in zip(*fit["matrix"], strict=True)
    )
    return site.model_copy(update={"uid": "query:" + site.uid, "xyz": xyz})


def _pairs(rows):
    return {
        tuple(sorted([key, c["residue"]]))
        for key, row in rows.items()
        for c in row["contacts"]
        if c["kind"] == "polar_candidate" and c["residue"] in rows and c["residue"] != key
    }


def _description(row):
    return {
        name: row.get(name)
        for name in (
            "id",
            "oxygen_id",
            "xyz",
            "occupancy",
            "b_iso",
            "altloc",
            "site_distance_angstrom",
            "labels",
            "metals",
            "network_id",
            "network_size",
        )
    }


def _positive(row):
    return bool(row.get("oxygen_id") and row.get("occupancy") and row["occupancy"] > 0)


class _Crystal:
    def __init__(self, path, descriptor, config):
        self.label = descriptor
        self.model = model = load_model(path, "experimental", descriptor.selection.model_number)
        select(model, descriptor.selection)
        self.atoms = model.atoms
        self.residues = model.by_id
        self.grid = Grid(model)
        self.radius = config.local_radius_angstrom
        entry = model.metadata["entry"]
        if not entry or accession(entry) != descriptor.entry_id:
            raise ValueError(f"Expected deposited entry {descriptor.entry_id}, found {entry}")
        method = model.metadata.get("method")
        if method not in {"X-RAY DIFFRACTION", "NEUTRON DIFFRACTION"}:
            raise ReviewRequired(
                f"Expected a deposited X-ray or neutron diffraction experiment for {entry}"
            )
        self.issues = set()
        resolution = model.metadata["resolution_angstrom"]
        if not resolution or not 0 < resolution <= config.maximum_resolution_angstrom:
            self.issues.add("resolution_missing_or_outside_limit")
        self.waters = annotate(model, descriptor.selection.reference_ligand)["waters"]
        self.edges = _pairs(self.waters)
        if not any(_positive(row) for row in self.waters.values()):
            self.issues.add("no_positive_occupancy_waters")
        self.incomplete = {r.uid for r, _ in missing_atoms(model)}
        self.incomplete.update(key for issue in chain_issues(model) for key in issue["ids"])
        self.incomplete.update(
            r.uid
            for r in model.residues
            if r.polymer
            and (
                r.kind != "protein"
                or any(a.occupancy is None or a.occupancy <= 0 for a in r.sites if not a.hydrogen)
            )
        )
        # Use the deposited crystal, including the other alternate conformations,
        # for a conservative exclusion screen at the asymmetric-unit boundary.
        self.packing = None
        try:
            self.packing = Packing(path, model, MATE_RADIUS)
        except ReviewRequired as exc:
            self.packing_problem = str(exc)
            self.issues.add("unknown_crystal_symmetry")
        self.report = {
            "entry_id": descriptor.entry_id,
            "state": descriptor.state,
            "sha256": model.source_sha256,
            "model": model.model_number,
            "method": method,
            "resolution_angstrom": resolution,
            "space_group": self.packing.group.xhm() if self.packing else None,
            **({} if self.packing else {"crystal_review": self.packing_problem}),
            "waters": len(self.waters),
            "eligibility_issues": sorted(self.issues),
            "components": dict(
                Counter(r.name for r in model.residues if not r.polymer and r.kind != "water")
            ),
        }

    def mates(self, site):
        return self.packing.mates(site) if self.packing else []

    def context(self, site, cutoff):
        anchors = set()
        components = {}
        uncertain = set()
        reasons = self.issues.copy()
        for residue, atom, distance in self.grid.near(site, self.radius):
            if residue.polymer:
                anchors.add(residue.uid)
            elif residue.kind != "water":
                components[residue.uid] = residue.name
            elif distance <= cutoff and not _positive(self.waters[residue.uid]):
                uncertain.add(residue.uid)
        if mates := self.mates(site):
            reasons.add("symmetry_or_periodic_contact")
        if uncertain:
            reasons.add("uncertain_water_near_site")
        if incomplete := anchors & self.incomplete:
            reasons.add("incomplete_local_protein")
        return {
            "anchors": sorted(anchors),
            "components": components,
            "incomplete": sorted(incomplete),
            "uncertain_waters": sorted(uncertain),
            "crystal_contacts": mates,
            "issues": sorted(reasons),
        }


def _local(reference, member, fitted, ref_env, env, correspondences, reverse, limit):
    """Compare the union of local protein residues in the common frame."""
    reasons = set(ref_env["issues"] + env["issues"])
    if reference.report["method"] != member.report["method"]:
        reasons.add("different_experimental_method")
    if Counter(ref_env["components"].values()) != Counter(env["components"].values()):
        reasons.add("local_component_inventory_changed")
    targets = set(ref_env["anchors"])
    for uid in env["anchors"]:
        if uid not in reverse:
            reasons.add("unmapped_local_residue")
        else:
            targets.add(reverse[uid])
    left, right = [], []
    for key in sorted(targets):
        if key not in correspondences:
            reasons.add("unmapped_local_residue")
            continue
        other = correspondences[key]
        if key in reference.incomplete or other in member.incomplete:
            reasons.add("incomplete_local_protein")
        a = reference.residues[key]
        b = fitted[other]
        if a.name != b.name:
            reasons.add("local_residue_changed")
        left.append(a.by_name["CA"].xyz)
        right.append(b.by_name["CA"].xyz)
    rmsd = None
    if not _noncollinear(left) or not _noncollinear(right):
        reasons.add("insufficient_local_anchors")
    else:
        rmsd = math.sqrt(
            math.fsum(math.dist(a, b) ** 2 for a, b in zip(left, right, strict=True)) / len(left)
        )
        if rmsd > limit:
            reasons.add("local_alignment_outside_limit")
    return reasons, {
        "reference_residues": sorted(targets),
        "aligned_ca": len(left),
        "ca_rmsd_angstrom": rmsd,
    }


def _reference_sites(reference, config):
    sites = {}
    for uid, row in reference.waters.items():
        env = {"issues": ["ambiguous_reference_oxygen"]}
        if "oxygen_id" in row:
            env = reference.context(reference.atoms[row["oxygen_id"]], config.water_cutoff_angstrom)
            if not _positive(row):
                env["issues"].append("reference_occupancy_missing_or_zero")
        sites[uid] = {"reference": _description(row), "context": env, "observations": {}}
    if not sites:
        raise ReviewRequired("Select a reference with deposited waters")
    return sites


def _measure(reference, member, aligned, fit, sites, config):
    water = compare_waters(aligned, reference.model, config.water_cutoff_angstrom)
    candidates = defaultdict(list)
    for pair in water["candidates"]:
        candidates[pair["reference"]].append(pair)
    fitted = aligned.by_id
    mapping = {r["reference_residue"]: r["moving_residue"] for r in fit["site_pairs"]}
    reverse = {v: k for k, v in mapping.items()}
    observed = {}
    for uid, data in sites.items():
        pairs = candidates[uid]
        row = {"state": member.label.state, "candidates": pairs}
        reference_key = data["reference"]["oxygen_id"]
        if reference_key is None:
            reasons = {"ambiguous_reference_oxygen"}
        else:
            query = _back_transform(reference.atoms[reference_key], fit)
            env = member.context(query, config.water_cutoff_angstrom)
            reasons, local = _local(
                reference,
                member,
                fitted,
                data["context"],
                env,
                mapping,
                reverse,
                config.maximum_local_rmsd_angstrom,
            )
            row.update(context=env, local_alignment=local)
        if pairs and (len(pairs) > 1 or pairs[0]["status"] != "unique_pair"):
            reasons.add("ambiguous_oxygen_match")
        elif pairs:
            key = pairs[0]["moving"]
            moving_water = member.waters[key]
            row["matched_site"] = _description(moving_water)
            if not _positive(moving_water):
                reasons.add("uncertain_matching_oxygen")
            else:
                if mates := member.mates(member.atoms[moving_water["oxygen_id"]]):
                    reasons.add("symmetry_or_periodic_contact")
                    row["match_crystal_contacts"] = mates
                partners = {c["residue"] for c in reference.waters[uid]["contacts"]}
                shared = {
                    reverse[c["residue"]]
                    for c in moving_water["contacts"]
                    if c["residue"] in reverse
                }
                row["shared_protein_partners"] = sorted(partners & shared)
        status = "unevaluable" if reasons else ("observed" if pairs else "not_observed")
        row.update(status=status, issues=sorted(reasons))
        if status == "observed":
            observed[uid] = pairs[0]["moving"]
        data["observations"][member.label.entry_id] = row
    return observed


def _counts(rows):
    counts = defaultdict(Counter)
    for row in rows.values():
        counts[row["state"]][row["status"]] += 1
    return {
        state: {
            "observed": count["observed"],
            "evaluable": count["observed"] + count["not_observed"],
            "unevaluable": count["unevaluable"],
        }
        for state, count in sorted(counts.items())
    }


def _edge_observations(reference, member, observed, sites, edges):
    entry = member.label.entry_id
    for first, second in sorted(reference.edges):
        ends = [sites[k]["observations"][entry] for k in (first, second)]
        if any(r["status"] == "unevaluable" for r in ends):
            status = "unevaluable"
        elif (
            first in observed
            and second in observed
            and tuple(sorted([observed[first], observed[second]])) in member.edges
        ):
            status = "observed"
        else:
            status = "not_observed"
        edges[first, second][entry] = {"state": member.label.state, "status": status}


class ConservationWorkflow(StructureWorkflow):
    tool_name = "water-conservation"

    def execute(self, config: ConservationConfig, out: Output):
        reference = _Crystal(config.reference_path, config.reference, config)
        if reference.issues:
            raise ReviewRequired(f"Reference crystal is ineligible: {sorted(reference.issues)}")
        sites = _reference_sites(reference, config)
        edges = defaultdict(dict)
        members = {}
        views = Views(out)
        path = views.directory / "reference.cif"
        path.write_bytes(mmcif(reference.model))
        views.scene(path, "Reference " + config.reference.entry_id)
        for path, info in zip(config.member_paths, config.comparisons, strict=True):
            report_stage(
                "comparison", summary=f"Evaluating water site correspondence in {info.entry_id}"
            )
            moving = _Crystal(path, info, config)
            aligned = moving.model.model_copy(deep=True)
            cfg = AlignConfig(
                input_path=path,
                reference_path=config.reference_path,
                chain_pairs=info.chain_pairs,
                minimum_identity=config.minimum_identity,
                minimum_coverage=config.minimum_coverage,
            )
            fit = align(aligned, reference.model, cfg)
            members[info.entry_id] = {**moving.report, "fit": fit}
            observed = _measure(reference, moving, aligned, fit, sites, config)
            _edge_observations(reference, moving, observed, sites, edges)
            _member_view(views, info.entry_id, aligned, sites)
        for site in sites.values():
            site["counts_by_state"] = _counts(site["observations"])
        networks = [
            {"reference_sites": [a, b], "observations": rows, "counts_by_state": _counts(rows)}
            for (a, b), rows in sorted(edges.items())
        ]
        settings = config.scientific_config()
        for key in config.input_fields:
            settings.pop(key, None)
        record = {
            "schema_version": 1,
            "reference": reference.report,
            "comparisons": members,
            "settings": settings,
            "sites": sites,
            "network_edges": networks,
            "method": {
                "version": 1,
                "gemmi": gemmi.__version__,
                "symmetry_contact_angstrom": MATE_RADIUS,
                "network_distance_angstrom": RULES["polar_contact_angstrom"],
                "anchors": "Union of local residues, minimum three non-collinear mapped CA positions in each crystal. RMSD after global fit.",
                "counts": "One vote per distinct comparison accession and reference site, grouped by user-declared state.",
            },
            "limitations": LIMITS,
        }
        record["record_sha256"] = digest(canonical_json(record))
        out.json("conservation_report", "conservation.json", record)
        _summary_views(views, sites, networks)
        observations = Counter(
            r["status"] for site in sites.values() for r in site["observations"].values()
        )
        out.metrics.update(
            reference_waters=len(sites),
            comparisons=len(members),
            observed=observations["observed"],
            evaluable=observations["observed"] + observations["not_observed"],
            unevaluable=observations["unevaluable"],
        )


def _member_view(views, entry, aligned, sites):
    baseline = list(views.structures)
    path = views.directory / (entry + ".cif")
    path.write_bytes(mmcif(aligned))
    views.scene(path, entry + " in reference frame")
    views.table(
        "compare_" + entry,
        ("reference", "member", "status", "distance_A", "local_rmsd_A", "issues"),
        (
            (
                uid,
                row.get("matched_site", {}).get("id"),
                row["status"],
                row["candidates"][0]["distance_angstrom"] if "matched_site" in row else None,
                row.get("local_alignment", {}).get("ca_rmsd_angstrom"),
                ", ".join(row["issues"]),
            )
            for uid, site in sites.items()
            for row in [site["observations"][entry]]
        ),
        numeric={"distance_A", "local_rmsd_A"},
        collection="Crystal comparisons",
        label=entry.upper(),
        warning=LIMITS[1],
    )
    views.structures = baseline


def _summary_views(views, sites, networks):
    numeric = {"observed", "evaluable", "unevaluable"}
    views.table(
        "occurrence",
        ("water", "state", "observed", "evaluable", "unevaluable"),
        (
            (uid, state, counts["observed"], counts["evaluable"], counts["unevaluable"])
            for uid, site in sites.items()
            for state, counts in site["counts_by_state"].items()
        ),
        numeric=numeric,
        warning=LIMITS[0],
    )
    views.table(
        "water_pairs",
        ("first", "second", "state", "observed", "evaluable", "unevaluable"),
        (
            (
                *edge["reference_sites"],
                state,
                counts["observed"],
                counts["evaluable"],
                counts["unevaluable"],
            )
            for edge in networks
            for state, counts in edge["counts_by_state"].items()
        ),
        numeric=numeric,
        warning="Oxygen proximity alone cannot assign donor direction or establish simultaneous hydrogen bonds.",
    )
    views.finish()
