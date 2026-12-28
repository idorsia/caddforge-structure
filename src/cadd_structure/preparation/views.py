"""Worker-built, paginable Workbench results. No GUI stack in the worker."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from caddforge.core.filesystem import atomic_write_json

from .acquisition import decode, read_bytes
from .coordination import coordination
from .findings import guidance
from .formats import mmcif
from .isotopes import summary as isotope_summary
from .model import Model
from .runtime import Output


class Views:
    def __init__(self, out: Output):
        self.out = out
        self.index = []
        self.directory = out.root / "views"
        self.directory.mkdir(parents=True)
        self.structures = []
        self.advisories = []
        if "handoff_requirements" in out.extra:
            from .consumer import advisories

            self.advisories = advisories(out.extra["handoff_requirements"])

    def scene(self, path: Path, label: str):
        if path.stat().st_size <= 32 * 1024**2 and path.suffix in {".pdb", ".cif", ".sdf"}:
            self.out.view_files.add(path)
            self.structures.append(
                {
                    "label": label,
                    "format": {".cif": "mmcif", ".pdb": "pdb", ".sdf": "sdf"}[path.suffix],
                    "path": "../" + path.relative_to(self.out.root).as_posix(),
                }
            )

    def table(
        self,
        name,
        columns,
        rows,
        numeric=(),
        warning=None,
        *,
        label=None,
        collection=None,
        display_columns=None,
    ):
        # Workbench displays view_id verbatim and paginates its groups. Keep
        # the machine-readable file stem independent of both display labels.
        title = label or name.replace("_", " ")
        view_id = collection or title
        group_id, group_label = (name, title) if collection else ("structure", "Structure")
        if any(view[3] == name + ".json" or view[:2] == [view_id, group_id] for view in self.index):
            raise ValueError(f"Duplicate result view: {name}")
        target = self.directory / (name + ".csv")
        with target.open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(columns)
            for row in rows:
                writer.writerow([str(x)[:4096] if x is not None else "" for x in row])
        # The UI can show a labelled subset without changing the exported CSV.
        if display_columns is None:
            display_columns = {key: key.replace("_", " ").capitalize() for key in columns}
        manifest = self.directory / (name + ".json")
        atomic_write_json(
            manifest,
            {
                "version": 1,
                "kind": "table",
                "table_path": target.name,
                "columns": [
                    {
                        "key": key,
                        "label": heading,
                        "type": "number" if key in numeric else "string",
                    }
                    for key, heading in display_columns.items()
                ],
                "structures": self.structures,
                "warnings": ([warning] if warning else []) + self.advisories,
            },
        )
        self.out.view_files.update((manifest, target))
        self.index.append([view_id, group_id, group_label, manifest.name])

    def finish(self):
        with self.out.file("gui_analysis_manifest", "views/index.csv").open(
            "w", newline=""
        ) as stream:
            writer = csv.writer(stream)
            writer.writerow(["view_id", "group_id", "label", "manifest"])
            writer.writerows(self.index)


def diagnostics(views: Views, issues: list, model: Model):
    views.table(
        "diagnostics",
        ("severity", "finding", "identities", "description", "impact", "action"),
        (
            (
                e["severity"],
                e["code"],
                ", ".join(e["ids"]),
                e["message"],
                advice["impact"],
                advice["action"],
            )
            for e in issues
            for advice in [guidance(e)]
        ),
        warning="Inspect the recorded evidence before simulation or docking. Readiness is method-specific.",
    )
    if checks := views.out.extra.get("handoff_requirements"):
        views.table(
            "consumer_requirements",
            ("reader", "status", "reason"),
            (
                (name, "blocked" if reasons else "untested", reason)
                for name, reasons in checks.items()
                for reason in reasons or ["Run structure/handoff to check this reader."]
            ),
            label="Consumer requirements",
        )
    flags = [e for e in issues if e["code"] == "reviewed_md_flag"]
    if flags:
        views.table(
            "refinement",
            ("job", "flag", "observed", "threshold", "rationale"),
            (
                (e["job_id"], f["code"], f["observed"], f["threshold"], f["rationale"])
                for e in flags
                for f in [e["evidence"]]
            ),
            warning="Historical MD quality flags remain visible after review and on child revisions.",
        )
    if any(e["evidence"].get("worst_contacts") for e in flags):
        names = {a.uid: f"{r.uid} {r.name} {a.name}" for r in model.residues for a in r.sites}
        views.table(
            "md_contacts",
            (
                "flag",
                "first_site",
                "second_site",
                "first_atom",
                "second_atom",
                "distance_A",
                "overlap_A",
                "allowed_overlap_A",
            ),
            (
                (
                    f["code"],
                    *pair["sites"],
                    *(names.get(uid, "Absent from this revision") for uid in pair["sites"]),
                    pair["distance_angstrom"],
                    pair["vdw_overlap_angstrom"],
                    f["allowed_vdw_overlap_angstrom"],
                )
                for e in flags
                for f in [e["evidence"]]
                for pair in f.get("worst_contacts", [])
            ),
            numeric={"distance_A", "overlap_A", "allowed_overlap_A"},
            warning="MD's worst heavy-atom contacts at refinement, up to 50 per category. A site may have been removed in a later derivative.",
        )


def confidence_review(views: Views, source: dict):
    if review := source.get("confidence_review"):
        views.table(
            "confidence_review",
            ("model", "api_plddt", "model_plddt", "mean_local_plddt", "metadata_sha256"),
            [
                (
                    source["model_entity"],
                    review["api_plddt"],
                    review["model_plddt"],
                    source["mean_local_plddt"],
                    review["metadata_sha256"],
                )
            ],
            numeric={"api_plddt", "model_plddt", "mean_local_plddt"},
            warning="AlphaFold DB and ModelCIF disagree on the donor's global pLDDT. The review covers these exact files and values.",
        )


def readiness(views, assessments):
    views.table(
        "readiness",
        ("dimension", "status", "scope", "reasons", "requires"),
        (
            (
                name,
                item["status"],
                item.get("scope"),
                ", ".join(item.get("reasons", [])),
                item.get("requires"),
            )
            for name, item in assessments.items()
        ),
        warning="Package integrity verifies correspondence. Each scientific assessment has its own scope.",
    )


def structure_views(
    out: Output,
    model: Model,
    issues: list,
    water: dict,
    decisions: dict,
    prediction: dict | None = None,
    *,
    context: dict,
    geometry: dict | None = None,
    user_groups: dict | None = None,
    retained_sites: dict | None = None,
    comparison: dict | None = None,
    assessments: dict | None = None,
):
    views = Views(out)
    paths = out.paths
    for key, label in [
        ("selected_source", "Selected source before preparation"),
        ("preview_mmcif", "Proposed chemistry" if comparison else "Selected observations"),
        ("prepared_mmcif", "Prepared model"),
        ("original", "Original observations"),
        ("reference_ligand", "Reference ligand"),
    ]:
        if key not in paths or (key == "original" and comparison):
            continue
        path = paths[key]
        if path.suffix == ".gz":
            path = views.directory / path.stem
            path.write_bytes(decode(read_bytes(paths[key])))
        views.scene(path, label)
    diagnostics(views, issues, model)
    if assessments:
        readiness(views, assessments)
    if comparison:
        from .changes import display

        display(views, comparison)
    if geometry:
        from .geometry import display

        display(geometry, out, views)
    if "crystal_contacts" in paths:
        from . import crystal

        crystal.display(views, paths)
    evidence_tables(
        views,
        model,
        paths,
        water,
        decisions,
        prediction,
        context=context,
        user_groups=user_groups,
        retained_sites=retained_sites,
    )
    views.finish()


def _water_networks(views, waters):
    """Summarize the recorded components. Each water pair counts once."""
    groups = defaultdict(list)
    for row in waters.values():
        if row.get("network_id"):
            groups[row["network_id"]].append(row)
    if not groups:
        return

    def records():
        for key, members in sorted(groups.items()):
            edges, directional, partners = set(), set(), set()
            for row in members:
                for c in row["contacts"]:
                    if c["kind"] != "polar_candidate":
                        continue
                    if c["residue"] in waters:
                        pair = tuple(sorted([row["id"], c["residue"]]))
                        edges.add(pair)
                        if c.get("directional_evidence"):
                            directional.add(pair)
                    else:
                        partners.add(" ".join(filter(None, [c.get("partner_kind"), c["residue"]])))
            yield (
                key,
                len(members),
                len(edges),
                len(directional),
                sum(row["protected"] for row in members),
                sum("occluded_candidate" in row["labels"] for row in members),
                sum("exposed_candidate" in row["labels"] for row in members),
                sum(
                    "exposure" not in row or row["exposure"]["status"] != "measured"
                    for row in members
                ),
                ", ".join(sorted(partners)),
                ", ".join(sorted(row["id"] for row in members)),
            )

    counts = (
        "sites",
        "oxygen_pairs",
        "pairs_with_direction",
        "protected",
        "occluded_candidates",
        "exposed_candidates",
        "area_unavailable",
    )
    views.table(
        "water_networks",
        ("network", *counts, "polar_partners", "members"),
        records(),
        numeric=counts,
        label="Water networks",
        warning="Proximity candidates only. Directions are local observations. Use the Waters and Contacts tables for the full list of sites and edges.",
    )


def evidence_tables(
    views: Views,
    model: Model,
    paths: dict,
    water: dict,
    decisions: dict,
    prediction: dict | None,
    *,
    context: dict,
    user_groups: dict | None,
    retained_sites: dict | None,
):
    """Rebuild the same evidence from an inspection, a producer or a verified archive."""
    if user_groups:
        residues = model.by_id
        views.table(
            "review_groups",
            ("group", "residue", "component", "state", "decision"),
            (
                (
                    name,
                    key,
                    residues[key].name,
                    decisions.get(key, {}).get("state"),
                    "Explicit"
                    if "reviewed" in decisions.get(key, {}).get("evidence", {})
                    else (retained_sites or {}).get(key, "Review required"),
                )
                for name, members in user_groups.items()
                for key in members
            ),
            warning="User-defined groups for joint review. Membership does not imply measured or predicted coupling.",
        )
    if isotope := isotope_summary(model):
        columns = ("residue", "component", "site", "name", "isotope", "alt", "occupancy")
        views.table(
            "isotopes",
            columns,
            ([row[k] for k in columns] for row in isotope["isotope_sites"]),
            numeric={"occupancy"},
            warning=isotope["scope"],
        )
        if pairs := isotope["exchange_pairs"]:
            columns = (
                "residue",
                "name",
                "parent",
                "parent_name",
                "hydrogen",
                "deuterium",
                "h_alt",
                "d_alt",
                "h_occupancy",
                "d_occupancy",
                "separation_angstrom",
            )
            views.table(
                "exchange",
                columns,
                ([row[k] for k in columns] for row in pairs),
                numeric={"h_occupancy", "d_occupancy", "separation_angstrom"},
                warning=isotope["scope"],
            )
    if authorities := model.metadata.get("cofactors"):
        views.table(
            "cofactors",
            ("residue", "component", "smiles", "formal_charge", "sdf_only_hydrogens", "sdf_sha256"),
            (
                (
                    uid,
                    r["component"],
                    r["smiles"],
                    r["formal_charge"],
                    r["sdf_only_hydrogens"],
                    r["sdf_sha256"],
                )
                for uid, r in sorted(authorities.items())
            ),
            numeric={"formal_charge", "sdf_only_hydrogens"},
            warning="Reviewed chemical graphs. Force-field compatibility requires a separate parameterization check.",
        )
    confidence = model.metadata.get("prediction", {})
    modelling = model.metadata["source_record"].get("modelling", {})
    if guide := modelling.get("plan", {}).get("guide"):
        confidence_review(views, guide["source"])
        delta = modelling["guide_displacement"]
        views.table(
            "guide",
            ("donor", "version", "backbone_sites", "rmsd_angstrom", "maximum_angstrom"),
            [
                (
                    guide["donor"]["entry"],
                    guide["donor"]["version"],
                    delta["backbone_sites"],
                    delta["rmsd_angstrom"],
                    delta["maximum_angstrom"],
                )
            ],
            numeric={"backbone_sites", "rmsd_angstrom", "maximum_angstrom"},
            warning="Change from the fitted donor after closure. " + guide["scope"],
        )
    else:
        confidence_review(views, modelling.get("plan", {}).get("template_prediction", confidence))
    if pose := confidence.get("pose"):
        views.table(
            "cofold",
            (
                "pose",
                "microstate",
                "engine",
                "version",
                "seed",
                "sample",
                "qc",
                "geometry",
                "flags",
                "coordinates",
            ),
            [
                (
                    pose["pose_id"],
                    pose["microstate_id"],
                    pose["engine"],
                    pose["engine_version"],
                    pose["seed"],
                    pose["sample"],
                    pose["qc"]["qc_class"],
                    pose["qc"]["geometry_qc"],
                    ", ".join(pose["qc"]["flags"]),
                    pose["coordinates"],
                )
            ],
            warning=pose["scope"],
        )
    if confidence and any(r.source_plddt is not None for r in model.residues):
        views.table(
            "confidence",
            ("residue", "component", "chain", "label_sequence", "source_plddt"),
            (
                (r.uid, r.name, r.label_chain, r.label_seq, r.source_plddt)
                for r in model.residues
                if r.source_plddt is not None
            ),
            numeric={"source_plddt"},
            warning=confidence["scope"],
        )
    if context["chains"]:
        views.table(
            "boundaries",
            (
                "chain",
                "first",
                "last",
                "observed_length",
                "declared_length",
                "gaps",
                "unresolved_annotations",
            ),
            (
                (
                    row["chain"],
                    row["first"],
                    row["last"],
                    row["observed_length"],
                    row["declared_length"],
                    len(row["gaps"]),
                    len(row["unresolved_annotations"]),
                )
                for row in context["chains"]
            ),
            numeric={"observed_length", "declared_length", "gaps", "unresolved_annotations"},
            warning=context["scope"],
        )
    if any(row["gaps"] for row in context["chains"]):
        views.table(
            "gaps",
            (
                "chain",
                "kind",
                "from_label",
                "to_label",
                "components",
                "left_anchor",
                "right_anchor",
                "anchor_distance_to_reference_A",
            ),
            (
                (
                    row["chain"],
                    gap["kind"],
                    gap["positions"][0]["label_seq"],
                    gap["positions"][-1]["label_seq"],
                    " ".join("/".join(c or "?" for c in p["components"]) for p in gap["positions"]),
                    gap["left"],
                    gap["right"],
                    gap["anchor_distance_to_reference_angstrom"],
                )
                for row in context["chains"]
                for gap in row["gaps"]
            ),
            numeric={"from_label", "to_label", "anchor_distance_to_reference_A"},
            warning=context["scope"],
        )
    if any(row["annotations"] for row in context["chains"]):
        views.table(
            "unobserved",
            (
                "chain",
                "kind",
                "component",
                "number",
                "insertion",
                "label_seq",
                "atom",
                "alternative",
                "occupancy_flag",
                "source",
                "matched_residues",
            ),
            (
                (
                    row["chain"],
                    a["kind"],
                    a["component"],
                    a["number"],
                    a["insertion"],
                    a["label_seq"],
                    a["atom"],
                    a["alternative"],
                    a["occupancy_flag"],
                    a["evidence"],
                    ", ".join(a["matches"]),
                )
                for row in context["chains"]
                for a in row["annotations"]
            ),
            warning="Source annotations describe deposited observations, including atoms that were later reconstructed.",
        )
    views.table(
        "components",
        (
            "residue",
            "component",
            "kind",
            "chain",
            "auth_asym",
            "auth_seq",
            "insertion",
            "label_asym",
            "label_seq",
            "entity",
            "segment",
            "operator",
            "alternatives",
            "atoms",
        ),
        (
            (
                r.uid,
                r.name,
                r.kind,
                r.chain,
                r.auth_chain,
                r.number,
                r.insertion,
                r.label_chain,
                r.label_seq,
                r.entity,
                r.segment,
                r.operator,
                ", ".join(r.alternatives),
                len(r.sites),
            )
            for r in model.residues
        ),
        numeric={"atoms"},
    )
    views.table(
        "waters",
        (
            "water",
            "network",
            "network_size",
            "labels",
            "protected",
            "contact_count",
            "occupancy",
            "local_B_difference",
            "oxygen_SASA_A2",
            "open_probe_paths",
            "site_distance_A",
        ),
        (
            (
                uid,
                row.get("network_id"),
                row.get("network_size"),
                ", ".join(row["labels"]),
                row["protected"],
                len(row["contacts"]),
                row.get("occupancy"),
                row.get("local_b", {}).get("difference"),
                row.get("exposure", {}).get("oxygen_area_angstrom2"),
                row.get("direct_access", {}).get("clear_paths"),
                row.get("site_distance_angstrom"),
            )
            for uid, row in water["waters"].items()
        ),
        numeric={
            "contact_count",
            "network_size",
            "occupancy",
            "local_B_difference",
            "oxygen_SASA_A2",
            "open_probe_paths",
            "site_distance_A",
        },
        warning="Distance is descriptive only. Heavy-atom contacts are candidates, not established hydrogen bonds.",
    )
    views.table(
        "contacts",
        (
            "water",
            "partner",
            "atom",
            "partner_kind",
            "partner_atom",
            "kind",
            "distance_A",
            "geometry",
        ),
        (
            (
                uid,
                c["residue"],
                c["atom"],
                c.get("partner_kind"),
                c.get("partner_atom"),
                c["kind"],
                c["distance_angstrom"],
                c.get("basis", ""),
            )
            for uid, row in water["waters"].items()
            for c in row["contacts"]
        ),
        numeric={"distance_A"},
    )
    _water_networks(views, water["waters"])
    if any(event["operation"] == "water" for event in model.history):
        views.table(
            "water_decisions",
            (
                "water",
                "scope",
                "action",
                "actor",
                "reason",
                "filter",
                "override",
                "rule_version",
                "labels_at_review",
                "network_at_review",
                "evidence_sha256",
            ),
            (
                (
                    event["water_id"],
                    event["scope"],
                    event["action"],
                    event["actor"],
                    event["reason"],
                    event["selection"],
                    event["override_protection"],
                    event["rule_version"],
                    ", ".join(before.get("labels", [])),
                    before.get("network_id"),
                    before.get("evidence_sha256"),
                )
                for event in model.history
                if event["operation"] == "water"
                for before in (event.get("evidence") or {},)
            ),
            label="Water decisions",
            warning="Listed in revision order. Earlier observations can differ from current contacts.",
        )
    if any(
        c.get("directional_evidence") for row in water["waters"].values() for c in row["contacts"]
    ):
        scope = water["rules"].get("directional_geometry", {}).get("scope")
        views.table(
            "water_directions",
            ("water", "partner", "donor", "hydrogen", "isotope", "origin", "acceptor", "angle_deg"),
            (
                (
                    uid,
                    c["residue"],
                    d["donor"],
                    d["hydrogen"],
                    d.get("isotope", "H"),
                    d["hydrogen_origin"],
                    d["acceptor"],
                    d["angle_degrees"],
                )
                for uid, row in water["waters"].items()
                for c in row["contacts"]
                for d in c.get("directional_evidence", [])
            ),
            numeric={"angle_deg"},
            warning=scope,
            label="Water directions",
        )
        if any(row.get("directional_pairs") for row in water["waters"].values()):
            views.table(
                "water_pairs",
                ("water", "kind", "first_partner", "second_partner", "first_h", "second_h"),
                (
                    (uid, p["kind"], *p["partners"], *(d["hydrogen"] for d in p["directions"]))
                    for uid, row in water["waters"].items()
                    for p in row.get("directional_pairs", [])
                ),
                warning=scope,
                label="Water contact pairs",
            )
    views.table(
        "states",
        ("residue", "parent", "state", "charge", "proton_sites", "evidence"),
        (
            (
                uid,
                row["parent"],
                row["state"],
                row["side_chain_charge"],
                ", ".join(row["proton_sites"]),
                json.dumps(row["evidence"]),
            )
            for uid, row in decisions.items()
        ),
        numeric={"charge"},
    )
    for operation in model.history:
        if operation["operation"] == "md/fix-structure":
            views.table(
                "termini",
                ("residue", "end", "input_state", "reviewed_state", "policy", "hydrogens"),
                (
                    (
                        row["residue"],
                        row["terminus"],
                        row["input_state"],
                        row["state"],
                        row["policy"],
                        ", ".join(f"{h} on {parent}" for h, parent in row["hydrogens"]),
                    )
                    for row in operation["termini"]
                ),
            )
    if metals := coordination(model):
        views.table(
            "metals",
            (
                "metal",
                "residue",
                "site",
                "partner",
                "atom",
                "distance_A",
                "deposited_link",
                "in_shell",
            ),
            (
                (
                    m["element"],
                    m["residue"],
                    m["site"],
                    c["residue"],
                    c["name"],
                    c["distance_angstrom"],
                    c["link"],
                    c["within_shell"],
                )
                for m in metals
                for c in m["contacts"]
            ),
            numeric={"distance_A"},
            warning="Review the deposited links and candidate contacts. A distance shell does not determine valence or oxidation state.",
        )
    experimental = model.metadata.get("experimental_evidence", {})
    if density := experimental.get("density"):
        views.table(
            "source_density",
            (
                "residue",
                "component",
                "atom",
                "site",
                "alternative",
                "status",
                "occupancy",
                "2Fo_Fc_RMS",
                "Fo_Fc_RMS",
                "deposited_xyz",
            ),
            (
                (
                    uid,
                    row["component"],
                    row["atom"],
                    row["site"],
                    row["altloc"],
                    row["status"],
                    row["occupancy"],
                    row.get("map_2fo_fc"),
                    row.get("map_fo_fc"),
                    row["xyz"],
                )
                for uid, rows in density["by_residue"].items()
                for row in rows
            ),
            numeric={"occupancy", "2Fo_Fc_RMS", "Fo_Fc_RMS"},
            warning=density["scope"],
        )
    if validation := experimental.get("validation"):
        views.table(
            "source_validation",
            (
                "residue",
                "alternative",
                "RSCC",
                "RSR",
                "RSRZ",
                "Ramachandran",
                "rotamer",
                "findings",
            ),
            (
                (
                    uid,
                    group["altloc"],
                    group["measurements"].get("rscc"),
                    group["measurements"].get("rsr"),
                    group["measurements"].get("rsrz"),
                    group["classes"].get("rama"),
                    group["classes"].get("rota"),
                    json.dumps(group["findings"]),
                )
                for uid, groups in validation["by_residue"].items()
                for group in groups
            ),
            numeric={"RSCC", "RSR", "RSRZ"},
            warning="These wwPDB measurements apply to the deposited observations.",
        )
    sifts = experimental.get("sifts", {})
    if sifts.get("by_residue"):
        views.table(
            "uniprot",
            ("residue", "accession", "position", "amino_acid", "annotations"),
            (
                (uid, row["accession"], row["number"], row["name"], ", ".join(row["annotations"]))
                for uid, rows in sifts["by_residue"].items()
                for row in rows
            ),
        )
    if sifts.get("segments"):
        views.table(
            "segments",
            ("chains", "accession", "UniProt_start", "UniProt_end", "identity"),
            (
                (
                    ", ".join(row["chain_instances"]),
                    row["accession"],
                    row["mapping"].get("unp_start"),
                    row["mapping"].get("unp_end"),
                    row["mapping"].get("identity"),
                )
                for row in sifts["segments"]
            ),
            warning=sifts["note"],
        )
    if "displacement_report" in paths:
        from .displacement import summary

        moves = json.loads(paths["displacement_report"].read_bytes())
        views.table(
            "displacement_summary",
            (
                "selection",
                "group",
                "frame",
                "sites",
                "rmsd_A",
                "median_A",
                "p95_A",
                "maximum_A",
                "maximum_site",
            ),
            summary(moves, model),
            numeric={"sites", "rmsd_A", "median_A", "p95_A", "maximum_A"},
            warning=(
                "Pre- to post-minimization movement before later decisions. Groups overlap. "
                "Region, mobility and cofactor rows cover heavy atoms. "
                + (
                    moves["fit"]["description"]
                    if moves["fit"]["available"]
                    else "Backbone fit unavailable."
                )
            ),
            label="Refinement displacement summary",
        )
        views.table(
            "displacements",
            ("site", "residue", "category", "origin", "region", "mobility", "raw_A", "fitted_A"),
            (
                (
                    row["site"],
                    row["residue"],
                    row["category"],
                    row["origin"],
                    row["region"],
                    row["mobility"],
                    row["raw"],
                    row["fitted"],
                )
                for row in moves["sites"]
            ),
            numeric={"raw_A", "fitted_A"},
            warning="Relative to the preparation before refinement. " + moves["fit"]["description"],
        )
    if prediction:
        if warnings := prediction.get("engine_warnings"):
            views.table(
                "pka_warnings",
                ("level", "source", "message"),
                ((r["level"], r["source"], r["message"]) for r in warnings),
                label="PROPKA warnings",
                warning="Review the engine diagnostics before using the estimates.",
            )
        views.table(
            "pKa",
            ("residue", "group", "pKa", "model_pKa", "burial", "coupled", "coupled_residues"),
            (
                (
                    row["residue"],
                    row["group"],
                    row["pka"],
                    row["model_pka"],
                    row["burial"],
                    ", ".join(row["coupled"]),
                    ", ".join(row["coupled_residues"]),
                )
                for row in prediction["groups"]
            ),
            numeric={"pKa", "model_pKa", "burial"},
            label="PROPKA estimates",
            warning="PROPKA estimates are evidence for review. They do not assign chemical states.",
        )


def search_views(out: Output, result: dict):
    views = Views(out)
    display = {
        "pdb_id": "PDB ID",
        "title": "Title",
        "method": "Method",
        "resolution_A": "Resolution (Å)",
        "ligands": "Ligands",
        "chains": "Polymer chains",
        "score": "RCSB score",
    }

    def row(entry):
        chains = entry.get("chains", [])
        best = max(
            (chain for chain in chains if "identity" in chain),
            key=lambda c: (c["identity"], c["query_coverage"]),
            default={},
        )
        return (
            entry["identifier"],
            entry.get("title"),
            entry.get("method"),
            entry.get("resolution"),
            ", ".join(entry.get("ligands", [])),
            ", ".join(c["label"] for c in chains),
            best.get("label"),
            best.get("identity"),
            best.get("query_coverage"),
            entry.get("score"),
            entry.get("sha256"),
        )

    views.table(
        "entries",
        (
            "pdb_id",
            "title",
            "method",
            "resolution_A",
            "ligands",
            "chains",
            "best_chain",
            "identity",
            "query_coverage",
            "score",
            "sha256",
        ),
        (row(entry) for entry in result["results"]),
        numeric={"resolution_A", "identity", "query_coverage", "score"},
        display_columns=display if result["provider"] == "rcsb" else None,
        warning=result.get("entry_metadata", {}).get("warning"),
    )
    views.finish()


def alignment_views(out: Output, record: dict, water: dict, reference: Model):
    views = Views(out)
    path = views.directory / "reference.cif"
    path.write_bytes(mmcif(reference))
    views.scene(path, "Reference")
    views.scene(out.paths["aligned_mmcif"], "Superposed model")
    views.table(
        "correspondence",
        (
            "moving_residue",
            "reference_residue",
            "moving_component",
            "reference_component",
            "moving_origin",
            "reference_origin",
            "moving_source_plddt",
            "reference_source_plddt",
            "distance_A",
        ),
        (
            (
                p["moving_residue"],
                p["reference_residue"],
                p["moving_component"],
                p["reference_component"],
                p["moving_origin"],
                p["reference_origin"],
                p["moving_source_plddt"],
                p["reference_source_plddt"],
                p["distance_angstrom"],
            )
            for p in record["site_pairs"]
        ),
        numeric={"distance_A", "moving_source_plddt", "reference_source_plddt"},
        warning="Distances after a rigid CA fit. Confidence, when available, describes only the source prediction.",
    )
    views.table(
        "hydration",
        ("moving", "reference", "distance_A", "status"),
        (
            (p["moving"], p["reference"], p["distance_angstrom"], p["status"])
            for p in water["candidates"]
        ),
        numeric={"distance_A"},
        warning=water["limitations"][0],
    )
    views.finish()
