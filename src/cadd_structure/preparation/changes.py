"""Compare the selected source with one verified revision in their common frame."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from pathlib import Path

from caddforge.core.filesystem import file_sha256

from . import findings
from .config import Selection
from .formats import mmcif
from .model import Model, Site, load_model
from .runtime import Output, canonical_json, digest
from .selection import select


def _site(site: Site, component):
    return {
        "name": site.name,
        "component": component,
        "element": site.element,
        "charge": site.charge,
        "origin": site.origin,
        "xyz": site.xyz,
    }


def _edges(first, second):
    """Compare typed links, including provenance and multiplicity, without list-order noise."""
    count = Counter(canonical_json(e.model_dump(mode="json")) for e in second)
    for link in first:
        row = link.model_dump(mode="json")
        key = canonical_json(row)
        if count[key]:
            count[key] -= 1
        else:
            yield row


def compare(source: Model, current: Model) -> dict:
    """Index by stable site IDs. A missing selected site must be in the water archive."""
    if any(
        getattr(source, k) != getattr(current, k)
        for k in ("source_sha256", "assembly", "model_number", "source_kind")
    ):
        raise ValueError("Cannot compare different observation frames by atom ID")
    before, after = source.atoms, current.atoms
    old, new = source.parents, current.parents
    changes = []
    archived = {a.uid: r.uid for r in current.removed_waters.values() for a in r.sites}
    counts = Counter()
    additions = Counter()
    moved = defaultdict(list)
    for key, a in before.items():
        residue = old[key]
        b = after.get(key)
        if b is None:
            if residue.kind != "water" or archived.get(key) != residue.uid:
                raise ValueError(
                    f"Selected source site disappeared without a water decision: {key}"
                )
            status = "removed_water"
            delta = None
        else:
            if (new[key].uid, new[key].segment) != (residue.uid, residue.segment) or any(
                getattr(a, k) != getattr(b, k)
                for k in ("element", "source_id", "alt", "occupancy", "b_iso")
            ):
                raise ValueError(f"Source site identity or observations changed at {key}")
            delta = math.dist(a.xyz, b.xyz)
            moved[a.origin].append((delta, key))
            if not delta and (a.name, residue.name, a.charge, a.origin) == (
                b.name,
                new[key].name,
                b.charge,
                b.origin,
            ):
                counts["unchanged"] += 1
                continue
            status = "moved" if delta else "attributes"
        counts[status] += 1
        changes.append(
            {
                "site": key,
                "residue": residue.uid,
                "status": status,
                "before": _site(a, residue.name),
                "after": _site(b, new[key].name) if b else None,
                "displacement_angstrom": delta,
            }
        )
    for key, site in after.items():
        if key in before:
            continue
        if site.origin == "source":
            raise ValueError(f"Unmapped site claims to be a source observation: {key}")
        counts["added"] += 1
        additions[site.origin] += 1
        changes.append(
            {
                "site": key,
                "residue": new[key].uid,
                "status": "added",
                "before": None,
                "after": _site(site, new[key].name),
                "displacement_angstrom": None,
            }
        )
    return {
        "schema_version": 1,
        "scope": "Selected source to current revision in the same assembly frame, without fitting. Exclusions and alternate choices precede this comparison. Added sites have no source displacement.",
        "source_sha256": source.source_sha256,
        "source_kind": source.source_kind,
        "assembly": source.assembly,
        "model_number": source.model_number,
        "selection": next(e for e in source.history if e["operation"] == "selection"),
        "selected_sites": len(before),
        "current_sites": len(after),
        "counts": {
            k: counts[k] for k in ("unchanged", "attributes", "moved", "added", "removed_water")
        },
        "added_by_origin": dict(additions),
        "retained_by_origin": {
            origin: {
                "count": len(samples),
                "rmsd_angstrom": math.sqrt(math.fsum(d * d for d, _ in samples) / len(samples)),
                "maximum_angstrom": max(samples)[0],
                "maximum_site": max(samples)[1] if max(samples)[0] > 0 else None,
            }
            for origin, samples in moved.items()
        },
        "links_added": list(_edges(current.links, source.links)),
        "links_removed": list(_edges(source.links, current.links)),
        "changes": changes,
    }


def publish(
    model: Model,
    inputs: dict[str, Path],
    selection: Selection,
    current_cif: Path,
    out: Output,
    *,
    package=None,
    issues=None,
    indexed=True,
):
    """Regenerate the selected input independently of repair and the refinement baseline."""
    source = load_model(
        inputs["original"],
        model.source_kind,
        selection.model_number,
        model.source_sha256,
        inputs.get("source_record"),
    )
    select(source, selection)
    report = compare(source, model)
    selected = mmcif(source, input_path=inputs["original"] if indexed else None)
    out.file("selected_source", "selected_source.cif").write_bytes(selected)
    report.update(
        findings=findings.compare(source, model, issues),
        selected_sha256=digest(selected),
        current_sha256=file_sha256(current_cif),
        package_sha256=package,
    )
    out.json("source_comparison", "source_comparison.json", report)
    return report


def display(views, report):
    checks = report["findings"]
    if checks["records"]:
        views.table(
            "finding_changes",
            (
                "change",
                "code",
                "sites",
                "before",
                "after",
                "current_impact",
                "action",
                "evidence",
                "finding_id",
            ),
            (
                (
                    row["status"],
                    row["code"],
                    ", ".join(row["ids"]),
                    " · ".join(i["message"] for i in row["before"]),
                    " · ".join(i["message"] for i in row["after"]),
                    guide.get("impact"),
                    guide.get("action"),
                    canonical_json(row["evidence"]).decode() if row["evidence"] else None,
                    row["id"],
                )
                for row in checks["records"]
                for guide in [row["current_guidance"] or {}]
            ),
            label="Findings before and after",
            warning=checks["scope"],
        )
    views.table(
        "source_changes",
        (
            "site",
            "residue",
            "change",
            "origin",
            "component_before",
            "component_after",
            "atom_before",
            "atom_after",
            "charge_before",
            "charge_after",
            "raw_A",
        ),
        (
            (
                row["site"],
                row["residue"],
                row["status"],
                (new or old)["origin"],
                old.get("component"),
                new.get("component"),
                old.get("name"),
                new.get("name"),
                old.get("charge"),
                new.get("charge"),
                row["displacement_angstrom"],
            )
            for row in report["changes"]
            for old, new in [(row["before"] or {}, row["after"] or {})]
        ),
        numeric={"raw_A", "charge_before", "charge_after"},
        warning=report["scope"],
        label="Changes from selected source",
    )
    if report["links_added"] or report["links_removed"]:
        views.table(
            "link_changes",
            ("change", "first", "second", "kind", "order", "source"),
            (
                (kind, row["a"], row["b"], row["kind"], row["order"], row["source"])
                for kind in ("added", "removed")
                for row in report["links_" + kind]
            ),
            label="Changed connections",
            warning="Recorded links include chemistry supplied by templates and inferred connections. Review their provenance.",
        )
