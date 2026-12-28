"""Reviewed sibling microstates, branched before state-dependent placement."""

from __future__ import annotations

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from .config import SHA256, Hypothesis, MicrostatesConfig, PrepareConfig, State, StrictModel
from .integrity import placement_context, verify
from .model import Model
from .operations import _step, finish_preparation
from .package import Manifest, fingerprint, read_json, terminal_states, unpack
from .protonation import states
from .runtime import Output, ReviewRequired, StructureWorkflow, canonical_json, digest
from .views import Views


class Branch(StrictModel):
    schema_version: Literal[1]
    reference_package_sha256: SHA256
    reference_microstate_sha256: SHA256
    context_sha256: SHA256
    reference_assignments: dict[str, State]
    reference_oxygen_sites: dict[str, Literal["OD1", "OD2", "OE1", "OE2"]]
    hypothesis: Hypothesis


def _assign(config, assignments, oxygen_sites):
    return PrepareConfig.model_validate(
        {
            **config.model_dump(),
            "residue_states": assignments,
            "acid_proton_sites": oxygen_sites,
        }
    )


def _branch(parent, hypothesis):
    retained = {
        uid: site
        for uid, site in parent.acid_proton_sites.items()
        if uid not in hypothesis.residue_states
    }
    return _assign(
        parent,
        parent.residue_states | hypothesis.residue_states,
        retained | hypothesis.acid_proton_sites,
    )


def reference_decisions(record, before, config):
    """Reconstruct the reference states from the same pre-placement evidence."""
    info = Branch.model_validate(record)
    parent = _assign(config, info.reference_assignments, info.reference_oxygen_sites)
    proposed = _branch(parent, info.hypothesis)
    if proposed.scientific_config() != config.scientific_config():
        raise ValueError("Sibling assignments disagree with the recorded hypothesis")
    original, _ = states(before, parent.residue_states, acid_sites=parent.acid_proton_sites)
    return info, original


def context_digest(model: Model, step, graph):
    """Only modelled protein/water hydrogen coordinates can differ between siblings."""

    def fixed(r):
        return {
            **r.model_dump(mode="json", exclude={"sites"}),
            "sites": [
                a.model_dump(mode="json")
                for a in r.sites
                if not (a.hydrogen and a.origin != "source" and r.kind in {"protein", "water"})
            ],
        }

    settings = {
        k: v
        for k, v in step["settings"].items()
        if k not in {"residue_states", "acid_proton_sites"}
    }
    return digest(
        canonical_json(
            {
                "source": model.source_sha256,
                "assembly": model.assembly,
                "model": model.model_number,
                "source_kind": model.source_kind,
                "files": step["files"],
                "shared_settings": settings,
                "residues": [fixed(r) for r in model.residues],
                "removed_waters": {k: fixed(r) for k, r in model.removed_waters.items()},
                "links": [edge.model_dump(mode="json") for edge in model.links],
                "removed_links": [edge.model_dump(mode="json") for edge in model.removed_links],
                "termini": terminal_states(model),
                "reference_ligand": graph,
            }
        )
    )


def verify_hypothesis(reference, plan, model, decisions, graph):
    info, original = reference
    if info.context_sha256 != context_digest(model, plan["steps"][0], graph):
        raise ValueError("Microstate changed the shared heavy atoms, environment or chemistry")
    if info.reference_microstate_sha256 != fingerprint(model, original, graph):
        raise ValueError("Reference assignments disagree with the microstate record")
    if fingerprint(model, decisions, graph) == info.reference_microstate_sha256:
        raise ValueError("A sibling repeats the reference microstate")
    if original.keys() != decisions.keys() or any(
        old != decisions[k]
        for k, old in original.items()
        if k not in info.hypothesis.residue_states
    ):
        raise ValueError("A sibling changed an unreviewed site")


def _summary(name, package, manifest, assignments, original, hypothesis=None):
    deltas = []
    for uid, value in assignments.items():
        previous = original[uid]
        if (value["state"], value["proton_sites"]) != (previous["state"], previous["proton_sites"]):
            deltas.append(
                {
                    "residue": uid,
                    "reference_state": previous["state"],
                    "reference_sites": previous["atom_ids"],
                    "state": value["state"],
                    "sites": value["atom_ids"],
                    "delta_side_chain_charge": value["side_chain_charge"]
                    - previous["side_chain_charge"],
                }
            )
    return {
        "name": name,
        "package": "packages/" + package.name,
        "package_sha256": file_sha256(package),
        "microstate_sha256": manifest.microstate_sha256,
        "readiness": manifest.readiness,
        "changes": deltas,
        "delta_side_chain_charge": sum(x["delta_side_chain_charge"] for x in deltas),
        "hypothesis": hypothesis.model_dump(mode="json") if hypothesis else None,
    }


NOTICE = "Reviewed alternatives share the same structural context. No probabilities or relative populations were inferred."


def _index(out, report):
    members = report["members"]
    columns = ("name", "package", "package_sha256", "microstate_sha256", "delta_side_chain_charge")
    with out.file("members_manifest", "members.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows([row[k] for k in columns] for row in members)
    report["manifest_sha256"] = file_sha256(out.paths["members_manifest"])
    report["record_sha256"] = digest(canonical_json(report))
    out.json("microstate_report", "microstates.json", report)
    views = Views(out)
    views.table(
        "members",
        (*columns, "reason"),
        ([*(r[k] for k in columns), (r["hypothesis"] or {}).get("reason")] for r in members),
        numeric={"delta_side_chain_charge"},
        warning=NOTICE,
    )
    fields = (
        "residue",
        "reference_state",
        "reference_sites",
        "state",
        "sites",
        "delta_side_chain_charge",
    )
    views.table(
        "changes",
        ("name", *fields),
        ([r["name"], *(d[k] for k in fields)] for r in members for d in r["changes"]),
        numeric={"delta_side_chain_charge"},
        warning="Proton-bearing sites are native atom IDs.",
    )
    views.finish()
    out.metrics.update(
        members=len(members),
        context_sha256=report["context_sha256"],
        hydrogen_placement=report["hydrogen_placement"],
    )


class MicrostatesWorkflow(StructureWorkflow):
    tool_name = "microstates"

    def execute(self, config: MicrostatesConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            root = Path(tmp)
            bundle = unpack(config.bundle, root / "parent", config.expected_sha256)
            if bundle.manifest.purpose != "canonical":
                raise ReviewRequired(
                    "Branch from a canonical package before method-specific edits or refinement"
                )
            model, plan, original, graph, _ = verify(bundle)
            if len(plan["steps"]) != 1:
                raise ValueError("Expected a single canonical preparation step")
            before, parent = placement_context(model, bundle.paths, plan)
            predictions = read_json(bundle.paths["pka_report"]) if parent.predict_pka else None
            context = context_digest(model, plan["steps"][0], graph)
            known = {bundle.manifest.microstate_sha256}
            pending = []
            for h in config.hypotheses:
                cfg = _branch(parent, h)
                assignments, _ = states(
                    before, cfg.residue_states, acid_sites=cfg.acid_proton_sites
                )
                key = fingerprint(model, assignments, graph)
                if key in known:
                    raise ReviewRequired(f"{h.name} duplicates an existing microstate")
                known.add(key)
                pending.append((h, cfg, key))
            reference = out.file("reference_package", "packages/0000.zip")
            copy_verified(config.bundle, reference)
            if file_sha256(reference) != bundle.sha256:
                raise ValueError("Reference package changed during analysis")
            members = [_summary("reference", reference, bundle.manifest, original, original)]
            for i, (h, cfg, key) in enumerate(pending, 1):
                report_stage("microstates", summary=f"Preparing reviewed hypothesis {h.name}")
                branch = Branch(
                    schema_version=1,
                    reference_package_sha256=bundle.sha256,
                    reference_microstate_sha256=bundle.manifest.microstate_sha256,
                    context_sha256=context,
                    reference_assignments=parent.residue_states,
                    reference_oxygen_sites=parent.acid_proton_sites,
                    hypothesis=h,
                )
                step = _step(cfg, "structure/prepare")
                # Retain the versions that generated inherited evidence.
                step["software"] = plan["steps"][0]["software"]
                sibling = {
                    "schema_version": 1,
                    "policy_version": 1,
                    "steps": [step],
                    "microstate": branch.model_dump(mode="json"),
                }
                with TemporaryDirectory(dir=root) as work:
                    target = Output(Path(work))
                    bundle.inherit(target, before_placement=True)
                    candidate = before.model_copy(deep=True)
                    finish_preparation(cfg, candidate, sibling, graph, predictions, target)
                    manifest = Manifest.model_validate(read_json(target.paths["prepared_manifest"]))
                    if manifest.microstate_sha256 != key:
                        raise ValueError(
                            "Unexpected microstate or terminal treatment after placement"
                        )
                    dest = out.file(f"member_{i}", f"packages/{i:04}.zip")
                    copy_verified(target.paths["prepared_package"], dest)
                    if file_sha256(dest) != target.metrics["package_sha256"]:
                        raise ValueError("Member changed after verified publication")
                    assignments = read_json(target.paths["protonation_states"])
                    members.append(_summary(h.name, dest, manifest, assignments, original, h))
            _index(
                out,
                {
                    "schema_version": 1,
                    "context_sha256": context,
                    "source_sha256": model.source_sha256,
                    "frame": bundle.manifest.frame,
                    "hydrogen_placement": parent.hydrogen_placement,
                    "reference_ligand": graph and graph["residue"],
                    "reference_ligand_sha256": graph and graph["sdf_sha256"],
                    "water_ids": [r.uid for r in model.residues if r.kind == "water"],
                    "ph": parent.ph,
                    "members": members,
                    "scope": NOTICE,
                },
            )
