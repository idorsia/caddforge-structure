"""Offline recovery controls and natural gap checks for the optional ProMod3 worker."""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import atomic_write_json, file_sha256
from holdout import masked_file, recovery_errors
from pilot import PANEL, coordinates

from cadd_structure.preparation.acquisition import FetchWorkflow
from cadd_structure.preparation.config import FetchConfig, ModellingConfig, Selection
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.modelling import ModellingWorkflow
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.polymer import context
from cadd_structure.preparation.runtime import Output, ReviewRequired
from cadd_structure.preparation.selection import select

# These exclusions control direct donor reuse only. They do not remove related
# sequences from the fragment library or from rotamer training data.
CASES = [
    ("1crn", 19, 21, "PGT", "withheld_loop"),
    ("1crn", 41, 44, "PGDY", "withheld_loop"),
    ("1crn", 7, 7, "I", "withheld_sidechain"),
    ("1rob", 14, 16, "DSS", "withheld_loop"),
    ("1fin", 37, 40, "LDTE", "withheld_loop"),
    ("1hck", 37, 40, "LDTE", "natural_gap"),
    ("1aq1", 36, 43, "RLDTETEG", "natural_gap"),
    ("1b38", 36, 43, "RLDTETEG", "natural_gap"),
]


def _withhold(path, original, numbers, mode, work):
    labels = {f"A:{n}" for n in numbers}
    selected = [r for r in original.residues if r.uid in labels]
    ids = {
        a.source_id
        for r in selected
        for a in r.sites
        if mode == "withheld_loop" or a.name not in {"N", "CA", "C", "O", "CB"}
    }
    if not ids or len(selected) != len(labels):
        raise ValueError("Missing hold-out sites")
    return masked_file(path, ids, work)


HEMOGLOBINS = ("4hhb", "2dn2")
GUIDED = [
    (code, start, end, seq, "withheld_loop")
    for code in HEMOGLOBINS
    for start, end, seq in [(17, 21, "VGAHA"), (42, 46, "YFPHF"), (60, 62, "KKV")]
] + [
    *(row for row in CASES if row[0] in {"1fin", "1hck", "1aq1", "1b38"}),
]


def _guide(code, cache, work, fetch):
    accession = "P69905" if code in HEMOGLOBINS else "P24941"
    pins = read_json(PANEL.with_name("predictions.json"))[accession]
    review = None
    if "api_plddt" in pins:
        review = {
            "metadata_sha256": pins["prediction_metadata"],
            "api_plddt": pins["api_plddt"],
            "model_plddt": pins["model_plddt"],
        }
    options = FetchConfig(
        provider="alphafold",
        identifier=accession,
        include_pae=True,
        expected_sha256=pins["source"],
        confidence_review=review,
        cache_dir=cache,
        offline=not fetch,
    )
    guide = Output(work / "prediction")
    FetchWorkflow(options).execute(options, guide)
    paths = guide.paths
    for key in ("source", "prediction_metadata", "predicted_error"):
        if file_sha256(paths[key]) != pins[key]:
            raise ValueError(f"Unreviewed prediction revision at {accession} {key}")
    return {
        "guide_path": paths["source"],
        "guide_record": paths["source_record"],
        "guide_metadata_path": paths["prediction_metadata"],
        "guide_pae_path": paths["predicted_error"],
        "guide": {
            "first_label_seq": pins["first_label_seq"],
            "reason": "Paired transfer and held-out recovery control. Training overlap may be present and the guide can be uncertain.",
        },
    }


def _baseline(evidence, reference, numbers, natural):
    """Measure the unchanged fitted seed even when no candidate survived."""
    positions = [r for r in evidence["positions"] if r["template_residue"] is None]
    scores = [r["source_plddt"] for r in positions]
    if len(scores) != len(numbers):
        raise ValueError("Guide coverage differs from the omission")
    row = {
        "source_plddt_minimum": min(scores),
        "source_plddt_mean": round(math.fsum(scores) / len(scores), 5),
        "source_plddt_maximum": max(scores),
    }
    if not natural:
        residues = reference.by_id
        errors = [
            math.dist(atom, residues[f"A:{i}"].by_name[name].xyz) ** 2
            for i, sites in zip(numbers, evidence["initial_backbone"][1:-1], strict=True)
            for name, atom in sites.items()
        ]
        row.update(
            backbone_sites=len(errors),
            backbone_rmsd_angstrom=round(math.sqrt(math.fsum(errors) / len(errors)), 5),
        )
    return row


def _geometry(model, ids, path):
    """Preserve raw assessment categories for the local window and both joins."""
    from cadd_structure.preparation import geometry

    report = geometry.evaluate(model, list(geometry.FIELDS), Output(path))
    checks = report.pop("checks")
    region = {
        "site_window": ids,
        "checks": {},
        "protein_projection_sha256": report.get("projection", {}).get("sha256"),
        "engine": report["engine"],
        "version": report.get("version"),
        "rotamer_reference_sha256": report.get("rotamer_reference_sha256"),
        "complete_report_sha256": report["record_sha256"],
    }
    for name, result in checks.items():
        if result["status"] != "evaluated":
            raise ValueError(f"Unavailable {name} control: {result}")
        rows = result["observations"]
        region["checks"][name] = {
            "outliers": [uid for uid in ids if uid in rows and rows[uid]["outlier"]],
            "unassessed": [uid for uid in ids if uid not in rows],
            "observations": [rows[uid] for uid in ids if uid in rows],
        }
    return region


def _case(case, root, work, panel, guide=None, geometry=False):
    code, start, end, sequence, mode = case
    native = coordinates(panel[code], root, False, work)
    numbers = range(start, end + 1)
    natural = mode == "natural_gap"
    selection = Selection(
        assembly="deposited",
        alternatives={"1rob": {"A:9": "A"}, "1hck": {"A:131": "A"}}.get(code, {}),
    )
    reference = load_model(native)
    select(reference, selection)
    source = native if natural else _withhold(native, reference, numbers, mode, work)
    template = load_model(source)
    select(template, selection)
    args = (
        {"sidechains": [f"A:{start}"]}
        if mode == "withheld_sidechain"
        else {"loop": {"left": f"A:{start - 1}", "right": f"A:{end + 1}", "sequence": sequence}}
    )
    config = ModellingConfig(
        input_path=source,
        chain="A",
        selection=selection,
        exclude_entries=[] if guide else sorted({c[0] for c in CASES + GUIDED}),
        **(guide or {}),
        **args,
    )
    out = Output(work / "result")
    summary = {
        "entry": code,
        "method": "alphafold" if guide else "sidechain" if "sidechains" in args else "fragments",
        "source_sha256": file_sha256(native),
        "template_sha256": file_sha256(source),
        "mode": mode,
        "selection": selection.model_dump(mode="json"),
        "start": start,
        "end": end,
        "sequence": sequence,
        "candidates": [],
    }
    window = [f"A:{i}" for i in range(start - 1, end + 2)]
    if geometry and not natural:
        summary["reference_geometry"] = _geometry(reference, window, work / "reference-geometry")
    try:
        ModellingWorkflow(config).execute(config, out)
    except ReviewRequired as exc:
        if not exc.issues or exc.issues[0]["code"] != "no_modelling_candidate":
            raise
        record = exc.issues[0]
        summary.update(
            status="abstained",
            reason=str(exc),
            search=record["search"],
            software=record["software"],
            projection_sha256=record["projection_sha256"],
        )
        if "guide" in record:
            summary["guide"] = record["guide"]
        trials = record["trials"]
    else:
        report = read_json(out.paths["modelling_report"])
        summary.update(
            status="candidates",
            software=report["software"],
            plan=report["plan"],
            search=report["search"],
        )
        trials = report["trials"]
        for item in report["members"]:
            source_file = out.root / item["source"]
            receipt = out.root / item["source_record"]
            record = read_json(receipt)["modelling"]
            model = load_model(source_file, "modelled", expected=item["sha256"], record=receipt)
            before, after = template.atoms, model.atoms
            if not before.keys() <= after.keys() or any(
                a.xyz != after[k].xyz or a.element != after[k].element or a.name != after[k].name
                for k, a in before.items()
            ):
                raise ValueError("A source site was moved or replaced")
            if any(after[uid].origin != "modelled" for uid in after.keys() - before.keys()):
                raise ValueError("New atoms lack model provenance")
            candidate = {
                "index": item["index"],
                "sha256": item["sha256"],
                "source_sites": len(before),
                "added_sites": len(after) - len(before),
                "donor": record.get("donor"),
                "waters": sum(r.kind == "water" for r in model.residues),
                "remaining_gaps": [g for row in context(model)["chains"] for g in row["gaps"]],
                "peptide_checks": record["peptides"],
            }
            if not natural:
                candidate.update(
                    recovery_errors(
                        reference, model, [f"A:{i}" for i in numbers], origin="modelled"
                    )
                )
            if guide:
                candidate["guide_displacement"] = record["guide_displacement"]
            if geometry:
                candidate["geometry"] = _geometry(model, window, work / f"geometry-{item['index']}")
            summary["candidates"].append(candidate)
    if guide:
        evidence = summary["plan"]["guide"] if "plan" in summary else summary["guide"]
        summary["guide_baseline"] = _baseline(evidence, reference, numbers, natural)
        summary["closure_trials"] = trials
        if geometry:
            predicted = load_model(guide["guide_path"], "predicted", record=guide["guide_record"])
            ids = [
                row["residue"]
                for row in evidence["positions"]
                if row["template_residue"] is None
                or row["template_residue"] in {window[0], window[-1]}
            ]
            if len(ids) != len(window):
                raise ValueError("Inconsistent guide geometry window")
            summary["guide_geometry"] = _geometry(predicted, ids, work / "guide-geometry")
    summary["screened"] = len(trials)
    summary["rejected_by_reason"] = dict(
        Counter(reason for t in trials for reason in t["rejected_for"])
    )
    return summary


def run(root, guide_cache=None, fetch_guides=False, paired=False, geometry=False):
    panel = {row["pdb"]: row for row in json.loads(PANEL.read_text())}
    cases = []
    experiments = (
        [(case, guided) for case in GUIDED for guided in ([True, False] if paired else [True])]
        if guide_cache
        else [(case, False) for case in CASES]
    )
    for case, guided in experiments:
        start = time.perf_counter()
        with TemporaryDirectory() as tmp:
            guide = _guide(case[0], guide_cache, Path(tmp), fetch_guides) if guided else None
            values = _case(case, root, Path(tmp), panel, guide, geometry)
        if (
            paired
            and not guided
            and any(
                values[key] != cases[-1][key]
                for key in (
                    "template_sha256",
                    "source_sha256",
                    "selection",
                    "start",
                    "end",
                    "sequence",
                )
            )
        ):
            raise ValueError("Mismatched control and guide input")
        values["elapsed_seconds"] = round(time.perf_counter() - start, 4)
        cases.append(values)
        print(
            case[0],
            case[3],
            values["method"],
            values["status"],
            len(values["candidates"]),
            [
                c.get("symmetry_corrected_rmsd_angstrom")
                for c in values["candidates"]
                if "new_heavy_atoms" in c
            ],
            flush=True,
        )
    return {
        "schema_version": 1,
        "geometry": geometry,
        "cases": cases,
        "scope": "All accepted proposals in search order. Unfitted heavy-atom errors only against deliberately withheld sites. Natural omissions have no experimental coordinates for error measurement. Family or training-set overlap remains possible.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--geometry",
        action="store_true",
        help="Compare independent CCTBX observations across guide, known reference and every candidate.",
    )
    parser.add_argument(
        "--guide-cache", type=Path, help="Run the AFDB controls using this Structure cache."
    )
    parser.add_argument(
        "--paired",
        action="store_true",
        help="Also query the fragment library for each AFDB control.",
    )
    parser.add_argument(
        "--fetch-guides",
        action="store_true",
        help="Permit initial downloads of the pinned AFDB monomers.",
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new report path")
    if (args.paired or args.fetch_guides) and not args.guide_cache:
        parser.error("Choose the destination cache for AlphaFold DB")
    atomic_write_json(
        args.output, run(args.root, args.guide_cache, args.fetch_guides, args.paired, args.geometry)
    )
