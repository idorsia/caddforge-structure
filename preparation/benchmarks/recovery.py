"""Withhold observed standard heavy sites without changing the experimental frame."""

from __future__ import annotations

import argparse
import json
import math
import statistics
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import atomic_write_json, file_sha256
from holdout import masked_file, recovery_errors
from pilot import PANEL, coordinates

from cadd_structure.preparation.config import ModellingConfig, Selection
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.modelling import ModellingWorkflow
from cadd_structure.preparation.operations import versions
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.reconstruction import rebuild
from cadd_structure.preparation.runtime import Output, ReviewRequired
from cadd_structure.preparation.selection import select
from cadd_structure.preparation.validation import (
    STANDARD_BONDS,
    STANDARD_HEAVY,
    chirality,
    missing_atoms,
    residue_geometry,
    structural_issues,
)

# Chain A, PDB author numbering. One site per standard residue type.
TARGETS = {
    "1crn": {1: "THR", 7: "ILE", 9: "ALA", 13: "PHE", 19: "PRO"},
    "1izr": {7: "LYS", 11: "GLN", 13: "MET", 14: "ASP", 24: "ASN"},
    "2lzt": {5: "ARG", 7: "GLU", 20: "TYR", 24: "SER", 28: "TRP"},
    "2dn2": {2: "LEU", 20: "HIS", 104: "CYS"},
    "3ptb": {17: "VAL", 18: "GLY"},
}


def masks(code):
    for number, residue in TARGETS[code].items():
        sidechain = STANDARD_HEAVY[residue] - {"N", "CA", "C", "O"}
        if sidechain:
            yield number, residue, "sidechain", sidechain
            if sidechain - {"CB"}:
                yield number, residue, "distal", sidechain - {"CB"}
        else:
            yield number, residue, "carbonyl", {"O"}
    if code == "1crn":
        yield 1, "THR", "anchor", {"CA"}
        yield 3, "CYS", "linked", {"CB"}
        yield 46, "ASN", "terminal", {"OXT"}


def deposited(path):
    model = load_model(path)
    select(model, Selection(assembly="deposited"))
    return model


def _retained(reference, candidate, withheld, *, reexported=False):
    expected = {k: a for k, a in reference.atoms.items() if k not in withheld}
    actual = {k: a for k, a in candidate.atoms.items() if a.origin == "source"}
    # Portable ProMod3 files renumber rows of _atom_site. The persistent
    # IDs and all measured site fields must survive this re-export.
    if reexported:
        actual = {
            k: a.model_copy(update={"source_id": expected[k].source_id}) if k in expected else a
            for k, a in actual.items()
        }
    if expected != actual or reference.links != candidate.links:
        raise ValueError("A retained observation or a recorded link changed")
    parents = reference.parents
    if any(parents[k].uid != r.uid for k, r in candidate.parents.items() if k in actual):
        raise ValueError("A retained atom was reassigned")
    return len(actual)


def _measure(reference, candidate, label, names, origin):
    result = recovery_errors(reference, candidate, [label], origin=origin)
    original = reference.by_id[label]
    rebuilt = candidate.by_id[label]
    inserted = {a.uid for a in rebuilt.sites if a.origin == origin}
    if len(inserted) != len(names) or any(chirality(rebuilt)) or any(residue_geometry(rebuilt)):
        raise ValueError("Inconsistent reconstruction geometry or site count")

    def length(res, a, b):
        return math.dist(res.by_name[a].xyz, res.by_name[b].xyz)

    length_errors = [
        abs(length(rebuilt, a, b) - length(original, a, b))
        for a, b in STANDARD_BONDS[original.name]
        if a in names or b in names
    ]
    result["max_bond_length_change_angstrom"] = round(max(length_errors), 5)
    result["gross_overlaps"] = [
        finding["ids"]
        for finding in structural_issues(candidate)
        if finding["code"] in {"heavy_overlap", "altloc_overlap"}
        and inserted.intersection(finding["ids"])
    ]
    return result


def _promod3(mask, label, seed, work, row):
    config = ModellingConfig(
        input_path=mask,
        expected_sha256=row["masked_sha256"],
        selection=Selection(assembly="deposited"),
        chain="A",
        sidechains=[label],
        seed=seed,
        max_candidates=1,
        exclude_entries=sorted(TARGETS),
    )
    with TemporaryDirectory(dir=work) as tmp:
        out = Output(Path(tmp))
        ModellingWorkflow(config).execute(config, out)
        report = read_json(out.paths["modelling_report"])
        (member,) = report["members"]
        row["modelling"] = {
            "software": report["software"],
            "projection_sha256": report["plan"]["projection_sha256"],
            "search": report["search"],
            "trials": report["trials"],
            "sha256": member["sha256"],
        }
        return load_model(
            out.root / member["source"],
            "modelled",
            expected=member["sha256"],
            record=out.root / member["source_record"],
        )


def trial(path, reference, spec, work, seed, engine="pdbfixer"):
    number, name, mode, names = spec
    label = f"A:{number}"
    r = reference.by_id[label]
    if r.name != name or any(a.occupancy != 1.0 or a.alt or a.hydrogen for a in r.sites):
        raise ValueError("Unexpected reference chemistry, occupancy or disorder")
    removed = [r.by_name[k] for k in sorted(names)]
    mask = masked_file(path, {a.source_id for a in removed}, work)
    candidate = deposited(mask)
    withheld = {a.uid for a in removed}
    n = _retained(reference, candidate, withheld)
    expected = {} if mode == "terminal" else {label: sorted(names)}
    if {res.uid: values for res, values in missing_atoms(candidate)} != expected:
        raise ValueError("Unexpected initial defects in masked structure")

    row = {
        "mode": mode,
        "residue": label,
        "component": name,
        "seed": seed,
        "withheld": sorted(names),
        "masked_sha256": file_sha256(mask),
        "retained_sites": n,
    }
    started = time.perf_counter()
    try:
        if engine == "promod3":
            candidate = _promod3(mask, label, seed, work, row)
        else:
            rebuild(candidate, seed)
    except ReviewRequired as exc:
        row.update(outcome="review_required", reason=str(exc), issues=exc.issues)
    else:
        if mode in {"linked", "anchor"}:
            raise ValueError("Loss of a linked site or a backbone anchor should require review")
        if mode == "terminal":
            row.update(outcome="deferred_terminal")
        else:
            row.update(outcome="reconstructed")
    row["repair_seconds"] = round(time.perf_counter() - started, 4)
    _retained(reference, candidate, withheld, reexported="modelling" in row)
    added = [
        (res.uid, a.name) for res in candidate.residues for a in res.sites if a.origin != "source"
    ]
    success = row["outcome"] == "reconstructed"
    if sorted(added) != ([(label, k) for k in sorted(names)] if success else []):
        raise ValueError("Unexpected additions or partial commit after review stop")
    if success:
        row.update(
            _measure(
                reference,
                candidate,
                label,
                names,
                "modelled" if engine == "promod3" else "reconstructed",
            )
        )
    return row


def summarize(rows):
    result = {"attempts": len(rows), "outcomes": dict(Counter(row["outcome"] for row in rows))}
    completed = [row for row in rows if row["outcome"] == "reconstructed"]
    if completed:
        corrected = [row["symmetry_corrected_rmsd_angstrom"] for row in completed]
        direct = [row["name_matched_rmsd_angstrom"] for row in completed]
        torsions = [v for row in completed for v in row["chi1_absolute_error_degrees"].values()]
        result.update(
            heavy_sites=sum(row["new_heavy_atoms"] for row in completed),
            median_named_rmsd_angstrom=statistics.median(direct),
            median_symmetry_corrected_rmsd_angstrom=statistics.median(corrected),
            max_symmetry_corrected_rmsd_angstrom=max(corrected),
            permuted=sum(bool(row["permuted_residues"]) for row in completed),
            gross_overlaps=sum(len(row["gross_overlaps"]) for row in completed),
            max_bond_length_change_angstrom=max(
                row["max_bond_length_change_angstrom"] for row in completed
            ),
            torsions=len(torsions),
            median_absolute_chi1_error_degrees=statistics.median(torsions) if torsions else None,
        )
    return result


def paired(left, right):
    """Only compare identical source revisions, masks and seeds."""
    if {left.get("engine"), right.get("engine")} != {"promod3", "pdbfixer"} or left[
        "sources"
    ] != right["sources"]:
        raise ValueError("Reconstruction arms need different engines and identical sources")

    def index(data):
        result = {}
        for row in data["trials"]:
            if row["mode"] not in {"sidechain", "distal"}:
                continue
            key = (row["entry"], row["residue"], row["mode"], row["seed"])
            if key in result:
                raise ValueError("Repeated reconstruction trial")
            result[key] = row
        return result

    first = index(left)
    other = index(right)
    if (
        not first
        or first.keys() != other.keys()
        or any(
            row[key] != other[case][key]
            for case, row in first.items()
            for key in ("component", "masked_sha256", "withheld", "retained_sites")
        )
    ):
        raise ValueError("Reconstruction arms differ in masks or seeds")
    result = {}
    for mode in sorted({item[2] for item in first}):
        both = []
        coverage = Counter()
        for case, a in first.items():
            if case[2] != mode:
                continue
            b = other[case]
            one = a["outcome"] == "reconstructed"
            two = b["outcome"] == "reconstructed"
            if one and two:
                both.append(case)
                coverage["both"] += 1
            elif one or two:
                coverage[(left if one else right)["engine"] + "_only"] += 1
            else:
                coverage["neither"] += 1
        result[mode] = {
            "coverage": dict(coverage),
            "matched": {
                data["engine"]: summarize([items[c] for c in both])
                for data, items in ((left, first), (right, other))
            },
        }
    return result


def run(root, codes, seeds, engine="pdbfixer"):
    fixtures = {x["pdb"]: x for x in json.loads(PANEL.read_text())}
    started = time.perf_counter()
    rows = []
    sources = {}
    for code in codes:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            path = coordinates(fixtures[code], root, False, work)
            reference = deposited(path)
            sources[code] = {
                "sha256": file_sha256(path),
                "waters": sum(r.kind == "water" for r in reference.residues),
                "links": len(reference.links),
            }
            for spec in masks(code):
                if engine == "promod3" and spec[2] not in {"sidechain", "distal"}:
                    continue
                for seed in seeds:
                    row = trial(path, reference, spec, work, seed, engine)
                    rows.append({"entry": code, **row})
                    print(
                        code,
                        row["residue"],
                        seed,
                        row["mode"],
                        row["outcome"],
                        row.get("symmetry_corrected_rmsd_angstrom", row.get("reason", "")),
                        flush=True,
                    )
    groups = sorted({x["mode"] for x in rows})
    return {
        "schema_version": 1,
        "engine": engine,
        "software": versions(),
        "sources": sources,
        "scope": "Same-frame withheld positions, one reference per amino acid. Masks and seeds are paired, not independent observations.",
        "seconds": round(time.perf_counter() - started, 4),
        "summary": {
            mode: summarize([row for row in rows if row["mode"] == mode]) for mode in groups
        },
        "trials": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--entry", nargs="+", choices=tuple(TARGETS), default=tuple(TARGETS))
    parser.add_argument("--engine", choices=("pdbfixer", "promod3"), default="pdbfixer")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1])
    parser.add_argument(
        "--compare-with", type=Path, help="Existing report for the other engine on this exact panel"
    )
    opts = parser.parse_args()
    if (
        len(set(opts.entry)) != len(opts.entry)
        or len(set(opts.seeds)) != len(opts.seeds)
        or not all(1 <= n < 2**31 for n in opts.seeds)
    ):
        parser.error("Select unique entries and unique positive 32-bit seeds")
    if opts.output.exists():
        parser.error("Choose a new output file")
    result = run(opts.fixtures, opts.entry, opts.seeds, opts.engine)
    if opts.compare_with:
        result["comparison_sha256"] = file_sha256(opts.compare_with)
        result["paired"] = paired(result, read_json(opts.compare_with))
    atomic_write_json(opts.output, result)
