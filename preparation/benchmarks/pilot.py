"""Run the pinned observation and corruption pilot, offline by default."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import atomic_write_json, file_sha256

from cadd_structure.preparation.acquisition import decode, resolve
from cadd_structure.preparation.config import FetchConfig, Selection
from cadd_structure.preparation.formats import mmcif
from cadd_structure.preparation.isotopes import summary as isotope_summary
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.operations import versions
from cadd_structure.preparation.protonation import states
from cadd_structure.preparation.reconstruction import rebuild
from cadd_structure.preparation.runtime import ReviewRequired, digest
from cadd_structure.preparation.selection import select
from cadd_structure.preparation.validation import structural_issues
from cadd_structure.preparation.waters import annotate

PANEL = Path(__file__).with_name("pilot.json")
COMPONENTS = Path(__file__).with_name("components.json")
COEFFICIENTS = Path(__file__).with_name("coefficients.json")


def stage_fixtures(root: Path, *, fetch: bool, density=False, shared_cache=None):
    """Materialize immutable pinned fixtures. Never replace an existing input."""
    root.mkdir(parents=True, exist_ok=True)
    coordinates = [
        (f["pdb"], "coordinates", ".cif.gz", f["sha256"]) for f in json.loads(PANEL.read_text())
    ]
    components = [
        (code, "ccd", ".cif", sha) for code, sha in json.loads(COMPONENTS.read_text()).items()
    ]
    maps = (
        [
            (code, kind, "." + kind[4:].replace("_", "-") + ".cif.gz", sha)
            for code, kinds in json.loads(COEFFICIENTS.read_text()).items()
            for kind, sha in kinds.items()
        ]
        if density
        else []
    )
    for code, resource, suffix, sha in coordinates + components + maps:
        path = root / (code + suffix)
        if not path.exists():
            raw, _ = resolve(
                FetchConfig(
                    identifier=code,
                    resource=resource,
                    cache_dir=root / "cache",
                    shared_cache_dir=shared_cache,
                    offline=not fetch,
                    expected_sha256=sha,
                )
            )
            with TemporaryDirectory(dir=root) as directory:
                pending = Path(directory) / "object"
                pending.write_bytes(raw)
                if file_sha256(pending) != sha:
                    raise ValueError("Unexpected fixture digest for " + code)
                os.link(pending, path)
        if file_sha256(path) != sha:
            raise ValueError(f"Unexpected {path.name} revision. Review before changing the pin")


def coordinates(fixture, root, fetch, work, *, shared_cache=None):
    identifier = fixture["pdb"]
    name = identifier + ".cif.gz"
    path = root / name
    if not path.exists():
        raw, _ = resolve(
            FetchConfig(
                identifier=identifier,
                expected_sha256=fixture["sha256"],
                offline=not fetch,
                cache_dir=root / "cache",
                shared_cache_dir=shared_cache,
            )
        )
        path = work / name
        path.write_bytes(raw)
    if file_sha256(path) != fixture["sha256"]:
        raise ValueError(
            f"{identifier} is a different revision. Review changes before updating the panel"
        )
    return path


def path_controls(model, water, spacings):
    """Compare mesh resolutions on resolved models, retaining inconclusive cases."""
    from cadd_structure.preparation.probe_paths import evaluate

    if any(row["code"] == "altloc_choice" for row in model.issues):
        return {"status": "unresolved_alternatives"}
    if not water:
        return {"status": "no_water"}
    runs = []
    for spacing in spacings:
        report = evaluate(model, sorted(water), spacing)
        rows = report.pop("waters")
        paths = {}
        for uid, item in rows.items():
            if "direct_access" in water[uid] and item["status"] != "ambiguous_site":
                direct = water[uid]["direct_access"]
                if item.get("direct_rays") != direct.get("clear_paths"):
                    raise ValueError("Direct access changed during the path check")
            if item["status"] == "grid_path":
                paths[uid] = item
        counts = dict(Counter(row["status"] for row in rows.values()))
        runs.append({**report, "counts": counts, "grid_paths": paths})
    changed = set.union(*(set(r["grid_paths"]) for r in runs)) - set.intersection(
        *(set(r["grid_paths"]) for r in runs)
    )
    return {"status": "checked", "runs": runs, "spacing_sensitive_sites": sorted(changed)}


def observe(fixture, path, *, exposure, probe_grid=()):
    started = time.perf_counter()
    raw = path.read_bytes()
    block = gemmi.cif.read_string(decode(raw)).sole_block()
    sites = block.get_mmcif_category("_atom_site.")
    if len(sites["id"]) != fixture["sites"]:
        raise ValueError("Unexpected deposited site count")
    revision = list(block.find_values("_pdbx_audit_revision_history.revision_date"))[-1]
    if revision != fixture["revision"]:
        raise ValueError("Unexpected deposited revision")
    model = load_model(path, expected=fixture["sha256"], inventory=True)
    select(model, Selection(assembly="deposited"), preview=True)
    original = [(uid, a.model_dump(mode="json")) for uid, a in model.atoms.items()]
    if len(model.links) != fixture["links"] or len(original) != fixture["sites"]:
        raise ValueError("Changed site or link inventory during inspection")
    assignments, problems = states(model, {}, preview=True)
    if "isotopes" in fixture:
        report = isotope_summary(model)
        if not report or fixture["isotopes"] != {
            **report["observed_counts"],
            "exchange_pairs": len(report["exchange_pairs"]),
            "negative_occupancy": len(report["negative_occupancy"]),
        }:
            raise ValueError("Changed isotope observation inventory")
        if any(
            site["site"] in report["negative_occupancy"]
            for row in assignments.values()
            for site in row["observed_protons"]
        ):
            raise ValueError("Signed occupancy counted as resolved proton evidence")
    findings = list(structural_issues(model)) + problems
    water = annotate(model, exposure=exposure)
    access = path_controls(model, water["waters"], probe_grid) if probe_grid else None
    sources = {uid for uid, r in model.by_id.items() if r.kind == "water"}
    if sources != water["waters"].keys() or len(sources) != fixture["waters"] or water["removed"]:
        raise ValueError("Changed the selected experimental water inventory")
    # Independently check serials and unrounded coordinates at the archival boundary.
    exported = gemmi.cif.read_string(mmcif(model)).sole_block()
    index = list(exported.find_values("_caddforge_site.atom_uid"))
    by_id = model.atoms
    if set(index) != set(by_id) or len(index) != len(original):
        raise ValueError("Missing or duplicated persistent atom ID")
    for offset, serial in enumerate(sites["id"]):
        site = by_id["a" + serial]
        if (
            site.source_id != serial
            or site.element.upper() != sites["type_symbol"][offset].upper()
            or site.occupancy != float(sites["occupancy"][offset])
            or (site.alt or False) != sites["label_alt_id"][offset]
            or site.xyz != tuple(float(sites["Cartn_" + c][offset]) for c in "xyz")
        ):
            raise ValueError("Observation changed during selection or inspection")
    if original != [(uid, a.model_dump(mode="json")) for uid, a in model.atoms.items()] or digest(
        path.read_bytes()
    ) != digest(raw):
        raise ValueError("Inspection mutated source data")
    return {
        **fixture,
        "retained": len(sources),
        **({"probe_paths": access} if access else {}),
        "issues": dict(Counter(row["code"] for row in findings)),
        "review_required": any(row["severity"] in {"error", "review"} for row in findings),
        "water_labels": dict(
            Counter(label for row in water["waters"].values() for label in row["labels"])
        ),
        "inspection_seconds": round(time.perf_counter() - started, 4),
    }


def withhold(path, uid, names):
    started = time.perf_counter()
    model = load_model(path)
    select(model, Selection(assembly="deposited"))
    residue = model.by_id[uid]
    removed = {key: residue.by_name[key].xyz for key in names}
    residue.sites = [a for a in residue.sites if a.name not in removed]
    before = {uid: a.xyz for uid, a in model.atoms.items()}
    try:
        rebuild(model, seed=1)
        errors = {name: math.dist(xyz, residue.by_name[name].xyz) for name, xyz in removed.items()}
        result = {
            "outcome": "recovered",
            "error_angstrom": errors,
            "rmsd_angstrom": math.sqrt(sum(v**2 for v in errors.values()) / len(errors)),
        }
    except ReviewRequired as exc:
        result = {"outcome": "review_required", "reason": str(exc)}
    after = model.atoms
    if any(after[key].xyz != xyz for key, xyz in before.items()):
        raise ValueError("Reconstruction moved a retained source site")
    if "CA" in removed and result["outcome"] != "review_required":
        raise ValueError("Backbone anchor loss should require scientific review")
    return {
        **result,
        "residue": uid,
        "withheld": names,
        "seconds": round(time.perf_counter() - started, 4),
    }


def run(
    root: Path,
    *,
    fetch=False,
    shared_cache=None,
    exposure=False,
    recovery=False,
    probe_grid=(),
    progress=None,
):
    cases = []
    record = {
        "schema_version": 1,
        "software": versions(),
        "exposure": exposure,
        "cases": cases,
        "scope": "Deposited model, observation preservation and review gates. The generated panel is not expert ground truth.",
    }
    for fixture in json.loads(PANEL.read_text()):
        with TemporaryDirectory() as tmp:
            path = coordinates(fixture, root, fetch, Path(tmp), shared_cache=shared_cache)
            result = observe(fixture, path, exposure=exposure, probe_grid=probe_grid)
            if recovery and fixture["pdb"] == "1crn":
                result["withheld"] = [
                    withhold(path, uid, names)
                    for uid, names in (
                        ("A:1", ["OG1"]),
                        ("A:7", ["CD1"]),
                        ("A:1", ["CB", "OG1", "CG2"]),
                        ("A:1", ["CA"]),
                    )
                ]
            cases.append(result)
            if progress:
                progress(result)
    record["summary"] = {
        "structures": len(cases),
        "waters": sum(item["retained"] for item in cases),
        "sites": sum(item["sites"] for item in cases),
        "review_required": sum(item["review_required"] for item in cases),
    }
    if probe_grid:
        checked = [
            item["probe_paths"] for item in cases if item["probe_paths"]["status"] == "checked"
        ]
        record["summary"]["probe_paths"] = {
            "structures_checked": len(checked),
            "spacing_sensitive_sites": sum(len(p["spacing_sensitive_sites"]) for p in checked),
            "by_spacing": {
                str(spacing): dict(
                    sum((Counter(p["runs"][i]["counts"]) for p in checked), Counter())
                )
                for i, spacing in enumerate(probe_grid)
            },
        }
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, required=True, help="Fixture files or a parent directory for cache/"
    )
    parser.add_argument(
        "--shared-cache", type=Path, help="Read pinned objects from a separate read-only cache"
    )
    parser.add_argument(
        "--fetch", action="store_true", help="Allow fetching missing pinned entries from RCSB"
    )
    parser.add_argument(
        "--stage",
        action="store_true",
        help="Materialize all pinned coordinates and CCD files under --root for pytest",
    )
    parser.add_argument(
        "--exposure",
        action="store_true",
        help="Include oxygen area and sampled direct probe access",
    )
    parser.add_argument(
        "--probe-grid",
        nargs="+",
        type=float,
        default=[],
        help="Check static water access with each grid spacing in angstroms on conformer-resolved entries",
    )
    parser.add_argument(
        "--recovery", action="store_true", help="Run controlled PDBFixer corruptions"
    )
    parser.add_argument(
        "--density", action="store_true", help="Also stage both 3PTB validation coefficient files"
    )
    parser.add_argument("--output", type=Path, required=True, help="New output report path")
    args = parser.parse_args()
    if any(not 0.4 <= s <= 1 for s in args.probe_grid) or len(set(args.probe_grid)) != len(
        args.probe_grid
    ):
        parser.error("Select distinct spacings in the range 0.4 to 1 angstrom")
    if args.output.exists():
        parser.error("Choose a new report path")
    if args.stage or args.density:
        stage_fixtures(
            args.root, fetch=args.fetch, density=args.density, shared_cache=args.shared_cache
        )
    data = run(
        args.root,
        fetch=args.fetch,
        shared_cache=args.shared_cache,
        exposure=args.exposure,
        recovery=args.recovery,
        probe_grid=args.probe_grid,
        progress=lambda row: print(
            row["pdb"],
            row["retained"],
            "waters checked in",
            row["inspection_seconds"],
            "s",
            file=sys.stderr,
            flush=True,
        ),
    )
    atomic_write_json(args.output, data)
    print(json.dumps(data["summary"], indent=2))
