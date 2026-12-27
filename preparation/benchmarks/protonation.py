"""Compare RNase A pKa observations and held-out neutron hydrogen geometry."""

from __future__ import annotations

import argparse
import json
import math
import statistics
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import atomic_write_json, file_sha256
from pilot import PANEL, coordinates

from cadd_structure.preparation.config import NetworkConfig, PrepareConfig, Selection
from cadd_structure.preparation.isotopes import attached, exchange_pairs, normalized_name
from cadd_structure.preparation.model import Model, load_model
from cadd_structure.preparation.network import NetworkWorkflow
from cadd_structure.preparation.operations import PrepareWorkflow, versions
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.protonation import predict, states
from cadd_structure.preparation.runtime import Output
from cadd_structure.preparation.selection import select

# Quirk and Raines, Biophys J 1999, Table 1, wild type at 0 mM 3'-UMP.
# The two microscopic constants at a site condition on its partner.
REFERENCE = {
    "article": "https://pubmed.ncbi.nlm.nih.gov/10049337/",
    "table": "https://raineslab.com/sites/default/files/labs/raines/pdfs/Quirk1999.pdf#page=4",
    "method": "1H NMR in D2O, wild-type RNase A, pH* scale",
    "temperature_c": 25,
    "enzyme_mm": 3.5,
    "nacl_m": 0.20,
    "3_prime_ump_mm": 0,
    "scope": "Microscopic solution values. Differences from one structure-based prediction are descriptive. No isotope, buffer or crystal correction. His48 has no estimate in this table.",
}
HISTIDINES = {
    "A:12": [("A:119", True, 5.74, 0.03), ("A:119", False, 6.12, 0.04)],
    "A:119": [("A:12", True, 5.94, 0.02), ("A:12", False, 6.32, 0.03)],
    "A:105": [(None, None, 6.78, 0.01)],
}


def _comparison(prediction):
    histidines = [g for g in prediction["groups"] if g["group"] == "HIS"]
    by_id = {g["residue"]: g for g in histidines}
    if len(by_id) != len(histidines) or set(by_id) != set(HISTIDINES) | {"A:48"}:
        raise ValueError("Unmapped or ambiguous histidine predictions")
    return {
        "reference": REFERENCE,
        "histidines": by_id,
        "networks": prediction["networks"],
        "diagnostics": prediction["engine_warnings"],
        "input_sha256": prediction["input_sha256"],
        "observations": [
            {
                "residue": uid,
                "partner": partner,
                "partner_protonated": state,
                "nmr_pka": value,
                "fit_error": uncertainty,
                "propka_minus_nmr": by_id[uid]["pka"] - value,
            }
            for uid, conditions in HISTIDINES.items()
            for partner, state, value, uncertainty in conditions
        ],
    }


def _mask(path, model, destination):
    # Retain even the original water component IDs. The reference stays private.
    doc = gemmi.cif.read(str(path))
    atoms = model.atoms
    for category in ("_atom_site.", "_atom_site_anisotrop."):
        table = doc.sole_block().find_mmcif_category(category)
        for i in reversed(range(len(table))):
            if atoms["a" + table[i][category + "id"]].hydrogen:
                del table[i]
    doc.write_file(str(destination))
    return destination


def _donors(residue):
    # One proton position per donor. Exclude interchangeable terminal and
    # side-chain amine hydrogens, and atom permutations in methyl groups.
    yield "backbone", "N", "H"
    if residue.name == "HIS":
        yield "histidine", "ND1", "HD1"
        yield "histidine", "NE2", "HE2"
    if residue.name in {"THR", "SER", "TYR"}:
        parent = {"THR": "OG1", "SER": "OG", "TYR": "OH"}[residue.name]
        yield "hydroxyl", parent, "H" + parent[1:]


def _observe(reference, recovered):
    original = reference.atoms
    after = recovered.atoms
    old_parent, new_parent = reference.parents, recovered.parents
    for uid, site in original.items():
        if not site.hydrogen and (site != after[uid] or old_parent[uid].uid != new_parent[uid].uid):
            raise ValueError(f"Heavy site {uid} changed")
    if any(a.origin != "hydrogen" for a in after.values() if a.hydrogen):
        raise ValueError("Unexpected addition during hydrogen recovery")
    if {uid for uid, a in original.items() if not a.hydrogen} != {
        uid for uid, a in after.items() if not a.hydrogen
    }:
        raise ValueError("Different heavy atom inventories")
    by_id = recovered.by_id
    for r in reference.residues:
        if r.kind != "protein":
            continue
        pairs = {p["name"]: p for p in exchange_pairs(r)}
        for category, parent, name in _donors(r):
            observed = [a for a in r.sites if a.hydrogen and normalized_name(a) == name]
            if not observed:
                continue
            row = {"residue": r.uid, "class": category, "parent": parent, "hydrogen": name}
            heavy = r.by_name[parent]
            if name in pairs:
                if pairs[name]["parent"] != heavy.uid:
                    raise ValueError("Conflicting isotope parent")
            elif len(observed) != 1 or observed[0].occupancy != 1:
                yield {**row, "excluded": "unresolved occupancy or exchange"}
                continue
            if any(not attached(heavy, a) for a in observed):
                yield {**row, "excluded": "ambiguous source bond"}
                continue
            site = by_id[r.uid].by_name.get(name)
            if not site or not site.hydrogen or not attached(heavy, site):
                yield {**row, "excluded": "missing or mismatched recovered bond"}
                continue
            distances = []
            for source in observed:
                angle = gemmi.calculate_angle(
                    gemmi.Position(*source.xyz),
                    gemmi.Position(*heavy.xyz),
                    gemmi.Position(*site.xyz),
                )
                distances.append(
                    {
                        "uid": source.uid,
                        "isotope": source.element,
                        "weight": source.occupancy,
                        "distance_angstrom": math.dist(source.xyz, site.xyz),
                        "angle_degrees": math.degrees(angle),
                    }
                )
            yield {**row, "generated": site.uid, "observations": distances}


def _metrics(rows):
    group = [row["observations"] for row in rows if "observations" in row]

    def values(key):
        return [
            math.fsum(s["weight"] * s[key] ** 2 for s in measurements) for measurements in group
        ]

    result = {"eligible": len(rows), "compared": len(group)}
    if group:
        result.update(
            rmsd_angstrom=math.sqrt(statistics.mean(values("distance_angstrom"))),
            rms_angle_degrees=math.sqrt(statistics.mean(values("angle_degrees"))),
            median_site_rms_angle_degrees=statistics.median(
                math.sqrt(v) for v in values("angle_degrees")
            ),
        )
    return result


def _network(source, model, reference, before, work):
    """Score each available locked-geometry proposal, never the engine output."""
    checksum = file_sha256(source)
    config = NetworkConfig(
        bundle=source, engine="pdb2pqr", scope="complex", expected_sha256=checksum
    )
    out = Output(work)
    NetworkWorkflow(config).execute(config, out)
    report = read_json(out.paths["network_report"])
    if report["applied_edits"] or file_sha256(source) != checksum:
        raise ValueError("Analysis altered the prepared package")
    review = report["hydroxyl_review"]
    result = {
        "whole_structure": report["proposal"]["status"],
        "conflicts": report["proposal"]["conflicts"],
        "execution": report["proposal"]["execution"],
        "review_status": review["status"],
        "reason": review.get("reason"),
        "proposals": len(review["candidates"]),
    }
    if not review["candidates"]:
        return result
    copy = model.model_copy(deep=True)
    atoms = copy.atoms
    changed = set()
    for row in review["candidates"]:
        uid = row["site"]
        if (
            uid in changed
            or atoms[uid].origin != "hydrogen"
            or list(atoms[uid].xyz) != row["xyz_before"]
        ):
            raise ValueError("Changed or repeated baseline hydrogen")
        changed.add(uid)
        atoms[uid].xyz = tuple(row["xyz_after"])
    previous = [r for r in before if r.get("generated") in changed]
    proposed = [r for r in _observe(reference, copy) if r.get("generated") in changed]
    if (
        not previous
        or any(r["class"] != "hydroxyl" for r in previous)
        or [r["generated"] for r in previous] != [r["generated"] for r in proposed]
    ):
        raise ValueError("Unpaired hydroxyl evaluation")
    gains = [
        _metrics([a])["rms_angle_degrees"] - _metrics([b])["rms_angle_degrees"]
        for a, b in zip(previous, proposed, strict=True)
    ]
    result.update(
        before=_metrics(previous),
        proposed=_metrics(proposed),
        sites=proposed,
        smaller_angle_count=sum(v > 0 for v in gains),
        larger_angle_count=sum(v < 0 for v in gains),
        equal_angle_count=sum(v == 0 for v in gains),
        median_angle_reduction_degrees=statistics.median(gains),
    )
    return result


def _trial(masked, reference, locked, work, seed, network):
    started = time.perf_counter()
    config = PrepareConfig(
        input_path=masked,
        selection=Selection(assembly="deposited"),
        seed=seed,
        residue_states=locked,
        hydrogen_placement="md",
        termini_policy="charged",
    )
    out = Output(work)
    PrepareWorkflow(config).execute(config, out)
    decisions = read_json(out.paths["protonation_states"])
    if any(decisions[uid]["state"] != state for uid, state in locked.items()):
        raise ValueError("A reviewed residue was reassigned")
    model = Model.model_validate_json(out.paths["model"].read_bytes())
    rows = list(_observe(reference, model))
    proposal = (
        _network(
            out.paths["prepared_package"], model, reference, rows, work.parent / f"network-{seed}"
        )
        if network
        else None
    )
    return {
        "seed": seed,
        "seconds": time.perf_counter() - started,
        "hydroxyl_study": proposal,
        "prepared_sha256": file_sha256(out.paths["prepared_mmcif"]),
        "waters": out.metrics["waters"],
        "summary": {
            key: _metrics([row for row in rows if row["class"] == key])
            for key in sorted({row["class"] for row in rows})
        },
        "sites": rows,
    }


def run(root, seeds, network=False):
    fixtures = {row["pdb"]: row for row in read_json(PANEL)}
    results = {}
    for code in ("3a1r", "4fc1"):
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            path = coordinates(fixtures[code], root, False, work)
            original = load_model(path)
            select(original, Selection(assembly="deposited"))
            decisions, _ = states(original, {})
            locked = {uid: d["state"] for uid, d in decisions.items() if d["parent"] == "HIS"}
            masked = _mask(path, original, work / "masked.cif")
            record = {
                "source_sha256": file_sha256(path),
                "masked_sha256": file_sha256(masked),
                "reviewed_states": locked,
                "replicates": [],
            }
            if code == "3a1r":
                if set(locked) != {"A:12", "A:48", "A:105", "A:119"} or set(locked.values()) != {
                    "HIP"
                }:
                    raise ValueError("Unexpected deposited histidine evidence")
                record["comparison"] = _comparison(predict(original, work / "rnase.pka", 6.2))
            for seed in seeds:
                trial = _trial(masked, original, locked, work / str(seed), seed, network)
                print(code, seed, json.dumps(trial["summary"]), flush=True)
                record["replicates"].append(trial)
            results[code] = record
    return {
        "schema_version": 1,
        "software": versions(),
        "cases": results,
        "scope": "Conditional geometry recovery using charged termini and deposited histidine states. All H and D rows withheld including solvent. Only protein positions are scored. Every chemical site has equal weight, with occupancy weighting within a complementary H/D pair.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--network",
        action="store_true",
        help="Also evaluate every eligible PDB2PQR hydroxyl proposal in memory.",
    )
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    args = parser.parse_args()
    if args.output.exists() or len(set(args.seeds)) != len(args.seeds):
        parser.error("Use a new report name and distinct seeds")
    atomic_write_json(args.output, run(args.root, args.seeds, args.network))
