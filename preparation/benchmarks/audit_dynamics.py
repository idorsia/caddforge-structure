"""Recompute startup measurements from saved 1ROB trajectories and a pinned parent."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory

from caddforge.core.filesystem import file_sha256
from case_1rob import prepare
from dynamics import measure, replica_directory
from transport import check_abfe, check_reader, check_redocking

from cadd_structure.preparation.package import read_json, unpack

ARTIFACTS = {
    "simulation_manifest": "simulation-manifest.json",
    "trajectory": "traj.xtc",
    "topology": "topology.json",
    "state_data": "state-data.csv",
    "prepared_structure": "complex_prepared.pdb",
    "minimized_structure": "complex_minimized.pdb",
}


def check_manifest(manifest, row, steps):
    """This control permits a single uninterrupted segment per replica."""
    count = steps // 50
    fields = {
        "version": 1,
        "seed": row["seed"],
        "job_id": row["job_id"],
        "preparation_mode": "solvate",
        "trajectory_format": "xtc",
        "time_unit": "ps",
        "coordinate_unit": "nm",
        "step_size_fs": 2,
        "report_interval_steps": 50,
    }
    if (
        any(manifest[k] != value for k, value in fields.items())
        or row["step_fs"] != 2
        or row["steps"] != steps
        or row.get("md_status") != "COMPLETED"
        or "error" in row
        or len(manifest["segments"]) != 1
        or len(manifest["sources"]) != 1
    ):
        raise ValueError("Replica manifest, sampling interval or status changed")
    segment = manifest["segments"][0]
    source = manifest["sources"][0]
    if (
        segment["initial_step"] != 0
        or segment["final_step"] != steps
        or segment["frame_start"] != 0
        or segment["frame_stop"] != count
        or segment["checkpoint"] is not None
        or not math.isclose(segment["first_time_ps"], 0.1)
        or source["source_job_id"] != row["job_id"]
        or source["trajectory_format"] != "xtc"
        or len(source["frame_time_segments"]) != 1
    ):
        raise ValueError("Unexpected trajectory segment")
    times = source["frame_time_segments"][0]
    if (
        times["first_frame"] != 0
        or times["stop_frame"] != count
        or not math.isclose(times["first_time_ps"], 0.1)
        or not math.isclose(times["interval_ps"], 0.1)
    ):
        raise ValueError("Unexpected trajectory times")


def describe(row):
    """Give descriptive within-replica statistics without treating frames as independent."""
    frames = row["frames"]
    fields = (
        "ca_rmsd_angstrom",
        "ligand_heavy_rmsd_angstrom",
        "original_water_distance_angstrom",
        "nearest_water_distance_angstrom",
        "temperature_kelvin",
        "density_g_ml",
    )
    if not frames or len(frames) * 50 != row["steps"]:
        raise ValueError("Missing startup measurements")
    for i, f in enumerate(frames, 1):
        if (
            f["step"] != 50 * i
            or not math.isclose(f["time_ps"], 0.1 * i, abs_tol=1e-5)
            or not all(math.isfinite(value) for value in f.values())
            or any(f[k] < 0 for k in fields)
            or f["nearest_water_distance_angstrom"] > f["original_water_distance_angstrom"] + 1e-8
        ):
            raise ValueError("Invalid frame time, measurement or hydration distance")
    substitutions = [f for f in frames if f["nearest_water_oxygen_index"] != row["oxygen_index"]]
    last = frames[-10:]
    return {
        "seed": row["seed"],
        "seconds": row["elapsed_seconds"],
        "attempt": row.get("attempt", 1),
        "frames": len(frames),
        "last_time_ps": frames[-1]["time_ps"],
        "last_window_frames": len(last),
        "mean_last_window": {k: fmean(f[k] for f in last) for k in fields},
        "maximum": {k: max(f[k] for f in frames) for k in fields},
        "final": {k: frames[-1][k] for k in fields},
        "retained_waters": row["retained_waters"],
        "system_sites": row["solvation"]["system_sites"],
        "original_oxygen_nearest_frames": len(frames) - len(substitutions),
        "first_other_oxygen_nearest_ps": substitutions[0]["time_ps"] if substitutions else None,
    }


def audit(work, expected, seeds, steps, *, docking=None, abfe=None):
    report = read_json(work / "report.json")
    if [r["seed"] for r in report["replicas"]] != seeds or len(set(seeds)) != len(seeds):
        raise ValueError("Missing, duplicate or unexpected replica")
    with TemporaryDirectory() as temporary:
        scratch = Path(temporary)
        parent = prepare(
            None, scratch / "parent", canonical=(work / "canonical" / "prepared.zip", expected)
        )
        package = work / "derivative" / "prepared.zip"
        child = unpack(package, scratch / "child", report["package_sha256"])
        if report.get("canonical_sha256", expected) != expected:
            raise ValueError("Unexpected simulation parent or derivative")
        handoff = check_reader(parent, child, work / "checked", "md/plain-md")
        controls = {
            "md": {"package_sha256": child.sha256, "waters": len(handoff["retained_waters"])}
        }
        if docking is not None:
            controls["docking"] = check_redocking(parent, docking, scratch / "redocking")
        if abfe is not None:
            controls["fep"] = check_abfe(parent, abfe, scratch / "abfe")
        rows = []
        for row in report["replicas"]:
            directory = replica_directory(work, row["seed"], row.get("attempt", 1))
            root = directory / "md" / "results" / "output"
            paths = {k: root / name for k, name in ARTIFACTS.items()}
            if {k: file_sha256(p) for k, p in paths.items()} != row["sha256"]:
                raise ValueError("Plain MD outputs changed")
            manifest = read_json(paths["simulation_manifest"])
            check_manifest(manifest, row, steps)
            metrics = measure(
                {**child.paths, "prepared_package": package},
                paths,
                scratch / str(row["seed"]),
                steps,
                include_contacts=True,
            )
            contacts = metrics.pop("polar_contacts")
            if any(row[key] != value for key, value in metrics.items() if key != "frames"):
                raise ValueError("Solvation or atom identity evidence changed")
            for old, new in zip(row["frames"], metrics["frames"], strict=True):
                if old.keys() != new.keys() or any(
                    not math.isclose(old[k], v, rel_tol=1e-10, abs_tol=1e-8) for k, v in new.items()
                ):
                    raise ValueError("Recomputed trajectory measurements differ")
            rows.append(
                {**describe(row), "software": manifest["software"], "polar_contacts": contacts}
            )
    return {
        "schema_version": 1,
        "canonical_sha256": expected,
        "package_sha256": child.sha256,
        "scope": report["scope"],
        "fit": report["fit"],
        "controls": controls,
        "replicas": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--expected-sha256", required=True, help="Trusted canonical package digest")
    parser.add_argument("--docking", type=Path, help="Also verify paired redocking inputs")
    parser.add_argument("--abfe", type=Path, help="Also verify the ABFE setup inputs")
    parser.add_argument("--seeds", nargs="+", type=int, default=[41, 83, 127])
    parser.add_argument("--steps", type=int, default=500)
    args = parser.parse_args()
    if args.steps < 50 or args.steps % 50 or any(not 0 < x < 2**31 for x in args.seeds):
        parser.error("Use a positive multiple of 50 steps and positive 32-bit seeds")
    print(
        json.dumps(
            audit(
                args.work.resolve(),
                args.expected_sha256,
                args.seeds,
                args.steps,
                docking=args.docking,
                abfe=args.abfe,
            ),
            allow_nan=False,
            indent=2,
        )
    )
