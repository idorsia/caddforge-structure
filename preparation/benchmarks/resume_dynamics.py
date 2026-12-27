"""Finish an interrupted startup panel after the previous runner has stopped.

Reread all completed trajectories. Never change them, combine segments,
rerun a reported failure or reuse partial output as an initial condition.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_dynamics import audit
from dynamics import simulate
from transport import READER_FILES

from cadd_structure.preparation.package import read_json, unpack


def remaining(report, requested, steps):
    rows = report["replicas"]
    if (
        len(set(requested)) != len(requested)
        or any(not 0 < seed < 2**31 for seed in requested)
        or not requested
        or [r["seed"] for r in rows] != requested[: len(rows)]
        or steps < 50
        or steps % 50
        or any(
            r["steps"] != steps or "error" in r or r.get("md_status") != "COMPLETED" for r in rows
        )
    ):
        raise ValueError("Expected distinct seeds, a complete prefix and the same sampling length")
    return requested[len(rows) :]


def resume(work, expected, seeds, steps):
    report = read_json(work / "report.json")
    pending = remaining(report, seeds, steps)
    completed = [r["seed"] for r in report["replicas"]]
    audit(work, expected, completed, steps)
    if read_json(work / "report.json") != report:
        raise ValueError("Report changed while checking the input panel")
    if not pending:
        return report
    checked = {role: work / "checked" / name for role, name in READER_FILES["md"].items()}
    checked["reference_ligand"] = work / "checked" / "reference.sdf"
    package = work / "derivative" / "prepared.zip"
    with TemporaryDirectory() as temp:
        child = unpack(package, Path(temp) / "child", report["package_sha256"])
        report["canonical_sha256"] = expected
        derivative = {**child.paths, "prepared_package": package}
        return simulate(work, derivative, checked, report, pending, steps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--expected-sha256", required=True, help="Trusted canonical digest")
    parser.add_argument("--seeds", nargs="+", type=int, required=True, help="Entire ordered panel")
    parser.add_argument("--steps", type=int, required=True)
    args = parser.parse_args()
    report = resume(args.work.resolve(), args.expected_sha256, args.seeds, args.steps)
    if any("error" in entry for entry in report["replicas"]):
        raise SystemExit(1)
