"""Chemical and structural quality control of predicted poses.

Classes:

- ``fatal``: chemical identity or receptor identity errors. Retained for audit,
  excluded from downstream use.
- ``repairable``: identity is intact, but geometry checks fail (for example
  internal or protein-ligand clashes). Suitable for minimization.
- ``identity_only``: identity passed and geometry checks were disabled.
- ``plausible``: identity and geometry checks passed.

PoseBusters runs after bond orders are restored from the authoritative template.
"""

from __future__ import annotations

import logging
import sys
from dataclasses import dataclass, field
from pathlib import Path
from threading import Lock
from typing import Any, Literal

logger = logging.getLogger(__name__)

QCClass = Literal["fatal", "repairable", "plausible", "identity_only", "not_assessed"]
# PoseBusters columns describing whether the inputs could be read at all; a
# failure there is an infrastructure problem, not a geometry finding.
_LOADING_CHECKS = {"mol_pred_loaded", "mol_cond_loaded", "mol_true_loaded"}
# PoseBusters swaps a process-wide RDKit handler. Parallel QC uses separate
# processes, but calls sharing an interpreter must not interleave these swaps.
_POSEBUSTERS_LOCK = Lock()


@dataclass
class QCOutcome:
    """Classification and the checks that produced it."""

    qc_class: QCClass
    flags: list[str] = field(default_factory=list)
    checks: dict[str, Any] = field(default_factory=dict)
    geometry_qc: Literal["assessed", "disabled", "not_assessed"] = "not_assessed"


def classify(
    *,
    fatal: list[str],
    pose_path: Path | None,
    receptor_path: Path | None,
    run_posebusters: bool,
) -> QCOutcome:
    """Classify one pose.

    Args:
        fatal: Fatal identity problems found before geometry checks.
        pose_path: Mapped pose SDF (absent when mapping failed).
        receptor_path: Receptor PDB of the same prediction.
        run_posebusters: Execute PoseBusters ``dock`` checks.

    Returns:
        QCOutcome: Class, failed-check flags and raw check values.
    """
    if fatal:
        return QCOutcome("fatal", flags=list(fatal))
    if not run_posebusters:
        return QCOutcome("identity_only", flags=["posebusters_not_run"], checks={"posebusters": "not_run"},
                         geometry_qc="disabled")
    if pose_path is None or receptor_path is None:
        raise ValueError("PoseBusters requires a pose and its receptor")
    checks = posebusters_checks(pose_path, receptor_path)
    loading = [name for name in _LOADING_CHECKS if checks.get(name) is False]
    if loading:
        raise ValueError(f"PoseBusters could not load input structures: {', '.join(sorted(loading))}")
    failed = sorted(name for name, value in checks.items() if value is False)
    return QCOutcome("repairable" if failed else "plausible", flags=failed, checks=checks, geometry_qc="assessed")


def _restore_stream(handler: logging.StreamHandler, stream) -> None:
    """StreamHandler.setStream flushes the old target, even if its job has closed it."""
    handler.acquire()
    try:
        if getattr(handler.stream, "closed", False):
            handler.stream = stream
        else:
            handler.setStream(stream)
    finally:
        handler.release()


def posebusters_checks(pose_path: Path, receptor_path: Path) -> dict[str, Any]:
    """Run PoseBusters ``dock`` checks and return boolean results by check name."""
    from posebusters import PoseBusters
    from rdkit import log_handler

    # PoseBusters 0.6.5 leaves this handler attached to the current sys.stderr.
    # A local worker redirects stderr to a temporary file for each job.
    with _POSEBUSTERS_LOCK:
        previous = log_handler.stream
        if getattr(previous, "closed", False):
            previous = sys.stderr
            _restore_stream(log_handler, previous)
        try:
            table = PoseBusters(config="dock").bust(
                mol_pred=pose_path, mol_cond=receptor_path, full_report=False
            )
        finally:
            _restore_stream(log_handler, previous)
    if len(table) != 1:
        raise RuntimeError(f"PoseBusters returned {len(table)} rows for one pose")
    row = table.iloc[0].to_dict()
    import numpy as np

    return {
        str(key): bool(value) if isinstance(value, (bool, np.bool_)) else value
        for key, value in row.items()
    }
