"""Optional CCTBX geometry assessments on a private, reversible protein projection."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from .formats import ProjectionError, project
from .isotopes import analysis_copy
from .model import PARENTS, Model
from .package import read_json
from .runtime import Output, ReviewRequired, canonical_json, digest
from .views import Views

FIELDS = {
    "ramachandran": ("rama_type", "res_type", "phi", "psi", "score"),
    "rotamers": ("evaluation", "rotamer_name", "chi_angles", "score", "incomplete"),
    "peptide_omega": ("omega_type", "omega", "is_nontrans"),
    "cb_deviation": ("deviation", "dihedral_NABB"),
}
SCOPE = (
    "CCTBX assessments on the protein PDB projection only. Angles are in degrees, distances in angstroms. "
    "Outlier flags, categories and scores are native to each validator. No changes are applied."
)


def _protein(model):
    # CCTBX recognizes standard amino acid names. This temporary projection
    # may translate aliases, but never feeds a downstream simulation.
    copy = model.model_copy(deep=True)
    aliases = {}
    for residue in copy.residues:
        if residue.kind == "protein" and residue.name in PARENTS:
            aliases[residue.uid] = [residue.name, PARENTS[residue.name]]
            residue.name = PARENTS[residue.name]
    return project(copy, protein_only=True), aliases


def _isolated(checks, data, scratch):
    python = os.environ.get("CADD_STRUCTURE_CCTBX_PYTHON", sys.executable)
    if not Path(python).is_absolute():
        raise ValueError("CADD_STRUCTURE_CCTBX_PYTHON must be an absolute path")
    worker = Path(__file__).resolve().with_name("_cctbx.py")
    with TemporaryDirectory(dir=scratch) as tmp:
        root = Path(tmp)
        (root / "input.pdb").write_bytes(data)
        try:
            proc = subprocess.run(
                [python, "-I", str(worker), *checks],
                cwd=root,
                timeout=600,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {"unavailable": f"CCTBX worker unavailable: {exc}"}
        if proc.returncode != 0:
            return {
                "unavailable": f"Isolated CCTBX worker exited {proc.returncode}. "
                + proc.stderr.decode(errors="replace")[-600:]
            }
        raw = read_json(root / "results.json")
        if raw["sha256"] != digest(data):
            raise ValueError("CCTBX response identifies a different protein projection")
        return raw


def _key(row, prefix=""):
    chain = row["chain_id"].strip()
    number = int(row[prefix + "resseq"])
    insertion = row[prefix + "icode"].strip()
    if row.get(prefix + "altloc", "").strip():
        raise ValueError("CCTBX returned an unresolved alternate identifier")
    return f"{chain}:{number}" + (":" + insertion if insertion else "")


def _mapped(check, rows, by_id, projected):
    reverse = {p: key for key, p in projected.residues.items()}
    observations = {}

    def residue(raw, prefix=""):
        key = _key(raw, prefix)
        if key not in reverse:
            raise ValueError(f"Unmapped CCTBX residue: {key}")
        r = by_id[reverse[key]]
        if PARENTS.get(r.name, r.name) != raw[prefix + "resname"].strip():
            raise ValueError(f"CCTBX residue identity changed at {r.uid}")
        return r

    for raw in rows:
        r = residue(raw)
        if r.uid in observations:
            raise ValueError(f"Repeated {check} assessment for {r.uid}")
        item = {
            "residue": r.uid,
            "source_component": r.name,
            "site_origins": sorted({a.origin for a in r.sites if not a.hydrogen}),
            "outlier": raw["outlier"],
            "projected": projected.residues[r.uid],
            "zero_occupancy_sites": [a.uid for a in r.sites if a.occupancy == 0],
            **{key: raw.get(key) for key in FIELDS[check]},
        }
        if check == "peptide_omega":
            item["previous_residue"] = residue(raw, "prev_").uid
        observations[r.uid] = item
    omitted = sorted(
        k for k in projected.residues if by_id[k].kind == "protein" and k not in observations
    )
    return {
        "status": "evaluated" if observations else "no_observations",
        "examined": len(observations),
        "outliers": [k for k, v in observations.items() if v["outlier"]],
        "unassessed_residues": omitted,
        "observations": observations,
    }


def _evaluate(model, checks, out):
    report = {
        "schema_version": 1,
        "scope": SCOPE,
        "checks": {},
        "engine": "cctbx-base",
        "source_sha256": model.source_sha256,
    }

    def unavailable(reason):
        for name in checks:
            report["checks"][name] = {"status": "untested", "reason": reason}
        return report

    if not any(r.kind == "protein" for r in model.residues):
        return unavailable("No mapped standard protein residues")
    if any(i["severity"] in {"review", "error"} for i in model.issues):
        return unavailable(
            "Resolve model, assembly, alternative sites and connectivity before geometry checks"
        )
    try:
        copy, policy = analysis_copy(model)
        projection, aliases = _protein(copy)
        if policy:
            report["isotope_projection"] = policy
    except (ProjectionError, ReviewRequired) as exc:
        return unavailable(str(exc))
    out.file("geometry_input", "geometry/protein.pdb").write_bytes(projection.data)
    report.update(
        projection=projection.record(),
        component_aliases=aliases,
        excluded_residues=sorted(model.by_id.keys() - projection.residues.keys()),
    )
    raw = _isolated(checks, projection.data, out.root.parent)
    if reason := raw.get("unavailable"):
        return unavailable(reason)
    report["version"] = raw["version"]
    if refs := raw.get("rotamer_reference_sha256"):
        report["rotamer_reference_sha256"] = refs
    by_id = model.by_id
    if raw["results"].keys() != set(checks):
        raise ValueError("Unexpected or missing CCTBX validation results")
    for check in checks:
        result = raw["results"][check]
        if reason := result.get("unavailable"):
            report["checks"][check] = {"status": "untested", "reason": reason}
        else:
            report["checks"][check] = _mapped(check, result["rows"], by_id, projection)
    return report


def evaluate(model: Model, checks: list[str], out: Output):
    report = _evaluate(model, checks, out)
    report["record_sha256"] = digest(canonical_json(report))
    return report


def display(report: dict, out: Output, views: Views):
    if "geometry_input" in out.paths:
        views.scene(out.paths["geometry_input"], "Protein validation input")
    views.table(
        "geometry",
        ("check", "status", "assessed", "outliers", "unassessed", "reason"),
        (
            (
                name,
                result["status"],
                result.get("examined"),
                len(result["outliers"]) if "outliers" in result else None,
                len(result["unassessed_residues"]) if "unassessed_residues" in result else None,
                result.get("reason"),
            )
            for name, result in report["checks"].items()
        ),
        numeric={"assessed", "outliers", "unassessed"},
        warning=SCOPE,
    )
    for name, result in report["checks"].items():
        out.metrics[name + "_status"] = result["status"]
        if result["status"] != "evaluated":
            continue
        out.metrics[name + "_outliers"] = len(result["outliers"])
        columns = (
            "residue",
            "projected",
            "source_component",
            "site_origins",
            "outlier",
            *FIELDS[name],
        )
        views.table(
            name,
            columns,
            (
                [
                    ", ".join(row[field]) if field == "site_origins" else row[field]
                    for field in columns
                ]
                for row in result["observations"].values()
            ),
            numeric={"score", "phi", "psi", "omega", "deviation", "dihedral_NABB"}.intersection(
                columns
            ),
            warning=SCOPE,
        )
