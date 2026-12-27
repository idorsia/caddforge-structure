"""Integrity and portability of a single reviewed preparation revision."""

from __future__ import annotations

import json
import re
import shutil
import stat
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Literal
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from caddforge.core.filesystem import copy_verified, file_sha256
from pydantic import Field, model_validator

from . import cofactors
from .config import MINIMIZATION_INPUTS, ROTATION_INPUTS, SHA256, StrictModel
from .runtime import Output, canonical_json, digest

MAX_ENTRIES = 128
MAX_PAYLOAD = 2 * 1024**3
MAX_MANIFEST = 4 * 1024**2
FORMAT = "caddforge.structure.prepared"
# Smallest set of unpacked records needed by guided Workbench editors.
REVIEW_PAYLOADS = (
    "configuration",
    "model",
    "preparation_report",
    "protonation_states",
    "water_annotations",
    "pka_report",
)
REQUIRED = {
    "original",
    "configuration",
    "model",
    "prepared_mmcif",
    "protonation_states",
    "projections",
    "water_annotations",
    "validation_report",
    "preparation_report",
    "software",
}
REPAIR = {
    "repair_input",
    "repair_effective_input",
    "repair_output",
    "repair_report",
    "repair_protein_states",
    "repair_protein_links",
    "repair_normalization",
    "repair_atom_aliases",
}
LIGAND = {"reference_ligand", "ligand_graph"}
ROTATION = set(ROTATION_INPUTS)
EVIDENCE = {
    "original",
    "source_record",
    "prediction_metadata",
    "predicted_error",
    "ccd",
    "ligand_sdf",
    "inspection",
    "pka",
    "pka_report",
    "validation_evidence",
    "sifts_evidence",
    "metadata_evidence",
    "structure_factors",
    "map_2fo_fc",
    "map_fo_fc",
}
REFINEMENT = {
    "refinement_parent",
    "refinement_report",
    "displacement_report",
    *("minimize_" + role for role in MINIMIZATION_INPUTS),
}


class Payload(StrictModel):
    path: str
    sha256: SHA256
    size: int = Field(ge=1, le=MAX_PAYLOAD)


class Manifest(StrictModel):
    format: Literal["caddforge.structure.prepared"] = FORMAT
    schema_version: Literal[1] = 1
    status: Literal["published"] = "published"
    parent_sha256: SHA256 | None
    source_sha256: SHA256
    purpose: Literal["canonical", "docking", "md", "fep", "comparison", "refinement"]
    frame: dict
    units: Literal["angstrom"] = "angstrom"
    microstate_sha256: SHA256
    plan_sha256: SHA256
    readiness: dict
    unavailable_outputs: dict[str, str]
    files: dict[str, Payload]

    @model_validator(mode="after")
    def contract(self):
        if (self.parent_sha256 is None) != (self.purpose == "canonical"):
            raise ValueError("A derivative must identify its immediate parent")
        roles = self.files.keys()
        if missing := REQUIRED - roles:
            raise ValueError(f"Prepared package lacks mandatory payloads: {sorted(missing)}")
        allowed = (
            REQUIRED
            | cofactors.roles(roles)
            | EVIDENCE
            | REPAIR
            | LIGAND
            | REFINEMENT
            | ROTATION
            | {"complex", "receptor", "ligand_atom_map"}
        )
        for projection in ("complex", "receptor"):
            pair = {projection + "_protein_states", projection + "_protein_links"}
            allowed.update(pair)
            if (pair & roles) != (pair if projection in roles and REPAIR <= roles else set()):
                raise ValueError(f"Invalid protein chemistry pair for {projection}")
        if unknown := roles - allowed:
            raise ValueError(f"Unexpected payload roles: {sorted(unknown)}")
        if roles & self.unavailable_outputs.keys():
            raise ValueError("A published artifact was also declared unavailable")
        for group in [LIGAND, REPAIR, REFINEMENT, ROTATION, {"pka", "pka_report"}]:
            if group & roles and group - roles:
                raise ValueError(f"Incomplete evidence group: {sorted(group)}")
        if ("ligand_atom_map" in roles) != ("complex" in roles and LIGAND <= roles):
            raise ValueError("Expected a ligand map exactly when projecting a reference ligand")
        if self.purpose == "refinement" and not REFINEMENT <= roles:
            raise ValueError("A refinement must carry its complete MD evidence")
        if self.source_sha256 != self.files["original"].sha256:
            raise ValueError("Source fingerprint mismatch")
        if (
            len(roles) >= MAX_ENTRIES
            or sum(entry.size for entry in self.files.values()) > MAX_PAYLOAD
        ):
            raise ValueError("Prepared package exceeds the allowed size")
        names = {"manifest.json"}
        for entry in self.files.values():
            name = entry.path
            parts = PurePosixPath(name).parts
            if (
                not parts
                or name != "/".join(parts)
                or len(parts) > 3
                or len(name) > 220
                or not all(re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]*", s) for s in parts)
                or name.casefold() in names
            ):
                raise ValueError(f"Unsafe or duplicate artifact path {name!r}")
            names.add(name.casefold())
        return self


def _unique(pairs):
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"Duplicate JSON key: {name}")
        result[name] = value
    return result


def parse_json(data: bytes):
    return json.loads(data, object_pairs_hook=_unique)


def read_json(path: Path):
    return parse_json(path.read_bytes())


@dataclass
class Bundle:
    manifest: Manifest
    paths: dict[str, Path]
    sha256: str
    manifest_bytes: bytes

    def retain(self, archive: Path, out: Output):
        """Reopen this revision, preserving the exact parent and all historical evidence."""
        package = out.file("prepared_package", "prepared.zip")
        copy_verified(archive, package)
        if file_sha256(package) != self.sha256:
            raise ValueError("Package changed after verification")
        out.file("prepared_manifest", "manifest.json").write_bytes(self.manifest_bytes)
        for role in REVIEW_PAYLOADS:
            if role in self.paths:
                target = out.file(role, f"review/{role}.json")
                copy_verified(self.paths[role], target)
                if file_sha256(target) != self.manifest.files[role].sha256:
                    raise ValueError(f"Review payload changed after verification: {role}")
        out.metrics.update(manifest_sha256=digest(self.manifest_bytes), package_sha256=self.sha256)

    def inherit(self, out: Output, *, replace_pose=False, before_placement=False):
        roles = EVIDENCE if before_placement else EVIDENCE | REPAIR | REFINEMENT | ROTATION
        additional = cofactors.roles(self.paths)
        if replace_pose:
            additional = {key for key in additional if key.startswith("cofactor_input_")}
        roles = roles | additional
        if not replace_pose:
            roles = roles | LIGAND
        for role in sorted(roles & self.paths.keys()):
            copy_verified(self.paths[role], out.file(role, self.manifest.files[role].path))


def terminal_states(model):
    return [
        [r["residue"], r["terminus"], r["state"], r["hydrogens"]]
        for item in model.history
        if item["operation"] == "md/fix-structure"
        for r in item["termini"]
    ]


def fingerprint(model, decisions: dict, graph: dict | None):
    return digest(
        canonical_json(
            {
                "states": {key: [v["state"], v["proton_sites"]] for key, v in decisions.items()},
                "ligand": graph and [graph["residue"], graph["smiles"], graph["formal_charge"]],
                "termini": terminal_states(model),
                **(
                    {
                        "cofactors": {
                            uid: [r["smiles"], r["formal_charge"]]
                            for uid, r in model.metadata["cofactors"].items()
                        }
                    }
                    if model.metadata.get("cofactors")
                    else {}
                ),
            }
        )
    )


def pack(
    out: Output, *, model, plan, decisions, graph, quality, purpose, parent_sha256
) -> Manifest:
    entries = {
        key: Payload(
            path=path.relative_to(out.root).as_posix(),
            sha256=file_sha256(path),
            size=path.stat().st_size,
        )
        for key, path in sorted(out.paths.items())
    }
    manifest = Manifest(
        parent_sha256=parent_sha256,
        source_sha256=model.source_sha256,
        purpose=purpose,
        frame={
            "model": model.model_number,
            "assembly": model.assembly,
            "source_kind": model.source_kind,
        },
        microstate_sha256=fingerprint(model, decisions, graph),
        plan_sha256=digest(canonical_json(plan)),
        readiness=quality["readiness"],
        unavailable_outputs=out.unavailable,
        files=entries,
    )
    out.json("prepared_manifest", "manifest.json", manifest.model_dump(mode="json"))
    package = out.file("prepared_package", "prepared.zip")
    with ZipFile(package, "x") as archive:
        for role in ["prepared_manifest", *entries]:
            path = out.paths[role]
            info = ZipInfo(path.relative_to(out.root).as_posix())
            info.compress_type = ZIP_DEFLATED
            info.external_attr = (stat.S_IFREG | 0o644) << 16
            with archive.open(info, "w") as dst, path.open("rb") as src:
                shutil.copyfileobj(src, dst)
    out.metrics.update(
        manifest_sha256=file_sha256(out.paths["prepared_manifest"]),
        package_sha256=file_sha256(package),
    )
    return manifest


def unpack(path: Path, destination: Path, expected: str | None = None) -> Bundle:
    """Read into a fresh private directory, never using extractall or member paths blindly."""
    sha = file_sha256(path)
    if expected and sha != expected:
        raise ValueError("Package differs from its expected SHA-256")
    destination.mkdir(parents=True, exist_ok=False)
    with ZipFile(path, "r") as archive:
        items = archive.infolist()
        by_name = {item.filename: item for item in items}
        if (
            len(items) != len(by_name)
            or len(items) > MAX_ENTRIES
            or "manifest.json" not in by_name
            or by_name["manifest.json"].file_size > MAX_MANIFEST
        ):
            raise ValueError("Invalid, duplicate or missing archive members")
        for item in items:
            mode = item.external_attr >> 16
            if (
                item.is_dir()
                or item.flag_bits & 1
                or item.orig_filename != item.filename
                or stat.S_IFMT(mode) not in (0, stat.S_IFREG)
                or item.compress_type not in {0, ZIP_DEFLATED}
            ):
                raise ValueError("Only unencrypted regular files are supported")
        raw = archive.read("manifest.json")
        parsed = json.loads(raw, object_pairs_hook=_unique)
        if not {"format", "schema_version", "status", "units"} <= parsed.keys():
            raise ValueError("Missing prepared package identity")
        manifest = Manifest.model_validate(parsed)
        if by_name.keys() != {"manifest.json", *(file.path for file in manifest.files.values())}:
            raise ValueError("Archive inventory does not match manifest")
        files = {}
        for role, file in manifest.files.items():
            entry = by_name[file.path]
            if entry.file_size != file.size:
                raise ValueError(f"Wrong payload length for {role}")
            target = destination / file.path
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(entry, "r") as src, target.open("xb") as dst:
                shutil.copyfileobj(src, dst)
            if target.stat().st_size != file.size or file_sha256(target) != file.sha256:
                raise ValueError(f"Payload hash mismatch for {role}")
            files[role] = target
    return Bundle(manifest, files, sha, raw)
