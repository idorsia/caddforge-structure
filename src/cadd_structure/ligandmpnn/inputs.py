"""One identity map shared by preview, validation, inference and reporting."""

from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi

from ..preparation import formats, integrity, package
from ..preparation.model import PARENTS, load_model

AA = "ACDEFGHIKLMNPQRSTVWY"


def structure(cfg, scratch):
    if cfg.bundle:
        model = integrity.verify(
            package.unpack(cfg.bundle, scratch / "package", cfg.expected_sha256)
        )[0]
    else:
        model = load_model(cfg.input_path, expected=cfg.expected_sha256)
    residues, components = [], []
    for r in model.residues:
        if r.alternatives or any(a.occupancy is not None and a.occupancy <= 0 for a in r.sites):
            raise ValueError(f"Resolve alternate or zero occupancy atoms at {r.uid}")
        if r.kind in {"modified", "polymer", "cap"}:
            raise ValueError(f"Unsupported polymer chemistry at {r.uid}")
        if r.kind != "protein":
            components.append(
                {"id": r.uid, "name": r.name, "kind": r.kind, "included": r.kind != "water"}
            )
            continue
        aa = gemmi.find_tabulated_residue(PARENTS.get(r.name, r.name)).one_letter_code
        if aa not in set(AA) or not {"N", "CA", "C", "O"} <= r.by_name.keys():
            raise ValueError(f"Unsupported amino acid or incomplete backbone at {r.uid}")
        residues.append(
            {
                "id": r.uid,
                "chain": r.chain,
                "label": f"{r.auth_chain}:{r.number}{r.insertion}",
                "aa": aa,
            }
        )
    if not residues:
        raise ValueError("No supported protein residues")
    if set(cfg.residues) - {r["id"] for r in residues}:
        raise ValueError("Unknown residue selection. Reload the structure.")
    lengths = [len(list(rows)) for _, rows in groupby(residues, key=lambda r: r["chain"])]
    if len(lengths) != len({r["chain"] for r in residues}):
        raise ValueError("Interleaved protein chains cannot be represented in FASTA order")
    projection = formats.project(model, exclude={c["id"] for c in components if not c["included"]})
    for row in residues:
        row["key"] = projection.residues[row["id"]].replace(":", "")
    if len({r["key"] for r in residues}) != len(residues):
        raise ValueError("Ambiguous engine residue identifiers")
    return model, projection, residues, components, lengths


def fasta(path, lengths):
    if not path:
        return {}
    records = {}
    name = None
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].strip()
            if not name or name in records or name == "input" or any(c in name for c in "\t\x00"):
                raise ValueError("Expected unique FASTA headers other than input")
            records[name] = ""
        elif line:
            if name is None:
                raise ValueError("Missing FASTA header")
            records[name] += line.upper()
    if not records:
        raise ValueError("Empty FASTA file")
    for name, seq in records.items():
        if list(map(len, seq.split("/"))) != lengths or set(seq) - set(AA + "/"):
            raise ValueError(f"Invalid amino acids or chain lengths in {name}. Expected {lengths}")
    return {k: v.replace("/", "") for k, v in records.items()}


def sequence_text(seq, lengths):
    parts = []
    for length in lengths:
        parts.append(seq[:length])
        seq = seq[length:]
    return "/".join(parts)


def preflight(cfg):
    with TemporaryDirectory() as root:
        _, _, rows, components, lengths = structure(cfg, Path(root))
        variants = fasta(cfg.variants, lengths)
    return {
        "Operation": cfg.operation,
        "Selected positions": len(cfg.residues) or len(rows),
        "Variants": len(variants),
        "Context components": sum(c["included"] for c in components),
    }
