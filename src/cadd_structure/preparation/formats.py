"""Coordinate writers. A legacy projection is disposable and checked after export."""

from __future__ import annotations

import math
import string
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import gemmi

from .acquisition import decode, read_bytes
from .isotopes import exchange_pairs
from .model import Model, Residue, Site, rows
from .runtime import digest


def _table(block, category, records):
    if records:
        block.set_mmcif_category(category, {k: [row[k] for row in records] for k in records[0]})


def instance_label(r: Residue):
    return r.label_chain + ("." + r.operator if r.operator else "")


def _input_index(model: Model, path: Path):
    """Index each retained source row once, including copies made by assembly operators.

    Keep the input observations outside the active atom_site category. The
    normalized model uses author/label fallbacks which cannot distinguish an
    absent column, an unknown value (?) and an inapplicable value (.).
    """
    raw = read_bytes(path)
    if digest(raw) != model.source_sha256:
        raise ValueError("Coordinate input differs from the selected source")
    source = {
        "version": "1",
        "sha256": model.source_sha256,
        "kind": model.source_kind,
        "format": model.source_format,
        "block": model.metadata["block"] if model.source_format == "cif" else False,
        "model_number": str(model.model_number),
        "assembly": model.assembly,
    }
    if model.source_format == "pdb":
        # PDB serials belong to the specified model. Gemmi's generated
        # atom_site rows have no original mmCIF row number.
        return source, {}
    block = gemmi.cif.read_string(decode(raw)).sole_block()
    wanted = {a.source_id for a in model.atoms.values() if a.source_id is not None}
    observations = {}
    for n, row in enumerate(rows(block, "_atom_site."), 1):
        if int(row.get("pdbx_PDB_model_num") or 1) != model.model_number:
            continue
        uid = str(row.get("id") or n)
        if uid not in wanted:
            continue
        if uid in observations:
            raise ValueError("Ambiguous original atom-site row")
        # Gemmi represents . as False and ? as None, distinct from the
        # string literals '.' and '?'. Omit tags absent from the source.
        fields = (
            "id",
            "group_PDB",
            "type_symbol",
            "label_atom_id",
            "label_alt_id",
            "label_comp_id",
            "label_asym_id",
            "label_entity_id",
            "label_seq_id",
            "pdbx_PDB_ins_code",
            "auth_atom_id",
            "auth_comp_id",
            "auth_asym_id",
            "auth_seq_id",
            "pdbx_PDB_segment_id",
            "pdbx_formal_charge",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
            "occupancy",
            "B_iso_or_equiv",
        )
        observations[uid] = {"row": str(n), **{k: row[k] for k in fields if k in row}}
    if observations.keys() != wanted:
        raise ValueError("Selected site has no corresponding input observation")
    return source, observations


def source_notices(model: Model, modelling_plan=None):
    """Attribute upstream coordinate sources, separately from terms for the child."""
    record = model.metadata.get("source_record", {})
    plan = modelling_plan or record.get("modelling", {}).get("plan", {})
    sources = {
        "template": plan.get("template_prediction") or model.metadata.get("prediction", {}),
        "loop_guide": plan.get("guide", {}).get("source", {}),
    }
    result = []
    for origin, data in sources.items():
        for notice in data.get("data_usage", []):
            result.append(
                {
                    "id": str(len(result) + 1),
                    "role": origin,
                    "entry": data.get("model_entity") or data.get("source_entry"),
                    "version": str(data["model_version"]) if "model_version" in data else None,
                    "citation": data.get("source_citation"),
                    "modification": "CADDForge derived coordinates. Terms below refer to the original source.",
                    **{key: notice.get(key) for key in ("type", "name", "url", "details")},
                }
            )
    return result


def mmcif(
    model: Model,
    *,
    empty_confidence=False,
    modelling_evidence=None,
    modelling_plan=None,
    input_path: Path | None = None,
) -> bytes:
    """Only regenerate categories valid for this child. Original evidence stays in the bundle."""
    doc = gemmi.cif.Document()
    block = doc.add_new_block("caddforge")
    sites = []
    index = []
    asym = {}
    entities = {r.entity for r in model.residues}
    source, observations = _input_index(model, input_path) if input_path else (None, {})
    include_segments = any(r.segment for r in model.residues)
    include_confidence = empty_confidence or any(r.source_plddt is not None for r in model.residues)
    for r in model.residues:
        label = instance_label(r)
        asym[label] = r.entity
        for a in r.sites:
            sites.append(
                {
                    "group_PDB": a.record,
                    "id": str(len(sites) + 1),
                    "type_symbol": a.element,
                    "label_atom_id": a.name,
                    "label_alt_id": a.alt or False,
                    "label_comp_id": r.name,
                    "label_asym_id": label,
                    "label_entity_id": r.entity or None,
                    "label_seq_id": r.label_seq or False,
                    "pdbx_PDB_ins_code": r.insertion or None,
                    **{"Cartn_" + axis: repr(val) for axis, val in zip("xyz", a.xyz)},
                    "occupancy": None if a.occupancy is None else str(a.occupancy),
                    "B_iso_or_equiv": None if a.b_iso is None else str(a.b_iso),
                    "pdbx_formal_charge": None if a.charge is None else str(a.charge),
                    "auth_seq_id": r.number or None,
                    "auth_comp_id": r.auth_name,
                    "auth_asym_id": r.auth_chain or False,
                    "auth_atom_id": a.auth_name,
                    "pdbx_PDB_model_num": str(model.model_number),
                }
            )
            index.append(
                {
                    "id": str(len(sites)),
                    "atom_uid": a.uid,
                    "residue_uid": r.uid,
                    "origin": a.origin,
                }
            )
            if include_segments:
                index[-1]["segment_id"] = r.segment or None
            if source:
                original = observations.get(a.source_id, {})
                index[-1].update(
                    input_row=original.get("row", False),
                    input_atom_id=(a.source_id or False)
                    if model.source_format == "pdb"
                    else original.get("id", False),
                    assembly_operator=r.operator or False,
                )
            if include_confidence:
                index[-1]["source_plddt"] = (
                    str(r.source_plddt)
                    if r.source_plddt is not None and a.origin == "source"
                    else None
                )
    for name in ("entity", "entity_poly", "entity_poly_seq"):
        data = [
            entry
            for entry in model.metadata.get(name, [])
            if entry.get("entity_id", entry.get("id")) in entities
        ]
        if name == "entity_poly":
            data = [{k: v for k, v in entry.items() if k != "pdbx_strand_id"} for entry in data]
        _table(block, "_" + name + ".", data)
    _table(
        block,
        "_struct_asym.",
        [{"id": key, "entity_id": entity or None} for key, entity in asym.items()],
    )
    _table(block, "_atom_site.", sites)
    _table(block, "_caddforge_site.", index)
    if source:
        _table(block, "_caddforge_input.", [source])
        _table(block, "_caddforge_input_site.", list(observations.values()))
    atoms, parents = model.atoms, model.parents
    links = []
    for link in model.links:
        row = {
            "id": f"link{len(links) + 1}",
            "conn_type_id": link.kind,
            "pdbx_value_order": {1: "sing", 2: "doub", 3: "trip"}.get(link.order),
        }
        for i, uid in enumerate((link.a, link.b), 1):
            a, r = atoms[uid], parents[uid]
            key = f"ptnr{i}_"
            row.update(
                {
                    key + "label_asym_id": instance_label(r),
                    key + "label_comp_id": r.name,
                    key + "label_seq_id": r.label_seq or False,
                    key + "label_atom_id": a.name,
                    key + "auth_asym_id": r.auth_chain or False,
                    key + "auth_seq_id": r.number or None,
                    "pdbx_" + key + "label_alt_id": a.alt or False,
                    "pdbx_" + key + "PDB_ins_code": r.insertion or None,
                    key + "symmetry": "1_555",
                }
            )
        links.append(row)
    _table(block, "_struct_conn.", links)
    _table(block, "_caddforge_source_notice.", source_notices(model, modelling_plan))
    if modelling_evidence:
        block.set_pair("_caddforge_modelling.evidence_sha256", modelling_evidence)
    result = doc.as_string().encode()
    verify_cif(result, model)
    return result


def verify_cif(data: bytes, model: Model) -> None:
    block = gemmi.cif.read_string(data).sole_block()
    structure = gemmi.make_structure_from_block(block)
    if len(structure) != 1 or structure[0].count_atom_sites() != len(model.atoms):
        raise ValueError("Coordinate count changed on mmCIF export")
    seen = set()
    atoms, parents = model.atoms, model.parents
    for row, index in zip(rows(block, "_atom_site."), rows(block, "_caddforge_site."), strict=True):
        uid = index["atom_uid"]
        a, r = atoms[uid], parents[uid]
        coords = tuple(float(row["Cartn_" + k]) for k in "xyz")
        if (
            uid in seen
            or row["id"] != index["id"]
            or a.xyz != coords
            or row["label_atom_id"] != a.name
            or row["type_symbol"] != a.element
            or r.uid != index["residue_uid"]
            or row["label_comp_id"] != r.name
            or row["label_asym_id"] != instance_label(r)
            or (index.get("segment_id") or "") != r.segment
        ):
            raise ValueError(f"mmCIF identity or coordinates changed for {uid}")
        seen.add(uid)
    if seen != atoms.keys():
        raise ValueError("Incomplete mmCIF identity mapping")


class ProjectionError(ValueError):
    """The current model cannot be projected losslessly to the supported PDB dialect."""


@dataclass
class Projection:
    data: bytes
    serials: dict[str, int]
    residues: dict[str, str]
    omitted_links: list[dict]

    def record(self) -> dict:
        return {
            "sha256": digest(self.data),
            "atom_serials": self.serials,
            "residue_keys": self.residues,
            "sidecar_only_links": self.omitted_links,
            "precision_angstrom": 0.001,
        }


def _field(value, width, what):
    if len(value) > width or not value.isascii() or not value.isprintable():
        raise ProjectionError(f"Unsupported PDB {what}: {value!r}")
    return value


def _pdb_line(a: Site, r: Residue, serial: int, chain: str, num: int) -> str:
    name = _field(a.name, 4, "atom name")
    if not name or name.strip() != name or not a.element or a.element == "X":
        raise ProjectionError(f"Ambiguous atom name or element at {a.uid}")
    if len(a.element) == 1 and len(name) < 4 and not name[0].isdigit():
        name = " " + name
    comp = _field(r.name, 3, "residue name")
    segment = _field(r.segment, 4, "segment identifier")
    ic = _field(r.insertion, 1, "insertion code")
    coords = "".join(_field(f"{v:8.3f}", 8, "coordinate") for v in a.xyz)
    occ = _field(f"{a.occupancy:6.2f}", 6, "occupancy") if a.occupancy is not None else "  1.00"
    b = _field(f"{a.b_iso:6.2f}", 6, "B-factor") if a.b_iso is not None else "  0.00"
    charge = (
        _field(str(abs(a.charge)) + ("+" if a.charge > 0 else "-"), 2, "charge")
        if a.charge
        else "  "
    )
    return f"{a.record:6}{serial:5} {name:4} {comp:>3} {chain:1}{num:4}{ic:1}   {coords}{occ}{b}      {segment:4}{a.element:>2}{charge}"


def project(
    model: Model, *, exclude: set[str] | None = None, protein_only: bool = False
) -> Projection:
    """Allocate chain and residue labels once, preserve stable IDs independently."""
    selected = [
        r
        for r in model.residues
        if r.uid not in (exclude or set()) and (not protein_only or r.kind in {"protein", "cap"})
    ]
    if not selected:
        raise ProjectionError("Empty PDB projection")
    pool = string.ascii_uppercase + string.ascii_lowercase + string.digits
    chains = {r.chain: r.chain for r in selected if r.chain in pool and len(r.chain) == 1}
    available = iter(ch for ch in pool if ch not in chains)
    for r in selected:
        if r.chain not in chains:
            code = next(available, None)
            if not code:
                raise ProjectionError("Too many distinct PDB chain instances")
            chains[r.chain] = code
    used = set()
    residue_keys = {}
    serials = {}
    lines = []
    previous = None
    serial = 0
    for r in selected:
        chain = chains[r.chain]
        if r.alternatives and exchange_pairs(r):
            raise ProjectionError(
                f"A single-conformer PDB cannot represent H/D exchange at {r.uid}"
            )
        if previous and previous.polymer and (not r.polymer or r.chain != previous.chain):
            lines.append("TER")
        previous = r
        if not r.number.lstrip("-").isdigit() or not -999 <= int(r.number) <= 9999:
            raise ProjectionError(f"Unrepresentable PDB residue number at {r.uid}")
        num = int(r.number)
        key = f"{chain}:{num}" + (":" + r.insertion if r.insertion else "")
        if key in used:
            raise ProjectionError(f"Residue collision in PDB export: {key}")
        used.add(key)
        residue_keys[r.uid] = key
        if len(r.by_name) != len(r.sites):
            raise ProjectionError(f"Unresolved alternatives at {r.uid}")
        for a in r.sites:
            serial += 1
            if serial > 99999:
                raise ProjectionError("PDB atom serial capacity exceeded")
            serials[a.uid] = serial
            lines.append(_pdb_line(a, r, serial, chain, num))
    if previous and previous.polymer:
        lines.append("TER")
    omitted = []
    neighbors = defaultdict(list)
    for link in model.links:
        left, right = serials.get(link.a), serials.get(link.b)
        if not left and not right:
            continue
        if link.kind in {"metalc", "hydrog", "saltbr"}:
            omitted.append(link.model_dump(mode="json"))
            continue
        if not left or not right:
            raise ProjectionError(f"PDB selection would cut a bond: {link.a} to {link.b}")
        if link.order is not None and link.order not in (1, 2, 3):
            raise ProjectionError("Unrepresentable PDB bond multiplicity")
        neighbors[left].extend([right] * (link.order or 1))
        neighbors[right].extend([left] * (link.order or 1))
    for src, ends in sorted(neighbors.items()):
        for pos in range(0, len(ends), 4):
            lines.append(f"CONECT{src:5}" + "".join(f"{n:5}" for n in ends[pos : pos + 4]))
    data = ("\n".join(lines) + "\nEND\n").encode("ascii")
    parsed = gemmi.read_pdb_string(data)
    readback = {a.serial: (ch.name, res, a) for ch in parsed[0] for res in ch for a in res}
    if len(readback) != serial:
        raise ProjectionError("Atom count changed in PDB projection")
    for r in selected:
        for site in r.sites:
            ch, res, a = readback[serials[site.uid]]
            if (
                ch != chains[r.chain]
                or res.name != r.name
                or res.segment != r.segment
                or res.seqid.num != int(r.number)
                or res.seqid.icode.strip() != r.insertion
                or a.name != site.name
                or a.element.name != site.element
                or not all(
                    math.isclose(v, w, rel_tol=0, abs_tol=0.000501)
                    for v, w in zip(site.xyz, a.pos.tolist())
                )
            ):
                raise ProjectionError(f"Loss of identity or coordinate overflow at {site.uid}")
    return Projection(data, serials, residue_keys, omitted)
