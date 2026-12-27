"""Source observations, assembly instances and edit-stable molecular identities.

The persistent ID is scoped by the source digest and selected model. A site retains
its original atom-site ID across aliases and coordinate edits. Assembly copies
also include an operator suffix. PDB projections have their own reversible map.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Literal
from urllib.parse import quote

import gemmi
from pydantic import Field, model_serializer, model_validator

from .acquisition import decode, read_bytes
from .config import SHA256, SourceKind, StrictModel
from .runtime import ReviewRequired, digest

WATERS = {"HOH", "WAT", "H2O", "SOL", "DOD", "TIP", "TIP3", "TIP3P"}
PARENTS = {
    "HIE": "HIS",
    "HID": "HIS",
    "HIP": "HIS",
    "HIN": "HIS",
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "CYX": "CYS",
    "CYM": "CYS",
    "LYN": "LYS",
    "ASH": "ASP",
    "GLH": "GLU",
}


def token(text: str) -> str:
    return quote(text, safe="")


def rows(block: gemmi.cif.Block, category: str):
    table = block.get_mmcif_category(category)
    if table:
        for values in zip(*table.values()):
            yield dict(zip(table, values))


def number(value, default=None):
    if value is False or value is None or value == "":
        return default
    result = gemmi.cif.as_number(str(value))
    if not math.isfinite(result):
        raise ValueError(f"Invalid numeric coordinate or observation: {value!r}")
    return result


class Site(StrictModel):
    uid: str
    name: str
    element: str
    xyz: tuple[float, float, float]
    source_id: str | None
    auth_name: str
    alt: str = ""
    occupancy: float | None = None
    b_iso: float | None = None
    charge: int | None = None
    origin: Literal["source", "reconstructed", "hydrogen", "terminal", "modelled"] = "source"
    record: Literal["ATOM", "HETATM"] = "ATOM"

    @property
    def hydrogen(self):
        return self.element in {"H", "D", "T"}

    @property
    def metal(self):
        return gemmi.Element(self.element).is_metal


class Residue(StrictModel):
    uid: str
    chain: str
    auth_chain: str
    number: str
    insertion: str
    label_chain: str
    label_seq: str | None
    entity: str
    name: str
    auth_name: str
    kind: Literal["protein", "nucleic", "water", "ion", "component", "modified", "polymer", "cap"]
    operator: str = ""
    segment: str = ""
    source_plddt: float | None = Field(None, ge=0, le=100)
    sites: list[Site]

    @model_serializer(mode="wrap")
    def _record(self, handler):
        """Keep the existing portable representation when there is no segment ID."""
        result = handler(self)
        if not self.segment:
            result.pop("segment", None)
        return result

    @property
    def polymer(self):
        return self.kind in {"protein", "nucleic", "modified", "polymer", "cap"}

    @property
    def by_name(self):
        return {a.name: a for a in self.sites}

    @property
    def alternatives(self):
        return sorted({a.alt for a in self.sites if a.alt})


class Link(StrictModel):
    a: str
    b: str
    kind: str
    source: str
    order: int | None = None
    symmetry: tuple[str, str] = ("1_555", "1_555")


class Model(StrictModel):
    source_sha256: SHA256
    source_kind: SourceKind
    source_format: Literal["pdb", "cif"]
    model_number: int
    assembly: str
    metadata: dict
    residues: list[Residue]
    links: list[Link] = Field(default_factory=list)
    issues: list[dict] = Field(default_factory=list)
    history: list[dict] = Field(default_factory=list)
    removed_waters: dict[str, Residue] = Field(default_factory=dict)
    removed_links: list[Link] = Field(default_factory=list)

    @model_validator(mode="after")
    def integrity(self):
        if not self.residues or any(not r.sites for r in self.residues):
            raise ValueError("Empty model or residue")
        if len(self.by_id) != len(self.residues):
            raise ValueError("Ambiguous residue identities")
        if self.by_id.keys() & self.removed_waters.keys() or any(
            r.uid != uid or r.kind != "water" for uid, r in self.removed_waters.items()
        ):
            raise ValueError("Water selection conflicts with model inventory")
        ids = self.atoms
        if len(ids) != sum(len(r.sites) for r in self.residues):
            raise ValueError("Duplicate atom identities")
        if any(link.a == link.b or link.a not in ids or link.b not in ids for link in self.links):
            raise ValueError("Dangling or identical link endpoints")
        removed = [a.uid for r in self.removed_waters.values() for a in r.sites]
        if len(set(removed)) != len(removed) or ids.keys() & set(removed):
            raise ValueError("Removed water site IDs overlap or are duplicated")
        all_sites = ids.keys() | set(removed)
        for edge in self.removed_links:
            if (
                edge.a == edge.b
                or not {edge.a, edge.b} <= all_sites
                or {edge.a, edge.b} <= ids.keys()
            ):
                raise ValueError("Invalid connection in the removed water inventory")
        return self

    @property
    def by_id(self) -> dict[str, Residue]:
        return {r.uid: r for r in self.residues}

    @property
    def atoms(self) -> dict[str, Site]:
        return {a.uid: a for r in self.residues for a in r.sites}

    @property
    def parents(self) -> dict[str, Residue]:
        return {a.uid: r for r in self.residues for a in r.sites}


def issue(code: str, message: str, ids=(), severity: str = "review") -> dict:
    return {"code": code, "message": message, "ids": list(ids), "severity": severity}


def classify(name: str, entity_type: str, sites: list[Site]) -> str:
    if name in WATERS or entity_type == "water":
        return "water"
    if name in {"ACE", "NME"}:
        return "cap"
    info = gemmi.find_tabulated_residue(PARENTS.get(name, name))
    # A free amino acid in the non-polymer inventory may itself be a ligand.
    if entity_type not in {"non-polymer", "branched"}:
        if info.is_amino_acid():
            return "protein" if info.is_standard() else "modified"
        if info.is_nucleic_acid():
            return "nucleic"
        if entity_type == "polymer":
            return "polymer"
    if len(sites) == 1 and (sites[0].metal or sites[0].element in {"Cl", "Br", "I", "F"}):
        return "ion"
    return "component"


def _pdb_chain_instances(st):
    """Gemmi can assign the same polymer or water subchain across TER.

    Keep the author chain and the parent entity. Give each subsequent
    occurrence its own generated label, scoped to the model.
    """
    entities = {label: e for e in st.entities for label in e.subchains}
    for model in st:
        occurrences = Counter()
        for chain in model:
            labels = {}
            for residue in chain:
                if residue.entity_type not in {gemmi.EntityType.Polymer, gemmi.EntityType.Water}:
                    continue
                label = residue.subchain
                if label not in labels:
                    occurrences[label] += 1
                    n = occurrences[label]
                    labels[label] = label if n == 1 else f"{label}.ter{n}"
                if labels[label] != label:
                    residue.subchain = labels[label]
                    entity = entities[label]
                    if residue.subchain not in entity.subchains:
                        entity.subchains = [*entity.subchains, residue.subchain]


def parse_document(body: bytes):
    if body.lstrip().lower().startswith((b"data_", b"#")):
        block = gemmi.cif.read_string(body).sole_block()
        if block.find_value("_caddforge_crystal_context.purpose"):
            raise ReviewRequired(
                "Crystal packing views are for visualization only. Use the deposited input."
            )
        st = gemmi.make_structure_from_block(block)
        fmt = "cif"
    else:
        st = gemmi.read_pdb_string(body, split_chain_on_ter=True)
        st.setup_entities()
        _pdb_chain_instances(st)
        st.assign_label_seq_id()
        block = st.make_mmcif_block()
        # Gemmi serializes _atom_site.id densely, even when source PDB serials
        # have gaps, TER records or reordered alternative observations. CONECT
        # is indexed by the original serial, never the generated row number.
        serials = block.find_values("_atom_site.id")
        names = block.find_values("_atom_site.label_atom_id")
        atoms = ((r.segment, a) for m in st for ch in m for r in ch for a in r)
        segments = []
        for i, (name, (segment, atom)) in enumerate(zip(names, atoms, strict=True)):
            if gemmi.cif.as_string(name) != atom.name:
                raise ValueError("PDB atom order changed while assigning source serials")
            serials[i] = str(atom.serial)
            segments.append(segment)
        if any(segments):
            # The original PDB SEGID is absent from Gemmi's generated block.
            # Keep row order here as serials may repeat in a different model.
            block.set_mmcif_category(
                "_caddforge_site.",
                {"id": list(serials), "segment_id": [s or None for s in segments]},
            )
        fmt = "pdb"
    if not len(st) or not len(st[0]):
        raise ValueError("No readable coordinates in input")
    return st, block, fmt


def transforms(st: gemmi.Structure) -> dict:
    result = {}
    for assembly in st.assemblies:
        generators = []
        for gen in assembly.generators:
            for op in gen.operators:
                generators.append(
                    {
                        "operator": op.name,
                        "labels": list(gen.subchains),
                        "chains": list(gen.chains),
                        "matrix": op.transform.mat.tolist(),
                        "translation": op.transform.vec.tolist(),
                    }
                )
        result[assembly.name] = {
            "author": assembly.author_determined,
            "software": assembly.software_determined,
            "description": assembly.oligomeric_details,
            "operators": generators,
        }
    return result


def _residues(block, model_number):
    entities = {row["id"]: row.get("type") for row in rows(block, "_entity.")}
    groups = defaultdict(list)
    segments = {}
    segment_ids = block.find_values("_caddforge_site.segment_id")
    if segment_ids and list(block.find_values("_caddforge_site.id")) != list(
        block.find_values("_atom_site.id")
    ):
        raise ValueError("Segment identifiers do not align with atom rows")
    for index, item in enumerate(rows(block, "_atom_site."), 1):
        if int(item.get("pdbx_PDB_model_num") or 1) != model_number:
            continue
        identifier = str(item.get("id") or index)
        name = item.get("label_atom_id") or item.get("auth_atom_id")
        label = item.get("label_asym_id") or item.get("auth_asym_id") or ""
        component = item.get("label_comp_id") or item.get("auth_comp_id")
        auth_chain = item.get("auth_asym_id")
        if auth_chain is None:
            auth_chain = label
        auth_chain = auth_chain or ""
        entity = item.get("label_entity_id") or ""
        seq = item.get("label_seq_id") or None
        num = item.get("auth_seq_id") or seq or ""
        ins = item.get("pdbx_PDB_ins_code") or ""
        key = (
            auth_chain,
            num,
            ins,
            label,
            seq,
            entity,
            component,
            item.get("auth_comp_id") or component,
        )
        segment = item.get("pdbx_PDB_segment_id") or ""
        if segment_ids:
            saved = gemmi.cif.as_string(segment_ids[index - 1])
            if segment and saved != segment:
                raise ValueError("Conflicting segment identifiers for one atom")
            segment = saved
        if segments.setdefault(key, segment) != segment:
            raise ValueError(
                f"Conflicting segment identifiers at {auth_chain}:{num}{ins}. "
                "Separate distinct chains with TER or distinct label asym IDs."
            )
        element = gemmi.Element(item["type_symbol"]).name
        charge = item.get("pdbx_formal_charge")
        groups[key].append(
            Site(
                uid="a" + token(identifier),
                source_id=identifier,
                name=name,
                auth_name=item.get("auth_atom_id") or name,
                element=element,
                alt=item.get("label_alt_id") or "",
                xyz=tuple(number(item["Cartn_" + axis]) for axis in "xyz"),
                record=item.get("group_PDB") or "ATOM",
                occupancy=number(item.get("occupancy")),
                b_iso=number(item.get("B_iso_or_equiv")),
                charge=int(charge) if charge else None,
            )
        )
    # A polymer and its waters may share the same author chain. Repeated
    # subchains within either category need their own instance identities.
    labels = defaultdict(set)
    for auth, _, _, label, _, entity, _, _ in groups:
        kind = entities.get(entity)
        if kind in {"polymer", "water"}:
            labels[auth, kind].add(label)
    addresses = Counter(key[:3] for key in groups)
    for key, sites in groups.items():
        auth, num, ins, label, seq, entity, name, auth_name = key
        chain = token(auth) if auth else "_"
        if len(labels[auth, entities.get(entity)]) > 1:
            chain += "~" + token(label)
        uid = chain + ":" + token(num or "?") + (":" + token(ins) if ins else "")
        if addresses[(auth, num, ins)] > 1:
            uid += "~" + token(label) + "~" + token(name)
        if len({(a.name, a.alt) for a in sites}) != len(sites):
            raise ValueError(
                f"Duplicate atom name and alternative in {uid}. Resolve indistinguishable source residues first."
            )
        yield Residue(
            uid=uid,
            chain=chain,
            auth_chain=auth,
            number=num,
            insertion=ins,
            label_chain=label,
            label_seq=seq,
            entity=entity,
            segment=segments[key],
            name=name,
            auth_name=auth_name,
            kind=classify(name, entities.get(entity), sites),
            sites=sites,
        )


def _links(model: Model, block, st):
    """Use the deposited relation first. Do not turn a metal contact into a covalent bond."""
    by_label = defaultdict(list)
    for r in model.residues:
        by_label[r.label_chain].append(r)

    def resolve(row, p):
        key = f"ptnr{p}_"
        label = row.get(key + "label_asym_id")
        if model.source_format == "pdb" and row.get(key + "auth_asym_id") is not None:
            # LINK/SSBOND never names a generated subchain. An author address
            # repeated after TER requires review, even if Gemmi chose a match.
            label = None
        alt = row.get("pdbx_" + key + "label_alt_id") or ""
        name = row.get(key + "label_atom_id") or row.get(key + "auth_atom_id")
        for r in by_label[label] if label else model.residues:
            values = (
                (r.number, key + "auth_seq_id"),
                (r.auth_chain, key + "auth_asym_id"),
                (r.label_seq, key + "label_seq_id"),
                (r.name, key + "label_comp_id"),
                (r.insertion, "pdbx_" + key + "PDB_ins_code"),
            )
            if any(row.get(k) and row[k] != v for v, k in values):
                continue
            for a in r.sites:
                if name in (a.name, a.auth_name) and (not alt or a.alt == alt):
                    yield a.uid

    pairs = {}
    for row in rows(block, "_struct_conn."):
        first, second = list(resolve(row, 1)), list(resolve(row, 2))
        if len(first) != 1 or len(second) != 1:
            model.issues.append(
                issue("ambiguous_link", f"Unresolved endpoints for {row.get('id')}", first + second)
            )
            continue
        a, b = first[0], second[0]
        syms = tuple(row.get(f"ptnr{i}_symmetry") or "1_555" for i in (1, 2))
        if a == b or syms[0] != syms[1]:
            model.issues.append(
                issue("symmetry_link", "Review a link crossing crystallographic images", [a, b])
            )
            continue
        kind = row.get("conn_type_id") or "unknown"
        order = {"sing": 1, "doub": 2, "trip": 3}.get(str(row.get("pdbx_value_order")).lower())
        pair = frozenset((a, b))
        if pair in pairs:
            model.issues.append(
                issue("duplicate_link", "Duplicate or conflicting deposited connection", [a, b])
            )
            continue
        model.links.append(
            Link(
                a=a,
                b=b,
                kind=kind,
                source="struct_conn" if model.source_format == "cif" else "LINK/SSBOND",
                symmetry=syms,
                order=order,
            )
        )
        pairs[pair] = order or 1
    atoms = model.atoms
    for left, others in st.conect_map.items():
        for right, order in Counter(others).items():
            a, b = "a" + str(left), "a" + str(right)
            pair = frozenset((a, b))
            if pair in pairs:
                if order != pairs[pair]:
                    model.issues.append(
                        issue(
                            "bond_order_conflict",
                            "CONECT multiplicity disagrees with another declaration",
                            [a, b],
                        )
                    )
                continue
            if a not in atoms or b not in atoms or a == b:
                model.issues.append(
                    issue("dangling_conect", "PDB CONECT endpoint missing or repeated", [a, b])
                )
                continue
            kind = "metalc" if atoms[a].metal or atoms[b].metal else "covale"
            model.links.append(Link(a=a, b=b, kind=kind, source="CONECT", order=order))
            pairs[pair] = order


def load_model(
    path: Path,
    kind: SourceKind = "experimental",
    model_number: int | None = None,
    expected: str | None = None,
    record: Path | None = None,
    *,
    inventory=False,
) -> Model:
    raw = read_bytes(path)
    sha = digest(raw)
    if expected and sha != expected:
        raise ValueError("Coordinate file differs from the reviewed SHA-256")
    from .package import read_json

    source = read_json(record) if record else {}
    if record and (
        source.get("sha256") != sha or source.get("resource") not in {"coordinates", "assembly"}
    ):
        raise ValueError("Source record is for a different coordinate artifact")
    body = decode(raw)
    st, block, fmt = parse_document(body)
    numbers = [m.num for m in st]
    if len(set(numbers)) != len(numbers):
        raise ValueError("Duplicate model numbers")
    issues = []
    if source.get("resource") == "assembly" or (
        fmt == "cif" and dict(st.info).get("_entry.id") == "XXXX"
    ):
        warning = "Pre-expanded assemblies can omit connectivity. Prepare the deposited parent with the selected assembly ID."
        if not inventory:
            raise ReviewRequired(warning)
        issues.append(issue("assembly_parent_required", warning))
    if len(numbers) > 1 and model_number is None:
        if not inventory:
            raise ReviewRequired(f"Select one of the deposited models {numbers}")
        issues.append(
            issue("model_choice", f"Previewing model {numbers[0]} only. Choose from {numbers}.")
        )
    n = numbers[0] if model_number is None else model_number
    if n not in numbers:
        raise ValueError(f"Model {n} is absent")
    metadata = {
        "models": numbers,
        "source_record": source,
        "entry": dict(st.info).get("_entry.id"),
        "method": dict(st.info).get("_exptl.method"),
        "resolution_angstrom": st.resolution or None,
        "assemblies": transforms(st),
        "block": block.name,
        "decoded_sha256": digest(body),
    }
    declared = {row["id"] for row in rows(block, "_pdbx_struct_assembly.")}
    if unreadable := declared - metadata["assemblies"].keys():
        issues.append(
            issue(
                "assembly_annotations",
                "Assembly definitions could not be read: " + ", ".join(sorted(unreadable)),
                severity="warning",
            )
        )
    for name in (
        "entity",
        "entity_poly",
        "entity_poly_seq",
        "pdbx_poly_seq_scheme",
        "pdbx_unobs_or_zero_occ_residues",
        "pdbx_unobs_or_zero_occ_atoms",
        "pdbx_struct_mod_residue",
        "struct_ref_seq_dif",
        "pdbx_audit_revision_history",
        "chem_comp",
        "cell",
        "symmetry",
    ):
        metadata[name] = list(rows(block, "_" + name + "."))
    if fmt == "pdb":
        metadata["unobserved_records"] = [
            line
            for line in body.decode("ascii").splitlines()
            if line.startswith(
                ("REMARK 465", "REMARK 470", "REMARK 475", "REMARK 480", "MODRES", "SEQADV")
            )
        ]
    model = Model(
        source_sha256=sha,
        source_kind=kind,
        source_format=fmt,
        model_number=n,
        assembly="deposited",
        metadata=metadata,
        residues=list(_residues(block, n)),
        issues=issues,
    )
    _links(model, block, st)
    if (
        block.find_value("_caddforge_modelling.evidence_sha256")
        or source.get("provider") == "promod3"
    ):
        from .modelling import recover_candidate

        recover_candidate(model, block)
    from .prediction import interpret

    interpret(model, block)
    if source:
        from . import poses

        poses.interpret(model)
    return model
