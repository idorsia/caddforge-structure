"""Polymer context in label numbering. Author numbering alone never defines a gap."""

from __future__ import annotations

import math
import re
from collections import defaultdict
from itertools import groupby

from .model import Model, issue


def _annotations(model):
    """Yield source-specific unobserved/zero-occupancy records, never invented coordinates."""
    for key in ("residues", "atoms"):
        for item in model.metadata.get("pdbx_unobs_or_zero_occ_" + key, []):
            if (
                item.get("PDB_model_num")
                and str(item["PDB_model_num"]) != str(model.model_number)
                or item.get("polymer_flag") == "N"
            ):
                continue
            yield {
                "kind": "atom" if key == "atoms" else "residue",
                "label_chain": item.get("label_asym_id"),
                "label_seq": item.get("label_seq_id"),
                "chain": item.get("auth_asym_id"),
                "number": item.get("auth_seq_id"),
                "insertion": item.get("PDB_ins_code") or "",
                "component": item.get("label_comp_id") or item.get("auth_comp_id"),
                "atom": item.get("label_atom_id") or item.get("auth_atom_id"),
                "alternative": item.get("label_alt_id") or "",
                "occupancy_flag": item.get("occupancy_flag"),
                "evidence": "mmCIF",
            }
    for line in model.metadata.get("unobserved_records", []):
        # Only accept standard fixed-column REMARK records. Other layouts are
        # preserved with the original input and cannot be used to infer a gap.
        if (
            not line.startswith(("REMARK 465", "REMARK 470", "REMARK 475", "REMARK 480"))
            or len(line) < 26
        ):
            continue
        residue_record = line.startswith(("REMARK 465", "REMARK 475"))
        model_no = line[11:14].strip()
        if model_no and model_no != str(model.model_number):
            continue
        comp = line[15:18].strip()
        offset = 19 if residue_record or line[19].strip() else 20
        chain = line[offset : offset + 1].strip()
        start, end = (21, 26) if residue_record else (offset + 1, offset + 5)
        number = line[start:end].strip()
        insertion = line[end : end + 1].strip()
        if not re.fullmatch(r"-?\d+", number) or not comp:
            continue
        for atom in [None] if residue_record else line[end + 1 :].split():
            yield {
                "kind": "residue" if residue_record else "atom",
                "label_chain": None,
                "label_seq": None,
                "chain": chain,
                "number": number,
                "insertion": insertion,
                "component": comp,
                "atom": atom,
                "alternative": "",
                "occupancy_flag": None,
                "evidence": line[:10],
            }


def _distance(residues, ligand):
    if ligand is None:
        return None
    distance = min(
        (
            math.dist(a.xyz, b.xyz)
            for r in residues
            if r
            for a in r.sites
            if not a.hydrogen
            for b in ligand.sites
            if not b.hydrogen
        ),
        default=None,
    )
    return round(distance, 4) if distance is not None else None


def context(model: Model, ligand: str | None = None):
    """Describe sequence omissions, coordinate anchors and construct boundaries.

    The requested ligand may be absent. Distances are to observed anchor sites
    only; the location and binding role of an unobserved loop remain unknown.
    """
    selected = defaultdict(list)
    for r in model.residues:
        if r.polymer:
            selected[r.chain, r.label_chain].append(r)
    reference = model.by_id.get(ligand)
    entities = defaultdict(lambda: defaultdict(list))
    for row in model.metadata.get("entity_poly_seq", []):
        entities[row["entity_id"]][int(row["num"])].append(row.get("mon_id"))
    scheme = defaultdict(dict)
    for row in model.metadata.get("pdbx_poly_seq_scheme", []):
        if row.get("seq_id"):
            scheme[row["asym_id"]][int(row["seq_id"])] = row
    annotations = list(_annotations(model))
    details = []
    for (chain, label), residues in selected.items():
        first, last = residues[0], residues[-1]
        expected = dict(entities[first.entity])
        for n, row in scheme[label].items():
            expected.setdefault(n, [row.get("mon_id")])
        relevant = [
            a.copy()
            for a in annotations
            if (a["label_chain"] == label if a["label_chain"] else a["chain"] == first.auth_chain)
        ]
        for a in relevant:
            if a["label_seq"] and a["kind"] == "residue":
                expected.setdefault(int(a["label_seq"]), [a["component"]])
        observed = {}
        conflicts = []
        for r in residues:
            if not r.label_seq:
                if expected:
                    conflicts.append(r.uid)
                continue
            n = int(r.label_seq)
            if n in observed or (expected and n not in expected):
                conflicts.append(r.uid)
            observed[n] = r
        if sorted(observed) != list(observed):
            conflicts.append(chain)
        gaps = []
        if observed and expected:
            unseen = sorted(expected.keys() - observed.keys())
            for _, members in groupby(enumerate(unseen), key=lambda pair: pair[1] - pair[0]):
                numbers = [n for _, n in members]
                left = observed.get(numbers[0] - 1)
                right = observed.get(numbers[-1] + 1)
                kind = (
                    "internal"
                    if left and right
                    else "start"
                    if right
                    else "end"
                    if left
                    else "unanchored"
                )
                gaps.append(
                    {
                        "kind": kind,
                        "positions": [
                            {
                                "label_seq": n,
                                "components": expected[n],
                                "author_number": scheme[label].get(n, {}).get("auth_seq_num")
                                or None,
                                "pdb_number": scheme[label].get(n, {}).get("pdb_seq_num") or None,
                                "insertion": scheme[label].get(n, {}).get("pdb_ins_code") or "",
                            }
                            for n in numbers
                        ],
                        "left": left.uid if left else None,
                        "right": right.uid if right else None,
                        "anchor_distance_to_reference_angstrom": _distance(
                            (left, right), reference
                        ),
                    }
                )
        # A missing residue record can also indicate a deposited site with zero
        # occupancy. Keep the distinction, never substitute an author-number guess.
        for a in relevant:
            matches = [
                r
                for r in residues
                if (
                    r.label_seq == a["label_seq"]
                    if a["label_seq"]
                    else (r.number, r.insertion) == (a["number"], a["insertion"])
                )
            ]
            a["matches"] = [r.uid for r in matches]
        unresolved = [
            a
            for a in relevant
            if a["kind"] == "residue"
            and (not a["label_seq"] or int(a["label_seq"]) in observed or not observed)
        ]
        details.append(
            {
                "chain": chain,
                "label_chain": label,
                "entity": first.entity,
                "first": first.uid,
                "last": last.uid,
                "first_component": first.name,
                "last_component": last.name,
                "declared_length": len(expected) or None,
                "observed_length": len(residues),
                "gaps": gaps,
                "ambiguous_positions": conflicts,
                "annotations": relevant,
                "unresolved_annotations": unresolved,
            }
        )
    return {
        "reference_ligand": ligand,
        "chains": details,
        "scope": "Distances describe observed flanking residues only. A gap needs a separate structural model. Coordinate boundaries alone do not establish terminal chemistry.",
    }


def sequence_findings(report):
    for row in report["chains"]:
        chain = row["chain"]
        if row["ambiguous_positions"]:
            yield issue(
                "ambiguous_sequence",
                f"{chain} has ambiguous or out-of-order label positions",
                row["ambiguous_positions"],
                "warning",
            )
        for gap in row["gaps"]:
            positions = gap["positions"]
            bounds = str(positions[0]["label_seq"])
            if len(positions) > 1:
                bounds += "–" + str(positions[-1]["label_seq"])
            yield issue(
                "sequence_gap",
                f"{chain} has {len(positions)} unobserved positions at {gap['kind']} ({bounds})",
                [r for r in (gap["left"], gap["right"]) if r] or [chain],
                "warning",
            )
        if row["unresolved_annotations"]:
            yield issue(
                "unresolved_sequence_annotation",
                f"Review unobserved or zero-occupancy residues in {chain}",
                [chain],
                "warning",
            )
