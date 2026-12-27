"""Select assembly instances, components and coherent observations before editing."""

from __future__ import annotations

import math
from collections import defaultdict

from .config import Selection
from .isotopes import exchange_pairs
from .model import Model, issue, token
from .runtime import ReviewRequired


def expand(model: Model, assembly: str | None, *, preview: bool = False):
    available = model.metadata["assemblies"]
    if model.metadata["source_record"].get("resource") == "assembly":
        if assembly and assembly != "deposited":
            raise ReviewRequired(
                "Already expanded assembly. Select deposited to avoid applying its operators twice."
            )
        return
    if assembly is None:
        if available or any(i["code"] == "assembly_annotations" for i in model.issues):
            msg = "Choose deposited coordinates or a biological assembly: " + ", ".join(available)
            if preview:
                model.issues.append(issue("assembly_choice", msg))
            else:
                raise ReviewRequired(msg)
        return
    if assembly == "deposited":
        return
    if assembly not in available:
        raise ValueError(f"Unknown assembly: {assembly}")
    copies = {}
    ops = {}
    for item in available[assembly]["operators"]:
        op = item["operator"]
        transform = (item["matrix"], item["translation"])
        if op in ops and ops[op] != transform:
            raise ReviewRequired("Assembly contains non-unique operator names")
        ops[op] = transform
        suffix = "@" + token(assembly) + "." + token(op)
        for r in model.residues:
            if r.label_chain not in item["labels"] and r.auth_chain not in item["chains"]:
                continue
            if (r.uid, suffix) in copies:
                continue
            copy = r.model_copy(deep=True)
            copy.operator = op
            copy.uid += suffix
            copy.chain += suffix
            for atom in copy.sites:
                atom.uid += suffix
                atom.xyz = tuple(
                    math.fsum(x * y for x, y in zip(atom.xyz, row)) + t
                    for row, t in zip(*transform)
                )
            copies[r.uid, suffix] = copy
    if not copies:
        raise ReviewRequired("Assembly did not resolve to any source coordinates")
    by_res = defaultdict(set)
    for uid, suffix in copies:
        by_res[uid].add(suffix)
    parents = model.parents
    links = []
    for link in model.links:
        left, right = by_res[parents[link.a].uid], by_res[parents[link.b].uid]
        if left != right:
            model.issues.append(
                issue(
                    "assembly_link",
                    "Assembly selection leaves unmatched linked components",
                    [link.a, link.b],
                )
            )
        for suffix in sorted(left & right):
            links.append(link.model_copy(update={"a": link.a + suffix, "b": link.b + suffix}))
    model.history.append(
        {
            "operation": "assembly",
            "assembly": assembly,
            "omitted_source_residues": [r.uid for r in model.residues if not by_res[r.uid]],
            "operators": available[assembly]["operators"],
        }
    )
    model.residues = list(copies.values())
    model.links = links
    model.assembly = assembly


def _conformation(r, choice):
    sites = [a for a in r.sites if not a.alt or a.alt == choice]
    names = {a.name for a in sites}
    return sites if len(sites) == len(names) and names == r.by_name.keys() else None


def _polymer_variants(model):
    """Separate chemical microheterogeneity from alternate sites in one residue."""
    positions = defaultdict(list)
    for r in model.residues:
        if not r.polymer:
            continue
        position = ("label", r.label_seq) if r.label_seq else ("author", r.number, r.insertion)
        positions[r.chain, r.label_chain, position].append(r)
    for group in positions.values():
        if len(group) < 2:
            continue
        labels = [label for r in group for label in r.alternatives]
        # Never transfer shared atoms between distinct chemical identities.
        # A unique label on each observed site is needed to discard one member.
        resolvable = (
            len({(r.entity, r.number, r.insertion) for r in group}) == 1
            and len({r.name for r in group}) == len(group)
            and len(set(labels)) == len(labels)
            and all(
                r.kind != "cap"
                and not exchange_pairs(r)
                and all(a.alt and not a.metal for a in r.sites)
                for r in group
            )
        )
        yield {
            "chain": group[0].chain,
            "resolvable": resolvable,
            "members": [{"uid": r.uid, "name": r.name, "labels": r.alternatives} for r in group],
        }


def _choices(model, chains, variants):
    """Inventory after assembly expansion, before filtering or resolving alternate sites."""
    components, alternatives = [], []
    for r in model.residues:
        row = {"uid": r.uid, "name": r.name, "chain": r.chain}
        if r.kind == "component":
            components.append({**row, "metal": any(a.metal for a in r.sites)})
        if not r.alternatives or exchange_pairs(r):
            continue
        options = []
        for label in r.alternatives:
            specific = [a for a in r.sites if a.alt == label]
            occupancies = [a.occupancy for a in specific if a.occupancy is not None]
            options.append(
                {
                    "label": label,
                    "complete": _conformation(r, label) is not None,
                    "sites": len(specific),
                    "occupancy_range": (
                        [min(occupancies), max(occupancies)]
                        if len(occupancies) == len(specific)
                        else None
                    ),
                }
            )
        alternatives.append({**row, "polymer": r.polymer, "options": options})
    return {
        "polymer_chains": sorted(chains),
        "components": components,
        "alternatives": alternatives,
        "polymer_variants": variants,
        "preexpanded": model.metadata["source_record"].get("resource") == "assembly",
    }


def select(model: Model, selection: Selection, *, preview=False) -> dict | None:
    deposited_waters = {
        r.uid: {
            "component": r.name,
            "sites": [a.uid for a in r.sites],
            "alternatives": r.alternatives,
        }
        for r in model.residues
        if r.kind == "water"
    }
    expand(model, selection.assembly, preview=preview)
    chains = {r.chain for r in model.residues if r.polymer}
    variants = list(_polymer_variants(model))
    available = _choices(model, chains, variants) if preview else None
    if missing := set(selection.chains) - chains:
        raise ValueError(f"Unknown polymer chain IDs: {sorted(missing)}")
    ids = model.by_id
    if missing := (set(selection.exclude) | set(selection.alternatives)) - ids.keys():
        raise ValueError(f"Unknown residue instance IDs: {sorted(missing)}")
    excluded = dict(selection.exclude)
    variant_ids = set()
    unresolved_variants = set()
    for group in variants:
        members = [r["uid"] for r in group["members"]]
        if group["resolvable"]:
            variant_ids.update(members)
        if selection.chains and group["chain"] not in selection.chains:
            continue
        remaining = [uid for uid in members if uid not in excluded]
        if not remaining:
            raise ReviewRequired("Cannot delete a polymer position by excluding all variants")
        if not group["resolvable"]:
            unresolved_variants.update(remaining)
            model.issues.append(
                issue(
                    "ambiguous_polymer_position",
                    "Conflicting polymer records at one position do not have distinct complete alternative labels. Review the source.",
                    members,
                )
            )
        elif len(remaining) != 1:
            unresolved_variants.update(remaining)
            model.issues.append(
                issue(
                    "polymer_variant",
                    "Retain one chemical identity at this position. Exclude other variants with reasons and select a conformation for the retained variant.",
                    members,
                )
            )
    for uid in excluded:
        r = ids[uid]
        if (
            (r.polymer and uid not in variant_ids)
            or r.kind in {"water", "ion"}
            or any(a.metal for a in r.sites)
        ):
            raise ReviewRequired(
                f"{uid} is protected. Use chain selection or explicit water decisions. Metal removal is unsupported."
            )
    if selection.chains:
        for r in model.residues:
            if r.polymer and r.chain not in selection.chains:
                excluded.setdefault(r.uid, "Unselected polymer chain")
    parents = model.parents
    retained = []
    discarded = set()
    for r in model.residues:
        if r.uid in excluded:
            discarded.update(a.uid for a in r.sites)
            continue
        choices = r.alternatives
        chosen = selection.alternatives.get(r.uid)
        if choices and exchange_pairs(r):
            if chosen is not None:
                raise ReviewRequired(f"Preserve both H/D isotope observations at {r.uid}")
            choices = []
        if chosen is not None and chosen not in choices:
            raise ValueError(f"Invalid alternative {chosen} for {r.uid}, expected {choices}")
        if choices and chosen is None and r.uid not in unresolved_variants:
            model.issues.append(
                issue(
                    "altloc_choice",
                    f"Choose a coherent conformation for {r.uid} from {choices}",
                    [r.uid],
                )
            )
        elif chosen:
            keep = _conformation(r, chosen)
            if keep is None:
                raise ReviewRequired(f"Conformation {chosen} at {r.uid} is incomplete or ambiguous")
            discarded.update(a.uid for a in r.sites if a not in keep)
            r.sites = keep
        retained.append(r)
    if not retained:
        raise ValueError("Selection removed all residues")
    if set(selection.alternatives) & excluded.keys():
        raise ValueError("An alternate decision addresses an excluded residue")
    if (lig := selection.reference_ligand) is not None and (
        lig in excluded or lig not in ids or ids[lig].kind != "component"
    ):
        raise ValueError("Reference ligand must identify a retained non-polymer component")
    links = []
    for link in model.links:
        count = int(link.a in discarded) + int(link.b in discarded)
        if count == 1 and link.kind not in {"hydrog", "saltbr"}:
            model.issues.append(
                issue(
                    "cut_link",
                    "Selection cuts an inter-site connection",
                    [parents[link.a].uid, parents[link.b].uid],
                )
            )
        if count == 0:
            links.append(link)
    model.links = links
    model.residues = retained
    copies = defaultdict(list)
    for r in retained:
        if r.kind == "water":
            copies[r.uid.split("@", 1)[0]].append(r.uid)
    model.metadata["water_selection"] = {
        "source_model": model.model_number,
        "deposited": deposited_waters,
        "selected_instances": dict(copies),
        "outside_assembly": sorted(deposited_waters.keys() - copies.keys()),
    }
    model.metadata["residue_order"] = [r.uid for r in retained]
    model.history.append(
        {
            "operation": "selection",
            "model": model.model_number,
            "assembly": model.assembly,
            "excluded": excluded,
            "discarded_sites": sorted(discarded),
            "alternatives": selection.alternatives,
            "reference_ligand": selection.reference_ligand,
        }
    )
    model.integrity()
    if not preview:
        blocking = [i for i in model.issues if i["severity"] in {"review", "error"}]
        if blocking:
            raise ReviewRequired(blocking[0]["message"], issues=blocking)
    return available
