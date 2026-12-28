"""Reviewed chemical states are independent of predictions and hydrogen geometry."""

from __future__ import annotations

import io
import logging
import threading
from collections import defaultdict
from pathlib import Path

from .coordination import coordination
from .formats import project
from .isotopes import analysis_copy, attached, exchange_pairs, normalized_name
from .model import PARENTS, Model, issue
from .runtime import ReviewRequired

ALIASES = {"HSD": "HID", "HSE": "HIE", "HSP": "HIP"}
# Neutral descriptors survive a change in simulation force-field vocabulary.
STATES = {
    "HID": ("HIS", 0, ["ND1"]),
    "HIE": ("HIS", 0, ["NE2"]),
    "HIP": ("HIS", 1, ["ND1", "NE2"]),
    "HIN": ("HIS", -1, []),
    "ASP": ("ASP", -1, []),
    "ASH": ("ASP", 0, ["OD2"]),
    "GLU": ("GLU", -1, []),
    "GLH": ("GLU", 0, ["OE2"]),
    "LYS": ("LYS", 1, ["NZ"]),
    "LYN": ("LYS", 0, ["NZ"]),
    "CYS": ("CYS", 0, ["SG"]),
    "CYM": ("CYS", -1, []),
    "CYX": ("CYS", 0, []),
}


DIAGNOSTIC = {
    "HIS": {"HD1": "ND1", "HE2": "NE2"},
    "ASP": {"HD1": "OD1", "HD2": "OD2"},
    "GLU": {"HE1": "OE1", "HE2": "OE2"},
    "LYS": {"HZ1": "NZ", "HZ2": "NZ", "HZ3": "NZ"},
    "CYS": {"HG": "SG"},
}


def _observations(residue, parent, problems):
    """Check names against proton-bearing atoms. A label alone cannot move a proton."""
    names = DIAGNOSTIC[parent]
    heavy = residue.by_name
    observations = []
    pairs = exchange_pairs(residue) if residue.alternatives else []
    exchange = {p["hydrogen"]: p for p in pairs}
    deuterium = {p["deuterium"] for p in pairs}
    for a in residue.sites:
        if not a.hydrogen or a.uid in deuterium:
            continue
        name = normalized_name(a)
        if parent == "LYS" and name in {"1HZ", "2HZ", "3HZ"}:
            name = "HZ" + name[0]
        target = names.get(name)
        # Check nonstandard hydrogen names near titratable atoms as well.
        possible = [
            b
            for b in residue.sites
            if b.name in names.values()
            and (not b.alt or not a.alt or b.alt == a.alt)
            and attached(b, a)
        ]
        if target is None and not possible:
            continue
        if (
            target not in heavy
            or len(possible) != 1
            or possible[0].name != target
            or (
                a.origin == "source"
                and (
                    any(
                        site.occupancy is not None and not 0 < site.occupancy <= 1
                        for site in (a, possible[0])
                    )
                    or (a.element in {"D", "T"} and a.occupancy != 1)
                )
            )
        ):
            problems.append(
                issue(
                    "proton_parent",
                    f"Resolve the observed proton and attachment at {residue.uid}",
                    [residue.uid, a.uid, *(b.uid for b in possible)],
                )
            )
            continue
        observations.append(
            {
                "site": a.uid,
                "name": name,
                "element": a.element,
                "origin": a.origin,
                "parent": possible[0].uid,
                "parent_name": target,
                "parent_occupancy": possible[0].occupancy,
                **({"exchange": exchange[a.uid]} if a.uid in exchange else {}),
            }
        )
    if len({a["name"] for a in observations}) != len(observations):
        problems.append(
            issue(
                "proton_parent",
                f"Duplicate proton or isotope observations at {residue.uid}",
                [residue.uid],
            )
        )
    return observations


def states(
    model: Model,
    assignments: dict[str, str],
    *,
    acid_sites: dict[str, str] | None = None,
    preview=False,
) -> tuple[dict, list]:
    """Report unresolved sites instead of letting a downstream engine assign a tautomer."""
    linked = set()
    parents = model.parents
    atoms = model.atoms
    for link in model.links:
        if link.kind == "disulf" or atoms[link.a].name == atoms[link.b].name == "SG":
            linked.update((parents[link.a].uid, parents[link.b].uid))
    metal_contacts = defaultdict(list)
    for metal in coordination(model):
        for contact in metal["contacts"]:
            if contact["kind"] == "protein":
                metal_contacts[contact["residue"]].append(
                    {
                        "metal_site": metal["site"],
                        "metal": metal["element"],
                        "metal_residue": metal["residue"],
                        **contact,
                    }
                )
    result = {}
    problems = []
    for r in model.residues:
        name = ALIASES.get(r.name, r.name)
        parent = PARENTS.get(name, name)
        if r.kind != "protein" or parent not in {"HIS", "ASP", "GLU", "LYS", "CYS"}:
            continue
        before = len(problems)
        observations = _observations(r, parent, problems)
        uncertain = len(problems) != before
        h = set() if uncertain else {a["name"] for a in observations}
        sensitive = [c for c in metal_contacts[r.uid] if c["name"] in DIAGNOSTIC[parent].values()]
        review = []
        if uncertain:
            review.append("uncertain_proton_attachment")
        if sensitive:
            review.append("metal_coordination")
        if parent == "LYS" and name == "LYS" and 0 < len(h) < 3:
            review.append("partial_lysine_hydrogens")
        if review and r.uid not in assignments:
            problems.append(
                issue(
                    "sensitive_state",
                    f"Review the side-chain state at {r.uid} ({', '.join(review)})",
                    [r.uid, *(c["metal_site"] for c in sensitive)],
                )
            )
        evidence = {}
        if name != parent:
            evidence["explicit_name"] = name
        if r.uid in linked:
            evidence["disulfide"] = "CYX"
        if parent == "HIS":
            protons = h & {"HD1", "HE2"}
            if protons:
                evidence["hydrogens"] = (
                    "HIP" if len(protons) == 2 else ("HID" if "HD1" in protons else "HIE")
                )
        elif parent in {"ASP", "GLU"}:
            oxygen_h = h & ({"HD1", "HD2"} if parent == "ASP" else {"HE1", "HE2"})
            if len(oxygen_h) > 1:
                problems.append(
                    issue("acid_protons", "Two diagnostic acid hydrogens require review", [r.uid])
                )
            if oxygen_h:
                evidence["hydrogens"] = "ASH" if parent == "ASP" else "GLH"
        elif parent == "CYS" and "HG" in h:
            evidence["hydrogens"] = "CYS"
        elif parent == "LYS" and {"HZ1", "HZ2", "HZ3"} <= h:
            evidence["hydrogens"] = "LYS"
        if r.uid in assignments:
            evidence["reviewed"] = assignments[r.uid]
        requested = (
            evidence.get("reviewed")
            or evidence.get("explicit_name")
            or evidence.get("disulfide")
            or evidence.get("hydrogens")
        )
        if not requested and parent != "HIS" and not uncertain:
            requested = parent
            evidence["standard_assumption"] = parent
        if not requested and not uncertain:
            problems.append(
                issue("histidine_tautomer", "Choose a histidine tautomer or charged state", [r.uid])
            )
        elif requested and (
            STATES[requested][0] != parent
            or (requested == "CYX") != (r.uid in linked)
            or any(
                v != requested
                and not (k == "hydrogens" and requested == "HIP" and v in {"HID", "HIE"})
                for k, v in evidence.items()
            )
        ):
            problems.append(
                issue("state_conflict", f"Contradictory evidence at {r.uid}: {evidence}", [r.uid])
            )
        charges = {
            a.name: a.charge for a in r.sites if a.charge and a.name not in {"C", "O", "N", "OXT"}
        }
        if requested and charges and sum(charges.values()) != STATES[requested][1]:
            problems.append(
                issue("charge_conflict", f"Side-chain charge conflicts with {requested}", [r.uid])
            )
        _, charge, proton_sites = STATES[requested] if requested else (parent, None, [])
        if requested == "ASH" and "HD1" in h:
            proton_sites = ["OD1"]
        elif requested == "GLH" and "HE1" in h:
            proton_sites = ["OE1"]
        if requested in {"ASH", "GLH"}:
            if selected := (acid_sites or {}).get(r.uid):
                if selected not in r.by_name or (observations and selected not in proton_sites):
                    problems.append(
                        issue(
                            "acid_oxygen",
                            f"Selected acid oxygen is missing or conflicts with an observed proton at {r.uid}",
                            [r.uid],
                        )
                    )
                proton_sites = [selected]
                evidence["reviewed_oxygen"] = selected
            elif not observations:
                evidence["template_oxygen"] = proton_sites[0]
        result[r.uid] = {
            "parent": parent,
            "state": requested,
            "evidence": evidence,
            "side_chain_charge": charge,
            "observed_protons": observations,
            "review_reasons": review,
            "metal_contacts": sensitive,
            "proton_sites": proton_sites,
            "atom_ids": [r.by_name[n].uid for n in proton_sites if n in r.by_name],
        }
    if unknown := set(assignments) - result.keys():
        raise ReviewRequired(f"Unknown or unsupported state assignments: {sorted(unknown)}")
    if problems and not preview:
        raise ReviewRequired(problems[0]["message"], issues=problems)
    return result, problems


def prediction_input(model: Model):
    copy, policy = analysis_copy(model, propka=True)
    return project(copy), policy


class _PredictionWarnings(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.thread_id = threading.get_ident()
        self.messages = []

    def emit(self, record):
        if record.thread == self.thread_id:
            self.messages.append(
                {"source": record.name, "level": record.levelname, "message": record.getMessage()}
            )


def predict(model: Model, path: Path, ph: float) -> dict:
    """Calculate PROPKA evidence in the selected frame without importing any resulting coordinates."""
    try:
        from propka.run import single
    except ImportError as exc:
        raise RuntimeError("Install caddforge-structure[prepare] for PROPKA") from exc
    projection, policy = prediction_input(model)
    reverse = {value: key for key, value in projection.residues.items()}
    diagnostics = _PredictionWarnings()
    logger = logging.getLogger("propka")
    logger.addHandler(diagnostics)
    try:
        prediction = single(
            "structure.pdb", stream=io.StringIO(projection.data.decode("ascii")), write_pka=False
        )
        prediction.write_pka(filename=str(path))
    finally:
        logger.removeHandler(diagnostics)
        diagnostics.close()
    groups = prediction.conformations["AVR"].get_titratable_groups()
    entries = []

    def group_id(group):
        a = group.atom
        key = f"{a.chain_id.strip() or '_'}:{a.res_num}"
        if a.icode.strip():
            key += ":" + a.icode.strip()
        if key not in reverse:
            raise ReviewRequired(f"Cannot map PROPKA group {group.label} to a selected residue")
        return reverse[key]

    for group in groups:
        neighbors = group.non_covalently_coupled_groups + group.covalently_coupled_groups
        entries.append(
            {
                "residue": group_id(group),
                "group": group.type,
                "label": group.label,
                "pka": group.pka_value,
                "model_pka": group.model_pka,
                "burial": group.buried,
                "coupled": [g.label for g in neighbors],
                "coupled_residues": [group_id(g) for g in neighbors],
            }
        )
    return {
        "ph": ph,
        "input_sha256": projection.record()["sha256"],
        **({"isotope_projection": policy} if policy else {}),
        "engine_warnings": diagnostics.messages,
        "groups": entries,
        "networks": coupled_networks(entries),
        "limitations": [
            "Estimates are evidence only. No state changes are applied.",
            "Verify ligand charge, metals and coupled sites independently. PDB has limited bond semantics.",
        ],
        "components": [r.uid for r in model.residues if r.kind not in {"protein", "water"}],
        "sidecar_only_links": projection.omitted_links,
    }


def coupled_networks(groups):
    """Connected components of reported group couplings, at residue resolution."""
    neighbors = defaultdict(set)
    for group in groups:
        if len(group["coupled"]) != len(group["coupled_residues"]):
            raise ValueError("Incomplete PROPKA coupling correspondence")
        for uid in group["coupled_residues"]:
            neighbors[uid].add(group["residue"])
            neighbors[group["residue"]].add(uid)
    result = []
    while neighbors:
        queue = [min(neighbors)]
        members = set()
        while queue:
            uid = queue.pop()
            if uid not in members:
                members.add(uid)
                queue.extend(neighbors.pop(uid) - members)
        result.append(sorted(members))
    return result


def review_groups(model, groups):
    """Keep expert knowledge separate from engine-predicted coupling networks."""
    selected = {r.uid for r in model.residues if r.kind == "protein"}
    for label, members in groups.items():
        if invalid := set(members) - selected:
            raise ReviewRequired(
                f"Review group {label} needs selected protein residues. Check {sorted(invalid)}"
            )
    return groups


def check_couplings(model, prediction, decisions, config):
    """Require positive review of every member. Preserve unsupported chemistry."""
    residues = model.by_id
    networks = []
    if prediction is not None:
        networks = coupled_networks(prediction["groups"])
        if networks != prediction["networks"] or any(
            row["residue"] not in residues for row in prediction["groups"]
        ):
            raise ValueError("Unmapped or inconsistent PROPKA evidence")
    networks.extend(review_groups(model, config.review_groups).values())
    coupled = {uid for group in networks for uid in group}
    if not coupled <= residues.keys():
        raise ValueError("Unknown residue in coupled PROPKA network")
    external = coupled - decisions.keys()
    if invalid := config.coupled_site_reviews.keys() - external:
        raise ReviewRequired(f"Review context changed for grouped sites {sorted(invalid)}")
    problems = []
    for network in networks:
        for uid in network:
            if uid in external and uid not in config.coupled_site_reviews:
                problems.append(
                    issue(
                        "coupled_group",
                        f"Explain why the existing chemistry of {uid} should be retained in this group",
                        network,
                    )
                )
            if uid in decisions and uid not in config.residue_states:
                problems.append(
                    issue(
                        "coupled_site",
                        f"Assign an explicit state to {uid} after reviewing its group",
                        network,
                    )
                )
    if problems:
        raise ReviewRequired(problems[0]["message"], issues=problems)


def evidence_status(model, paths):
    """Keep the input evidence and distinguish it from a current prediction."""
    from .package import read_json

    if "pka_report" not in paths:
        return {"status": "not_requested"}
    report = read_json(paths["pka_report"])
    changes = []
    if model.removed_waters:
        changes.append("water_inventory")
    if any(h["operation"] == "md/minimize" for h in model.history):
        changes.append("refinement")
    if any(
        h["operation"] in {"md/fix-structure", "water_hydrogens"} and h["added_sites"]
        for h in model.history
    ):
        changes.append("added_atoms")
    return {
        "status": "previous_context" if changes else "input_evidence",
        "input_sha256": report["input_sha256"],
        "changes_since_prediction": changes,
        "networks": report["networks"],
        "ph": report["ph"],
    }
