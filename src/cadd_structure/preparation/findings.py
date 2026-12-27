"""Explain existing review gates and compare observations without overriding them."""

from __future__ import annotations

from collections import Counter, defaultdict

from .runtime import canonical_json, digest
from .validation import STRUCTURAL_RISKS, structural_issues

_ACTIONS = {
    "model_choice": "Select one model from the deposited ensemble.",
    "assembly_choice": "Review assembly definitions and choose the intended biological context.",
    "assembly_parent_required": "Fetch the deposited entry and select an assembly on that source.",
    "assembly_annotations": "Check chain and operator annotations against the original entry.",
    "altloc_choice": "Review occupancies and neighbors. Select a complete residue conformation.",
    "polymer_variant": "Review the alternative chemical identities and explicitly retain one at this position.",
    "ambiguous_polymer_position": "Inspect the original residue identities and alternate labels before choosing this chain.",
    "altloc_overlap": "Inspect the two conformers together and choose compatible alternatives.",
    "missing_heavy_atoms": "Review the missing sites and a proposed reconstruction against the source.",
    "standard_atom_element": "Compare atom identity and element to the residue definition.",
    "standard_bond_length": "Inspect bonded atoms and the selected conformer against the source.",
    "nonstandard_polymer": "Keep the observed chemistry and establish an explicit parameterization.",
    "chirality_outlier": "Review stereochemistry against the sequence and observed coordinates.",
    "heavy_overlap": "Inspect both atoms, alternatives, bonds and source density before relaxing them.",
    "occupancy": "Check deposited occupancy, isotope exchange and mutually exclusive sites.",
    "zero_occupancy": "Check the source and experimental support for the zero-occupancy position.",
    "water_identity": "Review oxygen identity, H/D observations, ion assignment and coordination.",
    "element_unknown": "Obtain an authoritative element assignment before parameterization.",
    "disulfide_candidate": "Check both sulfurs, neighboring cysteines and experimental links.",
    "histidine_tautomer": "Review both ring nitrogens, hydrogen bonds and metals before assigning a state.",
    "sensitive_state": "Review the metal environment or other sensitive contacts and assign a state explicitly.",
    "proton_parent": "Check the observed H/D assignment against a chemically compatible parent.",
    "ccd_stereo_conflict": "Reconcile the atom map, CCD entry and observed stereochemistry.",
    "sifts_no_match": "Check accession, assembly and residue numbering against the mapped entry.",
    "reviewed_md_flag": "Review the recorded value, threshold, contacts and original rationale.",
}

for _codes, _action in (
    (
        "assembly_link symmetry_link cut_link",
        "Review both link partners and their assembly copies together.",
    ),
    (
        "ambiguous_link bond_order_conflict dangling_conect duplicate_link",
        "Verify the link endpoints and order against the original connection records.",
    ),
    (
        "chain_break peptide_compression",
        "Inspect the two backbone sites and check for an unresolved break.",
    ),
    (
        "sequence_gap ambiguous_sequence unresolved_sequence_annotation",
        "Check sequence mapping, true termini and the need for an explicit modelling hypothesis.",
    ),
    (
        "ambiguous_disulfide invalid_disulfide disulfide_distance disulfide_state duplicate_disulfide",
        "Review sulfur partners, separation, protonation and deposited connectivity together.",
    ),
    (
        "acid_oxygen acid_protons",
        "Review the explicit proton and choose the proton-bearing oxygen.",
    ),
    (
        "charge_conflict state_conflict",
        "Reconcile charge and explicit hydrogens with the assignment.",
    ),
    (
        "coupled_group coupled_site",
        "Review the linked sites together and record the rationale for the joint assignment.",
    ),
    (
        "source_rama_outlier source_rota_outlier",
        "Check the deposited geometry and supporting density. Reassess the edited model separately.",
    ),
):
    _ACTIONS.update(dict.fromkeys(_codes.split(), _action))


def guidance(row):
    if row["severity"] in {"review", "error"}:
        impact = "Review before preparation"
    elif row["code"] in STRUCTURAL_RISKS:
        impact = "Blocks checked handoffs"
    else:
        impact = "Advisory"
    return {
        "impact": impact,
        "action": _ACTIONS.get(row["code"], "Review the source evidence and affected sites."),
    }


def _group(issues):
    keyed = defaultdict(list)
    for issue in issues:
        # Static experimental annotations and previously reviewed MD flags are
        # historical evidence. They do not describe a current geometry change.
        code = issue["code"]
        if code.startswith("source_") or code in {"sifts_no_match", "reviewed_md_flag"}:
            continue
        keyed[code, tuple(sorted(issue["ids"]))].append(issue)
    return keyed


def compare(source, model, current=None):
    """Pair identical tests on persistent IDs. Keep multiplicity and both observations."""
    old = _group(structural_issues(source))
    new = _group(structural_issues(model) if current is None else current)
    lost = {
        key: r.uid
        for r in model.removed_waters.values()
        for key in (r.uid, *(a.uid for a in r.sites))
    }
    history = defaultdict(list)
    for i, entry in enumerate(model.history):
        if entry["operation"] == "water":
            history[entry["water_id"]].append(
                {
                    "history_index": i,
                    **{k: entry[k] for k in ("scope", "action", "actor", "reason") if k in entry},
                }
            )
    added = defaultdict(list)
    before = source.atoms
    for r in model.residues:
        for a in r.sites:
            if a.uid not in before and a.origin == "reconstructed":
                added[r.uid].append(a.uid)
    bridges = {frozenset((e.a, e.b)): e for e in model.links if e.kind == "disulf"}
    frame = [source.source_sha256, source.model_number, source.assembly]
    records = []
    for key in sorted(old.keys() | new.keys()):
        code, ids = key
        initial, final = old[key], new[key]
        evidence = {}
        if not initial:
            status = "new"
        elif final:
            status = "persistent" if initial == final else "changed"
        elif removed := sorted({lost[uid] for uid in ids if uid in lost}):
            status = "water_excluded"
            evidence["water_decisions"] = {uid: history[uid] for uid in removed}
        elif code == "missing_heavy_atoms" and len(ids) == 1 and added[ids[0]]:
            status = "sites_reconstructed"
            evidence["added_sites"] = added[ids[0]]
        elif code == "disulfide_candidate" and frozenset(ids) in bridges:
            status = "link_recorded"
            evidence["link"] = bridges[frozenset(ids)].model_dump(mode="json")
        else:
            status = "no_longer_detected"
        records.append(
            {
                "id": digest(canonical_json([*frame, code, ids])),
                "code": code,
                "ids": list(ids),
                "status": status,
                "before": initial,
                "after": final,
                "evidence": evidence,
                "current_guidance": guidance(final[0]) if final else None,
            }
        )
    return {
        "scope": "Structural checks on the selected source and current model. A missing finding does not establish a repair. Experimental annotations and prior MD reviews stay separate.",
        "counts": dict(Counter(r["status"] for r in records)),
        "records": records,
    }
