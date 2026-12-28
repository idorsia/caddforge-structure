"""Explicit, non-destructive modelling proposals from an isolated ProMod3 worker."""

from __future__ import annotations

import csv
import itertools
import math
import os
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.reporting import report_stage

from . import polymer, prediction
from .config import PREDICTION_INPUTS, Loop, ModellingConfig
from .formats import mmcif, source_notices
from .model import PARENTS, Model, Residue, Site, load_model, rows, token
from .package import read_json
from .pose_manifest import ORIGINS
from .runtime import Output, ReviewRequired, StructureWorkflow, canonical_json, digest
from .selection import select
from .validation import STANDARD_HEAVY, inventory, missing_atoms, structural_issues
from .views import Views, confidence_review

LETTER = {gemmi.find_tabulated_residue(name).one_letter_code: name for name in STANDARD_HEAVY}
BACKBONE = {"N", "CA", "C", "O"}
SCOPE = (
    "Unminimized modelling alternatives. No confidence or biological validation is implied. "
    "Cluster membership and stem fit are descriptive. ProMod3 sees an isolated protein chain. "
    "Check the surrounding structure, density, chemical states, clashes and functional role before reuse."
)


def _engine(request, scratch):
    launcher = os.environ.get("CADD_STRUCTURE_PROMOD3_PYTHON", "")
    if not Path(launcher).is_absolute():
        raise ValueError("Set CADD_STRUCTURE_PROMOD3_PYTHON to an isolated ProMod3 interpreter")
    worker = Path(__file__).resolve().with_name("_promod3.py")
    message = canonical_json(request)
    with TemporaryDirectory(dir=scratch) as tmp:
        root = Path(tmp)
        (root / "request.json").write_bytes(message)
        try:
            proc = subprocess.run(
                [launcher, "-I", str(worker)],
                cwd=root,
                timeout=1200,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ValueError(f"ProMod3 worker unavailable: {exc}") from exc
        if proc.returncode:
            raise ValueError(
                f"ProMod3 worker exited {proc.returncode}. "
                + proc.stderr.decode(errors="replace")[-720:]
            )
        result = read_json(root / "response.json")
        if result["request_sha256"] != digest(message) or result["software"][
            "worker_sha256"
        ] != file_sha256(worker):
            raise ValueError("Mismatched ProMod3 worker or input projection")
        if len(result["proposals"]) > request["budget"]:
            raise ValueError("Unexpected number of ProMod3 candidates")
        if result["software"]["link_reference_sha256"] != digest(
            canonical_json(result["link_reference"])
        ):
            raise ValueError("OpenStructure geometry references differ from worker provenance")
        canonical_json(result)  # fail on nonfinite coordinates or diagnostics
        return result


def _projection(chain, sidechains):
    residues = []
    for r in chain:
        name = PARENTS.get(r.name, r.name)
        if r.kind != "protein" or name not in STANDARD_HEAVY:
            raise ReviewRequired(f"Template projection cannot translate {r.uid} {r.name}")
        atoms = {a.name: a for a in r.sites if not a.hydrogen and a.name != "OXT"}
        expected = STANDARD_HEAVY[name]
        if r.uid in sidechains:
            if not expected - atoms.keys() or atoms.keys() not in (BACKBONE, BACKBONE | {"CB"}):
                raise ReviewRequired(f"{r.uid}: model only a missing side chain beyond CA or CB")
        elif atoms.keys() != expected:
            raise ReviewRequired(f"{r.uid}: inspect missing or extra heavy sites before modelling")
        if any(
            a.element != a.name[0] or a.occupancy is not None and not 0 < a.occupancy <= 1
            for a in atoms.values()
        ):
            raise ReviewRequired(f"{r.uid}: uncertain heavy-atom identity or occupancy in template")
        residues.append(
            {"name": name, "atoms": [[a.name, a.element, a.xyz] for a in atoms.values()]}
        )
    return residues


def _loop_alignment(chain, sequence, gaps, loop):
    """Keep other declared omissions as gaps. Only the requested columns can be emitted."""
    requested = [g for g in gaps if (g["left"], g["right"]) == (loop.left, loop.right)]
    if len(requested) != 1 or requested[0]["kind"] != "internal":
        raise ReviewRequired(
            "Select the observed left and right anchors of one declared internal gap"
        )
    chosen = requested[0]
    if [row["components"] for row in chosen["positions"]] != [[LETTER[c]] for c in loop.sequence]:
        raise ReviewRequired(
            "Requested loop sequence differs from the unambiguous declared residues"
        )
    by_left = {g["left"]: g for g in gaps}
    if None in by_left or len(by_left) != len(gaps):
        raise ReviewRequired("Unanchored or ambiguous template gaps")
    alignment, template, target, emit = [], [], [], []
    for i, (r, code) in enumerate(zip(chain, sequence, strict=True)):
        alignment.append(r.uid)
        template.append(code)
        target.append(code)
        gap = by_left.pop(r.uid, None)
        if gap is None:
            continue
        if i + 1 == len(chain) or gap["right"] != chain[i + 1].uid:
            raise ReviewRequired("The selected anchors enclose observed residues")
        if {"OXT", "HXT"} & r.by_name.keys() or {"H2", "H3"} & chain[i + 1].by_name.keys():
            raise ReviewRequired("Inspect terminal chemistry at the proposed gap")
        for row in gap["positions"]:
            names = row["components"]
            if len(names) != 1 or names[0] not in STANDARD_HEAVY:
                raise ReviewRequired("Unresolved or modified sequence in a template gap")
            template.append("-")
            alignment.append(None)
            target.append(gemmi.find_tabulated_residue(names[0]).one_letter_code)
            if gap is chosen:
                emit.append(len(target))
    if by_left:
        raise ReviewRequired("Missing protein anchors for declared sequence gaps")
    return chosen, "".join(template), "".join(target), alignment, emit


def _addresses(chain, gap, context):
    for pos in gap["positions"]:
        notes = [
            note
            for note in context["annotations"]
            if note["kind"] == "residue" and note["label_seq"] == str(pos["label_seq"])
        ]
        for note in notes:
            if (
                note["chain"]
                and note["chain"] != chain[0].auth_chain
                or note["component"]
                and note["component"] not in pos["components"]
            ):
                raise ReviewRequired("Conflicting missing-residue identities")
        numbers = {(note["number"], note["insertion"]) for note in notes if note["number"]}
        if pos["author_number"]:
            numbers.add((pos["author_number"], pos["insertion"]))
        if len(numbers) > 1:
            raise ReviewRequired("Conflicting author numbers in the declared omission")
        if numbers:
            number, insertion = numbers.pop()
            if pos["insertion"] and insertion != pos["insertion"]:
                raise ReviewRequired("Conflicting insertion codes in the declared omission")
            pos.update(author_number=number, insertion=insertion)


def _template_chain(chain, assembly):
    caps = [r.uid for r in chain if r.kind == "cap"]
    if caps:
        if chain[0].name == "ACE":
            chain = chain[1:]
        if chain and chain[-1].name == "NME":
            chain = chain[:-1]
    if len(chain) < 2 or len({(r.label_chain, r.entity) for r in chain}) != 1:
        raise ReviewRequired("Select one identified template chain with at least two residues")
    if assembly != "deposited":
        raise ReviewRequired(
            "Use deposited template instances. Evaluate biological copies separately."
        )
    return chain, caps


def _gaps(context):
    if context["ambiguous_positions"] or context["unresolved_annotations"]:
        raise ReviewRequired("Resolve ambiguous or unnumbered omissions before modelling")
    return [gap for gap in context["gaps"] if gap["kind"] not in {"start", "end"}]


def inspection_options(model, contexts):
    """Offer tasks supported by the inspected observations. Never run a modeller here."""
    from copy import deepcopy

    issues = [i for i in model.issues if i["severity"] in {"review", "error"}]
    if issues:
        return {"blocked": issues[0]["message"], "chains": []}
    if any(a.origin == "reconstructed" for r in model.residues for a in r.sites):
        return {
            "blocked": "Inspect the original selection without rebuilding atoms first.",
            "chains": [],
        }
    details = {(c["chain"], c["label_chain"]): c for c in contexts["chains"]}
    chains = {}
    for r in model.residues:
        if r.polymer:
            chains.setdefault(r.chain, []).append(r)
    missing = {res.uid: names for res, names in missing_atoms(model)}
    options = []
    for name, members in chains.items():
        row = {"chain": name, "sidechains": [], "loops": []}
        options.append(row)
        try:
            chain, _ = _template_chain(members, model.assembly)
            context = details[name, chain[0].label_chain]
            gaps = _gaps(context)
            sidechains = [r for r in chain if r.uid in missing]
            projection = _projection(chain, {r.uid for r in sidechains})
            sequence = gemmi.one_letter_code([r["name"] for r in projection])
            if gaps and sidechains:
                raise ReviewRequired(
                    "Resolve incomplete observed residues before modelling an internal gap."
                )
            row.update(
                template_sequence=sequence,
                label_chain=chain[0].label_chain,
                sidechains=[
                    {"uid": r.uid, "component": r.name, "missing": missing[r.uid]}
                    for r in sidechains
                ],
            )
            for gap in gaps:
                if gap["kind"] != "internal" or any(
                    len(p["components"]) != 1 or p["components"][0] not in STANDARD_HEAVY
                    for p in gap["positions"]
                ):
                    raise ReviewRequired(
                        "Resolve missing anchors or uncertain sequence before selecting a loop."
                    )
                loop = Loop(
                    left=gap["left"],
                    right=gap["right"],
                    sequence=gemmi.one_letter_code([p["components"][0] for p in gap["positions"]]),
                )
                task = {
                    "request": loop.model_dump(),
                    "first": gap["positions"][0]["label_seq"],
                    "last": gap["positions"][-1]["label_seq"],
                    "distance_angstrom": gap["anchor_distance_to_reference_angstrom"],
                }
                try:
                    _loop_alignment(chain, sequence, gaps, loop)
                    _addresses(chain, deepcopy(gap), context)
                except ReviewRequired as exc:
                    task["blocked"] = str(exc)
                row["loops"].append(task)
        except ReviewRequired as exc:
            row["blocked"] = str(exc)
    return {"chains": options}


def _plan(model, config):
    chain, caps = _template_chain(
        [r for r in model.residues if r.chain == config.chain and r.polymer],
        model.assembly,
    )
    if not set(config.sidechains) <= {r.uid for r in chain}:
        raise ValueError("Unknown side-chain site on the selected chain")
    residues = _projection(chain, config.sidechains)
    sequence = gemmi.one_letter_code([r["name"] for r in residues])
    context = next(
        row
        for row in polymer.context(model, config.selection.reference_ligand)["chains"]
        if row["chain"] == config.chain and row["label_chain"] == chain[0].label_chain
    )
    missing = _gaps(context)
    gap = None
    if config.loop:
        mode = "loop"
        gap, template, target, alignment, emit = _loop_alignment(
            chain, sequence, missing, config.loop
        )
        _addresses(chain, gap, context)
    else:
        if missing:
            raise ReviewRequired("Resolve internal template gaps separately")
        if config.homology:
            mode = "homology"
            template, target = config.homology.template, config.homology.target
            if template.replace("-", "") != sequence:
                raise ReviewRequired(
                    "Aligned template sequence differs from the selected coordinate chain"
                )
            emit = list(range(1, len(target) + 1))
        else:
            mode = "sidechains"
            target = template = sequence
            emit = [i for i, r in enumerate(chain, 1) if r.uid in config.sidechains]
        observed = iter(chain)
        alignment = [None if code == "-" else next(observed).uid for code in template]
    insertion = [i for i in emit if template[i - 1] == "-"]
    exclude = set(config.exclude_entries)
    if entry := model.metadata.get("entry"):
        exclude.add(entry.lower())
    request = {
        "residues": residues,
        "target": target,
        "template": template,
        "seed": config.seed,
        "radius": config.cluster_radius_angstrom,
        "iterations": 5000,
        "tolerance": 0.01,
        "max_link_z": 5.0,
        "budget": config.max_candidates * 4 if "-" in template else 1,
        "exclude": sorted(exclude),
        "emit": emit,
        "insertion": insertion,
    }
    plan = {
        "mode": mode,
        "template": template,
        "target": target,
        "template_residue_by_column": alignment,
        "gap": gap,
        "other_omissions": [g for g in context["gaps"] if g is not gap],
        "terminal_caps_outside_projection": caps,
        "emit": emit,
        "source_sha256": model.source_sha256,
        "source_entry": model.metadata.get("entry"),
        "source_model": model.model_number,
        "source_kind": model.source_kind,
        "template_inventory": inventory(model),
        "settings": {
            k: v for k, v in config.scientific_config().items() if k not in config.input_fields
        },
        "projection_sha256": digest(canonical_json(request)),
        "ccd_iterations": request["iterations"],
        "ccd_tolerance_angstrom": request["tolerance"],
        "max_link_z": request["max_link_z"],
        "peptide_twist_limit_degrees": 30.0,
        "excluded_donors": sorted(exclude),
    }
    if prior := model.metadata.get("prediction"):
        plan["template_prediction"] = prior
        plan["template_source_plddt"] = {
            r.uid: r.source_plddt for r in chain if r.source_plddt is not None
        }
    return plan, request


def _sites(proposal, plan):
    positions = [row["position"] for row in proposal["rows"]]
    if positions != plan["emit"]:
        raise ValueError("Unexpected ProMod3 residue inventory")
    built = {}
    for row in proposal["rows"]:
        i = row["position"]
        name = LETTER[plan["target"][i - 1]]
        names = [v[0] for v in row["atoms"]]
        if (
            row["name"] != name
            or len(names) != len(set(names))
            or set(names) != STANDARD_HEAVY[name]
        ):
            raise ValueError(f"Unexpected ProMod3 atom identities at target position {i}")
        result = []
        for label, element, xyz in row["atoms"]:
            if element != label[0]:
                raise ValueError("ProMod3 returned the wrong element")
            result.append(
                Site(
                    uid=f"pm{i}:{label}",
                    name=label,
                    auth_name=label,
                    xyz=xyz,
                    element=element,
                    source_id=None,
                    origin="modelled",
                )
            )
        built[i] = result
    if "-" in plan["template"]:
        if proposal["donor"]["entry"].lower() in plan["excluded_donors"]:
            raise ValueError("Excluded template fragment returned by ProMod3")
        for end in ("initial", "n", "c"):
            value = proposal[f"{end}_stem_rmsd_angstrom"]
            if value < 0 or not math.isfinite(value):
                raise ValueError("Invalid stem RMSD returned by ProMod3")
    return built


def _homology(parent, plan, built):
    chain = []
    seq = []
    for pos, sites in built.items():
        name = LETTER[plan["target"][pos - 1]]
        seq.append({"entity_id": "1", "num": str(pos), "mon_id": name, "hetero": "n"})
        chain.append(
            Residue(
                uid=f"A:{pos}",
                chain="A",
                auth_chain="A",
                number=str(pos),
                insertion="",
                label_chain="A",
                label_seq=str(pos),
                entity="1",
                name=name,
                auth_name=name,
                kind="protein",
                sites=sites,
            )
        )
    return Model(
        source_sha256=parent.source_sha256,
        source_kind="modelled",
        source_format="cif",
        model_number=1,
        assembly="deposited",
        residues=chain,
        metadata={
            "entity": [{"id": "1", "type": "polymer"}],
            "entity_poly": [
                {
                    "entity_id": "1",
                    "type": "polypeptide(L)",
                    "pdbx_seq_one_letter_code_can": plan["target"],
                }
            ],
            "entity_poly_seq": seq,
        },
    ), [{"residue": r.uid, "number_source": "new_target_sequence"} for r in chain]


def _add_loop(child, plan, built):
    by_id = child.by_id
    gap = plan["gap"]
    left = by_id[gap["left"]]
    location = child.residues.index(left) + 1
    used = {(r.number, r.insertion) for r in child.residues if r.auth_chain == left.auth_chain}
    assigned = []
    for (pos, sites), row in zip(built.items(), gap["positions"], strict=True):
        seq = str(row["label_seq"])
        ins = row["insertion"]
        number = row["author_number"] or row["pdb_number"]
        if number:
            source = "deposited_author_number" if row["author_number"] else "scheme_pdb_number"
            if (number, ins) in used:
                raise ReviewRequired(
                    "Deposited numbering of a missing residue collides with an observed site"
                )
        else:
            source = "provisional_label_sequence"
            number = seq
            if (number, ins) in used:
                source = "provisional_unused_number"
                free = 1
                while (str(free), ins) in used:
                    free += 1
                number = str(free)
        used.add((number, ins))
        uid = left.chain + ":" + token(number) + (":" + token(ins) if ins else "")
        name = LETTER[plan["target"][pos - 1]]
        residue = Residue(
            uid=uid,
            chain=left.chain,
            auth_chain=left.auth_chain,
            number=number,
            insertion=ins,
            label_chain=left.label_chain,
            label_seq=seq,
            entity=left.entity,
            name=name,
            auth_name=name,
            kind="protein",
            sites=sites,
        )
        child.residues.insert(location, residue)
        location += 1
        assigned.append({"residue": uid, "label_seq": seq, "number_source": source})
    return assigned


def _child(parent, plan, built):
    if plan["mode"] == "homology":
        return _homology(parent, plan, built)
    child = parent.model_copy(deep=True)
    child.source_kind = "modelled"
    if plan["mode"] == "loop":
        assigned = _add_loop(child, plan, built)
    else:
        assigned = []
        by_id = child.by_id
        for pos, sites in built.items():
            r = by_id[plan["template_residue_by_column"][pos - 1]]
            present = r.by_name
            for a in sites:
                if a.name not in present:
                    r.sites.append(a)
                elif math.dist(a.xyz, present[a.name].xyz) > 1e-4:
                    raise ReviewRequired(
                        f"A proposed side chain depends on moving {r.uid} {a.name}"
                    )
            assigned.append({"residue": r.uid, "number_source": "template"})
    child.integrity()
    return child, assigned


def _inventory_digest(model):
    return digest(
        canonical_json(
            {
                "residues": [
                    [
                        r.uid,
                        r.label_chain,
                        r.label_seq,
                        r.name,
                        r.entity,
                        [
                            [
                                a.uid,
                                a.origin,
                                a.name,
                                a.element,
                                a.alt,
                                a.xyz,
                                a.occupancy,
                                a.b_iso,
                                a.charge,
                            ]
                            for a in r.sites
                        ],
                    ]
                    for r in model.residues
                ],
                "links": sorted([e.a, e.b, e.kind, e.order or 0] for e in model.links),
            }
        )
    )


def recover_candidate(model, block):
    """Bind the portable coordinate file to its hypothesis and recover original site identities."""
    source = model.metadata["source_record"]
    if model.source_kind != "modelled" or source.get("provider") != "promod3":
        raise ReviewRequired(
            "ProMod3 candidates require source_kind: modelled and the matching source record"
        )
    evidence = source["modelling"]
    if block.find_value("_caddforge_modelling.evidence_sha256") != digest(canonical_json(evidence)):
        raise ValueError("ProMod3 evidence does not match this candidate")
    if list(rows(block, "_caddforge_source_notice.")) != source_notices(model):
        raise ValueError("Candidate source notices differ from modelling evidence")
    remap = {}
    index = list(rows(block, "_caddforge_site."))
    atoms = ((r, a) for r in model.residues for a in r.sites)
    for (r, a), item in zip(atoms, index, strict=True):
        uid = item["atom_uid"]
        if (
            item["id"] != a.source_id
            or item["residue_uid"] != r.uid
            or item["origin"] not in {"source", "modelled"}
            or not uid.startswith("a" if item["origin"] == "source" else "pm")
            or any(
                ch not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_.:%~"
                for ch in uid
            )
        ):
            raise ValueError("Invalid modelling atom or residue mapping")
        remap[a.uid] = uid
        a.uid = uid
        a.origin = item["origin"]
    for link in model.links:
        link.a, link.b = remap[link.a], remap[link.b]
    model.integrity()
    if _inventory_digest(model) != evidence["inventory_sha256"]:
        raise ValueError("Modelling atom or connectivity evidence changed")


def _joins(child, sites, references, plan):
    groups = {}
    for r in child.residues:
        if r.kind == "protein":
            groups.setdefault((r.chain, r.label_chain), []).append(r)
    for chain in groups.values():
        for left, right in itertools.pairwise(chain):
            if not {left.uid, right.uid} & sites:
                continue
            ca, c, n, cb = (
                gemmi.Position(*r.by_name[label].xyz)
                for r, label in ((left, "CA"), (left, "C"), (right, "N"), (right, "CA"))
            )
            oxygen = gemmi.Position(*left.by_name["O"].xyz)
            omega = math.degrees(gemmi.calculate_dihedral(ca, c, n, cb))
            oxygen_torsion = math.degrees(gemmi.calculate_dihedral(oxygen, c, n, cb))
            values = {
                "C_N": c.dist(n),
                "CA_C_N": math.degrees(gemmi.calculate_angle(ca, c, n)),
                "C_N_CA": math.degrees(gemmi.calculate_angle(c, n, cb)),
                "O_C_N": math.degrees(gemmi.calculate_angle(oxygen, c, n)),
            }
            category = {"PRO": "PRO_CIS" if abs(omega) < 90 else "PRO_TRANS", "GLY": "GLY"}.get(
                right.name, "PEPTIDE"
            )
            z = {}
            for name, value in values.items():
                mean, sd = references["bond_data" if name == "C_N" else "angle_data"][category][
                    name
                ]
                z[name] = (value - mean) / sd
            twist = min(abs(omega), 180 - abs(omega))
            bend = abs(180 - abs(omega - oxygen_torsion))
            if not all(map(math.isfinite, (*z.values(), omega, oxygen_torsion))):
                raise ValueError("Degenerate modelled peptide geometry")
            flags = []
            if any(abs(v) > plan["max_link_z"] for v in z.values()):
                flags.append("peptide_geometry")
            if max(twist, bend) > plan["peptide_twist_limit_degrees"]:
                flags.append("peptide_twist")
            if abs(omega) < 90 and right.name != "PRO":
                flags.append("nonproline_cis")
            yield {
                "left": left.uid,
                "right": right.uid,
                "cn_angstrom": values["C_N"],
                "o_c_n_degrees": values["O_C_N"],
                "ca_c_n_degrees": values["CA_C_N"],
                "c_n_ca_degrees": values["C_N_CA"],
                "omega_degrees": omega,
                "carbonyl_bend_degrees": bend,
                "reference": category,
                "z": z,
                "flags": flags,
            }


def _screen(child, numbering, proposal, references, plan):
    from .waters import Grid

    sites = {a.uid for a in child.atoms.values() if a.origin == "modelled"}
    changed = {row["residue"] for row in numbering}
    hits = [
        item for item in structural_issues(child) if (sites | changed).intersection(item["ids"])
    ]
    blockers = {
        "heavy_overlap",
        "altloc_overlap",
        "chirality_outlier",
        "standard_atom_element",
        "standard_bond_length",
        "missing_heavy_atoms",
        "chain_break",
        "peptide_compression",
        "ambiguous_disulfide",
        "disulfide_state",
    }
    reasons = sorted({item["code"] for item in hits} & blockers)
    if proposal["ring_punch"]:
        reasons.append("protein_ring_punch")
    contacts = {}
    grid = Grid(child)
    atoms = child.atoms
    for uid in sorted(sites):
        for r, a, d in grid.near(atoms[uid], 4.0):
            if r.uid in changed or r.kind == "protein" and not a.metal:
                continue
            if r.uid not in contacts or d < contacts[r.uid]["distance_angstrom"]:
                contacts[r.uid] = {
                    "kind": r.kind,
                    "component": r.name,
                    "distance_angstrom": d,
                    "partner": a.uid,
                    "modelled_atom": uid,
                }
    joins = list(_joins(child, changed, references, plan)) if plan["mode"] != "sidechains" else []
    reasons.extend(flag for pair in joins for flag in pair["flags"])
    return {
        "rejected_for": sorted(set(reasons)),
        "findings": hits,
        "environment_within_4_angstrom": contacts,
        "peptides": joins,
        "modelled_sites": len(sites),
    }


def _emit(out, child, number, evidence):
    prefix = f"candidates/{number:03}/"
    path = out.file(f"candidate_{number}", prefix + "model.cif")
    path.write_bytes(
        mmcif(
            child,
            modelling_evidence=digest(canonical_json(evidence)),
            modelling_plan=evidence["plan"],
        )
    )
    sha = file_sha256(path)
    record = {
        "schema_version": 1,
        "provider": "promod3",
        "resource": "coordinates",
        "sha256": sha,
        "format": "cif",
        "modelling": evidence,
    }
    out.json(f"source_record_{number}", prefix + "source.json", record)
    receipt = out.paths[f"source_record_{number}"]
    load_model(path, "modelled", expected=sha, record=receipt)
    return {
        "index": number,
        "source": prefix + "model.cif",
        "source_record": prefix + "source.json",
        "sha256": sha,
        "record_sha256": file_sha256(receipt),
    }


def _publish(out, parent, plan, response):
    evidence = {
        "schema_version": 1,
        "plan": plan,
        "software": response["software"],
        "search": response["search"],
        "scope": SCOPE,
    }
    report = {**evidence, "trials": [], "members": []}
    limit = plan["settings"]["max_candidates"]
    views = Views(out)
    preview = out.file("selected_template", "template.cif")
    preview.write_bytes(mmcif(parent))
    views.scene(preview, "Selected template")
    if template_prediction := plan.get("template_prediction"):
        confidence_review(views, template_prediction)
    if guide := plan.get("guide"):
        confidence_review(views, guide["source"])
        columns = (
            "target_position",
            "template_residue",
            "residue",
            "component",
            "prediction_label_seq",
            "source_plddt",
            "fit_rmsd_angstrom",
        )
        views.table(
            "guide",
            columns,
            ([row.get(c) for c in columns] for row in guide["positions"]),
            numeric={
                "target_position",
                "prediction_label_seq",
                "source_plddt",
                "fit_rmsd_angstrom",
            },
            warning=guide["scope"],
        )
        if response["search"].get("origin") != "alphafold" or len(response["proposals"]) > 1:
            raise ValueError("Unexpected search or proposal count for a single guide")
    for proposal in response["proposals"]:
        built = _sites(proposal, plan)
        child, numbering = _child(parent, plan, built)
        trial = {k: v for k, v in proposal.items() if k != "rows"}
        if guide:
            from .guides import displacement

            trial["guide_displacement"] = displacement(plan, built, proposal)
        trial.update(_screen(child, numbering, proposal, response["link_reference"], plan))
        trial.update(numbering=numbering, inventory_sha256=_inventory_digest(child))
        report["trials"].append(trial)
        if trial["rejected_for"]:
            continue
        i = len(report["members"]) + 1
        trial["index"] = i
        row = _emit(out, child, i, {**evidence, **trial})
        report["members"].append(row)
        views.scene(out.paths[f"candidate_{i}"], f"Candidate {i}")
        if i >= limit:
            break
    if not report["members"]:
        reasons = Counter(cause for trial in report["trials"] for cause in trial["rejected_for"])
        raise ReviewRequired(
            f"No candidate met the checks. Search {response['search']}, exclusions {dict(reasons)}",
            issues=[
                {
                    "code": "no_modelling_candidate",
                    "message": "Check closure, environment and sequence",
                    "software": response["software"],
                    "projection_sha256": plan["projection_sha256"],
                    "search": response["search"],
                    "trials": report["trials"],
                    **({"guide": guide} if guide else {}),
                }
            ],
        )
    out.json("modelling_report", "modelling.json", report)
    with out.file("candidates_manifest", "candidates.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(report["members"][0]))
        writer.writeheader()
        writer.writerows(report["members"])
    out.metrics.update(
        candidates=len(report["members"]),
        mode=plan["mode"],
        screened=len(report["trials"]),
        template_sha256=parent.source_sha256,
    )
    views.table(
        "proposals",
        (
            "candidate",
            "donor",
            "cluster",
            "cluster_size",
            "backbone_clash",
            "n_stem_rmsd_angstrom",
            "c_stem_rmsd_angstrom",
            "modelled_sites",
            "nearby_components",
            "rejected_for",
        ),
        (
            [
                t.get("index"),
                t.get("donor", {}).get("entry"),
                t.get("cluster"),
                t.get("cluster_size"),
                round(t["backbone_clash"], 4) if "backbone_clash" in t else None,
                round(t["n_stem_rmsd_angstrom"], 4) if "n_stem_rmsd_angstrom" in t else None,
                round(t["c_stem_rmsd_angstrom"], 4) if "c_stem_rmsd_angstrom" in t else None,
                t["modelled_sites"],
                ", ".join(t["environment_within_4_angstrom"]),
                ", ".join(t["rejected_for"]),
            ]
            for t in report["trials"]
        ),
        numeric={
            "candidate",
            "cluster",
            "cluster_size",
            "backbone_clash",
            "n_stem_rmsd_angstrom",
            "c_stem_rmsd_angstrom",
            "modelled_sites",
        },
        warning=SCOPE,
    )
    keys = (
        "cn_angstrom",
        "ca_c_n_degrees",
        "o_c_n_degrees",
        "c_n_ca_degrees",
        "omega_degrees",
        "carbonyl_bend_degrees",
    )
    if any(t["peptides"] for t in report["trials"]):
        views.table(
            "peptides",
            ("candidate", "left", "right", *keys),
            (
                [t["index"], p["left"], p["right"], *[p[k] for k in keys]]
                for t in report["trials"]
                if "index" in t
                for p in t["peptides"]
            ),
            numeric={"candidate", *keys},
            warning="Examine the peptide geometry, including the two joins of an insertion.",
        )
    views.finish()


class ModellingWorkflow(StructureWorkflow):
    tool_name = "model"

    def execute(self, config: ModellingConfig, out: Output):
        parent = load_model(
            config.input_path,
            config.source_kind,
            config.selection.model_number,
            config.expected_sha256,
            config.source_record,
        )
        source = parent.metadata["source_record"]
        if source.get("provider") == "promod3" or source.get("origin") in ORIGINS:
            raise ReviewRequired(
                "Use the original unmodified template in a separate modelling study"
            )
        select(parent, config.selection)
        template_evidence = {}
        for field, role in PREDICTION_INPUTS.items():
            if path := getattr(config, field):
                target = out.file(role, "template/" + prediction.NAMES[role])
                copy_verified(path, target)
                template_evidence[field] = target
        prediction.attach(parent, template_evidence, config.input_path)
        plan, request = _plan(parent, config)
        if config.guide:
            from .guides import bind

            bind(config, parent, plan, request, out)
        with config.input_path.open("rb") as stream:
            suffix = ".gz" if stream.read(2) == b"\x1f\x8b" else ""
        copy_verified(
            config.input_path, out.file("original", "original." + parent.source_format + suffix)
        )
        if config.source_record:
            receipt = out.file("template_record", "template-source.json")
            copy_verified(config.source_record, receipt)
            plan["source_record_sha256"] = file_sha256(receipt)
        report_stage("modelling", summary="Proposing alternatives with the isolated ProMod3 engine")
        response = _engine(request, out.root.parent)
        report_stage(
            "validation",
            summary="Checking model identities, geometry, environment and donor records",
        )
        _publish(out, parent, plan, response)
