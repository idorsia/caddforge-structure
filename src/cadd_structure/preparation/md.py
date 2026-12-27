"""Checked adapter to the existing MD repair API and legacy v1 contracts.

No force-field logic is copied into Structure. All MD imports are local to the
opt-in path. The worker can use only additions proven against its input
projection. Canonical coordinates never come back through the PDB projection.
"""

from __future__ import annotations

import math
import random
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock

from caddforge.core.filesystem import atomic_write_json, file_sha256

from . import openmm_data
from .config import PrepareConfig
from .formats import Projection, project
from .model import Link, Model, Site
from .runtime import Output, ReviewRequired, canonical_json, digest
from .validation import chain_issues, chirality, missing_atoms, residue_geometry

_SEED_LOCK = Lock()
FORCE_FIELDS = ("amber14-all.xml", "amber14/tip3p.xml")


def _preflight(model: Model):
    from cadd_md.protein_states import PROTEIN_NAMES

    if not any(r.kind == "protein" for r in model.residues):
        raise ReviewRequired("Hydrogen repair requires recognized protein residues")
    if any(True for _ in missing_atoms(model)):
        raise ReviewRequired("Resolve missing heavy atoms before hydrogen repair")
    if issues := list(chain_issues(model)):
        raise ReviewRequired(
            "Resolve unobserved residues, sequence ambiguity and invalid peptide geometry before hydrogen placement",
            issues=issues,
        )
    for r in model.residues:
        if problems := list(residue_geometry(r)):
            raise ReviewRequired(
                "Review standard residue elements and connectivity before hydrogen placement",
                issues=problems,
            )
        if problems := list(chirality(r)):
            raise ReviewRequired(
                "Review inverted or planar protein stereocenters before hydrogen placement",
                issues=problems,
            )
        if r.kind in {"modified", "polymer"} or (
            (r.name in PROTEIN_NAMES) != (r.kind in {"protein", "cap"})
        ):
            raise ReviewRequired(f"MD protein recognition is ambiguous at {r.uid} ({r.name})")
        if r.kind in {"protein", "cap"} and any(a.element in {"D", "T"} for a in r.sites):
            raise ReviewRequired("Isotopic hydrogen repair requires an explicit isotope mapping")
    parents = model.parents
    for link in model.links:
        if link.kind in {"hydrog", "saltbr", "metalc"}:
            continue
        first, second = parents[link.a], parents[link.b]
        if (first.kind in {"protein", "cap"}) != (second.kind in {"protein", "cap"}):
            raise ReviewRequired(
                "Covalent protein–environment chemistry needs dedicated parameterization"
            )


def _snapshot(path: Path):
    from cadd_md.protein_states import residue_key
    from cadd_md.structure_contract import read_pdb

    structure = read_pdb(path)
    residues = {residue_key(r): r.name for r in structure.residues}
    sites = {
        (residue_key(structure.residues[a.identity.residue_index]), a.identity.name): a
        for a in structure.atoms
    }
    if len(residues) != len(structure.residues) or len(sites) != len(structure.atoms):
        raise ReviewRequired("Ambiguous atom or residue identity at the MD boundary")
    return residues, sites


def _load_records(state_file, link_file):
    from cadd_md.protein_links import ProteinLinkRecord
    from cadd_md.protein_states import ProteinStateRecord

    states = ProteinStateRecord.model_validate_json(state_file.read_bytes())
    links = ProteinLinkRecord.model_validate_json(link_file.read_bytes())
    if states.source_sha256 != links.source_sha256 or not states.heavy_atoms:
        raise ValueError("MD chemistry records do not describe the same reviewed structure")
    return states, links


def _check_chemistry(model: Model, projection: Projection, decisions: dict, states, links):
    from cadd_md.protein_states import residue_key

    expected = {projection.residues[uid]: row["state"] for uid, row in decisions.items()}
    observed = {residue_key(row.residue): row.state for row in states.residues}
    if expected != observed or len(states.residues) != len(observed) or states.policy != "preserve":
        raise ReviewRequired("MD state record diverges from the explicit plan")
    for key, state in expected.items():
        if states.selected_variants.get(key) not in {None, state}:
            raise ReviewRequired(f"Unexpected MD variant at {key}")
    sites = model.atoms
    parents = model.parents
    expected_links = set()
    for e in model.links:
        ra, rb = parents[e.a], parents[e.b]
        if (
            ra.uid == rb.uid
            or ra.kind not in {"protein", "cap"}
            or rb.kind not in {"protein", "cap"}
            or e.kind in {"hydrog", "saltbr", "metalc"}
        ):
            continue
        if {sites[e.a].name, sites[e.b].name} == {"C", "N"} and ra.chain == rb.chain:
            continue
        expected_links.add(
            frozenset((projection.residues[parents[x].uid], sites[x].name) for x in (e.a, e.b))
        )
    observed_links = {frozenset((e.first.key(), e.second.key())) for e in links.links}
    if expected_links != observed_links or len(observed_links) != len(links.links):
        raise ReviewRequired("MD changed protein cross-links")


def _normalized_input(source, projection, config, decisions, paths, states, *, replay=False):
    """Verify MD's two different source digests by replaying its label/terminus passes.

    The normalization record identifies the input projection. The state and link
    records identify the normalized PDB *before* OpenMM adds hydrogens. Never
    waive the latter check when the hashes differ, e.g. OD1 carrying HD1.
    """
    from cadd_md.fix_structure.repair import canonicalize_nme_atom_names
    from cadd_md.fix_structure.termini import prepare_termini
    from cadd_md.protein_states import canonicalize_state_aliases

    from .package import read_json

    report = read_json(paths["repair_normalization"])
    normalization = report["normalization"]
    terminal = normalization["terminal_treatment"]
    if (
        report["source_sha256"] != file_sha256(source)
        or report["protonation_policy"] != "preserve"
        or report["sanitization"]["mode"] != "never"
        or report["sanitization"]["sanitized"]
        or normalization["mode"] != "never"
        or normalization["substituted_residues"]
        or terminal["effective_policy"] != config.termini_policy
        or terminal["validation"] != "passed"
        or states.ph != config.ph
    ):
        raise ValueError("Inconsistent MD normalization, protonation or terminal treatment")
    if normalization["deprotonated_termini"] or terminal.get("removed_atoms"):
        raise ReviewRequired("Terminal treatment may not delete observed atoms")
    variants = {projection.residues[uid]: row["state"] for uid, row in decisions.items()}
    aliases = read_json(paths["repair_atom_aliases"])["aliases"]
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        nme = work / "nme.pdb"
        expected = canonicalize_nme_atom_names(source, nme)
        terminal_evidence = {}
        effective = prepare_termini(nme, work, config.termini_policy, terminal_evidence, quiet=True)
        target = work / "normalized.pdb"
        expected += canonicalize_state_aliases(effective, target, states=variants)
        if (
            file_sha256(target) != states.source_sha256
            or aliases[: len(expected)] != expected
            or canonical_json(terminal_evidence["input_termini"])
            != canonical_json(terminal["input_termini"])
        ):
            raise ValueError(
                "MD repair fingerprint or alias records differ from the reviewed chemistry"
            )
        record = paths["repair_effective_input"]
        if replay:
            if record.read_bytes() != target.read_bytes():
                raise ValueError("Archived normalized input is inconsistent with MD evidence")
        else:
            record.write_bytes(target.read_bytes())
    # Amber's final serialization is a *second*, simultaneous namespace
    # change. A neutral lysine may have HZ2 -> HZ1 -> HZ2 in the two stages.
    before = {(row["residue"], row["input_atom"]): row["output_atom"] for row in expected}
    after = {}
    for row in aliases[len(expected) :]:
        key = row["residue"], row["input_atom"]
        replacement = row["output_atom"]
        allowed = {"H": "H1", "HZ1": "HZ2", "HZ2": "HZ3"}
        if (
            row.get("stage") != "Amber serialization"
            or key in after
            or allowed.get(key[1]) != replacement
            or (key[1] != "H" and variants.get(key[0]) != "LYN")
        ):
            raise ValueError("Unexpected atom alias during Amber serialization")
        after[key] = replacement
    return before, after


def _acid_swaps(model, decisions):
    """Project the selected oxygen as Amber's second oxygen before adding H.

    For an observed proton the MD normalization pass handles the coupled
    oxygen/proton swap. For an unobserved proton we must supply the selected
    arrangement to that pass. Only labels on a copy can change here.
    """
    result = {}
    residues = model.by_id
    for uid, row in decisions.items():
        if row["state"] not in {"ASH", "GLH"} or row["observed_protons"]:
            continue
        oxygen = row["proton_sites"][0]
        if oxygen.endswith("1"):
            second = oxygen[:2] + "2"
            if not {oxygen, second} <= residues[uid].by_name.keys():
                raise ReviewRequired(
                    f"Both acid oxygens are required to preserve the proton assignment at {uid}"
                )
            result[uid] = {oxygen: second, second: oxygen}
    return result


def _native_termini(paths, projection):
    """Bind MD's validated terminal decisions to persistent residue identities."""
    from .package import read_json

    terminal = read_json(paths["repair_normalization"])["normalization"]["terminal_treatment"]
    reverse = {key: uid for uid, key in projection.residues.items()}
    return [{**row, "residue": reverse[row["residue"]]} for row in terminal["decisions"]]


def _verify_termini(path, model, projection):
    from cadd_md.fix_structure.termini import validate_termini
    from openmm.app import PDBFile

    record = next(row for row in model.history if row["operation"] == "md/fix-structure")
    expected = [
        {**row, "residue": projection.residues[row["residue"]]} for row in record["termini"]
    ]
    if len({(row["residue"], row["terminus"]) for row in expected}) != len(expected):
        raise ValueError("Duplicate terminal decisions in MD evidence")
    pdb = PDBFile(str(path))
    validate_termini(pdb.topology, pdb.positions, expected)


def _repair_projection(model, decisions):
    swaps = _acid_swaps(model, decisions)
    if not swaps:
        return project(model)
    copied = model.model_copy(deep=True)
    for r in copied.residues:
        if r.uid in swaps:
            for a in r.sites:
                a.name = swaps[r.uid].get(a.name, a.name)
    return project(copied)


def _import_additions(
    model: Model,
    projection: Projection,
    source: Path,
    repaired: Path,
    decisions: dict,
    aliases: tuple,
    policy: str,
):
    before, initial = _snapshot(source)
    after, final = _snapshot(repaired)
    reverse = {key: uid for uid, key in projection.residues.items()}
    if before.keys() != after.keys() or before.keys() != reverse.keys():
        raise ReviewRequired("MD introduced, lost or renumbered a residue")
    residues = model.by_id
    swaps = _acid_swaps(model, decisions)
    normalized, serialized = aliases
    preserved = set()
    atom_aliases = {}
    for key, name in before.items():
        uid = reverse[key]
        target = decisions.get(uid, {}).get("state", name)
        if target != after[key]:
            raise ReviewRequired(
                f"Residue identity changed at {uid}: expected {target}, got {after[key]}"
            )
    # Hydrogens may have been regenerated by OpenMM. Keep the original positions
    # and require identical identifiers or explicit official aliases.
    for (key, name), old in initial.items():
        uid = reverse[key]
        site = residues[uid].by_name[swaps.get(uid, {}).get(name, name)]
        effective = normalized.get((key, name), name)
        match = serialized.get((key, effective), effective)
        new = final.get((key, match))
        if new is None or (key, match) in preserved or new.identity.element != old.identity.element:
            raise ReviewRequired(f"MD removed or ambiguously aliased atom {site.uid}")
        if not site.hydrogen and old.xyz != new.xyz:
            raise ReviewRequired(f"MD moved observed heavy atom {site.uid}")
        if residues[uid].kind not in {"protein", "cap"} and (
            old.xyz != new.xyz or old.identity.formal_charge != new.identity.formal_charge
        ):
            raise ReviewRequired(f"MD changed an untouched component at {site.uid}")
        if site.name != match:
            atom_aliases[site.uid] = match
        preserved.add((key, match))
    added = []
    for (key, name), atom in final.items():
        if (key, name) in preserved:
            continue
        residue = residues[reverse[key]]
        terminal = policy == "charged" and name == "OXT" and atom.identity.element == "O"
        if residue.kind not in {"protein", "cap"} or (
            not terminal and atom.identity.element != "H"
        ):
            raise ReviewRequired(f"Unexpected atom at {residue.uid}: {name}")
        key = f"md:{residue.uid}:{name}"
        if residue.uid in swaps and name in {"HD2", "HE2"}:
            atom_aliases[key] = name
            name = name[:2] + "1"
        if name in residue.by_name:
            # A single observed HZ3 can already own the generated atom's
            # Amber name. Preserve observations and allocate a free native name.
            if name != "HZ3" or decisions.get(residue.uid, {}).get("state") != "LYN":
                raise ReviewRequired(f"Ambiguous added atom at {residue.uid}: {name}")
            atom_aliases[key] = name
            name = next(n for n in ("HZ1", "HZ2") if n not in residue.by_name)
        site = Site(
            uid=key,
            origin="terminal" if terminal else "hydrogen",
            record="ATOM",
            name=name,
            auth_name=name,
            source_id=None,
            xyz=atom.xyz,
            element=atom.identity.element,
            charge=atom.identity.formal_charge,
        )
        residue.sites.append(site)
        added.append(key)
    model.integrity()
    return added, atom_aliases


def repair(model: Model, decisions: dict, config: PrepareConfig, out: Output):
    try:
        from cadd_md.fix_structure.artifacts import validate_artifacts
        from cadd_md.fix_structure.repair import fix_structure
    except ImportError as exc:
        raise RuntimeError("Install the MD repair dependencies to place protein hydrogens") from exc

    _preflight(model)
    projection = _repair_projection(model, decisions)
    resources = openmm_data.inventory(FORCE_FIELDS)
    source = out.file("repair_input", "repair/input.pdb")
    source.write_bytes(projection.data)
    repaired = out.file("repair_output", "repair/output.pdb")
    variants = {projection.residues[uid]: row["state"] for uid, row in decisions.items()}
    with _SEED_LOCK:
        # OpenMM Modeller currently draws starting hydrogen offsets from Python's RNG.
        previous = random.getstate()
        random.seed(config.seed)
        try:
            summary = fix_structure(
                input_pdb=source,
                output_pdb=repaired,
                forcefields=list(FORCE_FIELDS),
                ph=config.ph,
                protonation_policy="preserve",
                residue_states=variants,
                termini_policy=config.termini_policy,
                preserve_conect=True,
                quiet=True,
                fix_nonstandard_residues="never",
                sanitize_mixed_residues="never",
                temporary_dir=source.parent,
            )
        except (SystemExit, ValueError) as exc:
            raise ReviewRequired(f"MD rejected the repair plan: {exc}") from exc
        finally:
            random.setstate(previous)
    if resources != openmm_data.inventory(FORCE_FIELDS):
        raise ReviewRequired("OpenMM definitions changed during MD repair")
    paths = validate_artifacts(repaired, summary)
    if not summary["protein_detected"]:
        raise ReviewRequired("No recognized protein in the repaired projection")
    for role, path in paths.items():
        if role != "output_pdb":
            out.paths["repair_" + role] = path
    states, links = _load_records(paths["protein_states"], paths["protein_links"])
    _check_chemistry(model, projection, decisions, states, links)
    out.file("repair_effective_input", "repair/normalized.pdb")
    aliases = _normalized_input(source, projection, config, decisions, out.paths, states)
    added, atom_aliases = _import_additions(
        model, projection, source, repaired, decisions, aliases, config.termini_policy
    )
    record = {
        "operation": "md/fix-structure",
        "input_projection": projection.record(),
        "termini": _native_termini(out.paths, projection),
        "output_sha256": file_sha256(repaired),
        "added_sites": added,
        "atom_aliases": atom_aliases,
        "seed": config.seed,
        "ph": config.ph,
        "termini_policy": config.termini_policy,
        "force_fields": {name: resources["files"][name]["sha256"] for name in FORCE_FIELDS},
        "openmm_data": resources,
    }
    model.history.append(record)
    out.json(
        "repair_report",
        "repair/report.json",
        {
            **record,
            "artifacts": summary["artifacts"],
            "protein_detected": True,
            "protein_links_validation": summary["protein_links_validation"],
            "openmm_system_validation": summary.get("openmm_system_validation"),
        },
    )
    return record


def replay_repair(model, decisions, config, paths):
    """Re-import from verified v1 evidence, without repeating hydrogen placement."""
    from cadd_md.fix_structure.artifacts import validate_artifacts

    from .package import read_json

    _preflight(model)
    report = read_json(paths["repair_report"])
    source, repaired = paths["repair_input"], paths["repair_output"]
    actual = validate_artifacts(repaired, report)
    projection = _repair_projection(model, decisions)
    if (
        source.read_bytes() != projection.data
        or projection.record() != report["input_projection"]
        or file_sha256(repaired) != report["output_sha256"]
        or any(
            paths["repair_" + role] != path for role, path in actual.items() if role != "output_pdb"
        )
    ):
        raise ValueError("MD repair evidence is inconsistent with the selected model")
    states, links = _load_records(paths["repair_protein_states"], paths["repair_protein_links"])
    if states.output_sha256 != file_sha256(repaired):
        raise ValueError("MD repair records are bound to different input or output bytes")
    _check_chemistry(model, projection, decisions, states, links)
    aliases = _normalized_input(source, projection, config, decisions, paths, states, replay=True)
    added, mapping = _import_additions(
        model, projection, source, repaired, decisions, aliases, config.termini_policy
    )
    expected = {
        "operation": "md/fix-structure",
        "input_projection": projection.record(),
        "termini": _native_termini(paths, projection),
        "output_sha256": file_sha256(repaired),
        "added_sites": added,
        "atom_aliases": mapping,
        "seed": config.seed,
        "ph": config.ph,
        "termini_policy": config.termini_policy,
        "force_fields": report["force_fields"],
    }
    if "openmm_data" in report:
        openmm_data.verify(report["openmm_data"], report["force_fields"])
        if report["openmm_data"]["force_fields"] != list(FORCE_FIELDS):
            raise ValueError("Changed OpenMM repair force-field order")
        expected["openmm_data"] = report["openmm_data"]
    if set(report["force_fields"]) != set(FORCE_FIELDS) or any(
        report[k] != v for k, v in expected.items()
    ):
        raise ValueError("Recorded MD repair differs from the selected settings and additions")
    model.history.append(expected)
    _verify_termini(repaired, model, projection)


def legacy_model(model: Model, decisions: dict) -> Model:
    """Serialize MD aliases on a disposable copy, preserving mmCIF component IDs."""
    aliases = next(
        (row["atom_aliases"] for row in model.history if row["operation"] == "md/fix-structure"),
        None,
    )
    swaps = _acid_swaps(model, decisions) if aliases is None else {}
    projected = model.model_copy(deep=True)
    # LEaP writes solvent residues after the organic components. Put waters
    # last on the MD projection and allocate serials/sidecars in that order.
    # The native model, observations and within-category order are unchanged.
    if aliases is not None:
        projected.residues.sort(key=lambda residue: residue.kind == "water")
    for r in projected.residues:
        if r.uid in decisions:
            r.name = decisions[r.uid]["state"]
        for a in r.sites:
            if r.uid in swaps:
                a.name = swaps[r.uid].get(a.name, a.name)
            elif aliases and a.uid in aliases:
                a.name = aliases[a.uid]
    return projected


def write_pair(model: Model, decisions: dict, projection: Projection, role: str, out: Output):
    """Rebind the repair records to this exact projection without reassigning states."""
    from cadd_md.protein_handoff import remap_protein_records
    from cadd_md.protein_links import validate_protein_links
    from cadd_md.protein_states import protein_structure, residue_key, validate_state_output

    path = out.paths[role]
    original = out.paths["repair_output"]
    states, links = _load_records(
        out.paths["repair_protein_states"], out.paths["repair_protein_links"]
    )
    if states.output_sha256 != file_sha256(original):
        raise ValueError("Original MD record and repaired PDB differ")
    target = protein_structure(path)
    if target is None:
        raise ValueError("Projection lost all protein coordinates")
    by_key = {residue_key(r): r for r in target.residues}
    original_keys = next(item for item in model.history if item["operation"] == "md/fix-structure")[
        "input_projection"
    ]["residue_keys"]
    mapping = {
        original_keys[r.uid]: by_key[projection.residues[r.uid]]
        for r in model.residues
        if r.kind in {"protein", "cap"}
    }
    if set(mapping) != set(states.heavy_atoms):
        raise ValueError("Projection does not cover the complete MD protein inventory")
    states, links = remap_protein_records(states, links, mapping)
    _check_chemistry(model, projection, decisions, states, links)
    validate_state_output(
        path, states, report_path=out.file(role + "_protein_states", role + ".protein_states.json")
    )
    validate_protein_links(target, links)
    atomic_write_json(
        out.file(role + "_protein_links", role + ".protein_links.json"),
        links.model_dump(mode="json"),
    )


def verify_pair(
    model: Model,
    decisions: dict,
    projection: Projection,
    path: Path,
    states_path: Path,
    links_path: Path,
):
    from cadd_md.protein_links import validate_protein_links
    from cadd_md.protein_states import protein_structure, validate_state_output

    states, links = _load_records(states_path, links_path)
    if states.output_sha256 != file_sha256(path):
        raise ValueError("State record was paired with a different PDB")
    _check_chemistry(model, projection, decisions, states, links)
    validate_state_output(path, states)
    validate_protein_links(protein_structure(path), links)
    _verify_termini(path, model, projection)


def hydrate(
    model: Model,
    decisions: dict,
    config: PrepareConfig,
    out: Output | None,
    *,
    replay_from: Model | None = None,
):
    """Import ordinary missing water H only. Keep every observed O and H fixed."""
    from .waters import Grid, annotate

    ligand = config.selection.reference_ligand
    targets = {}
    evidence = annotate(model, ligand)["waters"]
    for r in model.residues:
        if r.kind != "water":
            continue
        if r.name not in {"HOH", "WAT"} or any(a.element not in {"H", "O"} for a in r.sites):
            raise ReviewRequired(f"Water isotope or component chemistry requires review at {r.uid}")
        if len(r.sites) == 3 and sorted(a.element for a in r.sites) == ["H", "H", "O"]:
            continue
        if (
            len(r.sites) != 1
            or r.sites[0].element != "O"
            or r.sites[0].charge
            or r.sites[0].occupancy == 0
        ):
            raise ReviewRequired(f"Expected a neutral, occupied oxygen-only water at {r.uid}")
        if evidence[r.uid]["protected"]:
            raise ReviewRequired(
                f"Review the coordination and chemistry before hydrogen placement at {r.uid}"
            )
        targets[r.uid] = r
    action = {
        "operation": "water_hydrogens",
        "seed": config.seed,
        "added_sites": [],
        "method": "cadd_md.protein_handoff.add_preserved_protein_hydrogens",
        "context": "Receptor without the reference ligand. Water orientations are modelled, require review and are not optimized in the complex.",
    }
    if not targets:
        model.history.append(action)
        return
    projected = project(legacy_model(model, decisions), exclude={ligand} if ligand else set())
    reverse = {key: uid for uid, key in projected.residues.items()}
    if replay_from is None:
        if out is None:
            raise ValueError("Missing original repair outputs")
        additions = _water_positions(model, decisions, config, out, projected)
    else:
        saved = {**replay_from.by_id, **replay_from.removed_waters}
        additions = {
            (projected.residues[uid], a.name): (a.element, a.xyz)
            for uid in targets
            for a in saved[uid].sites
            if a.origin == "hydrogen"
        }
    if len(additions) != 2 * len(targets):
        raise ReviewRequired("Unexpected site count after water hydrogen placement")
    grid = Grid(model)
    for key, name in sorted(additions):
        uid = reverse.get(key)
        element, xyz = additions[key, name]
        if uid not in targets or element != "H" or name not in {"H1", "H2"}:
            raise ReviewRequired(
                f"Unexpected addition during water hydrogen placement at {key} {name}"
            )
        water = targets[uid]
        oxygen = water.sites[0]
        if not 0.7 <= math.dist(xyz, oxygen.xyz) <= 1.2:
            raise ReviewRequired(f"Check the generated O-H geometry at {uid}")
        added = Site(
            uid=f"water:{uid}:{name}",
            name=name,
            auth_name=name,
            source_id=None,
            element="H",
            xyz=xyz,
            record="HETATM",
            origin="hydrogen",
        )
        if any(r.uid != uid for r, _, d in grid.near(added, 1.0)):
            raise ReviewRequired(f"The generated water hydrogen overlaps a heavy atom at {uid}")
        water.sites.append(added)
        model.links.append(
            Link(a=oxygen.uid, b=added.uid, kind="covale", source="water_hydrogens", order=1)
        )
        action["added_sites"].append(added.uid)
    action["input_sha256"] = projected.record()["sha256"]
    action["sites_sha256"] = digest(
        canonical_json(
            [a.model_dump(mode="json") for r in targets.values() for a in r.sites if a.hydrogen]
        )
    )
    model.history.append(action)
    model.integrity()


def _water_positions(model, decisions, config, out, projected):
    from cadd_md.protein_handoff import add_preserved_protein_hydrogens
    from cadd_md.protein_states import topology_residue_key
    from openmm import app, unit

    from .package import read_json

    if openmm_data.inventory(FORCE_FIELDS) != read_json(out.paths["repair_report"])["openmm_data"]:
        raise ReviewRequired("OpenMM definitions changed before water hydrogen placement")
    with TemporaryDirectory(dir=out.root.parent) as tmp:
        local = Output(
            Path(tmp),
            paths={key: path for key, path in out.paths.items() if key.startswith("repair_")},
        )
        path = local.file("receptor", "receptor.pdb")
        path.write_bytes(projected.data)
        write_pair(model, decisions, projected, "receptor", local)
        states, links = _load_records(
            local.paths["receptor_protein_states"], local.paths["receptor_protein_links"]
        )
        pdb = app.PDBFile(str(path))
        modeller = app.Modeller(pdb.topology, pdb.positions)
        ff = app.ForceField(*FORCE_FIELDS)

    def snapshot():
        coords = modeller.positions.value_in_unit(unit.angstrom)
        atoms = {
            (topology_residue_key(a.residue), a.name): (
                a.element.symbol,
                tuple(float(v) for v in coords[a.index]),
            )
            for a in modeller.topology.atoms()
        }
        if len(atoms) != modeller.topology.getNumAtoms():
            raise ReviewRequired("Ambiguous site identities during water hydrogen placement")
        return atoms

    before = snapshot()
    if len(before) != len(projected.serials):
        raise ReviewRequired("OpenMM discarded receptor sites before water hydrogen placement")
    with _SEED_LOCK:
        previous = random.getstate()
        random.seed(config.seed)
        try:
            add_preserved_protein_hydrogens(modeller, ff, states, links)
        finally:
            random.setstate(previous)
    after = snapshot()
    if any(after.get(key) != value for key, value in before.items()):
        raise ReviewRequired("Water hydrogen placement would change existing receptor sites")
    return {key: after[key] for key in after.keys() - before.keys()}
