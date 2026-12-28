"""Isolated ProMod3 process. The only input is a checked, single-chain projection."""

import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path


def _sha(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024**2):
            sha.update(chunk)
    return sha.hexdigest()


def _data(pm, ost, gap, guided=False):
    root = Path(pm.GetProMod3SharedDataPath())
    files = {key: root / key for key in ("sidechain_data/bb_dep_lib.dat", "sidechain_data/lib.dat")}
    if gap:
        files.update(
            {f"scoring_data/{f.name}": f for f in sorted((root / "scoring_data").glob("*.dat"))}
        )
        databases = () if guided else ("frag_db.dat", "structure_db.dat")
        for name in (*databases, "torsion_sampler_coil.dat"):
            files[name] = root / "loop_data" / name
    chemlib = os.getenv("OST_COMPOUNDS_CHEMLIB")
    if not chemlib:
        raise ValueError("Set OST_COMPOUNDS_CHEMLIB explicitly to identify the compound library")
    files["chemistry"] = Path(chemlib)
    if any(not f.is_absolute() or not f.is_file() for f in files.values()):
        raise ValueError("ProMod3 and OpenStructure need absolute, complete reference data paths")
    return {
        "promod3": pm.__version__,
        "openstructure": ost.__version__,
        "python": sys.version.split()[0],
        "data_sha256": {key: _sha(f) for key, f in files.items()},
        "worker_sha256": _sha(Path(__file__)),
    }


def _raw(pm, ost, job):
    entity = ost.mol.CreateEntity()
    ed = entity.EditXCS()
    chain = ed.InsertChain("A")
    for pos, row in enumerate(job["residues"], 1):
        residue = ed.AppendResidue(chain, row["name"], ost.mol.ResNum(pos))
        for name, element, xyz in row["atoms"]:
            ed.InsertAtom(residue, name, ost.geom.Vec3(*xyz), element)
    ost.conop.RuleBasedProcessor(ost.conop.GetDefaultLib()).Process(entity)
    alignment = ost.seq.CreateAlignment(
        ost.seq.CreateSequence("target", job["target"]),
        ost.seq.CreateSequence("template", job["template"]),
    )
    alignment.AttachView(1, entity.CreateFullView())
    raw = pm.modelling.BuildRawModel(alignment, chain_names="A", aln_preprocessing=False)
    expected = [(m.start(), m.end() + 1) for m in re.finditer("-+", job["template"])]
    if (
        any(g.IsTerminal() for g in raw.gaps)
        or sorted((g.before.number.num, g.after.number.num) for g in raw.gaps) != expected
    ):
        raise ValueError("The modelling engine changed the set of template gaps")
    return raw


def _donor(candidates, index, structures):
    fragment = candidates.GetFragmentInfo(index)
    chain = structures.GetCoordInfo(fragment.chain_index)
    return {
        "entry": chain.id.lower(),
        "chain": chain.chain_name,
        "chain_index": fragment.chain_index,
        "offset": fragment.offset,
        "length": fragment.length,
    }


def _direct(bb, position, anchor):
    return math.sqrt(
        math.fsum(
            math.dist(list(getattr(bb, "Get" + name)(position)), list(anchor.FindAtom(name).pos))
            ** 2
            for name in ("N", "CA", "C")
        )
        / 3
    )


def _initial(pm, job, gap, search):
    if guide := job.get("guide"):
        from ost.geom import Vec3

        bb = pm.loop.BackboneList(gap.full_seq)
        if len(guide["backbone"]) != len(gap.full_seq):
            raise ValueError("Guide must include the two stems and the entire loop")
        for i, row in enumerate(guide["backbone"]):
            bb.Set(i, *(Vec3(*row[k]) for k in ("N", "CA", "C", "O")), gap.full_seq[i])
        candidates = pm.modelling.LoopCandidates(gap.full_seq)
        candidates.Add(bb)
        search.update(origin="alphafold", found=1, excluded=0)
        return candidates, None
    db = pm.loop.LoadFragDB()
    if not db.HasFragLength(len(gap.full_seq)):
        raise ValueError("No fragments of this length in the configured database")
    structures = pm.loop.LoadStructureDB()
    candidates = pm.modelling.LoopCandidates.FillFromDatabase(
        gap.before,
        gap.after,
        gap.full_seq,
        db,
        structures,
        True,
    )
    search["found"] = len(candidates)
    retained = [
        i
        for i in range(len(candidates))
        if _donor(candidates, i, structures)["entry"] not in job["exclude"]
    ]
    search["excluded"] = len(candidates) - len(retained)
    return (candidates.Extract(retained) if retained else None), structures


def _backbones(pm, raw, job, search, references):
    if not raw.gaps:
        yield raw, {}
        return
    insertion = job["insertion"]
    gap = next(g for g in raw.gaps if g.before.number.num == insertion[0] - 1)
    left, right = gap.before, gap.after
    start, stop = left.number.num, right.number.num
    if (
        gap.IsTerminal()
        or list(range(start + 1, stop)) != insertion
        or job["target"][start - 1 : stop] != gap.full_seq
    ):
        raise ValueError("Unexpected gap endpoints or target sequence")
    candidates, structures = _initial(pm, job, gap, search)
    if not candidates:
        return
    initial = candidates.CalculateStemRMSDs(left, right)
    converged = candidates.ApplyCCD(
        left,
        right,
        pm.loop.LoadTorsionSamplerCoil(),
        max_iterations=job["iterations"],
        rmsd_cutoff=job["tolerance"],
        keep_non_converged=False,
        random_seed=job["seed"],
    )
    search["closed"] = len(candidates)
    if not candidates:
        return
    # CalculateStemRMSDs first fits one stem. After closure measure each
    # end directly in the template frame, without a second superposition.
    first = [_direct(bb, 0, left) for bb in candidates]
    last = [_direct(bb, len(gap.full_seq) - 1, right) for bb in candidates]
    clusters = candidates.GetClusters(job["radius"], False)
    search["clusters"] = len(clusters)
    pm.modelling.SetupDefaultBackboneScoring(raw)
    scores = pm.modelling.ScoreContainer()
    candidates.CalculateBackboneScores(scores, raw, ["clash"], start, 0)
    clashes = scores.Get("clash")
    import ost

    group = {"P": "PRO_TRANS", "G": "GLY"}.get(gap.full_seq[1], "PEPTIDE")
    mean, sd = references["angle_data"][group]["O_C_N"]
    c = left.FindAtom("C").pos
    co = left.FindAtom("O").pos - c
    # Fragment search is allowed to rotate a stem oxygen, but the observed
    # carbonyl will stay fixed in our candidate. Order the queue accordingly.
    oxygen = [
        abs(math.degrees(ost.geom.Angle(co, bb.GetN(1) - c)) - mean) / sd for bb in candidates
    ]

    def order(i):
        return (oxygen[i] > job["max_link_z"], clashes[i], max(first[i], last[i]), i)

    # Visit distinct clusters first. Native backbone contact penalties only
    # order the screening queue. There is no confidence or acceptance cutoff.
    ordered = [sorted(group, key=order) for group in clusters]
    queue = [(j, order(i), k, i) for k, group in enumerate(ordered) for j, i in enumerate(group)]
    search["considered"] = min(len(queue), job["budget"])
    for _, _, cluster, i in sorted(queue)[: job["budget"]]:
        trial = raw.Copy()
        fragment = candidates[i].Extract(1, stop - start)
        if fragment.GetSequence() != job["target"][start : stop - 1]:
            raise ValueError("Fragment sequence differs from the missing region")
        # Discard BOTH library stems. Transfer only the interior.
        pm.modelling.InsertLoop(trial, fragment, start + 1, 0)
        yield (
            trial,
            {
                "donor": job["guide"]["donor"]
                if "guide" in job
                else _donor(candidates, i, structures),
                "cluster": cluster + 1,
                "cluster_size": len(ordered[cluster]),
                "backbone_clash": clashes[i],
                "initial_stem_rmsd_angstrom": initial[converged[i]],
                "n_stem_rmsd_angstrom": first[i],
                "c_stem_rmsd_angstrom": last[i],
            },
        )


def _complete(pm, handle, job):
    entity = handle.model
    pm.modelling.ReconstructSidechains(
        entity,
        keep_sidechains=True,
        build_disulfids=False,
        consider_ligands=False,
        rotamer_model="frm",
        energy_function="SCWRL4",
    )
    expected = [i for i, c in enumerate(job["template"], 1) if c != "-" or i in job["insertion"]]
    if len(entity.residues) != len(expected):
        raise ValueError("Incomplete target chain")
    positions = set(job["emit"])
    rows = []
    for i, residue in zip(expected, entity.residues, strict=True):
        if residue.number.num != i or residue.one_letter_code != job["target"][i - 1]:
            raise ValueError("The reconstructed peptide no longer matches the target")
        if i in positions:
            atoms = [[a.name, a.element, list(a.pos)] for a in residue.atoms]
            rows.append({"position": i, "name": residue.name, "atoms": atoms})
    # The engine sees only the projected protein. Check the complete selected
    # environment in the parent process before emitting any coordinates.
    return rows, pm.modelling.HasRingPunches(pm.modelling.GetRings(entity), entity)


def main():
    import ost
    import promod3 as pm
    from ost.mol.alg.stereochemistry import GetDefaultStereoLinkData

    input_path = Path("request.json")
    job = json.loads(input_path.read_bytes())
    evidence = _data(pm, ost, "-" in job["template"], "guide" in job)
    references = GetDefaultStereoLinkData()
    evidence["link_reference_sha256"] = hashlib.sha256(
        json.dumps(references, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    handle = _raw(pm, ost, job)
    search = {}
    proposals = []
    for trial, metrics in _backbones(pm, handle, job, search, references):
        rows, punch = _complete(pm, trial, job)
        proposals.append({**metrics, "rows": rows, "ring_punch": punch})
    response = {
        "request_sha256": _sha(input_path),
        "software": evidence,
        "link_reference": references,
        "search": search,
        "proposals": proposals,
    }
    Path("response.json").write_text(json.dumps(response, allow_nan=False))


if __name__ == "__main__":
    main()
