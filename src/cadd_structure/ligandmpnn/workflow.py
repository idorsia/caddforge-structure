import csv
import json
import math
import shutil

import gemmi
from caddforge.core.filesystem import file_sha256
from caddforge.core.reporting import report_stage

from ..preparation.runtime import StructureWorkflow
from . import engine
from .inputs import AA, fasta, preflight, sequence_text, structure


class LigandMPNNWorkflow(StructureWorkflow):
    tool_name = "ligandmpnn"

    def review_submission(self, job):
        job.metadata["ligandmpnn_pack"] = engine.resources()[1]
        preflight(self.config)

    def execute_job(self, job, config, out):
        report_stage("validation", summary="Checking protein and molecular context")
        work = out.root.parent
        model, projection, rows, components, lengths = structure(config, work)
        native = "".join(r["aa"] for r in rows)
        selected = set(config.residues)
        indices = [i for i, r in enumerate(rows) if not selected or r["id"] in selected]
        inputs = {"input": native, **fasta(config.variants, lengths)}
        request = {
            "operation": config.operation,
            "inputs": inputs,
            "keys": [r["key"] for r in rows],
            "selected": [rows[i]["key"] for i in indices] if selected else [],
            "seed": config.seed,
            "designs": config.designs,
            "pack": config.pack_side_chains,
            "model": engine.MODEL,
            "packer": engine.PACKER,
            "context_atoms": sum(
                not a.hydrogen
                for r in model.residues
                if r.kind not in {"water", "protein"}
                for a in r.sites
            ),
        }
        (work / "input.pdb").write_bytes(projection.data)
        (work / "request.json").write_text(json.dumps(request))
        sha = job.metadata["ligandmpnn_pack"]
        report_stage("inference", summary="Running LigandMPNN")
        engine.run(work, sha, config.slurm_cpus_per_task)
        records = json.loads((work / "records.json").read_text())
        design = config.operation == "design"
        expected = [f"design_{i + 1}" for i in range(config.designs)] if design else list(inputs)
        if [r["name"] for r in records] != expected:
            raise ValueError("Missing or reordered engine output")
        packed = {}
        with (
            out.file("sequences", "sequences.fasta").open("w") as fa,
            out.file("scores", "scores.csv").open("w", newline="") as scores,
            out.file("residue_scores", "residue_scores.csv").open("w", newline="") as per,
        ):
            table = csv.writer(scores)
            detail = csv.writer(per)
            table.writerow(["name", "mean_log_probability", "changes", "sequence", "structure"])
            detail.writerow(
                ["name", "residue_id", "label", "input", "amino_acid", "log_probability"]
            )
            for n, record in enumerate(records, 1):
                name, seq, logp = record["name"], record["sequence"], record["logp"]
                if (
                    len(seq) != len(rows)
                    or set(seq) - set(AA)
                    or len(logp) != len(rows)
                    or not all(math.isfinite(p) and p <= 0 for p in logp)
                ):
                    raise ValueError("Invalid sequence or model probabilities")
                if not design and seq != inputs[name]:
                    raise ValueError("Scored sequence differs from submitted sequence")
                changes = [i for i, aa in enumerate(seq) if aa != native[i]]
                if design and set(changes) - set(indices):
                    raise ValueError("Engine changed a fixed position")
                for i in indices:
                    detail.writerow(
                        [name, rows[i]["id"], rows[i]["label"], native[i], seq[i], logp[i]]
                    )
                text = sequence_text(seq, lengths)
                fa.write(f">{name}\n{text}\n")
                key = ""
                if config.pack_side_chains:
                    path = work / "record-0" / "packed" / f"input_packed_{n}_1.pdb"
                    st = gemmi.read_structure(str(path))
                    observed = [
                        (
                            c.name + str(r.seqid),
                            gemmi.find_tabulated_residue(r.name).one_letter_code,
                        )
                        for c in st[0]
                        for r in c
                        if r.find_atom("CA", "*")
                        and gemmi.find_tabulated_residue(r.name).is_amino_acid()
                    ]
                    if observed != list(zip(request["keys"], seq, strict=True)):
                        raise ValueError("Packed structure sequence or identifiers changed")
                    key = f"packed_{n}"
                    shutil.copyfile(path, out.file(key, f"packed/{name}.pdb"))
                    packed[key] = file_sha256(path)
                table.writerow(
                    [name, sum(logp[i] for i in indices) / len(indices), len(changes), text, key]
                )
        if packed:
            out.paths["packed_structures"] = out.root / "packed"
        out.metrics.update(sequences=len(records), positions=len(indices), packed=len(packed))
        out.json(
            "validation",
            "validation.json",
            {
                "components": components,
                "context_heavy_atoms": request["context_atoms"],
                "packed_status": "Unprepared hypotheses" if packed else None,
                "issues": model.issues,
            },
        )
        out.json(
            "manifest",
            "manifest.json",
            {
                "schema_version": 1,
                "revision": engine.REVISION,
                "pack_sha256": sha,
                "weights": engine.WEIGHTS,
                "review": job.metadata["reviewed_inputs"],
                "operation": config.operation,
                "selected": config.residues,
                "chain_lengths": lengths,
                "seed": config.seed,
                "residues": rows,
                "projection": projection.record(),
                "packed": packed,
            },
        )
