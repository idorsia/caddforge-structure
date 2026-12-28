"""Isolated worker. Only the packed interpreter imports the upstream model."""

import json
import runpy
import sys
from pathlib import Path


def main(source, request):
    sys.path.insert(0, str(source))
    import torch
    from data_utils import alphabet, parse_PDB, restype_1to3

    spec = json.loads(request.read_text())
    pdb = Path("input.pdb")
    protein, _, _other, icodes, _ = parse_PDB(str(pdb), device="cpu")
    keys = [
        f"{chain}{num}{code}"
        for chain, num, code in zip(
            protein["chain_letters"], protein["R_idx"].tolist(), icodes, strict=True
        )
    ]
    if keys != spec["keys"] or not protein["mask"].all():
        raise ValueError("Engine dropped or reordered protein residues")
    if int(protein["Y_m"].sum()) != spec["context_atoms"]:
        raise ValueError("Engine context atom inventory differs from the reviewed projection")
    lines = pdb.read_text().splitlines()
    results = []
    design = spec["operation"] == "design"
    for index, (name, seq) in enumerate(spec["inputs"].items()):
        folder = Path(f"record-{index}")
        if index:
            mapping = dict(zip(keys, seq, strict=True))

            def substitute(line, mapping=mapping):
                if not line.startswith(("ATOM  ", "HETATM")):
                    return line
                key = line[21] + line[22:26].strip() + line[26].strip()
                return (
                    line[:17] + restype_1to3[mapping[key]] + line[20:] if key in mapping else line
                )

            pdb.write_text("\n".join(map(substitute, lines)) + "\n")
        script = source / ("run.py" if design else "score.py")
        sys.argv = [
            str(script),
            "--pdb_path",
            str(pdb),
            "--out_folder",
            str(folder),
            "--model_type",
            "ligand_mpnn",
            "--checkpoint_ligand_mpnn",
            str(source / "model_params" / spec["model"]),
            "--seed",
            str(spec["seed"]),
            "--batch_size",
            "1",
            "--verbose",
            "0",
        ]
        if spec["selected"]:
            sys.argv += ["--redesigned_residues", " ".join(spec["selected"])]
        if design:
            sys.argv += ["--save_stats", "1", "--number_of_batches", str(spec["designs"])]
            if spec["pack"]:
                sys.argv += [
                    "--pack_side_chains",
                    "1",
                    "--number_of_packs_per_design",
                    "1",
                    "--checkpoint_path_sc",
                    str(source / "model_params" / spec["packer"]),
                ]
        else:
            sys.argv += [
                "--autoregressive_score",
                "1",
                "--use_sequence",
                "1",
                "--number_of_batches",
                "1",
            ]
        runpy.run_path(str(script), run_name="__main__")
        # This file is produced above in a fresh private scratch directory, never supplied by a user.
        path = folder / ("stats/input.pt" if design else "input.pt")
        stats = torch.load(path, map_location="cpu", weights_only=False)
        path.unlink()
        if "".join(alphabet[i] for i in stats["native_sequence"]) != seq:
            raise ValueError("Engine input sequence differs from the reviewed sequence")
        for i, probs in enumerate(stats["log_probs"]):
            codes = stats["generated_sequences"][i] if design else stats["native_sequence"]
            results.append(
                {
                    "name": f"design_{i + 1}" if design else name,
                    "sequence": "".join(alphabet[j] for j in codes),
                    "logp": [float(row[j]) for row, j in zip(probs, codes, strict=True)],
                }
            )
    Path("records.json").write_text(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
