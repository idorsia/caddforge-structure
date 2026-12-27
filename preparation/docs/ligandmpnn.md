# LigandMPNN in CADDForge Structure

Open **Tools → Folding & co-folding → LigandMPNN**. From a completed preparation
job, **Use in LigandMPNN** opens a draft bound to the verified parent package.
These features require matching development builds of Structure and Workbench.
The backend also works from the CLI and Core pipelines.

## Install the engine once

Use the Structure source distribution on a Linux x86-64 build machine with
Git, curl, a C compiler, micromamba and the CADDForge environment named
`caddforge`. The shared builder uses Python 3.11 and the Linux dependency
lock. Supply absolute paths to a new build directory and the output archive.

```bash
envs/ligandmpnn/build.sh /scratch/build-ligandmpnn /shared/ligandmpnn.tar.gz --from-lock
export CADDFORGE_LIGANDMPNN_PACK=/shared/ligandmpnn.tar.gz
```

Set the variable for the Workbench service, CLI and Slurm worker environments.
The pack and its adjacent `.sha256` must be readable on each host. Only use
operator-managed archives. A pack contains executable code. The builder fetches
the pinned [upstream source](https://github.com/dauparas/LigandMPNN/tree/26ec57ac976ade5379920dbd43c7f97a91cf82de)
and verifies the model and packer hashes in `envs/ligandmpnn/checksums.sha256`.
It retains the MIT license and OpenFold source notices and updates the obsolete
NumPy integer alias. Runtime execution uses the Core environment cache and
needs no download. The upstream engine uses CUDA when available and otherwise
runs on CPU. Request GPUs through the existing compute profile.

## Inputs and review

Upload a PDB, mmCIF (optionally gzip compressed), or portable prepared package.
For an interactive preview use an upload or the prepared result action. Arbitrary
server paths are not served through the preview endpoint. A package requires the
same optional dependencies as its verification in Structure.

Review the molecular inventory and chain order. The display can hide context
without changing the engine input. Click residues in the viewer or sequence
to select positions. Resetting the selection includes **all protein positions**.
Replacing the structural input clears the selection. Structure retains waters in
the parent and excludes them from the engine projection. The model uses
non-protein heavy atoms as spatial context. It does not model the full reviewed
bond graph, protonation chemistry or solvent energetics.

Choose **design** or **score** in Method. Packing is optional during design.
Scoring includes the input sequence and optionally a FASTA file of variants.
Use unique headers other than `input`, the standard 20 amino acids and one
sequence per header. Use `/` between chains in preview order. Each chain must
match the input length. Insertions, deletions and ambiguous amino acids are
unsupported. Scoring changes the sequence on the same backbone without moving
the ligand or repacking the variants.

## CLI and pipelines

```bash
caddforge show-config structure ligandmpnn
caddforge run structure ligandmpnn -c score.yaml
```

Example `score.yaml` for an input sequence assessment

```yaml
input_path: complex.cif
operation: score
seed: 1
```

Use `bundle` instead of `input_path` for a reviewed Structure package.
The corresponding pipeline ports are `prepared_package` and `structure`.
Add `variants` for an optional FASTA. For sequence design set `operation` to
`design`, omit `variants` and use `designs` and `pack_side_chains` to control
the output count and optional packing. The `residues` list uses Structure
identities as shown in the saved Workbench configuration and the result manifest.

## Results and troubleshooting

The results table shows the number of substitutions across the whole sequence
and the mean natural log probability over selected positions. Design values
come from sampling and score values from autoregressive assessment. Decoding
order matters. Neither quantity measures binding affinity or stability.

The Files tab provides FASTA, scores and residue-level CSV files, a validation
report and a manifest containing the reversible coordinate projection, input
digests, selections, engine revision, model checksums and seed. Packed PDBs
are hypotheses in projected numbering. Inspect and prepare them separately
before downstream calculations. No reviewed parent state is inherited.

Resolve alternate conformers, incomplete backbones and unsupported polymer
chemistry in Structure before submission. A failed projection or changed digest
requires a fresh review. For an offline smoke test set
`CADDFORGE_LIGANDMPNN_SMOKE_PDB` to a local supported structure and run
`python -m pytest preparation/tests/test_ligandmpnn.py -k real_engine`.
