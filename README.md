# CADDForge Structure

Acquire, inspect, prepare and validate structures in the CADDForge CLI and
Workbench. Import experimental data, local models or paired predictions.
Keep the observations, atom identities, reviewed chemistry and water choices
in a portable package. Docking, MD and FEP get separately verified derivatives.

In the Workbench, open **Tools** and choose a category.

- **Folding & co-folding** includes Database Downloads, ColabFold Search,
  Import Predicted Pose and [LigandMPNN](preparation/docs/ligandmpnn.md).
  The optional cofolding dependencies enable Predict Complexes and Cofoldia.
- **Structure preparation** contains PDB Search, PDB Download, Inspect Structure,
  Prepare Structure, Validate Structure and Align Structures. Open **More tools**
  for ProMod3, water analysis, receptor microstates and other specialist tasks.

Search includes the tools under **More tools**. The [workflow guide](preparation/README.md)
lists the corresponding CLI commands. For example, LigandMPNN uses `structure/ligandmpnn`.

## Install

This checkout develops **0.2.0.dev0**. The two installation choices apply to
the next release. From the checkout, use `python -m pip install .` or
`python -m pip install ".[cofoldia]"`. Version 0.1.0 provides cofolding only.

After publication, install the lightweight tools with

```bash
python -m pip install caddforge-structure
```

Add the Cofoldia dependencies in the same Python environment with

```bash
python -m pip install "caddforge-structure[cofoldia]"
```

The same wheel provides both installations. The base requires Python 3.10
or newer, CADDForge Core and Gemmi. It includes coordinate management,
the preparation workflows and the Workbench extension. No folding engine,
model weights or reference databases are downloaded on installation.
Use `[gui]` to include the Workbench host. Open **Tools → Structure preparation**
to search for a structure or inspect a previously downloaded file.
Setup, drafts, compute settings, Mol* and **Jobs** are shared with the
other plugins. The CLI works independently of the GUI.
The [preparation guide](preparation/README.md) lists optional chemistry, repair,
validation and simulation dependencies. Installing Cofoldia also installs
Docking, MD, RDKit, PoseBusters and their dependencies. MD's descriptor
dependency brings in PyTorch through TorchANI. Folding engines run from
separate packs.

For a Linux CPU host, install a compatible PyTorch build **before** adding
`[cofoldia]`. These ranges match the current TorchANI requirements for the
Python versions tested in CI.

```bash
python -m pip install --index-url https://download.pytorch.org/whl/cpu \
  'torch>=2.8,<=2.13; python_version == "3.10"' \
  'torch>=2.8,<2.16; python_version >= "3.11"'
```

After adding the extra, run `python -m pip check`. An installation with CPU
PyTorch can manage and review jobs. Check each engine's own hardware and
environment requirements before submitting predictions.

## Start locally

Run this offline pipeline from the repository root with the plugin installed.

```bash
caddforge list-tools
caddforge show-config structure prepare
cd preparation/examples
caddforge run pipeline run -c local.yaml
```

It keeps the input water in the canonical model, removes it in a docking
derivative and restores it in a new revision. See the [workflow inventory](preparation/README.md#choose-a-workflow),
[water and chemistry review](preparation/docs/preparation.md) and
[validation controls](preparation/benchmarks/README.md).

## One database command

Use `structure/databases` for both coordinate and cofolding resources. Existing
catalogue jobs that specify `databases` still select `install`. For an inventory
without downloading files, save the following as `status.yaml` and run
`caddforge run structure databases -c status.yaml`.

```yaml
action: status
databases_dir: /shared/caddforge/databases
```

The [coordinate actions](preparation/docs/acquisition.md#optional-mirror-and-search)
use a separate activation file below the same root. PDB100 is an MMseqs2
template database. A complete experimental mmCIF mirror requires its own files.

## Cofoldia

The `predict` and `cofoldia` commands require the `cofoldia` extra. On a
lightweight installation they display the installation command in
`show-config` and reject submission before any job is created. Search and
catalogue management remain available for sites that stage data separately.
Use [import-pose](preparation/docs/fold.md) to review the original cofolded
coordinates, verified ligand and provenance in the preparation workflow.

- `structure/databases`: download, verify, install and activate the ColabFold MMseqs2
  databases (`uniref30_2601`, `colabfold_envdb_2023` by default) and model
  parameters.
- `structure/colabfold-search`: per-chain unpaired (and, for heteromers, paired) MSAs
  from the local databases with an immutable shared cache; writes
  `msa_manifest.json`.
- `structure/predict`: cofolding with one or more engines (`openfold3`: OpenFold3
  0.5.1 with OpenBind-0 parameters; `boltz`: Boltz-2 from boltz-community 2.15.2;
  `rf3`: RoseTTAFold3 from rc-foundry 1.0.0) for one receptor and every microstate
  of a prepared ligand library; takes MSAs from explicit paths or an
  `msa_manifest_path`, and every engine reuses the same alignments.
- `structure/cofoldia`: campaign workflow (MSA → prediction with every engine →
  cluster #1 → GNINA → cluster #2 → `md/minimize` → cluster #3) as a
  local registry coordinator over registered child jobs. `preset` (`standard`,
  `fast`, `prediction_only`, `custom`) bundles the optional phase switches; an
  explicit `enabled` always wins. All engines run by
  default (`engines.<engine>.enabled: false` opts out), each as
  `prediction.gpus_per_engine` parallel GPU jobs (default 1). Docked poses are
  mapped onto the authoritative chemistry and QC'd like cofolded poses.
  Minimization runs one 8-CPU job per hypothesis (pocket-restrained by default)
  with GAFF2/AM1-BCC parameters generated once per microstate by
  `md/ligand-parameters`, keeps both coordinate sets and reports quality flags;
  cluster #3 then merges hypotheses that minimized into the same pose. Every
  histidine needs an explicit `minimization.settings.residue_states` entry, and
  the worker pack needs AmberTools and ParmEd
  (`examples/pilot_smoke/build_worker_pack.sh`).
- Engine adapters must pass `cadd_structure.engines.conformance`
  (`tests/test_engine_conformance.py` runs it for every registered engine).

The [Structure guide](https://github.com/idorsia/caddforge-docs/blob/main/docs/plugins/structure.md)
describes configuration and outputs. Edit and review the resource requests
and local paths before running a catalogue installation.

```bash
caddforge show-config structure databases > databases.yaml       # once per site
caddforge run structure databases --config databases.yaml
caddforge show-config structure colabfold-search > search.yaml
caddforge run structure colabfold-search --config search.yaml     # -> msa_manifest.json
```

Environment packs are built from `envs/colabfold-1.6.3/build.sh` (ColabFold 1.6.3
search + MMseqs2 `20-ae60e` GPU build), `envs/openfold3-0.5.1/build.sh`,
`envs/boltz-community-2.15.2/build.sh` and `envs/rf3-foundry-1.0.0/build.sh`
(`--from-lock` reproduces the validated lock). Model parameters are catalogue
entries of `structure/databases` (`openfold3_weights`, `boltz2_weights`, `rf3_weights`)
and are downloaded directly into their installation directory, so they are stored
once and never occupy `archive_dir`.

## Principles

- Engines are not Python dependencies. Each engine runs from its own verified
  conda-pack archive (`engines[].env_pack_path`, with a `.sha256` sidecar created
  by `caddforge pack-env`), unpacked into a node-local cache.
  Set `engine_env_cache_dir` to override the engine cache location.
  Existing YAML using `environment_cache_dir` still loads. Use one spelling per
  config. The separate `slurm_env_cache_dir` controls the Slurm worker environment.
- All infrastructure paths are ordinary job-config fields; there are no site
  defaults.
- Execution is local by default: local MSA search, no template search, no runtime
  weight downloads. Structural templates are used only when listed in
  `protein_chains[].templates` (user-supplied PDB/mmCIF, aligned to the declared
  sequence, which stays authoritative). An MSA server is used only with
  `msa.mode: server` and an explicit `msa.server_url`. `structure/colabfold-search`
  also reads queries from FASTA files (`fasta_paths`; `:` separates the chains of
  a complex). Offline environment variables and proxy settings for
  engine subprocesses are best-effort measures, not enforced isolation.
- The prepared ligand SDF is authoritative for chemistry. Predicted coordinates are
  mapped onto it; bond orders, charges and hydrogens are restored from it.
  Coordinates alone do not establish charge or tautomer state.
- Native confidences are kept per engine and are not comparable across engines.
  Cofolding confidences are not binding affinities.

## `structure/predict`

```bash
caddforge show-config structure predict > predict.yaml
# edit protein_chains, ligands_path and the engines you want (one entry per engine)
caddforge run structure predict --config predict.yaml --backend slurm
```

Minimal configuration (all other fields have defaults; see `show-config`):

```yaml
protein_chains:
  - chain_ids: [A]
    sequence: MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ
    unpaired_msa_path: msas/receptor_A.a3m
ligands_path: ligands.sdf
pocket_residues: ["A:12", "A:15"]     # one-based positions in the declared sequence
engines:
  - engine: openfold3
    env_pack_path: /path/to/cadd-structure-openfold3-0.5.1.tar.gz
    checkpoint_path: /path/to/of3-ob-2025-06-30-174k.pt
    seeds: [42, 43]
    diffusion_samples: 5
sbatch_options: ["--gres=gpu:1"]
```

Python:

```python
from cadd_structure.predict import PredictConfig, PredictWorkflow

config = PredictConfig.from_yaml("predict.yaml")
workflow = PredictWorkflow(config)
job = workflow.prepare_job()
result = workflow.run(job)
print(result.status, result.metrics)
```

### Outputs to inspect

Under `results/predict/`:

- `usable_pose_manifest.csv`: assessed, non-fatal poses of complete ensembles;
  each row binds `pose_file` (one-based `source_record_index`), `receptor_file`,
  `complex_file`, `atom_map_file`, `qc_file` and the authoritative record. Paths
  are relative to the manifest and verified against `manifest_checksums.json`.
  `pose_manifest.csv` contains all poses for audit, and
  `pose_manifest.schema.json` records the schema version.
- `microstates.csv`: per microstate and engine, `usable`, `no_valid_pose` or
  `no_output`, with expected, produced and missing member counts.
- `poses/<engine>/<microstate>/<pose>/`: `complex.cif`, `receptor.pdb`,
  `ligand.sdf`, `atom_map.json`, `confidence.json`, `qc.json`.
- `engine/<engine>/inputs|outputs|logs`: native inputs, outputs and logs.
- `provenance.json`: reviewed input digests, engine version, environment pack
  digest, staged checkpoint and MSA digests, sampling settings.

QC classes: `fatal` (scientific identity rejection; audit only), `repairable`
(identity intact, PoseBusters geometry checks fail), `plausible`, and
`not_assessed` (execution error recorded in `execution_error`).

Every requested (microstate, engine, seed, sample) is compared with the produced
members. A job finishes `FAILED` when any member is missing or failed to execute
(completed microstates remain committed; incomplete microstates are excluded from
the usable manifest unless `allow_partial_ensemble: true`) or when no microstate
has a usable pose. Manifests are published only after every referenced file has
been published and verified. Inputs are bound to the digests reviewed at
submission; a change before execution fails the job.
