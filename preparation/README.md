# CADDForge Structure

Acquire, inspect and prepare structures for CADDForge. The primary result is a
portable, verified package with a native mmCIF, the original observations,
explicit decisions and identity maps for each export. A successful preparation
can still have unresolved structural issues. Check the validation report and
the intended consumer before using the result.

The [Structure plugin](../README.md) includes both preparation and Cofoldia.
The existing `md/fix-structure` workflow remains available in the MD plugin.
There is no automatic migration of existing jobs or configurations.

## Install and try it

Use Python 3.10 or newer with Core 0.27.0 or later. From the repository root run

```bash
python -m pip install -e .
caddforge list-tools
caddforge show-config structure prepare
cd preparation/examples
caddforge run pipeline run -c local.yaml
```

The [local pipeline](examples/local.yaml) reads a generated tripeptide, ethanol
and one water. It runs acquisition, inspection, interactive preparation, a dry
docking derivative and independent verification. It then restores the original
water in a new docking revision from the verified copy. The canonical model
keeps the water. This example has no assigned reference ligand and asserts no simulation
readiness. The input paths are relative to the example directory.

The base package adds only Gemmi to Core. Discovery and the local example need
no folding runtime, CUDA, Torch, model weights, archive mirror or network.
Install extras in the same environment as the relevant worker. For example,
`python -m pip install -e '.[gui,prepare,md]'` from the checkout
requires access to the matching CADDForge distributions.

| Extra | Capabilities and prerequisites |
| --- | --- |
| `gui` | Workbench extension for the installed CADDForge GUI. Open a completed result to start a reviewed draft. |
| `cofoldia` | Protein–ligand cofolding and campaigns. Engine packs and weights are installed separately. |
| `chemistry` | RDKit for CCD chemistry, paired prediction import and optional water exposure with the RDKit FreeSASA binding. |
| `comparison` | SciPy for optional complete-linkage clustering of receptor ensembles and [water access paths](docs/preparation.md#check-access-to-bulk-solvent). |
| `prepare` | Adds PDBFixer, OpenMM and PROPKA. These are opt-in operations on a selected model. |
| `validation` | CCTBX for protein geometry, Reduce2 and Probe2. Use a [trusted separate interpreter and matching data](docs/validation.md). |
| `network` | PDB2PQR for independent hydrogen orientation comparisons. [Review individual hydroxyl rotations](docs/validation.md#reviewed-rotations-on-a-child-revision) on the intact parent graph. |
| `md` | MD repair, state/link sidecars, binding an authoritative SDF with MD, and verifying MD refinement. Automatic `md/minimize` also needs the external AmberTools programs required by MD. |
| `gamd` | Optional [GaMD parameter handoff](docs/preparation.md#gamd-parameters-and-structural-waters) using MD, ParmEd, RDKit and an external AmberTools installation. |
| `docking` | The installed CADDForge Docking and MD adapters. UniDockTools and pdb4amber must be executable for conversion. |
| `meeko` | Optional isolated rigid receptor conversion for the Docking interface. [Keep water and atom labels](docs/preparation.md#hydrated-docking-receptors) and check residue templates, bonds and charges. |
| `fep` | The installed FEP plugin and OpenMM for ABFE and [shared-receptor RBFE](docs/preparation.md#shared-receptor-rbfe) input checks. Hybrid mapping review and OpenFE calculations have separate engine requirements. |
| `test` | pytest and Ruff. The tests skip unavailable optional engines and external data. |

For a private deployment, install Core and the selected sibling plugins from
your approved CADDForge source or index. Install the same engine versions on
the submission and execution hosts. This package does not distribute those
applications, force fields, databases or downloaded structures.

## Choose a workflow

| Tool | Result |
| --- | --- |
| `structure/search` | Find matching entries locally or by an explicit query to RCSB. |
| `structure/databases` | Inspect resources, [preview space and stage selected entries offline](docs/acquisition.md#stage-selected-coordinates-from-a-local-snapshot), build an index, or activate a verified snapshot. |
| `structure/fetch` | Pin a local file or retrieve RCSB, PDBe or AlphaFold DB coordinates and evidence with a source record. |
| `structure/batch-inputs` | [Collect paired sources](docs/collections.md) for independent preparation and validation jobs in a Core pipeline. |
| `structure/import-pose` | [Import a paired prediction or Cofoldia hypothesis](docs/fold.md) with the reviewed ligand and original engine evidence. |
| `structure/inspect` | Review assemblies, components, alternatives, gaps, chemistry, states, waters and optional [CCTBX geometry](docs/validation.md#protein-geometry). |
| `structure/model` | [Use ProMod3](docs/modelling.md) to propose a loop, missing side chain or reviewed homology target. Compare an optional [AlphaFold DB guide](docs/modelling.md#prediction-guided-loop-study) in a separate job. |
| `structure/ligandmpnn` | [Design and score sequences](docs/ligandmpnn.md) from a prepared package or coordinates. Optionally pack generated side chains. |
| `structure/prepare` | Apply one versioned plan in Quick or Interactive mode and verify the prepared package. |
| `structure/validate` | Check a relocated package, [reopen it in Workbench](docs/preparation.md#reopen-a-transferred-package), run optional CCTBX checks and [export archived X-ray density](docs/validation.md#source-density-review). Verification can require the optional chemistry used to create a package. |
| `structure/hydrogen-network` | [Assess a verified hydrogenated projection](docs/validation.md) with one of PDB2PQR, Reduce2 or Probe2. |
| `structure/microstates` | [Branch reviewed assignments](docs/collections.md) from a single canonical package and compare native proton-bearing sites. |
| `structure/derive` | Create a separate docking, MD, FEP or comparison revision, optionally editing the water selection. |
| `structure/handoff` | Audit inputs with a named downstream reader and publish only the checked files. |
| `structure/adopt` | Import one verified `md/minimize` result as a child revision with displacement maps. |
| `structure/align` | Superpose paired protein chains and compare water-site candidates in the fitted frame. |
| `structure/ensemble` | [Compare prepared hypotheses](docs/ensembles.md) in a shared frame. Optionally cluster receptor conformations or export native-frame poses to MD. |
| `structure/water-conservation` | [Compare water sites and network edges](docs/conservation.md) by state across experimental crystal structures. |

To start from your own data, save the following as `inspect.yaml`, substitute
the coordinate path and run `caddforge run structure inspect -c inspect.yaml`.

```yaml
input_path: /path/to/structure.cif.gz
source_kind: experimental
```

### Open Structure in CADDForge

Install the plugin in the Python environment running `caddforge gui`. Restart
that Workbench with its usual working directory, configuration and registry.
Choose **Tools** in the sidebar, then **Structure preparation** or
**Folding & co-folding**. Existing bookmarks for `/structure` still work.

In **Structure preparation**, choose the starting point that fits your input.

| Starting point | Tool |
|---|---|
| Protein, UniProt ID or ligand | **PDB Search** |
| One or more PDB IDs, public search results or a UniProt accession for AlphaFold DB | **PDB Download** |
| Downloaded structure, local PDB or mmCIF file | **Inspect Structure** |
| Reviewed selection or file ready for preparation | **Prepare Structure** |
| Prepared package to check | **Validate Structure** |
| Two structures to superpose | **Align Structures** |

**More tools** includes ProMod3, receptor microstates, hydrogen bonds, water
conservation, receptor ensembles, batch inputs, derivatives, MD refinement
and downstream checks. Search also finds these tools while the list is closed.
For database downloads, ColabFold, co-folding results or LigandMPNN, switch
to **Folding & co-folding**.

In **PDB Download**, paste `4s0v, 6tp3, 6tot` or `4s0v 6tp3 6tot` under
**PDB IDs**. To select entries from a completed public search, open
**Previous job**. Choosing **Download structures** on a PDB Search result
selects that job automatically. To fetch a predicted model by UniProt ID,
choose **AlphaFold DB**. See [download examples](docs/acquisition.md#download-in-workbench).

In **Inspect Structure**, open **Previous job** for the input path. Search
by PDB ID, UniProt accession or job name. Each entry from a multi-ID download
has its own option. Choosing one fills in the matching source record and
checksum. For a local file, use **Server path** or **Upload**. Select the model,
assembly and components, then inspect that selection again before preparation.
Open the completed inspection under **Jobs → Results** and choose
**Prepare selected model** to start a linked preparation draft. The review
editor uses the host's draft, job registry, result tables and Mol* viewer.
[Review a finding in its local environment](docs/preparation.md#review-a-finding-in-workbench),
inspect a water and its partners, [preview splits in a water network](docs/preparation.md#review-a-water-network-before-editing), review coupled
states and save explicit site decisions.
Local files and coordinate edits stay in the selected workspace.

For a real experimental example, follow the [offline 1ROB handoff](benchmarks/README.md#offline-1rob-handoff).
Review the ligand atom map, proposed heavy atoms and pKa evidence in the
[same frame](docs/preparation.md#preview-chemical-changes-before-choosing-states).
Named groups let you review known catalytic pairs even when the predictor
does not report a coupling.

## Scientific use

* **Preserve observations.** Select a full alternative for each ambiguous
  residue. Missing loops, uncertain terminal chemistry, edited ligands and
  metal sites require scientific review. The repair adapter accepts additions
  and verified aliases. It preserves original hydrogen and heavy-atom positions.
* **Retain all selected waters by default.** Distance never deletes a water.
  Apply a reasoned exclusion only to the intended revision. Preserve the parent
  package for comparison and restoration.
* **Keep model and method decisions separate.** The [handoff pipeline](examples/handoff.yaml)
  checks a hydrated model for MD and FEP and a separately approved dry docking
  receptor. It does not run docking or a free-energy calculation. The
  [minimization pipeline](examples/minimize.yaml) runs the existing MD engine
  and verifies the new coordinates in Structure.
  The [Plain MD pipeline](examples/simulation.yaml) checks the actual
  OpenFF and OpenMM inputs and traces every reviewed site through solvation.
  See [the compatible worker setup](docs/preparation.md#plain-md-and-solvent-addition).
  The [GaMD example](examples/gamd.yaml) builds the explicit-solvent Amber
  system, checks all reviewed bonds and reopens its parameters without
  running dynamics.
  The [cross-method control](benchmarks/README.md#one-parent-for-several-engines)
  uses a single prepared archive for Plain MD, paired redocking and OpenFE setup.
  The [RBFE example](examples/rbfe.yaml) stops at a hydrated FEP derivative
  for review of additional ligand poses. The network check binds the
  resulting FEP bundle to the original inputs.
  The [hydrated receptor pipeline](examples/hydrated.yaml) uses Meeko and
  checks that the complete water survives conversion.
* **Read failures.** A review stop is a failed Core job with a diagnostic and
  no reusable prepared output. A published model can have a blocked readiness
  dimension. A valid checksum or successful reader check does not establish
  scientific accuracy.

See [the preparation and artifact guide](docs/preparation.md),
[acquisition and shared storage](docs/acquisition.md),
[crystal packing](docs/validation.md#crystal-packing) and
[the benchmark guide](benchmarks/README.md) for exact options and limitations.

## Choosing a worker

Start with `structure/validate` on the intended worker. Read **Consumer
requirements** for the chosen derivative. An empty list of blockers leaves
the reader untested. Run `structure/handoff` for that reader and keep its
report with the prepared package digest. These controls cover specific
inputs and software versions.

| Consumer | Tested route and limits |
| --- | --- |
| [MD minimization](benchmarks/README.md#amber-compatibility) | Use the synthetic complex to check adoption. Automatic Amber preparation in MD 0.15.0 duplicates disulfides. Multi-chain sulfur serials and cofactor charges need independent checks on affected workers. |
| [Plain MD](docs/preparation.md#plain-md-and-solvent-addition) | Apo or one complete ligand with reviewed waters. The ligand control used `openmmforcefields` 0.15.1. With 0.16.0 the MD reader needs an explicit force-field choice. |
| [GaMD](benchmarks/README.md#gamd-input-and-restart-control) | Reopen the exact Amber parameters and site map. Both synthetic apo and complex input checks passed on released MD 0.16.0. Check experimental complexes independently. |
| [OpenBPMD](docs/preparation.md#openbpmd-dry-input) | Only a reviewed dry derivative passed this handoff. The hydrated path requires separate evidence from Grand. |
| [Docking](docs/preparation.md#hydrated-docking-receptors) | The Meeko route preserved the selected 1ROB waters. UniDockTools 1.1.3 dropped waters in this case and the handoff stopped. |
| [ABFE](benchmarks/README.md#abfe-endpoint-construction) and [RBFE](benchmarks/README.md#rbfe-network-transport) | Endpoint and network preparation were exercised. Compare charge conformer settings before comparing Hybrid and SepTop. No free-energy estimate was evaluated. |

Workbench supplies the Mol* panel. Choose the atom or water in
the review table to focus the preview. Viewer picks do not edit the
draft. A shared bidirectional selection API requires support in the host.
The [offline worker checks](docs/acquisition.md#cache-and-offline-workers)
use a local Slurm payload runner. Validate a live scheduler, mount paths
and cross-host locking at the deployment site.

## Development

From the repository root, install the test extra and run

```bash
python -m pytest -q preparation/tests
ruff check src/cadd_structure/preparation preparation
ruff format --check src/cadd_structure/preparation preparation
python -m build
```

For the Workbench search and water network tests, use Node.js 22.12
or later and run `node --test preparation/tests/*.test.mjs`. No npm installation is needed.

Use an isolated installation of the worker and the optional engine packages
you intend to exercise. The scientific regression data are opt-in. The
Python package and bundled Workbench assets are covered by the
[CADDForge MIT license](../LICENSE).
