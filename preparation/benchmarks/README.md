# Reproducible pilot and regression data

Run from the `preparation` directory after installing the plugin from its repository root.
[The panel](pilot.json) lists coordinates with case labels, bytes identified
by SHA-256, deposition revision dates, atom-site counts, link counts and
water counts. [The component list](components.json) pins BEN, C2P, NAI and OXM. No
downloaded data are included in the distribution. The first command permits
downloads from RCSB. Omit `--fetch` when using a populated directory or cache.

```bash
python benchmarks/pilot.py --root /path/to/fixtures --stage --fetch --output /tmp/pilot.json
export CADD_STRUCTURE_FIXTURES=/path/to/fixtures
OPENMM_CPU_THREADS=1 python benchmarks/pilot.py --root "$CADD_STRUCTURE_FIXTURES" \
    --exposure --recovery --output /tmp/pilot-science.json
OPENMM_CPU_THREADS=1 python -m pytest -q tests/test_experimental.py
```

Use a new output filename for each run. `--stage` materializes the selected
files in the root for the opt-in pytest suite. Updated public entries can
have new bytes. A mismatch stops the run. Keep a copy of the original
fixtures or a verified cache for historical runs. Compare the entry,
revision, validation evidence and changed expectations before accepting a
new baseline.

### Replay the panel from shared storage

Use [offline snapshot prefetch](../docs/acquisition.md#stage-selected-coordinates-from-a-local-snapshot)
to copy just the pinned coordinates from a mirror. Each `prefetch` item
uses the panel's `pdb` as `identifier` and `sha256` as `expected_sha256`.
Choose a worker root separate from the shared cache. With no local inputs,
this invocation verifies and reads one temporary coordinate file at a time.

```bash
python benchmarks/pilot.py --root /tmp/structure-panel \
    --shared-cache /shared/caddforge/coordinate-cache --output /tmp/structure-replay.json
```

This observation check needs no CCD files. To materialize the fixtures
with `--stage`, provide the pinned CCD entries locally or in the cache.
Only `--fetch` permits network access.

The integrated CLI control used Core 0.27.0 and Gemmi 0.7.5 with the
lightweight Structure wheel on Python 3.11. It indexed a copy of the 24
pinned entries, including 45 chains, and previewed 2,831,885 bytes of
compressed coordinates. The repeat preview after staging required zero
additional object bytes. With both the mirror and the index disconnected,
an offline fetch of 1ROB reproduced the pinned file and the complete
cache replay reproduced all per-entry observations apart from elapsed
time. The panel covered 91,483 sites and 4,305 waters. This checks byte
identity and replay on a local filesystem. Live Slurm mounts and archive
scale remain deployment tests.

A local NFS test with Core 0.26.1 and Gemmi 0.7.5 staged 24 distinct
gzip files. The preview and the stored objects both totalled 2,831,885
bytes, excluding metadata and filesystem overhead. A second preview
estimated zero additional object bytes. With the indexed source and
catalog detached, a separate worker verified all 24 pins and the panel
retained 91,483 atom sites and 4,305 waters. Twenty entries needed
review. No persistent copy appeared in the worker root. This check
covered one client. Cross-host locking and site quotas need local testing.

## Offline 1ROB handoff

The [eleven-stage example](../examples/1rob.yaml) pins both input files,
previews the ligand graph and pKa evidence, prepares one canonical model,
replays the package and checks three independent downstream readers.
Copy the example beside `1rob.cif.gz` and `C2P.cif` in a new working
directory. In that directory run

```bash
OPENMM_CPU_THREADS=1 caddforge run pipeline run -c 1rob.yaml
```

Use the preparation, MD, Docking and FEP extras with the
[compatible OpenFF worker](../docs/preparation.md#plain-md-and-solvent-addition)
and [Meeko interpreter](../docs/preparation.md#hydrated-docking-receptors).
No model weights or network access are needed. The pipeline ends at the
readers. Separate controls below exercise the engines.

Run this as a test of transport for a **specified** chemical hypothesis.
The neutral CCD ligand, assigned histidines and retained Tyr pair let us
test explicit chemistry across heterogeneous readers. They do not establish
an active-state model of RNase A. Compare the solution measurements below
before interpreting protonation. The independent group named Histidine pair
illustrates a known relationship that PROPKA can miss.

Check the 35 mapped ligand atoms, four disulfides and 101 retained waters in
the canonical model. The remote site A:130 is explicitly protected. Only
the docking branch excludes A:128. Read each `handoff.json` for effective
indices, chemistry checks and representation changes. The result of a
failed preflight is never an approved simulation or docking input.

## One parent for several engines

[The shared 1ROB case](case_1rob.py) accepts either `--root` with the
pinned experimental and CCD inputs or `--canonical PACKAGE SHA256`.
These options apply to [dynamics](dynamics.py), [redocking](redocking.py),
[refinement](refinement.py) and [ABFE setup](endpoints.py). Use a new
working directory for each run. For example, use the MD worker to build
one revision, then transfer its archive to the other workers. Preserve
its trusted SHA-256 separately.

```bash
export OPENMM_CPU_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/dynamics.py --root "$CADD_STRUCTURE_FIXTURES" \
    --work /tmp/1rob-md --seeds 41 83 127 --steps 5000
parent=/tmp/1rob-md/canonical/prepared.zip
parent_sha=$(sha256sum "$parent" | cut -d ' ' -f 1)

# Run in the Docking worker with CADD_STRUCTURE_MEEKO_PYTHON set.
python benchmarks/redocking.py --canonical "$parent" "$parent_sha" \
    --work /tmp/1rob-paired

# Run in the OpenFE worker.
python benchmarks/endpoints.py --canonical "$parent" "$parent_sha" \
    --work /tmp/1rob-endpoints

# Return the working directories to the MD worker to review the saved data.
python benchmarks/audit_dynamics.py --work /tmp/1rob-md \
    --expected-sha256 "$parent_sha" --seeds 41 83 127 --steps 5000 \
    --docking /tmp/1rob-paired --abfe /tmp/1rob-endpoints
```

`--root` builds `canonical/prepared.zip` in the work directory, or
`prepared/prepared.zip` for refinement. The fixture chooses deposited
alternative A at A:9, neutral C2P at A:126, HID12, HIE48, HIE105, HIE119,
charged termini, MD hydrogen placement and all 101 waters. This fixed
transport control has no pKa step or protection edit. The interactive
example above has a different plan. Reuse checks both source digests,
the complete plan, the microstate and the package integrity. A second
preparation with the same settings can change hydrogen coordinates.
In two CPU preparations with seed 1 the selected observed sites and
ligand hydrogens agreed. The maximum differences were 0.036 Å for newly
placed protein hydrogens and 0.114 Å for water hydrogens. Solvation
added six more bulk waters in one preparation. Reuse the identical
archive for paired comparisons.

[The audit](audit_dynamics.py) rereads the saved MD outputs and recomputes
measurements. The optional `--docking` and `--abfe` arguments check the
other readers against the [same parent](transport.py). These checks
cover the selected sites and coordinates, links, charge-state and ligand
records, retained waters, projections and reader file hashes. The paired
exclusion must archive only A:128 and its two O–H links. The audit checks
the identity of the OpenFE transformation as bytes. It never loads a
transformation or reruns a docking search. Use trusted job outputs.

## Coverage

The [optional geometry and hydrogen analysis protocol](../docs/validation.md)
includes the isolated worker settings, data pins, controls and observed
limitations for the 1CRN and 1ROB fixtures.

| Cases | Purpose |
| --- | --- |
| [1CRN](https://www.rcsb.org/structure/1CRN) and [3PTB](https://www.rcsb.org/structure/3PTB) | Withheld heavy atoms, disulfides, calcium environment, benzamidine and zero occupancy |
| [1ROB](https://www.rcsb.org/structure/1ROB) and [1IZR](https://www.rcsb.org/structure/1IZR) | Nucleotide-bound RNase, remote water contacts and buried-water inspection |
| [4HHB](https://www.rcsb.org/structure/4HHB) and [2DN2](https://www.rcsb.org/structure/2DN2) | Identical masks on deoxyhemoglobin chain A, retained heme and waters, matched prediction and fragment controls |
| [3A1R](https://www.rcsb.org/structure/3A1R) and [4FC1](https://www.rcsb.org/structure/4FC1) | Neutron RNase A and crambin. H/D exchange, held-out donor positions and solution pKa comparisons |
| [3KKX](https://www.rcsb.org/structure/3KKX), [8RLH](https://www.rcsb.org/structure/8RLH), [8RLI](https://www.rcsb.org/structure/8RLI) | Signed neutron occupancies in carbonic anhydrase, mixed H/D and heavy-atom disorder in two lysozyme structures |
| 1IEP, 1AKE, 2RH1 | Kinase complexes, alternatives, engineered membrane GPCR and unobserved sequence ends |
| 1PSN and 4HHB | Coupled ionizable groups, heme and coordination |
| 1LZB, 1VFB and 2LZT | Glycans, a protein interface and extensive water inventories |
| [1HCK](https://www.rcsb.org/structure/1HCK), [1B38](https://www.rcsb.org/structure/1B38), [1AQ1](https://www.rcsb.org/structure/1AQ1), [1FIN](https://www.rcsb.org/structure/1FIN) | Internal gaps, acetyl cap, multiple omissions, matched kinase chains and protein interfaces |
| [1I0Z](https://www.rcsb.org/structure/1I0Z) and [1I10](https://www.rcsb.org/structure/1I10) | Separate NADH and oxamate graphs, multiple bound copies and phosphate stereochemistry |

The pilot inspects the deposited model and keeps every alternative in the
preview. It checks original coordinate values, serials, persistent atom IDs
after mmCIF export, link counts, water membership and source byte integrity.
Each run records software versions, diagnostic counts, labels and elapsed
time. Use `--exposure` for optional oxygen SASA and sampled direct access.
Use `--recovery` for forced loss of individual 1CRN side-chain atoms, a whole
side chain and a backbone anchor. The reference positions are withheld from
the repair. A justified review stop is recorded separately from successful
reconstruction. The simple pilot RMSD uses atom names without symmetry
permutations and is intended only for these small controls.

With the `comparison` extra, add `--probe-grid 0.5 0.75 1` to compare
[solvent paths](../docs/preparation.md#check-access-to-bulk-solvent).
The panel keeps entries with unresolved alternative conformations out
of the path search and reports their status. The per-entry record lists
the examples that yield grid paths, with coordinates, limiting atoms and
the IDs for which detection changes across spacings. No fitted water
score or automatic deletion is derived from the panel.

The pilot retained 4,305 waters in 24 entries. Of those entries 1CRN
had no water and five contained unresolved alternatives in the preview
(1ROB, 1AKE, 1HCK, 8RLI and 8RLH). These six entries were outside the
path control. The remaining 18 entries contributed 3,525 waters.

| Mesh, Å | Open ray | Grid path after ray screen | No sampled contact | No sampled path | Node limit |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.50 | 2,853 | 249 | 217 | 162 | 44 |
| 0.75 | 2,853 | 214 | 217 | 241 | 0 |
| 1.00 | 2,853 | 192 | 217 | 263 | 0 |

The three runs use the same 256 sampled directions per oxygen. Detection
of a grid path varied for 66 sites. Of those, 37 were in 1I10, which also
accounted for all 44 search limits. The two 3PTB grid paths were present
at all three spacings. This control measures sensitivity to discretization
and search limits. It supplies no experimental reference for water exchange.

## Withheld side-chain controls

Run after staging the pinned mmCIF panel. The first arm needs the
`prepare` extra. The second needs the [isolated ProMod3 interpreter](../docs/modelling.md).
Use fresh output paths. Both arms are offline.

```bash
export OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python benchmarks/recovery.py --fixtures "$CADD_STRUCTURE_FIXTURES" \
  --engine pdbfixer --output /tmp/recovery-pdbfixer.json
python benchmarks/recovery.py --fixtures "$CADD_STRUCTURE_FIXTURES" \
  --engine promod3 --compare-with /tmp/recovery-pdbfixer.json \
  --output /tmp/recovery-promod3.json
```

One fully occupied residue of each standard amino acid was identified on
chain A of 1CRN, 1IZR, 2LZT, 2DN2 or 3PTB. These are single examples.
The test removes the entire side chain for each non-glycine residue.
A second mask keeps Cβ when there are atoms beyond it. Original coordinates
and anisotropic rows for those atoms are absent from the input. The two
methods receive the same masked files but have different template
eligibility checks and use different internal protein projections.
The script checks every retained observation and link, including the
725 water sites across these five structures. A refused repair must leave
no partial additions. Failed engine execution stops the benchmark.

RMSD includes only newly added heavy atoms in the original coordinate frame.
For this heavy-only control, also score interchanged Asp or Glu terminal
oxygen labels and the joint ring permutation in Phe or Tyr. A permutation
may only involve new sites with equal formal charges within the pair.
The report retains the original name-matched error as well. The χ1
difference is the shortest angular difference with unchanged atom naming.
It is unavailable for Ala and Gly. The benchmark also checks chirality
and standard heavy-atom bonds, reports the largest bond-length change
from the observed residue and counts gross overlaps involving new atoms.

The CPU trial used seed 1, Gemmi 0.7.5, PDBFixer 1.12.0 with OpenMM
8.6.1 and ProMod3 3.4.2 with OpenStructure 2.9.3. Each method submitted
one proposal per eligible mask. The first two columns show the fraction
of all masks with a candidate. The last three columns consider only cases
where both methods yielded candidates. Errors are median symmetry-corrected
RMSD in Å.

| Mask | PDBFixer | ProMod3 | Shared | PDBFixer error | ProMod3 error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete side chain | 7/19 | 17/19 | 7 | 1.184 | 0.404 |
| Beyond Cβ | 12/18 | 16/18 | 11 | 1.564 | 0.372 |

For complete and distal masks respectively, median absolute χ1 errors on
the shared cases were 6.54° and 12.97° with PDBFixer and 6.45° and 6.55°
with ProMod3. The PDBFixer adapter declined seven proposals for stereocenter
inversion and eleven for clashes across both mask groups. ProMod3 declined both Glu7 masks in 2LZT because of
overlap. The 3PTB template check refused both Val17 tasks because of
uncertain occupancy at A:60. A PDBFixer-only control recovered the
backbone O at 3PTB Gly18 with 0.453 Å error. Removing crambin Thr1 Cα
or linked Cys3 Cβ required review. OXT removal at Asn46 was reserved for
a separate terminal chemistry decision.

An initial run exposed a 1.737 Å contact between proposed 1IZR Asp14 OD2
and the observed Cβ at A:46. The original 1.7 Å cutoff missed a contact
already flagged by the structural validator. The reconstruction check now
includes the same radii-based test. Results above use the corrected gate.
Neither arm then left gross overlaps involving new atoms. The distal
PDBFixer repair of Asp14 still missed by 3.66 Å. Passing a clash screen
does not establish rotamer accuracy.

These runs took about 166 seconds for PDBFixer with four additional
controls and 186 seconds for the ProMod3 workflow including separate
worker launches and candidate export. The shared CPU load varied. Use the
recorded per-task times for diagnostics only. Each mask pair reuses the
same residue, and the panel influenced a gate. Keep an independent
family-held-out set for choosing defaults or benchmarking predictive accuracy.

## Crystal image control

With the pilot inputs already staged and the `comparison` extra installed,
run the [packing control](packing.py) from the Structure directory.

```bash
python benchmarks/packing.py --fixtures "$CADD_STRUCTURE_FIXTURES" \
  --report /tmp/structure-packing.json
```

The production search uses Gemmi cell lists. The comparison explicitly
expands every space-group operation over the potentially intersecting
cells and uses a Cartesian SciPy KD-tree. Both start with the same
deposited observations, unit cell and space group. They must agree
on each directed atom pair, operation, cell translation and distance
within 0.000001 Å. This tests image enumeration and transformation.
It cannot independently establish the correctness of the deposited cell
or identify a biological interface.

At 3.5 Å, 22 of 24 entries passed the existing frame check. Across
81,223 target sites both methods identified the same 4,584 directed
contacts, including 1,663 starting at water oxygens and 32 with an
atom's own image. The maximum distance difference was below 10⁻¹² Å.
On this CPU, loading and indexed search took 38.84 s in total. The
comparison on the already parsed entries took a further 2.33 s (Gemmi
0.7.5, SciPy 1.17.1, NumPy 2.4.6).

The reported fractional matrix element `[1][2]` differs from the
cell-derived value by more than 10⁻⁶ in 8RLI and 8RLH. For 8RLI
the supplied and calculated values were −0.015096 and −0.015092720.
For 8RLH they were −0.014680 and −0.014678598. The control records
both as `review_required` with no contact count. These entries remain
usable for the separate isotope inventory.

## Paired redocking control

Run this optional control on the pinned [1ROB](https://www.rcsb.org/structure/1ROB)
fixture with the same explicit test settings used in `refinement.py`.
The Structure worker needs the MD and Docking readers and OpenMM.
Install the `meeko` extra and
[AutoDock Vina 1.2.7](https://pypi.org/project/vina/1.2.7/) in the
separate conversion environment. That environment runs both the converter
and the [Vina CPU API](https://autodock-vina.readthedocs.io/en/latest/docking_python.html).
No GPU or sequence database is needed.

```bash
export CADD_STRUCTURE_MEEKO_PYTHON=/trusted/meeko/bin/python
OPENMM_CPU_THREADS=1 python benchmarks/redocking.py --root "$CADD_STRUCTURE_FIXTURES" \
    --work /tmp/1rob-redocking --seeds 1729 42 31415 --exhaustiveness 4
```

Both derivatives must pass the UniDock input adapter with the same
reference ligand, verified receptor charge +4 and no unapproved water
loss. The benchmark then runs an **independent Vina search** in the
same 20 Å cube. It records PDBQT, seeds, software versions, elapsed time,
scores and every returned pose. The explicit Meeko index map covers all
35 ligand sites. The displacement measurement uses only the 21 heavy
atoms, minimizing over the two stereochemistry-preserving graph
automorphisms in the receptor frame. No ligand fitting is performed.
[Vina scoring uses a united-atom model](https://autodock-vina.readthedocs.io/en/latest/faq.html).
Hydrogen positions in the resulting poses are unsuitable as a new
preparation. Contacts here mean a heavy-atom approach within 4 Å. They
do not identify hydrogen bonds.

| Receptor | Sites | Matched bonds | Seed 1729 | Seed 42 | Seed 31415 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 101 waters | 2,159 | 2,078 | 0.924 Å | 0.923 Å | 0.929 Å |
| A:128 explicitly excluded, 100 retained | 2,156 | 2,076 | 0.926 Å | 0.922 Å | 0.920 Å |

Each entry shows top-ranked RMSD. This CPU run took about 51–53 seconds
per search and 395 seconds overall. All six top poses recovered 8 of 8
reference protein contacts and 7–8 of 10 water contacts. A:128 was
12.54 Å from the ligand. A:130 remained in both branches. This small
paired control tests traceability, coordinate transport and search
variability. It does not validate a deletion rule, a preferred ionization
state, the sampling of bound waters or the UniDock scoring engine.

With the exact parent supplied to Plain MD and OpenFE, a repeat search
reproduced the displayed RMSDs to three decimal places. It took 793
seconds with other CPU jobs active. The 101-water arm returned 9 poses
per seed. The paired arm returned 9, 9 and 5. The tested pose counts are
not independent measurements of binding.

### iDockYa reader diagnostic

Reuse the two [paired controls](#one-parent-for-several-engines) and their
trusted parent. Run [the probe](idockya.py) in a separate Docking worker
with Java 21, PyOCL and the MD/OpenMM dependencies for replay.

```bash
python benchmarks/idockya.py --canonical "$parent" "$parent_sha" \
    --docking /tmp/1rob-paired
```

With Docking 0.8.0, RDKit 2026.9.3, pyocl-idor 0.8.3 and OpenMM
8.6.1 the two receptor PDBs survived conversion by atom and bond count.
Matching by element and position after inverting OpenChemLib's 180°
rotation around X confirmed the complete site and connectivity maps,
including 101 and 100 waters. **The chemistry failed.** The intermediate
mol blocks and OpenChemLib both gave +15 against the reviewed +4.
Eleven negatively charged residues including the C terminus read as
neutral. OpenChemLib also inferred 51 implicit hydrogens on top of the
explicit inventory. These counts describe the reader, before engine
initialization. They cannot establish which sites the engine scores.

Both reference ligands had 35 sites, 36 bonds and zero charge on input.
The PyOCL return conversion yielded 21 sites with the same heavy-atom
isomeric SMILES. The script reports per-site and per-residue differences.
It never approves a handoff. Removing a remote water did not fix the
receptor charge discrepancy.

### GNINA reader and reconstruction diagnostic

[This control](gnina.py) uses both verified PDB derivatives from the
[shared experiment](#one-parent-for-several-engines). Supply a trusted
GNINA binary and its independently recorded digest. Use a new output
directory and an isolated worker running CADDForge Docking 0.8.0.

```bash
python benchmarks/gnina.py --canonical "$parent" "$parent_sha" \
    --docking /tmp/1rob-paired --work /tmp/1rob-gnina \
    --gnina /path/to/gnina --gnina-sha256 "$trusted_binary_sha"
```

I tested the [GNINA 1.1 release](https://github.com/gnina/gnina/releases/tag/v1.1)
on CPU (binary SHA-256 `cd5f12d88f63bef2f637ef183beb24f1620ba97944d88173b76fbd373e46d84f`).
The four runs used Vina scoring only, no optimization, CNN or GPU,
one CPU thread, seed 1729 and both `--addH off` and `--stripH off`.
The flexible controls select HID12 through the final projection map and
request full receptor output. Engine results and the files referenced
by Docking's pose manifest are checked separately.

| Output | Both water selections |
| --- | --- |
| Engine ligand, rigid and flexible | Unchanged heavy coordinates and isomeric SMILES. 27 of 35 sites, with eight explicit hydrogens absent. |
| Full flexible receptor output | All 101 or 100 water oxygens and all protein heavy sites. Only one hydrogen, HID12 HD1. |
| Docking receptor files | All 2,159 or 2,156 reviewed sites and their input coordinates present. |
| Rebuilt flexible complex and ligand SDF | 35 ligand sites in the same frame. All 14 ligand hydrogens moved by more than 0.001 Å, maximum 1.075 Å. |

Hydrogens are compared only on the same mapped parent, minimizing over
permutations within that group. The raw ligand file carried a 2D flag
with nonzero Z coordinates. RDKit read it as 3D with a warning. The
published receptor can preserve reference atoms absent from the engine
output. It cannot prove how GNINA treated the sites internally.
These results do not qualify GNINA for a reviewed handoff, establish
docking accuracy or cover other versions of the executable.

## Cofactor controls

The optional tests in `tests/test_experimental.py` use the exact CCD and
coordinate files listed above. With [1I0Z](https://www.rcsb.org/structure/1I0Z)
the reference oxamate A:402 and NADH A:401 have separate, mapped graphs.
The package replays with 5,522 observed sites and 318 waters. The NADH SDF
has 29 extra hydrogens. The other two components B:411 and B:412 remain
unassigned. The free-component charges and the uniform histidine settings
are transport controls. They are unsuitable as ground truth for the
bound chemical states.

Assigning the same NAI dictionary to B:411 produced R instead of the
dictionary's S at the named PA and PN centers under the CCD bond orders.
All eight NAI copies in [1I10](https://www.rcsb.org/structure/1I10)
disagreed at PN. These are tests for conflicting evidence. Chemically
equivalent phosphate oxygens and the bound ionization state warrant
review before interpreting such a discrepancy physically. The workflow
reports the named sites and stops without exchanging their identities.

## Initial observations

The expanded 24-entry panel contained **91,483 atom sites and 4,305 waters**.
Twenty entries triggered review. The separate [modelling benchmark](../docs/modelling.md#recovery-and-abstentions)
tests both natural omissions and deliberately withheld coordinates.
The optional [paired study](../docs/modelling.md#prediction-guided-loop-study)
adds source geometry, the error before closure and independent candidate
assessment. Set `CADD_STRUCTURE_GUIDE_CACHE` alongside the modelling worker
and fixtures to exercise guided CDK2 recovery and abstention in pytest.
All selected source sites and waters survived inspection. A trial with
Gemmi 0.7.5, PDBFixer 1.12 and OpenMM 8.6.1 recovered the individual 1CRN
Thr1 OG1 and Ile7 CD1 sites with errors of about 0.37 and 0.52 Å. The
complete Thr1 side-chain candidate failed the stereocenter check. Missing
CA prevented automatic reconstruction. These observations are diagnostic
examples. They do not set accuracy thresholds for other proteins or builds.

The 1ROB transport test fixes an alternate, four histidines, four disulfides
and the CCD graph of C2P. These are **test inputs**. Neither the ligand
charge at physiological pH nor the active-site state has been established.
The test moves the package, removes access to the producer directory,
checks the consumer input contracts and follows the 101 water positions
through receptor solvation. The water at A:130 is over 14 Å from the selected
ligand with very small oxygen exposure and no sampled direct approach.
The separate docking control omits A:128 only. With UniDockTools 1.1.3
the actual conversion dropped the remaining waters, which must stop
publication. If a future converter preserves all sites, review its atom,
charge and type correspondence before updating this negative control.

### Amber compatibility

During a separate 1ROB integration trial, MD 0.15.0 supplied disulfides to
AmberTools 26 both through CONECT and through LEaP bond commands. LEaP
rejected the duplicate definitions. A temporary diagnostic with each
pair represented once built an Amber topology and mapped all 2,194 sites.
The supplied-parameter calculation did not pass the original independent
force-convergence gate on CPU or Reference. Those coordinates were
rejected. The plugin does not strip disulfides, weaken thresholds or
modify MD to work around this result. The smaller
[synthetic minimization example](../examples/minimize.yaml) is the
positive adoption control. The automatic minimization handoff now stops
before invoking that known MD 0.15.0 route on a disulfide system.

The generated two-chain disulfide in MD commit `950f368` reproduced a
second issue with pdb4amber 1.4.1 and ParmEd 4.3.1. The raw CONECT record
joined serial 22 to 55 (HB3) instead of 56 (SG) after the first TER.
Restoring the reviewed bond left both pairs. LEaP rejected the extra
bond in both the protein handoff and OpenBPMD controls. The Structure
regression tests separately inject an extra bond and omit the correct
one. They require a rejection identifying the affected atom IDs.
The MD duplicate-command fix alone cannot correct this serial mismatch.

Another generated MD control, an acetate cofactor, failed the existing
per-atom charge residual test with Antechamber from AmberTools 26 and
24.8. The total residual was −0.000999 e. Structure does not distribute
that residual across atoms or assert that a checked cofactor graph
guarantees successful parameterization.

## Independent refinement and comparison control

The [refinement script](refinement.py) runs the pinned 1ROB preparation
and an automatic parameterization in a new directory. It needs the MD
minimization dependencies and AmberTools. Run the two arms separately.
These mobile regions are specific to this control.

```bash
export OPENMM_CPU_THREADS=1
python benchmarks/refinement.py --root "$CADD_STRUCTURE_FIXTURES" \
    --work /tmp/1rob-ligand --mode ligand_only
python benchmarks/refinement.py --root "$CADD_STRUCTURE_FIXTURES" \
    --work /tmp/1rob-pocket --mode pocket_restrained
```

The script exits with an error for a failed or unverified minimization.
It preserves the jobs and writes `report.json`. A verified convergence
permits an `adopt.json` draft even when the MD job has outstanding quality
flags. The draft has no preapproved rationales. Inspect
`md/results/minimize/minimization/diagnostics.json` together with the
topology and mappings. Any decision to proceed must meet the checks in
[the adoption guide](../docs/preparation.md). Do not carry an approval
over to a new system, even if the flag codes agree.

The development MD 0.16.0 snapshot at `4a785f5` eliminated the duplicate
disulfide problem on this fixture. With AmberTools 26 and OpenMM 8.6.1 on
CPU, the ligand-only arm still failed independent verification. Its final
projected force RMS on the 35 mobile atoms was about 43.0 kJ/mol/nm for a
target of 10. The 2,159 fixed atoms do not enter that RMS. The rejected
model was never used as a starting pose.

The second arm used the same starting chemistry with the 5 Å pocket, a
50 Å shell and MD's very strong backbone, shell and water heavy-atom
restraints. The hydrogens were mobile. This hybrid retained-water GB
calculation converged after 142 iterations at 5.16 kJ/mol/nm. A separate
repeat using the matched supplied Amber topology and a target of 1
converged at 0.81. Both had three residual 1–4 flags at the pair level,
represented by one MD flag code, and no residual nonbonded clashes.
The reported pairs were across six-membered rings, each with two
three-bond paths. The original names were C2P C2–C5 and N1–C4 and Tyr73
CG–CZ. The Amber aliases for the two C2P pairs were C1–C3 and N1–C2.
Use mapped identities when interpreting diagnostics.

For the transport control, adoption was first checked without review and
was blocked. A separate fixture-only review retained the contact warning
in each revision. At the 10 kJ/mol/nm target all 2,194 mapped sites and
101 water oxygens survived replay. Raw heavy-atom RMSD was 0.153 Å and
water oxygen RMSD was 0.157 Å. Between the two verified revisions, the
[ensemble comparison](../docs/ensembles.md) gave 0.012 Å RMSD across
124 Cα sites. The joint MD clusterer used 18 pocket Cα atoms and reported
0.029 Å pocket and 0.233 Å ligand RMSD. These paired controls reuse one
source, chemical hypothesis and physical model.

## Neutron recovery and measured pKa controls

Use the registered repair implementation with the optional PROPKA and MD
dependencies. Add `--network` and the [isolated PDB2PQR worker](../docs/validation.md)
to evaluate the allowed hydroxyl rotations as proposals. The calculation
does not publish an edited structure or choose the better orientation.

```bash
OPENMM_CPU_THREADS=1 python benchmarks/protonation.py --root "$CADD_STRUCTURE_FIXTURES" \
    --seeds 1 2 3 --network --output /tmp/hydrogen-recovery.json
```

The benchmark masks all H and D atom rows and associated anisotropic
observations, including solvent H/D. It checks that every heavy site
survives unchanged, including every solvent oxygen. It uses charged
termini. Both ring nitrogens of all four 3A1R histidines have deposited
deuterium, so the control locks those four HIP assignments. This tests
placement conditional on an assignment. It cannot establish the charge
or tautomer in another environment. Within one matched H/D pair, the
metric weights squared errors by deposited fractional occupancy. Each
chemical position contributes once. The angle is between the observed
and proposed donor-to-hydrogen directions. Distances are in the original
frame. Only uniquely identified amide, imidazole and Ser, Thr and Tyr OH
positions are scored. Missing sites and exclusions stay in the report.

| Entry and class | Compared positions per seed | RMSD in Å | RMS angular error |
| --- | ---: | ---: | ---: |
| 3A1R backbone | 119 | 0.096–0.098 | 5.1–5.3° |
| 3A1R histidine | 8 | 0.066–0.075 | 2.8–3.4° |
| 3A1R hydroxyl | 27 | 0.876–1.081 | 61.7–77.5° |
| 4FC1 backbone | 40 | 0.085–0.088 | 4.8–5.0° |
| 4FC1 hydroxyl | 10 | 1.019–1.434 | 67.9–103.8° |

PDB2PQR 3.8.0 proposed 31 RNase A and ten crambin rotations per seed.
The paired comparison covers all proposals with observed references.
For RNase A, 34 of 81 directional errors decreased. For crambin, 16
of 30 decreased. The respective RMS angular errors after rotation were
75.2–75.4° and 79.5–79.6°. The seeds reuse the same observations. The
six experiments took about 68 seconds together on CPU. Both whole-file
proposals lost link information, and the engine warned that DOD was
unrecognized. Solvent hydrogen positions were unavailable in the masked
structures. Keep these restrictions visible when interpreting the mixed
results. Do not apply all rotations automatically.

The RNase A comparison uses [Quirk and Raines, 1999, Table 1](https://raineslab.com/sites/default/files/labs/raines/pdfs/Quirk1999.pdf#page=4),
wild type with zero 3′-UMP. The [solution NMR study](https://pubmed.ncbi.nlm.nih.gov/10049337/)
used D₂O, 25 °C, 0.20 M NaCl and 3.5 mM enzyme. The first microscopic pKa
in each pair conditions on the other histidine being protonated. The
second conditions on it being unprotonated. The script keeps the reported
fit uncertainties and signed differences for each individual observation.

| Residue | PROPKA 3.5.1 on 3A1R | NMR comparison |
| --- | ---: | --- |
| His12 | 3.85 | 5.74 and 6.12 |
| His119 | 6.41 | 5.94 and 6.32 |
| His105 | 7.08 | 6.78 |
| His48 | 5.84 | No fitted reference in this table |

PROPKA reported a Tyr73/Tyr115 network but did not identify the coupled
His12/His119 pair. A single structure-based value cannot resolve the two
microscopic constants. The preparation context differs from solution,
and no isotope correction was made. The comparison supplies no automatic
assignment rule or pooled accuracy estimate.

## ABFE endpoint construction

Run [endpoints.py](endpoints.py) in a separate CPU worker with CADDForge
FEP and MD. This control uses the OpenFE 1.12 setup interface directly.
Recheck that interface and the force fields before testing another release.

```bash
OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python benchmarks/endpoints.py --root "$CADD_STRUCTURE_FIXTURES" --work /tmp/abfe-1rob
```

The worker receives the portable recipe from `structure/handoff` and
constructs an ABFE transformation with `fix_protein_pdb: false` and
`run_quickrun: false`. A fresh interpreter reads that job's own JSON,
checks both endpoint compositions, and builds the OpenMM systems for
the complex and solvent legs. Use this benchmark only with trusted
software and output generated in the same run. The Structure plugin
never deserializes an uploaded GUFE object.

The control used CADDForge FEP 0.11.0 and MD 0.15.0, OpenFE and GUFE
1.12.0, OpenMM 8.4.0, OpenMMTools 0.27.1, OpenMMForceFields 0.15.1,
RDKit 2025.09.6, OpenFF Toolkit 0.18.0, Interchange 0.5.2 and AmberTools
24.8 for AM1-BCC. The physical setup selected OpenFF 2.2.1 for C2P.
The FEP input reader used two standard Amber14 XML files. The actual
protocol selected five XML files from the Amber force-field ports.
Both receptor template maps agreed. The JSON report records both lists
and explicit package versions. These tests used isolated dependencies,
without a complete distribution lock or an engine-generated Conda inventory.

| Observation | Complex | Solvent |
| --- | ---: | ---: |
| Reviewed receptor atoms | 2,159 | 0 |
| Experimental waters included in the receptor | 101 | 0 |
| Ligand atoms | 35 | 35 |
| Added waters | 9,982 | 583 |
| Added Na / Cl ions | 27 / 31 | 2 / 2 |
| System particles | 32,198 | 1,788 |
| Maximum change to ligand partial charge, e | 0 | 0 |

Both serialized endpoints preserved the same 2,078 receptor bonds and
all reviewed receptor identity and template assignments. The six integral
ring bonds reported by the OpenFF reader were equivalent under the original
RDKit aromaticity convention. The script checks this on a copy. Maximum
coordinate change from the corresponding loaded components during physical
setup was below 10⁻¹³ Å. Both solvated systems were neutral within 10⁻¹² e.
An earlier setup using a different preparation environment retained all
101 experimental waters and added 9,986 bulk waters. Newly added solvent
counts are observations for each run, separate from exact retention gates.

The fresh run took about 256 seconds on CPU with other work active.
It stopped before equilibration, selection of restraints, construction
of alchemical sampling states or free-energy estimation. Endpoint
compatibility gives no estimate of affinity or sampling quality.

The repeated construction from the shared Plain MD parent took 330
seconds, with the same particle counts, template assignments, water
inventory and ligand charge checks.

## RBFE network transport

Run [the paired control](rbfe_control.py) in the appropriate FEP workers.
Use a new directory for each run and trusted, locally generated inputs.
The two planners have different runtime requirements. The second command
uses the exact FEP derivative created by the first.

```bash
# In the SepTop worker
python benchmarks/rbfe_control.py --protocol septop --work /tmp/structure-septop
parent=/tmp/structure-septop/derivative/prepared.zip
sha256sum "$parent"

# In the Hybrid worker, supply the recorded SHA-256 after transfer
python benchmarks/rbfe_control.py --protocol hybrid --work /tmp/structure-hybrid \
    --derivative "$parent" "$recorded_sha256"
```

The synthetic tripeptide has one selected water, propanol as the reference
and a matched butanol pose. The shared C–C–C–O atoms differ by 0.0034 Å RMSD.
The poses test transport in a common frame. They provide no evidence for a
bound pose or binding affinity. The script runs the native planner, pins
its returned network and the first handoff report, and repeats the review
before preparing the edge. In the Hybrid case it calls the engine's
preparation function directly. Submitting the approved Hybrid run
configuration would also start sampling.

A fresh Python process reopens each transformation, checks endpoint labels
and components, atom indices, ligand graphs, chirality, coordinates and
partial charges, then rechecks the receptor against the original projection
and the force fields in the transformation. It checks the reviewed atom
mapping and charge agreement between the two legs when present.

The SepTop control with FEP 0.11.0, OpenFE and GUFE 1.12.0, OpenMM 8.4.0
and RDKit 2025.09.6 took 361 seconds on a shared CPU worker. Both endpoints
retained the same 36 receptor sites, 34 bonds and water C:1 oxygen at
zero-based index 33. The 12 and 15 ligand sites retained their checked
poses and had finite, nonzero charge distributions with neutral totals.
The control ends at serialized transformations. It does not build a
solvated RBFE system or estimate a free energy.

### Charge conformer control

To isolate the choice of conformer used for AM1-BCC, run all three commands
in the **same worker**, using the same archive and digest from the previous
section. The first two runs retain their native defaults. Only the third
run requests a generated charge conformer through Hybrid's
`partial_charge_settings.number_of_conformers`. No command starts sampling.

```bash
python benchmarks/rbfe_control.py --protocol septop --work /tmp/paired-septop \
    --derivative "$parent" "$recorded_sha256"
python benchmarks/rbfe_control.py --protocol hybrid --work /tmp/paired-hybrid \
    --derivative "$parent" "$recorded_sha256"
python benchmarks/rbfe_control.py --protocol hybrid --work /tmp/paired-generated \
    --hybrid-generate-conformer --derivative "$parent" "$recorded_sha256"
```

Read `charge_assignment` in each `report.json`. SepTop generates charges
before it builds the protocol, so protocol defaults in the transformation
alone cannot identify the charge conformer. Hybrid's two serialized legs
are checked against the effective charge settings and against each other.
The `ligands` records map SepTop titles (`name`) to Hybrid labels
(`pose_id`). Compare `partial_charges_e` using these labels and the original
SDF atom order.

The paired runs used FEP 0.11.0, OpenFE 1.13.0, GUFE 1.13.2, RDKit
2025.09.6, OpenMM 8.4.0 and AmberTools 24.8. All preserved the same
36 receptor sites, 34 bonds and oxygen index 33 for water C:1. The
original SDFs, receptor, states and links were byte-identical. Hybrid
preserved the reviewed 11-atom correspondence in both legs.

The table gives the largest absolute per-atom charge difference from SepTop.

| Charge conformer | Propanol | Butanol |
| --- | ---: | ---: |
| Hybrid, input conformer | 0.003417 e | 0 e |
| Hybrid, one generated conformer | 0 e | 0 e |

All charge totals were neutral to within 10⁻⁶ e. The difference in
propanol was reproducible with both protocols in the same environment.
This control shows why the conformer policy belongs in the comparison.
It supplies no evidence that either policy predicts better free energies.

## Plain MD startup

Use the [compatible MD environment](../docs/preparation.md#plain-md-and-solvent-addition)
with MDTraj for reading XTC. The script defaults to 500 steps for a short
test. The three-seed command above requests 5,000 steps of 2 fs per seed,
10 ps per replica with a frame every 50 steps. Each run independently
solvates and minimizes the same checked input. It uses MD 0.15.0,
OpenMM 8.6.1.dev-b399af4, OpenMMForceFields 0.15.1, ff14SB, TIP3P,
OpenFF 2.2.1 for the ligand, 1 nm padding and cutoff, 0.15 M added salt,
300 K and a 1 bar isotropic barostat. Python-side ion selection and
the simulation receive the recorded seed.

On interruption, first confirm that the original runner has stopped.
To finish a panel with the same ordered seeds and sample length, use

```bash
python benchmarks/resume_dynamics.py --work /tmp/1rob-md \
    --expected-sha256 "$parent_sha" --seeds 41 83 127 --steps 5000
```

This requires the original `report.json` and its complete inputs.
[The restart check](resume_dynamics.py) rereads all recorded runs before
executing a missing seed. An interrupted seed starts over from the
checked prepared input in a new attempt directory. Files from the first
attempt stay available. No trajectory segments are joined. An explicitly
failed run in the report requires investigation and a separate panel.

The independent reread checks seed, sampling interval, segment boundaries,
artifact digests, frame counts, box volume and thermodynamic timestamps.
It repeats the post-solvation identity check on every reviewed atom.
These short simulations use orthorhombic boxes. For each frame the
analysis chooses the nearest periodic images relative to the prepared
input, fits its 124 Cα atoms once, then measures the 21 mapped ligand
heavy atoms without a separate ligand fit. To distinguish oxygen identity
from site occupancy, it transforms the reference site A:130 back into
the current box and records both the original oxygen distance and the
nearest distance over all water oxygens, using minimum images. A:130
was 14.59 Å from the ligand in this model. The original and nearest
indices can diverge, as checked by a synthetic exchange control.

### Three replicas from the same prepared archive

The independent audit recovered all 300 saved frames from three completed
10 ps runs. The [audit](audit_dynamics.py) also verified that Docking
and ABFE used the same canonical parent. Each MD system retained all
101 experimental waters and added 14,607 waters, 40 Na and 44 Cl ions.
All 46,099 particles were present in each trajectory. The original A:130
oxygen at zero-based system index 1900 was the nearest water oxygen to
the fitted reference site in all 100 frames in each run.

| Seed | Final Cα RMSD, Å | Final ligand RMSD, Å | Final / maximum A:130 displacement, Å | Last 1 ps mean temperature, K | Last 1 ps mean density, g/mL | Elapsed, s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 41 | 0.708 | 0.851 | 0.903 / 2.214 | 300.07 | 1.0068 | 3,390 |
| 83 | 0.783 | 1.189 | 0.485 / 1.692 | 299.00 | 1.0071 | 4,727 |
| 127 | 0.747 | 0.911 | 0.733 / 2.066 | 299.76 | 1.0079 | 5,208 |

The first seed 83 process was interrupted at 2,150 steps. Its partial
trajectory contributed no frames to this table. The recorded retry used
the same input and seed and started from step zero. Elapsed time includes
system setup and varies with other activity on the worker.

For A:130, the initial annotation listed seven candidate protein polar
atoms. The table counts frames with at least one of the listed atoms
of a residue within 2.3–3.5 Å of the original oxygen, including both
limits. The analysis uses minimum images and counts a residue only once
per frame. These are distance observations. The contact criterion
does not evaluate hydrogen orientation, and frames are correlated.

| Candidate protein atoms | Seed 41 | Seed 83 | Seed 127 |
| --- | ---: | ---: | ---: |
| Ser23 O | 91 | 100 | 78 |
| Cys26 N | 8 | 71 | 12 |
| Asn27 N, OD1, ND2 | 89 | 90 | 98 |
| Tyr97 O | 98 | 97 | 99 |
| Thr99 OG1 | 98 | 63 | 93 |

Keep the prepared archive for paired tests. In two independent preparation
runs with the same repair seed, all 1,073 selected source coordinates and
14 added ligand hydrogens matched. Of 905 generated protein hydrogens,
453 differed, by at most 0.037 Å. All 202 generated water hydrogens
differed, by at most 0.115 Å. The corresponding solvent boxes differed
by 0.004 Å in edge length and six newly added waters. This sensitivity
is why the three-replica control pins a single reviewed derivative.

The startup temperature is transient. These traces cannot establish
equilibration, long-term MD stability, water residence time, the free
energy of hydration or the biological validity of this microstate.

## GRAND and Inducia reader control

Use the [static reader control](grand_control.py) in an isolated MD worker
with [GRAND](https://github.com/essex-lab/grand) and its dependencies.
Supply the SHA-256 recorded at publication of the hydrated MD revision.
The same command also accepts `derive/prepared.zip` from the synthetic
GaMD control below with its own digest.

```bash
python benchmarks/grand_control.py \
  --derivative /tmp/1rob-md/derivative/prepared.zip "$md_derivative_sha256" \
  --work /tmp/1rob-grand
```

The control replays MD's PDB normalization and identity export, cross-checks
the v2 trajectory topology against the freshly built OpenMM system, and
follows the declared ligand mapping and water identities after reordering.
It tests the Inducia heavy-atom reader and covalent-link protection on
the corresponding receptor. Pocket membership, active or ghost status,
and experimental or modelled origin are independent properties.

These builds used MD 0.15.0, OpenMM 8.4.0, OpenMMForceFields 0.15.1,
RDKit 2025.09.6, AmberTools 24.8 and the `essexlab` GRAND 1.1.1 package
(module version 1.1.0). Each had 1 nm padding and 10 inactive waters.

| Check | 1ROB | Synthetic peptide |
| --- | ---: | ---: |
| Build and audit time on this CPU (s) | 590.48 | 82.94 |
| System particles | 46,129 | 1,819 |
| Reviewed atoms / bonds traced | 2,194 / 2,114 | 45 / 42 |
| Inducia protein heavy atoms / protected disulfide endpoints | 951 / 8 | 16 / 0 |
| Added water molecules / ions | 14,607 / 84 | 580 / 4 |
| Test sphere radius (Å) | 6 | 11 |
| Reviewed waters inside / outside | 5 / 96 | 1 / 0 |
| Added waters inside / outside | 0 / 14,607 | 149 / 431 |

1ROB used the same archive as the three-replica MD control. The largest
coordinate difference was 0.0005 Å at PDB precision. A:130 was exported
as B:5 and its oxygen moved from index 1900 to 1865. On the peptide,
C:1 moved from 42 to 33. All indices here are zero-based. The larger
peptide test sphere includes its single distant water.

On an independent copy only, the control placed the oxygen of a pool
molecule at the position of a reviewed oxygen and swapped active status.
For 1ROB, pool residue 14917 entered the pocket and A:174 became inactive.
The pocket water count and occupied oxygen position were unchanged.
The identity audit detected the exchange. This exercises the selector
without GCMC sampling, water deletion from the source, or a claim of
hydrated OpenBPMD compatibility.

## GaMD input and restart control

Use MD, ParmEd, RDKit, AmberTools and OpenMM with the
[checked GaMD inputs](../docs/preparation.md#gamd-parameters-and-structural-waters).
The [control](gamd_control.py) uses an artificial tripeptide, ethanol and
one selected water. Give the script a new work directory. By default it
stops after building and reopening the system. Add `--simulate` on the
first invocation for the CPU pilot and one short replica. This can take
many hours. Add `--resume` with `--simulate` only on your own interrupted
run in the same directory, with the same software and hardware.

```bash
python benchmarks/gamd_control.py --work /tmp/structure-gamd-check
# Use the reported SHA-256 of handoff/handoff.json.
python benchmarks/gamd_control.py --work /tmp/structure-gamd-cpu \
  --inputs-from /tmp/structure-gamd-check "$handoff_sha256" --simulate
```

`--inputs-from` verifies the supplied digest, copies only the bound
inputs, reopens the MD archive and compares the model, frame, states,
links, ligand and map. It starts an independent job. It never transfers
an old registry, successful result, trajectory or checkpoint. A direct
`--simulate` without `--inputs-from` builds a new input first.
If a local interruption leaves Core uncertain whether the job is
running, confirm the worker has stopped before proceeding. Do not
edit the execution state. Use the verified inputs in a fresh directory
when no valid restart is available. Count only complete runs.

Native submission can write a fresh job name, working directory and
resume flag before Core confirms that a job can resume. Immediately
before each `--resume` submission, the control preserves the original
parent `metadata.json`, any existing `config.json` and their SHA-256
checksums together under `before-resume-<id>/` in the work directory.
These copies provide an audit trail. They do not authorize a restart.
Leave the native job records and checkpoint journal under Core and MD
control.

To check the restart path, keep the original job running. In a second
terminal use [the audit](audit_gamd.py) with `--capture`. Once the worker
is running, add `--wait-seconds` to wait for a production checkpoint.
Without this option the audit checks immediately. It must see an
intermediate checkpoint before trajectory compaction. At this fixture's
settings the usable prefix ends at steps 20,500 through 24,500, in
increments of 500. The script copies and verifies a committed prefix in
`restart-input`. Wait until the original job completes, run the ordinary
audit, then use `--restart` once on the same worker to replay that prefix
in a new `restart` directory. Never load untrusted OpenMM checkpoints.

For this CPU protocol, the audit reads OpenMM's `Threads` setting from
the pilot calibration and the completed replica separately. The native
worker can override the shell's thread limit. The replay uses the
recorded counts and checks the available CPUs before creating `restart`.
The calibration, frozen boost parameters and committed coordinates and
bias rows must survive exactly. The audit reports any differences after
the checkpoint separately.

Overnight runs can span different OpenMM creation dates. Each stage
must pass its own SHA-256 checks. The [GaMD file comparison](../docs/preparation.md#gamd-parameters-and-structural-waters)
then permits only the writer date to change in the generated topology
PDB. With an older inventory lacking the original date, the pilot must
first match the handoff byte for byte before its date can be used to
check the replica and restart.

```bash
python benchmarks/audit_gamd.py --work /tmp/structure-gamd-cpu --capture --wait-seconds 43200
# After the original command has completed
python benchmarks/audit_gamd.py --work /tmp/structure-gamd-cpu
python benchmarks/audit_gamd.py --work /tmp/structure-gamd-cpu --restart
```

With released MD 0.16.0, OpenMM 8.6.1 and the AmberTools 24.8 CPU
executables, the integrated input checks passed on both synthetic systems.
The complex mapped 45 sites and 42 bonds. The apo system mapped 36 sites
from the receptor projection. Both preserved water `C:1` and reopened the
reviewed parameters. These checks exercise input construction and reuse.
The earlier dynamics control uses its original worker versions.

The original input control used MD 0.15.0 and seed 41. All 45 reviewed sites and
42 bonds survived ff19SB, GAFF2 with AM1-BCC and OPC parameterization.
The original water had oxygen index 42 and extra point 45. There were
1,026 fresh waters, four salt pairs and 4,158 particles. The native
supplied-parameter route reproduced the physical system, all five MD
file hashes and the complete correspondence with no external commands.
Moving the files preserved the input. Swapping two atom assignments
failed the MD read even when opening the file directly.

On the same MD 0.15.0 CPU worker with OpenMM 8.6.1, an independent
run from the verified complex inputs passed the 1.5 ns volume screen.
The three 0.5 ns block means were 31.53443, 31.51406 and 31.47794 nm³.
The 10 ps replica reported 100 frames. A restart from step 20,500
recovered the first ten frames and corresponding bias rows exactly.
The remaining 90 frames used the same fixed parameters and reporting
clock. The first difference in the archived coordinates of the 45
reviewed sites appeared at frame 15. The largest minimum-image
difference reached 0.556 nm at frame 100. Water `C:1` and its OPC
extra point passed the geometry checks in all frames of both archives.

**Sampling remains unqualified.** Both runs reported
`unstable_calibration_total` and `unstable_calibration_dihedral` on the
replica. The parent reported `diagnostics_only`. The control includes
replica warnings in `completion.json`. For earlier runs, check the
production flags in the audit directly. This experiment checked
restart integrity and water correspondence. It cannot establish
equilibration, binding or bitwise reproducibility after the checkpoint.

On MD development snapshot `4a785f5`, a separate apo 1CRN control with
deposited coordinates and charged termini preserved 642 reviewed sites,
652 mapped bonds and three disulfides. The input had no experimental
waters. With 1 nm padding, 0.9 nm cutoff, 0.8 nm switching, 0.15 M salt
and seed 41, the 14,104-particle system included 3,359 OPC waters and
13 salt pairs. The checked build, parameter import and independent
native build had the same physical fingerprint.

The same development snapshot failed the 1ROB complex handoff before
Amber parameterization. GaMD's view of the minimization configuration
omits `terminal_oxt`, which the complex reader accesses. The later
component path also references `ligand_parameters_path`. Structure
reports the incompatible reader without injecting values into MD.
The 0.15.0 disulfide issue independently rules out the automatic
1ROB GaMD build on that worker. These checks do not establish
sampling quality on experimental complexes.

The synthetic OpenBPMD control used a separate dry revision, with an
explicit exclusion of C:1 recorded only on that branch. The native
preprocessing test verifies all nine mapped ligand atoms, 33 protein
atoms, the final reference frame and output hashes after one TIP3P
solvation. The hydrated source triggers a review stop. No metadynamics
or pose-stability score was evaluated.

## Limits of the pilot

A working input reader or a short minimization does not establish binding
accuracy, state populations, hydration thermodynamics, MD stability or
free-energy accuracy. Establish independent reference sets and thresholds
before comparing candidate algorithms. Preserve subgroup failures and
manual interventions. A future evaluation should include chemically
broader reconstruction matches, independent neutron and solution pKa
evidence, curated water-network annotations,
matched docking controls, replicated explicit-solvent equilibration,
additional FEP edges and independently benchmarked free energies. Keep commercial preparation outputs as
comparators only where licensing permits use.
