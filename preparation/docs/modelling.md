# Modelling alternatives

`structure/model` creates new hypotheses. The original file and selected
template are outputs in their own right. A successful job publishes a table
of alternatives, a modelling report, and a separate mmCIF and source record
for every surviving candidate. It never patches a prepared package.

## Worker setup

The base Structure installation reads the results. Only the modelling job
needs [ProMod3](https://openstructure.org/promod3/3.7.0/) and OpenStructure.
Use a compatible, isolated engine installation with an absolute path to its
Python interpreter. The test worker used Debian 13 packages `python3-promod3`
and `promod3-data` 3.4.2+ds-1 and `python3-ost` and `openstructure` 2.9.3-2
under Python 3.13. The submitting installation ran Python 3.11. Other builds
may expose different APIs and data layouts.

```bash
export CADD_STRUCTURE_PROMOD3_PYTHON=/path/to/engine/bin/python
export OST_COMPOUNDS_CHEMLIB=/path/to/compounds.chemlib
export PROMOD3_SHARED_DATA_PATH=/path/to/share/promod3
```

Set these trusted paths on each execution host. The Python process uses
`-I`. The test used an OpenStructure compound library built with
`chemdict_tool` from the package's reference coordinates for the 20 standard
amino acids and water. Use an installed CCD-derived library with these
components. The worker reads local fragment, structure, torsion, scoring and
side-chain data. It records checksums of the reference files, link
parameters, worker code and input projection. No engine, database or
dictionary is shipped with Structure. Review their separate software and
data notices before packaging an environment. The [ProMod3 licence](https://openstructure.org/promod3/3.7.0/license/)
covers the engine.

## Choose an inspected task in Workbench

First inspect the exact deposited selection. Open **Model from this template**
and continue to **Modelling task**. The editor uses the worker's projection
and sequence checks. Where a local view is available, click an anchor
or incomplete residue to inspect its measured atoms and neighbours in Mol*.
A loop row shows its two observed anchors, the omitted positions in label
numbering and the declared sequence. Distance to a selected ligand is
measured from the observed anchors. It cannot locate the absent residues.

**Use loop** selects one gap. **Model missing side chains** selects the
listed incomplete residues on that chain together. Review every site
before submitting. Use **Clear selection** to remove the selected request.
An existing homology study, other request or attached guide must be reviewed
before replacing it. **Direct configuration and homology alignment** keeps
all original inputs available. A complete eligible chain also displays
its observed template sequence for checking an alignment.

Start another inspection if the source, selection or attachments have
changed. A reconstruction preview must be repeated without added atoms
before using observed sites as modelling inputs. The worker reruns the
checks on the actual files at execution. Each **Inspect candidate** action
uses the matched coordinates and source receipt. A failed search can
return no candidate. Retain the source job and review the reported reason.

See the [paired side-chain controls](../benchmarks/README.md#withheld-side-chain-controls)
for same-frame comparisons with PDBFixer on explicitly masked observations.

## Choosing a task

Start from **Structure preparation → Inspect Structure**. Resolve the assembly and
alternative locations first. Use **Model from this template**, choose the
chain identified in inspection, and specify exactly one of the following
three requests. This version operates on deposited coordinates. Other chains
and selected components stay in the environment used to check local repairs.
An observed backbone missing N, CA, C or O, zero occupancy in the projected
heavy atoms, ambiguous omissions and unsupported polymer chemistry require
review.

**One internal loop.** Supply both flanking residue instance IDs and confirm
the exact missing sequence in one-letter notation. For example, after
staging the [pinned panel](../benchmarks/README.md), the 1HCK control uses

```yaml
input_path: /path/to/fixtures/1hck.cif.gz
expected_sha256: 901ecbcd2573c3e481007d7c508cc81e18269e730d4ac03e8299a7ae8e2a62ab
selection:
  assembly: deposited
  alternatives: {"A:131": A}
chain: A
loop:
  left: "A:36"
  right: "A:41"
  sequence: LDTE
seed: 1
max_candidates: 4
cluster_radius_angstrom: 0.5
```

Save the plan as `loop.yaml` and run `caddforge run structure model -c loop.yaml`.
The Gln131 alternative is a fixture choice. An author-number jump alone
cannot establish an insertion. The projected alignment retains other declared
gaps and the worker can add coordinates only for the named segment. The
original file retains all alternative sites. In the proposed model, declared
author numbers have priority, followed by scheme PDB numbers. A generated
number is marked provisional. Other unresolved segments remain visible.

**Missing side chains.** Set `sidechains: ["A:7"]` for a residue such as
Ile7 in the side-chain corruption control. The engine may add a whole missing
side chain beyond CA or CB. Partially observed distal groups need a different
repair. Use the standard preparation workflow for ordinary missing atoms.
The transfer rejects predictions that depend on moving the observed stem.

**Single-template homology.** Provide an explicit target name, target
sequence and aligned template sequence. See the [generated tripeptide
example](../examples/model.yaml). An ungapped correspondence or one internal
target insertion is supported. Target deletions, terminal extensions,
multi-template inference and automatic realignment are unavailable.
The result is a new protein chain. Source chemistry, ligand poses, waters,
covalent links and confidence values are not transferred into a different
sequence. The original template and its environment are retained separately.
For a fetched prediction used as the template, provide its `source_record`,
`prediction_metadata_path` and any `pae_path`. These are verified and
archived separately from a loop guide. Confidence values belong to the
original template residues.

## Prediction-guided loop study

Use [the offline example](../examples/guided.yaml) for one explicit experiment
on a deposited internal omission. A separate `structure/fetch` stage supplies
a single [AlphaFold DB](https://alphafold.ebi.ac.uk/) monomer, its source
record, original API response and directional predicted aligned error (PAE)
matrix. All four ports and `guide` settings are required together. This
route bypasses the fragment databases. Run a separate library job on the
same input for comparison.

1. Read the sequence in the inspected template. `first_label_seq` is the
   one-based guide `label_seq_id` of the first target alignment column. The
   target spans the first to last observed residues and includes all
   declared internal gaps, including any outside the requested interval.
   Every column must match. No inferred offsets, substitutions or indels are
   accepted. Supply a reason for using this donor with the given construct,
   experimental environment, confidence and possible training overlap.
2. Select `flank_length` consecutive observed residues on **each** side
   (default two). One Gemmi rigid transformation fits N, CA and C on both
   flanks together. Occupancy-zero, missing or reconstructed fit sites
   cannot anchor an insertion. Inspect each flank residual and the full
   transformation. The source pLDDT table and local PAE submatrix retain
   the original prediction order and both directions.
3. ProMod3 receives N, CA, C and O from that fit for the gap and one stem
   on either side. It attempts cyclic coordinate descent for this single
   seed and repacks side chains. Both donor stems are discarded. The
   ordinary peptide, stereochemical and environment checks below apply.
   A failed closure or rejected result does not trigger another engine,
   relaxed cutoffs, removal of waters or replacement of anchors.
4. Inspect `plan.guide` and the trial's `guide_displacement`. Displacement
   compares only the inserted backbone with the fitted seed, without
   additional alignment. The model carries the guide's origin, version,
   source notices and hashes. Its new residues have no assigned prediction
   confidence, occupancy or B factors. Inspect local geometry independently
   before reuse. The example requests all four [CCTBX assessments](validation.md#protein-geometry).

To stage a paired study, install the isolated modelling and validation
workers, then [stage the pinned coordinate panel](../benchmarks/README.md).
The first command below explicitly permits public prediction downloads
for [hemoglobin α](https://alphafold.ebi.ac.uk/entry/P69905) and
[CDK2](https://alphafold.ebi.ac.uk/entry/P24941). Omit `--fetch-guides` for
offline runs. These AlphaFold DB monomers are provided by Google DeepMind
and EMBL-EBI. Keep their [source notices and attribution](acquisition.md#alphafold-db-predictions)
with derivatives. The [pinned inputs](../benchmarks/predictions.json)
identify coordinates, metadata and PAE separately. The CDK2 API reported
88.44 global pLDDT, the ModelCIF reported 88.46 and the mean over its 298
local scores was 88.46268. Only that exact discrepancy is acknowledged.

```bash
export CADD_STRUCTURE_GUIDE_CACHE="$CADD_STRUCTURE_FIXTURES/guide-cache"
python benchmarks/modelling.py --root "$CADD_STRUCTURE_FIXTURES" \
    --guide-cache "$CADD_STRUCTURE_GUIDE_CACHE" --fetch-guides --paired --geometry \
    --output /tmp/paired-guides.json
cp examples/guided.yaml "$CADD_STRUCTURE_FIXTURES/"
(cd "$CADD_STRUCTURE_FIXTURES" && caddforge run pipeline run -c guided.yaml)
```

Each arm keeps the masked or deposited template digest, settings, search
counts, elapsed time and rejection reasons. `--geometry` requires the
specified checks to run for each surviving proposal, each available
experimental reference and each predicted source. It includes the two
flanking anchors, native categories and unassessed residues. Missing loops
in the natural cases have no reference coordinates. Neither those gaps
nor abstentions are scored as successful recoveries.

## Search and checks

* The engine receives a protein-only projection with explicit alignment.
  Temporary parent names permit standard residue-state aliases. Terminal
  ACE and NME are recorded outside that projection and preserved during
  local modelling. ProMod3 never assigns the prepared protonation states.
* [Fragment search and cyclic coordinate descent](https://openstructure.org/promod3/3.7.0/modelling/loop_candidates/)
  use the two fixed stems. The input PDB entry, when known, and
  `exclude_entries` are removed from the donor pool. The worker allows up to
  5,000 closure iterations with a requested tolerance of 0.01 Å. It records
  the initial fitted stem RMSD and separately measures each end on N, CA and
  C in the template frame after closure. The tolerance is an engine setting,
  not a promised coordinate error.
* For diversity the worker clusters candidates by Cα RMSD in the existing
  frame. It visits each cluster before considering a second member. It
  considers compatibility with the observed carbonyl, the native ProMod3
  backbone clash term and then stem fit. It builds side chains on at most
  four times `max_candidates` proposals, keeping complete side chains fixed.
  There is no automatic gap extension, terminal modelling, disulfide creation
  or energy minimization. The worker transfers only the interior of the
  fragment into a copy of the parent.
* The complete model is checked for identity, contacts with retained
  components, severe overlaps, chirality and peptide continuity. Only the
  projected protein participates in the ring-piercing check. Components
  within 4 Å are listed for review. A metal contact needs separate chemistry
  review. No water or ion is moved to accommodate a fragment.
* New peptide links are checked against [OpenStructure link geometry](https://openstructure.org/docs/dev/mol/alg/stereochemistry/).
  The pilot rejects C–N distances or CA–C–N, O–C–N and C–N–CA angles beyond
  five reference standard deviations, a screening convention informed by
  [wwPDB geometry reports](https://www.wwpdb.org/validation/samples/1fcc/1fcc_validation.pdf).
  A twist beyond 30° from cis or trans, or an unsupported non-Pro cis bond,
  excludes a proposal. See the [MolProbity validation guide](https://molprobity.lbl.gov/help/).
  A separate conservative check rejects deviations greater than 30° from
  opposing CA and O directions about C–N. These are operational screening
  choices for this pilot. They do not establish deposited geometry quality,
  energetics, or physiological plausibility.

## Review and reuse

Inspect each proposal using **Results** and **Inspect candidate**. Workbench
opens the selected revision in a new job with both paths and a digest.
The shared Mol* viewer shows the template or any individual candidate.
Use the tables to compare donor fragments, rejection reasons, components
near generated atoms, new peptide dimensions and torsions.

A Core pipeline can scatter the ordered `sources` and `source_records`
columns into `structure/inspect` as in [the example](../examples/model.yaml).
Both inspection and preparation need `source_kind: modelled` and the
associated `source_record`. For preparation, select the exact candidate by
its SHA-256 or the corresponding inspection. Every accepted addition has
origin `modelled` without fabricated occupancy or B factor. Original site
IDs survive the boundary. The configuration, source record, donor, spatial
checks and mappings travel through ordinary package verification. Keep the
modelling job with its original template and any upstream evidence for a
rerun. A candidate's source record contains the template hash and selection,
not the entire experimental archive.

## Recovery and abstentions

After staging the public fixtures, run the optional benchmark from the
distribution directory with the worker paths set.

```bash
python benchmarks/modelling.py --root "$CADD_STRUCTURE_FIXTURES" --output /tmp/model-pilot.json
```

The benchmark removes actual atom rows and associated anisotropic records
before calling the worker. It checks immobility and identity of every
retained site, then measures unfitted error against the withheld atoms.
It reports name-based and chemically symmetric RMSD, backbone RMSD and
circular χ1 error separately. Symmetry matching allows paired carboxylate
oxygens and the two coupled ring swaps in Phe/Tyr where applicable. It is
limited to the chemistry in these controls. The benchmark does not
authorize swapping names on export. The named source entries are excluded
as fragment donors. Related sequences and training-set overlap remain
possible.

The initial worker trial gave the following results with seed 1. The RMSD
ranges include all published proposals and cover withheld heavy atoms only.
No native-coordinate fit or retrospective best-candidate choice was used.

| Entry | Region | Proposals | RMSD in Å |
| --- | --- | ---: | --- |
| 1CRN | Pro19 to Thr21 | 4 | 0.41–0.92 |
| 1CRN | Pro41 to Tyr44 | 4 | 0.77–0.87 |
| 1CRN | Ile7 beyond CB | 1 | 0.28 |
| 1ROB | Asp14 to Ser16 | 4 | 0.68–2.74 |
| 1FIN | Leu37 to Glu40 | 0 | No accepted recovery |
| 1HCK | Natural omission, 37–40 | 3 | Unknown |
| 1AQ1 | Natural omission, 36–43 | 3 | Unknown |
| 1B38 | Natural omission, 36–43 | 0 | Unknown |

The 1HCK proposals retained magnesium, ATP and 108 waters. The 1AQ1
proposals retained the second gap. In a separate extended 1B38 diagnostic,
all 128 closed fragments from that search had gross clashes with the
retained environment. A failure leaves the source intact. Alternative
conformations or a different physical state need an explicit follow-up
study. The benchmark is a small recovery and transport experiment. Estimate
accuracy on independent held-out families before using it to select methods.

### Paired prediction and fragment controls

One offline CPU run of the paired protocol above took 426 seconds for 20
arms including worker startup, all geometry checks and file verification.
Both searches saw the same template bytes at each site. The guide attempts
one seed. The library can screen up to 16 proposals and return four. The
two arms have different search budgets. Each reported RMSD uses the original
coordinate frame with no additional fit. Initial guide errors cover N, CA,
C and O. Recovery errors cover all new heavy atoms after side-chain building
and allow the symmetry operations above. Compare like columns only.

| Chain A mask | Fitted guide backbone, Å | Guided heavy atoms, Å | Library heavy atoms, Å |
| --- | ---: | --- | --- |
| [4HHB](https://www.rcsb.org/structure/4HHB) 17–21 | 0.351 | No closure | 1.90–5.48 (4) |
| 4HHB 42–46 | 0.314 | Peptide geometry and twist | No survivor |
| 4HHB 60–62 | 0.177 | No closure | No survivor |
| [2DN2](https://www.rcsb.org/structure/2DN2) 17–21 | 0.234 | 0.499 (1) | 1.10–1.55 (4) |
| 2DN2 42–46 | 0.242 | Peptide twist | 1.70–2.42 (4) |
| 2DN2 60–62 | 0.110 | No closure | 1.58–1.90 (4) |
| [1FIN](https://www.rcsb.org/structure/1FIN) 37–40 | 1.576 | Overlap, peptide geometry and twist | No survivor |

The matched hemoglobin entries share a guide. All 2DN2 windows had no
local outliers among the evaluated CCTBX checks. The guided 17–21 backbone
error increased from 0.234 to 0.349 Å after closure. Even the closest
fitted seed, 2DN2 60–62, failed closure. In 4HHB the deposited 16 and 21
and in 1FIN the deposited 37 and 40 were already Ramachandran outliers.
Run controls on the reference before attributing an outlier to a tool.

In the three natural CDK2 gaps, only [1AQ1](https://www.rcsb.org/structure/1AQ1)
36–43 produced a guided candidate. Its 32 inserted backbone atoms shifted
1.515 Å RMS from the fitted prediction. All 125 waters remained. The
other omission remained unresolved. The Glu42 Ramachandran outlier also
occurred in the donor. One of three library alternatives had a different
local Ramachandran outlier at position 40. [1HCK](https://www.rcsb.org/structure/1HCK)
did not close with the guide but returned three fragments.
[1B38](https://www.rcsb.org/structure/1B38) had no surviving candidate in
either arm. Search success, absence of outliers and high donor confidence
cannot establish the missing coordinates. These families may overlap the
training data. Keep this route opt-in and compare alternatives explicitly.
