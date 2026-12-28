# Preparing a reviewed structure

## Inspect the experimental context

Keep the original coordinate file. A PDB or mmCIF export alone cannot retain
all decisions needed for a second workflow. Read the
[acquisition guide](acquisition.md) for assembly downloads and attachments.

1. Run `structure/inspect` on the coordinates. It can show a preview before
   model, assembly and alternate choices have been resolved. Look at the
   selected and deposited inventories, the assembly operators, polymer
   boundaries, unresolved sequence positions and connections.
2. Select one model with `selection.model_number`. Choose a named assembly
   or `selection.assembly: deposited` for the asymmetric unit. Specify
   polymer chain **instances**. An empty chain list includes all chains.
3. Use stable residue IDs from the selected inspection to assign
   `selection.alternatives`, a `selection.reference_ligand` and any
   nonpolymer `selection.exclude` entries with individual reasons. Residues
   in symmetry copies have distinct IDs. Selecting polymer chains does
   not silently remove partners, metals or remote waters.
4. Run the inspection on that selection. Review alternate occupancy,
   completeness, steric conflicts and declared links together. The worker
   applies whole-residue alternatives plus shared sites. It cannot resolve
   a correlated disorder model from occupancy alone.
5. Open the preparation draft or save the settings. Quick and Interactive
   execute the same plan. Interactive requires the matching
   `inspection_path`. Source digests, assemblies, pH, experimental attachments, exposure and prediction options,
   tool versions and the inspection payload are checked before reuse.

### More than one residue identity at a polymer position

Some structures model different chemical identities at one position
(microheterogeneity). In **Revise selection**, the **Alternative residues**
group lists the identities together. Choose the identity and conformation
to retain, record the reason for excluding the other identities and click
**Set choice**. Reinspect before preparing the structure. **Clear choice**
restores the unresolved position in the draft. A second hypothesis can
start from the same input. No occupancy threshold selects the identity.

The CLI uses the same resolved fields. For example, if inspection identifies
two alternatives at A:21 with labels A and B, a plan retaining glycine
might contain

```yaml
selection:
  exclude:
    "A:21~Axp~ALA": "Compare the Gly population to the alternate Ala model"
  alternatives:
    "A:21~Axp~GLY": A
```

Use the exact instance IDs in `selection_choices.polymer_variants`.
The group is local to a single assembly instance. Exactly one identity
must remain in the selected chain. Structure requires distinct, explicit
alternate labels and checks that the chosen residue has a coherent
conformation. It cannot borrow atoms from another identity, remove a
protected metal, cut a covalent connection or drop a whole polymer
position. Conflicting numbering, shared unlabeled atoms and overlapping
labels require source review. Ordinary polymer residues stay protected.

### Revising the selection

On **Revise selection**, the chain, component and alternate-site controls
refer to the whole chosen assembly. You can reselect a chain or clear an
exclusion reason to return a component to the next inspection. The
occupancy range covers only atoms specific to that alternative. An
incomplete or ambiguous set cannot be selected. No occupancy value sets
the preferred conformation. Only the inspected sites have local previews.
Changing the model or assembly clears instance-specific selections and
review groups. Check chemistry files and cofactor IDs in the new frame.

If the inspected evidence, pH, predictor or exposure settings change,
Workbench identifies the changed fields and hides the preparation decisions
until the inspected settings are restored. Use a fresh inspection for a new
context. The worker checks content digests and settings again on submission.

### Review a finding in Workbench

Open **Findings** on the inspection or preparation draft. Filter by level
or search for an issue code, residue, affected atom ID or message. Choose
a linked ID to see the inspected site in the shared Mol* viewer. For an
atom finding you can focus on that atom, the whole residue or its local
environment. Check the alternate sites, occupancy, B factors and origin
in the atom table. **Review assignment** jumps to the matching state
control when one is available. Opening a site leaves its state unchanged.

Use **Find an inspected site** to look up a residue ID, a component name,
a segment, a label chain and sequence number such as P:32, or an exact atom
ID even if there is no reported issue. The site header shows author and
label identifiers separately, including assembly operator and segment
when supplied. The atom table keeps the source ID beside the persistent ID.
Open the atom
table to change the focus. Follow a neighbour link to inspect another
residue, or close the environment to return to the original control.

The worker lists the closest heavy-atom pair for each neighbour within
4 Å of the residue in the selected coordinates. This geometric list can
include covalent neighbours, zero-occupancy observations and mutually
exclusive alternatives. It neither assigns hydrogen bonds nor generates
extra crystal contacts. Changing the selection invalidates the preview.
Run inspection again before using it to inform a decision.

The job records the local environments separately from the inspection,
bound to the same model and review. A site can appear as plain text when
no environment was recorded. For large selections, narrow the inspection
to reduce the preview size. The worker limits each preview to 128 residues
and 3,000 sites, and skips indexing models over 32 MiB or selections with
more than 4,096 priority residues. If the full set exceeds this limit,
the index gives priority to findings, review groups, state assignments,
alternate conformers, modelled sites, components and ions. The inspection
findings remain available.

### Quick preparation example

The following example uses the synthetic coordinates and fully explicit
ethanol SDF under `examples`. Run it from that directory using
`caddforge run structure prepare -c prepare.yaml`.

```yaml
mode: quick
source_kind: modelled
input_path: peptide-ethanol.pdb
selection:
  reference_ligand: "B:1"
ligand_sdf: ethanol.sdf
sdf_mode: same_frame
hydrogen_placement: md
termini_policy: charged
complete_waters: true
```

### Preview chemical changes before choosing states

On **Revise selection**, attach the matching CCD or SDF and, if relevant,
cofactor files. Enable `reconstruct_missing_atoms` to see the PDBFixer
proposal. Resolve the selection and alternate conformations first. The
optional preview runs the same graph reconciliation, heavy-atom checks
and disulfide assignment as preparation. With a selected reference ligand,
provide its chemical evidence when requesting any of those changes.
The original file and the unedited inventory remain available.

Open **Reviewed chemistry** to check the ligand and cofactor states, charge,
bond orders, zero-based SDF indices and mapped sites. Open a mapped atom in
Mol* to check its environment. The rebuilt-atom table lists the actual sites
and positions proposed by the worker. Review them against experimental
evidence where available. Run the pKa prediction on this revision when
you intend to use it for state assignment.

**Prepare selected model** carries the checked files and settings into the
draft. For a pipeline, bind the same inputs to both stages, plus the
`inspection` port in preparation. A reviewed reconstruction is replayed
from the recorded positions and rechecked against the source. PDBFixer
does not run a second search. Changing a reviewed graph, reconstruction,
seed for that reconstruction, selection, or relevant input file requires
a fresh inspection. Preparation independently checks the pKa input,
predictions and coupled groups against the preview. The final package
retains the inspection for verification on another worker.

An ordinary inspection without a chemistry preview still accepts a first
ligand authority at preparation time if no reviewed pKa evidence changes.
For Interactive reconstruction, request the preview first. Quick mode
can run the same operations directly without an inspection.

The reconstruction check combines the 1.7 Å minimum cross-residue
separation with the validator's gross heavy-atom overlap screen.
A rejected proposal leaves no partial additions. Review the offending
pair and environment before trying a separate
[side-chain model](modelling.md#choose-an-inspected-task-in-workbench).
Even a geometrically acceptable placement may have a large
[withheld-site error](../benchmarks/README.md#withheld-side-chain-controls).

## Chemistry and coordinates

**Atom identity.** IDs are scoped by the original file hash and model.
Deposited serials, both naming systems, insertion codes, altlocs,
occupancies and B factors stay linked to the original observations.
An assembly operator creates a distinct instance. Generated atoms carry
their own ID and origin. The canonical coordinates remain in ångströms.
The native model and mmCIF carry the full precision available to the
workflow. Legacy projections are checked at PDB precision. Read the
projection mapping instead of relying on atom order or serial equality.

**Reading a prepared mmCIF.** The active coordinates live in
`_atom_site`. Join its `id` to `_caddforge_site.id` to recover the
persistent atom and residue IDs, atom origin and assembly operator.
In new exports, `_caddforge_input` gives the exact input SHA-256, kind,
format, selected model, assembly and, for mmCIF, the input block.
For a compressed file the digest covers the original compressed bytes.

For an mmCIF input, join `_caddforge_site.input_row` to
`_caddforge_input_site.row`. This one-based row number refers to the
complete input `_atom_site` loop before selection. The input table stores
each retained observation once, even when multiple assembly instances
refer to it. It keeps original coordinates **before** assembly transforms,
author and label IDs, alternative and insertion markers, occupancies,
B factors and charge fields when supplied. An absent column, the unknown
marker `?`, the inapplicable marker `.` and quoted literals remain distinct.
These values describe the immediate input. A predicted or modelled source
does not constitute independent experimental evidence.

For PDB inputs, use `input_atom_id` with the model number to find the
original serial. There is no input mmCIF row. Atoms created during this
preparation have neither a source serial nor a source row. See the plan
and model history for their provenance. The archive keeps the complete
input, including unselected alternatives. Validation regenerates the
index from that file whenever the final step records
`coordinate_index_version: 1`. Earlier archives can be read without it.

Polymers and waters with a repeated PDB author chain after `TER` have
distinct instance labels. A link with an ambiguous author address needs review.
The model records a supplied PDB segment ID on the residue. Inspect
the Components table or `_caddforge_site.segment_id` in the prepared
mmCIF. An input `_atom_site.pdbx_PDB_segment_id` is also accepted.
The ID follows all assembly copies and additions to that residue.
Different segment IDs within a single residue address require explicit
chain boundaries or unambiguous mmCIF labels. A segment change alone
does not establish a chain break. The PDB projection is unavailable
if a segment identifier cannot fit in columns 73–76.

**Ligands.** Set `ccd_path` to the matching component CIF or supply an
authoritative `ligand_sdf`. Use `sdf_mode: template` for a template and
`same_frame` for an explicit 3D molecule already in the coordinate frame.
For a nontrivial permutation use `ligand_atom_map` with source atom IDs
and zero-based SDF indices. The SDF path uses MD's bounded binding and
stereochemistry checks. CCD parsing uses RDKit. Conflicting chemical
evidence requires review. `complete_ligand` permits additions of missing
ordinary ligand hydrogens only. An SDF can have hydrogen sites absent from
the complex. A complete complex is required for the minimization handoff.
Review formal charge, tautomers and possible covalent chemistry separately.
There is one reference ligand. Assign additional cofactor graphs separately.

**Cofactors.** Identify each retained organic cofactor by the instance
ID from inspection. The list of authoritative CCD or SDF files is a
separate Core input. Indices start at zero. Several instances can use the
same file. This excerpt binds a single NADH copy from the
[1I0Z transport control](../benchmarks/README.md#cofactor-controls).

```yaml
selection:
  assembly: deposited
  reference_ligand: "A:402"
ccd_path: OXM.cif
cofactor_paths: [NAI.cif]
cofactors:
  "A:401":
    ccd_index: 0
    complete_hydrogens: false
```

Supply `sdf_index` for an authoritative SDF, optionally together with
`ccd_index`. The per-instance `sdf_mode` and `atom_map` have the same
meaning as for the reference ligand. The default preserves the observed
atom inventory and reports extra SDF hydrogens. Set `complete_hydrogens`
only after reviewing the chemical state. Every assigned instance must
match its own observed pose, charge evidence and stereochemistry. The
cofactor adapter stops on metal-containing or covalently linked groups.
Unassigned components remain in the model. No force-field compatibility
is implied by graph agreement.

**Reconstruction.** Set `reconstruct_missing_atoms: true` to request
eligible standard-protein heavy atoms from PDBFixer. The adapter suppresses
loop, terminal and unrelated additions, checks backbone anchors, links,
stereocenters and overlap, and imports only matching additions. Both
generation and replay check every expected intra-residue heavy-atom bond
in a repaired residue, including branches and ring closures. The broad
0.9–2.0 Å interval detects gross errors such as a detached fragment. It
does not assess bond strain or replace geometry validation. A missing
backbone anchor, uncertain modification or a reconstructed stereocenter
with the wrong sign requires review. A completed side chain is a structural
hypothesis. Unobserved segments need separate modelling. A jump in author
numbering alone is insufficient evidence of a missing segment. Sequence
comparisons use label numbering, source annotations and available sequence
tables. Standard PDB [missing-site remarks](https://www.wwpdb.org/documentation/file-format-content/format33/remarks2.html)
are retained with the source.

**Protonation.** `predict_pka: true` records PROPKA evidence, including
coupled groups and burial. It never selects a new state. Set `ph` for the
chemical context. Supply explicit `residue_states` for unresolved His,
coupled sites, partial lysine proton inventories and ionizable side chains
contacting a metal. For coupled sites outside the editable set,
`coupled_site_reviews` records why the existing chemistry can be retained.
Resolve a needed chemical change in a separate reviewed input. Do not use
a rationale to bypass contradictory observations.

**Known active sites.** In **Revise selection**, open **Joint state review**
and enter a name and selected residue IDs. A group can contain a catalytic
pair or a single buried ionizable residue. Every editable member requires
an explicit `residue_states` choice, independently of PROPKA. Use
`coupled_site_reviews` for group members outside the editor if retaining
their current chemistry. The groups remain distinct from predicted
networks. PROPKA burial is an engine descriptor, without a universal
classification threshold. Group membership never changes a chemical state
or overrides a metal, hydrogen or disulfide conflict.

```yaml
review_groups:
  Histidine pair: ["A:12", "A:119"]
```

The [1ROB pipeline](../examples/1rob.yaml) illustrates a complete fixed
transport control using this pair. It shows how to compare a hydrated MD
and FEP model with a controlled one-water change for docking.

| Parent | Supported native choices | Evidence to check |
| --- | --- | --- |
| His | HID, HIE, HIP, HIN | ND1, NE2, both or neither. A supported descriptor may lack an engine template. |
| Asp, Glu | ASP, ASH, GLU, GLH | For a protonated acid, `acid_proton_sites` can select OD1, OD2, OE1 or OE2 using the original oxygen names. An observed proton takes precedence. |
| Lys | LYS, LYN | Review incomplete NZ hydrogen sets. Preserve observed hydrogen positions through Amber aliases. |
| Cys | CYS, CYM, CYX | Check sulfur geometry, unique disulfide partners, observed thiols and coordination. |

**MD repair.** `hydrogen_placement` defaults to `none`. Choose `md` to
use the installed MD implementation with preservation of reviewed states,
nonstandard conversion and sanitation disabled, and explicit
`termini_policy`. The default `preserve` needs adequate evidence. Use
`charged` only when that global choice applies to every free end.
Ambiguous internal breaks and unobserved chain ends block this operation.
The worker checks raw, normalized and repaired PDBs. It verifies the
normalization digest separately from the v1 state and link digests and
tracks coupled oxygen and proton renaming through the projections.

The MD implementation places protein hydrogens separately from the
environment. `complete_waters: true` adds hydrogens to eligible ordinary
water oxygens in the receptor without the selected reference ligand.
Review these orientations in the complex. This step does not optimize a
whole-complex hydrogen-bond network. Predicted pKa values refer to their
recorded input. Evidence is marked as belonging to a previous context
after relevant edits. Reassess the network when the environment changes.

## Neutron and mixed-isotope structures

The [4FC1 example](../examples/neutron.yaml) preserves both H and D
observations at exchangeable sites. In protein and water residues, automatic
pairing requires complementary positive occupancies and separate alternate
labels, matching isotope names and one fully occupied common heavy parent.
The attachment check uses 0.55–1.30 Å (up to 1.60 Å for sulfur). A split
heavy atom or ambiguous parent sends the residue to conformer review.
Selecting a single member of a recognized pair is blocked.

Signed occupancies can represent [neutron scattering contrast](https://pmc.ncbi.nlm.nih.gov/articles/PMC6079631/).
For example, [3KKX](https://www.rcsb.org/structure/3KKX) contains 111 negative
isotope occupancies. Inspect them individually. They cannot be interpreted
as probabilities or automatic removal instructions. The archive retains the
original values and DOD waters. Mixed exchange pairs preclude a single
legacy PDB projection. MD hydrogen placement requires a separately
justified isotope treatment and is unavailable for these proteins.

For optional analyses on isotope-bearing models, `isotope_projection`
records the H, D and T sites and links omitted from a private heavy-atom
copy. PROPKA also sees DOD as HOH in that copy so its solvent handling is
consistent. Geometry checks need no such alias. Neither calculation
corrects for isotope effects. Consult the original engine warnings and
the experimental observations before choosing chemical states.

## Water review

Every included water is retained unless a decision explicitly changes
it. A biological assembly can omit a deposited site. The water selection
record identifies such omissions separately from user deletions.

* Inspect protein, ligand and water contacts. A heavy-atom distance is
  candidate evidence. Where usable hydrogen geometry exists, directional
  records distinguish source and modelled hydrogens. Multiple labels
  can coexist. A connected component describes a network of candidates.
  The Workbench can switch between the water alone and its recorded
  environment in Mol*. Expand a network to see its member IDs.
* Review occupancy, local protein B-factor median and dispersion, nearby
  metal identities, source validation and the local polar environment.
  The optional distance column is the minimum oxygen to reference-ligand
  heavy-atom distance. No distance rule acts on the model by default.
* Enable `exposure` to measure local oxygen area with RDKit FreeSASA,
  Gemmi radii, a 1.4 Å probe and nonwater heavy-atom occluders. The table
  also reports the fraction of an isolated sphere. A sampled direct
  approach to bulk provides positive geometric evidence. A lack of a
  sampled ray does not prove enclosure. Neither descriptor measures
  residence time, displacement free energy or binding importance.
* Preserve manual selections and plausible coordination. An override of
  a protected site requires an individual removal with
  `override_protection: true` and a reason. A bulk selection cannot
  override a protected or explicitly retained site. The review editor
  pins the evidence for a removal. If it changes, review the new model.
* Use `structure/derive` for a method-specific decision. Put the parent
  archive in `bundle`, pin `expected_sha256` when available, and choose
  one of `docking`, `md`, `fep` or `comparison`. Do not use a docking
  revision as the parent of an MD or FEP revision.

Water rule version 3 records the polar partner's component type, atom
name and ID. A directional contact requires a heavy-atom separation of
2.3–3.5 Å, one compatible parent for the H site within its residue,
an H-to-partner distance of at most 2.6 Å and a D–H···A angle of at
least 120°. Here D denotes the donor atom. The isotope column identifies
deuterium separately. The record includes the attachment cutoffs.
Unresolved conformers, ambiguous waters and known invalid occupancies
cannot connect networks or support a directional pair.

**Water contact pairs** shows an example of two directional contacts
to distinct residues, at least one in the protein. One H directed
towards two partners cannot support both contacts in the same pair.
The same applies to complementary H and D observations at one site.
The worker excludes some clear nonacceptors, including positively charged
atoms and protein backbone nitrogen. Review ligand chemistry, valence,
alternative occupations and the local environment. The table describes
pairwise geometry. It provides no globally optimized network assignment.
The worker skips pair enumeration above 64 eligible directions at one
water and labels that condition. Individual contacts remain available.

### Review a water network before editing

**Water networks** summarizes each recorded component. It counts an
oxygen pair once even when both directions have geometry evidence.
Compare the total, the number with at least one observed or modelled H
direction, and the sites with no available solvent area. The **Waters**
and **Contacts** tables retain the individual IDs, edges and distances.
An isolated water has no network ID.

1. In **Structural waters**, choose **Water ID equals** for one exact
   site. The default substring search also matches the IDs of its
   partners. **Network ID equals** selects the named component. Exact
   matching preserves case. Changing a filter makes no edit.
2. Select a water and expand **Water network**. Follow a neighbouring
   site or preview the groups that would remain without the selected
   oxygen. **Preview removals** covers the selected batch and existing
   draft removals. It skips protected and manually retained waters.
3. Expand the remaining groups to check members and polar partners.
   A partner is listed as lost from the network only when it has no
   contact with any surviving member. A lone surviving water counts
   as one group. The preview uses only the existing polar contacts.
   It cannot predict relaxation, exchange, or contacts to restored waters.
4. Record a reason and optionally a reviewer name. This is a declared
   attribution. Applying a batch records the exact IDs, match mode and
   filter. **Review network changes in this draft** shows their combined
   effect. Clear individual decisions to revise the draft. The worker
   recalculates the actual network after submission.

```yaml
bundle: /path/to/prepared.zip
purpose: docking
water_decisions:
  - water_id: "C:1"
    action: remove
    reason: Dry control for the generated tripeptide fixture
```

For restoration, use the derivative archive, the same purpose and
`action: restore` on the same ID with a new reason. The worker restores
the archived residue, attributes and eligible connections in the
original frame, then recomputes the contacts. Every batch is checked
against one unmodified parent before applying any change. New revisions
retain the positions of detached links so a partial restoration also
preserves the order of surviving connections. Packages using version 2
replay their earlier append order. Each new step records its own rule
version. Review the evidence again before removing a water whose recorded
digest has changed. The other choices are
`retain` and `protect`. Keep the parent archive for independent comparison.

In Workbench, choose **Reviewed edits** for a derivative and select a
water under **Previously removed**. The `Preview archived water in Mol*` button
places the archived site alongside its surviving partners in the current
coordinate frame. Check the list of absent partners. Earlier contact
labels describe the removal decision, so a preview cannot establish that
the contacts would survive restoration. Supply a reason and choose
**Restore**. You can undo the draft decision before submission. The
worker publishes a new revision and recalculates its water evidence.
If the parent, purpose or exposure setting changes, reload matching
evidence before making additional decisions.

### Check access to bulk solvent

Use **Water access to bulk solvent** in `structure/validate` to examine
specific waters on the verified revision. This optional calculation needs
the `comparison` extra. For example, on the pinned 3PTB model use

```yaml
bundle: /path/to/prepared.zip
probe_path_waters: ["A:714", "A:722", "A:401"]
probe_grid_angstrom: 0.75
```

Choose up to 24 distinct retained IDs. Omit the list to skip the calculation.
Use `probe_paths` in `validation.json` and the two Workbench tables to
inspect the result. It changes neither the prepared package nor the
classification or protection of any water.

The question is whether a second sphere of radius 1.4 Å could approach
the fixed oxygen. Use Gemmi van der Waals radii and all selected nonwater
heavy atoms, including ligands, ions and sites with low or zero occupancy.
Other waters, H/D and unselected crystal mates are absent. The calculation
first tests 256 outward directions from oxygen contact. If none is clear,
it connects accessible contacts to corners of the enclosing grid cells
and searches a Cartesian grid centered on the water. Each node has 26
possible neighbors. All segments must clear the expanded spheres over
their full lengths. On crossing any face of the bounding box of those
spheres, a path continues straight outwards. The worker rechecks the
segments and final ray and reports probe-center coordinates in the
prepared frame, the outgoing unit vector and the smallest nonwater gap
along **that particular path**.

| Result | Interpretation |
| --- | --- |
| `direct` | At least one sampled straight approach is open. |
| `grid_path` | An open path was found after the straight-ray screen. |
| `no_sampled_contact` | None of the sampled contact points was accessible. A small patch can be missed. |
| `no_sampled_path` | The connected grid search exhausted available nodes without a witness. |
| `search_limit` | The 8,192-node expansion limit per water was reached. |
| `ambiguous_site` or `unknown_radius` | Resolve identity or missing radius information first. |

Grid spacing can range from 0.4 to 1 Å. Smaller spacings can resolve
narrower openings and cover less volume at a fixed search limit. Search
results can change with orientation, spacing, alternate positions or
the atomic radii. For example, on the deposited 3PTB coordinates the
0.75 Å search found paths to A:714 and A:722 with minimum gaps of about
0.25 and 0.05 Å. Such small gaps warrant particular caution. A:401
admitted 64 direct rays. A negative result does not prove enclosure.
This static geometry cannot predict how a water exchanges, how a protein
will move or whether removing a water would be favorable.

## What to hand to another worker

Transfer `prepared_package` and its expected SHA-256. The ZIP includes
`manifest.json`, the typed model, original source, native mmCIF, plan,
software versions, protonation and water decisions, projections and
reports. Optional evidence and MD repair records are included when used.

New MD repair records include `openmm_data`. The inventory gives the
ordered OpenMM force-field names, SHA-256 hashes of the XML files and
their includes, and hashes of the installed atom-name, residue-bond and
hydrogen definitions. A file in the working directory that would override
a chosen installed resource blocks the calculation. Replay checks the
recorded dependency list and digest without loading XML from the archive.
Older packages may only give the digests of the top-level repair files.
The Plain MD and ABFE reader reports and Meeko template check record
their own installed resources. A solvation check records the validation
worker's resources separately. These records describe available files
and selected force fields. They cannot attest to runtime changes to
in-memory templates or to later force fields used by another engine.

The result views are separate Workbench assets. The manifest identifies
the revision purpose, parent, coordinate frame, microstate, lengths and
digests. Keep the original result digest in a trusted job record. Package
checks detect inconsistencies and accidental substitution. Hashes inside
an archive are not a signature of authorship.

Validating a relocated archive regenerates the same Workbench evidence
tables for waters, states, components, readiness, experimental evidence
and any prior refinement. Its viewer uses verified copies of the
selected and prepared coordinates and reference ligand, when present,
inside the new result. Original job directories are unnecessary.

### Reopen a transferred package

In **Structure preparation → Validate Structure**, choose the ZIP and enter its trusted
`expected_sha256` if available. Under **Reuse this package**, turn on
`retain_for_reuse` to continue from this result. The worker saves a
byte-for-byte copy of the archive, its original manifest and the records
needed by the editors. This uses extra storage. A routine check keeps
the validation report and views without copying the archive.

Choose **Create method derivative** to inspect retained or previously
removed waters. A docking derivative can be revised for docking only.
Use the canonical package for a new method or alternative protonation
assignments. A supported method derivative can also offer **Check
downstream inputs**. A verified hydrogenated projection is required
for hydrogen network analysis.

In a pipeline, bind the optional `prepared_package` output of the
retaining validation stage to the next job, as in the
[local example](../examples/local.yaml). The digest and purpose remain
unchanged. The next edit creates a child of the original revision.
New validation data such as solvent paths, electron density and
post-solvation checks remain separate from that revision's contents.

### Compare with the selected source

Preparation, derivation, adoption and independent validation also publish
`selected_source.cif` and `source_comparison.json`. Chemical inspection
previews provide the same comparison before commitment. Both files can
be regenerated from the archive. They stay outside it. The comparison
records the package digest when available and binds both coordinate
files by SHA-256.

In Workbench, open **Changes from selected source**. The two model
previews use the same model number, assembly operators, polymer chains,
component selection and alternate choices. The original download remains
available under Files. The comparison lists only changed sites. A new
site has no initial position. A removed water has no final position.
The report distinguishes changed attributes from coordinate displacement,
summarizes the common sites by origin, and records explicit and inferred
link changes separately. Inspect `selection` for earlier exclusions.
Restoration can clear a net difference while the decision history
remains in the preparation report.

Distances are in the selected source frame, without a fit. For an MD
revision, **Displacements** uses the immediate pre-refinement baseline,
including atoms added in preparation. Keep these two comparisons separate.

**Findings before and after** pairs structural checks by diagnostic code
and the set of persistent site or residue IDs. The finding ID includes
the source digest, assembly and model. Use the `findings` section of
`source_comparison.json` for both observations. Each water exclusion
links to the decision and its index in the preparation history. A
reconstructed site or recorded disulfide carries its new ID or link
evidence. `no_longer_detected` says only that this check no longer
reported the finding. Excluding a water can hide a close contact while
leaving the original coordinates unchanged. Restoring that water can
bring back the same finding ID.

The **Findings** editor and **Diagnostics** table also show the effect
of a current observation and a suggested action. Search by atom or
residue ID, finding code, action or the phrase `Blocks checked handoffs`.
Structural findings in this group block the verified reader workflows
even if their diagnostic severity is a warning. Source validation
annotations, state proposals and historical MD review flags have separate
scopes. A change in the structural comparison does not resolve them.

The worker verifies the tables, scene files and view descriptors before
publishing a result. The Workbench checks their recorded sizes and
timestamps. It verifies the digest of small files and of larger resources
when their timestamps change. Use package validation for an independent
scientific check, including after relocating a result.

### Validate and check the intended reader

If a worker reports **Validation results are stale**, compare its software
versions and scientific inputs with the producer's. Reproduce the original
result with the pinned producer where needed. For example, development
packages from before the component audit can omit unassigned cofactors
and their MD readiness flags. Reinspect the original sources and review
the current chemistry before publishing an updated parent. Editing the
old report or updating only its checksum cannot make the old decisions
valid under the new checks.

Run `caddforge run structure validate -c validate.yaml` with `bundle` and
optionally `expected_sha256`. Validation checks filenames, sizes, hashes,
schemas, edit replay, export correspondence and chemistry. A structured
review stop leaves diagnostics without a prepared package. An unresolved
gap or zero-occupancy site can be preserved for review with structural
readiness blocked. The source validation XML describes experimental data.
The built-in geometry checks do not supply a calibrated MolProbity
clashscore, rotamer library or density fit for the edited coordinates.

Each derivative records known input restrictions in `consumer_requirements.json`.
For a named reader, `blocked` includes specific reasons. An empty list
leaves the reader `untested` until the separate handoff check runs.
The report records the exact package hash and the software detected on
that worker. It stays outside the archive so that `structure/validate`
can check an MD, FEP or docking derivative on a different worker and
report local restrictions without rewriting the parent. The Workbench
shows these reasons in **Consumer requirements** and keeps warnings
visible when switching result tables.

| Output | Contract |
| --- | --- |
| `prepared_mmcif` | Coordinate exchange. Retain the package for full chemistry and history. |
| `selected_source` | Selected input in the current assembly frame before preparation. |
| `source_comparison` | Changes to the selected sites and connections, keyed by stable IDs. |
| `consumer_requirements` | Worker-specific restrictions for named readers of a derivative. |
| `complex` | Optional complete selected PDB with `complex_protein_states` and `complex_protein_links` after MD repair. |
| `receptor` | Optional projection excluding the assigned reference ligand. It has its own `receptor_protein_states` and `receptor_protein_links`. |
| `reference_ligand` | One checked SDF with `ligand_graph`. The `ligand_atom_map` binds the complex PDB and SDF by content. |
| `cofactor_manifest` | Per-instance SDF paths, charges and digests. `cofactor_graphs` contains the atom correspondences. The package includes all original authorities and resolved poses. |
| `projections` | Residue and serial correspondence, fingerprints and connections that require sidecar evidence. |
| `validation_report` | Separate structural, chemical, experimental, docking, MD and FEP assessments. An untested dimension needs a consumer check. |

The [consumer example](../examples/handoff.yaml) uses `structure/handoff`
after each matching derivative. MD checks complex inputs and the v1 pair.
ABFE checks a neutral ligand and builds the receptor system using the
consumer's OpenMM force fields with protein fixing disabled. Its report
records the transformation name. OpenFE uses the `ofe-name` SDF property,
then the title if the property is absent. The consumer falls back to
`ligand` for an empty name. A name containing a path separator, control
character or excessive length needs review before creating a file.
Structure leaves the SDF unchanged. UniDock checks
the actual rigid PDBQT, atom inventory, positions, compatible elements,
finite partial charges, reviewed net charge and reference box. The adapter
can also audit a user-supplied `converted_receptor`. A converter that removes
a selected water, changes a site or merges hydrogens fails this contract.
The scoring function, binding pose, equilibration and FEP endpoint are
outside these input checks.

Each checked handoff contains `consumer.json` with relative paths. Keep
all its sibling files and directories together. Review the settings in
the destination directory before using the corresponding CLI tool. For
example, `caddforge run md minimize -c consumer.json` launches the MD
minimizer with the checked inputs and its own defaults. Set the intended
mobility policy explicitly. The file contains no scheduler configuration.

In Workbench, a completed check can open a draft for the matching
installed Plain MD, GaMD, OpenBPMD, UniDock or ABFE extension. The action verifies the
committed configuration and every input digest, including supporting
state and link files. Changing the configuration in that draft creates
a different calculation. Leave automatic repair disabled. The ABFE draft
sets `fix_protein_pdb: false`, `require_neutral_ligand: true` and
`run_quickrun: false` to build the transformation separately. UniDock
uses the verified PDBQT, original reference pose, checked box and
`run_ligandprep: false`. MD 0.15 and 0.16 expose minimization via the CLI
and pipelines.

### Shared receptor RBFE

Keep planning, atom mapping and engine setup in FEP. Use
`structure/handoff` to verify the same reviewed inputs on either side of
planning. Use `fep/rbfe` for Hybrid or `fep/openfe-rbfe-septop` for SepTop.
FEP 0.11.0 checks for OpenFE 1.13.0 when it scores Hybrid mappings. The
initial input reader can run without that engine. The two handoffs never
start a calculation.

**First check the poses.** The [synthetic pipeline](../examples/rbfe.yaml)
prepares a tripeptide, propanol and one water. The FEP derivative has an
explicit reference ligand, its SDF, the receptor with that ligand excluded
and matching MD protein records. Inspect [butanol](../examples/butanol.sdf)
in this frame before adding it to the network. This example tests transport
of synthetic poses and has no associated binding measurement.

Supply an additional SDF containing **only the other ligands**, one 3D
conformation per molecule, unique simple titles, explicit hydrogen atoms,
the same net charge and no preassigned partial charges. For SepTop, use
letters, digits, hyphens, underscores and periods in the titles. Keep
the native oriented edge labels (`source__target`) from FEP's planner
or editor. Structure checks these against the two endpoint IDs and
the generated transformation filename. Inspect placement
against the same receptor and reference, including local water contacts.
The frame review records your evidence. Hashes detect a later change of
frame. They cannot establish physical plausibility of the original poses.
Hybrid requires at least four mapped heavy atoms per ligand. Preserve any
cofactors and multiple receptor hypotheses in their own preparations. The
current network check stops on those cases.

Choose **Check downstream inputs** on the FEP derivative and select the
reader. Alternatively, replace the paths and digests in this example and
run `caddforge run structure handoff -c plan.yaml`. Use the exact SHA-256
for each input, including the binary ZIP bytes.

```yaml
consumer: fep/openfe-rbfe-septop
bundle: /path/to/fep-derivative/prepared.zip
expected_sha256: "<derivative SHA-256>"
rbfe_ligands: /path/to/butanol.sdf
rbfe:
  ligand_sha256: "<additional SDF SHA-256>"
  frame_review: "Matched C-C-C-O to propanol in the synthetic receptor frame, RMSD 0.0034 Å."
```

Run the resulting `consumer.json` from the handoff directory with
`caddforge run fep openfe-rbfe-septop -c consumer.json` or, for a Hybrid
handoff, `caddforge run fep rbfe -c consumer.json`. This first draft uses
`operation_mode: plan`. Keep `handoff.json`. Review the exported FEP network
and selected transformations before proceeding.

**Then check the network.** In the original handoff configuration, retain
all the first inputs and the exact same review. Add `rbfe_network` with the
path to the reviewed FEP bundle and `rbfe_plan` with the path to the first
`handoff.json`. Add their digests as `network_sha256` and `plan_sha256`
inside `rbfe`. Submit the handoff again. An altered receptor PDB, different
derivative, changed ligand record, dropped water, mismatched protocol or
reused result blocks this path. A fresh bundle digest cannot authorize an
edit to the original scientific inputs. The check establishes content
agreement with the supplied plan. Retain the producer's job history to
establish who created or approved the network.

Read `selected_edges` and `artifacts` in the checked report. The accepted
`network.zip` is an exact copy of the FEP bundle. The second SepTop draft
prepares transformations with edge reuse and quickrun disabled. **The
second Hybrid draft selects run mode. Submitting it to FEP launches
simulations.** Review compute, protocol and resource settings first. The
[transport control](../benchmarks/README.md#rbfe-network-transport) exercises
the preparation functions without submitting a Hybrid run.

**Check the charge conformer before comparing protocols.** The supplied
poses define the shared coordinate frame. FEP assigns partial charges later.
In FEP 0.11.0 with OpenFE 1.13.0, Hybrid uses the supplied conformer by
default and SepTop requests one generated conformer for charge assignment.
Both can preserve the same exported pose and formal charge while assigning
different partial charges to individual atoms. Record the charge method,
backend, conformer policy and final per-atom charges for each ligand.
Compare the vectors in the reviewed atom order. A match in total charge
alone is insufficient. See the [paired control](../benchmarks/README.md#charge-conformer-control).

### Hydrated docking receptors

The [hydrated example](../examples/hydrated.yaml) uses the optional
[Meeko 0.9.0](https://pypi.org/project/meeko/0.9.0/) adapter. Install
`docking` on the workflow host and `meeko` on that host or in a separate
worker environment. For a separate installation set
`CADD_STRUCTURE_MEEKO_PYTHON` to its absolute interpreter path on the
execution host. The workflow starts the converter with Python isolation
enabled. The distribution does not bundle the Meeko wheel or its data.

After deriving a `docking` package, select `docking/unidock`, set
`receptor_converter: meeko` and enter the reviewed integer
`receptor_net_charge`. This route requires a protein receptor, optionally
with fully hydrogenated waters. It rejects cofactors, ions, ambiguous
numbering, missing atoms, extra hydrogens and unresolved
[template assignments](https://meeko.readthedocs.io/en/develop/rec_overview.html).
Only local built-in templates are permitted. Nonpolar H merging is off.
The Meeko template-to-input correspondence preserves the PDB names, even
for water and symmetry-related sites. The worker writes Gasteiger charges.

The audit compares the entire bond set, including inter-residue bonds,
to the OpenMM reader for the verified projection. It checks each matched
MD template, formal charge and local partial-charge sum. The original
PDBQT reader also checks each coordinate, element, label, the effective
charge sum and the full water inventory. `handoff.json` records the
templates, original Meeko names, bond digest, ligand box, scoring types
and input-to-output serial map. Passing these checks establishes agreement
at the input boundary. A rigid receptor cannot describe water displacement,
reorientation or exchange during docking. See the
[independent CPU control](../benchmarks/README.md#paired-redocking-control).

### Plain MD and solvent addition

The [Plain MD example](../examples/simulation.yaml) runs a short
explicit-solvent control. Use a dedicated worker with Core, Structure,
MD, OpenMM, RDKit, AmberTools, the OpenFF Toolkit, Interchange, force-field
data and `openmmforcefields`. The existing MD 0.15 and 0.16 workers call
`SMIRNOFFTemplateGenerator` without naming a ligand force field.
`openmmforcefields` 0.15.1 resolves that call to OpenFF 2.2.1.
Version 0.16.0 requires an explicit name and fails this ligand handoff.
Check the worker's actual dependency constraints before installation.
No such runtime is needed for ordinary structure inspection.

Start with `hydrogen_placement: md` and complete ordinary waters with
`complete_waters: true`. The current checked path accepts a protein with
optional caps, selected intact waters and at most one complete reference
ligand. For an apo model omit the ligand selection, SDF and `molecules`
binding. Use `structure/derive` for the MD revision and select
`md/plain-md` in `structure/handoff`. The handoff opens the consumer's
readers, verifies the state and link pair, initializes the worker's force
field and checks the mapped OpenMM receptor templates and connectivity.
OpenFF's ligand is checked against the exact atom order, geometry, charge,
stereochemistry and bonds in the approved SDF. Only a comparison copy
uses RDKit's aromaticity convention. The report records any equivalent
integral ring bond orders. The reader checks do not assign ligand charges,
build a solvated system or predict whether a simulation will converge.

For one completed `md/plain-md` job, give `structure/validate` the same
MD package, the `topology` output as `simulation_topology` and
`prepared_structure` as `solvated_structure`. These inputs must be the
exact topology JSON and PDB written **before minimization**. The worker
checks the MD topology checksum, restores the explicit residue names
using MD's own state and connectivity checks and matches the raw PDB
against the ordered topology. The reviewed atoms must form the unchanged
prefix of the solvated system with unchanged bonds and PDB coordinates.
Only additional three-site waters, sodium and chloride are supported.
The report gives zero-based simulation indices for all reviewed sites and
an oxygen index for each retained water. Validation never adopts these
solvent coordinates into the parent. This test establishes the starting
inventory. It cannot establish residence times or equilibrium.

### GaMD parameters and structural waters

The [GaMD pipeline](../examples/gamd.yaml) uses the synthetic peptide,
ethanol and water. From `examples/` run
`caddforge run pipeline run -c gamd.yaml` with the `gamd` extra and
the AmberTools programs used by MD, including `pdb4amber`, `antechamber`,
`sqm`, `parmchk2` and `tleap`. Use the MD derivative of either a protein
or a complex with one complete reference ligand. Both require explicit
state and link records and two reviewed hydrogens on each retained water.
The apo route uses the receptor projection and its state and link records
with MD's `protein_pdb_path`. The complex route requires the complex
projection, its own records, the SDF and the ligand map. Additional
components and metal sites are outside this checked GaMD path.

In `structure/handoff`, choose `consumer: md/gamd` and explicitly supply
`gamd` with `production_ns` and `seed`. The handoff calls MD's GaMD
worker to build ff19SB, GAFF2 with AM1-BCC and OPC. It can take appreciable
time even for small inputs. MD validates time intervals, the cutoff, the
switching distance and solvent padding. The requested production duration
enters the draft only. No pilot or dynamics run at this stage.

Structure checks the original atom serials and residue identities after
reordering, the raw Amber variant labels, ligand charge correspondence,
coordinates after restoration of the input frame, and all mapped bonds.
MD checks OPC geometry, charges and virtual-site definitions. Structure
checks each oxygen-to-virtual-site bond, both input O–H bonds, additional
solvent, and the sodium and chloride inventory. `gamd_inventory.json`
contains zero-based simulation indices for every reviewed site and each
water's oxygen and extra point. Bulk solvent and virtual sites remain
outside the parent structure.

The handoff then opens the published topology, coordinates and mapping
using MD's supplied-parameter path. This must run zero external commands
and reproduce the same physical fingerprint and particle sets. Structure
checks all five files against each build's own SHA-256 record. The Amber
files, atom mapping and physical system XML must match across builds.
OpenMM adds the current date to the first line of its generated
`topology.pdb`. The inventory records this date in `topology_pdb_date`.
For a later build, substituting that date in memory must reproduce the
original digest. The OpenMM version, atom records and every other byte
must still match. This comparison never edits an input or output file.

Keep `prepared.prmtop`, `prepared.inpcrd` and `atom_mapping.json`
together with the matching structure, v1 records, any ligand and map,
and `consumer.json`. A pipeline can bind them through `amber_topology`,
`amber_coordinates` and `amber_mapping`. In Workbench use **Open GaMD
draft with verified Amber inputs**. Review the simulation protocol and
compute cost before submission. Changing a box, interaction parameter
or input requires another check. Salt and padding settings alone do not
rebuild a supplied box. This handoff proves input reuse, and makes no
claim about stability or sampling.

The [worker compatibility notes](../benchmarks/README.md#gamd-input-and-restart-control)
describe a GaMD complex-reader issue on an MD 0.16 development snapshot.
Do not drop the ligand or change the disulfide assignments to bypass a failed check.

### OpenBPMD dry input

Select `md/openbpmd` only for an already reviewed dry MD derivative with
one reference ligand. The installed worker accepts pocket waters with a
Grand sampling certificate. A Structure selection alone cannot demonstrate
that sampling history. A hydrated input stays intact and the handoff stops.
No experimental waters are dropped to satisfy the reader.

The native OpenBPMD reader establishes ligand correspondence by position
and element in the original frame. Structure compares the result against
every reviewed complex serial and SDF index and checks the complete
ligand graph, charge, stereochemistry and protein records. Keep
`input_system_kind: dry`, `hydrogen_policy: preserve` and the native
script. A custom script or an independent hydrogen assignment falls
outside the verified contract. The ligand map remains available as
evidence even though this reader does not accept it as a configuration
field. MD owns the later Amber preparation, solvation and simulation.
The Structure check does not run metadynamics.

### Passing a reviewed model to MD

Of these consumers, only `md/minimize` currently accepts assigned
cofactor graphs. Complete every organic hydrogen inventory first. The MD
projection places waters last to match LEaP. The canonical order is
unchanged. The handoff verifies the target and every assigned cofactor
against MD's own binding reports, including the mappings back from the
resolved SDF order. Keep `cofactors.json` and its sibling `cofactors/`
directory together when moving the handoff. The JSON contains the
`cofactors` settings for minimization. Resolve the relative file paths
from that directory's parent. The adoption check replays those bindings
and re-exports moved cofactor SDFs with the original correspondences.

Two known cases affect automatic Amber preparation. MD 0.15.0 emits a
second LEaP bond command for each disulfide in `md/minimize` and `md/gamd`.
The OpenBPMD preparation script does not emit this second command.
In the tested 0.15.0 and 0.16.0 integration, pdb4amber 1.4.1 with ParmEd
4.3.1 can also emit incorrect sulfur serials after a chain terminator.
The second check applies to all three readers when either endpoint is
beyond the first protein chain. Keep the original disulfides. Check the worker versions
and the [reproduction notes](../benchmarks/README.md#amber-compatibility).
Plain MD and ABFE have their own connectivity checks. An unknown worker
combination still requires a successful system build.

The [refinement example](../examples/minimize.yaml) supplies the five
complex input files directly to MD. `structure/adopt` consumes the
complete result through explicit Core ports and verifies convergence,
quality flags, physical topology, region selection, atom maps, exports
and fixed atoms. Redeclare non-default regions and any `mobile_hbonds`
constraint policy. The adapter uses the supplied-parameter path in MD to
rebuild the system, then evaluates the initial and final frames with
OpenMM CPU on one thread. The original and independent checks must both
pass the recorded convergence limits. A change in contacts, constraint
errors or the set of quality flags prevents adoption. Replaying a refined
package requires MD and the OpenMM CPU platform even on a different host.

Structure checks the complete OpenMM bond inventory of the reviewed PDB
against the Amber topology in persistent atom IDs. It also checks the
ligand, cofactor and inter-residue edges against the native model. A
missing, duplicate or extra bond stops adoption. The only extra sites
allowed are simulation-only hydrogens bound once to their parent water
oxygen. Read `connectivity` in `refinement.json` for the matched bond
count, digest of the mapped edges and number of additional water bonds.

Every quality flag needs a reason in `reviewed_flags`. Historical flags,
thresholds, observations and reasons remain in validation and on later
derivatives. The MD contacts table maps up to 50 worst pairs per category
to persistent sites. The structural assessment blocks a checked handoff
for gross heavy-atom overlap independently of any flag review.
The child retains the complete parent and the
MD evidence, imports allowed displacement vectors and reports raw and
fitted displacement by site, region and origin. The adapter accepts
one refinement using an existing complex mode. Apo, arbitrary atom masks,
global minimization and force-field assignment remain MD responsibilities.

**Refinement displacement summary** shows RMSD, median, nearest-rank
95th percentile and maximum by selection and frame. Selections overlap.
The region, mobility and individual cofactor summaries cover heavy sites.
The recorded groups include hydrogen categories and the global heavy
and pocket heavy sets where applicable. Consult **Displacements** for
individual sites. All fitted statistics share one fit to observed,
nonzero-occupancy backbone N, Cα, C and O positions. A missing fit leaves
only raw statistics. Later water decisions cannot change this historical
pre- to post-minimization comparison.

`structure/align` accepts selected raw structures or verified packages.
Use `chain_pairs` to map moving to reference chain instances. The fitted
mmCIF is a comparison output. The original models remain in their own
frames. Review identity, coverage and ambiguous water matches before
interpreting a shared hydration site.
