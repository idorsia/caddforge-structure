# Comparing hypotheses

## Two structures

Use `structure/align` for one moving model and one reference. Each can be a
reviewed package or a raw structure with its selection. For raw inputs, set
`source_kind` and `reference_kind` explicitly. Provide `source_record` and
`reference_record` for candidates from `structure/model` or
`structure/import-pose`. For a fetched AlphaFold DB model, also provide the
matching `prediction_metadata_path` and any `pae_path` requested at fetch.
Prefix these fields with `reference_` on the reference side. Packages already
contain their reviewed evidence and selection.

`chain_pairs` maps moving chain instances to reference instances. Gemmi
aligns the ordered residue names using protein parent names for known
protonation aliases. Each chain must pass the configured identity and
coverage cutoffs. The rigid fit uses pairs with both Cα positions present
and neither occupancy equal to zero. Inspect the correspondence, including
substitutions, insertions and regions of low coverage. Repeated sequence
and symmetric assemblies can support other correspondences. The algorithm
does not infer which copy of a repeated chain is biologically equivalent.

The exported transformation maps moving positions into the reference frame
in Å. The report identifies both input digests, component names, origins
and available source pLDDT. Aligned coordinates are comparison copies.
Pairwise water matches identify possible shared sites. Use the separate
[experimental conservation analysis](conservation.md) for local coverage,
symmetry and network checks.

## A collection of prepared models

Run the [microstate pipeline](../examples/microstates.yaml) with the base
installation. It prepares three histidine states, compares them and runs
independent verification on all three retained packages. A standalone
configuration for `caddforge run structure ensemble -c ensemble.yaml` can use

```yaml
member_paths: [a.zip, b.zip]
reference: first
members:
  - name: first
    state: bound
    chains: [A, B]
  - name: second
    state: bound
    chains: [X, Y]
minimum_identity: 0.9
minimum_coverage: 0.85
```

Pair every package with one named member in the same order. The example
pairs X with A and Y with B. Set a member's `purpose` when using a
derivative or refinement. The default is `canonical`. Pin each
`expected_sha256` when working from recorded package checksums. The worker
replays every package, rejects duplicates and verifies the purpose and
any supplied hash. A blocked structural assessment remains visible in a
geometric comparison. The optional MD export requires structural checks
to pass for every member.

The ensemble evaluates the intersection of mapped Cα sites with matching
parent residues across **all** models. The common count divided by the
largest chain length must meet `minimum_coverage` separately for each
chain pair group. The default fit uses the same common set. To fit a
specific core, list the reference IDs in `fit_residues`. All selected sites
must be common and the fit must include three non-collinear positions in
every model. The other matched residues remain in the evaluation. A
member's full model moves by one rigid transform. There is no pair-specific
refit, outlier removal, confidence weighting or implicit residue rebuilding.

`ensemble_report` includes each transform, matched sites, fitted positions,
fit and evaluation RMSD, every pairwise common-frame RMSD and each site's
root-mean-square spread about its centroid. This is a descriptive comparison
of the submitted models. It does not measure equilibrium fluctuations or
state probabilities. The relative abundance of a member type affects this
spread. The centroid is not published as a physical model.

`members_manifest` binds the original verified ZIPs and the aligned mmCIF
comparison files by digest. Keep the directory together when relocating
the result. The `prepared_packages` collection can feed another Core
workflow. The `aligned_models` collection is for visualization and comparison.
For further calculations use the original reviewed packages.

## Clustering

An explicit positive `cluster_cutoff_angstrom` requests complete linkage
using SciPy, available with the `comparison` extra. Each receptor cluster
is bounded by this maximum pairwise common-frame Cα RMSD. Clustering is
independent for each declared state, revision purpose, reviewed microstate
hash and ordered set of receptor chain sequences. This conservative grouping
can separate otherwise comparable models with different author numbering
or missing regions. Pairwise geometry remains visible across groups.
The medoid minimizes the sum of distances to other members of its cluster.
An exact tie is resolved by the member name. The medoid has no special
chemical or experimental status. Choose the cutoff for your application.

For joint protein–ligand clustering, [the complex example](../examples/cluster.yaml)
uses two synthetic complexes with an identical ligand and one perturbed
side-chain atom. It requires a build providing `md/cluster-complexes`.
The integration was exercised against the MD 0.16.0 development snapshot
`4a785f5`. MD 0.15.0 does not provide that tool. With
`write_pose_manifest: true`, Structure checks a single group with matching
protein numbering, chain correspondence and ligand chemistry. It exports
the exact native-frame reference SDF and a matching receptor projection.
The receptor retains the selected environment. The temporary projection
uses standard parent names for protonation variants because the clusterer's
amino-acid lookup can otherwise skip these residues. A projection record
maps every alias, residue and atom back to its reviewed package. Structure
checks the consumer's heavy-atom selection against that inventory. Keep the
package for the reviewed state, connectivity and full-precision coordinates.

MD performs its own pocket fit, symmetry-aware ligand and side-chain
comparison, interaction fingerprints and complete-linkage analysis. The
MD reader ignores water and H for its contact metrics. It uses standard
charge assumptions for some contact classes. Assess hydrogen networks,
actual ionic states and water changes separately. This ranking cannot
validate a protonation state, select an affinity optimum or establish a
pose as experimentally observed. The two clustering protocols measure
different quantities and their cutoffs have no universal interpretation.
