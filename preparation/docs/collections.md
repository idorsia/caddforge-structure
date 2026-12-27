# Batches and reviewed receptor microstates

CADDForge Core owns job submission, the registry, retries and per-stage
compute. Structure emits ordinary file collections for Core to bind. Run
these generated examples from the `preparation/examples` directory.

```bash
caddforge run pipeline run -c batch.yaml
caddforge run pipeline run -c microstates.yaml
```

## Independent source files

[The batch example](../examples/batch.yaml) collects two generated local
structures, prepares them independently and validates each package.
`structure/batch-inputs` preserves source bytes in the submitted order,
including compression. Each input has an individual coordinate receipt.
File names may repeat and two entries may share a sequence or a digest.

* Supply `member_paths`. Optionally supply `expected_digests` in the same
  order to enforce specific revisions.
* Optional `ccd_paths` and `ligand_paths` must each include one file per
  structure when used. `batch_report` records their digests. Their presence
  alone does not establish chemical identity. The downstream preparation
  checks the ligand mapping and graph independently.
* The `sources_manifest` contains paths relative to itself. Core binds
  `sources` and `source_records` as ordered file collections. It can bind
  `ccd` and `ligand_sdf` as paired inputs in the same stage. Use
  `scatter.by: input_path` for the preparation and `scatter.by: bundle` for
  package validation. A list cannot be passed directly to an ordinary
  scalar input during submission.
* Use a shared preparation configuration only when the selections, variant
  IDs, exposure settings, ligand evidence and other decisions are meaningful
  for every member. Use separate named pipeline stages for distinct plans.
  Never transfer a residue assignment by row index between proteins.
* Each worker publishes only after verifying its own package. A stage stops
  on a failed member. Completed members retain their execution records.
  The examples exercise local Core scatter. Scheduler array execution has
  separate requirements and was not exercised here.

This workflow stages local evidence. Preserve provider-specific metadata,
paired co-fold hypotheses and other attachments with individual fetch or
import stages when those records are needed.

## Alternative assignments in one structure

In Workbench, open a completed canonical preparation, choose **Review
alternative states**, and add each hypothesis. Name it, give the reason
and reviewer, then choose one or more sites. **Revert** removes a change
from this alternative alone. The current reference, ligand, water inventory
and other reviewed decisions remain fixed. A change of preparation context
requires a fresh preparation.

The [microstate example](../examples/microstates.yaml) uses an artificial
Ala–His–Ala peptide. It compares the two neutral histidine tautomers and
the doubly protonated form. Prepare with `hydrogen_placement: md` when
explicit hydrogen coordinates are required. An assignments-only parent
produces assignments-only hypotheses.

```yaml
bundle: prepared.zip
hypotheses:
  - name: paired-acids
    actor: reviewer
    reason: Compare the explicitly selected acid and oxygen in a coupled pair
    residue_states:
      "A:32": ASH
      "A:215": ASP
    acid_proton_sites:
      "A:32": OD1
```

The acid example is a schema illustration. It makes no recommendation
for a real protein. Use native oxygen names. A protonated acid in an
alternative requires an explicit oxygen. The same residue-state checks
used by preparation protect observed protons, source names, disulfides and
other chemical evidence.

Each member starts from the same verified pre-placement chemistry. Previously
reconstructed atoms, source evidence, the ligand graph and predictions are
reused. Predictions retain their original pre-placement context. MD placement
and water evaluation run independently when enabled. The workflow compares
heavy-atom coordinates and identities, observed H/D, ligand pose and graph,
terminal chemistry, hydration inventory and connectivity. Duplicate resolved
states or a changed shared context stop the collection before publication.
The original package is copied byte for byte.

`members_manifest` binds `prepared_packages` in reference-first order.
`microstate_report` identifies the exact members, changes to proton-bearing
atom IDs and differences in side-chain formal charge. No population or free
energy is inferred. Each member is an independently verified canonical ZIP.
Its preparation plan records the originating package, reference assignments,
common context and rationale. Keep the manifest and reference to compare
siblings. Derive a method-specific revision from the desired member before
checking downstream inputs. A change in charge requires method-specific
review, particularly in free-energy calculations.
