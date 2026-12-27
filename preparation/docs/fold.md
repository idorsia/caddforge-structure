# Inspect a cofolded prediction

`structure/import-pose` reads version 1 of `cadd_structure.pose_manifest`
from `structure/predict`. It also reads the earlier `cadd_fold.pose_manifest`
and preserves that source identity. A campaign and its prediction must use
the same schema family. RDKit is available through the `chemistry` extra.
Only the prediction worker requires the cofolding packages. Use the original published result
directory with its sidecars accessible to the submission host. A CSV uploaded
by itself is insufficient.

1. Choose a `pose_id` from `usable_pose_manifest.csv`. The same row must occur
   exactly once in the audit manifest. A repairable proposal can be inspected.
   An `identity_only` result means geometry checks were disabled. Use a prediction
   assessed with `qc.run_posebusters: true` before importing it. Preparation
   and consumer readiness are evaluated independently.
2. In **Tools → Folding & co-folding**, choose **Import Predicted Pose**, supply the manifest and ID,
   and select **Inspect prediction** on the completed job. Optionally supply
   `hypotheses_path` to require membership in the Cofoldia selection.
3. Review the actual ligand, chains, contacts and missing sites. The preparation
   draft carries the predicted source kind, selected ligand, verified SDF,
   atom map and same-frame policy. Verify any state or terminal decisions
   independently. SDF binding in preparation requires the `md` extra.
4. For CLI use, run `caddforge run structure import-pose -c pose.yaml`
   with a configuration like this, substituting a real member and paths.

```yaml
manifest_path: /shared/run/results/predict/usable_pose_manifest.csv
pose_id: ligand__openfold3__seed3__sample1
# hypotheses_path: /shared/campaign/results/cofoldia/hypotheses.csv
```

To link a `structure/predict` stage called `predict` directly, append these stages
to your Core pipeline. Bind the usable `pose_manifest` output. The audit
output can also contain failed and rejected members.

```yaml
- id: select
  tool: structure/import-pose
  config:
    pose_id: ligand__openfold3__seed3__sample1
  inputs:
    pose_manifest: predict.pose_manifest
- id: review
  tool: structure/inspect
  config:
    source_kind: predicted
  inputs:
    source: select.source
    source_record: select.source_record
```

Inspect the results before proceeding. To prepare this example after review,
use the actual reference ID from `pose_report` in place of the example below.
The verified map is written to the plan even if omitted from the request.
Add reviewed histidine and other required decisions for the selected protein.

```yaml
- id: prepare
  tool: structure/prepare
  config:
    mode: interactive
    source_kind: predicted
    selection:
      reference_ligand: "L:1"
    sdf_mode: same_frame
  inputs:
    source: select.source
    source_record: select.source_record
    inspection: review.inspection
    ligand_sdf: select.ligand_sdf
```

## Evidence boundaries

* For current predictions, `microstates.csv`, `pose_manifest.csv` and the
  reviewed engine inventory must agree on the selected ligand, requested
  seeds, samples, missing members and completion status. The importer keeps
  the selected records and content digests. An incomplete ensemble requires
  upstream approval and a recorded review reason.

* The importer pins one prediction during submission, checks the committed
  SHA-256 table, stages its paired complex and receptor, and saves only the
  selected one-based record from the authoritative SDF library. Keep the
  configured CSV files and reviewed job directory accessible for execution.
  A worker rechecks them before publication. The resulting source record
  contains the selected chemistry, zero-based atom mapping, sequence observed
  in each protein chain, MSA and template evidence, reviewed asset digests,
  engine and version, seed, sample, QC and confidence. The model weights,
  other library records, raw engine environment and commands are excluded.
* A selected partial ensemble requires both upstream permission and a
  nonempty `partial_ensemble_reason`. One ligand component on a separate
  chain and one coordinate model are supported. The receptor must match
  every protein atom in the complex within PDB rounding. The SDF must retain
  the indexed authoritative graph, charge and stereochemistry. Mapped ligand
  coordinates must agree within 0.002 Å. Engine B fields remain in the
  original complex and have no experimental interpretation.
* The Cofoldia selection gate checks hashes of the paired cofolded
  coordinates, SDF, atom map and QC. Campaign paths are never opened.
  It always imports the **original prediction**, including when clustering
  used minimized coordinates. A redocked member or a minimized derivative
  requires separate coordinate and chemistry validation. No parent pose is
  substituted.
* Version 1 sidecars are bounded to 64 MiB per manifest or provenance file,
  256 MiB per coordinate source or ligand library, 4 MiB per selected pose
  sidecar and 14 MiB for the combined selected evidence. Keep the published
  relative layout. A hash verifies content against the supplied record.
  Authenticate the producer and retain the reviewed inputs separately if
  provenance authenticity is required.

## Integration checks

The [producer-to-import test](../../tests/test_prediction_import.py) uses
the current prediction workflow with a synthetic engine and PoseBusters. It
checks that the ligand mapping survives inspection after the producer directory
is moved and that inconsistent ensemble evidence blocks import.

An earlier compatibility check used isolated snapshots of Fold
`cd28c17`, Core `e83313b` and MD `8b06320`. Fold's synthetic prediction and
Cofoldia clustering tests produced the published files. The three-stage
pipeline above exercised actual Core bindings with the synthetic prediction
engine. All five original cofold representatives of the campaign survived
import and reached structural inspection. The fixture intentionally lacks
protein atoms and does not test scientific prediction accuracy.
`tests/test_poses.py` also exercises a complete synthetic tripeptide, portable
preparation replay, mismatched coordinates, a changed ligand graph, bad
mappings, incomplete ensembles and conflicting campaign or audit rows.
