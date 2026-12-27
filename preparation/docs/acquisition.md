# Acquisition and shared storage

## Download in Workbench

Open **Tools → Structure preparation → PDB Download**. This tool
retrieves structures from public archives. Open existing files in
**Inspect Structure** or a compatible downstream tool.

| Input | What to do |
| --- | --- |
| **PDB IDs** | Paste `4s0v, 6tp3, 6tot` or `4s0v 6tp3 6tot`. New lines also work. Choose RCSB PDB or PDBe. For a biological assembly, use one ID and specify the assembly number. The job fetches and verifies the deposited parent automatically. |
| **Previous job** | Select a completed public PDB Search. Check the entries to download. Filtering and changing pages preserve the selection. |
| **AlphaFold DB** | Enter one UniProt accession, for example `P69905`. Optionally request the predicted aligned error matrix or specify a model ID if there are several predictions. |

Review the archive and normalized IDs before submitting. For one structure,
use **Inspect coordinates** to pass its source record to inspection. For
several structures, **Results** lists the downloads in the requested order.
The individual files and matching source records are in **Files**.

To inspect a download later, open **Tools → Structure preparation → Inspect
Structure** and choose **Previous job** for the input path. Filter by ID or
job name and select one structure. The picker lists the coordinates from each
completed download, including individual entries in a multi-ID job. It checks
the selected file against its matching record and fills in the checksum.
For assemblies it supplies the deposited parent and assembly number. For
AlphaFold DB it carries over the prediction evidence, including any downloaded
PAE. Choosing another source clears the previous selection and attachments.

## Coordinate sources

The CLI and pipelines can also pin private local files with `structure/fetch`.
Save each sample as its own YAML configuration and run
`caddforge run structure fetch -c fetch.yaml`. Run directories and job records
are managed by Core. A local source has priority. It is never uploaded or
copied into the public cache.

```yaml
identifier: 1crn
provider: rcsb
cache_dir: /shared/caddforge/coordinate-cache
```

For a collection of deposited coordinates, use the same command with a list
of IDs in the `identifier` string.

```yaml
identifier: "4s0v, 6tp3, 6tot"
provider: rcsb
```

The job validates the IDs before requesting data. Repeated IDs and
equivalent extended accessions count once in first occurrence order. Each
file must match its requested entry. If any retrieval or verification fails,
the job publishes no partial collection. On Slurm, the submission host
stages the downloads and the worker checks every file against the recorded
digest. The ordered `sources` and `source_records` collection ports use the
same `sources.csv` manifest as `structure/batch-inputs`. Each row binds the
file to its own receipt. A single `expected_sha256` applies to a single
entry only.

Inspect the `source_record`. Its SHA-256 identifies the **exact file bytes**,
including any gzip wrapper. To rerun offline, set `offline: true` and
`expected_sha256` to that digest. Use a new unpinned request with `refresh: true`
when a new archive revision is wanted. A local input can instead use
`input_path: /shared/private/target.cif.gz` with `offline: true`. A local PDB
can be read directly. An original mmCIF usually contains more identity and
experimental context.

| `resource` | Evidence and use |
| --- | --- |
| `coordinates` | Deposited mmCIF from [RCSB](https://www.rcsb.org/docs/programmatic-access/file-download-services) or [PDBe](https://www.ebi.ac.uk/pdbe/). The local path can also supply PDB. |
| `assembly` | Set `assembly_id` to a positive integer. Verify coordinates against the matching deposited parent and its operators. Use `assembly_parent` and `assembly_parent_record` with the desired `selection.assembly` to retain deposited connectivity. Local pre-expanded files require `assembly_parent_path`. |
| `ccd` | Supply the chemical component identifier as `identifier`. Pass the fetched `source` to the preparation `ccd` port. A CCD definition is chemical evidence. It cannot determine the bound microstate by itself. |
| `metadata` | RCSB entry or PDBe summary JSON. Attach with `metadata_path`. |
| `validation` | wwPDB XML. Attach with `validation_path`. Mapped measurements apply to the source observations. |
| `sifts_residues` | [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) XML with individual UniProt mappings. Attach with `sifts_path`. |
| `sifts` | PDBe JSON segments. Segment endpoints do not justify inventing per-residue offsets across insertions and deletions. |
| `structure_factors` | Reflection data where available. Attach with `structure_factors_path`. The plugin archives these files for later analysis and does not fit a map. |
| `map_2fo_fc`, `map_fo_fc` | [Phased validation coefficients](https://www.rcsb.org/news/feature/66ead31f2c751d5c77fbb706) from the wwPDB archive. Attach with `map_2fo_fc_path` and `map_fo_fc_path`. See [source density review](validation.md#source-density-review) for coverage and frame checks. |

Use the same attachments in inspection and preparation. For pipelines, the
input ports are `source`, `source_record`, `metadata_evidence`,
`validation_evidence`, `sifts_evidence` and `structure_factors`. Connect the
`source` output of the corresponding fetch stage. Attachment checks include
entry identity and available revision evidence. A download of a later
validation report is not proof of a matched experimental revision.

## AlphaFold DB predictions

The [public monomer pipeline](../examples/alphafold.yaml) uses
`provider: alphafold` with a UniProt accession and optional
`prediction_id`. It sends only the accession to the public service.
Use the [prediction API](https://alphafold.ebi.ac.uk/api-docs) to resolve
versioned URLs. The adapter reads the entity and sequence fields described
in [PDBe's API migration notes](https://www.ebi.ac.uk/pdbe/news/breaking-changes-afdb-predictions-api).
Multiple matching models require an explicit choice. Models are never
stitched across fragments. This adapter supports monomers.

Connect the `source`, `source_record` and `prediction_metadata` outputs
to the matching inspection or preparation ports and set
`source_kind: predicted`. For `include_pae: true`, also connect
`predicted_error`. The corresponding configuration paths are
`input_path`, `source_record`, `prediction_metadata_path` and `pae_path`.
The Workbench action fills these fields. A local ModelCIF can be inspected
directly with the predicted source kind when no API response is available.

The worker verifies the model ID, version, sequence, modelled range,
component identities, local and global confidence and any supplied matrix.
It archives the original ModelCIF and API response plus the optional
directional predicted aligned error matrix. The [AlphaFold DB confidence
guide](https://alphafold.ebi.ac.uk/faq) explains pLDDT and PAE. Source
pLDDT is reported separately and remains associated with the original
residue. AlphaFold DB values in the displacement column are withheld from
experimental B-factor analyses. Neither the presence of confidence data nor
a high global value establishes occupancy, oligomeric state or local
binding geometry. Keep the model's attribution, the source link, citation
and version when sharing a derivative.

The global ModelCIF pLDDT must agree with the mean local score to the
rounding tolerance of 0.011. If only the API global value disagrees,
acquisition stops with a `confidence_discrepancy` diagnostic. Compare the
actual files before proceeding. For a documented exception, supply both the
coordinate `expected_sha256` and the diagnostic's `confidence_review` with
the API response digest and both observed values. [The CDK2 example](../examples/guided.yaml)
demonstrates an exception for two exact inputs. A changed score, matching
pair, other response or other model cannot inherit this exception. The
record, inspection and review table retain both values. Local confidence,
sequence, residue identity, model version, atom-level and PAE checks still
apply.

Preserve the individual source terms. The [AlphaFold DB FAQ](https://alphafold.ebi.ac.uk/faq)
distinguishes standard prediction data from the [AlphaFold Kinome dataset](https://www.ebi.ac.uk/about/news/technology-and-innovation/alphafold-database-to-integrate-kinase-data/)
with separate noncommercial terms. This adapter retrieves single-chain
AFDB predictions only. It has no Kinome annotation or complex endpoint.
The pinned monomers used in the loop study include a [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
notice. Keep the original source, attribution, version, licence link and
a description of changes with any derivative. Structure retains the
source `_pdbx_data_usage` rows in the prediction record and labels these
as upstream terms in `_caddforge_source_notice` on derived mmCIF. A PDB
projection alone cannot carry the full record. Absence of terms in a file
does not establish permission to redistribute it.

## Cache and offline workers

The public cache separates immutable bytes in `objects/<sha256>` from records
and replaceable request aliases. Lookup checks a pin or the active alias,
then the selected read-only mirror, then the public source when online.
Selecting an index binds the entry digest before lookup. Conflicting pins
and corrupt data stop the job. A newer mirror file cannot satisfy an older
pin. Preserve the cache objects and records or retain the complete prepared
package. An alias alone cannot provide reproducibility.

To share a prefetched library without giving workers write access, mount it
read-only and choose an independent writable location for new downloads.
On a workstation with limited SSD space, use the SSD for new files only.

```yaml
identifier: 1crn
shared_cache_dir: /shared/caddforge/coordinate-cache
cache_dir: /scratch/caddforge/coordinate-cache
offline: true
```

The two cache directories must be separate. You can omit either or both.
`cache_dir` takes precedence. A hit in `shared_cache_dir` is read in place
and recorded as `shared_cache`. The job still retains its verified source
files. A pinned request looks for that exact digest in both stores,
ignoring newer aliases. A broken selected record or object stops the job.
An AlphaFold DB model and all its prediction evidence come from one store.
Local inputs bypass both stores.

An explicit `refresh: true` bypasses both caches for that lookup. Only the
writable cache receives new records. A refresh in offline mode requires
the corresponding mirror files. Use `structure/databases` prefetch from
a host with write access to update the shared collection.

Readers of complete records take no lock. On a miss, competing workers
sharing a writable cache use Core's file lock and repeat the lookup after
acquiring it. A worker stops after 120 seconds of lock contention. Shared
writers need a filesystem supporting cross-host locks and atomic rename.
For a site without shared locking, prefer read-only distribution with
per-host writable caches.

Choose directories visible to local and Slurm workers. For Slurm submission
the fetch workflow retains the reviewed response under the job directory so
an execution node can verify and consume it offline. Private inputs must be
staged by Core or made accessible in the job workspace. Remote search and a
managed archive sync still require an appropriate network-enabled host.
A live scheduler is needed to test a site's mounts, permissions and worker
environment.

The offline integration tests invoke Core's Slurm payload runner in a
separate local process. They disconnect the mirror after submission,
exercise a changed input and verify a relocated package with the
earlier worker directory unavailable. Another test interrupts the
docking derivative during publication. Core refuses to reuse a damaged
parent and resumes the failed stage after the original bytes are restored.
These tests do not submit to a scheduler.

For a small offline project, use `structure/databases` with `action: prefetch`.
Without a snapshot this fetches the listed public resources by default.
Set `dry_run: true` to preview requests without network or cache writes. Use a network-enabled
host for this example.

```yaml
action: prefetch
databases_dir: /shared/caddforge/databases
cache_dir: /shared/caddforge/coordinate-cache
prefetch:
  - identifier: 3ptb
  - identifier: BEN
    resource: ccd
  - identifier: 3ptb
    resource: sifts_residues
```

### Stage selected coordinates from a local snapshot

For a limited SSD or a disconnected worker, supply the `snapshot` digest
from [a local search or index](#optional-mirror-and-search). This selects
offline prefetch. It accepts deposited PDB coordinates only. Request CCD,
assemblies and validation evidence separately. Keep the destination cache
outside the indexed mirror and the managed database namespace.

```yaml
action: prefetch
databases_dir: /shared/caddforge/databases
snapshot: "<64-character snapshot digest>"
cache_dir: /scratch/caddforge/coordinate-cache
dry_run: true
prefetch:
  - identifier: 1crn
  - identifier: 3ptb
```

Run `caddforge run structure databases -c prefetch.yaml` and inspect
`install_report`. With a snapshot, the default preview checks the catalog,
all requested IDs and any supplied `expected_sha256` values. It leaves the
cache untouched. `unique_coordinate_bytes` counts distinct stored coordinate
files including compression. `estimated_new_object_bytes` excludes objects
already present at the expected size. Leave room for records, locks,
temporary files and filesystem overhead. This estimate checks neither
the site's quota nor the integrity of existing files.

Set `dry_run: false` to stage the exact revisions. One catalog check covers
the batch. Each source or cache hit is verified against its requested
digest and identity. A mismatch stops the job. Already verified objects
remain reusable. The job leaves the active generation and default cache
aliases unchanged and never falls back to a public provider.

After success, each `coordinate_plan` row contains a `fetch` configuration
for `structure/fetch`. Copy that object as the worker configuration. It
uses `offline: true`, the coordinate digest and `shared_cache_dir`. If the
cache has a different mount path on the worker, change that path. The
worker needs the cache records and objects but can run without the mirror
or the index. Rerun the preview to estimate remaining storage.

## Optional mirror and search

Use `caddforge run structure databases -c resources.yaml` for all six
operations. Choose a single action for each job.

In **Tools → Folding & co-folding**, open **Database Downloads** and choose an action and the
shared root under **Inputs**. **Method** shows the settings for that
action. The default status check needs no additional settings. Review
the source, destination, preview and activation choices before submitting.
If switching actions in an existing draft, remove settings specific to
the previous action before continuing. Leave `dry_run` unset to use the
selected action's default. Changing a status draft to a full archive sync
starts in preview. Check **Preview only** on the review step before submitting.

| Action | Effect |
| --- | --- |
| `status` | Report active catalogue entries, PDB100 availability and the coordinate snapshot. |
| `install` | Use the existing search database and model parameter catalogue. Configurations with a `databases` list and no action retain this behavior. |
| `index` | Read a local mirror, verify the files and publish an immutable index. |
| `sync` | Preview a managed mirror transfer. Set `dry_run: false` for a live transfer. |
| `activate` | Select a verified coordinate snapshot by its digest. |
| `prefetch` | Cache selected public resources or stage deposited coordinates from a snapshot. |

For a status query, supply only `databases_dir` and `action: status`. The
installation template from `show-config` includes catalogue and archive
settings. Omit those when requesting coordinates. Mixed requests are rejected.
Use `databases_dir` for the same root in database management, search and
fetch jobs. All three also accept `database_dir`. Supply only one spelling.
Search and fetch keep the singular field in saved jobs so existing reviews
can be replayed.

PDB100 supplies MMseqs2 templates. Experimental coordinates, validation
reports and CCD records have separate sources. The catalogue uses
`<databases_dir>/active.json`. Coordinates use
`<databases_dir>/structure/v1/active.json`. A change to one leaves the
other unchanged.

Index an existing institutional mmCIF directory with
`caddforge run structure databases -c index.yaml`. Keep the index root
outside the read-only mirror. Use flat files named like `1crn.cif.gz`
or the divided wwPDB layout.

```yaml
action: index
databases_dir: /shared/caddforge/databases
mirror_dir: /shared/wwpdb/divided/mmCIF
activate: false
build_mmseqs: false
```

Review the proposed changes in `install_report`. Activate a specific digest
with `action: activate` and `snapshot`. `action: status` reports the active
generation. An index of an external mirror pins the contents and stores
the location. It does not copy the coordinate files. Preserve old bytes if
a mutable mirror needs to support historical replay.

Managed `action: sync` is a separate, potentially very large operation. It
previews the [wwPDB rsync source](https://files.wwpdb.org/pub/pdb/software/rsyncPDB.sh)
by default. Only `dry_run: false` requests the full transfer. Check site
policy, storage, bandwidth and write permissions first. A new generation is
built in staging and verified before the active pointer changes. The
previous snapshot remains in place. Retire snapshots under your local
retention policy once their dependent projects have archived the evidence.

Index and sync jobs build isolated candidate generations. Publishing an
active pointer uses a short exclusive lock and checks the generation that
was current when the worker started. If a different writer has already
activated another snapshot, the delayed job reports `activation_changed`
and leaves the candidate available for review. The diagnostic names the
previous, current and candidate digests. Select the intended digest with
`action: activate` after comparing the changes. Readers still see complete
generations. A second managed synchronization cannot start during an
existing synchronization.

Each coordinate writer takes both a Core lock and a heartbeat lease using
the same shared-filesystem implementation as catalogue installation.
Check the site's exclusive file creation, locking and atomic rename behavior
before sharing a mirror.

If the active index fails verification, explicitly activating a separate,
verified snapshot permits rollback. The report retains the previous error
and omits the comparison against damaged contents. The damaged generation
remains untouched. Rollback of an external index cannot restore missing or
changed coordinate files from a mutable institutional mirror.

Search the active snapshot with `caddforge run structure search -c query.yaml`.

```yaml
provider: local
databases_dir: /shared/caddforge/databases
protein_name: trypsin
max_resolution: 2.5
ligand: BEN
limit: 20
```

Supported filters include entry ID, UniProt, protein name, source organism,
method, resolution, ligand identity and protein sequence. Every indexed
polymer chain remains addressable even when another entry has the same
sequence. A local Gemmi search is appropriate for small sets. For a large
index, build with `build_mmseqs: true` and install a compatible `mmseqs`
executable for build and search. Pin `snapshot` when retrieving a selected
search hit.

An implicit local search binds the active generation when you submit the
job. Local indexed fetches do the same. Replacing `active.json` while the
job is queued cannot change the candidate set. If only the execution node
can see the index, supply an explicit `snapshot` in the search configuration.
Every indexed lookup verifies the generation's manifest, READY marker and
SQLite catalog. Coordinate fetches check the exact source digest, including
on a cache hit. Metadata queries and Gemmi sequence comparisons use only
the catalog. They avoid reading the separate FASTA and MMseqs2 files over
shared storage. An MMseqs2 query verifies those files before invoking the
engine. Use `action: status` to check all index files even if no sequence
search is planned. Installation and activation also require a full index
check. Coordinate files in the mirror are checked individually on retrieval.
Slurm coordinate fetches stage verified source bytes on the submission host.

Open **Download structures** on a successful public PDB Search to see the
originating job selected under **Previous job**. Each choice represents a
single nonempty public search. The selector excludes supporting files and
local index searches. **Filter** searches the returned rows by ID, title,
method or ligand code. It uses the shared Workbench results service.

For local sequence hits the identity and query coverage
describe the same chain, chosen by highest identity then highest coverage.
The search result file retains all matching chains for each returned entry.
For an offline CLI fetch, pass the database directory, snapshot, entry ID,
file digest as `expected_sha256` and `offline: true`. A fresh search is needed to
see matches beyond the requested `limit`. Local ranking counts distinct
matches while retaining at most that many complete entries in memory.

The built-in Gemmi comparison uses a global alignment. Its identity is the
fraction of matching paired positions and coverage is the fraction of query
positions paired to a target. MMseqs2 uses local alignments and statistical
filters. Its identity is the number of identical positions divided by alignment
length, with gaps. Coverage is the aligned query span divided by full query
length. The adapter requests backtraces and uses integer counts, avoiding
the precision loss of rounded text fractions. It uses the ungapped prefilter
for up to 10,000 indexed chains to reduce memory use. Exact full-sequence
matches are always included regardless of the prefilter. Record the engine
and snapshot when comparing searches.

Optional integration checks used MMseqs2 15 against the pinned panel and
two synthetic identical chains with distinct ligands. A small local rsync
3.5 mirror verified generation changes and hard links for unchanged files.
A malformed subsequent entry left the earlier active snapshot intact.
The full public archive transfer and cluster filesystem performance remain
untested.

Set `provider: rcsb` to use the [RCSB Search API](https://search.rcsb.org/).
The service receives the query, including a supplied sequence or
`similar_ligand_smiles`. Only use public queries or data cleared for
disclosure. Search preserves the ranked identifiers, scores and original
response. It sends only the returned PDB IDs in batches to the
[RCSB Data API](https://data.rcsb.org/) for titles, experimental methods,
resolutions, nonpolymer component IDs and polymer chain labels. The result
table and **Previous job** use the same saved details. For example, search
for `Orexin` under **Protein name**, then filter the hits by method or title.

**Resolution (Å)** shows the smallest reported value in
`resolution_combined`. All reported values are retained in the search
record. A dash indicates no value, as is common for solution NMR. Search
saves the metadata requests and responses in `entry_metadata.zip`. If the
lookup fails or is incomplete, the table shows a warning and preserves the
ranked hits. Run PDB Search again to refresh incomplete or older results.
Opening saved results makes no additional public requests.

Fetch the chosen entry separately to obtain and pin coordinates. A no-content
search response is recorded as status 204 with its empty body and digest.
The search report lists zero matches and skips the metadata lookup.
