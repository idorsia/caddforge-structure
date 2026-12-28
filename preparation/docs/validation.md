# Optional geometry and hydrogen analyses

These checks operate on a verified package. They never substitute an engine's
PDB for the reviewed model. The reference protein states and link evidence
remain in the parent. An assessment job can succeed and report an incompatible
proposal. It has no prepared structure or downstream receptor output.

## Optional environments

The main worker needs all the readers required for the parent, including MD
when the parent has repair evidence. Use separate, trusted interpreters for
these optional programs. The pilot used Python 3.11, [CCTBX 2025.11](https://pypi.org/project/cctbx-base/2025.11/)
and [PDB2PQR 3.8.0](https://pypi.org/project/pdb2pqr/3.8.0/). An operating system
or Python ABI without a compatible binary requires a different environment.

Install the corresponding `validation` or `network` extra in that environment,
or install the named engine alone there. The isolated programs use Python `-I`.
Configure absolute paths on the **execution host** or use the current
interpreter by leaving the corresponding variable unset.

```bash
export CADD_STRUCTURE_CCTBX_PYTHON=/trusted/cctbx/bin/python
export CADD_STRUCTURE_PDB2PQR_PYTHON=/trusted/pdb2pqr/bin/python
```

CCTBX reference data are separate from the wheel. The following procedure
reproduces a **limited pilot subset** for the tested protein components.
Review the source terms before downloading or distributing data.

* The Richardson Laboratory at Duke University provides the
  [Top8000 grids](https://github.com/rlabduke/reference_data/tree/7b0c33dd2885380f44c49ede639d84d5e87abad9/Top8000).
  Credit David C. Richardson, Jane S. Richardson and contributors. The
  repository includes the [CC BY 4.0 terms](https://creativecommons.org/licenses/by/4.0/).
* The [CCP4 monomer dictionary](https://github.com/MonomerLibrary/monomers/tree/0af022bf6f7c401d59c7bf106e6709fc5f57c3d4),
  [GeoStd restraints](https://github.com/phenix-project/geostd/tree/2ca564e43779abf48c02b0025658b05b6645ffea)
  and [wwPDB CCD](https://www.wwpdb.org/data/ccd) are independent sources.
  Check their individual distribution terms and retain applicable notices.
  CADDForge ships only [the pilot identifiers and SHA-256 checksums](../benchmarks/validation_data.json).

From the Structure distribution, point the following at a new, trusted
directory visible to CCTBX. For the Linux virtual environment used here,
`chem_data` was directly under the isolated environment prefix.

```bash
python benchmarks/validation_data.py /trusted/cctbx/chem_data --fetch
python benchmarks/validation_data.py /trusted/cctbx/chem_data
"$CADD_STRUCTURE_CCTBX_PYTHON" -I -m mmtbx.command_line.rebuild_rotarama_cache
```

The first command retrieves plain reference files. It refuses to update a
populated directory or substitute another revision. The second command
verifies those files offline. Build the rotamer cache locally in a trusted
installation. Never load untrusted Python pickle caches. Check that CCTBX's
library search paths resolve the same dictionaries when jobs run. An unrelated
`MMTBX_CCP4_MONOMER_LIB` override can bypass GeoStd. A pilot subset cannot
provide restraints for arbitrary ligands. Use a separately tested complete
library for other chemistries. The worker records versions and relevant
dictionary hashes where discoverable. These are evidence of available files,
not proof that an engine used every definition.

## Protein geometry

Add `geometry_checks` to `structure/inspect` to examine a selected source or
candidate before preparation. The same checks are available in
`structure/validate` after preparation or refinement. The empty list leaves
the optional worker disabled. An inspection can still run if the requested
worker is unavailable. Unresolved model, assembly, conformation or link
choices require a new inspection before assessment.

```yaml
bundle: prepared.zip
geometry_checks: [ramachandran, rotamers, peptide_omega, cb_deviation]
```

CCTBX receives a temporary protein PDB, with aliases and a map back to the
model. Check `inspection.geometry` or `validation_report.geometry` for
excluded residues, unassessed sites, heavy-atom origins, native scores and
labels, atom occupancy warnings and outliers. Inspect the flanking residues
as well as new sites because a torsion can involve both. An observation
at a retained residue may already be present in the template. A
missing engine, unavailable data or a crashed worker leaves the affected
assessment `untested`. An empty set of observations has its own status.
A non-trans peptide flagged by the engine can be an authentic cis proline.
There is no composite MolProbity score or automatic repair.

## Hydrogen networks

`structure/hydrogen-network` requires a package with MD placement and the
associated protein states and links. Run a separate job for each engine.

```yaml
bundle: prepared.zip
engine: pdb2pqr
scope: complex
```

The default `complex` uses the full selected model. Explicit `receptor` omits
the reference ligand. Interpret the two contexts separately. See
[the independent-branches example](../examples/network.yaml) for a small
generated complex. The example analyses its hydrated receptor.

| Engine | Measurement and limitations |
| --- | --- |
| `pdb2pqr` | Compare AMBER runs with `--nodebump`, with and without `--noopt`. No pKa method is requested. Inspect the [optimization algorithm](https://pdb2pqr.readthedocs.io/en/latest/using/algorithms.html), the warnings and the independent control. A retained component may lack an engine definition. PQR charges and topology are never imported. |
| `reduce2` | Request preservation of existing H, terminal treatment at the first residue in each chain and flip suggestions. Map force-field aliases on a private copy. Check actual changes, including the proposed exchange of amide or imidazole positions. Never assume the preservation option kept every site. |
| `probe2` | Record native condensed directed contacts for positive-occupancy sites, including water pairs. Ordinary van der Waals contacts are suppressed. A phantom water hydrogen has no source atom identity. Counts include directions and contact classes and cannot be compared to a clashscore. |

Proposals use PDB precision. Matching requires the projected component
location, insertion code and atom names. A complete terminal ammonium group
can map `H1` to `H` if attachment is independently verified. Record missing
and extra sites, changes in attachment or protonation, metal and ligand
movement, observed H/D changes and link differences. An apparent flip
requires matching identities and elements. For each exchange pair, both
cross distances must be shorter than either atom's own displacement. A
histidine requires both ring pairs to meet this test. The atom names are
never swapped automatically.

When a possible flip occurs, open **Orientation review** in the results.
Each local view shows the reviewed input and the unaccepted proposal in
the same frame. It includes any residue within 4 Å of an exchanged heavy
atom in either structure. The table lists the distance to each original
position and the changed contact candidates. Missing and additional sites
appear separately, including water hydrogens. The full proposal's
compatibility warning applies even if one environment looks reasonable.
Each proposed position is labelled modelled for display. No proposed
heavy-atom coordinate enters a prepared package.

`orientation_review` in the network report contains the site IDs, the
reviewed variant when present, and indices into the proposal's
`contact_candidates` lists. The comparator is the analysis input. For
PDB2PQR, consult the separate `optimization_delta` before attributing
any difference to optimization. The first 32 local comparisons can
include two mmCIF scenes each, limited to 128 residues and 3,000 sites
per scene. The numerical evidence remains available for larger cases.

The contact deltas are a geometrical screen on distinct residues using the
water module's N/O/S, distance and explicit D–H···A angle rules. They
do not determine acceptor chemistry, compute interaction energies or ensure
that all contacts are possible simultaneously. A new position receives no
experimental support from the observation at the old position.

## Reviewed rotations on a child revision

Run `structure/hydrogen-network` with `engine: pdb2pqr` and
`scope: complex` before refinement. Review the control, the complete
proposal, any warnings and `hydroxyl_review`. Workbench offers
**Review hydroxyl rotations** only for eligible results. Open a site
in the common Mol* panel to compare the two H positions in a 4 Å display
environment. Choose sites individually and enter a reason for each.
The result action starts with an unchanged copy of the verified input.
No site is preselected.

For a pipeline, bind `prepared_package` from the prepared parent
and `network_report`, `network_control` and `network_proposal` from
the same analysis into `structure/derive`. A comparison control on
[1ROB](https://www.rcsb.org/structure/1ROB) used these settings.

```yaml
purpose: comparison
hydroxyl_edits:
  "md:A:100:HG1": "Test transfer of the modelled Thr100 hydroxyl orientation"
```

The worker compares the full control and proposal atom by atom. The
unoptimized control must preserve all sites and coordinates. An identical
omission of connectivity records in both PDBs is allowed **only for the
differential analysis**. Both PDBs remain unsuitable as replacements.
The difference may contain only rotations of modelled Ser, Thr or Tyr
hydroxyl H atoms on unchanged donors. Any heavy-atom edit, change in
proton attachment, observed isotope movement, metal-containing model,
different missing links or other unsupported change stops the transfer.
Review the engine's treatment of the surrounding groups. In particular,
the presence of C2P in the input does not mean PDB2PQR recognized it.

Only the azimuth around the C–O axis is taken from the proposal. The
native O–H length and C–O–H angle stay fixed. The table reports the
resulting offset from the optimizer's position. On the pinned control,
Thr100 HG1 rotated 149.01° with a 0.161 Å offset. The worker rechecks
the combined edits, rejects another site within 1.30 Å of a moved H
and compares the original and final candidate contacts. This proximity
test is a veto for ambiguous or overlapping sites. It is uncalibrated for
interaction quality. The package retains both engine outputs, software
and dictionary evidence, contact changes, chosen coordinates and reasons.
Validation repeats the transfer independently of the external interpreter.

One set of rotations can be selected per branch. Settle the water
inventory first and analyze that exact package. If the environment changes
later, reassess the orientation. Neither the engine difference nor an
accepted rotation certifies that a hydrogen network is physically optimal.

## Reproduction controls

The opt-in tests use the [pinned public panel](../benchmarks/README.md).
Run `tests/test_geometry.py` and `tests/test_experimental.py` with
`CADD_STRUCTURE_FIXTURES` and both interpreters set. These observations
come from one CPU installation. Orientations and times can vary by build,
input revision and runtime.

| Model | Ramachandran | Rotamers | Non-trans peptides | Cβ deviations |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 0 / 44 | 0 / 37 | 0 / 45 | 0 / 42 |
| Prepared 1ROB | 0 / 122 | 6 / 109 | 2 / 123 | 14 / 121 |

Each cell gives native flags over assessed residues or peptides. The two
non-trans bonds in 1ROB precede Pro93 and Pro114. The 1ROB control used the
specific histidines, neutral C2P graph and hydrated revision in the transport
test. These inputs exercise the software and do not establish the active
chemical microstate.

| 1ROB analysis | Engine wall time, excluding package replay | Observed differences |
| --- | ---: | --- |
| PDB2PQR, complex | 2.3 s optimized run, plus a separate control | 31 hydroxyl H positions changed relative to the control. The output lost all 242 projected connections, and the program warned of missing C2P support. |
| Reduce2 2.14.0, receptor | 15.6 s | Candidate Asn flips at A:24, A:27, A:94 and A:103 moved 16 heavy atoms. The program dropped 202 water H atoms, changed the proton-bearing site at His105 and added a second ring proton at His12. |
| Probe2 4.11.0, receptor | 24.8 s | 1,799 directed contacts mapped, including 492 `hb`, 1,195 `so` and 112 `bo` records. |

As a negative control, the same CCTBX wheel with
[a different GeoStd revision](https://github.com/phenix-project/geostd/tree/eab607f58b6df908b248afc5ff7a2ed21df8945f)
failed to recover the Lys1 HB3 neighbour in Probe2. Reduce2 in that
combination omitted 357 original hydrogen names. Record dictionary revisions
alongside engine versions when interpreting these results.

## Crystal packing

In `structure/inspect` or `structure/validate`, open **Crystal packing**
and set `crystal_contact_radius_angstrom`. For example, use `3.5` to
inspect neighbours within 3.5 Å. The setting is optional, with a range
of 1–6 Å. It needs only Gemmi. Use a deposited X-ray or neutron model.
For a biological assembly, start with the asymmetric unit and request
the assembly in the selection. Avoid pre-expanded assembly files.

**Crystal contacts** shows the deposited coordinates and complete
contacting residues in their crystallographic images. These images have
distinct `xtal_` labels. A row reports one directed contact from a
retained experimental heavy atom to a symmetry or lattice image of
another deposited observation, including other images of the same atom.
Examine **Own image** rows for possible special positions. Both directions
of an interface can appear. Distances refer to the original deposited
frame even after assembly expansion or refinement.

Read `crystal_contacts.json` for the exact target and partner IDs,
coordinates, occupancies, alternate labels, fractional operation,
integer cell translation and corresponding selected instances.
One deposited target can occur in multiple assembly copies. It is
queried once. The partner search includes alternates, other chains,
waters and components omitted from the selection. Hydrogen isotopes
and zero-occupancy atoms are excluded. The result can therefore contain
mutually exclusive observations. Overlap with a lattice image alone
cannot establish whether an interface is biological.

The worker checks fractional transforms and cell compatibility before
using [Gemmi's neighbour search](https://gemmi.readthedocs.io/en/latest/analysis.html#neighbor-search).
The search radius must be smaller than every cell height. Unsupported
settings, incomplete transforms or additional noncrystallographic images
require review. Very large searches stop with a capacity diagnostic.
The report is available even when the scene exceeds its preview limit.
No contacts and an unavailable frame are distinct outcomes.

The contact view is for visualization only. It contains no reusable
receptor. Crystal contacts stay separate from the prepared model, the
assembly interaction tables, water decisions and readiness gates.
The [water conservation study](conservation.md) uses the same image
search to flag potentially confounded observations.

## Source density review

Fetch `map_2fo_fc` or `map_fo_fc` by entry ID, as described in the
[acquisition guide](acquisition.md). Supply the coefficient CIF files to
inspection and preparation. Structure archives their exact bytes. A
`structure_factors_path` alone is for archival only. The
[wwPDB validation maps](https://www.rcsb.org/news/feature/66ead31f2c751d5c77fbb706)
use model-derived phases. They cannot independently prove an atom identity,
water importance or the exact coordinate revision. Compare revisions and
the original experimental validation evidence before drawing conclusions.

Supported input has one deposited X-ray model in a standard crystal frame.
Choose `selection.assembly: deposited`. A chain subset remains in that
frame. An expanded assembly, unverified symmetry setting, nonstandard
fractionalisation or conflicting entry/cell requires separate review.
Each file must contain a single merged reciprocal asymmetric unit with the
matching `pdbx_FWT` and `pdbx_PHWT` columns or `pdbx_DELFWT` and
`pdbx_DELPHWT`. A pair of missing values is counted as unavailable.
Partial pairs, duplicate indices and invalid coefficients are rejected.
The worker supports at most one million listed reflections and a full-cell
grid of at most 67,108,864 points.

[Gemmi's Fourier transform](https://gemmi.readthedocs.io/en/stable/hkl.html)
uses the amplitudes and phases in degrees at sampling rate 4. The periodic
XYZ grid has fractional origin zero. Structure samples the result by
[trilinear interpolation](https://gemmi.readthedocs.io/en/stable/grid.html)
and reports the difference from the full-cell mean divided by its RMS
deviation. Original heavy atoms with positive occupancy receive a sample
at their deposited position. Source water readings stay associated with
that position through later edits. Unobserved and modelled coordinates
receive no inferred density evidence. Neither map selects waters for removal.

Open the **Source density** table or the individual water details.
`model.metadata.experimental_evidence.density` in the model JSON records
the per-site coordinates and measurement context. Enable
`export_density_maps: true` on `structure/validate` to generate full-cell
CCP4 files for an external map viewer. Export preserves the original map
scale and verifies the frame and sampled values after reopening each file.
The Workbench table displays values in RMS units.

To reproduce the [3PTB example](../examples/density.yaml), add `--density`
to the [pilot staging command](../benchmarks/README.md). Copy the example
YAML to the fixture directory and run
`caddforge run pipeline run -c density.yaml` there. The example uses the
staged inputs without network access. Its residue choices are test cases.
An independent trigonometric control in `tests/test_density.py` checks sign,
scale and periodicity, including a missing coefficient pair.
