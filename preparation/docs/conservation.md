# Comparing deposited water sites

Use `structure/align` for two raw structures or verified prepared packages.
For state-stratified observations across diffraction experiments use
`structure/water-conservation`. This analysis is read-only. It cannot retain,
protect or remove waters in a preparation.

Start with the [benchmark panel](../benchmarks/README.md). Copy
[the two-crystal example](../examples/conservation.yaml) alongside the
pinned 1ROB and 1IZR files and run

```bash
caddforge run structure water-conservation -c conservation.yaml
```

Supply one full deposited PDB or mmCIF per `member_paths` entry and a
matching `comparisons` record in the same order. Enter the accession, a
reviewed state label and the member-to-reference protein chain mapping.
Choose alternate conformations explicitly. Provide the resolution limit
and maximum local Cα RMSD for this comparison. The example settings are
illustrative. Consider construct, mutations, ligands, pH, method, resolution
and solvent modelling when grouping experiments.

## How to read the report

The reference defines the water sites. Only the other distinct entries
contribute to counts. Each site is evaluated separately for every entry.
In Workbench open **Crystal comparisons** and choose the member PDB
accession in **Recorded source / profile**. Use the group controls to
page through larger collections.

1. Globally align mapped chains and superpose matched Cα atoms. Record
   chain identity, coverage, residue correspondence, matrix and translation.
   Unresolved selections or failure to establish this alignment stop the job.
2. Compare oxygen sites within the specified distance in the common frame.
   Both directions must identify a unique partner. An oxygen within the
   radius of two reference sites cannot support both assignments.
3. Compare the union of protein residues within `local_radius_angstrom`
   of the reference site in each crystal. This uses all protein heavy atoms.
   Require compatible amino acids, complete local protein coordinates,
   matching nearby nonprotein component inventories and at least three
   non-collinear mapped Cα sites in each structure. Compare the local Cα
   RMSD in the global frame. The structures are never refitted to individual
   water positions.
4. Map the reference site back into the member's crystal frame. Screen
   both sites for heavy atoms from symmetry copies or periodic images
   within 3.5 Å using Gemmi and the original crystal observations. This
   conservative check includes other alternate conformations. Explicitly
   recorded crystal contacts and unresolved comparisons remain inspectable.
5. Count **observed** and **not observed** over **evaluable** comparisons.
   Separate **unevaluable** sites with reasons, including poor or unknown
   resolution, method changes, uncertain water occupancy, missing protein
   anchors, symmetry contacts and ambiguous correspondence. A completely
   water-free model supplies no negative observations. Partial positive
   occupancies remain labelled. Experimental detection and refinement
   limits can account for a missing site.
6. Report common protein contact partners and recurrence of each reference
   water pair with an oxygen separation of 2.3–3.5 Å. A comparison contributes
   to a pair only when both sites are evaluable. These are proximity
   candidates. Direction, simultaneous hydrogen bonding, residence time
   and thermodynamics require separate evidence.

The JSON report retains member digests, selections, state labels, settings,
fit evidence, candidate edges and exclusions. Workbench provides an
occurrence table, water pairs and a separate overlay for each comparison.
No importance score or universal quality threshold is inferred.

## Example observations

Using the pinned files, Gemmi 0.7.5 and the example settings, 14 of 23
evaluable reference sites had unique counterparts. The other 78 of 101
reference sites were excluded from the denominator. Remote 1ROB water
A:130 matched 1IZR A:143 at 0.35 Å after superposition. The eight local
Cα positions had an RMSD of 0.34 Å. The two sites shared five protein
contact partners under the stated geometric criterion. This is one
comparison between different states and cannot establish population
frequencies or a reason to delete another water.
