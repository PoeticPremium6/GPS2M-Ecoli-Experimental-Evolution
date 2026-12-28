# Structural methods source review

The v9.4 and v9.5 Methods were checked against the fingerprint-matched original
Stage 8F1, 8F1R, 8F2 and 8E scripts captured from the HPC checkout. Three
source snapshots are bundled as text in `upstream/archived_source/`. The
separate Stage 8E source is fingerprinted but not bundled. The audit verified all six required
script and atlas fingerprints and the reviewed atomic validation script.

## Assembly selection

The repair script builds each annotated assembly from model 0 using the
provided generators and operators. It selects the earliest annotated assembly
containing all target source chains for the PDB entry, with case-insensitive
chain matching. If no candidate covers all targets, it uses the asymmetric
unit and labels that recovery fallback. The selection does not rank candidates
by biological validity. The original, pre-repair builder instead took the first
annotated assembly when available. The repair rejects structures with more
than 750,000 polymer heavy atoms. The code does not independently enumerate
a crystal lattice. Assembly operators can include symmetry transformations,
and an asymmetric-unit fallback may include crystal contacts.

Source locations: analyze_stage8f1r_repair_shard.py, select_assembly
(lines 152–266), analyze_pdb_repair (302–403); base builder
analyze_stage8f1_assembly_shard.py, build_assembly_copies (167–271).

## Contact and metal definitions

The base code excludes H, D and blank element names. It does not explicitly
filter occupancy or alternate conformers. Its polymer classification accepts
Gemmi polymer entities or a list of amino acid residue names. It is not
restricted to proteins. The interface distance is the minimum heavy-atom
distance to a different copy's polymer atoms, including copies of the same
source chain. Flags use ≤5 and ≤8 Å. The nearest transition/cofactor metal
distance is the minimum to Fe, Zn, Mn, Cu, Co, Ni, Mo, W or V across the
selected assembly. Distances and flags are reduced separately across target
copies. A positive flag does not demonstrate a physiological interaction.

The repair joins sites to the residue universe on PDB entry, chain and
residue number without insertion code (repair script, lines 412–424).
Downstream preparation uses insertion codes and can recover a unique residue
number. Sites with insertion codes or duplicate mappings warrant inspection.

The atlas also records partner-to-metal context. Stage 8F2 instead
recalculates the combined outcomes as the site-level 5 Å interface flag AND
the site-level residue-to-metal distance ≤8 or ≤10 Å. Those conditions can
be satisfied by different copies. The ≤3 Å category is geometric and does not
establish coordination. Missing distances fail thresholds. Missing interface
flags are normalized to zero in preparation.

Source locations: analyze_stage8f1_assembly_shard.py, is_polymer_residue
and heavy_atom (62–71), materialize_residue (274–304), analyze_selected_chain
(420–668), copy aggregation (673–803); run_stage8f2_matched_null_statistics.py,
derive_structural_features (189–236).

## Cohort coverage

The author ran the read-only cohort check on the original HPC checkout.
All 553 public ALE and 1,359 LTEE site IDs were found once and mapped.
The original annotated-source label covered 516 ALE and 1,271 LTEE sites.
The target-chain-coverage repair label covered 37 and 88 sites, respectively.
No linked site carried an asymmetric-unit fallback label. These are source
labels, and do not establish physiological validity.

The reported interface and metal counts agree with the corresponding
observed counts in Table S4. The initial coverage check compared observations alone. The v9.7 analysis
adds source-specific expectations and sensitivity tests in Table S5. See
[scientific revision](SCIENTIFIC_REVISION.md) and [reconstruction](../upstream/README.md). The two selection rules may affect
ascertainment. See ATLAS_COHORT_COVERAGE_REPORTED.json for the reported
aggregates and run `python -B scripts/check_atlas_coverage_report.py` to check
their consistency with the release tables. To repeat the original HPC
lookup, run `python -B upstream/check_atlas_coverage.py --root /path/to/GPS2M`.

## Fingerprints

See ATLAS_SOURCE_REVIEW.json for the verified source and atlas SHA-256 values.
The full original source snapshot can be captured from the original checkout using
upstream/capture_sources.py. Review historical code for sensitive paths before
sharing it.
