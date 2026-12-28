# Release scope and provenance

Version 10.0 reconciles the manuscript, all thirteen figures and thirteen primary tables. Table S12 and Figure S8 reproduce four exact PAM-matched RpoB substitutions in two glucose stocks, with synonymous-reference calibration sensitivity and I966S noncoverage. The original 12 figures and their structural/model data are unchanged. The default workflow recomputes reference thresholds from derived records; a separate optional input route repeats 3,340 fits from deposited counts (not raw sequencing). See [validation](../analyses/rpob_scan/validation/README.md).

Version 9.11 adds the selected RpoB experiments in Table S11. The primary test families, cohorts and figure values are unchanged. No new raw expression analysis or DMS scan is claimed.

Version 9.10 identifies the public Dataset S5, records equality of worksheet values, and supplies the post-exclusion pools for independent rematching. The primary numerical results and illustrations are unchanged.

Version 9.9 adds the Dataset S5 attribution and an aggregate comparison against the earlier GPS-2M data. The numerical inputs, figures and tables are unchanged from v9.8.

Version 9.8 retains the v9.7 numerical data. The accompanying [source map](../SOURCE_ACCESS.md) separates reproducible calculations from original input access. The new standard-library check reads archived outputs to compare the incremental growth change between the two positive uptake limits. No new optimization or experiment was conducted.

## Earlier analyses

Version 9.7 updates v9.6 with matched assembly and amino acid restrictions,
protein influence, control reuse, complete-pool diagnostics and nearest
partner classifications. See [scientific revision](SCIENTIFIC_REVISION.md) and
[reconstruction](../upstream/README.md) for source requirements and boundaries.
The v9.5 review text built on v9.4. Cohort assembly-source coverage is
reported from the author’s HPC output. Structural methods were updated
from fingerprint-matched original atlas scripts. The interface outcome
is an inter-copy polymer proximity proxy. The original primary results are unchanged.
See STRUCTURAL_METHODS_REVIEW.md and ATLAS_SOURCE_REVIEW.json for scope.
Supplementary IDs follow first citation; see NUMBERING.md. Data availability
and author-confirmation fields remain for completion.

Stage 8 terminal output reported PASS, zero distribution differences, and
Slurm job 24625628 completed with exit code 0. The optional audit script
reconstructs control selection independently while sharing the archived
coordinate preparation. It does not validate biological independence or
rebuild the atlas.

## Inputs and outputs

The bundled `reproducibility/inputs/matched_counts.tsv` contains grouped
counts sufficient for the exact conditional tests. The resampling totals
contain anonymous group contributions. Figure source data and table support
sheets are frozen analytic inputs. The table dictionary and manuscript
Methods describe denominators and selection rules.

## Upstream work outside this release

Recreating the atlas requires the original structure retrieval and assembly
processing code, its versioned PDB inputs and mapped mutation records.
Three original scripts are bundled as text snapshots for inspection. The
separate atomic validation source is fingerprinted but not bundled.
Rebuilding source tiers and public masks requires the original source
classifications and access terms. Re-running the metabolic calculations
requires the exact model, medium bounds, solver and analysis scripts.
Reprocessing expression data requires the source files and original
processing code. These assets were not all available in the release build
environment. The original HPC checkout remains the source of record.

The historical upstream audit expects the original archived script and inputs
at the relative paths encoded in the script. It does not call the original
matched-control selection function. It uses the original preparation functions
for coordinate normalization and case preparation.

## Release verification

Run `python -B scripts/check_manifest.py` before editing the distributed
release. After intentional reviewed changes, run
`python -B scripts/make_manifest.py` and commit the updated manifest.
The manifest excludes itself and local build and environment directories.

## Figure quality revision

Figure layouts and labels were revised without changing the frozen analytical inputs. Figure 3 views are rendered from the three bundled mmCIF files with Blender, using the reference residues and deposited cofactors. Local close-ups show projected reference atoms and only the measured metal atoms as vectors, with paired solid lines linking each region to its detail. See FIGURE_QUALITY.md and STRUCTURE_VIEWS.md for the regeneration steps and scope.

## v9.6 layout revision

The editable manuscript moves the unchanged figures to individual pages and
collects their legends after the references. No scientific analysis or figure
content changed. The editorial assessment is shared separately for private
author review.
