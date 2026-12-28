# GPS-2M | v10.0 RpoB glucose validation

This is the finalized supplementary analysis for Figure S8 and Table S12.
The five main figures and original structural/model comparisons are unchanged.
The y-axis identifies the RpoB substitutions; sequence counts are in parentheses.

## Results and scientific decision

The deposited processed table contains 51,855 rows. We reproduced the
glucose-specific 99th percentile cutoff (919.6 reads from 691 stop-containing
sequences), then the Code 4 stop exclusion, single-mutation selection and
position cutoff (<=600): 3,175 filtered records, 1,670 selected sequence
variants, 186 synonymous sequences representing 80 amino acid labels.
The full deposited labels extend from 519 to 608; position 966 is outside that
range. All 3,340 selected stock-specific weighted slopes and mean squared
errors recalculate from the counts relative to the C135G reference, with
maximum absolute discrepancies of 4.98e-8 and 4.86e-8, respectively
(tolerance 1e-7 for printed numeric precision).

For each stock we reproduce Code 4's strict 1.5-IQR exclusion and 5,000
bootstrap normal fits, with population standard deviation (ddof=0).
The average fitted mean +/- 2.56 times the average fitted standard deviation
gives the lower/upper bounds. The original notebook is unseeded; our
deterministic implementation sets seed 20261227 for stock A and 20261237
for B, adding 1-3 for sensitivity modes. Rounded results:

| Stock | Retained synonymous sequences | Notebook archived lower/upper | Recomputed lower/upper | Untrimmed lower/upper |
|---|---:|---:|---:|---:|
| A | 165/186 | -0.01662 / +0.01055 | -0.01663 / +0.01057 | -0.03283 / +0.02802 |
| B | 170/186 | -0.01706 / +0.01298 | -0.01707 / +0.01298 | -0.03066 / +0.02639 |

Stock B also exactly reproduces the notebook's 815 above, 500 within, and 355
below classifications. Stock A yields 833, 462 and 375. Bounds are
reference-based categories, not mutation-level confidence intervals or
hypothesis tests. The threshold-resample quantiles characterize the variation
of the fitted reference bounds under this resampling scheme, not biological
uncertainty on allele effects. We do not compute new P values/FDR or call
these significance tests. Synonymous sequence records are not distinct
biological replicates.

The five preselected substitutions originate from the existing Table S11,
whose cohort membership was previously checked on HPC. They are **not** a
comprehensive exact-substitution screen of all RpoB catalogue records. For
each of the four exact focal records the archived protein reference
(P0A8V2), original and alternate codon translations, 519 residue-numbering
offset and nucleotide edits within the deposited labels agree. The four
focal constructs encode the C135G/T563T synonymous reference PAM edit and
one additional nonsynonymous nucleotide edit. This is a deposited-label
and codon-level check, not an independently sequenced full construct
alignment. Each focal sequence passed the Code 4 read threshold and the
separate Code 3 MSE <=0.1 rule in both stocks.

| Substitution | Stock A slope | Stock B slope | Original notebook rule A/B | No outlier removal A/B |
|---|---:|---:|---|---|
| E546V | +0.14705 | +0.13747 | Above / Above | Above / Above |
| I572F | -0.05225 | -0.05364 | Below / Below | Below / Below |
| I572L | +0.01629 | +0.02387 | Above / Above | Within / Within |
| I572N | +0.03159 | +0.02955 | Above / Above | Above / Above |
| I966S | — | — | Not covered | Not covered |

All four primary classifications persist when restricting the synonymous
reference to sequences containing C135G or requiring MSE <=0.1 in both stocks
before IQR trimming. E546V, I572F and I572N retain their respective directions
relative to the *point estimates* of untrimmed bounds. I572L is modest and
sensitive to reference outlier treatment. I572N is only narrowly above the
untrimmed point bounds; do not assert robustness to all possible reference
resampling choices.

The Code 4 filter yields 25, 2, 1 and 8 sequence backgrounds for E546V,
I572F, I572L and I572N (including each focal construct). E546V is above both
primary bounds in 25/25; 24/25 pass the separate MSE criterion. I572F is
below both in 2/2, but only the focal sequence passes MSE. I572L has one
sequence background. I572N is above in both stocks for 5/8 backgrounds; two
are above in A and within in B; one is below both and fails the MSE criterion.
The distribution across sequence backgrounds is descriptive, not increased
biological n. No alternative sequence was dropped to make a favorable result.

## Manuscript integration

The coauthor manuscript discusses the exact PAM-matched glucose fitness
measurements in the RpoB Discussion paragraph, with methods for the original
and sensitivity calibrations. See `figures/FIGURE_LEGENDS.md` for the released
S8 legend and `tables/Table_S12_RpoB_scan_glucose.tsv` for the focal records.

## Rebuild locally (no scheduler or downloads required)

Requires Python with NumPy, pandas and matplotlib. The tested environment:
Python 3.12.16, numpy 2.3.5, pandas 2.2.3, matplotlib 3.10.8.
See the three package pins in requirements.txt. The input folder must
contain the original files, named exactly:

- table_with_slopes.csv
- Code 3 Fitness Estimates.ipynb
- Code 4 Glucose fitness effects.ipynb

Download from the versioned record https://zenodo.org/records/8144064
if they are not already present. We do not redistribute those three inputs.
They are verified by SHA-256 (and both notebook deposited MD5 values)
before analysis. Table S11 and the archived UniProt reference are checked against their frozen hashes.

From the analysis archive or full repository root:

    bash analyses/rpob_scan/validation/run_validation.sh /path/to/input_directory /path/to/new_output
    python -B analyses/rpob_scan/validation/verify_outputs.py --rerun /path/to/new_output

Or use the unified workflow with `--rpob-source-dir /path/to/input_directory`.
Without those external files, `run_all.py` recomputes the reference bounds
from the distributed derived records, checks S12 and rebuilds S8.

To use the established HPC Python environment, set PYTHON to its executable
if its installed packages support this analysis. The script streams output
and writes a log; it does not submit a Slurm job. The Python workflow was
tested in the local pinned environment, not in the HPC environment.

## Output map

- results/validation_summary.json: fingerprints, counts, tolerances, and scope
- results/recomputed_selected_slopes.csv: original/reconstructed values and differences for every selected sequence and stock
- results/thresholds.csv: all four methods, counts, numerical thresholds, conditional resample percentiles and seeds
- results/synonymous_reference.csv: individual synonymous values and trimming/PAM/MSE flags
- results/target_sequence_backgrounds.csv: all 36 qualifying nucleotide backgrounds, both stocks, all classifications
- results/focal_allele_slopes.csv: eight exact focal slope records
- results/allele_coverage_and_sensitivity.csv: five-allele coverage and background counts, both stocks and rules
- tables/Table_S12_RpoB_scan_glucose.tsv (repo root): focal slopes and explicit I966S noncoverage; regenerated in the replay results folder
- figures/supplementary/Figure_S8.* and figures/panels/Figure_S8/ (repo root): composite and panels A–D in PNG at 400 dpi, PDF and SVG
- figures/source_data/supplementary/Figure_S8/: per-panel CSV values and thresholds (repo root)

The raw discovery workbook, private cohort linkage and full third-party
dataset are not included. Cite the source study and dataset and retain their provenance. The original third-party table and notebooks are retrieved separately. The scan data were independently
generated by the source study, not by GPS-2M, and the target sites were selected
post hoc within a known region.

## Final scope

This is solid additional allele-level validation without a new experiment.
It does not prove an altered interface, metal-specific fitness, altered
metal binding, the causation of the cohort enrichment, or independent
evolutionary origins; the source study and discovery cohorts may overlap.
No raw sequence reprocessing or cross-condition hypothesis testing is
warranted for this focused glucose statement. Other proteins still require
their existing appropriately qualified evidence. The new figure is supplementary. The manuscript and analysis distribution
use the same versioned S12 and S8. No publication or push has been performed.
