# GPS-2M • Analysis files for v10.0

**Metal proximity and structural interfaces in experimental evolution of Escherichia coli**

Start with [Table 1](tables/Table_1_ALE_interface.tsv) and [Figure 2](figures/main/Figure_2.pdf). The ratio of observed to expected ALE interface sites falls from 1.148 to 1.053 without RpoB. [Figure 3](figures/main/Figure_3.pdf) shows what the reference structures establish. [Figure 4](figures/main/Figure_4.pdf) and [Figure 5](figures/main/Figure_5.pdf) compare compensation by another route with dependence on substrate availability. Neither model comparison measures a mutant phenotype.

[Source access and limits](SOURCE_ACCESS.md) · [Table index](tables/README.md) · [Figure legends](figures/FIGURE_LEGENDS.md) · [Grouped input definitions](reproducibility/inputs/README.md)

## Check the central results without installing packages

Extract the ZIP and open a terminal in the folder containing this README. Use Python 3.12. These commands require only its standard library.

```bash
python3 -B scripts/check_manifest.py
python3 -B check_key_results.py
```

The first command checks the files against SHA-256. The second recalculates the structural comparisons, the RpoB contribution, four atom distances and the numerical contrasts in the two model examples. It prints the results and stops on any mismatch. There is no upload or network request. You can inspect the tab-separated tables and PDFs without running code.

The [reproducibility status](REPRODUCIBILITY_STATUS.md) distinguishes this derived-input replay from the upstream work needed for a complete rebuild.

## Rebuild from the distributed inputs

Use a fresh environment and a new output directory. Package installation may require network access. The reproduction script itself runs offline.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r reproducibility/requirements.txt
python -B -u run_all.py --output build/reproduction
python -B scripts/check_replay_report.py build/reproduction/run_report.json
```

For an exact-image gate in a matching rendering environment add `--require-pixel-identical` to the report check. Add `--require-deposited-counts` to require the optional RpoB source replay. Neither option implies reconstruction from raw sequencing reads.

Use `--skip-figures` for numbers only. The full run checks 12 primary and 66 exploratory structural tests, 64 resampling intervals and 7 supporting sheets. It rebuilds Table 1, recomputes the synonymous glucose reference bounds from derived records, validates S12, plots the 13 composite figures in three formats and writes `build/reproduction/run_report.json`. Differences in fonts and graphics libraries can affect the PNG comparison. Inspect any mismatch. The full report separates numerical checks from pixel comparisons.

This archive is designed to accompany the manuscript. It excludes the manuscript itself, Git history, private editorial notes and the original workbook. It starts with selected structural sites, post-exclusion pools, grouped inputs and archived estimates. It cannot regenerate the original structural atlas, experimental assignments, metabolic simulations or expression preprocessing. See [source access](SOURCE_ACCESS.md) before drawing conclusions about upstream reproducibility.

## Re-select the controls

The standard-library command below rebuilds 38,240 assignments from the two [structural input tables](reproducibility/controls/README.md). It checks primary distributions against the archived counts and compares five summaries byte for byte. The full workflow includes this check. Use a new output directory each time.

    python3 -B -S reproducibility/rematch.py --out build/controls_check

[Source verification](upstream/README.md) explains how to retrieve the exact public Dataset S5 separately. The public file and the historical workbook agree across all populated worksheet values. Neither the workbook nor individual experiment labels are needed for rematching.

## Experimental context for RNA polymerase

[Table S11](tables/Table_S11_RpoB_experimental_context.tsv) connects five previously studied single substitutions to three public ALE positions. Run the following from the repository root with a new output directory.

    python3 -B -S reproducibility/rpob_evidence.py --out build/rpob_check

This check reproduces the structural assignments from the same control pools and joins them to the cited study descriptions. [Evidence and source checks](RPOB.md) explain the different backgrounds and the optional check against the public source files. The primary P values and adjusted values in Tables S4 and S5 do not use these examples.

## Exact glucose-scan replay (optional external input)

[Table S12](tables/Table_S12_RpoB_scan_glucose.tsv) and [Figure S8](figures/supplementary/Figure_S8.pdf) provide a targeted experimental glucose-fitness comparison. The default offline workflow repeats the threshold calibration from included derived measurements and checks classifications and plots. For a complete replay from deposited counts, obtain the three exact files from [Zenodo 8144064](https://zenodo.org/records/8144064), with the names and hashes in [the validation guide](analyses/rpob_scan/validation/README.md). Then run:

    python -B -u run_all.py --rpob-source-dir /path/to/downloaded_files --output build/full_replay

This optional replay recalculates 3,340 slopes and fitting errors. No raw sequencing or full historical pipeline rebuild is claimed. Three of four measured focal substitutions retain their classifications using the wider untrimmed point bounds; I572L is sensitive to trimming. I966S is unassayed. These are reference-relative fitness measurements, not tests of metal binding or physical interactions.

## Cite the release

See CITATION.md and the source DOIs in SOURCE_ACCESS.md. This v10.0 candidate does not yet have a public version-specific DOI.
