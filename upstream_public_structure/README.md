# Public-mask structural matched-control replay

This workflow reselects matched controls for the 553 primary ALE, 135 extended-sensitivity ALE and 1,359 LTEE sites, using the original matching algorithm and a frozen public/LTEE mutation mask. It recalculates six outcomes for each cohort and compares all 18 results to the archived Stage 4 public-mask analysis. The archived Stage 4 test uses 20,000 Monte Carlo draws and adjustment within six outcomes per cohort; manuscript p and q values from other test settings may differ. This is a replay of that public-mask sensitivity, not a replacement for the complete manuscript analysis.

## Run

Python 3.12 and the direct dependencies in `requirements.txt` were used for the portable replay. Install these in a virtual environment and run:

    python -m pip install -r requirements.txt
    python -B -m unittest discover -s tests -v
    python -B run_structure.py --output /path/to/a/new/structural_results.tsv

Choose a new output file outside this package. Inputs and scripts are SHA-256 checked. All observed counts, expected counts, enrichment ratios, Monte Carlo p values and six-test q values are checked against the archived Stage 4 results. The dependency list pins direct packages, not every transitive dependency.

## Data and scope

The frozen inputs contain selected public/LTEE case sites and residues on their relevant PDB chains. The mutation-exclusion flag is based only on public ALE or LTEE cases, including public/LTEE sites outside the selected cohorts on those chains. Historical event-count and cohort metadata not used in matching have been replaced with neutral placeholders. The mixed source table, private source IDs, historical private-only mutation mask, and old global-mask comparison are not distributed. Original structure selection may nevertheless have been influenced by the historical dataset, including private observations; this public-mask test does not remove that selection effect.

The input residue universe and case mappings were prepared from the existing structural atlas; this package does not rebuild the atlas from raw PDB assemblies or independently reconstruct cohort-to-structure mapping. The archived public-mask replay was also rerun on the HPC from the original atlas and source metadata and matched all 18 outcomes. The source Stage 4 script SHA-256 is `330be85e6ecdb3df18e7b9980400185c2830d59fdb3c148eccc05ff810a92fdc`; the matching functions were extracted from the original Stage 8F2 script, SHA-256 `5e1869c8dde5e74f59e6d6dc18fed353855320a06b0109c46c618599849a8c10`. See `manuscript_reproduction/SOURCE_ACCESS.md` for source attribution and third-party data terms.
