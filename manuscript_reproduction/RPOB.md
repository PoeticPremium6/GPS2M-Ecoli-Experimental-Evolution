# Experimental observations at RpoB positions

## What is counted

Each row of Table S11 is one position in UniProt P0A8V2 (5UAH, chain C). One of the three positions has three studied amino acid changes. Another was assayed in two studies. Count the site only once. Where there are two studies, a vertical bar separates the corresponding fields in matching order. Reference positions, authors and measured endpoints were curated from the sources below. This was a targeted literature comparison, not a systematic estimate of assay coverage.

| Study | Source | Interpretation |
| --- | --- | --- |
| [Utrilla et al.](https://doi.org/10.1016/j.cels.2016.04.003) | [GSE59377](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59377) | E546V was reconstructed. Four expression samples span distinct settings. The published growth, expression and metabolite observations come from the study. |
| [Rodríguez-Verdugo et al.](https://doi.org/10.1093/molbev/msv228) | [PRJNA291128](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA291128) | In REL1206 the reference comparison was a change in expression toward the ancestral state. Single mutants were assayed in duplicate. Sequencing runs may share a biological sample. Evolved clones are separate. |
| [Dalldorf et al.](https://doi.org/10.1128/msystems.00305-24) | [GSE227624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227624) | In MG1655 the readout was transcriptome allocation. The I966S exception concerns the glucose comparison. Samples include two settings and biological duplicates. |

The endpoints cannot be pooled. Assaying an evolved substitution in a new strain gives evidence about its phenotype. It does not supply an independent evolutionary origin. The studies did not measure the physical consequence of each substitution for the atlas-defined contact. Some source collections and investigators overlap with the GPS-2M work.

## Reproduction

The standard workflow rebuilds the site-level evidence sheet. The primary public ALE input contains 67 RpoB positions. From the original control pools, the selected positions have 2, 5 and 8 positive controls out of 20 respectively. Two of three observations meet the interface criterion with 0.75 expected. The selected contribution is 1.25 out of 15.65 total excess sites in RpoB. This descriptive calculation depends on the selection of examples. It is not a causal fraction or a significance test.

[Source manifest](reproducibility/inputs/rpob_evidence.json) gives study observations and exact URL and SHA-256 pairs. The compressed inputs, original XML and source workbook are excluded. For an optional check, retrieve the listed files separately, keeping the keys as local filenames, then run with openpyxl installed.

    python3 -B upstream/check_rpob_records.py /path/to/local_inputs

The checker requires the exact bytes of the original downloads. Repacked gzip files and updated database records may need review. It checks published workbook membership by b3987, both amino acids, position and reference sequence, plus sample labels, dimensions and article identifiers. Interpretation of the original publications remains a manual step. The source-system row-to-retained-site crosswalk passed the author-side audit (provenance/HPC_REPORTED_9_11.json); the raw linkage is not distributed.

## Glucose scan (Table S12; Figure S8)

The separate [targeted scan reanalysis](analyses/rpob_scan/validation/README.md) reproduces the deposited glucose fitness slopes and synonymous-reference bounds for four exact PAM-matched substitutions. I966S is outside the scanned region. We do not impute unassayed effects, infer independent evolutionary origins, prove metal-specific fitness or assume physical contact changes. The two library stocks and alternate nucleotide backgrounds are distinguished explicitly.
