# Reading the tables

Primary tables are UTF-8 TSV files. Supporting sheets are in `support/`.
NA denotes missing or inapplicable values. A blank comparison or infeasible
model state does not imply zero effect. Table numbers follow first citation
in the v10.0 manuscript.

| Table | Contents | Supporting files |
| --- | --- | --- |
| 1 | Main ALE interface comparisons, with and without RpoB. | Rebuilt from S5 by scripts/interface_table.py |
| S1 | Source, candidate tier, structural site and label counts. Sets overlap. | Cohort accounting |
| S2 | Two classifications of the same sites per cohort. Each sums separately to its cohort total. | Mapping, matching and control reuse |
| S3 | Condition metadata counts, with denominators of 3,228 records or 553 structural strata. Labels do not establish sample-level exposure. | Metadata coverage |
| S4 | Six conditional tests per cohort, exact P and q values and resampling ranges. | S4 exact and simulated comparison, pool diagnostics and partner classes |
| S5 | Seven ALE restrictions and six outcomes per restriction. | S5 RpoB, protein exclusions, shared proteins, assembly and identity tests, pooled adjustment |
| S6 | Annotation summaries and backgrounds. | S6 term and module tests |
| S7 | Coordinates and distances for ten selected substitutions. | Three archived coordinate files |
| S8 | Nitrate capacity, cost and budget scenarios. | S8 capacity grid and model equivalence |
| S9 | Guanine uptake, growth and flux ranges. Total growth and incremental benefit use different denominators. | S9 knockouts, BioB tolerance and BTS5 ranges |
| S10 | GSE3591 processing sensitivity and paired growth-adjustment estimates. | S10 growth adjustment |
| S11 | Published experimental observations for five substitutions at three RpoB sites. Multiple studies in a row use the same order across fields, separated by a vertical bar. | Rebuilt by reproducibility/rpob_evidence.py |
| S12 | Exact PAM-matched RpoB glucose slopes per stock and descriptive reference-bound classifications. I966S has no measured slope. | analyses/rpob_scan/validation/results; Figure S8 per-panel CSVs |

The figure source-data filenames retain their archived identifiers. See
`provenance/NUMBERING.md` for the crosswalk to the v10.0 release.

## Additional sheets introduced in v9.7

The five files named `focus_*.tsv` in `reproducibility/inputs` are anonymous frequency distributions. The counts and pool files preserve the multiplicity of sites, the protein file preserves the multiplicity of protein totals, and the other two files summarize reuse and recorded partners. The value 1 in `rpob` marks the RpoB group. Rows do not link individual sites across features. The [source procedure](../upstream/README.md) describes the required original inputs.

| Sheet in support/ | How to read it |
| --- | --- |
| S2_control_reuse.tsv | Slots count assignments. Reused positions occur more than once. Slots beyond first count all subsequent assignments. Positions are identified by PDB entry, chain, residue number and insertion code. |
| S4_eligible_pool_diagnostics.tsv | Each site contributes its number of positive controls divided by 20, or the positive fraction over its entire selected tier. The latter sums give descriptive full-pool expectations. Zero-in-pool sites have no eligible positive residue. Positive-in-pool-only counts sites with no positive selected control despite a positive eligible residue. |
| S4_nearest_partners.tsv | Among 8 Å positives, split by nearest recorded partner residue. A site with a nearer nucleotide may also be near a protein. Each positive control assignment contributes 1/20 to the expectation. |
| S5_assembly_and_matching.tsv | Original and repair partition each cohort by assembly rule. Identity selects tiers 1–3 across both sources. It overlaps the source groups. Repair rows are descriptive. The remaining 24 rows have two-sided conditional tests, adjustment within six, across 24 and across 66, and protein resampling intervals. |
| S5_RpoB_by_subset.tsv | Observed minus expected attributed to RpoB, and totals after omission. New omission estimates are descriptive. A share is undefined where RpoB is absent. |
| S5_exploratory_adjustment.tsv | Original 42 restrictions-by-outcome rows with original q values and adjustment after pooling with the 24 post hoc tests. |
| S5_interface_summary.tsv | Full, exact and RpoB-excluded contrasts from the original analysis. The primary comparison has no exploratory q value. |

Table 1 is regenerated from these sheets and compared with both the TSV and the Word table. The protein intervals use the 2.5th and 97.5th percentiles of ratios with nonzero expected counts. The conditional test p values rely on a separate model of independent draws within the matched sets. A bootstrap interval and an adjusted test can therefore give different impressions of uncertainty.

Table S12 is a targeted comparison of five candidates. The eight exact stock/allele measurements are separate from other sequence backgrounds; the ninth row explicitly records I966S noncoverage. Reference classes above, within and below are descriptive, not P values. See [validation and source definitions](../analyses/rpob_scan/validation/README.md).
