# GPS-2M v10.0 • Source access by analysis

Use this document with the accompanying analysis ZIP. It distinguishes calculations that can be repeated using the supplied files from work that starts earlier in the data collection. The distributed checks use structural identifiers and cohort membership. They require no institutional account, source workbook or original experiment identifiers. The original workbook is absent.

## Evidence for the main claims

| Question | Start here | What you can check | What you cannot establish from these files |
| --- | --- | --- | --- |
| Which sites entered the study? | [Tables S1–S3](tables/README.md), Figure 1 and Figure S1 | Source totals, matching tiers, control reuse and condition-label counts | Original public-tier assignments, sample exposures, ancestry or overlap between studies |
| Is proximity more common than expected? | [Grouped counts](reproducibility/inputs/matched_counts.tsv), [pool sizes](reproducibility/inputs/focus_pools.tsv), Tables S4–S5 | Reselect matched controls from the [chain pools](reproducibility/controls/README.md), recompute exact probabilities, adjustments, full-pool expectations and resampling intervals | Reclassifying individual sites or rebuilding the atlas from the deposited assemblies |
| How much does RpoB contribute? | [Table 1](tables/Table_1_ALE_interface.tsv), [paired estimates](tables/support/S5_RpoB_by_subset.tsv), Figure 2 | Subtract observed and expected counts with and without RpoB. Its share of the excess is 15.65/22.8, or 68.6% | An adaptive effect or an independent origin for every site |
| Which annotations overlap? | Table S6 and its two support sheets | Recompute term and module test probabilities from counts | Rebuilding all original annotation and query sets |
| What is the structural evidence? | [Table S7](tables/Table_S7_Atomic_context.tsv), [coordinate files](reproducibility/coordinates/), Figure 3 | Recalculate the four illustrated distances for three structures. Verify the selected-case counts from the table | Physiological occupancy, mutant geometry or direct verification of the other six cases from this coordinate subset |
| Can alternative routes buffer a change? | [Table S8](tables/Table_S8_Nar_model_scenarios.tsv), [capacity grid](tables/support/S8_capacity_grid.tsv), Figure 4 | Recompute the 32 of 75 classification from growth values. Check the separate expression summary against Table S10 | Rerunning the original optimizer or identifying which route an evolved cell actually used |
| When does GuaD contribute to growth? | [Table S9](tables/Table_S9_Guanine_uptake.tsv), Figure 5 | Compare intact and deletion growth across uptake limits. The same decrement divided by intact growth or by its gain over zero uptake gives 4.31% and 50.54% | H82Q activity, environmental exposure or substitution-specific fitness |
| Are expression contrasts stable? | Table S10, [growth adjustment](tables/support/S10_growth_adjustment.tsv), Figures S6–S7 | Recount direction changes and changes in classification from the archived estimates | Recovering original culture assignments or reproducing array processing from raw channels |
| What do the selected RpoB alleles do in glucose? | [Table S12](tables/Table_S12_RpoB_scan_glucose.tsv), Figure S8, [glucose code](analyses/rpob_scan/validation/README.md) | Refit synonymous-reference bounds from distributed derived records and reproduce all eight focal slope classifications; optional replay of 3,340 slopes from deposited counts | No new raw sequencing, metal-specific assay or physical interface mechanism |

The [table dictionary](tables/README.md) names the supporting sheets. [Numbering](provenance/NUMBERING.md) maps archived file labels to the current figure and table sequence. The full workflow rebuilds the 13 composites from source data, including three supplied structure overviews. [Structure rendering](STRUCTURE_VIEWS.md) documents how those overviews were made.

## Source of the mutation records

[Dataset S5 from Catoiu et al. (2023)](https://doi.org/10.1073/pnas.2218835120) is available in the authors’ [Alleleome archive at commit d7a1242](https://github.com/EdwardCatoiu/Alleleome/blob/d7a1242ad22cc3d855c010c1f2ef194568ba9283/Datasets/DatasetS5/DatasetS5-ALE_and_LTEE_mutations.xlsx). Use the [versioned download](https://raw.githubusercontent.com/EdwardCatoiu/Alleleome/d7a1242ad22cc3d855c010c1f2ef194568ba9283/Datasets/DatasetS5/DatasetS5-ALE_and_LTEE_mutations.xlsx) or follow the checks in [upstream](upstream/README.md). Neither the external workbook nor a copy of the experiment labels is bundled here.

We compared the published and historical workbooks with openpyxl 3.1.5. Their file hashes differ. The worksheet order, row positions and values read from every populated row agreed across the description and both data sheets, including 45,413 ALE and 10,574 LTEE records. The comparison covers values stored at read time, not formatting, formula logic or author metadata. The [comparison report](provenance/S5_COMPARISON.json) contains both hashes and ordered sheet fingerprints. DataPublished describes status at compilation. The counts are 7,392 pub and 38,021 priv. Neither label grants reuse permission. The [seven-field check](provenance/WORKBOOK_COMPARISON.json) against the historical GPS-2M files was a separate, narrower comparison.

The control exclusion rule uses any position with an LTEE record or an ALE pub record, even outside the primary tier of 3,228 records. A match on the 568 records linked to the 553 primary ALE sites alone would therefore be insufficient. See [upstream checks](upstream/README.md).

## Public starting points

- The PDB structures shown in Figure 3 are [6OHB](https://www.rcsb.org/structure/6OHB), [1R30](https://www.rcsb.org/structure/1R30) and [5G5G](https://www.rcsb.org/structure/5G5G). Other selected entries are [2FAD](https://www.rcsb.org/structure/2FAD), [1FUI](https://www.rcsb.org/structure/1FUI), [3V9W](https://www.rcsb.org/structure/3V9W) and [2NYB](https://www.rcsb.org/structure/2NYB).
- The nitrate contrasts use [GSE3591](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3591) and platforms GPL1246 and GPL3051. The independent expression estimates come from [Caglar et al.](https://doi.org/10.1038/srep45303).
- [Monk et al.](https://doi.org/10.1038/nbt.3956) describe iML1515. The underlying model alone does not specify the constraints analyzed here.
- [ALEdb](https://doi.org/10.1093/nar/gky983) describes an underlying resource. It does not uniquely identify this study's historical compilation or the classification applied to each record.

## Upstream inputs outside the ZIP

The [optional source check](upstream/README.md) specifies the original workbook, per-site effects and frozen assembly tables. Their fingerprints support identity checks for authors who already have access. We point readers to the original publication for the mutation data. This distribution excludes the workbook, record classifications and full site mapping. Separate reuse terms for these materials have not been established here. The versioned S5 file is publicly retrievable. The project-specific tier decisions and original links to structures require extra source files.

An independent build would also require the original versioned coordinate and SIFTS inputs and assembly workflow, exact model snapshot, medium bounds, route definitions, solver settings and optimization scripts, plus expression platform mappings, preprocessing scripts and source estimates. The aggregate checks do not run these steps. See [release scope](provenance/RELEASE_SCOPE.md) for the individual workflow limits.

## Experimental context in Tables S11–S12

See [RpoB source records](RPOB.md). The published observations and study settings are separate from the structural classification. The authors checked the public workbook and RNA metadata. An external raw read reanalysis is outside this release.

The Choudhury et al. pooled scan (DOI [10.1038/s41467-023-41882-7](https://doi.org/10.1038/s41467-023-41882-7)) is published separately. Retrieve the three original files from [Zenodo v4](https://zenodo.org/records/8144064); their names, hashes and the exact replay command are in the [glucose validation README](analyses/rpob_scan/validation/README.md) and results/validation_summary.json there. The distributed derived records suffice for figure and classification regeneration. The original full processed table and notebooks are not redistributed. The source study and discovery cohorts may overlap.
