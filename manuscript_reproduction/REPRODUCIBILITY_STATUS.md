# Reproducibility boundaries

The default workflow is a replay from frozen derived inputs, not a complete rebuild from raw public data. It reselects controls from supplied post-exclusion pools, recalculates structural tests and intervals, checks model and expression summaries, and redraws 13 composite figures and four S8 panels. An optional replay refits the RpoB glucose scan from three separately obtained processed files. See [SOURCE_ACCESS.md](SOURCE_ACCESS.md) for source details and [upstream/README.md](upstream/README.md) for supported partial reconstruction.

| Component | What the distributed workflow does | What is needed for an upstream rebuild |
| --- | --- | --- |
| Cohort and structures | Rechecks selected sites, matched controls and selected atomic distances | Versioned structure and SIFTS inputs, assembly pipeline, cohort classifications and site membership; verify reuse rights |
| Metabolic models | Checks archived growth and flux-derived arithmetic | Exact iML1515 model snapshot, environments, medium and route constraints, solver settings and executable optimization scripts |
| Transcriptomics | Checks archived effect estimates and sensitivity summaries | Original arrays and platform mapping, preprocessing code and settings; original independent-culture assignment remains unresolved |
| RpoB glucose scan | Reconstructs thresholds from derived data; optionally refits from deposited processed counts | Three specified source files for the optional replay; raw-read reconstruction is outside its scope |
| Figures | Redraws five main and eight supplementary composites from distributed inputs | Structure overviews are supplied renderings; see STRUCTURE_VIEWS.md for their separate rendering workflow |

The output report distinguishes an unrequested deposited-count replay from a passed one. The optional `--require-pixel-identical` report check enforces exact images in a controlled environment. Font and renderer differences can change pixels across systems, so the default CI check reports image matches without treating every difference as a scientific failure.

The manuscript analysis has been integrated into the existing repository history. The original directories remain for reference. The author kit and record-level cohort linkage are not included. See LICENSE.md and SOURCE_ACCESS.md for code licensing and source terms.
