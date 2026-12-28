# GuaD and BioB model-context replay

This standalone analysis repeats the Stage 8H numerical-context calculations with the frozen iML1515 model, five medium conditions, and the archived Stage 8G gene mapping. It reruns model optimization and compares GuaD and BioB growth, flux-variability results, solver statuses, and tolerance-sensitive conditions against archived reference tables.

This is one part of the study. It does not rebuild the structural atlas, the ALE cohort, the Stage 8G mapping, or the complete manuscript workflow. The underlying analysis models gene and reaction deletions and illustrative guanine uptake limits; it does not simulate missense variants, physiological metal pools, or oxidative-stress responses. BioB deletion results in the anaerobic formate/nitrate condition are solver-tolerance sensitive.

## Run

The HPC reference execution used Python 3.8.17 and the direct dependency versions in `requirements.txt`. COBRApy 0.30.0 does not officially support Python 3.8; GitHub Actions uses Python 3.10 for its replay. The full transitive environment is not yet locked. For a compatible environment, for example:

    python -m pip install -r requirements.txt
    python run_replay.py --output /path/to/a/new/output_directory

The output path must not already exist and must be outside this package. The runner validates input hashes, reruns the optimization with GLPK, and checks results against reference values with relative tolerance 1e-6 and absolute tolerance 1e-8. Solver-dependent alternative pFBA fluxes are not compared. A failed numerical comparison requires review; it may reflect solver or numerical differences and is not automatically a biological discrepancy.

The archived Stage 8G mapping and QC are inputs; their creation is not replayed here. The original Stage 8H script was adapted only to use package-relative paths. `source_script_sha256.txt` identifies the original source. Reference outputs originate from the original Stage 8H run, not the new replay.

## Sources and licences

The model is iML1515, from BiGG Models: https://bigg.ucsd.edu/models/iML1515. Cite Monk et al., Nature Biotechnology 35, 904–908 (2017), doi:10.1038/nbt.3956, and King et al., Nucleic Acids Research 44, D515–D522 (2016), doi:10.1093/nar/gkv1049. The included BiGG model has its own research/non-commercial terms, reproduced in `BIGG_MODEL_LICENSE.txt`; the project's MIT licence applies to project-authored code and does not override those terms. The model's SHA-256 is `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5`.
