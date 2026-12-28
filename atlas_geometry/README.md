# Atlas coordinate geometry replay

This workflow reanalyses the coordinate files for the 666 PDB entries in the frozen structural atlas, including its original and repaired assembly-selection paths. It reuses the archived site-to-chain mappings as inputs, compares every residue geometry field and mapping status with the archived atlas, and records coordinate SHA-256 fingerprints. The original HPC replay matched all 666 entries in 2.3 minutes using four workers; the archived QC outcomes remained 662 pass, three warnings and one failure. These statuses are reproduced, not changed into passes.

Two known representation differences are reported separately: archived blank nearest-any-metal labels corresponding to computed sodium `NA`, and three archived zero flags where the fresh calculation has missing values for an unmapped site. The latter are accepted only when both mapping statuses are zero; mapped-site discrepancies remain errors. No input files are changed.

## Inputs and run

Run on Linux with Python, Gemmi, NumPy, pandas and SciPy. `requirements-hpc.txt` records the direct versions used for the successful HPC replay, not a fully locked environment. The full replay needs:

- The three exact frozen atlas outputs named and SHA-256 checked by the program: PDB QC, mapped mutation features and residue universe.
- The 666 original coordinate files, named as lowercase PDB IDs with `.cif.gz` suffix, in one directory.
- Optionally, the `summary.json` from an earlier full replay; supplying it enforces each recorded coordinate SHA-256 as well as comparison of geometry.

Choose a new output directory outside the package and inputs:

    python -B -m unittest discover -s tests -v
    python -B -u run_geometry.py --atlas-outputs /path/to/atlas/outputs --coordinates-dir /path/to/mmcif --output /path/to/new/replay --workers 4

To check coordinates against an earlier successful run, add `--reference-coordinates /path/to/earlier/summary.json`. Without it, the program records the current coordinate hashes but cannot verify that those bytes match an earlier run.

The input atlas and generated per-PDB report may reveal historical private associations. They are not distributed with this code; keep them in the appropriate access-controlled location. CI tests the comparison logic with synthetic cases; it does not run the 666-entry replay because the full mixed-source inputs are not public.

## Boundaries

The archived site mappings and original atlas outputs are inputs. This does not rebuild sequence-to-PDB mappings, establish source-record eligibility or independently regenerate the original structure-selection decisions. PDB coordinate availability and licensing remain subject to the source terms; see `manuscript_reproduction/SOURCE_ACCESS.md`. The separate `atlas_integrity` utility documents and repairs the sodium-label loss in copies of the original atlas; this geometry check compares against the original frozen snapshot.
