# Frozen-atlas sodium label audit and repair

The frozen structural atlas has 20,062 residue rows and 570 mapped-site rows with a finite nearest-any-metal distance but an empty element label. An HPC audit matched every affected residue key and distance to `NA` (sodium) in the original shard files. This is consistent with loss of the literal sodium symbol during table handling; the precise consolidation step has not been independently identified.

This utility checks the two exact frozen input fingerprints, independently matches every affected residue to original shard evidence, and writes corrected copies. It checks every output row against its input and permits only the verified blank-to-`NA` label change. It never writes to the original atlas. The two corrected tables can still contain private historical records; keep them in the appropriate access-controlled location.

The main public cohort analyses use transition-metal distances rather than the nearest-any-metal label. The manuscript's selected-case atomic search uses a separate nine-element list that does not include sodium. The audited calculations are therefore not reinterpreted as sodium-binding biology by this repair. The complete downstream impact should not be assumed beyond the checks described here.

## Run

Python 3.10 or later; standard library only. The atlas root must contain the frozen `20260730T190758Z_stage8f1r/outputs` tables and the original shard output files. Choose a new output directory outside the atlas root:

    python -B -m unittest discover -s tests -v
    python -B repair_sodium_labels.py --atlas-root /path/to/experimental_assembly_atlas --output /path/to/new/corrected_atlas

When loading corrected TSV files with pandas, use `keep_default_na=False` and explicitly convert numeric columns; otherwise the literal element symbol `NA` will be interpreted as missing again.

The utility is deliberately restricted to the exact SHA-256-identified frozen atlas inputs. If a target has missing, conflicting, or non-sodium shard evidence, it stops without writing corrected tables. The corrected outputs contain the same rows and fields as the original tables, with only the audited sodium element labels restored. Gzip output uses a fixed timestamp; JSON reports source coverage and output fingerprints.
