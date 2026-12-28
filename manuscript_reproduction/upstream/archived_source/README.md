# Historical source snapshots

These three original scripts were recovered from the fingerprint-matched
HPC audit and are stored as text for inspection. Their SHA-256 values are
recorded in `provenance/ATLAS_SOURCE_REVIEW.json`. They are historical
sources, not the default release entry point. They require the original
checkout layout, source inputs and dependencies to run. The separate Stage
8E source was inspected and fingerprinted but is not bundled because it
contains a local default path.

Run `python -B scripts/check_atlas_sources.py` from the release root to
verify the snapshots without executing them. See
`provenance/STRUCTURAL_METHODS_REVIEW.md` for interpretation.
