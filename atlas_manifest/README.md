# Structural preflight manifest replay

This workflow rebuilds the Stage 8F1 input manifest from the archived Stage 8F0 candidate and PDB-inventory tables. It filters already-mapped sites, constructs site identifiers, records coordinate paths and assigns PDBs to shards. On the original HPC environment, the source builder reproduced both archived 6,330-site and 666-PDB manifest files byte for byte using 128 shards.

This step **does not derive sequence-to-PDB mappings or SIFTS validation**: the mappings are already present in the Stage 8F0 input. The supplied preflight and output tables may contain private historical records, so they are not included here.

## Run

Python with pandas and NumPy is required. Direct versions used on the HPC are listed in `requirements-hpc.txt`, not a fully locked environment. Choose a new output directory outside the package and inputs:

    python -B -m unittest discover -s tests -v
    python -B run_manifest.py --preflight-run /path/to/stage8f0 --output-run /path/to/new/run --n-shards 128 --reference-inputs /path/to/archived/stage8f1/inputs

With `--reference-inputs`, the runner verifies the two archived file hashes and requires byte-for-byte equality with the rebuilt files. Without it, the builder runs but archived equality is not asserted. The original source file is fingerprinted in `SHA256.json`. The source and outputs are not overwritten.

The full preflight data are not public with this package; GitHub Actions exercises the builder using synthetic inputs. See `manuscript_reproduction/SOURCE_ACCESS.md` for source attribution and third-party data terms.
