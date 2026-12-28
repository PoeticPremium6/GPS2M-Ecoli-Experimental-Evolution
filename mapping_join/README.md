# Mutation-to-structure join replay

This workflow joins normalized mutation-to-UniProt records to 64 existing structural-distance shards, producing the merged residue atlas and mutation event/site tables. The original source join was rerun on the HPC: all three resulting tables matched the archived run byte for byte.

This step begins with **existing** UniProt mappings and structural-distance shards. It does not rebuild those mappings, parse raw SIFTS XML, or recalculate the structural distances. The source inputs and output tables contain mixed historical records and are not distributed here.

## Run

Python 3.11 or later is required; the join itself uses the standard library. The source script was adapted from the original solely to remove its machine-specific environment guard and its update of a `current` symlink outside the output directory. Original source SHA-256: `e21957bb4e314a235d936c7d1861dc3c621c74348d8de8051bb5daccad3b8497`.

    python -B -m unittest discover -s tests -v
    python -B -u run_join.py --distance-shards /path/to/distance_shards --mutations /path/to/mapped_mutations.tsv --output-run /path/to/new/run --reference-dir /path/to/archived/merged --reference-summary /path/to/earlier/summary.json

Choose a new output directory outside the package and inputs. The wrapper links the existing shard directory into the new run without modifying it. With an archived reference directory and the earlier HPC audit summary, it verifies the source-script and mutation-input fingerprints and requires all three rebuilt tables to match the recorded archive hashes. A reference directory without a summary checks equality to those supplied files, but does not independently establish their provenance. Without references, it performs the join without claiming archived equality.

The full mixed-source inputs are not included. GitHub Actions tests the join on synthetic data, including sequence-mismatch handling and preservation of source directories. See `manuscript_reproduction/SOURCE_ACCESS.md` for source attribution and third-party terms.
