# SIFTS XML parsing and residue-to-metal distances

These portable source scripts are adapted from the original analysis. The only code change is removal of the original cluster-specific Python-environment check. Each original source SHA-256 is listed in `source_provenance.json`. Project-authored code is covered by the repository's MIT licence. Input data retain their own terms.

## Inputs and scope

Both steps require external files; this package contains no input datasets. SIFTS XML files and coordinate files must be retained as frozen versions for exact replay. The distance step also requires previously prepared `structures.tsv`, `sifts.tsv`, `metal_sites.tsv` and `metal_ligands.tsv` files per shard. The `source_file` column must point to available gzipped mmCIF coordinates. Review external data licences before redistribution. These commands do not independently reconstruct shard preparation, representative selection or the complete sequence-to-structure mapping.

Use Python 3.11 or later with `lxml`, `gemmi` and `numpy`. Record their versions and the input file hashes for each replay. The original source enforced a specific HPC environment; the provided scripts instead use the interpreter executing the command.

```bash
python -m unittest discover -s upstream_mapping_sources/tests -v
python upstream_mapping_sources/sources/parse_sifts_xml_shard.py \
  --input-dir /path/to/sifts/xml --output-dir /path/to/new/output \
  --task-id 0 --task-count 64
python upstream_mapping_sources/sources/compute_residue_metal_distances_shard.py \
  --shard-dir /path/to/prepared/shard_000 --output-dir /path/to/new/output
```

Run the XML command for task IDs 0–63 to reproduce the original 64-shard partition. Input ordering and file set must match the archived run. Use separate output directories and do not overwrite archived data.

## Evidence and limits

Both the original scripts and these portable copies were replayed on the HPC: all 64 XML parsing shards and all 64 distance shards reproduced both archived output tables byte for byte. The original distance replay used existing prepared SIFTS mappings. The XML and distance inputs are not included here; this does not establish a complete raw-to-figure reproduction. Shard logs and summaries contain timestamps or local paths and are not byte-identical targets.
