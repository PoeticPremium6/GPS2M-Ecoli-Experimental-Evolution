# Representative selection and distance-shard preparation

This portable source is adapted from the original project-authored analysis: the only code change removes the original cluster-specific Python-environment check. See `source_provenance.json` for both source fingerprints. The repository's MIT licence applies to project-authored code; external inputs retain their own terms.

## Inputs and usage

Python 3.11 or later is required. The script needs the original normalized mutations, ranked structure candidates, structure-source table, merged SIFTS XML mapping, metal-site and metal-ligand tables, and MetalPDB metal index. Coordinate paths in the structure-source table must point to available files. These inputs are **not included**; some mutation-derived inputs can contain non-public records. Check data permissions before sharing them.

```bash
python -B -m unittest discover -s upstream_selection/tests -v
python -B upstream_selection/sources/prepare_primary_distance_shards.py \
  --mutations /path/to/mapped_mutations.tsv \
  --candidates /path/to/representative_structure_candidates.tsv \
  --structures /path/to/structure.tsv \
  --sifts /path/to/residue_uniprot_map.tsv \
  --metal-sites /path/to/metal_site.tsv \
  --metal-ligands /path/to/metal_ligand.tsv \
  --metalpdb-metals /path/to/metalpdb_metal.tsv \
  --output-dir /path/to/new/output
```

The script selects one candidate per mutated accession, prioritising rank, then score, then PDB identifier. It creates 64 sets of structure, SIFTS, metal-site and ligand tables, plus a coverage table and summary. Use a new output directory; do not overwrite archived data.

## Evidence and limits

Both the original source and this portable copy were rerun on the HPC using a candidate table that reproduced the archived selections. All 256 shard tables and the coverage table matched byte for byte. Multiple candidate files produced the same selections, so that comparison alone does not establish which exact candidate file was historically used. Inputs remain external and the creation of upstream mutation mappings, candidate scores and metal-site annotations was not reproduced by this test. The summary contains timestamps and is not a byte-identical target.
