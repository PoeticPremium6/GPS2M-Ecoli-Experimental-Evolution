# GPS-2M: Metal proximity and structural interfaces in experimental evolution

This repository accompanies the study of mutation proximity to annotated metals and structural interfaces in Escherichia coli evolution records.

## Current manuscript analysis

The [manuscript reproduction package](manuscript_reproduction/README.md) contains the analysis code, frozen inputs, source data, tables and code-generated figures.

- [Main figures](manuscript_reproduction/figures/main/)
- [Supplementary figures](manuscript_reproduction/figures/supplementary/)
- [Tables and descriptions](manuscript_reproduction/tables/README.md)
- [Reproducibility status](manuscript_reproduction/REPRODUCIBILITY_STATUS.md)
- [Source access and component terms](manuscript_reproduction/SOURCE_ACCESS.md)

The replay starts from frozen derived inputs. It reselects matched controls, recalculates structural tests and intervals, checks archived model and expression summaries, and regenerates the figures. That replay does not rebuild the original structural atlas, raw expression processing or metabolic optimizations. A separate [GuaD/BioB model-context workflow](upstream_model_context/README.md) reruns selected metabolic optimizations using the frozen model and medium.

## Public ALE cohort reconstruction

The [cohort workflow](upstream_cohort/README.md) rebuilds the public ALE record-inclusion tiers from frozen evidence tables; it does not retrieve the original source records.

## Public structural matched controls

The [structural workflow](upstream_public_structure/README.md) rebuilds the public-mask matched controls and compares the six outcomes per cohort with the archived sensitivity analysis.

## Structural atlas integrity

The [sodium-label audit and repair](atlas_integrity/README.md) documents the missing labels and recreates corrected copies from the frozen atlas and original shard evidence.

## Atlas coordinate geometry

The [atlas geometry replay](atlas_geometry/README.md) recomputes the 666 archived PDB entries from local coordinates, using archived site mappings.

## Structural manifest reconstruction

The [manifest workflow](atlas_manifest/README.md) rebuilds the 6,330-site and 666-PDB manifests from archived preflight inputs. It does not reconstruct the original sequence-to-structure mapping.

## Mutation-to-structure join

The [mapping join](mapping_join/README.md) rebuilds the archived mutation and residue tables from existing UniProt mappings and structural-distance shards.

## Historical repository

The original Data, Figures and Scripts directories remain as historical material. Their [original README](README_historical.md) describes an earlier interpretation.

## Reproduce

Use Python 3.12 and follow the commands in the [analysis README](manuscript_reproduction/README.md). The GitHub Actions workflow runs the distributed analysis on Linux.

## Licence and source terms

Project-authored code is licensed under the [MIT licence](LICENSE). Third-party materials retain their own terms; see the [licensing notes](manuscript_reproduction/LICENSE.md) and [source information](manuscript_reproduction/SOURCE_ACCESS.md).

### Upstream SIFTS and distance calculations

`upstream_mapping_sources/` contains portable SIFTS XML parsing and residue-to-metal distance scripts. Both were replayed against all archived shards on the HPC. Their external inputs and the remaining mapping-selection limitations are described in that directory.

### Representative selection and shard preparation

`upstream_selection/` contains the portable selection and preparation script. Its archived shard outputs were reproduced on the HPC; required external inputs and remaining provenance limits are described in that directory.
