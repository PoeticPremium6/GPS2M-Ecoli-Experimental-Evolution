# GPS-2M: Metal proximity and structural interfaces in experimental evolution

This repository accompanies the study of mutation proximity to annotated metals and structural interfaces in *Escherichia coli* evolution records.

## Start here

The [manuscript reproduction package](manuscript_reproduction/README.md) contains the analysis code, frozen inputs, tables and code-generated figures.

- [Main figures](manuscript_reproduction/figures/main/)
- [Supplementary figures](manuscript_reproduction/figures/supplementary/)
- [Tables and descriptions](manuscript_reproduction/tables/README.md)
- [Reproducibility boundaries](manuscript_reproduction/REPRODUCIBILITY_STATUS.md)
- [Source access and component terms](manuscript_reproduction/SOURCE_ACCESS.md)

To check the central results from a clone or extracted copy, use Python 3.12 and run these commands from `manuscript_reproduction/`:

    python -B -S scripts/check_manifest.py
    python -B -S check_key_results.py

These checks use the Python standard library. The [analysis README](manuscript_reproduction/README.md) gives the dependency installation and commands to reselect controls, recalculate analyses and regenerate figures from the distributed inputs.

## What can be reproduced

The manuscript replay starts from frozen derived inputs. It reselects matched controls, recalculates structural tests and intervals, checks archived model and expression summaries, and regenerates figures. It does not by itself rebuild the original atlas, raw expression processing or metabolic optimizations.

The following separate workflows extend that replay. Each README describes its own inputs, environment and limits:

- [Public ALE cohort](upstream_cohort/README.md): rebuilds inclusion tiers from frozen evidence tables.
- [Public structural controls](upstream_public_structure/README.md): rebuilds public-mask matched controls and sensitivity outcomes.
- [GuaD and BioB model context](upstream_model_context/README.md): reruns selected metabolic optimizations from the frozen model and medium. These simulations do not measure allele effects.
- [SIFTS XML parsing and distance calculations](upstream_mapping_sources/README.md): portable scripts tested against archived HPC outputs.
- [Representative selection and shard preparation](upstream_selection/README.md): rebuilds the prepared structure, SIFTS, metal-site and ligand shards from supplied inputs.
- [Mutation-to-structure join](mapping_join/README.md): rebuilds archived mutation and residue tables from existing mappings and distance shards.
- [Atlas manifest](atlas_manifest/README.md): rebuilds the 6,330-site and 666-PDB manifests from archived preflight inputs.
- [Atlas coordinate geometry](atlas_geometry/README.md): recomputes geometry and recorded quality-control statuses for 666 entries using local coordinates and archived site mappings.
- [Atlas sodium-label integrity](atlas_integrity/README.md): documents the missing labels and recreates corrected copies from the frozen atlas and original shard evidence.

Some upstream replays require external files that are not distributed in this repository. The individual workflow documentation identifies those requirements; the availability and reuse terms of source data must be checked before redistribution. The distributed manuscript replay and the separate upstream checks should not be interpreted as a complete raw-to-figure rebuild.

## Automated checks

GitHub Actions tests the manuscript replay, public cohort and structural workflows, model context, and upstream mapping sources. See the [Actions page](../../actions) for current results.

## Historical files

The original Data, Figures and Scripts directories remain as historical material. Their [original README](README_historical.md) describes an earlier interpretation.

## Licence and source terms

Project-authored code is licensed under the [MIT licence](LICENSE). Third-party materials retain their own terms; see the [licensing notes](manuscript_reproduction/LICENSE.md) and [source information](manuscript_reproduction/SOURCE_ACCESS.md).
