# GPS-2M: Metal proximity and structural interfaces in experimental evolution

This repository accompanies the study of mutation proximity to annotated metals and structural interfaces in Escherichia coli evolution records.

## Current manuscript analysis

The [manuscript reproduction package](manuscript_reproduction/README.md) contains the analysis code, frozen inputs, source data, tables and code-generated figures.

- [Main figures](manuscript_reproduction/figures/main/)
- [Supplementary figures](manuscript_reproduction/figures/supplementary/)
- [Tables and descriptions](manuscript_reproduction/tables/README.md)
- [Reproducibility status](manuscript_reproduction/REPRODUCIBILITY_STATUS.md)
- [Source access and component terms](manuscript_reproduction/SOURCE_ACCESS.md)

The replay starts from frozen derived inputs. It reselects matched controls, recalculates structural tests and intervals, checks archived model and expression summaries, and regenerates the figures. It does not rebuild the original structural atlas, raw expression processing or metabolic optimizations.

## Historical repository

The original Data, Figures and Scripts directories remain as historical material. Their [original README](README_historical.md) describes an earlier interpretation.

## Reproduce

Use Python 3.12 and follow the commands in the [analysis README](manuscript_reproduction/README.md). The GitHub Actions workflow runs the distributed analysis on Linux.

## Licence and source terms

The historical repository licence is in [LICENSE](LICENSE). The manuscript package and third-party components have separate [licensing notes](manuscript_reproduction/LICENSE.md) and [source terms](manuscript_reproduction/SOURCE_ACCESS.md); these require author review before public redistribution.