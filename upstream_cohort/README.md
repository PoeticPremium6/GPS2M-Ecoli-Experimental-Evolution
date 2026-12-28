# Public ALE cohort reconstruction

This standalone step reconstructs the manuscript's public ALE record-inclusion tiers from frozen evidence. A primary record has one historical experiment label, a direct condition annotation and one strict ALEdb identifier. The provisional TOL propanediol alias is retained in a separate sensitivity tier. The calculation reproduces 3,228 primary records, 1,208 sensitivity records and 2,956 held records, and compares every output field with the archived reference.

The three input tables are projections containing only the fields needed for this calculation. All 7,392 source identifiers were checked against the original source table and were marked public ALE; all 5,249 links refer to those identifiers. The mixed public/private mutation table and individual mutation sequences are not included. The archived policy label for direct primary evidence was renamed `direct_primary_evidence`; its classification logic is unchanged. The obsolete administrative status column is omitted from the projected reference. All remaining output fields match the archived tier table.

## Run

Python 3.10 or later is sufficient; there are no external package requirements.

    python run_cohort.py --output /path/to/a/new/public_ale_tiers.tsv
    python -m unittest discover -s tests -v

Choose an output path outside this package. Inputs and code are checked against SHA-256 fingerprints before the tier table is produced. The result is checked against the frozen reference for all 7,392 records.

This reconstructs inclusion from already-prepared evidence tables. It does not retrieve the original ALEdb records, rebuild the annotations or establish independence of evolution experiments. Structural site mapping and the matched controls are separate downstream steps. See `manuscript_reproduction/SOURCE_ACCESS.md` for source attribution and third-party data terms.

The source Stage 1 script has SHA-256 `bf8bb254731e24a9d768f2fb19dbd8b4077800f68da64f27219d7febbb2ad610`. Its original version was run independently on the HPC and produced an exact byte-for-byte match to the archived tier table. This portable implementation is checked against a projection of that archived table.
