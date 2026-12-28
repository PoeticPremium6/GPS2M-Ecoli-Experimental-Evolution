# Source verification and optional reconstruction

## Check the published workbook

From the repository root, the first command downloads the original study file from a fixed revision into a new local file. It requires network access. The lightweight check verifies the file hash before retaining it. Supply --public with an existing file instead of --download to work offline.

    python3 -B -S upstream/verify_s5.py --download build/S5.xlsx --hash-only
    python3 -m pip install -r reproducibility/requirements-upstream.txt
    python3 -B upstream/verify_s5.py --public build/S5.xlsx --report build/public_check.json

The full command compares the ordered public values to the recorded worksheet profiles. Authors holding the historical workbook can add --archived and its path. No workbook contents are printed. Do not commit the workbook or put either copy in the deposit. Keep the two distinct SHA-256 values in provenance/S5_COMPARISON.json.

## Re-select controls without the original atlas

    python3 -B -S reproducibility/rematch.py --out build/check_controls

The [control files](../reproducibility/controls/README.md) include all post-exclusion positions for the 583 chains used by the selected sites. The remainder of this guide is for users who also have the original atlas and site membership.

## Required inputs

- The directory containing the three files named in `LOCKED` in [audit_controls.py](audit_controls.py) ending in `stage8f1_mutation_interface_features.tsv.gz`, `stage8f1_residue_interface_universe.tsv.gz` and `stage8f1_pdb_qc.tsv`. Use the repaired atlas snapshot `20260730T190758Z_stage8f1r/outputs`.
- `public_mask_per_site_effects.tsv` from the original public-mask analysis and `ALE_and_LTEE_mutations.xlsx`. Use the public file downloaded below or the authors’ historical workbook. Each is accepted only by its pinned digest.
- The frozen Stage 8F2 preparation script supplied in `archived_source/`. Its fingerprint is checked before loading. Review source code before executing it.

Set ATLAS, EFFECTS and WORKBOOK to the three paths above in your environment. Run from the repository root in the Python 3.12 environment. On a cluster, use an allocated compute node for the workbook and structure tables.

```bash
python -m pip install -r reproducibility/requirements-upstream.txt
python -B -u upstream/prepare_sensitivity.py --atlas "$ATLAS" --effects "$EFFECTS" --workbook "$WORKBOOK" --out build/new_aggregates &&
(
    for file in reproducibility/inputs/focus_*.tsv; do
        cmp "$file" "build/new_aggregates/${file##*/}" || exit 1
    done
    echo "[PASS] All five aggregate inputs agree"
)
```

## What was checked with the public workbook in v9.10

1. The assembly QC file contains 666 distinct entries. Of these, 662 passed, three passed with warnings and one failed. The 665 nonfailed entries coincide with the entries with at least one mapped site. This explains the denominator in Figure S1C.
2. The archived code prepares 6,296 mapped cases. Any site with LTEE membership is excluded from the control universe. For the 4,937 ALE-only sites the reconstruction joins Blattner locus tag, residue position, reference amino acid and each alternate amino acid to workbook records. Event counts must agree for each site. Any public record excludes that position. The exclusion set contains 2,501 mapped cases. This is a cross-check of a position mask, independent of any assumption about sample ancestry.
3. The first eligible same-chain tier with 20 or more residues supplies the 20 controls with the lowest deterministic scores. The code checks distinct positions per site, source agreement and amino acid identity for tiers 1–3. It reproduces the archived observed indicator and number of positive controls for all 1,912 sites and six outcomes. These comparisons cannot prove identical individual control identities in the absence of an archived roster.
4. The script records counts and protein contributions in anonymous frequency groups. It also counts reuse of residue positions, the nearest recorded partner class and the sizes and numbers of positive residues in each eligible pool. The complete-pool diagnostic weights each case site once. See the [data dictionary](../tables/README.md).

The older `audit_controls.py --root /path/to/GPS2M --out /path/to/new-audit` is a separate HPC audit based on the combined source identifiers and v9.0 reference. The workbook-based procedure does not require that combined identifier table. Neither workflow rebuilds the original assembly coordinates.

## Historical source comparison

With openpyxl installed and a local copy of Dataset S5, run the following command from the root. DATA must contain ALE_Mutations and LTEE_Mutations from the commit named in [the comparison report](../provenance/WORKBOOK_COMPARISON.json).

```bash
python -B upstream/compare_source.py --workbook "$WORKBOOK" --data "$DATA"
```

The comparison trims surrounding whitespace, equates the two Blattner header spellings, ignores empty worksheet rows, and retains repeated keys. It checks both multisets rather than assuming row order. A workbook with agreeing substitution fields but a different checksum still warrants metadata review. No file is downloaded or modified.

## Recreate the two matching inputs

Use the authorized inputs specified above. The published S5 workbook was used for this release. The effects table supplies only cohort and site membership to the projection. No archived positive counts or estimates are copied.

    python3 -B upstream/project_controls.py --atlas "$ATLAS" --effects "$EFFECTS" --workbook "$WORKBOOK" --out build/projection
    cmp build/projection/sites.tsv reproducibility/controls/sites.tsv
    cmp build/projection/pool.tsv reproducibility/controls/pool.tsv

The extract contains identifiable structural positions. Check the right to distribute it independently from the reuse conditions for other data.
