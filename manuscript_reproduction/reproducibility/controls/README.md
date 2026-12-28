# Rebuilding the control selections

The input tables contain **structural sites** and **potential controls**. They include protein and PDB identifiers. They exclude experiment names, flasks, sample identifiers, alternative alleles and the original source-record IDs. A primary site can occur once per cohort. Neither table contains preselected positive-control totals. The reference distributions are kept separately in ../inputs.

Run from the root with a new output folder.

    python3 -B -S reproducibility/rematch.py --out build/rematched

The program ranks positions, checks all primary count distributions and the seven matching tiers against Table S2, and compares five reconstructed summaries with the frozen versions. It uses no third-party packages and makes no network requests.

## Rows and keys

- sites.tsv has 553 public ALE and 1,359 LTEE cohort–site rows. The cohort, site_key and protein fields occur here only. The site key is the stable atlas key used in the deterministic ranking. Protein is a UniProt accession. P0A8V2 denotes RpoB.
- pool.tsv contains 199,775 distinct remaining positions on the 583 chains represented in sites.tsv. This is the union of the available chain pools after mutation exclusions and before tier selection. Each case uses only its own chain. A residue can be used by multiple cases.
- pdb and chain identify the deposited entry and selected chain. residue_number is the integer PDB position. An empty insertion field means no insertion code and contributes an empty final field to the ranking key. The four fields together identify a control position.
- assembly encodes the first preferred annotation (original) or an annotation chosen for coverage of target chains (repair).
- aa is the one-letter reference amino acid for a site or the normalized residue code for a control. aa_group is its matching class. decile runs from 1 to 10 and was computed before exclusions. partner denotes the nearest recorded partner class for an 8 Å interface event or outside otherwise.
- The six binary event columns distinguish direct transition/cofactor metal contact at 3 Å, inter-copy proximity at 5 and 8 Å, the two metal-adjacent interface definitions at 10 and 8 Å, and transition/cofactor metal proximity at 8 Å. A one denotes the event. The archived structural rules are documented under upstream/archived_source.

## Algorithm and limits

Within each chain, use the first tier with at least 20 eligible residues. Try the same amino acid in the same decile, within one decile or anywhere, then the same group within one decile or anywhere, then any residue within one decile or anywhere. Sort eligible rows by the first eight bytes of SHA-256 over the UTF-8 string 20260730|site_key|pdb|chain|residue_number|insertion, using the literal site key even though it also contains separators. Take the lowest 20. The expected count is the sum of the positive fractions for all cases.

The main calculation starts after cohort selection and exclusions. It cannot determine whether two records represent independent lineages or whether original chain selection was biologically appropriate. Agreement on aggregates cannot prove individual identity with an unavailable historical control roster. See upstream/README.md for the source-based checks.
