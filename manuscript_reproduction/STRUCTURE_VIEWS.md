# Structural views

Figure 3 A–C show single X-ray reference chains from the bundled mmCIF files.
Gold boxes locate the selected regions and paired solid lines connect them to the enlarged views.
A and B each show one site; C shows both PaoB sites in a common projection.
Outlined atoms are the measured atoms. Dashed lines show distances, not bonds.

Atom centres come from the deposited coordinates. Symbol sizes are illustrative.
The views are independently oriented and scaled. In C, the projection preserves
both measured distances. Only the measured Fe atoms are drawn for the clusters.
The B/C residue side chains and other cluster atoms are omitted for clarity.

- GuaD, 6OHB chain A, His82 Nε2 to Zn, 2.01 Å
- BioB, 1R30 chain B, Tyr258 backbone O to Fe1 in FES, 7.81 Å
- PaoB, 5G5G chain B, Tyr123 backbone N to Fe3 in SF4, 6.78 Å
- PaoB, 5G5G chain B, Glu142 backbone N to Fe1 in SF4, 7.90 Å

Variant codes label recorded substitutions. The atom views show the reference
residues, without modelling mutant structures or complete biological assemblies.

The code in `figures/code/main/structure_sites.py` checks mmCIF fingerprints
and recomputes the four distances. `structure_regions.py` draws the selected
atoms and `Figure_3.py` lays out the views.
`render_structures.py` and `blender_structures.py` regenerate the chain
overviews. Figure S3 uses matching purple and gold metal colours.

Measured distances are labelled alongside the dashed atom-to-metal lines in each detail.
