# ADR 0029: edits in the spliceosome structure

Status: accepted
Date: 2026-09-04
HEAT repeats and the hotspot region superseded by ADR 0051 (2026-11-26).

## Context

The 16 edits are named by residue, and branch point recognition was inferred from the HEAT repeat number alone. Three human structures give positions:

- 5IFE: SF3b core at 3.1 A, no RNA (Cretu et al. 2016).
- 9K1R: SF3b core with the intron and U2 snRNA at 3.8 A (Zhang et al. 2025).
- 6FF7: Bact spliceosome at 4.5 A with U2 snRNA and pre-mRNA (Haselbach et al. 2018).

## Decision

- `mmcif.py` reads mmCIF without a structure library.
- `sf3b1_structure.py` runs once per RNA-bound entry against the RNA-free core. Per edit: HEAT repeat from UniProt, burial, nearest heavy atom distances to the branch point adenosine, the pre-mRNA, U2 snRNA, PHF5A, SF3B3 and SF3B5, each with a percentile against every modelled SF3B1 residue. Per pair of edits: distances between them and from their midpoint to any RNA.
- Columns are named apo and bound and the entry is a column, so a new entry is a config line.
- Chains are found by entity description: the same protein is chain B in one entry and X in the other.
- UniProt entry committed under `config/` at entry version 227.
- Four checks fail the rule: the wild type of every edit matches UniProt; every modelled residue of both entries matches UniProt (829 and 881 residues, no mismatch); the branch point adenosine, the pre-mRNA base closest to the pocket residues of Cretu et al., is an adenine; PHF5A Y36 and SF3B1 K1071 are within 8 A of it.
- Apo and bound partner distances are both written and need not agree: PHF5A differed by 15 A at L747W and SF3B5 by 18 A at the median, as the solenoid closes around the branch helix on RNA binding (Cretu et al. 2018).
- 9K1R is the figure entry: it models the intron along the HEAT 4-8 face. 6FF7 is kept as a whole spliceosome.
- The report has nine questions and 2D projections. A PyMOL script per RNA-bound entry is written for a 3D figure.

## Consequences

- Branch point adenosine: pre-mRNA A36 in 9K1R, A394 in 6FF7. Pocket check passed in both.
- Thirteen edits are modelled. G241ter, T358A and P363P are in the disordered N-terminus.
- Adenosine pocket: A1076V (7.0 A in 9K1R, 5.8 in 6FF7, closest 2 percent of SF3B1 residues) and A1190E (7.4 and 6.8). Both are mid-range on every readout of this run.
- HEAT 4-8 edits: 45 to 60 A from the adenosine and, in 9K1R, 3.2 to 10.9 A from the intron. K700E, K741E and N626D contact it; K666R and W658C line it.
- Distance to the intron ranks the edits by effect (Spearman -0.54 to -0.60 across three readouts); distance to the adenosine ranks them the opposite way. Thirteen points, one run.
- A distance to RNA depends on the RNA modelled, so the report shows both entries. 6FF7 has 48 pre-mRNA nucleotides around the branch point and no upstream intron: HEAT 4-8 edits 34 to 47 A from any RNA. 9K1R has 25 nucleotides of intron and 15 of U2 snRNA along the HEAT 4-8 face: 3 to 11 A.
- SUGP1, the partner lost by those edits (Zhang et al. 2023), is in neither entry.
- G915R and A1076V are 26 A apart, with HEAT 8 between them. Midpoint to any RNA: 17 A in 9K1R, 16 A in 6FF7, at least 13 A in a one-off scan of ten further RNA-bound SF3B1 entries.
- K700 and K741 line the intron path, outside the published pocket used by the check.
