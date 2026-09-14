# ADR 0029: edits in the spliceosome structure

Status: accepted
Date: 2026-09-04

## Context

The 16 edits are named by residue, and branch point recognition was being inferred from the HEAT repeat number alone. Three human structures give positions: the SF3b core at 3.1 A with no RNA (5IFE, Cretu et al. 2016), the SF3b core with the intron and U2 snRNA at 3.8 A (9K1R, Zhang et al. 2025), and the Bact spliceosome at 4.5 A with U2 snRNA and pre-mRNA (6FF7, Haselbach et al. 2018). A structure gives placement: whether a residue lines the pocket, faces the RNA, sits at a partner interface, is buried, or is unmodelled.

## Decision

`mmcif.py` reads mmCIF atoms and chains without a structure library, so the two rule environments need nothing new. `sf3b1_structure.py` runs once per RNA-bound entry against the same RNA-free core and writes one row per edit: HEAT repeat from UniProt, whether the residue is modelled in each entry, a burial index, distances to the branch point adenosine, the pre-mRNA and U2 snRNA, and distances to PHF5A, SF3B3 and SF3B5 in both entries. Columns are named apo and bound, and the entry is a column, so a new entry is a config line. Distances are to the nearest heavy atom, with a percentile against every modelled SF3B1 residue. A second table covers every pair of edits: the C-alpha distance, the nearest heavy atom distance, and the distance from their midpoint to any RNA.

Chains are found by entity description, since the same protein is chain B in one entry and X in the other. The UniProt entry is committed under `config/` at entry version 227.

Four checks fail the rule. The wild type in every edit's name matches UniProt at that position. The residue at every modelled position of both entries matches the UniProt sequence: 829 and 881 residues, no mismatch. The branch point adenosine is the pre-mRNA base closest to the pocket residues of Cretu et al., and must be an adenine. PHF5A Y36 and SF3B1 K1071 must be within 8 A of it, the published pocket.

The apo and bound entries are not required to agree on partner distances. On real data PHF5A differed by 15 A at L747W and SF3B5 by 18 A at the median; the solenoid closes around the branch helix on RNA binding (Cretu et al. 2018). Both entries are written.

9K1R is the entry for the figures, since it models the intron along the HEAT 4-8 face. 6FF7 is kept as a whole spliceosome. The report answers nine questions, from sequence position to which edits face each other, joined to this run's splicing readouts. A PyMOL script per RNA-bound entry is written for a 3D figure; the report renders 2D projections only.

## Consequences

The branch point adenosine is pre-mRNA A36 in 9K1R and A394 in 6FF7, and passes the pocket check in both.

Thirteen edits are modelled; G241ter, T358A and P363P are in the disordered N-terminus that no entry models. Two edits line the adenosine pocket: A1076V at 7.0 A in 9K1R and 5.8 in 6FF7, in the closest 2 percent of SF3B1 residues, and A1190E at 7.4 and 6.8. Both are mid-range on every readout of this run. The HEAT 4-8 edits sit 45 to 60 A from the adenosine and, in 9K1R, 3.2 to 10.9 A from the intron: K700E, K741E and N626D contact it, K666R and W658C line it. Distance to the intron ranks the edits by effect (Spearman -0.54 to -0.60 across three readouts), and distance to the adenosine ranks them the other way. Thirteen points from one run.

In 6FF7 alone the HEAT 4-8 edits are 34 to 47 A from any RNA. 6FF7 carries 48 pre-mRNA nucleotides around the branch point and none of the intron upstream; 9K1R carries 25 nucleotides of intron and 15 of U2 snRNA along the HEAT 4-8 face, where the same edits are 3 to 11 A from RNA. A distance to RNA is a distance to the RNA an entry models, so the report shows the two entries side by side. SUGP1, the partner those edits lose (Zhang et al. 2023), is in neither entry.

G915R and A1076V lie on either side of a space with HEAT 8 between them, 26 A apart. Their midpoint is 17 A from any RNA in 9K1R and 16 A in 6FF7. A one-off scan of ten further RNA-bound SF3B1 entries, from the 17S U2 snRNP to whole Bact spliceosomes, puts that midpoint no closer than 13 A to modelled RNA.

The pocket check uses the published pocket residues. K700 and K741 line the intron path.
