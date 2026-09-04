# ADR 0029: the edits placed in the spliceosome structure

Status: accepted
Date: 2026-09-04

## Context

The 16 edits are named by residue, and the question of whether an edit can act on branch point recognition was being answered from the HEAT repeat number alone. Three human structures give positions: the SF3b core at 3.1 A with no RNA (5IFE, Cretu et al. 2016), the SF3b core with the intron and U2 snRNA at 3.8 A (9K1R, Zhang et al. 2025), and the Bact spliceosome at 4.5 A with U2 snRNA and pre-mRNA bound (6FF7, Haselbach et al. 2018).

What a structure gives is placement, not mechanism. It cannot say whether a substitution distorts the pocket; it can say whether the residue lines the pocket, faces the RNA, sits at a partner interface, is buried, or is in a part of the protein no structure has captured.

## Decision

`mmcif.py` reads mmCIF atoms and chains without a structure library, so the two rule environments need nothing new. `sf3b1_structure.py` runs once per RNA-bound entry against the same RNA-free core, and writes one row per edit: HEAT repeat from UniProt, whether the residue is modelled in each entry, a burial index, distances to the branch point adenosine, the pre-mRNA and U2 snRNA, and distances to PHF5A, SF3B3 and SF3B5 in both entries. Column names say apo and bound rather than an accession, and the entry is a column, so adding an entry is a config line. Distances are to the nearest heavy atom and come with a percentile against every modelled SF3B1 residue. A second table gives every pair of edits: the C-alpha distance, the nearest heavy atom distance, and how far the midpoint between them is from any RNA, which is what answers whether RNA passes between two residues.

Chains are found by their entity description, not by letter, since the same protein is chain B in one entry and X in the other. The UniProt entry is committed under `config/` at entry version 227 so the numbering control does not move under the structures.

Four checks run before anything is written and each fails the rule. The wild type in every edit's name matches UniProt at that position. The residue at every modelled position of both entries matches the UniProt sequence: 829 and 881 residues, no mismatch. The branch point adenosine is found from the geometry, as the pre-mRNA base closest to the pocket residues Cretu et al. describe, and it has to be an adenine. PHF5A Y36 and SF3B1 K1071 have to be within 8 A of it, which is the published pocket.

A fifth check was written and removed. It required the apo and bound entries to agree on partner distances, on the premise that the SF3b core does not rearrange. On real data PHF5A differed by 15 A at L747W and SF3B5 by 18 A at the median. The solenoid closes around the branch helix on RNA binding (Cretu et al. 2018), so the difference is a result and both entries are written.

9K1R is the entry the figures are drawn from, since it models the intron along the face the HEAT 4-8 edits sit on; 6FF7 is kept because it is a whole spliceosome and because the difference between the two is itself a result. The report answers nine questions in order, from sequence position to which edits face each other, joined to this run's splicing readouts. A PyMOL script per RNA-bound entry is written for a 3D figure, since the report renders 2D projections only.

## Consequences

The branch point adenosine is found as pre-mRNA A36 in 9K1R and A394 in 6FF7, and passes the pocket control in both.

Thirteen edits are modelled; G241ter, T358A and P363P are in the disordered N-terminus that no entry captures. Two edits line the adenosine pocket: A1076V at 7.0 A in 9K1R and 5.8 in 6FF7, in the closest 2 percent of SF3B1 residues, and A1190E at 7.4 and 6.8. Both are middling on every readout of this run. The HEAT 4-8 edits sit 45 to 60 A from the adenosine and, in 9K1R, 3.2 to 10.9 A from the intron: K700E, K741E and N626D contact it, K666R and W658C line it. Distance to the intron ranks the edits by effect (Spearman -0.54 to -0.60 across the three readouts) and distance to the adenosine ranks them the other way, which is thirteen points from one run and is written as a description.

The first version of this analysis used 6FF7 alone and reported the HEAT 4-8 edits as 34 to 47 A from any RNA. That is a property of the model: 6FF7 carries 48 pre-mRNA nucleotides around the branch point and none of the intron upstream. 9K1R carries 25 nucleotides of intron and 15 of U2 snRNA along the HEAT 4-8 face, and the same edits are then 3 to 11 A from RNA. A distance to RNA is a distance to the RNA the entry models, and the report shows the two entries against each other for that reason. SUGP1, the partner those edits lose (Zhang et al. 2023), is in neither entry, so the mechanism of the strong edits is still not in these structures.

G915R and A1076V lie on either side of a space with HEAT 8 between them, 26 A apart, and their midpoint is 17 A from any RNA in 9K1R and 16 A in 6FF7. A one-off scan of ten further RNA-bound SF3B1 entries, from the 17S U2 snRNP to whole Bact spliceosomes, puts that midpoint no closer than 13 A to modelled RNA. No deposited entry places RNA between those two residues.

The first version of the pocket guard required K700 and K741 to be the edits closest to the adenosine, which was my misreading of Cretu et al.; they line the intron path, not the pocket. The real data refused it and the guard was corrected to the published pocket residues.
