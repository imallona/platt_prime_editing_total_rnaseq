# ADR 0031: mutant structures and the wild type

Status: accepted
Date: 2026-09-07

## Context

ADR 0029 gives positions in wild type structures. Zhang et al. 2025 deposited two mutant structures of the same complex and RNA construct beside the wild type 9K1R: K700E as 9K1W at 3.5 A and R625H as 9K1Y at 3.1 A. They report an unchanged protein and branch point pocket, and a polypyrimidine tract that no longer exits past residue 700: it swings about 35 degrees and leaves through HEAT repeats 6 to 8. K700E is in this panel; R625H is a second instance. A predicted mutant fold would return the wild type fold for a point substitution, and the claim concerns the RNA.

## Decision

- `sf3b1_mutant_shift.py` superposes one mutant entry onto the wild type on the shared SF3B1 C-alpha atoms, with a Kabsch fit added to `mmcif.py`.
- Four tables: displacement of every protein residue, with its distance to the intron and the tract in both entries; displacement and B factor of every intron and U2 nucleotide; the 16 edits against the intron and the tract; a meta table with the RMSD, the branch point, the tract nucleotides and the exit angle.
- Tract: intron nucleotides downstream of the branch point with the nearest U2 atom beyond 8 A in the wild type, the unpaired 3' stretch.
- Exit angle: between the wild type and mutant directions of the last three tract steps. It changes with that window.
- Three checks fail the rule: UniProt match at every modelled position, except the declared residue of the mutant entry; an adenine at the wild type branch point in the mutant pocket; superposition RMSD under `structure.rmsd_ceiling_A`, above which the two entries are not the same complex.
- The branch point is searched for in the wild type only: A36 and A38 are both within 4 A of K1071, and PHF5A Y36 stacks on A36 alone.
- The report reads nothing from the run. It renders on the laptop from the PDB files, UniProt and the conditions table.

## Consequences

- Over 808 shared C-alpha atoms K700E superposes at 0.91 A and R625H at 1.02 A, below the resolution of either map. The HEAT 4-8 window moves no more than the rest.
- The branch point adenosine moves 0.3 A.
- The tract moves 1.7 to 7.9 A. Its exit turns 44 degrees in K700E, 24 in R625H.
- Nearest intron atom to residue 700: 3.2 A in the wild type, 11.7 A in K700E, 6.2 A in R625H.
- Residue 700 in 9K1W is glutamate, the reason for the declared substitution in the numbering check.
- In K700E the tract loses K700, T703 and I704 and gains E783 and R828 past HEAT 7; K741 keeps its contact. In R625H the same end is on the HEAT 4 face around K666.
- B factors at the tract end are three to four times those of the branch point.
