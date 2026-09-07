# ADR 0031: the mutant structures against the wild type

Status: accepted
Date: 2026-09-07

## Context

ADR 0029 places the edits in wild type structures and says what a position is, not what a substitution does. Zhang et al. 2025 deposited two mutant structures of the same complex on the same RNA construct: K700E as 9K1W at 3.5 A and R625H as 9K1Y at 3.1 A, beside the wild type 9K1R. Their reading is that the protein and the branch point pocket do not change and the polypyrimidine tract no longer exits past residue 700 but swings about 35 degrees and leaves through HEAT repeats 6 to 8. K700E is in this panel; R625H is not, and is read as the second instance of the same experiment.

A predicted mutant fold would not answer this. Structure predictors return the wild type fold for a point substitution, and the claim is about where the RNA goes, which a monomer prediction has no RNA to say.

## Decision

`sf3b1_mutant_shift.py` superposes one mutant entry onto the wild type on the shared SF3B1 C-alpha atoms and writes four tables: the C-alpha displacement of every protein residue, with the distance of each SF3B1 residue to the intron and to the tract in both entries; the displacement and B factor of every intron and U2 nucleotide; each of the 16 edits against the intron and the tract in both entries; and a meta table with the RMSD, the branch point, the tract nucleotides and the exit angle. The superposition is a Kabsch fit added to `mmcif.py`, so the environments still need no structure library.

The tract comes from the geometry rather than being typed in: the intron nucleotides downstream of the branch point whose nearest U2 atom is beyond 8 A in the wild type, which is the unpaired 3' stretch. The exit angle is between the wild type and the mutant direction of the last three tract steps, after superposition, and changes with that window.

Three guards fail the rule. The mutant entry has to match UniProt at every modelled position except the declared one, where it has to carry the declared residue; the wild type entry has to match everywhere. The wild type branch point has to be an adenine in the pocket of the mutant too. The superposition RMSD has to stay under `structure.rmsd_ceiling_A`, otherwise the two entries are not the same complex and no per-residue displacement means anything.

The branch point is searched for in the wild type only. A36 and A38 of this construct both lie within 4 A of K1071, so the search flips between them; PHF5A Y36 stacks on A36 alone and separates them.

The report reads nothing from the run, so it renders on the laptop from the PDB files, UniProt and the conditions table.

## Consequences

Over 808 shared C-alpha atoms K700E superposes on the wild type at 0.91 A and R625H at 1.02 A, below the resolution of either map, and the HEAT 4-8 window moves no more than the rest. The branch point adenosine moves 0.3 A. The tract moves 1.7 to 7.9 A and its exit turns 44 degrees in K700E, 24 in R625H. The nearest intron atom to residue 700 goes from 3.2 A in the wild type to 11.7 A in K700E and 6.2 A in R625H. Residue 700 in 9K1W reads glutamate, which is why the numbering guard carries an allowance for the declared substitution.

In K700E the tract leaves K700, T703 and I704 and gains E783 and R828 past HEAT 7, while K741 keeps its contact; R625H lays the same end on the HEAT 4 face around K666 instead. Every distance at the tract end rests on B factors three to four times those of the branch point.
