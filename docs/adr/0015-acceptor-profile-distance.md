# ADR 0015: the distance between two edits' acceptor profiles

Status: accepted
Date: 2026-08-26

## Context

`cryptic_acceptors.html` clusters the edits by the sequence around the acceptors they gain. The first version flattened each edit's position frequency matrix to a vector and used 1 minus the Pearson correlation between two of them.

Three things separate two such matrices and only one is the question. The positional signal is what is being asked about. The base composition of the windows is not: an edit whose acceptors sit in GC rich introns differs from one whose acceptors do not, at every position at once, without either favouring a base at a given offset. The number of windows is not either, and it ranges from 12 to 140 across the edits that clear the event floor.

A correlation between flattened matrices confounds all three, and it has no scale: 1 minus r says nothing about whether a pair is further apart than two draws from one edit would be.

## Decision

Compute the distance in `acceptor_profile_distances.py`.

The distance is the Jensen-Shannon divergence between two profiles, averaged over positions, in bits. Symmetric, bounded by 1, and 0 for two identical profiles. Frequencies carry a pseudocount of one observation split between the bases in proportion to that edit's own composition, so a base that is rare in the windows keeps a small prior rather than an inflated ratio.

Composition is reported twice rather than removed once. `js_bits` is the raw profile and `js_bits_corrected` divides each position by the edit's own composition and renormalises. The corrected distance falls below the raw one exactly when composition is what separated the pair. Neither is right alone: the polypyrimidine tract is itself compositional, so dividing composition out removes signal along with the artefact. The GC difference of each pair is reported beside both.

Unequal counts are handled by rarefaction. Every edit is subsampled without replacement to the smallest usable edit's window count, 200 times, and the mean and spread over draws are reported.

The floor is the distance between two independent resamples of one edit at that same depth. It is drawn on the figure and on the dendrogram.

## Consequences

On the 2026-08-25 tables the floor is 0.077 bits at a depth of 12 windows and the pairs run from 0.034 to 0.090 bits. One pair of 21 sits more than one draw-to-draw standard deviation above the floor. The tree is drawn with the floor on it.

Rarefying to 12 windows throws away most of what the 140 event edit carries. `js_bits_all_windows` keeps the unrarefied number for reference, and it is not comparable across pairs: a pair involving a small edit is inflated by its own sampling noise.

The logos are drawn on both scales, bits and percent. Bits ranks the positions by how much they are selected; percent stacks every position to the same height, which keeps a weak preference readable and shows its direction against the 25 percent an unselected base takes.

ggseqlogo numbers the matrix columns from 1 whatever the matrix is named, so the report puts the real offsets back as labels on every fifth position.
