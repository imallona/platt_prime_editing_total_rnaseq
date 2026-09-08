# ADR 0015: the distance between two edits' acceptor profiles

Status: accepted
Date: 2026-08-26

## Context

`cryptic_acceptor_logos.html` clusters the edits by the sequence around the acceptors they gain, and the first version flattened each edit's position frequency matrix to a vector and used 1 minus the Pearson correlation. Three things separate two such matrices and only one is the question: base composition is not, since an edit whose acceptors sit in GC rich introns differs at every position at once without favouring a base at a given offset; the window count is not either, and it runs from 12 to 140 across the edits that clear the floor. A correlation between flattened matrices confounds all three and has no scale.

## Decision

Compute the distance in `acceptor_profile_distances.py` as the Jensen-Shannon divergence between two profiles, averaged over positions, in bits: symmetric, bounded by 1, zero for identical profiles. Frequencies carry a pseudocount of one observation split in proportion to that edit's own composition, so a rare base keeps a small prior rather than an inflated ratio.

Composition is reported twice rather than removed once. `js_bits` is the raw profile; `js_bits_corrected` divides each position by the edit's own composition and renormalises, and falls below the raw distance exactly when composition is what separated the pair. Neither is right alone, since the polypyrimidine tract is itself compositional, and the GC difference of each pair sits beside both.

Unequal counts are handled by rarefaction: every edit is subsampled without replacement to the smallest usable edit's window count, 200 times, and the mean and spread over draws are reported. The floor is the distance between two independent resamples of one edit at that same depth, and it is drawn on the figure and on the dendrogram.

`cryptic_acceptors.py` also writes a selection funnel per edit: events tested, interpretable at the read floor, called, gaining the upstream acceptor, and inside the shift window.

## Consequences

On the 2026-08-25 tables the floor is 0.077 bits at a depth of 12 windows and the pairs run from 0.034 to 0.090 bits. One pair of 21 sits more than one draw-to-draw standard deviation above the floor.

Rarefying to 12 windows throws away most of what the 140 event edit carries. `js_bits_all_windows` keeps the unrarefied number for reference, and it is not comparable across pairs: a pair involving a small edit is inflated by its own sampling noise.

On the 2026-08-26 tables the funnel reads 210872 A3SS events tested for A1076V, 44761 interpretable, 58 called, 46 gaining the upstream acceptor and 0 in the window; for K700E it is 220259, 45454, 363, 171 and 140. The reduction is at the calling step, so widening the shift window would add little; more events per edit come from more replicates or a looser effect size threshold.

The logos are drawn on both scales, bits and percent. Bits ranks the positions by how much they are selected; percent stacks every position to the same height, which keeps a weak preference readable and shows its direction against the 25 percent an unselected base takes.

ggseqlogo numbers the matrix columns from 1 whatever the matrix is named, so the report puts the real offsets back as labels on every fifth position.
