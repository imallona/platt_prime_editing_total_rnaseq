# ADR 0015: acceptor profile distance

Status: accepted
Date: 2026-08-26

## Context

`cryptic_acceptor_logos.html` clusters the edits by the sequence around the acceptors they gain. The first version flattened each edit's position frequency matrix to a vector and used 1 minus the Pearson correlation, which confounds three things and has no scale: base composition, the window count (12 to 140 across the edits that clear the floor), and the preference for a base at a given offset, which is the question.

## Decision

`acceptor_profile_distances.py` uses the Jensen-Shannon divergence between two profiles, averaged over positions, in bits: symmetric, bounded by 1, zero for identical profiles. Frequencies carry a pseudocount of one observation split in proportion to that edit's own composition.

`js_bits` is the raw profile; `js_bits_corrected` divides each position by the edit's own composition and renormalises, and falls below the raw distance when composition separated the pair. Both are reported with each pair's GC difference, since the polypyrimidine tract is itself compositional.

Unequal counts are handled by rarefaction: every edit is subsampled without replacement to the smallest usable edit's window count, 200 times, and the mean and spread over draws are reported. The floor is the distance between two independent resamples of one edit at that depth, drawn on the figure and the dendrogram.

`cryptic_acceptors.py` writes a selection funnel per edit: events tested, interpretable at the read threshold, called, gaining the upstream acceptor, and inside the shift window.

## Consequences

On the 2026-08-25 tables the floor is 0.077 bits at a depth of 12 windows and the pairs run from 0.034 to 0.090 bits. One pair of 21 sits more than one draw-to-draw standard deviation above the floor.

`js_bits_all_windows` keeps the unrarefied number, which is not comparable across pairs: a pair involving a small edit is inflated by its own sampling noise.

On the 2026-08-26 tables the funnel reads 210872 A3SS events tested for A1076V, 44761 interpretable, 58 called, 46 gaining the upstream acceptor and 0 in the window; for K700E it is 220259, 45454, 363, 171 and 140. The reduction is at the calling step, so more events per edit come from more replicates or a looser effect size threshold rather than a wider shift window.

The logos are drawn in bits and in percent. Bits ranks the positions by how much they are selected; percent stacks every position to the same height, against the 25 percent an unselected base takes.

ggseqlogo numbers the matrix columns from 1 whatever the matrix is named, so the report puts the real offsets back as labels on every fifth position.
