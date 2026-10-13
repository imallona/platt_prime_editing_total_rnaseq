# ADR 0015: acceptor profile distance

Status: accepted
Date: 2026-08-26

## Context

`cryptic_acceptor_logos.html` clusters the edits by the sequence around gained acceptors. The first distance, 1 minus the Pearson correlation of flattened position frequency matrices, has no scale. It confounds base composition, window count (12 to 140) and base preference per offset.

## Decision

- `acceptor_profile_distances.py`: Jensen-Shannon divergence between two profiles, averaged over positions, in bits, bounded by 1. Pseudocount of one observation, split by the edit's own composition.
- `js_bits` is the raw profile. `js_bits_corrected` divides each position by the edit's composition and renormalises. Both are reported with the pair's GC difference.
- Rarefaction: every edit is subsampled without replacement to the smallest usable edit's window count, 200 times.
- Baseline: the distance between two resamples of one edit at that depth, drawn on the figure and the dendrogram.
- `cryptic_acceptors.py` writes event counts per selection step: tested, interpretable at the read threshold, called, gaining the upstream acceptor, inside the shift window.

## Consequences

- 2026-08-25 tables: baseline 0.077 bits at 12 windows, pairs 0.034 to 0.090 bits. One pair of 21 is more than one draw-to-draw standard deviation above the baseline.
- `js_bits_all_windows` is unrarefied and not comparable across pairs.
- 2026-08-26 tables, A1076V: 210872 A3SS events tested, 44761 interpretable, 58 called, 46 upstream, 0 in the window. K700E: 220259, 45454, 363, 171 and 140. The loss is at calling, so more events need more replicates or a looser effect size threshold rather than a wider shift window.
- Logos are in bits and in percent, where an unselected base is 25 percent.
- ggseqlogo numbers columns from 1. The report labels every fifth position with its real offset.
