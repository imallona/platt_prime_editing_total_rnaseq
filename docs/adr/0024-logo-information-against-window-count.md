# ADR 0024: logo information against window count

Status: accepted
Date: 2026-09-04

## Context

- A bits logo plots information content, `2 - H`. The plug-in estimate of `H` from n observations is too low, so heights are too high by about `(K - 1) / (2 n ln 2)` bits per position.
- Over the 55 position window the bias is 9.9 bits at 12 windows (K666R) and 0.8 at 140 (K700E). Summed over the window, observed heights rank at Spearman -0.93 against the window count.
- The report had only the standard error of a proportion at 0.25, which is symmetric.
- ggseqlogo applies Schneider's first order correction to sequences and none to a frequency matrix, the report's input. At 12 windows it removes about a quarter of the bias.

## Decision

`logo_information.py` reports per edit, beside the unchanged logo:

- The Miller-Madow correction with the bases seen at a position in place of four. Four overcorrects the positions with the strongest signal.
- A per position null: `information_draws` draws of the edit's window count from its own base composition. 95th percentile, Benjamini-Hochberg across the 55 positions.
- A leave-one-out pooled null on the whole window: the same number of acceptors drawn from every other edit's windows, `information_draws` times, with Benjamini-Hochberg across the edits.
- Totals rarefied to the smallest edit's window count, as in the distance section.

The section above the logos states that a height is read within an edit.

## Consequences

- 2026-08-26 configured set, seven edits: no total exceeds the pooled null. K666R has the smallest p, 0.029, q 0.21.
- Rarefied to 12 windows the totals are 18.2 to 24.4 bits with a per draw SD of 1.0 to 2.0, and the Spearman against the window count goes from -0.93 to -0.36. K666R sets the depth, so its value has no spread.
- Outside the AG, the number of positions above the per position null rises with the window count, Spearman 0.78: K700E has 9, R739G has 1. They are the AG context at -4 and -3, the first exonic bases, and the polypyrimidine tract at -15, -9 and -6 for the two deepest edits.
- The per position null is composition only. The pairwise comparison stays in `acceptor_profile_distances.py` (ADR 0015).
