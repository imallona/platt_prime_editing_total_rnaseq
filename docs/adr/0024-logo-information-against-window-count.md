# ADR 0024: testing a logo's information against its window count

Status: accepted
Date: 2026-09-04

## Context

The cryptic acceptor report draws one bits logo per edit. A bits logo plots information content, `2 - H`, and the plug-in estimate of `H` from n observations is too low, so the height is too high by about `(K - 1) / (2 n ln 2)` bits per position. Over the 55 position window that is 9.9 bits of bias at 12 windows and 0.8 at 140.

The edits span exactly that range, 12 windows for K666R and 140 for K700E. Summed over the window the observed heights rank at Spearman -0.93 against the window count, so the ranking of the logos by apparent conservation is close to the reverse ranking by how many events each edit called. A reader comparing two logos was reading n.

The report carried a resolution note, the standard error of a proportion at 0.25, which is symmetric and does not say the height is displaced upward.

ggseqlogo applies Schneider's first order correction when given sequences, and none when given a frequency matrix, which is what the report passes. The drawn heights are therefore uncorrected. The correction would not settle it either: at 12 windows it removes about a quarter of the bias.

## Decision

`logo_information.py` reports three things per edit beside the logo.

The Miller-Madow correction, using the bases seen at a position rather than four. A position where only one base ever occurs has nothing to correct, and assuming four overcorrects exactly the positions that carry the signal.

A per position null: `information_draws` draws of that edit's own window count from that edit's own base composition, with no positional preference. A position above the 95th percentile favours a base beyond what the windows are made of. Benjamini-Hochberg across the 55 positions.

A leave-one-out pooled null on the whole window: the same number of acceptors drawn from every other edit's windows, `information_draws` times, and the share of draws reaching this edit's total. Benjamini-Hochberg across the edits. Leave-one-out because a pool containing the edit already contains most of what is being tested.

Rarefaction to the smallest edit's window count, which is what the distance section of the same report already does, so the totals can be read across edits.

The logos stay as they are and the section above them says to read a height within an edit rather than between edits.

## Consequences

On the 2026-08-26 configured set, seven edits, no edit's total clears the pooled null; K666R has the smallest p, 0.029, q 0.21.

Rarefied to 12 windows the totals run 18.2 to 24.4 bits with a per draw SD of 1.0 to 2.0, and the Spearman against the window count moves from -0.93 to -0.36. K666R sets the depth, so its value carries no spread.

Outside the AG, the count of positions clearing the per position null rises with the window count, Spearman 0.78: K700E has 9, R739G has 1. The count depends on power. The positions are the AG context at -4 and -3, the first exonic bases, and the polypyrimidine tract at -15, -9 and -6 for the two deepest edits.

The per position null is composition only, so a position above it is selected relative to that edit's own windows, not relative to another edit. The pairwise question stays with `acceptor_profile_distances.py`, ADR 0015.
