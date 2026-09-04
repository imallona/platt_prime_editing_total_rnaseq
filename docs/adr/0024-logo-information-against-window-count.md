# ADR 0024: testing a logo's information against its window count

Status: accepted
Date: 2026-09-04

## Context

The cryptic acceptor report draws one bits logo per edit. A bits logo plots information content, `2 - H`, and the plug-in estimate of `H` from n observations is too low, so the height is too high by about `(K - 1) / (2 n ln 2)` bits per position. Over the 55 position window that is 9.9 bits of bias at 12 windows and 0.8 at 140.

The edits span exactly that range, 12 windows for K666R and 140 for K700E. Summed over the window the observed heights rank at Spearman -0.93 against the window count, so the ranking of the logos by apparent conservation is close to the reverse ranking by how many events each edit called. A reader comparing two logos was reading n.

The report already carried a resolution note, the standard error of a proportion at 0.25. That says a letter wobbles. It does not say the height is displaced in one direction, and it is the displacement that inverts the ranking.

## Decision

`logo_information.py` reports three things per edit beside the logo.

The Miller-Madow correction, using the bases seen at a position rather than four. A position where only one base ever occurs has nothing to correct, and assuming four overcorrects exactly the positions that carry the signal.

A per position null: `information_draws` draws of that edit's own window count from that edit's own base composition, with no positional preference. A position above the 95th percentile favours a base beyond what the windows are made of. Benjamini-Hochberg across the 55 positions.

A leave-one-out pooled null on the whole window: the same number of acceptors drawn from every other edit's windows, `information_draws` times, and the share of draws reaching this edit's total. Benjamini-Hochberg across the edits. Leave-one-out because a pool containing the edit already contains most of what is being tested.

Rarefaction to the smallest edit's window count, which is what the distance section of the same report already does, so the totals can be read across edits.

The logos stay as they are and the section above them says to read a height within an edit rather than between edits.

## Consequences

On the 2026-08-26 configured set, seven edits, no edit's total information clears the pooled null after correction. K666R is the smallest raw p at 0.029 and q 0.21. The apparent differences between the logos are window count.

Rarefied to 12 windows the totals run 18.2 to 24.4 bits with a per draw SD of 1.0 to 2.0, and the Spearman against the window count falls from -0.93 to -0.36. K666R keeps its observed value with no spread, since it is the edit that sets the depth, so it cannot be rarefied and its position above the others is not measured against a matched draw.

Outside the AG the count of positions clearing the per position null runs *with* the window count, Spearman 0.78: K700E has 9 and R739G has 1. That is a power ranking, not a conservation ranking, and the report says so. The positions themselves are the AG context at -4 and -3, the first exonic bases at +1 to +5, and the polypyrimidine tract at -15, -9 and -6 for the two deepest edits.

The per position null is composition only. A position above it is selected relative to what that edit's windows are made of, which is not the same as selected differently from another edit. The pairwise question stays with `acceptor_profile_distances.py` and ADR 0015.
