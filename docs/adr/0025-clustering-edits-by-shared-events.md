# ADR 0025: clustering the edits by the events they share

Status: accepted
Date: 2026-09-04

## Context

The UpSet panels answer which intersections exist and how large each one is. They do not group the edits, and at 15 edits the number of distinct intersections is larger than anyone reads off a bar chart. The question asked was whether the edits can be clustered by how many events they have in common.

The obstacle is set size. The edits call between 65 and 947 events at the configured thresholds, and the Jaccard index of two sets is bounded above by the ratio of their sizes: an edit with 65 events and one with 947 cannot exceed 0.069 however much they agree.

Rarefying both sets to the smaller one does not fix it. Cutting the 947 event list to 65 discards the events that could have been shared, so a small list wholly contained in a large one comes out lower after rarefaction than before. Rarefaction is the right tool for a within-set quantity, as in ADR 0024; it is the wrong one for containment.

## Decision

`event_sharing.py` writes three numbers per pair and no single headline.

`jaccard` is shared over union, with `size_bound`, its own ceiling, beside it, so the reader can see when the ceiling is what they are looking at.

`overlap_coefficient` is shared over the smaller list. It has no size bound and answers a different question: how much of the shorter list the longer one contains.

The null draws each edit a set of **its own observed size** from the events the filters left interpretable in that class. Size enters the null rather than being corrected out of the statistic, so a pair is asked whether it shares more than two lists of exactly those two sizes would. Benjamini-Hochberg across the pairs of a class.

Per event class and pooled. The pooled key carries the class, so an A3SS and an SE cannot collide on one coordinate string. Events are keyed on coordinates, not the rMATS ID, which is renumbered per run.

The control against control contrast's calls are subtracted from every edit's list first, as `splicing_event_overlaps_across_edits.Rmd` already does.

The report clusters 1 minus the Jaccard index with average linkage and draws both similarities as heatmaps on that order.

## Consequences

On the 2026-08-22 tables at the configured thresholds, 15 edits pooled, 57 of 105 pairs share more than their sizes give at q 0.05. The Jaccard index correlates with its own size ceiling at Spearman 0.04 and with the smaller list's length at 0.21, so the bound is real in principle and is not what orders these pairs.

The tree separates a block of seven, K700E, K741E, W658C, L747W, R739G, K666R and N626D, from the rest. Those are the HEAT 4-8 residues, the same group the acceptor and expression results point at. Cophenetic correlation 0.97.

The overlap coefficient says the block is nested rather than merely overlapping: K666R's 126 events are 93 percent inside K700E's 947 and 93 percent inside W658C's 508, and R739G's 65 are 92 percent inside K741E's. An edit calling few events is calling the same events as K700E, not different ones.

G915R and A1076V sit outside the block. They are different from the hotspot, and the difference is that they share little with anything, not that they share a programme of their own.

The null does not know that a well covered event is callable in every edit, so a pair sharing only the events that are easy to call still clears it. What it rules out is that a pair's overlap is what two lists of those lengths give by chance.
