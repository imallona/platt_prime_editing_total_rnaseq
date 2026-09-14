# ADR 0025: edit clustering by shared events

Status: accepted
Date: 2026-09-04

## Context

The UpSet panels give the intersections and their sizes but do not group the edits. The edits call 65 to 947 events at the configured thresholds. The Jaccard index is bounded above by the ratio of the two set sizes, so a 65 event edit and a 947 event edit cannot exceed 0.069. Rarefying the 947 list to 65 discards the events that could be shared; rarefaction suits a within-set quantity (ADR 0024).

## Decision

`event_sharing.py` writes three numbers per pair. `jaccard` is shared over union, with its ceiling `size_bound` beside it. `overlap_coefficient` is shared over the smaller list and has no size bound.

The null draws, per edit, a set of its observed size from the interpretable events of that class, so size is in the null. Benjamini-Hochberg across the pairs of a class.

Tests run per event class and pooled, with the class in the pooled key so an A3SS and an SE cannot share a coordinate string. Events are keyed on coordinates, since the rMATS ID is renumbered per run. The control against control calls are subtracted from every edit's list first, as in `splicing_event_overlaps_across_edits.Rmd`. The report clusters 1 minus the Jaccard index with average linkage and draws both similarities as heatmaps in that order.

## Consequences

On the 2026-08-22 tables at the configured thresholds, 15 edits pooled, 57 of 105 pairs share more than their sizes give at q 0.05. The Jaccard index correlates with its size ceiling at Spearman 0.04 and with the smaller list's length at 0.21.

The tree separates K700E, K741E, W658C, L747W, R739G, K666R and N626D, the HEAT 4-8 residues, from the rest, at a cophenetic correlation of 0.97.

On the overlap coefficient the block is nested: 93 percent of K666R's 126 events are among K700E's 947 and among W658C's 508, and 92 percent of R739G's 65 are among K741E's. G915R and A1076V share little with any edit.

The null does not model callability, so a pair sharing only well covered events still clears it.
