# ADR 0025: edit clustering by shared events

Status: accepted
Date: 2026-09-04

## Context

The UpSet panels do not group the edits. Edits call 65 to 947 events, and the Jaccard index is bounded by the ratio of the set sizes: 65 against 947 cannot exceed 0.069. Rarefying 947 to 65 discards the shareable events (ADR 0024).

## Decision

- `event_sharing.py` writes per pair `jaccard`, its bound `size_bound` and `overlap_coefficient` (shared over the smaller list, no size bound).
- Null: per edit, a random set of its size from the interpretable events of the class. Benjamini-Hochberg across the pairs of a class.
- Tests per event class and pooled, with the class in the pooled key.
- Events keyed on coordinates: the rMATS ID is renumbered per run.
- Control against control calls subtracted first, as in `splicing_event_overlaps_across_edits.Rmd`.
- Report: average linkage on 1 minus Jaccard, heatmaps of both similarities in that order.

## Consequences

2026-08-22 tables, configured thresholds, 15 edits pooled:

- 57 of 105 pairs share more than expected at q 0.05.
- Jaccard against its size bound: Spearman 0.04. Against the smaller list's length: 0.21.
- The HEAT 4-8 residues (K700E, K741E, W658C, L747W, R739G, K666R, N626D) separate from the rest, cophenetic correlation 0.97.
- Nested lists: 93 percent of K666R's 126 events are in K700E's 947 and W658C's 508, 92 percent of R739G's 65 in K741E's.
- G915R and A1076V share little with any edit.
- The null ignores callability, so pairs sharing only well covered events pass it.
