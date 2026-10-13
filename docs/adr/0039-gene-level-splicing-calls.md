# ADR 0039: gene level splicing calls

Status: accepted
Date: 2026-09-28

## Context

A gene by gene comparison of splicing and expression needs the called events with their gene, and the genes that could have been called. `rmats_summary.tsv` has counts only. `questions.Rmd` rebuilds gene calls from the MATS tables at render time with no testable set, so a gene with no testable event counts as not spliced.

## Decision

`significant_events.py`, rule `significant_events`, writes two tables under `results/splicing/rmats/`:

- `significant_events.tsv`: every event counted by `collect_rmats`, with contrast, class, event key, gene, deltaPSI (group 1 minus group 2, the edit first) and the recomputed FDR.
- `tested_genes.tsv`: per contrast, class and gene, the events left by the coverage rule and the shared PSI filter before the test.

Filters and FDR come from `rmats_tables.py`, so both tables and `rmats_summary.tsv` count the same events.

## Consequences

On the 2026-09-05 tables: 8292 events over the 15 edits with calls, 11942 testable genes, every contrast and class count equal to `rmats_summary.tsv`.

Not done yet: restricting the background of the same-gene overlap in `questions.Rmd` to `tested_genes.tsv`.
