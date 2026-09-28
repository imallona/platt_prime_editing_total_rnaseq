# ADR 0039: gene level splicing calls

Status: accepted
Date: 2026-09-28

## Context

Comparing splicing with expression gene by gene needs the called events with their gene, and the genes that could have been called. `rmats_summary.tsv` holds counts only. `questions.Rmd` rebuilds gene calls from the MATS tables at render time and has no testable set, so a gene with no testable event counts as not spliced.

## Decision

`significant_events.py`, rule `significant_events`, writes two tables under `results/splicing/rmats/`:

- `significant_events.tsv`: every event `collect_rmats` counts, with contrast, class, event key, gene, deltaPSI (group 1 minus group 2, the edit first) and the recomputed FDR.
- `tested_genes.tsv`: per contrast, class and gene, the events left by the coverage rule and the shared PSI filter before the test.

The filters and the FDR come from `rmats_tables.py`, so the two tables and `rmats_summary.tsv` count the same events.

## Consequences

On the 2026-09-05 tables: 8292 events over the 15 edits with calls, 11942 testable genes, and every contrast and class count equal to `rmats_summary.tsv`.

The same-gene overlap in `questions.Rmd` could restrict its background to testable genes by reading `tested_genes.tsv`. Not done yet.
