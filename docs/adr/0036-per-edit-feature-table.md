# ADR 0036: one feature table over the edits

Status: accepted
Date: 2026-09-10

## Context

The readouts of one edit sit in a dozen tables written by different modules, and figure 4 compares them side by side.

## Decision

`edit_features.py` writes `results/reports/edit_features.tsv`, one row per condition in group `edited`. It joins editing, the dropout screen scores per day and their slope, edgeR and camera counts, rMATS counts per class, acceptor direction, the panel 3c concordance call, the leading cNMF program, the share of each published cohort's A3SS events the edit also calls, and distances in the 9K1R structure.

An edit absent from a source keeps NA in that source's columns, never 0. A table the configuration does not write is left out of the join.

The DE, splicing and cryptic calls are measured against the chr10 against chr6a contrast of the same run: 0 genes and 4 splicing events on 2026-09-05.

Categories for missense and nonsense edits: `fitness and transcriptome` when the screen calls the edit depleted on any day and the DE or splicing call holds; `transcriptome only` when only the latter holds; `fitness only`; `neither`. Synonymous edits are `synonymous`. An edit never depleted on a single day but with a depletion slope under the FDR is flagged `fitness_slope_only`.

The screen tables are copies from the `platt_sf3b1_dropout_screen` repository; `config/dropout_screen/provenance.tsv` records its commit and each file's sha256. That repository does not commit its results, so the sha256 is what pins the copy. The screen writes a stop as `*`, the conditions table as `ter`.

## Consequences

On the 2026-09-05 tables, G241ter, T358A, K700E, K741E, L747W and A1190E are `fitness and transcriptome`; W658C, A1076V, N626D, G915R, A708V, R739G, L544P and K666R are `transcriptome only`; W658C is the one slope only edit.

The burial column is the percentile, among the SF3B1 residues modelled in the RNA-bound entry, of the count of C-alpha atoms within 10 A of the residue's own.

The camera tables are side outputs `edger_dge` does not declare, so they are passed as params and their columns stay NA where the files are missing.
