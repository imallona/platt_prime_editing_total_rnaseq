# ADR 0036: per-edit feature table

Status: accepted
Date: 2026-09-10

## Context

The readouts of one edit are in a dozen tables from different modules, and figure 4 compares them side by side.

## Decision

- `edit_features.py` writes `results/reports/edit_features.tsv`, one row per condition in group `edited`.
- Joined: editing, dropout screen scores per day and their slope, edgeR and camera counts, rMATS counts per class, acceptor direction, the panel 3c concordance call, the leading cNMF program, the fraction of each published cohort's A3SS events also called by the edit, distances in the 9K1R structure.
- An edit absent from a source has NA there, never 0. A table not written under the configuration is left out.
- DE, splicing and cryptic calls are thresholded against the chr10 against chr6a contrast of the same run: 0 genes and 4 splicing events on 2026-09-05.
- Categories, missense and nonsense edits: `fitness and transcriptome` (depleted in the screen on any day, plus a DE or splicing call), `transcriptome only`, `fitness only`, `neither`. Synonymous edits: `synonymous`.
- `fitness_slope_only`: never depleted on a single day, depletion slope under the FDR.
- Screen tables are copies from the `platt_sf3b1_dropout_screen` repository, which does not commit its results. `config/dropout_screen/provenance.tsv` records its commit and each file's sha256.
- A stop is `*` in the screen and `ter` in the conditions table.

## Consequences

- 2026-09-05 tables. `fitness and transcriptome`: G241ter, T358A, K700E, K741E, L747W, A1190E. `transcriptome only`: W658C, A1076V, N626D, G915R, A708V, R739G, L544P, K666R. W658C is the one slope only edit.
- Burial column: percentile, among the SF3B1 residues modelled in the RNA-bound entry, of the count of C-alpha atoms within 10 A of the residue's own.
- The camera tables are undeclared side outputs of `edger_dge`: passed as params, columns NA where the files are missing.
