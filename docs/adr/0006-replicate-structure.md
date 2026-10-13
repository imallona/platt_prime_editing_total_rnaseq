# ADR 0006: Replicate structure and statistics

Status: accepted
Date: 2026-08-13

## Context

- Each replicate is an independent lentiviral transduction and editing event, on its own plate, from the same parental well of HAP1 cells (lab, 2026-08-13). All 18 conditions share the replicate index: r1, r2 and r3 are three plates.
- `replicate` is crossed with condition, so the plate effect is estimable.
- The edited population is nested in condition, so its variance is confounded with the condition effect.
- `~ 0 + condition_id + replicate` on 53 libraries and 25105 filtered genes gives a common BCV of 0.055. edgeR's guidance is around 0.4 for human patient data and 0.1 for genetically identical model organisms.
- `chr10_vs_chr6a` returns 0 differentially expressed genes at FDR 0.05 and 1977 significant splicing events. K700E returns 4639 genes, the synonymous control P363P 0.
- Pairing `group_split()` output with a `sort()`ed name vector mislabels contrasts: locale and C collation order `chr10_vs_chr6a` differently.

## Decision

- `replicate` stays as a blocking factor in the edgeR design.
- Dispersion from the full design, `expression.dispersion_from: full`. `pooled_controls` merges the two intergenic controls for the dispersion step, for controls that disagree.
- `expression.min_lfc`, the `glmTreat` fold change, is 0. At log2(1.5) K700E goes from 4639 genes to 37.
- No `--paired-stats`. rMATS 4.3.0 accepts it only for equal groups, and ADR 0002 makes every edit contrast 3 against 6. Adding it to `rmats_run` for the control contrast alone reruns 34 rMATS jobs of up to four hours each.
- `chr10_vs_chr6a` stays on every panel that ranks edits.
- Contrasts are looked up by name in both manifest readers. `edger_dge.Rmd` asserts each name against the coefficient tested. `splicing_rmats.Rmd` groups rMATS PSI values on the event ID and class, and errors when a value has no library at its position.

## Consequences

- Per-variant p-values assume zero population variance. The control pair is consistent with that for expression; for splicing it has 1977 events.
- The plate is blocked in edgeR only, so the two readouts can differ for that reason alone.
- Estimating the population component needs more than one edited population per variant. Two controls give one degree of freedom.
