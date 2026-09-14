# ADR 0006: Replicate structure and statistics

Status: accepted
Date: 2026-08-13

## Context

Each replicate is an independent lentiviral transduction and editing event, on its own plate, from the same parental well of HAP1 cells, confirmed by the lab on 2026-08-13. The replicate index is shared across all 18 conditions: every r1 on one plate, every r2 on a second, every r3 on a third.

Of two variance components, only one is estimable. `replicate` is crossed with condition, so a plate effect is estimable like any batch factor. The edited population is nested in condition, since each condition was transduced from one parental well and expanded as a unit. Its variance is confounded with the condition effect, and no model on this design separates a variant effect from a population difference.

With `~ 0 + condition_id + replicate` on 53 libraries and 25105 genes past the filter, edgeR estimates a common BCV of 0.055. edgeR's guidance is around 0.4 for human patient data and 0.1 for genetically identical model organisms. The residual is transduction to transduction variation within one population.

`chr10_vs_chr6a`, two intergenic controls, returns 0 differentially expressed genes at FDR 0.05 and 1977 significant splicing events. K700E returns 4639 genes and the synonymous control P363P returns 0.

The contrast builder in `edger_dge.Rmd` looks each name up and asserts that it matches the coefficient tested. Pairing `group_split()` output with a `sort()`ed name vector mislabels contrasts, since locale and C collation order `chr10_vs_chr6a` differently.

## Decision

`replicate` stays as a blocking factor in the edgeR design.

The dispersion is estimated from the full design, `expression.dispersion_from: full`. `pooled_controls` merges the two intergenic controls into one level for the dispersion step, putting the difference between two independently edited populations into the residual; it is for controls that disagree.

`expression.min_lfc` tests against a fold change with `glmTreat`. It is 0. At log2(1.5) K700E goes from 4639 genes to 37; that is an effect size filter.

rMATS runs without `--paired-stats`. rMATS 4.3.0 accepts the paired model only for groups of equal size, and ADR 0002 makes every edit contrast 3 against 6. The flag would apply to `chr10_vs_chr6a` alone, putting the background under a different model from the edits. Adding the parameter to `rmats_run` changes the rule's signature and reruns 34 rMATS jobs of up to four hours each. A design with one control per contrast would add it.

`chr10_vs_chr6a` stays on every panel that ranks edits, as the size of a comparison between two independently edited populations.

## Consequences

- Per-variant p-values assume a population variance component of zero. The control pair is consistent with that for expression; for splicing it reaches 1977 events.
- The plate is blocked in edgeR and cannot be in rMATS, so the two readouts can differ from that alone.
- Estimating the population component needs more than one independently edited population per variant. Two controls give one degree of freedom, so `chr10_vs_chr6a` gives a single estimate.
- A contrast built by position is exposed to the collation difference. Both manifest readers look contrasts up by name and `edger_dge.Rmd` asserts the mapping. `splicing_rmats.Rmd` groups rMATS PSI values on the event ID and class, and errors when a value has no library at its position.
