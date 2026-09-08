# ADR 0006: What the replicates are, and what follows for the statistics

Status: accepted
Date: 2026-08-13

## Context

Each replicate is an independent lentiviral transduction and editing event, on its own plate, from the same parental well of HAP1 cells, confirmed by the lab on 2026-08-13. The replicate index is shared across all 18 conditions: every r1 on one plate, every r2 on a second, every r3 on a third.

Two variance components follow and only one is estimable. `replicate` is crossed with condition, so a plate effect can be estimated and removed like any batch factor. The edited population is nested in condition, since each condition was transduced from one parental well and expanded as a unit, so its variance is confounded with the condition effect and no model fitted to this design separates "this variant does something" from "this population differs".

With `~ 0 + condition_id + replicate` on 53 libraries and 25105 genes past the filter, edgeR estimates a common BCV of 0.055, against edgeR's guidance of around 0.4 for human patient data and 0.1 for genetically identical model organisms. The residual measures transduction to transduction variation within one population.

Low dispersion is not a calibration problem here. `chr10_vs_chr6a`, two intergenic controls that should be identical, returns 0 differentially expressed genes at FDR 0.05 and 1977 significant splicing events, so the expression null is clean. K700E returns 4639 genes and the synonymous control P363P returns 0.

An earlier version of this ADR recorded the control contrast as returning 4609 genes and argued the model was anti-conservative. That number was a mislabelling: the contrast builder in `edger_dge.Rmd` paired `group_split()` output with a `sort()`ed name vector, and the two order `chr10_vs_chr6a` differently under locale and C collation, so every contrast from the fourth onward carried the previous one's name. The builder now looks each name up and asserts that the name matches the coefficient tested.

## Decision

`replicate` stays as a blocking factor in the edgeR design.

The dispersion is estimated from the full design, `expression.dispersion_from: full`. A `pooled_controls` alternative merges the two intergenic controls into one level for the dispersion step, so the difference between two independently edited populations enters the residual; it is the switch to reach for if the controls stop agreeing.

`expression.min_lfc` tests against a fold change with `glmTreat` instead of against zero. It is 0. At log2(1.5) it takes K700E from 4639 genes to 37, which is an effect size filter rather than a correction and belongs to whoever reads the result.

rMATS keeps no `--paired-stats`. The pairing is real and rMATS 4.3.0 offers the flag, but rMATS accepts the paired model only when the two groups have the same size, and ADR 0002 pools the two intergenic controls, so every edit contrast is 3 against 6. The flag would apply to `chr10_vs_chr6a` alone, and the background every edit is read against would then be computed under a different model than the edits it calibrates. It was wired and then removed, because adding a parameter to `rmats_run` changes the rule's signature and reruns 34 rMATS jobs at up to four hours each to produce identical output while the flag is off. A design with one control per contrast should add the flag then.

`chr10_vs_chr6a` stays on every panel that ranks edits, as the empirical size of a comparison between two independently edited populations.

## Consequences

- Per-variant p-values are conditional on the population variance component being zero. The control pair is currently consistent with that on the expression side and not on the splicing side, where it reaches 1977 events.
- The two readouts are adjusted for different things: the plate is blocked in edgeR and cannot be in rMATS. A difference between them can come from that alone.
- The design that would estimate the missing component is more than one independently edited population per variant. Two controls give one degree of freedom for it, so `chr10_vs_chr6a` is a size, not a distribution.
- Any contrast built by position rather than by name is exposed to the collation bug above. Both manifest readers now look contrasts up by name, and `edger_dge.Rmd` asserts the mapping. `splicing_rmats.Rmd`, which paired rMATS PSI values to libraries by position, now groups on the event ID as well as the class and errors when a value has no library at its position.
