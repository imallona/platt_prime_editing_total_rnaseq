# ADR 0002: rMATS contrasts and background

Status: accepted
Date: 2026-08-13

## Context

18 conditions: 16 edits and 2 intergenic controls, three replicates each. The controls differ: on the 54 library run `chr10_vs_chr6a` has 310 significant A3SS events (FDR 0.05, |dPSI| 0.1) and P363P has 244.

## Decision

- Each edit is tested against both intergenic controls pooled into one group, so their disagreement is within-group variance. With one control, the choice of control would change the result.
- The controls are tested against each other as background, drawn as a reference line on every panel that ranks edits.
- `condition_contrasts()` in `workflow/rules/common.smk` builds the contrast set for rMATS and edgeR. The integration report joins on the contrast name.

## Consequences

- An edit below the control contrast count has not been shown to change that readout.
- `K700E_vs_chr10` is written `K700E_vs_intergenic`. Renaming the control class renames every directory under `results/splicing/rmats/`.
- Both manifest rules take `samples.tsv` and `conditions.tsv` as inputs and list the contrast set in `params`. A stale manifest empties the reports without failing them.
- rMATS has no covariate slot, so `replicate` cannot block the plate there.
