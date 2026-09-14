# ADR 0002: rMATS contrasts and background

Status: accepted
Date: 2026-08-13

## Context

18 conditions: 16 edits and 2 intergenic controls, three replicates each. The two controls differ: `chr10_vs_chr6a` returns 310 significant A3SS events at FDR 0.05 and |dPSI| 0.1 on the 54 library run. P363P returns 244, fewer than the controls against each other.

## Decision

Each edit is tested against both intergenic controls pooled into one group.

Pooling puts the disagreement between the controls into the within-group variance. Where the controls differ, nothing reaches significance; where they agree, power is unaffected. Testing against one control would leave that difference in every baseline, and the choice of control would change the result.

The controls are also tested against each other, as background: the difference between two independently edited populations with no SF3B1 change, through the same code. Every panel that ranks edits draws it as a reference line.

`condition_contrasts()` in `workflow/rules/common.smk` builds the contrast set once. rMATS and edgeR both call it, so a contrast name means the same comparison in both readouts and the integration report joins on it.

## Consequences

- An edit with fewer significant features than the control against control contrast has not been shown to change that readout, whatever its adjusted p-values.
- The contrast name carries the pooled class, so `K700E_vs_chr10` is written `K700E_vs_intergenic`. Renaming the control class renames every directory under `results/splicing/rmats/`.
- Both manifest rules take `samples.tsv` and `conditions.tsv` as inputs and list the contrast set in `params`, unused by the rule body, so a changed contrast definition invalidates the manifest. A stale manifest otherwise empties the reports without failing them.
- rMATS has no covariate slot, so `replicate` cannot block the plate as in the expression model. The two readouts are adjusted for different things.
