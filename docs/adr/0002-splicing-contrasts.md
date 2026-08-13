# ADR 0002: rMATS contrasts and what counts as background

Status: accepted
Date: 2026-08-13

## Context

18 conditions: 16 edits and 2 intergenic controls, three replicates each. Every edit needs a comparison, and there is more than one way to build it.

Two intergenic controls exist because a single control cannot separate the effect of editing SF3B1 from the effect of having been through prime editing at all. They differ from each other: `chr10_vs_chr6a` returns 310 significant A3SS events at FDR 0.05 and |dPSI| 0.1, on the 54 library run.

That number is the problem the contrast design has to answer. An edit reaching 244 significant A3SS events, as P363P does, has produced fewer than two controls produce against each other.

## Decision

Each edited condition is tested against both intergenic controls pooled into one group, not against each control separately.

Pooling puts the disagreement between the controls into the control group's within-group variance. Where the two controls differ, the variance is wide and nothing reaches significance there; where they agree, power is unaffected. Testing against one control at a time would instead leave that difference in the baseline of every comparison, and which control was chosen would decide part of the answer.

The controls are also tested against each other. That contrast is not part of the analysis. It is the background: what two independently edited populations with no SF3B1 change between them differ by, measured the same way, on the same libraries, through the same code. Every panel that ranks edits draws it as a reference line.

The contrast set is built once, in `condition_contrasts()` in `workflow/rules/common.smk`, and both rMATS and edgeR call it. A contrast therefore means the same comparison in both readouts, and the integration report can join them on the name.

## Consequences

- An edit that produces fewer significant features than the control against control contrast has not been shown to move that axis, whatever its adjusted p-values are.
- The contrast name carries the pooled class rather than a condition: `K700E_vs_intergenic`, not `K700E_vs_chr10`. Renaming the control class renames every directory under `results/splicing/rmats/`.
- Both manifest rules take `samples.tsv` and `conditions.tsv` as inputs and list the contrast set in `params`. Neither is used by the rule body. They exist so that changing the contrast definition invalidates the manifest, which it did not do when the rule had neither: a manifest from an earlier definition survived, and the reports filtered their event tables through contrast names that no longer existed, emptying the reports instead of failing them.
- rMATS has no covariate slot, so `replicate` cannot block the plate the way the expression model does. The two readouts are not adjusted for the same things.
