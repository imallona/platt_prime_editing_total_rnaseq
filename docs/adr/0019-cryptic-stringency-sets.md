# ADR 0019: cryptic threshold sets

Status: accepted
Date: 2026-08-26

## Context

At the configured thresholds there are 355 cryptic events across 16 edits, and 7 edits have the 10 events a logo needs. K666R has 12: a base frequency standard error of 0.125. The FDR, the effect size and the read threshold apply after rMATS has run; `cstat` does not.

## Decision

- Logos, clustering and selection counts are built at three threshold sets:

```
configured   FDR 0.05, dPSI 0.10, 20 reads per replicate
permissive   FDR 0.05, dPSI 0.05, 10 reads per replicate
exploratory  FDR 0.05, dPSI 0.05,  5 reads per replicate
```

- The configured set is read from the run's own thresholds; `cryptic` does not repeat them.
- The UV and CLL overlap and the cNMF splicing link use the configured set alone.
- The minimum for a logo stays at 10 events in every set, so the same edits appear in each.
- rMATS is not rerun at a lower cstat for now, although it has the larger effect. On A3SS at 20 reads, K700E against control calls are 363 against 0 at cstat 0.05, 606 against 11 at 0.02 and 774 against 36 at 0.01. The post hoc sets take minutes and no submission.

## Consequences

- 2026-08-26, 16 edits: the in-window count is 355, 458 and 578 across the sets. K700E 140, 176, 207; W658C 88, 113, 137; K666R 12, 15, 19.
- `chr10_vs_chr6a` has no in-window event in any set. The all-class A3SS count of the control does rise (ADR 0009).
- Edits with enough events go from 7 to 8, so the rarefaction depth stays near 12. The looser sets give a better estimated logo per edit; the tree is no deeper.
- Every figure of this analysis is drawn three times, in a section after the unchanged configured analysis.
