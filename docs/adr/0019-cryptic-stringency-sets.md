# ADR 0019: cryptic threshold sets

Status: accepted
Date: 2026-08-26

## Context

At the configured thresholds the cryptic arm has 355 events across 16 edits, and 7 edits clear the 10 event floor a logo needs. K666R has 12, which puts the sampling error of a base frequency at 0.125, half the axis at two standard errors, and the distance is rarefied to the smallest usable edit. Three filters apply after rMATS has run: the FDR, the effect size and the read threshold. `cstat` cannot, since it sits inside the likelihood ratio test.

## Decision

Build the cryptic arm at three threshold sets, and show the logos, the clustering and the funnel at each.

```
configured   FDR 0.05, dPSI 0.10, 20 reads per replicate
permissive   FDR 0.05, dPSI 0.05, 10 reads per replicate
exploratory  FDR 0.05, dPSI 0.05,  5 reads per replicate
```

The configured set is taken from the run's own thresholds rather than repeated under `cryptic`, so the reported numbers and the sweep cannot drift. The UV and CLL overlap and the cNMF splicing link read the configured set alone.

The event floor for a logo stays at 10 in every set, so the same edits appear in each. Raising it with the looser sets would deepen the rarefaction and drop edits.

Do not rerun rMATS at a lower cstat for now. On A3SS at 20 reads, K700E calls against control calls are 363 against 0 at cstat 0.05, 606 against 11 at 0.02 and 774 against 36 at 0.01, so it has the larger effect, and the post hoc sweep takes minutes and no submission.

## Consequences

Measured over the 16 edits on 2026-08-26, the in-window count rises from 355 to 458 to 578 across the three sets. K700E goes 140, 176, 207; W658C 88, 113, 137; K666R 12, 15, 19.

`chr10_vs_chr6a`, whose true answer is zero, contributes no in-window event at any of the three: the upstream and shift window filters remove the false A3SS calls a looser read threshold lets through. Widening does cost on the all-class A3SS count, which ADR 0009 records.

The number of edits over the floor moves from 7 to 8, so the rarefaction depth stays near 12 and the distance floor with it. The looser sets give a better estimated logo per edit; the tree is no deeper.

Three sets means three of every figure in that arm, in their own section after the configured analysis, which is unchanged.
