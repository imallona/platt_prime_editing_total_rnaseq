# ADR 0019: the cryptic arm at three threshold sets

Status: accepted
Date: 2026-08-26

## Context

At the configured thresholds the cryptic arm has 355 events across 16 edits, and 7 edits clear the 10 event floor a logo needs. K666R has 12, which puts the sampling error of a base frequency at 0.125, half the axis at two standard errors. The distance is rarefied to the smallest usable edit, so the whole tree is estimated at that depth and sits under its own resampling floor.

The funnel says where the events go. For K700E: 220259 A3SS events tested, 45454 with at least 20 informative reads in every replicate, 363 called at FDR 0.05 and dPSI 0.1, 171 gaining the upstream acceptor, 140 inside the 10 to 30 nt window. The reduction is at the calling step.

Three filters apply after rMATS has run and can be changed without rerunning it: the FDR, the effect size and the read floor. `cstat` cannot, since it sits inside the likelihood ratio test.

## Decision

Build the cryptic arm at three threshold sets rather than one, and show the logos, the clustering and the funnel at each.

```
configured   FDR 0.05, dPSI 0.10, 20 reads per replicate
permissive   FDR 0.05, dPSI 0.05, 10 reads per replicate
exploratory  FDR 0.05, dPSI 0.05,  5 reads per replicate
```

The configured set is taken from the run's own thresholds rather than repeated under `cryptic`, so the headline numbers and the sweep cannot drift. The UV and CLL overlap and the cNMF splicing link read the configured set alone.

The event floor for a logo stays at 10 in every set, so the same edits appear in each and the sets are comparable. Raising it with the looser sets would deepen the rarefaction, at the cost of dropping edits.

Do not rerun rMATS at a lower cstat for now. On A3SS at 20 reads, K700E calls against control calls are 363 against 0 at cstat 0.05, 606 against 11 at 0.02 and 774 against 36 at 0.01, so it is the larger lever, and the prep output on scratch means no BAM would be read again. The post hoc sweep goes first because it costs minutes rather than a submission.

## Consequences

Measured over the 16 edits on 2026-08-26, the in-window count rises from 355 to 458 to 578 across the three sets. K700E goes 140, 176, 207; W658C 88, 113, 137; K666R 12, 15, 19.

`chr10_vs_chr6a`, whose true answer is zero, contributes no in-window event at any of the three. The upstream and shift window filters remove the false A3SS calls a looser read floor lets through, so widening costs nothing measurable here. It does cost on the all-class A3SS count, which ADR 0009 records.

The number of edits over the floor moves from 7 to 8, so the rarefaction depth stays near 12 and the distance floor with it. The looser sets buy a better estimated logo per edit rather than a deeper tree.

Three sets means three of every figure in that arm. The report puts them in their own section after the configured analysis, which is unchanged.
