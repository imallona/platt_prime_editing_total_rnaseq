# ADR 0050: Figures 3 and 4 after review

Status: accepted
Date: 2026-10-27

## Context

Alessio drafted the figures on 2026-10-20. RP commented on 2026-10-21. The draft grouped edits by dropout screen fitness calls. The screen analysis calls a quarter to a third of the intergenic controls depleted, so the calls carry no information.

## Decision

Panels follow the draft order with RP's changes. One theme. One edit order: average linkage on 1 minus Pearson of the delta PSI profiles. Fitness is the mean log2 fold change against day 2, beside the intergenic and synonymous ranges. No fitness calls. Captions have at most five words per panel. Tests sit in a collapsed block under each figure.

| Draft panel | RP | Change |
|---|---|---|
| 3, gDNA against RNA editing | synonymous hidden | synonymous drawn last |
| 3, DE gene counts | UpSet | UpSet by direction |
| 3, bulk against screen concordance | not main | supplementary 3.3b |
| 3, event counts and fractions | cluster | clustered, gDNA editing row |
| 3, G915R upstream window | | kept, n = 1 |
| 3, delta PSI similarity | G241ter alone, LOF cluster | clustered, editing column |
| 3, pair scatter, bulk | looks random | supplementary 3.3c |
| 3, pair scatter, screen | interesting | kept, Mantel test |
| 4, cohorts, literature genes | cluster | figure 3 order |
| 4, stop-prone forest | | rows of a and b |
| 4, fitness against DE genes | | continuous, control ranges |
| 4, feature heatmap | | fitness per day, no calls |

G241ter correlates weakly with every edit. Mixscape is supplementary 3.3a. Figure N is removed. The neurodevelopmental comparison is not made: GSE287369 has no rMATS tables, and the patient data are at EGA under controlled access.

## Consequences

- `heat_severity_panels.R` replaces `figure_n_panels.R`.
- The figure 4 variants still use fitness calls.
- Supplementary figures other than 3.3 keep protein order.
