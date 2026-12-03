# ADR 0050: Figures 3 and 4 after review

Status: accepted
Date: 2026-10-27, revised 2026-10-29

## Context

The figures were drafted on 2026-10-20 and commented on 2026-10-21. The draft grouped edits by dropout screen fitness calls. The screen analysis calls a quarter to a third of the intergenic controls depleted, so the calls carry no information.

## Decision

Figures 3 and 4 and supplementary figures 3 to 6, each 180 mm wide and at most 240 mm tall (an A4 page with margins), text at 6 and 7 pt. Panels follow the order of the manuscript text. Supplementary figures and their panels are numbered and lettered in the order the story cites them. One theme. Edits along the protein in every panel except the delta PSI heatmap (3g) and S4b, which show their clustering. A clustered order depends on the readout clustered, so no single one serves every panel. Fitness is the mean log2 fold change against day 2, beside the intergenic and synonymous ranges. No fitness calls. Captions have at most five words per panel, except where a panel needs a definition (3b, 3e, 4e, S4c). Tests sit in a collapsed block under each figure. One variant, in a tab beside supplementary figure 6: the full feature heatmap.

| Panel | Change |
|---|---|
| 3a | every edit named, axes to 80% |
| 3b | shared DE genes per edit pair as a count on a log scale, up below and down above the diagonal, each edit's own counts beside the grid; the overlap coefficient put pairs of one or two genes at the top; UpSets removed, the matrix shows the same pairs |
| 3e | HEAT 4-8 A3SS fraction and upstream gains as two facets, one row per edit along the protein, HEAT 4-8 shaded, group medians dashed |
| 3f | synonymous edits and controls drawn at zero |
| 3g | dendrogram on the left |
| pair scatters | removed; pairs sharing an edit are not independent |
| S3e | matched edit against the mismatched range; sign agreement is near 100% for mismatched pairs too, so the shared gene count carries the comparison |
| S3 | design, SF3B1, mixscape, screen against bulk, control calls, read lengths |
| S4 | misspliced against DE genes for edits with at least 10 such genes, event sharing, acceptor shifts |
| 4a | one panel per event class, no grey background |
| 4b | "known missplicing target" |
| 4c | own row with d and e, sets offset |
| S4b | overlap coefficient on a square root scale |
| 4e | fitness against DE genes and against splicing events, shown whatever the association |
| S6a | feature heatmap, trimmed of cohort, screen rho and gene set columns; full heatmap as a variant |
| S5b | difference logos (edit minus background, percentage points) for edits with at least 50 gained acceptors, K700E and W658C, over -30 to +5: an A at -17 to -15 and T downstream; A at -15 for every edit with at least 10, with the power of the Bonferroni test at K700E's frequency. Only K700E (power 0.89) and W658C (0.61) can reach it; the others are underpowered, and their gained acceptors are largely the same events, so they are not independent replicates |
| variants | fitness-call variants removed |

G241ter correlates weakly with every edit. T358A shares at most 2% of its events with any edit by Jaccard, since G241ter's 4,860 events dominate the union; the overlap coefficient puts it next to G241ter (35 of 219 events). The neurodevelopmental comparison is not made: GSE287369 has no rMATS tables, and the patient data are at EGA under controlled access.

## Revision 2026-11-12: figure 3c without the shared control floor

The agreed 3c correlated edgeR fold changes over the genes DE in any edit. Every fold change is against the same 6 control libraries, so the noise of the control mean is in all of them: two edits without an effect have an expected r of (1/6) / (1/3 + 1/6) = 0.33. All pairs sat between 0.2 and 0.65, and edits with almost no DEGs clustered among the ones with thousands.

Decision: for a pair of edits, one is taken against chr10 and the other against chr6a, and r is averaged over the two assignments, over the genes DE in at least two edits (variant D of thirteen compared on 2026-11-12). Shifts are mean log2 CPM differences from the counts, with library sizes as total counts, since edgeR is not in the figure environment. Shared DEG counts and Jaccard ranked the edits by DEG number; the overlap coefficient and the odds ratio were unstable for the small sets.

Not done: choosing a variant for showing the eight edit K700E block of 3h. None does. Expression similarity follows splicing similarity weakly (Spearman 0.2 to 0.5 over the pairs).

3c and 3h are drawn on one frame at one cell size.

## Consequences

- Every figure fits an A4 page. The feature heatmap and the full UpSets left the main figures; the UpSets left the report.
- The report lists the draft claims the data do not support.
