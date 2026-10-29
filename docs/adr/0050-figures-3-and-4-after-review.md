# ADR 0050: Figures 3 and 4 after review

Status: accepted
Date: 2026-10-27, revised 2026-10-29

## Context

Alessio drafted the figures on 2026-10-20. RP commented on 2026-10-21. The draft grouped edits by dropout screen fitness calls. The screen analysis calls a quarter to a third of the intergenic controls depleted, so the calls carry no information.

## Decision

One figure 3, one supplementary figure 3, one figure 4 and one supplementary figure 4. Panels follow the order of Alessio's text. Supplementary panels follow the same order. One theme. Edits along the protein in every panel except the delta PSI heatmap and S4a, which show their clustering. A clustered order depends on the readout clustered, so no single one serves every panel. Fitness is the mean log2 fold change against day 2, beside the intergenic and synonymous ranges. No fitness calls. Captions have at most five words per panel, except where a panel needs a definition (3f, 4e, S4b). Tests sit in a collapsed block under each figure. Two variants, each in a tab beside its parent figure: the figure 3 overlap matrix and the full figure 4 heatmap.

| Panel | Change |
|---|---|
| 3a | larger, every edit named |
| 3b, 3c | one UpSet for up and one for down DE genes, each on a full row with every intersection of 10 or more genes, rows along the protein; variant: shared DE genes per edit pair as a count on a log scale, up below and down above the diagonal; the overlap coefficient put pairs of one or two genes at the top |
| 3f | HEAT 4-8 A3SS fraction and upstream gains as two facets |
| 3g | synonymous edits and controls drawn at zero |
| 3h | dendrogram on the left |
| pair scatters | removed; pairs sharing an edit are not independent |
| S3e | matched edit against the mismatched range; sign agreement is near 100% for mismatched pairs too, so the shared gene count carries the comparison |
| S3 | design, control calls, SF3B1, screen against bulk, read lengths, misspliced against DE genes, mixscape |
| 4a | one panel per event class, no grey background |
| 4b | "known missplicing target" |
| 4c | own row with d and e, sets offset |
| 4f | full row, every feature table column but the fitness calls |
| S4a | overlap coefficient on a square root scale |
| 4e | fitness against DE genes and against splicing events, shown whatever the association |
| 4f | trimmed of cohort, screen rho and gene set columns; full heatmap as a variant |
| S4c | difference logos (edit minus background, percentage points) for edits with at least 50 gained acceptors, K700E and W658C, over -30 to +5: an A at -17 to -15 and T downstream; A at -15 for every edit with at least 10, with the power of the Bonferroni test at K700E's frequency. Only K700E (power 0.89) and W658C (0.61) can reach it; the others are underpowered, and their gained acceptors are largely the same events, so they are not independent replicates |
| variants | fitness-call variants removed |

G241ter correlates weakly with every edit. T358A shares at most 2% of its events with any edit by Jaccard, since G241ter's 4,860 events dominate the union; the overlap coefficient puts it next to G241ter (35 of 219 events). The neurodevelopmental comparison is not made: GSE287369 has no rMATS tables, and the patient data are at EGA under controlled access.

## Consequences

- Figure 4 is about 320 mm tall and supplementary figure 3 about 280 mm.
- The report lists the draft claims the data do not support.
