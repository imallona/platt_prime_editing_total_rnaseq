# ADR 0050: Figures 3 and 4 after review

Status: accepted
Date: 2026-10-27, revised 2026-10-28

## Context

Alessio drafted the figures on 2026-10-20. RP commented on 2026-10-21. The draft grouped edits by dropout screen fitness calls. The screen analysis calls a quarter to a third of the intergenic controls depleted, so the calls carry no information.

## Decision

One figure 3, one supplementary figure 3, one figure 4 and one supplementary figure 4. Panels follow the order of Alessio's text. Supplementary panels follow the same order. One theme. Edits along the protein in every panel except the delta PSI heatmap, which shows its clustering. Variants with the clustering order are rendered beside them. Fitness is the mean log2 fold change against day 2, beside the intergenic and synonymous ranges. No fitness calls. Captions have at most five words per panel. Tests sit in a collapsed block under each figure.

| Panel | Change |
|---|---|
| 3a | larger, every edit named |
| 3b, 3c | one UpSet for up and one for down DE genes; variant: pairwise overlap, up below and down above the diagonal |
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
| S4c | K700E cryptic acceptor logo over background; small-n logos left out (ADR 0024) |
| variants | fitness-call variants removed |

G241ter correlates weakly with every edit. T358A shares at most 2% of its events with any edit by Jaccard, since G241ter's 4,860 events dominate the union; the overlap coefficient puts it next to G241ter (35 of 219 events). The neurodevelopmental comparison is not made: GSE287369 has no rMATS tables, and the patient data are at EGA under controlled access.

## Consequences

- Figure 4 is about 320 mm tall and supplementary figure 3 about 280 mm.
- The report lists the draft claims the data do not support.
