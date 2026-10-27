# ADR 0050: Figures 3 and 4 after the review of 2026-10-21

Status: accepted
Date: 2026-10-27

## Context

Alessio assembled a draft of figures 3 and 4 on 2026-10-20 from panels of this report, `questions.html` and `mofa.html`. RP commented on the draft on 2026-10-21. The draft also classed each edit by a fitness call of the dropout screen. The group uses Ab Meijs's dropout analysis (`SF3B1_project`), which calls a quarter to a third of the intergenic controls depleted, so both a call and the absence of a call carry no information about an edit.

## Decision

Both figures follow the panels and the order of Alessio's draft, with RP's requests applied, every panel drawn by the figure code in one theme, and the edits in one order: average linkage on 1 minus the Pearson correlation of the delta PSI profiles over every called event. The stop-prone panel lines up with the rows of a and b in figure 4.

Fitness is shown as the screen's mean log2 fold change against day 2 from `paired_lfc_results.tsv` of the umbrella repository, beside the range of the screen's intergenic and synonymous elements on the same day. No panel classes an edit by a fitness call.

| Draft panel | RP | Change | Reason |
|---|---|---|---|
| 3, editing gDNA against RNA | synonymous dots hidden | synonymous drawn last | RP |
| 3, DE gene counts | UpSet of DE genes across edits | UpSet, bars split by direction across edits | RP |
| 3, bulk against screen concordance | low concordance, not for the main figure | supplementary 3.3b | RP |
| 3, event schematic | none | unchanged | |
| 3, event counts and class fractions | clustered version | edits clustered; gDNA editing row added above the counts | RP; the editing row shows dose next to counts |
| 3, HEAT 4-8 A3SS fraction | none | test and n in the caption | statistics go in captions |
| 3, G915R upstream window | none | kept; caption states G915R is the only HEAT 9-12 edit | one edit behind the HEAT 9-12 claim |
| 3, splicing events against DE genes | none | coloured by consequence; partial rho with editing held fixed in the caption | |
| 3, delta PSI similarity matrix | why is G241ter alone, where is the LOF cluster | clustered heatmap with a gDNA editing column | answers RP: G241ter correlates weakly with every other edit; weakly edited edits can look alike for that reason alone |
| 3, pair scatter, bulk expression | looks random | supplementary 3.3c | RP |
| 3, pair scatter, screen expression | interesting | kept, Mantel test in the caption | RP |
| 4, published cohorts | clustered version | edits in the figure 3 order | RP |
| 4, literature genes | clustered version | edits in the figure 3 order | RP |
| 4, DLST and MAP3K7 traces | none | unchanged; read counts in the caption | |
| 4, stop-prone forest plot | none | kept, on the rows of a and b | |
| 4, fitness against DE genes | none | continuous fitness, control ranges drawn, no shading or call shapes | the fitness calls are not calibrated |
| 4, feature heatmap | none | fitness as fold changes per day, no call column, consequence strip, rows in the figure 3 order | the fitness calls are not calibrated |

The mixscape panel left the main figure in Alessio's draft and is supplementary 3.3a. Figure N is removed; its HEAT 4-8 panels and the splicing against DE panel are in figure 3, and its other panels used the fitness calls or are in `questions.html`.

RP also asked for a comparison with the splicing changes of SF3B1 variants in neurodevelopmental disorders (Uguen et al. 2026, Nat Commun). GEO GSE287369 has gene and transcript counts for the K562 lines and no rMATS tables, and the patient data are under controlled access at EGA, so the comparison is not made.

## Consequences

- `workflow/report/heat_severity_panels.R` replaces `figure_n_panels.R`.
- `assembled_figures` reads `library_psi.tsv`, `significant_events.tsv`, `event_consequence.tsv`, `regulator_logfc.tsv`, the screen's `gene_concordance_responsive_lfc.tsv` and the umbrella fitness table.
- `LIKE_K700E` moved to `similarity.R`, shared by `questions.html` and the figures.
- The variants of figure 4 still class edits by the fitness calls of the feature table.
- The supplementary figures other than 3.3 keep the order along the protein.
