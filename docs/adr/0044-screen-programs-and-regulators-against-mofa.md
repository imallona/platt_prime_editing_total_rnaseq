# ADR 0044: Screen programs and splicing regulators against the MOFA factors

Status: accepted
Date: 2026-10-09

## Context

The manuscript section asks whether the similarity of edits in the screen follows the similarity of their splicing, and whether a cNMF program goes with a splicing phenotype. Two routes were proposed: a cNMF refit on day 6 cells, or the screen as a MOFA view. The collaborators also read splicing regulators off programs 0, 1 and 8 (TARDBP, SRSF1, SRSF2, RBM17) and attached a splicing consequence to each.

- A screen view would put the screen in the fit, so agreement between the factors and the screen would no longer be a test. The view would also be constant over the libraries of an edit.
- A day 6 refit gives programs that differ from the k = 15 programs over days 4, 6 and 9 used elsewhere in the paper. The per-cell usage table carries the day, so day 6 usage on the existing programs is a filter; `cnmf_usage` already applies it (`single_cell.day`).

## Decision

No refit and no new view. `mofa.html` gains two sections. Program usage is shown twice, in tabs: averaged over the cells of days 4, 6 and 9 pooled, and over the day 6 cells alone. `cnmf_usage.py` takes several days, each with its own guide assignment table (`single_cell.guide_assignments_by_day`), and rule `cnmf_usage_all_days` writes `cnmf_usage_by_variant_all_days.tsv`; the day 6 table is unchanged.

- Screen programs and event classes. Ward tree of the edits on program usage (centred log ratio against the intergenic controls) against the splicing and the expression profile trees: cophenetic correlation, 10^4 label permutations, and the range with each edit left out. Program usage against the share of each rMATS class among an edit's significant events, Spearman over edits, BH over the table; shares are missing below 20 events.
- Splicing regulators. For the regulators in `expression.mofa.regulators`: bulk logFC per edit, Spearman of that logFC with each kept factor (BH over all 441 regulators and all factors), the number of edits in which the gene is DE, spliced, or spliced toward a frame-disrupting isoform (frameshift or retained intron in the CDS), and the percentile of the gene in each program's cNMF spectra scores. For each factor, technical ones included, the 15 regulators with the largest |rho| against it are drawn with the same panels, and all regulators are tabulated; the drawn ones are selected on that correlation, so it is biased upward for them. Edits are ordered by residue; rows are alphabetical for the hand-picked list and by decreasing |rho| in the per-factor figures, as in their tables. Correlations are drawn on a brown to teal key and fold changes and factor scores on the blue to red one.

## Consequences

`mofa_report` reads `regulator_logfc.tsv` and `library_logcpm.tsv` from `expression_splicing`, `event_consequence.tsv` from rMATS (ADR 0046), and the cNMF spectra scores where the screen is configured. The `mofa` rule and its tables are unchanged.

Limits, stated above the figures: 16 edits; the splicing and expression profiles come from one model fitted on both; a regulator's rank in a program says it rises with the program, not that the protein is lost; a correlation over edits gives no direction. On the 2026-09-29 tables the day 6 screen tree agrees with the splicing tree at r = 0.49 (p = 0.0045), and at r = 0.12 without K700E; with all days pooled, r = 0.33 (p = 0.0067) and 0.18 without K700E.
