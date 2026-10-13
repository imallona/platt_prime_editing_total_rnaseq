# ADR 0044: Screen programs and splicing regulators against the MOFA factors

Status: accepted
Date: 2026-10-09

## Context

Questions from the manuscript section: does edit similarity in the screen follow splicing similarity, and does a cNMF program go with a splicing phenotype. The collaborators also read splicing regulators from programs 0, 1 and 8 (TARDBP, SRSF1, SRSF2, RBM17), with a splicing consequence for each. Two routes were proposed:

- The screen as a MOFA view. The screen would be in the fit, so agreement between the latent factors and the screen would no longer be a test. The view would also be constant over the libraries of an edit.
- A cNMF refit on day 6 cells. Its programs differ from the k = 15 programs over days 4, 6 and 9 used elsewhere in the paper. The per-cell usage table has the day, so day 6 usage on the existing programs is a filter, already applied by `cnmf_usage` (`single_cell.day`).

## Decision

No refit and no new view. `mofa.html` gains two sections.

- Program usage is shown twice, in tabs: averaged over the cells of days 4, 6 and 9 pooled, and over the day 6 cells alone. `cnmf_usage.py` takes several days, each with its own guide assignment table (`single_cell.guide_assignments_by_day`). Rule `cnmf_usage_all_days` writes `cnmf_usage_by_variant_all_days.tsv`. The day 6 table is unchanged.
- Screen programs and event classes:
  - Ward tree of the edits on program usage (centred log ratio against the intergenic controls) against the splicing and the expression profile trees: cophenetic correlation, 10^4 label permutations, and the range with each edit left out.
  - Program usage against the fraction of each rMATS class among an edit's significant events: Spearman over edits, BH over the table. Fractions are missing below 20 events.
- Splicing regulators, for those in `expression.mofa.regulators`:
  - bulk logFC per edit;
  - Spearman of that logFC with each kept factor, BH over all 441 regulators and all factors;
  - number of edits with the gene DE, spliced, or spliced toward a frame-disrupted isoform (frameshift or retained intron in the CDS);
  - percentile of the gene in each program's cNMF spectra scores.
- Per factor, technical ones included: the 15 regulators with the largest |rho| are drawn with the same panels, and all regulators are tabulated. The drawn ones are selected on that correlation, which is biased upward for them.

## Consequences

- `mofa_report` reads `regulator_logfc.tsv` and `library_logcpm.tsv` from `expression_splicing`, `event_consequence.tsv` from rMATS (ADR 0046), and the cNMF spectra scores where the screen is configured. The `mofa` rule and its tables are unchanged.
- Limits, stated above the figures: 16 edits; splicing and expression profiles from one model fitted on both; a regulator's rank in a program means it rises with the program and does not show protein loss; a correlation over edits gives no direction.
- On the 2026-09-29 tables the day 6 screen tree agrees with the splicing tree at r = 0.49 (p = 0.0045), and at r = 0.12 without K700E. All days pooled: r = 0.33 (p = 0.0067), 0.18 without K700E.
