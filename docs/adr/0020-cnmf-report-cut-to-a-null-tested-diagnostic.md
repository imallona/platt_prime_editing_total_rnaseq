# ADR 0020: cNMF report as a null tested diagnostic

Status: accepted
Date: 2026-08-27

## Context

ADR 0016 built `cnmf_programs.html` with 11 figures and around 1700 words. Its faults:

- The `all_moi1` and `mixscape_perturbed` subsets ran side by side through the bulk part. After the 100 cell minimum the perturbed subset is 7 variants and 7 shared edits. Its Spearman values, up to 0.93 over 7 points, were drawn beside values over 73 variants and 14 edits.
- Denominators changed unannounced: 96 moi 1 variants, 83 over the cell minimum, 73 with fitness, 22 with editing measured, 14 with a mixscape call, 16 in the name table, 14 in the screen to bulk join.
- No null, although 14 of the 15 screen against bulk coefficients are positive, median 0.46.
- `iron and lipid handling`, `transcription and splicing regulators` and `membrane transport and adhesion` are circular names. The marker file header and ADR 0016 denied it.
- The splicing section paired a bulk cryptic acceptor count with a screen expression readout over 16 edits.

## Decision

- The perturbed subset is dropped from the report. `cnmf_usage.py` still writes it and the mixscape table stays under Inputs.
- `program_bulk_scores.py --null-sets` scores, per program, 200 random gene sets of the same size from the same expression deciles. Co-expression is not preserved, so it is a lower bound on the null.
- Each program's Spearman is also reported with the first principal component of the edits by programs bulk effect matrix removed from both sides, on ranks.
- Three figures: separation against sampling noise, transfer against the null, and transfer against transfer with the severity axis removed. Fitness, gene level and per variant results are tables.
- A defect is stated above its figure.
- The marker file header and ADR 0016 are corrected. The six padded sets stay, because no code branches on a name.

## Consequences

- 2026-08-26 tables: 9 of the 15 programs exceed the null. Below it: G2/M at -0.13, `transcription and splicing regulators` at 0.16, ribosome biogenesis at 0.21, S phase at 0.32, mesenchymal at 0.45 and heat shock at 0.54.
- The severity axis has 42 percent of the bulk effect variance and correlates with the cryptic acceptor count at Spearman 0.34 over 16 edits. Its top edit is G241ter, a stop codon with 2 cryptic events, so the axis is loss of function. With it removed, 13 of 15 stay positive; `iron and lipid handling` goes from 0.83 to 0.51 and mesenchymal from 0.45 to 0.00.
- The report is 375 lines against 600, with 793 words of prose against 1677. The draw takes 13 seconds on 53 libraries, set by `single_cell.null_sets` and `single_cell.null_seed`.
- Gene level concordance (ADR 0011) is not added. The screen's differential expression tables (ADR 0018) are still unread.
