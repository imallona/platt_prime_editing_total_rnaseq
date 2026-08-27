# ADR 0020: cutting the cNMF report to a null tested diagnostic

Status: accepted
Date: 2026-08-27

## Context

ADR 0016 built `cnmf_programs.html` out of 11 figures and around 1700 words on the program usage matrix. Read against its own numbers, four of them do not measure what the caption says.

The report carried the `all_moi1` and `mixscape_perturbed` subsets side by side through the bulk half. moi is a property of the screen and has no counterpart in a clonal bulk population. After the 100 cell floor the perturbed subset is 7 variants and 7 shared edits, and its Spearman values, up to 0.93 over 7 points, sat in the same dodged bars as values over 73 variants and 14 edits with nothing marking the difference.

Denominators moved without saying so. 96 moi 1 variants, 83 over the cell floor, 73 with fitness, 22 with editing measured, 14 with a mixscape call, 16 in the name table, 14 in the screen to bulk join, 7 in the perturbed subset. Every one of them was called a variant or an edit.

Nothing had a null. 14 of the 15 screen against bulk coefficients are positive with a median of 0.46, which is the report's one interesting result, and it was not tested against what any 30 gene set would reach across the same edits.

Some program names are circular. Every marker set in `config/cnmf_program_markers.tsv` shares genes with the program it names. For the canonical states that is a correct match, but `iron and lipid handling`, `transcription and splicing regulators` and `membrane transport and adhesion` name no cell state and restate their program's own top genes, which the file header and ADR 0016 both denied.

The splicing section was not splicing concordance. The screen carries no splicing measurement, so both coefficients paired a bulk cryptic acceptor count with a screen expression readout over 16 edits.

## Decision

Drop the perturbed subset from the report. `cnmf_usage.py` still writes it and the mixscape table stays under Inputs to show why it is not used, but no figure carries it.

Add an expression matched null. `program_bulk_scores.py --null-sets` scores, per program, 200 random gene sets of the same size drawn from the same expression deciles, centred on the same controls, giving a distribution of the screen against bulk Spearman for a generic gene set. The draw does not preserve a real program's co-expression, so it is a floor rather than a matched control.

Ask whether the agreement is program specific. The first principal component of the edits by programs bulk effect matrix orders the edits by how much they move anything. Report each program's Spearman with that axis removed from both sides, on ranks.

Cut to three figures: separation against sampling noise, transfer against the null, and transfer against transfer with the severity axis removed. Fitness stays as a table, since it is a confounder check and not a concordance measurement. The gene level and per variant tables stay as accessory tables with no figure.

Say the defect above the figure that has it, not only in a Limits section at the foot.

Correct the marker file header and ADR 0016 rather than deleting the six padded sets, since nothing branches on a name.

## Consequences

On the 2026-08-26 tables, 9 of the 15 programs beat the null. G2/M at -0.13, `transcription and splicing regulators` at 0.16, ribosome biogenesis at 0.21, S phase at 0.32, mesenchymal at 0.45 and heat shock at 0.54 do not. A raw 0.54 inside the null band is what the old report showed as a bar and nothing else.

The severity axis carries 42 percent of the bulk effect variance and correlates with the cryptic acceptor count at Spearman 0.34 over 16 edits. The edit at its top is G241ter, a stop codon with 2 cryptic events, so the axis is loss of function rather than missplicing. With it removed, 13 of 15 stay positive and only `iron and lipid handling`, 0.83 to 0.51, and mesenchymal, 0.45 to 0.00, collapse. The agreement is mostly program specific, which is a stronger claim than ADR 0016 made and the first one here that rests on a null.

The report is 375 lines against 600, with 793 words of prose against 1677.

The null table is 7.8 MB and the draw costs 13 seconds on 53 libraries. `single_cell.null_sets` and `single_cell.null_seed` set it; the seed is in the config so the band is reproducible.

This does not add the gene level concordance. ADR 0011 says the gene level question survives without the usage matrix and ADR 0018 names the screen's own differential expression tables, which this workflow still does not read. These 15 numbers remain a lossy stand-in for that comparison.
