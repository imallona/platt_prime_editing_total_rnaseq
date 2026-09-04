# ADR 0021: gene level concordance between the screen and the bulk

Status: accepted
Date: 2026-08-27

## Context

ADR 0011 says the gene level question survives without the cNMF usage matrix, and ADR 0018 names the tables it needs: a Wilcoxon rank sum test of each variant against the intergenic cells, per day, under `bulk_3_sc_effect_sizes`. Neither was acted on. `cnmf_programs.html` compared 15 program scores instead, which is a lossy stand-in for 12302 genes, and ADR 0020 records how little of it survived a null.

A correlation between the screen's fold changes and the bulk's, on its own, does not measure agreement about a variant. Any two edits of SF3B1 move many of the same genes, so a positive coefficient is expected before any edit specific signal exists.

## Decision

Correlate every screen edit against every bulk edit, not only the matched pair. The off diagonal is the null, built from the same data: agreement about a variant means the matched pair beats its own mismatches. A matrix that is uniformly positive is a shared response to being edited.

Fix one gene set for the whole matrix so the entries are comparable. `responsive` is the genes called at the configured FDR in at least one edit on each platform. The `all` matrix over every shared gene is kept, since it is mostly the genes neither measurement moved and the difference between the two is worth seeing.

Report direction agreement separately. For the genes one edit called on both platforms, the fraction moving the same way is a second, coarser statement that does not depend on the rank correlation.

Join the two datasets through `config/screen_variant_names.tsv`, as ADR 0016 already does for the programs, and rename the screen columns to the bulk's names before the matrix is built, so a matched pair is one where the two names are equal.

Record the two wide tables in `config/single_cell_checksums.tsv` like every other file read out of that analysis.

Put it in its own report. `cnmf_programs.html` is a diagnostic after ADR 0020, and this is the comparison it stands in for.

## Consequences

Measured on 2026-08-27 over 16 edits, 11944 shared genes and 795 responsive genes, the matched bulk edit is the closest of the 16 for 12 of them. Among the genes an edit called on both platforms the direction agrees for 100 percent in ten edits, 97.9 percent in T358A and 96.1 percent in G241ter.

K700E reaches 0.80 against a mismatched best of 0.73, so the mismatched pairs are far from zero and the null earns its place. K666R at 0.31 and N626D at 0.29 do not beat their own mismatches, and both call no gene at FDR 0.05 on both platforms.

The two synonymous edits, I641I at 0.02 and P363P at -0.05, show no concordance. They have no expected effect, so that is the negative control passing rather than a failure. P363P is also the variant whose annotated position is wrong.

The screen is 10x Flex and probe level. A variant that changes splicing under a probe lowers that gene's count without changing its expression, so part of this agreement is missplicing read as differential expression. ADR 0011 records that and it is not separable here.

Added 2026-09-04. rho tracks the size of an edit's bulk response, Spearman 0.82 against its DE gene count, and not how much was edited, 0.34 against the gDNA efficiency. So the ranking by rho is a ranking by effect size, and a low rho for an edit with few DE genes is not evidence the platforms disagree about it; whether the matched pair beats its mismatches is the statement about agreement. The script also writes both platforms' fold changes on the responsive set, and the report clusters the edits on each: the closest pairs are the HEAT 4-8 residues on both.

The day is fixed to `single_cell.day` through the configured file names. The tables exist for d4, d9 and a second d9, and ADR 0018 says which of the two day 9 runs is current is not recorded.
