# ADR 0021: gene level concordance

Status: accepted
Date: 2026-08-27

## Context

ADR 0011 left the gene level question open and ADR 0018 names its tables: a Wilcoxon rank sum test of each variant against the intergenic cells, per day, under `bulk_3_sc_effect_sizes`. `cnmf_programs.html` compared 15 program scores for 12302 genes instead. Any two SF3B1 edits move many of the same genes, so a positive screen against bulk correlation is expected without edit specific signal.

## Decision

- Every screen edit is correlated against every bulk edit. The off diagonal is the null: a matched pair has to correlate above its mismatches.
- One gene set for the whole matrix: `responsive`, the genes called at the configured FDR in at least one edit on each platform. The `all` matrix over every shared gene is kept.
- Direction agreement is reported separately, among the genes one edit called on both platforms.
- The join is through `config/screen_variant_names.tsv`, as in ADR 0016.
- The two wide tables are recorded in `config/single_cell_checksums.tsv`.
- It is its own report; `cnmf_programs.html` is a diagnostic after ADR 0020.

## Consequences

- 2026-08-27, 16 edits, 11944 shared genes, 795 responsive genes: the matched bulk edit is the closest of the 16 for 12 edits. Direction agrees for 100 percent in ten edits, 97.9 percent in T358A and 96.1 percent in G241ter.
- K700E reaches 0.80 against a mismatched best of 0.73. K666R at 0.31 and N626D at 0.29 are below their mismatches, and both call no gene at FDR 0.05 on both platforms.
- The synonymous edits, I641I at 0.02 and P363P at -0.05, show no concordance. P363P is also the variant with the wrong annotated position.
- The screen is probe level 10x Flex, so part of the agreement is missplicing read as differential expression (ADR 0011). It is not separable here.
- Added 2026-09-04: rho follows the size of an edit's bulk response, Spearman 0.82 against its DE gene count and 0.34 against the gDNA efficiency. A low rho for an edit with few DE genes is not disagreement.
- Added 2026-09-04: the script writes both platforms' fold changes on the responsive set, and the report clusters the edits on each. The closest pairs are the HEAT 4-8 residues on both.
- The day is `single_cell.day`. Tables exist for d4, d9 and a second d9, and the current day 9 run is unknown (ADR 0018).
