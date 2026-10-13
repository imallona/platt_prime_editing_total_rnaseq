# ADR 0016: cNMF program names and bulk scores

Status: accepted
Date: 2026-08-26

## Context

The factorisation writes `program_0` to `program_14`, and a different k renumbers them, so a hand-written mapping breaks. The programs are defined on single cells at moi 1. The matched total RNA-seq is a second measurement of the same edits.

## Decision

- Names are derived. `config/cnmf_program_markers.tsv` has one gene set per cell state, and `program_labels.py` gives each program the set matching its top genes, weighted by rank. Under two marker genes it is `unnamed`. Labels read `program_7 (integrated stress response)`.
- `program_bulk_scores.py` scores each program per library: the mean z-score of its top 30 genes, per gene across the 53 libraries, on log2 counts per million.
- Report order: the screen's quality, then the bulk scores per library, the screen effect against the bulk effect per program across the shared edits, and both against the edit's cryptic acceptor count.
- The datasets are joined through `config/screen_variant_names.tsv`: the screen writes a stop as `*` and prefixes the intergenic controls with `inter_`. A wrong join is silent.
- `program_gene_effects.py` writes each program gene's log2 fold change per edit and the number of cryptic acceptors called in it.
- The mixscape perturbed subset has no intergenic variant, because mixscape calls perturbation against the NTC cells. Effects there are centred on the subset mean, which leaves a rank correlation unchanged. The table records the baseline per subset.

## Consequences

- 2026-08-25 tables: all 15 programs are named. Seven are general cell states: two cell cycle phases, the replication-dependent histones, the integrated stress response, cholesterol synthesis, mitochondrial content and heat shock.
- Program numbers are matched to top gene columns by position (usage table from 0, top gene table from 1). `program_labels.py` fails on a count mismatch only.
- `cnmf_provenance.py`, added 2026-09-04, checks the order. On the 2026-05-06 run the top genes are the `spectra_scores` rows, the z-scored spectra, in order, for all 15 programs at depth 30. The raw `loadings` share at most 15 of the top 30 and as few as 4. The rule fails.
- The usages are that run's per cell matrix, averaged by `cnmf_usage.py` over the moi 1 cells with one tested guide. Its 88,443 rows sum to 1, checked by the same rule. The 30 gene depth applies to the bulk score alone.
- Some marker sets were padded with the program's own top genes. `iron and lipid handling`, `transcription and splicing regulators` and `membrane transport and adhesion` name no recognised cell state and are circular; the report states it above each figure using a name. `hits` and `score` are reported, and no code branches on a name.
- Programs sharing genes give correlated bulk scores, as the two cell cycle programs do.
- The splicing link is a Spearman across 16 edits with cryptic counts over two orders of magnitude, most near zero. It shows no direction of cause.
