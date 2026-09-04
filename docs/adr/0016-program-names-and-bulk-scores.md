# ADR 0016: naming the cNMF programs, and scoring them in the bulk

Status: accepted
Date: 2026-08-26

## Context

The factorisation writes `program_0` to `program_14`, so every figure keyed on those names needs the reader to remember which number is the cell cycle one. The first report named the states in a sentence and never mapped them to the numbers.

A hand-written mapping would fix the reading and break on the next refactorisation, since a different k renumbers the programs.

Separately, the programs are defined on single cells at moi 1. Whether the same gene sets move in the matched total RNA-seq is a different measurement of the same edits, and the workflow already holds the bulk counts.

## Decision

Derive the names. `config/cnmf_program_markers.tsv` holds one gene set per cell state, mostly from the standard markers. `program_labels.py` gives each program the set its top genes fall into, weighted by rank; under two marker genes it stays `unnamed`. Every axis, legend and facet strip then reads `program_7 (integrated stress response)`.

Score the programs in the bulk. `program_bulk_scores.py` reports, per library, the mean z-score of each program's top 30 genes, taken per gene across the 53 libraries on log2 counts per million. Per gene, so a highly expressed gene does not dominate; across libraries, so the score is a position relative to the others.

Split the report in two. Everything about the screen's own quality stays in the first half. The second half is the bulk: the scores per library, the screen effect against the bulk effect per program across the shared edits, and both against the cryptic acceptor count of the same edit.

Join the two datasets through `config/screen_variant_names.tsv`. The screen writes a stop as `*` and prefixes the intergenic controls with `inter_`, so a rewrite rule would also have to know which conditions are controls. A wrong join here is silent.

Report the gene level as well as the score. `program_gene_effects.py` writes each program gene's log2 fold change in every edit and the number of cryptic acceptors called in it, so a program that moves as a set can be read against the genes that move it.

mixscape decides a cell is perturbed by comparing it against the NTC cells, so no intergenic variant is ever in the perturbed subset and it has no control mean. Effects there are centred on the subset's own mean. A rank correlation does not change when a different constant is subtracted, and the table records which baseline each subset used.

## Consequences

On the 2026-08-25 tables all 15 programs are named. Seven are general cell states: two cell cycle phases, the replication-dependent histones, the integrated stress response, cholesterol synthesis, mitochondrial content and heat shock.

Program numbers are matched to the top gene columns by position: the usage table numbers from 0 and the top gene table from 1. `program_labels.py` refuses to run when the two disagree in count, which catches a mismatch in length and not one in order.

The order is checked by `cnmf_provenance.py`, added 2026-09-04. cNMF writes two matrices beside the top gene table and the file records neither which one it was ranked on nor which column is which program. On the 2026-05-06 run the top genes are the `spectra_scores` rows, the z-scored spectra, in order, for all 15 programs at depth 30. The raw `loadings` give a different list, sharing at most 15 of the top 30 and as few as 4, because ranking on them ranks on absolute expression and returns the housekeeping genes. The rule fails rather than writing a verdict, since every program name and every bulk score rests on it.

The usages are that run's per cell matrix unchanged; `cnmf_usage.py` only averages it over the moi 1 cells carrying one tested guide. Its 88,443 rows sum to 1, which the same rule checks, so a raw usage matrix substituted for the normalised one does not pass silently. The 30 gene depth applies to the bulk score alone: the usage side is the full model.

A name carries the confidence of a gene set overlap and no more, and less than that where the set was padded with the program's own top genes, which every set was to some degree. `iron and lipid handling`, `transcription and splicing regulators` and `membrane transport and adhesion` name no recognised cell state and restate their program's top genes, so those three are circular. The report says so above each figure that uses a name. `hits` and `score` are reported, and nothing downstream branches on a name.

The bulk score is a mean over 30 genes, not a test. Programs that share genes give correlated scores and the two cell cycle programs do share several, so the fifteen are overlapping views rather than fifteen independent ones.

The splicing link is a Spearman across 16 edits, where the cryptic count spans two orders of magnitude and most edits are near zero, so it rests on the few that misspliced at all. It separates a program that tracks the phenotype from one that does not, and shows no direction of cause.
