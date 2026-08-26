# ADR 0016: naming the cNMF programmes, and scoring them in the bulk

Status: accepted
Date: 2026-08-26

## Context

The factorisation writes `program_0` to `program_14`. Every figure keyed on those names asks the reader to remember which number is the cell cycle one. The prose of the first report named the states in a sentence and never mapped them to the numbers, so the mapping existed nowhere.

Writing the mapping down would fix the reading and break on the next refactorisation: a different k, or the same k re-run, renumbers the programmes and a hand-written table then labels the wrong ones.

Separately, the programmes are defined on single cells from a screen at moi 1. Whether the same gene sets move in the total RNA-seq of the matched edits is a different measurement of the same edits, and the workflow already holds the bulk counts.

## Decision

Derive the names. `config/cnmf_programme_markers.tsv` holds one gene set per cell state, written from the standard markers of that state rather than from this run's output, and `programme_labels.py` gives each programme the set its top genes fall into, weighted by rank. Fewer than two marker genes and the programme stays `unnamed`. The report shows `program_7 (integrated stress response)` on every axis, legend and facet strip.

Score the programmes in the bulk. `programme_bulk_scores.py` takes each programme's top 30 genes and reports, per library, the mean z-score of those genes, the z-score taken per gene across the 53 libraries on log2 counts per million. Per gene, so a highly expressed gene does not dominate; across libraries, so the score is a position relative to the other libraries.

Split the report in two. Everything about the screen's own quality stays in the first half. The second half is the bulk: the scores per library, the screen effect against the bulk effect per programme across the shared edits, and both against the cryptic acceptor count of the same edit.

Join the two datasets through `config/screen_variant_names.tsv`. The screen writes a stop as `*` and prefixes the intergenic controls with `inter_`, so a rule that rewrote `ter` to `*` would also have to know which conditions are controls. A wrong join here is silent.

## Consequences

On the 2026-08-25 tables all 15 programmes are named. Seven are general cell states: two cell cycle phases, the replication-dependent histones, the integrated stress response, cholesterol synthesis, mitochondrial content and heat shock.

Programme numbers are matched to the top gene columns by position: the usage table numbers from 0 and the top gene table from 1. `programme_labels.py` refuses to run when the two disagree in count, which catches a mismatch in length and not one in order.

A name carries the confidence of a gene set overlap and no more, and `hits` and `score` are in the report so a weakly named programme is visible as one. Nothing downstream branches on the name.

The bulk score is a mean over 30 genes, not a test. Programmes that share genes give correlated scores and the two cell cycle programmes do share several, so the fifteen are overlapping views rather than fifteen independent ones.

The splicing link is a Spearman across 16 edits where the cryptic count spans two orders of magnitude and most edits are near zero, so it rests on the few edits that misspliced at all. It separates a programme that tracks the phenotype from one that does not; it does not establish that either causes the other.
