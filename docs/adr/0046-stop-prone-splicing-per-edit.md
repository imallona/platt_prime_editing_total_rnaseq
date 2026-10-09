# ADR 0046: Genes moved toward stop-prone isoforms, per edit

Status: accepted
Date: 2026-10-09

## Context

The regulator panel of ADR 0044 counted, per regulator, the edits with a spliced and with a "frame-disrupted" gene from `regulator_autoregulation.tsv`. That table holds only regulators that are also DE in the edit, and its `toward_nonproductive` flag is set for in-frame events too. Both counts were therefore mislabelled: "spliced" meant DE and spliced, and "frame-disrupted" included in-frame events. A first reading of G241ter (34 of 38 regulators toward the non-productive form) had no baseline from the other genes.

## Decision

- The report reads `event_consequence.tsv`, every significant event of every gene. Stop-prone: consequence frameshift or retained intron. Toward: PSI moves to the form absent from the annotated CDS (ADR 0041); events with no such form are left out.
- Regulator panel c counts edits with any significant event in the gene, and edits with a stop-prone event moving toward the stop-prone form. `regulator_autoregulation.tsv` is no longer an input.
- New section "Frame-disrupting splicing": one call per edit and gene from the gene's event with the largest |delta PSI|; percent of genes moved toward the stop-prone form for all genes and for the splicing regulators; Fisher's exact test of regulators against other genes per edit, BH over edits; the percent against the expression-led factor score.

- Two checks in the same section. In-frame events as a control: the same gene-level percent for events with no frame change, against the stop-prone one. The stop-prone percent by rMATS class. Wilson 95% intervals on every percent.

## Consequences

On the 2026-09-29 tables: 78% of 1186 genes in G241ter and 84% of 101 in T358A move toward the stop-prone form, against 34 to 52% in every other edit with at least 10 genes. In G241ter the regulators are below the other genes (53 of 82 against 872 of 1104, BH 0.044), so they are not preferentially hit. No other edit differs between regulators and other genes.

The checks limit the reading. In G241ter the in-frame events move the same way (83% of 816 genes against 78% of 1186), and in T358A 73% of 30 against 84% of 101: the percent follows the direction of the splicing change, exon skipping in G241ter (94% of 998 SE genes) and intron retention in T358A (87% of 77 RI genes), with no preference for frame disruption. The pooled percent also hides opposite directions: in K700E 71% of 90 A3SS genes move toward the unannotated site and 1% of 102 RI genes toward retention.

A premature stop is predicted from the annotation and is not checked on the transcript.
