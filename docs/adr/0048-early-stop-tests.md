# ADR 0048: Tests of the early stop in stop-prone splicing

Status: accepted
Date: 2026-10-13

## Context

ADR 0046 reports the percent of genes moved toward the stop-prone form against 50%. Its checks showed that the percent follows the direction of the splicing change of an edit (exon skipping in G241ter, intron retention in T358A). The comparison with in-frame events was drawn and left untested. The section did not define an early stop.

## Decision

- The section defines the terms: the form absent from the annotated CDS; stop-prone when it shifts the frame or keeps an intron in the CDS; the premature termination codon and nonsense-mediated decay expected from it; the in-frame form.
- Test a: stop-prone against in-frame events within one rMATS class, odds ratio of a move toward the form absent from the annotated CDS. One call per edit, class and gene; Mantel-Haenszel over the classes with both kinds; BH over edits. Retained introns in the CDS are all stop-prone and are excluded.
- Test b: edgeR log2 fold change of the genes moved toward the unannotated form minus that of the genes moved away, for stop-prone and for in-frame events. Hodges-Lehmann shift, rank-sum test, at least 10 genes on each side, BH over the table. Decay predicts a negative shift for stop-prone events only.
- Per-edit tests only. Genes are shared between edits, so no pooled p is given.

## Consequences

On the 2026-09-29 tables:

- No edit has an odds ratio different from 1 (BH 1 for all; G241ter 0.87, 95% interval 0.58 to 1.30, over 1255 stop-prone and 887 in-frame genes).
- No edit has a negative expression shift at BH < 0.05. G241ter has a positive one for stop-prone events (0.04).
- Neither test supports a preference for early stops or their decay.

The class is still predicted from segment lengths. Locating the stop codon on the transcript, with the 50 nt rule, needs the genome sequence in `event_consequence.py` and is not done.
