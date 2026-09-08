# ADR 0033: TCGA SpliceSeq and the class fingerprint

Status: accepted, report section withheld
Date: 2026-09-07

## Context

ADR 0032 brought the Seiler mutation catalogue, which says where SF3B1 is mutated across TCGA but carries no splicing per patient. TCGA SpliceSeq (Ryan et al. 2016, NAR) serves one PSI matrix per tumour type and splice class, from one pipeline over every cohort, so a tumour type can be compared with another and a mutation group inside a cohort with the rest of it. Its events have no coordinates, only a gene and exon numbering of its own, so nothing in it can be matched by position against prime editing or the other cohorts. What it can carry is which classes a mutation disturbs.

## Decision

`spliceseq_psi` downloads the matrices named in `literature.spliceseq` and checks each file against `config/spliceseq_checksums.tsv`, since the zip the form returns is not byte stable. `class_fingerprint.py` calls an event moved when the carrier mean differs from the rest of the cohort by `delta_psi`, over single mutator carriers of the configured residues, and writes four tables: a class composition per source and mutation, the alternative acceptor specificity against a label permutation null, a centred class profile, and a nearest tumour group label per edit. The same composition is computed for prime editing from the rMATS summary and for the CLL call set.

A composition is not comparable between callers on its own, since it tracks what each caller tests, so the tumour rates are divided by a permutation null and the profile is centred on the caller.

## Consequences

The four tables are built and their section is out of the report. The mutation groups rest on one to fourteen carriers, and a composition drawn from thirty events labels nothing with confidence. Whether the section goes into the report or the rule goes is an open item in the plan. ADR 0035 answers the question it was built for with coordinates instead of classes.
