# ADR 0033: TCGA SpliceSeq and the class fingerprint

Status: accepted, report section withheld
Date: 2026-09-07

## Context

The Seiler mutation catalogue (ADR 0032) has no splicing per patient. TCGA SpliceSeq (Ryan et al. 2016, NAR) provides one PSI matrix per tumour type and splice class from one pipeline, comparable across tumour types and mutation groups. Its events have a gene and its own exon numbering but no coordinates: disturbed classes, without positions.

## Decision

- `spliceseq_psi` downloads the matrices named in `literature.spliceseq` and checks each against `config/spliceseq_checksums.tsv`; the returned zip is not byte stable.
- `class_fingerprint.py` calls an event moved when the carrier mean differs from the rest of the cohort by `delta_psi`, over single mutator carriers of the configured residues.
- Four tables: class composition per source and mutation, alternative acceptor specificity against a label permutation null, centred class profile, nearest tumour group label per edit.
- Same composition for prime editing, from the rMATS summary, and for the CLL call set.
- A composition depends on what each caller tests: tumour rates are divided by a permutation null and the profile is centred on the caller.

## Consequences

The four tables are built and their report section is withheld: the mutation groups have one to fourteen carriers, and a composition from thirty events labels nothing with confidence. Keeping the section or the rule is open in the plan. ADR 0035 addresses the same question with coordinates.
