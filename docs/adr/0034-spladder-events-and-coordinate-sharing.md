# ADR 0034: SplAdder events and coordinate sharing

Status: accepted, superseded for the sample question by ADR 0035
Date: 2026-09-07

## Context

SpliceSeq events have no coordinates. OncoSplicing (Zhang et al. 2022, NAR 50:D1340) serves the SplAdder quantification of TCGA as one PSI matrix per cohort with an EventRegion per event, all on one graph: an event id names the same event in every cohort, and events match by position. Coordinates are GRCh37. SplAdder has no leukaemia cohort.

## Decision

- `spladder_psi` downloads the matrices of `literature.spladder.cohorts` and checks them against `config/spladder_checksums.tsv`.
- `spladder_events.py` reads each cohort through the lifted catalogue of ADR 0035, giving every event a GRCh38 class key.
- Moved event, per amino acid change and cohort: the mean PSI of the single missense carriers differs from the wild type mean by `delta_psi`.
- Cohort universe: every catalogue event quantified in `min_present` wild type tumours.
- `cohort_sharing.py` compares every pair of sets within a class (alternative acceptor, alternative donor, exon skipping, retained intron) and the four pooled.
- Sets: the prime editing edits from the MATS tables minus the control against control calls; the TCGA groups; the uveal residue groups R625 and K666 against wild type tumours; the CLL K700E call set of Tang et al.
- Universe per set: tested rMATS events, quantified catalogue events, quantified acceptor pairs. The CLL call set publishes none and uses the other side's.
- A cohort's universes are pooled into one, so a cohort has the same size against every edit.
- Test: hypergeometric within the intersection of the two universes, with the expected count, the fold over it and the overlap coefficient beside the p. The report draws the overlap coefficient as a symmetric clustered heatmap per class.
- Rejected: a shifted null, each site of the smaller set moved by a random offset within its contig. A random genomic position is not a splice site, so any pair with one shared event came out significant.

## Consequences

- Eleven TCGA groups have one or two carriers and move two to three times more events than the ten carrier breast K700E group, which is noise in the carrier mean. ADR 0035 changes the unit to the sample.
- The Seiler junction set is not in the sharing: one residue in one tumour type, and no universe.
