# ADR 0034: SplAdder events and coordinate sharing

Status: accepted, superseded for the sample question by ADR 0035
Date: 2026-09-07

## Context

SpliceSeq events carry no coordinates. OncoSplicing (Zhang et al. 2022, NAR 50:D1340) serves the SplAdder quantification of TCGA as one PSI matrix per cohort with an EventRegion per event, all on one graph, so an event id names the same event in every cohort and the event can be matched by position. The coordinates are GRCh37, and leukaemia is the one cohort SplAdder lacks.

## Decision

`spladder_psi` downloads the matrices of `literature.spladder.cohorts` and checks them against `config/spladder_checksums.tsv`. `spladder_events.py` reads each cohort through the lifted catalogue of ADR 0035, so every event carries a GRCh38 class key, and calls an event moved in one amino acid change of one cohort when the mean PSI of the single missense carriers differs from the wild type mean by `delta_psi`. It also writes the cohort's universe, every catalogue event quantified in `min_present` wild type tumours.

`cohort_sharing.py` compares every pair of sets within a class, alternative acceptor, alternative donor, exon skipping and retained intron, and the four pooled: the prime editing edits from the MATS tables minus the control against control calls, the TCGA groups, the uveal residue groups R625 and K666 against the wild type tumours, and the CLL K700E call set of Tang et al. Each set carries the universe its pipeline could have reported, the tested rMATS events, the quantified catalogue events, the quantified acceptor pairs; the CLL call set publishes none and borrows the other side's. The universes of a cohort are pooled into one joint universe that every edit is tested against, so a cohort has the same size against every edit. A pair is compared inside the intersection of the two universes and the null is hypergeometric there, with three numbers per pair beside the p: the expected count, the fold over it, and the overlap coefficient the report draws as a symmetric clustered heatmap per class.

The first version used a shifted null, every site of the smaller set moved by a random offset within its contig. Two lists of splice sites share nothing under that null, since a random genomic position is not a splice site, so every pair with one shared event came out significant. The hypergeometric null over the shared universe asks whether the two pipelines report the same events more often than two random draws from what both could have reported.

## Consequences

The sets rest on the carrier mean. Eleven of the TCGA groups have one or two carriers and move two to three times more events than the ten carrier breast K700E group, which is noise; ADR 0035 changes the unit to the sample for that reason. The Seiler junction set is out of the sharing, since it carries one residue in one tumour type and no universe.
