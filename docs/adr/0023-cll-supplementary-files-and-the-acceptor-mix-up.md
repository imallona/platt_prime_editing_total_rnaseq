# ADR 0023: CLL supplementary files and acceptor naming

Status: accepted
Date: 2026-09-02

## Context

- The CLL side of `uv_cll_comparison` read only Supplementary Data 10, the Source Data workbook: 38 acceptor events, 17 inside the 10 to 30 nt window, and 13 distal acceptors.
- `acceptor_overlap.py` intersected this project's gained cryptic acceptors with the column `Intron alternative 3'` and found none shared (ADR 0017). `Intron alternative 3'` is the site further from the shared donor; this project's cryptic acceptor is the nearer one.
- Both acceptors of 27 of the 35 published pairs are in GENCODE.
- Supplementary Data 3, unused, is the call set: 337 events at p < 0.1 and abs(dPSI) > 10. 215 are exon skipping, 77 intron retention, 35 alternative 3 prime and 10 alternative 5 prime, each with six per-sample PSI values.
- Supplementary Data 2, unused, is 326699 FLAIR isoform models in extended PSL, with every 3 prime splice site of the CLL long reads and per-sample expression in columns 25 to 33. For CLL, this is the matched set of tested acceptors that ADR 0017 named as missing.

## Decision

- CLL acceptors are named by geometry: `acceptor_upstream` is nearer the donor, `acceptor_downstream` the other. Matching is against `acceptor_upstream`.
- The published dPSI is for the near acceptor. It is the first coordinate of both intervals of each pair in the call set, and usage recomputed from the isoform expression agrees with the published sign on 31 of the 35 alternative 3 prime events. The four disagreements are each under 6 dPSI.
- `tang_splice_events.py` parses the call set. `tang_isoform_acceptors.py` parses the isoform models into one row per acceptor and gene, with the group expression and the acceptor's fraction of its gene.
- Acceptor comparisons are keyed on contig, strand and base. The earlier key had no strand.
- The shifted null runs per edit as well as pooled, because K700E supplies 136 of the 154 acceptors.
- Detection in the CLL transcriptome is tested against `background_cryptic`, built by `cryptic_acceptors.py`: the upstream acceptor of an A3SS event with sites 10 to 30 nt apart, tested by rMATS and not called.
- Residue matched test, UV: mean upstream acceptor usage in the K666 tumours minus the R625 tumours, over the pairs the K666R edit gains, with an exact null over every relabelling of which 2 of the 16 mutant tumours are K666.
- Residue matched test, CLL: every CLL mutant is K700E, so the contrast is across this project's edits.

## Consequences

- 2026-08-26 tables: 4 of the 17 published CLL acceptors inside the window are bases this project gains, against the 0 of ADR 0017. They are in TCEA2, ZNF410, DYNLL1 and FOXRED1. K700E gains all four, six of the eleven edits gain DYNLL1, and K700E alone gains ZNF410.
- Detected fraction per edit with more than two cryptic acceptors. CLL transcriptome: 0 of 11 for K666R to 2 of 14 for R739G, K700E 13 of 136. UV: 3 of 11 for K666R to 115 of 136 for K700E. Edits with one or two acceptors are at 0 or 100 percent.
- K666R is the lowest of these edits against both cohorts, and the one edit with its residue in the UV cohort: the opposite of a residue matched signature.
- 16 of the 154 gained acceptors are 3 prime splice sites of the CLL transcriptome, 10.4 percent, against 13.9 percent of the 5806 acceptors tested and not called (one sided Fisher p 0.92). Of those 16, 6 have a larger fraction of their gene in the mutants and 10 a smaller one.
- Neither residue matched comparison separates, and neither could have shown a residue effect of ordinary size. K666R against UV: -0.0364, exact p 0.758 over 120 relabellings, on 2 K666 tumours and 3 shared pairs. K700E in CLL: 13 of 136 against 90 of 231 pooled over the other edits, odds ratio 0.96, p 1.
- CLL detection is limited by depth (three samples per group, three read isoform threshold) and by tissue (B cells). The tested background accounts for depth only.
- The acceptor's fraction of its gene falls when another isoform of the gene rises, so it is not a splice site PSI. ZNF410 at chr14:73893775 has a positive published long read dPSI and a negative fraction here.
- Counts of the three event sets are not on one scale. The uveal melanoma and CLL event sets are competing acceptor calls with an upstream acceptor and a 10 to 30 nt shift. The CLL transcriptome set is every 3 prime splice site of any event type and spacing.
- Still open for UV: its junctions.bed files have only the junctions each tumour reported, with no set of tested sites.
