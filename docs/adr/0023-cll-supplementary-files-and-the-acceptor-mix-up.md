# ADR 0023: the CLL supplementary files, and which acceptor they name

Status: accepted
Date: 2026-09-02

## Context

The CLL side of `uv_cll_comparison` read one published file, Supplementary Data 10, the Source Data workbook. From it the workflow took 38 acceptor events, 17 of them inside the 10 to 30 nt window, and 13 distal acceptors. `acceptor_overlap.py` intersected this project's gained cryptic acceptors against the column the sheet heads `Intron alternative 3'` and reported no shared acceptor. ADR 0017 recorded that empty intersection as a result and explained it as what two unrelated lists of that size would give.

The column was the wrong one. Each event is a pair of 3 prime splice sites sharing a donor, and the sheet's `Intron alternative 3'` is the site further from that donor. This project's cryptic acceptor is the nearer one, the site inside the intron of the other form. The two lists never had a chance to intersect.

Being annotated does not separate the pair either. Both acceptors of 27 of the 35 published pairs are in GENCODE, so the sheet's headers cannot be read as cryptic against canonical in the first place.

Two other files of the same paper were unused. Supplementary Data 3 is the call set behind the acceptor panel: 337 events at p < 0.1 and abs(dPSI) > 10, of which 215 exon skipping, 77 intron retention, 35 alternative 3 prime and 10 alternative 5 prime, each with its six per-sample PSI values. Supplementary Data 2 is 326699 FLAIR isoform models in extended PSL, whose exon blocks carry every 3 prime splice site the CLL long reads detected and whose columns 25 to 33 carry per-sample expression for the three groups.

ADR 0017 named the missing piece as a matched set of tested acceptors from both pipelines. Supplementary Data 2 is that set for the CLL side.

## Decision

Name the two acceptors of a CLL event by geometry. `acceptor_upstream` is the one nearer the donor whatever a column header calls it, `acceptor_downstream` the other. Match against `acceptor_upstream`.

Two checks place the published dPSI on the near acceptor. It is the first coordinate of both intervals of each pair in the call set. And recomputing usage per group from the isoform expression agrees with the published sign on 31 of the 35 alternative 3 prime events, each of the four disagreements under 6 dPSI.

Download and parse both further files, `tang_splice_events.py` for the call set and `tang_isoform_acceptors.py` for the isoform models. The second emits one row per acceptor and gene with the group expression and the acceptor's share of its gene.

Key every acceptor comparison on contig, strand and base. The three sources all carry a strand and the earlier key did not use it.

Run the shifted null against each edit's acceptors as well as the pooled set. Pooling is not a summary over edits: K700E supplies 136 of the 154 acceptors, so a pooled count is close to that one edit's.

Ask the concordance question against a denominator. Whether an acceptor this project gains is detected in the CLL transcriptome is tested against `background_cryptic`, which `cryptic_acceptors.py` builds under the same restrictions as the gained set: the upstream acceptor of an A3SS event whose two sites lie 10 to 30 nt apart, tested by rMATS and not called. Only the calling step separates the two groups.

Test the residue matched question on both cohorts. For UV the statistic is the mean upstream acceptor usage in the K666 tumours minus the mean in the R625 tumours, over the pairs the K666R edit gains, with an exact null over every relabelling of which 2 of the 16 mutant tumours are K666. Every CLL mutant is K700E, so that cohort has no second residue group and the contrast is made across this project's edits instead.

## Consequences

On the 2026-08-26 tables, 4 of the 17 published CLL acceptors inside the window are a base this project also gains, against the 0 that ADR 0017 recorded. They are in TCEA2, ZNF410, DYNLL1 and FOXRED1. K700E gains all four. DYNLL1 is gained by six of the eleven edits and ZNF410 by K700E alone.

Per edit against the CLL transcriptome, over the edits with more than two cryptic acceptors, the detected share runs from 0 of 11 for K666R to 2 of 14 for R739G, with K700E at 13 of 136. Against UV the same edits run from 3 of 11 for K666R to 115 of 136 for K700E. The edits with one or two acceptors sit at 0 or 100 percent and carry no information either way.

K666R is the lowest of the substantial edits against both cohorts. It is also the one edit whose residue the UV cohort carries, which is the opposite of what a residue matched signature would give.

16 of the 154 acceptors this project gains are 3 prime splice sites of the CLL transcriptome, 10.4 percent, against 13.9 percent for the 5806 acceptors rMATS tested and did not call. The one sided Fisher p is 0.92. Gained acceptors are not reached by the CLL long reads more often than tested ones are.

Of those 16, 6 take a larger share of their gene in the mutants and 10 a smaller one. There is no directional concordance to report.

Neither residue matched comparison separates. The K666R score against the UV tumours is -0.0364 with an exact p of 0.758 over 120 relabellings, on 2 K666 tumours and 3 shared pairs. K700E's acceptors are detected in CLL at 13 of 136 against 90 of 231 pooled over the other edits, an odds ratio of 0.96 at p 1.

Neither test could have shown a residue effect of ordinary size. Two K666 tumours and three shared pairs is not an amount of data that bounds anything, and detection in CLL is a yes or no rather than an effect size. What is reported is that the comparison the design allows finds nothing, not that nothing is there.

CLL detection is limited by depth and by tissue: three samples per group at a three read isoform threshold, in B cells rather than HAP1. The tested background absorbs the depth part and not the tissue part.

The acceptor's share of its gene is not a splice site PSI, and the two disagree. ZNF410 at chr14:73893775 is one of the published CLL events, where the reported long read dPSI is positive and the share of its gene here is negative, because a share falls whenever another isoform of that gene rises.

The three cohorts answer different questions and their counts are not on one scale. The uveal melanoma and CLL events sets are competing acceptor calls restricted the way this project's are, upstream acceptor and a 10 to 30 nt shift. The CLL transcriptome set is every 3 prime splice site of any event type and any spacing, so a match there says the long reads read through that base rather than that CLL called it cryptic.

The stricter question is still open for UV. Its junctions.bed files carry only the junctions each tumour reported, not a set of tested sites.
