# ADR 0008: Following and departing from the rMATS-turbo protocol

Status: proposed, being revisited
Date: 2026-08-21

## Context

Wang et al. 2024, Nature Protocols 19:1083-1104, https://doi.org/10.1038/s41596-023-00944-2, is the reference protocol for rMATS-turbo, written by its authors. The published SF3B1 studies this project compares itself against all used rMATS-turbo, so a departure from the protocol is a departure from the numbers we want to be comparable with.

## Followed

`--anchorLength` at 1, so a junction read with a short overhang still counts; a cryptic 3 prime acceptor 10 to 30 nt from the canonical one is exactly that read.

`--variable-read-length` with `--readLength 125`, the length every library has. Eight libraries were topped up at 150 nt.

`--libType fr-firststrand`, from the measured strandedness. `--novelSS`, which is what lets rMATS see an unannotated acceptor. Pre-aligned BAMs rather than letting rMATS call STAR. rMATS-turbo 4.3.0 from bioconda.

## Departures, deliberate

`--cstat 0.05` against the default 0.0001. The default null is that |dPSI| exceeds 0.0001, and the protocol then filters the point estimate at 0.05 afterwards. ADR 0007 measures what that leaves.

FDR 0.05 and |dPSI| 0.1 against the protocol's 0.01 and 0.05, plus a read support requirement it does not have. Chosen against `chr10_vs_chr6a`, whose answer is known to be near zero.

Multi-sample pooled two-pass STAR against per-sample `--twopassMode Basic`. Under per-sample two-pass an edited library builds an index containing its own cryptic junction while the control does not, so the comparison is biased toward the hypothesis. The protocol's recipe is written for a general two-group comparison and is wrong for this design.

## Departures that were faults

Corrected in the change that files this record.

`--task both` ran once per contrast, so each of the six control libraries was prepared 34 times. Prep now runs once per library: 61 preps instead of 306 BAM reads.

The event set differed between contrasts. With `--novelSS` each run discovers events from its own nine BAMs, so an event absent from one table could mean not enumerated rather than not called. Measured over the 17 contrasts, the union is about twice the median per contrast: A3SS 177580 against 85417, SE 390331 against 192798. One discovery pass now fixes the set and `--fixed-event-set` points every contrast at it.

`--tmp` pointed at `$TMPDIR`, so `read_outcomes_by_bam.txt` was deleted every run. It is kept.

Soft-clipped alignments were discarded. STAR runs with its default `--alignEndsType Local` and rMATS drops clipped reads without `--allow-clipping`; the protocol avoids the question by aligning end to end. The flag is passed now. How much it recovers is still unmeasured: `CLIPPED` in the read outcome files counts rejections, so the flag zeroes it by construction.

## A departure the protocol does not recommend

The protocol's step 4 selects events by rMATS' FDR and then applies the coverage filter. Those are in the wrong order. rMATS corrects across every event it can count, most of which lack the coverage to read, and subsetting afterwards does not control the false discovery rate of what is left. The filters run first here and Benjamini-Hochberg is recomputed over the survivors, per event class per contrast.

The direction is not the obvious one. Removing tests loosens the threshold, but the removed events are enriched for small p values: a low coverage event tested against a near-zero null reaches one on a handful of reads. Removing that mass moves the survivors to lower ranks, where the bound is stricter.

Measured on the cstat 0.0001 tables at FDR 0.05, |dPSI| 0.1 and 20 informative reads:

| contrast | rMATS FDR | recomputed |
|---|---|---|
| G241ter | 1764 | 1788 |
| K700E | 523 | 444 |
| W658C | 266 | 202 |
| K666R | 143 | 79 |
| P363P | 80 | 3 |
| chr10 vs chr6a | 182 | 49 |

The control against control contrast falls from 35 percent of the K700E count to 11 percent, and the synonymous P363P to 3 calls. Both should be near zero.

Those are cstat 0.0001 numbers; the reports use cstat 0.05. The ordering is wrong at any cstat, but ADR 0007 chose its thresholds against rMATS' FDR and has to be re-swept.

## The near-constitutive filter

The protocol drops events whose mean PSI is below 0.05 or above 0.95 in both groups. Applied within a comparison it removes a different number of tests from each one, so the threshold ends up looser for some contrasts than others: at 20 reads it took the control contrast from 6 A3SS calls to 33 while K700E went from 177 to 231.

`rmats_event_stats.py` decides it once over all libraries instead, from the discovery run, so every contrast corrects across the same family. Two group means inside [0.95, 1] differ by at most 0.05, so at |dPSI| 0.1 the filter cannot remove a called event; what it changes is the number of tests.

## Companion tool

`workflow/envs/sashimi.yaml` takes rmats2sashimiplot 4.0.0, not the 2.0.4 the protocol pins. 2.0.4 is python 2 source needing its own `2to3.sh`; 4.0.0 is python 3 and on bioconda, which the protocol predates. The arguments used here are the same in both.

## Left as it is

JCEC tables are written and not read. For a 3 prime splice site shift the junction reads are the measurement and the exon body reads dilute it. They stay because retained introns are read differently.

`--paired-stats` does not replace the primary test. The replicate index is a preparation plate (ADR 0006) so PAIRADISE applies, but it needs equal group sizes and each edit is tested against all 6 intergenic libraries. Pooling both controls is the ADR 0002 decision. PAIRADISE fits the 3 against 3 sub-contrasts, each edit against chr10 alone and against chr6a alone, which run as a plate diagnostic beside the pooled test.

## Consequences

The splicing stage is re-run once and its results are not comparable with the 2026-08-13 tables. A zero in a contrast now means tested and not called.

Prep runs 61 times instead of 306. rMATS matches a prep file to a post step by BAM path, and 46 libraries were sequenced in one pool, so their two read sets are the same file and share one prep.

The shared event set is larger than any single contrast's, so more events are tested and the correction is stricter. Counts fall even where nothing else changed.

The event-level FDR lives in `workflow/scripts/rmats_tables.py` and `workflow/report/rmats.R`, which have to change together.
