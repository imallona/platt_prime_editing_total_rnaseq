# ADR 0008: rMATS-turbo protocol conformance

Status: proposed, being revisited
Date: 2026-08-21

## Context

Wang et al. 2024, Nature Protocols 19:1083-1104, https://doi.org/10.1038/s41596-023-00944-2, is the rMATS-turbo protocol from its authors. The published SF3B1 studies this project compares against all used rMATS-turbo.

## Followed

- `--anchorLength` 1, so a junction read with a short overhang counts, as for a cryptic 3 prime acceptor 10 to 30 nt from the canonical one.
- `--variable-read-length` with `--readLength 125`, the length of every library; eight libraries are topped up at 150 nt.
- `--libType fr-firststrand`, from the measured strandedness.
- `--novelSS`, for unannotated acceptors.
- Pre-aligned BAMs.
- rMATS-turbo 4.3.0 from bioconda.

## Deliberate departures

`--cstat 0.05` against the default 0.0001, whose null is |dPSI| above 0.0001 with the point estimate filtered at 0.05 afterwards; ADR 0007 measures the effect. FDR 0.05 and |dPSI| 0.1 against the protocol's 0.01 and 0.05, plus a read support requirement, chosen against `chr10_vs_chr6a`, which gives near zero.

Multi-sample pooled two-pass STAR against per-sample `--twopassMode Basic`. Per-sample two-pass builds an index with an edited library's own cryptic junction and not the control's, which biases the comparison toward the hypothesis.

## Corrected faults

- `--task both` ran once per contrast, so each of the six control libraries was prepared 34 times. Prep runs once per library: 61 preps instead of 306 BAM reads.
- `--tmp` pointed at `$TMPDIR`, which deleted `read_outcomes_by_bam.txt`; it is kept.
- STAR runs with its default `--alignEndsType Local`, and rMATS drops clipped reads without `--allow-clipping`; the flag is passed. The recovery is unmeasured, since `CLIPPED` in the read outcome files counts rejections and the flag sets it to zero.
- With `--novelSS` each run discovered events from its own nine BAMs, so an absent event could be not enumerated rather than not called. Over the 17 contrasts the union is about twice the median per contrast: A3SS 177580 against 85417, SE 390331 against 192798. One discovery pass fixes the set and `--fixed-event-set` points every contrast at it.

## FDR after filtering

The protocol's step 4 selects events by rMATS FDR and then applies the coverage filter. rMATS corrects across every countable event, most without readable coverage, and subsetting afterwards does not control the false discovery rate of the rest. Here the filters run first and Benjamini-Hochberg is recomputed over what remains, per event class per contrast. Removing tests loosens the threshold, but the removed events are enriched for small p values: a low coverage event against a near-zero null reaches significance on a few reads. The remaining events move to lower ranks, where the bound is stricter.

On the cstat 0.0001 tables at FDR 0.05, |dPSI| 0.1 and 20 informative reads:

| contrast | rMATS FDR | recomputed |
|---|---|---|
| G241ter | 1764 | 1788 |
| K700E | 523 | 444 |
| W658C | 266 | 202 |
| K666R | 143 | 79 |
| P363P | 80 | 3 |
| chr10 vs chr6a | 182 | 49 |

The control against control contrast falls from 35 to 11 percent of the K700E count, and P363P to 3 calls. These are cstat 0.0001 numbers and the reports use cstat 0.05, so ADR 0007's thresholds are re-swept.

## Near-constitutive filter

The protocol drops events with mean PSI below 0.05 or above 0.95 in both groups. Within a comparison this removes a different number of tests per contrast: at 20 reads it took the control contrast from 6 A3SS calls to 33, and K700E from 177 to 231. `rmats_event_stats.py` applies it once over all libraries, from the discovery run, so every contrast corrects over the same family. Two group means inside [0.95, 1] differ by at most 0.05, so at |dPSI| 0.1 the filter removes no called event, only tests.

## Unchanged

`workflow/envs/sashimi.yaml` takes rmats2sashimiplot 4.0.0 against the protocol's 2.0.4, which is python 2 source needing `2to3.sh`; the arguments used are the same. JCEC tables are written and not read: for a 3 prime splice site shift the junction reads are the measurement and exon body reads dilute it. They are kept for retained introns.

`--paired-stats` does not replace the primary test. The replicate index is a preparation plate (ADR 0006), so PAIRADISE applies, but it needs equal group sizes and each edit is tested against all 6 intergenic libraries. PAIRADISE runs on the 3 against 3 sub-contrasts, each edit against chr10 and against chr6a, as a plate diagnostic beside the pooled test.

## Consequences

The splicing stage is re-run once; its results are not comparable with the 2026-08-13 tables. A zero in a contrast means tested and not called. rMATS matches a prep file to a post step by BAM path, and 46 libraries were sequenced in one pool, so their two read sets are one file with one prep.

The shared event set is larger than any single contrast's, so more events are tested and counts fall even where nothing else changed.

The event-level FDR lives in `workflow/scripts/rmats_tables.py` and `workflow/report/rmats.R`, which change together.
