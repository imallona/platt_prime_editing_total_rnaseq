# ADR 0008: rMATS-turbo protocol conformance

Status: proposed, being revisited
Date: 2026-08-21

## Context

Wang et al. 2024, Nature Protocols 19:1083-1104, https://doi.org/10.1038/s41596-023-00944-2, is the rMATS-turbo protocol from its authors. The published SF3B1 studies compared here all used rMATS-turbo.

## Followed

- `--anchorLength` 1, for a cryptic 3 prime acceptor 10 to 30 nt from the canonical one.
- `--variable-read-length` with `--readLength 125`. Eight libraries are topped up at 150 nt.
- `--libType fr-firststrand`, `--novelSS`, pre-aligned BAMs, rMATS-turbo 4.3.0 from bioconda.

## Deliberate departures

- `--cstat 0.05` against the default 0.0001 (ADR 0007).
- FDR 0.05 and |dPSI| 0.1 against the protocol's 0.01 and 0.05, plus a read support requirement, chosen so that `chr10_vs_chr6a` gives near zero.
- Multi-sample pooled two-pass STAR against per-sample `--twopassMode Basic`. A per-sample index has the edited library's cryptic junction and lacks the control's.

## Corrected faults

- `--task both` prepared each of the six control libraries 34 times. Prep runs once per library: 61 preps instead of 306 BAM reads.
- `--tmp` pointed at `$TMPDIR`, which deleted `read_outcomes_by_bam.txt`.
- `--allow-clipping` is passed, because STAR's default is `--alignEndsType Local` and rMATS dropped clipped reads. The recovery is unmeasured: the flag sets `CLIPPED` to zero.
- `--fixed-event-set` gives every contrast the event set of one discovery pass. With `--novelSS` each run discovered events from its own nine BAMs. Union against median per contrast, over the 17 contrasts: A3SS 177580 against 85417, SE 390331 against 192798.

## FDR after filtering

The protocol's step 4 selects by rMATS FDR and then applies the coverage filter. Here the filters run first and Benjamini-Hochberg is recomputed per event class per contrast.

cstat 0.0001 tables at FDR 0.05, |dPSI| 0.1 and 20 informative reads:

| contrast | rMATS FDR | recomputed |
|---|---|---|
| G241ter | 1764 | 1788 |
| K700E | 523 | 444 |
| W658C | 266 | 202 |
| K666R | 143 | 79 |
| P363P | 80 | 3 |
| chr10 vs chr6a | 182 | 49 |

The control falls from 35 to 11 percent of the K700E count. The reports use cstat 0.05, so ADR 0007's thresholds are re-swept.

## Near-constitutive filter

The protocol drops events with mean PSI below 0.05 or above 0.95 in both groups. Per comparison, this removes a different number of tests per contrast: at 20 reads the control went from 6 A3SS calls to 33, and K700E from 177 to 231. `rmats_event_stats.py` applies it once over all libraries, from the discovery run. At |dPSI| 0.1 it removes tests and no called event.

## Unchanged

- `workflow/envs/sashimi.yaml` takes rmats2sashimiplot 4.0.0 against the protocol's 2.0.4 (python 2, needs `2to3.sh`).
- JCEC tables are written and not read: exon body reads dilute a 3 prime splice site shift. They are kept for retained introns.
- `--paired-stats` does not replace the primary test: each edit is tested against all 6 intergenic libraries. The replicate index is a plate (ADR 0006), so PAIRADISE runs on the 3 against 3 sub-contrasts, each edit against chr10 and against chr6a, as a plate diagnostic.

## Consequences

- The splicing stage is re-run once. Results are not comparable with the 2026-08-13 tables.
- A zero in a contrast means tested and not called.
- rMATS matches a prep file to a post step by BAM path. 46 libraries were sequenced in one pool, so their two read sets are one file with one prep.
- More events are tested in the shared set, so counts fall.
- The event-level FDR is in `workflow/scripts/rmats_tables.py` and `workflow/report/rmats.R`, which change together.
