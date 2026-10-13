# ADR 0007: rMATS call calibration

Status: accepted, amended by the sweep section below, and superseded on the numbers by ADR 0008
Date: 2026-08-14, amended 2026-08-21

## Context

The 2026-08-13 full run calls 1977 significant splicing events in `chr10_vs_chr6a`, where edgeR calls 0 genes. Four edits are at or below that: L544P 1670, P363P 1689, A708V 1807, K666R 1816. The rMATS call had three faults:

- No `--cstat` in `rmats.py`: the test null was the default 0.0001, and `|dPSI| >= 0.1` was applied afterwards to the point estimate. A few junction reads give |dPSI| = 0.3 by chance.
- No read support requirement.
- `--novelSS` adds low coverage novel events.

Requiring 10 informative reads (inclusion plus skipping) per replicate keeps 15 to 43 percent of calls: G241ter 6022 to 2580, K700E 3514 to 923, control 1977 to 364. In the control, 226959 of 341395 tested events have the coverage.

|dPSI| percentiles in `chr10_vs_chr6a`, which `cstat` has to exceed:

| min reads | median | 90th | 95th | 99th | 99.9th |
|---|---|---|---|---|---|
| none | 0.022 | 0.251 | 0.467 | 1.000 | 1.000 |
| 10 per replicate | 0.010 | 0.053 | 0.078 | 0.144 | 0.241 |
| 20 per replicate | 0.008 | 0.040 | 0.060 | 0.109 | 0.182 |

0.1 is near the 97th percentile at 10 reads and the 99th at 20.

Calls with post hoc thresholds, all reads, FDR 0.05. They are an upper bound for a `cstat` run:

| min reads | dPSI cut | G241ter | K700E | W658C | L544P | control | K700E over control |
|---|---|---|---|---|---|---|---|
| 10 | 0.10 | 2580 | 923 | 500 | 326 | 364 | 2.5 |
| 10 | 0.15 | 1322 | 470 | 276 | 159 | 219 | 2.1 |
| 10 | 0.20 | 656 | 244 | | | 113 | 2.2 |
| 20 | 0.10 | 1764 | 523 | | | 182 | 2.9 |
| 20 | 0.15 | 770 | 224 | | | 69 | 3.2 |
| 20 | 0.20 | 335 | 115 | 129 | 51 | 20 | 5.8 |
| 20 | 0.25 | 167 | 71 | 73 | 15 | 6 | 11.8 |

## Decision

- `--cstat` from `splicing.rmats.cstat`: 0.1, then 0.05 after the sweep below. Each value reruns the 34 rMATS jobs.
- `splicing.rmats.min_reads_per_replicate` at 20 inclusion plus skipping junction reads in every replicate of both groups. One helper applies it in `collect_rmats.py` and the three reports reading the MATS tables, with no rerun.
- `chr10_vs_chr6a` stays in every run and report, with a target near zero. The rMATS report prints its count beside the edits, and the counts with the control events subtracted.
- The control side of an edit contrast is the six pooled intergenic libraries (ADR 0002, `contrasts.tsv`).
- `rmats_calibration.tsv` counts every combination of FDR, deltaPSI and minimum reads in `splicing.rmats.calibration`.
- `splicing.rmats.cstat_sweep` reruns rMATS per `cstat` value and contrast, collected in `rmats_cstat_calibration.tsv`.
- `splicing_calibration.html` draws both.

## Sweep of 2026-08-14

Events at FDR 0.05 and |dPSI| >= 0.1, summed over the five event classes:

| cstat | min reads | control | K700E | L544P |
|---|---|---|---|---|
| 0.05 | 10 | 7 | 201 | 8 |
| 0.05 | 20 | 1 | 146 | 3 |
| 0.05 | 40 | 0 | 87 | 3 |
| 0.10 | 5 | 7 | 122 | 4 |
| 0.10 | 10 | 1 | 91 | 0 |
| 0.10 | 20 | 0 | 67 | 0 |
| 0.20 | 5 | 1 | 47 | 0 |
| 0.20 | 10 | 0 | 35 | 0 |

- `cstat` goes to 0.05 and the read threshold stays at 20. At equal control counts the read threshold separates more than `cstat`.
- The 3 L544P events at cstat 0.05 remain at 40 reads: small real effects, or a null that the single control contrast misses.
- The post hoc |dPSI| cut has no effect at or below `cstat`.

## Alternatives

- `--paired-stats`: needs equal groups, and each edit is 3 against 6 (ADR 0006). ADR 0008 runs it on the 3 against 3 sub-contrasts.
- One contrast per control: moves the clone to clone difference from the residual into the result.
- No `--novelSS`: removes the unannotated cryptic acceptors.
- LeafCutter: planned cross-check at n = 3. No intron retention, no event classes.

## FDR column

Added 2026-08-21. Every table above selects on the rMATS FDR column and then applies the read threshold, the wrong order (ADR 0008). On the cstat 0.0001 tables, Benjamini-Hochberg over the covered events takes the control from 182 calls to 49 and K700E from 523 to 444. The sweep is repeated over all 17 contrasts, as post steps.

## Consequences

- Reports from before this ADR and from cstat 0.1 are not comparable with later ones: K700E goes from 67 events to about 146 at the same read threshold.
- The coverage rule is in `workflow/report/rmats.R` and `workflow/scripts/rmats_tables.py`, imported by `collect_rmats.py` and `rmats_calibration.py`. `tests/test_rmats_summary.py` asserts the two agree.
- A control contrast still far from zero indicates plate structure inside the control group.
