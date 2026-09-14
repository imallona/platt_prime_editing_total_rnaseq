# ADR 0007: rMATS call calibration

Status: accepted, amended by the sweep section below, and superseded on the numbers by ADR 0008
Date: 2026-08-14, amended 2026-08-21

## Context

The 2026-08-13 full run calls 1977 significant splicing events between the two intergenic controls, `chr10_vs_chr6a`, on libraries where edgeR calls 0 differentially expressed genes. Four edits sit at or below that count: L544P 1670, P363P 1689, A708V 1807, K666R 1816. Every edit is read against the control comparison, so these splicing counts cannot be ranked.

Part of it is real: the two intergenic lines are separately prime edited populations, and the control comparison, three against three with replicate-only variance, has more power than the three against six of every edit. That does not account for 1977 events against 0 genes. Three properties of the rMATS invocation do.

`rmats.py` ran without `--cstat`, so the likelihood ratio test used the default 0.0001, and the `|dPSI| >= 0.1` threshold was applied afterwards to the point estimate in `collect_rmats.py` and the reports. An event with a few junction reads reaches |dPSI| = 0.3 by chance, with an FDR against a null near zero, and passes both. There was no read support requirement, so rMATS reports any event whose counts it can form. `--novelSS` is on, which gives the cryptic acceptors and adds the low coverage novel events the first two properties call significant.

On the existing tables, requiring at least 10 informative reads, inclusion plus skipping, in every replicate of both groups:

| contrast | called | called with coverage | kept |
|---|---|---|---|
| G241ter | 6022 | 2580 | 43 percent |
| K700E | 3514 | 923 | 26 percent |
| K666R | 1816 | 323 | 18 percent |
| L544P | 1670 | 326 | 20 percent |
| P363P | 1689 | 247 | 15 percent |
| chr10_vs_chr6a | 1977 | 364 | 18 percent |

The filter removes more from the weak contrasts: G241ter goes from 3.0 to 7.1 times the control count and K700E from 1.8 to 2.5. In the control contrast 226959 of 341395 tested events carry the coverage, so two thirds of the tests remain and four fifths of the calls go.

`cstat` is the null the test uses, and it has to exceed the |dPSI| two identical populations produce. In `chr10_vs_chr6a`:

| min reads | median | 90th | 95th | 99th | 99.9th |
|---|---|---|---|---|---|
| none | 0.022 | 0.251 | 0.467 | 1.000 | 1.000 |
| 10 per replicate | 0.010 | 0.053 | 0.078 | 0.144 | 0.241 |
| 20 per replicate | 0.008 | 0.040 | 0.060 | 0.109 | 0.182 |

With no read threshold the null reaches the largest effect possible. With 10 reads, 0.1 sits near the 97th percentile of the null; with 20, near the 99th.

The threshold grid, all reads, FDR 0.05:

| min reads | dPSI cut | G241ter | K700E | W658C | L544P | control | K700E over control |
|---|---|---|---|---|---|---|---|
| 10 | 0.10 | 2580 | 923 | 500 | 326 | 364 | 2.5 |
| 10 | 0.15 | 1322 | 470 | 276 | 159 | 219 | 2.1 |
| 10 | 0.20 | 656 | 244 | | | 113 | 2.2 |
| 20 | 0.10 | 1764 | 523 | | | 182 | 2.9 |
| 20 | 0.15 | 770 | 224 | | | 69 | 3.2 |
| 20 | 0.20 | 335 | 115 | 129 | 51 | 20 | 5.8 |
| 20 | 0.25 | 167 | 71 | 73 | 15 | 6 | 11.8 |

The read threshold separates more than the effect size threshold. At the same deltaPSI, 10 reads leaves 364 control calls and 20 leaves 182. A post hoc cut differs from `cstat`, which also sets what the FDR is computed against, so these counts are an upper bound for a `cstat` run.

## Decision

Three changes, in the order they act.

`--cstat` on the rMATS call, from `splicing.rmats.cstat`, at 0.1 and then 0.05 after the sweep below, so the null becomes |dPSI| above that value. Each value reruns the 34 rMATS jobs.

A read support requirement, `splicing.rmats.min_reads_per_replicate`, at 20: an event counts only where every replicate of both groups has at least that many inclusion plus skipping junction reads. It is applied in `collect_rmats.py` and the three reports that read the MATS tables, through one shared helper, with no rerun.

Calibration against the null. `chr10_vs_chr6a` stays in every run and report, with a target near zero; an edit is read above the control count. The rMATS report prints the control count beside the edits and repeats the counts with the control events subtracted. The control side is the six pooled intergenic libraries, as in ADR 0002 and `contrasts.tsv`, which puts the between-clone variance into the comparison.

Two pieces of automation. `rmats_calibration.tsv` counts every combination of FDR, deltaPSI and minimum reads in `splicing.rmats.calibration` over existing rMATS tables, so the grid above recomputes when the data changes. `splicing.rmats.cstat_sweep` reruns rMATS at several `cstat` values, one job per value and contrast, and `rmats_cstat_calibration.tsv` collects them; the list includes 0.0001, the rMATS default. `splicing_calibration.html` draws both.

## Sweep of 2026-08-14

The run swept `cstat` over `chr10_vs_chr6a`, K700E and L544P. Events called at FDR 0.05 and |dPSI| >= 0.1, summed over the five event classes:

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

At equal control counts the read threshold separates more than the test's null: at one control call, cstat 0.05 with 20 reads calls 146 K700E events against 91 for cstat 0.1 with 10 reads; at zero, 87 against 67. `cstat` is lowered to 0.05 and the read threshold stays at 20. With a `cstat` set, 10 reads leaves 7 control calls, not 364.

L544P calls 3 events at cstat 0.05 and none at 0.1, and the 3 remain at 40 reads: small real effects or a null the single control contrast misses.

The post hoc |dPSI| cut has no effect at or below `cstat`. At cstat 0.1 the control contrast called 7 events at every cut from 0.05 to 0.25, and K700E 67 at 0.05, 0.1 and 0.15. At cstat 0.05 the 0.1 cut filters again.

## Alternatives

`--paired-stats` needs equal group sizes, and each edit is 3 against 6 with pooled controls; ADR 0006 has the reason and ADR 0008 runs it on the 3 against 3 sub-contrasts as a diagnostic. One contrast per control would allow it and would move the clone to clone difference from the residual into the result. Dropping `--novelSS` removes the noise and the unannotated cryptic acceptors with it. LeafCutter models replicate overdispersion better at n = 3 and is the planned cross-check; it reports no intron retention and no event classes.

## FDR column

Added 2026-08-21. Every table above selects on the rMATS FDR column and then applies the read threshold, the wrong order (ADR 0008). On the cstat 0.0001 tables, recomputing Benjamini-Hochberg over the covered events takes the control contrast from 182 calls to 49 and K700E from 523 to 444. The cstat and read threshold were chosen against an inflated control count, the correction removes much of what cstat 0.05 removed, and the sweep is repeated. It covers all 17 contrasts, since a value needs a post step and no re-read of nine BAMs.

## Consequences

- Counts drop in every contrast, most where coverage was lowest. Reports rendered before this ADR are not comparable with later ones, and the move from cstat 0.1 to 0.05 breaks comparability again: K700E goes from 67 events to about 146 at the same read threshold.
- `splicing.rmats.cstat` changes the rMATS command line and reruns all 34 rMATS jobs. `min_reads_per_replicate` does not.
- The coverage rule lives in `workflow/report/rmats.R` and `workflow/scripts/rmats_tables.py`, which `collect_rmats.py` and `rmats_calibration.py` import. `tests/test_rmats_summary.py` asserts the two agree.
- A control contrast still far from zero after both changes points at the plate structure inside the control group.
