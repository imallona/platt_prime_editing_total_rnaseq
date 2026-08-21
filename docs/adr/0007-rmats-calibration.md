# ADR 0007: Calibrating the rMATS calls

Status: accepted, amended by the sweep section below, and superseded on the numbers by ADR 0008
Date: 2026-08-14, amended 2026-08-21

## Context

The 2026-08-13 full run calls 1977 significant splicing events between the two intergenic controls, `chr10_vs_chr6a`, on the same libraries where edgeR calls 0 differentially expressed genes. Four edits sit at or below that count: L544P 1670, P363P 1689, A708V 1807, K666R 1816. A comparison that should be empty is not, and it is the yardstick every edit is read against, so the splicing counts as they stand cannot be ranked.

The control comparison is not zero for two reasons, and only the second is a fault. The two intergenic lines are separately prime edited HAP1 populations, so clone to clone differences in splicing are real. And it is the better powered comparison of the two: three libraries against three with replicate-only variance, while every edit is three against the six pooled controls whose variance already carries the clone difference. Neither of those explains 1977 events against 0 genes.

Three properties of the rMATS invocation do.

`rmats.py` was called without `--cstat`, so the likelihood ratio test uses the default 0.0001: the null hypothesis is that |dPSI| exceeds 0.0001, which is a test for any difference at all. The `|dPSI| >= 0.1` threshold is then applied afterwards, to the point estimate, in `collect_rmats.py` and in the reports. Those are not the same operation. An event with a handful of junction reads reaches |dPSI| = 0.3 by chance, and its FDR is computed against a null of approximately zero, so it passes both.

There is no read support requirement. rMATS reports an event whenever it can form the counts, including events carrying one or two reads in a library, whose PSI is an estimate on almost nothing.

`--novelSS` is on, which is what lets the run see the cryptic acceptors this project is about, and it adds exactly the class of low coverage novel events the first two properties then call significant.

Measured on the existing tables, requiring at least 10 informative reads, inclusion plus skipping, in every replicate of both groups:

| contrast | called | called with coverage | kept |
|---|---|---|---|
| G241ter | 6022 | 2580 | 43 percent |
| K700E | 3514 | 923 | 26 percent |
| K666R | 1816 | 323 | 18 percent |
| L544P | 1670 | 326 | 20 percent |
| P363P | 1689 | 247 | 15 percent |
| chr10_vs_chr6a | 1977 | 364 | 18 percent |

The filter removes more from the weak contrasts than from the strong ones, which is what a coverage artefact looks like. Separation from the null improves: G241ter goes from 3.0 to 7.1 times the control count, K700E from 1.8 to 2.5. In the control contrast 226959 of 341395 tested events carry the coverage, so two thirds of the tests survive and four fifths of the calls do not.

The same tables also say where `--cstat` should sit, without a rerun. `cstat` is the null the test uses, so the |dPSI| two identical populations produce is the quantity it has to exceed. In `chr10_vs_chr6a`:

| min reads | median | 90th | 95th | 99th | 99.9th |
|---|---|---|---|---|---|
| none | 0.022 | 0.251 | 0.467 | 1.000 | 1.000 |
| 10 per replicate | 0.010 | 0.053 | 0.078 | 0.144 | 0.241 |
| 20 per replicate | 0.008 | 0.040 | 0.060 | 0.109 | 0.182 |

With no read threshold the null reaches the largest effect the measure allows. With 10 reads required, 0.1 sits at about the 97th percentile of the null; with 20 it sits at the 99th.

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

The read threshold gives more separation than the effect size threshold does, and 10 is not enough: it leaves 364 control calls where 20 leaves 182 at the same deltaPSI. Raising the post hoc cut is not the same as raising `cstat`, since `cstat` also fixes what the FDR is computed against, so these counts are an upper bound on what a `cstat` run will call.

## Decision

Three changes, in the order they act.

`--cstat` on the rMATS call, from `splicing.rmats.cstat`, at 0.1 and then at 0.05 after the sweep below. The test's null becomes |dPSI| greater than that value rather than approximately zero. This is the intended way to ask rMATS for an effect size, and each value needs a rerun of the 34 rMATS jobs.

A read support requirement, `splicing.rmats.min_reads_per_replicate`, at 20. An event counts only where every replicate of both groups carries at least that many informative reads, inclusion plus skipping junction counts. It is applied in `collect_rmats.py` and in the three reports that read the MATS tables, through one shared helper so the rule cannot drift between them, and it needs no rerun.

Calibration against the null. `chr10_vs_chr6a` stays in every run and every report, and the two settings above are read against it: the target is a control comparison near zero, and an edit is only interesting above whatever the control comparison reaches. The rMATS report prints the control count beside the edited ones and repeats the counts with the control events subtracted.

The control side stays the six pooled intergenic libraries, three chr10 and three chr6a, as ADR 0002 sets out and as `contrasts.tsv` records. That pooling is what puts the between-clone variance into the comparison, and it is the same control set edgeR uses.

Two pieces of automation.

`rmats_calibration.tsv` counts every combination of FDR, deltaPSI and minimum reads in `splicing.rmats.calibration` over the tables rMATS has already written. It needs no rerun, so the grid above can be recomputed whenever the data changes.

`splicing.rmats.cstat_sweep` reruns rMATS at several `cstat` values over the control contrast and two edits, one job per value and contrast against the 34 a full rerun costs, and `rmats_cstat_calibration.tsv` collects them. It stays on: the sweep is what moved `cstat` from 0.1 to 0.05. The list carries 0.0001, the rMATS default, so the setting a run that never passes `--cstat` would use is measured on the same libraries as the rest.

`splicing_calibration.html` draws both: the calls between the two controls, each edit's separation from that, the counts at the configured thresholds, and the sweep.

## The sweep, 2026-08-14

The run of 2026-08-14 applied the decision above and swept `cstat` over `chr10_vs_chr6a`, K700E and L544P. Events called at FDR 0.05 and |dPSI| >= 0.1, summed over the five event classes:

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

Read across rows with the same control count, the read threshold separates better than the test's own null. At one control call, cstat 0.05 with 20 reads calls 146 K700E events against 91 for cstat 0.1 with 10 reads. At no control call, 87 against 67. The same ordering holds at 7 control calls. `cstat` is therefore lowered to 0.05 and the read threshold stays at 20, which reverses the read threshold argument in the Context section: that argument was measured before any `cstat` was set, and with a `cstat` in place 10 reads no longer leaves 364 control calls but 7.

L544P is the cost. It calls 3 events at cstat 0.05 where cstat 0.1 calls none, and those 3 survive the 40 read threshold, so they are either small real effects in a missense edit or a null the single control contrast does not capture. The synonymous P363P and the three edits with no calls are the other contrasts to read this against once the full rerun is in.

The post hoc |dPSI| cut is inert at or below `cstat`, since the test already rejects against that quantity. At cstat 0.1 the control contrast called 7 events at every cut from 0.05 to 0.25, and K700E 67 at 0.05, 0.1 and 0.15. At cstat 0.05 the 0.1 cut is stricter than the test's null and does filter again.

## Alternatives

**Post hoc |dPSI| filtering alone.** What the run does now. It filters the estimate rather than testing against it, and the table above counts what it leaves.

**`--paired-stats`.** The replicates are paired, r1 of every condition on one plate and so on, and edgeR carries that as `+ replicate` in the design. rMATS accepts the paired model only when the two groups are the same size, and pooling the controls makes every edit contrast 3 against 6. ADR 0006 records this and the reason the flag is not wired. ADR 0008 keeps it out of the primary test for the same reason and puts it on the 3 against 3 sub-contrasts as a diagnostic.

**One contrast per control, 3 against 3, paired.** This would allow `--paired-stats`, and it throws away what the pooled control is for: an edit would be tested against one clone at a time, so the clone to clone difference would move from the residual into the result.

**Dropping `--novelSS`.** It would remove much of the same noise, and with it the unannotated cryptic acceptors that are the point of the experiment. The junction level scan in `alignment_qc.html` covers those separately, but rMATS is where their event class and effect size come from.

**LeafCutter as the primary caller.** Its Dirichlet-multinomial models replicate overdispersion better than a likelihood ratio at n = 3. It remains the planned cross-check rather than a replacement, since it reports no intron retention and no event classes.

## The numbers here were read off the wrong FDR

Added 2026-08-21. Every table above counts events by selecting on the FDR column rMATS writes and then applying the read threshold. Those two operations are in the wrong order, and ADR 0008 sets out why and what changes. The direction is not small: on the cstat 0.0001 tables the control against control contrast falls from 182 calls to 49 when Benjamini-Hochberg is recomputed over the events that pass the coverage filter, while K700E falls from 523 to 444, so the control goes from 35 percent of K700E to 11 percent.

Two things follow. The cstat and read threshold chosen above were chosen against a control count that was inflated, and the sweep has to be repeated on top of the corrected FDR before the values in `config/config.yaml` are settled. And the correction removes much of what cstat 0.05 was hired to remove, so the optimum may move toward a looser cstat.

The sweep now covers all 17 contrasts rather than three. Since ADR 0008 split the prep step out, a sweep value costs a post step rather than a re-read of nine BAMs, which is what makes the wider sweep affordable.

`psi_floor` enters the grid at the same time. It is off by default; ADR 0008 has the measurement.

## Consequences

- Counts drop across every contrast, and the drop is largest where the evidence was thinnest. Numbers in reports rendered before this ADR are not comparable with numbers after it, and the move from cstat 0.1 to 0.05 breaks comparability again: K700E goes from 67 events to about 146 at the same read threshold.
- `splicing.rmats.cstat` changes the rMATS command line, so Snakemake reruns all 34 rMATS jobs. `min_reads_per_replicate` does not.
- The coverage rule lives in `workflow/report/rmats.R` and, on the Python side, in `workflow/scripts/rmats_tables.py`, which `collect_rmats.py` and `rmats_calibration.py` both import. `tests/test_rmats_summary.py` asserts the Python and R sides agree; a change to one without the other is a defect. The two disagreed by 26 events out of 91603 on one real table before the group mean was rounded, because a mean of exactly 0.05 comes out below the floor from a running sum and on it from R's two-pass mean.
- If the control contrast stays far from zero after both changes, the next thing to look at is the plate structure inside the control group rather than the thresholds.
