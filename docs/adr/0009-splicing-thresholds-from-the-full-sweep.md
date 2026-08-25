# ADR 0009: rMATS thresholds read off the full sweep

Status: proposed
Date: 2026-08-25

## Context

ADR 0007 chose cstat and a read threshold from a sweep over three contrasts, computed against the FDR column rMATS writes. ADR 0008 replaced that column with an FDR recomputed after the coverage and PSI filters, which invalidated the choice.

The sweep was rerun over all 17 contrasts and all six cstat values on 2026-08-22, after the corrected filters landed in `event_stats.tsv` the same day. `rmats_cstat_calibration.tsv` holds 25500 rows: 6 cstat values by 5 dPSI cutoffs by 5 read thresholds by 2 PSI floors by 5 event classes by 17 contrasts. The local copy under `results/` was 8 days older and was read as current for part of a day, which is what made the first reading of it wrong.

## Decision

Read the thresholds off A3SS alone rather than off the all-class total, and reject cstat below 0.02.

The all-class total is dominated by MXE and SE and gives a different answer from the class the experiment is about. On A3SS at dPSI 0.1 and PSI floor 0.05, K700E calls against control against control calls:

```
reads    cstat 0.01     cstat 0.02     cstat 0.05     cstat 0.1
   40     482 /   8      418 /   7      278 /   0      142 /  0
   20     774 /  36      606 /  11      363 /   0      185 /  0
   10    1167 / 174      885 /  61      480 /   1      242 /  0
    5    1674 / 417     1259 / 179      687 /  20      353 /  5
```

cstat is the null the rMATS likelihood ratio test uses, so it is an effect size threshold inside the test rather than a p value cutoff. It and the `|dPSI|` filter are the same control applied twice, and the split between them is measurable: moving `|dPSI|` from 0.05 to 0.1 at 20 reads removes 0 percent of the A3SS calls at cstat 0.1, 5 percent at 0.05, 28 percent at 0.02, 39 percent at 0.01 and 52 percent at the rMATS default. Below cstat 0.05 an increasing share of the reported threshold is enforced by a cut on a point estimate, which carries no error control, and the control count rises in step.

cstat 0.01 tests against a 1 percent splicing difference, which is below what this coverage resolves and below any threshold this project reports at. At 20 reads it buys 168 calls over 0.02 by taking the empirical false rate from 1.8 to 4.7 percent.

`|dPSI| 0.1` stays for comparability. Uguen 2026 and most of the SF3B1 rMATS literature report at FDR 0.05 and `|dPSI| 0.1`, and a count produced under a different cutoff is not the one a reader will compare against.

## Open

The choice between cstat 0.05 as configured, giving 363 A3SS calls with 0 in the control and a dPSI filter that removes 5 percent, and cstat 0.02, giving 606 with 11 in the control and 28 percent of them resting on the point estimate filter. The second needs the 17 production contrasts rerun as post jobs; the prep output is on scratch and no BAM is read again.

## Consequences

The A3SS count becomes the headline and the all-class total the secondary, because the two disagree about which setting is best.

The empirical false rate is measured against `chr10_vs_chr6a`, whose true answer is zero. That comparison is 3 against 3 with replicate-only variance against 3 against 6 for the edits, so it overstates rather than understates.

`results/` on the laptop is a partial copy of Euler scratch and goes stale silently. Refresh it before reading any number off it.
