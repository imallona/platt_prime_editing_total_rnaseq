# ADR 0009: rMATS thresholds from the full sweep

Status: proposed
Date: 2026-08-25

## Context

ADR 0007 chose cstat and a read threshold from a sweep over three contrasts, against the rMATS FDR column. ADR 0008 replaced that column with an FDR recomputed after the coverage and PSI filters. The sweep was rerun over all 17 contrasts and six cstat values on 2026-08-22: `rmats_cstat_calibration.tsv` holds 25500 rows, 6 cstat values by 5 dPSI cutoffs by 5 read thresholds by 2 PSI floors by 5 event classes by 17 contrasts.

## Decision

Thresholds are read off A3SS alone. cstat below 0.02 is rejected.

MXE and SE make up most of the all-class total, so it differs from A3SS. On A3SS at dPSI 0.1 and PSI floor 0.05, K700E calls / control against control calls:

```
reads    cstat 0.01     cstat 0.02     cstat 0.05     cstat 0.1
   40     482 /   8      418 /   7      278 /   0      142 /  0
   20     774 /  36      606 /  11      363 /   0      185 /  0
   10    1167 / 174      885 /  61      480 /   1      242 /  0
    5    1674 / 417     1259 / 179      687 /  20      353 /  5
```

cstat is the null of the rMATS likelihood ratio test, an effect size threshold inside the test, so it and the `|dPSI|` filter act on the same quantity. At 20 reads, moving `|dPSI|` from 0.05 to 0.1 removes 0 percent of A3SS calls at cstat 0.1, 5 percent at 0.05, 28 at 0.02, 39 at 0.01 and 52 at the rMATS default. Below cstat 0.05 a growing share of the threshold is a cut on a point estimate, with no error control, and the control count rises with it. cstat 0.01 tests against a 1 percent splicing difference, below what this coverage resolves; at 20 reads it adds 168 calls over 0.02 and takes the empirical false rate from 1.8 to 4.7 percent.

`|dPSI| 0.1` stays for comparability: Uguen 2026 and most SF3B1 rMATS studies report at FDR 0.05 and `|dPSI| 0.1`.

## Open

cstat 0.05 as configured gives 363 A3SS calls, 0 in the control, and a dPSI filter that removes 5 percent. cstat 0.02 gives 606, 11 in the control, with 28 percent resting on the point estimate filter. The second needs the 17 production contrasts rerun as post jobs, with no BAM read again.

## Consequences

The A3SS count is the headline and the all-class total secondary, since they disagree on the best setting.

The empirical false rate is measured against `chr10_vs_chr6a`, whose true answer is zero. That comparison is 3 against 3 with replicate-only variance, against 3 against 6 for the edits, so it overstates the rate.

`results/` on the laptop is a partial copy of the cluster tree and goes stale without warning; refresh it before reading numbers off it.
