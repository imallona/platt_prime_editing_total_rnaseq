# ADR 0009: rMATS thresholds from the full sweep

Status: proposed
Date: 2026-08-25

## Context

ADR 0007 chose cstat and the read threshold from three contrasts, against the rMATS FDR column, which ADR 0008 replaced. The sweep was rerun on 2026-08-22 over all 17 contrasts and six cstat values (`rmats_cstat_calibration.tsv`, 25500 rows).

## Decision

- Thresholds are chosen from A3SS alone. MXE and SE make up most of the all-class total.
- cstat below 0.02 is rejected.
- `|dPSI| 0.1` stays: Uguen 2026 and most SF3B1 rMATS studies report at FDR 0.05 and `|dPSI| 0.1`.

A3SS at dPSI 0.1 and PSI filter 0.05, K700E calls / control against control calls:

```
reads    cstat 0.01     cstat 0.02     cstat 0.05     cstat 0.1
   40     482 /   8      418 /   7      278 /   0      142 /  0
   20     774 /  36      606 /  11      363 /   0      185 /  0
   10    1167 / 174      885 /  61      480 /   1      242 /  0
    5    1674 / 417     1259 / 179      687 /  20      353 /  5
```

At 20 reads, moving `|dPSI|` from 0.05 to 0.1 removes 0 percent of A3SS calls at cstat 0.1, 5 at 0.05, 28 at 0.02, 39 at 0.01 and 52 at the rMATS default. That cut is on a point estimate, with no error control. cstat 0.01 tests against a 1 percent splicing difference, below the resolution of this coverage: at 20 reads it adds 168 calls over 0.02 and takes the empirical false rate from 1.8 to 4.7 percent.

## Open

- cstat 0.05, as configured: 363 A3SS calls, 0 in the control.
- cstat 0.02: 606 calls, 11 in the control. Needs the 17 production contrasts rerun as post jobs.

## Consequences

- The A3SS count is reported first, the all-class total second.
- The empirical false rate is overstated: `chr10_vs_chr6a` is 3 against 3 with replicate-only variance, and the edits are 3 against 6.
- `results/` on the laptop is a partial copy of the cluster tree and goes stale without warning.
