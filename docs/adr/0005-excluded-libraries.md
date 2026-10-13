# ADR 0005: Low yield library exclusion

Status: accepted
Date: 2026-08-13

## Context

`d6_C2_r3`, replicate 3 of the I641I synonymous control, yielded 49.8 million PF clusters against a median of 113.6 million and was flagged by the facility. In the 54 library run it has 2 reads at the I641I edit site; the next lowest library has 241 at its own site.

## Decision

- Libraries with a `qc_flag` are dropped from `SAMPLES` in `workflow/rules/common.smk` when `exclude_qc_flagged` is true (default), so every analysis uses the same libraries.
- `alignment_qc.html` still draws all 54 and marks the excluded ids.
- `common.smk` raises an error for a condition left with one library.

## Consequences

- I641I keeps two replicates. No signal in this control is weak evidence.
- Each plate has 17 or 18 conditions, so `replicate` is not confounded with condition. The incomplete block loses one residual degree of freedom.
- `--config exclude_qc_flagged=false` reruns rMATS for the I641I contrasts only.
