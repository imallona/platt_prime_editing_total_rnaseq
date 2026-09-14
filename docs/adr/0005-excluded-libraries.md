# ADR 0005: Low yield library exclusion

Status: accepted
Date: 2026-08-13

## Context

`d6_C2_r3`, replicate 3 of the I641I synonymous control, yielded 49.8 million PF clusters against a median of 113.6 million and was flagged by the facility at library prep. In the 54 library run its read depth at the I641I edit site is 2 reads; the next lowest library has 241 at its own site.

## Decision

Libraries carrying a `qc_flag` are dropped from `SAMPLES` in `workflow/rules/common.smk`, behind `exclude_qc_flagged`, true by default.

The exclusion is applied where the sample list is built, so splicing, expression and QC use the same libraries. Excluding in one analysis and not another would make the readouts disagree for a technical reason the integration report cannot detect.

`alignment_qc.html` receives the excluded ids as a parameter and still draws all 54, with the excluded one marked.

A condition left with one library has no within-group variance, so `common.smk` raises an error instead of reporting a fold change without one.

## Consequences

- I641I keeps two replicates. Its contrasts have less power, and an absence of signal in this control is weak evidence.
- Each plate still spans 17 or 18 conditions, so `replicate` is not confounded with any condition. The design is no longer a complete block, which loses one residual degree of freedom.
- `--config exclude_qc_flagged=false` changes contrast membership for I641I, so rMATS reruns for its contrasts and the aggregating rules follow. No other library is affected.
