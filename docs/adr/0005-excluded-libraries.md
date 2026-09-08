# ADR 0005: Excluding the low yield library

Status: accepted
Date: 2026-08-13

## Context

`d6_C2_r3`, replicate 3 of the I641I synonymous control, yielded 49.8 million PF clusters against a median of 113.6 million and was flagged by the facility at library prep. The 54 library run supplied the missing evidence: its read depth at the I641I edit site is 2 reads, where the next lowest library at its own site has 241.

## Decision

Libraries carrying a `qc_flag` are dropped from `SAMPLES` in `workflow/rules/common.smk`, behind `exclude_qc_flagged`, true by default.

The exclusion happens where the sample list is built rather than in each analysis, so splicing, expression and QC rest on the same libraries. Excluding in one place and not another would make the two readouts disagree for a reason that has nothing to do with biology, which is the failure the integration report is least able to detect.

`alignment_qc.html` is the exception. It receives the excluded ids as a parameter and still draws all 54, marked, because a QC report that hides the library it flagged is not useful.

A condition left with one library has no within-group variance, so `common.smk` raises rather than letting a contrast report a fold change with no error attached.

## Consequences

- I641I keeps two replicates. Its contrasts are less powered than the rest, and it is a control, so an absence of signal there is weaker evidence than it looks.
- The replicate blocking survives: each plate still spans 17 or 18 conditions, so `replicate` is not confounded with any condition. The design is no longer a complete block, which costs one residual degree of freedom.
- Turning the flag off with `--config exclude_qc_flagged=false` changes contrast membership for I641I, so rMATS reruns for its contrasts and the aggregating rules follow. Every other library is untouched.
