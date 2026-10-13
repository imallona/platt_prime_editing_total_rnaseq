# ADR 0017: UV and CLL comparison and its null

Status: accepted
Date: 2026-08-26

## Context

The report was `literature_comparison.html`, with axes reading `wild type` or `SF3B1 mutant` and no cohort. The overlap with the cohorts' acceptors was a count with no null: two lists of 3 prime splice sites share some by position.

## Decision

- The report is renamed `uv_cll_comparison`. Cohorts are UV and CLL on every axis, legend and title.
- Genotypes are written `SF3B1(WT), UV` and `SF3B1(R625H), UV`. `SF3B1(mutant), UV` is used only where the 14 R625 and 2 K666 tumours are pooled.
- `acceptor_overlap.py` shifts each acceptor by its own random offset of 200 to 20000 bases within its contig and recounts, 2000 times. The empirical p adds one to both sides.
- A one sided signed rank test over the UV pairs: upstream acceptor usage higher in the mutant tumours.
- A Mann-Whitney between the pairs this project also gains and the rest, with the Hodges-Lehmann shift and its interval.
- Every result table has a figure beside it.

## Consequences

- 2026-08-25 tables: 128 of the 154 acceptors gained here are upstream acceptors of a UV competing pair, against a shifted null of 0.01 sites. Pairs gained in HAP1 move about 0.28 more in the mutant tumours than the rest.
- None of the 33 CLL acceptors is a base this project gains. Superseded by ADR 0023: that count intersected the far acceptor of each CLL pair, and the near acceptor gives 4 of 17.
- The shifted null is positional. A null of expressed 3 prime splice sites needs a matched set of tested acceptors from both pipelines. ADR 0023 finds it for CLL in the paper's isoform models; it is missing for UV.
- The Mann-Whitney pairs are not independent of the edits that selected them.
