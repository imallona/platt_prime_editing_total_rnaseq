# ADR 0017: UV and CLL comparison and its null

Status: accepted
Date: 2026-08-26

## Context

The report was called `literature_comparison.html`, and its axes read `wild type` or `SF3B1 mutant` with no cohort on them. The overlap with the cohorts' acceptors was a count in a table, and a count of shared sites is not readable alone: cryptic acceptors are not spread evenly over the genome, and two lists of 3 prime splice sites share some whatever the biology.

## Decision

Rename the report `uv_cll_comparison`. The cohorts are UV and CLL throughout, named on every axis, legend and title. Genotypes are the protein change on the gene with the cohort beside them, `SF3B1(WT), UV` and `SF3B1(R625H), UV`; the bare word mutant appears only where the 14 R625 and 2 K666 tumours are pooled, written `SF3B1(mutant), UV`.

Give the overlap a null. `acceptor_overlap.py` shifts each acceptor by its own random offset of 200 to 20000 bases within its contig and recounts, 2000 times, which keeps the number of sites and their chromosome distribution. The empirical p adds one to both sides, so a finite number of draws cannot report zero.

Add the tests the tables implied: a one sided signed rank test over the UV pairs, for whether upstream acceptor usage is higher in the mutant tumours, and a Mann-Whitney between the pairs this project also gains and the rest, with the Hodges-Lehmann shift and its interval. Every table that carried a result now has a figure beside it.

## Consequences

On the 2026-08-25 tables, 128 of the 154 acceptors this project gains are also upstream acceptors of a UV competing pair, against a shifted null of 0.01 sites, and the pairs whose acceptor is gained in HAP1 move about 0.28 more in the mutant tumours than the rest.

None of the 33 CLL acceptors is a base this project gains. Superseded by ADR 0023: that count intersected the far acceptor of each CLL pair. Matching the near acceptor gives 4 of 17.

The shifted null asks whether the shared acceptors are more than two lists of splice sites would share by position, not more than two lists of expressed 3 prime splice sites would. The stricter question needs a matched set of tested acceptors from both pipelines; ADR 0023 finds it for CLL in the paper's isoform models, and it is still missing for UV.

The pairs compared in the Mann-Whitney are not independent of the edits that selected them, so it describes two distributions.
