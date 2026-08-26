# ADR 0017: the UV and CLL comparison, its naming and its null

Status: accepted
Date: 2026-08-26

## Context

The report comparing this project against the two published cohorts was called `literature_comparison.html`. Every plot in it carried an axis reading `wild type` or `SF3B1 mutant` with no cohort on it, and the reader had to hold in mind which figure was uveal melanoma and which was CLL. One section was headed with a question.

The overlap between the acceptors this project gains and the ones the cohorts report was a count in a table. A count of shared sites is not readable on its own: cryptic acceptors are not spread evenly over the genome, so two lists of 3 prime splice sites share some sites whatever the biology.

## Decision

Rename the report `uv_cll_comparison`. The cohorts are UV and CLL throughout, named on every axis, legend and title.

Write genotypes as the protein change on the gene with the cohort beside them: `SF3B1(WT), UV` and `SF3B1(R625H), UV`. The bare word mutant appears only where the 14 R625 and 2 K666 tumours are pooled, and it is written `SF3B1(mutant), UV` there.

Give the overlap a null. `acceptor_overlap.py` shifts every one of this project's acceptors by an independent random offset between 200 and 20000 bases within its own contig and recounts, 2000 times. That keeps the number of sites, their chromosome distribution and their spacing, and destroys only the correspondence with the published site. The empirical p adds one to both sides, so a finite number of draws cannot report zero.

Add the tests the tables implied. A one sided signed rank test over the UV pairs, for whether upstream acceptor usage is higher in the mutant tumours. A Mann-Whitney between the pairs whose acceptor this project also gains and the rest, with the Hodges-Lehmann shift and its interval, which asks whether the shared acceptors are the ones that move rather than the ones both pipelines could see.

Every table that carried a result now has a figure beside it.

## Consequences

On the 2026-08-25 tables, 128 of the 154 acceptors this project gains are also upstream acceptors of a UV competing pair, against a shifted null of 0.01 sites, and the pairs whose acceptor is gained in HAP1 move about 0.28 more in the mutant tumours than the rest.

None of the 33 CLL acceptors is a base this project gains. With that few events, in a different tissue, an empty intersection is what two unrelated lists of that size give. The null puts a number on that rather than leaving it assumed.

The shifted null asks whether the shared acceptors are more than two lists of splice sites would share by position. It does not ask whether they are more than two lists of expressed 3 prime splice sites would share. That is the stricter question and it needs a matched set of tested acceptors from both pipelines, which the published files do not carry.

The pairs compared in the Mann-Whitney are not independent of the edits that selected them, so it describes two distributions rather than testing a pre-registered hypothesis.
