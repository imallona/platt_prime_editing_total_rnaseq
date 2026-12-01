# ADR 0053: medians for the A3SS fraction inside and outside HEAT 4-7

Status: accepted
Date: 2026-12-01

## Context

The Results sentence beside figure 3g quoted group means ("mean 40%" inside HEAT 4-7 against "mean 20%" outside) and a Wilcoxon rank-sum p value of 0.019. The means came from an earlier run on Euler and were never recomputed, and a rank-sum test compares ranks, so a mean beside it describes a different quantity than the test.

The value tested is one fraction per edit, its A3SS calls over all its calls, as `panel_hd_a3ss_share` of `workflow/report/heat_severity_panels.R` draws it. Nonsense and synonymous edits are excluded: G241ter truncates the protein rather than acting at one residue, and the synonymous edits call too few events for a fraction to mean anything. The region is residues 606 to 758, the Cretu repeats H4 to H7 of ADR 0051.

Recomputed from `results/reports/edit_features.tsv` of the current run by `workflow/scripts/a3ss_share_query.R`:

| Group | n | Mean | Median | IQR | Range | Pooled over events |
|---|---|---|---|---|---|---|
| HEAT 4-7 | 8 | 39.9 | 40.5 | 39.3 to 42.8 | 16.7 to 56.9 | 39.9 |
| Outside HEAT 4-7 | 5 | 21.4 | 21.7 | 18.2 to 29.5 | 6.8 to 30.6 | 18.6 |

Wilcoxon rank-sum W = 36, p = 0.0186, exact (no ties). Hodges-Lehmann shift 18.8 points, 95% CI 9.1 to 32.8.

Per edit, inside: R739G 56.9, N626D 43.8, L747W 42.5, W658C 41.3, K666R 39.7, K741E 39.7, K700E 38.3, A708V 16.7. Outside: L544P 30.6, A1190E 29.5, G915R 21.7, A1076V 18.2, T358A 6.9.

The earlier means hold to one digit inside the region and round the outside group down by one point.

## Decision

The text reports medians with the group sizes, next to the Wilcoxon p value: median 41% of DSEs as A3SS for the eight edits inside HEAT 4-7 against 22% for the five outside, p = 0.019. The figure 3g caption keeps `hd_group_text`, which prints the test, both group sizes and the p value.

Means are not reported for this comparison. Fractions pooled over the events of a group are not reported either: K700E calls 947 of the 2,488 events inside the region, so a pooled fraction is close to a statement about K700E.

## Consequences

The spread is now visible in the sentence through the two group sizes and in the panel through the boxplots. A708V sits inside the region at 16.7%, below every edit outside it except T358A, and the test stays significant with it in.

`workflow/scripts/a3ss_share_query.R` recomputes the table from a results tree and is the record of how the numbers were obtained.
