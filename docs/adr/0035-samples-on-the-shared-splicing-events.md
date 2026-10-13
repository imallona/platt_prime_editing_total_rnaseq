# ADR 0035: samples on the shared splicing events

Status: accepted
Date: 2026-09-08

## Context

ADR 0034 compares coordinate sets per mutation group, and a group of one or two carriers yields noise. The question is per sample: which edit a tumour with an SF3B1 mutation resembles. Two obstacles: PSI levels differ between callers, and a HAP1 clone edited in every cell shifts an event several times more than a heterozygous tumour of variable purity, so a Euclidean distance measures magnitude.

## Decision

- `spladder_catalogue.py` writes every SplAdder event of four classes (alternative acceptor, alternative donor, exon skipping, intron retention) as six boundaries for the liftover.
- `sample_embedding.py` matches them to the rMATS events on exact splice site coordinates.
- Measured conventions: SplAdder segment boundaries equal rMATS's 0-based starts and 1-based ends on both strands for all four classes; the uveal minus strand acceptors are one base below and are shifted; the CLL sites are at offset zero. Each is re-measured at run time against the tested rMATS events, per strand. The script stops unless the exact offset exceeds the offsets one base either side.
- Class universe: events called by any edit, minus the control against control calls, quantified by SplAdder and with values in most prime editing libraries and TCGA tumours.
- rMATS events differing only in a flanking exon share a class key. The one with the most control reads represents it, in every contrast.
- Sample vector, per event: PSI minus the median of the wild type samples of the same cohort, divided by their standard deviation with a minimum. The subtraction removes caller and tissue; the division gives the shift in units of that event's noise.
- Carriers: TCGA patients with a single missense SF3B1 call at any residue. A truncation or a second call counts as other SF3B1, out of the baseline and in no group.
- Groups: by change, by residue and by cohort pooled.
- Uncentred PCA of the standardized matrix: on every sample with enough events, on the tumours alone, and on the prime editing libraries with the tumours projected.
- Scores per sample and edit: rank correlation between the sample's deviations and the edit's mean vector over every universe event; cosine of the same vectors; signature score, the mean deviation over the edit's called events signed by the edit's direction.
- Per TCGA mutation group and edit: AUC of carriers against wild type on each score. Two nulls: a label permutation, and a sign flip that keeps events and labels and randomises the direction of each event for the edit, so passing it depends on direction.
- Main score: rank correlation. The breast K700E carriers move a few cryptic acceptors by ten to twenty wild type standard deviations. Those events dominate the cosine, which reached 1 for every edit with a faint positive weight on them, G241ter included.
- `embedding_power.py` checks the statistics on planted data: random wild type tumours get a fraction of an edit's mean deviation pattern added to their own, across strengths, group sizes and cohorts, with strength zero for specificity. Planted tumours are removed from the baseline.
- Checks, one row each in a checks table, a failure stops the rule: coordinate offsets; wild type PSI of every cohort ranking with the control PSI here (negative for a swapped isoform); control PSI identical across contrasts; wild type median deviation of zero; one tumour per patient; each edit's own libraries scoring above zero on their own direction.
- Report: PCA panels, a symmetric cosine distance heatmap cut into Ward clusters, deviations on the acceptor events, score distributions with missense carriers outside HEAT 4-8 and truncations as reference groups, AUCs, nearest edit and group, recovery curves. Annotations: cohort, status, residue, K700E and HEAT 4-8.

## Consequences

- Group tests use sample counts as they are, so the eleven one and two carrier groups of ADR 0034 enter through their residue and cohort.
- Uveal and CLL samples have only the events quantified in their publications, a fraction of the universe. They are projected and drawn hollow. The uveal source supplies alternative acceptors in the 10 to 30 nt window only.
- Heatmaps are checked with `isSymmetric` before drawing.

Measured on 2026-09-08 on the laptop over 3473 samples and 319 events (47 alternative acceptor, 13 donor, 172 exon skipping, 87 retained intron):

- Every check passed. Wild type PSI of each TCGA cohort ranks with the control PSI here at rho 0.61 to 0.86 per class, the uveal acceptors at 0.92.
- Breast K700E carriers, ten patients, rank correlation AUC per edit:
  - 0.99 to 1.00: W658C, K700E, L747W, K741E, K666R, both nulls passed;
  - 0.88 to 0.92: L544P, R739G, N626D, A708V;
  - 0.68: P363P;
  - 0.38 to 0.41: T358A, A1190E, G915R, I641I, G241ter;
  - 0.21: A1076V. The carriers move against its direction, as the acceptor direction profile of ADR 0032 predicts for HEAT 9-12.
- Uveal R625 carriers of both sources, fourteen in each: the same HEAT 4-8 group at 1.00.
- Bladder E902K carriers, six: no HEAT 9-12 edit matches. A708V is highest at 0.89, then K700E and K741E.
- The HEAT 4-8 edits are not separated from each other: they call largely the same events.
- The cosine saturates on these groups: G241ter reached 0.98 in the uveal set.
- Breast K700E carriers score 0.26 to 0.52 in rank correlation to the prime editing K700E, against a wild type 99th percentile of 0.25 and maximum of 0.32. Missense carriers outside HEAT 4-8, truncations and double mutants are within the wild type range.
- The sign flip null is bimodal when carriers move far beyond the noise: a strong match can have a large sign flip p beside a label permutation p at its minimum of 0.001. The report reads the two together.
- Half of the acceptor universe is quantified in under 37 percent of the TCGA tumours. The 0.8 threshold keeps 47 of 166; 0.5 would keep 69. The choice is open in the plan.
