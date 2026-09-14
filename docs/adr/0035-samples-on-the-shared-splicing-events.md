# ADR 0035: samples on the shared splicing events

Status: accepted
Date: 2026-09-08

## Context

ADR 0034 compares coordinate sets per mutation group, and a group of one or two carriers yields noise. The question for the cohorts is which edit a tumour with an SF3B1 mutation resembles, a per-sample question, and every source supplies a vector per sample once events are matched. Two obstacles: PSI levels differ between callers, and a HAP1 clone edited in every cell shifts an event several times more than a heterozygous tumour of variable purity, so a Euclidean distance between them measures magnitude.

## Decision

`spladder_catalogue.py` writes every SplAdder event of four classes (alternative acceptor, alternative donor, exon skipping, intron retention) as six boundaries for the liftover, and `sample_embedding.py` matches them to the rMATS events on exact splice site coordinates. Measured conventions: SplAdder segment boundaries equal rMATS's 0-based starts and 1-based ends on both strands for all four classes; the uveal minus strand acceptors sit one base below and are shifted; the CLL sites sit at offset zero. The script re-measures each convention at run time against the tested rMATS events, per strand, and stops when the exact offset does not exceed the offsets one base either side.

A class universe is the events any edit calls, minus the control against control calls, that SplAdder quantifies and that have values in most prime editing libraries and TCGA tumours. Two rMATS events can share a class key when only a flanking exon differs; the one with the most control reads represents the key, chosen the same way in every contrast.

Each sample becomes a vector of deviations: PSI minus the median of the wild type samples of its own cohort, per event, divided by their standard deviation with a floor. The subtraction removes caller and tissue; the division expresses a shift in units of that event's noise. Carriers are TCGA patients with a single missense SF3B1 call at any residue; a truncation or a second call counts as other SF3B1 and leaves the baseline without joining a group.

Three readouts. First, an uncentred PCA of the standardized matrix, fitted on every sample with enough events, on the tumours alone, and on the prime editing libraries alone with the tumours projected. Second, a score per sample and edit: the rank correlation between the sample's deviations and the edit's mean vector over every universe event; the cosine of the same vectors; and the signature score, the mean deviation over the edit's called events signed by the edit's direction. The rank correlation is the main score: the breast K700E carriers move a few cryptic acceptors by ten to twenty wild type standard deviations, those events dominate the cosine, and the cosine reached 1 for every edit with a faint positive weight on them, G241ter included. Third, per TCGA mutation group and edit, the AUC of carriers against wild type on each score, with two nulls: a label permutation, and a sign flip that keeps events and labels and randomises the direction the edit moves each event, so a separation that clears it rests on direction. Groups are formed by change, by residue and by cohort pooled.

`embedding_power.py` checks the statistics on planted data: random wild type tumours receive a fraction of an edit's mean deviation pattern on top of their own, across strengths, group sizes and cohorts, with strength zero for specificity. The planted tumours leave the baseline.

Every check writes a row to a checks table and a failing one stops the rule: coordinate offsets per source, class and strand; the wild type PSI of every cohort ranking with the control PSI here, which a swapped isoform turns negative; control PSI identical across contrasts; a wild type median deviation of zero; one tumour per patient; and each edit's own libraries scoring above zero on their own direction.

The report draws: tumours as semi-transparent points coloured by cohort, carriers outlined and shaped by residue, with the prime editing libraries and each edit's mean in the same panel; a symmetric cosine distance heatmap over a subset, cut into Ward clusters, annotated with cohort, status, residue, K700E and HEAT 4-8 on both axes, with a composition table; the standardized deviations on the acceptor events with the same annotations; the score distributions behind the AUCs, with missense carriers outside HEAT 4-8 and truncations as reference groups; the AUC of every group against every edit; the nearest edit per group and nearest group per edit; and the recovery curves.

## Consequences

The group tests use sample counts as they are, so the eleven one and two carrier groups of ADR 0034 enter through their residue and cohort.

Uveal and CLL samples carry only the events their publications quantify, a fraction of the universe, so they are projected and drawn hollow. The uveal source supplies alternative acceptors in the 10 to 30 nt window only.

The heatmaps are checked with `isSymmetric` before drawing, and every panel carries the cohort and mutation of each sample.

Measured on 2026-09-08 on the laptop over 3473 samples and 319 events: 47 alternative acceptor, 13 donor, 172 exon skipping and 87 retained intron. Every check passed; the wild type PSI of each TCGA cohort ranks with the control PSI here at rho 0.61 to 0.86 per class, and the uveal acceptors at 0.92.

The breast K700E carriers, ten patients, follow the HEAT 4-8 edits as a block: rank correlation AUC 0.99 to 1.00 against W658C, K700E, L747W, K741E and K666R, both nulls cleared; 0.88 to 0.92 for L544P, R739G, N626D and A708V; P363P at 0.68; T358A, A1190E, G915R, I641I and G241ter at 0.38 to 0.41; and A1076V at 0.21, the carriers moving against A1076V's direction, as the acceptor direction profile of ADR 0032 predicts for HEAT 9-12. The uveal R625 carriers of both sources, fourteen in each, give the same block at 1.00. The bladder E902K carriers, six, follow none of the HEAT 9-12 edits: A708V leads at 0.89, then K700E and K741E. Within the HEAT 4-8 block the edits are not separated, since they call largely the same events.

The cosine saturates on these groups; G241ter reached 0.98 on it in the uveal set. The breast K700E carriers score 0.26 to 0.52 in rank correlation to the prime editing K700E, against a wild type 99th percentile of 0.25 and maximum of 0.32; the missense carriers outside HEAT 4-8, the truncations and the double mutants sit within the wild type range. The sign flip null is bimodal when carriers move far beyond the noise, so a strong match can show a large sign flip p beside a label permutation p at its minimum of 0.001; the report reads the two together.

Half of the acceptor universe is quantified in under 37 percent of the TCGA tumours, and the 0.8 threshold keeps 47 of 166; 0.5 would keep 69. The choice is open in the plan.
