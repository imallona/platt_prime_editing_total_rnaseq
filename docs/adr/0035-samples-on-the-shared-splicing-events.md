# ADR 0035: samples on the shared splicing events

Status: accepted
Date: 2026-09-08

## Context

ADR 0034 compares sets of coordinates, one per mutation group, and a group of one or two carriers yields a list of noise. The question the cohorts are there to answer is which of the edits a tumour with an SF3B1 mutation resembles, and that is a question about samples. The SplAdder matrices carry PSI per tumour, the uveal junction files carry usage per tumour, and the CLL call set carries PSI per sample, so every source can supply a vector per sample once the events are matched.

Two things make a joint space hard. The callers differ, so PSI levels are not comparable across sources; and a HAP1 clone edited in every cell shifts an event several times more than a heterozygous tumour of variable purity, so a Euclidean distance between the two is a picture of magnitude.

## Decision

`spladder_catalogue.py` writes every SplAdder event of four classes, alternative acceptor, alternative donor, exon skipping and intron retention, as six boundaries for the liftover, and `sample_embedding.py` matches them to the rMATS events by exact splice site coordinates. The conventions were measured before they were coded: SplAdder segment boundaries equal rMATS's 0-based starts and 1-based ends on both strands for all four classes, the uveal minus strand acceptors sit one base below and are shifted, and the CLL sites sit at offset zero. The script re-measures each convention at run time against the tested rMATS events, per strand, and stops when the exact offset does not dominate the offsets one base either side.

The universe of a class is the events any edit calls, minus the control against control calls, that SplAdder quantifies and that carry a value in most of prime editing's libraries and of the TCGA tumours. Two rMATS events can share a class key when only a flanking exon differs; the one with the most control reads stands for the key, chosen the same way in every contrast.

Each sample becomes a vector of deviations: PSI minus the median of the wild type samples of its own cohort, per event, then divided by their standard deviation with a floor. The subtraction removes the caller and the tissue; the division measures a shift in units of that event's own noise. Carriers are every TCGA patient with a single missense SF3B1 call, at any residue; a truncation or a second call is other SF3B1 and leaves the baseline without joining a group.

Three readouts. An uncentred PCA of the standardized matrix, fitted three ways: on every sample with enough events, on the tumours alone, and on prime editing's libraries alone with the tumours projected, so the axes are the edit directions. A score per sample and edit, three times: the rank correlation between the sample's deviations and the edit's mean vector over every universe event; the cosine between the same two vectors; and the signature score, the mean deviation over the edit's called events signed by the edit's direction. The rank correlation is the headline. The first run showed why: the breast K700E carriers move a handful of cryptic acceptors by ten to twenty wild type standard deviations, those events dominate any cosine, and the cosine then reached 1 for every edit with a faintly positive weight on them, the truncation G241ter included. The ranks ask whether the whole profile agrees, and separate the HEAT 4-8 edits from the rest. And per TCGA mutation group and edit, the AUC of carriers against wild type on each score, with two nulls: a label permutation, and a sign flip that keeps the events and the labels and randomises the direction the edit moves each event. A separation that survives the second rests on direction rather than on carriers having noisier splicing. Groups are formed by change, by residue and by cohort pooled, so a rare change still counts.

`embedding_power.py` checks the statistics on planted data: a random set of wild type tumours receives a fraction of an edit's own mean deviation pattern on top of their real deviations, and the statistics are asked to tell them from the rest, across strengths, group sizes and cohorts, with strength zero as the specificity half. The planted tumours leave the baseline the standard deviations come from.

Every guard writes a row to a checks table and the failing ones stop the rule: coordinate offsets per source, class and strand; the wild type PSI of every cohort ranking like the control PSI here, which a swapped isoform would turn negative; control PSI identical across contrasts; the wild type median deviation being zero; one tumour per patient; and each edit's own libraries scoring above zero on their own direction.

The report draws the tumours as semi-transparent points coloured by cohort with carriers outlined and shaped by residue, the prime editing libraries and every edit's mean in the same panel, a symmetric cosine distance heatmap over a readable subset cut into Ward clusters with cohort, status, residue, K700E and HEAT 4-8 annotated on both axes and a composition table, the standardized deviations on the acceptor events with the same annotations, the score distributions behind the AUCs with the missense carriers outside HEAT 4-8 and the truncations as reference groups, the AUC of every group against every edit, the nearest edit per group and the nearest group per edit, and the recovery curves.

## Consequences

The unit is a sample and the group tests use the sample counts as they are, so the eleven one and two carrier groups of ADR 0034 become points rather than sets and enter the tests through their residue and their cohort.

Uveal and CLL samples carry only the events their publications quantify, a fraction of the universe, so they are projected and drawn hollow rather than fitted. The uveal side supplies alternative acceptors in the 10 to 30 nt window alone.

The heat maps are symmetric by construction and checked with `isSymmetric` before drawing, and every panel carries the cohort and the mutation of each sample.

Measured on 2026-09-08 on the laptop, over 3473 samples and 319 events, 47 alternative acceptor, 13 donor, 172 exon skipping and 87 retained intron. Every guard passed; the wild type PSI of each TCGA cohort ranks with the control PSI here at rho 0.61 to 0.86 per class, and the uveal acceptors at 0.92.

The breast K700E carriers, ten patients, follow the HEAT 4-8 edits as a block: rank correlation AUC 0.99 to 1.00 against W658C, K700E, L747W, K741E and K666R, both nulls cleared, then 0.88 to 0.92 for L544P, R739G, N626D and A708V, and a gap to P363P at 0.68, T358A, A1190E, G915R, I641I and G241ter at 0.38 to 0.41, and A1076V at 0.21, which is the carriers moving against A1076V's direction, as the acceptor direction profile of ADR 0032 predicts for HEAT 9-12. The uveal R625 carriers of both sources, fourteen in each, give the same block at 1.00. The bladder E902K carriers, six, follow none of the HEAT 9-12 edits: A708V leads at 0.89, then K700E and K741E. Within the HEAT 4-8 block the edits are not told apart, since they call largely the same events.

The cosine saturates on these groups and the truncation G241ter reached 0.98 on it in the uveal set, which is what made the rank correlation the headline. The saturation itself is real: the breast K700E carriers score 0.26 to 0.52 in rank correlation to the prime editing K700E where the wild type 99th percentile is 0.25 and the maximum 0.32, the missense carriers outside HEAT 4-8 sit inside the wild type range, and the truncations and double mutants likewise. The sign flip null is bimodal once the carriers move far beyond the noise, so a strong match can show an unconvincing sign flip p beside a label permutation p at its floor of 0.001; the report says to read the two together.

Half of the acceptor universe is quantified in under 37 percent of the TCGA tumours and the 0.8 floor keeps 47 of 166; a 0.5 floor would keep 69. The choice is open in the plan.
