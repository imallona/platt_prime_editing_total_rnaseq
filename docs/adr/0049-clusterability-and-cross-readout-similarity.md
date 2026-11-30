# ADR 0049: Clusterability of the screen, and similarity across readouts

Status: accepted
Date: 2026-10-14

## Context

The draft wants to say that the transcriptional phenotypes the single-cell screen recovers are informative of splicing phenotypes. Three routes were proposed in review on 2026-10-13: match the screen's cNMF clusters to splicing clusters, use the MOFA factors, or test splicing differences across the screen's clusters directly. The third needs the screen's clusters to be real.

The screen's clusters come from the lab's `review_cluster_definition.py` (`/cluster/project/platt/rick_melanie/output_notebooks_validation_seeded_1/reviewer_response/cluster_definition/`): average linkage on 1 minus the Pearson correlation of the program regression coefficients, cut at the k with the best mean silhouette, k = 8 for figure 2g. Silhouette is defined for k of 2 and up, so it cannot answer "one cloud", and the cut is read as evidence of groups.

The MOFA route was tried first and reported in `mofa.html`: the screen tree agrees with the splicing tree at cophenetic r 0.49 at day 6, falling to 0.12 with K700E left out. That is one edit carrying the result, and both trees come from one fit, so the agreement is partly built in.

## Decision

Two parts, both in the 2026-10-14 section of `questions.html`.

Clusterability, `workflow/scripts/screen_clusterability.py`, on three profile sets (all day 6 cells with one guide, the day 6 cells mixscape called perturbed, and the lab's gated variant-by-day coefficients). Profiles are centred log ratios of program usage against the intergenic guides. Every statistic is read against a null without group structure, either cells shuffled between variants keeping their counts, or a Gaussian with the profiles' covariance:

- between-variant share of the per-cell usage variance, and each variant's distance from the control level, against the cell shuffle
- dip test of unimodality on the pairwise distances (Hartigan 1985)
- gap statistic, which may answer k = 1, against a uniform box over the principal components and against the Gaussian (Tibshirani et al. 2001)
- the silhouette sweep, drawn with the band the shuffle produces
- SigClust at every split of the tree, reported both sequentially with alpha scaled by node size and with BH over the tested nodes (Liu et al. 2008; Kimes et al. 2017)
- cells resampled within variant, the tree recut, per-cluster Jaccard, beside the same on null data ([Hennig 2007](https://doi.org/10.1016/j.csda.2006.11.025); below 0.6 unstable, above 0.75 valid)

Similarity across readouts, `workflow/report/similarity.R`, over the 14 edits the screen and the bulk run share. One profile per edit per readout, as the change against the controls over the union of called features: splicing dPSI, bulk logFC, screen logFC, screen program usage. Distance is 1 minus Pearson, which ignores how large an edit's response is. Tests are Mantel with edit labels permuted jointly, since pairs sharing an edit are not independent, each repeated with every edit left out; a partial Mantel holding the difference in DE gene count fixed, so severity is not the explanation; and the share of edits whose nearest neighbour is the same in two readouts. Splicing and bulk expression also run on disjoint replicates, splicing from one and expression from the other two, so no library feeds both sides. The lab's day 6 cluster labels are tested on the splicing distances with PERMANOVA (Anderson 2001).

Everything the screen contributes is read from the lab's tables; this workflow writes nothing in their tree, and the report names each path.

## Consequences

On the tables of 2026-10-13:

- The variants differ beyond cell sampling: the between-variant share is 2.4 times the shuffled level over all cells and 6.3 times over the perturbed cells, both p 0.001. 24 of 73 variants sit further from the controls than the shuffle puts them.
- The spread has one dominant direction on the lab's coefficients: the first principal component holds 71% of the variation against 6% for the second, and its rank correlation with the distance from the control level is 0.47, so the axis is not only the size of the response. Over all day 6 cells the first component holds 40%. Only 6 variants have a profile at both day 4 and day 9, too few to test a shared direction of movement over days, so the word trajectory is not used.
- The two nulls answer different questions, which the silhouette row makes easy to misread. The reassignment null removes every difference between variants, so clearing its band says only that the variants differ, and a continuous spread clears it as well; the best silhouette is above the band on `d6_perturbed_cells` (0.46 against 0.40) and on `betas_gated` (0.36 against 0.29). The reference that tests grouping is the gap statistic's, a cloud with the same spread and no groups inside it, and nothing beats it.
- One class is separated rather than merely shifted: the truncating variants hold their own stretch of the first component, with an empty interval of 1.35 units to the nearest other variant on the lab's coefficients (p 0.0005 against classes of the same size drawn at random) and 0.51 over all day 6 cells (p 0.0005). The variants grouped with K700E overlap the rest (-0.48) while sitting at one end. The omnibus statistics did not call the truncating group because it holds 5 of 39 points, a size the gap statistic and the dip test are weak for; the class was named in advance, so testing it directly is legitimate.
- Forks of the tree have two readings. Per node, as in pvclust and in Gao, Bien and Witten (2024), 4 of 19 forks on the lab's coefficients pass BH, and a fork does not need its parent to be called. The sequential rule of Kimes et al. (2017) answers how many groups the whole tree supports and calls none. The per node p values here are not corrected for the fork being chosen by the linkage, so they run small.
- The statistics that can return one group return one group. The gap statistic gives k = 1 on all three sets with both references, and the dip test gives no multimodality (p 0.57, 0.99, 0.996). The silhouette of the all-cell set is inside the reassignment band. The variant profiles are therefore a continuous spread, and 8 groups is not supported by these data.
- A reproducible group is counted only when it holds more than two members, stays together in at least 60% of the resamples, and beats the best reassigned group, because a cut returns k groups whatever the data and a group of one or two members keeps them by construction. On `d6_perturbed_cells` at k = 8, 7 of 8 groups pass 0.6 while 7 hold at most two members and reassigned cells reach 0.73, so 1 group counts.
- Individual groups are still reproducible. On the lab's coefficients at k = 8, 5 of 8 groups retain at least 60% of their members under resampling, against 0.28 for the best group on reassigned cells, and 4 tree splits pass BH. Three of those five hold one variant at two or three days (A708V twice, L544P), which stays together for that reason. Two hold several variants: K700E, K741E and W658C at every day with A1190E and K666R at day 6 and L747W at day 9 (0.72), and a mostly truncating group of G241ter, G330ter, R318ter, R387W with M126I, T358A and K666R at single days (0.65). At k = 8 on all cells no group reaches 0.6.
- The classes the draft names are apart in the screen when they are given to the test instead of searched for. PERMANOVA on the program profiles against the class membership permuted: on the lab's coefficients the truncating variants give pseudo F 3.81 (p 0.0075) and the variants grouped with K700E give 8.28 (p 0.0005); over all day 6 cells, 2.33 (p 0.046) and 5.46 (p 0.0005); over the perturbed cells the K700E set gives 3.97 (p 0.019). All five comparisons pass BH. The screen holds these differences and does not recover them without being told, so the manuscript can report the named classes and not a clustering.
- The first component is the truncating contrast: its correlation with truncating membership is 0.92 on the lab's coefficients and 0.80 over all day 6 cells, against 0.34 and 0.07 for the K700E class. Removing the truncating variants takes the first component from 71% to 25%, with 17% on the second, and the K700E class still separates there (p 0.001). Membership of the truncating class accounts for 9% of the variation between variants and membership of the K700E class for 18%, or 15% once the truncating variants are removed.
- The truncating class cannot be tested outside the screen: of the 14 edits the runs share, only G241ter is truncating. The K700E class over those 14 edits gives p 0.054 in splicing, 0.022 in bulk expression, 0.092 in screen expression and 0.359 in screen programs, against 0.0005 on the screen's 39 points, so the limit is the number of shared edits.
- Splicing similarity correlates with screen expression similarity: Mantel rho 0.37, p 0.006, BH 0.009, between 0.30 and 0.51 with any single edit removed. Against screen program usage it is 0.22, p 0.048. With the difference in DE gene count held fixed it is 0.39, p 0.003. 7 of the 14 edits have the same nearest neighbour in splicing and in the screen, against 1 in 13 expected by chance, p 0.0005.
- The screen does not track splicing better than the bulk run on the edits they share: 0.37 against 0.34, a difference of 0.03 with p 0.80, so "more informative than bulk" is not supportable per edit. What separates them is that bulk expression and splicing come from the same 42 libraries while the screen shares no material with the splicing run and reaches the same value, and that the screen measures 73 variants against 14, including the truncating class the bulk run cannot test.
- The replicate split is asymmetric: splicing from replicate 1 against expression from replicates 2 and 3 gives 0.35, p 0.005, and the reverse assignment gives 0.18, p 0.15. Within a readout, libraries of one edit are closer to each other than to libraries of other edits, ratio 3.4 for splicing and 1.8 for expression.
- The lab's day 6 groups do not separate the splicing profiles, pseudo F 1.41, p 0.40, over the 8 edits in groups of at least two members. The test is underpowered at that size.
- Neither the DE gene count (rho 0.03, p 0.92) nor the event count (rho -0.21, p 0.47) correlates with gDNA editing efficiency. No edit has a correlation between the splicing change and the expression change of a gene at BH < 0.05. Both claims of the draft are supported.

The reading for the manuscript: the truncating variants are a separated group, the variants grouped with K700E are a reproducible region at one end of the spread, and the remaining variants are ordered along one axis rather than divided into clusters, so a count of 8 is not supported. For the cross-readout claim, the screen's expression phenotypes are informative of splicing phenotypes as a continuous similarity, which figure 5 should show as the pairwise similarity.

## Numbers quoted from figure 3h (2026-11-30)

The text quotes correlations between edits from figure 3h. They come from `workflow/scripts/dpsi_similarity_query.R`, which builds the panel's matrix through `dpsi_profiles` of `similarity.R` and prints the median and the range of any set of pairs. It is run by hand:

```
Rscript workflow/scripts/dpsi_similarity_query.R --results <results> \
  --group 'k700e_like=N626D,W658C,K666R,K700E,R739G,K741E,L747W' \
  --group 'poorly_characterised=K741E,R739G,L747W' \
  --against L544P,P363P,G915R,A1076V,A1190E,G241ter,T358A
```

The matrix is 16 edits over the 751 events of `library_psi.tsv`, which holds the events called in at least two edits (ADR 0041) and not all 6,747 called events. Pearson with pairwise complete observations, so a cell rests on 747 to 751 events. On the run of 2026-11-17:

| pairs | n | median r | range |
| --- | --- | --- | --- |
| within the K700E-like edits, the missense H4-7 ones except A708V | 21 | 0.88 | 0.76 to 0.96 |
| K741E, R739G, L747W against K700E, W658C, N626D, K666R | 12 | 0.86 | 0.76 to 0.94 |
| within K741E, R739G, L747W | 3 | 0.87 | 0.84 to 0.89 |
| within K700E, W658C, N626D, K666R | 6 | 0.89 | 0.86 to 0.96 |
| L544P against the K700E-like edits | 7 | 0.56 | 0.49 to 0.69 |
| G915R against the K700E-like edits | 7 | 0.24 | 0.18 to 0.31 |
| A1076V against the K700E-like edits | 7 | 0.19 | 0.14 to 0.29 |
| A1190E against the K700E-like edits | 7 | 0.13 | 0.10 to 0.23 |
| G241ter against the K700E-like edits | 7 | 0.11 | 0.08 to 0.20 |
| T358A against the K700E-like edits | 7 | 0.11 | 0.06 to 0.16 |
| I641I against the K700E-like edits | 7 | 0.10 | 0.07 to 0.17 |
| P363P against the K700E-like edits | 7 | 0.28 | 0.22 to 0.34 |

P363P is the floor of the measure, not zero: it calls no DSE, and every edit is taken against the pooled control mean, so two edits with no effect still correlate (`similarity.R`, the same reason the expression panel averages over both control assignments). Any value quoted from this panel is read against 0.28, which is why L544P at 0.56 is worth naming and the other variants outside H4-7, all at or under the floor, are not.

The synonymous I641I sits inside the H4-7 window, so a group defined as every variant in the region except A708V includes it and drags the lower bound of a range from 0.49 to 0.27. The text should say the missense variants of the region.
