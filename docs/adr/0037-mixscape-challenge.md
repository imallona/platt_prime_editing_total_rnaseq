# ADR 0037: a null for the mixscape call

Status: accepted
Date: 2026-09-14

## Context

The screen's mixscape KO fraction does not track gDNA editing: at day 6, Spearman 0.14 over 14 variants; K700E is 35 percent edited and 73 percent KO, A708V 54 and 12. HAP1 is haploid, so editing is close to the edited cell fraction and a KO fraction above it means calls on unedited cells.

Mixscape was built for knockouts, where a working guide gives a large effect of similar size. Two of its steps penalise a weak edit: a variant needs `min_de_genes` genes above `logfc_threshold` over all its cells, edited and not, or every cell is NP; and each cell is scored by a mixture anchored on the control distribution, which a small shift overlaps. The screen ran the pertpy 0.10.0 implementation, `pertpy.tools.Mixscape`, per day with `min_de_genes` 5, `logfc_threshold` 0.3 and `iter_num` 10. KO is the label it gives a cell called perturbed (`perturbation_type` default), not a score. The signature used `use_rep = "X_pca"` over a 50 component PCA with `n_pcs = 50`, but `n_dims` was left at 15, so the neighbour search reads the first 15 components; the default 20 neighbours were drawn from 2,271 day 6 moi 1 control cells. The neighbour count is not the issue.

## Decision

`mixscape_challenge` reruns the screen's calls on the day's moi 1 cells from the annotated object, in the `pertpy` environment at the screen's versions.

The null relabels a random subset of the control cells, half of them or a size near a typical variant's, and runs the signature and the calls on control cells alone, five replicates. A KO call among the relabelled cells is a false call.

The settings table reruns the calls on the real variants at the screen's thresholds, pertpy's defaults and a relaxed pair, beside the calls stored in the object, which checks the rerun reproduces them.

For an effect size that does not go through the call, the questions report reads the screen's own `pertperm` test on all moi 1 cells and the all moi 1 Wilcoxon DE counts, rather than rebuilding either. The KO-only DE arm selects cells on the outcome it measures (ADR 0018).

## Consequences

The PCA is recomputed on the day's analysis set. If the screen reused a PCA stored in its per day object, the `object` rows and the `lab` rows of the settings table will differ, and that difference is reported rather than hidden.

The pertperm path in `config.euler.yaml` is read off the screen's sbatch script, not checked on disk. pertpy 0.10.0 is installed by pip inside the conda environment, since conda-forge carries it from 0.11.4 only; the environment was built and imported on Euler on 2026-09-14 and is pinned in `workflow/envs/pins/pertpy.linux-64.conda.txt` and `pertpy.pip.txt`.
