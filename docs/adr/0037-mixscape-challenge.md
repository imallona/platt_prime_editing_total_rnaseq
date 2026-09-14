# ADR 0037: mixscape null

Status: accepted
Date: 2026-09-14

## Context

At day 6 the screen's mixscape KO fraction does not track gDNA editing: Spearman 0.14 over 14 variants. K700E is 35 percent edited and 73 percent KO; A708V is 54 and 12. HAP1 is haploid, so a KO fraction above editing means calls on unedited cells.

Mixscape assumes a knockout, where every working guide gives a large effect of similar size. A variant needs `min_de_genes` genes above `logfc_threshold` over all its cells, or every cell is NP. Each cell is then scored by a mixture anchored on the control distribution, which a small shift overlaps.

The screen ran `pertpy.tools.Mixscape` 0.10.0 per day with `min_de_genes` 5, `logfc_threshold` 0.3 and `iter_num` 10. KO is the label of a cell called perturbed (`perturbation_type` default). The signature used `use_rep = "X_pca"` on a 50 component PCA with `n_pcs = 50` and `n_dims` at its default of 15, so neighbours come from the first 15 components. The 20 default neighbours were drawn from 2,271 day 6 moi 1 control cells.

## Decision

`mixscape_challenge` reruns the calls on the day's moi 1 cells from the annotated object, at the screen's pertpy version.

The null relabels half of the control cells, or 400, and runs the signature and the calls on control cells only, five replicates. A KO call among relabelled cells is false.

The settings table reruns the calls on the variants at the screen's thresholds, pertpy's defaults and a relaxed pair, beside the calls stored in the object.

Effect sizes without the call come from the screen's `pertperm` test on all moi 1 cells and the all moi 1 Wilcoxon DE counts. The KO-only DE tables select cells on their outcome (ADR 0018).

## Consequences

The PCA is recomputed on the day's cells. If the screen used a stored one, the `object` and `lab` rows of the settings table differ.

The pertperm path in `config.euler.yaml` comes from the screen's sbatch script and is not checked on disk. pertpy 0.10.0 is installed by pip inside the conda environment, pinned in `workflow/envs/pins/pertpy.linux-64.conda.txt` and `pertpy.pip.txt`.

On 2026-09-14: no KO call among relabelled cells in 30 runs. At the screen's thresholds the rerun matched the stored KO counts for 81 of 86 variants; the other 5 differ by 1 to 3 cells.
