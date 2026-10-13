# ADR 0037: mixscape null

Status: accepted
Date: 2026-09-14

## Context

At day 6 the screen's mixscape KO fraction does not follow gDNA editing: Spearman 0.14 over 14 variants. K700E is 35 percent edited and 73 percent KO; A708V is 54 and 12. HAP1 is haploid, so a KO fraction above editing means calls on unedited cells.

Mixscape assumes a knockout: a large effect of similar size for every working guide. A variant needs `min_de_genes` genes above `logfc_threshold` over all its cells, or every cell is NP. Cells are then scored by a mixture anchored on the control distribution, which overlaps a small shift.

Screen settings: `pertpy.tools.Mixscape` 0.10.0 per day, `min_de_genes` 5, `logfc_threshold` 0.3, `iter_num` 10, KO as the label of a cell called perturbed (`perturbation_type` default). Signature: `use_rep = "X_pca"` on a 50 component PCA, `n_pcs = 50`, `n_dims` at its default of 15, so neighbours come from the first 15 components. 20 default neighbours, from 2,271 day 6 moi 1 control cells.

## Decision

- `mixscape_challenge` reruns the calls on the day's moi 1 cells from the annotated object, at the screen's pertpy version.
- Null: half of the control cells, or 400, relabelled; signature and calls on control cells only; five replicates. A KO call among relabelled cells is false.
- Settings table: calls at the screen's thresholds, pertpy's defaults and a relaxed pair, beside the calls stored in the object.
- Effect sizes without the call: the screen's `pertperm` test and the Wilcoxon DE counts, both on all moi 1 cells. The KO-only DE tables select cells on their outcome (ADR 0018).

## Consequences

- The PCA is recomputed on the day's cells. If the screen used a stored one, the `object` and `lab` rows of the settings table differ.
- The pertperm path in `config.euler.yaml` comes from the screen's sbatch script and is not checked on disk.
- pertpy 0.10.0 is installed by pip inside the conda environment, with versions fixed in `workflow/envs/pins/pertpy.linux-64.conda.txt` and `pertpy.pip.txt`.
- 2026-09-14: no KO call among relabelled cells in 30 runs. At the screen's thresholds the rerun matched the stored KO counts for 81 of 86 variants; the other 5 differ by 1 to 3 cells.
