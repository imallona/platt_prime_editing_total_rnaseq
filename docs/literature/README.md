# Literature

## Published rMATS analyses of SF3B1 mutations

Uguen et al. 2026 ran rMATS-turbo at FDR 0.05 and |deltaPSI| 0.1 on K700E, E722K, P780L and N829S, classifying events as SE, A5SS, A3SS, MXE and RI. The proportion of skipped exons in E722K and N829S was higher than in K700E, at the expense of A3SS events. Beusch et al. 2023 used rMATS on PHF5A Y36C, SF3B1 T1080I and SUGP1 mutants.

Kesarwani et al. 2017 ran rMATS on SF3B1 K700E and reported skipped exons as the commonest altered event, which runs against the primary role of SF3B1 in 3'SS selection. They give two explanations: SE is the commonest annotated event class and rMATS is biased toward existing annotations, and skipped exons may be an indirect consequence of altered activity in other splicing regulators (PTB, HNRNP, SR proteins) that are themselves differentially spliced. That annotation bias is why the rMATS numbers are reported as a comparison against the published work rather than as the discovery result; see `../plan.md`.

## config/sf3b1_literature_misspliced_genes.csv

The gene list is under `config/`, because the workflow reads it. It carries these publications plus others, one row per gene per citation cluster.

## openBIS download

`workflow/scripts/openbis_*.py` use pybis. `../openbis.md` has the rest.
