# Literature

## sf3b1_known_mutations_slides.pdf

Lab slide deck summarising published splicing analyses of known SF3B1 mutations. Compiled and supplied by Melanie on 2026-08-06; the original filename was `total_RNA_seq_litterature.pdf`.

The two slides that bear on the pipeline design:

Uguen et al. 2026 ran rMATS-turbo at FDR 0.05 and |deltaPSI| 0.1 on K700E, E722K, P780L and N829S, classifying events as SE, A5SS, A3SS, MXE and RI. Their finding: the proportion of skipped exons in E722K and N829S was higher than in K700E, at the expense of A3SS events. Beusch et al. 2023 used rMATS on PHF5A Y36C, SF3B1 T1080I and SUGP1 mutants.

Kesarwani et al. 2017 ran rMATS on SF3B1 K700E and reported skipped exons as the commonest altered event, which they call "seemingly contrary to the primary role of SF3B1 in 3'SS selection". They give two explanations: SE is the commonest annotated event class and rMATS is biased toward existing annotations, and skipped exons may be an indirect consequence of altered activity in other splicing regulators (PTB, HNRNP, SR proteins) that are themselves differentially spliced.

That annotation-bias caveat is why the rMATS numbers are reported as a comparison against the published work rather than as the discovery result; see `../plan.md`.

## config/sf3b1_literature_misspliced_genes.csv

The gene list is not here but under `config/`, because the workflow reads it. It carries the same publications as this deck plus others, one row per gene per citation cluster.

## openBIS download, lab documentation

Melanie's instructions for downloading openBIS data with obis are on the D-BSSE wiki at https://wiki-bsse.ethz.ch/spaces/DBSSEPlatt/pages/478363855/MG+-+NGS+How+to+download+OpenBis+data

The page needs an ETH login, so it cannot be fetched from the workflow. `workflow/scripts/openbis_*.py` use pybis directly rather than obis, because obis needs an initialised data directory and a saved csv, neither of which fits a Snakemake rule.
