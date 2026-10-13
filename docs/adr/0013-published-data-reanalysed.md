# ADR 0013: published data reanalysis

Status: accepted
Date: 2026-08-25

## Context

- Alsafadi et al. 2016 (Nat Commun 7:10615, ArrayExpress E-MTAB-4097): 74 primary uveal melanomas, TopHat 2.0.6 on hg19, one junctions.bed per tumour.
- Tang et al. 2020 (Nat Commun 11:1438): nanopore cDNA from CLL patients, FLAIR, GENCODE v24.
- `config/sf3b1_literature_misspliced_genes.csv` has genes with no coordinates and no event classes: a hit rate per edit only.

## Decision

- The processed files are reanalysed.
- Uveal: junction counts under this workflow's competing acceptor rule. The intron is `chromStart + blockSizes[0]` to `chromEnd - blockSizes[1]`. Two junctions with one donor are an A3SS, and their count ratio is acceptor usage.
- Pairs are formed in hg19. The three splice sites are lifted as 1 bp features. A pair is kept when they are on one contig and strand with all spacings unchanged. Losing more than 20 percent of pairs fails the rule.
- Residues are pooled: their mutants are 13 at R625 and 3 at K666, and this project has K666R and no R625, in the bulk or the 96 variant screen. The paper claims the 10 to 30 nt phenotype is shared across hotspots.
- CLL: the supplement only, because the reads are patient RNA. In Supplementary Data 10, `Fig3a` has 38 acceptor events, 17 inside the shift window. `Fig3b` has 73895 rows, 13 CLL and 73882 GENCODE background, separated by the `Source` column. Both are read from the zip, without openpyxl.

## Consequences

- Three differences are confounded: HAP1 against primary tissue, one allele against two, different residues. An absent acceptor separates none of them.
- Tumour purity varies and counts are not depth normalised, so the per pair ratio is the unit. The aligner difference, TopHat against STAR, remains.
- The gene level hit rate over `config/sf3b1_literature_misspliced_genes.csv` stays as a second table.
