# ADR 0013: published data reanalysis

Status: accepted
Date: 2026-08-25

## Context

Two published datasets bear on this project: Alsafadi et al. 2016 (Nat Commun 7:10615, ArrayExpress E-MTAB-4097), 74 primary uveal melanomas, TopHat 2.0.6 on hg19 with one junctions.bed per tumour, and Tang et al. 2020 (Nat Commun 11:1438), nanopore cDNA from CLL patients, FLAIR, GENCODE v24. `config/sf3b1_literature_misspliced_genes.csv` carries gene names, citations, the mutant and the cancer type, with no coordinates and no event classes, so it supports a hit rate per edit and nothing at event level.

## Decision

Reanalyse the processed files rather than compare against the published numbers.

Uveal: read the junction counts under this workflow's competing acceptor rule. In a TopHat junctions.bed the outer coordinates include the two anchor blocks, so the intron runs from `chromStart + blockSizes[0]` to `chromEnd - blockSizes[1]`; two junctions sharing a donor and differing in acceptor are the A3SS geometry, and the ratio of their counts is the usage of one acceptor over the pair.

Pairs are formed in hg19, where the files are native, because pairing needs identical donors. The three splice sites are lifted one at a time as 1 bp features, since an interval lift can succeed while its interior changes. A pair is kept when all three sites land on one contig and one strand, the acceptor spacing is unchanged and both donor to acceptor distances are unchanged. Losing more than 20 percent of pairs fails the rule: that is a wrong chain file or mismatched contig names.

The comparison is pooled over residues: their mutants are 13 at R625 and 3 at K666, and this project has K666R and no R625 in the bulk or in the 96 variant screen. Pooling rests on the paper's claim that the 10 to 30 nt phenotype is shared across the hotspots.

CLL: only the supplement is available, since the reads are patient RNA. Supplementary Data 10 is Source Data, one sheet per figure panel. `Fig3a` holds 38 acceptor events, 17 inside the shift window; `Fig3b` holds 73895 rows, 13 CLL and 73882 GENCODE background, separated by the `Source` column, so the unfiltered sheet returns the annotation's distribution. openpyxl is in no workflow environment, so both sheets are read from the zip.

## Consequences

Three differences at once: HAP1 against primary tissue, one allele against two, different residues. A shared acceptor places the phenotype at the same base; an absent acceptor separates none of the three.

The uveal tumours vary in purity and their junction counts are not depth normalised, so the per pair ratio is the unit. Reanalysis leaves the aligner difference, TopHat against STAR.

The gene level hit rate over `config/sf3b1_literature_misspliced_genes.csv` stays a secondary table. A gene in both lists is weak evidence when the event class differs.
