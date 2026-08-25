# ADR 0013: reanalysing the published data rather than citing its tables

Status: accepted
Date: 2026-08-25

## Context

Two published datasets bear on this project. Alsafadi et al. 2016 (Nat Commun 7:10615, ArrayExpress E-MTAB-4097) is 74 primary uveal melanomas, TopHat 2.0.6 on hg19, with one junctions.bed per tumour. Tang et al. 2020 (Nat Commun 11:1438) is nanopore cDNA from CLL patients, FLAIR, GENCODE v24.

`config/sf3b1_literature_misspliced_genes.csv` carries gene names, citations, the mutant and the cancer type. It has no coordinates and no event classes, so it supports a hit rate per edit and nothing at event level.

## Decision

Reanalyse the processed files rather than compare against the numbers in the papers. One pipeline over two datasets can be told apart from two pipelines over two datasets; the reverse cannot.

For the uveal data that means reading the junction counts and applying the same competing acceptor rule this workflow applies to its own data. In a TopHat junctions.bed the outer coordinates include the two anchor blocks, so the intron runs from `chromStart + blockSizes[0]` to `chromEnd - blockSizes[1]`. Two junctions sharing a donor and differing in acceptor are the A3SS geometry, and the ratio of their counts is the usage of one acceptor over the pair.

Pairs are formed in hg19, where the files are native, because pairing needs the donors to be identical. The three splice sites of a pair are then lifted one at a time as 1 bp features. An interval lift can succeed while its interior changes, which would move an acceptor with no other sign. A pair is kept only when all three sites land on one contig and one strand, the acceptor spacing is unchanged, and both donor to acceptor distances are unchanged. Losing more than 20 percent of pairs fails the rule, since a loss that size is a wrong chain file or mismatched contig names.

The comparison is pooled rather than residue matched. Their mutants are 13 at R625 and 3 at K666; this project has K666R and no R625 in the bulk or in the 96 variant screen, so residue matching would be one edit against two tumours. Pooling rests on the 10 to 30 nt phenotype being shared across the hotspots, which is the paper's own claim.

For the CLL data the supplement is the ceiling. The reads are patient RNA and are unlikely to be openly deposited. Supplementary Data 10 is Source Data, one sheet per figure panel: `Fig3a` holds 38 acceptor events of which 17 fall in the shift window, and `Fig3b` holds 73895 rows of which 13 are CLL and 73882 the GENCODE background. The `Source` column is what separates them, and reading that sheet unfiltered returns the annotation's distribution rather than a result. openpyxl is in no workflow environment, so the two sheets are read from the zip directly.

## Consequences

The comparison carries three differences at once: HAP1 against primary tissue, one allele against two, and different residues. A shared acceptor says the phenotype reaches the same base, which is stronger than two studies naming one gene. An absent acceptor separates none of the three.

The uveal tumours are primary tissue with variable purity. Junction counts are not depth normalised, so the per pair ratio is the unit.

Reanalysing their junctions removes the analysis difference and leaves the aligner difference: TopHat against STAR.

The gene level hit rate over `config/sf3b1_literature_misspliced_genes.csv` stays as a secondary table. A gene in both lists is weak evidence when the event class differs.
