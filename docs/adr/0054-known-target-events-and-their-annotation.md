# ADR 0054: which event each known target panel draws, and the table behind them

Status: accepted
Date: 2026-12-01

## Context

Figure 4c and Extended Data Figure 6a draw one event per known missplicing target, picked as the event called in the most variants. Three problems came out of reading the panels against the annotation.

BRD9. The most called event is an A3SS between two acceptors of the same exon, chr5:869,404 and chr5:869,394. Both forms splice the exon in, so its PSI is the fraction of the inclusion reads that used the far acceptor, measured off 10 to 15 control reads against 114 to 194 that skip the exon. The control bar therefore sits near 35% although the exon is in 4% of transcripts. The SE over the same exon, chr5:869,245-869,404, is the published event: PSI 3 to 4% in the controls against 28.8% in K700E, 18.6% in W658C, 17.2% in K741E, 12.3% in K666R, 11.9% in N626D, 8.0% in R739G and 7.4% in L747W.

The exon is in GENCODE v46 only in nonsense mediated decay transcripts, never in a protein coding one, and the canonical transcript ENST00000467963 splices its exon 14 (chr5:870,473-870,575) to its exon 15 (chr5:865,414-865,581). Inoue et al. 2019 (Nature 574:432, doi:10.1038/s41586-019-1646-9) name the same two exons as the constitutive ones flanking the BRD9 poison exon.

TMEM14C. Three A3SS events are called in four variants each at the same deltaPSI (+0.28 to +0.33), all against the acceptor at chr6:10,724,576, with long acceptors at 10,724,422, 10,724,490 and 10,724,497. The tie was broken by table order.

Direction of the consequence. `event_consequence.py` read CDS lines from every transcript. An NMD transcript annotates CDS up to its premature stop, so a poison exon, which no coding transcript carries, looked coding and the rule named skipping the non-productive form. BRD9's SE came out as `nonproductive_form = skipping` and `toward_nonproductive = False`, the opposite of a poison exon.

No panel wrote the coordinates of the event it drew, so a reader could not tell which junction a bar stands for.

## Decision

Extended Data Figure 6a draws BRD9's SE and TMEM14C's acceptor at 10,724,422, named by key in `agreed_figures.Rmd` rather than left to the most called rule. The TMEM14C acceptor drawn is the only one of the three GENCODE annotates (exon 1 of ENST00000495549, a transcript without a defined CDS) and the one with the most inclusion reads; none of the three is a 10 to 30 nt cryptic acceptor, and all three lie upstream of the start codon at 10,724,614, in the 5' UTR.

`event_consequence.py` takes CDS only from transcripts of type `protein_coding`. Over the current tables this changes `nonproductive_form` on 205 of the 8,749 distinct contrast and event key rows, `toward_nonproductive` on 179 and `consequence` on 70, and BRD9's SE becomes inclusion and True.

Each panel of figure 4c and Extended Data Figure 6a writes the coordinates of its event under the gene name, from `event_coordinate_label` in `workflow/report/rmats.R`: the cassette exon for SE, the intron for RI, the two competing splice sites for A3SS and A5SS, both exons for MXE, 1-based.

`results/reports/literature_targets.tsv` holds one row per literature gene and called event, 186 rows over 62 genes on the current tables: 160 events in 36 genes, 20 genes tested with nothing called and 6 with no interpretable event anywhere. Each row carries the coordinates, the GENCODE transcript types annotating the inclusion and the skipping form, the prime edited variants calling it with their deltaPSI, the gene's fold changes, the assembly and the GENCODE release, and the panel of the nine events a figure draws. A column prefix separates what the papers report (`literature_mutants`) from what this run measures (`prime_edited_variants_*`). Coverage is a count rather than a flag: `prime_edited_variants_tested` out of the 16 variant contrasts. 55 of the 62 genes are tested in all 16, FTCDNL1 in 8, and 6 in none. Missing values are written as NA and the annotation is written without a space, `GENCODE_v46`, so a whitespace delimited read does not split the column.

`config/sf3b1_literature_references.tsv` resolves each citation of the curation to a PMID, which the table carries as `literature_pmids`. Three need a note: the curation writes Datspak 2025 for Dastpak et al. (41406100), one Obeng entry carries no year, and Dolatshad 2015 has two PubMed records for one article. Moura 2024 is read as the Cancer Res paper (37921711) rather than the Blood Neoplasia one (40454400).

The cNMF usage shift leaves the Extended Data Figure 6e heatmap. No other manuscript figure or Methods section introduces cNMF.

## Consequences

The BRD9 bars now read as poison exon inclusion, and the acceptor shift within that exon is in the supplementary table rather than the figure.

The consequence rule has to be rerun before the figure 4c caption percentages, which count events moving toward the non-productive form, are quoted.

Coordinates in the table are only as good as the key they come from. Two checks hold over the current tables: the shared boundary of an A3SS or A5SS event is identical in both forms for all 1,521 of them, so the competing site is read off the right end; and 1,131 of 3,990 cassette exons match a GENCODE exon exactly with a 1-based start, against 3 with the raw key value.
