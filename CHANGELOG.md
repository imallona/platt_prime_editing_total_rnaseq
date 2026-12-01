# Changelog

## 2026-12-01

### Known target panels, their coordinates and a table behind them (ADR 0054)

- Extended Data Figure 6a draws BRD9's poison exon against skipping (chr5:869,245-869,404, PSI 4% in the controls against 29% in K700E) instead of the shift between the two acceptors of that exon, whose PSI is read off the few reads that include it at all
- TMEM14C's event is named rather than left to a three-way tie: the acceptor at chr6:10,724,422, the only one of the three in GENCODE and the one with the most inclusion reads
- Every panel of figure 4c and Extended Data Figure 6a writes its event's coordinates under the gene name, from `event_coordinate_label` in `workflow/report/rmats.R`
- `workflow/scripts/event_consequence.py` takes CDS only from protein coding transcripts. An NMD transcript annotates CDS up to its premature stop, which made a poison exon look coding and reversed the direction reported for it. 205 of the 8,749 distinct contrast and event key rows change their non-productive form, 179 their direction and 70 their consequence, so the rule has to be rerun before the figure 4c caption percentages are quoted
- `results/reports/literature_targets.tsv`, a new rule: one row per known missplicing target and called event, with the coordinates, the GENCODE transcript types annotating each form, the prime edited variants calling it, the gene's fold changes, the assembly, the GENCODE release and the panel of the nine events the figures draw. Genes with nothing called keep a row, and coverage is counted rather than flagged: 55 of the 62 genes are tested in all 16 variant contrasts, FTCDNL1 in 8, and 6 in none. Missing values are written as NA
- `config/sf3b1_literature_references.tsv` gives the PMID of every citation the gene curation names, and the table carries them as `literature_pmids`. The curation's "Datspak 2025" is Dastpak et al. 2025 (PMID 41406100)
- The cNMF usage shift leaves the Extended Data Figure 6e heatmap; no other manuscript figure or Methods section introduces cNMF
- Extended Data Figure 5f reads "Min. reads/replicate" and "Control/variant DSEs (%)"
- `workflow/report/acceptor_distance_panel.R` is tracked. It draws the distance between the lost and the gained acceptor per edit, run by hand and used by no report
- `workflow/scripts/render_figures_locally.R` redraws the panels from a results tree already on disk, with every parameter the Rmd declares: one left out silently becomes a placeholder panel, which is how 3d and Extended Data 5e lost the single cell screen in a hand written render call. `docs/figures.md` has the two steps and the page sizes, and a test keeps the parameter list equal to the Rmd's

### Statistics for the A3SS fraction beside figure 3g (ADR 0053)

- `workflow/scripts/a3ss_share_query.R` recomputes the per edit A3SS fraction inside and outside HEAT 4-7 from a results tree: the per edit table, the mean, median and interquartile range of each group, the Wilcoxon rank-sum test the figure 3g caption prints, and the Hodges-Lehmann shift
- The text reports medians with both group sizes instead of means, since the test compares ranks: median 41% against 22%, n = 8 and 5, p = 0.019

## 2026-11-30

### Figure colours and labels, second review round (ADR 0052)

- The five DSE types take the lab's agreed colours in the order the legends list them: SE #f5b452, A5SS #467db8, A3SS #019e73, MXE #882d77, RI #cb78a7. They were Paul Tol's bright set
- The nonsense consequence is #882d77, which was #e1475e. It is the colour MXE also takes; no panel keys a consequence and a DSE type at once. The ramps keep the lab red: enrichment, the signed PSI scale, the readout colours and the significance marks are neither
- Figure 3g draws the HEAT 4-7 edits in black against grey for the edits elsewhere, since the structure purple is now a DSE type; the shaded band still marks the rows. Its right facet writes NA where a variant has fewer than 5 A3SS shifts in the 10 to 30 nt window (A708V, L544P, T358A, A1076V, A1190E), which was an empty row
- Every figure writes the nonsense edit as G241*. `display_edit` in `workflow/report/theme.R` applies the asterisk where a name is drawn, in the axis labels, the matrix row and column names and the point labels; no data column, file name or wildcard changes
- "Event type" is "DSE type" in the keys of 3f and 4b, the written legends and the axis titles of the Extended Data panels
- deltaPSI and delta PSI are dPSI, the spelling the labels already used in places. R's pdf device draws the standard Helvetica, whose encoding has no Greek, so a drawn delta comes out as a dot; logFC, log2FC and log2 fold change are LFC
- Axis titles, legend titles, facet strips and the values in a key start with a capital, through `display_level` in `workflow/report/theme.R`: Missense, Nonsense, Synonymous, Intergenic, Up, Down, Elsewhere, Detected, Overlap FDR < 0.05, Grey: no value. A term whose first word carries its own capital keeps it, so cNMF, gDNA, dPSI and scPE-seq are untouched.
- "gDNA editing (%)" is "Editing in gDNA (%)" and "gDNA amplicon reads (%)" is "Amplicon reads in gDNA (%)", which keeps gDNA lower case
- Figure 4b draws every pie at one radius. It grew with the events in the cell against no key, so the pies show which types a cell holds and not how many events
- Figures 4a and 4b inset their row gridlines a quarter cell, clear of the row names and the strip above. The key titles of 4a and 4b are 6 pt, the size of the ring label beside them
- Panel letters sit clear of their panels: a line drawn out of the bottom right corner of a letter, horizontal or vertical, misses the panel it names. The tags of 4a and 4b rise to 5.4 cells and 4b's moves into the gap between a's last column and b's row names, which makes the top block 2.3 mm taller, so figure 4 is 180 by 214 mm; eight letters of the Extended Data pages move in `config/extended_data_5_layout.tsv` and `config/extended_data_6_layout.tsv`. Figure 3 already passed
- `workflow/scripts/dpsi_similarity_query.R` prints the median and range of the figure 3h correlations for any set of edits, for a number quoted in the text (ADR 0049)
- Figure 4c and the row under it move 4 mm down the page (`config/figure_4_layout.tsv`), which opens the gap over c, and 4c names its bars LFC. The reference lines of 4c and 4e are black

## 2026-11-26

### HEAT repeats from Cretu et al. 2016, hotspot region H4 to H7 (ADR 0051)

- The 20 HEAT repeats of SF3B1 are read from `config/sf3b1_heat_repeats_cretu2016.tsv`, the residue ranges printed in Cretu et al. 2016, Supplemental Data S1 (doi:10.1016/j.molcel.2016.08.036): H4 606-640, H5 641-681, H6 682-720, H7 721-758, H8 759-802, H9 803-845, H12 922-967, H20 1243-1276. `structure.heat_repeats` in the config names the table
- The hotspot region is H4 to H7, residues 606 to 758, labelled "HEAT 4-7" in figures, captions, keys and the palette. It was "HEAT 4-8": 605 to 797 from the helices of PDB 9K1R in Figure 3g and Figure 4, and the UniProt window 643 to 840 in the structure tables. "HEAT 9-12" is residues 803 to 967
- Figure 3g and the Figure 4 strip keep the same nine edits (N626D, I641I, W658C, K666R, K700E, A708V, R739G, K741E, L747W); the label and the shaded window change. I641I is in H5; it was in the linker between H4 and H5
- `sf3b1.windows.heat_4_8: [643, 840]` is now `heat_4_7: [606, 758]`; the script arguments `--heat-4-8` are `--heat-4-7`; the columns `heat_4_8` and `rmsd_heat_4_8_A` of the structure tables are `heat_4_7` and `rmsd_heat_4_7_A`. With 643 to 840 the group had seven edits; N626D and I641I join it in the structure reports, `cohort_comparison` and `figure_candidates`. `expression_splicing` had 605 to 797 and 802 to 965 written as numbers, now 606 to 758 and 803 to 967, with the same edits
- `sf3b1_structure.py` and `sf3b1_mutant_shift.py` take `--heat-repeats` and name the repeat of each residue H1 to H20 in `region`, which had the 11 repeats of UniProt
- `sf3b1_heat_repeats.py` and the rule `sf3b1_heat_repeats` are deprecated as the source of the repeats and kept as a check; no rule reads their output. Against Cretu's ranges the 9K1R pairing has 90% of residues 491 to 1242 in the same repeat, starts within 3 residues and ends within 8
- `sf3b1_pymol.py` labels each repeat at its first residue
- The counts and distance ranges in the answers of `sf3b1_structure.Rmd` are rewritten for nine edits; its other written answers and those of the cohort report date from the earlier group
- `tests/test_heat_repeats_table.py` checks the table against the printed ranges and the config window against the H4 to H7 rows
- On Euler the structure rules and the reports have to be rerun together, since older tables have the old column names: a forced run of those rules, which does not reach the alignments or rMATS

## 2026-11-23

- Figure 3 follows the assembler's page (180 x 172.5 mm). Panel sizes in `agreed_figures.Rmd`: cells of 3c and 3h at 2.83 mm with the colour key beside the rotated column names, 3f columns 4.37 mm by rows 3.53 mm under bars 31.7 mm tall with "edited (%)" on the right of its row, 3d 64 x 41 mm, 3e 42 x 39 mm, 3g 60 x 51 mm with one key entry under the panel. The consequence key is under 3a only and serves 3b.
- `workflow/scripts/assemble_page.py` crops each panel to its drawn content and places it at the coordinates of `config/figure_3_layout.tsv` (mm from the top left of the page), writing the page as PDF, SVG and PNG. It needs `pdflatex`, `pdfcrop` and `pdftoppm` and is run by hand: `python workflow/scripts/assemble_page.py --layout config/figure_3_layout.tsv --panels <figures>/agreed_panels --page-mm 180 172.5 --out <prefix>`. It is not a Snakemake rule yet.
- Second round from the assembler, with layouts for the other three pages: `config/figure_4_layout.tsv` (180 x 211 mm), `config/extended_data_5_layout.tsv` (210 x 178.7 mm) and `config/extended_data_6_layout.tsv` (210 x 297 mm). The Extended Data widths follow the assembler's pages, which are 210 mm wide.
- Intergenic controls are the palette's intergenic blue wherever they are drawn: the points of 3b, the control bars of 4c and Extended Data 6a, and, in a light tone, the intergenic band of 4e. The key under 3a has four consequences in two rows.
- 3c: the count columns are named "up" and "down" over one "DEGs", which keeps them clear of 3g. The cells of 3c and 3h with r >= 0.5 between two different edits print 100 r at 6 pt (".62" at 6 pt is wider than a cell).
- 4a: carriers in brackets after each cohort's name, the DSE numbers right over the grid, the class names in boxes level with the title of 4b's bars, more room between the classes, and the keys on two lines from under the row names. 4b has its own row names. 4b: "# variants" centred over the genes, the class key on the line of the keys of 4a, and the bars of known targets on the rows of the other panels (they were spread over 16 rows instead of 17).
- 4d and 4e share the key right of 4e; its band key is titled "day 19 LFC range". A name next to its point has no connector.
- The rMATS events (SE, A3SS, A5SS, MXE, RI) are called types, as rMATS does, in the axis and key titles of 3f, 4b, Extended Data 6d and the edit features figure, and in the captions of `agreed_figures.Rmd`. Table columns and code keep `class`.
- Extended Data 5: the acceptor logos, A at -15 and its power plot (5i, `panel_ed5i`, `panel_ed5i_power`) are left out, as on the assembler's page, so the page ends at 5h; their code is commented out in `agreed_figures.Rmd`, and they stay in `assembled_figures.Rmd` and `cryptic_acceptor_logos.html`. 5c at 2.97 mm cells with its key on the right, as tall as 5b; 5h with the edits along x, as tall as 5f; the keys of 5d and 5g under the scatters; the key of 5e on one line without a title.
- Extended Data 6: 6a over the page width; 6d in one column right of 6b, 6c and 6e, starting level with 6b and ending level with 6e, at facets 33 mm wide and 29.1 mm tall, with no point named; the y axis of the last gene of 6a is over the y axes of 6d. 6e: the keys in one line in the order of the columns, the consequence key first; "consequence" over its column; fractions white to the lab purple from 0 to 1; the cNMF usage shift on its own blue to red scale (-0.1 to 0.1), its column still between editing and acceptors; the keys start under the names of 15 characters, the two longer names ending between two keys; the note on grey cells is in the caption only; distances white to the lab green. `unit_scales` in `figure4_panels.R` has the scales; signed scores keep the former blue to red scale under the unit `score`.
- `assemble_page.py` measures each panel with Ghostscript on the PDF's own page size and keeps 0.5 pt around the drawn content. The former measure cut 0.3 mm off the lowest label of some panels. It now also needs `gs` and `pdfinfo`.

## 2026-11-18

- The manuscript pages of figures 3 and 4 and Extended Data 5 and 6 are arranged by hand in Inkscape from the Euler render of 3d520c5 (job 21362699), published at `reports/sf3b1/for_assembly/` on bs-platt03: the one-column figures, `panels/` and an index. The pipeline makes the panels; the page layout lives in the hand-arranged SVGs, not in `agreed_figures.Rmd`. A panel change means a new render and the changed panel replaced in the page by hand.
- Rendered without reaching the purged alignments: `make euler FULL=1 TARGETS="agreed_figures assembled_figures" ALLOWED="edit_features expression_splicing agreed_figures assembled_figures" FORCE=edit_features`, four jobs. The other reports still show the counts under FDR <= 0.05 until they are rendered again.

## 2026-11-17

- Significance is strictly under the threshold everywhere (FDR < 0.05, q < 0.05, p < alpha), in the reports and in `edit_features.py`, `rmats_tables.py`, `collect_rmats.py`, `rmats_calibration.py`, `event_sharing.py`, `logo_information.py` and `screen_clusterability.py`. 18 edgeR FDRs sit at exactly 0.05 (BH ties): K700E loses 8 DEGs, G241ter 3, A1076V and W658C 2, and K741E, L747W and T358A one each. No rMATS FDR or p value is at 0.05.
- Agreed figures as panel files: the four page layouts are gone. Every panel is written at its printed size under `figures/agreed_panels/`, and `agreed_figure_3` and the others are those files in one column, each under its letter, for arranging by hand. The square scatters (3a, 3b, Extended Data 5d, 5g, the power plot of 5i, now its own file `panel_ed5i_power`, 4d, 4e and Extended Data 6d) print every facet at 40 mm square (`scatter_mm`, `with_panel_size`). 3f takes square count cells and bars 36 mm tall; Extended Data 5e is 80 mm wide.
- The manuscript colour scales (`config/palette.tsv`, ramps `similarity_*`, `enrichment_*`, `covariate_*`, scope `structure`): effect blue (down) to red (up), now also for the DEGs up and down of 3c and for Extended Data 6b and 6c; similarity purple to green; counts and shares from zero white to red, in place of viridis (3f counts, Extended Data 5f, the count columns of 6e) and of the blues of 4a; editing and distances white to grey (Extended Data 5c, distances of 6e). HEAT 4-8 is the lab purple in 3g, not the missense yellow.
- Text: all black; axis titles in the paper's terms (DEGs, DSEs, gDNA and RNA editing, concordance with scPE-seq, # for counts, misspliced, class); statistics in a panel corner, not in titles or strips (3b, Extended Data 5d, 5g, 6d); the 4c fold change axis without the FDR, titled only on the first gene, with at least three ticks (`at_least_three_breaks`); asterisks at 10 pt. Keys for the consequence colours under 3a, 3b, 4d, Extended Data 5d and 5g.
- SVG text carries no `textLength` (svglite `fix_text_size = FALSE`), so Inkscape keeps the glyphs when a label is edited.

## 2026-11-16

- Extended Data 6d, back on the page: day 19 fitness against each class's fraction of the edit's DSEs, one square scatter per class in three columns, Spearman rho and permutation p in the strip, G241ter, K700E, T358A and R739G named (`panel_class_share_fitness`, which takes `ncol`, then drawing its key in the empty last cell, and `label_edits`). It had left the page on 2026-11-11.
- The edit features heatmap becomes Extended Data 6e, right of 6d. Its colour keys are compact and sit under it in two rows, with 20 mm bars and one-line titles, and the consequence key and the grey note are their last column (`keys_compact` of `panel_feature_heatmap`, which replaces `keys_right`). The cell is sized to the height left on the page.
- Panel files: `panel_ed6d` is the scatter and `panel_ed6e` the heatmap.

## 2026-11-12

- Agreed figure 3c, new estimator: the correlation of two edits takes one edit against chr10 and the other against chr6a, averaged over both assignments (`split_control_correlation` in `similarity.R`), over the genes DE in at least two edits, on mean log2 CPM shifts from the counts (`library_log_cpm`). Fold changes against the same 6 control libraries correlate at r 0.33 without any effect, so the pooled version sat between 0.2 and 0.65 for every pair and put K666R (3 DEGs) and P363P (0) mid tree. Thirteen alternatives were compared in `figure_3c_variants.html` (exploration, not a pipeline output); this is its variant D. No variant reproduces the K700E block of 3h: in expression the block is K700E with W658C, K741E with N626D, and G241ter with T358A.
- Agreed figures 3c and 3h share one frame (`clustered_matrix_frame`) and one cell size on the page, so they are equally wide and their matrices line up; in 3h the gDNA editing column moved right of the matrix, where 3c has its DEG counts. Figure 3 is rearranged: c, g and h in the right column.
- Extended Data 5i, power plot: the edit names are stacked in the empty corner above the curve, and the x axis keeps two breaks.
- Figure 4c and Extended Data 6a: the fold change axis of the first gene and the captions name the asterisk (gene DE, edgeR FDR 0.05).
- Extended Data 6b and 6c: blue is positive and red negative, as the DEG counts of figure 3c.
- Extended Data 5e: a key names the dot (the same edit in the screen), the tick and the grey range (the other edits, median and range).
- Text collisions: the asterisks of 4c and Extended Data 6a sit over the bar or the zero line, clear of the edit names; the key of Extended Data 5h moved under the panel, off the bar counts; the fold change note of 3b is written toward the middle of the panel, off the axis; the colour key title of Extended Data 6c sits over its bar; more room between the names of the editing scatters and of 4e.

## 2026-11-11

- Agreed figures rearranged so the panels follow the order the results text cites them; four pages remain. Figure 3 keeps its panels. Figure 4: a, b, the known target events with the gene's expression (from S6c, four genes: TTI1, PHGDH, SUGP1, MAP3K7), d, e. Supplementary figure 3 (Extended Data 5): S3a, S3b, S3c, S3d, S3g, S3i, S3e, S3h, S4b. Supplementary figure 4 (Extended Data 6): the known target events of DLST, TMEM14C, BRD9, SEPTIN6 and SEPTIN2 in the format of figure 4c, S6a, S6b without the edits that have no gene shown and with the gene's event classes as tiles in the class colours instead of text, and the edit features heatmap from S5a, its cells shrunk to fit the height left on the page. Left out: S3f, S3j, S4a, S4c, S4d, S5b and the junction tracks of 4c, since the MAP3K7 acceptor is in figure 4c; the class share tests of S4c stay in the report as a table under Edits by fitness. `agreed_supplementary_figure_5` and `_6` are no longer written.
- Figures 3c and 3h: the colour range spans the correlations between two different edits, rounded out to 0.1, and the diagonal is squished to the top colour. Without a negative pair the scale runs from white at the lowest r to green; with one it is symmetric around 0 (`correlation_fill` in `figures.R`).
- Every panel of the agreed pages is also written as its own file under `figures/agreed_panels/` (`panel_3a` to `panel_ed6d`; 4a and 4b share rows and one file), for assembly outside R. The square-cell heatmaps 3c, 3h, Extended Data 5c, 5f and 6d print one cell at 4 mm.
- `feature_heatmap` and `panel_feature_heatmap` take the cell size and `keys_right`, which stacks the colour keys right of the row names; used for Extended Data 6d. The key titles are 7 pt like the other legend titles.
- `panel_acceptor_logos` takes the widths of its two columns; its titles run over two lines and its asterisks are smaller, so they stay apart when the logos share a row.

## 2026-11-10

- gDNA editing from the CRISPResso2 amplicons of the day 6 samples (umbrella `data/output_df_with_indel_ratio.tsv`, shared by Ab on 2026-11-10): correct edits over the reads CRISPResso2 classified, samples under 3000 aligned reads left out (config `amplicons`). Each RNA library takes the value of its own amplicon sample. It replaces `editing_eff` of the sample sheet in figures 3 and 4, their supplements and `edit_features.tsv`. That column divides by all aligned reads and kept the 4 samples under 3000 reads; edits move by up to 3.8 points (K666R 10.6 to 14.4, from dropping a 101 read sample).
- Agreed figure 3c: the edits clustered on the Pearson correlation of their log2 fold changes over the genes DE in at least one edit, in place of the overlap coefficient, which measured how much of a small DEG set a large one contains (N626D's 267 DEGs sat next to G241ter's 4605). Every edit is placed, P363P and K666R included; the DEGs up and down stay in the margin.
- Agreed supplementary figure 4c, replaced: genes with a DSE that are also DE, observed over expected by chance, per edit and event class, with the edits pooled in a last row (`dse_de_enrichment`, `panel_dse_de_enrichment`). The genes are those edgeR and rMATS both measured in the edit. Splicing calls rise with expression and with the number of events tested in a gene, so the expected count is summed over strata of logCPM deciles by tested events, and the Mantel-Haenszel test uses the same strata; q is BH over the edits of a class. Pooled, 754 genes against 611 expected (odds ratio 1.40, p 4e-13), enriched in every class, retained introns most (145 against 91). It replaces the deltaPSI against fold change scatter, whose sign is a convention of each event class.
- Agreed supplementary figure 6a, replaced: the genes with a DSE that are also DE in the same edit, all known missplicing targets with any such edit and the other genes with at least 3, a dot per gene and edit filled by the fold change, the event classes on the right (`dse_de_genes`, `panel_dse_de_genes`). It replaces the known target A3SS panel. TTI1 (down in 6 edits), PHGDH (down in 4) and SUGP1 (up in 4) lead. Every event behind it is written to `figures/agreed_dse_de_genes.tsv`: edit, gene, gene id, event class and key, deltaPSI, rMATS FDR, log2 fold change, logCPM, edgeR FDR and the known target flag.
- Agreed supplementary figure 6, rearranged around splicing and expression: a, the DSE and DE enrichment grid, moved from 4c; b, the DSE and DE genes; c, new, for TTI1, PHGDH, MAP3K7, BRD9, DLST, SEPTIN6, SUGP1 and SEPTIN2 the class schematic, the PSI of the gene's most often called event per library in the controls and the edits calling it, and the gene's log2 fold change there (`gene_event_usage`, `panel_gene_events`). The notes give the direction of the DSE and DE genes (63% up) and the events shifting toward the nonproductive form (80%, against 70% for the genes with a DSE not DE). Fitness against DSE class shares moves to supplementary figure 4c; the edits by fitness leave the figures and stay in the report.
- Agreed supplementary figure 3b, new: correct edits and indels per edit in the day 6 gDNA amplicons, a bar at the mean and a dot per sample (`panel_amplicon_rates`). It replaces the indel rate placeholder.
- Agreed supplementary figure 3c, new: RNA reads with each edit's base at every edit's site, per library (`panel_site_editing`). At another edit's site 625 of 705 pairs have no read with that base and the rest at most 4, as in the intergenic controls. It replaces the off-target placeholder.
- Agreed figure 3c, replaced: the edits clustered on their DEG overlap, with the dendrogram on the rows as in 3h. The overlap of two edits is the genes DE in both in the same direction over the smaller edit's DEGs, clustered by average linkage on one minus it; edits with fewer than 10 DEGs (P363P, K666R) have no overlap, are grey and join the tree at its root. Right of the grid, each edit's DEGs up and down, shaded by count (`dge_similarity` and `panel_dge_similarity` in `figures.R`). Up is blue and down red. It replaces the pairwise counts with up below the diagonal and down above.
- Agreed supplementary figure 6, new (`agreed_supplementary_figure_6`):
  - a. Known missplicing targets with a called A3SS event in at least 3 edits and DE in at least one: a dot per gene and edit, filled by the gene's fold change, outlined when DE, an asterisk on frameshifting acceptors (`panel_known_target_a3ss_de`). TTI1 is down in all 6 edits with its frameshifting acceptor; MAP3K7 is DE only in K700E.
  - b. Day 19 fitness against the share of each DSE class among the edit's DSEs, one square scatter per class, Spearman rho and permutation p in the strip (`panel_class_share_fitness`). No class share relates to fitness.
  - c. The edits ordered by day 19 fitness with HEAT 4-8 membership, splicing profile, editing, DEG and DSE counts and the class shares, values printed in the cells (`panel_edit_classes`). Fitness is shown as a value, never as a call.
- Agreed figure 4c: MAP3K7, DLST and TMEM14C acceptors, in the order the text names them (draft comment 34). ANKHD1 returns to supplementary figure 4a, which now has four acceptors.
- Supplementary figure 4a: the DLST skipped exon right of the acceptors, as exon inclusion from the junction reads, the inclusion reads halved as rMATS counts them (`skipped_exon_event` in `figures.R`). The read counts move from the axis labels, where they collided, to the notes.

## 2026-11-09

- `figure_candidates.Rmd` and rule `figure_candidates`: candidate panels for the splicing against expression slot, from the `expression_splicing` tables (ADR 0041). C1 is the edits in the plane of the two axes with fitness as the fill, the cross-covariance per axis, the refit over the sequence-placed events alone, fitness against each axis, and the axis weights of events by placement and of genes by set. S1 is both readouts per axis, the permutation null, leave one edit out, the agreement of each rerun, the reruns per analysis, and the same-gene direction by event class. The agreed figures are unchanged.
- Numbers behind the candidates: axis 1 takes 77% of the cross-covariance at permutation p 0.0006 and axis 2 14% at p 0.0008, axis 3 onward is not significant; the 91 sequence-placed events alone give axis 1 at p 0.001 with 95% of the cross-covariance and axis 2 at p 0.67; fitness at day 19 correlates with the axis 2 expression score at Spearman +0.81 and with axis 1 at +0.48; no event class shows the decay direction for genes whose event moves them toward a premature stop, skipped exons included.
- Candidate panel D1 in `figure_candidates.Rmd`, from `dge_sharedness.R`: the DEGs of each edit against the intergenic controls, the number of edits sharing each DEG in the same direction (k), and the DEGs per k against a null that keeps each edit's up and down counts. For the slot of the DEG overlap panel. Source data per DEG and per dot next to the figure. The rule `figure_candidates` now takes the edgeR tables of every edit.
- Numbers behind D1: 608 down and 368 up DEGs are shared by 4 or more edits, against 7.0 and 4.9 expected (permutation p 0.001, 1000 draws); no DEG is shared by more than 10 of the 16 edits; over the DEGs shared by 6 or more edits, K666R (3 DEGs) moves 93% in the shared direction and the synonymous P363P 56%, median logFC 0.004.
- `figure_candidates.Rmd`: fitness is the dropout screen's day 19 log2 fold change, the pinned table figure 4e reads (rule input `fitness`), in place of the feature table's function score, which came from the earlier screen. Depletion is negative on this scale, so the axes correlate at Spearman -0.81 (axis 2) and -0.48 (axis 1): depletion increases with both. The test against the old fitness slope is gone.

## 2026-11-06

- Fitness table from the dropout screen of the umbrella (plattlab/platt_sf3b1_prime_editing, PR 12), in place of Ab's: figure 4e, the agreed figure 4e and the fitness columns of the feature heatmap read it.

## 2026-11-04

- Agreed figure 4: rows of a and b at 2.9 mm and d indented, so every row starts and ends at the same place; e labels respaced; "n. variants" and "n. misspliced known targets" at 7 pt like the other titles.
- Agreed figure 4, assembler's round on the page of report commit 4c0cd7f: 4a cohorts in his order, "(Alsafadi)" replaced by an asterisk explained in the caption, "DSEs", more room between the strip rows, legends "cohort DSEs shared with edit (%)" and "n. shared DSEs"; 4b "n. variants", "n. misspliced known targets" and a key of the event classes; 4c on its own row with DLST, MAP3K7 and ANKHD1, which leaves supplementary figure 4a; the log2 fold change correlation removed; the fitness panel is e, beside d, its key underneath.
- Agreed figure 3 in the assembler's alternative layout: d and e side by side, the class shares on the left with the HEAT panel and the delta PSI matrix right of them; the stop-prone panel moves to supplementary figure 3 as f.
- Agreed figure 3: c legend "# DEGs"; no pegRNA key; the HEAT panel names its x axes under them; the delta PSI correlation as a full matrix, #882D77 to #019E73, its key on the right.
- Agreed figures: the PDFs name the standard Helvetica font.

## 2026-11-03

- Agreed figure 3: a and b shorter, at the panel height a had in round 2; c fills rows 1 and 2; the page 18 mm shorter.
- Agreed figure 3, third round: a and b on one y axis height; d narrower, coloured by pegRNA type, key on its right; f with its axis title next to the axis, "edited (%)" and "# DSEs"; i as wide as one h facet.
- Agreed figure 3 after the assembler's second round: 3a, S3b, 3b and S3d with one pegRNA type key, 3c over 3g beside 3d, 3e and 4c without the regulators. Legends of the class shares and HEAT panels on the right. S3b leaves S3, 3g leaves figure 4.
- Agreed figures: every tag in the top left corner of its panel's area, clear of the panel.
- 3a labels repelled harder.
- `agreed_figures.Rmd`: the panel set agreed with the assembler, as its own report. Figure 3 is 3a, 3b, S3d, 3c, 3d, 3e and 4c; S3 adds the experiment steps, indel and off-target placeholders and DE genes and splicing events against gDNA editing, and drops mixscape; figure 4 is 4a, 4b, 4d, 3f, 3g, its DE genes counterpart and 4e; S4 is S5a, S5b, S4a and S4b; S5 is S6.
- 3d bars aligned with the counts below them.
- 4e labels repelled harder, so none overlap.

## 2026-10-30

- 4c gene counts on the edit's row, right-aligned in two headed columns, all genes and regulators.
- 4e legend order fixed: control ranges, then edit classes.

## 2026-10-29

- Compact layouts: figure 3 in columns, a over c beside b, d beside e, f beside a larger g; 3a axes to 80%; 3e one row per edit along the protein, HEAT 4-8 shaded, group medians dashed.
- 4a legend names the black ring (overlap FDR). S3: mixscape moved to c, beside the editing panels; S3 panels out of the row alignment. S4a in a 3 by 2 grid. Legends inside panels where a corner is empty.
- Every figure 180 mm wide and at most 240 mm tall, text at 6 and 7 pt; `fit_page` stops a render that runs over. Four supplementary figures, S3 to S6, numbered and lettered in the order the story cites them.
- Figure 3b: shared DE genes per edit pair, each edit's own up and down counts beside the grid; the UpSets are removed, since the matrix shows the same pairs. Figure 3 has seven panels, a to g.
- Figure 4 without the feature heatmap; it moves to S6 with the structure distances, the full heatmap in a tab beside it.
- S3: mixscape after the screen concordance. S4: misspliced against DE genes for edits with at least 10 such genes, event sharing, acceptor shifts. S5: acceptor examples, then the logos.
- Figure 3 overlap variant colours shared DE genes by count on a log scale; the overlap coefficient put pairs of one or two genes at the top.
- Clustered and UpSet row order variants removed: edits along the protein everywhere but 3h and S4a. The two variants left sit in tabs beside figures 3 and 4.
- Captions of 3f, 4e and S4b define their terms.
- UpSets on full rows with every intersection of 10 or more genes; the top eight hid most shared sets.
- S3e 20% smaller; S3g four facets per row, three named genes per edit.
- Figure 3 laid out row by row in tag order; 3a 90 mm with every edit named clear of the replicates; 3g legend inside the panel.
- 4f on the full row, column names under the grid, no empty dendrogram room; 4a cohort names vertical; 4c count header; S3d counts right of the ranges; S3e key beside the heatmap.
- S4c: difference logos of K700E and W658C against the background over -30 to +5; A at -15 per edit with the power to detect it by number of gained acceptors.

## 2026-10-28

- Figures follow Alessio's order: one figure 3, S3, figure 4 and S4. Edits along the protein; clustered variants.
- Two UpSets for up and down DE genes; variants with their pairwise overlap and with rows clustered on shared genes. HEAT 4-8 panels as facets. Pair scatters removed.
- Figure 4: cohorts per event class, feature heatmap on a full row. S4: overlap coefficient.
- `gene_concordance_sign_pairs.tsv`: sign agreement of every screen edit against every bulk edit; S3e shows the matched edit against the mismatched range.
- Figure 4e: fitness against DE genes and against splicing events. S4c: K700E cryptic acceptor logo over background.
- 4f trimmed of columns other panels show; the full heatmap is a variant. Fitness-call variants removed.
- Supplementary panels lettered in reading order; draft claims the data do not support listed in the report.
- Captions of five words or fewer per panel. Tests in a collapsed block.
- `index.html`: released or controlled tag per report.
- `slurm/10_render_figures.sh`: figures and index only.

## 2026-10-27

- Figures 3 and 4 after review (ADR 0050). Supplementary figure 3.3 added. Figure N removed.

## 2026-10-14

### Are the screen's clusters real, and what the screen adds

- `workflow/scripts/screen_clusterability.py`: dip test, gap statistic, SigClust per tree split, cell-shuffle and bootstrap nulls; `screen_clusterability` rule writes them under `results/single_cell/clusterability/`
- `workflow/report/similarity.R`: per readout edit profiles, Mantel and partial Mantel, nearest neighbour agreement, PERMANOVA, replicate separation
- `questions.html`: a 2026-10-14 section, one answer per test, screen paths named
- `questions.html`: a conclusion at the end of the section; the truncating and K700E-like classes tested as given with PERMANOVA instead of searched for, and tested for an empty interval along the first component
- `questions.html`: a section of short answers with links to the evidence, and a comparison of the screen with the bulk run against splicing
- `questions.html`: what the first component corresponds to, with the decomposition repeated without the truncating variants; the fraction of the variation each named class accounts for; the heights of the merges near the root, which show a three-way division at the top of the tree; the named classes tested in each of the four readouts
- `questions.html`: pairwise principal component panels with their own axis titles and shares of the variation, a one-dimensional plot of the order along the first component, and a worked example of the sequential fork rule
- `questions.html`: reproducible groups counted only over two members and over the reassigned best, since a group of one or two members keeps them whatever the data; the day 6 group membership of the draft's cNMF groups printed with what each group was left with
- `questions.html`: the section opens with what is measured and a table of its terms, each test states its decision rule, each table is followed by a reading of its own numbers, and the table of all tests sits at the end; the question groups are `clusters`, `agreement`, `readout check` and `draft claims`
- `single_cell.program_betas` and `single_cell.lab_clusters` in the config, read from the lab's seeded run
- `r-diptest` in the report environment
- ADR 0049; `tests/test_screen_clusterability.py`, `tests/test_similarity.py`

## 2026-10-13

### MOFA fits and factor annotation

- `expression.mofa.fits`: one fit per entry; `mofa_no_synonymous.html` projects I641I and P363P (ADR 0047)
- Features counted over the fitted edits; `library_de_calls.tsv`
- `mofa.html`: structural features against every factor, one tab per factor, candidate drivers
- `mofa.html`: tables behind the figures as CSV in `results/reports/tables/<fit>/`
- `mofa.html`: early stop defined; stop-prone against in-frame events and expression shift (ADR 0048)
- `tests/test_mofa_views.py`

### Reports without the alignments

- `slurm/09_reports_render_only.sh`: each report rule planned alone, missing inputs skipped
- `make euler ALLOWED="rule ..."` limits the plan to the named rules

### Report prose

- All Rmd reports: shorter text, per-panel lists, caveats above their figure

## 2026-10-09

### Factor and program scatter plots

- `mofa.html`: edits behind each factor to program correlation, both usage tabs
- Text: how usage is pooled over days and normalized

### Frame-disrupting splicing

- `mofa.html`: genes moved toward stop-prone isoforms per edit (ADR 0046)
- Regulators against other genes, one call per gene, Fisher per edit
- Checks: in-frame events as control, percent by event class, Wilson intervals
- Regulator panel c reads `event_consequence.tsv`: all events, stop-prone only

### SUGP1 interface

- `sf3b1_sugp1_interface.py`: residue and edit distances to SUGP1 (ADR 0045)
- ModelArchive ma-cojyq pinned in `structure.entries`
- `mofa.html`: section SUGP1
- `mofa_report` takes the all-days usage and SUGP1 tables as inputs

### Screen programs and regulators in the MOFA report

- `mofa.html`: screen tree against splicing and expression trees (ADR 0044)
- Program usage against rMATS class shares
- Regulator figures: config list, 15 most correlated per factor
- Paged table of all regulators per factor
- Correlations on a brown to teal key
- Co-clustering percent printed per cell
- Leave-one-edit-out range for tree agreement
- Program usage in tabs: all days, day 6 only
- `cnmf_usage.py`: several days, one assignment table each
- Rule `cnmf_usage_all_days`, `single_cell.guide_assignments_by_day`
- `tests/test_mofa_panels.py`

## 2026-09-28

### Gene level splicing calls

- `significant_events.py`: called events with their gene (ADR 0039)
- `tested_genes.tsv`: genes testable per contrast and class
- Rule `significant_events`, counts equal to `rmats_summary.tsv`
- `event_id` column in `significant_events.tsv`

### Splicing and expression

- `expression_splicing.html`: PLS axes, splicing against expression (ADR 0041)
- `library_psi.py`: per-library PSI, recurrent events
- `event_consequence.py`: CDS frame class per event
- Direct against indirect splicing reruns
- Same-gene decay and regulator enrichment tests
- Within-edit coupling, design degrees of freedom
- cNMF and fitness as external checks

### MOFA2

- `mofa_views.py`, `mofa.html`, untested (ADR 0042)
- Views: expression, regulators, splicing per class
- `mofa.yaml` env, mofapy2 from PyPI

### Split edit Sankey

- Two Sankeys: programs, splicing classes (ADR 0040)
- Lanes coloured by first depleted day
- Programs by centred log ratio, scaled ceiling
- Node order searched at render time
- Stored order table and script removed

## 2026-09-17

### Edit Sankey

- `sankey.R`: one ribbon per edit over screen day, pre-mRNA contact, splicing, cNMF program (ADR 0038)
- Stage titles stagger onto two rows when one is wider than its stage
- `variant_figure_4_sankey`, edits named at the right, K700E outlined
- `sankey_svg`: ribbons grouped per edit, named on hover, no script
- `sankey_node_order.R` writes `config/sankey_node_order.tsv` with wompwomp, run by hand
- `check_sankey_order` stops a render the stored order has gone stale for
- Figures rule reads the order table and `variant_effects.tsv`

## 2026-09-14

### Questions report

- Sections of 2026-09-11 rewritten, shorter
- One table per chunk
- Square print panels in `questions_panels.R`
- Splicing against DGE, matched on expression
- DE and splicing agreement per decile
- Gene sets against decile splicing rate
- `questions_report` reads features, direction, sharing, camera
- Screen paths exempt in `test_report_defaults.py`

### Mixscape challenge

- `mixscape_challenge`: NTC null, three thresholds (ADR 0037)
- `pertpy.yaml`: pertpy 0.10.0 from pip
- numpy, scipy, statsmodels, pyarrow pinned
- torch CPU build
- Pins in `workflow/envs/pins/pertpy.*`
- Optional `single_cell.pertperm_stats`
- Unbuffered script output (`python -u`)
- Screen neighbours used 15 of 50 PCs

### Figure N

- (b) upstream share inside window
- (c) splicing against DE gene Jaccard
- (d) events against pre-mRNA distance
- Freedman-Lane partial permutation test

## 2026-09-11

### Figure N (working title)

- New figure, `figure_n`, six panels answering the HEAT 4-8 and severity questions raised in review: (a) A3SS share of called events, HEAT 4-8 against the rest of the protein (Wilcoxon); (b) share of A3SS calls at the upstream acceptor; (c) splicing similarity against cNMF usage similarity; (d) HEAT 4-8 pairs against distance to the pre-mRNA; (e) splicing events called against DE genes called; (f) splicing events called against the fitness score at day 19, both with a partial Spearman holding gDNA editing efficiency fixed. Panels b to d were replaced on 2026-09-14
- `correlations.R`: `partial_spearman_permutation_p` and `mantel_spearman`, the permutation tests the new panels need; every test in the figure uses a permutation p, not an asymptotic one, at this sample size (13 to 16 edits)
- The HEAT 4-8 window used is the literature one (605-797, from the repeat table), not the UniProt-window `heat_4_8` config value
- `assembled_figures.Rmd` now sources `correlations.R`, which it did not before

### Figure 4 alternative and HEAT repeats

- New variant, `variant_figure_4_transcriptome_only`: the edits with a transcriptome effect and no fitness call (L544P, A708V, G915R, A1076V, R739G, N626D, K666R), closing on why the method is needed
- Reuses the detection map and the fitness against transcriptome panel; adds a fitness by day panel and one acceptor-use track per transcriptome-only edit
- Caption flags the low gDNA editing of N626D and K666R and W658C's significant depletion slope despite no fitness call
- `sf3b1_heat_repeats.py` pairs the SF3B1 helices of one PDB entry into the 20 HEAT repeats of Cretu et al. 2016, anchored at H4 (Zhang et al. 2023) and checked against the H9, H11, H12 anchors of Seiler et al. 2018
- Figure 4a and its variants draw the 20 repeats, H4 to H8 shaded purple and H9 to H12 gold, instead of the 11 UniProt annotates
- The structure report bands the same 20 repeats behind every residue axis and adds a table pairing each repeat to its helices and edits
- The PyMOL script tints the cartoon by repeat and labels each one

### Figure panels

- Figure 4c caption defines every column; the burial column is labelled by its C-alpha count
- Supplementary 3.3 is 3.2d; three supplements: 3.1, 3.2 and 4.1
- Figure 4c cohort columns get their own key, the blues of 3i over 0 to 30%
- Supplementary 4.1a drops the significance outline: the permutation null calls one shared event enriched
- 3i puts splicing events on the upper strip, clear of the h tag
- 3.2b puts the same sign share back on x, the count as dot size and label; the log count axis read as a share
- 3f draws acceptor use per library from the junction tracks
- The share of reads at the upstream acceptor, controls against the edit
- A schematic names the shift between the acceptors
- Sashimi drawing dropped; the rmats2sashimiplot PDFs are still copied
- 3b is square and its axis names the mixscape call
- 3d reads bulk and screen concordance
- Supplementary 3.1 keeps design, false calls, counts, SF3B1 and read sets
- 3.2b runs the genes called on both platforms on a log axis
- 3.3 cells are 6 mm wide, so the values fit
- Figure 4c cohort columns are the share of the cohort's events the edit calls
- Same measure as 3i, replacing the overlap coefficient; edit_features writes cohort_share_max
- Gene sets are named enriched gene sets
- Four supplements: 3.1 to 3.3 and 4.1
- 4.1 gathers sharing, shift, distances and the branch point track
- Its Jaccard cells are absolute, so the values fit
- The rest are variants, named after their parent figure
- Figure 3j steps in from its tag
- reports.smk and the Rmd must name the same figures

## 2026-09-10

### Figure panels

- Arcs are the junctions joining the event
- Coverage is drawn in steps, one per bin
- Figure 3 reads schematic and sashimi first
- Panels are lettered in reading order
- 3c is linear, the most DE genes first
- 3c and 3d run their edits along x
- 3d draws a thinner mismatched range
- 3i colours the cohort's events recovered
- Dot size is the shared count
- Cohorts under 50 tested events leave 3i
- They stay in supplementary 3.3
- 3j counts the literature genes per edit
- Bars above count the edits per gene
- The render stops when two tables disagree
- Figure 3 against the feature table, per edit
- rmats_summary against the MATS calls, per class
- A sashimi event must be called and read
- Tables under the figures trace the numbers
- 4a dots share one count scale
- 4c shows values in their own units
- One colour key per unit, under the grid
- The PCA names the columns it drops
- The font is Helvetica, else Liberation Sans
- The report env ships Liberation Sans
- Euler drew DejaVu Sans, wider than the layouts

## 2026-09-09

### Figure panels

- Sashimi panels are drawn by the report
- sashimi_tracks.py reads the merged BAMs
- Through the reader of rmats2sashimiplot
- One window per chosen event, per library
- Coverage in bins, junctions with unique reads
- Three small tables replace the rasters
- The rule runs in the sashimi env
- Figure 3i holds three, supplementary 3.2c four
- Gene models are boxes on a line
- Supplementary 3.1f shows SF3B1 expression
- Only the truncation moves it
- Figure 3g and 3h swap places
- Cohort labels carry carriers and events
- Splicing events are named as such

- Every heatmap cell is 3 mm
- Layouts set panel areas in absolute units
- One axis text size, one label size
- Sashimi panels leave the assembled figures
- Their vector pdfs stay beside the figures
- The newer Euler sashimis are pulled
- Cohort labels carry carriers, not events
- Every edit is named on the curve
- Unmodelled edits sit on the axis, open
- Supplementary 3.2b runs along the protein
- Figure 3 has eight panels

- Figure 3e is readable again, not square
- 17 rows against 5 columns cannot be
- Figure 3d shrinks so e breathes
- Supplementary 3.1d labels every edit
- Supplementary 4d counts read upward
- Supplementary 4e names the edits below
- Residue numbers move to the top track

- The figure 3 supplement splits in two
- 3.1 carries the design and the thresholds
- 3.2 carries the readouts and the companions
- The cohort and literature panels move there
- Supplementary 4 keeps sharing, direction and structure
- Supplementary 4a and 4b split the matrix
- One panel per readout, values and counts
- Figure 4a prints the Jaccard alone
- Percent is written as its symbol
- Heatmap cells are square, with values
- Cohort labels carry their own event count
- The cohort axis reads change, cohort
- Sashimi panels are drawn from the pdf
- Supplementary sashimis are two by two
- The allele plot names its six outliers
- UpSet bars and set sizes carry n

- Figure 3c reads the tables on disk
- optional_table takes an existing file
- Figure 3d names each class above it
- Figure 3h grid and axis are lighter
- Figure 4a prints values in the cells
- Similarity below the diagonal, shared counts above
- The diagonal carries the edit's own set
- Supplementary 4c is four protein tracks
- Distance, RNA contacts, editing, DE genes, events
- The background gains RNA distances
- sf3b1_placement declares its script
- Supplementary 4d splits by literature gene
- Each edit's set size sits right
- Supplementary 4f reads A3SS only
- deltaPSI has one meaning within a class
- Supplementary 4 follows figure 4's order
- Supplementary 3 stacks the two small panels
- The index lists the manuscript figures first
- A metadata row may be a URL
- The screen reanalysis is linked from there

- Figure 3c ordered by rho
- Filled where it beats every mismatch
- Figure 3e labels follow the tile luminance
- Figure 3f totals read n = count
- Figure 3h carries class composition
- One pie per literature gene and edit
- Its radius grows with the events there
- Bars above carry each edit's whole set
- The deltaPSI heatmap moves to supplementary 4f
- Supplementary 4e is an UpSet
- Supplementary 3 leads with design and thresholds
- Its concordance scatter takes every edit
- Small translucent points, literature drawn last
- Direction agreement added as supplementary 3g
- The schematic names the replicate structure
- Its two columns no longer overlap

### Fixed

- Figures missing from the assembled figures page
- pandoc resolves images from the Rmd directory
- save_figure now returns an absolute path
- slurm/08 rejected every plan carrying priority_only=false
- grep -q under pipefail returns 141
- Guards read the plan from a herestring
- test_no_guard_pipes_into_grep_q forbids the pattern
- Job 13370671 exited there before any report

## 2026-09-08

### Assembled figures

- assembled_figures.Rmd draws figures 3 and 4
- A supplement to each, A4, print theme
- PDF, SVG and PNG under results/reports/figures
- The page shows the PNG
- Captions link the vector files
- figures.R holds the panel functions
- An absent table draws a placeholder
- qc-report.yaml gains svglite and ggrastr
- Cohort sample distances rewritten
- The Alsafadi block was support, not biology
- Its tumours carry 20 of 319 events
- Distances now on 194 quantified TCGA events
- Five cohorts, ten carriers or more
- Distance to the K700E mean per cohort
- Carrier heatmap and MDS, helpers in cohort_distances.R
- README cut to diagrams and essentials
- Cluster and openBIS docs cut hard
- Paths, hostnames, quotas and names removed

### Every sample on the shared splicing events

- sample_embedding.py places every sample on shared events
- TCGA, uveal, CLL and HAP1 libraries
- Standardized PSI deviations from each wild type
- ADR 0035
- spladder_catalogue.py writes four classes as six boundaries
- Coordinate conventions re-measured per source and strand
- Carriers are single missense SF3B1 mutators
- Truncations and double mutants stay out
- Uncentred PCA on all, tumours, libraries
- Rank correlation, cosine and signature score
- AUC against permutation and sign flip nulls
- The rank correlation is the headline
- A few strong acceptors dominate a cosine
- embedding_power.py plants patterns into wild type tumours
- Recovery across strengths, group sizes and cohorts
- Breast K700E, uveal R625 follow HEAT 4-8
- Skin R625 too, AUC 0.99 to 1.00
- Both nulls cleared
- Flat against T358A, G915R and G241ter
- Bladder E902K follows A708V alone
- cohort_sharing.py compares pairs inside the shared universe
- A hypergeometric null replaces the shifted one
- The old null called almost every pair
- Edits enter with all four classes
- TCGA enters through the lifted catalogue
- Uveal split by residue, CLL 337 events
- The Seiler junctions are out
- spladder_events.py keys events on the lifted catalogue
- The per-cohort site BED is gone
- Embedding panels label every edit
- One legend, the cohort named prime editing
- Heatmaps annotate K700E and HEAT 4-8
- The tree is cut into labelled clusters
- A score distribution supports the saturated AUCs
- "allele" is "variant" in the catalogue
- "this project" is "prime editing" throughout
- The cohort report gains the embedding panels
- Cosine and deviation heatmaps, AUC matrices
- Nearest edit tables and recovery curves
- ADR 0033 and ADR 0034 written
- slurm/04 asks for structure_all as well
- slurm/08 builds those targets, nothing forced
- It refuses a plan without priority_only=false
- It exits when the tree is current

## 2026-09-07

### Published cohorts

- xlsx.py holds the shared spreadsheet reader
- tang_supplement.py and seiler_supplement.py import it
- seiler_supplement.py reads Seiler 2018, Cell Rep 23:282-296
- 302 SF3B1 calls in 268 patients
- Tumour type, residue and competing acceptor pairs
- ADR 0032
- A pair shares a donor
- Every flagged row must yield a partner
- Coordinates stay GRCh37, no liftover
- Only direction and shift distance are read
- acceptor_direction_profile.py puts every source on one scale
- Upstream fraction, Wilson interval, Fisher without scipy
- HEAT 4-8 gain upstream, 82 percent
- Over 403 window pairs
- Uveal 71 percent R625, 68 K666
- CLL 88 percent at K700E
- E902K goes the other way, 33 percent
- Four other splicing factors sit at 50
- Seven edited residues are mutated in nobody
- Alleles differ where a residue is mutated
- All 17 K700 calls are K-E
- No K666 call is K to R
- Only single-call patients read, 241 of 268
- One stomach tumour carries five missense changes
- uv_cll_comparison is renamed cohort_comparison
- It gains a pan-cancer section
- Rule, index, README and scripts follow

### Structure

- sf3b1_mutant_shift.py superposes a mutant on 9K1R
- Kabsch on the shared C-alpha atoms
- Residue and nucleotide displacement, tract exit angle
- Distances to the intron and the tract
- The mutant must match UniProt elsewhere
- The branch point must reach the pocket
- The RMSD must stay under a ceiling
- ADR 0031
- The branch point is searched in 9K1R
- A36 and A38 sit within 4 A
- PHF5A Y36 stacks on A36 alone
- K700E (9K1W) superposes at 0.91 A
- Over 808 residues; R625H (9K1Y) at 1.02
- The branch point moves under 0.5 A
- The tract moves 1.7 to 7.9 A
- Its exit turns 44 degrees in K700E
- 24 degrees in R625H
- K700E loses K700, T703 and I704
- It gains E783 and R828, HEAT 6-8
- K741 keeps contact and K666 approaches
- R625H moves onto the HEAT 4 face
- sf3b1_mutant_structures.html renders on a laptop
- It reads PDB, UniProt and conditions

## 2026-09-04

### Answers to the follow-up questions of 2026-09-03

- docs/answers/2026-09-03-follow-up.md carries the prose per question
- Each answer points at its report section
- README diagrams carry the new rules
- config/reports.tsv describes the new sections

### Splicing

- acceptor_direction.py: A3SS events by acceptor direction
- Shift, window and annotation of both sites
- The lost site's annotation guards the coordinates
- ADR 0028
- junction_stats.py keeps downstream competing acceptors too
- alignment_qc draws both directions
- HEAT 4-8: 76 to 88 percent upstream
- G915R has 10 window events, 9 downstream
- A1076V has three, all downstream
- No test on those counts
- logo_information.py: a bits logo is biased upward
- Roughly (K-1)/(2 n ln 2) per position
- The fewest events drew the tallest logos
- Totals rank at Spearman -0.93 against windows
- ADR 0024
- No logo clears the leave-one-out null
- K666R is the smallest, q 0.21
- Rarefying to 12 windows leaves -0.36
- Miller-Madow alone undercorrects at that n
- A per position null uses each composition
- Clearing positions run with the window count
- 0.78, a power ranking, said so
- event_sharing.py: Jaccard, ceiling and overlap coefficient
- The null draws each edit's observed size
- ADR 0025
- 57 of 105 pairs share above chance
- The tree separates seven edits, cophenetic 0.97
- K666R's 126 events sit inside K700E's 947
- Rarefying both lists is recorded as wrong
- It discards events that could be shared
- acceptor_rmats_overlap.py: 86 percent are junction pairs
- 75 percent of 25924 pairs are A3SS
- ADR 0026
- The STAR against rMATS offset is measured
- Zero on plus, two on minus
- The script refuses when no offset wins

### Structure

- mmcif.py reads atoms and chains, no library
- sf3b1_structure.py places edits in 5IFE, 9K1R, 6FF7
- Against the branch point, RNA and partners
- Residues checked against UniProt O75533
- The adenosine comes from pocket geometry
- ADR 0029
- A1076V and A1190E line the pocket
- 7.0 and 7.4 A in 9K1R
- Both are middling on every readout
- K700E, K741E and N626D contact the intron
- At 3 to 4 A
- K666R and W658C line it
- Intron distance ranks the edits by effect
- Spearman -0.54 to -0.60
- Adenosine distance ranks them the other way
- 6FF7 places them 34 to 47 A
- It models 48 nucleotides, no upstream intron
- 9K1R gives 3 to 11 A
- The report shows both entries
- Each pair carries its midpoint RNA distance
- G915R and A1076V face across 26 A
- No modelled RNA lies between them
- acceptor_tract.py measures the tract under moved acceptors
- Against the acceptors tested and untouched
- It tests the Zhang 2025 mechanism
- Two backgrounds and a label permutation
- ADR 0031
- The prediction fails, the deficit is generic
- -0.17 for G241ter over 427 events
- -0.03 for K700E over 363
- The largest values have the fewest calls
- Section 6 calls the correlation circular
- The near-RNA edits are the published hotspots
- sf3b1_structure.html asks nine questions in order
- From sequence position to facing edits
- Joined to this run's readouts
- sf3b1_pymol.py writes the colouring per entry
- The report exports a print figure
- UniProt is committed at version 227
- Both mmCIFs are pinned by checksum

### Expression and the screen

- Neither count tracks the editing efficiency
- Spearman 0.25 and 0.07 over 16 edits
- The RNA allele fraction sits beside gDNA
- They agree except at G241ter
- 29 percent of DNA, 3 of RNA
- Depth sits there too, event count 0.39
- rho tracks the size of the response
- 0.82 against the DE gene count
- Not how much was edited
- Variants cluster on the responsive gene set
- The closest pairs are HEAT 4-8 residues
- gene_concordance.py writes both platforms' fold changes
- The report no longer rebuilds it

### Single cell

- cnmf_provenance.py checks the top gene ranking
- z-scored spectra, 15 programs, depth 30
- The raw loadings share at most 15
- ADR 0016
- The mapping is pinned in order
- Usage rows are checked to sum

### Layout

- check_hollow_directories.py refuses an empty directory output
- That is what the purge leaves
- slurm/07 runs it before planning
- test_directory_outputs keeps the pattern list current
- STAR index rules declare SAindex instead
- The purge had emptied both index directories
- Snakemake read them as present
- Every first pass failed, no genome
- slurm/07_full_rerun_durable.sh runs everything from the download
- It refuses a durable root on scratch
- It names earlier durable subtrees there
- star_log_copy puts every STAR log under qc
- The QC reports read project storage
- A durable_paths list splits the outputs
- results() in the Snakefile resolves them
- make publish and publish_dir are gone
- ADR 0027
- Durable: expression, qc, single_cell, reports, hub
- Also splicing/rmats and every log
- Scratch: BAMs, coverage and rMATS prep
- test_durable_paths formats the plan against another root
- It checks where every output resolved
- Without BAMs the reports plan five jobs
- The purge exposure was tables, not BAMs

### Reports

- correlations.R holds the shared correlation helpers
- Two reports dropped their own copies
- square moved into theme.R
- Five reports had defined it


## 2026-09-02

### Literature comparison

- CLL acceptors matched on the far site
- That site is not the cryptic one
- The near site gives 4 of 17
- ADR 0023
- Acceptors are named by donor distance
- Not by the sheet's headers
- Both are in GENCODE on 27 pairs
- Supplementary Data 3 parsed, 337 events
- It carries per-sample PSI
- Supplementary Data 2 parsed, 326699 isoform models
- They give 157949 detected acceptors
- CLL detection tested against the rMATS non-calls
- 10.4 against 13.9 percent, Fisher 0.92
- Residue matched test on UV, p 0.758
- Exact over 120 relabellings, two tumours
- K700E against the rest, odds ratio 0.96
- The shifted null runs per edit too
- K700E supplies 136 of 154 acceptors
- The pooled row followed that one edit
- Acceptor comparisons are keyed on strand
- xlsx cells are placed by reference
- A row omits its empty cells
- SDRF counts corrected: 14 R625, 2 K666
- Two Rmds defaulted to the pre-stringency copy
- Their rule passes the configured one
- test_report_defaults asserts each declared path matches
- Snakemake resolves them, not the expressions
- slurm/06_literature_report_only.sh builds without snakemake
- For a plan reaching purged inputs
- test_report_params checks every param an sbatch passes
- An omitted one takes the Rmd default
- slurm/05_literature_rerun.sh submits this arm alone
- It forces cll_events after a script change
- The script names its inputs first
- Scratch is purged at 15 days

## 2026-08-28

### Single cell

- cNMF rule stopped passing an unused palette
- conditions.R dropped from its inputs
- severity renamed pc1_score, the name asserted meaning
- Scree and PC1 against PC2 shown
- PC1 loadings tabled, the contrast stays visible
- Clearing the null does not prove specificity
- Concordance matrix ordered along the protein
- PC1 is the edit's overall bulk response
- rho 0.88, 0.71, 0.65, ADR 0022

### Reports

- index.html lists the reports, grouped by config/reports.tsv
- cryptic_acceptors renamed cryptic_acceptor_logos
- splicing_sharing renamed splicing_event_overlaps_across_edits
- Axes and legends name Spearman rho
- Units added in three reports
- Section headers and figure titles are nouns
- Ternary dropped from the integration report
- control against control named on the grid
- The literature gene list is identified
- Events per edit sized by edit count

### Tests

- Render params checked against the Rmd YAML
- build_reports_index covered, including an unbuilt row

## 2026-08-27

### Single cell

- cNMF cut to three figures, ADR 0020
- Expression matched random sets as null
- Screen against bulk without the severity score
- mixscape subset out of bulk comparisons
- Every figure carries its defect above
- Circular marker sets named, ADR 0016
- Gene concordance, screen against bulk, ADR 0021
- Mismatched screen and bulk pairs as null
- Direction agreement on genes both platforms called
- Screen expression tables read and checksummed

### Docs

- README links the CI test suite

## 2026-08-26

### Reports

- rmarkdown output path built and tested
- normalizePath left it relative until rendering
- Uveal SDRF read past duplicate columns
- genome_tracks dropped for the sashimi report
- UCSC coverage link per drawn event
- Calibration headers are nouns, panels squared
- Square panels through the cNMF report

### Splicing

- Acceptor logos in bits and percent
- Real offsets on the logo axis
- Jensen-Shannon distance between acceptor profiles, ADR 0015
- Rarefied to a common window count
- Composition corrected distance and resampling floor

### Single cell

- cNMF programs named from marker sets
- Program gene sets scored in bulk
- Screen and bulk effects against cryptic count
- Report split: screen quality, bulk recovery
- Screen and bulk names joined by table

### Published data

- literature_comparison renamed uv_cll_comparison, ADR 0017
- UV and CLL named on every axis
- Shared acceptors against a position-shifted null
- Signed rank on UV, Mann-Whitney on shared
- 128 of 154 shared with UV
- None with CLL

### Reports, third pass

- programme renamed program in files and columns
- Program short name in three tables
- Pooled logos dropped from the cryptic report
- Section headers and plot titles are nouns
- Shared acceptors counted once each
- Percent shared beside the count
- Jittered points under the UV dPSI boxplot
- CLL read from Supplementary Data 10
- UV genotypes sourced to the E-MTAB-4097 SDRF
- rho is program effect against cryptic count

### Reports, second pass

- Selection funnel per edit: tested, called, window
- Program genes as a dot plot
- Cryptic acceptors marked on the same genes
- UV, CLL and comparisons are separate parts
- Residue matched concordance, K666R against K666
- Each test states its question and outcome
- Program usage defined at first use
- Intergenic controls grouped, not ranked
- mixscape effects centred on the subset mean

### Figures

- Figure heights computed from the panel count
- panel_height and row_height in theme.R, tested
- Correlations return NA below four points
- An empty screen against bulk join fails

### Documentation

- Report prose cut 15 to 18 percent
- ADR 0019, three cryptic threshold sets
- ADR 0018 records the screen's own analysis
- ADR 0014 records the report set

### Environments

- liftover carries python, liftover_pairs.py runs in it
- liftover pin re-solved
- tracks-report removed with the Gviz report

## 2026-08-25

### Splicing

- Cryptic 3 prime acceptor rules and report
- Early A3SS events selected by shift
- Sequence logos against canonical and background
- AG rate guards the window coordinates
- getfasta -nameOnly, -name appends coordinates
- An empty sequence join now fails
- Full cstat sweep read on A3SS
- cstat below 0.02 rejected, ADR 0009

### Single cell

- Rules reading the cNMF screen outputs
- Program usage against sampling noise and fitness
- cNMF demoted to diagnostic, ADR 0011
- Both cell subsets reported, each biased
- Baseline md5 for every external input
- Warns on a changed upstream file

### Published data

- Uveal junctions, Alsafadi 2016 Nat Commun 7:10615
- Reanalysed from ArrayExpress E-MTAB-4097, hg19
- Competing acceptor pairs from TopHat output
- Splice sites lifted singly, spacing verified
- CLL events, Tang 2020 Nat Commun 11:1438
- Read from Supplementary Data 10, hg38
- GENCODE background separated from CLL rows
- Literature comparison report, ADR 0013

### Documentation

- Rules and analysis mermaids cover new arms
- make dry prints every shell command
- make slurm-dry replaces euler-dry, aliased

### Environments

- bedtools needs bioconda in utils.yaml
- Every dependency names its own channel
- Explicit pins for every rule env
- Every env solves with its declared channels

### Continuous integration

- Integration tests named one by one
- Slowest unit tests reported by duration

### Checks

- Static check on rule shell placeholders
- Catches a param renamed without its shell
- Optional arms planned in the suite

### Euler

- New 04 script runs everything
- Single cell paths in config.euler.yaml
- Metadata fetched at a pinned commit
- Metadata over https, ssh unreachable there
- A token is asked only when needed
- Pinned files land under their commit
- Report headers link the exact commit
- No lasting umbrella checkout on scratch
- Rules drop when their inputs are absent
- Array submission on again, ADR 0012
- Slurm plugin pinned at c3f5e584
- array-check now refuses on either defect
- Plugin install procedure documented in euler.md

### Elsewhere

- Metadata provenance stamped into report headers
- Published data cited before any figure
- Four new architecture decision records
