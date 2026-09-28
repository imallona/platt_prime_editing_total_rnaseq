# ADR 0038: edit Sankey and its stored node order

Status: superseded by ADR 0040
Date: 2026-09-17

## Context

Figure 4 shows each readout of an edit against the others one pair at a time: the detection map, fitness against transcriptome, the feature heatmap. None of them shows the joint partition, which is the question of whether the edits the screen calls depleted are also the ones sharing a cNMF program and a splicing class.

The three partitions are already in `results/reports/edit_features.tsv` (ADR 0036). The per-day fitness call is not: the feature table keeps `fitness_first_day` and `fitness_called`, and the screen's own per-day `depleted` flag is in `config/dropout_screen/variant_effects.tsv`.

Over the 16 edits of this run depletion is monotone, so the six day stages draw a staircase and carry nothing `fitness_first_day` does not. That holds for these edits and is not a property the screen guarantees, so the figure reads the per-day flag rather than expanding the first day forward.

The cNMF stage spreads 16 edits over 8 programs, 1 to 3 each. In level order the three-stage graph has 71 edge crossings and the figure is unreadable.

`wompwomp` (CRAN 0.99.0, MIT) solves that ordering. `sort_to_uncross` cuts the crossings to 25. Two limits: its `fixed_column` pins where a stage sits among the stages and not the order of its levels, so the day stage comes back out of screen order; and its tsp solver is randomised, giving 25 to 34 crossings over five seeds. It is not on conda-forge and its `neighbornet` method loads reticulate.

`ggiraph` would make the ribbons answer which edit they carry. 0.9 needs ggplot2 4.0, which would move every figure in this report off the 3.5 its layouts are measured under, and 0.8.12 calls `from_theme` and fails against 3.5.

## Decision

`workflow/report/sankey.R` draws the Sankey with ggplot2 alone: one ribbon per edit, all of the same width, so a node is as tall as the edits it holds. Coordinates are page millimetres under `coord_fixed` and the panel returns its extent as the `sankey_mm` attribute, for the absolute patchwork slot the assembled figures use.

The stages are the screen's call at each of its days, the distance from the edited residue to the nearest pre-mRNA atom, the dominant splicing class, and the cNMF program.

The distance is cut at 5 Angstrom, a contact and not a quantile. A second cut further out would be arbitrary: the values run 3.2 to 19 with nothing between 11 and 17 to divide on. `structure_pre_mrna_a` is used and not `structure_branch_point_a`. For A1076V and A1190E the nearest pre-mRNA atom is the branch point adenine and the two columns are equal, while K700E is 3.2 Angstrom from the pre-mRNA and 54.5 from the branch point; those are contacts with different parts of the intron, and the branch point column would hide the split. The four edits inside the contact are the four upstream A3SS ones, which is four observations and a display rather than a test.

The cNMF program is last, after splicing. Reading structure, then the splicing the contact changes, then the cell state that follows, matches the order of the mechanism, and it puts the edit names beside their program block so the last gap crosses nothing. It costs 6 crossings against the program in the middle, 111 against 105.

The DE counts are left out: `de_called` is TRUE for 15 of the 16 edits and is not a partition, and binning `de_total` needs a cut the table does not carry.

`workflow/scripts/sankey_node_order.R` runs wompwomp by hand and writes the node order to `config/sankey_node_order.tsv`. No rule runs it. The report reads the table, so the cluster gains no dependency and the figure does not move under a different seed. The day stages keep their reading order and are not written out.

`sankey_svg` writes the same geometry as an SVG whose ribbons are grouped per edit, with the edit and its node at every stage in a `title` element and the dimming as a CSS rule on the hovered group's siblings. The html carries it beside the static figure; the page needs no script.

`check_sankey_order` stops the render when the stored order does not name a level the figure draws.

## Consequences

The order table goes stale when the feature table gains an edit or a cNMF program is relabelled. The check catches that at render time and the fix is to rerun the script on a machine with wompwomp.

The figure is a variant of figure 4, not a panel of it: `variant_figure_4_sankey` in `FIGURE_NAMES`.

`panel_edit_sankey` takes `fitness` as `all`, `first` or `called`, which is how the preview ladder shows the same edits over three to nine stages. The report builds the `all` form.

The ladder is published at http://platt-bioinfo.ethz.ch/reports/sf3b1_sankey/index.html, behind the lab password, from `/local0/platt/sf3b1/sankey_preview` on bs-platt03 through `/var/www/reports/sf3b1_sankey`. It sits beside `/local0/platt/sf3b1/reports` rather than inside it, so the sync from Euler cannot overwrite it. No rule builds or deploys it: the pages were made by hand and do not follow the tables. Only `variant_figure_4_sankey` inside `assembled_figures.html` does.

On 2026-09-17, against `results-euler/reports/edit_features.tsv`: 111 crossings from the stored order against 137 in level order.
