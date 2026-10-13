# ADR 0038: edit Sankey and its stored node order

Status: superseded by ADR 0040
Date: 2026-09-17

## Context

- Figure 4 compares an edit's readouts one pair at a time. Missing: the joint partition of screen depletion, cNMF program and splicing class.
- The partitions are in `results/reports/edit_features.tsv` (ADR 0036), with `fitness_first_day` and `fitness_called`. The screen's per-day `depleted` flag is in `config/dropout_screen/variant_effects.tsv`.
- Over the 16 edits of this run depletion is monotone, so the six day stages add nothing to `fitness_first_day`. The screen does not guarantee this, so the figure reads the per-day flag.
- The cNMF stage has 16 edits over 8 programs, 1 to 3 each. In level order the three-stage graph has 71 edge crossings.
- `wompwomp` (CRAN 0.99.0, MIT): `sort_to_uncross` reduces the crossings to 25. Limits: `fixed_column` fixes the position of a stage and leaves the order of its levels free, so the day stage is returned out of screen order; the tsp solver is randomised, 25 to 34 crossings over five seeds; it is not on conda-forge; its `neighbornet` method loads reticulate.
- `ggiraph`, for ribbons identifying their edit: 0.9 needs ggplot2 4.0, while the figure layouts of this report are measured under 3.5; 0.8.12 calls `from_theme` and fails against 3.5.

## Decision

- `workflow/report/sankey.R` draws the Sankey with ggplot2 alone: one ribbon per edit, equal widths. Coordinates are page millimetres under `coord_fixed`. The panel returns its extent as the `sankey_mm` attribute, for the absolute patchwork slot of the assembled figures.
- Stages: the screen's call at each of its days, the distance from the edited residue to the nearest pre-mRNA atom, the dominant splicing class, the cNMF program.
- Distance cut: 5 Angstrom, a contact. The values run 3.2 to 19 with none between 11 and 17, so a second cut would be arbitrary.
- Distance column: `structure_pre_mrna_a`. `structure_branch_point_a` would remove the split: K700E is 3.2 Angstrom from the pre-mRNA and 54.5 from the branch point. For A1076V and A1190E the nearest pre-mRNA atom is the branch point adenine and the two columns are equal.
- The four edits inside the contact are the four upstream A3SS ones: four observations, a display and no test.
- cNMF program last, after splicing: the order of the mechanism, with the edit names beside their program and no crossing in the last gap. 6 more crossings than with the program in the middle, 111 against 105.
- DE counts left out: `de_called` is TRUE for 15 of the 16 edits, and binning `de_total` needs a cut absent from the table.
- `workflow/scripts/sankey_node_order.R` runs wompwomp by hand and writes `config/sankey_node_order.tsv`. No rule runs it. The report reads the table: no cluster dependency, and the same figure under any seed. Day stages are not written.
- `sankey_svg` writes the same geometry as an SVG beside the static figure: ribbons grouped per edit, a `title` element per ribbon, dimming on hover by a CSS rule, no script.
- `check_sankey_order` stops the render when a drawn level is missing from the stored order.

## Consequences

- The order table goes stale when the feature table gains an edit or a cNMF program is relabelled. The fix is a rerun of the script on a machine with wompwomp.
- The figure is a variant of figure 4: `variant_figure_4_sankey` in `FIGURE_NAMES`.
- `panel_edit_sankey` takes `fitness` as `all`, `first` or `called`, giving the three to nine stages of the preview ladder. The report builds the `all` form.
- The ladder is at http://platt-bioinfo.ethz.ch/reports/sf3b1_sankey/index.html, behind the lab password, from `/local0/platt/sf3b1/sankey_preview` on bs-platt03 through `/var/www/reports/sf3b1_sankey`. It is beside `/local0/platt/sf3b1/reports`, where the sync from Euler cannot overwrite it. Its pages were made by hand, with no rule, and do not follow the tables. Only `variant_figure_4_sankey` inside `assembled_figures.html` does.
- 2026-09-17, against `results-euler/reports/edit_features.tsv`: 111 crossings from the stored order against 137 in level order.
