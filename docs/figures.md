# Rendering the manuscript figures outside the workflow

The `agreed_figures` rule is the real path: it renders `workflow/report/agreed_figures.Rmd` and writes every panel under `results/reports/figures/agreed_panels/`. Everything here is for redrawing those panels from a results tree that already exists, when rerunning the workflow is not worth it.

## Knit the panels

```
Rscript workflow/scripts/render_figures_locally.R --data <tree> --out <dir>
```

`<tree>` holds `results/` and `resources/` as a run wrote them. The umbrella tables (amplicons, fitness, mixscape) sit under `resources/umbrella_metadata/<short sha>/`, named by `umbrella_metadata.commit` of `config/config.yaml`; pass another with `--umbrella`.

The script sets every parameter the Rmd declares, which matters: a parameter left out falls back to the Rmd default, a path relative to a results tree that is not there, and the panel becomes a "not available" placeholder with no error. Panels 3d and Extended Data 5e come from the single cell screen and go quiet this way. `tests/test_render_figures_locally.py` keeps the parameter list equal to the Rmd's, and the script warns for each input it cannot find.

Mixing trees fails louder: `check_figure_against_features` stops the render when `results/reports/edit_features.tsv` disagrees with the expression or amplicon tables, which is what happens when the feature table comes from an older run than the rest.

## Place the panels on their pages

```
python workflow/scripts/assemble_page.py \
    --layout config/figure_3_layout.tsv \
    --panels <dir>/figures/agreed_panels \
    --page-mm 180 172.5 \
    --out <dir>/figure_3
```

Page sizes: figure 3 180 x 172.5 mm, figure 4 180 x 214 mm, Extended Data 5 210 x 178.7 mm, Extended Data 6 210 x 297 mm. The Extended Data pages are 210 mm wide because the assembler's pages are.

It needs `pdflatex`, `pdfcrop`, `gs`, `pdfinfo`, `pdftoppm` and Pillow. Ghostscript runs in its own sandbox and refuses files outside the working directory, so run it from a plain directory rather than a hidden or temporary one, or it stops with `undefinedfilename` and `Permission denied`.
