# The lab ggplot themes, so a figure here and a figure in a manuscript panel
# look the same.
#
# The reports render to HTML and use markdown_theme, whose sizes are legible on
# screen. custom_theme and its variants are sized for print and are kept here
# for figures exported for a paper.

# Helvetica where it is installed, else the first metric compatible substitute
# found. Liberation Sans comes second because the report env ships it
# (qc-report.post-deploy.sh), so the laptop and Euler draw the same text. The
# layouts are measured for Helvetica widths, and a wider fallback such as
# DejaVu Sans overlaps the dense labels. The PDF and PNG devices look the
# family up through fontconfig.
resolve_font <- function(candidates = c("Helvetica", "Liberation Sans", "Arial",
                                        "Nimbus Sans", "TeX Gyre Heros",
                                        "FreeSans")) {
  if (!requireNamespace("systemfonts", quietly = TRUE)) return(candidates[1])
  installed <- unique(systemfonts::system_fonts()$family)
  found <- candidates[candidates %in% installed]
  if (length(found) == 0) {
    warning("none of ", paste(candidates, collapse = ", "),
            " is installed; text falls back to the device default", call. = FALSE)
    return(candidates[1])
  }
  found[1]
}
font <- resolve_font()
# Print text sizes in points: titles, strips and panel tags at major_pt, the
# rest at minor_pt. Text geoms take mm, and ggplot turns mm into points with .pt.
major_pt <- 7
minor_pt <- 6
major_mm <- major_pt / ggplot2::.pt
minor_mm <- minor_pt / ggplot2::.pt
size_title <- major_pt
size_legend <- minor_pt
size_labels <- minor_pt

size_lines <- 0.2
size_ticks <- 0.2

# The axis elements are set through their parents, not through the .x and .y
# forms. A specific element wins over its parent, so a figure that later sets
# axis.line or axis.ticks would have had no effect and the setting would be
# dropped without a warning.
custom_theme <- theme_classic() +
  theme(
    axis.text = element_text(size = size_labels, family = font),
    axis.title = element_text(size = size_title, family = font),
    plot.title = element_text(
      size = size_title, family = font, hjust = 0.5,
      margin = margin(b = 2)
    ),
    legend.text = element_text(size = size_legend, family = font),
    legend.title = element_text(size = size_legend, family = font),
    panel.border = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = size_title, family = font, face = "plain"),
    strip.placement = "outside",
    legend.position = "none",
    legend.key.size = unit(0.3, "lines"),
    legend.margin = margin(t = -5, r = 0, b = 0, l = -5, unit = "pt"),
    legend.spacing = unit(0.2, "lines")
  ) + theme(
    axis.text = element_text(color = "black"),
    axis.ticks = element_line(color = "black", linewidth = size_ticks),
    axis.line = element_line(color = "black", linewidth = size_lines)
  )

custom_theme_bottom <- custom_theme + theme(legend.position = "bottom")
custom_theme_right <- custom_theme + theme(legend.position = "right")

# Venn and UpSet panels carry their own labels, so the axes would only repeat them.
custom_theme_venn <- theme_void() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(
      size = size_title, family = font, hjust = 0.5,
      margin = margin(b = 2)
    ),
    legend.position = "none",
    plot.margin = margin(0, 5, 0, 5)
  )

# Legend keys are 1.1 lines rather than the 0.3 the print theme uses. A colour
# bar takes its height from the same setting, and at 0.3 lines its tick labels
# overlap into one block.
markdown_theme <- theme_classic() +
  theme(
    axis.text = element_text(size = 12, family = font),
    axis.title = element_text(size = 12, family = font),
    plot.title = element_text(size = 14, family = font, face = "bold",
                              hjust = 0.5, margin = margin(b = 2)),
    legend.text = element_text(size = 10, family = font),
    legend.title = element_text(size = 10, family = font),
    strip.text = element_text(size = 12, family = font, face = "bold"),
    strip.placement = "outside",
    legend.key.size = unit(1.1, "lines"),
    legend.spacing = unit(0.4, "lines")
  )


# A square panel, for the figures where x and y are the same kind of quantity or
# where the reader compares a point against a diagonal. ggplot refuses to mix a
# fixed aspect ratio with free facet scales, so it is added per plot rather than
# set as a default.
square <- theme(aspect.ratio = 1)


# Figure heights that grow with the data. A height fixed for the panel count of
# one run squashes the panels of the next: the same report covers 7 edits today
# and every edit that clears the floor after a deeper run.
#
# panel_height is for a grid of panels, row_height for one bar or point per row
# on a flipped axis. `extra` is the space the title, the axis and the legend
# take whatever the row count is.
panel_height <- function(n, each = 2.4, ncol = 1, minimum = 3) {
  max(minimum, ceiling(max(n, 1) / ncol) * each)
}

row_height <- function(n, each = 0.32, extra = 1.8, minimum = 3.5) {
  max(minimum, max(n, 1) * each + extra)
}

# The manuscript writes a nonsense edit with an asterisk, G241ter as G241*. The
# tables key it with "ter", which a file name and a Snakemake wildcard can
# carry, so the asterisk is applied where the name is drawn and nowhere else.
display_edit <- function(condition) sub("ter$", "*", condition)

# A drawn key or strip starts with a capital. A name whose first word carries an
# upper case letter of its own keeps it: cNMF, gDNA, dPSI, scPE-seq.
display_level <- function(level) {
  plain <- grepl("^[a-z]+([^[:alnum:]]|$)", level)
  ifelse(plain, sub("^([a-z])", "\\U\\1", level, perl = TRUE), level)
}
