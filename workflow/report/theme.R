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
major_pt <- 7
minor_pt <- 6
major_mm <- major_pt / ggplot2::.pt
minor_mm <- minor_pt / ggplot2::.pt
size_title <- major_pt
size_legend <- minor_pt
size_labels <- minor_pt

size_lines <- 0.2
size_ticks <- 0.2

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

square <- theme(aspect.ratio = 1)

panel_height <- function(n, each = 2.4, ncol = 1, minimum = 3) {
  max(minimum, ceiling(max(n, 1) / ncol) * each)
}

row_height <- function(n, each = 0.32, extra = 1.8, minimum = 3.5) {
  max(minimum, max(n, 1) * each + extra)
}

display_edit <- function(condition) sub("ter$", "*", condition)

display_level <- function(level) {
  plain <- grepl("^[a-z]+([^[:alnum:]]|$)", level)
  ifelse(plain, sub("^([a-z])", "\\U\\1", level, perl = TRUE), level)
}
