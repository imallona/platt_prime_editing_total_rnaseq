# Distance from the acceptor an edit moved usage away from to the acceptor it
# moved usage onto, per edit, over the called A3SS events. Negative is
# upstream, into the intron. Standalone: reads the per-event table of
# acceptor_direction.py and writes one panel as PDF, SVG and PNG.
#
# Rscript workflow/report/acceptor_distance_panel.R <acceptor_direction_events.tsv> \
#   <config/conditions.tsv> <config/palette.tsv> <out prefix> \
#   [range_nt] [bin_nt] [min_shift_nt] [max_shift_nt] [min_window_events] [layout]
#
# Gained is the acceptor used more in the edit than in the controls, lost the
# one used less. Layouts:
# - variant, the default: counts per edit, shaded by whether the gained
#   acceptor is annotated.
# - pair: one row per edit and one column per kind of acceptor pair, by whether
#   each acceptor is in the annotation.
# - cryptic: the events gaining an acceptor absent from the annotation over an
#   annotated one, as a density of the cryptic acceptor's distance from the
#   canonical one, with one tick per event. bin_nt is the kernel bandwidth.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})
source("workflow/report/palette.R")
source("workflow/report/theme.R")
source("workflow/report/figures.R")

arguments <- commandArgs(trailingOnly = TRUE)
number <- function(position, default) {
  if (length(arguments) >= position) as.numeric(arguments[[position]]) else default
}
events_path <- arguments[[1]]
conditions <- read_tsv(arguments[[2]], show_col_types = FALSE)
ramp <- palette_scope(read_palette(arguments[[3]]), "ramp")
out_prefix <- arguments[[4]]
range_nt <- number(5, 50)
bin_nt <- number(6, 2)
min_shift_nt <- number(7, 10)
max_shift_nt <- number(8, 30)
min_window_events <- number(9, 5)
layout <- if (length(arguments) >= 10) arguments[[10]] else "variant"
stopifnot(layout %in% c("variant", "pair", "cryptic"))
by_pair <- layout == "pair"
# Fewer events than this draw ticks without a density.
min_density_events <- 10

gain_levels <- c("upstream, novel", "upstream, annotated", "downstream, annotated",
                 "downstream, novel")
pair_levels <- c("novel gained,\nannotated lost", "both annotated", "lost not annotated")

events <- read_tsv(events_path, show_col_types = FALSE) %>%
  mutate(condition_id = sub("_vs_.*$", "", contrast),
         distance_nt = ifelse(direction == "upstream", -shift_nt, shift_nt),
         direction = factor(direction, levels = c("upstream", "downstream")),
         gain = factor(paste0(direction, ifelse(gained_annotated, ", annotated", ", novel")),
                       levels = gain_levels),
         pair = factor(case_when(lost_annotated & !gained_annotated ~ pair_levels[1],
                                 lost_annotated & gained_annotated ~ pair_levels[2],
                                 TRUE ~ pair_levels[3]),
                       levels = pair_levels))

# Edits with enough events in the window of the manuscript, in protein order.
shown <- events %>%
  group_by(condition_id) %>%
  summarise(window_events = sum(shift_nt >= min_shift_nt & shift_nt <= max_shift_nt),
            .groups = "drop") %>%
  filter(window_events >= min_window_events) %>%
  inner_join(conditions %>% filter(group == "edited") %>% select(condition_id, pos),
             by = "condition_id") %>%
  arrange(desc(pos))

in_range <- events %>%
  filter(condition_id %in% shown$condition_id, abs(distance_nt) <= range_nt) %>%
  mutate(condition_id = factor(condition_id, levels = shown$condition_id))
facets <- if (by_pair) c("condition_id", "pair") else "condition_id"
counts <- in_range %>%
  group_by(across(all_of(facets))) %>%
  summarise(label = sprintf("%d up, %d down", sum(distance_nt < 0), sum(distance_nt > 0)),
            .groups = "drop")
window <- data.frame(xmin = c(-max_shift_nt, min_shift_nt), xmax = c(-min_shift_nt, max_shift_nt))
fills <- c(`upstream, novel` = ramp[["dpsi_low"]],
           `upstream, annotated` = lighter(ramp[["dpsi_low"]], 0.55),
           `downstream, annotated` = lighter(ramp[["dpsi_high"]], 0.55),
           `downstream, novel` = ramp[["dpsi_high"]])

if (by_pair) {
  facet_mm <- c(32, 11)
  facet_layout <- facet_grid(condition_id ~ pair, scales = "free_y", drop = FALSE)
  size_mm <- c(length(pair_levels) * (facet_mm[1] + 5) + 22, nrow(shown) * (facet_mm[2] + 2) + 22)
} else {
  facet_mm <- c(36, 20)
  columns <- 3
  facet_layout <- facet_wrap(~condition_id, ncol = columns, scales = "free_y")
  size_mm <- c(columns * (facet_mm[1] + 8) + 6,
               ceiling(nrow(shown) / columns) * (facet_mm[2] + 9) + 14)
}

shared_theme <- print_theme +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0),
        panel.spacing.y = unit(2, "mm"), panel.spacing.x = unit(5, "mm"))

cryptic_panel <- function() {
  cryptic <- in_range %>%
    filter(pair == pair_levels[1]) %>%
    mutate(side = factor(as.character(direction), levels = c("upstream", "downstream")))
  curves <- cryptic %>%
    group_by(condition_id) %>%
    filter(n() >= min_density_events) %>%
    reframe(as.data.frame(density(distance_nt, bw = bin_nt, from = -range_nt, to = range_nt,
                                  n = 401)[c("x", "y")])) %>%
    mutate(side = factor(ifelse(x < 0, "upstream", "downstream"),
                         levels = c("upstream", "downstream")))
  labels <- cryptic %>%
    group_by(condition_id, .drop = FALSE) %>%
    summarise(label = sprintf("%d up, %d down", sum(distance_nt < 0), sum(distance_nt > 0)),
              .groups = "drop")
  ggplot(curves, aes(x, y, fill = side)) +
    geom_rect(data = window, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey93") +
    geom_area(alpha = 0.6) +
    geom_line(aes(group = condition_id), linewidth = 0.25) +
    geom_rug(data = cryptic, aes(distance_nt, colour = side), inherit.aes = FALSE,
             sides = "b", linewidth = 0.25, length = unit(1.2, "mm"), show.legend = FALSE) +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed") +
    geom_text(data = labels, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = 1.05, vjust = 1.3, size = minor_mm, family = font) +
    facet_wrap(~condition_id, ncol = 3, drop = FALSE) +
    scale_x_continuous(breaks = seq(-range_nt, range_nt, by = 10), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.25)), n.breaks = 3) +
    scale_fill_manual(values = c(upstream = ramp[["dpsi_low"]], downstream = ramp[["dpsi_high"]]),
                      name = "cryptic acceptor", drop = FALSE) +
    scale_colour_manual(values = c(upstream = ramp[["dpsi_low"]],
                                   downstream = ramp[["dpsi_high"]])) +
    labs(x = "cryptic acceptor, distance from the canonical acceptor (nt)", y = "density") +
    shared_theme
}

panel <- if (layout == "cryptic") cryptic_panel() else ggplot(in_range, aes(distance_nt, fill = gain)) +
  geom_rect(data = window, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey93") +
  geom_histogram(breaks = seq(-range_nt, range_nt, by = bin_nt), closed = "left") +
  geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dashed") +
  geom_text(data = counts, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.3, size = minor_mm, family = font) +
  facet_layout +
  scale_x_continuous(breaks = seq(-range_nt, range_nt, by = 10), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3)),
                     breaks = function(limits) unique(round(pretty(limits, n = 3)))) +
  scale_fill_manual(values = fills, name = "gained acceptor", drop = FALSE) +
  labs(x = "gained acceptor, distance from the lost acceptor (nt)", y = "A3SS DSEs (count)") +
  shared_theme +
  guides(fill = guide_legend(nrow = 1, title.position = "left"))

# The PDF names the standard Helvetica font, as the panel files of agreed_figures.Rmd.
do.call(grDevices::pdfFonts, setNames(list(grDevices::pdfFonts()$Helvetica), font))
helvetica_pdf <- function(filename, ...) grDevices::pdf(filename, ..., useDingbats = FALSE)
for (device in list("svg", "png", helvetica_pdf)) {
  extension <- if (is.character(device)) device else "pdf"
  ggsave(paste0(out_prefix, ".", extension), panel, device = device, width = size_mm[1],
         height = size_mm[2], units = "mm", dpi = 300)
}
write_tsv(in_range %>% count(condition_id, pair, gain, distance_nt, name = "events"),
          paste0(out_prefix, ".tsv"))
