# A Sankey over one row per edit, drawn with ggplot2 alone.
#
# Every ribbon carries one edit, so all ribbons have the same width and a node
# is as tall as the edits it holds. Coordinates are millimetres on the printed
# page and the panel is drawn under coord_fixed, so a lane is the same height
# whatever the stage count.
#
# ggalluvial draws this in a tenth of the code and is not in qc-report.yaml. The
# reason to write it out is the absolute sizing the assembled figures need:
# lane_mm, node_mm and the label gutters are page millimetres here, which is
# what keeps a Sankey in a patchwork slot from shrinking its lanes.
#
# Sourced after theme.R for font, minor_pt and minor_mm, and after
# figure4_panels.R for category_colours.
#
# sankey_panel returns its geometry as an attribute, and sankey_svg writes the
# same geometry as an SVG whose ribbons name their edit on hover. ggiraph would
# do that from the ggplot, but 0.8 is broken against the ggplot2 3.5 this report
# is pinned to and 0.9 needs ggplot2 4.0.

SANKEY_MISSING <- "none"

# One factor per stage column, NA folded into a visible level so an edit without
# a splicing call still crosses the figure.
sankey_stage_factor <- function(values, levels_order = NULL) {
  text <- as.character(values)
  text[is.na(text) | text == ""] <- SANKEY_MISSING
  named <- if (is.null(levels_order)) sort(unique(text[text != SANKEY_MISSING])) else
    intersect(levels_order, text)
  # A caller-supplied order may already place the missing level; only append it
  # when it does not.
  tail_level <- if (any(text == SANKEY_MISSING) && !SANKEY_MISSING %in% named)
    SANKEY_MISSING
  factor(text, levels = c(named, tail_level))
}

# Node blocks for one stage: a y interval per level, stacked in level order with
# a gap between blocks, and the whole stage centred on zero.
sankey_stage_nodes <- function(level, rank, lane_mm, node_gap_mm) {
  counts <- table(level)
  counts <- counts[counts > 0]
  heights <- as.numeric(counts) * lane_mm
  gaps <- node_gap_mm * (seq_along(heights) - 1)
  tops <- cumsum(c(0, head(heights, -1))) + gaps
  total <- sum(heights) + node_gap_mm * (length(heights) - 1)
  nodes <- data.frame(level = factor(names(counts), levels = levels(level)),
                      n = as.numeric(counts),
                      ymax = total / 2 - tops,
                      stringsAsFactors = FALSE)
  nodes$ymin <- nodes$ymax - heights
  slot <- numeric(length(level))
  for (index in seq_len(nrow(nodes))) {
    inside <- which(level == nodes$level[index])
    inside <- inside[order(rank[inside])]
    slot[inside] <- nodes$ymax[index] - (seq_along(inside) - 0.5) * lane_mm
  }
  list(nodes = nodes, centre = slot)
}

# Item positions and node blocks for every stage. `stages` is a data.frame with
# one row per item and one column per stage, already factors.
#
# Two sweeps of the barycentre heuristic re-rank the items by where they sit in
# the neighbouring stages, which is what pulls the crossings down when the
# middle stage has many small nodes. The sweep only reorders items inside a
# node; the node order is the level order the caller set.
sankey_layout <- function(stages, lane_mm = 2, node_gap_mm = 1.6, sweeps = 2) {
  rank <- seq_len(nrow(stages))
  positions <- NULL
  nodes <- NULL
  for (pass in seq_len(sweeps + 1)) {
    positions <- matrix(0, nrow(stages), ncol(stages),
                        dimnames = list(NULL, names(stages)))
    nodes <- list()
    for (index in seq_along(stages)) {
      built <- sankey_stage_nodes(stages[[index]], rank, lane_mm, node_gap_mm)
      positions[, index] <- built$centre
      built$nodes$stage <- names(stages)[index]
      built$nodes$stage_index <- index
      nodes[[index]] <- built$nodes
    }
    if (pass <= sweeps) rank <- rank(-rowMeans(positions), ties.method = "first")
  }
  list(positions = positions, nodes = do.call(rbind, nodes), rank = rank)
}

# A sigmoid between two heights, so a ribbon leaves and meets a node flat.
sankey_sigmoid <- function(x0, x1, y0, y1, steps = 40) {
  t <- seq(0, 1, length.out = steps)
  data.frame(x = x0 + t * (x1 - x0),
             y = y0 + (y1 - y0) * (1 - cos(pi * t)) / 2)
}

# One closed polygon per item per stage gap. `x_left` and `x_right` are the
# right edge of one node column and the left edge of the next.
sankey_ribbons <- function(layout, x_left, x_right, lane_mm, item, steps = 40) {
  half <- lane_mm / 2
  pieces <- list()
  for (index in seq_len(ncol(layout$positions) - 1)) {
    for (row in seq_len(nrow(layout$positions))) {
      spine <- sankey_sigmoid(x_left[index], x_right[index],
                              layout$positions[row, index],
                              layout$positions[row, index + 1], steps)
      pieces[[length(pieces) + 1]] <- data.frame(
        item = item[row],
        gap = index,
        group = paste(item[row], index, sep = "|"),
        edge = rep(c("upper", "lower"), each = nrow(spine)),
        x = c(spine$x, rev(spine$x)),
        y = c(spine$y + half, rev(spine$y - half)),
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, pieces)
}

# Horizontal geometry, one row per stage. A stage takes a node block and a label
# gutter of `label_mm`, then a gap before the next stage.
#
# `inside` widens the node block over its gutter and puts the label on the
# block. A 2 mm block with the label beside it leaves the text lying on the
# ribbons, which is unreadable once a stage has eight small nodes; the wide
# block is the alluvial stratum look and keeps the text on a flat fill.
sankey_columns <- function(label_mm, node_mm, gap_mm, inside) {
  block <- ifelse(inside, node_mm + label_mm, node_mm)
  pitch <- node_mm + label_mm + rep_len(gap_mm, length(label_mm))
  left <- cumsum(c(0, head(pitch, -1)))
  data.frame(left = left, right = left + block,
             label = ifelse(inside, left + 0.8, left + node_mm + 0.8),
             pitch = pitch)
}

# `stages` is a named list of columns of `features`; the name is the stage title
# and the value is the column. `levels_order` gives the node order per stage
# where the alphabetical default is wrong (days, event classes).
sankey_panel <- function(features, stages, colour_column, colour_values,
                         label_mm, node_mm = 2, gap_mm = 5, lane_mm = 2,
                         node_gap_mm = 1.6, levels_order = list(),
                         label_inside = FALSE, label_style = "name", sweeps = 2,
                         label_size = minor_mm, label_angle = 0, item_label_mm = 0,
                         highlight = character(), highlight_colour = "black",
                         title_size = minor_mm, node_fill = "#dcdcdc") {
  # The per-stage vectors may arrive named, from indexing a lookup by stage
  # column; a name on a width leaks into the data frames built from it.
  label_mm <- unname(label_mm)
  gap_mm <- unname(gap_mm)
  label_angle <- unname(label_angle)
  label_inside <- unname(label_inside)
  frame <- as.data.frame(lapply(stages, function(column) {
    sankey_stage_factor(features[[column]], levels_order[[column]])
  }))
  names(frame) <- names(stages)
  layout <- sankey_layout(frame, lane_mm, node_gap_mm, sweeps)
  inside <- rep_len(label_inside, length(stages))
  columns <- sankey_columns(label_mm, node_mm, gap_mm, inside)

  nodes <- layout$nodes
  nodes$xmin <- columns$left[nodes$stage_index]
  nodes$xmax <- columns$right[nodes$stage_index]
  nodes$label_x <- columns$label[nodes$stage_index]
  # A repeated stage, such as one column per screen day, carries the level name
  # once and the count after that; the name at every stage is wider than the
  # gutter and the labels run into each other.
  style <- rep_len(label_style, length(stages))[nodes$stage_index]
  nodes$text <- ifelse(style == "count", as.character(nodes$n),
                       ifelse(nodes$n > 1, sprintf("%s (%d)", nodes$level, nodes$n),
                              as.character(nodes$level)))
  # A repeated binary stage, one per screen day, has no room for "detrimental"
  # across a gutter. Turned upright it fits a 4 mm block and stays on the fill.
  nodes$angle <- rep_len(label_angle, length(stages))[nodes$stage_index]
  nodes$hjust <- ifelse(nodes$angle == 0, 0, 0.5)
  nodes$label_x <- ifelse(nodes$angle == 0, nodes$label_x,
                          (nodes$xmin + nodes$xmax) / 2)

  item <- as.character(features$edit)
  unknown <- setdiff(highlight, item)
  if (length(unknown)) {
    stop("no edit named ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  ribbons <- sankey_ribbons(layout, columns$right, columns$left[-1], lane_mm, item)
  place <- match(ribbons$item, item)
  ribbons[[colour_column]] <- droplevels(features[[colour_column]][place])
  colour_values <- colour_values[levels(ribbons[[colour_column]])]
  # What the html shows on hover: the edit and the node it sits in at every
  # stage, so one ribbon can be read without following it through the crossings.
  path <- apply(sapply(frame, as.character), 1,
                function(row) paste(row, collapse = ", "))
  ribbons$tooltip <- sprintf("%s: %s", item, path)[place]

  # One name per edit at its lane in the last stage, clear of that stage's own
  # label gutter, and the highlighted edits outlined so the eye can follow one
  # ribbon through the crossings.
  last <- length(stages)
  items <- data.frame(x = columns$right[last] +
                        (if (inside[last]) 0 else label_mm[last]) + 0.8,
                      y = layout$positions[, last],
                      text = item,
                      face = ifelse(item %in% highlight, "bold", "plain"),
                      stringsAsFactors = FALSE)
  # The two long edges, not a closed polygon: a polygon outline puts a cap
  # across each end of every ribbon segment, which reads as a box.
  outlined <- ribbons[ribbons$item %in% highlight, ]
  outlined$edge_group <- paste(outlined$group, outlined$edge)

  # The stage titles sit inside the panel, so the panel carries their height
  # and a plot title above would land on top of them. Figures here are tagged
  # and captioned instead of titled.
  #
  # A title wider than its stage runs into the next one, which happens as soon
  # as a narrow stage such as the screen days sits beside a named one. Each
  # title takes the upper row if it clears the last title placed there, and the
  # lower row otherwise; the width is estimated from the character count, since
  # the device is not open yet.
  title_width <- nchar(names(stages)) * label_size * .pt / 2.845 * 0.55
  row <- integer(length(stages))
  filled <- c(-Inf, -Inf)
  for (index in seq_along(stages)) {
    row[index] <- if (columns$left[index] >= filled[1]) 1 else 2
    filled[row[index]] <- columns$left[index] + title_width[index] + 1
  }
  title_step <- label_size * .pt / 2.845 * 1.4
  title_y <- max(nodes$ymax) + 2.6 + (max(row) - 1) * title_step
  titles <- data.frame(x = columns$left,
                       y = title_y - (row - 1) * title_step,
                       text = names(stages), stringsAsFactors = FALSE)

  # coord_fixed scales the data range to whatever the device gives it, so a
  # millimetre of data is only a millimetre on the page when the panel is that
  # many millimetres wide. The limits are set here and the extent is returned as
  # an attribute, for the absolute patchwork slot.
  width_mm <- (if (tail(inside, 1)) max(columns$right) else
    max(columns$right) + tail(label_mm, 1)) + item_label_mm
  top <- title_y + 1.8
  bottom <- min(nodes$ymin) - 1
  height_mm <- top - bottom

  panel <- ggplot() +
    geom_polygon(data = ribbons,
                 aes(x = .data$x, y = .data$y, group = .data$group,
                     fill = .data[[colour_column]]),
                 alpha = 0.55, colour = NA) +
    geom_rect(data = nodes,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin,
                  ymax = .data$ymax),
              fill = node_fill, colour = NA) +
    geom_text(data = nodes,
              aes(x = .data$label_x, y = (.data$ymin + .data$ymax) / 2,
                  label = .data$text, angle = .data$angle, hjust = .data$hjust),
              size = label_size, family = font, colour = "black") +
    geom_path(data = outlined,
              aes(x = .data$x, y = .data$y, group = .data$edge_group),
              colour = highlight_colour, linewidth = size_lines) +
    geom_text(data = if (item_label_mm > 0) items else items[0, ],
              aes(x = .data$x, y = .data$y, label = .data$text,
                  fontface = .data$face),
              hjust = 0, size = label_size, family = font, colour = "black") +
    geom_text(data = titles, aes(x = .data$x, y = .data$y, label = .data$text),
              hjust = 0, vjust = 0, size = title_size, family = font,
              fontface = "plain", colour = "black") +
    scale_fill_manual(values = colour_values, name = NULL, drop = FALSE) +
    coord_fixed(clip = "off", xlim = c(0, width_mm), ylim = c(bottom, top),
                expand = FALSE) +
    theme_void() +
    theme(legend.position = "bottom",
          legend.text = element_text(size = minor_pt, family = font),
          legend.key.size = unit(3, "mm"),
          plot.margin = margin(1, 1, 1, 1, "mm"))
  structure(panel, sankey_mm = c(width = width_mm, height = height_mm),
            sankey_parts = list(ribbons = ribbons, nodes = nodes, items = items,
                                titles = titles, outlined = outlined,
                                colour_column = colour_column,
                                colour_values = colour_values,
                                bottom = bottom, top = top, lane_mm = lane_mm,
                                label_size = label_size,
                                node_fill = node_fill,
                                highlight_colour = highlight_colour))
}

# Node order per stage, from config/sankey_node_order.tsv. The order is stored
# rather than solved at render time: wompwomp is not in qc-report.yaml, and its
# tsp solver returns a different order on every seed.
# workflow/scripts/sankey_node_order.R writes the table.
read_sankey_order <- function(path) {
  table <- read.delim(path, comment.char = "#")
  missing <- setdiff(c("stage", "level", "rank"), names(table))
  if (length(missing)) {
    stop("sankey order table has no ", paste(missing, collapse = ", "), call. = FALSE)
  }
  split(table$level[order(table$rank)], table$stage[order(table$rank)])
}

SANKEY_CALLS <- c("detrimental", "fit")

# "7 integrated stress response" from cnmf_program and cnmf_program_label. The
# number is the factorisation's own, which the heatmaps and the usage tables
# carry; the name alone cannot be looked up in them.
# config/sankey_node_order.tsv stores these strings, so the generator script
# calls this too.
sankey_program_name <- function(features) {
  number <- sub("^program_", "", features$cnmf_program)
  ifelse(is.na(features$cnmf_program_label), number,
         paste(number, features$cnmf_program_label))
}

# One column per screen day, holding the screen's own call for that day, added
# to the feature table as day_4 upward. The call is read from the screen table
# rather than expanded forward from fitness_first_day: expanding assumes an edit
# called depleted stays depleted, which holds for the 16 edits of this run and
# is not a property the screen guarantees.
sankey_day_calls <- function(features, effects_path) {
  effects <- read.delim(effects_path)
  effects$edit <- sub("[*]", "ter", effects$variant)
  effects <- effects[effects$edit %in% features$edit, ]
  # The screen writes the flag as TRUE and FALSE; read.delim gives a logical
  # from that and a character from anything else.
  effects$depleted <- toupper(as.character(effects$depleted)) == "TRUE"
  days <- sort(unique(effects$day))
  for (day in days) {
    on_day <- effects[effects$day == day, ]
    call <- on_day$depleted[match(features$edit, on_day$edit)]
    features[[paste0("day_", day)]] <- ifelse(call, "detrimental", "fit")
  }
  attr(features, "sankey_days") <- days
  features
}

# Distance from the edited residue to the nearest pre-mRNA atom, split at a
# contact distance rather than at a quantile. 5 Angstrom is a contact, not a cut
# read off these 16 edits, and a second cut further out would be: the values run
# 3.2 to 19 with nothing between 11 and 17 to divide on.
#
# The branch point column is not the one used. For A1076V and A1190E the nearest
# pre-mRNA atom is the branch point adenine and the two columns are equal, while
# K700E is 3.2 Angstrom from the pre-mRNA and 54.5 from the branch point. Those
# are contacts with different parts of the intron.
SANKEY_CONTACT_A <- 5
SANKEY_CONTACT_BINS <- c("under 5 A", "5 A or more", "no model")

# An edit outside the model keeps a node: G241ter truncates the protein and
# T358A and P363P sit outside the modelled region.
sankey_contact_bin <- function(features) {
  distance <- features$structure_pre_mrna_a
  ifelse(is.na(distance), "no model",
         ifelse(distance < SANKEY_CONTACT_A, "under 5 A", "5 A or more"))
}

# Structure, then the splicing the contact changes, then the cell state that
# follows. The program last also puts the edit names beside their program block,
# so the last gap crosses nothing. It costs 6 crossings against putting the
# program in the middle, 111 against 105.
SANKEY_TAIL_STAGES <- c(`pre-mRNA` = "contact_bin",
                        splicing = "splicing_profile",
                        `cNMF program` = "cnmf_program_name")

# One ribbon per edit across the screen days and the two transcriptome
# partitions, coloured by the readouts the edit is called in.
#
# `highlight` names the edits whose ribbon is outlined and whose name is bold.
# The lane is 2.6 mm rather than 2 so the 16 names on the right clear each other.
# The stages before the tail, as a named list of columns. `fitness` picks how
# much of the screen to show: every day it scored, the first day it called the
# edit depleted, or the call alone.
sankey_head_stages <- function(features, fitness) {
  days <- attr(features, "sankey_days")
  switch(fitness,
         all = setNames(as.list(paste0("day_", days)), paste("day", days)),
         first = list(`first depleted day` = "first_day"),
         called = list(fitness = "fitness_call"),
         stop("unknown fitness stage ", fitness, call. = FALSE))
}

SANKEY_FIRST_DAYS <- function(days) c(paste0("d", days), "never")

# `tail_stages` sets the order of the stages after the screen, and `fitness` how
# the screen itself is shown.
panel_edit_sankey <- function(features, order, effects_path, highlight = "K700E",
                              tail_stages = SANKEY_TAIL_STAGES, fitness = "all") {
  features <- sankey_day_calls(features, effects_path)
  days <- attr(features, "sankey_days")
  # Only the modes that show them, so a table without fitness_first_day still
  # draws the per-day stages.
  if (fitness %in% c("first", "called")) {
    features$first_day <- ifelse(is.na(features$fitness_first_day), "never",
                                 paste0("d", features$fitness_first_day))
    features$fitness_call <- ifelse(features$first_day == "never", "fit",
                                    "detrimental")
  }
  features$cnmf_program_name <- sankey_program_name(features)
  features$contact_bin <- sankey_contact_bin(features)
  features$category <- factor(features$category, levels = names(category_colours))
  head_stages <- sankey_head_stages(features, fitness)
  stages <- c(head_stages, as.list(tail_stages))
  tail_label_mm <- c(contact_bin = 4.4, cnmf_program_name = 42,
                     splicing_profile = 20)[tail_stages]
  tail_gap_mm <- c(contact_bin = 7, cnmf_program_name = 12,
                   splicing_profile = 8)[tail_stages]
  tail_angle <- c(contact_bin = 90, cnmf_program_name = 0,
                  splicing_profile = 0)[tail_stages]
  # Every stage carries its label on its block except the last, whose gutter is
  # free: the edit names come after it, not more ribbons.
  inside <- c(rep(TRUE, length(head_stages) + length(tail_stages) - 1), FALSE)
  head_order <- switch(
    fitness,
    all = setNames(rep(list(SANKEY_CALLS), length(days)), paste0("day_", days)),
    first = list(first_day = SANKEY_FIRST_DAYS(days)),
    called = list(fitness_call = SANKEY_CALLS))
  head_label_mm <- if (fitness == "all") rep(4.4, length(days)) else 4.4
  head_gap_mm <- if (fitness == "all") rep(4, length(days)) else 7
  sankey_panel(features, stages, "category", category_colours,
               label_mm = c(head_label_mm, tail_label_mm),
               gap_mm = c(head_gap_mm, tail_gap_mm),
               lane_mm = 2.6, node_gap_mm = 2,
               levels_order = c(head_order,
                                list(contact_bin = SANKEY_CONTACT_BINS), order),
               label_inside = inside,
               label_angle = c(rep(90, length(head_stages)), tail_angle),
               item_label_mm = 13,
               highlight = intersect(highlight, features$edit))
}

# The panel as an SVG whose ribbons answer which edit they carry.
#
# Every segment of one edit goes in a group carrying the edit's name, so
# hovering anywhere on a ribbon dims the others and the browser shows the edit
# and the node it sits in at every stage. The dimming is a CSS rule on the
# hovered group's siblings, so the page needs no script.
#
# knitr prints the result with knitr::asis_output; the figure files the rule
# writes stay the static render of the same panel.

svg_escape <- function(text) {
  for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"))) {
    text <- gsub(pair[1], pair[2], text, fixed = TRUE)
  }
  text
}

# Page millimetres to SVG user units, y flipped: the layout counts up from the
# bottom and SVG counts down from the top.
svg_points <- function(x, y, top, scale) {
  paste(sprintf("%.2f,%.2f", scale * x, scale * (top - y)), collapse = " ")
}

sankey_svg <- function(panel, scale = 4, dim_opacity = 0.15) {
  parts <- attr(panel, "sankey_parts")
  extent <- attr(panel, "sankey_mm")
  top <- parts$top
  size <- scale * c(extent[["width"]] + 2, extent[["height"]] + 6)
  fill_of <- parts$colour_values[as.character(parts$ribbons[[parts$colour_column]])]

  ribbons <- split(seq_len(nrow(parts$ribbons)), parts$ribbons$item)
  groups <- vapply(names(ribbons), function(item) {
    rows <- ribbons[[item]]
    polygons <- vapply(split(rows, parts$ribbons$group[rows]), function(one) {
      sprintf('<polygon points="%s" fill="%s" fill-opacity="0.55"/>',
              svg_points(parts$ribbons$x[one], parts$ribbons$y[one], top, scale),
              fill_of[one][1])
    }, character(1))
    sprintf('<g class="edit"><title>%s</title>%s</g>',
            svg_escape(parts$ribbons$tooltip[rows][1]),
            paste(polygons, collapse = ""))
  }, character(1))

  nodes <- sprintf(
    '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s"/>',
    scale * parts$nodes$xmin, scale * (top - parts$nodes$ymax),
    scale * (parts$nodes$xmax - parts$nodes$xmin),
    scale * (parts$nodes$ymax - parts$nodes$ymin), parts$node_fill)

  # Point sizes: the ggplot text size is in millimetres of cap height.
  text_px <- scale * parts$label_size * .pt / 2.845
  node_text <- sprintf(
    '<text x="%.2f" y="%.2f" font-size="%.1f" text-anchor="%s"%s>%s</text>',
    scale * parts$nodes$label_x,
    scale * (top - (parts$nodes$ymin + parts$nodes$ymax) / 2) + text_px / 3,
    text_px, ifelse(parts$nodes$angle == 0, "start", "middle"),
    ifelse(parts$nodes$angle == 0, "",
           sprintf(' transform="rotate(-90 %.2f %.2f)"',
                   scale * parts$nodes$label_x,
                   scale * (top - (parts$nodes$ymin + parts$nodes$ymax) / 2))),
    svg_escape(parts$nodes$text))

  item_text <- sprintf(
    '<text x="%.2f" y="%.2f" font-size="%.1f" font-weight="%s">%s</text>',
    scale * parts$items$x, scale * (top - parts$items$y) + text_px / 3, text_px,
    ifelse(parts$items$face == "bold", "bold", "normal"),
    svg_escape(parts$items$text))

  titles <- sprintf('<text x="%.2f" y="%.2f" font-size="%.1f">%s</text>',
                    scale * parts$titles$x, scale * (top - parts$titles$y),
                    text_px, svg_escape(parts$titles$text))

  outlines <- if (nrow(parts$outlined)) {
    vapply(split(parts$outlined, parts$outlined$edge_group), function(edge) {
      sprintf('<polyline points="%s" fill="none" stroke="%s" stroke-width="%.2f"/>',
              svg_points(edge$x, edge$y, top, scale), parts$highlight_colour,
              scale * size_lines)
    }, character(1))
  } else character()

  # The fill legend, which the ggplot draws below the panel and this has to
  # place itself, on one row under the last lane.
  keys <- names(parts$colour_values)
  key_y <- scale * (top - parts$bottom) + 2.2 * text_px
  key_x <- scale * seq(0, by = extent[["width"]] / max(length(keys), 1),
                       length.out = length(keys))
  legend <- c(
    sprintf('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" fill-opacity="0.55"/>',
            key_x, key_y - text_px, text_px, text_px, unname(parts$colour_values)),
    sprintf('<text x="%.2f" y="%.2f" font-size="%.1f">%s</text>',
            key_x + 1.4 * text_px, key_y, text_px, svg_escape(keys)))

  style <- sprintf(
    "svg.sankey text { font-family: %s; fill: black; }
     svg.sankey g.edit { cursor: pointer; }
     svg.sankey:hover g.edit { opacity: %s; }
     svg.sankey g.edit:hover { opacity: 1; }", font, dim_opacity)

  knitr::asis_output(paste0(
    '<svg class="sankey" xmlns="http://www.w3.org/2000/svg" ',
    sprintf('viewBox="0 0 %.0f %.0f" width="100%%">', size[1], size[2]),
    "<style>", style, "</style>",
    paste(groups, collapse = ""), paste(nodes, collapse = ""),
    paste(node_text, collapse = ""), paste(item_text, collapse = ""),
    paste(titles, collapse = ""), paste(outlines, collapse = ""),
    paste(legend, collapse = ""), "</svg>"))
}
