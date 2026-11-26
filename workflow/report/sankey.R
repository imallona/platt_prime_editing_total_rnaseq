# Two Sankeys over the same edits, one equal lane per edit, coloured by the first
# day the dropout screen called the edit depleted. Both run protein region, edit
# and consequence; one then splits each lane over the cNMF programs whose usage
# rises against the intergenic controls, the other over the classes of the
# edit's significant splicing events. ADR 0040.
#
# Coordinates are page millimetres under coord_fixed, and the panel returns its
# extent as the sankey_mm attribute for the absolute patchwork slot. Sourced
# after theme.R for font, minor_pt and minor_mm.

SANKEY_REGIONS <- c("N-terminal", "HEAT 1-3", "HEAT 4-7", "HEAT 9-12", "HEAT 13-20")
SANKEY_EVENT_CLASSES <- c("A3SS upstream", "A3SS downstream", "SE", "MXE", "RI", "A5SS")
SANKEY_NO_EVENTS <- "no events"
SANKEY_NO_PROGRAM <- "no program beyond controls"
SANKEY_NOT_DEPLETED <- "not depleted"
SANKEY_NODE_FILL <- "#dcdcdc"
SANKEY_STAGES <- c("region", "edit", "consequence", "target")

# Region of a residue on the 20 HEAT repeats of Cretu et al. 2016; regions H4
# to H7 (Cretu et al. 2016) and H9 to H12 (Seiler et al. 2018). A residue
# between two repeats goes with the repeat before it.
sankey_region <- function(residue, repeats) {
  number <- vapply(residue, function(position) {
    if (position < min(repeats$start)) return(0L)
    inside <- which(repeats$start <= position & repeats$end >= position)
    if (!length(inside)) inside <- max(which(repeats$end < position))
    as.integer(repeats[["repeat"]][inside[1]])
  }, integer(1))
  SANKEY_REGIONS[findInterval(number, c(0, 1, 4, 9, 13))]
}

sankey_fitness_levels <- function(first_day) {
  c(paste("depleted from day", sort(unique(first_day[!is.na(first_day)]))),
    SANKEY_NOT_DEPLETED)
}

# Dark for the earliest depletion to light for the latest; blue for never.
sankey_fitness_colours <- function(levels) {
  depleted <- setdiff(levels, SANKEY_NOT_DEPLETED)
  setNames(c(colorRampPalette(c("#7a1840", "#e58db3"))(length(depleted)), "#2f6fc0"),
           c(depleted, SANKEY_NOT_DEPLETED))
}

# Fitness levels present, earliest depletion first and never last.
sankey_fitness_keys <- function(fitness) {
  keys <- unique(fitness)
  day <- suppressWarnings(as.numeric(sub("depleted from day ", "", keys, fixed = TRUE)))
  keys[order(is.na(day), day)]
}

# One row per edit: the stages before the split, and the lane colour.
sankey_edits <- function(features, repeats) {
  levels <- sankey_fitness_levels(features$fitness_first_day)
  fitness <- ifelse(is.na(features$fitness_first_day), SANKEY_NOT_DEPLETED,
                    paste("depleted from day", features$fitness_first_day))
  data.frame(edit = features$edit, residue = features$residue,
             region = sankey_region(features$residue, repeats),
             consequence = features$consequence, fitness = fitness,
             fill = unname(sankey_fitness_colours(levels)[fitness]),
             stringsAsFactors = FALSE)
}

# The cNMF call. Centred log2 ratios of mean usage per variant, against the mean
# of the intergenic controls, so a rise in one program does not force apparent
# falls in the others. A program counts when its rise exceeds the largest rise
# of any control against the other controls, times the square root of the
# median control cell count over the edit's. Up to max_programs per edit,
# strongest first, the lane split in proportion to their rises.
sankey_program_pieces <- function(usage, labels, edits, subset = "all_moi1",
                                  control_prefix = "inter_", max_programs = 3) {
  usage <- usage[usage$subset == subset, ]
  log_usage <- log2(tapply(usage$mean_usage, list(usage$variant, usage$program), sum))
  n_cells <- tapply(usage$n_cells, usage$variant, `[`, 1)
  clr <- log_usage - rowMeans(log_usage)
  controls <- grep(paste0("^", control_prefix), rownames(clr), value = TRUE)
  if (length(controls) < 3) stop("fewer than three controls match ", control_prefix)
  control_rise <- t(sapply(controls, function(control)
    clr[control, ] - colMeans(clr[setdiff(controls, control), , drop = FALSE])))
  control_ceiling <- apply(control_rise, 2, max)
  control_cells <- median(n_cells[controls])
  label <- setNames(paste(sub("program_", "", labels$program), labels$label),
                    labels$program)

  screen_name <- sub("ter$", "*", edits$edit)
  missing <- setdiff(screen_name, rownames(clr))
  if (length(missing)) stop("no cNMF usage for ", paste(missing, collapse = ", "))
  do.call(rbind, lapply(seq_len(nrow(edits)), function(row) {
    rise <- clr[screen_name[row], ] - colMeans(clr[controls, , drop = FALSE])
    ceiling <- control_ceiling * sqrt(control_cells / n_cells[[screen_name[row]]])
    beyond <- names(rise)[rise > ceiling]
    beyond <- head(beyond[order(-rise[beyond])], max_programs)
    if (!length(beyond)) {
      closest <- names(which.max(rise - ceiling))
      return(data.frame(
        edit = edits$edit[row], target = SANKEY_NO_PROGRAM, share = 1,
        text = sprintf("no program beyond controls (closest %s, %+.2f log2 against %.2f)",
                       label[[closest]], rise[[closest]], ceiling[[closest]])))
    }
    share <- rise[beyond] / sum(rise[beyond])
    data.frame(edit = edits$edit[row], target = unname(label[beyond]), share = unname(share),
               text = sprintf("%s %+.2f log2 (ceiling %.2f)", label[beyond],
                              rise[beyond], ceiling[beyond]))
  }))
}

# Share of the edit's significant events per class, A3SS divided by the edit's
# upstream share. An edit without events keeps one piece so its lane is drawn.
sankey_splicing_pieces <- function(features) {
  upstream <- ifelse(is.na(features$a3ss_upstream_share), 0, features$a3ss_upstream_share)
  counts <- cbind(features$events_a3ss * upstream, features$events_a3ss * (1 - upstream),
                  features$events_se, features$events_mxe, features$events_ri,
                  features$events_a5ss)
  counts[is.na(counts)] <- 0
  colnames(counts) <- SANKEY_EVENT_CLASSES
  do.call(rbind, lapply(seq_len(nrow(features)), function(row) {
    one <- counts[row, ]
    if (sum(one) == 0) {
      return(data.frame(edit = features$edit[row], target = SANKEY_NO_EVENTS, share = 1,
                        text = "no significant events"))
    }
    one <- one[one > 0]
    data.frame(edit = features$edit[row], target = names(one), share = unname(one / sum(one)),
               text = sprintf("%s %.0f of %d", names(one), one, as.integer(sum(counts[row, ]))))
  }))
}

# Links per gap: whole lanes for region to edit and edit to consequence, one
# piece per edit and target after.
sankey_links <- function(edits, pieces) {
  whole <- function(gap, from, to) {
    data.frame(gap = gap, from = edits[[from]], to = edits[[to]], edit = edits$edit,
               value = 1, stringsAsFactors = FALSE)
  }
  rbind(whole(1, "region", "edit"), whole(2, "edit", "consequence"),
        data.frame(gap = 3, from = edits$consequence[match(pieces$edit, edits$edit)],
                   to = pieces$target, edit = pieces$edit, value = pieces$share,
                   stringsAsFactors = FALSE))
}

# Node blocks and link ends for fixed node orders. Outgoing links stack in the
# order of their target node and, within one target, of the height the edit
# arrived at; incoming links stack in the order of their source height.
sankey_place <- function(links, orders, lane_mm, node_gap_mm) {
  nodes <- do.call(rbind, lapply(seq_along(SANKEY_STAGES), function(index) {
    levels <- orders[[SANKEY_STAGES[index]]]
    size <- vapply(levels, function(level) max(
      sum(links$value[links$gap == index - 1 & links$to == level]),
      sum(links$value[links$gap == index & links$from == level])), numeric(1))
    heights <- size * lane_mm
    tops <- cumsum(c(0, head(heights, -1))) + node_gap_mm * (seq_along(levels) - 1)
    total <- tail(tops, 1) + tail(heights, 1)
    data.frame(stage = index, level = levels, rank = seq_along(levels),
               ymax = total / 2 - tops, ymin = total / 2 - tops - heights,
               stringsAsFactors = FALSE)
  }))
  node_key <- paste(nodes$stage, nodes$level)
  top_of <- setNames(nodes$ymax, node_key)
  rank_of <- setNames(nodes$rank, node_key)
  links$y0 <- NA_real_
  links$y1 <- NA_real_
  stack <- function(rows, top) top - cumsum(c(0, head(links$value[rows], -1))) * lane_mm
  for (gap in 1:3) {
    rows <- which(links$gap == gap)
    source_key <- paste(gap, links$from[rows])
    target_rank <- rank_of[paste(gap + 1, links$to[rows])]
    arrived <- if (gap == 1) -match(links$edit[rows], orders$edit) else {
      previous <- links[links$gap == gap - 1, ]
      previous$y1[match(links$edit[rows], previous$edit)]
    }
    for (key in unique(source_key)) {
      mine <- which(source_key == key)
      ordered <- rows[mine][order(target_rank[mine], -arrived[mine])]
      links$y0[ordered] <- stack(ordered, top_of[[key]])
    }
    target_key <- paste(gap + 1, links$to[rows])
    for (key in unique(target_key)) {
      mine <- rows[target_key == key]
      ordered <- mine[order(-links$y0[mine])]
      links$y1[ordered] <- stack(ordered, top_of[[key]])
    }
  }
  links$half <- links$value * lane_mm / 2
  list(nodes = nodes, links = links)
}

sankey_crossings <- function(placed) {
  links <- placed$links
  sum(vapply(unique(links$gap), function(gap) {
    one <- links[links$gap == gap, ]
    if (nrow(one) < 2) return(0)
    centre0 <- one$y0 - one$half
    centre1 <- one$y1 - one$half
    pairs <- utils::combn(nrow(one), 2)
    sum((centre0[pairs[1, ]] - centre0[pairs[2, ]]) *
          (centre1[pairs[1, ]] - centre1[pairs[2, ]]) < 0)
  }, numeric(1)))
}

sankey_permutations <- function(values) {
  if (length(values) <= 1) return(list(values))
  do.call(c, lapply(seq_along(values), function(index)
    lapply(sankey_permutations(values[-index]), function(rest) c(values[index], rest))))
}

# Swaps of two levels of one stage, kept while they lower the crossing count.
sankey_swap_search <- function(links, orders, stage, lane_mm, node_gap_mm,
                               allowed = function(order, a, b) TRUE) {
  count <- function(candidate) sankey_crossings(sankey_place(links, candidate, lane_mm, node_gap_mm))
  current <- count(orders)
  if (length(orders[[stage]]) < 2) return(list(orders = orders, count = current))
  improved <- TRUE
  while (improved) {
    improved <- FALSE
    for (swap in as.data.frame(utils::combn(length(orders[[stage]]), 2))) {
      if (!allowed(orders[[stage]], swap[1], swap[2])) next
      trial <- orders
      trial[[stage]][swap] <- trial[[stage]][rev(swap)]
      trial_count <- count(trial)
      if (trial_count < current) {
        orders <- trial
        current <- trial_count
        improved <- TRUE
      }
    }
  }
  list(orders = orders, count = current)
}

# Node orders with few crossings. Regions keep protein order, consequences try
# every order, and the edits within a region and the targets take swaps.
# edit_order fixes the edits, so a second Sankey reads against the first.
sankey_search <- function(edits, pieces, target_levels, edit_order = NULL,
                          lane_mm = 3.2, node_gap_mm = 2.4) {
  links <- sankey_links(edits, pieces)
  region_rank <- match(edits$region, SANKEY_REGIONS)
  same_region <- function(order, a, b) {
    edits$region[match(order[a], edits$edit)] == edits$region[match(order[b], edits$edit)]
  }
  best <- list(count = Inf)
  for (consequence_order in sankey_permutations(unique(edits$consequence))) {
    orders <- list(region = intersect(SANKEY_REGIONS, edits$region),
                   edit = if (is.null(edit_order))
                     edits$edit[order(region_rank, edits$consequence, edits$residue)]
                   else edit_order,
                   consequence = consequence_order,
                   target = target_levels)
    for (round in 1:2) {
      if (is.null(edit_order)) {
        orders <- sankey_swap_search(links, orders, "edit", lane_mm, node_gap_mm,
                                     same_region)$orders
      }
      result <- sankey_swap_search(links, orders, "target", lane_mm, node_gap_mm)
      orders <- result$orders
    }
    if (result$count < best$count) best <- list(count = result$count, orders = orders)
  }
  c(best, list(links = links, lane_mm = lane_mm, node_gap_mm = node_gap_mm))
}

sankey_target_start <- function(edits, pieces) {
  rank <- match(edits$region[match(pieces$edit, edits$edit)], SANKEY_REGIONS)
  names(sort(tapply(rank, pieces$target, mean)))
}

sankey_sigmoid <- function(x0, x1, y0, y1, steps = 40) {
  t <- seq(0, 1, length.out = steps)
  data.frame(x = x0 + t * (x1 - x0), y = y0 + (y1 - y0) * (1 - cos(pi * t)) / 2)
}

# The panel, with its page extent as the sankey_mm attribute and its geometry as
# sankey_parts for sankey_svg.
panel_split_sankey <- function(edits, pieces, search, target_title,
                               block_mm = c(20, 13, 18, 46), gap_mm = c(12, 12, 16)) {
  placed <- sankey_place(search$links, search$orders, search$lane_mm, search$node_gap_mm)
  titles <- c("protein region", "edit", "consequence", target_title)
  left <- cumsum(c(0, head(block_mm, -1) + gap_mm))
  nodes <- placed$nodes
  nodes$xmin <- left[nodes$stage]
  nodes$xmax <- left[nodes$stage] + block_mm[nodes$stage]
  is_edit <- nodes$stage == 2
  nodes$fill <- ifelse(is_edit, edits$fill[match(nodes$level, edits$edit)], SANKEY_NODE_FILL)
  counts <- vapply(seq_len(nrow(nodes)), function(row) {
    stage <- SANKEY_STAGES[nodes$stage[row]]
    if (stage == "target") return(length(unique(pieces$edit[pieces$target == nodes$level[row]])))
    if (stage == "edit") return(1L)
    sum(edits[[stage]] == nodes$level[row])
  }, integer(1))
  nodes$text <- ifelse(is_edit, nodes$level, sprintf("%s (%d)", nodes$level, counts))

  links <- placed$links
  ribbons <- do.call(rbind, lapply(seq_len(nrow(links)), function(row) {
    link <- links[row, ]
    x0 <- left[link$gap] + block_mm[link$gap]
    x1 <- left[link$gap + 1]
    upper <- sankey_sigmoid(x0, x1, link$y0, link$y1)
    lower <- sankey_sigmoid(x0, x1, link$y0 - 2 * link$half, link$y1 - 2 * link$half)
    data.frame(edit = link$edit, group = row, fill = edits$fill[edits$edit == link$edit],
               x = c(upper$x, rev(lower$x)), y = c(upper$y, rev(lower$y)))
  }))

  top <- max(nodes$ymax) + 3
  bottom <- min(nodes$ymin)
  width_mm <- tail(left, 1) + tail(block_mm, 1)
  keys <- sankey_fitness_keys(edits$fitness)
  key_fill <- edits$fill[match(keys, edits$fitness)]
  key_x <- cumsum(c(0, head(nchar(keys), -1) * 1.45 + 8))
  key_frame <- data.frame(x = key_x, y = bottom - 4, text = keys, fill = key_fill)

  panel <- ggplot() +
    geom_polygon(data = ribbons, aes(x = .data$x, y = .data$y, group = .data$group,
                                     fill = .data$fill), alpha = 0.55) +
    geom_rect(data = nodes, aes(xmin = .data$xmin, xmax = .data$xmax,
                                ymin = .data$ymin, ymax = .data$ymax, fill = .data$fill),
              alpha = 0.85) +
    geom_text(data = nodes, aes(x = .data$xmin + 0.8, y = (.data$ymin + .data$ymax) / 2,
                                label = .data$text),
              hjust = 0, size = minor_mm, family = font) +
    annotate("text", x = left, y = top, label = titles, hjust = 0, vjust = 0,
             size = minor_mm, family = font) +
    geom_rect(data = key_frame, aes(xmin = .data$x, xmax = .data$x + 2.4,
                                    ymin = .data$y - 1.2, ymax = .data$y + 1.2,
                                    fill = .data$fill), alpha = 0.55) +
    geom_text(data = key_frame, aes(x = .data$x + 3.4, y = .data$y, label = .data$text),
              hjust = 0, size = minor_mm, family = font) +
    scale_fill_identity() +
    coord_fixed(clip = "off", xlim = c(0, width_mm), ylim = c(bottom - 6, top + 2),
                expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(1, 1, 1, 1, "mm"))
  structure(panel, sankey_mm = c(width = width_mm, height = top - bottom + 8),
            sankey_parts = list(nodes = nodes, ribbons = ribbons, left = left, top = top,
                                bottom = bottom, titles = titles, width = width_mm,
                                crossings = search$count))
}

# Hover text per edit: its stages and the numbers behind each piece.
sankey_tooltips <- function(edits, pieces_list) {
  vapply(seq_len(nrow(edits)), function(row) {
    parts <- vapply(names(pieces_list), function(name) {
      pieces <- pieces_list[[name]]
      sprintf("%s: %s", name, paste(pieces$text[pieces$edit == edits$edit[row]],
                                    collapse = "; "))
    }, character(1))
    sprintf("%s, residue %d, %s, %s, %s. %s.", edits$edit[row], as.integer(edits$residue[row]),
            edits$region[row], edits$consequence[row], edits$fitness[row],
            paste(parts, collapse = ". "))
  }, character(1))
}

svg_escape <- function(text) {
  for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"))) {
    text <- gsub(pair[1], pair[2], text, fixed = TRUE)
  }
  text
}

# The panel as an SVG with one group per edit: its ribbons, its edit block and
# its hover text. Hovering a group dims the others through CSS; the page needs
# no script. knitr prints it with knitr::asis_output.
sankey_svg <- function(panel, tooltips, scale = 4, dim_opacity = 0.15) {
  parts <- attr(panel, "sankey_parts")
  text_px <- scale * minor_pt * 25.4 / 72
  y_top <- parts$top + 4
  px <- function(x) scale * x
  py <- function(y) scale * (y_top - y)
  nodes <- parts$nodes
  edit_nodes <- nodes[nodes$stage == 2, ]
  groups <- vapply(edit_nodes$level, function(edit) {
    one <- parts$ribbons[parts$ribbons$edit == edit, ]
    polygons <- vapply(split(one, one$group), function(piece)
      sprintf('<polygon points="%s" fill="%s" fill-opacity="0.55"/>',
              paste(sprintf("%.1f,%.1f", px(piece$x), py(piece$y)), collapse = " "),
              piece$fill[1]), character(1))
    node <- edit_nodes[edit_nodes$level == edit, ]
    sprintf(paste0('<g class="edit"><title>%s</title>%s',
                   '<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" fill-opacity="0.85"/>',
                   '<text x="%.1f" y="%.1f">%s</text></g>'),
            svg_escape(tooltips[[edit]]), paste(polygons, collapse = ""),
            px(node$xmin), py(node$ymax), px(node$xmax - node$xmin),
            scale * (node$ymax - node$ymin), node$fill, px(node$xmin + 0.8),
            py((node$ymin + node$ymax) / 2) + text_px / 3, svg_escape(edit))
  }, character(1))
  other <- nodes[nodes$stage != 2, ]
  rects <- sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>',
                   px(other$xmin), py(other$ymax), px(other$xmax - other$xmin),
                   scale * (other$ymax - other$ymin), SANKEY_NODE_FILL)
  labels <- sprintf('<text x="%.1f" y="%.1f">%s</text>', px(other$xmin + 0.8),
                    py((other$ymin + other$ymax) / 2) + text_px / 3, svg_escape(other$text))
  titles <- sprintf('<text x="%.1f" y="%.1f">%s</text>', px(parts$left), py(parts$top),
                    svg_escape(parts$titles))
  style <- sprintf(paste("svg.sankey text { font-family: %s; fill: black; }",
                         "svg.sankey g.edit { cursor: pointer; }",
                         "svg.sankey:hover g.edit { opacity: %s; }",
                         "svg.sankey g.edit:hover { opacity: 1; }"), font, dim_opacity)
  knitr::asis_output(paste0(
    '<svg class="sankey" xmlns="http://www.w3.org/2000/svg" ',
    sprintf('viewBox="0 0 %.0f %.0f" width="100%%" style="font-size:%.1fpx">',
            px(parts$width + 2), py(parts$bottom - 2), text_px),
    "<style>", style, "</style>",
    paste(rects, collapse = ""), paste(labels, collapse = ""),
    paste(groups, collapse = ""), paste(titles, collapse = ""), "</svg>"))
}
