outlier_rows <- function(data, value, max_labels = 5) {
  values <- dplyr::pull(data, {{ value }})
  quartiles <- stats::quantile(values, c(0.25, 0.75), na.rm = TRUE)
  span <- 1.5 * (quartiles[2] - quartiles[1])
  centre <- mean(quartiles)
  data %>%
    dplyr::filter(!is.na({{ value }}),
                  {{ value }} < quartiles[1] - span |
                    {{ value }} > quartiles[2] + span) %>%
    dplyr::slice_max(abs({{ value }} - centre), n = max_labels,
                     with_ties = FALSE)
}

far_from <- function(data, value, reference, threshold, max_labels = 5) {
  data %>%
    dplyr::filter(!is.na({{ value }}), !is.na({{ reference }}),
                  abs({{ value }} - {{ reference }}) > threshold) %>%
    dplyr::slice_max(abs({{ value }} - {{ reference }}), n = max_labels,
                     with_ties = FALSE)
}

far_from_group <- function(data, x, y, group, max_labels = 5) {
  data %>%
    dplyr::group_by({{ group }}) %>%
    dplyr::mutate(.distance = sqrt(({{ x }} - mean({{ x }}))^2 +
                                   ({{ y }} - mean({{ y }}))^2)) %>%
    dplyr::ungroup() %>%
    dplyr::slice_max(.distance, n = max_labels, with_ties = FALSE) %>%
    dplyr::select(-.distance)
}

repel_label <- function(data, mapping, size = minor_mm) {
  ggrepel::geom_text_repel(data = data, mapping = mapping, size = size,
                           family = font,
                           min.segment.length = 0, max.overlaps = Inf,
                           segment.colour = "grey50", segment.size = 0.3,
                           seed = 1, show.legend = FALSE)
}
