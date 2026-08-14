# Reading rMATS MATS tables, shared by the reports that count events.
#
# The coverage rule is the R half of the one in workflow/scripts/collect_rmats.py.
# Changing one without the other makes a report disagree with the summary table.
# ADR 0007.

# Lowest inclusion plus skipping count over the replicates of both groups. rMATS
# writes those counts comma separated, one value per replicate.
informative_reads <- function(table) {
  lowest <- function(inclusion, skipping) {
    left <- strsplit(inclusion, ",", fixed = TRUE)
    right <- strsplit(skipping, ",", fixed = TRUE)
    vapply(seq_along(left),
           function(i) min(as.numeric(left[[i]]) + as.numeric(right[[i]])),
           numeric(1))
  }
  pmin(lowest(table$IJC_SAMPLE_1, table$SJC_SAMPLE_1),
       lowest(table$IJC_SAMPLE_2, table$SJC_SAMPLE_2))
}

# The coordinate columns that define an event, so the same event is recognised
# across contrasts: rMATS renumbers IDs in every run. They differ between the
# classes, so they are taken by name pattern rather than listed.
rmats_coordinate_pattern <- "(Start_0base|End|ES|EE)$"

rmats_event_key <- function(table) {
  coordinates <- sort(grep(rmats_coordinate_pattern, names(table), value = TRUE))
  do.call(paste, c(list(table$chr, table$strand), table[coordinates],
                   list(sep = ":")))
}
