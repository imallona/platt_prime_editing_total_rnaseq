"""The split edit Sankey and its inputs, on tables small enough to count by hand.

The drawing is checked through the geometry the panel returns: node and link
counts, the page extent, crossings, and the groups the interactive SVG carries.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
PACKAGES = ["ggplot2"]


def r_available():
    if RSCRIPT is None:
        return False
    check = "quit(status = !all(sapply(c(%s), requireNamespace, quietly = TRUE)))" % \
        ", ".join(f'"{p}"' for p in PACKAGES)
    return subprocess.run([RSCRIPT, "-e", check], capture_output=True).returncode == 0


needs_r = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")
pytestmark = needs_r


def run_r(code):
    prelude = "suppressMessages(library(ggplot2));"
    prelude += "".join(f'source("{REPORT / name}");' for name in ("theme.R", "sankey.R"))
    return subprocess.run([RSCRIPT, "-e", prelude + FIXTURES + code], capture_output=True,
                          text=True, cwd=ROOT)


def passes(code):
    result = run_r(code)
    assert result.returncode == 0, result.stderr
    return result.stdout


def stops_with(code, message):
    result = run_r(code)
    assert result.returncode != 0, "the call passed"
    assert message in result.stderr, result.stderr


# Twenty HEAT repeats 30 residues long with a 10 residue linker after each,
# H1 at 491. Four programs; three controls a little apart; four edits:
# K700E rises in program_1 only, G241ter (G241* in the screen) equally in 1 and
# 2, L544P matches a control, T358A rises in 1, 2 and 3.
FIXTURES = r"""
repeats <- data.frame(`repeat` = 1:20, start = 491 + 40 * (0:19),
                      end = 491 + 40 * (0:19) + 30, check.names = FALSE);
usage_row <- function(variant, values, cells) {
  data.frame(subset = "all_moi1", variant = variant,
             program = paste0("program_", seq_along(values) - 1),
             mean_usage = values / sum(values), n_cells = cells)
};
usage <- rbind(
  usage_row("inter_a", c(0.25, 0.25, 0.25, 0.25), 200),
  usage_row("inter_b", c(0.26, 0.24, 0.25, 0.25), 200),
  usage_row("inter_c", c(0.24, 0.26, 0.25, 0.25), 200),
  usage_row("K700E", c(0.2, 0.4, 0.2, 0.2), 200),
  usage_row("G241*", c(0.15, 0.35, 0.35, 0.15), 200),
  usage_row("L544P", c(0.25, 0.25, 0.25, 0.25), 200),
  usage_row("T358A", c(0.1, 0.3, 0.3, 0.3), 200));
labels <- data.frame(program = paste0("program_", 0:3),
                     label = c("ribosome", "stress", "adhesion", "histones"));
features <- data.frame(
  edit = c("K700E", "G241ter", "L544P", "T358A"),
  residue = c(700L, 241L, 544L, 358L),
  consequence = c("missense", "nonsense", "missense", "missense"),
  fitness_first_day = c(12L, 9L, NA, 12L),
  events_a3ss = c(100, 10, 0, NA), a3ss_upstream_share = c(0.75, 0.5, NA, NA),
  events_se = c(50, 90, 0, 5), events_mxe = c(50, 0, 0, 0),
  events_ri = c(0, 0, 0, 5), events_a5ss = c(0, 0, 0, 0),
  stringsAsFactors = FALSE);
edits <- sankey_edits(features, repeats);
programs <- sankey_program_pieces(usage, labels, edits);
splicing <- sankey_splicing_pieces(features);
"""


def values(out):
    return out.strip().split("|")


def test_a_residue_before_the_first_repeat_is_n_terminal():
    out = passes('cat(sankey_region(c(1, 241, 490), repeats), sep = "|")')
    assert values(out) == ["N-terminal"] * 3


def test_repeat_boundaries_map_to_their_region():
    # H1 starts at 491, H3 ends at 601, H4 starts at 611, H8 ends at 801,
    # H9 starts at 811, H12 ends at 961, H13 starts at 971.
    out = passes('cat(sankey_region(c(491, 601, 611, 801, 811, 961, 971, 1275), repeats),'
                 ' sep = "|")')
    assert values(out) == ["HEAT 1-3", "HEAT 1-3", "HEAT 4-8", "HEAT 4-8",
                           "HEAT 9-12", "HEAT 9-12", "HEAT 13-20", "HEAT 13-20"]


def test_a_linker_residue_goes_with_the_repeat_before_it():
    # 605 lies between H3 (ends 601) and H4 (starts 611).
    out = passes('cat(sankey_region(c(605, 805), repeats), sep = "|")')
    assert values(out) == ["HEAT 1-3", "HEAT 4-8"]


def test_the_edit_table_carries_region_and_fitness():
    out = passes('cat(edits$region, sep = "|"); cat("\\n"); cat(edits$fitness, sep = "|")')
    regions, fitness = out.strip().split("\n")
    assert regions.split("|") == ["HEAT 4-8", "N-terminal", "HEAT 1-3", "N-terminal"]
    assert fitness.split("|") == ["depleted from day 12", "depleted from day 9",
                                  "not depleted", "depleted from day 12"]


def test_fitness_levels_run_from_the_earliest_day_to_never():
    out = passes('cat(sankey_fitness_levels(c(16, NA, 9, 12, 9)), sep = "|")')
    assert values(out) == ["depleted from day 9", "depleted from day 12",
                           "depleted from day 16", "not depleted"]


def test_not_depleted_is_blue_and_depleted_days_darken_earlier():
    out = passes('colours <- sankey_fitness_colours(sankey_fitness_levels(c(9, 12, 16, NA)));'
                 'cat(colours[["not depleted"]]);'
                 'light <- colSums(col2rgb(colours[1:3]));'
                 'cat("|", all(diff(light) > 0))')
    colour, darker_first = values(out)
    assert colour.strip() == "#2f6fc0"
    assert darker_first.strip() == "TRUE"


def test_the_legend_orders_days_numerically():
    out = passes('cat(sankey_fitness_keys(c("depleted from day 12", "not depleted",'
                 ' "depleted from day 9", "depleted from day 16", "depleted from day 9")),'
                 ' sep = "|")')
    assert values(out) == ["depleted from day 9", "depleted from day 12",
                           "depleted from day 16", "not depleted"]


def test_program_shares_sum_to_one_per_edit():
    out = passes('cat(round(tapply(programs$share, programs$edit, sum), 10), sep = "|")')
    assert set(values(out)) == {"1"}


def test_a_single_rise_takes_the_whole_lane():
    out = passes('one <- programs[programs$edit == "K700E", ];'
                 'cat(one$target, one$share, sep = "|")')
    assert values(out) == ["1 stress", "1"]


def test_two_equal_rises_split_the_lane_evenly():
    out = passes('two <- programs[programs$edit == "G241ter", ];'
                 'cat(sort(two$target), round(two$share, 2), sep = "|")')
    assert values(out) == ["1 stress", "2 adhesion", "0.5", "0.5"]


def test_ter_is_read_as_the_screen_star():
    out = passes('cat(nrow(programs[programs$edit == "G241ter", ]))')
    assert out.strip() == "2"


def test_an_edit_like_a_control_has_no_program():
    out = passes('none <- programs[programs$edit == "L544P", ];'
                 'cat(none$target, none$share, sep = "|")')
    assert values(out)[:2] == ["no program beyond controls", "1"]


def test_at_most_max_programs_per_edit():
    out = passes('three <- programs[programs$edit == "T358A", ];'
                 'two <- sankey_program_pieces(usage, labels, edits, max_programs = 2);'
                 'cat(nrow(three), nrow(two[two$edit == "T358A", ]), sep = "|")')
    assert values(out) == ["3", "2"]


def test_the_strongest_programs_are_kept_under_the_cap():
    out = passes('usage$mean_usage[usage$variant == "T358A"] <- c(0.1, 0.4, 0.3, 0.2) / 1;'
                 'kept <- sankey_program_pieces(usage, labels, edits, max_programs = 1);'
                 'cat(kept$target[kept$edit == "T358A"])')
    assert out.strip() == "1 stress"


def test_the_ceiling_rises_for_an_edit_with_fewer_cells():
    """The same modest rise is called on 200 cells and not on 5."""
    code = ('usage$mean_usage[usage$variant == "L544P"] <- c(0.24, 0.28, 0.24, 0.24) / 1;'
            'usage$n_cells[usage$variant == "L544P"] <- %d;'
            'got <- sankey_program_pieces(usage, labels, edits);'
            'cat(got$target[got$edit == "L544P"], sep = "|")')
    assert values(passes(code % 200)) == ["1 stress"]
    assert values(passes(code % 5)) == ["no program beyond controls"]


def test_an_edit_without_usage_stops():
    stops_with('edits$edit[1] <- "Z999Z"; sankey_program_pieces(usage, labels, edits)',
               "no cNMF usage for Z999Z")


def test_too_few_controls_stop():
    stops_with('sankey_program_pieces(usage[!usage$variant %in% c("inter_b", "inter_c"), ],'
               ' labels, edits)', "fewer than three controls")


def test_the_other_subset_is_ignored():
    out = passes('extra <- usage; extra$subset <- "mixscape_perturbed";'
                 'extra$mean_usage <- 0.25;'
                 'again <- sankey_program_pieces(rbind(usage, extra), labels, edits);'
                 'cat(identical(again$target, programs$target))')
    assert out.strip() == "TRUE"


def test_splicing_shares_sum_to_one_per_edit():
    out = passes('cat(round(tapply(splicing$share, splicing$edit, sum), 10), sep = "|")')
    assert set(values(out)) == {"1"}


def test_a3ss_is_split_by_the_upstream_share():
    out = passes('one <- splicing[splicing$edit == "K700E", ];'
                 'cat(one$target, round(one$share, 6), sep = "|")')
    # 75 upstream, 25 downstream, 50 SE, 50 MXE out of 200.
    assert values(out) == ["A3SS upstream", "A3SS downstream", "SE", "MXE",
                           "0.375", "0.125", "0.25", "0.25"]


def test_classes_without_events_are_dropped():
    out = passes('cat(splicing$target[splicing$edit == "G241ter"], sep = "|")')
    assert values(out) == ["A3SS upstream", "A3SS downstream", "SE"]


def test_a_missing_count_is_read_as_zero():
    out = passes('one <- splicing[splicing$edit == "T358A", ];'
                 'cat(one$target, one$share, sep = "|")')
    assert values(out) == ["SE", "RI", "0.5", "0.5"]


def test_an_edit_without_events_keeps_one_lane():
    out = passes('none <- splicing[splicing$edit == "L544P", ];'
                 'cat(none$target, none$share, sep = "|")')
    assert values(out)[:2] == ["no events", "1"]


def test_whole_lanes_before_the_split_and_pieces_after():
    out = passes('links <- sankey_links(edits, splicing);'
                 'cat(tapply(links$value, links$gap, length), sep = "|"); cat("|");'
                 'cat(tapply(links$value, links$gap, sum), sep = "|")')
    lengths_and_sums = values(out)
    # K700E 4 classes, G241ter 3, L544P 1 (no events), T358A 2.
    assert lengths_and_sums[:3] == ["4", "4", "10"]
    assert lengths_and_sums[3:] == ["4", "4", "4"]


def test_node_heights_are_lanes_times_the_lane_width():
    out = passes('found <- sankey_search(edits, splicing,'
                 ' intersect(c(SANKEY_EVENT_CLASSES, SANKEY_NO_EVENTS), splicing$target));'
                 'placed <- sankey_place(found$links, found$orders, 3, 2);'
                 'nodes <- placed$nodes;'
                 'regions <- nodes[nodes$stage == 1, ];'
                 'cat(regions$level, round(regions$ymax - regions$ymin, 6), sep = "|")')
    assert values(out) == ["N-terminal", "HEAT 1-3", "HEAT 4-8", "6", "3", "3"]


def test_region_sorted_edits_do_not_cross_in_the_first_gap():
    out = passes('found <- sankey_search(edits, programs, sankey_target_start(edits, programs));'
                 'placed <- sankey_place(found$links, found$orders, 3, 2);'
                 'placed$links <- placed$links[placed$links$gap == 1, ];'
                 'cat(sankey_crossings(placed))')
    assert out.strip() == "0"


def test_crossings_count_a_swapped_pair():
    out = passes('orders <- list(region = c("N-terminal", "HEAT 1-3", "HEAT 4-8"),'
                 ' edit = c("L544P", "K700E", "G241ter", "T358A"),'
                 ' consequence = c("missense", "nonsense"),'
                 ' target = sankey_target_start(edits, programs));'
                 'placed <- sankey_place(sankey_links(edits, programs), orders, 3, 2);'
                 'placed$links <- placed$links[placed$links$gap == 1, ];'
                 'cat(sankey_crossings(placed))')
    assert int(out.strip()) > 0


def test_the_search_is_deterministic():
    out = passes('start <- sankey_target_start(edits, programs);'
                 'a <- sankey_search(edits, programs, start);'
                 'b <- sankey_search(edits, programs, start);'
                 'cat(identical(a$orders, b$orders), a$count == b$count)')
    assert out.strip() == "TRUE TRUE"


def test_the_search_never_ends_worse_than_it_started():
    out = passes('start <- sankey_target_start(edits, programs);'
                 'links <- sankey_links(edits, programs);'
                 'naive <- list(region = intersect(SANKEY_REGIONS, edits$region),'
                 ' edit = edits$edit[order(match(edits$region, SANKEY_REGIONS),'
                 ' edits$consequence, edits$residue)],'
                 ' consequence = unique(edits$consequence), target = start);'
                 'before <- sankey_crossings(sankey_place(links, naive, 3.2, 2.4));'
                 'found <- sankey_search(edits, programs, start);'
                 'cat(found$count <= before)')
    assert out.strip() == "TRUE"


def test_a_fixed_edit_order_is_kept():
    out = passes('fixed <- c("T358A", "G241ter", "L544P", "K700E");'
                 'found <- sankey_search(edits, splicing, unique(splicing$target),'
                 ' edit_order = fixed);'
                 'cat(found$orders$edit, sep = "|")')
    assert values(out) == ["T358A", "G241ter", "L544P", "K700E"]


def test_the_panel_reports_its_page_size_and_one_block_per_edit():
    out = passes('found <- sankey_search(edits, programs, sankey_target_start(edits, programs));'
                 'panel <- panel_split_sankey(edits, programs, found, "programs");'
                 'extent <- attr(panel, "sankey_mm");'
                 'parts <- attr(panel, "sankey_parts");'
                 'cat(all(extent > 0), sum(parts$nodes$stage == 2),'
                 ' length(unique(parts$ribbons$group)), inherits(panel, "ggplot"), sep = "|")')
    ok, blocks, ribbons, is_plot = values(out)
    assert ok == "TRUE" and is_plot == "TRUE"
    assert blocks == "4"
    # Four lanes over two whole gaps and seven program pieces.
    assert ribbons == str(4 + 4 + 7)


def test_node_labels_count_edits_not_pieces():
    out = passes('found <- sankey_search(edits, programs, sankey_target_start(edits, programs));'
                 'parts <- attr(panel_split_sankey(edits, programs, found, "programs"),'
                 ' "sankey_parts");'
                 'cat(parts$nodes$text[parts$nodes$stage == 4], sep = "|")')
    labels = values(out)
    assert "1 stress (3)" in labels
    assert "no program beyond controls (1)" in labels


def test_the_panel_draws():
    out = passes('found <- sankey_search(edits, splicing, unique(splicing$target));'
                 'panel <- panel_split_sankey(edits, splicing, found, "splicing");'
                 'path <- tempfile(fileext = ".png");'
                 'ggsave(path, panel, width = 6, height = 4, dpi = 50);'
                 'cat(file.exists(path))')
    assert out.strip() == "TRUE"


def test_the_svg_has_one_group_per_edit_with_its_tooltip():
    out = passes('found <- sankey_search(edits, programs, sankey_target_start(edits, programs));'
                 'panel <- panel_split_sankey(edits, programs, found, "programs");'
                 'hover <- setNames(sankey_tooltips(edits, list(programs = programs,'
                 ' splicing = splicing)), edits$edit);'
                 'svg <- as.character(sankey_svg(panel, hover));'
                 'cat(lengths(regmatches(svg, gregexpr("<g class=\\"edit\\">", svg))));'
                 'cat("|", grepl("<title>K700E, residue 700, HEAT 4-8", svg, fixed = TRUE))')
    groups, titled = values(out)
    assert groups.strip() == "4"
    assert titled.strip() == "TRUE"


def test_the_svg_escapes_markup():
    out = passes('found <- sankey_search(edits, programs, sankey_target_start(edits, programs));'
                 'panel <- panel_split_sankey(edits, programs, found, "programs & more");'
                 'hover <- setNames(rep("a < b & c", 4), edits$edit);'
                 'svg <- as.character(sankey_svg(panel, hover));'
                 'cat(grepl("a &lt; b &amp; c", svg, fixed = TRUE),'
                 ' grepl("programs &amp; more", svg, fixed = TRUE))')
    assert out.strip() == "TRUE TRUE"


def test_the_tooltip_lists_both_readouts():
    out = passes('hover <- sankey_tooltips(edits, list(programs = programs, splicing = splicing));'
                 'cat(hover[1])')
    assert out.startswith("K700E, residue 700, HEAT 4-8, missense, depleted from day 12.")
    assert "programs: 1 stress" in out
    assert "splicing: A3SS upstream 75 of 200" in out
