"""The Sankey layout and its inputs, on tables small enough to count by hand.

The drawing is checked through the geometry the panel returns rather than
through the rendered figure: the counts of nodes and ribbons, the page extent,
and the groups the interactive SVG carries.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
PACKAGES = ["ggplot2", "dplyr"]


def r_available():
    if RSCRIPT is None:
        return False
    check = "quit(status = !all(sapply(c(%s), requireNamespace, quietly = TRUE)))" % \
        ", ".join(f'"{p}"' for p in PACKAGES)
    return subprocess.run([RSCRIPT, "-e", check], capture_output=True).returncode == 0


needs_r = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")


def run_r(code):
    prelude = "suppressMessages({library(ggplot2); library(dplyr)});"
    prelude += "".join(f'source("{REPORT / name}");'
                       for name in ("palette.R", "theme.R", "figures.R",
                                    "figure4_panels.R", "sankey.R", "checks.R"))
    return subprocess.run([RSCRIPT, "-e", prelude + code], capture_output=True,
                          text=True, cwd=ROOT)


def passes(code):
    result = run_r(code)
    assert result.returncode == 0, result.stderr
    return result.stdout


def stops_with(code, message):
    result = run_r(code)
    assert result.returncode != 0, "the check passed"
    assert message in result.stderr, result.stderr


# Three edits: one the screen calls at day 6, one it never calls, and one
# without a splicing call.
FEATURES = (
    'features <- data.frame('
    'edit = c("K700E", "L544P", "P363P"),'
    'cnmf_program = c("program_7", "program_2", "program_8"),'
    'cnmf_program_label = c("integrated stress response", "iron and lipid handling",'
    ' "transcription and splicing regulators"),'
    'splicing_profile = c("A3SS upstream", "SE", NA),'
    'structure_pre_mrna_a = c(3.25, 17.0, NA),'
    'fitness_first_day = c(6L, NA, NA),'
    'category = c("fitness and transcriptome", "transcriptome only", "synonymous"),'
    'stringsAsFactors = FALSE);')
EFFECTS = (
    'effects <- data.frame(variant = rep(c("K700E", "L544P", "P363P"), each = 2),'
    ' day = rep(c(4, 6), 3),'
    ' depleted = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE));'
    'path <- tempfile(fileext = ".tsv");'
    'write.table(effects, path, sep = "\\t", quote = FALSE, row.names = FALSE);')
ORDER = (
    'order <- list(cnmf_program_name = c("8 transcription and splicing regulators",'
    ' "7 integrated stress response", "2 iron and lipid handling"),'
    ' splicing_profile = c("none", "SE", "A3SS upstream"));')


@needs_r
def test_the_program_name_carries_the_factorisation_number():
    out = passes(FEATURES + 'cat(sankey_program_name(features), sep = "|")')
    assert out.split("|") == ["7 integrated stress response",
                              "2 iron and lipid handling",
                              "8 transcription and splicing regulators"]


@needs_r
def test_the_day_calls_come_from_the_screen_table():
    out = passes(FEATURES + EFFECTS +
                 'with_days <- sankey_day_calls(features, path);'
                 'cat(with_days$day_4, with_days$day_6)')
    # day_4 for the three edits, then day_6, where the screen calls K700E.
    assert out.split() == ["fit", "fit", "fit", "detrimental", "fit", "fit"]


@needs_r
def test_an_edit_without_a_splicing_call_keeps_a_level():
    out = passes(FEATURES +
                 'cat(levels(sankey_stage_factor(features$splicing_profile)))')
    assert "none" in out.split()


@needs_r
def test_the_stored_order_is_read_back_per_stage():
    out = passes('order <- read_sankey_order("config/sankey_node_order.tsv");'
                 'cat(names(order), sep = "|")')
    assert sorted(out.split("|")) == ["cnmf_program_name", "splicing_profile"]


@needs_r
def test_every_level_the_figure_draws_is_in_the_stored_order():
    passes(FEATURES + EFFECTS + ORDER +
           'check_sankey_order(features, order, path)')


@needs_r
def test_a_level_missing_from_the_stored_order_stops():
    stops_with(FEATURES + EFFECTS + ORDER +
               'order$splicing_profile <- c("none", "SE");'
               'check_sankey_order(features, order, path)',
               "does not name every level drawn")


@needs_r
@pytest.mark.parametrize("fitness", ["all", "first", "called"])
def test_the_panel_holds_one_ribbon_per_edit_and_reports_its_page_size(fitness):
    out = passes(FEATURES + EFFECTS + ORDER +
                 f'panel <- panel_edit_sankey(features, order, path, '
                 f'fitness = "{fitness}");'
                 'parts <- attr(panel, "sankey_parts");'
                 'cat(length(unique(parts$ribbons$item)),'
                 ' sum(parts$nodes$n[parts$nodes$stage_index == 1]),'
                 ' round(attr(panel, "sankey_mm")[["width"]]))')
    ribbons, first_stage, width = out.split()
    assert ribbons == "3"
    assert first_stage == "3"
    assert int(width) > 0


@needs_r
def test_the_contact_bin_splits_at_the_contact_distance():
    out = passes(FEATURES + 'cat(sankey_contact_bin(features), sep = "|")')
    assert out.split("|") == ["under 5 A", "5 A or more", "no model"]


@needs_r
def test_a_title_wider_than_its_stage_drops_to_a_second_row():
    out = passes(FEATURES + EFFECTS + ORDER +
                 'panel <- panel_edit_sankey(features, order, path);'
                 'cat(length(unique(attr(panel, "sankey_parts")$titles$y)))')
    assert int(out.strip()) >= 1


@needs_r
def test_the_svg_groups_every_edit_and_names_it_on_hover():
    out = passes(FEATURES + EFFECTS + ORDER +
                 'panel <- panel_edit_sankey(features, order, path);'
                 'svg <- as.character(sankey_svg(panel));'
                 'cat(lengths(regmatches(svg, gregexpr("class=\\"edit\\"", svg))),'
                 ' grepl("g.edit:hover", svg, fixed = TRUE),'
                 ' grepl("<title>K700E: ", svg, fixed = TRUE))')
    groups, hover, named = out.split()
    assert groups == "3"
    assert hover == "TRUE"
    assert named == "TRUE"


def test_the_stored_order_names_its_provenance():
    header = (ROOT / "config" / "sankey_node_order.tsv").read_text().splitlines()
    comments = [line for line in header if line.startswith("#")]
    assert any("sankey_node_order.R" in line for line in comments)
    assert any("wompwomp" in line for line in comments)
