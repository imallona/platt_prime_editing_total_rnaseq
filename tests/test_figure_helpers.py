"""The counting helpers behind the assembled figures, on tables small enough
to count by hand.

The Total column of figure 3g, the literature counts of 3j, the cohort sizes
of the 3i strip, the acceptor reads of 3f and the read set pairs of
supplementary 3.1e.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
PACKAGES = ["ggplot2", "dplyr", "tidyr", "readr", "patchwork"]


def r_available():
    if RSCRIPT is None:
        return False
    check = "quit(status = !all(sapply(c(%s), requireNamespace, quietly = TRUE)))" % \
        ", ".join(f'"{p}"' for p in PACKAGES)
    return subprocess.run([RSCRIPT, "-e", check], capture_output=True).returncode == 0


pytestmark = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")


def run_r(code, check=True):
    prelude = "suppressMessages({library(ggplot2); library(dplyr); library(tidyr); " \
              "library(readr); library(patchwork)});"
    prelude += "".join(f'source("{REPORT / name}");'
                       for name in ("theme.R", "outliers.R", "figures.R"))
    result = subprocess.run([RSCRIPT, "-e", prelude + code], capture_output=True,
                            text=True, cwd=ROOT)
    if check:
        assert result.returncode == 0, result.stderr
    return result


def lines(code):
    return [line.split("\t") for line in run_r(code).stdout.strip().splitlines()]


def test_total_column_is_the_sum_over_the_classes():
    rows = lines('''
counts <- tibble(condition_id = c("K700E", "K700E", "K700E", "G915R", "G915R"),
                 event = factor(c("SE", "A3SS", "SE", "A3SS", "RI"),
                                levels = c("SE", "A3SS", "RI")),
                 n_significant = c(2, 5, 1, 0, 3))
out <- with_total_column(counts, c("SE", "A3SS", "RI")) %>% arrange(condition_id, event)
stopifnot(identical(levels(out$event), c("Total", "SE", "A3SS", "RI")))
cat(paste(out$condition_id, out$event, out$n, sep = "\\t"), sep = "\\n")''')
    got = {(edit, event): float(n) for edit, event, n in rows}
    assert got[("K700E", "Total")] == 8
    assert got[("K700E", "SE")] == 3, "two rows of one class add up"
    assert got[("G915R", "Total")] == 3
    assert ("G915R", "SE") not in got


def test_literature_gene_counts_are_distinct_genes_over_the_whole_list():
    rows = lines('''
calls <- tibble(condition_id = c("K700E", "K700E", "K700E", "K700E", "K700E", "G915R"),
                gene = c("Dlst", "ACTB", "BRD9", NA, "DLST", "GAPDH"))
out <- literature_gene_counts(calls, c("DLST", "BRD9"), c("K700E", "G915R", "P363P"))
cat(paste(out$condition_id, out$events, out$genes, sep = "\\t"), sep = "\\n")''')
    got = {edit: (int(events), genes) for edit, events, genes in rows}
    assert got["K700E"] == (5, "2"), "a gene counts once whatever its case"
    assert got["G915R"] == (1, "0")
    assert got["P363P"] == (0, "NA"), "no calls is not 0"


def test_cohort_recovery_takes_the_cohort_side_as_denominator():
    rows = lines('''
pairs <- tibble(class = "A3SS",
                kind = c("edit against cohort", "edit against cohort", "edit against edit"),
                a = c("T358A", "K700E, BRCA", "K700E"), b = c("E902K, BLCA", "K700E", "G915R"),
                n_a = c(1, 134, 10), n_b = c(127, 51, 10), n_shared = c(1, 36, 5),
                p_hypergeometric = c(0.012, 1e-50, 0.5))
out <- cohort_recovery(pairs, "A3SS", c("T358A", "K700E", "G915R"), 0.05)
cat(paste(out$edit, out$cohort, out$edit_events, out$cohort_events,
          round(out$recovered, 4), out$significant, sep = "\\t"), sep = "\\n")''')
    got = {(edit, cohort): rest for edit, cohort, *rest in rows}
    assert set(got) == {("T358A", "E902K, BLCA"), ("K700E", "K700E, BRCA")}
    assert got[("T358A", "E902K, BLCA")] == ["1", "127", "0.0079", "TRUE"], \
        "one shared event of the cohort's 127, not one of the edit's one"
    assert got[("K700E", "K700E, BRCA")] == ["51", "134", "0.2687", "TRUE"], \
        "the cohort named first is still the cohort"


A3SS_MODEL = '''
row <- tibble(contrast = "K700E_vs_intergenic", event = "A3SS", event_id = 1,
              exons = "%s")
junctions <- tibble(contrast = row$contrast, event = "A3SS", event_id = 1,
                    sample_id = c("e1", "e1", "e1", "c1", "c1", "c2"),
                    side = c("edit", "edit", "edit", "control", "control", "control"),
                    junction_start = c(%s), junction_end = c(%s),
                    reads = c(30, 10, 500, 5, 95, 7))
out <- acceptor_reads(row, junctions) %%>%% arrange(sample_id)
cat(paste(out$sample_id, out$upstream, out$downstream, out$reads,
          round(out$upstream_share), sep = "\\t"), sep = "\\n")
'''


def test_the_long_form_of_an_alternative_site_is_marked():
    rows = lines('''
boxes <- event_exons("100-200;500-600;550-600")
cat(paste(boxes$from, boxes$to, boxes$long_form, sep = "\\t"), sep = "\\n")''')
    marked = {(start, end): long for start, end, long in rows}
    assert marked == {("500", "600"): "TRUE", ("100", "200"): "FALSE",
                      ("550", "600"): "FALSE"}


def test_a3ss_forms_give_the_shift_between_the_acceptors():
    rows = lines('''
forms <- a3ss_forms("100-200;500-600;550-600")
cat(forms$shift, forms$flank$to, forms$long$from, forms$short$from, sep = "\\t")''')
    assert rows == [["50", "200", "500", "550"]]


def test_acceptor_reads_split_the_junctions_by_acceptor_on_the_plus_strand():
    # The flanking exon ends at 200; the long form starts at 500, the short
    # at 550. The 500 read junction to 540 joins neither acceptor.
    rows = lines(A3SS_MODEL % ("100-200;500-600;550-600",
                               "200, 200, 200, 200, 200, 300",
                               "500, 550, 540, 500, 550, 500"))
    assert rows == [["c1", "5", "95", "100", "5"], ["c2", "0", "0", "0", "NA"],
                    ["e1", "30", "10", "40", "75"]], \
        "c2's only junction misses both acceptors and leaves it without a share"


def test_acceptor_reads_split_the_junctions_by_acceptor_on_the_minus_strand():
    # On the minus strand the forms share their start and the flanking exon
    # sits to the right, so the junctions run from the forms' ends to 900.
    rows = lines(A3SS_MODEL % ("500-600;500-650;900-1000",
                               "650, 600, 620, 650, 600, 640",
                               "900, 900, 900, 900, 900, 900"))
    assert rows == [["c1", "5", "95", "100", "5"], ["c2", "0", "0", "0", "NA"],
                    ["e1", "30", "10", "40", "75"]]


def test_literature_genes_are_ordered_by_edits_and_filtered():
    rows = lines('''
calls <- tibble(condition_id = c("A", "B", "C", "A", "B", "A", "A"),
                gene = c("DLST", "DLST", "DLST", "BRD9", "BRD9", "SUGP1", "SUGP1"))
cat(literature_gene_order(calls, c("DLST", "BRD9", "SUGP1"), c("A", "B", "C"),
                          min_edits = 2), sep = "\\n")''')
    assert [row[0] for row in rows] == ["DLST", "BRD9"]


def test_cohort_sizes_come_from_the_pairs_the_test_used():
    rows = lines('''
pairs <- tibble(class = "A3SS", kind = "edit against cohort",
                a = c("K700E", "K700E, CLL (Tang)", "G915R"),
                b = c("K700E, CLL (Tang)", "G915R", "R625H, UVM"),
                n_a = c(40, 19, 12), n_b = c(19, 12, 313))
sizes <- cohort_tested_counts(pairs, "A3SS", c("K700E", "G915R"))
cat(paste(names(sizes), sizes, sep = "\\t"), sep = "\\n")''')
    assert dict(rows) == {"K700E, CLL (Tang)": "19", "R625H, UVM": "313"}


def test_cohort_sizes_refuse_a_cohort_with_two_sizes():
    result = run_r('''
pairs <- tibble(class = "joint", kind = "edit against cohort",
                a = c("K700E", "G915R"), b = c("R625H, UVM", "R625H, UVM"),
                n_a = c(40, 12), n_b = c(858, 118))
cohort_tested_counts(pairs, "joint", c("K700E", "G915R"))''', check=False)
    assert result.returncode != 0
    assert "R625H, UVM" in result.stderr


def test_read_set_counts_pair_the_runs_on_contrast_and_class():
    rows = lines('''
summary <- tibble(read_set = rep(c("all_reads", "reads_125nt"), each = 2),
                  contrast = "K700E_vs_intergenic", event = rep(c("SE", "RI"), 2),
                  n_significant = c(10, 4, 8, 4))
out <- read_set_counts(summary) %>% arrange(event)
cat(paste(out$event, out$all_reads, out$reads_125nt, sep = "\\t"), sep = "\\n")''')
    assert rows == [["RI", "4", "4"], ["SE", "10", "8"]]


def test_compact_count_rounds_thousands_to_the_digits_asked():
    out = run_r('cat(compact_count(c(363, 3256, NA)), compact_count(4855, digits = 0), '
                'sep = "|")').stdout
    assert out.split("|") == ["363", "3.3k", "", "5k"]


SASHIMI_EVENTS = '''
events <- tibble(contrast = "K700E_vs_intergenic", event = "A3SS", event_id = c(1, 2),
                 gene = "TMEM14C", chrom = "chr6", strand = "+", start = 100, end = 900,
                 exons = c("100-200;500-900;800-900", "100-200;650-900;700-900"))
keys <- c("chr6:+:200:100:900:500:900:800", "chr6:+:200:100:900:650:900:700")
'''


def test_sashimi_choice_takes_the_event_whose_exons_join_the_reads():
    out = run_r(SASHIMI_EVENTS + '''
junctions <- tibble(contrast = "K700E_vs_intergenic", event = "A3SS", event_id = c(1, 1, 2, 2),
                    side = "edit", junction_start = 200, junction_end = c(650, 700, 650, 700),
                    reads = c(40, 300, 40, 300))
calls <- tibble(condition_id = "K700E", event = "A3SS", gene = "TMEM14C",
                key = keys, delta_psi = c(0.4, 0.2))
chosen <- choose_track_events(events, calls, junctions, "TMEM14C", "K700E", "TMEM14C", n = 1)
cat(chosen$event_id, chosen$joined_reads)''').stdout.split()
    assert out == ["2", "340"], "the first row with the larger deltaPSI joins no read"


def test_sashimi_choice_without_reads_takes_the_strongest_call_of_the_event():
    out = run_r(SASHIMI_EVENTS + '''
junctions <- tibble(contrast = character(), event = character(), event_id = numeric(),
                    side = character(), junction_start = numeric(),
                    junction_end = numeric(), reads = numeric())
calls <- tibble(condition_id = "K700E", event = "A3SS", gene = "TMEM14C",
                key = keys, delta_psi = c(0.2, -0.4))
chosen <- choose_track_events(events, calls, junctions, "TMEM14C", "K700E", "TMEM14C", n = 1)
cat(chosen$event_id)''').stdout.split()
    assert out == ["2"], "matched on coordinates, not on the gene or the row order"
