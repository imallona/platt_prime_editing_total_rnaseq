"""The figures the Snakemake rule expects are the ones the report saves.

A figure renamed in one place and not the other leaves the rule waiting for a
file the report never writes.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rule_names():
    text = (ROOT / "workflow" / "rules" / "reports.smk").read_text()
    block = re.search(r"FIGURE_NAMES = \[(.*?)\]", text, re.S).group(1)
    return re.findall(r'"([^"]+)"', block)


def saved_names():
    text = (ROOT / "workflow" / "report" / "assembled_figures.Rmd").read_text()
    return re.findall(r'save_(?:figure|guarded)\([^,]+,\s*"([^"]+)"', text)


def test_the_rule_and_the_report_name_the_same_figures():
    assert sorted(rule_names()) == sorted(saved_names())


def test_every_saved_figure_is_linked_once():
    text = (ROOT / "workflow" / "report" / "assembled_figures.Rmd").read_text()
    linked = re.findall(r'figure_link\("([^"]+)"\)', text)
    assert sorted(linked) == sorted(saved_names())


def test_variants_name_their_parent():
    for name in rule_names():
        if name.startswith("variant_"):
            assert re.match(r"variant_(supplementary_)?figure_\d", name), name
