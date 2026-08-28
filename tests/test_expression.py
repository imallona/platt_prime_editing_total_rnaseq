"""The gene count matrix, the design, and the report wiring.

Two failure modes here are silent. A wrong strand column returns a matrix of
plausible but mostly zero counts, and a design that has lost its blocking term
still fits and still reports p-values.
"""

import re
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import gene_counts_matrix as gcm  # noqa: E402

CONFIG = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
SAMPLES = pd.read_table(ROOT / "config" / "samples.tsv", dtype=str)
PALETTE = pd.read_table(ROOT / "config" / "palette.tsv", comment="#")

# gene id, unstranded, forward, reverse. The three count columns differ so a
# test reading the wrong one cannot pass.
COUNTS_TABLE = "\n".join([
    "N_unmapped\t100\t100\t100",
    "N_multimapping\t200\t200\t200",
    "N_noFeature\t300\t310\t320",
    "N_ambiguous\t40\t41\t42",
    "ENSG01\t10\t1\t9",
    "ENSG02\t20\t2\t18",
])


def write_counts(tmp_path, sample, pool, table=COUNTS_TABLE):
    path = tmp_path / "pass2" / sample / pool / "ReadsPerGene.out.tab"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(table + "\n")
    return str(path)


def test_strand_column_selects_the_right_counts(tmp_path):
    path = write_counts(tmp_path, "s1", "POOL-1")
    wanted = {"unstranded": [10, 20], "forward": [1, 2], "reverse": [9, 18]}
    for strandedness, expected in wanted.items():
        matrix, _ = gcm.build([path], strandedness)
        assert matrix["s1"].tolist() == expected


def test_pools_of_one_library_are_summed(tmp_path):
    paths = [write_counts(tmp_path, "s1", "POOL-1"),
             write_counts(tmp_path, "s1", "POOL-2")]
    matrix, assigned = gcm.build(paths, "reverse")

    assert matrix.columns.tolist() == ["s1"]
    assert matrix["s1"].tolist() == [18, 36]
    assert assigned.loc["N_unmapped", "s1"] == 200
    assert assigned.loc["N_assigned", "s1"] == 54


def test_libraries_stay_separate(tmp_path):
    paths = [write_counts(tmp_path, "s2", "POOL-1"),
             write_counts(tmp_path, "s1", "POOL-1")]
    matrix, _ = gcm.build(paths, "reverse")

    assert matrix.columns.tolist() == ["s1", "s2"]
    assert matrix["s1"].tolist() == [9, 18]


def test_summary_rows_are_not_genes(tmp_path):
    matrix, assigned = gcm.build([write_counts(tmp_path, "s1", "POOL-1")], "reverse")

    assert matrix.index.tolist() == ["ENSG01", "ENSG02"]
    assert set(gcm.SUMMARY_ROWS) <= set(assigned.index)
    assert "N_assigned" in assigned.index


def test_gene_counts_are_integers(tmp_path):
    matrix, _ = gcm.build([write_counts(tmp_path, "s1", "POOL-1")], "reverse")
    assert matrix.dtypes.unique().tolist() == ["int64"]


def test_pools_with_different_genes_raise(tmp_path):
    other = COUNTS_TABLE.replace("ENSG02", "ENSG99")
    paths = [write_counts(tmp_path, "s1", "POOL-1"),
             write_counts(tmp_path, "s1", "POOL-2", other)]

    with pytest.raises(ValueError, match="genes differ"):
        gcm.build(paths, "reverse")


def test_reordered_pools_raise(tmp_path):
    """Summing two Series aligns on the index, so a reordering is silent."""
    rows = COUNTS_TABLE.splitlines()
    reordered = "\n".join(rows[:4] + [rows[5], rows[4]])
    paths = [write_counts(tmp_path, "s1", "POOL-1"),
             write_counts(tmp_path, "s1", "POOL-2", reordered)]

    with pytest.raises(ValueError, match="genes differ"):
        gcm.build(paths, "reverse")


def test_libraries_with_different_genes_raise(tmp_path):
    other = COUNTS_TABLE.replace("ENSG02", "ENSG99")
    paths = [write_counts(tmp_path, "s1", "POOL-1"),
             write_counts(tmp_path, "s2", "POOL-1", other)]

    with pytest.raises(ValueError, match="genes differ between libraries"):
        gcm.build(paths, "reverse")


def test_strandedness_in_config_is_a_known_column():
    assert CONFIG["strandedness"] in gcm.STRAND_COLUMNS


# The design is a string in config and a model matrix at render time. These
# check the string against the sample table, which is what the model matrix is
# built from.

def design_terms():
    formula = CONFIG["expression"]["design"]
    return [t.strip() for t in formula.lstrip("~").split("+") if t.strip()]


def test_design_has_no_intercept():
    """makeContrasts needs one coefficient per condition, not a baseline."""
    assert "0" in design_terms(), CONFIG["expression"]["design"]


def test_design_terms_are_sample_table_columns():
    for term in design_terms():
        if term == "0":
            continue
        assert term in SAMPLES.columns, term


def test_design_is_estimable():
    kept = SAMPLES
    if CONFIG["exclude_qc_flagged"]:
        kept = kept[kept["qc_flag"].fillna("").str.strip() == ""]

    terms = [t for t in design_terms() if t != "0"]
    coefficients = sum(kept[t].nunique() for t in terms)
    # One term is coded in full and the rest lose a level to the first.
    coefficients -= len(terms) - 1
    assert len(kept) - coefficients >= 2, (
        f"{len(kept)} libraries, {coefficients} coefficients")


def test_every_condition_keeps_at_least_two_libraries():
    kept = SAMPLES
    if CONFIG["exclude_qc_flagged"]:
        kept = kept[kept["qc_flag"].fillna("").str.strip() == ""]
    counts = kept["condition_id"].value_counts()
    assert counts.min() >= 2, counts[counts < 2].to_dict()


def test_replicate_blocks_across_conditions():
    """A replicate level present in only one condition is confounded with it."""
    kept = SAMPLES
    if CONFIG["exclude_qc_flagged"]:
        kept = kept[kept["qc_flag"].fillna("").str.strip() == ""]
    per_level = kept.groupby("replicate")["condition_id"].nunique()
    assert per_level.min() >= 2, per_level.to_dict()


def test_expression_and_splicing_pool_the_same_controls():
    """Both readouts have to name their contrasts the same way, or the
    integration report joins nothing."""
    assert (CONFIG["expression"]["control_consequences"]
            == CONFIG["splicing"]["rmats"]["control_consequences"])


def test_integration_read_set_is_one_rmats_runs():
    assert CONFIG["expression"]["integration_read_set"] in ("all_reads",
                                                            "reads_125nt")


# Report wiring: a param declared in the Rmd but never passed by the rule keeps
# its default, which points at a path that does not exist on the cluster.

REPORTS = [
    ("edger_dge", "workflow/report/edger_dge.Rmd"),
    ("integration_report", "workflow/report/integration.Rmd"),
    ("rmats_report", "workflow/report/splicing_rmats.Rmd"),
    ("rmats_sharing_report", "workflow/report/splicing_event_overlaps_across_edits.Rmd"),
    ("qc_report", "workflow/report/alignment_qc.Rmd"),
    ("sashimi_report", "workflow/report/splicing_sashimi.Rmd"),
    ("questions_report", "workflow/report/questions.Rmd"),
]


def rmd_params(path):
    text = (ROOT / path).read_text()
    header = text.split("---")[1]
    return set(yaml.safe_load(header)["params"])


def rule_body(name):
    for path in (ROOT / "workflow" / "rules").glob("*.smk"):
        text = path.read_text()
        match = re.search(rf"^rule {name}:$(.*?)(?=^rule |\Z)", text,
                          re.M | re.S)
        if match:
            return match.group(1)
    raise AssertionError(f"no rule {name}")


@pytest.mark.parametrize("rule,rmd", REPORTS)
def test_every_rmd_param_is_passed_by_its_rule(rule, rmd):
    body = rule_body(rule)
    passed = set(re.findall(r"^\s*(\w+) = ['{]", body, re.M))
    assert rmd_params(rmd) <= passed, rmd_params(rmd) - passed


@pytest.mark.parametrize("rule,rmd", REPORTS)
def test_no_param_is_passed_that_the_rmd_ignores(rule, rmd):
    body = rule_body(rule)
    passed = set(re.findall(r"^\s*(\w+) = ['{]", body, re.M))
    assert passed <= rmd_params(rmd), passed - rmd_params(rmd)


# camera collections are "CATEGORY" or "CATEGORY:SUBCATEGORY", split on the
# first colon. A typo resolves to an empty MSigDB query rather than an error.

MSIGDB_CATEGORIES = {"H", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"}


def test_camera_collections_name_real_categories():
    for entry in CONFIG["expression"]["camera"]["collections"]:
        category = str(entry).split(":", 1)[0]
        assert category in MSIGDB_CATEGORIES, entry


def test_camera_size_filter_is_a_range():
    camera = CONFIG["expression"]["camera"]
    assert 0 < camera["min_size"] < camera["max_size"]


def test_literature_sets_need_the_literature_table():
    """The rule has to supply the file the sets are built from."""
    if not CONFIG["expression"]["camera"]["literature_sets"]:
        return
    body = rule_body("edger_dge")
    assert "literature_genes.tsv" in body
    assert "literature = '{input.literature}'" in body


def test_literature_list_has_the_columns_the_sets_use():
    """resolve_gene_list.py writes the table; these two columns build the sets."""
    script = (ROOT / "workflow" / "scripts" / "resolve_gene_list.py").read_text()
    for column in ("gencode_symbol", "mutants"):
        assert f'"{column}"' in script, column


@pytest.mark.parametrize("scope", ["readout", "assignment", "consequence",
                                   "event", "condition"])
def test_palette_scopes_the_reports_use_exist(scope):
    assert scope in set(PALETTE["scope"])


def test_assignment_palette_covers_every_star_category():
    keys = set(PALETTE.loc[PALETTE["scope"] == "assignment", "key"])
    assert set(gcm.SUMMARY_ROWS) | {"N_assigned"} == keys
