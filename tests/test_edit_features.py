"""Tests for edit_features.py on a small synthetic tree, plus the DAG target.

One item per category branch, a synonymous item, an item with no calls, and
a background contrast whose counts set the thresholds.
"""

import hashlib
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from test_dag import BASE, assert_clean, dry_run  # noqa: E402

import edit_features as ef  # noqa: E402

BACKGROUND = "chr10_vs_chr6a"
SUFFIX = "_vs_intergenic"

# item: consequence, depleted days, slope fdr, (de up, de down), events per
# class, (upstream, downstream, window_upstream)
ITEMS = {
    "K700E": ("missense", [12, 16], 0.001, (3, 2), {"A3SS": 5, "SE": 1}, (4, 1, 3)),
    "A1076V": ("missense", [], 0.9, (0, 3), {"SE": 4, "A3SS": 2}, (0, 2, 0)),
    "G241*": ("nonsense", [9], 0.02, (1, 0), {"SE": 1}, (0, 0, 0)),
    "L544P": ("missense", [], 0.7, (1, 1), {"RI": 1}, (0, 1, 0)),
    "W658C": ("missense", [], 0.03, (2, 2), {"A3SS": 3, "SE": 1}, (1, 2, 1)),
    "P363P": ("synonymous", [], 0.9, (0, 0), {}, (0, 0, 0)),
    "I641I": ("synonymous", [16], 0.01, (2, 1), {"A5SS": 2, "SE": 2}, (0, 0, 0)),
}
BACKGROUND_DE = (1, 1)
BACKGROUND_EVENTS = {"SE": 1, "RI": 1}
DAYS = [4, 6, 9, 12, 16, 19]


def condition_id(item):
    return item.replace("*", "ter")


def write(path, rows, columns):
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False)


def dge_rows(up, down):
    rows = [{"gene_id": f"g{i}", "logFC": 1.0, "FDR": 0.01} for i in range(up)]
    rows += [{"gene_id": f"h{i}", "logFC": -1.0, "FDR": 0.01} for i in range(down)]
    rows += [{"gene_id": "null", "logFC": 2.0, "FDR": 0.5}]
    return rows


def build_tree(root, items=ITEMS, background=True):
    """Every input of the script, keyed by its argument name."""
    conditions = [{"condition_id": condition_id(item), "consequence": cons,
                   "group": "edited", "protein_change": condition_id(item)}
                  for item, (cons, *_) in items.items()]
    conditions += [{"condition_id": c, "consequence": "intergenic",
                    "group": "control", "protein_change": ""}
                   for c in ("chr10", "chr6a")]
    write(root / "conditions.tsv", conditions,
          ["condition_id", "consequence", "group", "protein_change"])

    samples = []
    for item in items:
        for rep, eff, flag in ((1, 40.0, ""), (2, 60.0, ""), (3, 90.0, "low_yield")):
            samples.append({"sample_id": f"{condition_id(item)}_r{rep}",
                            "condition_id": condition_id(item),
                            "editing_eff": eff, "qc_flag": flag})
    write(root / "samples.tsv", samples,
          ["sample_id", "condition_id", "editing_eff", "qc_flag"])

    alleles = []
    for item in items:
        alleles.append({"sample_id": "x", "sample_condition": condition_id(item),
                        "own_site": True, "alt_fraction": 0.4})
        alleles.append({"sample_id": "x", "sample_condition": condition_id(item),
                        "own_site": False, "alt_fraction": 0.0})
    write(root / "allele_fraction.tsv", alleles,
          ["sample_id", "sample_condition", "own_site", "alt_fraction"])

    effects, rates = [], []
    for item, (_, depleted, slope_fdr, *_) in items.items():
        for day in DAYS:
            effects.append({"variant": item, "day": day,
                            "function_score": day / 10.0,
                            "depleted": "TRUE" if day in depleted else "FALSE"})
        rates.append({"variant": item, "effect": -0.1, "fdr": slope_fdr})
    write(root / "variant_effects.tsv", effects,
          ["variant", "day", "function_score", "depleted"])
    write(root / "depletion_rates.tsv", rates, ["variant", "effect", "fdr"])

    expression = root / "expression"
    expression.mkdir()
    contrasts = {condition_id(item) + SUFFIX: spec[3] for item, spec in items.items()}
    if background:
        contrasts[BACKGROUND] = BACKGROUND_DE
    for contrast, (up, down) in contrasts.items():
        write(expression / f"edger_dge_results_{contrast}.tsv", dge_rows(up, down),
              ["gene_id", "logFC", "FDR"])
        sets = [{"GeneSet": "HALLMARK_A", "FDR": 0.01},
                {"GeneSet": "GOBP_A", "FDR": 0.01}, {"GeneSet": "GOBP_B", "FDR": 0.01},
                {"GeneSet": "REACTOME_A", "FDR": 0.5}]
        write(expression / f"camera_gsa_results_{contrast}.tsv", sets,
              ["GeneSet", "FDR"])

    summary = []
    events = {condition_id(item) + SUFFIX: spec[4] for item, spec in items.items()}
    if background:
        events[BACKGROUND] = BACKGROUND_EVENTS
    for contrast, per_class in events.items():
        for read_set in ("all_reads", "reads_125nt"):
            for cls in ef.EVENT_CLASSES:
                n = per_class.get(cls, 0) if read_set == "all_reads" else 99
                summary.append({"read_set": read_set, "contrast": contrast,
                                "event": cls, "n_significant": n})
    write(root / "rmats_summary.tsv", summary,
          ["read_set", "contrast", "event", "n_significant"])

    direction = [{"contrast": condition_id(item) + SUFFIX, "upstream": up,
                  "downstream": down, "window_upstream": window}
                 for item, (*_, (up, down, window)) in items.items()]
    write(root / "acceptor_direction_summary.tsv", direction,
          ["contrast", "upstream", "downstream", "window_upstream"])

    pairs = []
    for item in items:
        edit = condition_id(item)
        rho = 0.5 if edit == "K700E" else 0.1
        for gene_set in ("all", "responsive"):
            pairs.append({"gene_set": gene_set, "screen_edit": edit, "bulk_edit": edit,
                          "pair": "matched", "rho": rho, "genes": 100})
            pairs.append({"gene_set": gene_set, "screen_edit": edit, "bulk_edit": "o",
                          "pair": "mismatched", "rho": 0.2, "genes": 100})
    write(root / "gene_concordance_pairs.tsv", pairs,
          ["gene_set", "screen_edit", "bulk_edit", "pair", "rho", "genes"])

    usage = []
    for variant in list(items) + ["inter_chr10", "inter_chr6a"]:
        control = variant.startswith("inter_")
        for program, value in (("program_0", 0.5), ("program_1", 0.2)):
            shift = 0 if control or program == "program_0" else 0.3
            usage.append({"subset": "all_moi1", "variant": variant, "program": program,
                          "mean_usage": value + shift, "n_cells": 10})
            usage.append({"subset": "mixscape_perturbed", "variant": variant,
                          "program": program, "mean_usage": 9.0, "n_cells": 10})
    write(root / "cnmf_usage_by_variant.tsv", usage,
          ["subset", "variant", "program", "mean_usage", "n_cells"])
    write(root / "cnmf_program_labels.tsv",
          [{"program": "program_0", "label": "ribosome"},
           {"program": "program_1", "label": "iron"}], ["program", "label"])

    # The share is over the cohort's events, whichever side names it: 8 of
    # the BRCA cohort's 10, 3 of the UVM cohort's 10, not 3 of the edit's 6.
    cohorts = [{"class": "A3SS", "a": "K700E", "b": "K700E, BRCA", "n_a": 6, "n_b": 10,
                "n_shared": 8, "kind": "edit against cohort", "overlap_coefficient": 1.0},
               {"class": "A3SS", "a": "R625C, UVM", "b": "K700E", "n_a": 10, "n_b": 6,
                "n_shared": 3, "kind": "edit against cohort", "overlap_coefficient": 0.5},
               {"class": "SE", "a": "K700E", "b": "K700E, BRCA", "n_a": 1, "n_b": 1,
                "n_shared": 1, "kind": "edit against cohort", "overlap_coefficient": 0.99},
               {"class": "A3SS", "a": "K700E", "b": "A1076V", "n_a": 6, "n_b": 2,
                "n_shared": 1, "kind": "edit against edit", "overlap_coefficient": 0.5},
               {"class": "A3SS", "a": "K700E, BRCA", "b": "all edits", "n_a": 10, "n_b": 20,
                "n_shared": 7, "kind": "edit against cohort", "overlap_coefficient": 0.7}]
    write(root / "cohort_sharing_pairs.tsv", cohorts,
          ["class", "a", "b", "n_a", "n_b", "n_shared", "kind", "overlap_coefficient"])

    write(root / "placement.tsv",
          [{"condition_id": "K700E", "branch_point_A": 54.5, "pre_mrna_A": 3.25,
            "u2_snrna_A": 43.8, "burial_percentile": 34.8},
           {"condition_id": "G241ter", "branch_point_A": None, "pre_mrna_A": None,
            "u2_snrna_A": None, "burial_percentile": None}],
          ["condition_id", "branch_point_A", "pre_mrna_A", "u2_snrna_A",
           "burial_percentile"])

    return {
        "conditions": root / "conditions.tsv",
        "samples": root / "samples.tsv",
        "allele-fraction": root / "allele_fraction.tsv",
        "variant-effects": root / "variant_effects.tsv",
        "depletion-rates": root / "depletion_rates.tsv",
        "dge": sorted(expression.glob("edger_dge_results_*.tsv")),
        "camera": sorted(expression.glob("camera_gsa_results_*.tsv")),
        "rmats-summary": root / "rmats_summary.tsv",
        "acceptor-direction": root / "acceptor_direction_summary.tsv",
        "concordance": root / "gene_concordance_pairs.tsv",
        "cnmf-usage": root / "cnmf_usage_by_variant.tsv",
        "cnmf-labels": root / "cnmf_program_labels.tsv",
        "cohort-pairs": root / "cohort_sharing_pairs.tsv",
        "placement": root / "placement.tsv",
        "output": root / "edit_features.tsv",
    }


def argv_of(inputs, **overrides):
    inputs = {**inputs, **overrides}
    argv = []
    for name, value in inputs.items():
        if value is None:
            continue
        argv.append(f"--{name}")
        argv.extend(str(v) for v in (value if isinstance(value, list) else [value]))
    return argv


def run(inputs, **overrides):
    """The written table, item indexed, read back as the rule would leave it."""
    ef.main(argv_of(inputs, **overrides))
    return pd.read_table(inputs["output"], keep_default_na=False,
                         na_values=["NA"]).set_index("edit", drop=False)


@pytest.fixture
def table(tmp_path):
    return run(build_tree(tmp_path))


# Categories


def test_fitness_and_transcriptome(table):
    assert table.loc["K700E", "fitness_called"]
    assert table.loc["K700E", "fitness_first_day"] == 12
    assert table.loc["K700E", "category"] == "fitness and transcriptome"


def test_transcriptome_only(table):
    assert not table.loc["A1076V", "fitness_called"]
    assert table.loc["A1076V", "events_called"]
    assert table.loc["A1076V", "category"] == "transcriptome only"


def test_fitness_only(table):
    """One gene and one event: neither above the background of 2 and 2."""
    row = table.loc["G241ter"]
    assert row["fitness_called"] and not row["de_called"] and not row["events_called"]
    assert row["category"] == "fitness only"


def test_neither(table):
    assert table.loc["L544P", "category"] == "neither"
    assert not table.loc["L544P", "fitness_slope_only"]


def test_slope_only(table):
    row = table.loc["W658C"]
    assert not row["fitness_called"]
    assert row["fitness_slope_only"]
    assert row["fitness_slope_fdr"] == pytest.approx(0.03)
    assert row["category"] == "transcriptome only"


def test_slope_only_needs_no_single_day_call(table):
    """Depleted on a day already, so the slope adds nothing."""
    assert not table.loc["K700E", "fitness_slope_only"]


def test_synonymous_whatever_the_calls(table):
    assert table.loc["I641I", "fitness_called"]
    assert table.loc["I641I", "category"] == "synonymous"
    assert table.loc["P363P", "category"] == "synonymous"


# Splicing profile


def test_zero_calls_leave_the_profile_na(table):
    row = table.loc["P363P"]
    assert row["events_total"] == 0
    assert pd.isna(row["splicing_dominant_class"])
    assert pd.isna(row["splicing_profile"])
    assert pd.isna(row["a3ss_upstream_share"])


def test_a3ss_direction(table):
    assert table.loc["K700E", "splicing_profile"] == "A3SS upstream"
    assert table.loc["K700E", "a3ss_upstream_share"] == pytest.approx(0.8)
    assert table.loc["W658C", "splicing_profile"] == "A3SS downstream"
    assert table.loc["A1076V", "splicing_dominant_class"] == "SE"
    assert table.loc["A1076V", "splicing_profile"] == "SE"


def test_tied_classes_fall_to_the_first_in_order(table):
    assert table.loc["I641I", "splicing_dominant_class"] == "SE"


# Thresholds


def test_thresholds_come_from_the_background(table):
    """Background has 2 genes and 2 events: equal is not called, one more is."""
    assert table.loc["G241ter", "de_total"] == 1 and not table.loc["G241ter", "de_called"]
    assert table.loc["L544P", "de_total"] == 2 and not table.loc["L544P", "de_called"]
    assert table.loc["I641I", "de_total"] == 3 and table.loc["I641I", "de_called"]
    assert table.loc["W658C", "events_total"] == 4 and table.loc["W658C", "events_called"]
    assert table.loc["K700E", "cryptic_window_upstream"] == 3
    # The background has no acceptor direction row, so the threshold is 0.
    assert table.loc["K700E", "cryptic_called"]
    assert not table.loc["A1076V", "cryptic_called"]


def test_a_different_background_moves_the_calls(tmp_path):
    inputs = build_tree(tmp_path)
    background = tmp_path / "expression" / f"edger_dge_results_{BACKGROUND}.tsv"
    write(background, dge_rows(0, 0), ["gene_id", "logFC", "FDR"])
    moved = run(inputs)
    assert moved.loc["G241ter", "de_called"]
    assert moved.loc["G241ter", "category"] == "fitness and transcriptome"


def test_without_the_background_the_calls_fall_to_zero(tmp_path, capsys):
    inputs = build_tree(tmp_path, background=False)
    table = run(inputs)
    assert table.loc["G241ter", "de_called"]
    assert "calling against 0" in capsys.readouterr().err


# Shape and joins


def test_exact_column_order(table):
    cohorts = ["cohort_k700e_brca", "cohort_r625c_uvm"]
    assert list(table.columns) == ef.FIXED_COLUMNS + cohorts + ef.TRAILING_COLUMNS


def test_one_row_per_item(table):
    assert len(table) == len(ITEMS)
    assert table["edit"].is_unique
    assert list(table["edit"]) == [condition_id(item) for item in ITEMS]


def test_background_items_are_excluded(table):
    assert not {"chr10", "chr6a"} & set(table["edit"])


def test_stop_codon_name_is_mapped(table):
    row = table.loc["G241ter"]
    assert row["fitness_score_d9"] == pytest.approx(0.9)
    assert row["fitness_first_day"] == 9
    assert row["cnmf_program"] == "program_1"


def test_na_is_kept_not_zeroed(tmp_path):
    inputs = build_tree(tmp_path)
    table = run(inputs)
    raw = pd.read_table(inputs["output"], dtype=str, keep_default_na=False)
    raw = raw.set_index("edit")
    assert raw.loc["A1076V", "structure_branch_point_a"] == "NA"
    assert raw.loc["A1076V", "cohort_share_max"] == "NA"
    assert raw.loc["G241ter", "structure_burial_percentile"] == "NA"
    assert raw.loc["A1076V", "cohort_k700e_brca"] == "NA"
    assert pd.isna(table.loc["P363P", "a3ss_upstream_share"])


def test_joined_values(table):
    row = table.loc["K700E"]
    assert row["residue"] == 700
    assert row["editing_gdna_pct"] == pytest.approx(50.0)
    assert row["rna_allele_fraction"] == pytest.approx(0.4)
    assert (row["de_up"], row["de_down"], row["de_total"]) == (3, 2, 5)
    assert (row["gene_sets_h"], row["gene_sets_go_bp"], row["gene_sets_reactome"]) \
        == (1, 2, 0)
    assert (row["events_a3ss"], row["events_se"], row["events_total"]) == (5, 1, 6)
    assert row["screen_rho"] == pytest.approx(0.5) and row["screen_called"]
    assert not table.loc["A1076V", "screen_called"]
    assert row["cohort_k700e_brca"] == pytest.approx(0.8)
    assert row["cohort_r625c_uvm"] == pytest.approx(0.3)
    assert row["cohort_share_max"] == pytest.approx(0.8)
    assert row["structure_pre_mrna_a"] == pytest.approx(3.25)
    assert row["cnmf_program_label"] == "iron"
    assert row["cnmf_shift"] == pytest.approx(0.3)


def test_items_subset(tmp_path):
    inputs = build_tree(tmp_path)
    table = run(inputs, items="K700E,P363P")
    assert list(table["edit"]) == ["K700E", "P363P"]


def test_optional_tables_can_be_absent(tmp_path):
    inputs = build_tree(tmp_path)
    table = run(inputs, placement=None, concordance=None, **{
        "cohort-pairs": None, "cnmf-usage": None, "cnmf-labels": None,
        "acceptor-direction": None, "camera": None})
    assert list(table.columns) == ef.FIXED_COLUMNS + ef.TRAILING_COLUMNS
    assert table["screen_rho"].isna().all()
    assert table["gene_sets_h"].isna().all()
    assert table["cryptic_called"].isna().all()
    assert table.loc["K700E", "category"] == "fitness and transcriptome"


# Failures


def test_duplicate_ids_raise(tmp_path):
    inputs = build_tree(tmp_path)
    conditions = pd.read_table(inputs["conditions"])
    pd.concat([conditions, conditions.iloc[[0]]]).to_csv(
        inputs["conditions"], sep="\t", index=False)
    with pytest.raises(ValueError, match="duplicate"):
        run(inputs)


def test_missing_input_raises(tmp_path):
    inputs = build_tree(tmp_path)
    with pytest.raises(FileNotFoundError):
        run(inputs, **{"rmats-summary": tmp_path / "absent.tsv"})


def test_unknown_item_raises(tmp_path):
    inputs = build_tree(tmp_path)
    with pytest.raises(ValueError, match="not edited"):
        run(inputs, items="chr10")


# Provenance and DAG


def test_only_a_gene_or_set_under_the_threshold_is_called(tmp_path):
    """Under the FDR, the rule every report counts by; on it is not called."""
    dge = tmp_path / "edger_dge_results_K700E_vs_intergenic.tsv"
    write(dge, [{"gene_id": "under", "logFC": 1.0, "FDR": 0.0499},
                {"gene_id": "on", "logFC": -1.0, "FDR": 0.05}],
          ["gene_id", "logFC", "FDR"])
    camera = tmp_path / "camera_gsa_results_K700E_vs_intergenic.tsv"
    write(camera, [{"GeneSet": "HALLMARK_A", "FDR": 0.0499},
                   {"GeneSet": "HALLMARK_B", "FDR": 0.05}], ["GeneSet", "FDR"])
    (de,) = ef.de_counts([str(dge)], 0.05).values()
    assert de == {"de_up": 1, "de_down": 0, "de_total": 1}
    (sets,) = ef.gene_set_counts([str(camera)], 0.05).values()
    assert sets["gene_sets_h"] == 1


def test_provenance_checksums_match_the_copies():
    provenance = pd.read_table(ROOT / "config" / "dropout_screen" / "provenance.tsv")
    assert set(provenance["file"].map(lambda f: Path(f).name)) == {
        "variant_effects.tsv", "depletion_rates.tsv"}
    for record in provenance.itertuples(index=False):
        copy = ROOT / "config" / "dropout_screen" / Path(record.file).name
        assert hashlib.sha256(copy.read_bytes()).hexdigest() == record.sha256
        assert len(record.commit) == 40


def test_target_resolves_in_the_dag():
    assert_clean(dry_run("edit_features_all", *BASE, "--config", "priority_only=false"),
                 "edit_features_all")


def test_amplicon_editing_replaces_the_sample_table(tmp_path):
    samples = tmp_path / "samples.tsv"
    write(samples, [{"condition_id": "K700E", "replicate": r, "editing_eff": "30",
                     "qc_flag": flag} for r, flag in
                    (("r1", ""), ("r2", ""), ("r3", ""), ("r4", "low"))]
          + [{"condition_id": "chr6a", "replicate": "r1", "editing_eff": "0", "qc_flag": ""}],
          ["condition_id", "replicate", "editing_eff", "qc_flag"])
    amplicons = tmp_path / "amplicons.tsv"
    write(amplicons, [
        {"day": "d6", "replicate": "r1", "variant": "K700E", "condition": "missense",
         "Reference_Reads_aligned_all_amplicons": 5000, "percent_editing": 40.0},
        {"day": "d6", "replicate": "r2", "variant": "K700E", "condition": "missense",
         "Reference_Reads_aligned_all_amplicons": 6000, "percent_editing": 50.0},
        {"day": "d6", "replicate": "r3", "variant": "K700E", "condition": "missense",
         "Reference_Reads_aligned_all_amplicons": 100, "percent_editing": 5.0},
        {"day": "d6", "replicate": "r4", "variant": "K700E", "condition": "missense",
         "Reference_Reads_aligned_all_amplicons": 9000, "percent_editing": 70.0},
        {"day": "d4", "replicate": "r1", "variant": "K700E", "condition": "missense",
         "Reference_Reads_aligned_all_amplicons": 9000, "percent_editing": 90.0},
        {"day": "d6", "replicate": "r1", "variant": "chr6a", "condition": "intergenic",
         "Reference_Reads_aligned_all_amplicons": 9000, "percent_editing": 0.0}],
        ["day", "replicate", "variant", "condition",
         "Reference_Reads_aligned_all_amplicons", "percent_editing"])
    assert ef.editing_efficiency(samples) == {"K700E": 30.0, "chr6a": 0.0}
    assert ef.editing_efficiency(samples, amplicons) == {"K700E": 45.0, "chr6a": 0.0}
