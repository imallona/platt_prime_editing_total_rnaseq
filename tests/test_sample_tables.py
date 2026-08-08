"""Tests for the sample table derivation.

The cases here are the ones that fail silently rather than loudly: a strand
convention read the wrong way round produces a table that looks right, and a
library assigned to one pool instead of two produces a merge that halves its
depth without any error.
"""

import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import build_sample_tables as bst

METADATA = Path(__file__).resolve().parents[1] / "config" / "metadata_total_rnaseq.csv"
POOL_READ_LENGTHS = {
    "/BSSE_PLATT/POOL-1507": 125,
    "/BSSE_PLATT/POOL-1532": 150,
}


@pytest.fixture(scope="module")
def tables():
    rows = bst.read_metadata(METADATA)
    with open(METADATA, newline="", encoding="utf-8-sig") as handle:
        fieldnames = csv.DictReader(handle).fieldnames
    samples, conditions = bst.build(rows, fieldnames, POOL_READ_LENGTHS, 0.6)
    return samples, {c["condition_id"]: c for c in conditions}


def test_shape(tables):
    samples, conditions = tables
    assert len(samples) == 54
    assert len(conditions) == 18
    assert all(c["n_replicates"] == 3 for c in conditions.values())


def test_sample_ids_are_unique_and_wildcard_safe(tables):
    samples, _ = tables
    ids = [s["sample_id"] for s in samples]
    assert len(set(ids)) == len(ids)
    assert not any(c in i for i in ids for c in " \t/")


def test_alleles_are_complemented_onto_the_genome(tables):
    """SF3B1 is on the minus strand, so genomic alleles are the complements.

    K700E is the anchor: chr2:197402110 T>C is how ClinVar writes it, and the
    metadata writes the same edit as A>G on the coding strand.
    """
    _, conditions = tables
    k700e = conditions["K700E"]
    assert (k700e["coding_ref"], k700e["coding_alt"]) == ("A", "G")
    assert (k700e["genome_ref"], k700e["genome_alt"]) == ("T", "C")
    assert k700e["pos"] == 197402110
    assert k700e["chrom"] == "chr2"


def test_every_sf3b1_condition_is_complemented(tables):
    _, conditions = tables
    complement = str.maketrans("ACGT", "TGCA")
    for condition in conditions.values():
        if condition["consequence"] == "intergenic":
            continue
        assert condition["strand"] == "-"
        assert condition["genome_ref"] == condition["coding_ref"].translate(complement)
        assert condition["genome_alt"] == condition["coding_alt"].translate(complement)


def test_intergenic_controls_carry_no_allele(tables):
    _, conditions = tables
    for name, chrom in (("chr10", "chr10"), ("chr6a", "chr6")):
        control = conditions[name]
        assert control["chrom"] == chrom
        assert control["coding_ref"] == control["coding_alt"] == ""
        assert control["genome_ref"] == control["genome_alt"] == ""
        # No transcript, so no coding strand to complement against.
        assert control["strand"] == "."


def test_only_the_intergenic_edits_are_controls(tables):
    """The synonymous edits are tested, not assumed null.

    A synonymous substitution still changes exonic sequence in SF3B1 and can
    act on splicing; P363P differs from the intergenic pair by about 1600
    events, so it cannot serve as a baseline.
    """
    samples, conditions = tables
    controls = {c for c, v in conditions.items() if v["group"] == "control"}
    assert controls == {"chr10", "chr6a"}
    assert {c for c, v in conditions.items()
            if v["consequence"] == "synonymous"} == {"I641I", "P363P"}
    assert all(conditions[c]["group"] == "edited" for c in ("I641I", "P363P"))
    assert sum(1 for s in samples if s["group"] == "control") == 6


def test_priority_subset_is_the_four_variants_plus_controls(tables):
    samples, conditions = tables
    priority = {c for c, v in conditions.items() if v["priority"] == "TRUE"}
    assert priority == {"K700E", "T358A", "L747W", "A1076V",
                        "chr10", "chr6a", "I641I", "P363P"}
    assert sum(1 for s in samples if s["priority"] == "TRUE") == 24


def test_topped_up_libraries_are_in_two_pools(tables):
    """Eight libraries were topped up, and their fastq has to be concatenated."""
    samples, _ = tables
    topped_up = [s for s in samples if "," in s["pools"]]
    assert len(topped_up) == 8
    for sample in topped_up:
        assert set(sample["pools"].split(",")) == set(POOL_READ_LENGTHS)
        # The shorter read sets junction overhang sensitivity for the library.
        assert sample["read_length"] == 125


def test_single_pool_libraries(tables):
    samples, _ = tables
    single = [s for s in samples if "," not in s["pools"]]
    assert len(single) == 46
    assert all(s["pools"] == "/BSSE_PLATT/POOL-1507" for s in single)


def test_low_yield_library_is_flagged_not_dropped(tables):
    samples, _ = tables
    flagged = [s["sample_id"] for s in samples if s["qc_flag"] == "low_yield"]
    assert flagged == ["d6_C2_r3"]
    # Flagging must not remove it, or its control condition drops to n=2.
    assert sum(1 for s in samples if s["condition_id"] == "I641I") == 3


def test_gdna_change_parsing_rejects_nonsense():
    with pytest.raises(ValueError):
        bst.parse_gdna_change("not_a_position", "X1Y")


def test_gdna_change_parses_both_forms():
    assert bst.parse_gdna_change("g197402110_A>G", "K700E") == (
        "chr2", 197402110, "A", "G")
    assert bst.parse_gdna_change("g118418112", "chr10") == (
        "chr10", 118418112, "", "")


def test_start_column_must_agree_with_gdna_change():
    rows = [{
        "sample_name": "x", "PermId": "p", "short_name": "d6_A1_r1", "day": "6",
        "replicate": "r1", "variant": "K700E", "consequence": "missense",
        "editing_eff": "10", "fitness_day9": "neutral", "fitness_day19": "neutral",
        "Total_PF_clusters": "100", "gDNA_change": "g197402110_A>G",
        "start": "999", "/BSSE_PLATT/POOL-1507": "TRUE",
    }]
    with pytest.raises(ValueError, match="disagree"):
        bst.build(rows, list(rows[0]), POOL_READ_LENGTHS, 0.6)


def test_library_in_no_pool_is_an_error():
    rows = [{
        "sample_name": "x", "PermId": "p", "short_name": "d6_A1_r1", "day": "6",
        "replicate": "r1", "variant": "K700E", "consequence": "missense",
        "editing_eff": "10", "fitness_day9": "neutral", "fitness_day19": "neutral",
        "Total_PF_clusters": "100", "gDNA_change": "g197402110_A>G",
        "start": "197402110", "/BSSE_PLATT/POOL-1507": "FALSE",
    }]
    with pytest.raises(ValueError, match="belongs to no pool"):
        bst.build(rows, list(rows[0]), POOL_READ_LENGTHS, 0.6)


def test_detrimental_conditions_are_the_expected_six(tables):
    """Detrimental means a fitness cost, and these six carry one at day 19.

    Inverting this would flip a biological conclusion without any test failing,
    so the set is named explicitly.
    """
    _, conditions = tables
    detrimental = {c for c, v in conditions.items()
                   if v["fitness_day19"] == "detrimental"}
    assert detrimental == {"A1190E", "G241ter", "K700E", "K741E",
                           "L747W", "T358A"}
    # no control should carry a fitness cost
    controls = {c for c, v in conditions.items() if v["group"] == "control"}
    assert detrimental & controls == set()


def test_fitness_reads_the_words():
    assert bst.parse_fitness("detrimental", "fitness_day9", "x") == "detrimental"
    assert bst.parse_fitness("neutral", "fitness_day9", "x") == "neutral"


@pytest.mark.parametrize("value", ["TRUE", "FALSE", "True", "maybe", ""])
def test_fitness_rejects_booleans_and_anything_else(value):
    """A stale csv must fail, not be reinterpreted."""
    with pytest.raises(ValueError, match="expected detrimental or neutral"):
        bst.parse_fitness(value, "fitness_day9", "x")


def test_no_boolean_fitness_survives_into_the_tables(tables):
    samples, conditions = tables
    for row in samples:
        assert row["fitness_day9"] in ("detrimental", "neutral")
        assert row["fitness_day19"] in ("detrimental", "neutral")
    for cond in conditions.values():
        assert cond["fitness_day19"] in ("detrimental", "neutral")


def test_committed_tables_match_the_metadata(tmp_path):
    """samples.tsv and conditions.tsv are derived but committed.

    They are read at Snakefile parse time, so they cannot be produced by a rule
    and are regenerated by `make samples` instead. That is easy to forget after
    editing the metadata csv, which would leave the committed tables describing
    an experiment that no longer matches. Regenerating here and comparing is
    what catches it.
    """
    import subprocess
    root = Path(__file__).resolve().parents[1]
    samples = tmp_path / "samples.tsv"
    conditions = tmp_path / "conditions.tsv"
    result = subprocess.run([
        sys.executable, "workflow/scripts/build_sample_tables.py",
        "--metadata", "config/metadata_total_rnaseq.csv",
        "--samples", str(samples), "--conditions", str(conditions),
        "--pool-read-length", "/BSSE_PLATT/POOL-1507=125",
        "--pool-read-length", "/BSSE_PLATT/POOL-1532=150",
    ], cwd=root, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr

    for regenerated, committed in ((samples, "config/samples.tsv"),
                                   (conditions, "config/conditions.tsv")):
        assert regenerated.read_text() == (root / committed).read_text(), (
            f"{committed} is stale: run 'make samples' and commit the result")
