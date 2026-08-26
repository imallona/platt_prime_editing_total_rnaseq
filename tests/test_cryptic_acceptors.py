"""Tests for cryptic_acceptors.py and acceptor_windows.py.

The window is anchored on the first exonic base, so the acceptor AG lands at a
fixed offset. These check the anchor on both strands, the shift window, the BED
bounds, and that a one base drift is caught by the AG check.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import acceptor_windows as aw  # noqa: E402
import cryptic_acceptors as ca  # noqa: E402

UPSTREAM = 50
DOWNSTREAM = 5
WINDOW = UPSTREAM + DOWNSTREAM

COLUMNS = [
    "ID", "GeneID", "geneSymbol", "chr", "strand",
    "longExonStart_0base", "longExonEnd", "shortES", "shortEE",
    "flankingES", "flankingEE", "IncLevelDifference", "refiltered_fdr",
    "informative",
]


def event(event_id, strand, long_start, long_end, short_start, short_end,
          delta=0.2):
    return {
        "ID": event_id, "GeneID": f"ENSG{event_id}", "geneSymbol": f"G{event_id}",
        "chr": "chr1", "strand": strand,
        "longExonStart_0base": long_start, "longExonEnd": long_end,
        "shortES": short_start, "shortEE": short_end,
        "flankingES": 0, "flankingEE": 10,
        "IncLevelDifference": delta, "refiltered_fdr": 0.01, "informative": 100,
    }


def frame(rows):
    return pd.DataFrame(rows, columns=COLUMNS)


# Plus strand: the long exon starts 20 nt earlier, so the cryptic acceptor is
# at 1000 and the canonical at 1020.
PLUS = event(1, "+", 1000, 1200, 1020, 1200)
# Same geometry on the minus strand, where the transcript reads from the high
# coordinate, so the long exon ends 20 nt later.
MINUS = event(2, "-", 800, 1020, 800, 1000)


def test_shift_is_positive_on_both_strands():
    shift = ca.acceptor_shift(frame([PLUS, MINUS]))
    assert list(shift) == [20, 20]


def test_anchor_is_the_first_exonic_base():
    table = frame([PLUS, MINUS])
    long_anchor = ca.acceptor_anchor(table, ca.GAINED_LONG)
    short_anchor = ca.acceptor_anchor(table, ca.GAINED_SHORT)
    # Plus strand: the exon start. Minus strand: the exon end minus one, which
    # is the last base inside the exon and the first one the transcript reads.
    assert list(long_anchor) == [1000, 1019]
    assert list(short_anchor) == [1020, 999]


def test_window_puts_the_anchor_at_the_upstream_offset():
    table = frame([PLUS, MINUS])
    anchor = ca.acceptor_anchor(table, ca.GAINED_LONG)
    start, end = ca.window_bounds(anchor, table["strand"], UPSTREAM, DOWNSTREAM)
    assert list(end - start) == [WINDOW, WINDOW]
    # Plus strand: upstream is the low side. Minus strand: the high side.
    assert start.iloc[0] == 1000 - UPSTREAM
    assert end.iloc[0] == 1000 + DOWNSTREAM
    assert start.iloc[1] == 1019 - DOWNSTREAM + 1
    assert end.iloc[1] == 1019 + UPSTREAM + 1


def test_select_keeps_upstream_gains_inside_the_shift_window():
    rows = [
        PLUS,                                              # 20 nt, gained
        event(3, "+", 1000, 1200, 1020, 1200, delta=-0.2),  # short form gained
        event(4, "+", 1000, 1200, 1400, 1200, delta=0.2),   # 400 nt shift
        event(5, "+", 1000, 1200, 1002, 1200, delta=0.2),   # 2 nt shift
    ]
    kept = ca.select(frame(rows), 10, 30)
    assert list(kept["ID"]) == [1]


def test_sites_emits_both_roles_per_event():
    out = ca.sites(frame([PLUS]), "K700E_vs_intergenic", UPSTREAM, DOWNSTREAM)
    assert sorted(out["role"]) == ["canonical", "cryptic"]
    assert set(out["name"]) == {
        "K700E_vs_intergenic|1|cryptic", "K700E_vs_intergenic|1|canonical"}
    assert list(out["shift_nt"]) == [20, 20]


def acceptor_sequence(prefix_length=UPSTREAM - 2, exon="ATGCA"):
    """A window whose last two upstream bases are the acceptor AG."""
    return "T" * prefix_length + "AG" + exon


def test_dinucleotide_reads_the_two_bases_before_the_exon():
    assert aw.dinucleotide(acceptor_sequence(), UPSTREAM) == "AG"
    # One base of drift moves the AG out of the offset being read.
    assert aw.dinucleotide(acceptor_sequence(), UPSTREAM - 1) == "TA"
    assert aw.dinucleotide(acceptor_sequence(), UPSTREAM + 1) == "GA"


def sites_frame():
    return pd.DataFrame({
        "name": ["c|1|cryptic", "c|1|canonical"],
        "role": ["cryptic", "canonical"],
    })


def test_annotate_flags_a_window_without_the_ag():
    sequences = {"c|1|cryptic": acceptor_sequence(),
                 "c|1|canonical": "T" * (UPSTREAM - 2) + "CC" + "ATGCA"}
    out = aw.annotate(sites_frame(), sequences, UPSTREAM, WINDOW)
    assert list(out["acceptor_ag"]) == [True, False]
    assert aw.ag_rate(out, "cryptic") == 1.0
    assert aw.ag_rate(out, "canonical") == 0.0


def test_annotate_drops_short_windows():
    sequences = {"c|1|cryptic": "ACGT", "c|1|canonical": acceptor_sequence()}
    out = aw.annotate(sites_frame(), sequences, UPSTREAM, WINDOW)
    assert list(out["role"]) == ["canonical"]


def test_read_fasta_strips_the_strand_suffix_bedtools_adds():
    path = Path(__file__).parent / "_acceptor.fa"
    path.write_text(">c|1|cryptic(-)\nACGT\nACGT\n>c|1|canonical(+)\nTTTT\n")
    try:
        assert aw.read_fasta(path) == {"c|1|cryptic": "ACGTACGT",
                                       "c|1|canonical": "TTTT"}
    finally:
        path.unlink()


def write_inputs(tmp_path, canonical_sequence):
    sites = tmp_path / "sites.tsv"
    sites_frame().to_csv(sites, sep="\t", index=False)
    fasta = tmp_path / "windows.fa"
    fasta.write_text(
        f">c|1|cryptic\n{acceptor_sequence()}\n"
        f">c|1|canonical\n{canonical_sequence}\n")
    return sites, fasta


def test_main_fails_when_the_ag_rate_collapses(tmp_path):
    sites, fasta = write_inputs(tmp_path, "T" * (UPSTREAM - 2) + "CC" + "ATGCA")
    with pytest.raises(SystemExit) as raised:
        aw.main(["--sites", str(sites), "--fasta", str(fasta),
                 "--output", str(tmp_path / "out.tsv"),
                 "--upstream", str(UPSTREAM), "--downstream", str(DOWNSTREAM)])
    assert "coordinate or strand fault" in str(raised.value)


def test_main_writes_the_table_when_the_ag_holds(tmp_path):
    sites, fasta = write_inputs(tmp_path, acceptor_sequence())
    output = tmp_path / "out.tsv"
    aw.main(["--sites", str(sites), "--fasta", str(fasta),
             "--output", str(output), "--upstream", str(UPSTREAM),
             "--downstream", str(DOWNSTREAM)])
    written = pd.read_table(output)
    assert len(written) == 2
    assert written["acceptor_ag"].all()
    assert written["sequence"].str.len().eq(WINDOW).all()


def test_bed_is_six_columns_in_order():
    out = ca.sites(frame([PLUS]), "K700E_vs_intergenic", UPSTREAM, DOWNSTREAM)
    columns = list(ca.bed(out).columns)
    assert columns == ["chrom", "window_start", "window_end", "name", "score",
                       "strand"]


def test_gained_follows_the_sign_of_the_difference():
    """The background carries both directions, so a constant would mislabel it."""
    rows = [PLUS, event(6, "+", 1000, 1200, 1020, 1200, delta=-0.2)]
    out = ca.sites(frame(rows), "c", UPSTREAM, DOWNSTREAM)
    by_event = dict(zip(out["event_id"], out["gained"], strict=True))
    assert by_event["1"] == ca.GAINED_LONG
    assert by_event["6"] == ca.GAINED_SHORT


def test_record_name_handles_both_bedtools_headers():
    """-nameOnly gives name(strand); -name appends ::chrom:start-end."""
    assert aw.record_name("c|1|cryptic(-)") == "c|1|cryptic"
    assert aw.record_name("c|1|cryptic::chr1:5-15(-)") == "c|1|cryptic"
    assert aw.record_name("c|1|cryptic") == "c|1|cryptic"


def test_the_name_suffix_used_to_match_nothing(tmp_path):
    """The real failure: -name headers joined to no sites and wrote a header."""
    path = tmp_path / "windows.fa"
    path.write_text(f">c|1|cryptic::chr1:100-155(-)\n{acceptor_sequence()}\n")
    sequences = aw.read_fasta(path)
    assert "c|1|cryptic" in sequences


def test_main_refuses_an_empty_join(tmp_path):
    """Zero rows passes every rate check, so the count going in is the guard."""
    sites = tmp_path / "sites.tsv"
    sites_frame().to_csv(sites, sep="\t", index=False)
    fasta = tmp_path / "windows.fa"
    # Names as bedtools -name writes them, which is what broke the run.
    fasta.write_text(
        f">c|1|cryptic::chr1:1-56(+)\n{acceptor_sequence()}\n"
        f">c|1|canonical::chr1:1-56(+)\n{acceptor_sequence()}\n")
    output = tmp_path / "out.tsv"
    # With the suffix stripped these now match, so the run succeeds.
    aw.main(["--sites", str(sites), "--fasta", str(fasta),
             "--output", str(output), "--upstream", str(UPSTREAM),
             "--downstream", str(DOWNSTREAM)])
    assert len(pd.read_table(output)) == 2

    # A fasta whose names match nothing is the failure that has to be loud.
    fasta.write_text(f">unrelated\n{acceptor_sequence()}\n")
    with pytest.raises(SystemExit) as raised:
        aw.main(["--sites", str(sites), "--fasta", str(fasta),
                 "--output", str(output), "--upstream", str(UPSTREAM),
                 "--downstream", str(DOWNSTREAM)])
    assert "Use -nameOnly" in str(raised.value)


def test_the_funnel_counts_every_selection_step():
    """The counts a reader needs to see where a dozen windows came from."""
    import pandas as pd

    table = pd.DataFrame({"ID": range(10)})
    row = ca.funnel_row("K700E_vs_intergenic", table, table.head(8),
                        table.head(4), table.head(3), table.head(2))
    assert list(row) == ca.FUNNEL_COLUMNS
    assert row["tested"] == 10
    assert row["interpretable"] == 8
    assert row["called"] == 4
    assert row["upstream"] == 3
    assert row["in_window"] == 2


def test_the_funnel_never_grows_along_the_steps():
    import pandas as pd

    table = pd.DataFrame({"ID": range(10)})
    row = ca.funnel_row("c", table, table.head(8), table.head(4),
                        table.head(3), table.head(2))
    counts = [row[step] for step in ca.FUNNEL_COLUMNS[1:]]
    assert counts == sorted(counts, reverse=True)
