"""Tests for the UCSC browser links written beside the sashimi figures.

A link that resolves to the wrong window is not visibly wrong: UCSC renders any
position it is given. The span, the one based shift and the track list are the
three things a reader cannot check by looking at the browser.
"""

import sys
from pathlib import Path
from urllib.parse import parse_qsl, urlparse

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import ucsc_links as ul

HUB = "http://platt-bioinfo.ethz.ch/trackhub/sf3b1/hub.txt"

A3SS_COLUMNS = ["ID", "GeneID", "geneSymbol", "chr", "strand",
                "longExonStart_0base", "longExonEnd", "shortES", "shortEE",
                "flankingES", "flankingEE"]


@pytest.fixture
def samples():
    return pd.DataFrame([
        {"sample_id": "d6_B5_r1", "condition_id": "K700E"},
        {"sample_id": "d6_B5_r2", "condition_id": "K700E"},
        {"sample_id": "d6_A3_r1", "condition_id": "chr10"},
        {"sample_id": "d6_A4_r1", "condition_id": "chr6a"},
    ])


@pytest.fixture
def manifest():
    return pd.DataFrame([
        {"contrast": "K700E_vs_intergenic", "role": "test",
         "sample_id": "d6_B5_r1"},
        {"contrast": "K700E_vs_intergenic", "role": "test",
         "sample_id": "d6_B5_r2"},
        {"contrast": "K700E_vs_intergenic", "role": "control",
         "sample_id": "d6_A3_r1"},
        {"contrast": "K700E_vs_intergenic", "role": "control",
         "sample_id": "d6_A4_r1"},
    ])


def write_events(directory, event_class, rows, columns=A3SS_COLUMNS):
    directory.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows, columns=columns)
    frame.to_csv(directory / f"{event_class}.txt", sep="\t", index=False)


def test_coordinate_columns_cover_every_class():
    a3ss = ul.coordinate_columns(A3SS_COLUMNS)
    assert set(a3ss) == {"longExonStart_0base", "longExonEnd", "shortES",
                         "shortEE", "flankingES", "flankingEE"}
    se = ul.coordinate_columns(["ID", "geneSymbol", "exonStart_0base",
                                "exonEnd", "upstreamES", "upstreamEE",
                                "downstreamES", "downstreamEE", "IncFormLen"])
    assert "IncFormLen" not in se
    assert len(se) == 6
    mxe = ul.coordinate_columns(["1stExonStart_0base", "1stExonEnd",
                                 "2ndExonStart_0base", "2ndExonEnd"])
    assert len(mxe) == 4


def test_span_shifts_the_zero_based_start_and_adds_the_flank():
    row = {"a": 100, "b": 200, "c": 150}
    start, end = ul.event_span(row, ["a", "b", "c"], flank=0)
    assert (start, end) == (101, 200)
    start, end = ul.event_span(row, ["a", "b", "c"], flank=25)
    assert (start, end) == (76, 225)


def test_span_never_runs_off_the_start_of_the_contig():
    start, _ = ul.event_span({"a": 5, "b": 40}, ["a", "b"], flank=1000)
    assert start == 1


def test_url_carries_the_hub_the_position_and_every_track():
    url = ul.browser_url(HUB, "hg38", "chr2", 197388515, 197435079,
                         ["G241ter", "chr10"])
    query = dict(parse_qsl(urlparse(url).query))
    assert query["db"] == "hg38"
    assert query["hubUrl"] == HUB
    assert query["position"] == "chr2:197388515-197435079"
    assert query["G241ter"] == "full"
    assert query["chr10"] == "full"


def test_url_escapes_the_hub_so_it_survives_as_one_parameter():
    url = ul.browser_url("http://host/a b/hub.txt", "hg38", "chr1", 1, 2, [])
    assert " " not in url
    assert dict(parse_qsl(urlparse(url).query))["hubUrl"] == \
        "http://host/a b/hub.txt"


def test_tracks_are_the_conditions_of_both_sides(manifest, samples):
    tracks = ul.contrast_tracks(manifest, samples)
    assert tracks["K700E_vs_intergenic"] == ["K700E", "chr10", "chr6a"]


def test_build_links_reads_every_class_and_skips_empty_tables(
        tmp_path, manifest, samples):
    directory = tmp_path / "K700E_vs_intergenic"
    write_events(directory, "A3SS", [
        [1514, "ENSG1", "SUGP1", "chr19", "-", 19303723, 19303912, 19303723,
         19303847, 19305848, 19306076],
    ])
    write_events(directory, "SE", [])
    links = ul.build_links(str(tmp_path), manifest, samples, HUB, "hg38", 100)
    assert len(links) == 1
    row = links.iloc[0]
    assert row["event_class"] == "A3SS"
    assert row["gene"] == "SUGP1"
    assert row["start"] == 19303624
    assert row["end"] == 19306176
    assert row["tracks"] == "K700E,chr10,chr6a"
    assert "hgTracks" in row["url"]


def test_build_links_returns_the_columns_even_with_no_events(
        tmp_path, manifest, samples):
    links = ul.build_links(str(tmp_path), manifest, samples, HUB, "hg38", 100)
    assert list(links.columns)[:4] == ["contrast", "event_class", "event_id",
                                       "gene"]
    assert len(links) == 0


def test_a_contrast_with_no_directory_is_skipped(tmp_path, manifest, samples):
    links = ul.build_links(str(tmp_path / "missing"), manifest, samples, HUB,
                           "hg38", 100)
    assert len(links) == 0
