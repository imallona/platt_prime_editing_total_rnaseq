"""The coverage and junction tables sashimi_tracks.py extracts for the assembled figures.

The end to end check needs pysam and the MISO reader bundled with
rmats2sashimiplot, so it runs under the sashimi env Snakemake built and is
skipped when that env is absent.
"""

import csv
import importlib.util
import io
import re
import shutil
import subprocess
import sys
import types
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "sashimi_tracks.py"
RULES = ROOT / "workflow" / "rules" / "sashimi.smk"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import sashimi_tracks as st  # noqa: E402
from test_rule_placeholders import rule_blocks, sections  # noqa: E402

IDENTIFIERS = ["ID", "GeneID", "geneSymbol", "chr", "strand"]
COUNTS = ["ID", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
          "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2",
          "IncLevelDifference"]
COORDINATES = {
    "SE": ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "MXE": ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd",
            "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "RI": ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
}
VALUES = {
    "SE": [300, 400, 100, 200, 600, 700],
    "A5SS": [100, 250, 100, 200, 600, 700],
    "A3SS": [500, 700, 600, 700, 100, 200],
    "MXE": [300, 350, 450, 500, 100, 200, 600, 700],
    "RI": [100, 700, 100, 200, 600, 700],
}
EXPECTED_PAIRS = {
    "SE": [(100, 200), (300, 400), (600, 700)],
    "A5SS": [(100, 200), (100, 250), (600, 700)],
    "A3SS": [(100, 200), (500, 700), (600, 700)],
    "MXE": [(100, 200), (300, 350), (450, 500), (600, 700)],
    "RI": [(100, 200), (100, 700), (600, 700)],
}


def record(klass, values=None):
    values = VALUES[klass] if values is None else values
    row = {"ID": "7", "GeneID": "ENSG1", "geneSymbol": '"SF3B1"', "chr": "chr2",
           "strand": "-"}
    row.update({c: str(v) for c, v in zip(COORDINATES[klass], values, strict=True)})
    row.update({"IJC_SAMPLE_1": "10,10", "PValue": "0.001", "FDR": "0.01",
                "IncLevelDifference": "0.2"})
    return row


def write_events(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def header_of(path):
    return Path(path).read_text().splitlines()[0].split("\t")


# Exon coordinates from the rMATS header

@pytest.mark.parametrize("klass", sorted(COORDINATES))
def test_regex_picks_only_coordinate_columns(klass):
    header = IDENTIFIERS + COORDINATES[klass] + COUNTS
    assert [c for c in header if st.COORDINATE.search(c)] == COORDINATES[klass]


@pytest.mark.parametrize("klass", sorted(COORDINATES))
def test_exon_pairs_per_class(klass):
    assert st.exon_pairs(record(klass)) == EXPECTED_PAIRS[klass]


def test_exon_pairs_pairs_by_prefix_whatever_the_column_order():
    row = record("MXE")
    shuffled = {k: row[k] for k in reversed(list(row))}
    assert st.exon_pairs(shuffled) == EXPECTED_PAIRS["MXE"]


def test_exon_pairs_drops_a_start_without_its_end():
    row = record("SE")
    del row["downstreamEE"]
    assert st.exon_pairs(row) == [(100, 200), (300, 400)]


# Windows

def test_window_spans_the_exons_plus_flank(tmp_path):
    path = write_events(tmp_path / "K700E_vs_intergenic" / "SE.txt", [record("SE")])
    (window,) = st.windows(path, "K700E_vs_intergenic", "SE", flank=50)
    assert (window["start"], window["end"]) == (50, 750)
    assert window["exons"] == "100-200;300-400;600-700"
    assert window["contrast"] == "K700E_vs_intergenic"
    assert window["event"] == "SE"
    assert window["event_id"] == 7


def test_window_start_is_clipped_at_zero(tmp_path):
    path = write_events(tmp_path / "SE.txt", [record("SE")])
    (window,) = st.windows(path, "c", "SE", flank=500)
    assert window["start"] == 0
    assert window["end"] == 1200


def test_window_strips_quotes_from_the_gene_symbol(tmp_path):
    path = write_events(tmp_path / "SE.txt", [record("SE")])
    (window,) = st.windows(path, "c", "SE", flank=0)
    assert window["gene"] == "SF3B1"


def test_windows_keep_only_the_listed_ids(tmp_path):
    rows = [dict(record("SE"), ID=str(i)) for i in (1, 2, 3)]
    path = write_events(tmp_path / "SE.txt", rows)
    kept = st.windows(path, "c", "SE", flank=0, keep_ids={1, 3})
    assert [w["event_id"] for w in kept] == [1, 3]
    assert len(st.windows(path, "c", "SE", flank=0)) == 3


def test_window_keys_are_the_events_columns(tmp_path):
    path = write_events(tmp_path / "SE.txt", [record("SE")])
    (window,) = st.windows(path, "c", "SE", flank=0)
    assert list(window) == st.EVENT_COLUMNS


# Segments

def event(start, end, exons):
    return {"start": start, "end": end, "exons": exons}


def assert_tiles(pieces, start, end):
    assert pieces[0][0] == start
    assert pieces[-1][1] == end
    assert all(b > a for a, b in pieces)
    assert all(pieces[i][1] == pieces[i + 1][0] for i in range(len(pieces) - 1))


def test_segments_base_resolution_inside_exon_and_flank():
    pieces = st.segments(event(0, 1000, "100-200;700-800"), bins=4, exon_flank=10)
    singles = {a for a, b in pieces if b - a == 1}
    assert set(range(90, 210)) <= singles
    assert set(range(690, 810)) <= singles
    assert 89 not in singles
    assert 210 not in singles


def test_segments_split_each_intron_in_bins_pieces():
    pieces = st.segments(event(0, 1000, "100-200;700-800"), bins=4, exon_flank=10)
    assert [p for p in pieces if p[0] >= 210 and p[1] <= 690] == [
        (210, 330), (330, 450), (450, 570), (570, 690)]
    assert len([p for p in pieces if p[1] <= 90]) == 4
    assert len([p for p in pieces if p[0] >= 810]) == 4


@pytest.mark.parametrize("bins", [1, 3, 30, 120])
def test_segments_tile_the_window(bins):
    pieces = st.segments(event(0, 1000, "100-200;700-800"), bins=bins, exon_flank=10)
    assert_tiles(pieces, 0, 1000)


def test_segments_merge_overlapping_flanks():
    pieces = st.segments(event(0, 400, "100-200;205-300"), bins=2, exon_flank=10)
    assert_tiles(pieces, 0, 400)
    assert [p for p in pieces if p[1] - p[0] > 1] == [(0, 45), (45, 90), (310, 355), (355, 400)]
    assert len([p for p in pieces if p[1] - p[0] == 1]) == 310 - 90


def test_segments_short_intron_has_no_empty_piece():
    pieces = st.segments(event(0, 50, "0-20;23-50"), bins=10, exon_flank=0)
    assert_tiles(pieces, 0, 50)
    assert [p for p in pieces if 20 <= p[0] < 23] == [(20, 21), (21, 22), (22, 23)]


def test_segments_are_clipped_at_the_window_ends():
    pieces = st.segments(event(0, 300, "0-50;250-300"), bins=5, exon_flank=100)
    assert_tiles(pieces, 0, 300)
    assert all(b - a == 1 for a, b in pieces)


def test_segments_of_a_nested_exon_pair():
    pieces = st.segments(event(90, 710, "100-200;100-250;600-700"), bins=5, exon_flank=10)
    assert_tiles(pieces, 90, 710)
    assert [p for p in pieces if p[1] - p[0] > 1] == [
        (260, 326), (326, 392), (392, 458), (458, 524), (524, 590)]


# Libraries

SAMPLES = [
    {"sample_id": "k1", "condition_id": "K700E", "group": "edited", "qc_flag": ""},
    {"sample_id": "k2", "condition_id": "K700E", "group": "edited", "qc_flag": "low_clusters"},
    {"sample_id": "a1", "condition_id": "A708V", "group": "edited", "qc_flag": ""},
    {"sample_id": "c1", "condition_id": "chr10", "group": "control", "qc_flag": ""},
    {"sample_id": "c2", "condition_id": "chr10", "group": "control", "qc_flag": " flagged "},
    {"sample_id": "c3", "condition_id": "chr6a", "group": "control", "qc_flag": ""},
    {"sample_id": "p1", "condition_id": "P363P", "group": "control", "qc_flag": ""},
]


def sides(libraries):
    return [(s["sample_id"], s["side"]) for s in libraries]


def test_libraries_are_the_edit_and_the_named_controls():
    chosen = st.libraries_of(SAMPLES, "K700E_vs_intergenic", ["chr10", "chr6a"])
    assert sides(chosen) == [("k1", "edit"), ("c1", "control"), ("c3", "control")]


def test_a_control_group_condition_not_named_is_left_out():
    chosen = st.libraries_of(SAMPLES, "K700E_vs_intergenic", ["chr10"])
    assert "p1" not in {s["sample_id"] for s in chosen}
    assert "c3" not in {s["sample_id"] for s in chosen}


def test_qc_flagged_libraries_are_excluded():
    chosen = st.libraries_of(SAMPLES, "K700E_vs_intergenic", ["chr10", "chr6a"])
    assert not {"k2", "c2"} & {s["sample_id"] for s in chosen}


def test_a_control_pair_puts_each_control_on_one_side():
    chosen = st.libraries_of(SAMPLES, "chr10_vs_chr6a", ["chr6a"])
    assert sides(chosen) == [("c1", "edit"), ("c3", "control")]


def test_missing_qc_flag_column_keeps_the_library():
    samples = [{"sample_id": "k1", "condition_id": "K700E", "group": "edited"}]
    assert sides(st.libraries_of(samples, "K700E_vs_intergenic", [])) == [("k1", "edit")]


def test_parse_controls():
    assert st.parse_controls(["K700E_vs_intergenic=chr10,chr6a", "chr10_vs_chr6a=chr6a"]) == {
        "K700E_vs_intergenic": ["chr10", "chr6a"], "chr10_vs_chr6a": ["chr6a"]}
    assert st.parse_controls([]) == {}


# Writing

@pytest.mark.parametrize("columns", [st.EVENT_COLUMNS, st.COVERAGE_COLUMNS,
                                     st.JUNCTION_COLUMNS])
def test_empty_table_gets_its_header(columns):
    handle = io.StringIO()
    st.write([], handle, columns)
    assert handle.getvalue() == "\t".join(columns) + "\n"


def test_column_order_is_fixed_whatever_the_row_order():
    row = dict(zip(reversed(st.JUNCTION_COLUMNS), range(len(st.JUNCTION_COLUMNS)), strict=True))
    handle = io.StringIO()
    st.write([row], handle, st.JUNCTION_COLUMNS)
    header, line = handle.getvalue().splitlines()
    assert header.split("\t") == st.JUNCTION_COLUMNS
    assert line.split("\t") == [str(row[c]) for c in st.JUNCTION_COLUMNS]


def test_a_column_outside_the_list_is_an_error():
    with pytest.raises(ValueError):
        st.write([{"contrast": "c", "unexpected": 1}], io.StringIO(), ["contrast"])


# main() without BAMs

def run_without_bams(tmp_path, monkeypatch, extra):
    events = write_events(tmp_path / "K700E_vs_intergenic" / "SE.txt", [record("SE")])
    samples = tmp_path / "samples.tsv"
    write_events(samples, SAMPLES)
    outputs = {name: tmp_path / f"{name}.tsv" for name in ("events", "coverage", "junctions")}
    monkeypatch.setattr(st, "miso_reader", lambda: None)
    monkeypatch.setitem(sys.modules, "pysam", types.ModuleType("pysam"))
    st.main(["--events", str(events), "--samples", str(samples), "--bins", "4",
             *extra,
             "--events-output", str(outputs["events"]),
             "--coverage-output", str(outputs["coverage"]),
             "--junctions-output", str(outputs["junctions"])])
    return outputs


def test_no_bam_still_writes_every_header(tmp_path, monkeypatch):
    outputs = run_without_bams(tmp_path, monkeypatch,
                               ["--controls", "K700E_vs_intergenic=chr10"])
    assert header_of(outputs["coverage"]) == st.COVERAGE_COLUMNS
    assert header_of(outputs["junctions"]) == st.JUNCTION_COLUMNS
    assert len(outputs["coverage"].read_text().splitlines()) == 1
    assert len(read_tsv(outputs["events"])) == 1


def test_events_only_writes_headers_for_the_other_tables(tmp_path, monkeypatch):
    outputs = run_without_bams(tmp_path, monkeypatch, ["--events-only"])
    assert header_of(outputs["events"]) == st.EVENT_COLUMNS
    assert outputs["junctions"].read_text() == "\t".join(st.JUNCTION_COLUMNS) + "\n"


def test_a_contrast_without_controls_stops_the_run(tmp_path, monkeypatch):
    with pytest.raises(SystemExit, match="K700E_vs_intergenic"):
        run_without_bams(tmp_path, monkeypatch, ["--controls", "other=chr10"])


def test_bins_has_no_default():
    with pytest.raises(SystemExit):
        st.parse_args(["--events", "e.txt", "--samples", "s.tsv"])


# The rule and its config

def rule_block(name):
    return dict(rule_blocks(RULES.read_text()))[name]


def test_rule_reads_bins_from_config_without_a_default():
    params = sections(rule_block("sashimi_tracks"))["params"]
    assert re.search(r'bins=SASHIMI\["track_bins"\]', params)
    assert ".get(" not in params


def test_rule_passes_bins_and_controls():
    block = rule_block("sashimi_tracks")
    assert "controls=sashimi_track_controls()" in sections(block)["params"]
    shell = sections(block)["shell"]
    assert "--bins {params.bins}" in shell
    assert "--controls {params.controls}" in shell


def test_config_sets_track_bins():
    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    bins = config["splicing"]["rmats"]["sashimi"]["track_bins"]
    assert isinstance(bins, int) and bins > 0


def test_rule_controls_round_trip_through_the_script():
    text = RULES.read_text()
    source = re.search(r"^def sashimi_track_controls\(\):\n(?:[ \t].*\n|\n)*?(?=\S)",
                       text, re.M).group(0)
    contrasts = {"K700E_vs_intergenic": (["K700E"], ["chr10", "chr6a"]),
                 "chr10_vs_chr6a": (["chr10"], ["chr6a"])}
    namespace = {"RMATS_CONTRASTS": contrasts}
    exec(source, namespace)
    entries = namespace["sashimi_track_controls"]()
    assert st.parse_controls(entries) == {c: controls for c, (_, controls) in contrasts.items()}


# End to end on a tiny BAM

BUILD_BAM = """
import sys
import pysam

reads = [
    ("spliced", 0, 1000, "10M100N10M"),
    ("deleted", 0, 1000, "10M100N5M1D5M"),
    ("elsewhere", 1, 100, "20M"),
]
header = {"HD": {"VN": "1.6", "SO": "coordinate"},
          "SQ": [{"SN": "chr1", "LN": 5000}, {"SN": "chr2", "LN": 5000}]}
with pysam.AlignmentFile(sys.argv[1], "wb", header=header) as bam:
    for name, reference, start, cigar in reads:
        read = pysam.AlignedSegment(bam.header)
        read.query_name = name
        read.reference_id = reference
        read.reference_start = start
        read.cigarstring = cigar
        read.query_sequence = "A" * 20
        read.query_qualities = pysam.qualitystring_to_array("I" * 20)
        read.mapping_quality = 60
        bam.write(read)
pysam.index(sys.argv[1])
"""

# 1e3 per base read over 20 nt, divided by 3 mapped reads per million.
ONE_READ_RPKM = 1e3 * (1 / 20) / (3 / 1e6)
SE_EVENT = {"ID": "7", "GeneID": "ENSG1", "geneSymbol": "TEST", "chr": "chr1",
            "strand": "+", "exonStart_0base": "1040", "exonEnd": "1070",
            "upstreamES": "950", "upstreamEE": "1010",
            "downstreamES": "1110", "downstreamEE": "1150"}
TRACK_SAMPLES = [
    {"sample_id": "s1", "condition_id": "EDIT", "group": "edited", "qc_flag": ""},
    {"sample_id": "s2", "condition_id": "CTRL1", "group": "control", "qc_flag": ""},
    {"sample_id": "s3", "condition_id": "CTRL2", "group": "control", "qc_flag": ""},
    {"sample_id": "s4", "condition_id": "CTRL1", "group": "control", "qc_flag": "low"},
]


def has_reader(python):
    probe = "import pysam, rmats2sashimiplot"
    return subprocess.run([str(python), "-c", probe], capture_output=True).returncode == 0


def sashimi_python():
    """A python with pysam and rmats2sashimiplot: this one, or the sashimi env Snakemake built."""
    if all(importlib.util.find_spec(m) for m in ("pysam", "rmats2sashimiplot")):
        return sys.executable
    wanted = (ROOT / "workflow" / "envs" / "sashimi.yaml").read_text()
    for spec in sorted((ROOT / ".snakemake" / "conda").glob("*.yaml")):
        python = spec.with_suffix("") / "bin" / "python"
        if spec.read_text() == wanted and python.exists() and has_reader(python):
            return str(python)
    return None


@pytest.fixture(scope="module")
def tracks(tmp_path_factory):
    python = sashimi_python()
    if python is None:
        pytest.skip("no python with pysam and rmats2sashimiplot")
    tmp = tmp_path_factory.mktemp("tracks")
    template = tmp / "template.bam"
    subprocess.run([python, "-c", BUILD_BAM, str(template)], check=True)
    bams = []
    for sample in TRACK_SAMPLES:
        bam = tmp / f"{sample['sample_id']}.bam"
        shutil.copy(template, bam)
        shutil.copy(str(template) + ".bai", str(bam) + ".bai")
        bams += [str(bam), str(bam) + ".bai"]
    events = write_events(tmp / "EDIT_vs_intergenic" / "SE.txt", [SE_EVENT])
    samples = write_events(tmp / "samples.tsv", TRACK_SAMPLES)
    outputs = {name: tmp / f"{name}.tsv" for name in ("events", "coverage", "junctions")}
    subprocess.run(
        [python, str(SCRIPT), "--events", str(events), "--samples", str(samples),
         "--bams", *bams, "--bins", "4", "--exon-flank", "5",
         "--controls", "EDIT_vs_intergenic=CTRL1",
         "--events-output", str(outputs["events"]),
         "--coverage-output", str(outputs["coverage"]),
         "--junctions-output", str(outputs["junctions"])],
        check=True, capture_output=True, text=True)
    return {name: read_tsv(path) for name, path in outputs.items()} | {"paths": outputs}


def signal_at(coverage, sample, base):
    (row,) = [r for r in coverage if r["sample_id"] == sample
              and int(r["bin_start"]) <= base < int(r["bin_end"])]
    return float(row["signal"])


def test_junction_matches_the_rmats_coordinates(tracks):
    by_sample = {r["sample_id"]: r for r in tracks["junctions"]}
    assert set(by_sample) == {"s1", "s2"}
    for row in by_sample.values():
        assert int(row["junction_start"]) == int(SE_EVENT["upstreamEE"])
        assert int(row["junction_end"]) == int(SE_EVENT["downstreamES"])
        assert row["chrom"] == "chr1"


def test_read_with_a_deletion_is_skipped(tracks):
    assert [int(r["reads"]) for r in tracks["junctions"]] == [1, 1]
    # Only the deleted read covers 1120; the spliced one ends at 1119.
    assert signal_at(tracks["coverage"], "s1", 1112) == pytest.approx(ONE_READ_RPKM, rel=1e-5)
    assert signal_at(tracks["coverage"], "s1", 1120) == 0


def test_coverage_is_rpkm_over_the_idxstats_mapped_count(tracks):
    for base in (1000, 1005, 1009, 1110, 1119):
        assert signal_at(tracks["coverage"], "s1", base) == pytest.approx(ONE_READ_RPKM, rel=1e-5)
    assert signal_at(tracks["coverage"], "s1", 999) == 0


def test_intron_is_averaged_in_bins_pieces(tracks):
    s1 = [r for r in tracks["coverage"] if r["sample_id"] == "s1"]
    wide = [(int(r["bin_start"]), int(r["bin_end"])) for r in s1
            if int(r["bin_end"]) - int(r["bin_start"]) > 1]
    assert wide == [(1015, 1020), (1020, 1025), (1025, 1030), (1030, 1035),
                    (1075, 1082), (1082, 1090), (1090, 1097), (1097, 1105)]


def test_only_the_edit_and_named_controls_are_read(tracks):
    assert {(r["sample_id"], r["side"]) for r in tracks["coverage"]} == {
        ("s1", "edit"), ("s2", "control")}


def test_end_to_end_headers(tracks):
    paths = tracks["paths"]
    assert header_of(paths["events"]) == st.EVENT_COLUMNS
    assert header_of(paths["coverage"]) == st.COVERAGE_COLUMNS
    assert header_of(paths["junctions"]) == st.JUNCTION_COLUMNS
