"""Tests for the UCSC track hub writer.

A malformed trackDb loads as an empty hub with no error message from UCSC, so
the structural checks here (every bigwig referenced, parents declared before
children, reverse strand negated) are the only place the layout is verified.

The prefix tests use a directory tree rather than a literal string. A hub whose
bigDataUrl entries are syntactically fine and resolve to nothing passes every
string comparison and shows an empty browser.
"""

import sys
from pathlib import Path
from unittest import mock

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import build_track_hub as bth


@pytest.fixture
def samples():
    rows = []
    for condition, group, consequence, priority in (
        ("K700E", "edited", "missense", "TRUE"),
        ("A1076V", "edited", "missense", "TRUE"),
        ("chr10", "control", "intergenic", "TRUE"),
        ("I641I", "control", "synonymous", "TRUE"),
        ("G241ter", "edited", "nonsense", "FALSE"),
        ("G915R", "edited", "unknown", "FALSE"),
    ):
        for replicate in ("r1", "r2", "r3"):
            rows.append({
                "sample_id": f"d6_{condition}_{replicate}",
                "condition_id": condition,
                "group": group,
                "consequence": consequence,
                "priority": priority,
                "replicate": replicate,
                "clone": "A6",
                "editing_eff": "35.5",
                "pf_clusters": "114864903",
                "qc_flag": "",
            })
    return pd.DataFrame(rows)


@pytest.fixture
def palette():
    return bth.read_palette(
        Path(__file__).resolve().parents[1] / "config" / "palette.tsv")


# What bigwig_prefix returns for the results/hub and results/coverage layout.
PREFIX = "../../coverage"


def stanza(samples, palette, condition):
    rows = samples[samples["condition_id"] == condition].sort_values("replicate")
    return bth.composite_stanza(condition, rows, palette, PREFIX)


def test_priority_conditions_are_visible(samples, palette):
    assert "visibility full" in stanza(samples, palette, "K700E")
    assert "visibility hide" in stanza(samples, palette, "G915R")


def test_colour_follows_the_condition(samples, palette):
    for condition in ("K700E", "G241ter", "I641I", "chr10"):
        assert f"color {palette['condition'][condition]}" in stanza(
            samples, palette, condition)


def test_two_consequences_never_share_a_colour(palette):
    values = palette["consequence"].values()
    assert len(set(values)) == len(palette["consequence"])


def test_every_condition_in_the_table_has_its_own_colour(palette):
    values = palette["condition"].values()
    assert len(set(values)) == len(palette["condition"])


def test_labels_stay_inside_the_ucsc_limits(samples, palette):
    for condition in samples["condition_id"].unique():
        for line in stanza(samples, palette, condition).splitlines():
            stripped = line.strip()
            if stripped.startswith("shortLabel "):
                assert len(stripped[len("shortLabel "):]) <= bth.SHORT_LABEL_MAX
            elif stripped.startswith("longLabel "):
                assert len(stripped[len("longLabel "):]) <= bth.LONG_LABEL_MAX


def test_labels_name_the_variant_and_replicate(samples, palette):
    text = stanza(samples, palette, "K700E")
    assert "shortLabel K700E r1" in text
    assert "d6_K700E_r1," not in text


def test_every_replicate_has_both_strands(samples, palette):
    text = stanza(samples, palette, "K700E")
    for replicate in ("r1", "r2", "r3"):
        sample_id = f"d6_K700E_{replicate}"
        assert f"bigDataUrl {PREFIX}/{sample_id}.forward.bw" in text
        assert f"bigDataUrl {PREFIX}/{sample_id}.reverse.bw" in text


def test_reverse_strand_is_drawn_below_the_baseline(samples, palette):
    """Sense and antisense signal must not land in the same pixel."""
    text = stanza(samples, palette, "K700E")
    forward = text.index("d6_K700E_r1_forward")
    reverse = text.index("d6_K700E_r1_reverse")
    assert "negateValues off" in text[forward:reverse]
    assert "negateValues on" in text[reverse:]


def test_every_child_track_names_a_declared_parent(samples, palette):
    text = stanza(samples, palette, "K700E")
    declared = {line.split()[-1] for line in text.splitlines()
                if line.strip().startswith("track ")}
    parents = {line.split()[-1] for line in text.splitlines()
               if line.strip().startswith("parent ")}
    assert parents <= declared | {"K700E"}


def test_qc_flag_reaches_the_track_label(samples, palette):
    flagged = samples.copy()
    flagged.loc[flagged["sample_id"] == "d6_chr10_r1", "qc_flag"] = "low_yield"
    text = bth.composite_stanza(
        "chr10", flagged[flagged["condition_id"] == "chr10"], palette, PREFIX)
    assert "[low_yield]" in text


def test_hub_and_genomes_files(tmp_path):
    bth.write_hub(tmp_path / "hub.txt", "sf3b1", "a@b.org", "short", "long")
    bth.write_genomes(tmp_path / "genomes.txt", "hg38")

    hub = (tmp_path / "hub.txt").read_text()
    assert "hub sf3b1" in hub
    assert "genomesFile genomes.txt" in hub
    assert "email a@b.org" in hub

    genomes = (tmp_path / "genomes.txt").read_text()
    assert "genome hg38" in genomes
    assert "trackDb hg38/trackDb.txt" in genomes
    assert "defaultPos" not in genomes


def test_default_pos_reaches_genomes_txt(tmp_path):
    bth.write_genomes(tmp_path / "genomes.txt", "hg38", "chr2:1-100")
    assert "defaultPos chr2:1-100" in (tmp_path / "genomes.txt").read_text()


def test_colour_falls_back_to_the_consequence_then_to_the_fallback(palette):
    assert bth.condition_color(palette, "K700E", "missense") == \
        palette["condition"]["K700E"]
    assert bth.condition_color(palette, "V123X", "missense") == \
        palette["consequence"]["missense"]
    assert bth.condition_color(palette, "V123X", "splice_region") == \
        palette["unknown"]["fallback"]


def test_the_palette_hex_survives_the_comment_lines(palette):
    # A comment character would truncate every value, since the hex starts with
    # one too.
    assert palette["condition"]["K700E"] == "204,0,0"


def results_tree(tmp_path, samples):
    """A results directory with the hub and the bigwigs as siblings.

    The same layout the workflow writes and `make publish` copies.
    """
    coverage = tmp_path / "results" / "coverage"
    coverage.mkdir(parents=True)
    for sample_id in samples["sample_id"]:
        for strand in ("forward", "reverse"):
            (coverage / f"{sample_id}.{strand}.bw").write_bytes(b"")
    return tmp_path / "results" / "hub", coverage


def test_prefix_reaches_the_bigwigs_from_trackdb(tmp_path, samples):
    hub_dir, coverage = results_tree(tmp_path, samples)
    prefix = bth.bigwig_prefix(hub_dir, "hg38", coverage)

    assert prefix == "../../coverage"
    # trackDb.txt lives one level below the hub root, which is what makes the
    # obvious ../coverage wrong.
    resolved = (hub_dir / "hg38" / prefix / "d6_K700E_r1.forward.bw").resolve()
    assert resolved == (coverage / "d6_K700E_r1.forward.bw").resolve()


def test_prefix_survives_the_bigwigs_moving_out_of_results(tmp_path, samples):
    hub_dir, _ = results_tree(tmp_path, samples)
    elsewhere = tmp_path / "scratch" / "bw"
    elsewhere.mkdir(parents=True)
    assert bth.bigwig_prefix(hub_dir, "hg38", elsewhere) == "../../../scratch/bw"


def test_unresolved_urls_reports_the_missing_bigwigs(tmp_path):
    trackdb = tmp_path / "trackDb.txt"
    (tmp_path / "present.bw").write_bytes(b"")
    trackdb.write_text(
        "        bigDataUrl present.bw\n"
        "        bigDataUrl absent.bw\n"
        "        bigDataUrl https://example.org/remote.bw\n"
    )
    assert bth.unresolved_urls(trackdb) == ["absent.bw"]


def build_hub(tmp_path, samples, extra=()):
    hub_dir, coverage = results_tree(tmp_path, samples)
    table = tmp_path / "samples.tsv"
    samples.to_csv(table, sep="\t", index=False)
    palette = Path(__file__).resolve().parents[1] / "config" / "palette.tsv"
    argv = ["build_track_hub.py",
            "--samples", str(table),
            "--bigwig-dir", str(coverage),
            "--hub-dir", str(hub_dir),
            "--ucsc-db", "hg38",
            "--palette", str(palette),
            "--email", "a@b.org",
            *extra]
    with mock.patch.object(sys, "argv", argv):
        bth.main()
    return hub_dir, coverage


def test_every_url_in_the_written_hub_resolves(tmp_path, samples):
    hub_dir, coverage = build_hub(
        tmp_path, samples, ["--default-pos", "chr2:197388515-197435079"])

    trackdb = hub_dir / "hg38" / "trackDb.txt"
    assert bth.unresolved_urls(trackdb) == []
    urls = [line.strip()[len("bigDataUrl "):]
            for line in trackdb.read_text().splitlines()
            if line.strip().startswith("bigDataUrl ")]
    assert len(urls) == 2 * len(samples)
    assert "defaultPos chr2:197388515-197435079" in \
        (hub_dir / "genomes.txt").read_text()
    assert (hub_dir / "hub.txt").exists()


def test_a_bigwig_deleted_after_the_glob_fails_the_build(tmp_path, samples):
    """The check has to run over the written file, not over the sample table."""
    hub_dir, coverage = results_tree(tmp_path, samples)
    table = tmp_path / "samples.tsv"
    samples.to_csv(table, sep="\t", index=False)
    palette = Path(__file__).resolve().parents[1] / "config" / "palette.tsv"
    argv = ["build_track_hub.py",
            "--samples", str(table), "--bigwig-dir", str(coverage),
            "--hub-dir", str(hub_dir), "--ucsc-db", "hg38",
            "--palette", str(palette), "--email", "a@b.org"]

    real_stanza = bth.composite_stanza

    def drop_one(*args, **kwargs):
        text = real_stanza(*args, **kwargs)
        (coverage / "d6_K700E_r1.forward.bw").unlink(missing_ok=True)
        return text

    with mock.patch.object(sys, "argv", argv), \
         mock.patch.object(bth, "composite_stanza", drop_one), \
         pytest.raises(SystemExit, match="resolve to nothing"):
        bth.main()


def test_an_explicit_prefix_overrides_the_derived_one(tmp_path, samples):
    """A deployment serving the bigwigs from another host needs a literal URL."""
    hub_dir, _ = build_hub(
        tmp_path, samples, ["--bigwig-prefix", "https://example.org/bw"])
    trackdb = hub_dir / "hg38" / "trackDb.txt"
    assert "bigDataUrl https://example.org/bw/d6_K700E_r1.forward.bw" in \
        trackdb.read_text()
    # A remote prefix cannot be resolved on disk and must not be reported.
    assert bth.unresolved_urls(trackdb) == []


def test_an_empty_qc_flag_never_reaches_a_label(tmp_path, samples):
    """samples.tsv leaves qc_flag empty, which pandas reads back as NaN."""
    blank = samples.copy()
    blank["qc_flag"] = None
    hub_dir, _ = build_hub(tmp_path, blank)
    text = (hub_dir / "hg38" / "trackDb.txt").read_text()
    assert "[nan]" not in text
    assert "[]" not in text


def test_clip_does_not_cut_a_word_in_half():
    assert bth.clip("chr10 intergenic control", 80) == \
        "chr10 intergenic control"
    assert bth.clip("chr10 intergenic control", 18) == "chr10 intergenic"
    # No space to break on, so the hard cut stands rather than emptying the label.
    assert bth.clip("aaaaaaaaaa", 4) == "aaaa"


def test_the_hub_names_a_description_page(tmp_path, samples):
    """hubCheck calls a hub without one a problem and exits non-zero."""
    hub_dir, _ = build_hub(tmp_path, samples)
    assert f"descriptionUrl {bth.DESCRIPTION_FILE}" in \
        (hub_dir / "hub.txt").read_text()
    assert (hub_dir / bth.DESCRIPTION_FILE).exists()


def test_the_description_says_what_the_tracks_are(tmp_path, samples):
    hub_dir, _ = build_hub(tmp_path, samples)
    text = (hub_dir / bth.DESCRIPTION_FILE).read_text()
    assert "18 libraries in 6 conditions" in text
    assert "a@b.org" in text
    # The heights are not comparable between libraries and the page says so.
    assert "not comparable" in text
