"""Tests for sample_embedding.py, spladder_catalogue.py and embedding_power.py.

A key one base off matches nothing and the run reports a small universe rather
than an error, so the class keys of every strand are pinned against hand
written strings, the SplAdder side is checked to reproduce them, and the run
time offset guard is fed keys that are right and keys that are one base off.
The statistics are checked on values small enough to count and on a planted
simulation with a known answer. The end to end run builds a small tree with
every input the rule wires in.
"""

import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import embedding_power as ep  # noqa: E402
import rmats_tables as rt  # noqa: E402
import sample_embedding as se  # noqa: E402
import spladder_catalogue as sc  # noqa: E402

CHROM = {"A3SS": "chr1", "A5SS": "chr2", "SE": "chr3", "RI": "chr4"}
SPLICE_TYPE = {"A3SS": "A3", "A5SS": "A5", "SE": "ES", "RI": "IR"}
MATS_TAIL = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
             "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1",
             "IncLevel2", "IncLevelDifference"]
ANNOTATION = ["SpliceEvent", "GeneSymbol", "GeneID", "ChrStrand", "SpliceType",
              "EventRegion", "AltRegion", "AltRegionIsoName", "SpliceInIsoName",
              "SpliceOutIsoName", "SpliceNovel", "pctSamples", "stdPSI",
              "MedianPSI", "RangePSI"]

N_EVENTS = 12
EDITS = {"K700E": ["K700E_r1", "K700E_r2", "K700E_r3"],
         "G915R": ["G915R_r1", "G915R_r2", "G915R_r3"]}
CONTROLS = ["chr10_r1", "chr10_r2", "chr10_r3", "chr6a_r1", "chr6a_r2", "chr6a_r3"]
BACKGROUND = "chr10_vs_chr6a"
CALLED = {"K700E_vs_intergenic": set(range(0, 8)),
          "G915R_vs_intergenic": set(range(4, 12)),
          BACKGROUND: {11}}
TUMOUR_STRENGTH = 0.5


def write_table(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def write_bed(path, lines):
    """BED lines as (chrom, coordinate, name, strand), the base ending there."""
    with open(path, "w") as handle:
        for chrom, coordinate, name, strand in lines:
            handle.write(f"{chrom}\t{coordinate - 1}\t{coordinate}\t{name}\t0\t{strand}\n")


def layout(klass, index):
    """rMATS coordinates and SplAdder segments of one synthetic event.

    Even indices sit on the plus strand, odd on the minus. The alternative
    part of an acceptor or donor event is the 30 bases from b+300 to b+330.
    """
    b = 10_000 * (index + 1)
    strand = "+" if index % 2 == 0 else "-"
    if klass in ("A3SS", "A5SS"):
        alternative_on_left = (klass == "A3SS") == (strand == "+")
        if alternative_on_left:
            coords = {"longExonStart_0base": b + 300, "longExonEnd": b + 600,
                      "shortES": b + 330, "shortEE": b + 600,
                      "flankingES": b, "flankingEE": b + 100}
            segments = [(b, b + 100), (b + 300, b + 330), (b + 330, b + 600)]
        else:
            coords = {"longExonStart_0base": b, "longExonEnd": b + 330,
                      "shortES": b, "shortEE": b + 300,
                      "flankingES": b + 500, "flankingEE": b + 600}
            segments = [(b, b + 300), (b + 300, b + 330), (b + 500, b + 600)]
    elif klass == "SE":
        coords = {"exonStart_0base": b + 200, "exonEnd": b + 300,
                  "upstreamES": b, "upstreamEE": b + 100,
                  "downstreamES": b + 400, "downstreamEE": b + 500}
        segments = [(b, b + 100), (b + 200, b + 300), (b + 400, b + 500)]
    else:
        coords = {"riExonStart_0base": b, "riExonEnd": b + 500,
                  "upstreamES": b, "upstreamEE": b + 100,
                  "downstreamES": b + 400, "downstreamEE": b + 500}
        segments = [(b, b + 100), (b + 100, b + 400), (b + 400, b + 500)]
    return strand, coords, segments


def class_key(klass, index):
    """The key layout() should produce, written out independently."""
    b = 10_000 * (index + 1)
    strand = "+" if index % 2 == 0 else "-"
    chrom = CHROM[klass]
    if klass in ("A3SS", "A5SS"):
        return f"{klass}:{chrom}:{strand}:{b + 300}:{b + 330}"
    if klass == "SE":
        return f"SE:{chrom}:{strand}:{b + 100}:{b + 200}:{b + 300}:{b + 400}"
    return f"RI:{chrom}:{strand}:{b + 100}:{b + 400}"


def catalogue_and_bed(events):
    """events are (name, klass, index); the catalogue table and the BED lines."""
    rows, lines = [], []
    for name, klass, index in events:
        strand, _, segments = layout(klass, index)
        flat = [c for pair in segments for c in pair]
        rows.append([name, klass, f"G{klass}{index}", CHROM[klass], strand] + flat)
        lines += [(CHROM[klass], c, f"{name}|{i}", strand) for i, c in enumerate(flat)]
    return pd.DataFrame(rows, columns=sc.COLUMNS), lines


def mats_table(klass, contrast, test_psi, control_psi):
    """One MATS table; the psi arguments map event index to replicate PSI."""
    rows = []
    for index in range(N_EVENTS):
        strand, coords, _ = layout(klass, index)
        called = index in CALLED[contrast]
        test, control = test_psi[index], control_psi[index]
        row = {"ID": index, "GeneID": f"ENSG{klass}{index}",
               "geneSymbol": f"G{klass}{index}", "chr": CHROM[klass],
               "strand": strand}
        row.update(coords)
        row.update({"IJC_SAMPLE_1": ",".join(["50"] * len(test)),
                    "SJC_SAMPLE_1": ",".join(["50"] * len(test)),
                    "IJC_SAMPLE_2": ",".join(["50"] * len(control)),
                    "SJC_SAMPLE_2": ",".join(["50"] * len(control)),
                    "IncFormLen": 200, "SkipFormLen": 100,
                    "PValue": 0.0001 if called else 0.9,
                    "FDR": 0.0001 if called else 0.9,
                    "IncLevel1": ",".join(f"{v:.3f}" for v in test),
                    "IncLevel2": ",".join(f"{v:.3f}" for v in control),
                    "IncLevelDifference": round(float(np.mean(test) - np.mean(control)), 3)})
        rows.append(row)
    return pd.DataFrame(rows)


def baseline_psi(index):
    return 0.35 + 0.025 * index


def effect(index):
    return 0.3 if index % 2 == 0 else -0.3


def tcga_columns():
    wild = [f"TCGA-WT-{i:04d}-01A-11R-A001-07.u{i}.aligned" for i in range(1, 31)]
    carriers = [f"TCGA-KE-{i:04d}-01A-11R-A001-07.k{i}.aligned" for i in range(1, 6)]
    dropped = [f"TCGA-WT-{i:04d}-11A-11R-A001-07.n{i}.aligned" for i in (1, 2)]
    dropped.append("TCGA-WT-0003-01B-11R-A002-07.d3.aligned")
    others = [f"TCGA-{code}-0001-01A-11R-A001-07.o.aligned" for code in ("NS", "MM", "RX")]
    return wild, carriers, dropped + others


def mutation_rows():
    missense = ["Missense_Mutation", "2", "198266834", "T", "C"]
    rows = [[f"TCGA-KE-{i:04d}", "BRCA", 700, "K/E"] + missense + [True]
            for i in range(1, 6)]
    rows.append(["TCGA-NS-0001", "BRCA", 300, "Q/*", "Nonsense_Mutation", "2",
                 "198267000", "C", "T", True])
    rows.append(["TCGA-MM-0001", "BRCA", 700, "K/E"] + missense + [False])
    rows.append(["TCGA-MM-0001", "BRCA", 625, "R/H"] + missense + [False])
    rows.append(["TCGA-RX-0001", "BRCA", 625, "R/H"] + missense + [True])
    rows.append(["TCGA-NR-0001", "BRCA", 700, "K/E"] + missense + [True])
    rows.append(["TCGA-WT-0001", "LUAD", 700, "K/E"] + missense + [True])
    return rows


MUTATION_COLUMNS = ["patient", "cohort", "position", "amino_acids",
                    "variant_classification", "chrom", "start", "ref", "alt",
                    "single_mutator"]


def build_tree(root, invert_psi=False):
    """Every input of the sample_embedding rule under root, as a command line.

    Twelve events per class; K700E calls 0 to 7, G915R 4 to 11, the background
    contrast 11, so the universe is 0 to 10. The five TCGA carriers carry half
    the HAP1 effect on the K700E events.
    """
    rng = np.random.default_rng(0)
    root = Path(root)
    out = root / "out"
    out.mkdir()

    control_psi = {(klass, index): np.clip(baseline_psi(index) + rng.normal(0, 0.01, 6), 0, 1)
                   for klass in se.CLASSES for index in range(N_EVENTS)}
    contrasts = {f"{edit}_vs_intergenic": (libs, CONTROLS) for edit, libs in EDITS.items()}
    contrasts[BACKGROUND] = (CONTROLS[:3], CONTROLS[3:])
    mats_paths, stats_rows = [], []
    for contrast in contrasts:
        directory = root / "all_reads" / contrast
        directory.mkdir(parents=True)
        for klass in se.CLASSES:
            test, control = {}, {}
            for index in range(N_EVENTS):
                shift = effect(index) if index in CALLED[contrast] else 0.0
                if contrast == BACKGROUND:
                    test[index] = np.clip(control_psi[(klass, index)][:3] + shift, 0, 1)
                    control[index] = control_psi[(klass, index)][3:]
                else:
                    test[index] = np.clip(baseline_psi(index) + shift + rng.normal(0, 0.01, 3), 0, 1)
                    control[index] = control_psi[(klass, index)]
            table = mats_table(klass, contrast, test, control)
            path = directory / f"{klass}.MATS.JC.txt"
            table.to_csv(path, sep="\t", index=False)
            mats_paths.append(str(path))
            if contrast == BACKGROUND:
                stats_rows += [[key, 50.0, 0.1, 0.9] for key in rt.event_key(table)]
    write_table(root / "event_stats.tsv", ["key", "mean_reads", "psi_q05", "psi_q95"],
                stats_rows)
    write_table(root / "contrasts.tsv", ["contrast", "role", "sample_id"],
                [[contrast, role, library]
                 for contrast, groups in contrasts.items()
                 for role, libraries in zip(("test", "control"), groups, strict=True)
                 for library in libraries])

    wild, carriers, rest = tcga_columns()
    matrix_rows = []
    for klass in se.CLASSES:
        for index in range(N_EVENTS):
            strand, _, segments = layout(klass, index)
            region = "-".join(f"{s}:{e}" for s, e in segments)
            row = [f"{klass}_{index}", f"G{klass}{index}", f"ENSG{klass}{index}",
                   f"{CHROM[klass]} | {strand}", SPLICE_TYPE[klass], region, "",
                   "NA", "NA", "NA", "novel", 1, 0.01, 0.5, 0.1]
            planted = TUMOUR_STRENGTH * effect(index) \
                if index in CALLED["K700E_vs_intergenic"] else 0.0
            for column in wild + carriers + rest:
                value = baseline_psi(index) + rng.normal(0, 0.05)
                if column in carriers:
                    value += planted
                value = float(np.clip(value, 0, 1))
                row.append(f"{1 - value if invert_psi else value:.3f}")
            matrix_rows.append(row)
    psi_path = root / "BRCA_PSI.txt.gz"
    pd.DataFrame(matrix_rows, columns=ANNOTATION + wild + carriers + rest) \
        .to_csv(psi_path, sep="\t", index=False)
    catalogue = root / "catalogue.hg19.tsv"
    lifted = root / "catalogue.hg38.bed"
    sc.main(["--psi", str(psi_path), "--table-output", str(catalogue),
             "--bed-output", str(lifted)])
    write_table(root / "sf3b1_mutations.tsv", MUTATION_COLUMNS, mutation_rows())

    # Uveal pairs on every A3SS event, minus strand sites one base below the key.
    pair_rows, usage_rows = [], []
    uveal_samples = {"A1": "wild type genotype", "A2": "wild type genotype",
                     "A3": "wild type genotype", "A4": "R625H"}
    for index in range(N_EVENTS):
        strand, coords, _ = layout("A3SS", index)
        b = 10_000 * (index + 1)
        if strand == "+":
            major, minor, minor_upstream = b + 330, b + 300, True
        else:
            major, minor, minor_upstream = b + 329, b + 299, False
        pair_rows.append([f"pair_{index}", "chr1", strand, b, major, minor, 30,
                          minor_upstream])
        for sample, genotype in uveal_samples.items():
            long_form = baseline_psi(index) + rng.normal(0, 0.02)
            if genotype != "wild type genotype" and index in CALLED["K700E_vs_intergenic"]:
                long_form += TUMOUR_STRENGTH * effect(index)
            long_form = float(np.clip(long_form, 0, 1))
            psi_minor = long_form if minor_upstream else 1 - long_form
            reads = (3, 2) if sample == "A4" and index == 5 else (50, 50)
            usage_rows.append([f"pair_{index}", sample, reads[0], reads[1],
                               round(psi_minor, 4)])
    write_table(root / "acceptor_pairs.hg38.tsv",
                ["pair_id", "chrom", "strand", "donor", "acceptor_major",
                 "acceptor_minor", "shift_nt", "minor_upstream"], pair_rows)
    write_table(root / "acceptor_usage.tsv",
                ["pair_id", "sample", "reads_major", "reads_minor", "psi_minor"],
                usage_rows)
    write_table(root / "sdrf.txt",
                ["Source Name", "Characteristics[genotype]",
                 "Derived Array Data File", "Derived Array Data File"],
                [[sample, genotype, f"{sample}.junctions.bed", f"{sample}.counts"]
                 for sample, genotype in uveal_samples.items()])

    cll_rows = []
    cll_events = [("alternative 3' SS", "A3SS", 0), ("alternative 3' SS", "A3SS", 1),
                  ("alternative 5' SS", "A5SS", 0), ("exon_skipping", "SE", 0),
                  ("intron retention", "RI", 0)]
    for event_type, klass, index in cll_events:
        strand, coords, _ = layout(klass, index)
        b = 10_000 * (index + 1)
        if klass in ("A3SS", "A5SS"):
            fields = [CHROM[klass], strand, b, b + 330, b + 300, 30]
        elif klass == "SE":
            fields = [CHROM[klass], "", b + 200, b + 300, "", ""]
        else:
            fields = [CHROM[klass], "", b + 100, b + 400, "", ""]
        planted = TUMOUR_STRENGTH * effect(index)
        wild_psi = [100 * np.clip(baseline_psi(index) + rng.normal(0, 0.02), 0, 1)
                    for _ in range(3)]
        carrier_psi = [100 * np.clip(baseline_psi(index) + planted + rng.normal(0, 0.02), 0, 1)
                       for _ in range(3)]
        cll_rows.append([event_type] + fields + [round(v, 2) for v in wild_psi + carrier_psi]
                        + [round(100 * planted, 2), 0.001, 0.01])
    write_table(root / "splice_events.hg38.tsv",
                ["event_type", "chrom", "strand", "anchor", "site", "site_alt",
                 "shift_nt", "psi_wt_1", "psi_wt_2", "psi_wt_3", "psi_k700e_1",
                 "psi_k700e_2", "psi_k700e_3", "delta_psi", "p_value", "fdr"],
                cll_rows)

    return ["--mats", *mats_paths, "--contrasts", str(root / "contrasts.tsv"),
            "--event-stats", str(root / "event_stats.tsv"),
            "--fdr", "0.05", "--min-delta-psi", "0.1",
            "--min-reads-per-replicate", "10", "--psi-floor", "0",
            "--min-mean-reads", "0", "--background", BACKGROUND,
            "--spladder-catalogue", str(catalogue), "--spladder-lifted", str(lifted),
            "--spladder-psi", str(psi_path), "--cohorts", "BRCA",
            "--mutations", str(root / "sf3b1_mutations.tsv"), "--residues", "700",
            "--uveal-pairs", str(root / "acceptor_pairs.hg38.tsv"),
            "--uveal-usage", str(root / "acceptor_usage.tsv"),
            "--sdrf", str(root / "sdrf.txt"), "--wild-type", "wild type genotype",
            "--uveal-min-reads", "10",
            "--cll-events", str(root / "splice_events.hg38.tsv"),
            "--min-events", "5", "--min-signature-events", "5",
            "--draws", "200", "--sign-draws", "100", "--seed", "1",
            "--samples-output", str(out / "samples.tsv"),
            "--events-output", str(out / "events.tsv"),
            "--signatures-output", str(out / "signatures.tsv"),
            "--deviations-output", str(out / "deviations.tsv.gz"),
            "--standardized-output", str(out / "standardized.tsv.gz"),
            "--embedding-output", str(out / "embedding.tsv"),
            "--variance-output", str(out / "variance.tsv"),
            "--loadings-output", str(out / "loadings.tsv"),
            "--scores-output", str(out / "scores.tsv"),
            "--tests-output", str(out / "tests.tsv"),
            "--checks-output", str(out / "checks.tsv")]


@pytest.fixture(scope="module")
def full_run(tmp_path_factory):
    root = tmp_path_factory.mktemp("embedding")
    se.main(build_tree(root))
    return root / "out"


# Keys


def test_rmats_keys_follow_the_strand_rules():
    acceptor = pd.DataFrame({
        "chr": ["chr1", "chr1"], "strand": ["+", "-"],
        "longExonStart_0base": [1000, 2000], "longExonEnd": [1500, 2530],
        "shortES": [1030, 2000], "shortEE": [1500, 2500]})
    assert se.rmats_keys(acceptor, "A3SS").tolist() == [
        "A3SS:chr1:+:1000:1030", "A3SS:chr1:-:2500:2530"]
    donor = pd.DataFrame({
        "chr": ["chr2", "chr2"], "strand": ["+", "-"],
        "longExonStart_0base": [3000, 4000], "longExonEnd": [3530, 4500],
        "shortES": [3000, 4030], "shortEE": [3500, 4500]})
    assert se.rmats_keys(donor, "A5SS").tolist() == [
        "A5SS:chr2:+:3500:3530", "A5SS:chr2:-:4000:4030"]
    skipped = pd.DataFrame({
        "chr": ["chr3", "chr3"], "strand": ["+", "-"],
        "exonStart_0base": [5200, 5200], "exonEnd": [5300, 5300],
        "upstreamES": [5000, 5000], "upstreamEE": [5100, 5100],
        "downstreamES": [5400, 5400], "downstreamEE": [5500, 5500]})
    assert se.rmats_keys(skipped, "SE").tolist() == [
        "SE:chr3:+:5100:5200:5300:5400", "SE:chr3:-:5100:5200:5300:5400"]
    retained = pd.DataFrame({
        "chr": ["chr4", "chr4"], "strand": ["+", "-"],
        "riExonStart_0base": [6000, 6000], "riExonEnd": [6500, 6500],
        "upstreamES": [6000, 6000], "upstreamEE": [6100, 6100],
        "downstreamES": [6400, 6400], "downstreamEE": [6500, 6500]})
    assert se.rmats_keys(retained, "RI").tolist() == [
        "RI:chr4:+:6100:6400", "RI:chr4:-:6100:6400"]
    with pytest.raises(ValueError):
        se.rmats_keys(retained, "MXE")


def test_spladder_keys_reproduce_the_rmats_keys(tmp_path):
    events = [("a3p", "A3SS", 0), ("a3m", "A3SS", 1), ("a5p", "A5SS", 0),
              ("a5m", "A5SS", 1), ("se", "SE", 0), ("ri", "RI", 1),
              ("twin", "A3SS", 0), ("short", "A3SS", 2), ("split", "A3SS", 3)]
    catalogue, lines = catalogue_and_bed(events)
    lines = [line for line in lines if line[2] != "short|5"]
    lines = [("chr9", c, n, s) if n == "split|2" else (chrom, c, n, s)
             for chrom, c, n, s in lines]
    bed = tmp_path / "lifted.bed"
    write_bed(bed, lines)
    keys = se.spladder_keys(catalogue, bed).set_index("event")["key"]
    assert keys["a3p"] == class_key("A3SS", 0) == se.rmats_keys(
        pd.DataFrame([dict(chr="chr1", strand="+", **layout("A3SS", 0)[1])]),
        "A3SS")[0]
    assert keys["a3m"] == class_key("A3SS", 1)
    assert keys["a5p"] == class_key("A5SS", 0)
    assert keys["a5m"] == class_key("A5SS", 1)
    assert keys["se"] == class_key("SE", 0)
    assert keys["ri"] == class_key("RI", 1)
    assert "short" not in keys.index, "one boundary missing from the BED"
    assert "split" not in keys.index, "one boundary on another contig"
    assert "twin" not in keys.index, "the same key as a3p, one of them kept"
    assert len(keys) == 6


def test_spladder_segments_and_shapes():
    assert sc.segments("100:200-300:400-500:600") == [(100, 200), (300, 400), (500, 600)]
    assert sc.segments("100:200-300:400") is None
    assert sc.segments("100:abc-300:400-500:600") is None
    assert sc.segments("200:100-300:400-500:600") is None
    assert sc.segments("100:200-150:400-500:600") is None
    acceptor = [(100, 200), (300, 330), (330, 500)]
    intron = [(100, 200), (200, 400), (400, 500)]
    skipped = [(100, 200), (300, 400), (500, 600)]
    assert sc.well_formed("A3SS", acceptor)
    assert sc.well_formed("A5SS", acceptor)
    assert not sc.well_formed("A3SS", intron)
    assert not sc.well_formed("A3SS", skipped)
    assert sc.well_formed("RI", intron)
    assert not sc.well_formed("RI", acceptor)
    assert sc.well_formed("SE", skipped)
    assert not sc.well_formed("SE", acceptor)


def test_shifted_keys_and_the_offset_guard():
    assert se.shifted(["A3SS:chr1:+:100:200", "SE:chr1:-:1:2:3:4"], 1) == [
        "A3SS:chr1:+:101:201", "SE:chr1:-:2:3:4:5"]
    tested = {f"A3SS:chr1:+:{b}:{b + 30}" for b in range(1000, 1500, 100)}
    tested |= {f"A3SS:chr1:-:{b}:{b + 30}" for b in range(2000, 2500, 100)}
    checks = se.Checks()
    se.offset_guard(checks, "exact", "A3SS", sorted(tested), tested, 10)
    assert [r["passed"] for r in checks.rows] == [True, True]
    checks = se.Checks()
    se.offset_guard(checks, "off", "A3SS", se.shifted(sorted(tested), 1), tested, 10)
    assert [r["passed"] for r in checks.rows] == [False, False]
    checks = se.Checks()
    plus_exact = [k for k in tested if ":+:" in k]
    minus_off = se.shifted([k for k in tested if ":-:" in k], -1)
    se.offset_guard(checks, "mixed", "A3SS", plus_exact + minus_off, tested, 10)
    assert {r["source"]: r["passed"] for r in checks.rows} == {
        "mixed +": True, "mixed -": False}
    checks = se.Checks()
    se.offset_guard(checks, "one", "A3SS", ["A3SS:chr1:+:1000:1030"], tested, 10)
    assert checks.rows[0]["passed"] is True
    assert checks.rows[0]["value"] == "1 exact, 0 one base off"


# This project


def test_read_contrasts_edits_and_the_shared_controls(tmp_path):
    header = ["contrast", "role", "sample_id"]
    rows = [["K700E_vs_intergenic", "test", "a"], ["K700E_vs_intergenic", "test", "b"],
            ["K700E_vs_intergenic", "control", "c"], ["K700E_vs_intergenic", "control", "d"],
            ["G915R_vs_intergenic", "test", "e"],
            ["G915R_vs_intergenic", "control", "c"], ["G915R_vs_intergenic", "control", "d"],
            [BACKGROUND, "test", "c"], [BACKGROUND, "control", "d"]]
    path = tmp_path / "contrasts.tsv"
    write_table(path, header, rows)
    edits, controls = se.read_contrasts(path, BACKGROUND)
    assert edits == {"K700E": ("K700E_vs_intergenic", ["a", "b"]),
                     "G915R": ("G915R_vs_intergenic", ["e"])}
    assert controls == ["c", "d"]
    rows.append(["W658C_vs_intergenic", "test", "f"])
    rows.append(["W658C_vs_intergenic", "control", "d"])
    write_table(path, header, rows)
    with pytest.raises(SystemExit, match="own control"):
        se.read_contrasts(path, BACKGROUND)


def acceptor_row(flanking_start, ijc, sjc):
    """An A3SS row on the plus strand; the flanking exon is what varies."""
    return {"chr": "chr1", "strand": "+", "longExonStart_0base": 1000,
            "longExonEnd": 1500, "shortES": 1030, "shortEE": 1500,
            "flankingES": flanking_start, "flankingEE": flanking_start + 50,
            "IJC_SAMPLE_1": "5,5", "SJC_SAMPLE_1": "5,5",
            "IJC_SAMPLE_2": ijc, "SJC_SAMPLE_2": sjc}


def test_representative_keeps_the_row_with_more_control_reads():
    table = pd.DataFrame([acceptor_row(100, "10,10", "10,10"),
                          acceptor_row(200, "30,30", "30,30"),
                          {**acceptor_row(300, "1,1", "1,1"), "shortES": 1060}])
    for ordered in (table, table.iloc[::-1]):
        kept = se.representative(ordered, "A3SS")
        assert sorted(kept["key"]) == ["A3SS:chr1:+:1000:1030", "A3SS:chr1:+:1000:1060"]
        assert kept.set_index("key").loc["A3SS:chr1:+:1000:1030", "flankingES"] == 200
    tied = pd.DataFrame([acceptor_row(200, "10,10", "10,10"),
                         acceptor_row(100, "10,10", "10,10")])
    for ordered in (tied, tied.iloc[::-1]):
        kept = se.representative(ordered, "A3SS")
        assert kept["flankingES"].tolist() == [100], "ties fall to the first full key"


# TCGA


def test_tcga_sample_table_status_and_bookkeeping():
    columns = ["TCGA-AA-0001-01A-11R-A001-07.u1.aligned",
               "TCGA-AA-0002-06A-11R-A001-07.u2.aligned",
               "TCGA-AA-0002-01A-11R-A001-07.u3.aligned",
               "TCGA-AA-0003-11A-11R-A001-07.u4.aligned",
               "TCGA-AA-0004-01A-11R-A001-07.u5.aligned",
               "TCGA-AA-0005-01A-11R-A001-07.u6.aligned",
               "TCGA-AA-0006-01A-11R-A001-07.u7.aligned",
               "TCGA-AA-0007-01A-11R-A001-07.u8.aligned",
               "MedianPSI"]
    missense = ["Missense_Mutation", "2", "1", "T", "C"]
    calls = pd.DataFrame([
        ["TCGA-AA-0004", "BRCA", 700, "K/E"] + missense + [True],
        ["TCGA-AA-0005", "BRCA", 300, "Q/*", "Nonsense_Mutation", "2", "1", "C", "T", True],
        ["TCGA-AA-0006", "BRCA", 700, "K/E"] + missense + [False],
        ["TCGA-AA-0006", "BRCA", 625, "R/H"] + missense + [False],
        ["TCGA-AA-0007", "BRCA", 625, "R/H"] + missense + [True],
        ["TCGA-AA-0008", "BRCA", 700, "K/E"] + missense + [True],
        ["TCGA-AA-0001", "LUAD", 700, "K/E"] + missense + [True],
    ], columns=MUTATION_COLUMNS)
    table, duplicates, without_rna = se.tcga_sample_table(columns, "BRCA", calls, {"700"})
    assert duplicates == 1
    assert without_rna == 1
    by_patient = table.set_index("patient")
    assert "TCGA-AA-0003" not in by_patient.index, "a normal alone is dropped"
    assert by_patient.loc["TCGA-AA-0002", "sample_id"] == "TCGA-AA-0002-01A"
    assert by_patient.loc["TCGA-AA-0001", "status"] == se.WILD_TYPE
    assert by_patient.loc["TCGA-AA-0004", ["status", "change", "residue", "group"]].tolist() \
        == [se.CARRIER, "K700E", "K700", "K700E, BRCA"]
    assert by_patient.loc["TCGA-AA-0005", "status"] == se.OTHER
    assert by_patient.loc["TCGA-AA-0006", "status"] == se.OTHER
    assert by_patient.loc["TCGA-AA-0007", "status"] == se.OTHER, "R625 is not asked for"
    assert by_patient.loc["TCGA-AA-0007", "group"] == "other SF3B1, BRCA"
    assert (table["source"] == se.TCGA).all()
    table, _, _ = se.tcga_sample_table(columns, "BRCA", calls, set())
    by_patient = table.set_index("patient")
    assert by_patient.loc["TCGA-AA-0007", ["status", "change"]].tolist() == [se.CARRIER, "R625H"]


# Uveal melanoma and CLL


def test_uveal_psi_shifts_the_minus_strand_and_flips_the_downstream_minor(tmp_path):
    write_table(tmp_path / "pairs.tsv",
                ["pair_id", "chrom", "strand", "donor", "acceptor_major",
                 "acceptor_minor", "shift_nt", "minor_upstream"],
                [["p1", "chr1", "+", 1900, 2000, 1950, 50, True],
                 ["p2", "chr1", "-", 1200, 1000, 1050, 50, True],
                 ["p3", "chr1", "-", 3200, 3050, 3000, 50, False]])
    write_table(tmp_path / "usage.tsv",
                ["pair_id", "sample", "reads_major", "reads_minor", "psi_minor"],
                [["p1", "A1", 80, 20, 0.2], ["p1", "A2", 5, 3, 0.375],
                 ["p2", "A1", 60, 40, 0.4], ["p2", "A2", 30, 70, 0.7],
                 ["p3", "A1", 75, 25, 0.25], ["p3", "A2", 50, 50, 0.5]])
    write_table(tmp_path / "sdrf.txt",
                ["Source Name", "Characteristics[genotype]", "Derived Array Data File"],
                [["s1", "wild type genotype", "A1.junctions.bed"],
                 ["s2", "R625H", "A2.junctions.bed"]])
    frames, samples = se.uveal_psi(tmp_path / "pairs.tsv", tmp_path / "usage.tsv",
                                   tmp_path / "sdrf.txt", "wild type genotype", 10)
    psi = frames["A3SS"]
    assert sorted(psi.index) == ["A3SS:chr1:+:1950:2000", "A3SS:chr1:-:1001:1051",
                                 "A3SS:chr1:-:3001:3051"]
    assert psi.loc["A3SS:chr1:+:1950:2000", "A1"] == pytest.approx(0.2)
    assert np.isnan(psi.loc["A3SS:chr1:+:1950:2000", "A2"]), "eight reads is under ten"
    assert psi.loc["A3SS:chr1:-:1001:1051", "A2"] == pytest.approx(0.7)
    assert psi.loc["A3SS:chr1:-:3001:3051", "A1"] == pytest.approx(0.75), \
        "the minor acceptor is downstream, so the long form is the major one"
    status = samples.set_index("sample_id")
    assert status.loc["A1", ["status", "change", "group"]].tolist() == \
        [se.WILD_TYPE, "", "wild type, UVM (Alsafadi)"]
    assert status.loc["A2", ["status", "change", "residue", "group"]].tolist() == \
        [se.CARRIER, "R625H", "R625", "R625H, UVM (Alsafadi)"]


CLL_HEADER = ["event_type", "chrom", "strand", "anchor", "site", "site_alt",
              "shift_nt", "psi_wt_1", "psi_wt_2", "psi_wt_3", "psi_k700e_1",
              "psi_k700e_2", "psi_k700e_3", "delta_psi", "p_value", "fdr"]


def test_cll_psi_keys_acceptors_and_matches_skipped_exons_by_uniqueness(tmp_path):
    values = [80, 70, 60, 30, 20, 10, -45, 0.001, 0.01]
    rows = [["alternative 3' SS", "chr1", "+", 900, 1050, 1000, 50] + values,
            ["exon_skipping", "chr3", "", 2000, 2100, "", ""] + values,
            ["exon_skipping", "chr3", "", 3000, 3100, "", ""] + values,
            ["intron retention", "chr4", "", 4100, 4400, "", ""] + values,
            ["mutually exclusive", "chr5", "", 1, 2, "", ""] + values]
    path = tmp_path / "cll.tsv"
    write_table(path, CLL_HEADER, rows)
    universe = {"A3SS": {"A3SS:chr1:+:1000:1050"},
                "SE": {"SE:chr3:+:1900:2000:2100:2200", "SE:chr3:+:2900:3000:3100:3200",
                       "SE:chr3:-:2950:3000:3100:3150"},
                "RI": {"RI:chr4:+:4100:4400"}}
    frames, samples = se.cll_psi(path, universe)
    assert set(frames) == {"A3SS", "SE", "RI"}
    assert frames["A3SS"].index.tolist() == ["A3SS:chr1:+:1000:1050"]
    assert frames["A3SS"].loc["A3SS:chr1:+:1000:1050", "cll_wt_1"] == pytest.approx(0.8)
    assert frames["A3SS"].loc["A3SS:chr1:+:1000:1050", "cll_k700e_3"] == pytest.approx(0.1)
    assert frames["SE"].index.tolist() == ["SE:chr3:+:1900:2000:2100:2200"], \
        "the exon at 3000 to 3100 has two candidates and is dropped"
    assert frames["RI"].index.tolist() == ["RI:chr4:+:4100:4400"]
    assert samples["status"].tolist() == [se.WILD_TYPE] * 3 + [se.CARRIER] * 3
    assert samples["group"].tolist()[3] == "K700E, CLL"
    fractions = [row[:7] + [v / 100 for v in row[7:13]] + row[13:] for row in rows]
    write_table(path, CLL_HEADER, fractions)
    with pytest.raises(SystemExit, match="percent"):
        se.cll_psi(path, universe)


# Deviations, embedding, scores


def small_cohorts():
    """Two cohorts; a5 and b3 are the carriers. Values are exact in binary."""
    psi = pd.DataFrame({
        "a1": [0.125, 0.5, 0.5], "a2": [0.25, np.nan, 0.5],
        "a3": [0.375, np.nan, 0.5], "a4": [0.5, np.nan, 0.5],
        "a5": [0.75, 0.5, 0.52],
        "b1": [0.25, 0.25, 0.25], "b2": [0.5, 0.5, 0.75], "b3": [0.75, 0.75, 0.5],
    }, index=["e1", "e2", "e3"])
    samples = pd.DataFrame({
        "sample_id": list(psi.columns),
        "cohort": ["A"] * 5 + ["B"] * 3,
        "status": [se.WILD_TYPE] * 4 + [se.CARRIER] + [se.WILD_TYPE] * 2 + [se.CARRIER]})
    return psi, samples


def test_deviations_and_standardization():
    psi, samples = small_cohorts()
    deviation = se.deviations(psi, samples, 2)
    assert deviation.loc["e1", ["a1", "a2", "a3", "a4"]].median() == 0
    assert deviation.loc["e1", ["b1", "b2"]].median() == 0
    assert deviation.loc["e1", "a5"] == pytest.approx(0.75 - 0.3125)
    assert deviation.loc["e2", ["a1", "a2", "a3", "a4", "a5"]].isna().all(), \
        "one baseline value is under the two asked for"
    assert deviation.loc["e2", "b3"] == pytest.approx(0.375)
    scaled = se.standardize(deviation, samples, 0.02)
    assert scaled.loc["e3", "a5"] == pytest.approx(1.0), "sd 0 is floored to 0.02"
    spread = deviation.loc["e1", ["a1", "a2", "a3", "a4"]].std(ddof=1)
    assert scaled.loc["e1", "a5"] == pytest.approx((0.75 - 0.3125) / spread)
    assert scaled.loc["e1", "b3"] == pytest.approx(0.375 / deviation.loc["e1", ["b1", "b2"]].std(ddof=1))


def test_directed_scores_signature_and_cosine():
    weights = np.array([1.0, 2.0, -1.0, 0.5])
    block = pd.DataFrame({
        "same": weights, "negative": -weights, "orthogonal": [2.0, -1.0, 0.0, 0.0],
        "signed": [0.2, 0.4, -0.1, 0.3], "gapped": [0.2, np.nan, -0.1, 0.3],
        "few": [0.2, np.nan, np.nan, 0.3]}, index=list("wxyz"))
    scores, counts = se.directed_scores(block, weights, se.COSINE, 3)
    assert scores.shape == (1, 6)
    assert counts.tolist() == [4, 4, 4, 4, 3, 2]
    assert scores[0, :3] == pytest.approx([1.0, -1.0, 0.0])
    assert np.isnan(scores[0, 5])
    scores, _ = se.directed_scores(block, np.sign(weights), se.SIGNATURE, 3)
    assert scores[0, 3] == pytest.approx(0.25)
    assert scores[0, 4] == pytest.approx(0.2), "the mean runs over the present events"
    assert np.isnan(scores[0, 5])
    batched, _ = se.directed_scores(block, np.vstack([weights, -weights]), se.COSINE, 3)
    assert batched.shape == (2, 6)
    assert batched[1, :3] == pytest.approx([-1.0, 1.0, 0.0])
    block["curved"] = np.exp(weights)
    scores, _ = se.directed_scores(block, weights, se.SPEARMAN, 3)
    assert scores[0, 0] == pytest.approx(1.0)
    assert scores[0, 1] == pytest.approx(-1.0)
    assert scores[0, 6] == pytest.approx(1.0), "a monotone transform keeps the ranks"
    # The weights rank 3, 4, 1, 2 over every event; the gapped sample ranks
    # 2, 1, 3 over the three it carries, so the ranks compared are 3, 1, 2
    # against 2, 1, 3.
    assert scores[0, 4] == pytest.approx(0.5)
    assert np.isnan(scores[0, 5])


def test_auc_and_the_two_nulls():
    values = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0])
    is_carrier = np.array([False] * 4 + [True] * 3)
    assert se.auc_from_ranks(se.ranks(values), is_carrier) == 1.0
    assert se.mann_whitney_p(values, is_carrier) < 0.05
    assert se.auc_from_ranks(se.ranks(values), np.zeros(7, dtype=bool)) != \
        se.auc_from_ranks(se.ranks(values), is_carrier)
    rng = np.random.default_rng(0)
    alike = rng.normal(size=200)
    labels = np.array([False] * 100 + [True] * 100)
    assert abs(se.auc_from_ranks(se.ranks(alike), labels) - 0.5) < 0.1
    assert se.mann_whitney_p(alike, labels) > 0.05
    null = se.label_permutation(values, is_carrier, 300, rng)
    assert len(null) == 300
    assert abs(null.mean() - 0.5) < 0.1
    assert se.empirical_p(null, 1.0) < 0.05
    assert se.empirical_p(np.array([0.1, 0.5, 0.9]), 0.6) == 0.5
    assert np.isnan(se.empirical_p(np.array([np.nan]), 0.6))

    # Thirty events and a moderate shift. With few events or a shift far above
    # the noise, half the random sign vectors separate the carriers as well as
    # the true one does, and the sign flip p sits near 0.5 however good the
    # match; the null is only informative when the shift is near the noise.
    signs = rng.choice([-1.0, 1.0], 30)
    carriers = signs[:, None] * 0.5 + rng.normal(0, 0.5, (30, 8))
    wild = rng.normal(0, 0.5, (30, 40))
    block = pd.DataFrame(np.hstack([carriers, wild]),
                         index=[f"e{i}" for i in range(30)])
    labels = np.array([True] * 8 + [False] * 40)
    observed, _ = se.directed_scores(block, signs, se.SIGNATURE, 3)
    assert se.auc_from_ranks(se.ranks(observed[0]), labels) == 1.0
    flipped = se.sign_flip(block, signs, se.SIGNATURE, labels, 3, 200, rng)
    assert abs(np.nanmean(flipped) - 0.5) < 0.1
    assert se.empirical_p(flipped, 1.0) < 0.05


def test_spearman_pca_and_projection():
    rho, n = se.spearman(np.array([1.0, 2, 3, 4, 5]), np.array([2.0, 1, 4, 3, 5]))
    assert rho == pytest.approx(0.8)
    assert n == 5
    rho, n = se.spearman(np.array([1.0, 2, np.nan]), np.array([1.0, 2, 3]))
    assert np.isnan(rho) and n == 2
    rng = np.random.default_rng(0)
    matrix = rng.normal(size=(10, 6))
    matrix[2, 3] = np.nan
    loadings, variance = se.pca(matrix, 3)
    assert loadings.shape == (6, 3)
    assert loadings.T @ loadings == pytest.approx(np.eye(3), abs=1e-10)
    assert 0 < variance.sum() <= 1
    assert variance[0] >= variance[1] >= variance[2]
    scores = se.project(matrix, loadings)
    assert scores == pytest.approx(np.nan_to_num(matrix) @ loadings)
    assert scores.shape == (10, 3)


def simulated_aucs(strength, seed=3):
    """AUC per statistic for the planted edit and for an orthogonal one."""
    rng = np.random.default_rng(seed)
    n_events, n_wild, n_carriers = 150, 200, 10
    sd = rng.uniform(0.02, 0.15, n_events)
    base = rng.uniform(0.3, 0.7, n_events)
    patterns = {"planted": np.zeros(n_events), "orthogonal": np.zeros(n_events)}
    patterns["planted"][:40] = rng.choice([-1.0, 1.0], 40)
    patterns["orthogonal"][40:80] = rng.choice([-1.0, 1.0], 40)
    wild = base[:, None] + rng.normal(size=(n_events, n_wild)) * sd[:, None]
    carriers = base[:, None] + strength * patterns["planted"][:, None] \
        + rng.normal(size=(n_events, n_carriers)) * sd[:, None]
    ids = [f"wt{i}" for i in range(n_wild)] + [f"car{i}" for i in range(n_carriers)]
    psi = pd.DataFrame(np.hstack([wild, carriers]), columns=ids,
                       index=[f"e{i}" for i in range(n_events)])
    samples = pd.DataFrame({"sample_id": ids, "cohort": "sim",
                            "status": [se.WILD_TYPE] * n_wild + [se.CARRIER] * n_carriers})
    scaled = se.standardize(se.deviations(psi, samples, 10), samples, 0.02)
    is_carrier = np.array([False] * n_wild + [True] * n_carriers)
    out = {}
    for name, pattern in patterns.items():
        keys = [k for k, p in zip(psi.index, pattern, strict=True) if p != 0]
        signs = pattern[pattern != 0]
        signature, _ = se.directed_scores(scaled.loc[keys], signs, se.SIGNATURE, 5)
        # The edit's own centroid in standardized units, whatever was planted.
        centroid = 0.3 * pattern / sd
        out[(name, se.SIGNATURE)] = se.auc_from_ranks(se.ranks(signature[0]), is_carrier)
        for statistic in (se.COSINE, se.SPEARMAN):
            scores, _ = se.directed_scores(scaled, centroid, statistic, 5)
            out[(name, statistic)] = se.auc_from_ranks(se.ranks(scores[0]), is_carrier)
    return out


def test_a_planted_pattern_is_recovered_and_an_orthogonal_one_is_not():
    # Ten carriers against 200 give the null AUC a spread near 0.09, so the
    # band is about two and a half of those either side of 0.5.
    planted = simulated_aucs(0.3)
    for statistic in se.STATISTICS:
        assert planted[("planted", statistic)] > 0.85
        assert 0.25 < planted[("orthogonal", statistic)] < 0.75
    nothing = simulated_aucs(0.0)
    for statistic in se.STATISTICS:
        assert 0.25 < nothing[("planted", statistic)] < 0.75
        assert 0.25 < nothing[("orthogonal", statistic)] < 0.75


# End to end


def test_the_run_writes_every_table_with_its_columns(full_run):
    declared = {"samples": se.SAMPLE_COLUMNS, "events": se.EVENT_COLUMNS,
                "signatures": se.SIGNATURE_COLUMNS, "embedding": se.EMBEDDING_COLUMNS,
                "variance": se.VARIANCE_COLUMNS, "loadings": se.LOADING_COLUMNS,
                "scores": se.SCORE_COLUMNS, "tests": se.TEST_COLUMNS,
                "checks": se.CHECK_COLUMNS}
    for name, columns in declared.items():
        table = pd.read_table(full_run / f"{name}.tsv")
        assert table.columns.tolist() == columns, name
        assert len(table) > 0, name
    for name in ("deviations", "standardized"):
        matrix = pd.read_table(full_run / f"{name}.tsv.gz")
        assert matrix.columns[:2].tolist() == ["class", "key"]


def test_every_check_passes_or_is_informational(full_run):
    checks = pd.read_table(full_run / "checks.tsv")
    assert set(checks["passed"].dropna()) == {True}
    assert checks["passed"].isna().any(), "CLL has too few events for a correlation"
    values = {(row.check, row.source): row.value for row in checks.itertuples()}
    assert values[("one tumour per patient", "BRCA")] == "1 extra samples dropped"
    assert values[("carriers with RNA", "BRCA")] == "5 carriers, 1 without a sample"
    assert "coordinate offset" in set(checks["check"])
    assert {"SplAdder +", "SplAdder -", "UVM (Alsafadi) +", "UVM (Alsafadi) -",
            "CLL (Tang) +", "CLL (Tang) -"} <= set(checks["source"])


def test_the_sample_table_has_every_source(full_run):
    samples = pd.read_table(full_run / "samples.tsv").fillna("")
    assert not samples["sample_id"].duplicated().any()
    tcga = samples[samples["source"] == se.TCGA]
    assert len(tcga) == 38
    assert not tcga["sample_id"].str.endswith("11A").any()
    assert "TCGA-WT-0003-01B" not in set(tcga["sample_id"])
    assert "TCGA-WT-0003-01A" in set(tcga["sample_id"])
    status = tcga.set_index("sample_id")["status"]
    assert (status[status.index.str.startswith("TCGA-KE")] == se.CARRIER).all()
    assert status["TCGA-WT-0001-01A"] == se.WILD_TYPE, "the LUAD call is another cohort"
    assert status[["TCGA-NS-0001-01A", "TCGA-MM-0001-01A", "TCGA-RX-0001-01A"]].tolist() \
        == [se.OTHER] * 3
    assert (tcga.loc[tcga["status"] == se.CARRIER, "change"] == "K700E").all()
    assert len(samples[samples["source"] == se.OURS]) == 12
    assert len(samples[samples["source"] == se.UVEAL]) == 4
    assert len(samples[samples["source"] == se.CLL]) == 6


def test_the_planted_carriers_are_found_by_both_statistics(full_run):
    tests = pd.read_table(full_run / "tests.tsv")
    planted = tests[(tests["edit"] == "K700E") & (tests["change"] == "K700E")]
    assert set(planted["cohort"]) == {"BRCA"}
    assert set(planted["statistic"]) == set(se.STATISTICS)
    assert set(planted["class"]) == set(se.CLASSES) | {se.JOINT}
    assert (planted["auc"] > 0.8).all()
    assert (planted["n_carriers"] == 5).all()
    assert (planted["n_wild_type"] == 30).all()
    assert (planted["p_label_permutation"] < 0.05).all()


def test_the_embedding_and_the_matrices_cover_everything(full_run):
    samples = pd.read_table(full_run / "samples.tsv")
    embedding = pd.read_table(full_run / "embedding.tsv")
    joint = embedding[embedding["class"] == se.JOINT]
    assert set(joint["fit"]) == set(se.FITS)
    for fit, rows in joint.groupby("fit"):
        assert set(rows["sample_id"]) == set(samples["sample_id"]), fit
    events = pd.read_table(full_run / "events.tsv")
    standardized = pd.read_table(full_run / "standardized.tsv.gz")
    assert len(events) == 4 * 11, "one row per universe event, kept or not"
    assert events["kept"].all(), "every synthetic event is quantified everywhere"
    kept = events[events["kept"]]
    assert (kept["share_ours"] >= 0.8).all()
    assert (kept["share_tcga"] >= 0.8).all()
    assert len(standardized) == len(kept)
    assert set(zip(standardized["class"], standardized["key"], strict=True)) == \
        set(zip(kept["class"], kept["key"], strict=True))
    assert set(events["key"]) == {class_key(klass, index)
                                  for klass in se.CLASSES for index in range(11)}
    signatures = pd.read_table(full_run / "signatures.tsv")
    # G915R calls 4 to 11 but 11 is the background event and leaves the universe.
    assert signatures.groupby("edit").size().to_dict() == {"K700E": 4 * 8, "G915R": 4 * 7}
    assert set(standardized.columns[2:]) == set(samples["sample_id"])


def test_inverted_psi_is_caught_by_the_baseline_correlation(tmp_path):
    with pytest.raises(SystemExit, match="guard"):
        se.main(build_tree(tmp_path, invert_psi=True))


def test_embedding_power_recovers_the_planted_pattern(full_run):
    output = full_run / "power.tsv"
    ep.main(["--deviations", str(full_run / "deviations.tsv.gz"),
             "--samples", str(full_run / "samples.tsv"),
             "--signatures", str(full_run / "signatures.tsv"),
             "--cohorts", "BRCA", "--planted-edits", "K700E",
             "--strengths", "0,0.5,1", "--sizes", "3,5", "--replicates", "10",
             "--min-wild-type", "20", "--seed", "1", "--output", str(output)])
    power = pd.read_table(output)
    assert power.columns.tolist() == ep.COLUMNS
    assert set(power["strength"]) == {0.0, 0.5, 1.0}
    assert set(power["size"]) == {3, 5}
    assert set(power["edit"]) == {"K700E", "G915R"}
    assert set(power["statistic"]) == set(se.STATISTICS)
    own = power[(power["edit"] == "K700E") & (power["size"] == 5)]
    assert set(own["statistic"]) == set(se.STATISTICS)
    for statistic, rows in own.groupby("statistic"):
        by_strength = rows.groupby("strength")["auc"].mean()
        assert 0.2 < by_strength[0.0] < 0.8, statistic
        assert by_strength[1.0] > by_strength[0.0], statistic
        assert by_strength[1.0] > 0.9, statistic
