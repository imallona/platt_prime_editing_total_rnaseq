"""Tests for the fastq merge, the STAR log parser and the gene list resolver.

The merge test matters most. Concatenating R1 and R2 in different orders
scrambles every pair in the library, and nothing downstream reports it as an
error: the alignment rate simply drops and the cause is invisible.
"""

import gzip
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))

import fastq_lists as mf
import parse_star_logs as psl
import resolve_gene_list as rgl


@pytest.mark.parametrize("filename,expected_mate", [
    ("MG-A6_S1_L001_R1_001.fastq.gz", "1"),
    ("MG-A6_S1_L001_R2_001.fastq.gz", "2"),
    ("sample_1.fastq.gz", "1"),
    ("sample_2.fastq.gz", "2"),
])
def test_mate_detection(filename, expected_mate):
    key, mate = mf.split_mate(filename)
    assert mate == expected_mate
    assert key is not None


def test_mates_of_a_pair_share_a_key():
    key1, _ = mf.split_mate("MG-A6_S1_L001_R1_001.fastq.gz")
    key2, _ = mf.split_mate("MG-A6_S1_L001_R2_001.fastq.gz")
    assert key1 == key2


def test_different_lanes_do_not_share_a_key():
    key1, _ = mf.split_mate("MG-A6_S1_L001_R1_001.fastq.gz")
    key2, _ = mf.split_mate("MG-A6_S1_L002_R1_001.fastq.gz")
    assert key1 != key2


def test_a_name_containing_r1_does_not_confuse_the_mate_field():
    """The last marker wins, so a library named after a well is safe."""
    key, mate = mf.split_mate("clone_R1_rep_S3_R2_001.fastq.gz")
    assert mate == "2"


def test_filename_with_no_mate_marker():
    assert mf.split_mate("undetermined.fastq.gz") == (None, None)


def make_manifest(directory, permid, files):
    """Write a manifest plus the gzip files it points at."""
    rows = []
    for name, payload in files.items():
        path = directory / name
        with gzip.open(path, "wt") as handle:
            handle.write(payload)
        rows.append({
            "dataset_permid": permid, "dataset_code": permid,
            "sample_identifier": "", "experiment_identifier": "",
            "filename": name, "path": str(path),
            "size_bytes": path.stat().st_size, "crc32": "",
        })
    manifest = directory / f"{permid}.manifest.tsv"
    pd.DataFrame(rows).to_csv(manifest, sep="\t", index=False)
    return str(manifest)


def test_two_pool_merge_keeps_mates_in_the_same_order(tmp_path):
    """A topped up library has files in two datasets; both mates must agree."""
    first = make_manifest(tmp_path, "POOLA", {
        "lib_L001_R1_001.fastq.gz": "@a/1\nAAAA\n+\nIIII\n",
        "lib_L001_R2_001.fastq.gz": "@a/2\nTTTT\n+\nIIII\n",
    })
    second = make_manifest(tmp_path, "POOLB", {
        "lib_L002_R1_001.fastq.gz": "@b/1\nCCCC\n+\nIIII\n",
        "lib_L002_R2_001.fastq.gz": "@b/2\nGGGG\n+\nIIII\n",
    })

    pairs, unpaired = mf.collect([first, second])
    assert not unpaired
    assert len(pairs) == 2

    order = sorted(pairs)
    r1 = tmp_path / "out_R1.txt"
    r2 = tmp_path / "out_R2.txt"
    mf.write_list([pairs[k]["1"]["path"] for k in order], r1)
    mf.write_list([pairs[k]["2"]["path"] for k in order], r2)

    listed1 = r1.read_text().strip().split(",")
    listed2 = r2.read_text().strip().split(",")

    def first_read_name(path):
        with gzip.open(path, "rt") as handle:
            return handle.readline().strip()

    assert [first_read_name(p) for p in listed1] == ["@a/1", "@b/1"]
    assert [first_read_name(p) for p in listed2] == ["@a/2", "@b/2"]
    # STAR pairs the lists positionally, so entry n of one is the mate of n.
    assert len(listed1) == len(listed2)


def test_two_files_claiming_the_same_mate_is_an_error(tmp_path):
    """Two pools holding an identically named file would double the library."""
    first_dir = tmp_path / "pool_a"
    second_dir = tmp_path / "pool_b"
    first_dir.mkdir()
    second_dir.mkdir()

    read = "@a/1\nAAAA\n+\nIIII\n"
    first = make_manifest(first_dir, "POOLA", {"lib_L001_R1_001.fastq.gz": read})
    second = make_manifest(second_dir, "POOLB", {"lib_L001_R1_001.fastq.gz": read})

    with pytest.raises(ValueError, match="claim mate"):
        mf.collect([first, second])


def test_the_list_is_one_comma_separated_line(tmp_path):
    """--readFilesIn takes exactly this, so a newline between entries breaks it."""
    output = tmp_path / "list.txt"
    mf.write_list(["/a/one.fastq.gz", "/a/two.fastq.gz"], output)
    assert output.read_text() == "/a/one.fastq.gz,/a/two.fastq.gz\n"


STAR_LOG = """\
                                 Started job on |\tAug 06 09:00:00
                             Number of input reads |\t100000
                        Uniquely mapped reads number |\t90000
                             Uniquely mapped reads % |\t90.00%
                                  UNIQUE READS: |
                        Number of splices: Total |\t12345
             Number of splices: Annotated (sjdb) |\t12000
                    Mismatch rate per base, % |\t0.35%
"""


def test_star_log_parsing(tmp_path):
    directory = tmp_path / "pass2" / "d6_A6_r1"
    directory.mkdir(parents=True)
    (directory / "Log.final.out").write_text(STAR_LOG)

    rows = psl.parse_log(directory / "Log.final.out")
    metrics = {r["metric"]: r["value"] for r in rows}

    assert metrics["number_of_input_reads"] == 100000
    assert metrics["uniquely_mapped_reads_percent"] == 90.0
    assert metrics["number_of_splices_total"] == 12345
    assert metrics["number_of_splices_annotated_sjdb"] == 12000
    # Section headers carry no value and must not become metrics.
    assert not any(r["metric"] == "unique_reads" for r in rows)


def test_star_slug_strips_percent():
    assert psl.slug("Uniquely mapped reads %") == "uniquely_mapped_reads_percent"
    assert psl.slug("Number of splices: Annotated (sjdb)") == \
        "number_of_splices_annotated_sjdb"


GENE_GTF = """\
chr1\ttest\tgene\t1000\t2000\t.\t+\t.\tgene_id "G1"; gene_name "SEPTIN2"; gene_type "protein_coding";
chr2\ttest\tgene\t3000\t4000\t.\t-\t.\tgene_id "G2"; gene_name "TMEM14C"; gene_type "protein_coding";
chr3\ttest\tgene\t5000\t6000\t.\t+\t.\tgene_id "G3"; gene_name "BRD9"; gene_type "protein_coding";
"""


def test_gene_list_aliases_resolve(tmp_path):
    """Pre-2020 HGNC names and transcription slips are mapped, not dropped."""
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GENE_GTF)
    by_symbol = rgl.read_gene_records(gtf)

    entries = {
        name: {"symbol": name, "literature": set(), "mutants": set(),
               "cancer_types": set()}
        for name in ("SEPT2", "TMEMC14C", "BRD9", "NOTAGENE")
    }
    resolved, unresolved = rgl.resolve(entries, by_symbol, flank=0)
    resolved_by_symbol = {r["symbol"]: r for r in resolved}

    assert resolved_by_symbol["SEPT2"]["gencode_symbol"] == "SEPTIN2"
    assert resolved_by_symbol["SEPT2"]["renamed"] == "TRUE"
    assert resolved_by_symbol["TMEMC14C"]["gencode_symbol"] == "TMEM14C"
    assert resolved_by_symbol["BRD9"]["renamed"] == "FALSE"
    assert [u["symbol"] for u in unresolved] == ["NOTAGENE"]


def test_gene_list_flank_is_applied(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(GENE_GTF)
    by_symbol = rgl.read_gene_records(gtf)
    entries = {"BRD9": {"symbol": "BRD9", "literature": set(), "mutants": set(),
                        "cancer_types": set()}}
    resolved, _ = rgl.resolve(entries, by_symbol, flank=500)
    # GTF is 1 based inclusive, BED is 0 based half open.
    assert resolved[0]["start"] == 4499
    assert resolved[0]["end"] == 6500


def test_gene_list_merges_duplicate_rows(tmp_path):
    """A gene cited by two groups appears twice in the csv and once in the output."""
    csv_path = tmp_path / "genes.csv"
    csv_path.write_text(
        "Name,Literature,Mutant,Cancer type\n"
        "DLST,\"Choi 2024, Darman 2015\",K700E,\n"
        "DLST,\"Alsafadi 2016\",,UM\n"
    )
    entries = rgl.read_gene_list(csv_path)
    assert set(entries) == {"DLST"}
    assert entries["DLST"]["literature"] == {"Choi 2024", "Darman 2015",
                                             "Alsafadi 2016"}
    assert entries["DLST"]["cancer_types"] == {"UM"}
