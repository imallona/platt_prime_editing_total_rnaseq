"""Tests for the allele counting at the edit sites.

The coordinate is the thing worth testing. An off-by-one would report the base
next to the edit, which is a plausible looking number rather than an obvious
failure, and it would silently make every editing efficiency wrong.

The reference and the reads are synthetic and tiny, so the expected counts at a
named position are known exactly.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

import allele_fraction as af

pytestmark = pytest.mark.skipif(shutil.which("samtools") is None,
                                reason="samtools is not on PATH")

# 60 bases: 20 T, then A at 1-based 21, C at 22, then G to the end. The A is the
# edit site and the C beside it is what an off-by-one would read instead.
REFERENCE = "T" * 20 + "A" + "C" + "G" * 38
EDIT_POSITION = 21


def write_reference(directory):
    fasta = directory / "ref.fa"
    fasta.write_text(">chrTest\n" + REFERENCE + "\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    return fasta


def write_bam(directory, name, n_alt, n_reads=4):
    """Reads of length 10 starting at 1-based 16, so base 6 is the edit site."""
    header = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrTest\tLN:60"]
    records = []
    for index in range(n_reads):
        base = "G" if index < n_alt else "A"
        records.append(f"read{index}\t0\tchrTest\t16\t255\t10M\t*\t0\t0\t"
                       f"TTTTT{base}CGGG\tIIIIIIIIII")
    sam = "\n".join(header + records) + "\n"

    bam = directory / f"{name}.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam)], input=sam, text=True,
                   check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return bam


def write_tables(directory, position):
    conditions = directory / "conditions.tsv"
    conditions.write_text(
        "condition_id\tconsequence\tchrom\tpos\tstrand\tgenome_ref\tgenome_alt\n"
        f"EDIT\tmissense\tchrTest\t{position}\t-\tA\tG\n")
    samples = directory / "samples.tsv"
    samples.write_text("sample_id\tcondition_id\n"
                       "edited\tEDIT\ncontrol\tCTRL\n")
    return conditions, samples


def run_script(bams, conditions, samples, fasta, output):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "allele_fraction.py"),
         "--bam", *[str(b) for b in bams],
         "--conditions", str(conditions), "--samples", str(samples),
         "--fasta", str(fasta), "--output", str(output)],
        capture_output=True, text=True)


def test_counts_the_edit_position_and_not_its_neighbour(tmp_path):
    fasta = write_reference(tmp_path)
    edited = write_bam(tmp_path, "edited", n_alt=3)
    control = write_bam(tmp_path, "control", n_alt=0)
    conditions, samples = write_tables(tmp_path, EDIT_POSITION)
    output = tmp_path / "out.tsv"

    done = run_script([edited, control], conditions, samples, fasta, output)
    assert done.returncode == 0, done.stderr

    table = pd.read_table(output).set_index("sample_id")
    assert table.loc["edited", "genome_ref"] == "A"
    assert table.loc["edited", "n_ref"] == 1
    assert table.loc["edited", "n_alt"] == 3
    assert table.loc["edited", "alt_fraction"] == pytest.approx(0.75)
    assert table.loc["control", "n_ref"] == 4
    assert table.loc["control", "n_alt"] == 0
    assert bool(table.loc["edited", "own_site"])
    assert not bool(table.loc["control", "own_site"])


def test_a_one_base_shift_is_rejected(tmp_path):
    """The reference at 22 is C, so claiming A there is the off-by-one signal."""
    fasta = write_reference(tmp_path)
    edited = write_bam(tmp_path, "edited", n_alt=3)
    conditions, samples = write_tables(tmp_path, EDIT_POSITION + 1)
    output = tmp_path / "out.tsv"

    done = run_script([edited], conditions, samples, fasta, output)
    assert done.returncode != 0
    assert "off-by-one" in done.stderr
    assert not output.exists()


def test_pileup_bases_resolves_matches_and_skips_indels():
    counts = af.parse_pileup_bases("..,,GgA+2TTa^I.$", "C")
    assert counts["C"] == 5
    assert counts["G"] == 2
    assert counts["A"] == 2
