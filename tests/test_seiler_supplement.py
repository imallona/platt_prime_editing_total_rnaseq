"""Tests for seiler_supplement.py, on a workbook planted to a known answer.

Four things in that supplement are easy to get wrong. A junction is written as
one string and its Start and End columns disagree with it on one row. The event
class flags describe several canonical partners at once, so they cannot pick the
pair. Direction reverses with the strand. And a patient with two calls in SF3B1
cannot have a phenotype attributed to one residue.
"""

import sys
import zipfile
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(ROOT / "tests"))

import seiler_supplement as ss  # noqa: E402

CONTENT_TYPES = """<?xml version="1.0"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="xml" ContentType="application/xml"/>
</Types>"""

WORKBOOK = """<?xml version="1.0"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
<sheets><sheet name="{name}" sheetId="1" r:id="rId1"/></sheets></workbook>"""

WORKBOOK_RELS = """<?xml version="1.0"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>"""

MUTATION_HEADER = ["Hugo_Symbol", "Variant_Classification", "Variant_Type",
                   "Tumor_Sample_Barcode", "Protein_position", "Amino_acids",
                   "Cohort", "Chromosome", "Start_Position", "End_Position",
                   "Reference_Allele", "Tumor_Seq_Allele2"]
JUNCTION_HEADER = ["Aberrant Junction", "Gene Symbols", "Chromosome", "Start",
                   "End", "Strand", "Junction Novelty",
                   "Alternative 3' Splice Site", "Canonical Junctions",
                   "Comparison group"]


def build(path, sheet, header, rows):
    """A workbook with a title and a blank row above the header, as published."""
    body = [["Table"], [""], header] + rows
    strings, index = [], {}
    for row in body:
        for value in row:
            if value not in index:
                index[value] = len(strings)
                strings.append(value)
    cells = []
    for number, row in enumerate(body, start=1):
        line = "".join(
            f'<c r="{chr(65 + column)}{number}" t="s"><v>{index[value]}</v></c>'
            for column, value in enumerate(row))
        cells.append(f'<row r="{number}">{line}</row>')
    shared = ('<?xml version="1.0"?><sst xmlns="http://schemas.openxmlformats.'
              'org/spreadsheetml/2006/main">'
              + "".join(f"<si><t>{s}</t></si>" for s in strings) + "</sst>")
    worksheet = ('<?xml version="1.0"?><worksheet xmlns="http://schemas.'
                 'openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
                 + "".join(cells) + "</sheetData></worksheet>")
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("[Content_Types].xml", CONTENT_TYPES)
        archive.writestr("xl/workbook.xml", WORKBOOK.format(name=sheet))
        archive.writestr("xl/_rels/workbook.xml.rels", WORKBOOK_RELS)
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/worksheets/sheet1.xml", worksheet)
    return path


def mutation(barcode, position, amino, cohort="BLCA", gene="SF3B1"):
    return [gene, "Missense_Mutation", "SNP", barcode, position, amino, cohort,
            "2", "198267698", "198267698", "C", "T"]


MUTATIONS = [
    mutation("TCGA-AA-1111-01A-01D", "902", "E/K"),
    mutation("TCGA-BB-2222-01A-01D", "700", "K/E", cohort="BRCA"),
    # One patient, two calls, so neither residue is attributable.
    mutation("TCGA-CC-3333-01A-01D", "625", "R/H", cohort="UVM"),
    mutation("TCGA-CC-3333-01A-02D", "1190", "A/E", cohort="UVM"),
    mutation("TCGA-DD-4444-01A-01D", "34", "P/L", gene="U2AF1"),
]

SF3B1_GROUP = "SF3B1 E902K mut vs. WT in BLCA"


def junction(aberrant, canonical, a3ss="1", comparison=SF3B1_GROUP,
             novelty="1", start="0", end="0"):
    return [aberrant, "GENE", aberrant.split(":")[0], start, end,
            aberrant.split(":")[2], novelty, a3ss, canonical, comparison]


# Plus strand: acceptor is the higher coordinate. 1000-2000 against a canonical
# 1000-1900 moves the acceptor 100 nt later, which is downstream.
PLUS_DOWNSTREAM = junction("chr1:1000-2000:+:start", "chr1:1000-1900:+")
# Minus strand: acceptor is the lower coordinate, so a smaller one is later.
MINUS_DOWNSTREAM = junction("chr2:3000-4000:-:end", "chr2:3050-4000:-")
# Two canonical partners sharing the donor; the nearer one sets the shift.
TWO_PARTNERS = junction("chr3:1000-2000:+:start",
                        "chr3:1000-1200:+,chr3:1000-1980:+")
# Shares the acceptor, not the donor, so it is an alternative 5 prime pair.
DONOR_MOVED = junction("chr4:1000-2000:+:end", "chr4:1500-2000:+", a3ss="0")
# The Start and End columns disagree with the id, as one published row does.
MANGLED = junction("chr5:1000-2000:+:start", "chr5:1000-1900:+",
                   start="156000000", end="156000000")
BACKGROUND = junction("chr6:1000-2000:+:start", "chr6:1000-1900:+",
                      comparison="U2AF1 hotspot mut vs. WT in LUAD")


def workbooks(tmp_path, junctions=None):
    mutations = build(tmp_path / "s2.xlsx", "Table_S2", MUTATION_HEADER, MUTATIONS)
    rows = junctions if junctions is not None else [
        PLUS_DOWNSTREAM, MINUS_DOWNSTREAM, TWO_PARTNERS, DONOR_MOVED, MANGLED,
        BACKGROUND]
    return mutations, build(tmp_path / "s3.xlsx", "Table_S3", JUNCTION_HEADER, rows)


def test_the_donor_and_acceptor_swap_with_the_strand():
    assert ss.splice_sites(1000, 2000, "+") == (1000, 2000)
    assert ss.splice_sites(1000, 2000, "-") == (2000, 1000)


def test_direction_is_read_along_the_transcript(tmp_path):
    _, junctions = workbooks(tmp_path)
    pairs = {pair["chrom"]: pair for pair in ss.acceptor_pairs(junctions, "Table_S3")}
    assert pairs["chr1"]["direction"] == "downstream"
    assert pairs["chr1"]["shift_nt"] == 100
    assert pairs["chr2"]["direction"] == "downstream"
    assert pairs["chr2"]["shift_nt"] == 50


def test_the_nearest_canonical_partner_sets_the_shift(tmp_path):
    _, junctions = workbooks(tmp_path)
    pairs = {pair["chrom"]: pair for pair in ss.acceptor_pairs(junctions, "Table_S3")}
    assert pairs["chr3"]["acceptor_canonical"] == 1980
    assert pairs["chr3"]["shift_nt"] == 20


def test_a_pair_that_moved_the_donor_is_not_an_acceptor_pair(tmp_path):
    _, junctions = workbooks(tmp_path)
    assert "chr4" not in {pair["chrom"] for pair in ss.acceptor_pairs(junctions, "Table_S3")}


def test_the_coordinates_come_from_the_id_not_the_columns(tmp_path):
    """One published row carries 156000000 in Start and End after a reformat."""
    _, junctions = workbooks(tmp_path)
    pairs = {pair["chrom"]: pair for pair in ss.acceptor_pairs(junctions, "Table_S3")}
    assert pairs["chr5"]["acceptor_aberrant"] == 2000
    assert pairs["chr5"]["shift_nt"] == 100


def test_a_flagged_row_with_no_donor_sharing_partner_is_refused(tmp_path):
    planted = junction("chr9:1000-2000:+:end", "chr9:1500-2000:+", a3ss="1")
    _, junctions = workbooks(tmp_path, junctions=[planted])
    with pytest.raises(SystemExit, match="no canonical partner sharing their donor"):
        ss.acceptor_pairs(junctions, "Table_S3")


def test_the_background_comparisons_are_kept_and_labelled(tmp_path):
    _, junctions = workbooks(tmp_path)
    pairs = ss.acceptor_pairs(junctions, "Table_S3")
    factors = {pair["factor"] for pair in pairs}
    assert factors == {"SF3B1", "U2AF1"}


def test_a_comparison_group_is_split_into_factor_and_tumour_type():
    parsed = ss.parse_comparison(SF3B1_GROUP)
    assert parsed == {"factor": "SF3B1", "group": "E902K mut", "cohort": "BLCA"}
    cells = ss.parse_comparison("FUBP1 siRNA vs. NT in U87MG cells")
    assert cells["factor"] == "FUBP1"
    assert cells["cohort"] == "U87MG"


def test_a_patient_with_two_calls_is_not_a_single_mutator(tmp_path):
    mutations, _ = workbooks(tmp_path)
    calls = list(ss.mutations(mutations, "Table_S2"))
    by_patient = {call["patient"]: call["single_mutator"] for call in calls}
    assert by_patient["TCGA-AA-1111"] is True
    assert by_patient["TCGA-CC-3333"] is False
    assert "TCGA-DD-4444" not in by_patient, "only the named gene is read"


def test_the_barcode_gives_the_patient_not_the_aliquot(tmp_path):
    mutations, _ = workbooks(tmp_path)
    calls = list(ss.mutations(mutations, "Table_S2"))
    assert {call["patient"] for call in calls} == {
        "TCGA-AA-1111", "TCGA-BB-2222", "TCGA-CC-3333"}


def test_main_writes_both_tables(tmp_path):
    mutations, junctions = workbooks(tmp_path)
    calls, pairs = tmp_path / "calls.tsv", tmp_path / "pairs.tsv"
    ss.main(["--mutations-xlsx", str(mutations), "--junctions-xlsx", str(junctions),
             "--mutations-output", str(calls), "--pairs-output", str(pairs)])
    written = pd.read_table(calls)
    assert list(written.columns) == ss.MUTATION_COLUMNS
    assert len(written) == 4
    table = pd.read_table(pairs)
    assert list(table.columns) == ss.PAIR_COLUMNS
    assert set(table["direction"]) <= {"upstream", "downstream"}


def test_a_workbook_without_the_gene_is_refused(tmp_path):
    mutations, junctions = workbooks(tmp_path)
    with pytest.raises(SystemExit, match="no RBM10 rows"):
        ss.main(["--mutations-xlsx", str(mutations),
                 "--junctions-xlsx", str(junctions), "--gene", "RBM10",
                 "--mutations-output", str(tmp_path / "a.tsv"),
                 "--pairs-output", str(tmp_path / "b.tsv")])
