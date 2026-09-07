"""Tests for xlsx.py, the reader the published supplements are read with.

Three things a worksheet does that a naive reader gets wrong: it omits empty
cells, so values have to be placed by their cell reference; it stores positions
as floats, so 2.41335974E8 is a coordinate; and a publisher puts title rows
above the header.
"""

import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import xlsx  # noqa: E402

CONTENT_TYPES = """<?xml version="1.0"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="xml" ContentType="application/xml"/>
</Types>"""

WORKBOOK = """<?xml version="1.0"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
<sheets><sheet name="Table_S3" sheetId="1" r:id="rId1"/></sheets></workbook>"""

WORKBOOK_RELS = """<?xml version="1.0"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>"""


def sheet_xml(rows):
    """A worksheet whose cells carry their reference, so gaps are addressable.

    A row is a list of (column letter, value) pairs. Values are shared string
    indices.
    """
    body = []
    for index, row in enumerate(rows, start=1):
        cells = "".join(f'<c r="{letter}{index}" t="s"><v>{value}</v></c>'
                        for letter, value in row)
        body.append(f'<row r="{index}">{cells}</row>')
    return ('<?xml version="1.0"?><worksheet xmlns="http://schemas.'
            'openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
            + "".join(body) + "</sheetData></worksheet>")


def build(path, strings, rows):
    shared = ('<?xml version="1.0"?><sst xmlns="http://schemas.openxmlformats.'
              'org/spreadsheetml/2006/main">'
              + "".join(f"<si><t>{s}</t></si>" for s in strings) + "</sst>")
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("[Content_Types].xml", CONTENT_TYPES)
        archive.writestr("xl/workbook.xml", WORKBOOK)
        archive.writestr("xl/_rels/workbook.xml.rels", WORKBOOK_RELS)
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/worksheets/sheet1.xml", sheet_xml(rows))
    return path


# 0 title, 1 gene, 2 chrom, 3 strand, 4 first, 5 second
STRINGS = ["Table S3", "Gene", "Chromosome", "Strand", "AKT1", "chr14"]


def workbook(path, header_row_first=True):
    """A sheet with a title row above the header and a row with a gap in it."""
    title = [("A", 0)]
    header = [("A", 1), ("B", 2), ("C", 3)]
    full = [("A", 4), ("B", 5), ("C", 3)]
    # No B cell: the value in C has to stay in the third column.
    gapped = [("A", 4), ("C", 5)]
    rows = [header, full, gapped] if header_row_first else [title, header, full, gapped]
    return build(path / "book.xlsx", STRINGS, rows)


def test_a_cell_reference_gives_its_column():
    assert xlsx.column_index("A1") == 0
    assert xlsx.column_index("C7") == 2
    assert xlsx.column_index("AB12") == 27


def test_a_row_missing_a_cell_does_not_shift_the_later_columns(tmp_path):
    rows = xlsx.read_sheet(workbook(tmp_path), "Table_S3")
    assert rows[1]["Chromosome"] == "", "the gap has to stay empty"
    assert rows[1]["Strand"] == "chr14", "the later column must not move left"


def test_the_header_row_can_sit_below_a_title(tmp_path):
    path = workbook(tmp_path, header_row_first=False)
    assert list(xlsx.read_sheet(path, "Table_S3", header_row=1)[0]) == [
        "Gene", "Chromosome", "Strand"]


def test_reading_from_the_wrong_row_gives_the_title_as_a_header(tmp_path):
    """The guard against a silently wrong header_row is the caller's, not this
    function's, so the wrong value has to fail visibly downstream."""
    path = workbook(tmp_path, header_row_first=False)
    assert list(xlsx.read_sheet(path, "Table_S3")[0]) == ["Table S3"]


def test_a_missing_sheet_names_what_is_there(tmp_path):
    with pytest.raises(SystemExit) as raised:
        xlsx.read_sheet(workbook(tmp_path), "Table_S9")
    assert "Table_S3" in str(raised.value)


def test_a_float_position_reads_as_an_integer():
    assert xlsx.coordinate("2.41335974E8") == 241335974
    assert xlsx.coordinate("41973811") == 41973811
    assert xlsx.coordinate("") is None
    assert xlsx.coordinate(None) is None
