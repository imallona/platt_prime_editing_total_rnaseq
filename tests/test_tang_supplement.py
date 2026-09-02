"""Tests for tang_supplement.py.

Three things in that workbook are easy to get wrong. Positions are stored as
floats, so 2.41335974E8 has to come back as 241335974. Fig3b is 73895 rows of
which 13 are CLL, the rest a GENCODE background, so the Source column is what
separates the data from the reference distribution. And the acceptor a column
header calls alternative is the far one, not the cryptic one, so the two are
told apart by their distance to the donor instead.
"""

import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import tang_supplement as ts  # noqa: E402

CONTENT_TYPES = """<?xml version="1.0"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="xml" ContentType="application/xml"/>
</Types>"""

WORKBOOK = """<?xml version="1.0"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
<sheets><sheet name="Fig3a" sheetId="1" r:id="rId1"/>
<sheet name="Fig3b" sheetId="2" r:id="rId2"/></sheets></workbook>"""

WORKBOOK_RELS = """<?xml version="1.0"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Target="worksheets/sheet1.xml"/>
<Relationship Id="rId2" Target="worksheets/sheet2.xml"/></Relationships>"""


def sheet_xml(rows):
    """A worksheet where every cell is a shared string index."""
    body = []
    for index, row in enumerate(rows, start=1):
        cells = "".join(f'<c t="s"><v>{value}</v></c>' for value in row)
        body.append(f'<row r="{index}">{cells}</row>')
    return ('<?xml version="1.0"?><worksheet xmlns="http://schemas.'
            'openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
            + "".join(body) + "</sheetData></worksheet>")


def build_workbook(path, strings, fig3a, fig3b):
    shared = ('<?xml version="1.0"?><sst xmlns="http://schemas.openxmlformats.'
              'org/spreadsheetml/2006/main">'
              + "".join(f"<si><t>{s}</t></si>" for s in strings) + "</sst>")
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("[Content_Types].xml", CONTENT_TYPES)
        archive.writestr("xl/workbook.xml", WORKBOOK)
        archive.writestr("xl/_rels/workbook.xml.rels", WORKBOOK_RELS)
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/worksheets/sheet1.xml", sheet_xml(fig3a))
        archive.writestr("xl/worksheets/sheet2.xml", sheet_xml(fig3b))
    return path


# Index into the shared string table, since every cell above is `t="s"`.
STRINGS = [
    "Chromosome", "Intron 5' ", "Intron 3'", "Intron alternative 3'",
    "Short read dPSI", "Long read dPSI", "Median junction coverage",
    "chr19", "1.1447619E7", "1.1447692E7", "1.1447722E7", "17.9", "14.07", "7.0",
    "chr3", "3.9100746E7", "3.9100504E7", "3.6100455E7", "-36.37", "0.0", "3.0",
    "Source", "chrom", "distal_acceptor", "distance", "strand",
    "CLL", "chr2", "2.41335974E8", "-16.0", "0.0",
    "gencode_v24", "chr20", "3.5556972E7", "-88.0",
]
IDX = {value: index for index, value in enumerate(STRINGS)}


def workbook(tmp_path):
    header_a = [IDX[c] for c in ("Chromosome", "Intron 5' ", "Intron 3'",
                                 "Intron alternative 3'", "Short read dPSI",
                                 "Long read dPSI", "Median junction coverage")]
    # 30 nt apart, inside the window.
    near = [IDX[v] for v in ("chr19", "1.1447619E7", "1.1447692E7",
                             "1.1447722E7", "17.9", "14.07", "7.0")]
    # 3 Mb apart, which is the shape of the five outliers in the real sheet.
    far = [IDX[v] for v in ("chr3", "3.9100746E7", "3.9100504E7",
                            "3.6100455E7", "-36.37", "0.0", "3.0")]
    header_b = [IDX[c] for c in ("Source", "chrom", "distal_acceptor",
                                 "distance", "strand")]
    cll = [IDX[v] for v in ("CLL", "chr2", "2.41335974E8", "-16.0", "0.0")]
    background = [IDX[v] for v in ("gencode_v24", "chr20", "3.5556972E7",
                                   "-88.0", "0.0")]
    return build_workbook(tmp_path / "s10.xlsx", STRINGS,
                          [header_a, near, far], [header_b, cll, background])


def test_coordinates_come_back_as_integers():
    assert ts.coordinate("2.41335974E8") == 241335974
    assert ts.coordinate("") is None


def test_acceptor_events_keep_only_the_shift_window(tmp_path):
    events = list(ts.acceptor_events(workbook(tmp_path), "Fig3a", 10, 30))
    assert len(events) == 1
    assert events[0]["chrom"] == "chr19"
    assert events[0]["shift_nt"] == 30


def test_the_acceptors_are_ordered_by_distance_to_the_donor(tmp_path):
    """Both are annotated on 27 of the 35 published pairs, so geometry decides."""
    events = list(ts.acceptor_events(workbook(tmp_path), "Fig3a", 10, 30))
    assert events[0]["acceptor_upstream"] == 11447692
    assert events[0]["acceptor_downstream"] == 11447722
    assert events[0]["strand"] == "+"


def test_a_row_missing_a_cell_does_not_shift_the_later_columns():
    """A worksheet omits empty cells, so values are placed by their reference."""
    assert ts.column_index("A1") == 0
    assert ts.column_index("C7") == 2
    assert ts.column_index("AB12") == 27


def test_the_gencode_background_is_not_read_as_data(tmp_path):
    """Fig3b is mostly the annotated background; only Source CLL is the result."""
    distal = list(ts.distal_acceptors(workbook(tmp_path), "Fig3b"))
    assert len(distal) == 1
    assert distal[0]["distal_acceptor"] == 241335974
    assert distal[0]["distance"] == -16


def test_a_missing_sheet_names_what_is_there(tmp_path):
    with pytest.raises(SystemExit) as raised:
        ts.read_sheet(workbook(tmp_path), "Fig9z")
    assert "Fig3a" in str(raised.value)


def test_main_writes_both_tables(tmp_path):
    source = workbook(tmp_path)
    acceptors = tmp_path / "acceptors.tsv"
    distal = tmp_path / "distal.tsv"
    ts.main(["--xlsx", str(source), "--acceptors", str(acceptors),
             "--distal", str(distal)])
    assert len(acceptors.read_text().splitlines()) == 2
    assert len(distal.read_text().splitlines()) == 2
