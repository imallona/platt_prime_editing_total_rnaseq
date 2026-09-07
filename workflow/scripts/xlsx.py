"""Sheets out of an xlsx file, with no spreadsheet library.

xlsx is a zip of XML and openpyxl is not in the workflow environments. Only
shared strings and inline values are handled, which is all the supplements read
here carry.
"""

import zipfile
import xml.etree.ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RELS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def shared_strings(archive):
    if "xl/sharedStrings.xml" not in archive.namelist():
        return []
    root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
    return ["".join(node.text or "" for node in item.iter(NS + "t"))
            for item in root.iter(NS + "si")]


def sheet_targets(archive):
    """Sheet name to the worksheet part that holds it."""
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    target = {node.get("Id"): node.get("Target") for node in rels}
    return {node.get("name"): "xl/" + target[node.get(RELS + "id")].lstrip("/")
            for node in workbook.iter(NS + "sheet")}


def column_index(reference):
    """Zero-based column of a cell reference such as AB12."""
    index = 0
    for character in reference:
        if not character.isalpha():
            break
        index = index * 26 + ord(character.upper()) - 64
    return index - 1


def rows(archive, part, strings):
    """Cell values per row, shared strings resolved.

    A row omits its empty cells, so values go in by cell reference. Appending
    them would shift every later column left on any row with a gap.
    """
    for row in ET.fromstring(archive.read(part)).iter(NS + "row"):
        values = []
        for cell in row.iter(NS + "c"):
            node = cell.find(NS + "v")
            text = "" if node is None else (node.text or "")
            if cell.get("t") == "s" and text != "":
                text = strings[int(text)]
            reference = cell.get("r")
            position = column_index(reference) if reference else len(values)
            values.extend([""] * (position + 1 - len(values)))
            values[position] = text
        yield values


def read_sheet(path, name, header_row=0):
    """One sheet as a list of dicts, keyed by its header row.

    `header_row` skips the title rows a publisher puts above the header.
    """
    with zipfile.ZipFile(path) as archive:
        strings = shared_strings(archive)
        parts = sheet_targets(archive)
        if name not in parts:
            raise SystemExit(f"{path} has no sheet {name}. It has {sorted(parts)}")
        stream = rows(archive, parts[name], strings)
        for _ in range(header_row):
            next(stream)
        header = [column.strip() for column in next(stream)]
        return [dict(zip(header, values, strict=False)) for values in stream]


def coordinate(text):
    """Excel stores these positions as floats, so 2.41335974E8 is 241335974."""
    return int(float(text)) if text not in ("", None) else None
