"""Read the sheets of Tang and Brooks 2020 Supplementary Data 10.

Tang AD, Soulette CM, van Baren MJ, et al. Full-length transcript
characterization of SF3B1 mutation in chronic lymphocytic leukemia reveals
downregulation of retained introns. Nat Commun 11:1438 (2020).
https://www.nature.com/articles/s41467-020-15171-6

The file is Source Data, one sheet per figure panel, in GRCh38 by way of
GENCODE v24. Two sheets are used here. Fig3a is 38 competing acceptor events
with a short read and a long read dPSI. Fig3b is 73895 rows of which 13 are CLL
and the rest the GENCODE background, so the `Source` column decides which.

The two acceptors are named by geometry, not by the sheet's own headers. Both
acceptors of 27 of the 35 pairs are in GENCODE, so `Intron alternative 3'` is
not the cryptic one and `Intron 3'` is not reliably the annotated one. The
acceptor nearer the donor is written `acceptor_upstream`, which is the SF3B1
direction and the form the published dPSI describes. ADR 0023.

xlsx is a zip of XML and openpyxl is not in the workflow environments, so the
two sheets are read directly. Only shared strings and inline values are handled,
which is all this workbook uses.
"""

import argparse
import csv
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RELS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
CLL = "CLL"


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

    A row omits its empty cells, so values are placed by the cell reference
    rather than appended. Appending shifts every later column left on any row
    with a gap, which this workbook has.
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


def read_sheet(path, name):
    """One sheet as a list of dicts, keyed by its header row."""
    with zipfile.ZipFile(path) as archive:
        strings = shared_strings(archive)
        parts = sheet_targets(archive)
        if name not in parts:
            raise SystemExit(f"{path} has no sheet {name}. It has {sorted(parts)}")
        stream = rows(archive, parts[name], strings)
        header = [column.strip() for column in next(stream)]
        return [dict(zip(header, values, strict=False)) for values in stream]


def coordinate(text):
    """Excel stores these positions as floats, so 2.41335974E8 is 241335974."""
    return int(float(text)) if text not in ("", None) else None


def acceptor_events(path, sheet, min_shift, max_shift):
    """Fig3a as competing acceptor rows, filtered on the shift.

    Five of the 38 shifts run past 2 kb, so the sheet mixes cryptic acceptors
    with other events and the window has to be applied before use.
    """
    for row in read_sheet(path, sheet):
        first = coordinate(row.get("Intron 3'"))
        second = coordinate(row.get("Intron alternative 3'"))
        donor = coordinate(row.get("Intron 5'"))
        if None in (first, second, donor):
            continue
        shift = abs(second - first)
        if not min_shift <= shift <= max_shift:
            continue
        upstream, downstream = sorted((first, second),
                                      key=lambda site: abs(site - donor))
        yield {
            "chrom": row.get("Chromosome", ""),
            "strand": "+" if upstream > donor else "-",
            "donor": donor,
            "acceptor_upstream": upstream,
            "acceptor_downstream": downstream,
            "shift_nt": shift,
            "short_read_dpsi": row.get("Short read dPSI", ""),
            "long_read_dpsi": row.get("Long read dPSI", ""),
            "median_junction_coverage": row.get("Median junction coverage", ""),
        }


def distal_acceptors(path, sheet):
    """The CLL rows of Fig3b, which are 13 of its 73895."""
    for row in read_sheet(path, sheet):
        if row.get("Source") != CLL:
            continue
        position = coordinate(row.get("distal_acceptor"))
        distance = coordinate(row.get("distance"))
        if position is None or distance is None:
            continue
        yield {"chrom": row.get("chrom", ""), "distal_acceptor": position,
               "distance": distance}


def write(path, rows_out, columns):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xlsx", required=True)
    parser.add_argument("--acceptor-sheet", default="Fig3a")
    parser.add_argument("--distal-sheet", default="Fig3b")
    parser.add_argument("--acceptors", required=True)
    parser.add_argument("--distal", required=True)
    parser.add_argument("--min-shift", type=int, default=10)
    parser.add_argument("--max-shift", type=int, default=30)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    events = list(acceptor_events(args.xlsx, args.acceptor_sheet,
                                  args.min_shift, args.max_shift))
    write(args.acceptors, events,
          ["chrom", "strand", "donor", "acceptor_upstream",
           "acceptor_downstream", "shift_nt", "short_read_dpsi",
           "long_read_dpsi", "median_junction_coverage"])

    distal = list(distal_acceptors(args.xlsx, args.distal_sheet))
    write(args.distal, distal, ["chrom", "distal_acceptor", "distance"])
    print(f"{len(events)} acceptor events inside the shift window, "
          f"{len(distal)} CLL distal acceptors")


if __name__ == "__main__":
    main()
