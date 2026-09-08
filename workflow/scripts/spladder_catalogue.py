"""The SplAdder event catalogue as splice site boundaries, for the liftover.

One SplAdder graph quantifies every TCGA cohort OncoSplicing serves, so the
annotation columns of every matrix are read and each event written once. An
EventRegion is three half-open segments in ascending order, start:end with a
0-based start and a 1-based end, which is the rMATS convention. The middle
segment is the alternative part of an exon, a skipped exon or a retained
intron. Mutually exclusive exons are left out. ADR 0035.

Each boundary goes to the BED as the base ending at that coordinate, so the
lifted coordinate is the end of the lifted interval.
"""

import argparse
import csv

import pandas as pd

CLASSES = {"A3": "A3SS", "A5": "A5SS", "ES": "SE", "IR": "RI"}
ANNOTATION = ["SpliceEvent", "GeneSymbol", "ChrStrand", "SpliceType",
              "EventRegion"]
COLUMNS = ["event", "class", "gene", "chrom", "strand", "start_0", "end_0",
           "start_1", "end_1", "start_2", "end_2"]


def segments(region):
    """The three (start, end) pairs of an EventRegion, or None when malformed."""
    out = []
    for piece in str(region).split("-"):
        start, _, end = piece.strip().partition(":")
        if not (start.isdigit() and end.isdigit()):
            return None
        out.append((int(start), int(end)))
    if len(out) != 3 or any(a >= b for a, b in out):
        return None
    if not (out[0][1] <= out[1][0] and out[1][1] <= out[2][0]):
        return None
    return out


def well_formed(klass, parts):
    """The alternative region of an acceptor or donor event touches one
    neighbour, a retained intron both, a skipped exon neither."""
    touches_first = parts[0][1] == parts[1][0]
    touches_last = parts[1][1] == parts[2][0]
    if klass in ("A3SS", "A5SS"):
        return touches_first != touches_last
    if klass == "RI":
        return touches_first and touches_last
    return not touches_first and not touches_last


def annotation(path):
    frame = pd.read_table(path, usecols=ANNOTATION, low_memory=False)
    for column in ANNOTATION:
        frame[column] = frame[column].astype(str).str.strip('"')
    return frame


def catalogue_rows(frames):
    seen = set()
    dropped = 0
    for frame in frames:
        for row in frame.itertuples(index=False):
            klass = CLASSES.get(row.SpliceType)
            if klass is None or row.SpliceEvent in seen:
                continue
            seen.add(row.SpliceEvent)
            parts = segments(row.EventRegion)
            if parts is None or not well_formed(klass, parts):
                dropped += 1
                continue
            chrom, _, strand = [p.strip() for p in row.ChrStrand.partition("|")]
            flat = [c for pair in parts for c in pair]
            yield [row.SpliceEvent, klass, row.GeneSymbol, chrom, strand] + flat
    print(f"{len(seen)} events of the four classes, {dropped} malformed")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psi", nargs="+", required=True,
                        help="the PSI matrices, one per cohort")
    parser.add_argument("--table-output", required=True)
    parser.add_argument("--bed-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rows = list(catalogue_rows(annotation(path) for path in args.psi))
    if not rows:
        raise SystemExit("no event of the four classes in any matrix")
    with open(args.table_output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    with open(args.bed_output, "w") as handle:
        for row in rows:
            event, chrom, strand = row[0], row[3], row[4]
            for index, coordinate in enumerate(row[5:]):
                handle.write(f"{chrom}\t{coordinate - 1}\t{coordinate}"
                             f"\t{event}|{index}\t0\t{strand}\n")
    print(f"{len(rows)} events, {6 * len(rows)} boundaries written")


if __name__ == "__main__":
    main()
