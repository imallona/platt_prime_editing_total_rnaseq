import argparse
import csv
from pathlib import Path

from xlsx import coordinate, read_sheet

CLL = "CLL"


def acceptor_events(path, sheet, min_shift, max_shift):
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
    parser = argparse.ArgumentParser()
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
