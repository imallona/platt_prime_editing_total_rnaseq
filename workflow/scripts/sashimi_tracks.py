import argparse
import csv
import os.path as op
import re
import sys

import numpy as np

COORDINATE = re.compile(r"(Start_0base|End|ES|EE)$")

EVENT_COLUMNS = ["contrast", "event", "event_id", "gene", "chrom", "strand",
                 "start", "end", "exons"]
COVERAGE_COLUMNS = ["contrast", "event", "event_id", "sample_id", "side",
                    "bin_start", "bin_end", "signal"]
JUNCTION_COLUMNS = ["contrast", "event", "event_id", "sample_id", "side", "chrom",
                    "junction_start", "junction_end", "reads"]


def miso_reader():
    import rmats2sashimiplot
    miso = op.join(op.dirname(rmats2sashimiplot.__file__), "..", "MISO")
    sys.path.insert(0, op.abspath(miso))
    from misopy.sashimi_plot.plot_utils.plot_gene import readsToWiggle_pysam
    return readsToWiggle_pysam


def read_table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def exon_pairs(record):
    starts, ends = {}, {}
    for column in record:
        match = COORDINATE.search(column)
        if not match:
            continue
        prefix = column[:match.start()]
        if match.group(1) in ("Start_0base", "ES"):
            starts[prefix] = int(record[column])
        else:
            ends[prefix] = int(record[column])
    return sorted((starts[p], ends[p]) for p in starts if p in ends)


def windows(events_path, contrast, klass, flank, keep_ids=None):
    rows = []
    for record in read_table(events_path):
        if keep_ids is not None and int(record["ID"]) not in keep_ids:
            continue
        exons = exon_pairs(record)
        coordinates = [c for pair in exons for c in pair]
        rows.append({
            "contrast": contrast, "event": klass, "event_id": int(record["ID"]),
            "gene": record["geneSymbol"].strip('"'),
            "chrom": record["chr"], "strand": record["strand"],
            "start": max(0, min(coordinates) - flank),
            "end": max(coordinates) + flank,
            "exons": ";".join(f"{a}-{b}" for a, b in exons),
        })
    return rows


def libraries_of(samples, contrast, control_conditions):
    edit = contrast.split("_vs_")[0]
    kept = [s for s in samples if not (s.get("qc_flag") or "").strip()]
    own = [dict(s, side="edit") for s in kept if s["condition_id"] == edit]
    controls = [dict(s, side="control") for s in kept
                if s["condition_id"] in control_conditions]
    return own + controls


def parse_controls(entries):
    controls = {}
    for entry in entries:
        contrast, _, conditions = entry.partition("=")
        controls[contrast] = [c for c in conditions.split(",") if c]
    return controls


def mapped_reads(bam):
    import pysam
    return sum(int(line.split("\t")[2]) for line in pysam.idxstats(bam.filename).splitlines())


def segments(event, bins, exon_flank):
    exons = [tuple(int(v) for v in pair.split("-")) for pair in event["exons"].split(";")]
    fine = []
    for a, b in exons:
        fine.append((max(event["start"], a - exon_flank), min(event["end"], b + exon_flank)))
    fine.sort()
    merged = []
    for a, b in fine:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    pieces = []
    cursor = event["start"]
    for a, b in merged:
        if a > cursor:
            edges = np.linspace(cursor, a, bins + 1).astype(int)
            pieces.extend((int(edges[i]), int(edges[i + 1])) for i in range(bins)
                          if edges[i + 1] > edges[i])
        pieces.extend((x, x + 1) for x in range(a, b))
        cursor = b
    if event["end"] > cursor:
        edges = np.linspace(cursor, event["end"], bins + 1).astype(int)
        pieces.extend((int(edges[i]), int(edges[i + 1])) for i in range(bins)
                      if edges[i + 1] > edges[i])
    return pieces


def track_rows(events, libraries, bam_of, bins, reader, exon_flank):
    import pysam
    coverage, junctions = [], []
    for library in libraries:
        path = bam_of.get(library["sample_id"])
        if path is None:
            print(f"no BAM for {library['sample_id']}", file=sys.stderr)
            continue
        bam = pysam.AlignmentFile(path, "rb")
        per_million = mapped_reads(bam) / 1e6
        for event in events:
            if event["chrom"] not in bam.references:
                continue
            wiggle = np.zeros(event["end"] - event["start"] + 1, dtype="f")
            found = {}
            reader(bam.fetch(event["chrom"], event["start"], event["end"]),
                   event["start"], event["end"], wiggle, found)
            wiggle = 1e3 * wiggle / per_million
            for left, right in segments(event, bins, exon_flank):
                piece = wiggle[left - event["start"]:right - event["start"]]
                coverage.append({
                    "contrast": event["contrast"], "event": event["event"],
                    "event_id": event["event_id"], "sample_id": library["sample_id"],
                    "side": library["side"],
                    "bin_start": left, "bin_end": right,
                    "signal": float(piece.mean()) if len(piece) else 0.0,
                })
            for key, reads in found.items():
                left, right = (int(v) for v in key.split(":"))
                junctions.append({
                    "contrast": event["contrast"], "event": event["event"],
                    "event_id": event["event_id"], "sample_id": library["sample_id"],
                    "side": library["side"], "chrom": event["chrom"],
                    "junction_start": left, "junction_end": right - 1,
                    "reads": int(reads),
                })
        bam.close()
    return coverage, junctions


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--events", nargs="+", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--bams", nargs="*", default=[])
    parser.add_argument("--bins", type=int, required=True)
    parser.add_argument("--controls", nargs="*", default=[])
    parser.add_argument("--exon-flank", type=int, default=100)
    parser.add_argument("--flank", type=int, default=0)
    parser.add_argument("--genes")
    parser.add_argument("--event-ids", nargs="*", type=int)
    parser.add_argument("--events-only", action="store_true")
    parser.add_argument("--events-output")
    parser.add_argument("--coverage-output")
    parser.add_argument("--junctions-output")
    return parser.parse_args(argv)


def write(rows, handle, columns):
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def main(argv=None):
    args = parse_args(argv)
    samples = read_table(args.samples)
    bam_of = {op.basename(b)[:-4]: b for b in args.bams if b.endswith(".bam")}
    reader = None if args.events_only else miso_reader()
    controls = parse_controls(args.controls)
    genes = None
    if args.genes:
        genes = {row["gencode_symbol"].upper() for row in read_table(args.genes)}
    events, coverage, junctions = [], [], []
    for path in args.events:
        contrast = op.basename(op.dirname(path))
        klass = op.basename(path).replace(".txt", "")
        keep = set(args.event_ids) if args.event_ids else None
        table = windows(path, contrast, klass, args.flank, keep)
        if genes is not None:
            table = [row for row in table if row["gene"].upper() in genes]
        if not table:
            continue
        events.extend(table)
        if args.events_only:
            continue
        if contrast not in controls:
            sys.exit(f"no --controls entry for {contrast}")
        found_coverage, found_junctions = track_rows(
            table, libraries_of(samples, contrast, controls[contrast]), bam_of,
            args.bins, reader, args.exon_flank)
        coverage.extend(found_coverage)
        junctions.extend(found_junctions)
    for rows, target, columns in ((events, args.events_output, EVENT_COLUMNS),
                                  (coverage, args.coverage_output, COVERAGE_COLUMNS),
                                  (junctions, args.junctions_output, JUNCTION_COLUMNS)):
        if target is None:
            continue
        with open(target, "w", newline="") as handle:
            write(rows, handle, columns)


if __name__ == "__main__":
    main()
