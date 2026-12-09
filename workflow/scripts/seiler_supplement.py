import argparse
import csv
import re

from xlsx import read_sheet

HEADER_ROW = 2
SF3B1 = "SF3B1"
A3SS_COLUMN = "Alternative 3' Splice Site"
JUNCTION = re.compile(r"^(chr[^:]+):(\d+)-(\d+):([+-])")
CANONICAL = re.compile(r"^(chr[^:]+):(\d+)-(\d+):([+-])$")
COMPARISON = re.compile(r"^(?P<factor>\w+)\s+(?P<group>.+?)\s+vs\.?\s+"
                        r"(?P<reference>\S+)\s+in\s+(?P<cohort>.+?)(?:\s+cells)?$")

MUTATION_COLUMNS = ["patient", "cohort", "position", "amino_acids",
                    "variant_classification", "chrom", "start", "ref", "alt",
                    "single_mutator"]
PAIR_COLUMNS = ["comparison", "factor", "group", "cohort", "gene", "chrom",
                "strand", "donor", "acceptor_canonical", "acceptor_aberrant",
                "shift_nt", "direction", "a3ss_called", "novel"]


def mutations(path, sheet, gene=SF3B1):
    rows = [row for row in read_sheet(path, sheet, HEADER_ROW)
            if row.get("Hugo_Symbol") == gene]
    counts = {}
    for row in rows:
        counts[patient_of(row)] = counts.get(patient_of(row), 0) + 1
    for row in rows:
        patient = patient_of(row)
        yield {"patient": patient,
               "cohort": row["Cohort"],
               "position": row["Protein_position"],
               "amino_acids": row["Amino_acids"],
               "variant_classification": row["Variant_Classification"],
               "chrom": row["Chromosome"],
               "start": row["Start_Position"],
               "ref": row["Reference_Allele"],
               "alt": row["Tumor_Seq_Allele2"],
               "single_mutator": counts[patient] == 1}


def patient_of(row):
    return "-".join(row["Tumor_Sample_Barcode"].split("-")[:3])


def splice_sites(start, end, strand):
    return (start, end) if strand == "+" else (end, start)


def parse_comparison(text):
    match = COMPARISON.match(text.strip())
    if not match:
        return {"factor": text.split(" ")[0], "group": text, "cohort": ""}
    return {"factor": match["factor"], "group": match["group"],
            "cohort": match["cohort"]}


def competing_acceptor(row):
    match = JUNCTION.match(row.get("Aberrant Junction", "").strip())
    if not match:
        return None
    chrom, start, end, strand = match.group(1), int(match.group(2)), \
        int(match.group(3)), match.group(4)
    donor, acceptor = splice_sites(start, end, strand)
    nearest = None
    for candidate in row.get("Canonical Junctions", "").split(","):
        listed = CANONICAL.match(candidate.strip())
        if not listed or listed.group(1) != chrom or listed.group(4) != strand:
            continue
        other = splice_sites(int(listed.group(2)), int(listed.group(3)), strand)
        if other[0] != donor or other[1] == acceptor:
            continue
        if nearest is None or abs(other[1] - acceptor) < abs(nearest - acceptor):
            nearest = other[1]
    if nearest is None:
        return None
    upstream = acceptor < nearest if strand == "+" else acceptor > nearest
    return {"chrom": chrom, "strand": strand, "donor": donor,
            "acceptor_canonical": nearest, "acceptor_aberrant": acceptor,
            "shift_nt": abs(acceptor - nearest),
            "direction": "upstream" if upstream else "downstream"}


def acceptor_pairs(path, sheet):
    kept, missed = [], []
    for row in read_sheet(path, sheet, HEADER_ROW):
        comparison = (row.get("Comparison group") or "").strip()
        if not comparison:
            continue
        pair = competing_acceptor(row)
        flagged = row.get(A3SS_COLUMN) == "1"
        if pair is None:
            if flagged:
                missed.append(row.get("Aberrant Junction", ""))
            continue
        pair.update(parse_comparison(comparison))
        pair.update({"comparison": comparison,
                     "gene": (row.get("Gene Symbols") or "").split(",")[0],
                     "a3ss_called": flagged,
                     "novel": row.get("Junction Novelty") == "1"})
        kept.append(pair)
    if missed:
        raise SystemExit(
            f"{len(missed)} junctions flagged alternative 3 prime have no "
            f"canonical partner sharing their donor, so the strand or the "
            f"coordinates are misread. First: {missed[0]}")
    return kept


def write_bed(path, pairs, gene=SF3B1):
    with open(path, "w") as handle:
        for pair in pairs:
            if pair["factor"] != gene:
                continue
            site = pair["acceptor_aberrant"]
            name = "|".join(str(pair[key]).replace(" ", "_") for key in
                            ("group", "cohort", "gene", "donor",
                             "acceptor_canonical", "acceptor_aberrant",
                             "direction", "a3ss_called"))
            handle.write(f"{pair['chrom']}\t{site - 1}\t{site}\t{name}\t0\t"
                         f"{pair['strand']}\n")


def write(path, rows, columns):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutations-xlsx", required=True)
    parser.add_argument("--junctions-xlsx", required=True)
    parser.add_argument("--mutations-sheet", default="Table_S2")
    parser.add_argument("--junctions-sheet", default="Table_S3")
    parser.add_argument("--gene", default=SF3B1)
    parser.add_argument("--mutations-output", required=True)
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--bed-output", default="")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    calls = list(mutations(args.mutations_xlsx, args.mutations_sheet, args.gene))
    if not calls:
        raise SystemExit(f"no {args.gene} rows in {args.mutations_sheet}")
    pairs = acceptor_pairs(args.junctions_xlsx, args.junctions_sheet)
    if not any(pair["factor"] == args.gene for pair in pairs):
        raise SystemExit(f"no {args.gene} comparison in {args.junctions_sheet}")
    write(args.mutations_output, calls, MUTATION_COLUMNS)
    write(args.pairs_output, pairs, PAIR_COLUMNS)
    if args.bed_output:
        write_bed(args.bed_output, pairs)

    single = {call["patient"] for call in calls if call["single_mutator"]}
    print(f"{len(calls)} {args.gene} calls in "
          f"{len({call['patient'] for call in calls})} patients, "
          f"{len(single)} of them with one call")
    for comparison in sorted({pair["comparison"] for pair in pairs}):
        rows = [p for p in pairs if p["comparison"] == comparison
                and p["a3ss_called"]]
        upstream = sum(p["direction"] == "upstream" for p in rows)
        print(f"  {comparison}: {len(rows)} called acceptor pairs, "
              f"{upstream} upstream")


if __name__ == "__main__":
    main()
