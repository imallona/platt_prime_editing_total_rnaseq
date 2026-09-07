"""SF3B1 mutations and competing acceptor pairs from Seiler et al. 2018.

Seiler M, Peng S, Agrawal AA, et al. Somatic mutational landscape of splicing
factor genes and their functional consequences across 33 cancer types. Cell Rep
23:282-296 (2018). https://doi.org/10.1016/j.celrep.2018.01.088

Table S2 is a mutation catalogue, one row per somatic call, with the tumour type
and the residue. Table S3 is a junction call set over eight comparisons of five
splicing factors, one of them SF3B1 E902K against wild type in bladder carcinoma.
The other four come from the same pipeline and are the background. Coordinates
are GRCh37. ADR 0032.

A pair is two junctions sharing a donor and differing at the acceptor. The
aberrant junction is the one gained in the mutant; where a row names several
canonical junctions, the nearest acceptor among those sharing the donor is the
competitor.

The event class columns cannot pick the pair. A junction is an alternative 3
prime site against one canonical partner and an alternative 5 prime site against
another, so a row carries several flags. Geometry decides the pair, and every row
flagged alternative 3 prime has to yield a donor-sharing partner.

The Start and End columns are not read. One row carries 156000000 in both after a
spreadsheet reformatted them, while its id keeps the real coordinates.
"""

import argparse
import csv
import re

from xlsx import read_sheet

# Both sheets carry a title and a blank row above the header.
HEADER_ROW = 2
SF3B1 = "SF3B1"
A3SS_COLUMN = "Alternative 3' Splice Site"
JUNCTION = re.compile(r"^(chr[^:]+):(\d+)-(\d+):([+-])")
CANONICAL = re.compile(r"^(chr[^:]+):(\d+)-(\d+):([+-])$")
# "SF3B1 E902K mut vs. WT in BLCA", "FUBP1 siRNA vs. NT in U87MG cells".
COMPARISON = re.compile(r"^(?P<factor>\w+)\s+(?P<group>.+?)\s+vs\.?\s+"
                        r"(?P<reference>\S+)\s+in\s+(?P<cohort>.+?)(?:\s+cells)?$")

MUTATION_COLUMNS = ["patient", "cohort", "position", "amino_acids",
                    "variant_classification", "chrom", "start", "ref", "alt",
                    "single_mutator"]
PAIR_COLUMNS = ["comparison", "factor", "group", "cohort", "gene", "chrom",
                "strand", "donor", "acceptor_canonical", "acceptor_aberrant",
                "shift_nt", "direction", "a3ss_called", "novel"]


def mutations(path, sheet, gene=SF3B1):
    """One row per somatic call in `gene`, with a single mutator flag.

    A patient with more than one call cannot have a phenotype attributed to one
    residue. The barcode's first three fields name the patient, not the aliquot.
    """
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
    """Donor and acceptor of one junction. The acceptor is the higher
    coordinate on the plus strand and the lower one on the minus."""
    return (start, end) if strand == "+" else (end, start)


def parse_comparison(text):
    """The factor, the mutation group and the tumour type of a comparison."""
    match = COMPARISON.match(text.strip())
    if not match:
        return {"factor": text.split(" ")[0], "group": text, "cohort": ""}
    return {"factor": match["factor"], "group": match["group"],
            "cohort": match["cohort"]}


def competing_acceptor(row):
    """The aberrant and canonical acceptor of one row, or None where no listed
    canonical junction shares the donor."""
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
    """Every comparison's competing acceptor pairs, one row each."""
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
    """One line per aberrant acceptor of the gene's comparisons, zero based.

    The name carries everything the lifted file has to be joined back on, since
    liftOver keeps only the name column.
    """
    with open(path, "w") as handle:
        for pair in pairs:
            if pair["factor"] != gene:
                continue
            site = pair["acceptor_aberrant"]
            # No spaces: liftOver splits a BED line on whitespace, and the
            # comparison string carries several.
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutations-xlsx", required=True, help="Table S2")
    parser.add_argument("--junctions-xlsx", required=True, help="Table S3")
    parser.add_argument("--mutations-sheet", default="Table_S2")
    parser.add_argument("--junctions-sheet", default="Table_S3")
    parser.add_argument("--gene", default=SF3B1)
    parser.add_argument("--mutations-output", required=True)
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--bed-output", default="",
                        help="the aberrant acceptors, for a liftover")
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
