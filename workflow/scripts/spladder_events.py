"""Splicing events moved by one SF3B1 mutation in one TCGA cohort.

OncoSplicing serves the SplAdder quantification of TCGA as one PSI matrix per
cohort, with an EventRegion per event, so unlike TCGA SpliceSeq these events
carry coordinates. They are GRCh37, so they are lifted before anything is
matched against this project's acceptors or the published cohorts. Zhang Y, et al. OncoSplicing.
Nucleic Acids Res 50:D1340 (2022). ADR 0034.

An EventRegion is three segments in ascending coordinate order. For an
alternative acceptor or donor event the two competing sites are the boundaries
of the middle segment, on either strand, which the script checks: that segment
has to touch one of its neighbours, since the alternative part of the exon is
contiguous with the shared part.

A group is one amino acid change in one cohort, over patients carrying a single
SF3B1 call, as everywhere else in this arm. An event counts as moved when the
mean PSI of the carriers differs from the rest of that cohort by `delta`.
"""

import argparse
import csv
import gzip
import re

import pandas as pd

SITE_CLASSES = {"A3": "A3SS", "A5": "A5SS"}
COLUMNS = ["change", "cohort", "n_carriers", "splice_type", "class", "gene",
           "chrom", "strand", "site_a", "site_b", "delta_psi", "novel"]
SEGMENT = re.compile(r"^(\d+):(\d+)$")


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def competing_sites(region):
    """The two alternative splice sites of an A3 or A5 event.

    None where the middle segment touches neither neighbour, which is not the
    shape this reads.
    """
    segments = []
    for piece in region.split("-"):
        match = SEGMENT.match(piece.strip())
        if not match:
            return None
        segments.append((int(match.group(1)), int(match.group(2))))
    if len(segments) != 3:
        return None
    first, middle, last = segments
    if first[1] != middle[0] and middle[1] != last[0]:
        return None
    return middle


def psi_table(path):
    frame = pd.read_table(path, low_memory=False)
    frame.columns = [c.strip('"') for c in frame.columns]
    for column in ("SpliceEvent", "GeneSymbol", "ChrStrand", "SpliceType",
                   "EventRegion", "SpliceNovel"):
        if column in frame:
            frame[column] = frame[column].astype(str).str.strip('"')
    return frame


def patients_of(columns):
    """Barcode to column, keyed on the first three fields of the barcode."""
    out = {}
    for column in columns:
        if column.startswith("TCGA"):
            out.setdefault("-".join(column.split("-")[:3]), []).append(column)
    return out


def moved_events(frame, carriers, excluded, delta, min_present=3):
    """Events whose carrier mean differs from the rest of the cohort."""
    by_patient = patients_of(frame.columns)
    mutant = [c for p, cols in by_patient.items() if p in carriers for c in cols]
    wild = [c for p, cols in by_patient.items()
            if p not in carriers and p not in excluded for c in cols]
    if not mutant or len(wild) < 10:
        return None, len(mutant)
    values = frame[mutant + wild].apply(pd.to_numeric, errors="coerce")
    present = values[mutant].notna().sum(axis=1)
    readable = (present >= min(len(mutant), max(2, min_present))) \
        & (values[wild].notna().sum(axis=1) >= 10)
    difference = values.loc[readable, mutant].mean(axis=1) \
        - values.loc[readable, wild].mean(axis=1)
    return difference[difference.abs() >= delta], len(mutant)


def rows_for(frame, moved, change, cohort, n_carriers):
    """One row per moved event that resolves to a pair of splice sites."""
    for index, difference in moved.items():
        event = frame.loc[index]
        splice_type = event["SpliceType"]
        name = SITE_CLASSES.get(splice_type)
        if name is None:
            continue
        sites = competing_sites(event["EventRegion"])
        if sites is None:
            continue
        chrom, _, strand = [part.strip() for part in event["ChrStrand"].partition("|")]
        yield {"change": change, "cohort": cohort, "n_carriers": n_carriers,
               "splice_type": splice_type, "class": name,
               "gene": event["GeneSymbol"], "chrom": chrom, "strand": strand,
               "site_a": sites[0], "site_b": sites[1],
               "delta_psi": round(float(difference), 4),
               "novel": event.get("SpliceNovel", "")}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psi", required=True, help="one cohort's PSI matrix")
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--mutations", required=True, help="the SF3B1 calls")
    parser.add_argument("--residues", required=True, help="comma separated")
    parser.add_argument("--delta-psi", type=float, default=0.10)
    parser.add_argument("--min-carriers", type=int, default=1)
    parser.add_argument("--output", required=True)
    parser.add_argument("--bed-output", default="",
                        help="both sites of every event, for the liftover")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    calls = pd.read_table(args.mutations)
    calls = calls[calls["single_mutator"] & (calls["cohort"] == args.cohort)]
    residues = {r.strip() for r in args.residues.split(",")}
    wanted = calls[calls["position"].astype(str).isin(residues)].copy()
    if wanted.empty:
        print(f"{args.cohort}: no carrier of {sorted(residues)}")
        pd.DataFrame(columns=COLUMNS).to_csv(args.output, sep="\t", index=False)
        return
    wanted["change"] = [f"{a.split('/')[0]}{p}{a.split('/')[1]}" if "/" in str(a)
                        else str(a)
                        for a, p in zip(wanted["amino_acids"], wanted["position"],
                                        strict=True)]

    frame = psi_table(args.psi)
    rows = []
    for change, group in wanted.groupby("change"):
        carriers = set(group["patient"])
        excluded = set(calls["patient"]) - carriers
        if len(carriers) < args.min_carriers:
            continue
        moved, n_carriers = moved_events(frame, carriers, excluded, args.delta_psi)
        if moved is None:
            print(f"{change} in {args.cohort}: {n_carriers} carriers with data, "
                  "too few to compare")
            continue
        rows.extend(rows_for(frame, moved, change, args.cohort, n_carriers))
        print(f"{change} in {args.cohort}: {n_carriers} carriers, "
              f"{len(moved)} events moved")
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    if args.bed_output:
        with open(args.bed_output, "w") as handle:
            for row in rows:
                for side in ("a", "b"):
                    site = row[f"site_{side}"]
                    name = "|".join(str(row[key]).replace(" ", "_") for key in
                                    ("change", "cohort", "class", "gene",
                                     "site_a", "site_b", "delta_psi")) + f"|{side}"
                    handle.write(f"{row['chrom']}\t{site - 1}\t{site}\t{name}"
                                 f"\t0\t{row['strand']}\n")
    print(f"{len(rows)} site pairs written")


if __name__ == "__main__":
    main()
