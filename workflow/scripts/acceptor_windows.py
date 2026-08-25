"""Join the extracted sequence onto the acceptor windows and check the AG.

Every 3' splice site ends in AG. The window is anchored on the first exonic
base, so the two bases before it should be AG in almost every row, and a low
rate means an off-by-one, a strand error or a truncated window. allele_fraction.py
checks its reference base the same way.
"""

import argparse
from pathlib import Path

import pandas as pd

ACCEPTOR_DINUCLEOTIDE = "AG"


def record_name(header):
    """The BED name out of a bedtools getfasta header.

    -nameOnly writes `name(strand)`. -name writes `name::chrom:start-end(strand)`,
    which is why the coordinate suffix is stripped as well: a parser that only
    removed the strand silently matched nothing and wrote an empty table.
    """
    return header.split("::")[0].split("(")[0]


def read_fasta(path):
    """Sequence per record name, uppercased."""
    sequences = {}
    name = None
    parts = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts).upper()
                name = record_name(line[1:])
                parts = []
            else:
                parts.append(line)
    if name is not None:
        sequences[name] = "".join(parts).upper()
    return sequences


def dinucleotide(sequence, upstream):
    """The two bases immediately before the first exonic base."""
    if len(sequence) < upstream or upstream < 2:
        return ""
    return sequence[upstream - 2:upstream]


def annotate(sites, sequences, upstream, window_length):
    """Sites with their sequence, the acceptor dinucleotide and its verdict."""
    out = sites.copy()
    out["sequence"] = out["name"].map(sequences)
    out = out[out["sequence"].notna()]
    out = out[out["sequence"].str.len() == window_length]
    out["acceptor_dinucleotide"] = out["sequence"].map(
        lambda s: dinucleotide(s, upstream))
    out["acceptor_ag"] = out["acceptor_dinucleotide"] == ACCEPTOR_DINUCLEOTIDE
    return out


def ag_rate(frame, role):
    """Fraction of one role's windows ending in AG. None when the role is empty."""
    subset = frame[frame["role"] == role]
    if subset.empty:
        return None
    return float(subset["acceptor_ag"].mean())


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--upstream", type=int, required=True)
    parser.add_argument("--downstream", type=int, required=True)
    # Cryptic acceptors are annotated 3' splice sites too, so the rate should be
    # near 1. Anything much below it is a coordinate fault, not weak biology.
    parser.add_argument("--min-ag-rate", type=float, default=0.9)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sites = pd.read_table(args.sites)
    window_length = args.upstream + args.downstream
    annotated = annotate(sites, read_fasta(args.fasta), args.upstream,
                         window_length)

    for role in sorted(annotated["role"].unique()):
        rate = ag_rate(annotated, role)
        print(f"{role}: {rate:.3f} AG over "
              f"{(annotated['role'] == role).sum()} windows")

    # An empty result passes every rate check, because there is nothing to
    # check. Compare against the sites that went in instead.
    for role, expected in sites["role"].value_counts().items():
        found = int((annotated["role"] == role).sum())
        if expected and not found:
            raise SystemExit(
                f"none of the {expected} {role} windows got a sequence. The "
                "names in the fasta do not match the names in the bed, which "
                "is what bedtools getfasta -name does: it appends the "
                "coordinates. Use -nameOnly.")

    checked = ("cryptic", "canonical")
    for role in checked:
        rate = ag_rate(annotated, role)
        if rate is not None and rate < args.min_ag_rate:
            raise SystemExit(
                f"{role} windows end in AG only {rate:.1%} of the time, below "
                f"{args.min_ag_rate:.0%}. The window is anchored on the first "
                "exonic base, so this is a coordinate or strand fault rather "
                "than a property of the events.")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
