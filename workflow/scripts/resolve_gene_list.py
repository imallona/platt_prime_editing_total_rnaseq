import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

ALIASES = {
    "SEPT2": "SEPTIN2",
    "SEPT6": "SEPTIN6",
    "UQCC": "UQCC1",
    "TMEMC14C": "TMEM14C",
    "PRL31": "RPL31",
    "ZDHCC16": "ZDHHC16",
    "DDH5": "DDX5",
}

ATTRIBUTE_PATTERN = re.compile(r'(\S+) "([^"]*)"')


def parse_attributes(field):
    return dict(ATTRIBUTE_PATTERN.findall(field))


def read_gene_records(gtf_path):
    by_symbol = defaultdict(list)
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "gene":
                continue
            attributes = parse_attributes(fields[8])
            symbol = attributes.get("gene_name")
            if symbol is None:
                continue
            by_symbol[symbol].append({
                "chrom": fields[0],
                "start": int(fields[3]) - 1,
                "end": int(fields[4]),
                "strand": fields[6],
                "gene_id": attributes.get("gene_id", ""),
                "gene_type": attributes.get("gene_type", ""),
                "symbol": symbol,
            })
    return by_symbol


def read_gene_list(path):
    merged = {}
    with open(path, newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            symbol = row["Name"].strip()
            if not symbol:
                continue
            entry = merged.setdefault(symbol, {
                "symbol": symbol,
                "literature": set(),
                "mutants": set(),
                "cancer_types": set(),
            })
            for column, key in (("Literature", "literature"),
                                ("Mutant", "mutants"),
                                ("Cancer type", "cancer_types")):
                for item in (row.get(column) or "").split(","):
                    item = item.strip()
                    if item:
                        entry[key].add(item)
    return merged


def resolve(entries, by_symbol, flank, always_plot=()):
    always_plot = set(always_plot)
    resolved, unresolved = [], []
    for symbol in sorted(entries):
        entry = entries[symbol]
        lookup = ALIASES.get(symbol, symbol)
        records = by_symbol.get(lookup, [])

        if not records:
            unresolved.append({
                "symbol": symbol,
                "looked_up_as": lookup,
                "reason": "no gene with this name in the annotation",
            })
            continue

        for record in records:
            resolved.append({
                "symbol": symbol,
                "gencode_symbol": record["symbol"],
                "gene_id": record["gene_id"],
                "gene_type": record["gene_type"],
                "chrom": record["chrom"],
                "start": max(0, record["start"] - flank),
                "end": record["end"] + flank,
                "strand": record["strand"],
                "n_loci": len(records),
                "renamed": str(lookup != symbol).upper(),
                "always_plot": str(symbol in always_plot).upper(),
                "literature": "; ".join(sorted(entry["literature"])),
                "mutants": "; ".join(sorted(entry["mutants"])),
                "cancer_types": "; ".join(sorted(entry["cancer_types"])),
            })
    return resolved, unresolved


def write_tsv(path, rows, columns):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_bed(path, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(rows, key=lambda r: (r["chrom"], r["start"]))
    with open(path, "w") as handle:
        for row in ordered:
            handle.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t"
                         f"{row['symbol']}\t0\t{row['strand']}\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene-list", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--unresolved", required=True)
    parser.add_argument("--flank", type=int, default=2000)
    parser.add_argument("--always-plot", nargs="*", default=[])
    parser.add_argument("--max-unresolved", type=int, default=5)
    args = parser.parse_args()

    entries = read_gene_list(args.gene_list)
    for symbol in args.always_plot:
        entries.setdefault(symbol, {"symbol": symbol, "literature": set(),
                                    "mutants": set(), "cancer_types": set()})
    by_symbol = read_gene_records(args.gtf)
    resolved, unresolved = resolve(entries, by_symbol, args.flank,
                                   args.always_plot)

    write_tsv(args.table, resolved, [
        "symbol", "gencode_symbol", "gene_id", "gene_type", "chrom", "start",
        "end", "strand", "n_loci", "renamed", "always_plot", "literature",
        "mutants", "cancer_types",
    ])
    write_tsv(args.unresolved, unresolved, ["symbol", "looked_up_as", "reason"])
    write_bed(args.bed, resolved)

    ambiguous = sorted({r["symbol"] for r in resolved if r["n_loci"] > 1})
    print(f"{len(entries)} distinct symbols in the literature list")
    print(f"{len(resolved)} loci resolved, {len(unresolved)} symbols unresolved")
    if ambiguous:
        print(f"symbols matching more than one locus: {', '.join(ambiguous)}")
    if unresolved:
        print("unresolved: " + ", ".join(r["symbol"] for r in unresolved))
    if len(unresolved) > args.max_unresolved:
        raise SystemExit(
            f"{len(unresolved)} symbols unresolved, above the limit of "
            f"{args.max_unresolved}; check that the annotation matches the "
            f"reference in config/config.yaml"
        )


if __name__ == "__main__":
    main()
