"""Pool the first pass SJ.out.tab files and write the junctions for the second pass.

Filtering the pooled set rather than each library's own is the point: see the
alignment section of docs/plan.md. A junction must reach a total unique read
count and appear in more than one library, which drops singletons without
dropping a condition specific junction, since every condition has three
replicates.

SJ.out.tab columns are chromosome, first intron base, last intron base, strand
(0 undefined, 1 plus, 2 minus), intron motif (0 non-canonical), annotated flag,
uniquely mapped reads, multi-mapping reads, maximum spliced overhang.
"""

import argparse
from collections import defaultdict
from pathlib import Path

STRAND_SYMBOL = {"0": ".", "1": "+", "2": "-"}


def read_junctions(path):
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            yield {
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "strand": fields[3],
                "motif": int(fields[4]),
                "annotated": int(fields[5]),
                "unique": int(fields[6]),
                "overhang": int(fields[8]),
            }


def pool(paths, drop_chrm, drop_noncanonical):
    """Return key -> pooled counts, and the per-file counts for the summary."""
    pooled = defaultdict(lambda: {
        "unique": 0, "n_samples": 0, "annotated": 0, "max_overhang": 0,
    })
    per_file = {}
    for path in paths:
        kept = 0
        for junction in read_junctions(path):
            if drop_chrm and junction["chrom"] in ("chrM", "chrMT", "MT", "M"):
                continue
            if drop_noncanonical and junction["motif"] == 0:
                continue
            key = (junction["chrom"], junction["start"], junction["end"],
                   junction["strand"])
            entry = pooled[key]
            entry["unique"] += junction["unique"]
            entry["n_samples"] += 1
            entry["annotated"] = max(entry["annotated"], junction["annotated"])
            entry["max_overhang"] = max(entry["max_overhang"], junction["overhang"])
            kept += 1
        per_file[path] = kept
    return pooled, per_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sj", nargs="+", required=True,
                        help="SJ.out.tab files from the first pass")
    parser.add_argument("--output", required=True,
                        help="tab file for STAR --sjdbFileChrStartEnd")
    parser.add_argument("--summary", required=True)
    parser.add_argument("--min-unique-reads", type=int, default=3,
                        help="minimum uniquely mapped reads summed over the pool")
    parser.add_argument("--min-samples", type=int, default=2,
                        help="minimum libraries a junction must appear in; "
                             "every condition has three replicates, so a "
                             "condition specific junction still passes at 2")
    parser.add_argument("--keep-annotated", action="store_true",
                        help="annotated junctions are already in the index, so "
                             "they are dropped unless this is set")
    parser.add_argument("--drop-chrm", action="store_true", default=True)
    parser.add_argument("--drop-noncanonical", action="store_true", default=True)
    args = parser.parse_args()

    pooled, per_file = pool(args.sj, args.drop_chrm, args.drop_noncanonical)

    counts = {"pooled": len(pooled), "annotated": 0, "too_few_reads": 0,
              "too_few_samples": 0, "written": 0}
    rows = []
    for (chrom, start, end, strand), entry in pooled.items():
        if entry["annotated"] and not args.keep_annotated:
            counts["annotated"] += 1
            continue
        if entry["unique"] < args.min_unique_reads:
            counts["too_few_reads"] += 1
            continue
        if entry["n_samples"] < args.min_samples:
            counts["too_few_samples"] += 1
            continue
        rows.append((chrom, start, end, STRAND_SYMBOL.get(strand, ".")))
    rows.sort()
    counts["written"] = len(rows)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as handle:
        for row in rows:
            handle.write("\t".join(str(f) for f in row) + "\n")

    # Three columns on every row. The per file counts used to carry an extra
    # field under a two column header, which made the table ragged and unreadable
    # by anything that expects a rectangle.
    with open(args.summary, "w") as handle:
        handle.write("metric\tscope\tvalue\n")
        handle.write(f"n_libraries\tall\t{len(args.sj)}\n")
        for name, value in counts.items():
            handle.write(f"{name}\tall\t{value}\n")
        for path, kept in sorted(per_file.items()):
            handle.write(
                f"junctions_passing_motif_filter\t{path}\t{kept}\n")

    print(f"{counts['pooled']} pooled junctions, {counts['written']} written")
    print(f"dropped: {counts['annotated']} annotated, "
          f"{counts['too_few_reads']} below {args.min_unique_reads} reads, "
          f"{counts['too_few_samples']} in fewer than {args.min_samples} libraries")


if __name__ == "__main__":
    main()
