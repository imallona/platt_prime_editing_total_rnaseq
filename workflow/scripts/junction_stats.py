"""Junction QC from STAR SJ.out.tab, including the SF3B1 cryptic signature.

Writes a summary per sample and pool, the same summary per library with the
pools merged, and the candidate junctions themselves. The signature is a novel
junction sharing its donor with an annotated intron and placing its acceptor a
short distance toward that donor. Shift is signed in transcription direction:
negative shortens the intron, which is the SF3B1 direction.

Novelty is decided against the GTF, not against the annotated flag in
SJ.out.tab: the second pass index also holds the junctions pooled from the first
pass, so STAR reports a discovered cryptic junction as annotated.
"""

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

STRAND_SYMBOL = {"0": ".", "1": "+", "2": "-"}
MOTIF_NAME = {
    0: "non_canonical", 1: "GT/AG", 2: "CT/AC", 3: "GC/AG",
    4: "CT/GC", 5: "AT/AC", 6: "GT/AT",
}
ATTRIBUTE_PATTERN = re.compile(r'(\S+) "([^"]*)"')

# Overhang below this is where de novo junction detection becomes unreliable:
# a random k-mer of that length recurs about every 16 kb in the genome.
SHORT_OVERHANG = 12


def annotated_introns(gtf_path):
    """Return donor -> set of acceptors, the intron set, and the gene of each donor.

    Introns are derived from consecutive exons of the same transcript. Donor and
    acceptor are assigned by strand: on the plus strand the donor is the first
    intron base, on the minus strand it is the last.
    """
    exons = defaultdict(list)
    transcript_gene = {}
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "exon":
                continue
            attributes = dict(ATTRIBUTE_PATTERN.findall(fields[8]))
            transcript = attributes.get("transcript_id")
            if transcript is None:
                continue
            exons[transcript].append((int(fields[3]), int(fields[4])))
            transcript_gene[transcript] = (
                fields[0], fields[6], attributes.get("gene_name", ""),
            )

    donors = defaultdict(set)
    introns = set()
    donor_gene = {}
    for transcript, blocks in exons.items():
        if len(blocks) < 2:
            continue
        chrom, strand, gene = transcript_gene[transcript]
        ordered = sorted(blocks)
        # Pairs of consecutive exons, so the second list is one shorter.
        for (_, left_end), (right_start, _) in zip(ordered, ordered[1:], strict=False):
            start, end = left_end + 1, right_start - 1
            if end < start:
                continue
            introns.add((chrom, start, end, strand))
            donor, acceptor = (start, end) if strand == "+" else (end, start)
            donors[(chrom, strand, donor)].add(acceptor)
            donor_gene[(chrom, strand, donor)] = gene
    return donors, introns, donor_gene


def read_sj(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            rows.append({
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "strand": STRAND_SYMBOL.get(fields[3], "."),
                "motif": int(fields[4]),
                "annotated": int(fields[5]),
                # STAR's own flag, kept under its true meaning. At the second
                # pass the index is the GTF plus the pooled first pass
                # junctions, so this is not novelty; flag_annotated overwrites
                # "annotated" with GTF membership and leaves this alone.
                "in_index": bool(int(fields[5])),
                "unique": int(fields[6]),
                "multi": int(fields[7]),
                "overhang": int(fields[8]),
            })
    return rows


def flag_annotated(rows, introns):
    """Decide novelty against the GTF rather than against STAR's own flag.

    The second pass index carries the junctions pooled from the first pass, so
    STAR marks a newly discovered cryptic junction as annotated and it would
    never be counted as novel here. STAR's flag is kept as in_index, which is
    the count of junctions the pooled index supplied.
    """
    for junction in rows:
        junction.setdefault("in_index", bool(junction["annotated"]))
        junction["annotated"] = (junction["chrom"], junction["start"],
                                 junction["end"], junction["strand"]) in introns
    return rows


def acceptor_shift(junction, donors):
    """Return (shift, canonical_acceptor, gene) or None when no donor matches.

    Shift is in transcription direction, so negative means the acceptor moved
    toward the donor and the intron got shorter.
    """
    chrom, strand = junction["chrom"], junction["strand"]
    if strand == "+":
        donor, acceptor = junction["start"], junction["end"]
    elif strand == "-":
        donor, acceptor = junction["end"], junction["start"]
    else:
        return None

    key = (chrom, strand, donor)
    candidates = donors.get(key)
    if not candidates:
        return None

    nearest = min(candidates, key=lambda a: abs(a - acceptor))
    if nearest == acceptor:
        return None
    offset = acceptor - nearest
    shift = offset if strand == "+" else -offset
    return shift, nearest, ""


def merge_pools(rows_by_pool):
    """Sum a library's pools into one set of junctions.

    A topped up library is the same cDNA sequenced twice, so its two pools are
    one measurement. Summing before the read threshold matters: a junction with
    two reads in each pool is real and would be dropped from both if each pool
    were filtered on its own.
    """
    merged = {}
    for rows in rows_by_pool:
        for junction in rows:
            key = (junction["chrom"], junction["start"], junction["end"],
                   junction["strand"])
            seen = merged.get(key)
            if seen is None:
                merged[key] = dict(junction)
            else:
                seen["unique"] += junction["unique"]
                seen["multi"] += junction["multi"]
                seen["overhang"] = max(seen["overhang"], junction["overhang"])
    return list(merged.values())


def summarise(sample, pool, rows, donors, introns, min_reads, shift_window):
    novel = [r for r in rows if not r["annotated"]]
    expressed_novel = [r for r in novel if r["unique"] >= min_reads]
    low, high = shift_window

    alternative_acceptor = 0
    cryptic_upstream = 0
    for junction in expressed_novel:
        result = acceptor_shift(junction, donors)
        if result is None:
            continue
        shift = result[0]
        alternative_acceptor += 1
        if -high <= shift <= -low:
            cryptic_upstream += 1

    total_reads = sum(r["unique"] for r in rows)
    return {
        "sample_id": sample,
        "pool": pool,
        "n_junctions": len(rows),
        "n_annotated": sum(1 for r in rows if r["annotated"]),
        # Junctions the pass two index supplied. The excess over n_annotated is
        # what pooling the first pass added, and the cryptic sites live there.
        # Absent when a caller builds rows itself rather than reading SJ.out.tab.
        "n_in_index": sum(1 for r in rows if r.get("in_index")),
        "n_novel": len(novel),
        "n_novel_expressed": len(expressed_novel),
        "n_noncanonical": sum(1 for r in rows if r["motif"] == 0),
        "n_short_overhang": sum(1 for r in rows if r["overhang"] < SHORT_OVERHANG),
        "n_novel_short_overhang": sum(1 for r in novel
                                      if r["overhang"] < SHORT_OVERHANG),
        "median_overhang": int(pd.Series([r["overhang"] for r in rows]).median())
        if rows else 0,
        "unique_reads_on_junctions": total_reads,
        "unique_reads_on_novel": sum(r["unique"] for r in novel),
        "fraction_reads_novel": (sum(r["unique"] for r in novel) / total_reads)
        if total_reads else 0.0,
        "n_alternative_acceptor": alternative_acceptor,
        "n_cryptic_upstream_acceptor": cryptic_upstream,
        "fraction_novel_cryptic_upstream": (cryptic_upstream / len(expressed_novel))
        if expressed_novel else 0.0,
    }


COMPETING_COLUMNS = [
    "chrom", "donor", "strand", "acceptor_major", "acceptor_minor",
    "offset_nt", "direction", "minor_annotated", "sample_id", "reads_major", "reads_minor",
    "psi_minor",
]


def splice_sites(junction):
    """Donor and acceptor of an intron, in transcription direction."""
    if junction["strand"] == "-":
        return junction["end"], junction["start"]
    return junction["start"], junction["end"]


def competing_acceptors(rows_by_library, min_reads, shift_window):
    """Usage of two acceptors that share a donor, annotated or not.

    The cryptic 3 prime site the SF3B1 literature describes is a shift of usage
    between competing acceptors, and the shifted one is often already in the
    annotation. Counting unannotated junctions misses it entirely: in DYNLL1 the
    acceptor 14 nt upstream of the canonical one carries thousands of reads and
    is annotated. What separates mutant from control is the ratio, so that is
    what this measures.

    Both directions are kept. The HEAT 4-8 mutants shift to an acceptor upstream
    of the major one; the HEAT 9-12 mutants are reported to shift downstream, so
    a table holding only the upstream window cannot show the difference.
    """
    low, high = shift_window
    by_donor = defaultdict(lambda: defaultdict(dict))
    annotated = {}
    for library, rows in rows_by_library.items():
        for junction in rows:
            donor, acceptor = splice_sites(junction)
            key = (junction["chrom"], donor, junction["strand"])
            by_donor[key][acceptor][library] = junction["unique"]
            annotated[(key, acceptor)] = junction["annotated"]

    rows = []
    for key, acceptors in by_donor.items():
        if len(acceptors) < 2:
            continue
        totals = {a: sum(c.values()) for a, c in acceptors.items()}
        major = max(totals, key=totals.get)
        chrom, donor, strand = key
        for minor, counts in acceptors.items():
            if minor == major:
                continue
            # Transcript direction: negative is upstream of the major acceptor,
            # into the intron, which is the K700E shift; positive is downstream,
            # into the exon. Both windows are kept and the sign says which.
            offset = minor - major if strand != "-" else major - minor
            if not (low <= abs(offset) <= high):
                continue
            for library in rows_by_library:
                reads_major = acceptors[major].get(library, 0)
                reads_minor = counts.get(library, 0)
                if reads_major + reads_minor < min_reads:
                    continue
                rows.append({
                    "chrom": chrom, "donor": donor, "strand": strand,
                    "acceptor_major": major, "acceptor_minor": minor,
                    "offset_nt": offset,
                    "direction": "upstream" if offset < 0 else "downstream",
                    "minor_annotated": annotated[(key, minor)],
                    "sample_id": library,
                    "reads_major": reads_major, "reads_minor": reads_minor,
                    "psi_minor": reads_minor / (reads_major + reads_minor),
                })
    frame = pd.DataFrame(rows, columns=COMPETING_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(["chrom", "donor", "acceptor_minor",
                                   "sample_id"])
    return frame


CANDIDATE_COLUMNS = [
    "chrom", "intron_start", "intron_end", "strand", "acceptor_shift",
    "canonical_acceptor", "motif", "n_libraries", "total_unique_reads",
    "libraries",
]


def candidate_table(per_sample_rows, donors, min_reads, shift_window):
    """Collect the upstream-shifted acceptor junctions across all libraries.

    An empty result still carries the header, so a reader downstream gets an
    empty table rather than an unparseable file.
    """
    low, high = shift_window
    collected = defaultdict(lambda: {"samples": {}, "shift": None,
                                     "canonical_acceptor": None, "motif": None})
    for sample, rows in per_sample_rows.items():
        for junction in rows:
            if junction["annotated"] or junction["unique"] < min_reads:
                continue
            result = acceptor_shift(junction, donors)
            if result is None:
                continue
            shift, canonical, _ = result
            if not (-high <= shift <= -low):
                continue
            key = (junction["chrom"], junction["start"], junction["end"],
                   junction["strand"])
            entry = collected[key]
            entry["samples"][sample] = junction["unique"]
            entry["shift"] = shift
            entry["canonical_acceptor"] = canonical
            entry["motif"] = MOTIF_NAME.get(junction["motif"], "unknown")

    rows = []
    for (chrom, start, end, strand), entry in collected.items():
        rows.append({
            "chrom": chrom,
            "intron_start": start,
            "intron_end": end,
            "strand": strand,
            "acceptor_shift": entry["shift"],
            "canonical_acceptor": entry["canonical_acceptor"],
            "motif": entry["motif"],
            "n_libraries": len(entry["samples"]),
            "total_unique_reads": sum(entry["samples"].values()),
            "libraries": ";".join(f"{s}:{c}" for s, c in sorted(entry["samples"].items())),
        })
    frame = pd.DataFrame(rows, columns=CANDIDATE_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(["n_libraries", "total_unique_reads"],
                                  ascending=False)
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sj", nargs="+", required=True,
                        help="SJ.out.tab paths, laid out as "
                             "<sample>/<pool>/SJ.out.tab")
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--summary", required=True,
                        help="one row per sample and pool, which is what the "
                             "read length comparison needs")
    parser.add_argument("--summary-library", required=True,
                        help="one row per library, pools merged first, which is "
                             "what every other reader needs")
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--competing", required=True,
                        help="usage of acceptors sharing a donor, the readout "
                             "that sees an annotated cryptic site")
    parser.add_argument("--min-reads", type=int, default=3)
    parser.add_argument("--shift-min", type=int, default=5)
    parser.add_argument("--shift-max", type=int, default=50,
                        help="the reported SF3B1 window is 10 to 30 nt; a wider "
                             "window is scanned so the observed distribution "
                             "can be inspected rather than assumed")
    args = parser.parse_args()

    donors, introns, _ = annotated_introns(args.gtf)
    print(f"{len(introns)} annotated introns, {len(donors)} distinct donors")

    window = (args.shift_min, args.shift_max)
    # Keyed by sample and pool. Keyed by sample alone, a topped up library's
    # second pool would replace its first and vanish from the candidates.
    rows_by_pool, summaries = {}, []
    for path in args.sj:
        parts = Path(path).resolve().parts
        sample, pool = parts[-3], parts[-2]
        rows = flag_annotated(read_sj(path), introns)
        rows_by_pool[(sample, pool)] = rows
        summaries.append(summarise(sample, pool, rows, donors, introns,
                                   args.min_reads, window))

    per_library_rows = defaultdict(list)
    for (sample, _), rows in rows_by_pool.items():
        per_library_rows[sample].append(rows)
    per_library_rows = {sample: merge_pools(pools)
                        for sample, pools in per_library_rows.items()}

    summary = pd.DataFrame(summaries).sort_values(["sample_id", "pool"])
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.summary, sep="\t", index=False)

    # Distinct junction counts do not add across pools, since a junction seen in
    # both would be counted twice, so the per library summary is recomputed on
    # the merged rows rather than aggregated from the table above.
    pools_by_sample = defaultdict(list)
    for sample, pool in rows_by_pool:
        pools_by_sample[sample].append(pool)
    library_summary = pd.DataFrame([
        summarise(sample, ",".join(sorted(pools_by_sample[sample])), rows,
                  donors, introns, args.min_reads, window)
        for sample, rows in per_library_rows.items()
    ]).rename(columns={"pool": "pools"}).sort_values("sample_id")
    library_summary.to_csv(args.summary_library, sep="\t", index=False)

    candidates = candidate_table(per_library_rows, donors, args.min_reads,
                                 window)
    candidates.to_csv(args.candidates, sep="\t", index=False)

    competing = competing_acceptors(per_library_rows, args.min_reads, window)
    competing.to_csv(args.competing, sep="\t", index=False)

    print(f"{len(summary)} sample-pools summarised, "
          f"{len(per_library_rows)} libraries")
    print(f"{len(candidates)} distinct upstream-shifted acceptor junctions "
          f"in the {args.shift_min} to {args.shift_max} nt window")
    pairs = competing.drop_duplicates(["chrom", "donor", "acceptor_minor"])
    print(f"{len(pairs)} competing acceptor pairs, "
          f"{int((~pairs['minor_annotated'].astype(bool)).sum())} of them novel")


if __name__ == "__main__":
    main()
