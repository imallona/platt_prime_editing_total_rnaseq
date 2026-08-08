"""Derive config/samples.tsv and config/conditions.tsv from the facility metadata csv.

Two conventions in the source csv are silent traps. The pool columns are named
after openBIS experiment identifiers, and a library TRUE in two of them was
topped up and has fastq in both. The alleles in gDNA_change are written on the
SF3B1 coding strand, which is the genomic minus strand, so genomic alleles are
the complements; the workflow still checks the recorded reference base against
the genome rather than trusting it.
"""

import argparse
import csv
import re
from pathlib import Path

SF3B1 = {
    "chrom": "chr2",
    "strand": "-",
    "gene_id": "ENSG00000115524",
}

# Intergenic controls are named after their chromosome rather than a residue.
INTERGENIC_CHROM = {
    "chr10": "chr10",
    "chr6a": "chr6",
}

# Only the intergenic edits are a baseline. A synonymous edit changes exonic
# sequence in SF3B1 and can hit a splicing enhancer, and P363P differs from the
# intergenic edits by about 1600 events, so treating it as null subtracts real
# biology. Both synonymous conditions are tested like any other edit.
CONTROL_CONSEQUENCES = {"intergenic"}

# Carried into the first pass whatever their group, since the synonymous
# conditions are the comparison that says whether editing the locus alone does
# anything.
PRIORITY_CONSEQUENCES = {"intergenic", "synonymous"}

# First analysis pass, chosen by the lab: the literature hotspot plus three
# variants of unknown effect.
PRIORITY_VARIANTS = {"K700E", "T358A", "L747W", "A1076V"}

COMPLEMENT = str.maketrans("ACGT", "TGCA")

# The metadata csv says detrimental or neutral in the fitness columns. It used
# to say TRUE or FALSE, which read as "fit" to anyone who had not been told that
# TRUE meant a fitness cost. Booleans are rejected rather than translated, so a
# stale copy of the csv fails loudly instead of being silently reinterpreted.
FITNESS_VALUES = ("detrimental", "neutral")


def parse_fitness(value, column, sample):
    text = str(value).strip().lower()
    if text not in FITNESS_VALUES:
        raise ValueError(
            f"{sample}: {column} is {value!r}; expected detrimental or neutral. "
            f"TRUE and FALSE are no longer accepted: TRUE meant detrimental."
        )
    return text

GDNA_PATTERN = re.compile(r"^g(?P<pos>\d+)(?:_(?P<ref>[ACGT])>(?P<alt>[ACGT]))?$")

SAMPLE_COLUMNS = [
    "sample_id",
    "library_name",
    "openbis_sample_permid",
    "condition_id",
    "clone",
    "replicate",
    "consequence",
    "group",
    "priority",
    "pools",
    "read_length",
    "editing_eff",
    "fitness_day9",
    "fitness_day19",
    "pf_clusters",
    "qc_flag",
]

CONDITION_COLUMNS = [
    "condition_id",
    "consequence",
    "group",
    "priority",
    "chrom",
    "pos",
    "strand",
    "coding_ref",
    "coding_alt",
    "genome_ref",
    "genome_alt",
    "protein_change",
    "fitness_day9",
    "fitness_day19",
    "n_replicates",
]


def parse_bool(value):
    return str(value).strip().upper() == "TRUE"


def parse_gdna_change(text, variant):
    """Return (chrom, pos, coding_ref, coding_alt) for one gDNA_change field.

    Intergenic control rows carry a position with no alleles; they are cut sites
    with no intended substitution, so both alleles come back empty.
    """
    match = GDNA_PATTERN.match(text.strip())
    if match is None:
        raise ValueError(f"cannot parse gDNA_change {text!r} for variant {variant}")

    chrom = INTERGENIC_CHROM.get(variant, SF3B1["chrom"])
    return chrom, int(match["pos"]), match["ref"] or "", match["alt"] or ""


def to_genomic(allele, strand):
    if not allele:
        return ""
    return allele.translate(COMPLEMENT) if strand == "-" else allele


def clone_from_short_name(short_name):
    """short_name is day_clone_replicate, for example d6_B5_r3."""
    parts = short_name.split("_")
    if len(parts) != 3:
        raise ValueError(f"unexpected short_name {short_name!r}")
    return parts[1]


def pool_columns(fieldnames):
    return [name for name in fieldnames if name.startswith("/")]


def read_metadata(path):
    # The facility csv carries a UTF-8 BOM.
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def build(rows, fieldnames, pool_read_lengths, low_yield_fraction):
    pools = pool_columns(fieldnames)
    unknown = [p for p in pools if p not in pool_read_lengths]
    if unknown:
        raise ValueError(f"no read length configured for pools {unknown}")

    clusters = [int(r["Total_PF_clusters"]) for r in rows]
    median_clusters = sorted(clusters)[len(clusters) // 2]
    yield_floor = median_clusters * low_yield_fraction

    samples = []
    for row in rows:
        variant = row["variant"]
        consequence = row["consequence"]
        member_pools = [p for p in pools if parse_bool(row[p])]
        if not member_pools:
            raise ValueError(f"{row['sample_name']} belongs to no pool")

        pf = int(row["Total_PF_clusters"])
        samples.append({
            "sample_id": row["short_name"],
            "library_name": row["sample_name"],
            "openbis_sample_permid": row["PermId"],
            "condition_id": variant,
            "clone": clone_from_short_name(row["short_name"]),
            "replicate": row["replicate"],
            "consequence": consequence,
            "group": "control" if consequence in CONTROL_CONSEQUENCES else "edited",
            "priority": str(variant in PRIORITY_VARIANTS
                            or consequence in PRIORITY_CONSEQUENCES).upper(),
            "pools": ",".join(member_pools),
            # A topped up library holds reads of both lengths; record the shorter
            # one, since junction overhang sensitivity is set by the shorter read.
            "read_length": min(pool_read_lengths[p] for p in member_pools),
            "editing_eff": row["editing_eff"],
            "fitness_day9": parse_fitness(row["fitness_day9"], "fitness_day9",
                                          row["sample_name"]),
            "fitness_day19": parse_fitness(row["fitness_day19"], "fitness_day19",
                                           row["sample_name"]),
            "pf_clusters": pf,
            "qc_flag": "low_yield" if pf < yield_floor else "",
        })

    conditions = {}
    for row in rows:
        variant = row["variant"]
        if variant in conditions:
            conditions[variant]["n_replicates"] += 1
            continue

        consequence = row["consequence"]
        chrom, pos, coding_ref, coding_alt = parse_gdna_change(row["gDNA_change"], variant)
        if int(row["start"]) != pos:
            raise ValueError(f"{variant}: start column and gDNA_change disagree")

        # Only SF3B1 edits are read out on a transcribed minus strand; the
        # intergenic controls have no transcript and no intended allele.
        strand = SF3B1["strand"] if consequence != "intergenic" else "."
        conditions[variant] = {
            "condition_id": variant,
            "consequence": consequence,
            "group": "control" if consequence in CONTROL_CONSEQUENCES else "edited",
            "priority": str(variant in PRIORITY_VARIANTS
                            or consequence in PRIORITY_CONSEQUENCES).upper(),
            "chrom": chrom,
            "pos": pos,
            "strand": strand,
            "coding_ref": coding_ref,
            "coding_alt": coding_alt,
            "genome_ref": to_genomic(coding_ref, strand),
            "genome_alt": to_genomic(coding_alt, strand),
            "protein_change": variant if consequence != "intergenic" else "",
            "fitness_day9": parse_fitness(row["fitness_day9"], "fitness_day9",
                                          variant),
            "fitness_day19": parse_fitness(row["fitness_day19"], "fitness_day19",
                                           variant),
            "n_replicates": 1,
        }

    return samples, sorted(conditions.values(), key=lambda c: c["condition_id"])


def write_tsv(path, columns, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--pool-read-length", action="append", default=[],
                        metavar="POOL=LENGTH",
                        help="repeat once per pool, for example "
                             "'/BSSE_PLATT/POOL-1507=125'")
    parser.add_argument("--low-yield-fraction", type=float, default=0.6,
                        help="libraries below this fraction of the median PF "
                             "cluster count are flagged, not dropped")
    args = parser.parse_args()

    pool_read_lengths = {}
    for item in args.pool_read_length:
        pool, _, length = item.partition("=")
        pool_read_lengths[pool] = int(length)

    rows = read_metadata(args.metadata)
    with open(args.metadata, newline="", encoding="utf-8-sig") as handle:
        fieldnames = csv.DictReader(handle).fieldnames

    samples, conditions = build(rows, fieldnames, pool_read_lengths,
                                args.low_yield_fraction)

    seen = set()
    for sample in samples:
        if sample["sample_id"] in seen:
            raise ValueError(f"duplicate sample_id {sample['sample_id']}")
        seen.add(sample["sample_id"])

    write_tsv(args.samples, SAMPLE_COLUMNS, samples)
    write_tsv(args.conditions, CONDITION_COLUMNS, conditions)

    flagged = [s["sample_id"] for s in samples if s["qc_flag"]]
    topped_up = [s["sample_id"] for s in samples if "," in s["pools"]]
    print(f"{len(samples)} libraries, {len(conditions)} conditions")
    print(f"topped up in more than one pool: {len(topped_up)} "
          f"({', '.join(topped_up) or 'none'})")
    print(f"flagged low yield: {', '.join(flagged) or 'none'}")


if __name__ == "__main__":
    main()
