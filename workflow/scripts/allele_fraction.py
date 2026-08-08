"""Count reference and edited alleles at every edit site, in every library.

The editing efficiency in the metadata was measured on gDNA by the lab. This
measures the same thing on the RNA, which is not the same quantity: allele
specific expression and nonsense mediated decay both move the RNA fraction away
from the DNA one, and that difference is the point of comparing them.

Every library is counted at every edit site, not only at its own. A library
should carry the alternative allele at its own site and the reference everywhere
else; the off diagonal is a sample swap and contamination check.

Coordinates are 1-based throughout. conditions.tsv holds the position from the
HGVS g. notation in the metadata, samtools mpileup -r takes 1-based inclusive
regions, and the pileup reports the position 1-based. The reference base the
pileup reads out of the FASTA is compared against genome_ref for every site, so
an off-by-one in any of those three fails the run instead of quietly shifting
every count by one base.
"""

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

# The pileup base string spells a match to the reference as . or , and a
# mismatch as the base itself, upper case on the forward strand and lower on the
# reverse. Strand does not matter for an allele count, so both fold together.
MATCH_SYMBOLS = ".,"


def parse_pileup_bases(field, reference_base):
    """Count each base in one pileup column, resolving . and , to the reference.

    Insertions and deletions are skipped rather than counted: a prime edit is a
    substitution, and an indel at the site is neither allele.
    """
    counts = {}
    index = 0
    while index < len(field):
        char = field[index]
        if char == "^":
            # Read start, followed by the mapping quality as one character.
            index += 2
            continue
        if char == "$":
            index += 1
            continue
        if char in "+-":
            # Indel, written as +2AG. Skip the sign, the length and the bases.
            digits = ""
            index += 1
            while index < len(field) and field[index].isdigit():
                digits += field[index]
                index += 1
            index += int(digits) if digits else 0
            continue
        if char in MATCH_SYMBOLS:
            counts[reference_base] = counts.get(reference_base, 0) + 1
        elif char.upper() in "ACGTN":
            base = char.upper()
            counts[base] = counts.get(base, 0) + 1
        # * is a deletion placeholder and > < are reference skips, all ignored.
        index += 1
    return counts


def pileup_site(bams, fasta, chrom, pos, min_base_quality, min_mapping_quality):
    """One mpileup call over every BAM at one 1-based position.

    Returns the reference base and one base count dict per BAM, in input order.
    """
    command = [
        "samtools", "mpileup",
        "-f", str(fasta),
        "-r", f"{chrom}:{pos}-{pos}",
        "-q", str(min_mapping_quality),
        "-Q", str(min_base_quality),
        # No BAQ: it downweights bases near indels and would bias an allele
        # count that is only ever read at one position.
        "-B",
        # No depth cap. The default truncates deep sites and would make the
        # fraction depend on coverage.
        "-d", "0",
        # Drop unmapped, secondary, QC failed, duplicate and supplementary.
        "--ff", "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY",
        *[str(b) for b in bams],
    ]
    done = subprocess.run(command, capture_output=True, text=True, check=True)

    if not done.stdout.strip():
        # No BAM has a single read passing the filters here.
        return None, [{} for _ in bams]

    fields = done.stdout.splitlines()[0].split("\t")
    if int(fields[1]) != pos:
        raise SystemExit(
            f"mpileup returned position {fields[1]} for {chrom}:{pos}; "
            f"the region argument and the output disagree")
    reference_base = fields[2].upper()

    counts = []
    for index in range(len(bams)):
        # Three columns per BAM: depth, bases, base qualities.
        base_field = fields[4 + index * 3]
        counts.append(parse_pileup_bases(base_field, reference_base))
    return reference_base, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", nargs="+", required=True,
                        help="one merged BAM per library, named <sample_id>.bam")
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-base-quality", type=int, default=20)
    parser.add_argument("--min-mapping-quality", type=int, default=30,
                        help="STAR gives 255 to a uniquely mapped read and 3 or "
                             "less to a multi-mapped one, so this keeps the "
                             "unique alignments")
    args = parser.parse_args()

    bams = [Path(b) for b in args.bam]
    sample_ids = [b.name[: -len(".bam")] for b in bams]

    conditions = pd.read_table(args.conditions, dtype=str)
    samples = pd.read_table(args.samples, dtype=str)
    condition_of = dict(zip(samples["sample_id"], samples["condition_id"]))

    # The intergenic conditions are cut sites with no intended substitution, so
    # there is no allele to count and no transcript to count it in.
    sites = conditions[(conditions["genome_ref"].fillna("") != "")
                       & (conditions["genome_alt"].fillna("") != "")]
    if sites.empty:
        raise SystemExit("no condition carries both a reference and an "
                         "alternative genomic allele")

    rows, mismatches = [], []
    for site in sites.itertuples():
        pos = int(site.pos)
        reference_base, counts = pileup_site(
            bams, args.fasta, site.chrom, pos,
            args.min_base_quality, args.min_mapping_quality)

        if reference_base is not None and reference_base != site.genome_ref:
            mismatches.append(
                f"{site.condition_id} at {site.chrom}:{pos}: conditions.tsv "
                f"says the reference is {site.genome_ref}, the genome says "
                f"{reference_base}")
            continue

        for sample_id, base_counts in zip(sample_ids, counts):
            n_ref = base_counts.get(site.genome_ref, 0)
            n_alt = base_counts.get(site.genome_alt, 0)
            depth = sum(base_counts.values())
            rows.append({
                "sample_id": sample_id,
                "sample_condition": condition_of.get(sample_id, ""),
                "site_condition": site.condition_id,
                "own_site": condition_of.get(sample_id) == site.condition_id,
                "chrom": site.chrom,
                "pos": pos,
                "genome_ref": site.genome_ref,
                "genome_alt": site.genome_alt,
                "depth": depth,
                "n_ref": n_ref,
                "n_alt": n_alt,
                "n_other": depth - n_ref - n_alt,
                "alt_fraction": n_alt / (n_ref + n_alt) if n_ref + n_alt else None,
            })

    if mismatches:
        raise SystemExit(
            "the recorded reference allele does not match the genome, which is "
            "what an off-by-one in the edit position looks like:\n  "
            + "\n  ".join(mismatches))

    frame = pd.DataFrame(rows)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, sep="\t", index=False)

    own = frame[frame["own_site"]]
    print(f"{len(sites)} edit sites, {len(sample_ids)} libraries, "
          f"{len(frame)} measurements")
    if not own.empty:
        print("alternative allele fraction at each library's own site: "
              f"median {own['alt_fraction'].median():.3f}, "
              f"median depth {own['depth'].median():.0f}")
    off = frame[~frame["own_site"]]
    if not off.empty:
        worst = off.loc[off["alt_fraction"].idxmax()] if off["alt_fraction"].notna().any() else None
        if worst is not None:
            print(f"highest off-site alternative fraction: "
                  f"{worst['alt_fraction']:.3f} for {worst['sample_id']} at "
                  f"{worst['site_condition']}; anything far above zero is a "
                  f"swap or a contamination")


if __name__ == "__main__":
    main()
