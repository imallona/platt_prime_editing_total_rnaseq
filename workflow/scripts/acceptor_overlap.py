"""How many acceptors this project shares with a published cohort, against chance.

An acceptor counted as shared is the same base on the same strand in both
datasets, which is a stronger statement than two studies naming the same gene. A
count on its own is not readable: cryptic acceptors are not spread evenly over
the genome, so two lists of 3 prime splice sites share some sites whatever the
biology.

The null shifts every one of this project's acceptors by its own random offset
within its contig and recounts, which keeps the number of sites and their
chromosome distribution and destroys the correspondence with the published site.
One offset per site rather than one for the whole set: a shared offset would
move the sites together and preserve any clustering they share with the cohort.

The empirical p is the share of shifted draws reaching the observed count.

Every cohort is tested against each edit's acceptors on their own and against
the pooled set. Pooling is not a summary over edits here: K700E supplies most of
the acceptors, so the pooled row is close to that one edit.

The shifted null does not answer whether the shared acceptors are more than two
lists of expressed acceptors would share. That needs a set of sites the other
study could have seen, which the CLL isoform models carry and the report tests
there. ADR 0023.

Offsets are drawn from a range wide enough to leave the published acceptor and
small enough to stay in the same part of the genome. A shift is signed, so a
site can move either way.
"""

import argparse

import numpy as np
import pandas as pd

ALL_EDITS = "all edits"


def acceptor_keys(table):
    """Acceptors as contig, strand and base."""
    return set(zip(table["chrom"], table["strand"], table["acceptor"],
                   strict=True))


def matching_acceptors(ours, theirs):
    """Acceptors present in both, keyed on contig, strand and base."""
    return acceptor_keys(ours) & acceptor_keys(theirs)


def shifted_overlap(ours, theirs_keys, offsets, generator):
    """Overlap after moving every acceptor by one random offset per site."""
    drawn = generator.choice(offsets, size=len(ours))
    moved = zip(ours["chrom"], ours["strand"],
                ours["acceptor"].to_numpy() + drawn, strict=True)
    return len(set(moved) & theirs_keys)


def offset_values(minimum, maximum):
    """Signed offsets, excluding the ones that would leave a site in place."""
    positive = np.arange(minimum, maximum + 1)
    return np.concatenate([-positive[::-1], positive])


def overlap_test(ours, theirs, draws, seed, min_shift, max_shift):
    """Observed overlap, the shifted null, and the empirical p."""
    generator = np.random.default_rng(seed)
    theirs_keys = acceptor_keys(theirs)
    ours_keys = acceptor_keys(ours)
    observed = len(ours_keys & theirs_keys)
    offsets = offset_values(min_shift, max_shift)
    null = np.array([shifted_overlap(ours, theirs_keys, offsets, generator)
                     for _ in range(draws)])
    # Add one to both sides so a p of zero is not reported from a finite number
    # of draws.
    p_value = (1 + int((null >= observed).sum())) / (draws + 1)
    return {
        "ours": len(ours),
        "theirs": len(theirs),
        "observed": observed,
        "null_mean": float(null.mean()),
        "null_sd": float(null.std(ddof=1)) if draws > 1 else 0.0,
        "null_max": int(null.max()) if draws else 0,
        "p_empirical": p_value,
        "draws": draws,
    }


def our_acceptors(sites, role="cryptic"):
    """One row per contig, strand and acceptor base this project gains."""
    selected = sites[sites["role"] == role].copy()
    selected["condition_id"] = selected["contrast"].str.replace(r"_vs_.*$", "",
                                                                regex=True)
    return selected[["condition_id", "chrom", "strand",
                     "acceptor"]].drop_duplicates()


def uveal_acceptors(pairs):
    """The upstream acceptor of every competing pair, the SF3B1 direction."""
    upstream = pairs[pairs["minor_upstream"].astype(str).str.lower() == "true"]
    return upstream[["chrom", "strand", "acceptor_minor"]] \
        .rename(columns={"acceptor_minor": "acceptor"}).drop_duplicates()


def cll_acceptors(events):
    """The acceptor nearer the donor of every CLL event.

    The far one is the site the sheet heads `Intron alternative 3'`, and both
    acceptors of 27 of the 35 published pairs are in GENCODE, so that header
    does not mark the cryptic form. Geometry does: the near acceptor is the one
    that matches an acceptor this project gains.
    """
    return events[["chrom", "strand", "acceptor_upstream"]] \
        .rename(columns={"acceptor_upstream": "acceptor"}).drop_duplicates()


def isoform_acceptors(table):
    """Every 3 prime splice site the CLL long reads detected."""
    return table[["chrom", "strand", "acceptor"]].drop_duplicates()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", required=True)
    parser.add_argument("--uveal-pairs", required=True)
    parser.add_argument("--cll-events", required=True)
    parser.add_argument("--cll-isoform-acceptors", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260826)
    # Far enough to leave the published site, near enough to stay in the same
    # neighbourhood of the genome.
    parser.add_argument("--min-shift", type=int, default=200)
    parser.add_argument("--max-shift", type=int, default=20000)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    ours = our_acceptors(pd.read_table(args.sites))
    cohorts = {
        "uveal melanoma": uveal_acceptors(pd.read_table(args.uveal_pairs)),
        "CLL events": cll_acceptors(pd.read_table(args.cll_events)),
        "CLL transcriptome": isoform_acceptors(
            pd.read_table(args.cll_isoform_acceptors)),
    }

    columns = ["chrom", "strand", "acceptor"]
    # One edit supplies most of the pooled acceptors, so a pooled count is
    # close to that edit's count rather than a summary over edits. ADR 0023.
    subsets = [(ALL_EDITS, ours[columns].drop_duplicates())]
    subsets += [(edit, group[columns].drop_duplicates())
                for edit, group in ours.groupby("condition_id", sort=True)]

    rows = []
    for cohort, theirs in cohorts.items():
        for edit, mine in subsets:
            result = overlap_test(mine, theirs, args.draws, args.seed,
                                  args.min_shift, args.max_shift)
            rows.append({"cohort": cohort, "condition_id": edit, **result})
    table = pd.DataFrame(rows)
    table.to_csv(args.output, sep="\t", index=False)
    for _, row in table[table["condition_id"] == ALL_EDITS].iterrows():
        print(f"{row['cohort']}: {row['observed']} shared, null "
              f"{row['null_mean']:.2f} (sd {row['null_sd']:.2f}), "
              f"p {row['p_empirical']:.4f}")


if __name__ == "__main__":
    main()
