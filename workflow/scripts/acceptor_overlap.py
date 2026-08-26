"""How many acceptors this project shares with a published cohort, against chance.

An acceptor counted as shared is the same base in both datasets, which is a
stronger statement than two studies naming the same gene. A count on its own is
not readable: cryptic acceptors are not spread evenly over the genome, so two
lists of 3 prime splice sites share some sites whatever the biology.

The null shifts every one of this project's acceptors by its own random offset
within its contig and recounts, which keeps the number of sites and their
chromosome distribution and destroys the correspondence with the published site.
One offset per site rather than one for the whole set: a shared offset would
move the sites together and preserve any clustering they share with the cohort.

The empirical p is the share of shifted draws reaching the observed count.

Offsets are drawn from a range wide enough to leave the published acceptor and
small enough to stay in the same part of the genome. A shift is signed, so a
site can move either way.
"""

import argparse

import numpy as np
import pandas as pd


def matching_acceptors(ours, theirs):
    """Acceptors present in both, keyed on contig and base."""
    ours_keys = set(zip(ours["chrom"], ours["acceptor"], strict=True))
    theirs_keys = set(zip(theirs["chrom"], theirs["acceptor"], strict=True))
    return ours_keys & theirs_keys


def shifted_overlap(ours, theirs_keys, offsets, generator):
    """Overlap after moving every acceptor by one random offset per site."""
    drawn = generator.choice(offsets, size=len(ours))
    moved = zip(ours["chrom"], ours["acceptor"].to_numpy() + drawn, strict=True)
    return len(set(moved) & theirs_keys)


def offset_values(minimum, maximum):
    """Signed offsets, excluding the ones that would leave a site in place."""
    positive = np.arange(minimum, maximum + 1)
    return np.concatenate([-positive[::-1], positive])


def overlap_test(ours, theirs, draws, seed, min_shift, max_shift):
    """Observed overlap, the shifted null, and the empirical p."""
    generator = np.random.default_rng(seed)
    theirs_keys = set(zip(theirs["chrom"], theirs["acceptor"], strict=True))
    ours_keys = set(zip(ours["chrom"], ours["acceptor"], strict=True))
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
    """One row per contig and acceptor base this project gains."""
    selected = sites[sites["role"] == role].copy()
    selected["condition_id"] = selected["contrast"].str.replace(r"_vs_.*$", "",
                                                                regex=True)
    return selected[["condition_id", "chrom", "acceptor"]].drop_duplicates()


def uveal_acceptors(pairs):
    """The upstream acceptor of every competing pair, the SF3B1 direction."""
    upstream = pairs[pairs["minor_upstream"].astype(str).str.lower() == "true"]
    return upstream[["chrom", "acceptor_minor"]] \
        .rename(columns={"acceptor_minor": "acceptor"}).drop_duplicates()


def cll_acceptors(events):
    """The alternative acceptor of every CLL event."""
    return events[["chrom", "acceptor_alternative"]] \
        .rename(columns={"acceptor_alternative": "acceptor"}).drop_duplicates()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", required=True)
    parser.add_argument("--uveal-pairs", required=True)
    parser.add_argument("--cll-events", required=True)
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
        "CLL": cll_acceptors(pd.read_table(args.cll_events)),
    }

    rows = []
    for cohort, theirs in cohorts.items():
        result = overlap_test(ours[["chrom", "acceptor"]].drop_duplicates(),
                              theirs, args.draws, args.seed, args.min_shift,
                              args.max_shift)
        rows.append({"cohort": cohort, **result})
    table = pd.DataFrame(rows)
    table.to_csv(args.output, sep="\t", index=False)
    for _, row in table.iterrows():
        print(f"{row['cohort']}: {row['observed']} shared, null "
              f"{row['null_mean']:.2f} (sd {row['null_sd']:.2f}), "
              f"p {row['p_empirical']:.4f}")


if __name__ == "__main__":
    main()
