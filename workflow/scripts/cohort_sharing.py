"""Splice sites shared between this project's edits and the published cohorts.

One set of splice sites per edit and per cohort, keyed on contig, strand and
base, then every pair compared. Positions are the only thing four different
pipelines agree on, so a site is the unit rather than a whole event. ADR 0034.

Sets carry an event class, A3SS or A5SS, and pairs are only formed inside a
class: an acceptor and a donor at the same base would be a coincidence, not
sharing. The sources that report acceptors alone are all A3SS; the SplAdder BED
carries its class in the name field.

Three numbers per pair, since none is honest alone. The Jaccard index is shared
over union and is capped by the ratio of the two set sizes, which run from 17 to
25025 here. The overlap coefficient is shared over the smaller set and drops that
cap. The null shifts every site of the smaller set by its own random offset
inside its contig and recounts, which keeps the set sizes and the contig spread
and destroys the correspondence, so a pair is asked whether it shares more than
two lists of those sizes in those places would.

Cryptic acceptors are not spread evenly over the genome, so a shared site is not
surprising on its own. That is what the null is for.

Sources: this project's called acceptors, Alsafadi 2016 uveal melanoma,
Tang 2020 CLL, Seiler 2018 lifted from GRCh37, and the SplAdder events of
OncoSplicing lifted the same way.
"""

import argparse
import csv

import numpy as np
import pandas as pd

PAIR_COLUMNS = ["class", "a", "b", "kind", "n_a", "n_b", "n_shared", "jaccard",
                "size_bound", "overlap_coefficient", "null_mean", "null_q95",
                "p_empirical"]
SET_COLUMNS = ["class", "set", "kind", "chrom", "strand", "acceptor"]
SPLADDER_FIELDS = ["change", "cohort", "class", "gene", "site_a", "site_b",
                   "delta_psi", "side"]
EDITS = "this project"
POOLED = "all edits"
ACCEPTOR_CLASS = "A3SS"
# Every class of a set pooled, so the same sites can be read per modality
# and once together.
JOINT = "joint"


def keyed(frame, chrom="chrom", strand="strand", site="acceptor"):
    return set(zip(frame[chrom], frame[strand], frame[site].astype(int),
                   strict=True))


def our_sets(path, role="cryptic"):
    """One set per edit, from the acceptors called cryptic in that contrast.

    The same table carries the background acceptors every contrast could have
    called, four orders of magnitude more rows, under a role of their own.
    """
    table = pd.read_table(path)
    called = table[table["role"].astype(str) == role]
    if called.empty:
        raise SystemExit(f"no acceptor has role {role} in {path}")
    out = {}
    for contrast, rows in called.groupby("contrast"):
        out[str(contrast).split("_vs_")[0]] = keyed(rows)
    return out


def uveal_set(path):
    table = pd.read_table(path)
    minor = table.rename(columns={"acceptor_minor": "acceptor"})
    return keyed(minor)


def cll_set(path):
    """The acceptor the CLL mutants gain, which is the upstream one."""
    table = pd.read_table(path)
    return keyed(table.rename(columns={"acceptor_upstream": "acceptor"}))


def pancan_set(path):
    """The lifted acceptors, from the BED liftOver wrote."""
    bed = pd.read_table(path, header=None,
                        names=["chrom", "start", "acceptor", "name", "score",
                               "strand"])
    return keyed(bed)


def spladder_sets(path):
    """One set per change, cohort and class, from the lifted SplAdder BED.

    Both competing sites of an event are in the BED, one line each, and both
    join the set. The name field is pipe separated, change first and class
    third; a line that does not carry those three is dropped.
    """
    bed = pd.read_table(path, header=None, comment="#",
                        names=["chrom", "start", "site", "name", "score",
                               "strand"])
    if bed.empty:
        return {}
    fields = bed["name"].astype(str).str.split("|", expand=True)
    if fields.shape[1] < 3:
        raise SystemExit(f"the name field of {path} is not pipe separated")
    fields.columns = SPLADDER_FIELDS[:fields.shape[1]]
    bed = pd.concat([bed, fields[["change", "cohort", "class"]]], axis=1)
    bed = bed.dropna(subset=["change", "cohort", "class"])
    out = {}
    for (change, cohort, klass), rows in bed.groupby(["change", "cohort",
                                                      "class"]):
        out[(f"{change}, {cohort}", klass)] = keyed(rows, site="site")
    return out


def statistics(first, second, draws, rng, contigs):
    """Shared count, both ratios, and the shifted null for one pair."""
    shared = len(first & second)
    union = len(first | second)
    smaller, larger = (first, second) if len(first) <= len(second) else (second, first)
    jaccard = shared / union if union else float("nan")
    bound = min(len(first), len(second)) / union if union else float("nan")
    coefficient = shared / len(smaller) if smaller else float("nan")
    null = shifted_null(smaller, larger, draws, rng, contigs)
    p = (np.sum(null >= shared) + 1) / (draws + 1)
    return {"n_a": len(first), "n_b": len(second), "n_shared": shared,
            "jaccard": jaccard, "size_bound": bound,
            "overlap_coefficient": coefficient, "null_mean": float(null.mean()),
            "null_q95": float(np.quantile(null, 0.95)), "p_empirical": float(p)}


def shifted_null(smaller, larger, draws, rng, contigs):
    """Shared counts when every site of the smaller set moves within its contig.

    Drawn per contig and strand with numpy rather than one site at a time; the
    uveal set alone holds 25025 sites and a Python loop over them is minutes per
    pair.
    """
    by_key = {}
    for chrom, strand, position in smaller:
        by_key.setdefault((chrom, strand), []).append(position)
    targets = {}
    for chrom, strand, position in larger:
        targets.setdefault((chrom, strand), set()).add(position)
    counts = np.zeros(draws, dtype=int)
    for key, positions in by_key.items():
        span = max(contigs.get(key[0], 10 ** 7), 2)
        others = targets.get(key)
        if not others:
            continue
        moved = (np.asarray(positions)[None, :]
                 + rng.integers(1, span, size=(draws, len(positions)))) % span
        wanted = np.fromiter(others, dtype=np.int64)
        counts += np.isin(moved, wanted).sum(axis=1)
    return counts


def contig_spans(by_class):
    """The largest coordinate seen per contig, as the range a shift wraps in."""
    spans = {}
    for sets in by_class.values():
        for members in sets.values():
            for chrom, _strand, position in members:
                spans[chrom] = max(spans.get(chrom, 0), position + 1)
    return spans


def read_sources(args):
    """Every set keyed on name and class, with the kind of each name."""
    sources, kinds = {}, {}
    for name, members in our_sets(args.ours).items():
        sources[(name, ACCEPTOR_CLASS)] = members
        kinds[name] = EDITS
    for name, members in (("UVM (Alsafadi)", uveal_set(args.uveal)),
                          ("CLL (Tang)", cll_set(args.cll)),
                          ("pan-cancer (Seiler)", pancan_set(args.pancan))):
        sources[(name, ACCEPTOR_CLASS)] = members
        kinds[name] = "cohort"
    if args.spladder:
        for (name, klass), members in spladder_sets(args.spladder).items():
            sources[(name, klass)] = members
            kinds[name] = "cohort"
    return sources, kinds


def sets_per_class(sources, kinds, classes, min_sites):
    """The sets of each wanted class that are large enough, plus the pooled edits.

    A class left with fewer than two sets has nothing to compare and is dropped.
    """
    by_class = {}
    for klass in classes:
        pooled_sources = {}
        for (name, name_class), members in sources.items():
            if klass == JOINT or name_class == klass:
                pooled_sources.setdefault(name, set()).update(members)
        members_by_name = {name: members for name, members in pooled_sources.items()
                           if len(members) >= min_sites}
        if len(members_by_name) < 2:
            print(f"{klass}: fewer than two sets of {min_sites} sites or more")
            continue
        ours = [members for name, members in members_by_name.items()
                if kinds[name] == EDITS]
        if ours:
            members_by_name[POOLED] = set().union(*ours)
        by_class[klass] = members_by_name
    return by_class


def pair_kind(first_kind, second_kind):
    if first_kind == second_kind == "cohort":
        return "cohort against cohort"
    if first_kind == second_kind == EDITS:
        return "edit against edit"
    return "edit against cohort"


def class_rows(klass, members_by_name, kinds, draws, rng, spans):
    """One row per pair of sets within a class, the pooled edits aside.

    The pooled set holds every edit site, so a pair of it with one of its own
    members would only measure that member's size.
    """
    names = list(members_by_name)
    for index, first in enumerate(names):
        for second in names[index + 1:]:
            if POOLED in (first, second) and kinds[first] == kinds[second] == EDITS:
                continue
            row = {"class": klass, "a": first, "b": second,
                   "kind": pair_kind(kinds[first], kinds[second])}
            row.update(statistics(members_by_name[first],
                                  members_by_name[second], draws, rng, spans))
            yield row


def write_pairs(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PAIR_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_sets(path, by_class, kinds):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(SET_COLUMNS)
        for klass, members_by_name in by_class.items():
            for name, members in members_by_name.items():
                for chrom, strand, position in sorted(members):
                    writer.writerow([klass, name, kinds[name], chrom, strand,
                                     position])


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ours", required=True)
    parser.add_argument("--uveal", required=True)
    parser.add_argument("--cll", required=True)
    parser.add_argument("--pancan", required=True)
    parser.add_argument("--spladder", default="",
                        help="the lifted SplAdder BED, one line per site")
    parser.add_argument("--classes", default=ACCEPTOR_CLASS,
                        help="comma separated event classes to compare")
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--min-sites", type=int, default=5,
                        help="a set smaller than this is left out of its class")
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--sets-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rng = np.random.default_rng(args.seed)
    classes = [piece.strip() for piece in args.classes.split(",") if piece.strip()]

    sources, kinds = read_sources(args)
    kinds[POOLED] = EDITS
    by_class = sets_per_class(sources, kinds, classes, args.min_sites)
    if not by_class:
        raise SystemExit("no class has two sets with enough sites")

    spans = contig_spans(by_class)
    rows = []
    for klass, members_by_name in by_class.items():
        rows.extend(class_rows(klass, members_by_name, kinds, args.draws, rng,
                               spans))

    write_pairs(args.pairs_output, rows)
    write_sets(args.sets_output, by_class, kinds)

    n_sets = sum(len(members) for members in by_class.values())
    print(f"{n_sets} sets over {len(by_class)} classes, {len(rows)} pairs")
    for row in sorted(rows, key=lambda r: -r["overlap_coefficient"])[:12]:
        print(f"  {row['class']:5s} {row['a']:16s} {row['b']:16s} "
              f"shared {row['n_shared']:5d} of {min(row['n_a'], row['n_b']):5d}  "
              f"overlap {row['overlap_coefficient']:.3f}  p {row['p_empirical']:.4f}")


if __name__ == "__main__":
    main()
