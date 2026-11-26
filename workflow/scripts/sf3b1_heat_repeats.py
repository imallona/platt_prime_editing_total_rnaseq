"""The 20 HEAT repeats of SF3B1 read off one PDB entry's helices.

Deprecated as the source of the repeats since 2026-11-26: reports and scripts
read the ranges of Cretu et al. 2016, Supplemental Data S1, from
config/sf3b1_heat_repeats_cretu2016.tsv (ADR 0051). This script stays as a
check that the helices of a structure pair into the same repeats.

UniProt annotates 11 HEAT repeats; Cretu et al. 2016 count 20 and place most
cancer residues in H4 to H7; Seiler et al. 2018 describe a second group in H9
to H12. Each repeat is two antiparallel helices, so the helices of the SF3B1
chain are paired along the sequence, anchored at H4, which starts at residue
606 (Cretu et al. 2016; Zhang et al. 2023). Helix fragments the entry splits at a kink are
joined first. Three checks fail the run: 20 repeats, both helices of a repeat
antiparallel, and Seiler's L833, E902 and R957 in H9, H11 and H12.
"""

import argparse

import numpy as np
import pandas as pd

import mmcif

SF3B1 = "Splicing factor 3B subunit 1"
REPEATS = 20
# Zhang et al. 2023 Genes Dev, figure 6: H4 to H7 are residues 606 to 756.
H4_START = 606
# Seiler et al. 2018 Cell Rep, figure 2: residue to HEAT repeat.
ANCHORS = {833: 9, 902: 11, 957: 12}
REGIONS = {"HEAT 4-7": (4, 7), "HEAT 9-12": (9, 12)}
# A fragment shorter than this is a kink and joins its nearest neighbour; a
# longer one joins the previous helix only when the two run the same way.
SHORT = 7
MAX_GAP = 6


def helix_axis(ca, start, end):
    """Sum of the i to i+4 steps, so a bent helix end shifts the axis less than a single endpoint pair would."""
    steps = [ca.loc[i + 4] - ca.loc[i] for i in range(start, end - 3)
             if i in ca.index and i + 4 in ca.index]
    if not steps:
        return None
    axis = np.sum(steps, axis=0)
    return axis / np.linalg.norm(axis)


def cosine(ca, first, second):
    a, b = helix_axis(ca, *first), helix_axis(ca, *second)
    return np.nan if a is None or b is None else float(np.dot(a, b))


def join_fragments(fragments, ca):
    """Kinked helices split by the entry, put back into one helix each."""
    helices = []
    pending = list(fragments)
    while pending:
        start, end = pending.pop(0)
        if helices and start - helices[-1][1] <= MAX_GAP:
            previous = helices[-1]
            short = end - start + 1 < SHORT or previous[1] - previous[0] + 1 < SHORT
            gap_before = start - previous[1]
            gap_after = pending[0][0] - end if pending else MAX_GAP + 1
            if short and gap_after <= MAX_GAP and gap_after < gap_before:
                pending[0] = (start, pending[0][1])
                continue
            if short or cosine(ca, previous, (start, end)) > 0:
                helices[-1] = (previous[0], max(previous[1], end))
                continue
        helices.append((start, end))
    return helices


def pair_repeats(helices, ca, h4_start=H4_START, count=REPEATS):
    """Repeats H1 to H20, paired outward from the helix nearest the H4 anchor."""
    starts = [h[0] for h in helices]
    anchor = int(np.argmin(np.abs(np.array(starts) - h4_start)))
    first = anchor - 2 * 3
    if first < 0 or first + 2 * count > len(helices):
        raise SystemExit(f"{len(helices)} helices around the anchor cannot hold {count} repeats")
    rows = []
    for number in range(1, count + 1):
        a = helices[first + 2 * (number - 1)]
        b = helices[first + 2 * (number - 1) + 1]
        rows.append({"repeat": number, "start": a[0], "end": b[1],
                     "helix_a_start": a[0], "helix_a_end": a[1],
                     "helix_b_start": b[0], "helix_b_end": b[1],
                     "cosine": round(cosine(ca, a, b), 2)})
    table = pd.DataFrame(rows)
    table["region"] = ""
    for name, (low, high) in REGIONS.items():
        table.loc[table["repeat"].between(low, high), "region"] = name
    return table, helices[:first], helices[first + 2 * count:]


def check_repeats(table, anchors=ANCHORS):
    parallel = table[table["cosine"] >= 0]
    if len(parallel):
        raise SystemExit("helices of one repeat are not antiparallel: "
                         + ", ".join(f"H{r.repeat} {r.helix_a_start}-{r.helix_b_end}"
                                     for r in parallel.itertuples()))
    wrong = []
    for residue, expected in anchors.items():
        inside = table[(table["start"] <= residue) & (table["end"] >= residue)]
        found = int(inside["repeat"].iloc[0]) if len(inside) else None
        if found != expected:
            wrong.append(f"residue {residue} in H{found}, expected H{expected}")
    if wrong:
        raise SystemExit("literature anchors disagree: " + "; ".join(wrong))


def sf3b1_chain(path):
    chains = mmcif.chains(path)
    match = chains[chains["description"] == SF3B1]
    if len(match) != 1:
        raise SystemExit(f"{path}: {len(match)} chains described as {SF3B1}")
    return match["chain"].iloc[0]


def repeats_of(path):
    chain = sf3b1_chain(path)
    atoms = mmcif.atoms(path)
    ca = atoms[(atoms["chain"] == chain) & (atoms["atom"] == "CA")]
    ca = ca.drop_duplicates("resnum").set_index("resnum")[["x", "y", "z"]]
    helices = mmcif.helices(path)
    fragments = [(r.start, r.end) for r in helices[helices["chain"] == chain].itertuples()]
    table, before, after = pair_repeats(join_fragments(fragments, ca), ca)
    check_repeats(table)
    return table, before, after


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cif", required=True)
    parser.add_argument("--entry", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table, before, after = repeats_of(args.cif)
    table.insert(0, "entry", args.entry)
    table.to_csv(args.output, sep="\t", index=False)
    print(f"{args.entry}: {len(table)} repeats, {table['start'].min()}-{table['end'].max()}; "
          f"helices left out before H1: {before}, after H{REPEATS}: {after}")


if __name__ == "__main__":
    main()
