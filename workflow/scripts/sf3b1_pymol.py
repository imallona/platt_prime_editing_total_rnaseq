"""A PyMOL script that colours the edits on the two SF3B1 entries.

The report draws 2D projections and cannot render a molecule. This writes the
same colouring as text for PyMOL: HEAT 4-8 edits in purple and the rest of the
edits in gold, as Seiler et al. 2018 drew the two hotspots, the branch point
adenosine in red, the RNA in grey, and each edited residue as spheres with a
label. The cartoon carries the 20 HEAT repeats of sf3b1_heat_repeats.py, each
labelled at its first helix, with H4 to H8 in a purple tint and H9 to H12 in
a gold tint. Residues absent from an entry are skipped with a comment, since
PyMOL would silently select nothing.
"""

import argparse

import pandas as pd

PURPLE = "0x6f42a3"
GOLD = "0xb5700a"
REGION_TINTS = {"HEAT 4-8": "0xd9cbe9", "HEAT 9-12": "0xead6b3"}


def repeat_lines(repeats, chain_apo, chain_bound):
    """Cartoon tints and one label per repeat, on both entries."""
    lines = []
    for row in repeats.itertuples():
        selections = [f"apo and chain {chain_apo} and resi {row.start}-{row.end}",
                      f"bound and chain {chain_bound} and resi {row.start}-{row.end}"]
        tint = REGION_TINTS.get(row.region if isinstance(row.region, str) else "")
        if tint:
            lines += [f"color {tint}, {selection}" for selection in selections]
        lines += [f"label {selection} and resi {row.helix_a_start} and name CA, "
                  f"'H{row.repeat}'" for selection in selections]
    return lines


def script(placement, apo, bound, heat_4_8, chain_apo, chain_bound, rna_bound,
           branch_chain, branch_resnum, repeats=None):
    """The PyMOL commands, one entry per line."""
    lines = [
        f"# SF3B1 edits on the RNA-free core {apo} and the RNA-bound entry {bound}.",
        f"# HEAT {heat_4_8[0]}-{heat_4_8[1]} in purple, other edits in gold.",
        f"fetch {apo}, apo, async=0",
        f"fetch {bound}, bound, async=0",
        "hide everything",
        f"show cartoon, apo and chain {chain_apo}",
        f"show cartoon, bound and chain {chain_bound}",
        "color grey80, apo or bound",
    ]
    if repeats is not None:
        lines += repeat_lines(repeats, chain_apo, chain_bound)
    lines += [
        f"show sticks, bound and chain {'+'.join(rna_bound)}",
        f"color grey50, bound and chain {'+'.join(rna_bound)}",
        f"show spheres, bound and chain {branch_chain} and resi {branch_resnum}",
        f"color red, bound and chain {branch_chain} and resi {branch_resnum}",
        f"label bound and chain {branch_chain} and resi {branch_resnum} and name P, "
        "'branch point A'",
    ]
    for row in placement.itertuples():
        colour = PURPLE if row.heat_4_8 else GOLD
        for entry, chain, modelled in (("apo", chain_apo, row.modelled_apo),
                                       ("bound", chain_bound, row.modelled_bound)):
            if not modelled:
                lines.append(f"# {row.protein_change}: not modelled in {entry}")
                continue
            selection = f"{entry} and chain {chain} and resi {row.position}"
            lines += [f"show spheres, {selection} and name CA",
                      f"color {colour}, {selection}",
                      f"label {selection} and name CA, '{row.protein_change}'"]
    lines += ["set label_size, 18", "set sphere_scale, 1.2",
              "orient bound and chain " + chain_bound, "zoom bound, 5"]
    return "\n".join(lines) + "\n"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--placement", required=True)
    parser.add_argument("--meta", required=True,
                        help="the entry, chain and branch point table sf3b1_structure.py writes")
    parser.add_argument("--heat-4-8", type=int, nargs=2, required=True)
    parser.add_argument("--heat-repeats",
                        help="the repeat table sf3b1_heat_repeats.py writes")
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    placement = pd.read_table(args.placement)
    meta = pd.read_table(args.meta).iloc[0]
    repeats = pd.read_table(args.heat_repeats) if args.heat_repeats else None
    with open(args.output, "w") as handle:
        handle.write(script(placement, meta["apo_entry"], meta["bound_entry"],
                            args.heat_4_8, meta["sf3b1_chain_apo"],
                            meta["sf3b1_chain_bound"],
                            str(meta["rna_chains"]).split(","),
                            meta["branch_chain"], int(meta["branch_resnum"]),
                            repeats))
    print(f"{len(placement)} edits, {int(placement['modelled_bound'].sum())} "
          f"modelled in {meta['bound_entry']}")


if __name__ == "__main__":
    main()
