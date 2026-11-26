"""One SF3B1 mutant structure superposed on the wild type: what moved.

Fits one mutant entry onto the wild type on the shared SF3B1 C-alpha atoms, then
writes the displacement of every residue and nucleotide, each SF3B1 residue's and
each edit's distance to the intron and to the polypyrimidine tract in both
entries, and the angle the tract exit turned by. Zhang et al. 2025 solved 9K1R,
9K1W and 9K1Y on one construct. ADR 0031.

The tract is the intron downstream of the branch point that U2 does not pair in
the wild type. The exit angle is taken over the last few tract steps and changes
with that window, so the per-nucleotide displacement is written beside it.

The branch point is searched for in the wild type only. A36 and A38 both lie
within 4 A of K1071 and the search flips between them; PHF5A Y36 stacks on A36
alone.
"""

import argparse

import numpy as np
import pandas as pd

import mmcif
import sf3b1_structure as placement

RESIDUE_COLUMNS = ["mutant_entry", "protein", "position", "resname", "region",
                   "heat_4_7", "ca_shift_A", "intron_wild_A", "intron_mutant_A",
                   "tract_wild_A", "tract_mutant_A"]
NUCLEOTIDE_COLUMNS = ["mutant_entry", "rna", "position", "base", "branch_point",
                      "tract", "shift_A", "b_factor_wild", "b_factor_mutant"]
EDIT_COLUMNS = ["mutant_entry", "condition_id", "protein_change", "position",
                "region", "heat_4_7", "modelled", "ca_shift_A",
                "intron_wild_A", "intron_mutant_A", "nucleotide_wild",
                "nucleotide_mutant", "tract_wild_A", "tract_mutant_A",
                "class_wild", "class_mutant"]


def parse_substitution(text):
    """K700E to (K, 700, E)."""
    wild, rest = text[0], text[1:]
    digits = "".join(c for c in rest if c.isdigit())
    mutant = rest[len(digits):]
    if not digits or len(mutant) != 1:
        raise SystemExit(f"{text} is not a one letter substitution like K700E")
    return wild, int(digits), mutant


def check_numbering_with_substitution(atoms, chain, sequence, label, substitution):
    """UniProt at every modelled position, except the declared one, which has to
    carry the mutant residue."""
    wild, position, mutant = substitution
    ca = atoms[(atoms["chain"] == chain) & (atoms["atom"] == "CA")]
    ca = ca.drop_duplicates("resnum").set_index("resnum")
    if position not in ca.index:
        raise SystemExit(f"{label}: residue {position} is not modelled, so the "
                         f"substitution {wild}{position}{mutant} cannot be checked")
    found = ca.loc[position, "resname"]
    if found != placement.THREE[mutant]:
        raise SystemExit(f"{label}: residue {position} is {found}, not "
                         f"{placement.THREE[mutant]}; this is not the "
                         f"{wild}{position}{mutant} entry")
    others = atoms[~((atoms["chain"] == chain) & (atoms["resnum"] == position))]
    return placement.check_numbering(others, chain, sequence, label) + 1


def shared_ca(wild, wild_chain, mutant, mutant_chain):
    """C-alpha coordinates of the residues modelled in both, paired by number."""
    def table(atoms, chain):
        ca = atoms[(atoms["chain"] == chain) & (atoms["atom"] == "CA")]
        return ca.drop_duplicates("resnum").set_index("resnum")[["x", "y", "z"]]
    a, b = table(wild, wild_chain), table(mutant, mutant_chain)
    positions = a.index.intersection(b.index)
    return positions, a.loc[positions].to_numpy(float), b.loc[positions].to_numpy(float)


def protein_chains(chains):
    return chains[chains["kind"].str.startswith("polypeptide")]


def nucleotide_groups(atoms, chain):
    rna = atoms[atoms["chain"] == chain]
    return {int(number): group for number, group in rna.groupby("resnum")}


def tract_nucleotides(wild, wild_chains, bp_resnum):
    """Intron nucleotides downstream of the branch point that U2 does not pair."""
    intron = nucleotide_groups(wild, placement.chain_of(wild_chains, "pre-mRNA"))
    u2 = wild[wild["chain"] == placement.chain_of(wild_chains, "U2 snRNA")]
    out = []
    for number, group in intron.items():
        if number <= bp_resnum:
            continue
        to_u2 = mmcif.nearest(mmcif.coordinates(group), mmcif.coordinates(u2)).min()
        if to_u2 > placement.NEAR_A:
            out.append(number)
    if not out:
        raise SystemExit("no intron nucleotide downstream of the branch point is "
                         "free of U2; the tract is not modelled")
    return sorted(out)


def distance_to(residue, targets):
    if residue.empty or targets.empty:
        return np.nan
    return float(mmcif.nearest(mmcif.coordinates(residue),
                               mmcif.coordinates(targets)).min())


def nearest_label(residue, groups):
    if residue.empty or not groups:
        return None
    best = min((distance_to(residue, group), number) for number, group in groups.items())
    return f"{groups[best[1]]['resname'].iloc[0].strip()}{best[1]}"


def branch_point_in_mutant(mutant, mutant_chains, bp_resnum):
    """The wild type branch point, required to be an adenine in the mutant's
    pocket too."""
    rna = nucleotide_groups(mutant, placement.chain_of(mutant_chains, "pre-mRNA"))
    if bp_resnum not in rna:
        raise SystemExit(f"nucleotide {bp_resnum} is not modelled in the mutant")
    base = rna[bp_resnum]["resname"].iloc[0].strip()
    if base != "A":
        raise SystemExit(f"nucleotide {bp_resnum} is {base} in the mutant, not the "
                         "wild type branch point adenine; not the same construct")
    placement.check_pocket(mutant, mutant_chains, rna[bp_resnum])


def exit_angle(wild, wild_chains, mutant, mutant_chains, tract, window):
    """Degrees between the two directions of the last `window` tract steps."""
    if len(tract) <= window:
        raise SystemExit(f"the tract has {len(tract)} nucleotides, too few for an "
                         f"exit direction over {window} steps")
    first, last = tract[-window - 1], tract[-1]

    def vector(atoms, chains):
        rna = nucleotide_groups(atoms, placement.chain_of(chains, "pre-mRNA"))
        if first not in rna or last not in rna:
            raise SystemExit(f"tract nucleotides {first} and {last} are not both "
                             "modelled in both entries")
        return (mmcif.coordinates(rna[last]).mean(axis=0)
                - mmcif.coordinates(rna[first]).mean(axis=0))
    a, b = vector(wild, wild_chains), vector(mutant, mutant_chains)
    cosine = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def residue_table(wild, wild_chains, mutant, mutant_chains, sequence, repeats,
                  disordered, heat_4_7, tract, mutant_entry):
    """Every protein residue modelled in both entries: its C-alpha displacement,
    and for SF3B1 its distance to the intron and to the tract in each."""
    intron_wild = wild[wild["chain"] == placement.chain_of(wild_chains, "pre-mRNA")]
    intron_mutant = mutant[mutant["chain"] == placement.chain_of(mutant_chains, "pre-mRNA")]
    tract_wild = intron_wild[intron_wild["resnum"].isin(tract)]
    tract_mutant = intron_mutant[intron_mutant["resnum"].isin(tract)]
    rows = []
    for protein in protein_chains(wild_chains).itertuples():
        wild_chain = protein.chain
        match = mutant_chains[mutant_chains["description"] == protein.description]
        if match.empty:
            continue
        mutant_chain = match["chain"].iloc[0]
        name = next((n for n, d in placement.PARTNERS.items()
                     if protein.description.startswith(d)), protein.description)
        positions, a, b = shared_ca(wild, wild_chain, mutant, mutant_chain)
        shifts = np.linalg.norm(a - b, axis=1)
        for position, shift in zip(positions, shifts, strict=True):
            row = {"mutant_entry": mutant_entry, "protein": name,
                   "position": int(position), "ca_shift_A": float(shift)}
            wild_residue = placement.residue_atoms(wild, wild_chain, position)
            row["resname"] = wild_residue["resname"].iloc[0]
            if name == "SF3B1":
                mutant_residue = placement.residue_atoms(mutant, mutant_chain, position)
                row.update({
                    "region": placement.region_of(position, repeats, disordered),
                    "heat_4_7": heat_4_7[0] <= position <= heat_4_7[1],
                    "intron_wild_A": distance_to(wild_residue, intron_wild),
                    "intron_mutant_A": distance_to(mutant_residue, intron_mutant),
                    "tract_wild_A": distance_to(wild_residue, tract_wild),
                    "tract_mutant_A": distance_to(mutant_residue, tract_mutant)})
            rows.append(row)
    return pd.DataFrame(rows, columns=RESIDUE_COLUMNS)


def nucleotide_table(wild, wild_chains, mutant, mutant_chains, bp_resnum, tract,
                     mutant_entry):
    """Every nucleotide modelled in both entries, by the centroid of its heavy
    atoms."""
    rows = []
    for rna in ("pre-mRNA", "U2 snRNA"):
        a = nucleotide_groups(wild, placement.chain_of(wild_chains, rna))
        b = nucleotide_groups(mutant, placement.chain_of(mutant_chains, rna))
        for number in sorted(set(a) & set(b)):
            shift = np.linalg.norm(mmcif.coordinates(a[number]).mean(axis=0)
                                   - mmcif.coordinates(b[number]).mean(axis=0))
            rows.append({"mutant_entry": mutant_entry, "rna": rna, "position": number,
                         "base": a[number]["resname"].iloc[0].strip(),
                         "branch_point": rna == "pre-mRNA" and number == bp_resnum,
                         "tract": rna == "pre-mRNA" and number in tract,
                         "shift_A": float(shift),
                         "b_factor_wild": float(a[number]["b_factor"].mean()),
                         "b_factor_mutant": float(b[number]["b_factor"].mean())})
    return pd.DataFrame(rows, columns=NUCLEOTIDE_COLUMNS)


def edit_table(edits, residues, wild, wild_chains, mutant, mutant_chains,
               mutant_entry):
    """Each edit against the intron and the tract, wild type and mutant."""
    sf3b1 = residues[residues["protein"] == "SF3B1"].set_index("position")
    intron_wild = nucleotide_groups(wild, placement.chain_of(wild_chains, "pre-mRNA"))
    intron_mutant = nucleotide_groups(mutant, placement.chain_of(mutant_chains, "pre-mRNA"))
    rows = []
    for edit in edits.itertuples():
        row = {"mutant_entry": mutant_entry, "condition_id": edit.condition_id,
               "protein_change": f"{edit.wild_type}{edit.position}{edit.mutant}",
               "position": edit.position, "modelled": edit.position in sf3b1.index}
        if row["modelled"]:
            placed = sf3b1.loc[edit.position]
            wild_residue = placement.residue_atoms(
                wild, placement.chain_of(wild_chains, "SF3B1"), edit.position)
            mutant_residue = placement.residue_atoms(
                mutant, placement.chain_of(mutant_chains, "SF3B1"), edit.position)
            row.update({
                "region": placed["region"], "heat_4_7": placed["heat_4_7"],
                "ca_shift_A": placed["ca_shift_A"],
                "intron_wild_A": placed["intron_wild_A"],
                "intron_mutant_A": placed["intron_mutant_A"],
                "nucleotide_wild": nearest_label(wild_residue, intron_wild),
                "nucleotide_mutant": nearest_label(mutant_residue, intron_mutant),
                "tract_wild_A": placed["tract_wild_A"],
                "tract_mutant_A": placed["tract_mutant_A"],
                "class_wild": placement.classify(placed["intron_wild_A"]),
                "class_mutant": placement.classify(placed["intron_mutant_A"])})
        rows.append(row)
    return pd.DataFrame(rows, columns=EDIT_COLUMNS)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--uniprot", required=True, help="UniProt JSON, O75533")
    parser.add_argument("--wild-type", required=True, help="mmCIF of the wild type entry")
    parser.add_argument("--mutant", required=True, help="mmCIF of the mutant entry")
    parser.add_argument("--wild-type-entry", default="wild")
    parser.add_argument("--mutant-entry", default="mutant")
    parser.add_argument("--substitution", required=True, help="what the mutant carries, K700E")
    parser.add_argument("--rmsd-ceiling", type=float, required=True, help="in angstrom")
    parser.add_argument("--exit-window", type=int, default=3,
                        help="tract steps the exit direction is taken over")
    parser.add_argument("--heat-4-7", type=int, nargs=2, required=True,
                        help="the hotspot window in config, start end")
    parser.add_argument("--heat-repeats",
                        help="HEAT repeat table of Cretu et al. 2016; names the repeat of "
                             "each residue in place of the 11 repeats of UniProt")
    parser.add_argument("--residues-output", required=True)
    parser.add_argument("--nucleotides-output", required=True)
    parser.add_argument("--edits-output", required=True)
    parser.add_argument("--meta-output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sequence, repeats, disordered = placement.uniprot(args.uniprot)
    if args.heat_repeats:
        repeats = placement.heat_repeats(args.heat_repeats)
    edits = placement.parse_edits(pd.read_table(args.conditions, dtype=str))
    placement.check_wild_types(edits, sequence)
    substitution = parse_substitution(args.substitution)
    if sequence[substitution[1] - 1] != substitution[0]:
        raise SystemExit(f"{args.substitution}: UniProt has "
                         f"{sequence[substitution[1] - 1]} at {substitution[1]}")

    wild, wild_chains = mmcif.atoms(args.wild_type), mmcif.chains(args.wild_type)
    mutant, mutant_chains = mmcif.atoms(args.mutant), mmcif.chains(args.mutant)
    wild_sf3b1 = placement.chain_of(wild_chains, "SF3B1")
    mutant_sf3b1 = placement.chain_of(mutant_chains, "SF3B1")
    n_wild = placement.check_numbering(wild, wild_sf3b1, sequence, args.wild_type_entry)
    n_mutant = check_numbering_with_substitution(mutant, mutant_sf3b1, sequence,
                                                 args.mutant_entry, substitution)

    bp_wild, bp_resnum, _ = placement.branch_point(wild, wild_chains)
    placement.check_pocket(wild, wild_chains, bp_wild)
    branch_point_in_mutant(mutant, mutant_chains, bp_resnum)

    positions, reference, mobile = shared_ca(wild, wild_sf3b1, mutant, mutant_sf3b1)
    apply, rmsd = mmcif.superposition(mobile, reference)
    if rmsd > args.rmsd_ceiling:
        raise SystemExit(f"{args.mutant_entry} superposes on {args.wild_type_entry} "
                         f"at {rmsd:.2f} A RMSD over {len(positions)} C-alpha atoms, "
                         f"over the {args.rmsd_ceiling} A ceiling; not the same complex")
    mutant[["x", "y", "z"]] = apply(mmcif.coordinates(mutant))

    tract = tract_nucleotides(wild, wild_chains, bp_resnum)
    residues = residue_table(wild, wild_chains, mutant, mutant_chains, sequence,
                             repeats, disordered, args.heat_4_7, tract,
                             args.mutant_entry)
    nucleotides = nucleotide_table(wild, wild_chains, mutant, mutant_chains,
                                   bp_resnum, tract, args.mutant_entry)
    table = edit_table(edits, residues, wild, wild_chains, mutant, mutant_chains,
                       args.mutant_entry)
    angle = exit_angle(wild, wild_chains, mutant, mutant_chains, tract, args.exit_window)
    window = residues[(residues["protein"] == "SF3B1") & residues["heat_4_7"]]

    residues.to_csv(args.residues_output, sep="\t", index=False, float_format="%.2f")
    nucleotides.to_csv(args.nucleotides_output, sep="\t", index=False, float_format="%.2f")
    table.to_csv(args.edits_output, sep="\t", index=False, float_format="%.2f")
    pd.DataFrame([{
        "wild_type_entry": args.wild_type_entry, "mutant_entry": args.mutant_entry,
        "substitution": args.substitution,
        "sf3b1_residues_wild": n_wild, "sf3b1_residues_mutant": n_mutant,
        "shared_ca": len(positions), "rmsd_A": round(rmsd, 3),
        "rmsd_heat_4_7_A": round(float(np.sqrt((window["ca_shift_A"] ** 2).mean())), 3),
        "branch_point": f"A{bp_resnum}",
        "tract_nucleotides": f"{tract[0]}-{tract[-1]}",
        "exit_window": args.exit_window,
        "exit_angle_deg": round(angle, 1),
    }]).to_csv(args.meta_output, sep="\t", index=False)

    print(f"{args.mutant_entry} ({args.substitution}) on {args.wild_type_entry}: "
          f"{rmsd:.2f} A RMSD over {len(positions)} C-alpha atoms; branch point "
          f"A{bp_resnum}; tract {tract[0]}-{tract[-1]}; exit turned {angle:.0f} degrees")
    for row in table[table["modelled"]].itertuples():
        print(f"{row.protein_change:8s} intron {row.intron_wild_A:5.1f} -> "
              f"{row.intron_mutant_A:5.1f} A  tract {row.tract_wild_A:5.1f} -> "
              f"{row.tract_mutant_A:5.1f} A")


if __name__ == "__main__":
    main()
