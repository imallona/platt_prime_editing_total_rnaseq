"""Where each SF3B1 edit sits, in the sequence and in two structures.

One row per edit, answering in order: is the residue in a structured part of
the protein and which HEAT repeat; is it modelled; is it buried or exposed; how
far is it from the branch point adenosine, the pre-mRNA and U2 snRNA; how far
from PHF5A, SF3B3 and SF3B5. Nothing here predicts what a substitution does;
the table says whether a residue is placed to act on branch point recognition
at all.

One RNA-free entry and one RNA-bound entry per run. The RNA-free core is 5IFE,
a 3.1 A crystal structure (Cretu et al. 2016, Mol Cell 64:307). The RNA-bound
entry is one of 9K1R, the SF3b core with the intron and U2 snRNA at 3.8 A
(Zhang et al. 2025, Nucleic Acids Res, 10.1093/nar/gkaf759), or 6FF7, the Bact
spliceosome at 4.5 A (Haselbach et al. 2018, Cell 172:454). RNA distances come
from the bound entry. Partner distances come from both and are not expected to
agree: the HEAT solenoid closes around the branch helix on RNA binding (Cretu
et al. 2018, Mol Cell 70:265), so both are written and the difference is a
result, not an error.

Every coordinate is checked against UniProt O75533 before it is used: the
residue identity at every modelled position has to match the sequence, which
catches a numbering offset, and the wild type of every edit has to match the
name of the edit. The branch point adenosine is found from the geometry, as the
pre-mRNA adenine closest to the pocket residues, and two published facts about
that pocket are then required to hold: it is an adenine, and PHF5A Y36 and
SF3B1 K1071 are within reach of it (Cretu et al. 2016).

How much intron an entry models decides what "away from RNA" means. 6FF7
carries 48 nucleotides around the branch point and none of the intron the
HEAT 4-7 hotspots bind; 9K1R carries that intron. The report reads them side
by side.

Burial is a neighbour count, the number of C-alpha atoms within 10 A of the
residue's own, over the whole complex. Low counts are surface, high counts are
the solenoid interior.
"""

import argparse
import json

import numpy as np
import pandas as pd

import mmcif

THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
         "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
         "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
         "Y": "TYR", "V": "VAL"}

# Residues lining the branch point adenosine pocket, from Cretu et al. 2016:
# the HEAT 15-16 floor of SF3B1 and PHF5A Y36 and R38. The adenosine is found
# as the pre-mRNA nucleotide closest to these.
POCKET = {"SF3B1": (1071, 1075), "PHF5A": (36, 38)}
# The two of them that have to be within POCKET_CONTROL_A of the adenosine for
# the pocket to be the published one.
POCKET_CONTROL = {"SF3B1": 1071, "PHF5A": 36}
POCKET_CONTROL_A = 8.0

# Heavy atom distance under which two residues touch, and under which a residue
# lines a site without touching it.
CONTACT_A = 4.5
NEAR_A = 8.0
BURIAL_RADIUS_A = 10.0

# What the entity descriptions say in these two entries, so a chain is found
# by what it is rather than by a letter that differs between entries.
PARTNERS = {"SF3B1": "Splicing factor 3B subunit 1",
            "PHF5A": "PHD finger-like domain-containing protein 5A",
            "SF3B3": "Splicing factor 3B subunit 3",
            "SF3B5": "Splicing factor 3B subunit 5",
            "U2 snRNA": "U2 snRNA",
            "pre-mRNA": "pre-mRNA"}


def chain_of(chains, name):
    """The one chain whose description starts with `name`'s, or none.

    A prefix, since 9K1R calls its pre-mRNA "pre-mRNA intron".
    """
    hits = chains[chains["description"].str.startswith(PARTNERS[name])]["chain"].tolist()
    if len(hits) > 1:
        raise SystemExit(f"{name} is on several chains: {hits}")
    return hits[0] if hits else None


def uniprot(path):
    """Sequence, and the HEAT repeats and disordered regions, from the JSON."""
    with open(path) as handle:
        entry = json.load(handle)
    sequence = entry["sequence"]["value"]
    repeats, disordered = [], []
    for feature in entry.get("features", []):
        start = feature["location"]["start"]["value"]
        end = feature["location"]["end"]["value"]
        if feature["type"] == "Repeat" and "HEAT" in feature.get("description", ""):
            repeats.append((feature["description"], start, end))
        if feature["type"] == "Region" and feature.get("description") == "Disordered":
            disordered.append((start, end))
    return sequence, repeats, disordered


def parse_edits(conditions):
    """Wild type, position and mutant from names like K700E, G241ter, I641I."""
    rows = []
    for _, row in conditions.iterrows():
        if row["group"] != "edited":
            continue
        change = str(row["protein_change"])
        wild, rest = change[0], change[1:]
        digits = "".join(c for c in rest if c.isdigit())
        mutant = rest[len(digits):]
        rows.append({"condition_id": row["condition_id"], "wild_type": wild,
                     "position": int(digits), "mutant": mutant,
                     "consequence": row["consequence"]})
    return pd.DataFrame(rows).sort_values("position", ignore_index=True)


def check_wild_types(edits, sequence):
    """Every edit's wild type has to be the UniProt residue at that position."""
    wrong = [f"{r.wild_type}{r.position} is {sequence[r.position - 1]} in UniProt"
             for r in edits.itertuples() if sequence[r.position - 1] != r.wild_type]
    if wrong:
        raise SystemExit("edit names disagree with the sequence: " + "; ".join(wrong))


def check_numbering(atoms, chain, sequence, label):
    """The residue name at every modelled position has to match the sequence."""
    ca = atoms[(atoms["chain"] == chain) & (atoms["atom"] == "CA")]
    ca = ca.drop_duplicates("resnum")
    inside = ca[(ca["resnum"] >= 1) & (ca["resnum"] <= len(sequence))]
    mismatch = inside[[THREE[sequence[r - 1]] != n
                       for r, n in zip(inside["resnum"], inside["resname"],
                                       strict=True)]]
    if len(mismatch):
        raise SystemExit(
            f"{label}: {len(mismatch)} of {len(inside)} modelled SF3B1 residues "
            "do not match UniProt; the numbering is off. First: "
            f"{mismatch.iloc[0]['resname']}{mismatch.iloc[0]['resnum']}")
    return len(inside)


def branch_point(atoms, chains):
    """The pre-mRNA adenine closest to the pocket residues. Has to be an A."""
    rna_chain = chain_of(chains, "pre-mRNA")
    sf3b1, phf5a = chain_of(chains, "SF3B1"), chain_of(chains, "PHF5A")
    pocket = atoms[((atoms["chain"] == sf3b1) & atoms["resnum"].isin(POCKET["SF3B1"]))
                   | ((atoms["chain"] == phf5a) & atoms["resnum"].isin(POCKET["PHF5A"]))]
    rna = atoms[atoms["chain"] == rna_chain]
    if pocket.empty or rna.empty:
        raise SystemExit("pocket residues or pre-mRNA missing; wrong entry?")
    best = None
    for resnum, group in rna.groupby("resnum"):
        distance = mmcif.nearest(mmcif.coordinates(group),
                                 mmcif.coordinates(pocket)).min()
        if best is None or distance < best[1]:
            best = (int(resnum), float(distance), group["resname"].iloc[0])
    resnum, distance, resname = best
    if resname != "A":
        raise SystemExit(f"the nucleotide nearest the pocket is {resname}{resnum} "
                         f"at {distance:.1f} A, not an adenine")
    return rna[rna["resnum"] == resnum], resnum, distance


def heat_repeats(path):
    """The repeats of a table with repeat, start and end, named H1 to H20."""
    table = pd.read_table(path)
    return [(f"H{row.repeat}", int(row.start), int(row.end)) for row in table.itertuples()]


def region_of(position, repeats, disordered):
    for description, start, end in repeats:
        if start <= position <= end:
            return description
    for start, end in disordered:
        if start <= position <= end:
            return "disordered"
    return "between repeats"


def residue_atoms(atoms, chain, position):
    return atoms[(atoms["chain"] == chain) & (atoms["resnum"] == position)]


def burial(atoms, chain, position):
    """C-alpha atoms within BURIAL_RADIUS_A of this residue's, minus itself."""
    ca = atoms[atoms["atom"] == "CA"]
    own = ca[(ca["chain"] == chain) & (ca["resnum"] == position)]
    if own.empty:
        return np.nan
    distance = mmcif.nearest(mmcif.coordinates(ca), mmcif.coordinates(own))
    return int((distance <= BURIAL_RADIUS_A).sum()) - 1


def partner_distance(atoms, residue, chains, name):
    chain = chain_of(chains, name)
    if chain is None or residue.empty:
        return np.nan
    targets = atoms[atoms["chain"] == chain]
    return float(mmcif.nearest(mmcif.coordinates(residue),
                               mmcif.coordinates(targets)).min())


def percentile_rank(values, value):
    """Share of `values` at or below `value`, in percent."""
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    if np.isnan(value) or not len(values):
        return np.nan
    return float(100 * (values <= value).mean())


# `apo` columns come from the RNA-free core, `bound` columns from the RNA-bound
# entry named in the same row, so one table per bound entry reads alone.
COLUMNS = ["condition_id", "protein_change", "consequence", "position",
           "wild_type", "mutant", "region", "heat_4_7", "apo_entry",
           "bound_entry", "modelled_apo", "modelled_bound", "burial_bound",
           "burial_percentile", "branch_point_A", "branch_point_percentile",
           "pre_mrna_A", "pre_mrna_nucleotide", "pre_mrna_b_factor",
           "pre_mrna_chain_end", "u2_snrna_A", "rna_class", "phf5a_apo", "phf5a_bound",
           "sf3b3_apo", "sf3b3_bound", "sf3b5_apo", "sf3b5_bound"]


def nearest_nucleotide(atoms, residue, chains, name):
    """The closest nucleotide of one RNA chain: its label, B factor and position.

    A distance to RNA is a distance to one nucleotide, and at 3.8 A a chain end
    can be placed with little density behind it, so the report needs to know
    which nucleotide it was and how well ordered.
    """
    chain = chain_of(chains, name)
    rna = atoms[atoms["chain"] == chain] if chain else atoms.iloc[0:0]
    if residue.empty or rna.empty:
        return None, np.nan, False
    points = mmcif.coordinates(residue)
    best = min((float(mmcif.nearest(points, mmcif.coordinates(group)).min()), number)
               for number, group in rna.groupby("resnum"))
    group = rna[rna["resnum"] == best[1]]
    ends = (rna["resnum"].min(), rna["resnum"].max())
    return (f"{group['resname'].iloc[0].strip()}{best[1]}",
            float(group["b_factor"].mean()), best[1] in ends)


def classify(distance):
    if np.isnan(distance):
        return "not modelled"
    if distance <= CONTACT_A:
        return "contact"
    if distance <= NEAR_A:
        return "near"
    return "away"


def build(edits, sequence, repeats, disordered, apo, apo_chains, bound,
          bound_chains, heat_4_7, apo_entry, bound_entry):
    sf3b1_apo, sf3b1_bound = chain_of(apo_chains, "SF3B1"), chain_of(bound_chains, "SF3B1")
    bp_atoms, bp_resnum, _ = branch_point(bound, bound_chains)
    # The background for the percentiles: every modelled SF3B1 residue.
    ca = bound[(bound["chain"] == sf3b1_bound) & (bound["atom"] == "CA")]
    all_positions = sorted(ca["resnum"].unique())
    all_bp = [float(mmcif.nearest(mmcif.coordinates(residue_atoms(bound, sf3b1_bound, p)),
                                  mmcif.coordinates(bp_atoms)).min())
              for p in all_positions]
    all_burial = [burial(bound, sf3b1_bound, p) for p in all_positions]
    # Per residue distances to the two RNAs, so a figure can mark which stretches
    # of the protein line them rather than only where the edits sit.
    all_pre_mrna = [partner_distance(bound, residue_atoms(bound, sf3b1_bound, p),
                                     bound_chains, "pre-mRNA")
                    for p in all_positions]
    all_u2 = [partner_distance(bound, residue_atoms(bound, sf3b1_bound, p),
                               bound_chains, "U2 snRNA")
              for p in all_positions]

    rows = []
    for edit in edits.itertuples():
        apo_res = residue_atoms(apo, sf3b1_apo, edit.position)
        bound_res = residue_atoms(bound, sf3b1_bound, edit.position)
        bp = float(mmcif.nearest(mmcif.coordinates(bound_res),
                                 mmcif.coordinates(bp_atoms)).min()) \
            if not bound_res.empty else np.nan
        pre = partner_distance(bound, bound_res, bound_chains, "pre-mRNA")
        nucleotide, nucleotide_b, chain_end = nearest_nucleotide(
            bound, bound_res, bound_chains, "pre-mRNA")
        u2 = partner_distance(bound, bound_res, bound_chains, "U2 snRNA")
        bur = burial(bound, sf3b1_bound, edit.position)
        rows.append({
            "condition_id": edit.condition_id,
            "protein_change": f"{edit.wild_type}{edit.position}{edit.mutant}",
            "consequence": edit.consequence,
            "position": edit.position,
            "wild_type": edit.wild_type,
            "mutant": edit.mutant,
            "region": region_of(edit.position, repeats, disordered),
            "heat_4_7": heat_4_7[0] <= edit.position <= heat_4_7[1],
            "apo_entry": apo_entry,
            "bound_entry": bound_entry,
            "modelled_apo": not apo_res.empty,
            "modelled_bound": not bound_res.empty,
            "burial_bound": bur,
            "burial_percentile": percentile_rank(all_burial, bur),
            "branch_point_A": bp,
            "branch_point_percentile": percentile_rank(all_bp, bp),
            "pre_mrna_A": pre,
            "pre_mrna_nucleotide": nucleotide,
            "pre_mrna_b_factor": nucleotide_b,
            "pre_mrna_chain_end": chain_end,
            "u2_snrna_A": u2,
            "rna_class": classify(min(pre, u2) if not np.isnan(pre) else np.nan),
            "phf5a_apo": partner_distance(apo, apo_res, apo_chains, "PHF5A"),
            "phf5a_bound": partner_distance(bound, bound_res, bound_chains, "PHF5A"),
            "sf3b3_apo": partner_distance(apo, apo_res, apo_chains, "SF3B3"),
            "sf3b3_bound": partner_distance(bound, bound_res, bound_chains, "SF3B3"),
            "sf3b5_apo": partner_distance(apo, apo_res, apo_chains, "SF3B5"),
            "sf3b5_bound": partner_distance(bound, bound_res, bound_chains, "SF3B5"),
        })
    table = pd.DataFrame(rows, columns=COLUMNS)
    background = pd.DataFrame({"bound_entry": bound_entry, "position": all_positions,
                               "branch_point_A": all_bp, "burial_bound": all_burial,
                               "pre_mrna_A": all_pre_mrna, "u2_snrna_A": all_u2})
    return table, background, bp_resnum


PAIR_COLUMNS = ["bound_entry", "edit_a", "edit_b", "ca_distance_A",
                "nearest_atom_A", "rna_between_A"]


def pair_table(edits, atoms, chains, bound_entry):
    """Every pair of modelled edits: C-alpha and closest-atom distances, and
    how far the midpoint between them is from any RNA atom.

    A small third number means RNA passes between the two residues in this
    entry; a large one means the space between them is empty here.
    """
    chain = chain_of(chains, "SF3B1")
    rna_chains = [chain_of(chains, name) for name in ("pre-mRNA", "U2 snRNA")]
    rna = atoms[atoms["chain"].isin([c for c in rna_chains if c])]
    residues = {e.condition_id: residue_atoms(atoms, chain, e.position)
                for e in edits.itertuples()}
    residues = {k: v for k, v in residues.items() if not v.empty}
    names = sorted(residues, key=lambda k: int(edits.set_index("condition_id").loc[k, "position"]))
    rows = []
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            a, b = residues[left], residues[right]
            ca_a = mmcif.coordinates(a[a["atom"] == "CA"])
            ca_b = mmcif.coordinates(b[b["atom"] == "CA"])
            midpoint = (ca_a + ca_b) / 2
            rows.append({
                "bound_entry": bound_entry, "edit_a": left, "edit_b": right,
                "ca_distance_A": float(np.linalg.norm(ca_a - ca_b)),
                "nearest_atom_A": float(mmcif.nearest(mmcif.coordinates(a),
                                                      mmcif.coordinates(b)).min()),
                "rna_between_A": float(mmcif.nearest(midpoint, mmcif.coordinates(rna)).min())
                if len(rna) else np.nan})
    return pd.DataFrame(rows, columns=PAIR_COLUMNS)


def check_pocket(atoms, chains, bp_atoms):
    """PHF5A Y36 and SF3B1 K1071 have to be within reach of the adenosine."""
    for name, position in POCKET_CONTROL.items():
        residue = residue_atoms(atoms, chain_of(chains, name), position)
        distance = float(mmcif.nearest(mmcif.coordinates(residue),
                                       mmcif.coordinates(bp_atoms)).min()) \
            if not residue.empty else np.nan
        if not distance <= POCKET_CONTROL_A:
            raise SystemExit(
                f"{name} {position} is {distance:.1f} A from the adenosine "
                f"found, over {POCKET_CONTROL_A} A; this is not the pocket "
                "Cretu et al. 2016 describe, so the adenosine is wrong")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--uniprot", required=True, help="UniProt JSON, O75533")
    parser.add_argument("--apo", required=True, help="mmCIF of the RNA-free core")
    parser.add_argument("--bound", required=True, help="mmCIF of an RNA-bound entry")
    parser.add_argument("--apo-entry", default="apo", help="its PDB id, for the table")
    parser.add_argument("--bound-entry", default="bound")
    parser.add_argument("--heat-4-7", type=int, nargs=2, required=True,
                        help="the hotspot window in config, start end")
    parser.add_argument("--heat-repeats",
                        help="HEAT repeat table of Cretu et al. 2016; names the repeat of "
                             "each residue in place of the 11 repeats of UniProt")
    parser.add_argument("--output", required=True)
    parser.add_argument("--background-output", required=True)
    parser.add_argument("--pairs-output", required=True)
    parser.add_argument("--meta-output", required=True,
                        help="chains and the branch point, for the PyMOL script")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sequence, repeats, disordered = uniprot(args.uniprot)
    if args.heat_repeats:
        repeats = heat_repeats(args.heat_repeats)
    conditions = pd.read_table(args.conditions, dtype=str)
    edits = parse_edits(conditions)
    check_wild_types(edits, sequence)

    apo, apo_chains = mmcif.atoms(args.apo), mmcif.chains(args.apo)
    bound, bound_chains = mmcif.atoms(args.bound), mmcif.chains(args.bound)
    n_apo = check_numbering(apo, chain_of(apo_chains, "SF3B1"), sequence, args.apo_entry)
    n_bound = check_numbering(bound, chain_of(bound_chains, "SF3B1"), sequence, args.bound_entry)

    table, background, bp_resnum = build(edits, sequence, repeats, disordered,
                                         apo, apo_chains, bound, bound_chains,
                                         args.heat_4_7, args.apo_entry, args.bound_entry)
    bp_atoms, _, _ = branch_point(bound, bound_chains)
    check_pocket(bound, bound_chains, bp_atoms)

    table.to_csv(args.output, sep="\t", index=False, float_format="%.2f")
    background.to_csv(args.background_output, sep="\t", index=False,
                      float_format="%.2f")
    pair_table(edits, bound, bound_chains, args.bound_entry).to_csv(
        args.pairs_output, sep="\t", index=False, float_format="%.2f")
    pd.DataFrame([{
        "apo_entry": args.apo_entry, "bound_entry": args.bound_entry,
        "sf3b1_chain_apo": chain_of(apo_chains, "SF3B1"),
        "sf3b1_chain_bound": chain_of(bound_chains, "SF3B1"),
        "rna_chains": ",".join(c for c in (chain_of(bound_chains, "pre-mRNA"),
                                         chain_of(bound_chains, "U2 snRNA")) if c),
        "branch_chain": chain_of(bound_chains, "pre-mRNA"),
        "branch_resnum": bp_resnum,
        "sf3b1_residues_apo": n_apo, "sf3b1_residues_bound": n_bound,
    }]).to_csv(args.meta_output, sep="\t", index=False)
    print(f"UniProt O75533, {len(sequence)} aa; {args.apo_entry} models {n_apo} "
          f"SF3B1 residues, {args.bound_entry} {n_bound}, all matching the sequence")
    print(f"branch point adenosine: pre-mRNA A{bp_resnum} in {args.bound_entry}")
    for row in table.itertuples():
        print(f"{row.protein_change:8s} {row.region:16s} "
              f"{'modelled' if row.modelled_bound else 'absent  '} "
              f"branch point {row.branch_point_A:6.1f} A ({row.rna_class})")


if __name__ == "__main__":
    main()
