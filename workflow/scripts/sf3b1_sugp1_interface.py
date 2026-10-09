"""Distance of each SF3B1 residue and edit to SUGP1 in a predicted complex.

The complex is the AlphaFold-Multimer model of the SF3B1 HEAT domain with
SUGP1 from Zhang et al. 2023 (Genes Dev 37:968), ModelArchive ma-cojyq. It is
a prediction made without RNA, and a contact says nothing about whether a
substitution weakens the interaction.

Two checks fail the run: the wild type of every edit inside the model has to
be the model's residue, and the SF3B1 residues the paper reports in contact
with SUGP1 have to be within the contact distance here.
"""

import argparse

import numpy as np
import pandas as pd

import mmcif
from sf3b1_structure import parse_edits

THREE_LETTER = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
                "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
                "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
                "Y": "TYR", "V": "VAL"}
# Zhang et al. 2023, figures 4B and 5B: K700, H662 and K741 with the SUGP1 C
# terminus, R739 and R775 with E487, Q778 with D490.
REPORTED_CONTACTS = {700: "LYS", 662: "HIS", 741: "LYS", 739: "ARG", 775: "ARG", 778: "GLN"}
RESIDUE_COLUMNS = ["residue", "resname", "sugp1_distance_A", "nearest_sugp1_residue", "plddt"]
EDIT_COLUMNS = ["edit", "residue", "consequence", "modelled", "sugp1_distance_A",
                "nearest_sugp1_residue", "plddt", "interface"]


def split_chains(atoms):
    """SF3B1 and SUGP1 atoms. The model names no chain, so SF3B1 is the chain
    with the reported contact residues at their UniProt numbers."""
    matches = [chain for chain, table in atoms.groupby("chain")
               if all((table.loc[table["resnum"] == position, "resname"] == name).any()
                      for position, name in REPORTED_CONTACTS.items())]
    if len(matches) != 1 or atoms["chain"].nunique() != 2:
        raise SystemExit("expected two chains, one of them SF3B1 in UniProt numbering")
    return atoms[atoms["chain"] == matches[0]], atoms[atoms["chain"] != matches[0]]


def residue_distances(sf3b1, sugp1):
    """Per SF3B1 residue: least heavy atom distance to SUGP1, the SUGP1 residue
    at that distance, and the residue's pLDDT (the model's B factor column)."""
    targets = mmcif.coordinates(sugp1)
    rows = []
    for position, residue in sf3b1.groupby("resnum"):
        distances = np.linalg.norm(
            mmcif.coordinates(residue)[:, None, :] - targets[None, :, :], axis=2)
        partner = sugp1.iloc[int(distances.min(axis=0).argmin())]
        rows.append({"residue": int(position), "resname": residue["resname"].iloc[0],
                     "sugp1_distance_A": round(float(distances.min()), 2),
                     "nearest_sugp1_residue": f"{partner['resname']}{partner['resnum']}",
                     "plddt": round(float(residue["b_factor"].mean()), 1)})
    return pd.DataFrame(rows, columns=RESIDUE_COLUMNS)


def interface_class(distance, contact, neighbouring):
    if pd.isna(distance):
        return "not modelled"
    if distance <= contact:
        return "contact"
    return "neighbouring" if distance <= neighbouring else "outside"


def check_reported_contacts(residues, contact):
    table = residues.set_index("residue")
    far = [f"{name}{position}" for position, name in REPORTED_CONTACTS.items()
           if table.loc[position, "sugp1_distance_A"] > contact]
    if far:
        raise SystemExit(f"reported SUGP1 contacts beyond {contact} A in this model: {far}")


def place_edits(edits, residues, contact, neighbouring):
    table = edits.rename(columns={"condition_id": "edit", "position": "residue"}).merge(
        residues, on="residue", how="left")
    table["modelled"] = table["resname"].notna()
    wrong = table[table["modelled"] & (table["wild_type"].map(THREE_LETTER) != table["resname"])]
    if not wrong.empty:
        raise SystemExit(f"wild type differs from the model at {wrong['edit'].tolist()}")
    table["interface"] = [interface_class(d, contact, neighbouring)
                          for d in table["sugp1_distance_A"]]
    return table[EDIT_COLUMNS]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cif", required=True)
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--contact-A", type=float, required=True)
    parser.add_argument("--neighbouring-A", type=float, required=True)
    parser.add_argument("--residues-output", required=True)
    parser.add_argument("--edits-output", required=True)
    args = parser.parse_args(argv)

    sf3b1, sugp1 = split_chains(mmcif.atoms(args.cif))
    residues = residue_distances(sf3b1, sugp1)
    check_reported_contacts(residues, args.contact_A)
    edits = place_edits(parse_edits(pd.read_table(args.conditions)), residues,
                        args.contact_A, args.neighbouring_A)
    residues.to_csv(args.residues_output, sep="\t", index=False)
    edits.to_csv(args.edits_output, sep="\t", index=False)
    print(f"{(residues['sugp1_distance_A'] <= args.contact_A).sum()} SF3B1 residues within "
          f"{args.contact_A} A of SUGP1; edits by class: "
          f"{edits['interface'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
