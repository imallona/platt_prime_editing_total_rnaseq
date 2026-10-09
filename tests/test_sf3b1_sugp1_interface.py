"""Distances to SUGP1 on a toy complex: SF3B1 residues on a line, SUGP1 beside it."""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import sf3b1_sugp1_interface as si  # noqa: E402

SF3B1 = {662: "HIS", 700: "LYS", 739: "ARG", 741: "LYS", 775: "ARG", 778: "GLN", 900: "ALA"}


def atom(chain, resname, resnum, x, y=0.0, plddt=90.0):
    return {"chain": chain, "entity": chain, "resname": resname, "resnum": resnum,
            "atom": "CA", "element": "C", "x": x, "y": y, "z": 0.0, "b_factor": plddt}


def complex_atoms(far=900):
    """Each reported contact residue 3 A under its own SUGP1 atom; `far` 30 A away."""
    rows = []
    for k, (position, name) in enumerate(SF3B1.items()):
        x = 10.0 * k
        rows.append(atom("B", name, position, x, y=30.0 if position == far else 0.0))
        rows.append(atom("A", "TYR", 600 + k, x, y=3.0))
    return pd.DataFrame(rows)


def test_sf3b1_is_the_chain_with_the_reported_contact_residues():
    sf3b1, sugp1 = si.split_chains(complex_atoms())
    assert set(sf3b1["chain"]) == {"B"}
    assert set(sugp1["chain"]) == {"A"}


def test_distance_is_to_the_nearest_sugp1_atom_and_names_its_residue():
    sf3b1, sugp1 = si.split_chains(complex_atoms())
    residues = si.residue_distances(sf3b1, sugp1).set_index("residue")
    assert residues.loc[700, "sugp1_distance_A"] == 3.0
    assert residues.loc[700, "nearest_sugp1_residue"] == "TYR601"
    assert residues.loc[900, "sugp1_distance_A"] == 27.0


@pytest.mark.parametrize("distance,expected", [(3.9, "contact"), (4.0, "contact"),
                                               (5.0, "neighbouring"), (6.1, "outside"),
                                               (float("nan"), "not modelled")])
def test_interface_classes(distance, expected):
    assert si.interface_class(distance, 4, 6) == expected


def test_a_reported_contact_out_of_reach_fails_the_run():
    sf3b1, sugp1 = si.split_chains(complex_atoms(far=700))
    with pytest.raises(SystemExit):
        si.check_reported_contacts(si.residue_distances(sf3b1, sugp1), 4)


def edits_table(wild_type="K"):
    return pd.DataFrame({"condition_id": ["K700E", "G241ter"], "wild_type": [wild_type, "G"],
                         "position": [700, 241], "mutant": ["E", "ter"],
                         "consequence": ["missense", "nonsense"]})


def test_an_edit_outside_the_model_has_no_distance():
    sf3b1, sugp1 = si.split_chains(complex_atoms())
    placed = si.place_edits(edits_table(), si.residue_distances(sf3b1, sugp1), 4, 6)
    placed = placed.set_index("edit")
    assert placed.loc["K700E", "interface"] == "contact"
    assert placed.loc["G241ter", "interface"] == "not modelled"
    assert not placed.loc["G241ter", "modelled"]


def test_a_wild_type_that_differs_from_the_model_fails_the_run():
    sf3b1, sugp1 = si.split_chains(complex_atoms())
    with pytest.raises(SystemExit):
        si.place_edits(edits_table(wild_type="R"), si.residue_distances(sf3b1, sugp1), 4, 6)
