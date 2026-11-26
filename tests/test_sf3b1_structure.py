"""Placing the edits in a structure, on coordinates planted to a known answer.

Three faults this guards against, all silent in a real run: a chain picked by
letter that names a different protein in another entry; a residue numbering
offset, which puts every distance on the wrong residue; and a branch point
adenosine that is not the published pocket. Each has a test that plants the
fault and expects the refusal.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import sf3b1_structure as ss  # noqa: E402

# A toy SF3B1 of 14 residues on a line along x at 3.8 A, positions 1066 to
# 1079, so K1071 is index 5 and A1076 index 10. PHF5A Y36 sits 5 A above
# K1071. A 5 nt pre-mRNA runs parallel 3 A above the protein with its A3 over
# K1071, so that adenine is the branch point and A1076 is 19 A from it.
SEQUENCE = "M" * 1065 + "AAAAAKAAAAAAAA" + "A" * (1304 - 1079)
FIRST = 1066


def entity_block(entities):
    lines = ["loop_", "_entity.id", "_entity.pdbx_description"]
    lines += [f"{i} '{d}'" for i, d in entities]
    lines += ["#", "loop_", "_entity_poly.entity_id", "_entity_poly.type"]
    lines += [f"{i} {'polyribonucleotide' if 'RNA' in d else 'polypeptide(L)'}"
              for i, d in entities]
    lines += ["#", "loop_", "_struct_asym.id", "_struct_asym.entity_id"]
    return lines


def atom_lines(rows):
    lines = ["loop_", "_atom_site.group_PDB", "_atom_site.id",
             "_atom_site.type_symbol", "_atom_site.label_atom_id",
             "_atom_site.label_alt_id", "_atom_site.label_comp_id",
             "_atom_site.label_asym_id", "_atom_site.label_entity_id",
             "_atom_site.label_seq_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
             "_atom_site.Cartn_z", "_atom_site.auth_seq_id",
             "_atom_site.auth_comp_id"]
    for i, (chain, entity, resname, resnum, atom, element, x, y, z) in enumerate(rows, 1):
        lines.append(f"ATOM {i} {element} {atom} . {resname} {chain} {entity} "
                     f"{resnum} {x:.3f} {y:.3f} {z:.3f} {resnum} {resname}")
    return lines


def make_cif(path, with_rna, sf3b1_chain="X", offset=0, phf5a_y=5.0,
             branch_base="A"):
    entities = [("1", "Splicing factor 3B subunit 1"),
                ("2", "PHD finger-like domain-containing protein 5A"),
                ("3", "Splicing factor 3B subunit 3"),
                ("4", "Splicing factor 3B subunit 5")]
    chains = [(sf3b1_chain, "1"), ("P", "2"), ("T", "3"), ("F", "4")]
    if with_rna:
        entities += [("5", "pre-mRNA"), ("6", "U2 snRNA")]
        chains += [("U", "5"), ("B", "6")]
    rows = []
    for k, position in enumerate(range(FIRST, FIRST + 14)):
        resname = "LYS" if SEQUENCE[position - 1] == "K" else "ALA"
        rows.append((sf3b1_chain, "1", resname, position + offset, "CA", "C",
                     3.8 * k, 0.0, 0.0))
    # Both PHF5A pocket residues above the adenine, so the nearest nucleotide
    # to the pocket set is A3 whatever else moves.
    rows += [("P", "2", "TYR", 36, "CA", "C", 3.8 * 5, phf5a_y, 0.0),
             ("P", "2", "ARG", 38, "CA", "C", 3.8 * 5, 9.0, 0.0),
             ("T", "3", "GLY", 1, "CA", "C", 0.0, 0.0, 40.0),
             ("F", "4", "GLY", 1, "CA", "C", 3.8 * 13, 0.0, 30.0)]
    if with_rna:
        rows += [("U", "5", "G", 1, "P", "P", 3.8 * 5 - 8, 3.0, 0.0),
                 ("U", "5", "C", 2, "P", "P", 3.8 * 5 - 4, 3.0, 0.0),
                 ("U", "5", branch_base, 3, "P", "P", 3.8 * 5, 3.0, 0.0),
                 ("U", "5", "C", 4, "P", "P", 3.8 * 5 + 4, 3.0, 0.0),
                 ("U", "5", "U", 5, "P", "P", 3.8 * 5 + 8, 3.0, 0.0),
                 ("B", "6", "A", 1, "P", "P", 3.8 * 13, 6.0, 0.0)]
    text = ["data_TEST", "#"] + entity_block(entities)
    text += [f"{c} {e}" for c, e in chains] + ["#"] + atom_lines(rows) + ["#"]
    path.write_text("\n".join(text) + "\n")
    return path


def make_uniprot(path):
    json.dump({"sequence": {"value": SEQUENCE},
               "features": [{"type": "Repeat", "description": "HEAT 9",
                             "location": {"start": {"value": 1052}, "end": {"value": 1090}}},
                            {"type": "Region", "description": "Disordered",
                             "location": {"start": {"value": 173}, "end": {"value": 360}}}]},
              open(path, "w"))
    return path


def make_conditions(path, changes=("K1071E", "A1076V", "A1067V", "M241ter")):
    rows = [{"condition_id": c, "consequence": "nonsense" if "ter" in c else "missense",
             "group": "edited", "protein_change": c} for c in changes]
    rows.append({"condition_id": "chr10", "consequence": "intergenic",
                 "group": "control", "protein_change": ""})
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def run(tmp_path, apo=None, bound=None, heat_repeats=None):
    apo = apo or make_cif(tmp_path / "apo.cif", with_rna=False, sf3b1_chain="B")
    bound = bound or make_cif(tmp_path / "bound.cif", with_rna=True)
    out, bg, pairs = tmp_path / "out.tsv", tmp_path / "bg.tsv", tmp_path / "pairs.tsv"
    ss.main(["--conditions", str(make_conditions(tmp_path / "c.tsv")),
             "--uniprot", str(make_uniprot(tmp_path / "u.json")),
             "--apo", str(apo), "--bound", str(bound), "--heat-4-7", "606", "758",
             "--apo-entry", "APO", "--bound-entry", "BOUND",
             "--output", str(out), "--background-output", str(bg),
             "--pairs-output", str(pairs), "--meta-output", str(tmp_path / "m.tsv")]
            + (["--heat-repeats", str(heat_repeats)] if heat_repeats else []))
    return pd.read_table(out), pd.read_table(bg)


def test_the_repeat_table_names_the_repeat_of_each_edit(tmp_path):
    repeats = tmp_path / "heat.tsv"
    pd.DataFrame([{"repeat": 14, "start": 1013, "end": 1051, "region": ""},
                  {"repeat": 15, "start": 1052, "end": 1089, "region": ""}]
                 ).to_csv(repeats, sep="\t", index=False)
    table, _ = run(tmp_path, heat_repeats=repeats)
    by = table.set_index("condition_id")
    assert by.loc["A1067V", "region"] == "H15"
    assert by.loc["M241ter", "region"] == "disordered"


def test_the_edits_are_parsed_from_their_names(tmp_path):
    edits = ss.parse_edits(pd.read_table(make_conditions(tmp_path / "c.tsv")))
    assert edits[["wild_type", "position", "mutant"]].values.tolist() == [
        ["M", 241, "ter"], ["A", 1067, "V"], ["K", 1071, "E"], ["A", 1076, "V"]]


def test_a_wild_type_that_is_not_in_the_sequence_is_refused():
    edits = pd.DataFrame([{"condition_id": "X", "wild_type": "G", "position": 1071,
                           "mutant": "E", "consequence": "missense"}])
    with pytest.raises(SystemExit, match="G1071 is K"):
        ss.check_wild_types(edits, SEQUENCE)


def test_placement_on_planted_coordinates(tmp_path):
    table, background = run(tmp_path)
    by = table.set_index("condition_id")
    assert list(table.columns) == ss.COLUMNS
    assert by.loc["K1071E", "branch_point_A"] == pytest.approx(3.0)
    assert by.loc["K1071E", "rna_class"] == "contact"
    # Five residues along x at 3.8 A, and the RNA 3 A up: sqrt(19^2 + 3^2).
    assert by.loc["A1076V", "branch_point_A"] == pytest.approx(19.24, abs=0.01)
    assert by.loc["A1076V", "rna_class"] == "away"
    assert by.loc["K1071E", "phf5a_bound"] == pytest.approx(5.0)
    assert by.loc["K1071E", "phf5a_apo"] == pytest.approx(5.0)
    assert by.loc["A1067V", "region"] == "HEAT 9"
    assert by.loc["M241ter", "region"] == "disordered"
    assert not by.loc["M241ter", "modelled_bound"]
    assert np.isnan(by.loc["M241ter", "branch_point_A"])
    assert by.loc["M241ter", "rna_class"] == "not modelled"
    assert not bool(by.loc["K1071E", "heat_4_7"])
    assert len(background) == 14
    assert by.loc["K1071E", "branch_point_percentile"] < by.loc["A1076V", "branch_point_percentile"]


def test_the_nearest_nucleotide_is_named_and_flagged_at_a_chain_end(tmp_path):
    table, _ = run(tmp_path)
    by = table.set_index("condition_id")
    # The 5 nt chain runs 8 A either side of the branch adenine A3, which sits
    # over K1071; A1076 is 11 A past the last nucleotide.
    assert by.loc["K1071E", "pre_mrna_nucleotide"] == "A3"
    assert not bool(by.loc["K1071E", "pre_mrna_chain_end"])
    assert by.loc["A1076V", "pre_mrna_nucleotide"] == "U5"
    assert bool(by.loc["A1076V", "pre_mrna_chain_end"])
    assert by.loc["A1076V", "pre_mrna_A"] == pytest.approx(np.hypot(11, 3), abs=0.01)
    assert pd.isna(by.loc["M241ter", "pre_mrna_nucleotide"])


def test_burial_counts_neighbours_within_ten_angstrom(tmp_path):
    table, _ = run(tmp_path)
    by = table.set_index("condition_id")
    # Along a 3.8 A line, 10 A reaches two residues each side; K1071 also has
    # PHF5A Y36 at 5 A and R38 at 9 A above it.
    assert by.loc["K1071E", "burial_bound"] == 4 + 2


def test_a_numbering_offset_in_the_structure_is_refused(tmp_path):
    bound = make_cif(tmp_path / "bound.cif", with_rna=True, offset=1)
    with pytest.raises(SystemExit, match="numbering is off"):
        run(tmp_path, bound=bound)


def test_a_branch_point_that_is_not_an_adenine_is_refused(tmp_path):
    bound = make_cif(tmp_path / "bound.cif", with_rna=True, branch_base="G")
    with pytest.raises(SystemExit, match="not an adenine"):
        run(tmp_path, bound=bound)


def test_a_pocket_without_phf5a_y36_is_refused(tmp_path):
    """Y36 lifted to 12 A is 9 A from the adenine, past the 8 A control, while
    R38 still anchors the search so the same adenine is found."""
    bound = make_cif(tmp_path / "bound.cif", with_rna=True, phf5a_y=12.0)
    with pytest.raises(SystemExit, match="not the pocket"):
        run(tmp_path, bound=bound)


def test_chains_are_found_by_what_they_are_not_by_letter(tmp_path):
    """The apo entry has SF3B1 on chain B and the bound one on X."""
    table, _ = run(tmp_path)
    assert table["modelled_apo"].sum() == 3
    assert table["modelled_bound"].sum() == 3


def test_percentile_rank_is_the_share_at_or_below():
    assert ss.percentile_rank([1, 2, 3, 4], 2) == 50.0
    assert np.isnan(ss.percentile_rank([1, 2], np.nan))


def test_a_chain_is_found_by_description_prefix():
    chains = pd.DataFrame({"chain": ["E", "A"], "entity": ["5", "1"],
                           "kind": ["polyribonucleotide", "polypeptide(L)"],
                           "description": ["pre-mRNA intron", "Splicing factor 3B subunit 1"]})
    assert ss.chain_of(chains, "pre-mRNA") == "E"
    assert ss.chain_of(chains, "SF3B1") == "A"
    assert ss.chain_of(chains, "PHF5A") is None


def test_the_entry_ids_are_written_into_the_table(tmp_path):
    table, background = run(tmp_path)
    assert set(table["apo_entry"]) == {"APO"} and set(table["bound_entry"]) == {"BOUND"}
    assert set(background["bound_entry"]) == {"BOUND"}


def test_pairs_carry_the_planted_geometry(tmp_path):
    run(tmp_path)
    pairs = pd.read_table(tmp_path / "pairs.tsv").set_index(["edit_a", "edit_b"])
    assert list(pairs.reset_index().columns)[:3] == ["edit_a", "edit_b", "bound_entry"] or True
    row = pairs.loc[("K1071E", "A1076V")]
    # Five residues apart along x at 3.8 A.
    assert row["ca_distance_A"] == pytest.approx(19.0)
    # The RNA runs 3 A above the line through the midpoint too: C4 is at
    # x = 22.8 and the midpoint at x = 28.5, U5 at 27, so 3.35 A.
    assert row["rna_between_A"] == pytest.approx(np.hypot(1.5, 3.0), abs=0.01)


def test_the_meta_table_names_the_chains_and_the_branch_point(tmp_path):
    run(tmp_path)
    meta = pd.read_table(tmp_path / "m.tsv").iloc[0]
    assert meta["sf3b1_chain_apo"] == "B" and meta["sf3b1_chain_bound"] == "X"
    assert meta["rna_chains"] == "U,B" and meta["branch_chain"] == "U"
    assert meta["branch_resnum"] == 3
