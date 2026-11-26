"""A mutant entry against the wild type, on coordinates planted to a known shift.

The wild type is the toy complex of test_sf3b1_structure. The mutant is the same
complex moved as a rigid body, with residue 1071 as glutamate and the last
nucleotide pushed 6 A further up, so every number in the output is known before
the script runs. Each refusal has a test that plants the fault.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(ROOT / "tests"))

import mmcif  # noqa: E402
import sf3b1_mutant_shift as shift  # noqa: E402
from test_sf3b1_structure import (SEQUENCE, FIRST, entity_block, atom_lines,  # noqa: E402
                                  make_conditions, make_uniprot)

LIFT_A = 6.0


def rows(mutant_residue=None, lift_last=0.0, u2=True):
    out = []
    for k, position in enumerate(range(FIRST, FIRST + 14)):
        resname = "LYS" if SEQUENCE[position - 1] == "K" else "ALA"
        if position == mutant_residue:
            resname = "GLU"
        out.append(("X", "1", resname, position, "CA", "C", 3.8 * k, 0.0, 0.0))
    out += [("P", "2", "TYR", 36, "CA", "C", 3.8 * 5, 5.0, 0.0),
            ("P", "2", "ARG", 38, "CA", "C", 3.8 * 5, 9.0, 0.0),
            ("T", "3", "GLY", 1, "CA", "C", 0.0, 0.0, 40.0),
            ("F", "4", "GLY", 1, "CA", "C", 3.8 * 13, 0.0, 30.0)]
    rna = [("G", 1, -8), ("C", 2, -4), ("A", 3, 0), ("C", 4, 4), ("U", 5, 8)]
    for base, number, dx in rna:
        y = 3.0 + (lift_last if number == 5 else 0.0)
        out.append(("U", "5", base, number, "P", "P", 3.8 * 5 + dx, y, 0.0))
    if u2:
        # Within 8 A of nucleotides 1 to 3 only, so 4 and 5 are the tract.
        out += [("B", "6", "A", 1, "P", "P", 3.8 * 5 - 8, 6.0, 0.0),
                ("B", "6", "A", 2, "P", "P", 3.8 * 5 - 4, 6.0, 0.0)]
    return out


def rigid_body(coordinates, angle_deg=30.0, shift=(10.0, -5.0, 7.0)):
    angle = np.radians(angle_deg)
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0.0],
                         [np.sin(angle), np.cos(angle), 0.0],
                         [0.0, 0.0, 1.0]])
    return coordinates @ rotation.T + np.asarray(shift)


def write_cif(path, atom_rows, moved=False):
    if moved:
        xyz = rigid_body(np.array([r[6:9] for r in atom_rows], dtype=float))
        atom_rows = [r[:6] + tuple(xyz[i]) for i, r in enumerate(atom_rows)]
    entities = [("1", "Splicing factor 3B subunit 1"),
                ("2", "PHD finger-like domain-containing protein 5A"),
                ("3", "Splicing factor 3B subunit 3"),
                ("4", "Splicing factor 3B subunit 5"),
                ("5", "pre-mRNA"), ("6", "U2 snRNA")]
    chains = [("X", "1"), ("P", "2"), ("T", "3"), ("F", "4"), ("U", "5"), ("B", "6")]
    text = ["data_TEST", "#"] + entity_block(entities)
    text += [f"{c} {e}" for c, e in chains] + ["#"] + atom_lines(atom_rows) + ["#"]
    path.write_text("\n".join(text) + "\n")
    return path


def run(tmp_path, mutant_rows, substitution="K1071E", ceiling=2.0):
    wild = write_cif(tmp_path / "wild.cif", rows())
    mutant = write_cif(tmp_path / "mutant.cif", mutant_rows, moved=True)
    outputs = {name: tmp_path / f"{name}.tsv"
               for name in ("residues", "nucleotides", "edits", "meta")}
    shift.main(["--conditions", str(make_conditions(tmp_path / "c.tsv")),
                "--uniprot", str(make_uniprot(tmp_path / "u.json")),
                "--wild-type", str(wild), "--wild-type-entry", "WILD",
                "--mutant", str(mutant), "--mutant-entry", "MUTANT",
                "--substitution", substitution, "--rmsd-ceiling", str(ceiling),
                "--exit-window", "1", "--heat-4-7", "606", "758",
                "--residues-output", str(outputs["residues"]),
                "--nucleotides-output", str(outputs["nucleotides"]),
                "--edits-output", str(outputs["edits"]),
                "--meta-output", str(outputs["meta"])])
    return {name: pd.read_table(path) for name, path in outputs.items()}


def test_superposition_recovers_a_rigid_body_move():
    points = np.random.default_rng(1).normal(size=(20, 3)) * 10
    apply, rmsd = mmcif.superposition(rigid_body(points), points)
    assert rmsd == pytest.approx(0.0, abs=1e-9)
    assert np.allclose(apply(rigid_body(points)), points)


def test_a_superposition_does_not_mirror():
    points = np.random.default_rng(2).normal(size=(20, 3)) * 10
    mirrored = points * np.array([1.0, 1.0, -1.0])
    _, rmsd = mmcif.superposition(mirrored, points)
    assert rmsd > 1.0


def test_the_planted_shift_is_recovered(tmp_path):
    out = run(tmp_path, rows(mutant_residue=1071, lift_last=LIFT_A))
    meta = out["meta"].iloc[0]
    assert meta["rmsd_A"] == pytest.approx(0.0, abs=1e-6)
    assert meta["branch_point"] == "A3"
    assert meta["tract_nucleotides"] == "4-5"
    nucleotides = out["nucleotides"].set_index(["rna", "position"])
    assert nucleotides.loc[("pre-mRNA", 5), "shift_A"] == pytest.approx(LIFT_A, abs=0.01)
    assert nucleotides.loc[("pre-mRNA", 3), "shift_A"] == pytest.approx(0.0, abs=0.01)
    assert nucleotides.loc[("pre-mRNA", 3), "branch_point"]
    assert nucleotides.loc[("pre-mRNA", 5), "tract"]
    # Nucleotide 5 sits at x 27, 3 A above residue 1073's C-alpha at x 26.6.
    # Lifted by 6 A it is 9 A away, and nucleotide 4 at x 23 becomes the
    # nearest tract atom instead.
    residues = out["residues"].set_index(["protein", "position"])
    assert residues.loc[("SF3B1", 1073), "tract_wild_A"] == pytest.approx(np.hypot(0.4, 3.0), abs=0.01)
    assert residues.loc[("SF3B1", 1073), "tract_mutant_A"] == pytest.approx(np.hypot(3.6, 3.0), abs=0.01)
    assert (residues["ca_shift_A"] < 1e-6).all()
    # One step from nucleotide 4 to 5: along x in the wild type, 4 across and
    # 6 up in the mutant, so atan(6 / 4).
    assert meta["exit_angle_deg"] == pytest.approx(np.degrees(np.arctan2(6, 4)), abs=0.1)


def test_the_edits_table_reads_both_entries(tmp_path):
    out = run(tmp_path, rows(mutant_residue=1071, lift_last=LIFT_A))
    edits = out["edits"].set_index("condition_id")
    assert list(out["edits"].columns) == shift.EDIT_COLUMNS
    assert edits.loc["K1071E", "class_wild"] == "contact"
    assert edits.loc["K1071E", "nucleotide_wild"] == "A3"
    assert not edits.loc["M241ter", "modelled"]


def test_a_mutant_without_the_substitution_is_refused(tmp_path):
    with pytest.raises(SystemExit, match="1071 is LYS, not GLU"):
        run(tmp_path, rows(mutant_residue=None))


def test_a_second_mismatch_is_still_a_numbering_fault(tmp_path):
    planted = [(r[:2] + ("GLU",) + r[3:]) if r[3] == 1068 and r[0] == "X" else r
               for r in rows(mutant_residue=1071)]
    with pytest.raises(SystemExit, match="do not match UniProt"):
        run(tmp_path, planted)


def test_a_substitution_absent_from_uniprot_is_refused(tmp_path):
    with pytest.raises(SystemExit, match="UniProt has K at 1071"):
        run(tmp_path, rows(mutant_residue=1071), substitution="A1071E")


def test_a_different_complex_fails_the_rmsd_ceiling(tmp_path):
    planted = [(r[:6] + (r[6], r[7] + 5.0 * (i % 2), r[8])) if r[0] == "X" else r
               for i, r in enumerate(rows(mutant_residue=1071))]
    with pytest.raises(SystemExit, match="over the 2.0 A ceiling"):
        run(tmp_path, planted)


def test_a_moved_branch_point_is_refused(tmp_path):
    planted = [(r[:7] + (r[7] + 20.0, r[8])) if r[0] == "U" and r[3] == 3 else r
               for r in rows(mutant_residue=1071)]
    with pytest.raises(SystemExit, match="not the pocket"):
        run(tmp_path, planted)
