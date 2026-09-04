"""The mmCIF reader, on a hand-written file with every quirk it has to survive.

A chain description with a space, a quoted description, an alternate location,
a hydrogen, and an insertion-code-free residue numbering that has to come back
as integers.
"""

import gzip
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import mmcif  # noqa: E402

CIF = """data_TEST
#
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'Splicing factor 3B subunit 1'
2 polymer "pre-mRNA"
3 non-polymer 'ZINC ION'
#
loop_
_entity_poly.entity_id
_entity_poly.type
1 polypeptide(L)
2 polyribonucleotide
#
loop_
_struct_asym.id
_struct_asym.entity_id
X 1
U 2
Z 3
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_comp_id
ATOM 1 N N . LYS X 1 1 0.0 0.0 0.0 700 LYS
ATOM 2 C CA . LYS X 1 1 1.5 0.0 0.0 700 LYS
ATOM 3 C CA A LYS X 1 2 3.0 0.0 0.0 701 LYS
ATOM 4 C CA B LYS X 1 2 3.5 0.0 0.0 701 LYS
ATOM 5 H H . LYS X 1 2 3.1 0.1 0.0 701 LYS
ATOM 6 P P . A U 2 1 10.0 0.0 0.0 5 A
HETATM 7 ZN ZN . ZN Z 3 . 20.0 0.0 0.0 . ZN
#
"""


@pytest.fixture
def cif(tmp_path):
    path = tmp_path / "test.cif"
    path.write_text(CIF)
    return path


def test_chains_carry_the_entity_description_with_spaces(cif):
    table = mmcif.chains(cif).set_index("chain")
    assert table.loc["X", "description"] == "Splicing factor 3B subunit 1"
    assert table.loc["U", "description"] == "pre-mRNA"
    assert table.loc["X", "kind"] == "polypeptide(L)"
    assert table.loc["U", "kind"] == "polyribonucleotide"
    assert table.loc["Z", "kind"] == ""


def test_atoms_drop_hydrogens_and_the_second_alternate_location(cif):
    table = mmcif.atoms(cif)
    assert list(table.columns) == mmcif.ATOM_COLUMNS
    assert "H" not in set(table["element"])
    ca = table[(table["atom"] == "CA") & (table["resnum"] == 701)]
    assert len(ca) == 1
    assert ca.iloc[0]["x"] == 3.0


def test_residue_numbers_are_the_author_ones_as_integers(cif):
    table = mmcif.atoms(cif)
    assert set(table.loc[table["chain"] == "X", "resnum"]) == {700, 701}
    assert table["resnum"].dtype.kind == "i"


def test_an_atom_without_a_residue_number_is_dropped(cif):
    table = mmcif.atoms(cif)
    assert "Z" not in set(table["chain"])


def test_gzipped_input_reads_the_same(cif, tmp_path):
    gz = tmp_path / "test.cif.gz"
    with gzip.open(gz, "wt") as handle:
        handle.write(CIF)
    assert mmcif.atoms(gz).equals(mmcif.atoms(cif))


def test_nearest_is_the_minimum_over_targets_and_survives_chunking():
    points = np.array([[0.0, 0, 0], [10.0, 0, 0]])
    targets = np.array([[3.0, 0, 0], [12.0, 0, 0], [100.0, 0, 0]])
    assert mmcif.nearest(points, targets).tolist() == [3.0, 2.0]
    many = np.arange(2000, dtype=float).reshape(-1, 1) * np.array([[1.0, 0, 0]])
    assert mmcif.nearest(many, targets)[1999] == pytest.approx(1899.0)


def test_nearest_with_no_targets_is_nan():
    assert np.isnan(mmcif.nearest(np.zeros((2, 3)), np.zeros((0, 3)))).all()


def test_a_file_without_atoms_is_refused(tmp_path):
    path = tmp_path / "empty.cif"
    path.write_text("data_X\n#\n")
    with pytest.raises(SystemExit, match="no _atom_site"):
        mmcif.atoms(path)


B_FACTOR_CIF = """data_B
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
ATOM 1 C CA . ALA X 1 0.0 0.0 0.0 42.5 10 ALA
ATOM 2 P P . U U 2 5.0 0.0 0.0 122.0 48 U
#
"""


def test_b_factors_are_read_when_the_file_has_them(tmp_path):
    path = tmp_path / "b.cif"
    path.write_text(B_FACTOR_CIF)
    table = mmcif.atoms(path)
    assert list(table["b_factor"]) == [42.5, 122.0]


def test_b_factors_are_missing_rather_than_fatal(tmp_path):
    path = tmp_path / "no_b.cif"
    path.write_text(CIF)
    table = mmcif.atoms(path)
    assert table["b_factor"].isna().all()
