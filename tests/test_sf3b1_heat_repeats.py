"""Pairing helices into HEAT repeats, on a toy solenoid with known answers.

Forty helices of 16 residues alternate direction along x, 20 residues apart,
laid out so that H4 starts at 606 and Seiler's anchors fall in H9, H11 and
H12. One helix is split at a kink, one is split into two parallel pieces, and
one extra helix sits before H1 and one after H20.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import mmcif  # noqa: E402
import sf3b1_heat_repeats as hr  # noqa: E402

LENGTH = 16
SPACING = 20
FIRST = 606 - 6 * SPACING


def helix_starts():
    return [FIRST - SPACING] + [FIRST + i * SPACING for i in range(40)] + [FIRST + 40 * SPACING]


def fragments():
    rows = []
    for k, start in enumerate(helix_starts()):
        end = start + LENGTH - 1
        if k == 9:
            rows += [(start, start + 4), (start + 6, end)]
        elif k == 13:
            rows += [(start, start + 7), (start + 9, end)]
        else:
            rows.append((start, end))
    return rows


def write_cif(path, drop_helix=None):
    lines = ["data_toy", "loop_", "_entity.id", "_entity.pdbx_description",
             "1 'Splicing factor 3B subunit 1'", "2 'pre-mRNA intron'", "#",
             "loop_", "_entity_poly.entity_id", "_entity_poly.type",
             "1 polypeptide(L)", "2 polyribonucleotide", "#",
             "loop_", "_struct_asym.id", "_struct_asym.entity_id", "A 1", "E 2", "#",
             "loop_", "_struct_conf.conf_type_id", "_struct_conf.id",
             "_struct_conf.beg_label_asym_id", "_struct_conf.beg_auth_seq_id",
             "_struct_conf.end_label_asym_id", "_struct_conf.end_auth_seq_id"]
    for i, (start, end) in enumerate(fragments()):
        if drop_helix is not None and start == helix_starts()[drop_helix]:
            continue
        lines.append(f"HELX_P HELX{i} A {start} A {end}")
    lines += ["#", "loop_", "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
              "_atom_site.label_atom_id", "_atom_site.label_alt_id",
              "_atom_site.label_comp_id", "_atom_site.label_asym_id",
              "_atom_site.label_entity_id", "_atom_site.label_seq_id", "_atom_site.Cartn_x",
              "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.auth_seq_id",
              "_atom_site.auth_comp_id"]
    n = 0
    for k, start in enumerate(helix_starts()):
        for j in range(LENGTH):
            n += 1
            x = 1.5 * j if k % 2 == 0 else 1.5 * (LENGTH - 1 - j)
            lines.append(f"ATOM {n} C CA . ALA A 1 {start + j} {x:.3f} {10.0 * k:.3f} 0.000 "
                         f"{start + j} ALA")
    lines.append("#")
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def toy(tmp_path):
    path = tmp_path / "toy.cif"
    write_cif(path)
    return path


def test_the_helix_reader_returns_author_ranges(toy):
    helices = mmcif.helices(toy)
    assert list(helices.columns) == ["chain", "start", "end"]
    assert len(helices) == len(fragments())
    assert helices["start"].iloc[0] == FIRST - SPACING


def test_twenty_repeats_with_h4_at_the_anchor_and_the_split_helices_joined(toy):
    table, before, after = hr.repeats_of(toy)
    assert len(table) == 20
    assert table.loc[table["repeat"] == 4, "start"].item() == 606
    assert (table["cosine"] < 0).all()
    starts = helix_starts()
    assert table.loc[table["repeat"] == 5, "start"].item() == starts[9]
    assert table.loc[table["repeat"] == 5, "helix_a_end"].item() == starts[9] + LENGTH - 1
    assert table.loc[table["repeat"] == 7, "start"].item() == starts[13]
    assert before == [(starts[0], starts[0] + LENGTH - 1)]
    assert after == [(starts[41], starts[41] + LENGTH - 1)]


def test_regions_follow_the_hotspot_papers(toy):
    table, _, _ = hr.repeats_of(toy)
    assert set(table.loc[table["repeat"].between(4, 7), "region"]) == {"HEAT 4-7"}
    assert set(table.loc[table["repeat"].between(9, 12), "region"]) == {"HEAT 9-12"}
    assert set(table.loc[~table["repeat"].between(4, 12), "region"]) == {""}


def test_a_missing_helix_breaks_the_pairing_and_is_refused(tmp_path):
    path = tmp_path / "gap.cif"
    write_cif(path, drop_helix=30)
    with pytest.raises(SystemExit, match="antiparallel|anchors"):
        hr.repeats_of(path)


def test_anchors_are_checked(toy):
    table, _, _ = hr.repeats_of(toy)
    with pytest.raises(SystemExit, match="anchors disagree"):
        hr.check_repeats(table, anchors={833: 10})


def test_main_writes_the_table_with_the_entry(toy, tmp_path):
    out = tmp_path / "heat.tsv"
    hr.main(["--cif", str(toy), "--entry", "TOY", "--output", str(out)])
    table = pd.read_table(out)
    assert list(table.columns[:4]) == ["entry", "repeat", "start", "end"]
    assert set(table["entry"]) == {"TOY"}
