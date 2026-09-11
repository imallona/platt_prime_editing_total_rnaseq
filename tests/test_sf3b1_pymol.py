"""The PyMOL colouring script: every modelled edit gets a coloured, labelled
selection on each entry, and an absent one is a comment rather than a
selection that matches nothing."""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import sf3b1_pymol as sp  # noqa: E402


def placement():
    return pd.DataFrame([
        {"protein_change": "K700E", "position": 700, "heat_4_8": True,
         "modelled_apo": True, "modelled_bound": True},
        {"protein_change": "A1076V", "position": 1076, "heat_4_8": False,
         "modelled_apo": True, "modelled_bound": True},
        {"protein_change": "G241ter", "position": 241, "heat_4_8": False,
         "modelled_apo": False, "modelled_bound": False},
    ])


def test_hotspot_and_other_edits_take_the_two_colours():
    text = sp.script(placement(), "5IFE", "6FF7", (643, 840), "B", "X", ("U", "B"), "U", 394)
    assert f"color {sp.PURPLE}, bound and chain X and resi 700" in text
    assert f"color {sp.GOLD}, bound and chain X and resi 1076" in text
    assert "label bound and chain X and resi 700 and name CA, 'K700E'" in text


def test_an_absent_residue_is_a_comment_not_a_selection():
    text = sp.script(placement(), "5IFE", "6FF7", (643, 840), "B", "X", ("U", "B"), "U", 394)
    assert "# G241ter: not modelled in bound" in text
    assert "resi 241" not in text


def test_both_entries_are_fetched_and_the_branch_point_marked():
    text = sp.script(placement(), "5IFE", "6FF7", (643, 840), "B", "X", ("U", "B"), "U", 394)
    assert "fetch 5IFE, apo" in text and "fetch 6FF7, bound" in text
    assert "chain U and resi 394" in text
    assert "'branch point A'" in text


def repeats():
    return pd.DataFrame([
        {"repeat": 3, "start": 570, "end": 604, "helix_a_start": 570, "region": None},
        {"repeat": 4, "start": 605, "end": 638, "helix_a_start": 605, "region": "HEAT 4-8"},
        {"repeat": 9, "start": 802, "end": 845, "helix_a_start": 802, "region": "HEAT 9-12"},
    ])


def test_hotspot_repeats_tint_the_cartoon_and_every_repeat_is_labelled():
    text = sp.script(placement(), "5IFE", "6FF7", (643, 840), "B", "X", ("U", "B"), "U", 394,
                     repeats())
    assert f"color {sp.REGION_TINTS['HEAT 4-8']}, bound and chain X and resi 605-638" in text
    assert f"color {sp.REGION_TINTS['HEAT 9-12']}, apo and chain B and resi 802-845" in text
    assert "resi 570-604" not in text.split("label")[0].split("color grey80")[1]
    assert "label bound and chain X and resi 570-604 and resi 570 and name CA, 'H3'" in text
    # The cartoon is tinted before the edits are coloured, so an edit keeps its colour.
    assert text.index("resi 605-638") < text.index("resi 700")


def test_main_reads_the_chains_from_the_meta_table(tmp_path):
    table = tmp_path / "p.tsv"
    placement().to_csv(table, sep="\t", index=False)
    meta = tmp_path / "m.tsv"
    pd.DataFrame([{"apo_entry": "5IFE", "bound_entry": "6FF7",
                   "sf3b1_chain_apo": "B", "sf3b1_chain_bound": "X",
                   "rna_chains": "U,B", "branch_chain": "U",
                   "branch_resnum": 394}]).to_csv(meta, sep="\t", index=False)
    heat = tmp_path / "heat.tsv"
    repeats().to_csv(heat, sep="\t", index=False)
    out = tmp_path / "edits.pml"
    sp.main(["--placement", str(table), "--meta", str(meta),
             "--heat-4-8", "643", "840", "--heat-repeats", str(heat), "--output", str(out)])
    text = out.read_text()
    assert "fetch 6FF7, bound" in text and "chain U and resi 394" in text
    assert "'H4'" in text
