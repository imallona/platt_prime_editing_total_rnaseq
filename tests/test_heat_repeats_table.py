"""The tracked HEAT repeat table against Cretu et al. 2016, Supplemental Data S1."""

import os

import pandas as pd
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_config():
    with open(os.path.join(REPO, "config", "config.yaml")) as handle:
        return yaml.safe_load(handle)


def repeats():
    path = os.path.join(REPO, load_config()["structure"]["heat_repeats"])
    return pd.read_table(path, keep_default_na=False)


def repeat_of(table, residue):
    hit = table[(table["start"] <= residue) & (table["end"] >= residue)]
    return int(hit["repeat"].iloc[0]) if len(hit) else None


def test_twenty_contiguous_repeats_over_the_published_span():
    table = repeats()
    assert list(table["repeat"]) == list(range(1, 21))
    assert (table["start"].iloc[0], table["end"].iloc[-1]) == (491, 1276)
    assert (table["start"].iloc[1:].to_numpy() == table["end"].iloc[:-1].to_numpy() + 1).all()


def test_ranges_printed_in_the_supplement():
    table = repeats().set_index("repeat")
    printed = {2: (528, 567), 4: (606, 640), 7: (721, 758), 8: (759, 802), 12: (922, 967)}
    for number, span in printed.items():
        assert (table.loc[number, "start"], table.loc[number, "end"]) == span


def test_regions_are_repeats_4_to_7_and_9_to_12():
    table = repeats()
    assert set(table.loc[table["region"] == "HEAT 4-7", "repeat"]) == {4, 5, 6, 7}
    assert set(table.loc[table["region"] == "HEAT 9-12", "repeat"]) == {9, 10, 11, 12}
    assert set(table.loc[~table["repeat"].between(4, 12) | (table["repeat"] == 8), "region"]) == {""}


def test_the_config_window_is_the_span_of_repeats_4_to_7():
    table = repeats()
    inside = table[table["region"] == "HEAT 4-7"]
    window = load_config()["sf3b1"]["windows"]["heat_4_7"]
    assert window == [int(inside["start"].min()), int(inside["end"].max())] == [606, 758]


def test_residues_of_the_literature_fall_in_their_repeats():
    table = repeats()
    expected = {700: 6, 741: 7, 833: 9, 902: 11, 957: 12, 641: 5, 802: 8}
    assert {residue: repeat_of(table, residue) for residue in expected} == expected
