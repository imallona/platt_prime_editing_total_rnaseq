"""Feature counts of mofa_views.py over the fitted edits."""

import sys
from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("sklearn")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import mofa_views as mv  # noqa: E402


@pytest.fixture
def calls(tmp_path):
    de_calls = tmp_path / "de_calls.tsv"
    pd.DataFrame({"gene_id": ["g1", "g1", "g2", "g2"],
                  "edit": ["K700E", "I641I", "K700E", "W658C"]}).to_csv(
        de_calls, sep="\t", index=False)
    events = tmp_path / "events.tsv"
    pd.DataFrame({"key": ["e1", "e1", "e1", "e2"],
                  "contrast": ["K700E_vs_intergenic", "W658C_vs_intergenic",
                               "chr10_vs_chr6a", "I641I_vs_intergenic"]}).to_csv(
        events, sep="\t", index=False)
    return de_calls, events


def test_calls_of_an_edit_outside_the_fit_are_not_counted(calls):
    genes, events = mv.read_calls(*calls, {"K700E", "W658C"})
    assert genes.to_dict() == {"g1": 1, "g2": 2}
    assert events.to_dict() == {"e1": 2}


def test_the_control_contrast_matches_no_edit(calls):
    _, events = mv.read_calls(*calls, {"K700E", "W658C", "I641I"})
    assert events.to_dict() == {"e1": 2, "e2": 1}
