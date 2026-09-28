"""library_psi.py on two contrasts that share their control libraries."""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
SCRIPT = SCRIPTS / "library_psi.py"
sys.path.insert(0, str(SCRIPTS))

import library_psi as lp  # noqa: E402
import rmats_tables as rt  # noqa: E402

COLUMNS = ["ID", "GeneID", "geneSymbol", "chr", "strand", "exonStart_0base", "exonEnd",
           "upstreamES", "upstreamEE", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2",
           "SJC_SAMPLE_2", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference"]


def row(event_id, start, test_psi, control_psi):
    return [event_id, "ENSG1", "AAA", "chr1", "+", str(start), str(start + 50), "10", "20",
            "9,9,9", "1,1,1", "9,9", "1,1", "0.01", "0.01", test_psi, control_psi, "0.1"]


def write_mats(root, contrast, rows):
    path = root / "all_reads" / contrast / "SE.MATS.JC.txt"
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=COLUMNS).to_csv(path, sep="\t", index=False)
    return path


def key_of(rows):
    return list(rt.event_key(pd.DataFrame(rows, columns=COLUMNS)))


# Event at 100 is called in both edits, the one at 300 in K700E only.
K700E = [row("1", 100, "0.9,0.8,NA", "0.2,0.3"), row("2", 300, "0.5,0.5,0.5", "0.1,0.1")]
W658C = [row("1", 100, "0.7,0.6,0.6", "0.2,0.3"), row("2", 300, "0.4,0.4,0.4", "0.1,0.1")]
BACKGROUND = [row("2", 300, "0.4,0.4,0.4", "0.1,0.1")]


def prepare(tmp_path, background_calls=False):
    paths = [write_mats(tmp_path, "K700E_vs_intergenic", K700E),
             write_mats(tmp_path, "W658C_vs_intergenic", W658C),
             write_mats(tmp_path, "chr10_vs_chr6a", BACKGROUND)]
    keys = key_of(K700E)
    calls = [("K700E_vs_intergenic", keys[0]), ("W658C_vs_intergenic", keys[0]),
             ("K700E_vs_intergenic", keys[1])]
    if background_calls:
        calls.append(("chr10_vs_chr6a", keys[1]))
    events = pd.DataFrame([{"read_set": "all_reads", "contrast": c, "event": "SE", "key": k,
                            "event_id": 1, "gene_id": "ENSG1", "gene_name": "AAA",
                            "delta_psi": 0.3, "refiltered_fdr": 0.01, "informative": 30}
                           for c, k in calls])
    events_path = tmp_path / "events.tsv"
    events.to_csv(events_path, sep="\t", index=False)
    members = pd.DataFrame(
        [("K700E_vs_intergenic", "test", s) for s in ("k1", "k2", "k3")]
        + [("K700E_vs_intergenic", "control", s) for s in ("c1", "c2")]
        + [("W658C_vs_intergenic", "test", s) for s in ("w1", "w2", "w3")]
        + [("W658C_vs_intergenic", "control", s) for s in ("c1", "c2")]
        + [("chr10_vs_chr6a", "test", s) for s in ("x1", "x2", "x3")]
        + [("chr10_vs_chr6a", "control", s) for s in ("y1", "y2")],
        columns=["contrast", "role", "sample_id"])
    members_path = tmp_path / "contrasts.tsv"
    members.to_csv(members_path, sep="\t", index=False)
    return events_path, members_path, paths, keys


def run(tmp_path, min_edits=2, background_calls=False):
    events, members, paths, keys = prepare(tmp_path, background_calls)
    output = tmp_path / "psi.tsv"
    subprocess.run([sys.executable, str(SCRIPT), "--events", str(events),
                    "--contrasts", str(members), "--mats", *map(str, paths),
                    "--min-edits", str(min_edits), "--background", "chr10_vs_chr6a",
                    "--output", str(output)],
                   check=True, capture_output=True, text=True, cwd=SCRIPTS)
    return pd.read_table(output), keys


def test_only_recurrent_events_are_kept(tmp_path):
    psi, keys = run(tmp_path)
    assert set(psi["key"]) == {keys[0]}


def test_a_lower_threshold_keeps_the_single_edit_event(tmp_path):
    psi, keys = run(tmp_path, min_edits=1)
    assert set(psi["key"]) == set(keys)


def test_the_background_contrast_does_not_count_toward_recurrence(tmp_path):
    psi, keys = run(tmp_path, background_calls=True)
    assert keys[1] not in set(psi["key"])


def test_every_library_once(tmp_path):
    psi, _ = run(tmp_path)
    assert sorted(psi["sample_id"]) == ["c1", "c2", "k1", "k2", "k3", "w1", "w2", "w3"]


def test_values_follow_the_contrasts_table_order(tmp_path):
    psi, _ = run(tmp_path)
    value = psi.set_index("sample_id")["psi"]
    assert value["k1"] == pytest.approx(0.9)
    assert value["k2"] == pytest.approx(0.8)
    assert value["w1"] == pytest.approx(0.7)
    assert value["c2"] == pytest.approx(0.3)


def test_a_library_without_reads_is_missing(tmp_path):
    psi, _ = run(tmp_path)
    assert pd.isna(psi.set_index("sample_id").loc["k3", "psi"])


def test_the_background_libraries_are_left_out(tmp_path):
    psi, _ = run(tmp_path, min_edits=1)
    assert not set(psi["sample_id"]) & {"x1", "y1"}


def test_gene_and_class_are_carried(tmp_path):
    psi, _ = run(tmp_path)
    assert set(psi["gene_name"]) == {"AAA"}
    assert set(psi["event"]) == {"SE"}


def test_recurrence_counts_contrasts_not_rows():
    events = pd.DataFrame({"contrast": ["A", "A", "B", "chr10_vs_chr6a"],
                           "key": ["k", "k", "j", "j"]})
    assert lp.recurrent_keys(events, 2, "chr10_vs_chr6a") == set()
    assert lp.recurrent_keys(events, 1, "chr10_vs_chr6a") == {"k", "j"}
