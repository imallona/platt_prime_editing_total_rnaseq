"""Every directory() output on scratch is covered by the hollow-directory check.

An existing directory is an existing output to Snakemake, and the purge empties
directories without removing them. The check in check_hollow_directories.py is
the guard; this keeps its pattern list in step with the rules, so a directory
output added later is either put on the list or moved off scratch.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import check_hollow_directories as chd  # noqa: E402

# The argument is itself a call, so the match runs to the first "))".
DIRECTORY = re.compile(r"directory\((.*?\))\)")

# Every directory() output in the rules, with why it needs no scratch check or
# which pattern covers it. A new one has to be added here on purpose.
ALLOWED = {
    'op.join(RESOURCES, "openbis", "{permid}")': "openbis payload",
    'op.join(PREP_DIR, "{prep_set}", "{sample}")': "rMATS prep",
    'op.join(UVEAL_DIR, "junctions")': "uveal junctions",
    'results("reports", "multiqc_data")': "durable: reports",
    'results("qc", "multiqc_star_logs")': "temp, read by its own rule only",
    'op.join(SASHIMI_DIR, "{contrast}", "{event}_plots")': "durable: splicing/sashimi",
}


def declared_directory_outputs():
    found = set()
    for path in sorted((ROOT / "workflow" / "rules").glob("*.smk")):
        for line in path.read_text().splitlines():
            if line.lstrip().startswith("#"):
                continue
            for match in DIRECTORY.findall(line):
                found.add(match.strip())
    return found


def test_every_directory_output_is_accounted_for():
    assert declared_directory_outputs() == set(ALLOWED)


def test_every_scratch_directory_output_has_a_check_pattern():
    covered = {role for role in ALLOWED.values()
               if not role.startswith(("durable", "temp"))}
    assert covered <= set(chd.PATTERNS), covered - set(chd.PATTERNS)


def write_config(path, root):
    path.write_text(
        f"paths:\n  resources: {root}/resources\n  scratch: {root}/scratch\n"
        f"  results: {root}/results\n  logs: x\n")
    return path


def test_an_emptied_directory_is_reported_and_a_filled_one_is_not(tmp_path):
    config = write_config(tmp_path / "c.yaml", tmp_path)
    preps = tmp_path / "scratch" / "splicing" / "rmats_prep" / "all_reads"
    hollow = preps / "d6_A3_r1"
    hollow.mkdir(parents=True)
    filled = preps / "d6_A3_r2"
    filled.mkdir()
    (filled / "2026-09-04.rmats").write_text("x")
    junctions = tmp_path / "resources" / "literature" / "uveal" / "junctions"
    junctions.mkdir(parents=True)
    found = chd.hollow_directories(str(config))
    assert found == [("rMATS prep", str(hollow)),
                     ("uveal junctions", str(junctions))]


def test_the_pattern_list_names_only_directory_outputs():
    """A file output rebuilds on its own; only directory() outputs need this."""
    covered = {role for role in ALLOWED.values()
               if not role.startswith(("durable", "temp"))}
    assert set(chd.PATTERNS) == covered


def test_a_nested_file_counts_as_filled(tmp_path):
    config = write_config(tmp_path / "c.yaml", tmp_path)
    payload = tmp_path / "resources" / "openbis" / "20260728000142300-397753"
    (payload / "raw_data").mkdir(parents=True)
    (payload / "raw_data" / "a.fastq.gz").write_text("x")
    assert chd.hollow_directories(str(config)) == []


def test_the_exit_code_says_whether_anything_was_found(tmp_path, capsys):
    config = write_config(tmp_path / "c.yaml", tmp_path)
    assert chd.main(["--config", str(config)]) == 0
    (tmp_path / "resources" / "literature" / "uveal" / "junctions").mkdir(parents=True)
    assert chd.main(["--config", str(config)]) == 1
    out = capsys.readouterr().out
    assert "rm -rf" in out and "uveal junctions" in out


def test_the_euler_paths_expand_the_user(tmp_path, monkeypatch):
    monkeypatch.setenv("USER", "someone")
    filled = chd.roots(str(ROOT / "config" / "config.euler.yaml"))
    assert "$USER" not in filled["scratch"]
    assert "someone" in filled["scratch"]
