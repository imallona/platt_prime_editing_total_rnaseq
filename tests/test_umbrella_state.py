"""Tests for umbrella_state.py.

slurm/04 asks for a GitHub token only when the umbrella tables are absent. They
are outputs of fetch_umbrella_metadata, so a copy already on scratch means the
rule does not run and no credential is wanted. Getting that backwards refused
two submissions on 2026-08-25, jobs 11745054 and 11747947.
"""

import os.path as op
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import umbrella_state as us  # noqa: E402


def euler_config(tmp_path, resources):
    """The Euler overlay with its resources root pointed somewhere writable."""
    euler = yaml.safe_load((ROOT / "config" / "config.euler.yaml").read_text())
    euler["paths"]["resources"] = str(resources)
    path = tmp_path / "euler.yaml"
    path.write_text(yaml.safe_dump(euler))
    return str(path)


def pin():
    return yaml.safe_load((ROOT / "config" / "config.yaml").read_text())[
        "umbrella_metadata"]


def place_tables(resources):
    directory = Path(resources) / "umbrella_metadata" / pin()["commit"][:8]
    directory.mkdir(parents=True)
    for entry in pin()["files"].values():
        (directory / op.basename(entry["path"])).write_text("stand-in")
    return directory


def test_absent_tables_are_reported_absent(tmp_path):
    resources = tmp_path / "resources"
    resources.mkdir()
    how, present = us.state(euler_path=euler_config(tmp_path, resources))
    assert present is False
    assert how == pin()["how"]


def test_tables_on_disk_are_found(tmp_path):
    resources = tmp_path / "resources"
    resources.mkdir()
    place_tables(resources)
    _, present = us.state(euler_path=euler_config(tmp_path, resources))
    assert present is True


def test_one_missing_table_is_not_enough(tmp_path):
    """Both are inputs to the report, so a partial copy has to count as absent."""
    resources = tmp_path / "resources"
    resources.mkdir()
    directory = place_tables(resources)
    next(directory.glob("*.tsv")).unlink()
    _, present = us.state(euler_path=euler_config(tmp_path, resources))
    assert present is False


def test_the_directory_carries_the_commit(tmp_path):
    """A new pin is a new directory, so old tables do not answer for it."""
    resources = tmp_path / "resources"
    resources.mkdir()
    wrong = resources / "umbrella_metadata" / "0000000"
    wrong.mkdir(parents=True)
    for entry in pin()["files"].values():
        (wrong / op.basename(entry["path"])).write_text("stand-in")
    _, present = us.state(euler_path=euler_config(tmp_path, resources))
    assert present is False


def test_the_script_prints_two_words(capsys):
    us.main()
    printed = capsys.readouterr().out.split()
    assert len(printed) == 2
    assert printed[1] in ("yes", "no")
