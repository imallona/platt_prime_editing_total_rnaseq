"""Tests for fetch_pinned_files.py.

A commit fixes the content it names, so a hash mismatch means the pin and the
recorded hash disagree about which file this is. These check that it fails
rather than writing the file, and that a branch name is refused as a pin.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import fetch_pinned_files as fp  # noqa: E402

COMMIT = "47ac38c984a5812e4069a01510a273b1f951c186"
PAYLOAD = b"variant\tlfc\nK700E\t-4.61\n"
DIGEST = fp.sha256(PAYLOAD)


CLONE = ["--how", "git", "--ssh-url", "git@github.com:owner/name.git"]


def argv(tmp_path, digest=DIGEST, commit=COMMIT, how=CLONE):
    return ["--repo", "owner/name", "--commit", commit,
            "--file", f"data/table.tsv={digest}={tmp_path / 'table.tsv'}"] + how


def stub(monkeypatch, payload=PAYLOAD):
    monkeypatch.setattr(fp, "token", lambda: "a-token")
    monkeypatch.setattr(fp, "fetch",
                        lambda repo, commit, path, credential: payload)
    monkeypatch.setattr(fp, "fetch_by_git",
                        lambda url, commit, paths:
                        {path: payload for path in paths})


def test_a_matching_file_is_written(tmp_path, monkeypatch):
    stub(monkeypatch)
    fp.main(argv(tmp_path))
    assert (tmp_path / "table.tsv").read_bytes() == PAYLOAD


def test_a_hash_mismatch_fails_and_writes_nothing(tmp_path, monkeypatch):
    stub(monkeypatch, payload=PAYLOAD + b"tampered\n")
    with pytest.raises(SystemExit) as raised:
        fp.main(argv(tmp_path))
    assert "disagree about which file" in str(raised.value)
    assert not (tmp_path / "table.tsv").exists()


def test_a_branch_name_is_not_a_pin(tmp_path, monkeypatch):
    stub(monkeypatch)
    with pytest.raises(SystemExit) as raised:
        fp.main(argv(tmp_path, commit="main"))
    assert "does not pin the content" in str(raised.value)


def test_a_short_sha_is_not_a_pin(tmp_path, monkeypatch):
    stub(monkeypatch)
    with pytest.raises(SystemExit) as raised:
        fp.main(argv(tmp_path, commit=COMMIT[:8]))
    assert "40 character commit" in str(raised.value)


def test_the_api_route_says_where_to_get_a_token(tmp_path, monkeypatch):
    monkeypatch.setattr(fp, "token", lambda: "")
    with pytest.raises(SystemExit) as raised:
        fp.main(argv(tmp_path, how=["--how", "api"]))
    assert "GH_TOKEN" in str(raised.value)
    assert "--how git" in str(raised.value)


def test_the_git_route_ignores_a_token_in_the_environment(tmp_path, monkeypatch):
    """The route comes from the config, so an ambient variable changes nothing."""
    monkeypatch.setenv("GH_TOKEN", "should-not-be-used")
    used = []
    monkeypatch.setattr(fp, "fetch", lambda *a, **k: used.append("api") or PAYLOAD)
    monkeypatch.setattr(fp, "fetch_by_git",
                        lambda url, commit, paths:
                        used.append("git") or {p: PAYLOAD for p in paths})
    fp.main(argv(tmp_path))
    assert used == ["git"]


def test_the_git_route_needs_its_url(tmp_path, monkeypatch):
    with pytest.raises(SystemExit) as raised:
        fp.main(argv(tmp_path, how=["--how", "git"]))
    assert "--ssh-url" in str(raised.value)


def test_the_fetch_asks_for_the_commit_not_a_branch(monkeypatch):
    """A branch can move or be merged away; the commit is what was pinned."""
    calls = []
    monkeypatch.setattr(fp, "git", lambda *a, **k: calls.append(a) or type(
        "R", (), {"stdout": PAYLOAD})())
    monkeypatch.setattr(fp.shutil, "rmtree", lambda *a, **k: None)
    fp.fetch_by_git("git@github.com:owner/name.git", COMMIT, ["data/table.tsv"])
    fetched = next(a for a in calls if a[0] == "fetch")
    assert COMMIT in fetched
    assert not any("clone" in a[0] for a in calls)


def test_the_environment_token_wins_over_the_cli(monkeypatch):
    """A batch job inherits the variable; gh is not on every node."""
    monkeypatch.setenv("GH_TOKEN", "from-the-environment")
    assert fp.token() == "from-the-environment"


def test_the_configured_pin_matches_the_recorded_hashes():
    """The config is the pin, so its shape is part of the contract."""
    import yaml

    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    pin = config["umbrella_metadata"]
    assert len(pin["commit"]) == 40
    assert set(pin["files"]) == {"fitness", "mixscape_summary", "amplicons"}
    for entry in pin["files"].values():
        assert len(entry["sha256"]) == 64
        assert entry["path"].startswith("data/")


def test_the_configured_route_is_complete():
    """A half-configured route fails at run time rather than at parse time."""
    import yaml

    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    pin = config["umbrella_metadata"]
    # api, because a compute node reaches GitHub over https and not over ssh.
    assert pin["how"] == "api"
    assert pin["ssh_url"].endswith(".git")


def test_a_new_pin_writes_to_a_new_path():
    """The Makefile runs with --rerun-triggers mtime, so params refetch nothing.

    The commit is in the output path instead, which makes a changed pin a file
    that does not exist yet.
    """
    text = (ROOT / "workflow" / "rules" / "single_cell.smk").read_text()
    assert 'commit = UMBRELLA.get("commit", "unpinned")[:8]' in text
    assert "op.join(METADATA_DIR, commit," in text

    triggers = (ROOT / "Makefile").read_text()
    assert "--rerun-triggers mtime" in triggers


def test_every_configured_file_becomes_an_output():
    """Adding a table is a config entry, not a rule edit."""
    text = (ROOT / "workflow" / "rules" / "single_cell.smk").read_text()
    assert "**umbrella_outputs()," in text
    assert 'for name in UMBRELLA.get("files", {})' in text


def test_the_provenance_stamp_links_the_commit():
    """A reader has to be able to reach the exact bytes the report used."""
    import os.path
    import yaml

    source = (ROOT / "workflow" / "rules" / "common.smk").read_text()
    body = source[source.index("def pinned_provenance"):
                  source.index("def report_version")]
    namespace = {"op": os.path}
    exec(body, namespace)  # noqa: S102

    config = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    stamp = namespace["pinned_provenance"](config["umbrella_metadata"], "fitness")
    commit = config["umbrella_metadata"]["commit"]
    assert f"/blob/{commit}/" in stamp
    # A branch name here would drift away from what was read.
    assert "/blob/main/" not in stamp
    assert stamp.startswith("[paired_lfc_results.tsv](https://github.com/")


def test_an_unpinned_config_says_unknown_rather_than_a_broken_link():
    import os.path

    source = (ROOT / "workflow" / "rules" / "common.smk").read_text()
    body = source[source.index("def pinned_provenance"):
                  source.index("def report_version")]
    namespace = {"op": os.path}
    exec(body, namespace)  # noqa: S102
    assert namespace["pinned_provenance"]({}, "fitness") == "unknown"
