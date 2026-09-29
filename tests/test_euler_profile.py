"""Node local scratch is requested per rule, so the profile can fall behind the rules.

A rule that writes into $TMPDIR without a --tmp entry in profiles/euler/config.yaml
still runs, and fails only when a co-tenant fills the node's disk.
"""

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
RULES_DIR = ROOT / "workflow" / "rules"
PROFILE = ROOT / "profiles" / "euler" / "config.yaml"

RULE_HEADER = re.compile(r"^(?:rule|checkpoint)\s+(\w+):")


def rules_using_tmpdir():
    """Rule names whose body mentions TMPDIR, across every .smk file."""
    found = set()
    for path in sorted(RULES_DIR.glob("*.smk")):
        current = None
        for line in path.read_text().splitlines():
            header = RULE_HEADER.match(line)
            if header:
                current = header.group(1)
            elif current and "TMPDIR" in line:
                found.add(current)
    return found


def rules_requesting_tmp():
    """Rule names whose slurm_extra carries a --tmp request."""
    profile = yaml.safe_load(PROFILE.read_text())
    return {
        rule
        for rule, resources in profile["set-resources"].items()
        if "--tmp=" in str(resources.get("slurm_extra", ""))
    }


def test_every_rule_using_node_scratch_requests_it():
    assert rules_using_tmpdir() == rules_requesting_tmp()


def test_requested_sizes_fit_the_smallest_node():
    """842000 MB is the least any normal.4h or normal.24h node advertises."""
    profile = yaml.safe_load(PROFILE.read_text())
    for rule, resources in profile["set-resources"].items():
        extra = str(resources.get("slurm_extra", ""))
        for size in re.findall(r"--tmp=(\d+)", extra):
            assert int(size) <= 842000, rule


def test_no_rule_declares_mem_mb():
    """The profile's default mem_mb_per_cpu takes precedence over a rule's mem_mb.

    significant_events declared mem_mb=8000 and was submitted with 4000 MB.
    """
    declared = []
    for path in sorted(RULES_DIR.glob("*.smk")):
        current = None
        for line in path.read_text().splitlines():
            header = RULE_HEADER.match(line)
            if header:
                current = header.group(1)
            elif current and re.match(r"\s+mem_mb\s*=", line):
                declared.append(f"{path.name}:{current}")
    assert not declared, "declare mem_mb_per_cpu instead: " + ", ".join(declared)
