"""Directories Snakemake would take as done that the scratch purge has emptied.

Scratch deletes files older than 15 days and leaves their directories. A rule
whose output is a `directory()` then sees an existing output and does not run,
and the first rule to read the directory fails instead. Both STAR indices were
found that way on 2026-09-04 and every first pass failed on them.

This walks every such directory the workflow declares on scratch and reports
the ones that exist with no regular file inside. It runs before the plan is
made, so the driver refuses rather than a compute job.

The list of patterns is the one place that knows which outputs these are;
tests/test_directory_outputs.py checks it against the rules.
"""

import argparse
import glob
import os
import os.path as op
import sys

import yaml

# Role -> pattern under the configured roots. `{resources}`, `{scratch}` and
# `{results}` are filled from config paths. A pattern with wildcards names
# every instance of a rule's directory output.
# The STAR indices are not here: their rules declare SAindex, a file, so an
# emptied index is a missing output and Snakemake rebuilds it unasked.
PATTERNS = {
    "openbis payload": "{resources}/openbis/*",
    "rMATS prep": "{scratch}/splicing/rmats_prep/*/*",
    "uveal junctions": "{resources}/literature/uveal/junctions",
}


def roots(config_path):
    with open(config_path) as handle:
        paths = yaml.safe_load(handle)["paths"]
    return {key: op.expandvars(paths[key])
            for key in ("resources", "scratch", "results")}


def has_a_file(directory):
    for _, _, files in os.walk(directory):
        if files:
            return True
    return False


def hollow_directories(config_path):
    """(role, path) for every declared directory that exists with no file."""
    filled = roots(config_path)
    found = []
    for role, pattern in PATTERNS.items():
        for path in sorted(glob.glob(pattern.format(**filled))):
            if op.isdir(path) and not has_a_file(path):
                found.append((role, path))
    return found


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    found = hollow_directories(args.config)
    if not found:
        print("no emptied directory output on scratch")
        return 0
    print("directories Snakemake would take as done, emptied by the purge:")
    for role, path in found:
        print(f"  {role}: {path}")
    print("delete them so the rule that writes them runs again:")
    print("  rm -rf " + " ".join(path for _, path in found))
    return 1


if __name__ == "__main__":
    sys.exit(main())
