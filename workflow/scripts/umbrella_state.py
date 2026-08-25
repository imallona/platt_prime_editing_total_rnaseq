"""Print the umbrella metadata route and whether the tables are already there.

slurm/04 uses this to decide whether a GitHub token is needed. The tables are
outputs of fetch_umbrella_metadata, so a copy already on scratch means the rule
does not run and no credential is wanted.

Writes two words: the route, and yes or no.
"""

import os.path as op
from pathlib import Path

import yaml

BASE = "config/config.yaml"
EULER = "config/config.euler.yaml"


def state(base_path=BASE, euler_path=EULER):
    base = yaml.safe_load(Path(base_path).read_text())
    euler = yaml.safe_load(Path(euler_path).read_text())
    pin = base.get("umbrella_metadata", {})
    root = op.expandvars(euler["paths"]["resources"])
    directory = op.join(root, "umbrella_metadata", pin.get("commit", "")[:8])
    files = pin.get("files", {})
    present = bool(files) and all(
        op.exists(op.join(directory, op.basename(entry["path"])))
        for entry in files.values())
    return pin.get("how", "git"), present


def main():
    how, present = state()
    print(how, "yes" if present else "no")


if __name__ == "__main__":
    main()
