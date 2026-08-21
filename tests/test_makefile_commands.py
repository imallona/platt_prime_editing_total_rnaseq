"""Every Makefile target must produce a command line Snakemake can parse.

Three flags caused the same failure three times: --config, --configfile and
--resources each take one or more values and swallow any following token that
does not start with a dash. A target name placed after one of them is read as
another value, and the error surfaces as an argparse traceback rather than
anything mentioning the target.

The rule these tests enforce: targets come before the greedy flags.
"""

import importlib.util
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

# Flags declared with nargs="+" or "*" in Snakemake's CLI.
GREEDY = {
    "--config", "--configfile", "--configfiles", "--resources", "--res",
    "--set-resources", "--set-threads", "--default-resources",
    "--set-scatter", "--omit-from", "--until", "--allowed-rules",
}

TARGETS = [
    "dry", "prototype", "euler", "euler-dry", "euler-prototype",
    "euler-download", "euler-download-prototype", "euler-probe", "euler-envs",
]


# The variable assignments a target is given on the make command line, for the
# cases where the assignment is what changes the ordering.
VARIANTS = {
    "euler": ["TARGETS=splicing_all sashimi_all"],
    "euler-dry": ["TARGETS=splicing_all sashimi_all", "FULL=1"],
}


def snakemake_argv(target, extra=()):
    """The snakemake command `make -n <target>` would run, as a token list.

    The recipe is a chain of shell commands joined by &&, and the conda activate
    step mentions snakemake too, so the last segment that starts with the
    snakemake binary is the one wanted.
    """
    result = subprocess.run(["make", "-n", target, *extra], cwd=ROOT,
                            capture_output=True, text=True, timeout=120)
    text = result.stdout.replace("\\\n", " ")
    for line in text.splitlines():
        for segment in reversed(line.split("&&")):
            tokens = segment.split()
            if tokens and tokens[0] == "snakemake":
                return tokens
    return None


@pytest.mark.parametrize("target", TARGETS)
def test_targets_come_before_greedy_flags(target):
    argv = snakemake_argv(target)
    if argv is None:
        pytest.skip(f"{target} runs no snakemake command")

    seen_greedy = None
    for token in argv[1:]:
        if token.startswith("-"):
            # any other flag ends the greedy one's run of values
            seen_greedy = token if token in GREEDY else None
            continue
        if seen_greedy is None:
            continue
        # a bare word after a greedy flag is read as one of its values. Values
        # look like key=value or a path; anything else is a target in the wrong
        # place.
        if "=" not in token and not token.endswith((".yaml", ".txt", ".tsv")):
            pytest.fail(
                f"{target}: '{token}' follows {seen_greedy}, which takes "
                f"multiple values and will swallow it. Move targets before "
                f"the greedy flags.\n  {' '.join(argv)}")


HAS_SLURM_PLUGIN = importlib.util.find_spec(
    "snakemake_executor_plugin_slurm") is not None


@pytest.mark.parametrize("target", TARGETS)
def test_command_parses(target):
    """Snakemake itself must accept the arguments, whatever it then does.

    Targets that select the slurm executor register their flags only when the
    plugin is installed, so they are skipped in an environment without it. The
    ordering test above still covers them everywhere.
    """
    argv = snakemake_argv(target)
    if argv and "--profile" in argv and not HAS_SLURM_PLUGIN:
        pytest.skip("snakemake-executor-plugin-slurm not installed here")
    if argv is None:
        pytest.skip(f"{target} runs no snakemake command")

    result = subprocess.run(
        argv + ["--dry-run"],
        cwd=ROOT, capture_output=True, text=True, timeout=300)
    combined = result.stdout + result.stderr
    for marker in ("ValueError", "dictionary update sequence",
                   "Unparsable value", "unrecognized arguments",
                   "expected one argument"):
        assert marker not in combined, (
            f"{target}: argument parsing failed on {marker}\n"
            f"  {' '.join(argv)}\n{combined[-1200:]}")


@pytest.mark.parametrize("target,assignment",
                         [(t, a) for t, v in VARIANTS.items() for a in v])
def test_a_variable_assignment_keeps_the_ordering(target, assignment):
    """TARGETS is where a target goes; EXTRA carries --config and is not.

    slurm/03_splicing_rerun.sh passes TARGETS, so a target placed after
    --config or --resources would be read as one of their values.
    """
    argv = snakemake_argv(target, [assignment])
    if argv is None:
        pytest.skip(f"{target} runs no snakemake command")

    seen_greedy = None
    for token in argv[1:]:
        if token.startswith("-"):
            seen_greedy = token if token in GREEDY else None
            continue
        if seen_greedy is None:
            continue
        if "=" not in token and not token.endswith((".yaml", ".txt", ".tsv")):
            pytest.fail(
                f"{target} {assignment}: '{token}' follows {seen_greedy}.\n"
                f"  {' '.join(argv)}")
