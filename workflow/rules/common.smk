"""Sample table loading and the helpers every other rule file uses."""

SAMPLE_TABLE = pd.read_table(config["samples"], dtype=str).set_index(
    "sample_id", drop=False
)
CONDITION_TABLE = pd.read_table(config["conditions"], dtype=str).set_index(
    "condition_id", drop=False
)

def as_bool(value, name):
    """Coerce a config value that may have arrived from the command line.

    --config priority_only=false passes the string "false", which is truthy in
    Python, so a bare truth test would silently ignore the override.
    """
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "yes", "1"):
        return True
    if text in ("false", "no", "0"):
        return False
    raise ValueError(f"config {name} is not a boolean: {value!r}")


# priority_only restricts the run to the four variants chosen for the first pass
# plus every control. The full set stays reachable with --config priority_only=false.
if as_bool(config["priority_only"], "priority_only"):
    SAMPLES = SAMPLE_TABLE[SAMPLE_TABLE["priority"] == "TRUE"]["sample_id"].tolist()
else:
    SAMPLES = SAMPLE_TABLE["sample_id"].tolist()

CONDITIONS = sorted(set(SAMPLE_TABLE.loc[SAMPLES, "condition_id"]))

# Wildcards are drawn from the tables, so a typo in a target path fails at parse
# time rather than producing an empty result.
wildcard_constraints:
    sample="|".join(SAMPLE_TABLE["sample_id"]),
    condition="|".join(CONDITION_TABLE["condition_id"]),
    strand="forward|reverse",
    mate="1|2",


def sample_pools(sample):
    return SAMPLE_TABLE.loc[sample, "pools"].split(",")


def sample_field(sample, column):
    return SAMPLE_TABLE.loc[sample, column]


def read_dataset_table():
    """Read the openBIS dataset table produced by the resolve_datasets checkpoint.

    One row per sample per pool. A sample topped up in a second pool has two
    rows and therefore two downloads to concatenate.
    """
    path = checkpoints.resolve_datasets.get().output.table
    table = pd.read_table(path, dtype=str)
    missing = set(SAMPLES) - set(table["sample_id"])
    if missing:
        raise ValueError(
            "no openBIS dataset resolved for: " + ", ".join(sorted(missing))
        )
    return table


def sample_datasets(sample):
    table = read_dataset_table()
    return table[table["sample_id"] == sample]["dataset_permid"].tolist()


def sample_manifests(wildcards):
    return [
        op.join(RESOURCES, "openbis", permid, "manifest.tsv")
        for permid in sample_datasets(wildcards.sample)
    ]


def star_input_fastq(wildcards):
    return {
        "r1": op.join(RESOURCES, "fastq", f"{wildcards.sample}_R1.fastq.gz"),
        "r2": op.join(RESOURCES, "fastq", f"{wildcards.sample}_R2.fastq.gz"),
    }


def expand_samples(pattern, **kwargs):
    return expand(pattern, sample=SAMPLES, **kwargs)
