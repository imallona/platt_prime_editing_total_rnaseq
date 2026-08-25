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

# A prototype narrows to a couple of conditions. Anything named here must also
# be in the priority set, or priority_only has to be turned off as well.
ONLY = config.get("only_conditions") or []
if isinstance(ONLY, str):
    ONLY = [c.strip() for c in ONLY.split(",") if c.strip()]
if ONLY:
    unknown = set(ONLY) - set(SAMPLE_TABLE["condition_id"])
    if unknown:
        raise ValueError(f"only_conditions names unknown conditions: {sorted(unknown)}")
    SAMPLES = [s for s in SAMPLES if SAMPLE_TABLE.loc[s, "condition_id"] in ONLY]
    if not SAMPLES:
        raise ValueError(
            f"only_conditions {ONLY} selects no library; they are probably "
            f"outside the priority set, so add --config priority_only=false")

# build_sample_tables.py writes qc_flag for a library whose cluster count is
# below the yield floor. Excluded here rather than in each analysis, so the
# splicing, expression and QC readouts all rest on the same libraries.
# --config exclude_qc_flagged=false keeps them, which is how the alignment QC
# report can still show what was dropped.
EXCLUDED = []
if as_bool(config["exclude_qc_flagged"], "exclude_qc_flagged"):
    flagged = SAMPLE_TABLE["qc_flag"].fillna("").astype(str).str.strip()
    EXCLUDED = [s for s in SAMPLES if flagged.get(s, "")]
    SAMPLES = [s for s in SAMPLES if s not in EXCLUDED]

CONDITIONS = sorted(set(SAMPLE_TABLE.loc[SAMPLES, "condition_id"]))

# A condition down to one library has no within-group variance, and every
# contrast it enters reports a fold change with no error attached.
_replicates = SAMPLE_TABLE.loc[SAMPLES, "condition_id"].value_counts()
_thin = sorted(_replicates[_replicates < 2].index)
if _thin:
    raise ValueError(
        f"conditions left with fewer than two libraries: {_thin}. Excluded "
        f"{sorted(EXCLUDED)}; set exclude_qc_flagged=false to keep them")


def sample_pools(sample):
    return SAMPLE_TABLE.loc[sample, "pools"].split(",")


def pool_id(pool):
    """POOL-1507 from /BSSE_PLATT/POOL-1507, so it can be a path component."""
    return pool.rstrip("/").split("/")[-1]


POOL_BY_ID = {pool_id(p): p for p in config["pools"]}

# Wildcards are drawn from the tables, so a typo in a target path fails at parse
# time rather than producing an empty result.
wildcard_constraints:
    sample="|".join(SAMPLE_TABLE["sample_id"]),
    condition="|".join(CONDITION_TABLE["condition_id"]),
    pool="|".join(POOL_BY_ID),
    strand="forward|reverse",
    mate="1|2",


# One alignment per library per sequencing pool. The two pools of a topped up
# library hold different read lengths, so aligning them separately is what makes
# the read length effect measurable; the BAMs are merged afterwards.
SAMPLE_POOLS = [
    (sample, pool_id(pool))
    for sample in SAMPLES
    for pool in sample_pools(sample)
]


def expand_sample_pools(pattern, **kwargs):
    return [
        expand(pattern, sample=sample, pool=pool, **kwargs)[0]
        for sample, pool in SAMPLE_POOLS
    ]


def sample_pool_bams(wildcards):
    return [
        op.join(SCRATCH, "align", "pass2", wildcards.sample, pool,
                "Aligned.sortedByCoord.out.bam")
        for sample, pool in SAMPLE_POOLS
        if sample == wildcards.sample
    ]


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
            f"{path} covers {table['sample_id'].nunique()} libraries but this "
            f"run needs {len(SAMPLES)}. Missing: {', '.join(sorted(missing))}. "
            f"Resolve them first with 'make datasets FULL=1'."
        )
    return table


def sample_datasets(sample):
    table = read_dataset_table()
    return table[table["sample_id"] == sample]["dataset_permid"].tolist()


def pool_dataset_permids(sample, pool):
    table = read_dataset_table()
    rows = table[(table["sample_id"] == sample)
                 & (table["pool"].map(pool_id) == pool)]
    if rows.empty:
        raise ValueError(f"no openBIS dataset for {sample} in pool {pool}")
    return rows["dataset_permid"].tolist()


def pool_manifests(wildcards):
    """Manifests of the datasets a library has in one pool."""
    return [
        op.join(RESOURCES, "manifests", permid + ".tsv")
        for permid in pool_dataset_permids(wildcards.sample, wildcards.pool)
    ]


def pool_payloads(wildcards):
    """The dataset directories holding the fastq themselves.

    Declared so Snakemake re-downloads them when an alignment needs reads it
    has already deleted; the lists alone would not bring them back.
    """
    return [
        op.join(RESOURCES, "openbis", permid)
        for permid in pool_dataset_permids(wildcards.sample, wildcards.pool)
    ]


def star_input_fastq(wildcards):
    """The two comma lists STAR reads, and the payloads holding the files."""
    return {
        "r1_list": op.join(RESULTS, "fastq", wildcards.sample,
                           f"{wildcards.pool}.R1.txt"),
        "r2_list": op.join(RESULTS, "fastq", wildcards.sample,
                           f"{wildcards.pool}.R2.txt"),
        "payloads": pool_payloads(wildcards),
    }


def expand_samples(pattern, **kwargs):
    return expand(pattern, sample=SAMPLES, **kwargs)


def condition_contrasts(control_consequences):
    """Each edited condition against every control condition at once.

    Testing against one control at a time leaves the difference between the
    controls in the baseline. Pooling puts it in the control group's
    within-group variance: where the controls disagree the variance is wide and
    nothing reaches significance, where they agree power is unaffected.

    The controls are also contrasted against each other, as a diagnostic of how
    far apart they are rather than as part of the analysis.

    Splicing and expression share this so a contrast means the same thing in
    both, and the two reports can be read side by side.

    Values are (test conditions, control conditions), both lists.
    """
    def of_group(group):
        return [c for c in CONDITIONS
                if CONDITION_TABLE.loc[c, "group"] == group]

    controls = [c for c in of_group("control")
                if CONDITION_TABLE.loc[c, "consequence"] in control_consequences]
    label = "_".join(sorted(control_consequences))
    contrasts = {f"{edited}_vs_{label}": ([edited], controls)
                 for edited in of_group("edited")}
    contrasts.update({f"{a}_vs_{b}": ([a], [b])
                      for i, a in enumerate(controls) for b in controls[i + 1:]})
    return contrasts


def pinned_provenance(pin, name):
    """Where a fetched metadata table came from, as a link for a report header.

    These tables arrive with no provenance beyond a Dropbox link and are
    expected to change, so a report quoting numbers from one says which version
    it read. Both halves are declared rather than discovered: the commit is the
    pin the rule fetched at, and the hash is what the fetch verified against.

    The link names the commit rather than a branch, so it keeps pointing at the
    bytes that were read. It resolves for anyone with access to the repository,
    which until publication is the lab.
    """
    entry = pin.get("files", {}).get(name, {})
    repo, commit = pin.get("repo", ""), pin.get("commit", "")
    if not entry or not repo or not commit:
        return "unknown"
    url = f"https://github.com/{repo}/blob/{commit}/{entry['path']}"
    return (f"[{op.basename(entry['path'])}]({url}), "
            f"{repo} at {commit[:8]}, sha256 {entry['sha256'][:12]}")


def report_version(rmd):
    """Short hash of the last commit touching an Rmd, so a rendered report says
    which version of its own code produced it.

    "-dirty" means the file had uncommitted changes when the DAG was built.
    """
    def run(*args):
        try:
            done = subprocess.run(("git", *args), capture_output=True,
                                  text=True, check=True)
            return done.stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError, OSError):
            return ""

    commit = run("log", "-1", "--format=%h", "--", rmd) or "unknown"
    return f"{commit}-dirty" if run("status", "--porcelain", "--", rmd) else commit
