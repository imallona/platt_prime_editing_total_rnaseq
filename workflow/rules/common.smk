SAMPLE_TABLE = pd.read_table(config["samples"], dtype=str).set_index(
    "sample_id", drop=False
)
CONDITION_TABLE = pd.read_table(config["conditions"], dtype=str).set_index(
    "condition_id", drop=False
)


def as_bool(value, name):
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "yes", "1"):
        return True
    if text in ("false", "no", "0"):
        return False
    raise ValueError(f"config {name} is not a boolean: {value!r}")


if as_bool(config["priority_only"], "priority_only"):
    SAMPLES = SAMPLE_TABLE[SAMPLE_TABLE["priority"] == "TRUE"]["sample_id"].tolist()
else:
    SAMPLES = SAMPLE_TABLE["sample_id"].tolist()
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
EXCLUDED = []
if as_bool(config["exclude_qc_flagged"], "exclude_qc_flagged"):
    flagged = SAMPLE_TABLE["qc_flag"].fillna("").astype(str).str.strip()
    EXCLUDED = [s for s in SAMPLES if flagged.get(s, "")]
    SAMPLES = [s for s in SAMPLES if s not in EXCLUDED]
CONDITIONS = sorted(set(SAMPLE_TABLE.loc[SAMPLES, "condition_id"]))
_replicates = SAMPLE_TABLE.loc[SAMPLES, "condition_id"].value_counts()
_thin = sorted(_replicates[_replicates < 2].index)
if _thin:
    raise ValueError(
        f"conditions left with fewer than two libraries: {_thin}. Excluded "
        f"{sorted(EXCLUDED)}; set exclude_qc_flagged=false to keep them")


def sample_pools(sample):
    return SAMPLE_TABLE.loc[sample, "pools"].split(",")


def pool_id(pool):
    return pool.rstrip("/").split("/")[-1]


POOL_BY_ID = {pool_id(p): p for p in config["pools"]}
wildcard_constraints:
    sample="|".join(SAMPLE_TABLE["sample_id"]),
    condition="|".join(CONDITION_TABLE["condition_id"]),
    pool="|".join(POOL_BY_ID),
    strand="forward|reverse",
    mate="1|2",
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


def star_input_fastq(wildcards):
    return {
        "r1_list": results("fastq", wildcards.sample,
                           f"{wildcards.pool}.R1.txt"),
        "r2_list": results("fastq", wildcards.sample,
                           f"{wildcards.pool}.R2.txt"),
    }


def expand_samples(pattern, **kwargs):
    return expand(pattern, sample=SAMPLES, **kwargs)


def condition_contrasts(control_consequences):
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


def report_version(rmd):
    def run(*args):
        try:
            done = subprocess.run(("git", *args), capture_output=True,
                                  text=True, check=True)
            return done.stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError, OSError):
            return ""

    commit = run("log", "-1", "--format=%h", "--", rmd) or "unknown"
    return f"{commit}-dirty" if run("status", "--porcelain", "--", rmd) else commit
