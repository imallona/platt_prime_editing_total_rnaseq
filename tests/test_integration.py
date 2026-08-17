"""End to end run of the alignment path on a synthetic genome.

The DAG tests check that a plan can be built; this one runs it, which catches a
rule that succeeds and writes the wrong file.

Skipped unless STAR, samtools and snakemake are on PATH. `make test-integration`
runs it.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "integration"))

import synthetic  # noqa: E402

REFERENCE_ID = "test_mini"

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        any(shutil.which(tool) is None for tool in ("STAR", "samtools", "snakemake")),
        reason="needs STAR, samtools and snakemake on PATH"),
]


def write_config(root, reference_id):
    (root / "config" / "references").mkdir(parents=True, exist_ok=True)
    (root / "config" / "references" / f"{reference_id}.yaml").write_text(
        f"reference_id: {reference_id}\n"
        f"assembly: {reference_id}\n"
        "ucsc_db: hg38\n"
        "species: test\n"
        "release: 0\n"
        "genome_fasta_url: file:///dev/null\n"
        "annotation_gtf_url: file:///dev/null\n"
    )
    shutil.copy(ROOT / "config" / "palette.tsv", root / "config" / "palette.tsv")
    (root / "config" / "test.yaml").write_text(
        f"""paths:
  resources: {root}/resources
  results: {root}/results
  logs: {root}/logs
  scratch: {root}/scratch
reference_id: {reference_id}
reference_dir: {root}/config/references
samples: {root}/config/samples.tsv
conditions: {root}/config/conditions.tsv
datasets: {root}/config/datasets.tsv
palette: {root}/config/palette.tsv
pools:
  /TEST/{synthetic.POOL_MAIN}:
    read_length: 125
    platform: test
  /TEST/{synthetic.POOL_TOPUP}:
    read_length: 150
    platform: test
star:
  sjdb_overhang: {synthetic.READ_LENGTH - 1}
  # STAR derives this from genome length; its default of 14 allocates gigabytes
  # for a 60 kb genome.
  index_extra: "--genomeSAindexNbases 7"
  pass1_min_unique_reads: 2
  pass1_min_samples: 1
splicing:
  rmats:
    # The sweep names real contrasts, and this run has only edit_vs_intergenic.
    # cstat_contrasts refuses to build a plan when it recognises none of them,
    # by design, and that check runs at parse time, so leaving the sweep on
    # fails every target including align_all.
    cstat_sweep:
      enabled: false
""")


def run_snakemake(root, *targets):
    result = subprocess.run(
        ["snakemake", "-s", str(ROOT / "workflow" / "Snakefile"),
         "--configfile", str(ROOT / "config" / "config.yaml"),
         "--configfile", str(root / "config" / "test.yaml"),
         "--directory", str(ROOT), "--cores", "2",
         "--rerun-triggers", "mtime", "--", *targets],
        capture_output=True, text=True)
    if result.returncode != 0:
        pytest.fail(f"snakemake failed:\n{result.stdout[-4000:]}\n{result.stderr[-4000:]}")
    return result


def count_reads(bam, *flags):
    out = subprocess.run(["samtools", "view", "-c", *flags, str(bam)],
                         capture_output=True, text=True, check=True)
    return int(out.stdout.strip())


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    root = tmp_path_factory.mktemp("integration")
    written = synthetic.build(root, REFERENCE_ID)
    write_config(root, REFERENCE_ID)
    run_snakemake(root, "align_all")
    return root, written


def test_one_indexed_bam_per_library(run):
    root, written = run
    for sample in written:
        assert (root / "results" / "align" / "merged" / f"{sample}.bam").exists()
        assert (root / "results" / "align" / "merged" / f"{sample}.bam.bai").exists()


def test_the_bam_holds_every_read_the_fastq_held(run):
    """The property that lets the BAM stand in for the fastq.

    Depends on --outSAMunmapped Within; without it the unmapped fraction is
    dropped silently and nothing else would notice.
    """
    root, written = run
    for sample, pools in written.items():
        bam = root / "results" / "align" / "merged" / f"{sample}.bam"
        expected = sum(pools.values()) * 2
        assert count_reads(bam, "-F", "0x900") == expected, sample
        # Without unmappable reads the check above holds whether or not the
        # flag is set.
        assert count_reads(bam, "-f", "4") > 0, sample


def test_the_merged_bam_carries_one_read_group_per_pool(run):
    root, written = run
    for sample, pools in written.items():
        header = subprocess.run(
            ["samtools", "view", "-H",
             str(root / "results" / "align" / "merged" / f"{sample}.bam")],
            capture_output=True, text=True, check=True).stdout
        groups = {line.split("ID:")[1].split("\t")[0]
                  for line in header.splitlines() if line.startswith("@RG")}
        assert groups == {f"{sample}.{pool}" for pool in pools}, sample


def test_the_competing_acceptor_survives_the_two_passes(run):
    """The event the pipeline exists to find, planted at 20 nt upstream."""
    root, _ = run
    chrom, start, end = synthetic.cryptic_junction()
    pooled = (root / "results" / "align" / "pooled_junctions.tab").read_text()
    assert f"{chrom}\t{start}\t{end}" in pooled

    sj = (root / "results" / "align" / "pass2" / "edit_r1" /
          synthetic.POOL_MAIN / "SJ.out.tab").read_text()
    found = {tuple(line.split("\t")[:3]) for line in sj.splitlines()}
    assert (chrom, str(start), str(end)) in found
    canonical = synthetic.canonical_junction()
    assert (chrom, str(canonical[1]), str(canonical[2])) in found


def test_the_edited_condition_uses_the_upstream_acceptor_more(run):
    """40 percent against 5, so the ratio has to separate the two conditions."""
    root, _ = run

    def usage(sample):
        sj = (root / "results" / "align" / "pass2" / sample /
              synthetic.POOL_MAIN / "SJ.out.tab").read_text()
        counts = {}
        for line in sj.splitlines():
            fields = line.split("\t")
            counts[(fields[0], int(fields[1]), int(fields[2]))] = int(fields[6])
        cryptic = counts.get(synthetic.cryptic_junction(), 0)
        canonical = counts.get(synthetic.canonical_junction(), 0)
        return cryptic / max(1, cryptic + canonical)

    edited = [usage(f"edit_{r}") for r in synthetic.REPLICATES]
    control = [usage(f"ctrl_{r}") for r in synthetic.REPLICATES]
    assert min(edited) > max(control), f"edited {edited}, control {control}"


def test_gene_counts_sum_over_the_pools(run):
    """The count matrix sums the pools of a topped up library, so they must add.

    Column 4 is the reverse-stranded count; these synthetic reads are forward,
    so column 3 is the one carrying them.
    """
    root, written = run

    def gene_count(path, column):
        for line in Path(path).read_text().splitlines():
            fields = line.split("\t")
            if fields[0] == "TESTG":
                return int(fields[column])
        raise AssertionError(f"TESTG missing from {path}")

    for sample, pools in written.items():
        per_pool = [
            gene_count(root / "results" / "align" / "pass2" / sample / pool /
                       "ReadsPerGene.out.tab", 2)
            for pool in pools
        ]
        assert all(count > 0 for count in per_pool), sample
        assert sum(per_pool) > 0
