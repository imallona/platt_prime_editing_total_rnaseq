"""A miniature genome, annotation and fastq set for the end-to-end test.

One chromosome, one three-exon gene, and a competing acceptor 20 nt upstream of
the middle exon's canonical one, which is the SF3B1 event shape.

Two conditions of three replicates. The edited one uses the upstream acceptor in
40 percent of its transcripts, the control in 5. One library is split over two
sequencing pools, which exercises the per-pool alignment and the read group
merge.
"""

import gzip
import random
from pathlib import Path

CHROM = "chrT"
CHROM_LENGTH = 60000

# Half-open, 0-based, as BED and python slices are. The GTF written below turns
# them into its own 1-based closed convention.
EXON1 = (1000, 1500)
EXON2 = (5000, 5300)
EXON3 = (9000, 9800)
# The cryptic acceptor, 20 nt upstream of exon 2. Same donor, same downstream
# exon, which is what makes it a competing acceptor rather than a new exon.
CRYPTIC_SHIFT = 20

READ_LENGTH = 100
FRAGMENT_LENGTH = 260
# Pairs of random sequence, which cannot align. Without them every read maps and
# the check that the BAM holds the whole fastq would pass whether or not
# --outSAMunmapped Within is set.
UNMAPPABLE_FRACTION = 0.05

POOL_MAIN = "POOL-T1"
POOL_TOPUP = "POOL-T2"

CONDITIONS = {
    "edit": {"consequence": "missense", "group": "edited", "cryptic": 0.40},
    "ctrl": {"consequence": "intergenic", "group": "control", "cryptic": 0.05},
}
REPLICATES = ("r1", "r2", "r3")
# The one library with a second pool, so merge_bam has two read groups to join.
TOPPED_UP = "edit_r1"


def sample_id(condition, replicate):
    return f"{condition}_{replicate}"


def _genome(rng):
    """Random sequence with the splice site dinucleotides planted.

    STAR scores GT..AG, so a junction without them is filtered as noncanonical
    before it can be counted.
    """
    bases = [rng.choice("ACGT") for _ in range(CHROM_LENGTH)]

    def place(start, text):
        bases[start:start + len(text)] = list(text)

    for donor_end, acceptor_start in ((EXON1[1], EXON2[0]), (EXON2[1], EXON3[0])):
        place(donor_end, "GT")
        place(acceptor_start - 2, "AG")
    # The competing acceptor needs its own AG, or STAR cannot call it either.
    place(EXON2[0] - CRYPTIC_SHIFT - 2, "AG")
    return "".join(bases)


def _transcript(genome, cryptic):
    second = ((EXON2[0] - CRYPTIC_SHIFT) if cryptic else EXON2[0], EXON2[1])
    return "".join(genome[start:end] for start, end in (EXON1, second, EXON3))


REVCOMP = str.maketrans("ACGTN", "TGCAN")


def _pair(sequence, rng):
    start = rng.randrange(0, max(1, len(sequence) - FRAGMENT_LENGTH))
    fragment = sequence[start:start + FRAGMENT_LENGTH]
    r1 = fragment[:READ_LENGTH]
    r2 = fragment[-READ_LENGTH:].translate(REVCOMP)[::-1]
    return r1, r2


def _write_fastq(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        for name, sequence in records:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def write_reads(directory, sample, pool, genome, cryptic_fraction, n_pairs, rng,
                stem=None):
    canonical = _transcript(genome, cryptic=False)
    cryptic = _transcript(genome, cryptic=True)
    r1_records, r2_records = [], []
    for i in range(n_pairs):
        if rng.random() < UNMAPPABLE_FRACTION:
            r1 = "".join(rng.choice("ACGT") for _ in range(READ_LENGTH))
            r2 = "".join(rng.choice("ACGT") for _ in range(READ_LENGTH))
        else:
            source = cryptic if rng.random() < cryptic_fraction else canonical
            r1, r2 = _pair(source, rng)
        name = f"{sample}:{pool}:{i}"
        r1_records.append((f"{name}/1", r1))
        r2_records.append((f"{name}/2", r2))
    stem = stem or pool
    _write_fastq(directory / f"{stem}_R1.fastq.gz", r1_records)
    _write_fastq(directory / f"{stem}_R2.fastq.gz", r2_records)
    return n_pairs


def _gtf():
    def exon(start, end, transcript, number):
        attributes = (
            f'gene_id "TESTG"; transcript_id "{transcript}"; '
            f'gene_name "TESTG"; exon_number "{number}";'
        )
        # GTF is 1-based and closed.
        return (f"{CHROM}\ttest\texon\t{start + 1}\t{end}\t.\t+\t.\t{attributes}")

    lines = [
        f'{CHROM}\ttest\tgene\t{EXON1[0] + 1}\t{EXON3[1]}\t.\t+\t.\t'
        f'gene_id "TESTG"; gene_name "TESTG";',
        f'{CHROM}\ttest\ttranscript\t{EXON1[0] + 1}\t{EXON3[1]}\t.\t+\t.\t'
        f'gene_id "TESTG"; transcript_id "TESTG.1"; gene_name "TESTG";',
    ]
    for number, (start, end) in enumerate((EXON1, EXON2, EXON3), start=1):
        lines.append(exon(start, end, "TESTG.1", number))
    return "\n".join(lines) + "\n"


def build(root, reference_id, n_pairs=3000, seed=0):
    """Write the reference, the fastq and the sample tables under root.

    Returns {sample_id: {pool: pairs}}, so a test can assert the read count that
    reached the BAM against the count that went in.
    """
    rng = random.Random(seed)
    genome = _genome(rng)

    reference = Path(root) / "resources" / "reference" / reference_id
    reference.mkdir(parents=True, exist_ok=True)
    (reference / "genome.fa").write_text(
        f">{CHROM}\n" + "\n".join(genome[i:i + 60]
                                 for i in range(0, len(genome), 60)) + "\n")
    (reference / "annotation.gtf").write_text(_gtf())

    # The facility delivers one dataset per run and lane, so the reads go where
    # download_dataset would have put them and no download runs.
    written = {}
    for condition, spec in CONDITIONS.items():
        for replicate in REPLICATES:
            sample = sample_id(condition, replicate)
            pools = {POOL_MAIN: n_pairs}
            if sample == TOPPED_UP:
                pools[POOL_TOPUP] = n_pairs // 2
            written[sample] = {}
            for pool, count in pools.items():
                permid = f"{sample}-{pool}"
                directory = Path(root) / "resources" / "openbis" / permid
                written[sample][pool] = write_reads(
                    directory, sample, pool, genome, spec["cryptic"], count,
                    rng, stem=f"{permid}_L001")
    write_dataset_table(root, written)
    write_tables(root, written)
    return written


def write_dataset_table(root, written):
    """The openBIS layer, faked so the DAG resolves without a download.

    One dataset per library per pool, with the manifest already written, so
    fastq_lists has its inputs and nothing is fetched.
    """
    header = ["sample_id", "library_name", "openbis_sample_permid",
              "openbis_sample_identifier", "pool", "run", "lane",
              "dataset_permid", "n_files", "n_reads"]
    rows = []
    for sample, pools in written.items():
        for pool, pairs in pools.items():
            permid = f"{sample}-{pool}"
            rows.append([sample, sample, f"perm-{sample}", "/TEST/SAMPLE", pool,
                         "1", "1", permid, "2", str(pairs)])
            payload = Path(root) / "resources" / "openbis" / permid
            manifest = Path(root) / "resources" / "manifests" / f"{permid}.tsv"
            manifest.parent.mkdir(parents=True, exist_ok=True)
            manifest.write_text(
                "dataset_permid\tfilename\tpath\tsize_bytes\n" +
                "".join(f"{permid}\t{permid}_L001_R{mate}.fastq.gz\t"
                        f"{payload}/{permid}_L001_R{mate}.fastq.gz\t0\n"
                        for mate in (1, 2)))
    table = Path(root) / "config" / "datasets.tsv"
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("\n".join("\t".join(row) for row in [header] + rows) + "\n")


def write_tables(root, written):
    conditions = ["\t".join([
        "condition_id", "consequence", "group", "priority", "chrom", "pos",
        "strand", "coding_ref", "coding_alt", "genome_ref", "genome_alt",
        "protein_change", "fitness_day9", "fitness_day19", "n_replicates"])]
    for condition, spec in CONDITIONS.items():
        conditions.append("\t".join([
            condition, spec["consequence"], spec["group"], "TRUE", CHROM,
            "2000", "+", "", "", "", "", "", "neutral", "neutral", "3"]))

    samples = ["\t".join([
        "sample_id", "library_name", "openbis_sample_permid", "condition_id",
        "clone", "replicate", "consequence", "group", "priority", "pools",
        "read_length", "editing_eff", "fitness_day9", "fitness_day19",
        "pf_clusters", "qc_flag"])]
    for condition, spec in CONDITIONS.items():
        for replicate in REPLICATES:
            sample = sample_id(condition, replicate)
            pools = ",".join(f"/TEST/{pool}" for pool in written[sample])
            samples.append("\t".join([
                sample, sample, f"perm-{sample}", condition, condition,
                replicate, spec["consequence"], spec["group"], "TRUE", pools,
                "125", "30", "neutral", "neutral",
                str(sum(written[sample].values()) * 2), ""]))

    config = Path(root) / "config"
    config.mkdir(parents=True, exist_ok=True)
    (config / "conditions.tsv").write_text("\n".join(conditions) + "\n")
    (config / "samples.tsv").write_text("\n".join(samples) + "\n")


def cryptic_junction():
    """The intron the upstream acceptor makes, as STAR reports it in SJ.out.tab.

    SJ.out.tab is 1-based and names the first and last base of the intron.
    """
    return (CHROM, EXON1[1] + 1, EXON2[0] - CRYPTIC_SHIFT)


def canonical_junction():
    return (CHROM, EXON1[1] + 1, EXON2[0])
