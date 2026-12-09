rule allele_fraction:
    input:
        bams=expand_samples(results("align", "merged", "{sample}.bam")),
        bais=expand_samples(results("align", "merged",
                                    "{sample}.bam.bai")),
        fasta=GENOME_FASTA,
        conditions=config["conditions"],
        samples=config["samples"],
    output:
        table=results("qc", "allele_fraction.tsv"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=120,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "qc", "allele_fraction.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/allele_fraction.py \
            --bam {input.bams} \
            --conditions {input.conditions} \
            --samples {input.samples} \
            --fasta {input.fasta} \
            --output {output.table}
        """
