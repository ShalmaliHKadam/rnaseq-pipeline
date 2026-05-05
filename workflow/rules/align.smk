# =============================================================
# Alignment Rules: HISAT2 (align) → samtools (sort + index)
# =============================================================
# WHY HISAT2?
#   RNA-seq reads come from mRNA, which is SPLICED — introns are
#   removed. So a single read might span an exon-exon junction.
#   HISAT2 is a "splice-aware" aligner: it knows to look for
#   reads that map across introns, unlike BWA (which is for DNA).
#   
#   The output is a BAM file: a compressed binary format where
#   each line says "this read maps to chromosome X, position Y."
# =============================================================

rule hisat2_align:
    """
    Align trimmed paired-end reads to the reference genome.
    
    --dta flag: reports alignments tailored for transcript assemblers,
    which improves downstream quantification accuracy.
    
    Pipe through samtools to sort by coordinate (required for
    featureCounts and IGV viewing).
    """
    input:
        r1="results/trimmed/{sample}_1.fastq.gz",
        r2="results/trimmed/{sample}_2.fastq.gz",
        idx=config["reference"]["hisat2_index"] + ".1.ht2"  # check index exists
    output:
        bam="results/aligned/{sample}.bam"
    log:
        "logs/hisat2/{sample}.log"
    params:
        idx=config["reference"]["hisat2_index"],
        extra=config["hisat2"]["extra"]
    threads: config["hisat2"]["threads"]
    shell:
        """
        hisat2 \
            -x {params.idx} \
            -1 {input.r1} \
            -2 {input.r2} \
            --threads {threads} \
            {params.extra} \
            --summary-file {log} \
        | samtools sort \
            -@ {threads} \
            -O BAM \
            -o {output.bam}
        """

rule samtools_index:
    """
    Create BAM index (.bai) for fast random access.
    Required by IGV browser and many downstream tools.
    """
    input:
        "results/aligned/{sample}.bam"
    output:
        "results/aligned/{sample}.bam.bai"
    threads: 2
    shell:
        """
        samtools index -@ {threads} {input}
        """

rule alignment_stats:
    """Generate alignment statistics using samtools flagstat."""
    input:
        "results/aligned/{sample}.bam"
    output:
        "results/aligned/{sample}.flagstat.txt"
    shell:
        """
        samtools flagstat {input} > {output}
        """