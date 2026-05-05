# =============================================================
# QC Rules: FastQC (inspect) → Trimmomatic (clean) → MultiQC
# =============================================================
# WHY QC FIRST?
#   Sequencers aren't perfect. Reads may contain:
#   - Adapter sequences (leftover from library prep)
#   - Low-quality bases (especially at the 3' end)
#   - Overrepresented sequences (PCR duplicates, contamination)
#   Trimmomatic removes these artifacts so they don't pollute
#   downstream alignment and quantification.
# =============================================================

rule fastqc_raw:
    """Run FastQC on raw reads to assess initial quality."""
    input:
        "data/{sample}_{read}.fastq.gz"
    output:
        html="results/fastqc/{sample}_{read}_fastqc.html",
        zip="results/fastqc/{sample}_{read}_fastqc.zip"
    log:
        "logs/fastqc/{sample}_{read}.log"
    threads: 2
    shell:
        """
        fastqc {input} \
            --outdir results/fastqc/ \
            --threads {threads} \
            2> {log}
        """

rule trimmomatic:
    """
    Trim adapters and low-quality bases from paired-end reads.
    
    Produces 4 files per sample:
      - paired_1/2:   Both reads survived trimming (used downstream)
      - unpaired_1/2: Only one mate survived (discarded for PE analysis)
    """
    input:
        r1="data/{sample}_1.fastq.gz",
        r2="data/{sample}_2.fastq.gz"
    output:
        r1="results/trimmed/{sample}_1.fastq.gz",
        r2="results/trimmed/{sample}_2.fastq.gz",
        r1_unpaired="results/trimmed/{sample}_1.unpaired.fastq.gz",
        r2_unpaired="results/trimmed/{sample}_2.unpaired.fastq.gz"
    log:
        "logs/trimmomatic/{sample}.log"
    params:
        adapters=config["trimmomatic"]["adapters"],
        leading=config["trimmomatic"]["leading"],
        trailing=config["trimmomatic"]["trailing"],
        window=config["trimmomatic"]["slidingwindow"],
        minlen=config["trimmomatic"]["minlen"]
    threads: 4
    shell:
        """
        trimmomatic PE \
            -threads {threads} \
            {input.r1} {input.r2} \
            {output.r1} {output.r1_unpaired} \
            {output.r2} {output.r2_unpaired} \
            ILLUMINACLIP:{params.adapters}:2:30:10:2:True \
            LEADING:{params.leading} \
            TRAILING:{params.trailing} \
            SLIDINGWINDOW:{params.window} \
            MINLEN:{params.minlen} \
            2> {log}
        """

rule multiqc:
    """Aggregate all FastQC reports into one interactive HTML report."""
    input:
        expand("results/fastqc/{sample}_{read}_fastqc.zip",
               sample=SAMPLES, read=[1, 2])
    output:
        "results/multiqc/multiqc_report.html"
    log:
        "logs/multiqc.log"
    shell:
        """
        multiqc results/fastqc/ \
            --outdir results/multiqc/ \
            --force \
            2> {log}
        """