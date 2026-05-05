# =============================================================
# Quantification Rules: featureCounts
# =============================================================
# WHY featureCounts?
#   After alignment, we have BAM files that say WHERE each read
#   maps. But we need to know HOW MANY reads map to each GENE.
#   
#   featureCounts reads the GTF annotation file (which defines
#   where each gene's exons are on the genome) and counts how
#   many aligned reads overlap each gene's exons.
#   
#   Output: a count matrix (genes × samples) — the input to DESeq2.
#   
#   INTERVIEW TIP: You'll be asked "why not use TPM or FPKM?"
#   Answer: DESeq2 needs RAW counts because it models the count
#   distribution (negative binomial) and applies its own
#   normalization internally. Pre-normalized values break this.
# =============================================================

rule featurecounts:
    """
    Count reads per gene across all samples simultaneously.
    
    Running all samples together produces a single count matrix,
    which is exactly what DESeq2 expects.
    
    -p  = paired-end mode (count fragments, not individual reads)
    -B  = require both reads to be aligned
    -C  = don't count chimeric fragments (mates map to different chr)
    -s  = strandedness (2 = reverse-stranded, typical for TruSeq)
    -t  = feature type to count (exon)
    -g  = attribute to group by (gene_id)
    """
    input:
        bams=expand("results/aligned/{sample}.bam", sample=SAMPLES),
        annotation=config["reference"]["annotation"]
    output:
        counts="results/counts/gene_counts.txt",
        summary="results/counts/gene_counts.txt.summary"
    log:
        "logs/featurecounts.log"
    params:
        strand=config["featurecounts"]["strand"],
        feat=config["featurecounts"]["feature_type"],
        attr=config["featurecounts"]["attribute"]
    threads: config["featurecounts"]["threads"]
    shell:
        """
        featureCounts \
            -p --countReadPairs \
            -B -C \
            -s {params.strand} \
            -t {params.feat} \
            -g {params.attr} \
            -T {threads} \
            -a {input.annotation} \
            -o {output.counts} \
            {input.bams} \
            2> {log}
        """