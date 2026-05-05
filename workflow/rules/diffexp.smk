# =============================================================
# Differential Expression Rule: calls the R/DESeq2 script
# =============================================================

rule deseq2:
    """
    Run DESeq2 differential expression analysis.
    
    This calls an R script that:
      1. Reads the featureCounts count matrix
      2. Builds a DESeqDataSet with the experimental design
      3. Runs the DESeq2 pipeline (normalization → dispersion → test)
      4. Extracts results with log2FC and adjusted p-values
      5. Generates publication-quality plots
    """
    input:
        counts="results/counts/gene_counts.txt",
        samples=config["samples"]
    output:
        results="results/diffexp/deseq2_results.csv",
        volcano="results/diffexp/volcano_plot.png",
        ma="results/diffexp/ma_plot.png",
        heatmap="results/diffexp/heatmap_top50.png",
        pca="results/diffexp/pca_plot.png"
    log:
        "logs/deseq2.log"
    params:
        contrast_col=config["deseq2"]["contrast"][0],
        numerator=config["deseq2"]["contrast"][1],
        denominator=config["deseq2"]["contrast"][2],
        alpha=config["deseq2"]["alpha"],
        lfc=config["deseq2"]["lfc_threshold"]
    shell:
        """
        Rscript scripts/deseq2_analysis.R \
            --counts {input.counts} \
            --samples {input.samples} \
            --contrast_col {params.contrast_col} \
            --numerator {params.numerator} \
            --denominator {params.denominator} \
            --alpha {params.alpha} \
            --lfc {params.lfc} \
            --outdir results/diffexp/ \
            2> {log}
        """