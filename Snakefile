# =============================================================
# Snakemake RNA-seq Differential Expression Pipeline
# =============================================================
# Dataset:  Airway smooth muscle cells (Himes et al., 2014)
# Workflow: FASTQ → QC → Trim → Align → Count → DESeq2 → Plots
# Usage:    snakemake --cores 4 --use-conda
# Dry run:  snakemake -n
# DAG:      snakemake --dag | dot -Tpng > dag.png
# =============================================================

import pandas as pd

# ---- Load configuration ----
configfile: "config/config.yaml"

# ---- Read sample sheet ----
samples_df = pd.read_csv(config["samples"], sep="\t")
SAMPLES = samples_df["sample_id"].tolist()

# ---- Final targets (what Snakemake will build) ----
rule all:
    input:
        # QC reports
        expand("results/fastqc/{sample}_{read}_fastqc.html",
               sample=SAMPLES, read=[1, 2]),
        "results/multiqc/multiqc_report.html",
        # Alignment stats
        expand("results/aligned/{sample}.bam.bai", sample=SAMPLES),
        # Count matrix
        "results/counts/gene_counts.txt",
        # DESeq2 outputs
        "results/diffexp/deseq2_results.csv",
        "results/diffexp/volcano_plot.png",
        "results/diffexp/ma_plot.png",
        "results/diffexp/heatmap_top50.png",
        "results/diffexp/pca_plot.png"

# ---- Include modular rules ----
include: "workflow/rules/qc.smk"
include: "workflow/rules/align.smk"
include: "workflow/rules/quantify.smk"
include: "workflow/rules/diffexp.smk"