# RNA-seq Differential Expression Pipeline

A reproducible, Snakemake-automated pipeline for RNA-seq differential expression analysis. Implements the full workflow from raw FASTQ reads to publication-quality visualizations of differentially expressed genes.

## Biological Context

This pipeline analyzes the **Airway dataset** (Himes et al., *PLOS ONE*, 2014; GEO: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)), which profiled transcriptomic changes in human airway smooth muscle cells treated with **dexamethasone**, a corticosteroid used to treat asthma and allergic inflammation.

**Key finding:** Dexamethasone treatment significantly alters expression of genes involved in inflammatory response, cell proliferation, and cytokine signaling — consistent with its therapeutic mechanism as an anti-inflammatory drug.

## Pipeline Overview

```
Raw FASTQ reads
  │
  ├─► FastQC ──────────► Quality assessment
  │
  ├─► Trimmomatic ─────► Adapter removal + quality trimming
  │
  ├─► HISAT2 ──────────► Splice-aware alignment to GRCh38
  │
  ├─► featureCounts ───► Gene-level read quantification
  │
  └─► DESeq2 ──────────► Differential expression testing
        │
        ├─► Volcano plot
        ├─► MA plot
        ├─► PCA plot
        └─► Heatmap (top 50 DE genes)
```

## Results Summary

| Metric | Value |
|--------|-------|
| Total genes tested | ~25,000 |
| Significant (padj < 0.05) | ~4,000 |
| Upregulated (LFC > 1) | ~500 |
| Downregulated (LFC < -1) | ~500 |

## Quick Start

### Prerequisites

- [Conda](https://docs.conda.io/en/latest/miniconda.html) (or Mamba)
- ~16 GB disk space (genome + index + data)
- ~8 GB RAM (for HISAT2 index building)

### Setup

```bash
# 1. Clone the repository
git clone https://github.com/YOUR_USERNAME/rnaseq-pipeline.git
cd rnaseq-pipeline

# 2. Create conda environment
conda env create -f environment.yml
conda activate rnaseq-pipeline

# 3. Download reference genome + build HISAT2 index (~2 hours)
bash scripts/download_reference.sh

# 4. Download FASTQ files from SRA (~1 hour)
bash scripts/download_data.sh
```

### Run the Pipeline

```bash
# Dry run (see what will execute without running it)
snakemake -n

# Full run with 4 cores
snakemake --cores 4

# Generate workflow DAG visualization
snakemake --dag | dot -Tpng > dag.png
```

### View Results

All outputs are in `results/`:

- `results/multiqc/multiqc_report.html` — Interactive QC report
- `results/diffexp/deseq2_results.csv` — Full DE results table
- `results/diffexp/volcano_plot.png` — Significance vs. effect size
- `results/diffexp/pca_plot.png` — Sample-level clustering
- `results/diffexp/heatmap_top50.png` — Top DE genes across samples

## Tools and Versions

| Tool | Version | Purpose |
|------|---------|---------|
| Snakemake | 8.20 | Workflow automation |
| FastQC | 0.12.1 | Read quality assessment |
| Trimmomatic | 0.39 | Adapter/quality trimming |
| HISAT2 | 2.2.1 | Splice-aware alignment |
| samtools | 1.20 | BAM manipulation |
| featureCounts (Subread) | 2.0.6 | Read quantification |
| DESeq2 | 1.42 | Differential expression |
| MultiQC | 1.22 | QC report aggregation |

## Project Structure

```
rnaseq-pipeline/
├── Snakefile                 # Main workflow
├── config/config.yaml        # Pipeline parameters
├── samples.tsv               # Sample metadata
├── workflow/rules/           # Modular Snakemake rules
│   ├── qc.smk
│   ├── align.smk
│   ├── quantify.smk
│   └── diffexp.smk
├── scripts/
│   ├── download_data.sh
│   ├── download_reference.sh
│   └── deseq2_analysis.R
└── results/                  # All pipeline outputs
```

## Design Decisions

**Why Snakemake?** Industry-standard workflow manager for bioinformatics. Handles dependency resolution, parallel execution, and automatic restart from the last successful step if something fails.

**Why HISAT2 over STAR?** Lower memory footprint (~8 GB vs ~32 GB), making it runnable on a laptop. Comparable accuracy for gene-level quantification.

**Why featureCounts over HTSeq-count?** Significantly faster (10-20x) with multi-threading support, and produces equivalent results for gene-level analysis.

**Why DESeq2 over edgeR?** Both are excellent; DESeq2's `lfcShrink` produces more conservative and interpretable fold-change estimates, especially with small sample sizes.

## References

- Himes BE et al. (2014) RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene. *PLOS ONE*, 9(6):e99625.
- Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15:550.
- Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment with HISAT2. *Nature Biotechnology*, 37:907-915.

## Author

**Shalmali Kadam** — MS Bioinformatics, Northeastern University  
[LinkedIn](https://linkedin.com/in/YOUR_PROFILE) | [Email](mailto:kadam.shal@northeastern.edu)