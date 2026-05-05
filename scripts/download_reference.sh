#!/bin/bash
# =============================================================
# Download human reference genome (chromosome 1 only) and
# gene annotation, then build HISAT2 index.
#
# WHY CHROMOSOME 1 ONLY?
#   The full human genome is ~3 GB and the index takes 1-2 hours
#   to build. Chr1 alone (~250 MB) contains ~2,000 protein-coding
#   genes, which is more than enough for a portfolio project.
#   The pipeline works identically — just fewer genes in output.
#
#   To run on the full genome later, replace the URLs below with
#   the full primary_assembly files from Ensembl.
# =============================================================

set -euo pipefail

RESDIR="resources"
mkdir -p "$RESDIR"

# ---- 1. Download chromosome 1 FASTA ----
GENOME_URL="https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.1.fa.gz"
GENOME_FILE="$RESDIR/genome.fa"

if [[ ! -f "$GENOME_FILE" ]]; then
    echo "============================================"
    echo ">>> Downloading chromosome 1 reference..."
    echo "    (~250 MB compressed, 2-5 min)"
    echo "============================================"
    wget -q --show-progress -O "$RESDIR/genome.fa.gz" "$GENOME_URL"

    echo ">>> Decompressing..."
    gunzip "$RESDIR/genome.fa.gz"

    echo "    Done. File size:"
    ls -lh "$GENOME_FILE"
else
    echo ">>> Genome already exists, skipping download."
fi

# ---- 2. Download gene annotation GTF ----
# We download the FULL GTF (all chromosomes) — it's small (~50 MB).
# featureCounts will automatically ignore genes not on chr1.
GTF_URL="https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz"
GTF_FILE="$RESDIR/genes.gtf"

if [[ ! -f "$GTF_FILE" ]]; then
    echo ""
    echo "============================================"
    echo ">>> Downloading gene annotation (GTF)..."
    echo "    (~50 MB, 1-2 min)"
    echo "============================================"
    wget -q --show-progress -O "$RESDIR/genes.gtf.gz" "$GTF_URL"
    gunzip "$RESDIR/genes.gtf.gz"

    echo "    Done. File size:"
    ls -lh "$GTF_FILE"
else
    echo ">>> GTF already exists, skipping download."
fi

# ---- 3. Build HISAT2 index ----
# For chr1 only, this takes ~5-10 minutes and needs ~4 GB RAM.
INDEX_PREFIX="$RESDIR/genome"

if [[ ! -f "${INDEX_PREFIX}.1.ht2" ]]; then
    echo ""
    echo "============================================"
    echo ">>> Building HISAT2 index for chromosome 1..."
    echo "    This takes ~5-10 minutes."
    echo "============================================"

    hisat2-build \
        -p 4 \
        "$GENOME_FILE" \
        "$INDEX_PREFIX"

    echo ""
    echo "    Index built successfully!"
    ls -lh "$RESDIR"/*.ht2
else
    echo ">>> HISAT2 index already exists, skipping."
fi

echo ""
echo "============================================"
echo "Reference setup complete!"
echo "============================================"
echo "Genome:     $GENOME_FILE"
echo "Annotation: $GTF_FILE"
echo "Index:      ${INDEX_PREFIX}.*.ht2"
echo ""
echo "To verify, run:"
echo "  ls -lh resources/"
echo "============================================"