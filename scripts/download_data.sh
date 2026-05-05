#!/bin/bash
# =============================================================
# Download paired-end FASTQ files from NCBI SRA
# Dataset: Airway smooth muscle cells (GSE52778)
# 
# WHY THESE SAMPLES:
#   SRR1039508, SRR1039512 = untreated controls
#   SRR1039509, SRR1039513 = dexamethasone-treated
#   Using 4 samples (2 per condition) for a minimal but valid
#   differential expression comparison.
# =============================================================

set -euo pipefail

OUTDIR="data"
mkdir -p "$OUTDIR"

SAMPLES=("SRR1039508" "SRR1039509" "SRR1039512" "SRR1039513")

echo "============================================"
echo "Downloading FASTQ files from NCBI SRA"
echo "This may take 30-60 minutes on home internet"
echo "============================================"

for SRR in "${SAMPLES[@]}"; do
    echo ""
    echo ">>> Downloading $SRR ..."
    
    # Skip if already downloaded
    if [[ -f "$OUTDIR/${SRR}_1.fastq.gz" && -f "$OUTDIR/${SRR}_2.fastq.gz" ]]; then
        echo "    Already exists, skipping."
        continue
    fi
    
    # fasterq-dump is faster than fastq-dump for paired-end data
    # --split-files creates _1 and _2 for paired reads
    fasterq-dump "$SRR" \
        --outdir "$OUTDIR" \
        --split-files \
        --threads 4 \
        --progress
    
    # Compress the output (fasterq-dump doesn't gzip by default)
    echo "    Compressing..."
    pigz -p 4 "$OUTDIR/${SRR}_1.fastq" "$OUTDIR/${SRR}_2.fastq"
    
    echo "    Done: ${SRR}"
done

echo ""
echo "============================================"
echo "All downloads complete!"
echo "Files are in: $OUTDIR/"
ls -lh "$OUTDIR"/*.fastq.gz
echo "============================================"