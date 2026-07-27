#!/bin/bash
# Methylation extraction — 36 sorted BAM files, ek time pe ek sample
# (no --multicore, isliye RAM multiply nahi hogi). buffer_size 3G rakha hai
# taaki shared server pe 8GB budget ke andar rahe.

cd ~/CML_RRBS_EMTAB4341/raw_data/bam_sorted
OUT_DIR=~/CML_RRBS_EMTAB4341/results/methylation_extraction
GENOME_DIR=~/CML_RRBS_EMTAB4341/reference/genome

for f in *_RRBS.sorted.bam; do
    SAMPLE="${f%_RRBS.sorted.bam}"
    echo ">>> Extracting methylation for $SAMPLE"

    bismark_methylation_extractor \
        --comprehensive \
        --cytosine_report \
        --CX \
        --buffer_size 3G \
        --genome_folder "$GENOME_DIR" \
        --gzip \
        -o "$OUT_DIR" \
        "$f"

    echo ">>> Done: $SAMPLE"
done

echo ">>> All samples extracted."
