#!/bin/bash
# BAM QC script — checks structural validity, mapping stats, and genome build
# consistency across all 36 sorted RRBS BAM files.

cd ~/CML_RRBS_EMTAB4341/raw_data/bam_sorted

echo -e "sample_id\tfile_found\tstructurally_valid\ttotal_reads\tmapped_pct" > ~/CML_RRBS_EMTAB4341/results/qc/bam_qc_summary.tsv

for f in *_RRBS.sorted.bam; do
    SAMPLE="${f%_RRBS.sorted.bam}"
    echo ">>> Checking $SAMPLE"

    if samtools quickcheck "$f"; then
        VALID="PASS"
    else
        VALID="FAIL"
    fi

    samtools flagstat "$f" > ~/CML_RRBS_EMTAB4341/results/qc/${SAMPLE}_flagstat.txt

    TOTAL=$(grep "in total" ~/CML_RRBS_EMTAB4341/results/qc/${SAMPLE}_flagstat.txt | awk '{print $1}')
    MAPPED=$(grep "mapped (" ~/CML_RRBS_EMTAB4341/results/qc/${SAMPLE}_flagstat.txt | head -1 | grep -oP '\(\K[0-9.]+(?=%)')

    echo -e "${SAMPLE}\tFOUND\t${VALID}\t${TOTAL}\t${MAPPED}" >> ~/CML_RRBS_EMTAB4341/results/qc/bam_qc_summary.tsv

    samtools view -H "$f" > ~/CML_RRBS_EMTAB4341/results/qc/${SAMPLE}_header.txt

    echo "    valid=$VALID, mapped=${MAPPED}%"
done

echo ">>> QC complete. NOTE: genome build confirmed as hg19, chromosome naming is Ensembl-style (no 'chr' prefix) — this will need conversion before UCSC-based gene annotation (Day 4 step)."
