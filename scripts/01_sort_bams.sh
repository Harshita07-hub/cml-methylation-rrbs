for f in *_RRBS.bam; do
    OUT="${f%.bam}.sorted.bam"
    if [[ -f "$OUT" ]]; then
        echo "Skipping $f — already sorted"
        continue
    fi
    echo "Sorting $f ..."
    samtools sort -@ 4 -o "$OUT" "$f"
    samtools index "$OUT"
    echo "Done: $OUT"
done
