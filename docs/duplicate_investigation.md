cd ~/CML_RRBS_EMTAB4341/results/cov_fixed
for f in *.fixed.cov.gz; do
    dup=$(zcat "$f" | cut -f1,2 | sort | uniq -d | wc -l)
    echo "$f: $dup duplicates"
done
