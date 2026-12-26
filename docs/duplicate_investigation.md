# Duplicate coordinates in Bismark coverage files

**Problem:** early `.bismark.cov.gz` files contained duplicate CpG coordinates, traced to `bismark2bedGraph`.

**Fix:** coverage was rebuilt for all 36 samples directly from the read-level `CpG_context_*.txt.gz` calls, then cross-checked against those calls with 0 mismatches.

**Check:** count duplicate positions in each rebuilt file. Each should report 0.

```bash
cd results/cov_fixed   # from the project root
for f in *.fixed.cov.gz; do
    dup=$(zcat "$f" | cut -f1,2 | sort | uniq -d | wc -l)
    echo "$f: $dup duplicates"
done
```
