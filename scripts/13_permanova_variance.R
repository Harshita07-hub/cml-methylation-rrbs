# 13_permanova_variance.R
# Usage: Rscript 13_permanova_variance.R
#
# Quantifies how much of the methylation variance is explained by
# disease_stage vs tissue_source, using PERMANOVA.
#
# NOTE: patient_id was excluded from this model. With 28 unique patients
# across only 36 samples, including it as a predictor left just 5 residual
# degrees of freedom -- not enough for a reliable estimate (overfitting).

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
meta_path <- file.path(project_root, "metadata", "sample_sheet.tsv")
cache_path <- file.path(project_root, "results", "methylkit", "meth_all_united.rds")
out_dir <- file.path(project_root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressMessages({
  library(methylKit)
  library(vegan)
})

meta <- read.delim(meta_path, stringsAsFactors = FALSE)

cat(">>> Loading cached meth_all object...\n")
meth_all <- readRDS(cache_path)

# Get % methylation matrix: rows = CpGs, columns = samples
perc_meth <- percMethylation(meth_all)

# Remove rows with any NA (PERMANOVA needs complete data)
perc_meth <- perc_meth[complete.cases(perc_meth), ]
cat(">>> Using", nrow(perc_meth), "CpGs with complete data across all samples\n")

# Transpose: PERMANOVA wants samples as ROWS, CpGs as COLUMNS
sample_matrix <- t(perc_meth)

# Make sure metadata rows are in the SAME sample order as the matrix
meta_ordered <- meta[match(rownames(sample_matrix), meta$sample_id), ]

cat(">>> Computing distance matrix (Bray-Curtis)...\n")
dist_matrix <- vegdist(sample_matrix, method = "bray")

cat(">>> Running PERMANOVA (patient_id excluded -- see note above)...\n")
set.seed(42)
result <- adonis2(
  dist_matrix ~ disease_stage + tissue_source,
  data = meta_ordered,
  permutations = 999,
  by = "margin"
)

print(result)

write.table(as.data.frame(result), file.path(out_dir, "permanova_variance_explained.tsv"),
            sep = "\t", quote = FALSE, row.names = TRUE)

cat("\n>>> Saved results to results/figures/permanova_variance_explained.tsv\n")
cat(">>> Look at the R2 column for EACH variable separately: higher R2 = that variable explains more of the variance.\n")
cat(">>> Pr(>F) < 0.05 means that variable's effect is statistically significant.\n")
