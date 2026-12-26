# 12_clustering_heatmap.R
# Usage: Rscript 12_clustering_heatmap.R
#
# Runs ONCE across all 36 samples together (not per-comparison) — this is
# a cohort-level overview step, similar to Figure 1/2 style plots in papers
# like Heller et al. 2016.

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
meta_path <- file.path(project_root, "metadata", "sample_sheet.tsv")
fig_dir   <- file.path(project_root, "results", "figures")
cache_path <- file.path(project_root, "results", "methylkit", "meth_all_united.rds")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

suppressMessages({
  library(methylKit)
  library(pheatmap)
})

meta <- read.delim(meta_path, stringsAsFactors = FALSE)

if (file.exists(cache_path)) {

  cat(">>> Cached unite() object found, loading instead of recomputing...\n")
  meth_all <- readRDS(cache_path)

} else {

  file_list  <- as.list(meta$file_path)
  sample_ids <- as.list(meta$sample_id)
  stage_map <- c(control = 0, CP = 1, AP = 2, BC = 3)
  treatment <- as.numeric(stage_map[meta$disease_stage])

  cat(">>> Loading all 36 samples...\n")
  raw_obj <- methRead(
    location = file_list, sample.id = sample_ids, assembly = "hg19",
    treatment = treatment, context = "CpG", mincov = 10,
    pipeline = "bismarkCoverage"
  )

  filtered_obj <- filterByCoverage(raw_obj, lo.count = 10, lo.perc = NULL,
                                     hi.count = NULL, hi.perc = 99.9)
  rm(raw_obj); gc()

  normalized_obj <- normalizeCoverage(filtered_obj)
  rm(filtered_obj); gc()

  meth_all <- unite(normalized_obj, destrand = FALSE)
  cat(">>> CpGs shared across all 36 samples:", nrow(meth_all), "\n")
  rm(normalized_obj); gc()

  saveRDS(meth_all, cache_path)
  cat(">>> Cached meth_all to:", cache_path, "\n")
}

# --- Dendrogram (hierarchical clustering) ---
hc <- clusterSamples(meth_all, dist = "correlation", method = "ward.D2", plot = FALSE)

pdf(file.path(fig_dir, "sample_clustering_dendrogram.pdf"), width = 14, height = 8)
par(mar = c(10, 4, 4, 2))  # bigger bottom margin so long sample names aren't cut off
plot(hc, cex = 0.7, main = "Sample clustering (correlation, ward.D2)", xlab = "", sub = "")
dev.off()
cat(">>> Dendrogram saved.\n")

# --- PCA plot ---
pdf(file.path(fig_dir, "sample_pca.pdf"), width = 7, height = 6)
PCASamples(meth_all)
dev.off()
cat(">>> PCA plot saved.\n")

# --- Heatmap of top variable CpGs ---
perc_meth <- percMethylation(meth_all)
variances <- apply(perc_meth, 1, var, na.rm = TRUE)
top_idx <- order(variances, decreasing = TRUE)[1:min(500, length(variances))]
top_matrix <- perc_meth[top_idx, ]

annotation_col <- data.frame(
  disease_stage = meta$disease_stage,
  tissue_source = meta$tissue_source
)
rownames(annotation_col) <- meta$sample_id
png(file.path(fig_dir, "top_variable_CpG_heatmap.png"), width = 2200, height = 1400, res = 150)
pheatmap(top_matrix,
         annotation_col = annotation_col,
         show_rownames = FALSE,
         fontsize_col = 7,
         angle_col = 90,
         main = "Top 500 most variable CpGs across all samples")
dev.off()
cat(">>> Heatmap saved.\n")

cat(">>> All clustering/PCA/heatmap outputs done.\n")
