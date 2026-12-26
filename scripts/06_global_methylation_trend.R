# 06_global_methylation_trend.R
# Usage: Rscript 06_global_methylation_trend.R

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"

suppressMessages({
  library(data.table)
  library(ggplot2)
})

meta <- read.delim(file.path(project_root, "metadata", "sample_sheet.tsv"), stringsAsFactors = FALSE)
fig_dir <- file.path(project_root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

compute_weighted_mean_meth <- function(file_path) {
  full_path <- file.path(project_root, file_path)
  if (!file.exists(full_path)) return(NA)
  dt <- fread(full_path, header = FALSE,
              col.names = c("chr", "start", "end", "pct_meth", "count_meth", "count_unmeth"))
  100 * sum(dt$count_meth) / (sum(dt$count_meth) + sum(dt$count_unmeth))
}

cat(">>> Computing global methylation % for all 36 samples...\n")
meta$global_pct_methylation <- sapply(meta$file_path, compute_weighted_mean_meth)

meta$disease_stage <- factor(meta$disease_stage, levels = c("control", "CP", "AP", "BC"))

stages <- levels(meta$disease_stage)
comparisons_list <- combn(stages, 2, simplify = FALSE)
pvals <- sapply(comparisons_list, function(pair) {
  x <- meta$global_pct_methylation[meta$disease_stage == pair[1]]
  y <- meta$global_pct_methylation[meta$disease_stage == pair[2]]
  wilcox.test(x, y)$p.value
})
pval_table <- data.frame(
  group_a = sapply(comparisons_list, `[`, 1),
  group_b = sapply(comparisons_list, `[`, 2),
  wilcoxon_pvalue = pvals
)
write.table(pval_table, file.path(fig_dir, "global_methylation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p <- ggplot(meta, aes(x = disease_stage, y = global_pct_methylation, color = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(width = 0.15, size = 2) +
  labs(title = "Global CpG methylation across CML disease stages",
       x = "Disease stage", y = "Weighted mean % CpG methylation") +
  theme_minimal(base_size = 13) + theme(legend.position = "none")

ggsave(file.path(fig_dir, "global_methylation_by_stage.png"), p, width = 6, height = 5, dpi = 300)

cat(">>> Done. Figure + stats saved in results/figures/\n")
