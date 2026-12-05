# 07_longitudinal_validation.R
# Usage: Rscript 07_longitudinal_validation.R

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
})

meta <- read.delim(file.path(project_root, "metadata", "sample_sheet.tsv"), stringsAsFactors = FALSE)
cov_dir <- file.path(project_root, "results", "cov_canonical")
dmr_dir <- file.path(project_root, "results", "methylkit", "DMR")
fig_dir <- file.path(project_root, "results", "figures")

top_dmrs <- read.delim(file.path(dmr_dir, "CP_vs_BC_DMR_hyper.tsv"), stringsAsFactors = FALSE)
top_dmrs <- head(top_dmrs[order(top_dmrs$qvalue), ], 20)

cat(">>> Checking", nrow(top_dmrs), "top DMRs within individual longitudinal patients\n")

longitudinal_patients <- unique(meta$patient_id[meta$is_longitudinal_patient == "yes"])
cat(">>> Longitudinal patients found:", paste(longitudinal_patients, collapse = ", "), "\n")

compute_region_methylation <- function(sample_id, region_chr, region_start, region_end, cov_dir) {
  f <- file.path(cov_dir, paste0(sample_id, ".canonical.cov.gz"))
  if (!file.exists(f)) return(NA)
  dt <- fread(f, header = FALSE,
              col.names = c("chr", "start", "end", "pct_meth", "count_meth", "count_unmeth"))
  region_rows <- dt[chr == region_chr & start >= region_start & start <= region_end]
  if (nrow(region_rows) == 0) return(NA)
  total_meth   <- sum(region_rows$count_meth)
  total_unmeth <- sum(region_rows$count_unmeth)
  return(100 * total_meth / (total_meth + total_unmeth))
}

results <- data.frame()
for (patient in longitudinal_patients) {
  patient_samples <- meta[meta$patient_id == patient, ]
  patient_samples <- patient_samples[order(match(patient_samples$disease_stage, c("control","CP","AP","BC"))), ]

  for (i in seq_len(nrow(top_dmrs))) {
    for (j in seq_len(nrow(patient_samples))) {
      pct <- compute_region_methylation(
        patient_samples$sample_id[j],
        top_dmrs$chr[i], top_dmrs$start[i], top_dmrs$end[i], cov_dir
      )
      results <- rbind(results, data.frame(
        patient_id      = patient,
        sample_id       = patient_samples$sample_id[j],
        disease_stage   = as.character(patient_samples$disease_stage[j]),
        therapy_at_sampling = patient_samples$therapy_at_sampling[j],
        dmr_region      = paste0(top_dmrs$chr[i], ":", top_dmrs$start[i], "-", top_dmrs$end[i]),
        pct_methylation = pct
      ))
    }
  }
}

results$disease_stage <- factor(results$disease_stage, levels = c("CP", "AP", "BC"))

write.table(results, file.path(fig_dir, "longitudinal_validation_v2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

region_check <- results %>%
  group_by(patient_id, dmr_region) %>%
  summarise(n_stages = n_distinct(disease_stage), .groups = "drop")
cat(">>> Region-consistency check (should show 2-3 stages per patient per region):\n")
print(table(region_check$patient_id, region_check$n_stages))

patient_means <- results %>%
  group_by(patient_id, disease_stage) %>%
  summarise(mean_pct = mean(pct_methylation, na.rm = TRUE), .groups = "drop")

p <- ggplot() +
  geom_line(data = results,
            aes(x = disease_stage, y = pct_methylation,
                group = interaction(patient_id, dmr_region), color = patient_id),
            alpha = 0.12, linewidth = 0.4) +
  geom_line(data = patient_means,
            aes(x = disease_stage, y = mean_pct, group = patient_id, color = patient_id),
            linewidth = 1.4) +
  geom_point(data = patient_means,
             aes(x = disease_stage, y = mean_pct, color = patient_id),
             size = 3) +
  labs(
    title = "Within-patient methylation trend across disease progression",
    subtitle = "Bold line = mean of top 20 CP-vs-BC DMRs per patient; faint lines = individual DMRs",
    x = "Disease stage (CP \u2192 AP \u2192 BC)", y = "% methylation", color = "Patient"
  ) +
  theme_minimal(base_size = 13)

ggsave(file.path(fig_dir, "longitudinal_validation_plot_v2.png"), p, width = 8, height = 6, dpi = 300)

p_supp <- ggplot(patient_means %>%
                    left_join(results %>% distinct(patient_id, disease_stage, therapy_at_sampling),
                              by = c("patient_id", "disease_stage")),
                  aes(x = disease_stage, y = mean_pct, group = patient_id)) +
  geom_line(color = "grey40") +
  geom_point(aes(shape = therapy_at_sampling), size = 3, color = "black") +
  facet_wrap(~patient_id) +
  labs(title = "Supplementary: therapy status at each timepoint (per patient)",
       x = "Disease stage", y = "Mean % methylation", shape = "Therapy at sampling") +
  theme_minimal(base_size = 12)

ggsave(file.path(fig_dir, "longitudinal_validation_therapy_supplementary_v2.png"), p_supp, width = 9, height = 7, dpi = 300)

cat(">>> Done. Main plot + supplementary therapy plot saved.\n")
cat(">>> VERIFY: x-axis should now read CP -> AP -> BC (left to right), not alphabetical.\n")
