# 07_longitudinal_validation.R
# Usage: Rscript 07_longitudinal_validation.R

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"

suppressMessages({
  library(data.table)
  library(ggplot2)
})

meta <- read.delim(file.path(project_root, "metadata", "sample_sheet.tsv"), stringsAsFactors = FALSE)
cov_dir <- file.path(project_root, "results", "cov_canonical")
dmr_dir <- file.path(project_root, "results", "methylkit", "DMR")
fig_dir <- file.path(project_root, "results", "figures")

# --- STEP 1: Load top DMRs from the main CP-vs-BC comparison ---
top_dmrs <- read.delim(file.path(dmr_dir, "CP_vs_BC_DMR_hyper.tsv"), stringsAsFactors = FALSE)
top_dmrs <- head(top_dmrs[order(top_dmrs$qvalue), ], 20)

cat(">>> Checking", nrow(top_dmrs), "top DMRs within individual longitudinal patients\n")

# --- STEP 2: Compute methylation % at each DMR region for each patient's samples ---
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
  patient_samples$disease_stage <- factor(patient_samples$disease_stage,
                                           levels = c("control", "CP", "AP", "BC"))
  patient_samples <- patient_samples[order(patient_samples$disease_stage), ]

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

write.table(results, file.path(fig_dir, "longitudinal_validation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- STEP 3: Plot ---
p <- ggplot(results, aes(x = disease_stage, y = pct_methylation,
                          group = interaction(patient_id, dmr_region),
                          color = patient_id)) +
  geom_line(alpha = 0.4) +
  geom_point(aes(shape = therapy_at_sampling), size = 2) +
  labs(
    title = "Within-patient methylation trend across disease progression",
    subtitle = "Top 20 CP-vs-BC DMRs, checked in each longitudinal patient's own samples",
    x = "Disease stage", y = "% methylation in DMR region",
    shape = "Therapy at sampling"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(fig_dir, "longitudinal_validation_plot.png"), p, width = 8, height = 6, dpi = 300)

cat(">>> Done.\n")
cat(">>> VERIFY: lines should trend upward as disease_stage progresses.\n")
cat(">>> Shape aesthetic marks therapy-at-sampling — if trend only appears at\n")
cat("    therapy-exposed points, discuss this as a confound in Discussion.\n")
