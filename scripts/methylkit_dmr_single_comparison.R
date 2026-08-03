# methylkit_dmr_single_comparison.R
# Usage: Rscript methylkit_dmr_single_comparison.R control CP
#
# Region-level (1000bp tiled) differential methylation analysis.
# Same memory-safety principles as the DMC script: one comparison per run,
# explicit rm()+gc() after each heavy step.

args <- commandArgs(trailingOnly = TRUE)
group_a <- args[1]
group_b <- args[2]

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
meta_path   <- file.path(project_root, "metadata", "sample_sheet.tsv")
dmr_out_dir <- file.path(project_root, "results", "methylkit", "DMR")
dir.create(dmr_out_dir, recursive = TRUE, showWarnings = FALSE)

suppressMessages(library(methylKit))

cat(">>> DMR comparison:", group_a, "vs", group_b, "\n")

meta <- read.delim(meta_path, stringsAsFactors = FALSE)
sub_meta <- meta[meta$disease_stage %in% c(group_a, group_b), ]
cat(">>> Samples in this comparison:", nrow(sub_meta), "\n")

file_list  <- as.list(sub_meta$file_path)
sample_ids <- as.list(sub_meta$sample_id)
treatment  <- ifelse(sub_meta$disease_stage == group_b, 1, 0)

raw_obj <- methRead(
  location  = file_list,
  sample.id = sample_ids,
  assembly  = "hg19",
  treatment = treatment,
  context   = "CpG",
  mincov    = 10,
  pipeline  = "bismarkCoverage"
)

filtered_obj <- filterByCoverage(raw_obj, lo.count = 10, lo.perc = NULL,
                                   hi.count = NULL, hi.perc = 99.9)
rm(raw_obj); gc()

normalized_obj <- normalizeCoverage(filtered_obj)
rm(filtered_obj); gc()

# Tiling into 1000bp windows BEFORE uniting keeps the object much smaller
# than per-CpG resolution — important for staying within RAM budget.
tiled_obj <- tileMethylCounts(normalized_obj, win.size = 1000, step.size = 1000, cov.bases = 3)
rm(normalized_obj); gc()

tiled_meth <- unite(tiled_obj, destrand = FALSE)
cat(">>> Shared 1000bp tiles after uniting:", nrow(tiled_meth), "\n")
rm(tiled_obj); gc()

diff_region <- calculateDiffMeth(tiled_meth)
dmr_hyper <- getMethylDiff(diff_region, difference = 25, qvalue = 0.01, type = "hyper")
dmr_hypo  <- getMethylDiff(diff_region, difference = 25, qvalue = 0.01, type = "hypo")

comp_name <- paste0(group_a, "_vs_", group_b)
write.table(getData(dmr_hyper), file.path(dmr_out_dir, paste0(comp_name, "_DMR_hyper.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(getData(dmr_hypo), file.path(dmr_out_dir, paste0(comp_name, "_DMR_hypo.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(">>> DMRs (hyper):", nrow(dmr_hyper), " | DMRs (hypo):", nrow(dmr_hypo), "\n")
cat(">>> DMR analysis complete for", comp_name, "\n")
