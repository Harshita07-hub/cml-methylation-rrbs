# methylkit_single_comparison.R
# Usage (Linux terminal se): Rscript methylkit_single_comparison.R control CP
#
# WHY separate runs per comparison: RAM ko control mein rakhne ke liye, har
# comparison apni khud ki fresh R process mein chalta hai, isliye memory
# kabhi accumulate nahi hoti purane comparisons se.

args <- commandArgs(trailingOnly = TRUE)
group_a <- args[1]   # e.g. "control"
group_b <- args[2]   # e.g. "CP"

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
meta_path    <- file.path(project_root, "metadata", "sample_sheet.tsv")
dmc_out_dir  <- file.path(project_root, "results", "methylkit", "DMC")
dir.create(dmc_out_dir, recursive = TRUE, showWarnings = FALSE)

suppressMessages(library(methylKit))

cat(">>> Comparison:", group_a, "vs", group_b, "\n")

# --- STEP 1: Load only the relevant rows from metadata ---
meta <- read.delim(meta_path, stringsAsFactors = FALSE)
sub_meta <- meta[meta$disease_stage %in% c(group_a, group_b), ]
cat(">>> Samples in this comparison:", nrow(sub_meta), "\n")

file_list  <- as.list(sub_meta$file_path)
sample_ids <- as.list(sub_meta$sample_id)
treatment  <- ifelse(sub_meta$disease_stage == group_b, 1, 0)

# --- STEP 2: Read data with an early coverage filter ---
raw_obj <- methRead(
  location  = file_list,
  sample.id = sample_ids,
  assembly  = "hg19",
  treatment = treatment,
  context   = "CpG",
  mincov    = 10,
  pipeline  = "bismarkCoverage"
)

# --- STEP 3: Filter extreme-high coverage, free memory ---
filtered_obj <- filterByCoverage(raw_obj, lo.count = 10, lo.perc = NULL,
                                   hi.count = NULL, hi.perc = 99.9)
rm(raw_obj); gc()

# --- STEP 4: Normalize + unite, then free memory ---
normalized_obj <- normalizeCoverage(filtered_obj)
rm(filtered_obj); gc()

meth_obj <- unite(normalized_obj, destrand = FALSE)
cat(">>> Shared CpGs after uniting:", nrow(meth_obj), "\n")
rm(normalized_obj); gc()

# --- STEP 5: DMC (single-CpG) analysis ---
diff_cpg <- calculateDiffMeth(meth_obj)
dmc_hyper <- getMethylDiff(diff_cpg, difference = 25, qvalue = 0.01, type = "hyper")
dmc_hypo  <- getMethylDiff(diff_cpg, difference = 25, qvalue = 0.01, type = "hypo")

comp_name <- paste0(group_a, "_vs_", group_b)
write.table(getData(dmc_hyper), file.path(dmc_out_dir, paste0(comp_name, "_DMC_hyper.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(getData(dmc_hypo), file.path(dmc_out_dir, paste0(comp_name, "_DMC_hypo.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(">>> DMCs (hyper):", nrow(dmc_hyper), " | DMCs (hypo):", nrow(dmc_hypo), "\n")

cat(">>> DMC analysis complete for", comp_name, "\n")
