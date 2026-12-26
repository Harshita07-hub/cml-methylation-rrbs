# 09_consolidate_enrichment.R
# Consolidates all *_GO_enrichment.tsv and *_KEGG_enrichment.tsv files
# from results/methylkit/DMR_annotated/ into single summary tables.
# Flags "thin" results (small input gene set, or single-gene-driven terms)
# so weak enrichments aren't mistaken for robust findings.

project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
annot_dir <- file.path(project_root, "results", "methylkit", "DMR_annotated")
out_dir   <- file.path(project_root, "results", "summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- helper: extract comparison name + enrichment type from filename ---
parse_fname <- function(f) {
  base <- basename(f)
  type <- if (grepl("_GO_enrichment\\.tsv$", base)) "GO" else "KEGG"
  comp <- gsub("_(GO|KEGG)_enrichment\\.tsv$", "", base)
  list(comp = comp, type = type)
}

# --- gather annotated gene-list sizes per comparison (for context) ---
annot_files <- list.files(annot_dir, pattern = "_annotated\\.tsv$", full.names = TRUE)
gene_counts <- data.frame(comparison = character(), n_genes_input = integer(),
                          stringsAsFactors = FALSE)

for (f in annot_files) {
  comp <- gsub("_annotated\\.tsv$", "", basename(f))
  df <- tryCatch(read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(df)) next
  # matches the DIST_CUTOFF logic used in 07_annotate_and_enrich.R
  n_genes <- if ("distance_to_gene" %in% names(df)) {
    length(unique(na.omit(df$nearest_gene_entrez[!is.na(df$distance_to_gene) &
                                                    df$distance_to_gene < 10000])))
  } else {
    length(unique(na.omit(df$nearest_gene_entrez)))
  }
  gene_counts <- rbind(gene_counts, data.frame(comparison = comp, n_genes_input = n_genes))
}

# --- gather all enrichment result files ---
enrich_files <- list.files(annot_dir, pattern = "_(GO|KEGG)_enrichment\\.tsv$", full.names = TRUE)

all_results <- list()
for (f in enrich_files) {
  meta <- parse_fname(f)
  df <- tryCatch(read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) next
  df$comparison <- meta$comp
  df$enrichment_type <- meta$type
  all_results[[f]] <- df
}

# --- combine into one long table with consistent columns ---
keep_cols <- c("comparison", "enrichment_type", "ID", "Description",
               "GeneRatio", "pvalue", "p.adjust", "qvalue", "Count", "geneID")

combined <- do.call(rbind, lapply(all_results, function(df) {
  for (col in keep_cols) if (!col %in% names(df)) df[[col]] <- NA
  df[, keep_cols]
}))

# join in the input gene-set size for context
combined <- merge(combined, gene_counts, by = "comparison", all.x = TRUE)

# --- flag thin / low-confidence results ---
# Rule of thumb: flag if the input gene set was small (<20) OR the enriched
# term is driven by a single gene (Count == 1). Adjust thresholds as needed.
combined$low_confidence_flag <- ifelse(
  combined$n_genes_input < 20 | combined$Count <= 1,
  "LOW CONFIDENCE (small gene set / single-gene-driven)",
  ""
)

# sort: comparison, then type, then p.adjust ascending
combined <- combined[order(combined$comparison, combined$enrichment_type, combined$p.adjust), ]

write.table(combined, file.path(out_dir, "all_enrichment_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- also write a compact "top hit per comparison/type" view ---
top_hits <- do.call(rbind, lapply(split(combined, list(combined$comparison, combined$enrichment_type)),
                                   function(d) if (nrow(d) > 0) d[1, ] else NULL))
top_hits <- top_hits[order(top_hits$comparison, top_hits$enrichment_type), ]

write.table(top_hits, file.path(out_dir, "top_enrichment_per_comparison.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(">>> Wrote:\n")
cat("   ", file.path(out_dir, "all_enrichment_summary.tsv"), "\n")
cat("   ", file.path(out_dir, "top_enrichment_per_comparison.tsv"), "\n")
cat(">>> Comparisons with NO significant enrichment in either GO or KEGG:\n")
have_results <- unique(combined$comparison)
all_comps <- unique(gene_counts$comparison)
missing <- setdiff(all_comps, have_results)
if (length(missing) > 0) print(missing) else cat("   (none — every comparison had at least one hit)\n")
