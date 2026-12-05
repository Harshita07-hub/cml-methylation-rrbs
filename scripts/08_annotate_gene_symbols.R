#!/usr/bin/env Rscript
# 08_annotate_gene_symbols.R
#
# Purpose:
#   Har enrichment summary file mein geneID column (Entrez IDs, "/" separated)
#   ko gene symbols mein convert karta hai, aur ek heuristic flag lagata hai
#   ki kya wo gene ek "usual suspect" developmental TF family se belong karta
#   hai (HOX, PAX, SOX, FOX, GATA, TBX, DLX, LHX, NKX, MSX, OTX, PITX, SIX,
#   IRX, EVX, ONECUT, POU, ZIC, EMX, EN1/EN2, BARX) — ye families commonly
#   bivalent/PRC2-target chromatin domains mein hoti hain aur virtually har
#   cancer type mein generically hypermethylated milti hain.
#
# NOTE: Ye ek NAME-PATTERN heuristic hai, curated ChIP-seq/PRC2-binding
#   database nahi. Iska use sirf "is it plausible this is a generic
#   bivalent-TF hit" ka quick triage ke liye karo — final claim ke liye
#   actual PRC2/H3K27me3 ChIP-seq overlap ya published bivalent gene lists
#   (e.g. Bernstein et al. 2006) se cross-check karna better hoga.
#
# Input:
#   results/summary/all_enrichment_summary.tsv
#   results/summary/top_enrichment_per_comparison.tsv
# Output:
#   results/summary/all_enrichment_summary_annotated.tsv
#   results/summary/top_enrichment_per_comparison_annotated.tsv

suppressMessages({
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("org.Hs.eg.db missing. Install with:\n",
         "  BiocManager::install('org.Hs.eg.db')")
  }
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

# ---- config ----
in_dir  <- "results/summary"
files   <- c("all_enrichment_summary.tsv", "top_enrichment_per_comparison.tsv")

# regex for "usual suspect" developmental TF families (bivalent/PRC2-prone)
bivalent_pattern <- paste0(
  "^(HOXA|HOXB|HOXC|HOXD|PAX[0-9]|SOX[0-9]|FOXA|FOXB|FOXC|FOXD|FOXE|FOXF",
  "|FOXG|FOXH|FOXJ|FOXK|FOXL|FOXM|FOXN|FOXO|FOXP|GATA[0-9]|TBX[0-9]",
  "|DLX[0-9]|LHX[0-9]|NKX[0-9-]|MSX[0-9]|OTX[0-9]|PITX[0-9]|SIX[0-9]",
  "|IRX[0-9]|EVX[0-9]|ONECUT[0-9]|POU[0-9]|ZIC[0-9]|EMX[0-9]|EN1$|EN2$",
  "|BARX[0-9])"
)

annotate_file <- function(fname) {
  path <- file.path(in_dir, fname)
  if (!file.exists(path)) {
    message(">>> Skipping (not found): ", path)
    return(invisible(NULL))
  }

  df <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)

  if (!"geneID" %in% names(df)) {
    message(">>> No geneID column in ", fname, ", skipping.")
    return(invisible(NULL))
  }

  # split "/"-joined Entrez IDs, map to symbols, rejoin
  symbols_col <- vapply(df$geneID, function(ids_str) {
    if (is.na(ids_str) || ids_str == "") return(NA_character_)
    ids <- strsplit(ids_str, "/")[[1]]
    syms <- suppressMessages(
      mapIds(org.Hs.eg.db, keys = ids, keytype = "ENTREZID",
             column = "SYMBOL", multiVals = "first")
    )
    syms[is.na(syms)] <- paste0("UNMAPPED:", ids[is.na(syms)])
    paste(syms, collapse = "/")
  }, character(1))

  df$gene_symbols <- symbols_col

  # flag if ANY gene in the hit matches the bivalent/PRC2-prone TF pattern
  df$likely_bivalent_TF_hit <- vapply(df$gene_symbols, function(syms_str) {
    if (is.na(syms_str)) return(FALSE)
    syms <- strsplit(syms_str, "/")[[1]]
    any(grepl(bivalent_pattern, syms, perl = TRUE))
  }, logical(1))

  out_name <- sub("\\.tsv$", "_annotated.tsv", fname)
  out_path <- file.path(in_dir, out_name)
  write.table(df, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  message(">>> Wrote: ", out_path)

  invisible(df)
}

results <- lapply(files, annotate_file)

# ---- quick summary to console ----
combined <- do.call(rbind, results[!vapply(results, is.null, logical(1))])
if (!is.null(combined) && "likely_bivalent_TF_hit" %in% names(combined)) {
  n_flagged <- sum(combined$likely_bivalent_TF_hit, na.rm = TRUE)
  n_total   <- nrow(combined)
  message(sprintf(
    ">>> %d / %d annotated rows contain at least one likely bivalent/PRC2-family TF gene.",
    n_flagged, n_total
  ))
  message(">>> Review these rows manually — flag is a name-pattern heuristic, not proof.")
}
