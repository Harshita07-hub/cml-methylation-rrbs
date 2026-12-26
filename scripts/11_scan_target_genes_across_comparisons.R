#!/usr/bin/env Rscript
# 11_scan_target_genes_across_comparisons.R
#
# Purpose:
#   Check kaha-kaha ye specific genes (IRX1, IRX2, IRX3, PAX8, WT1, NPHS1,
#   WNK4, TACSTD2, BMP7, KIF26B) DMR-annotated gene lists mein appear karte
#   hain — across SAB comparisons/hyper-hypo, chahe wo enrichment
#   significance cross kare ya nahi. Ye batayega kya ye "IRX/PAX8/WT1
#   developmental module" sirf 2 significant hits tak limited hai, ya
#   underlying DMR gene lists mein aur bhi zyada comparisons mein present
#   hai (bas enrichment test threshold cross nahi kar paya).
#
# IMPORTANT: Ye script assume karta hai ki tumhare per-comparison DMR
#   annotated gene files results/methylkit/DMR_annotated/ mein hain, aur
#   unme ek gene-identifier column hai (symbol ya Entrez ID). Column ka
#   naam scripts/environment ke hisaab se vary kar sakta hai — agar
#   auto-detect fail ho, GENE_COL_CANDIDATES list mein apna actual
#   column naam add kar dena (neeche marked hai).

suppressMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

# ---- target gene set ----
target_symbols <- c("IRX1", "IRX2", "IRX3", "PAX8", "WT1",
                     "NPHS1", "WNK4", "TACSTD2", "BMP7", "KIF26B")

target_entrez <- suppressMessages(
  mapIds(org.Hs.eg.db, keys = target_symbols, keytype = "SYMBOL",
         column = "ENTREZID", multiVals = "first")
)
target_entrez <- unname(target_entrez[!is.na(target_entrez)])

# ---- locate candidate DMR annotated files ----
in_dir <- "results/methylkit/DMR_annotated"
all_files <- list.files(in_dir, pattern = "\\.tsv$", full.names = TRUE)

# exclude the enrichment output files themselves — we want the underlying
# gene lists that WENT INTO enrichment, not the enrichment results
gene_list_files <- all_files[!grepl("_GO_enrichment|_KEGG_enrichment", all_files)]

if (length(gene_list_files) == 0) {
  stop("No candidate DMR gene-list files found in ", in_dir,
       " (excluding *_GO_enrichment.tsv / *_KEGG_enrichment.tsv).\n",
       "Edit `in_dir` / the exclusion pattern above to match your actual file layout.")
}

# confirmed column names from actual file header:
#   chr  start  end  strand  pvalue  qvalue  meth.diff  chr_ucsc
#   nearest_gene_entrez  distance_to_gene  nearest_gene_symbol
GENE_COL_CANDIDATES <- c("nearest_gene_symbol")

find_gene_col <- function(df) {
  hit <- intersect(GENE_COL_CANDIDATES, names(df))
  if (length(hit) > 0) return(hit[1])
  NA_character_
}

results <- list()

for (f in gene_list_files) {
  df <- tryCatch(read.delim(f, stringsAsFactors = FALSE, check.names = FALSE),
                  error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) next

  col <- find_gene_col(df)
  if (is.na(col)) {
    message(">>> WARNING: no recognizable gene-ID column in ", basename(f),
            " (columns present: ", paste(names(df), collapse = ", "), ") — skipping.")
    next
  }

  vals <- as.character(df[[col]])
  hit_symbols <- intersect(toupper(vals), target_symbols)

  if (length(hit_symbols) > 0) {
    # also record how many DMR rows (not just unique genes) mention each hit,
    # since a gene can appear more than once (multiple nearby DMRs)
    n_rows <- sum(toupper(vals) %in% hit_symbols)
    results[[basename(f)]] <- list(genes = unique(hit_symbols), n_rows = n_rows)
  }
}

# ---- report ----
if (length(results) == 0) {
  message(">>> None of the target genes found in any DMR-annotated file.")
} else {
  message(">>> Target gene occurrences across DMR-annotated files:\n")
  for (fname in names(results)) {
    message(sprintf("  %-40s : %s  (%d DMR row(s) total)",
                     fname,
                     paste(results[[fname]]$genes, collapse = ", "),
                     results[[fname]]$n_rows))
  }

  # per-gene tally across files, for a quick "how widespread is this gene" view
  all_genes <- unlist(lapply(results, function(x) x$genes))
  message("\n>>> Per-gene tally (number of comparison files each gene appears in):")
  tally <- sort(table(all_genes), decreasing = TRUE)
  for (g in names(tally)) {
    message(sprintf("  %-10s : %d file(s)", g, tally[[g]]))
  }
}
