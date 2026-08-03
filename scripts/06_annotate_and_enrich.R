# 06_annotate_and_enrich.R
project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"

suppressMessages({
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(org.Hs.eg.db)
  library(clusterProfiler)
})

dmr_dir <- file.path(project_root, "results", "methylkit", "DMR")
out_dir <- file.path(project_root, "results", "methylkit", "DMR_annotated")
fig_dir <- file.path(project_root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
gene_ranges <- genes(txdb)

dmr_files <- list.files(dmr_dir, pattern = "\\.tsv$", full.names = TRUE)

for (f in dmr_files) {
  comp_name <- gsub("\\.tsv$", "", basename(f))
  cat(">>> Annotating:", comp_name, "\n")

  dmr <- read.delim(f, stringsAsFactors = FALSE)
  if (nrow(dmr) == 0) { cat("    No DMRs, skipping.\n"); next }

  # Ensembl-style ("1","2","X") -> UCSC-style ("chr1","chr2","chrX")
  dmr$chr_ucsc <- paste0("chr", dmr$chr)

  dmr_gr <- GRanges(seqnames = dmr$chr_ucsc,
                     ranges = IRanges(start = dmr$start, end = dmr$end))

  nearest_idx <- nearest(dmr_gr, gene_ranges)
  dmr$nearest_gene_entrez <- names(gene_ranges)[nearest_idx]
  dmr$nearest_gene_symbol <- suppressMessages(
    mapIds(org.Hs.eg.db, keys = dmr$nearest_gene_entrez,
           column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
  )

  write.table(dmr, file.path(out_dir, paste0(comp_name, "_annotated.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  gene_list <- unique(na.omit(dmr$nearest_gene_entrez))
  cat("    Genes for enrichment:", length(gene_list), "\n")
  if (length(gene_list) < 5) { cat("    Too few genes for GO enrichment.\n"); next }

  ego <- tryCatch(
    enrichGO(gene = gene_list, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
             ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2),
    error = function(e) { cat("    enrichGO failed:", conditionMessage(e), "\n"); NULL }
  )

  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    write.table(as.data.frame(ego), file.path(out_dir, paste0(comp_name, "_GO_enrichment.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    png(file.path(fig_dir, paste0(comp_name, "_GO_enrichment.png")), width = 900, height = 700)
    print(clusterProfiler::dotplot(ego, showCategory = 15) + ggplot2::ggtitle(comp_name))
    dev.off()
    cat("    GO plot saved.\n")
  } else {
    cat("    No significant GO terms.\n")
  }
}
cat(">>> All comparisons annotated.\n")
