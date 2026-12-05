# 06b_promoter_cpgisland_check.R
project_root <- "/home/qsbrp2022/CML_RRBS_EMTAB4341"
suppressMessages({
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(AnnotationHub)
})

dmr_dir <- file.path(project_root, "results", "methylkit", "DMR_annotated")
out_dir <- dmr_dir

txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

# 1) Promoter windows: 2kb upstream, 200bp downstream of TSS
prom_gr <- promoters(genes(txdb), upstream = 2000, downstream = 200)

# 2) CpG islands from AnnotationHub (cached after first download)
ah <- AnnotationHub()
cgi_query <- query(ah, c("CpG Islands", "hg19"))
print(cgi_query)   # check the AH id, e.g. "AH5086"
cgi <- ah[[names(cgi_query)[1]]]   # adjust index if multiple hits

dmr_files <- list.files(dmr_dir, pattern = "_annotated\\.tsv$", full.names = TRUE)

for (f in dmr_files) {
  comp_name <- gsub("\\.tsv$", "", basename(f))
  cat(">>> Checking promoter/CGI overlap:", comp_name, "\n")

  dmr <- read.delim(f, stringsAsFactors = FALSE)
  if (nrow(dmr) == 0) { cat("    No DMRs, skipping.\n"); next }

  dmr$chr_ucsc <- paste0("chr", dmr$chr)
  dmr_gr <- GRanges(seqnames = dmr$chr_ucsc,
                     ranges = IRanges(start = dmr$start, end = dmr$end))

  dmr$in_promoter   <- overlapsAny(dmr_gr, prom_gr)
  dmr$in_cpg_island <- overlapsAny(dmr_gr, cgi)

  out_f <- file.path(out_dir, paste0(comp_name, "_promCGI.tsv"))
  write.table(dmr, out_f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("    Written:", out_f, "\n")
}
