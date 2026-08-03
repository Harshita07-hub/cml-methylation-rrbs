## Progress Log

- [x] BAM QC (36/36 samples PASS, hg19 confirmed, Ensembl chr naming)
- [x] Methylation extraction (Bismark, CpG-only via --bedGraph)
- [x] Fixed bismark2bedGraph duplicate-emission bug (rebuilt from CpG_context files)
- [x] Chromosome filtering (canonical: 1-22, X)
- [x] Clinical metadata finalized (36 samples, age/sex/tissue/BCR-ABL%/therapy)
- [x] methylKit DMC analysis (5 pairwise comparisons)
- [x] methylKit DMR analysis (5 pairwise comparisons, 1000bp tiles)
- [x] Global methylation trend (control/CP/AP/BC)
- [x] Sample clustering, PCA, heatmap
- [x] Gene annotation + GO pathway enrichment (complete, 6/10 comparisons with significant GO terms)- [ ] Longitudinal validation (P1-P4 patients)
- [ ] BCR/ABL correlation analysis
- [ ] Manuscript writing
