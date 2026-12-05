# CML RRBS Methylation Analysis — E-MTAB-4341

## Overview
This project reproduces and extends the RRBS (Reduced Representation Bisulfite Sequencing) DNA methylation analysis from Heller et al. (2016), studying DNA methylation changes during Chronic Myeloid Leukemia (CML) disease progression. The dataset comprises 36 samples spanning four disease stages: healthy controls, Chronic Phase (CP), Accelerated Phase (AP), and Blast Crisis (BC).

**Dataset:** ArrayExpress E-MTAB-4341
**Reference genome:** hg19 (GRCh37), Ensembl-style chromosome naming (no "chr" prefix)
**Sequencing type:** Single-end RRBS

## Sample Composition
| Stage | n | Notes |
|---|---|---|
| Control | 5 | Healthy donors (PB and BM) |
| CP (Chronic Phase) | 17 | Includes longitudinal timepoints for patient P1 |
| AP (Accelerated Phase) | 5 | |
| BC (Blast Crisis) | 9 | |

4 patients (P1-P4) have samples at multiple disease stages, enabling within-patient longitudinal validation in addition to the cross-sectional cohort comparisons.

## Pipeline

| Stage | Script | Purpose |
|---|---|---|
| 1 | `sort_bams.sh`, `01_bam_qc.sh` | Coordinate-sort BAMs, verify structural integrity, generate QC summary |
| 2 | `02_methylation_extraction.sh` | Bismark methylation extraction (CpG context, `--bedGraph`) |
| — | (manual fix) | Rebuilt `.cov` files from `CpG_context_*.txt.gz` to correct a `bismark2bedGraph` duplicate-emission bug (see `docs/duplicate_investigation.md`) |
| — | (manual filter) | Restricted to canonical chromosomes (1-22, X); excluded MT and unplaced scaffolds |
| 3 | `methylkit_single_comparison.R` | DMC (single-CpG) differential methylation, 5 pairwise comparisons |
| 4 | `methylkit_dmr_single_comparison.R` | DMR (1000bp tiled region) differential methylation, 5 pairwise comparisons |
| 5 | `05_global_methylation_trend.R` | Genome-wide weighted mean methylation per sample, trend across stages |
| 6 | `06_annotate_and_enrich.R` | Nearest-gene annotation (TxDb.Hsapiens.UCSC.hg19) + GO/KEGG enrichment |
| 6b | `06b_promoter_cpgisland_check.R` | Promoter window (TSS ±2kb/200bp) and CpG island overlap annotation |
| 7 | `07_consolidate_enrichment.R` | Consolidated summary of top enrichment terms per comparison |
| 7 | `07_longitudinal_validation_v2.R` | Within-patient trend validation (P1-P4), corrected disease-stage ordering |
| 8 | `08_annotate_gene_symbols.R` | Entrez ID to gene symbol mapping |
| 9 | `09_clustering_heatmap.R` | Hierarchical clustering, PCA, top-variable-CpG heatmap |
| 9 | `09_scan_target_genes_across_comparisons.R` | Cross-comparison scan for genes of interest |
| 11 | `11_permanova_variance.R` | PERMANOVA variance-explained analysis (disease stage vs. tissue source confounding) |

## Differential Methylation Comparisons
Five pairwise comparisons were run at both DMC (single-CpG) and DMR (1000bp region) resolution:
Control vs CP, CP vs AP, AP vs BC, CP vs BC, Control vs BC.

**Significance thresholds:** |methylation difference| ≥ 25%, FDR-adjusted q-value < 0.01.

| Comparison | Hyper DMC | Hypo DMC | Hyper DMR | Hypo DMR |
|---|---|---|---|---|
| Control vs CP | 157 | 270 | 28 | 34 |
| CP vs AP | 206 | 438 | 52 | 47 |
| AP vs BC | 1790 | 391 | 277 | 18 |
| CP vs BC | 467 | 107 | 147 | 6 |
| Control vs BC | 1456 | 484 | 380 | 41 |

**Key observation:** methylation changes shift from predominantly hypomethylated (Control→CP, CP→AP) to predominantly hypermethylated (AP→BC), suggesting a shift in the methylation landscape during progression toward blast crisis.

## Key Findings

- **ABL1**: A hypermethylated DMR overlapping the ABL1 gene body (chr9:133,711,001-133,712,000) was detected in both Control-vs-CP (+29.26%) and Control-vs-BC (+43.19%) comparisons, with the methylation difference increasing with disease progression. ABL1 forms the BCR::ABL1 fusion oncogene, the primary molecular driver of CML, making this a biologically significant finding directly relevant to CML pathogenesis.
- **IRX family genes** (IRX1, IRX2, IRX3): Recurrently identified as drivers of developmental GO term enrichment across multiple comparisons (AP-vs-BC hyper and hypo DMRs).
- **AP-vs-BC hypermethylated DMRs** show significant enrichment for kidney/nephron/renal developmental GO terms, driven by recurrent genes WT1, TACSTD2, KIF26B, IRX1, and WNK4 (present in 9-11 of 11 enriched terms).
- **Cadherin signaling pathway** was the strongest KEGG result overall (Control vs BC, 15 supporting genes, q = 0.0049), biologically relevant given cadherin signaling's role in cell-cell adhesion disruption during cancer progression.
- **Promoter + CpG island overlap**: genes overlapping both a promoter window and a CpG island (the strongest regulatory candidates) were identified; NDRG2 (established tumor suppressor), MORC2, and IRX3 were among the top recurrent hits across comparisons.

## Important Limitations
- RRBS/methylation association with a gene is based on nearest-gene proximity (within 10kb), not a confirmed regulatory relationship. Gene expression data (RNA-seq) would be required to establish causality.
- GO/KEGG enrichment was skipped for gene sets with fewer than 5 genes; absence of enrichment results does not imply absence of biological signal.
- In longitudinal patients (P2, P3, P4), the progression-stage sample was collected while the patient was on therapy (Imatinib/HAM), while the earlier-stage sample was treatment-naive — therapy exposure is a potential confound that cannot be fully separated from disease-stage effect in this dataset.
- Sample sizes per stage are modest, particularly AP (n=5); results for this group should be treated as more exploratory.
- "Duplicate" coordinate issue in early `.bismark.cov.gz` output (a `bismark2bedGraph` artifact) was identified and corrected by rebuilding coverage directly from read-level `CpG_context` calls — see `docs/duplicate_investigation.md` for full diagnostic detail.

## Folder Structure
