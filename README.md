# CML RRBS Methylation Analysis (E-MTAB-4341)

DNA methylation changes across the stages of chronic myeloid leukemia (CML), from healthy controls to blast crisis. This project reanalyses and extends the reduced representation bisulfite sequencing (RRBS) data from Heller et al. (2016).

**Main result:** hypermethylation dominates in blast crisis. Control vs BC gives 380 hypermethylated and 41 hypomethylated regions.

| | |
|---|---|
| **Dataset** | ArrayExpress E-MTAB-4341 |
| **Samples** | 36 samples from 28 individuals (23 patients, 5 healthy donors) |
| **Sequencing** | Single-end RRBS |
| **Reference genome** | hg19 (GRCh37), Ensembl-style chromosome names (no `chr` prefix) |

## Samples

| Stage | Samples | Individuals | Bone marrow | Peripheral blood |
|---|---|---|---|---|
| Control | 5 | 5 | 2 | 3 |
| Chronic phase (CP) | 17 | 15 | 11 | 6 |
| Accelerated phase (AP) | 5 | 4 | 4 | 1 |
| Blast crisis (BC) | 9 | 8 | 5 | 4 |

Patients P1-P4 were sampled at more than one stage, so they count once in each stage they appear in. Full details are in [`metadata/sample_sheet.tsv`](metadata/sample_sheet.tsv).

## Results

### Global methylation

![Global CpG methylation by disease stage](results/figures/global_methylation_by_stage.png)

Global methylation differs between control and BC (Wilcoxon p = 0.002), control and AP (p = 0.016), and CP and BC (p = 0.021). The other three stage pairs are not significant. These p-values are not corrected for multiple testing.

### Differential methylation

Thresholds: methylation difference of at least 25 percentage points and q < 0.01. DMC = single CpG; DMR = 1,000 bp region. Hyper and hypo describe the second group relative to the first.

| Comparison | Hyper DMC | Hypo DMC | Hyper DMR | Hypo DMR |
|---|---|---|---|---|
| Control vs CP | 157 | 270 | 28 | 34 |
| CP vs AP | 206 | 438 | 52 | 47 |
| AP vs BC | 1790 | 391 | 277 | 18 |
| CP vs BC | 467 | 107 | 147 | 6 |
| Control vs BC | 1456 | 484 | 380 | 41 |

In the early comparisons (Control vs CP, CP vs AP), hypomethylated CpGs outnumber hypermethylated ones, while region counts are roughly balanced. All three BC comparisons are mainly hypermethylated at both levels.

**Compared with the original study:** the direction agrees. Heller et al. report about 600 differentially methylated CpGs in CP and about 6,500 in BC against controls, mostly with increased methylation. This analysis finds 427 and 1,940. The counts are not directly comparable, because processing and filtering may differ.

### Stage explains more variance than tissue

![Top 500 most variable CpGs](results/figures/top_variable_CpG_heatmap.png)

In a PERMANOVA, disease stage explains 13.8% of the variance (p = 0.001) and tissue source 2.8% (p = 0.37). Most of the variance (83.4%) is explained by neither. See also the [PCA](results/figures/sample_pca.pdf) and [dendrogram](results/figures/sample_clustering_dendrogram.pdf).

### Genes and pathways

- **Kidney development terms:** enriched among AP vs BC hypermethylated regions, driven by a small shared set of genes (*WT1*, *IRX1*, *KIF26B*, *WNK4*, *TACSTD2*). These likely reflect methylation of developmental genes rather than kidney biology.
- **IRX genes:** *IRX1*, *IRX2* and *IRX3* are hypermethylated in both CP vs BC and Control vs BC. *IRX1* is also hypermethylated in AP vs BC.
- **Cadherin signaling:** the strongest KEGG result, in Control vs BC hypermethylated regions (15 genes, q = 0.0049).
- **Promoter and CpG island overlap:** *NDRG2* and *MORC2* are hypermethylated in all three BC comparisons, and *IRX3* in two.
- **ABL1:** one region in the gene (chr9:133,711,001-133,712,000) is hypermethylated in Control vs CP (+29.3 points) and Control vs BC (+43.2 points). *ABL1* is part of the BCR::ABL1 fusion that drives CML, but this result alone does not show an effect on its expression.

![GO enrichment, AP vs BC hypermethylated regions](results/figures/AP_vs_BC_DMR_hyper_GO_enrichment.png)

All enrichment results, with low-confidence terms flagged, are in [`results/summary/`](results/summary/).

### Within-patient trend

![Methylation within patients P1-P4](results/figures/longitudinal_validation_plot.png)

Mean methylation across the top 20 CP vs BC hypermethylated regions rises with progression in all four patients.

| Patient | CP | Later stage | Therapy at CP | Therapy at later stage |
|---|---|---|---|---|
| P1 | 22.6% | 46.5% (AP) | None | Imatinib |
| P2 | 26.4% | 68.8% (BC) | None | Imatinib |
| P3 | 29.8% | 71.3% (BC) | None | HAM |
| P4 | 32.5% | 47.9% (BC) | Hydroxyurea | Imatinib |

## Limitations

- **Therapy:** all four longitudinal patients were on different treatment at the later stage, so therapy and progression cannot be separated.
- **Not independent validation:** the 20 regions came from the CP vs BC comparison, which included samples from these same patients.
- **Repeated samples:** some patients contribute more than one sample, but the group tests treat samples as independent. No overdispersion correction was applied either, so significance may be overstated.
- **Small groups:** AP has only 5 samples from 4 patients and should be treated as exploratory.
- **Gene assignment:** regions are linked to the nearest gene. Without expression data, this does not show regulation.
- **Enrichment:** gene sets with fewer than 5 genes were skipped, and several others are small.

## Pipeline

Scripts are in [`scripts/`](scripts/), numbered in run order.

| Script | Purpose |
|---|---|
| `01_sort_bams.sh` | Sort and index BAM files |
| `02_bam_qc.sh` | Check BAM integrity and mapping |
| `03_methylation_extraction.sh` | Extract CpG methylation with Bismark |
| *(manual step)* | Rebuild coverage files to fix [duplicate coordinates](docs/duplicate_investigation.md) |
| *(manual step)* | Keep chromosomes 1-22 and X |
| `04_dmc_single_comparison.R` | Single-CpG differential methylation |
| `05_dmr_single_comparison.R` | Region-level differential methylation |
| `06_global_methylation_trend.R` | Global methylation by stage |
| `07_annotate_and_enrich.R` | Nearest-gene annotation and enrichment |
| `08_promoter_cpgisland_check.R` | Promoter and CpG island overlap |
| `09_consolidate_enrichment.R` | Combine and flag enrichment results |
| `10_annotate_gene_symbols.R` | Convert Entrez IDs to gene symbols |
| `11_scan_target_genes_across_comparisons.R` | Look up selected genes in every comparison |
| `12_clustering_heatmap.R` | Clustering, PCA and heatmap |
| `13_permanova_variance.R` | Variance explained by stage and tissue (needs output from 12) |
| `14_longitudinal_validation.R` | Within-patient trends |

### Running it

1. Set `project_root` at the top of each R script that defines it, and the `~/CML_RRBS_EMTAB4341` paths in the shell scripts, to your own folder.
2. Run scripts 04 and 05 once per comparison, for example:

   ```bash
   Rscript scripts/05_dmr_single_comparison.R control BC
   ```

3. Run scripts 10 and 11 from the project root.

**Tools:** samtools, Bismark, and R with methylKit, GenomicRanges, clusterProfiler, TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db, AnnotationDbi, AnnotationHub, vegan, pheatmap, ggplot2, dplyr and data.table.

**Known gap:** `07_annotate_and_enrich.R` is an earlier version. It does not include the KEGG step or the 10 kb distance filter used for the saved results.

## Folder structure

```text
├── docs/                    Notes on the duplicate-coordinate fix
├── metadata/                Sample sheet
├── results/
│   ├── figures/             Plots and their summary tables
│   ├── methylkit/
│   │   ├── DMR/             Significant regions per comparison
│   │   └── DMR_annotated/   Regions with genes, plus enrichment tables
│   └── summary/             Combined enrichment results
└── scripts/                 Analysis scripts in run order
```

Raw data, reference files, logs and large intermediate files are not included in this repository.

## Reference

Heller G, et al. Next-generation sequencing identifies major DNA methylation changes during progression of Ph+ chronic myeloid leukemia. *Leukemia* 2016;30(9):1861-1868. [doi:10.1038/leu.2016.143](https://doi.org/10.1038/leu.2016.143)
