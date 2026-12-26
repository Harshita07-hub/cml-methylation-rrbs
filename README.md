# Genome-wide DNA Methylation Analysis of CML Progression (RRBS, E-MTAB-4341)

A reanalysis of reduced representation bisulfite sequencing (RRBS) data from 36 samples, covering the progression of chronic myeloid leukemia (CML) from chronic phase to blast crisis. The workflow runs from aligned reads to differential methylation, functional annotation and within-patient analysis.

## Highlights

- **Blast crisis is dominated by hypermethylation:** 380 of 421 differentially methylated regions (90%) between controls and blast crisis gained methylation.
- **Disease stage, not tissue source, is associated with the methylation profile:** stage explains 13.8% of the variance (p = 0.001) and tissue 2.8% (p = 0.37).
- **The same direction appears within patients:** average methylation of the top progression-associated regions increased in all four patients with samples from more than one stage.
- **Developmental genes are recurrently affected,** including *WT1* and the *IRX* family.

## Background

CML is a myeloproliferative neoplasm driven by the BCR::ABL1 fusion gene, which results from the t(9;22) translocation. It can progress from chronic phase (CP) through accelerated phase (AP) to blast crisis (BC), an aggressive stage that resembles acute leukemia. BCR::ABL1 starts the disease, but progression involves further genetic and epigenetic changes.

DNA methylation is one such epigenetic mechanism. Increased methylation at promoter CpG islands is often associated with gene silencing, including silencing of tumor suppressor genes. This project addresses three questions:

1. How does DNA methylation change across the stages of CML?
2. Which genes and pathways are associated with these changes?
3. Are the changes also seen when the same patient is followed over time?

## Dataset and study design

| | |
|---|---|
| **Source** | ArrayExpress E-MTAB-4341, Heller et al. (2016) |
| **Samples** | 36 samples from 28 individuals (23 patients, 5 healthy donors) |
| **Assay** | Single-end RRBS, which enriches for CpG-rich regions of the genome |
| **Reference genome** | hg19 (GRCh37), Ensembl-style chromosome names |

| Stage | Samples | Individuals | Bone marrow | Peripheral blood |
|---|---|---|---|---|
| Control | 5 | 5 | 2 | 3 |
| CP | 17 | 15 | 11 | 6 |
| AP | 5 | 4 | 4 | 1 |
| BC | 9 | 8 | 5 | 4 |

Patients P1-P4 were sampled at more than one stage and are counted once in each. Clinical and sample information is in [`metadata/sample_sheet.tsv`](metadata/sample_sheet.tsv).

Five pairwise comparisons were performed: Control vs CP, CP vs AP, AP vs BC, CP vs BC and Control vs BC.

## Methods

### 1. Preprocessing and quality control

**1.1 Sorting and indexing** (`01_sort_bams.sh`)<br>
Aligned reads were sorted by genomic coordinate and indexed with samtools, as required for efficient access to specific regions.

**1.2 Alignment quality control** (`02_bam_qc.sh`)<br>
File integrity was tested with `samtools quickcheck`, and mapping statistics were collected with `samtools flagstat`. All 36 files passed. BAM headers were used to confirm the genome build and chromosome naming, which must match the annotation used later.

**1.3 Methylation calling** (`03_methylation_extraction.sh`)<br>
Bismark was used to count methylated and unmethylated reads at each cytosine. The analysis was restricted to CpG context, where almost all DNA methylation occurs in differentiated human cells.

**1.4 Correction of duplicate coordinates** (manual step)<br>
Quality checks showed duplicate CpG coordinates in the coverage files, traced to `bismark2bedGraph`. Coverage was rebuilt from the read-level CpG calls for all 36 samples and validated with 0 mismatches. Left uncorrected, duplicates could distort coverage and downstream statistics. See the [investigation notes](docs/duplicate_investigation.md).

**1.5 Chromosome filtering** (manual step)<br>
Only chromosomes 1-22 and X were retained. Mitochondrial DNA and unplaced scaffolds were excluded.

### 2. Differential methylation analysis

**2.1 Differentially methylated CpGs, DMCs** (`04_dmc_single_comparison.R`)<br>
Each comparison was analysed with methylKit:

| Step | Setting | Reason |
|---|---|---|
| Minimum coverage | 10 reads | Methylation percentages are unreliable at low depth |
| Maximum coverage | Remove above the 99.9th percentile | Very high coverage can indicate PCR bias |
| Normalization | Coverage normalized between samples | Reduces the effect of sequencing depth |
| Site selection | CpGs covered in all samples of the comparison | Every site is tested on the same samples |
| Significance | Difference of at least 25 percentage points and q < 0.01 | Requires both a large effect and statistical support |

**2.2 Differentially methylated regions, DMRs** (`05_dmr_single_comparison.R`)<br>
The same filters and thresholds were applied to non-overlapping 1,000 bp windows containing at least 3 covered CpGs. Neighbouring CpGs tend to have similar methylation, so combining them reduces noise and gives regions that are easier to interpret than single sites.

**2.3 Global methylation** (`06_global_methylation_trend.R`)<br>
A coverage-weighted methylation level was calculated for each sample. Stages were compared with the Wilcoxon rank-sum test, a non-parametric test suited to small groups.

### 3. Functional annotation

**3.1 Gene annotation and enrichment** (`07_annotate_and_enrich.R`)<br>
Each DMR was assigned to its nearest gene. clusterProfiler was then used to test for over-represented Gene Ontology (GO) biological processes and KEGG pathways, with Benjamini-Hochberg correction. Genes within 10 kb of a DMR were used for enrichment. The script in this repository is an earlier version without the KEGG step and the 10 kb filter; the saved results include both.

**3.2 Regulatory context** (`08_promoter_cpgisland_check.R`)<br>
DMRs were tested for overlap with promoters (2,000 bp upstream to 200 bp downstream of the transcription start site) and CpG islands. Regions overlapping both are the strongest candidates for an effect on gene expression.

**3.3 Summarizing enrichment results** (`09_consolidate_enrichment.R`, `10_annotate_gene_symbols.R`)<br>
Results from all comparisons were combined, and Entrez IDs were converted to gene symbols. Terms based on fewer than 20 input genes or on a single gene were flagged as low confidence. Terms containing developmental transcription factor families were also flagged, because these genes are commonly hypermethylated in many cancers.

**3.4 Recurrence of selected genes** (`11_scan_target_genes_across_comparisons.R`)<br>
Genes of interest, including *WT1* and the *IRX* family, were searched for across all comparisons.

### 4. Cohort-level and longitudinal analysis

**4.1 Clustering and dimensionality reduction** (`12_clustering_heatmap.R`)<br>
Hierarchical clustering (correlation distance, Ward's method) and principal component analysis (PCA) were performed on CpGs covered in all 36 samples. The 500 most variable CpGs were shown as a heatmap.

**4.2 Sources of variation** (`13_permanova_variance.R`)<br>
Because the cohort contains both bone marrow and blood, tissue source is a potential confounder. PERMANOVA (Bray-Curtis distance, 999 permutations) was used to estimate the variance explained by stage and tissue, each adjusted for the other. Patient identity was left out because 28 individuals across 36 samples leave too few degrees of freedom.

**4.3 Within-patient analysis** (`14_longitudinal_validation.R`)<br>
The 20 most significant hypermethylated DMRs from CP vs BC were measured in each sample from patients P1-P4. Each patient acts as their own control, which reduces the effect of differences between individuals.

## Results

### Global methylation

![Global CpG methylation by disease stage](results/figures/global_methylation_by_stage.png)

Global methylation differs between control and BC (Wilcoxon p = 0.002), control and AP (p = 0.016), and CP and BC (p = 0.021). The other three stage pairs are not significant. These p-values are not corrected for multiple testing.

### Differential methylation

Hypermethylated (hyper) and hypomethylated (hypo) refer to the second group relative to the first.

| Comparison | Hyper DMC | Hypo DMC | Hyper DMR | Hypo DMR |
|---|---|---|---|---|
| Control vs CP | 157 | 270 | 28 | 34 |
| CP vs AP | 206 | 438 | 52 | 47 |
| AP vs BC | 1790 | 391 | 277 | 18 |
| CP vs BC | 467 | 107 | 147 | 6 |
| Control vs BC | 1456 | 484 | 380 | 41 |

In the early comparisons (Control vs CP, CP vs AP), hypomethylated CpGs outnumber hypermethylated ones, while region counts are roughly balanced. All three BC comparisons are mainly hypermethylated at both levels, which suggests that the largest methylation changes occur at the transition to blast crisis.

**Compared with the original study:** the direction agrees. Heller et al. report about 600 differentially methylated CpGs in CP and about 6,500 in BC against controls, mostly with increased methylation. This analysis finds 427 and 1,940. The counts are not directly comparable, because processing and filtering may differ.

### Sample-level variation

![Top 500 most variable CpGs](results/figures/top_variable_CpG_heatmap.png)

Disease stage explains 13.8% of the variance (p = 0.001) and tissue source 2.8% (p = 0.37). Most of the variance (83.4%) is explained by neither, which points to substantial differences between individual samples. In the PCA, the two AP samples from patient P1 separate from the rest of the cohort. See the [PCA](results/figures/sample_pca.pdf) and [dendrogram](results/figures/sample_clustering_dendrogram.pdf).

### Genes and pathways

- **Kidney development terms:** enriched among AP vs BC hypermethylated regions, driven by a small shared set of genes (*WT1*, *IRX1*, *KIF26B*, *WNK4*, *TACSTD2*). These likely reflect methylation of developmental genes rather than kidney biology.
- **IRX genes:** *IRX1*, *IRX2* and *IRX3* are hypermethylated in both CP vs BC and Control vs BC. *IRX1* is also hypermethylated in AP vs BC.
- **Cadherin signaling:** the strongest KEGG result, in Control vs BC hypermethylated regions (15 genes, q = 0.0049).
- **Promoter and CpG island overlap:** *NDRG2* and *MORC2* are hypermethylated in all three BC comparisons, and *IRX3* in two.
- **ABL1:** one region in the gene (chr9:133,711,001-133,712,000) is hypermethylated in Control vs CP (+29.3 points) and Control vs BC (+43.2 points). *ABL1* is part of the BCR::ABL1 fusion that drives CML, but this result alone does not show an effect on its expression.

![GO enrichment, AP vs BC hypermethylated regions](results/figures/AP_vs_BC_DMR_hyper_GO_enrichment.png)

All enrichment results, with low-confidence terms flagged, are in [`results/summary/`](results/summary/).

### Within-patient changes

![Methylation within patients P1-P4](results/figures/longitudinal_validation_plot.png)

Mean methylation across the 20 selected regions increased with progression in all four patients.

| Patient | CP | Later stage | Therapy at CP | Therapy at later stage |
|---|---|---|---|---|
| P1 | 22.6% | 46.5% (AP) | None | Imatinib |
| P2 | 26.4% | 68.8% (BC) | None | Imatinib |
| P3 | 29.8% | 71.3% (BC) | None | HAM |
| P4 | 32.5% | 47.9% (BC) | Hydroxyurea | Imatinib |

## Limitations

- **Treatment effects:** all four longitudinal patients were on different treatment at the later stage, so the effects of therapy and progression cannot be separated.
- **Selection of longitudinal regions:** the 20 regions were chosen from a comparison that included these same patients. The within-patient result is therefore supportive evidence, not independent validation.
- **Non-independent samples:** some patients contributed more than one sample, but the group tests treat all samples as independent.
- **Overdispersion:** the methylKit tests were run without overdispersion correction, so significance may be overstated.
- **Sample size:** AP includes only 5 samples from 4 patients, so its results are exploratory.
- **Gene assignment:** nearest-gene annotation does not prove regulation. Gene expression data would be needed to test functional effects.
- **Cell composition:** the samples contain mixed cell types. Part of the signal may reflect the increase in immature cells during progression.

## Future work

- Repeat the differential analysis with overdispersion correction and tissue source as a covariate.
- Select longitudinal regions without using patients P1-P4, to obtain an independent test.
- Integrate RNA-seq data to identify genes where methylation and expression change together.

## Reproducing the analysis

1. Set the project path to your own folder: `project_root` in the R scripts that define it, and `~/CML_RRBS_EMTAB4341` in the shell scripts.
2. Run the scripts in numerical order, including the two manual steps after `03`. Run `04` and `05` once for each comparison:

   ```bash
   Rscript scripts/04_dmc_single_comparison.R control BC
   Rscript scripts/05_dmr_single_comparison.R control BC
   ```

3. Run `10` and `11` from the project root. Script `13` requires the output of `12`.

| Purpose | Tools |
|---|---|
| Read processing | samtools, Bismark |
| Differential methylation | methylKit |
| Annotation and enrichment | GenomicRanges, clusterProfiler, AnnotationHub, AnnotationDbi, org.Hs.eg.db, TxDb.Hsapiens.UCSC.hg19.knownGene |
| Statistics and visualization | vegan, pheatmap, ggplot2, dplyr, data.table |

## Repository structure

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
