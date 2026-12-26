# CML RRBS Methylation Analysis (E-MTAB-4341)

Chronic myeloid leukemia (CML) is a blood cancer that can move through three stages: chronic phase (CP), accelerated phase (AP) and blast crisis (BC). This project asks how DNA methylation changes along the way.

It reanalyses and extends the reduced representation bisulfite sequencing (RRBS) data from Heller et al. (2016).

**Main result:** methylation mostly increases by blast crisis. Compared with healthy controls, 380 regions gained methylation and 41 lost it.

| | |
|---|---|
| **Dataset** | ArrayExpress E-MTAB-4341 |
| **Samples** | 36 samples from 28 individuals (23 patients, 5 healthy donors) |
| **Sequencing** | Single-end RRBS |
| **Reference genome** | hg19 (GRCh37), Ensembl-style chromosome names (no `chr` prefix) |

## Key terms

| Term | Simple meaning |
|---|---|
| DNA methylation | A small chemical tag on DNA that can help switch genes off |
| CpG site | A place where C is followed by G in the DNA; most tags are found here |
| RRBS | A method that measures methylation in the CpG-rich parts of the genome |
| Hypermethylated / hypomethylated | More / less methylation than the group it is compared with |
| DMC / DMR | A single CpG site / a 1,000 bp region with a clear methylation difference |
| q-value | A p-value corrected for running many tests |

## Samples

| Stage | Samples | Individuals | Bone marrow | Peripheral blood |
|---|---|---|---|---|
| Control | 5 | 5 | 2 | 3 |
| Chronic phase (CP) | 17 | 15 | 11 | 6 |
| Accelerated phase (AP) | 5 | 4 | 4 | 1 |
| Blast crisis (BC) | 9 | 8 | 5 | 4 |

Patients P1-P4 were sampled at more than one stage, so they count once in each stage they appear in. Full details are in [`metadata/sample_sheet.tsv`](metadata/sample_sheet.tsv).

## How the analysis was done, step by step

Scripts are in [`scripts/`](scripts/) and are numbered in run order.

### Part 1: Prepare the data

**Step 1. Sort the BAM files** (`01_sort_bams.sh`)<br>
A BAM file holds sequencing reads that are already aligned to the genome. This step sorts the reads by position with samtools and creates an index, so that later tools can find any region quickly.

**Step 2. Check quality** (`02_bam_qc.sh`)<br>
Checks that each BAM file is complete, and records the total reads and the percentage that mapped to the genome. All 36 files passed. The files use hg19 with chromosome names like `1`, not `chr1`.

**Step 3. Extract methylation** (`03_methylation_extraction.sh`)<br>
Bismark reads each file and counts, at every CpG site, how many reads are methylated and how many are not. Only CpG sites are used, because most methylation in human blood cells occurs there.

**Step 4. Fix duplicate positions** (manual step)<br>
Some Bismark coverage files listed the same CpG position more than once. The coverage files were rebuilt from the read-level calls for all 36 samples and checked against them, with 0 mismatches. See the [notes](docs/duplicate_investigation.md).

**Step 5. Keep the main chromosomes** (manual step)<br>
Only chromosomes 1-22 and X were kept. Mitochondrial DNA and unplaced fragments were removed.

### Part 2: Find methylation differences

**Step 6. Compare single CpG sites** (`04_dmc_single_comparison.R`)<br>
methylKit compares two disease stages at a time:

1. Keep sites covered by at least 10 reads, and remove the top 0.1% with unusually high coverage.
2. Normalize coverage so that samples are comparable.
3. Keep only sites found in every sample of the comparison.
4. Report sites with a difference of at least 25 percentage points and q < 0.01.

**Step 7. Compare regions** (`05_dmr_single_comparison.R`)<br>
Uses the same filters and cutoffs as Step 6, but groups CpGs into 1,000 bp windows with at least 3 covered CpGs each. A change across a whole region is usually more reliable than a change at one site.

**Step 8. Compare overall methylation** (`06_global_methylation_trend.R`)<br>
Calculates one overall methylation percentage per sample, then compares the stages with Wilcoxon tests.

### Part 3: Understand what the regions mean

**Step 9. Find genes and pathways** (`07_annotate_and_enrich.R`)<br>
Links each region to its nearest gene, then tests whether those genes share a biological function (GO) or pathway (KEGG). The script saved here is an earlier version: it does not include the KEGG test or the 10 kb distance limit used for the saved results.

**Step 10. Check promoters and CpG islands** (`08_promoter_cpgisland_check.R`)<br>
Marks regions that overlap a promoter (2,000 bp before to 200 bp after a gene start) or a CpG island. Methylation in these places is more likely to affect gene activity.

**Step 11. Combine the enrichment results** (`09_consolidate_enrichment.R`)<br>
Puts all GO and KEGG results into one table. Results are marked low confidence if they come from fewer than 20 input genes or from a single gene.

**Step 12. Add gene names** (`10_annotate_gene_symbols.R`)<br>
Changes gene ID numbers into readable names, such as `7490` to *WT1*. It also marks developmental gene families that are often methylated in cancer.

**Step 13. Look up selected genes** (`11_scan_target_genes_across_comparisons.R`)<br>
Checks in which comparisons genes of interest, such as *IRX1* and *WT1*, appear.

### Part 4: Look at the samples as a whole

**Step 14. Group similar samples** (`12_clustering_heatmap.R`)<br>
Uses CpGs found in all 36 samples to draw a clustering tree, a PCA plot and a heatmap of the 500 most variable CpGs.

**Step 15. Test stage against tissue** (`13_permanova_variance.R`)<br>
Some samples are bone marrow and some are blood. PERMANOVA measures how much of the variation comes from disease stage and how much from tissue. It needs the output of Step 14.

**Step 16. Follow the same patients over time** (`14_longitudinal_validation.R`)<br>
Takes the top 20 regions with higher methylation in BC than CP, and checks how they change within patients P1-P4.

## How to run it

1. Change the project path to your own folder: `project_root` in the R scripts that define it, and `~/CML_RRBS_EMTAB4341` in the shell scripts.
2. Run the scripts in number order. Run `04` and `05` once for each comparison:

   ```bash
   Rscript scripts/04_dmc_single_comparison.R control BC
   Rscript scripts/05_dmr_single_comparison.R control BC
   ```

3. Run `10` and `11` from the main project folder.

**Tools:** samtools, Bismark, and R with methylKit, GenomicRanges, clusterProfiler, TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db, AnnotationDbi, AnnotationHub, vegan, pheatmap, ggplot2, dplyr and data.table.

## Results

### Global methylation

![Global CpG methylation by disease stage](results/figures/global_methylation_by_stage.png)

Global methylation differs between control and BC (Wilcoxon p = 0.002), control and AP (p = 0.016), and CP and BC (p = 0.021). The other three stage pairs are not significant. These p-values are not corrected for multiple testing.

### Differential methylation

The table counts sites (DMC) and regions (DMR) that passed the cutoffs in Steps 6 and 7. Hyper and hypo describe the second group compared with the first.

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
- **Repeated samples:** some patients contribute more than one sample, but the group tests treat samples as independent. The tests also do not adjust for extra variation between samples (overdispersion). Significance may therefore be overstated.
- **Small groups:** AP has only 5 samples from 4 patients and should be treated as exploratory.
- **Gene assignment:** regions are linked to the nearest gene. Without expression data, this does not show regulation.
- **Enrichment:** gene sets with fewer than 5 genes were skipped, and several others are small.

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
