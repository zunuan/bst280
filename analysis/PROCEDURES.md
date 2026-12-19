# LUAD & LUSC vs. GTEx lung: procedure log

Written step by step as the analysis runs. Every decision below was confirmed by the team before the step was executed.
Nothing has been pushed or published anywhere; all outputs are local under `analysis/`.

## 0. Environment

- Host: `erishpc-compute-016`, 2 cores. R 4.5.3, conda env `/data/pinello/SHARED_SOFTWARE/envs/za145_envs/bst280`.
- Present before the analysis: DESeq2 1.50.2, SummarizedExperiment 1.40.0, ggplot2 4.0.4, dplyr 1.2.1, matrixStats 1.5.0.
- Installed for the analysis (decision: install into `bst280`), channels `conda-forge` then `bioconda`:
  `mamba install -y -p <env> -c conda-forge -c bioconda r-wgcna bioconductor-limma bioconductor-edger bioconductor-clusterprofiler bioconductor-fgsea r-msigdbr bioconductor-org.hs.eg.db r-pheatmap bioconductor-complexheatmap bioconductor-sva bioconductor-reactomepa bioconductor-pandar bioconductor-netzoor r-irkernel jupyterlab nbconvert r-ggrepel r-cluster r-uwot`
- Notebook: R (IRkernel), `analysis/LUAD_LUSC_GTEx_analysis.ipynb`.

## 1. Data inventory (read-only inspection)

Tools: `readRDS()`, `SummarizedExperiment::assay()/colData()/rowData()/rowRanges()`, defaults.

| | LUAD | LUSC | GTEx lung |
|---|---|---|---|
| File | `tcga_cancer/tcga_luad.rds` | `tcga_cancer/tcga_lusc.rds` | `gtex_normal/gtex_lung.rds` |
| Samples | 515 | 498 | 604 |
| Genes | 39,630 | 41,223 | 38,146 |
| Sample type | all Primary Tumor | all Primary Tumor | all Lung |
| Sex | 277 F / 238 M | 130 F / 368 M | 196 F / 408 M |
| Age | years, 20 missing | years, 13 missing | 10-year bins, 0 missing |
| Stage "not reported" | 8 | 4 | n/a |
| Min. uniquely mapped reads | 57.5% | 32.0% | 20.9% |

Findings:

- Assays: `raw_counts`, `logtpm`. No NA in either assay in any file.
- `raw_counts` are recount3 base-pair coverage sums (column sums about 5e9), not read counts.
- `logtpm` is natural log: `sum(exp(logtpm) - 1)` is about 1e6 per sample, so the assay is ln(TPM + 1).
- 33,089 genes are shared by the three files (versioned Ensembl IDs); 17,443 are protein-coding, 37 are on chrM.
- GTEx: 40 samples flagged `smafrze == "EXCLUDE"`; 2 non-TruSeq libraries and all 5 duplicate-donor samples are among those 40.
- TCGA: one sample per patient, no FFPE, single centre (UNC), no adjacent-normal samples.
- Tumor vs. normal is completely confounded with study (TCGA vs. GTEx; about 48 bp vs. 76 bp mates). This cannot be batch-corrected and limits interpretation of every tumor-vs-normal contrast.

## 2. Decisions for preprocessing (confirmed)

| Question | Decision |
|---|---|
| Expression values for DE | Use `logtpm` with limma (not DESeq2 on `raw_counts`). This departs from the proposal's DESeq2. |
| GTEx `EXCLUDE` samples | Drop all 40, keeping 564. |
| Gene types | Protein-coding only; mitochondrial genes removed. |
| Low-expression filter | Keep a gene if TPM > 1 (ln(TPM+1) > ln 2 = 0.693) in at least 20% of samples of at least one group. |
| Normalization | `logtpm` used unchanged (natural log). DE cut-off |log2FC| > 1 is applied as |ln FC| > 0.693. |
| Low unique-mapping samples (< 70%: 25 GTEx, 1 LUAD, 1 LUSC) | Keep, flag on plots, decide after PCA. |

## 3. Decisions for exploratory analysis (confirmed)

| Question | Decision |
|---|---|
| Highly variable genes | Top 2,000 by variance of ln(TPM+1) across all samples. |
| PCA | `prcomp(center = TRUE, scale. = FALSE)`. |
| Hierarchical clustering | Distance 1 - Pearson correlation, linkage `ward.D2`, for samples and genes. |
| k-means | k = 2 to 6, `nstart = 25`, `iter.max = 100`, seed 280; silhouette width and adjusted Rand index against LUAD/LUSC/GTEx labels. |
| Outlier nomination | Rule A: more than 3 MAD from own group's centre on PC1 to PC5, or clustering with another group. Rule B: mean within-group Pearson correlation more than 3 SD below the group mean. Report both and the overlap. Nothing is removed without confirmation. |

## 4. Preprocessing and exploratory analysis: results

Script: `scripts/01_preprocess_eda.R`; log: `results/01_log.txt`.

Tools and parameters:

- Gene filter: `gene_type == "protein_coding"`, `seqnames != "chrM"`, `rowMeans(logtpm > log(2)) >= 0.20` in at least one group.
- HVGs: `matrixStats::rowVars()`, top 2,000.
- PCA: `stats::prcomp(t(X[hvg, ]), center = TRUE, scale. = FALSE)`.
- PC-covariate association: `lm(PC ~ covariate)`, R-squared and F-test p-value, PC1 to PC5.
- Hierarchical clustering: `as.dist(1 - cor(x))` (Pearson), `hclust(method = "ward.D2")`; `cutree(k = 3)`.
- Heatmap: `pheatmap` 1.0.13, row z-scores clipped to [-3, 3], supplied `hclust` trees.
- k-means: `kmeans(centers = k, nstart = 25, iter.max = 100)`, k = 2..6, `set.seed(280)`, on the 2,000-HVG matrix; `cluster::silhouette()` on Euclidean distance; adjusted Rand index against the group label.
- Outlier rule A: |PC - group median| / `mad()` > 3 on any of PC1..PC5, or membership of a k = 3 cluster (k-means or hclust) whose majority group differs from the sample's label.
- Outlier rule B: mean within-group Pearson correlation over all filtered genes < group mean - 3 SD.

Results:

- Samples: 515 LUAD, 498 LUSC, 564 GTEx (1,577).
- Genes: 33,089 shared -> 17,443 protein-coding -> 17,430 non-mitochondrial -> 16,263 expressed. 13 duplicated gene symbols remain.
- Variance explained: PC1 41.7%, PC2 11.0%, PC3 4.3%, PC4 2.9%, PC5 2.4%.
- PC1 separates GTEx from tumors (R-squared with group 0.92, with study 0.84); PC2 separates LUAD from LUSC (R-squared 0.75).
- Sex: R-squared 0.07 on PC2 over all samples (LUSC is 74% male). Stage: at most 0.02 within tumors. Unique-mapping rate: at most 0.05 anywhere.
- Within GTEx, RIN explains 37% of PC2 and 29% of PC3; chrM read fraction explains 26% of PC2.
- TCGA batch number is nested within cohort (R-squared with PC2 0.79 vs 0.78 for group), so it cannot be separated from LUAD/LUSC.
- Hierarchical clustering at k = 3: GTEx 562/564 in one cluster; LUAD 505/515 in one; LUSC 439/498 in one (59 LUSC with LUAD).
- k-means: silhouette 0.323 (k=2), 0.289 (k=3), 0.243 (k=4), 0.150 (k=5), 0.116 (k=6); ARI vs labels 0.584, 0.887, 0.790, 0.621, 0.519. k = 3 recovers the labels best.
- k-means k = 3: all 564 GTEx together, plus 4 LUAD and 2 LUSC; 12 LUAD in the LUSC cluster, 47 LUSC in the LUAD cluster.
- Outlier nominations (GTEx / LUAD / LUSC): rule A 3-MAD 9 / 17 / 31; rule A cluster mismatch 2 / 20 / 66; rule B 10 / 5 / 4; A and B 3 / 1 / 4; any rule 17 / 31 / 70.
- Low-mapping samples: the 25 GTEx ones have mean within-group correlation 0.911 (other GTEx 0.909) and none sits apart; only 1 is nominated by any rule. The LUAD one (TCGA-44-3917, 57.5%) is nominated by A and B. The LUSC one (32.0%) is not nominated.

Figures: `figures/01_pca_group_PC1_PC2.png`, `01_pca_group_PC3_PC4.png`, `01_pca_sex_PC1_PC2.png`, `01_pca_scree.png`, `01_heatmap_hvg.png`, `01_pca_outlier_candidates.png`.
Tables: `results/01_sample_table_with_outlier_flags.csv`, `01_pc_covariate_association.csv`, `01_kmeans_summary.csv`.

Note: `sva` in the env fails to load ("installed before R 4.0.0"), so ComBat is unavailable unless it is reinstalled.


## 5. k-means figures

Script: `scripts/02_plot_kmeans.R` (ggplot2; reads `results/01_kmeans_summary.csv` and the km2..km6 columns of `results/01_sample_table_with_outlier_flags.csv`; no re-clustering).

- `figures/02_kmeans_metrics_vs_k.png`: silhouette, ARI and total within-cluster SS against k.
- `figures/02_kmeans_pca_by_k.png`: PC1/PC2 coloured by cluster for each k, shape = group.
- `figures/02_kmeans_k3_pca.png`: k = 3 on PC1/PC2; the 65 samples in a cluster led by another group are ringed (16 LUAD, 49 LUSC, 0 GTEx).
- `figures/02_kmeans_contingency.png`: cluster x group counts for each k.

## 5. Decisions after exploratory analysis (confirmed)

| Question | Decision |
|---|---|
| Outlier removal | Remove none; all 1,577 samples kept. Flags stay in `results/01_sample_table_with_outlier_flags.csv`. |
| Tumors clustering with the other subtype (46 by both methods) | Keep with the TCGA pathology label. |
| Covariates | `~ 0 + group + sex`. No age (missing for 33 tumors, binned in GTEx), no stage (tumor only), no batch correction (study and batch inseparable from group). |
| limma settings | limma-trend: `eBayes(trend = TRUE, robust = TRUE)`; contrasts LUAD - GTEx and LUSC - GTEx; BH FDR < 0.05 and |log2FC| > 1. |

## 6. Differential expression: results (proposal II.a, II.b)

Scripts: `scripts/02_differential_expression.R`, `scripts/02b_direct_subtype_contrast.R`; logs `results/02_log.txt`, `results/02b_log.txt`.

Tools and parameters:

- `limma` 3.68.5: `lmFit(X, design)`; `makeContrasts()`; `contrasts.fit()`; `eBayes(trend = TRUE, robust = TRUE)`; `topTable(number = Inf, adjust.method = "BH", sort.by = "none")`.
- Input is ln(TPM+1); coefficients divided by ln(2) to report log2FC.
- DEG PCA: `prcomp(center = TRUE, scale. = FALSE)` on all DEGs.
- DEG clustering: 1 - Pearson, `hclust(method = "ward.D2")`; sample k-means k = 2..6 and gene k-means k = 2..8 on row z-scores (`nstart = 25`, `iter.max = 100`, seed 280).
- Volcano plots: `ggplot2` + `ggrepel::geom_text_repel(max.overlaps = 30)`, top 20 DEGs by |log2FC| labelled.

Results:

| | LUAD vs GTEx | LUSC vs GTEx | LUAD vs LUSC |
|---|---|---|---|
| FDR < 0.05, no fold-change cut | 14,910 | 15,193 | 13,494 |
| Up, with fold-change cut | 1,013 | 1,614 | 574 (LUAD > LUSC) |
| Down, with fold-change cut | 2,801 | 3,313 | 671 (LUSC > LUAD) |

- Proposal classes: 3,089 shared same direction, 30 shared opposite direction, 695 LUAD-specific, 1,808 LUSC-specific; 5,622 DEGs in total. Jaccard overlap of the two DEG lists 0.555. log2FC correlation between the two contrasts 0.843.
- 579 of 695 LUAD-specific and 1,538 of 1,808 LUSC-specific genes are FDR < 0.05 in the same direction in the other subtype and fail only the fold-change cut.
- About 92% of genes pass FDR < 0.05 in each tumor-vs-GTEx contrast, consistent with the TCGA-vs-GTEx study difference adding to biology.
- DEG PCA: PC1 44.1%, PC2 9.9%; group R-squared 0.916 and 0.723.
- Sample clustering on DEGs: k-means k = 3 ARI 0.896; hclust k = 3 ARI 0.801.
- Gene k-means silhouette: 0.581 (k=2), 0.471 (k=3), 0.227 (k=4). At k = 3 the clusters are: high in LUAD (473 genes), high in LUSC (1,675), high in normal lung (3,474).

Decision (confirmed): add a direct LUAD - LUSC contrast and report strict subtype-specific lists.
Strict rule: proposal class is subtype-specific, and LUAD - LUSC has FDR < 0.05 and |log2FC| > 1 in the direction of that subtype's own change.

- Strict lists: LUAD-specific 135 up / 78 down; LUSC-specific 325 up / 205 down; 30 opposite-direction genes. 32 strict-specific genes are on chrX/chrY.
- 262 shared same-direction DEGs also differ in magnitude between subtypes.
- LUSC-specific up: KRT5, CALML3, KRT6B, DSG3, KRT14, TP63. LUSC-specific down: SFTA2, NKX2-1, SFTA3, SLC34A2, SFTPB, KRT7.
- LUAD-specific up: XAGE1B, SPINK1, XAGE1A, CLDN3, SPDEF, MUC21, MUC5B.

Tables: `results/02_limma_LUAD_vs_GTEx.csv`, `02_limma_LUSC_vs_GTEx.csv`, `02_limma_LUAD_vs_LUSC.csv`, `02_DEG_classification.csv`.
Figures: `figures/02_volcano_*.png`, `02_log2FC_LUAD_vs_LUSC.png`, `02_pca_DEGs.png`, `02_heatmap_DEGs.png`.

## 7. WGCNA soft threshold (proposal III.a)

Decisions (confirmed): genes = all 5,622 DEGs in both networks; signed network, `bicor` with `maxPOutliers = 0.1`; power = lowest with scale-free signed R-squared >= 0.80 per subtype; module detection with default parameters.

Script: `scripts/03a_wgcna_soft_threshold.R`. Tool: `WGCNA` 1.74 `pickSoftThreshold(powerVector = 1:20, networkType = "signed", corFnc = "bicor", corOptions = list(maxPOutliers = 0.1))`; `goodSamplesGenes()` defaults.

- LUAD (515 x 5,622): `goodSamplesGenes` all OK. R-squared 0.694 at power 12, 0.830 at 13, 0.873 at 14. Selected power 13 (mean connectivity 19.1).
- LUSC (498 x 5,622): all OK. R-squared 0.772 at power 11, 0.862 at 12, 0.893 at 13. Selected power 12 (mean connectivity 23.5).
- 30 genes in LUAD and 13 in LUSC have MAD = 0 (zero TPM in over half the samples); `bicor` falls back to Pearson for these.

Table: `results/03_wgcna_soft_threshold.csv`. Figure: `figures/03_wgcna_soft_threshold.png`.

## 8. WGCNA modules and hub genes (proposal III.a)

Decisions (confirmed): `blockwiseModules` function defaults with a single block; power 13 for LUAD and 12 for LUSC; hub = kME > 0.8 with the top 10 per module reported.
The call of modules as subtype-specific or common is postponed until the module enrichment results exist; it will be decided from enrichment plus the overlap test together.

Script: `scripts/03b_wgcna_modules.R`; log `results/03b_log.txt`.

Tools and parameters (`WGCNA` 1.74):

- `blockwiseModules(power = 13 | 12, networkType = "signed", TOMType = "signed", corType = "bicor", maxPOutliers = 0.1, minModuleSize = 20, mergeCutHeight = 0.15, deepSplit = 2, pamRespectsDendro = TRUE, maxBlockSize = 6000, numericLabels = TRUE, randomSeed = 280)`.
- `moduleEigengenes()` defaults; kME = `bicor(expression, eigengenes, maxPOutliers = 0.1)`; a gene's kME is taken against its own module.
- Module overlap (descriptive only): Jaccard index and `phyper(k - 1, n_LUSC, N - n_LUSC, n_LUAD, lower.tail = FALSE)` with N = 5,622, BH over 144 module pairs. Grey excluded.

Results:

- LUAD: 12 modules, 921 unassigned (grey) genes. LUSC: 12 modules, 555 unassigned.
- Module colours are assigned independently in each network, so the same colour does not mean the same module.

| LUAD module | Genes | Hubs | Top hubs | Best LUSC match (Jaccard) |
|---|---|---|---|---|
| turquoise | 1,003 | 124 | KPNA2, KIF23, CKAP2L, EXO1, CENPA | blue (0.638) |
| blue | 907 | 75 | NPIPA1, TUBGCP6, NXF1, LENG8 | turquoise (0.567) |
| brown | 661 | 7 | RAPGEF2, FYCO1, VPS13D, DOCK9, MACF1 | turquoise (0.174) |
| yellow | 607 | 102 | NCKAP1L, CD4, LAIR1, MNDA, ITGAM | yellow (0.459) |
| green | 446 | 22 | ADH1B, INMT, SCN4B, ABCA8, TCF21 | brown (0.205) |
| red | 314 | 56 | MSRB3, PRKG1, ZEB1, MYLK, PDGFRB | green (0.369) |
| black | 256 | 43 | RHOJ, CDH5, CD34, ROBO4, TIE1 | brown (0.197) |
| pink | 127 | 21 | COL3A1, COL1A1, ADAM12, MMP2, THY1 | green (0.177) |
| magenta | 116 | 35 | CD247, ITGAL, ZAP70, ACAP1 | yellow (0.173) |
| purple | 115 | 27 | DNAI1, CFAP52, ZBBX, TEKT1, RSPH4A | tan (0.602) |
| greenyellow | 86 | 22 | PCDHG cluster genes | black (0.159) |
| tan | 63 | 1 | TRIM16L | greenyellow (0.247) |

| LUSC module | Genes | Hubs | Top hubs | Best LUAD match (Jaccard) |
|---|---|---|---|---|
| turquoise | 1,224 | 37 | NKTR, RBM6, NPIPA1, GIGYF1, RBM5 | blue (0.567) |
| blue | 753 | 14 | BUB1, CDC6, NCAPH, CDC25A, SGO1 | turquoise (0.638) |
| brown | 669 | 16 | A2M, CDH5, DLC1, ACVRL1, RHOJ | green (0.205) |
| yellow | 630 | 158 | DOCK2, NCKAP1L, PTPRC, WAS, IL10RA | yellow (0.459) |
| green | 399 | 84 | PDGFRB, TIMP2, LAMA4, BGN, COL8A1 | red (0.369) |
| red | 275 | 1 | KRT6C | turquoise (0.036, FDR 1.0) |
| black | 250 | 16 | ACTN1, PCDHG cluster genes | greenyellow (0.159) |
| pink | 244 | 32 | SFTA3, AQP4, SFTA2, FOLR1, NKX2-1 | green (0.137) |
| magenta | 220 | 4 | ABCC5, SOX2, NTRK2, FOXE1 | tan (0.068) |
| purple | 197 | 11 | FXR1, PSMD2, PRKCI, DCUN1D1 | turquoise (0.090) |
| greenyellow | 124 | 15 | SRXN1, CYP4F3, CYP4F11, SLC7A11, ME1 | tan (0.247) |
| tan | 82 | 10 | ZMYND10, DNAI1, RSPH1, CFAP65 | purple (0.602) |

- Strict LUSC-specific DEGs concentrate in LUSC red (106), pink (84), magenta (72) and purple (53).
- Strict LUAD-specific DEGs are spread thinly: the most in any LUAD module is 23 (brown); 122 sit in LUAD grey.
- `bicor` used Pearson for the zero-MAD genes (30 in LUAD, 13 in LUSC), as warned.

Tables: `results/03_wgcna_{LUAD,LUSC}_gene_modules.csv`, `03_wgcna_{LUAD,LUSC}_eigengenes.csv`, `03_wgcna_module_summary.csv`, `03_wgcna_module_overlap.csv`.
Figures: `figures/03_wgcna_{LUAD,LUSC}_dendrogram.png`, `03_wgcna_module_overlap_jaccard.png`.

Module network graph (visualisation only; script `scripts/03c_wgcna_module_network.R`, log `results/03c_log.txt`):

- Signed TOM recomputed with `TOMsimilarityFromExpr()` and the same parameters as `blockwiseModules` above (TOM is not saved by 03b).
- Nodes = top 10 genes by kME in each non-grey module (120 per subtype). Edges = each gene's 4 strongest TOM neighbours among those genes (union). Layout `igraph` Fruchterman-Reingold weighted by TOM, seed 280. Legend labels = top module pathway from section 10.
- LUAD: 353 edges, 93% within-module. LUSC: 364 edges, 95% within-module.

Table: `results/03_wgcna_module_network_edges.csv`. Figures: `figures/03_wgcna_{LUAD,LUSC}_module_network.png`.

## 9. PANDA regulatory networks (proposal III.b): setup

Decisions (confirmed): 16,195 expressed genes with a motif entry as targets; the 802 TFs that pass the expression filter; `netZooR::panda()` defaults with `mode = "intersection"`; all samples per group (564 GTEx, 515 LUAD, 498 LUSC); differential TFs = top 20 gained and top 20 lost by targeting-score difference in each tumor-vs-GTEx comparison; a TF's target set = genes in the top (or bottom) 5% of that TF's edge-weight difference.

Script: `scripts/04a_panda_networks.R`. Tool: `netZooR` 1.14.2 `panda(motif, expr, ppi, alpha = 0.1, hamming = 0.001, cor.method = "pearson", zScale = TRUE, mode = "intersection", output = "regulatory", progress = TRUE)`.

- Inputs after restriction: 802 TFs, 16,195 genes, 1,932,852 motif edges, 83,048 protein-interaction edges. Expression rows renamed to unversioned Ensembl IDs to match the motif file.
- Checking the available PANDA functions made `reticulate` download a private Python 3.11 and numpy to `~/.cache/uv` (126 MB). Not used by the analysis.

## 10. Enrichment: gene sets, module over-representation, DE GSEA (proposal III.c and deferred II.c)

Decisions (confirmed): MSigDB GOBP (`C5 GO:BP`), KEGG legacy (`C2 CP:KEGG_LEGACY`), Reactome (`C2 CP:REACTOME`); background matched to each analysis (5,622 DEGs for modules, 16,195 PANDA genes for TF targets); rankings = limma t for LUAD vs GTEx and LUSC vs GTEx, plus gene targeting difference for the same two comparisons (no LUAD vs LUSC ranking); set size 15 to 500; BH FDR < 0.05 within each collection and list.

Scripts: `scripts/05a_enrichment_modules_DE.R`, `scripts/05b_module_comparison_table.R`; log `results/05a_log.txt`.

Tools and parameters:

- `msigdbr` 26.1.1, MSigDB 2026.1.Hs, `ensembl_gene` identifiers: 7,538 GOBP, 186 KEGG, 1,839 Reactome sets. Local copy: `results/05_msigdb_gene_sets.rds`.
- Over-representation: `clusterProfiler` 4.18.4 `enricher(gene, universe, TERM2GENE, minGSSize = 15, maxGSSize = 500, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)`, then FDR < 0.05. `enricher` drops background genes that have no annotation in the collection (annotated: 4,899 GOBP, 1,643 KEGG, 3,396 Reactome of 5,622).
- GSEA: `fgsea` 1.36.2 `fgseaMultilevel(pathways, stats, minSize = 15, maxSize = 500, eps = 0, nproc = 1)`, `set.seed(280)`; stats = limma moderated t over 16,263 genes.

Module results (top pathway; number of significant pathways):

| LUAD module | Top pathway | Significant | LUSC module | Top pathway | Significant |
|---|---|---|---|---|---|
| turquoise | Cell cycle | 428 | blue | Cell cycle | 406 |
| blue | mRNA processing | 16 | turquoise | RNA splicing | 35 |
| yellow | Regulation of immune response | 482 | yellow | Regulation of immune response | 510 |
| purple | Cilium movement | 25 | tan | Cilium movement | 32 |
| pink | Extracellular matrix organization | 211 | green | Extracellular matrix organization | 228 |
| black | Vasculature development | 138 | brown | Vasculature development | 138 |
| tan | Ketone metabolism, NFE2L2 targets | 99 | greenyellow | NFE2L2 nuclear events | 61 |
| greenyellow | Homophilic cell adhesion | 2 | black | Homophilic cell adhesion | 15 |
| magenta | Lymphocyte activation | 173 | red | Cornified envelope, keratinization | 29 |
| red | Vasculature and muscle development | 222 | pink | Surfactant metabolism | 9 |
| brown | Rho GTPase cycle | 131 | magenta | Xenobiotic metabolism (cytochrome P450) | 75 |
| green | Neuroactive ligand-receptor interaction | 62 | purple | Signaling by ROBO receptors | 2 |

Rows pair modules by similar function where one exists; the last four rows are not counterparts of each other.
Evidence table for the common / specific call (gene Jaccard, hypergeometric FDR, pathway Jaccard): `results/05_module_comparison_evidence.csv`.

DE GSEA results:

- Sets tested per ranking: 3,902 GOBP, 172 KEGG, 1,108 Reactome.
- Significant, LUAD vs GTEx: 331 up, 704 down. LUSC vs GTEx: 679 up, 772 down.
- Up in both: mitochondrial translation, DNA replication, cell-cycle checkpoints; LUSC also keratinization and cornified envelope. Down in both: muscle contraction, vasculogenesis, lymph vessel development.
- NES correlation LUAD vs LUSC 0.871 over 5,067 sets; 837 significant in both in the same direction, 0 in opposite directions, 198 LUAD only, 531 LUSC only.
- Missing values: `fgseaMultilevel` returned NA p-values for 112 sets in LUAD (79 GOBP, 2 KEGG, 31 Reactome) and 13 in LUSC (12 GOBP, 1 Reactome). All have positive enrichment scores and 139 to 498 genes, and include cell-cycle and translation sets. Cause: the t-statistics are unbalanced (LUAD 6,640 positive vs 9,623 negative, median -4.33; LUSC median -4.77).

Tables: `results/05_module_ORA_all.csv`, `05_module_ORA_significant.csv`, `05_GSEA_DE.csv`.

## 11. Decisions after enrichment (confirmed) and module review material

| Question | Decision |
|---|---|
| `fgsea` sets without a p-value (112 LUAD, 13 LUSC) | Leave as missing; reported as not tested. |
| Calling modules common or subtype-specific | By manual review of pathway results and gene content. Jaccard and hypergeometric values are supplementary, not thresholds. |
| Notebook | Executed, with heavy steps cached to result files. |

Scripts: `scripts/05b_module_comparison_table.R`, `scripts/05c_module_review_sheet.R`.
Review material: `results/05_module_review_sheet.md` (per module: top genes by kME, DEG content, top pathways per collection, closest module in the other subtype, shared hubs, shared and unique pathways, where its genes sit in the other network).

Extra check made during the review (hypergeometric test of each module's genes per chromosome, `phyper`, flagged if over 20% on one chromosome and p < 1e-5):

- LUSC purple: 73 of 197 genes (37%) on chr3 between 96.9 and 197.0 Mb (background 6.7%, p = 1.5e-37); 10 of 11 hubs are there (FXR1, PSMD2, PRKCI, DCUN1D1, ACTL6A). Consistent with the 3q copy-number gain typical of LUSC, which would explain the near absence of pathway enrichment.
- LUAD greenyellow: 26 of 86 genes (30%) on chr5 at 141.3 to 141.8 Mb (p = 5.9e-16); all 22 hubs are protocadherin-gamma cluster genes there.

## 12. PANDA run 1: failed (out of memory)

- `scripts/04a_panda_networks.R` was killed by the kernel during "Normalizing networks..." on the first network (GTEx). `dmesg`: "Memory cgroup out of memory: Killed process (R) anon-rss 10.8 GB".
- The interactive SLURM job (12262990, partition `normal`) has 2 CPUs, 10,736 MB memory and a 4-hour limit ending 2026-12-11 01:16.
- No PANDA output exists yet. Nothing else was affected.

## 13. Module calls: PROPOSED, awaiting team confirmation (proposal III.c)

Script: `scripts/05d_module_preservation.R`; log `results/05d_log.txt`. Proposed calls with reasons: `results/05_module_calls_proposed.csv` (column `team_decision` left blank).

- Added evidence: whether each module's genes remain co-expressed in the other subtype. Mean pairwise Pearson correlation in both subtypes, its z-score against 200 random same-size sets of the 5,622 DEGs (seed 280), and the correlation of the two correlation patterns. This is a simplified check, not `WGCNA::modulePreservation`.
- Proposed: 18 common, 4 LUSC-specific (red, magenta, purple, pink), 2 unresolved (LUAD green, brown), no clear LUAD-specific module.
- Weakest retention in the other subtype: LUSC magenta (z 0.5), red (z 5.4), greenyellow (z 5.6). Every LUAD module has z > 21 in LUSC.

Table: `results/05_module_preservation.csv`.

## 14. PANDA run 2 (proposal III.b): GTEx complete, LUAD and LUSC in progress

- Run on a shared 56-core, 219 GB machine in a separate conda env `bst280` (R 4.5, `netZooR` 1.14.2, OpenBLAS). Same PANDA parameters, genes, TFs and samples as section 9.
- `scripts/04a_panda_networks.R` now reads its base folder from `BST280_BASE` (default unchanged) and accepts group names as arguments. One group per process, 60 GB address-space cap, 8 threads, `nice` 10.
- GTEx: converged after iteration 38 (hamming 0.00096), 63 min, peak memory 28.0 GB. Output 802 x 16,195, no missing values, range -6.68 to 14.17. Log: `results/04a_run2_GTEx_log.txt`.

## 15. Decision on the two unresolved LUAD modules (confirmed)

LUAD brown (LUAD-3) and LUAD green (LUAD-5) are called **LUAD-specific**. Recorded in the `team_decision` column of `results/05_module_calls_proposed.csv`; the original proposal (unresolved, low confidence) is kept beside it. The other 22 calls still await confirmation.

- Meaning of the call: no equivalent LUSC module. Hubs shared with the closest LUSC module: 0 of 7 (brown), 1 of 22 (green). Pathway Jaccard 0.057 and 0.124.
- Limit, to be reported with the call: the genes are still co-expressed in LUSC (density retained 0.72 and 0.69; z 39.2 and 21.3 against random gene sets). The grouping is LUAD-specific; the co-expression is not absent in LUSC. Few genes are strict LUAD-specific DEGs (23 of 661, 13 of 446).

Update to section 14: LUAD complete. Converged after iteration 40 (hamming 0.00083), 61 min, peak memory 27.9 GB; 802 x 16,195, no missing values, range -8.36 to 14.31. Log: `results/04a_run2_LUAD_log.txt`. LUSC was still running at this commit.

Numbered module tables (number = size rank within each network, 0 = unassigned): `results/05_{LUAD,LUSC}_module_table.csv`, `results/05_module_tables.pdf`.

## 16. PANDA run 2: all three networks complete (supersedes the in-progress notes in section 14)

- LUSC: converged after iteration 39 (hamming 0.00094), 61 min, peak memory 27.9 GB; 802 x 16,195, no missing values, range -8.62 to 13.94. Log: `results/04a_run2_LUSC_log.txt`.
- The three networks have identical TF and gene order. Edge-weight correlation: GTEx-LUAD 0.922, GTEx-LUSC 0.919, LUAD-LUSC 0.968. The shared motif prior and the TCGA/GTEx study difference both contribute to these values.
- Outputs: `results/04_panda_{GTEx,LUAD,LUSC}_regnet.rds` (Git LFS). Differential targeting has not been computed yet.

## 17. Differential TF targeting on the unique modules (proposal III.b, III.d)

Decisions (confirmed by the team on 2026-12-12, before any computation):

- **Scope ("Both").** All 802 TFs are ranked by how their targeting of each unique module's genes changes; the TFs that are genes of a unique module, and the hubs, are reported separately.
- **Unique modules.** All six module calls containing "specific": LUSC red, magenta, purple, pink (proposed) and LUAD green, brown (team-confirmed). LUAD brown is reported with its possible-technical caveat.
- **Comparisons.** LUAD vs GTEx and LUSC vs GTEx; no direct LUAD vs LUSC ranking.
- **Score.** Mean over the module's genes of (tumor edge weight minus GTEx edge weight).
- **Differential TFs.** Top 20 gained and top 20 lost per module and comparison, with FDR < 0.05 flagged.
- **Null.** 1,000 random same-size gene sets from the WGCNA (DE) genes scored by PANDA; z-score and BH-adjusted p.
- **Extra steps.** Targets onto modules, targets vs DEGs, and whether the top TFs are DE. GSEA on targeting change was not run, by decision.
- **Universes.** The DE genes for the null and the module overlaps; all 16,195 PANDA genes for the Fisher test.
- **Highlighted TFs.** SOX2, FOXE1, HNF1B, TCF21, PKNOX2.

Script: `scripts/04b_differential_tfs.R` (R 4.5.3, ggplot2 4.0.5, ggrepel 0.9.8, patchwork 1.3.2; run in Claude's workspace, about 25 s). Log: `results/04b_log.txt`.

- Inputs: the three PANDA networks (identical TF and gene order checked); 5,610 of the 5,622 WGCNA genes are scored by PANDA (the null and overlap universe). The six modules hold 2,037 PANDA genes and 101 distinct TFs (108 TF-module pairs).
- Null details: seed 280; the same random sets for both comparisons; p = two-sided normal p from z (median |null skewness| 0.06), BH over the 802 TFs within each module and comparison; the empirical p is reported beside it (Spearman 0.86 with the normal p).
- Targets: each top TF's top or bottom 5% of edge change over all 16,195 genes. Targets onto the 24 non-grey modules: hypergeometric, BH within comparison. Targets vs DEGs: two-sided Fisher, DEG = limma FDR < 0.05 and |log2FC| > 1 in the same comparison, BH within comparison.
- **Subtype-specific rewiring.** Correlation of the 802 TF changes between LUAD and LUSC: LUSC red -0.25, LUSC magenta 0.37, LUSC pink 0.80, LUSC purple 0.91, LUAD brown 0.94, LUAD green 0.97. Only the two high-confidence LUSC modules change differently in the two tumors (and far more in LUSC: sd of changes 0.21 vs 0.06, 0.17 vs 0.06).
- **Module TFs in a top 20.** GRHL1 gained #2 on LUSC red in LUSC vs GTEx (z 11.0; GRHL1 up in LUSC, log2FC 1.43); ZIC2 lost #1 on LUSC purple in LUAD vs GTEx; PLAGL2 lost #16 on LUSC purple in LUSC vs GTEx; GATA2 lost #5 and #14 on LUAD brown (down in both tumors); HOXD1 lost #8 and ZFP28 gained #9 and #18 on LUAD brown.
- **Highlighted hubs.** None is in a top 20 on any unique module. On their own module: SOX2 gained #138 and FOXE1 #104 on LUSC magenta in LUSC vs GTEx (FDR < 0.05), but not in LUAD (FDR 0.55, 0.66). HNF1B, TCF21 and PKNOX2 change little on their own modules. Best ranks anywhere: TCF21 #29 (LUSC pink), FOXE1 #49 (LUSC purple).
- **Extra steps.** Distinct top TFs: 158 (LUAD vs GTEx), 131 (LUSC vs GTEx). Of these, 124 and 99 (78%, 76%) are not themselves DE. Gained- and lost-target sets enriched for DEGs: 23 and 49 of 158; 63 and 47 of 131. Significant target-to-module overlaps: 1,296 of 7,584 and 1,539 of 6,288 tests.
- **Caveats, to be reported with the results.**
  - The random-gene-set null flags 75% of the 9,624 TF-module tests at FDR < 0.05 (median |z| 5.1): module genes share PANDA edge patterns, so the FDR flag is weak evidence and the ranks carry the result.
  - KRAB zinc-finger TFs (ZNF, ZSCAN, ZKSCAN, ZBTB, ZFP) hold 55% of top-20 slots but are 38% of TFs.
  - Ranking by z instead of change shares only 0-13 of each top 20 (`rank_z_*` columns provided).
  - Tumor-vs-GTEx changes mix tumor biology with the TCGA/GTEx study difference.

Outputs (`results/`):

- `04b_tf_module_targeting.csv`: all 9,624 TF x module x comparison results.
- `04b_top_differential_tfs.csv`: the top 20 gained and lost, with DE status, Fisher and best module overlaps.
- `04b_module_member_tfs.csv`: the 101 module TFs on their own module.
- `04b_targets_vs_DEGs_fisher.csv`.
- `04b_targets_onto_modules.csv`.

Figures (`figures/`):

- `04b_scatter_LUAD_vs_LUSC_change.png`: one panel per module, coloured by top-20 status, module TFs labelled, the five highlighted TFs boxed.
- `04b_ranked_{module}.png`: six files; top 20 gained and lost per comparison, filled points = FDR < 0.05.

## 18. SOX2 deep dive (proposal section IV)

Gene choice: SOX2 was picked after section 17's differential-TF work. It is a hub of LUSC magenta (kME 0.86, rank 2
of 220 members), that module is called LUSC-specific, and SOX2's targeting of it gains significantly in LUSC vs GTEx
(04b rank 138, FDR 1e-8) but not in LUAD (FDR 0.55). The LUAD-side alternatives were weaker on every one of those counts.

Decisions (confirmed by the team on 2026-12-12, before any computation):

- **Parts.** IV.a (NCBI Gene record and PubMed) and IV.b (UCSC tracks), plus SOX2 in this project's own data.
  No clinical variables: no stage, sex, age or survival anywhere in this section.
- **Comparisons.** LUSC vs GTEx and LUAD vs GTEx only, positive meaning higher or stronger in the tumour.
  No LUAD vs LUSC contrast (the team dropped it explicitly).
- **Genes.** SOX2 alone; partners and neighbours appear only as context.
- **Predicted regulators.** The 10 TFs with the largest PANDA edge gain to SOX2 in LUSC vs GTEx among the 52 of
  802 TFs whose motif prior links them to SOX2: ZNF22, ZNF613, ZKSCAN2, ZNF879, ZNF182, HMG20B, ZNF418, ARID5B, FOXD2, IRF1.
- **SOX2's own targets.** Top and bottom 5% of SOX2's out-edge change over all 16,195 PANDA genes, 810 each way,
  the same rule as section 17.
- **Windows (GRCh38).** Promoter TSS −1 kb/+500 bp; enhancer window gene ±50 kb; overview gene ±2 Mb.
- **Motif hits.** JASPAR 2024 matrices scanned on the hg38 sequence with motifmatchr (MOODS), p < 5e-5, background
  from the window's own base composition, beside UCSC's own JASPAR 2024 track.
- **Public data.** cBioPortal (TCGA PanCancer Atlas LUSC and LUAD), GTEx Portal v8, Human Protein Atlas; also
  Ensembl, InterPro and UCSC annotation. All saved under `results/06_sox2_external/`; see SOURCES.md there.
- **Literature.** About 12 key papers, each paraphrased with its PMID.

Implementation notes:

- `scripts/06_sox2_deep_dive.R` reads only this repo's files. Every public dataset was fetched once and committed,
  so the script re-runs offline and the numbers cannot drift under it.
- Only 5 of the 10 predicted regulators have a JASPAR matrix (IRF1 MA0050.4, FOXD2 MA0847.4, ZNF418 MA1980.1 from
  CORE; ZNF879 UN1262.1 and ZNF182 UN0597.1 from UNVALIDATED). The other five, ZNF22, ZNF613, ZKSCAN2, HMG20B and
  ARID5B, have none in any JASPAR collection, so no motif position can be drawn for them. The IRF1 matrix is the
  mouse one, which is what the UCSC JASPAR 2024 track also uses for IRF1.
- Motif hits are reported with the share falling in RepeatMasker repeats, because the two UNVALIDATED matrices are
  low-complexity: ZNF182 gives 518 hits (50x chance, 85% in repeats) and ZNF879 156 (15x, 84%). Those two should be
  read as noise rather than as evidence of binding. See `results/06_sox2_motif_summary.csv`.
- Our scan and UCSC's JASPAR 2024 track disagree in the promoter: we call 1 ZNF182 and 1 ZNF879 hit (matrices the
  track does not carry) and the track lists FOXD2, IRF1 and ZNF418 rows that fall below our p < 5e-5 cutoff. Both
  are in `results/06_sox2_motif_vs_ucsc_jaspar2024.csv`; the promoter figure draws every track row for comparison.
- The live UCSC views were agreed as part of IV.b. The custom-track file is served from this branch's raw GitHub
  URL and the three view links are in `results/06_sox2_ucsc_links.md`; the file returns HTTP 200 and the links were
  built from it, but UCSC answers automated requests with a Cloudflare human check, so no screenshot was taken from
  this session. Opening a link in a normal browser clears the check. The same two views are drawn from the same
  data, without the browser, in `figures/06_sox2_locus_50kb.png` and `figures/06_sox2_locus_promoter.png`.
- The ±2 Mb window holds 109 Ensembl genes but only 15 survive 01's expression filter, so the neighbourhood panel
  is a thin picture of the 3q26 amplicon and should not be read as a copy-number profile.

Outputs: `scripts/06_sox2_deep_dive.R`; `results/06_sox2_*` (summary.md, expression_summary,
coexpression, neighbourhood_2Mb, panda_regulators, targets, targets_onto_modules, targets_vs_DEGs, motif_hits,
motif_summary, motif_vs_ucsc_jaspar2024, literature.md, ucsc_custom_tracks.txt, ucsc_links.md, log.txt), `results/06_sox2_external/`,
and `figures/06_sox2_*.png` (8 figures). The script also writes `results/06_sox2_summary_numbers.rds`, every
number of the section as one R object; it is gitignored because `*.rds` is LFS-tracked and it duplicates
summary.md and the CSVs. Re-run the script to get it back.

## 19. SOX2 slides and the live-browser check (proposal section IV, presentation)

Two slide figures, `scripts/07_sox2_slides.R`, sized 13.33 x 7.5 in for a 16:9 slide with the smallest text
at 18 pt. The script reads only 06's outputs and the committed public data, so it re-runs offline.
Speaker notes, bullets and the numbers behind them: `results/07_sox2_slide_notes.md`.
(The script also writes `results/07_slide_numbers.rds`; like 06's, it is gitignored because `*.rds` is
LFS-tracked here and this workspace cannot reach GitHub's LFS storage. Re-run the script to get it back.)

- `figures/07_slide1_sox2_what_and_why.png` — expression in the three groups; SOX2 mRNA against its TCGA
  copy-number call; and a hand-drawn mechanism schematic (minor-groove binding and bending, the OCT4 to p63
  partner switch, PKC-iota phosphorylation at T118 driving HHAT/Hedgehog and ETV4). The schematic is from
  the literature, not from this project's data, and its sources are in the figure's Methods comment.
- `figures/07_slide2_sox2_where_it_acts.png` — the locus with ENCODE cCREs, SOX2's own UniBind ChIP-seq
  sites and our motif hits; the regulator sign flip; the targets against the DE calls.

New analysis added for the slides:

- **UniBind ChIP-seq in the window** (`results/06_sox2_external/unibind_robust_gene+-50kb.csv`, 4,360 sites,
  170 factors, 1,254 datasets; and `unibind_SOX2_selfbinding_sites.csv`). Two results matter.
  **SOX2 binds its own locus**: 39 distinct sites, 23 from squamous carcinoma lines (HNSCC, KYSE70, TT),
  29 of 39 inside ENCODE cCREs and 34 of 39 in conserved elements, one of them 476 bp upstream of the TSS.
  That agrees with Watanabe 2014, where SOX2 ChIP enrichment at the SOX2 locus fell after TP63 knockdown in
  KYSE70. The promoter window carries 236 sites from 69 factors, including TP63, KLF5, GRHL2 and ELF3.
  **UniBind has no ChIP-seq for 9 of the 10 predicted regulators.** It holds only factors with a JASPAR
  matrix, so that silence is mostly absence of data, not absence of binding (this section first worded it as
  "none of the 10 binds here", which overstated it; corrected in section 20). IRF1, the one it does hold
  (9 human datasets, none from lung), has no site in the window. Our JASPAR motif hits overlap a real binding
  site of any factor only 4.8% of the time against a 9.1% background.
- Note on the UniBind call: `unibind_tfbs_in_region` returns sites in position order, so a `max_sites` below
  the region's total silently truncates the far end of the window. The first run with `max_sites = 2000`
  made the promoter look empty. Always check `truncated` in the result.

Live UCSC: the custom-track file is served from this branch's raw GitHub URL and the three view links are in
`results/06_sox2_ucsc_links.md`. The motif track is now split into `BST280 motifs CORE` (IRF1, FOXD2, ZNF418)
and `BST280 motifs UNVALIDATED` (ZNF182, ZNF879, shown dense because ~85% of their hits fall in repeats).
UCSC answers automated requests with a Cloudflare human check, which this session does not click, so the
browser screenshots still need a person to tick the box once; the same two views are drawn from the same
data in `figures/06_sox2_locus_50kb.png` and `06_sox2_locus_promoter.png`.

## 20. Can the predicted regulators be checked with public binding data? (13 Dec)

Asked because UCSC's JASPAR track lacks most of the 10 PANDA-predicted regulators: can they be searched by
hand in NCBI's data instead? Everything below is in `results/06_sox2_regulator_evidence.csv` (one row per
regulator), with provenance in `results/06_sox2_external/SOURCES.md`.

- **Motifs.** UCSC's default JASPAR subtrack is now JASPAR 2026, and it holds only IRF1, FOXD2 and ZNF418, the
  same 3 as JASPAR 2024 CORE. Our scan added ZNF182 and ZNF879 from the UNVALIDATED collection. The other 5
  (ZNF22, ZNF613, ZKSCAN2, HMG20B, ARID5B) have no JASPAR matrix in any release. NCBI holds no motif database.
- **Binding data.** UniBind: IRF1 only. NCBI GEO, searching sample titles for each factor with ChIP, ChIP-exo or
  CUT&RUN: IRF1 27 samples, ZNF22 7 (GSE76494 ChIP-seq in HEK293, hg19; GSE249245 CUT&RUN in HEK293T, hg38),
  ZNF418 1 (GSE76494), all others none. FOXD2's 7 title hits are H3K4me1 ChIP in FOXD2-perturbed HCT116 cells.
- **Peaks at SOX2** (`scripts/06c_regulator_chip_at_sox2.py`, which reproduces `geo_peaks_at_sox2.csv` from the
  downloaded GEO files). ZNF22 CUT&RUN: no peak within 1.4 Mb of SOX2. ZNF22 ChIP-seq: 0 to 2 peaks in the
  gene ±50 kb window per replicate against 0.2 to 2.2 expected, except replicate 3 (167,418 peaks, 4.2% of the
  genome); the replicates agree on only 1.6 to 4.7% of their peaks genome-wide, and the two window positions
  that recur sit on (T)n simple repeats. ZNF418: 2 peaks in the window (+30.6 kb; +49.0 kb on an AluJ) against
  0.48 expected, no promoter peak, and none on any of its 21 motif hits. No regulator has a promoter peak.
- **Literature.** PubMed, `<TF>[tiab] AND SOX2[tiab]`: 0 papers for 8 of the 10 (ZNF879 is in no PubMed record);
  3 each for FOXD2 and IRF1, all incidental, none in lung (`06_sox2_literature.md`).
- **Verdict.** 3 of the 10 have been profiled, in kidney, blood or endothelial cells, and none binds at SOX2;
  7 cannot be tested with public data. None has been profiled in lung or in a squamous line.
- **Caveats.** A title search can miss samples named otherwise; ENCODE's own portal and ChIP-Atlas (which
  reprocesses all public ChIP-seq in NCBI's SRA) were not searched from here. HEK293 binding says little about
  squamous lung.
- **Correction.** The slide-2 label and section 19 first said that none of the 10 binds at the locus. Only 3
  were ever testable, so the label now reads "none confirmed by ChIP-seq" and the notes give the breakdown.

The UCSC custom-track file also gained two tracks (section 9 of 06): SOX2's own UniBind sites and those of its
squamous partners TP63, KLF5, GRHL2 and ELF3, and two `browser` lines that switch on ENCODE cCREs and
RepeatMasker. It is written to be uploaded by hand under My Data > Custom Tracks as well as through the links.


## 21. Pan-cancer SOX2 amplification figure

`scripts/09_sox2_amplification_plot.py` turns `results/06_sox2_external/cbioportal_SOX2_amplification_by_cancer_type.csv`
into `figures/06_sox2_amplification_pancancer.png`, a backup slide for the deep dive. Horizontal bars for the top
20 of the 25 TCGA PanCancer Atlas 2018 cohorts that carry a CNA profile, ranked by the share of profiled samples
with a GISTIC amplification call; the solid segment is amplification, the pale one gain-or-amplification. Lung
squamous is the focal colour, the other squamous cohorts (head and neck, cervical) share its hue, lung
adenocarcinoma is blue and the rest are grey. The 5 cohorts left out (DLBC, KICH, LAML, MESO, PCPG) are all at
0.0% amplified. Sized 13.33 x 7.5 in with 18 pt as the smallest text, so it drops straight onto a 16:9 slide.

Two things the figure does not say, which belong in the talk rather than on the slide: the TCGA oesophageal
cohort mixes adenocarcinoma and squamous histologies, so its third place is not a clean squamous signal; and
ovarian serous sits second at 18.4% without being squamous at all, which is why the slide title claims only
that lung squamous is highest and not that amplification is squamous-specific.

## 22. PANDA gene-level targeting and its GSEA (proposal III.b, III.d): `scripts/05e_panda_targeting_gsea.R`

Purpose: `results/05_PANDA_targeting_GSEA.csv` was used by the 3d concordance but had no script in the repository. This script regenerates it.

- Gene score: weighted in-degree = column sum of the 802 x 16,195 PANDA matrix (sum of incoming TF edge weights). Ranking = tumour in-degree minus GTEx in-degree. Written per gene to `results/05_PANDA_indegree.csv`, with a percentile column (0 = largest loss of incoming edges).
- GSEA: same settings as the DE GSEA in section 10 (`fgseaMultilevel`, size 15-500, `eps = 0`, `nproc = 1`, `set.seed(280)` before each collection, BH within collection and contrast).
- Check against the file used for the slides (all 10,364 rows): NES identical (max difference 1e-14) and the same 702 missing values. p-values differ in 139 sets (max 0.10), and 2 LUAD sets are FDR < 0.05 only in the rerun. This run used fgsea 1.36.0 (the team environment has 1.36.2, whose multilevel sampling may differ); it has not been rerun in the team environment.
- The committed `results/05_PANDA_targeting_GSEA.csv` is the original file used for the 3d slides, so that section 25 reproduces the slide numbers exactly.

## 23. GSEA sets without a p-value, retested (sensitivity for sections 10 and 22): `scripts/05f_gsea_missing_sets.R`

fgsea leaves a set without a p-value when the gene-level statistics are unbalanced and suggests a larger `nPermSimple`. Only those sets were rerun (`nPermSimple` 10,000, then 100,000 for any still missing), same seed; BH recomputed within ranking and collection over all sets. Original files are not modified. Output: `results/05_GSEA_missing_sets_rerun.csv`.

| Ranking | Missing | Recovered | Still missing | Recovered and FDR < 0.05 |
|---|---|---|---|---|
| DE LUAD vs GTEx | 112 | 102 | 10 | 65, all up in tumour |
| DE LUSC vs GTEx | 13 | 13 | 0 | 11, all up in tumour |
| PANDA LUAD vs GTEx | 398 | 315 | 83 | 139, all lost targeting |
| PANDA LUSC vs GTEx | 304 | 261 | 43 | 134, all lost targeting |

The missing sets are not random: in the DE ranking they are the strongest up-regulated sets (cell cycle, translation), and in the PANDA ranking the strongest lost-targeting sets. Counts of significant sets in sections 10 and 22 are therefore underestimates in those directions.

## 24. LUSC-6 (red, keratinization) has no LUAD counterpart (proposal III.c): `scripts/06a_lusc6_keratinization_module.R`

Adds to sections 11 and 15. Same genes compared across groups; GTEx is shown as a reference only.

- Every LUSC module vs its closest LUAD module (`results/06a_lusc_module_best_match.csv`): LUSC-6 best Jaccard 0.036 (LUAD-1, 45 of 275 genes, FDR 1.0), containment 0.16; 131 of 275 genes (47.6%) are grey in LUAD against a baseline of 16.4%. Reference: cell cycle LUSC-2 vs LUAD-1 Jaccard 0.638, containment 0.91, 6.8% grey.
- Pairwise correlation of the 275 genes (`06a_lusc6_correlation_by_group.csv`), median Pearson r: GTEx 0.049, LUAD 0.152, LUSC 0.346 (bicor 0.046, 0.131, 0.332). The 37 core genes (kME > 0.7): 0.14, 0.28, 0.60. Median SD of these genes in LUAD 1.00 log2 units against 0.81 for all 5,622 DEGs: they vary in LUAD, but not together.
- A median r near 0.35 is typical for a module here (`06a_lusc_module_pairwise_r.csv`): LUSC modules range 0.25 to 0.43 (cilia 0.67); random DEG pairs 0.09. Under a one-factor model pairwise r is about kME_i x kME_j; for LUSC-6 the median product is 0.35 (correlation with the observed pairwise r 0.71).
- Module score = mean log2(TPM+1) of the 275 genes (`06a_lusc6_module_score.csv`, `06a_lusc6_summary.csv`). Medians: GTEx 2.53, LUAD 2.66, LUSC 4.61 (LUSC - LUAD = 1.95 log2 units). The median per-gene limma log2FC LUAD vs LUSC is -1.48 (about 2.8-fold): a different statistic from the score difference. 151 of 515 LUAD (29%) exceed the GTEx 95th percentile; only 10 of these are among the 12 LUAD in the LUSC-led k-means cluster. The score correlates 0.992 with the module eigengene in LUSC.
- TFs (`06a_lusc6_tf_support.csv`): within LUSC the score correlates with TP63 0.72 and SOX2 0.35 (SOX2 in LUAD 0.02). PANDA mean edge change to the LUSC-6 genes, LUSC vs GTEx: TP63 +0.240 (rank 71 of 802), SOX2 -0.094 (rank 640); top: HIF1A, GRHL1, GLI3, GLI2, ZNF692, GLI1. Co-expression and inferred edges, not measured binding.
- Figures: `figures/06a_lusc_module_best_jaccard.png`, `06a_lusc6_correlation_heatmaps.png`, `06a_lusc6_module_score.png`.

## 25. Network vs expression at the pathway level (proposal III.d): `scripts/06b_network_vs_expression_concordance.R`

The concordance table follows `run_3d.R` (BST280_3d) and is identical to its output (status of all 10,364 rows). Added: a histone/HLA flag, gene-level evidence and a sensitivity check.

- Flag rule (decided here, not by the team): a set is histone-dominated if at least 20% of its genes in the PANDA universe are replication-dependent histone genes (`^HIST[1-4]H`, 45 genes), HLA-dominated if at least 10% are HLA genes (19 genes). 80 and 82 sets flagged.
- Counts (`results/06b_concordance_summary.csv`):

| | LUAD vs GTEx | LUSC vs GTEx |
|---|---|---|
| Significant in both / expected by chance | 91 / 50.1 | 367 / 164.5 |
| Odds ratio (Fisher) | 2.35 | 5.06 |
| Same direction | 85 of 91 (93%) | 331 of 367 (90%) |
| Opposite: all PANDA down, DE up; histone or HLA | 6; 4 | 36; 33 |
| Same direction without flagged sets | 83 of 85 (98%) | 320 of 323 (99%) |
| PANDA-only sets flagged; among the top 20 | 67 of 194; 20 | 61 of 277; 19 |

- Gene level (`06b_histone_HLA_genes.csv`): median in-degree-change percentile of histone genes 1.6 (LUAD) and 1.4 (LUSC), 73% in the bottom 5%; HLA genes 4.1 and 3.6, 58% and 63%. Histone expression barely changes (median log2FC -0.07 and +0.12).
- HLA class II and immune content (`06b_HLAII_immune_correlation.csv`): median correlation of the 13 HLA-D genes with PTPRC is 0.30 in GTEx, 0.64 in LUAD, 0.81 in LUSC; PTPRC log2FC vs GTEx -1.65 and -2.20.
- Interpretation: the disagreements come from two gene families, histone genes (poorly captured by poly-A RNA-seq and not regulated by ordinary TFs) and HLA class II (tracks immune-cell content in bulk tumours). Both share the expression input with PANDA, so the agreement is not independent validation.
- Sensitivity (`06b_concordance_sensitivity.csv`), using section 18: unavailable sets fall from 504 and 317 to 93 and 43; significant in both 181 and 488; same direction 94% and 90%; without flagged sets 98% and 97%. Among the top 20 PANDA-only sets, 15 and 16 are flagged (20 and 19 before). The main result holds; "nearly all of the strongest PANDA-only hits" weakens to "most".
- Not reproduced here: the TF-level test in `run_3d.R` (Fisher test of DEGs among each TF's top-5% targets). It depends strongly on the fold-change cut-off (most TFs called "ns" have FDR < 0.05) and uses unsigned edge changes.
- Figures: `figures/06b_concordance_scatter.png`, `06b_concordance_agreement.png`, `06b_histone_HLA_barcode.png`.
- Environment for sections 17-20: R 4.3.3, fgsea 1.36.0 (built from source), WGCNA 1.72-5, ggplot2 3.4.4. All scripts read `BST280_BASE` (default as in 04a).
