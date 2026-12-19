## analysis/env/packages.R : every R package the BST 280 pipeline loads.
##
## This file is never run as part of the analysis. It exists so that `renv` can see the whole
## dependency set in one place: renv finds packages by scanning library() calls, and several of
## these are loaded inside scripts that only run on the HPC, so a scan of a laptop checkout would
## miss them.
##
## To create analysis/env/renv.lock, on the machine where the pipeline actually ran:
##
##   install.packages("renv")
##   renv::init(bare = TRUE)                 # in the repo root
##   renv::snapshot(packages = renv::dependencies("analysis")$Package, prompt = FALSE)
##   file.rename("renv.lock", "analysis/env/renv.lock")
##
## That records the real installed versions. Do not hand-write the lock file: a version that was
## never installed is worse than none, because the next person will trust it.
##
## To restore the same versions elsewhere:  renv::restore(lockfile = "analysis/env/renv.lock")

## --- Bioconductor: data structures, DE, motifs, enrichment ---------------------------------------
library(SummarizedExperiment)   # 01  recount3 objects
library(IRanges)                # 06  interval arithmetic on the SOX2 locus
library(Biostrings)             # 06  the SOX2 +-50 kb reference sequence
library(limma)                  # 02  limma-trend differential expression
library(TFBSTools)              # 06  JASPAR position frequency matrices
library(motifmatchr)            # 06  motif scanning of the locus
library(fgsea)                  # 05a GSEA on the DE ranking
library(clusterProfiler)        # 05a over-representation of the WGCNA modules

## --- CRAN: networks, statistics, tables ----------------------------------------------------------
library(WGCNA)                  # 03  co-expression modules
library(netZooR)                # 04a PANDA regulatory networks
library(igraph)                 # 03c module network layout
library(matrixStats)            # 01  per-gene summaries
library(cluster)                # 01  k-means diagnostics
library(data.table)             # 06  the UCSC custom-track file
library(msigdbr)                # 05a MSigDB gene sets

## --- CRAN: figures --------------------------------------------------------------------------------
library(ggplot2)                # everywhere
library(ggrepel)                # 04b, 10  TF labels that do not collide
library(ggraph)                 # 03c module network
library(patchwork)              # 04b, 07  multi-panel layout
library(pheatmap)               # 01, 02   heatmaps
library(pdftools)               # 11  reads the UCSC PDF export
library(png)                    # 11  writes the UCSC panel crops
