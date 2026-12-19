## 05e_panda_targeting_gsea.R : gene-level PANDA targeting (weighted in-degree) and its GSEA (proposal III.b, III.d)
## Regenerates results/05_PANDA_targeting_GSEA.csv, which was used by the 3d concordance but had no script in the repository.
## Same settings as the DE GSEA in 05a: fgseaMultilevel, set size 15-500, eps = 0, nproc = 1, set.seed(280) before each collection,
## BH within each collection and contrast. Ranking = in-degree in the tumour network minus in-degree in the GTEx network.
suppressPackageStartupMessages(library(fgsea))
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results")
P <- list(minSize = 15, maxSize = 500, eps = 0, seed = 280, tumours = c("LUAD", "LUSC"))

## ---- weighted in-degree: sum of incoming TF edge weights for each gene, in each network ----
net <- lapply(c(GTEx = "GTEx", LUAD = "LUAD", LUSC = "LUSC"), function(g) readRDS(file.path(res, paste0("04_panda_", g, "_regnet.rds"))))
stopifnot(identical(dimnames(net$GTEx), dimnames(net$LUAD)), identical(dimnames(net$GTEx), dimnames(net$LUSC)))
indeg <- sapply(net, colSums); rm(net); invisible(gc())
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); sym <- setNames(d$genes$gene_name, d$genes$ensembl)
ind <- data.frame(ensembl = rownames(indeg), gene_name = unname(sym[rownames(indeg)]), indeg_GTEx = indeg[, "GTEx"], indeg_LUAD = indeg[, "LUAD"],
                  indeg_LUSC = indeg[, "LUSC"], diff_LUAD_vs_GTEx = indeg[, "LUAD"] - indeg[, "GTEx"], diff_LUSC_vs_GTEx = indeg[, "LUSC"] - indeg[, "GTEx"])
## percentile of the change (0 = largest loss of targeting, 100 = largest gain), used by 06b
for (s in P$tumours) { x <- ind[[paste0("diff_", s, "_vs_GTEx")]]; ind[[paste0("pct_", s, "_vs_GTEx")]] <- 100 * (rank(x) - 0.5) / length(x) }
write.csv(ind, file.path(res, "05_PANDA_indegree.csv"), row.names = FALSE)
cat("genes:", nrow(ind), "\n"); print(summary(ind[, c("diff_LUAD_vs_GTEx", "diff_LUSC_vs_GTEx")]))

## ---- GSEA on the in-degree change ----
gs <- readRDS(file.path(res, "05_msigdb_gene_sets.rds"))
out <- do.call(rbind, lapply(P$tumours, function(s) { st <- sort(setNames(ind[[paste0("diff_", s, "_vs_GTEx")]], ind$ensembl), decreasing = TRUE)
  do.call(rbind, lapply(names(gs), function(n) { set.seed(P$seed); pw <- split(gs[[n]]$ensembl, gs[[n]]$gs_name)
    f <- suppressWarnings(fgseaMultilevel(pw, st, minSize = P$minSize, maxSize = P$maxSize, eps = P$eps, nproc = 1))
    data.frame(contrast = paste0(s, "_vs_GTEx"), collection = n, pathway = f$pathway, size = f$size, NES = f$NES, p = f$pval, FDR = f$padj) })) }))
write.csv(out, file.path(res, "05_PANDA_targeting_GSEA.csv"), row.names = FALSE)
cat("\nsets tested:\n"); print(table(out$contrast, out$collection))
cat("\nsets with no p-value (fgsea: unbalanced gene-level statistics):\n"); print(table(out$contrast[is.na(out$p)], out$collection[is.na(out$p)]))
cat("\nsignificant (FDR < 0.05) by direction:\n"); print(with(out[which(out$FDR < 0.05), ], table(contrast, ifelse(NES > 0, "gained targeting", "lost targeting"))))
cat("fgsea", as.character(packageVersion("fgsea")), "\n")
