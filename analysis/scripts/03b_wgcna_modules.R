## 03b_wgcna_modules.R : WGCNA networks, modules, kME and hub genes for LUAD and LUSC (proposal III.a)
suppressPackageStartupMessages({ library(WGCNA) }); options(stringsAsFactors = FALSE); enableWGCNAThreads(2)
cor <- WGCNA::cor   # blockwiseModules calls cor() internally; make sure it is WGCNA's
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(power = c(LUAD = 13, LUSC = 12), networkType = "signed", TOMType = "signed", corType = "bicor", maxPOutliers = 0.1,
          minModuleSize = 20, mergeCutHeight = 0.15, deepSplit = 2, pamRespectsDendro = TRUE, maxBlockSize = 6000,   # function defaults except maxBlockSize (single block)
          randomSeed = 280, hub_kME = 0.8, hub_top = 10)
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); deg <- read.csv(file.path(res, "02_DEG_classification.csv"))
g <- deg$gene_id[deg$class != "not DE"]; sym <- setNames(deg$gene_name, deg$gene_id)
net <- list(); tab <- list()
for (s in c("LUAD", "LUSC")) { E <- t(d$X[g, d$meta$group == s])
  bw <- blockwiseModules(E, power = P$power[[s]], networkType = P$networkType, TOMType = P$TOMType, corType = P$corType, maxPOutliers = P$maxPOutliers,
                         minModuleSize = P$minModuleSize, mergeCutHeight = P$mergeCutHeight, deepSplit = P$deepSplit, pamRespectsDendro = P$pamRespectsDendro,
                         maxBlockSize = P$maxBlockSize, numericLabels = TRUE, saveTOMs = FALSE, randomSeed = P$randomSeed, nThreads = 2, verbose = 0)
  stopifnot(length(bw$dendrograms) == 1)
  lab <- bw$colors; col <- labels2colors(lab); MEs <- orderMEs(moduleEigengenes(E, col)$eigengenes)
  kME <- bicor(E, MEs, maxPOutliers = P$maxPOutliers); colnames(kME) <- sub("^ME", "", colnames(kME))
  own <- kME[cbind(seq_along(col), match(col, colnames(kME)))]
  t <- data.frame(gene_id = g, gene_name = sym[g], module = col, kME = own, hub = col != "grey" & own > P$hub_kME,
                  class = deg$class[match(g, deg$gene_id)], strict_class = deg$strict_class[match(g, deg$gene_id)])
  write.csv(t, file.path(res, paste0("03_wgcna_", s, "_gene_modules.csv")), row.names = FALSE)
  write.csv(cbind(sample = rownames(E), MEs), file.path(res, paste0("03_wgcna_", s, "_eigengenes.csv")), row.names = FALSE)
  ve <- moduleEigengenes(E, col)$varExplained; names(ve) <- sub("^ME", "", colnames(moduleEigengenes(E, col)$eigengenes))
  sm <- do.call(rbind, lapply(names(sort(table(col), decreasing = TRUE)), function(m) { x <- t[t$module == m, ]; x <- x[order(-x$kME), ]
    data.frame(subtype = s, module = m, n_genes = nrow(x), ME_var_explained = round(as.numeric(ve[m]), 3), median_kME = round(median(x$kME), 3), n_hubs = sum(x$hub),
               n_shared = sum(x$class == "shared (same direction)"), n_strict_LUAD = sum(grepl("^LUAD", x$strict_class)), n_strict_LUSC = sum(grepl("^LUSC", x$strict_class)),
               top_hubs = paste(head(x$gene_name[x$hub | m == "grey"], P$hub_top), collapse = " ")) }))
  sm$top_hubs[sm$module == "grey"] <- "(unassigned)"; sm$n_hubs[sm$module == "grey"] <- 0
  cat("\n=====", s, ": power", P$power[[s]], "|", length(unique(col)) - ("grey" %in% col), "modules,", sum(col == "grey"), "unassigned (grey) genes\n"); print(sm[, -1], row.names = FALSE, right = FALSE)
  png(file.path(fig, paste0("03_wgcna_", s, "_dendrogram.png")), width = 1600, height = 800, res = 150)
  plotDendroAndColors(bw$dendrograms[[1]], col[bw$blockGenes[[1]]], "Modules", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05, main = paste(s, "gene dendrogram (TOM), power", P$power[[s]])); dev.off()
  net[[s]] <- list(colors = col, MEs = MEs, kME = kME, dendro = bw$dendrograms[[1]]); tab[[s]] <- t; assign(paste0("sm_", s), sm) }
write.csv(rbind(sm_LUAD, sm_LUSC), file.path(res, "03_wgcna_module_summary.csv"), row.names = FALSE)

## ---- descriptive LUAD x LUSC module overlap (no 'specific/common' call yet: postponed until after enrichment) ----
A <- split(tab$LUAD$gene_id, tab$LUAD$module); B <- split(tab$LUSC$gene_id, tab$LUSC$module); A$grey <- NULL; B$grey <- NULL; N <- length(g)
ov <- do.call(rbind, lapply(names(A), function(a) do.call(rbind, lapply(names(B), function(b) { k <- length(intersect(A[[a]], B[[b]]))
  data.frame(LUAD_module = a, LUSC_module = b, n_LUAD = length(A[[a]]), n_LUSC = length(B[[b]]), overlap = k, jaccard = k / length(union(A[[a]], B[[b]])),
             p_hyper = phyper(k - 1, length(B[[b]]), N - length(B[[b]]), length(A[[a]]), lower.tail = FALSE)) }))))
ov$FDR <- p.adjust(ov$p_hyper, "BH"); write.csv(ov, file.path(res, "03_wgcna_module_overlap.csv"), row.names = FALSE)
cat("\n===== module overlap: universe", N, "genes;", nrow(ov), "module pairs tested (hypergeometric, BH)\n")
best <- function(by) do.call(rbind, lapply(split(ov, ov[[by]]), function(x) x[which.max(x$jaccard), ]))
cat("\nBest LUSC match for each LUAD module\n"); b1 <- best("LUAD_module"); print(b1[order(-b1$n_LUAD), c(1:5)] |> cbind(jaccard = round(b1$jaccard[order(-b1$n_LUAD)], 3), FDR = signif(b1$FDR[order(-b1$n_LUAD)], 2)), row.names = FALSE)
cat("\nBest LUAD match for each LUSC module\n"); b2 <- best("LUSC_module"); print(b2[order(-b2$n_LUSC), c(2, 1, 4, 3, 5)] |> cbind(jaccard = round(b2$jaccard[order(-b2$n_LUSC)], 3), FDR = signif(b2$FDR[order(-b2$n_LUSC)], 2)), row.names = FALSE)
J <- xtabs(jaccard ~ LUAD_module + LUSC_module, ov)
png(file.path(fig, "03_wgcna_module_overlap_jaccard.png"), width = 1400, height = 1200, res = 150)
pheatmap::pheatmap(J, color = colorRampPalette(c("white", "#B2182B"))(50), display_numbers = round(J, 2), number_color = "black", fontsize_number = 6, main = "Jaccard index, LUAD modules (rows) x LUSC modules (columns)"); dev.off()
saveRDS(list(net = net, tab = tab, overlap = ov, params = P), file.path(res, "03_wgcna_objects.rds"))

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 03b_sessionInfo.txt beside the other results.
sink(file.path(res, "03b_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
