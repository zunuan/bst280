## 06a_lusc6_keratinization_module.R : evidence that LUSC-6 (red, keratinization / squamous differentiation) has no LUAD counterpart (proposal III.c)
## Read-only on earlier results. Adds what 05b/05d do not report: best match and gene fate for every LUSC module, the correlation of the
## LUSC-6 genes in all three groups (GTEx included), the module score per sample, and which TFs the co-expression and PANDA data tie to it.
## Comparisons are LUSC vs LUAD on the same genes; GTEx is shown only as a reference, never tested against.
suppressPackageStartupMessages({ library(ggplot2); library(WGCNA) })
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(module = "red", module_no = "LUSC-6", core_kME = 0.7, hub_kME = 0.8, n_random_pairs = 20000, seed = 280, tfs = c("TP63", "SOX2", "GRHL1"))
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); X <- d$X; meta <- d$meta; genes <- d$genes
X2 <- X / log(2)                                    # log2(TPM+1): scores and SDs are reported on this scale (correlations do not depend on it)
gm <- list(LUAD = read.csv(file.path(res, "03_wgcna_LUAD_gene_modules.csv")), LUSC = read.csv(file.path(res, "03_wgcna_LUSC_gene_modules.csv")))
stopifnot(identical(gm$LUAD$gene_id, gm$LUSC$gene_id), all(rownames(meta) == colnames(X))); ids <- gm$LUSC$gene_id
ov <- read.csv(file.path(res, "03_wgcna_module_overlap.csv")); pres <- read.csv(file.path(res, "05_module_preservation.csv"))
tabL <- read.csv(file.path(res, "05_LUSC_module_table.csv"), check.names = FALSE)
grp <- as.character(meta$group); G <- c("GTEx", "LUAD", "LUSC")
k6 <- gm$LUSC$module == P$module; g6 <- ids[k6]; cat(P$module_no, "genes:", length(g6), "\n")

## ---- 1. every LUSC module: closest LUAD module, containment, where its genes go in LUAD, preservation ----
bm <- do.call(rbind, lapply(setdiff(unique(gm$LUSC$module), "grey"), function(m) { o <- ov[ov$LUSC_module == m, ]; o <- o[which.max(o$jaccard), ]
  g <- ids[gm$LUSC$module == m]; p <- pres[pres$module == paste0("LUSC:", m), ]
  data.frame(module_no = tabL$No.[match(m, tabL$`LUSC module`)], module = m, theme = tabL$Theme[match(m, tabL$`LUSC module`)], team_call = tabL$Call[match(m, tabL$`LUSC module`)],
             n_genes = length(g), best_LUAD = o$LUAD_module, best_LUAD_no = NA, overlap = o$overlap, jaccard = o$jaccard, overlap_FDR = o$FDR, containment = o$overlap / length(g),
             frac_grey_in_LUAD = mean(gm$LUAD$module[gm$LUSC$module == m] == "grey"), density_retained = p$density_retained, z_density_other = p$z_density_other) }))
tabA <- read.csv(file.path(res, "05_LUAD_module_table.csv"), check.names = FALSE); bm$best_LUAD_no <- tabA$No.[match(bm$best_LUAD, tabA$`LUAD module`)]
bm <- bm[order(as.integer(sub("LUSC-", "", bm$module_no))), ]
write.csv(bm, file.path(res, "06a_lusc_module_best_match.csv"), row.names = FALSE)
cat("\nbaseline: fraction of all", length(ids), "genes that are grey in LUAD =", round(mean(gm$LUAD$module == "grey"), 3), "\n"); print(bm, row.names = FALSE, digits = 3)

## ---- 2. LUSC-6 genes: pairwise correlation in each group (same genes, same statistic) ----
pair_med <- function(m) median(m[upper.tri(m)])
core <- g6[gm$LUSC$kME[k6] > P$core_kME]
cs <- do.call(rbind, lapply(G, function(s) { x <- t(X[g6, grp == s]); r <- cor(x); xc <- t(X[core, grp == s])
  sd6 <- apply(X2[g6, grp == s], 1, sd); sdall <- apply(X2[ids, grp == s], 1, sd)
  data.frame(group = s, n_samples = nrow(x), median_r_all = pair_med(r), mean_r_all = mean(r[upper.tri(r)]),
             median_bicor_all = pair_med(bicor(x, maxPOutliers = 0.1)), n_core = length(core), median_r_core = pair_med(cor(xc)),
             median_sd_LUSC6_log2 = median(sd6), median_sd_all_DEGs_log2 = median(sdall)) }))
write.csv(cs, file.path(res, "06a_lusc6_correlation_by_group.csv"), row.names = FALSE); cat("\n"); print(cs, row.names = FALSE, digits = 3)

## ---- 3. is a median pairwise r of ~0.35 low for a module? all LUSC modules, in LUSC samples ----
XL <- t(X[ids, grp == "LUSC"]); set.seed(P$seed)
i <- sample(ncol(XL), P$n_random_pairs, TRUE); j <- sample(ncol(XL), P$n_random_pairs, TRUE); keep <- i != j
zL <- scale(XL); rr <- colSums(zL[, i[keep]] * zL[, j[keep]]) / (nrow(zL) - 1)
mp <- do.call(rbind, lapply(setdiff(unique(gm$LUSC$module), "grey"), function(m) { g <- ids[gm$LUSC$module == m]; z <- zL[, g]
  r <- crossprod(z) / (nrow(z) - 1); pc <- svd(z, nu = 1, nv = 0)$u[, 1]; kme <- cor(z, pc)[, 1]; if (median(kme) < 0) kme <- -kme
  pred <- outer(kme, kme); ut <- upper.tri(r)
  data.frame(module_no = tabL$No.[match(m, tabL$`LUSC module`)], module = m, n_genes = length(g), median_r = median(r[ut]), frac_r_above_0.5 = mean(r[ut] > 0.5),
             median_kME_recomputed = median(kme), median_kME_product = median(pred[ut]), cor_r_vs_kME_product = cor(r[ut], pred[ut]),
             eigengene_var_explained = svd(z, nu = 0, nv = 0)$d[1]^2 / sum(z^2)) }))
mp <- rbind(mp[order(as.integer(sub("LUSC-", "", mp$module_no))), ],
            data.frame(module_no = "random", module = "random DEG pairs", n_genes = NA, median_r = median(rr), frac_r_above_0.5 = mean(rr > 0.5), median_kME_recomputed = NA,
                       median_kME_product = NA, cor_r_vs_kME_product = NA, eigengene_var_explained = NA))
write.csv(mp, file.path(res, "06a_lusc_module_pairwise_r.csv"), row.names = FALSE); cat("\n"); print(mp, row.names = FALSE, digits = 3)
cat("random DEG pairs in LUSC: 95th percentile r =", round(quantile(rr, 0.95), 3), "\n")

## ---- 4. module score per sample: mean log2(TPM+1) of the LUSC-6 genes ----
sc <- colMeans(X2[g6, ]); km <- read.csv(file.path(res, "01_sample_table_with_outlier_flags.csv"))
ss <- data.frame(sample = colnames(X), group = grp, score = sc, km3 = km$km3[match(colnames(X), km$sample)])
lusc_like <- names(which.max(table(ss$km3[ss$group == "LUSC"])))                     # the k-means (k = 3) cluster led by LUSC
ss$LUAD_in_LUSC_cluster <- ss$group == "LUAD" & ss$km3 == lusc_like
q95 <- quantile(ss$score[ss$group == "GTEx"], 0.95); ss$above_GTEx_q95 <- ss$score > q95
write.csv(ss, file.path(res, "06a_lusc6_module_score.csv"), row.names = FALSE)
zs <- scale(XL[, g6]); me <- svd(zs, nu = 1, nv = 0)$u[, 1]; if (cor(me, ss$score[ss$group == "LUSC"]) < 0) me <- -me
fcd <- read.csv(file.path(res, "02_limma_LUAD_vs_LUSC.csv")); fc6 <- fcd$log2FC[match(g6, fcd$gene_id)]
sm <- data.frame(stat = c(paste0("median_score_", G), "score_diff_LUSC_minus_LUAD_log2", "GTEx_q95",
                          "LUAD_above_GTEx_q95_n", "LUAD_n", "LUAD_above_GTEx_q95_frac", "LUAD_in_LUSC_kmeans_cluster_n", "of_which_above_GTEx_q95",
                          "cor_score_vs_eigengene_in_LUSC", "median_gene_log2FC_LUAD_vs_LUSC", "fold_LUSC_over_LUAD_median_gene",
                          "n_genes_on_chrX_or_chrY", "median_kME", "n_kME_above_core", "n_hubs"),
                 value = c(tapply(ss$score, ss$group, median)[G], diff(tapply(ss$score, ss$group, median)[c("LUAD", "LUSC")]), q95,
                           sum(ss$above_GTEx_q95 & ss$group == "LUAD"), sum(ss$group == "LUAD"), mean(ss$above_GTEx_q95[ss$group == "LUAD"]),
                           sum(ss$LUAD_in_LUSC_cluster), sum(ss$LUAD_in_LUSC_cluster & ss$above_GTEx_q95), cor(me, ss$score[ss$group == "LUSC"]),
                           median(fc6, na.rm = TRUE), 2^(-median(fc6, na.rm = TRUE)),
                           sum(genes$chr[match(g6, genes$gene_id)] %in% c("chrX", "chrY")), median(gm$LUSC$kME[k6]), length(core), sum(gm$LUSC$kME[k6] > P$hub_kME)))
write.csv(sm, file.path(res, "06a_lusc6_summary.csv"), row.names = FALSE); cat("\n"); print(sm, row.names = FALSE, digits = 4)

## ---- 5. which TFs track the module: expression correlation with the score, and PANDA edge change to its genes ----
net <- lapply(c(GTEx = "GTEx", LUAD = "LUAD", LUSC = "LUSC"), function(g) readRDS(file.path(res, paste0("04_panda_", g, "_regnet.rds"))))
e6 <- intersect(genes$ensembl[match(g6, genes$gene_id)], colnames(net$GTEx)); tfs <- rownames(net$GTEx)
tfid <- genes$gene_id[match(tfs, genes$gene_name)]
ed <- sapply(c("LUAD", "LUSC"), function(s) rowMeans(net[[s]][, e6] - net$GTEx[, e6])); rm(net); invisible(gc())
tf <- data.frame(TF = tfs, mean_edge_change_LUSC = ed[, "LUSC"], rank_LUSC = rank(-ed[, "LUSC"]), mean_edge_change_LUAD = ed[, "LUAD"], rank_LUAD = rank(-ed[, "LUAD"]),
                 cor_with_score_in_LUSC = sapply(tfid, function(g) if (is.na(g)) NA else cor(X[g, grp == "LUSC"], ss$score[grp == "LUSC"])),
                 cor_with_score_in_LUAD = sapply(tfid, function(g) if (is.na(g)) NA else cor(X[g, grp == "LUAD"], ss$score[grp == "LUAD"])))
tf <- tf[order(tf$rank_LUSC), ]; write.csv(tf, file.path(res, "06a_lusc6_tf_support.csv"), row.names = FALSE)
cat("\nPANDA: LUSC-6 genes in the PANDA universe:", length(e6), "of", length(g6), "; TFs:", length(tfs), "\n")
cat("top TFs by mean edge gain to LUSC-6 genes (LUSC vs GTEx):\n"); print(head(tf, 10), row.names = FALSE, digits = 3)
cat("named TFs:\n"); print(tf[tf$TF %in% P$tfs, ], row.names = FALSE, digits = 3)

## ---- figures ----
dir.create(fig, showWarnings = FALSE)
b <- bm; b$lab <- paste0(b$module_no, " ", b$theme); b$lab <- factor(b$lab, rev(b$lab))
b$hl <- ifelse(b$module == P$module, "LUSC-6", ifelse(b$module_no == "LUSC-2", "cell cycle", "other"))
p1 <- ggplot(b, aes(jaccard, lab, fill = hl)) + geom_col(width = 0.7) + geom_text(aes(label = sprintf("%.2f", jaccard)), hjust = -0.15, size = 3.2) +
  scale_fill_manual(values = c("LUSC-6" = "#C0392B", "cell cycle" = "#2C3E50", other = "grey70"), guide = "none") + xlim(0, 0.75) +
  labs(x = "Jaccard with the closest LUAD module", y = NULL, title = "Each LUSC module vs its closest LUAD module") + theme_minimal(11)
ggsave(file.path(fig, "06a_lusc_module_best_jaccard.png"), p1, width = 7, height = 4.5, dpi = 200)
ord <- g6[hclust(as.dist(1 - cor(XL[, g6])), "average")$order]
hm <- do.call(rbind, lapply(G, function(s) { r <- cor(t(X[ord, grp == s])); data.frame(group = s, i = rep(seq_along(ord), length(ord)), j = rep(seq_along(ord), each = length(ord)), r = as.vector(r)) }))
hm$group <- factor(hm$group, c("LUSC", "LUAD", "GTEx"), c(sprintf("LUSC (median r %.2f)", cs$median_r_all[cs$group == "LUSC"]),
                   sprintf("LUAD (median r %.2f)", cs$median_r_all[cs$group == "LUAD"]), sprintf("GTEx lung (median r %.2f)", cs$median_r_all[cs$group == "GTEx"])))
p2 <- ggplot(hm, aes(i, j, fill = r)) + geom_raster() + facet_wrap(~group) + coord_fixed() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Pearson r") +
  labs(x = NULL, y = NULL, title = "Pairwise correlation of the 275 LUSC-6 genes, same gene order in every panel") + theme_minimal(10) +
  theme(axis.text = element_blank(), panel.grid = element_blank())
ggsave(file.path(fig, "06a_lusc6_correlation_heatmaps.png"), p2, width = 11, height = 4.2, dpi = 200)
ss$group <- factor(ss$group, G)
p3 <- ggplot(ss, aes(group, score, fill = group)) + geom_violin(scale = "width", colour = NA, alpha = 0.8) + geom_boxplot(width = 0.12, outlier.size = 0.4, fill = "white") +
  geom_hline(yintercept = q95, linetype = 2, colour = "grey40") + scale_fill_manual(values = c(GTEx = "grey65", LUAD = "#3B7DD8", LUSC = "#E08E2B"), guide = "none") +
  labs(x = NULL, y = "LUSC-6 score: mean log2(TPM+1) of 275 genes", title = "LUSC-6 module score by group (dashed: GTEx 95th percentile)") + theme_minimal(11)
ggsave(file.path(fig, "06a_lusc6_module_score.png"), p3, width = 6, height = 4.5, dpi = 200)
