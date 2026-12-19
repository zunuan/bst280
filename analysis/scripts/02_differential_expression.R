## 02_differential_expression.R : limma-trend DE + PCA/clustering of DEGs (proposal section II a, b)
suppressPackageStartupMessages({ library(limma); library(matrixStats); library(ggplot2); library(ggrepel); library(pheatmap); library(cluster) })
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(design = "~ 0 + group + sex", contrasts = c(LUAD_vs_GTEx = "LUAD - GTEx", LUSC_vs_GTEx = "LUSC - GTEx"),
          trend = TRUE, robust = TRUE, adjust = "BH", fdr = 0.05, lfc_log2 = 1,
          hc_linkage = "ward.D2", km_k = 2:6, km_nstart = 25, km_itermax = 100, gene_km_k = 2:8, seed = 280)
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); X <- d$X; meta <- d$meta; genes <- d$genes
stopifnot(identical(colnames(X), meta$sample), !anyNA(meta$sex))   # no samples removed (decision: remove none)
cat("samples:", table(meta$group), " genes:", nrow(X), "\n")

## ---- limma-trend ----
group <- meta$group; sex <- factor(meta$sex)
design <- model.matrix(~ 0 + group + sex); colnames(design) <- sub("^group", "", colnames(design))
print(colnames(design))
fit <- lmFit(X, design)
cm <- makeContrasts(contrasts = P$contrasts, levels = design); colnames(cm) <- names(P$contrasts)
fit2 <- eBayes(contrasts.fit(fit, cm), trend = P$trend, robust = P$robust)
tt <- lapply(names(P$contrasts), function(cn) { t <- topTable(fit2, coef = cn, number = Inf, adjust.method = P$adjust, sort.by = "none")
  t$log2FC <- t$logFC / log(2)             # X is natural-log; convert the coefficient to log2 units
  t$gene_id <- rownames(t); t$gene_name <- genes[rownames(t), "gene_name"]; t$chr <- genes[rownames(t), "chr"]
  t$DE <- ifelse(t$adj.P.Val < P$fdr & t$log2FC > P$lfc_log2, "up", ifelse(t$adj.P.Val < P$fdr & t$log2FC < -P$lfc_log2, "down", "ns")); t })
names(tt) <- names(P$contrasts)
for (cn in names(tt)) { write.csv(tt[[cn]][order(tt[[cn]]$adj.P.Val), c("gene_id", "gene_name", "chr", "log2FC", "AveExpr", "t", "P.Value", "adj.P.Val", "DE")],
                                  file.path(res, paste0("02_limma_", cn, ".csv")), row.names = FALSE)
  cat("\n", cn, ": FDR<0.05 only:", sum(tt[[cn]]$adj.P.Val < P$fdr), " | with |log2FC|>1:"); print(table(tt[[cn]]$DE)) }

## ---- classification: shared / LUAD-specific / LUSC-specific ----
a <- tt$LUAD_vs_GTEx; s <- tt$LUSC_vs_GTEx; stopifnot(identical(rownames(a), rownames(s)))
cls <- rep("not DE", nrow(a))
cls[a$DE != "ns" & s$DE != "ns" & a$DE == s$DE] <- "shared (same direction)"
cls[a$DE != "ns" & s$DE != "ns" & a$DE != s$DE] <- "shared (opposite direction)"
cls[a$DE != "ns" & s$DE == "ns"] <- "LUAD-specific"
cls[a$DE == "ns" & s$DE != "ns"] <- "LUSC-specific"
deg <- data.frame(gene_id = rownames(a), gene_name = a$gene_name, chr = a$chr, class = cls,
                  LUAD_log2FC = a$log2FC, LUAD_FDR = a$adj.P.Val, LUAD_DE = a$DE, LUSC_log2FC = s$log2FC, LUSC_FDR = s$adj.P.Val, LUSC_DE = s$DE)
cat("\nDEG classes\n"); print(table(deg$class)); cat("\nLUAD direction x LUSC direction\n"); print(table(LUAD = a$DE, LUSC = s$DE))
nA <- sum(a$DE != "ns"); nS <- sum(s$DE != "ns"); nB <- sum(a$DE != "ns" & s$DE != "ns")
cat(sprintf("\nOverlap: LUAD DEGs %d, LUSC DEGs %d, both %d, Jaccard %.3f\n", nA, nS, nB, nB / (nA + nS - nB)))
cat("log2FC correlation LUAD vs LUSC (all genes): Pearson", round(cor(a$log2FC, s$log2FC), 3), "\n")
# how 'specific' are the specific genes? count those that miss the other contrast only narrowly
sp <- deg$class == "LUAD-specific"; cat("LUAD-specific with same-sign LUSC FDR<0.05 (fails only the fold-change cut):", sum(sp & deg$LUSC_FDR < P$fdr & sign(deg$LUSC_log2FC) == sign(deg$LUAD_log2FC)), "of", sum(sp), "\n")
sp <- deg$class == "LUSC-specific"; cat("LUSC-specific with same-sign LUAD FDR<0.05 (fails only the fold-change cut):", sum(sp & deg$LUAD_FDR < P$fdr & sign(deg$LUSC_log2FC) == sign(deg$LUAD_log2FC)), "of", sum(sp), "\n")
cat("DEGs on sex chromosomes by class:\n"); print(table(deg$class[deg$chr %in% c("chrX", "chrY")], deg$chr[deg$chr %in% c("chrX", "chrY")]))
write.csv(deg, file.path(res, "02_DEG_classification.csv"), row.names = FALSE)
for (cn in names(tt)) { t <- tt[[cn]]; cat("\nTop 10 up /", cn, ":", head(t$gene_name[order(-t$log2FC * (t$DE == "up"))], 10), "\nTop 10 down:", head(t$gene_name[order(t$log2FC * (t$DE == "down"))], 10), "\n") }

## ---- volcano plots ----
vc <- c(up = "#B2182B", down = "#2166AC", ns = "grey75")
for (cn in names(tt)) { t <- tt[[cn]]; t$mlp <- -log10(pmax(t$adj.P.Val, 1e-300)); lab <- t[t$DE != "ns", ]; lab <- lab[order(-abs(lab$log2FC)), ][1:20, ]
  ggsave(file.path(fig, paste0("02_volcano_", cn, ".png")),
    ggplot(t, aes(log2FC, mlp, colour = DE)) + geom_point(size = 0.5, alpha = 0.6) + scale_colour_manual(values = vc) +
      geom_vline(xintercept = c(-1, 1), linetype = 2) + geom_hline(yintercept = -log10(P$fdr), linetype = 2) +
      geom_text_repel(data = lab, aes(label = gene_name), colour = "black", size = 2.8, max.overlaps = 30) + theme_bw(base_size = 11) +
      labs(title = sub("_vs_", " vs ", cn), subtitle = sprintf("limma-trend, ~0+group+sex; up %d, down %d", sum(t$DE == "up"), sum(t$DE == "down")), y = "-log10(BH FDR)"),
    width = 7, height = 5.5, dpi = 150) }
cc <- c("not DE" = "grey80", "shared (same direction)" = "#7B3294", "shared (opposite direction)" = "#E69F00", "LUAD-specific" = "#EE6677", "LUSC-specific" = "#228833")
ggsave(file.path(fig, "02_log2FC_LUAD_vs_LUSC.png"),
  ggplot(deg[order(deg$class != "not DE"), ], aes(LUAD_log2FC, LUSC_log2FC, colour = class)) + geom_point(size = 0.5, alpha = 0.6) + scale_colour_manual(values = cc) +
    geom_abline(linetype = 2) + theme_bw(base_size = 11) + labs(title = "log2FC vs GTEx: LUAD against LUSC"), width = 7.5, height = 5.5, dpi = 150)

## ---- PCA on DEGs ----
dg <- deg$gene_id[deg$class != "not DE"]; XD <- X[dg, ]
pca <- prcomp(t(XD), center = TRUE, scale. = FALSE); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
cat("\nDEG PCA: n genes", length(dg), " variance explained PC1-5 (%):", round(ve[1:5], 2), "\n")
cat("R^2 of group on PC1, PC2:", round(sapply(1:2, function(i) summary(lm(pca$x[, i] ~ group))$r.squared), 3), "\n")
cols <- c(GTEx = "#4477AA", LUAD = "#EE6677", LUSC = "#228833")
ggsave(file.path(fig, "02_pca_DEGs.png"), ggplot(data.frame(pca$x[, 1:2], group), aes(PC1, PC2, colour = group)) + geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = cols) + theme_bw(base_size = 11) + labs(title = sprintf("PCA on %d DEGs", length(dg)), x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])), width = 7, height = 5.5, dpi = 150)

## ---- clustering on DEGs ----
ari <- function(a, b) { t <- table(a, b); n <- sum(t); s <- sum(choose(t, 2)); ra <- sum(choose(rowSums(t), 2)); cb <- sum(choose(colSums(t), 2)); e <- ra * cb / choose(n, 2); (s - e) / ((ra + cb) / 2 - e) }
hc_s <- hclust(as.dist(1 - cor(XD)), method = P$hc_linkage); hc_g <- hclust(as.dist(1 - cor(t(XD))), method = P$hc_linkage)
cat("\nSample hclust k=3 vs group (DEGs)\n"); print(table(hc = cutree(hc_s, 3), group)); cat("ARI:", round(ari(cutree(hc_s, 3), group), 3), "\n")
Xk <- t(XD); dE <- dist(Xk)
kt <- do.call(rbind, lapply(P$km_k, function(k) { set.seed(P$seed); m <- kmeans(Xk, k, nstart = P$km_nstart, iter.max = P$km_itermax)
  if (k == 3) { cat("\nSample k-means k=3 vs group (DEGs)\n"); print(table(kmeans = m$cluster, group)) }
  data.frame(k = k, silhouette = mean(silhouette(m$cluster, dE)[, 3]), ARI_vs_group = ari(m$cluster, group)) }))
cat("\nSample k-means on DEGs\n"); print(kt, digits = 4); write.csv(kt, file.path(res, "02_kmeans_samples_DEGs.csv"), row.names = FALSE)
# gene clusters: hierarchical tree for the heatmap + k-means scan on row z-scores
Z <- t(scale(t(XD))); dG <- as.dist(1 - cor(t(XD)))
gk <- do.call(rbind, lapply(P$gene_km_k, function(k) { set.seed(P$seed); m <- kmeans(Z, k, nstart = P$km_nstart, iter.max = P$km_itermax)
  data.frame(k = k, silhouette = mean(silhouette(m$cluster, dG)[, 3]), tot_withinss = m$tot.withinss) }))
cat("\nGene k-means on DEG z-scores (silhouette on 1 - Pearson)\n"); print(gk, digits = 4); write.csv(gk, file.path(res, "02_kmeans_genes_DEGs.csv"), row.names = FALSE)
for (k in c(3, 4, 6)) { set.seed(P$seed); m <- kmeans(Z, k, nstart = P$km_nstart, iter.max = P$km_itermax)
  cat("\nGene k-means k =", k, ": cluster x DEG class\n"); print(table(cluster = m$cluster, class = deg$class[match(dg, deg$gene_id)]))
  cat("cluster mean z-score by group:\n"); print(round(sapply(levels(group), function(g) tapply(rowMeans(Z[, group == g]), m$cluster, mean)), 2))
  deg[[paste0("gene_km", k)]] <- NA; deg[match(dg, deg$gene_id), paste0("gene_km", k)] <- m$cluster }
write.csv(deg, file.path(res, "02_DEG_classification.csv"), row.names = FALSE)
Zc <- Z; Zc[Zc > 3] <- 3; Zc[Zc < -3] <- -3
ann_r <- data.frame(class = deg$class[match(dg, deg$gene_id)], row.names = dg)
png(file.path(fig, "02_heatmap_DEGs.png"), width = 1800, height = 1600, res = 150)
pheatmap(Zc, cluster_rows = hc_g, cluster_cols = hc_s, annotation_col = meta[, c("group", "sex")], annotation_row = ann_r,
         annotation_colors = list(group = cols, sex = c(F = "#CC79A7", M = "#56B4E9"), class = cc[names(cc) != "not DE"]),
         show_rownames = FALSE, show_colnames = FALSE, color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101), breaks = seq(-3, 3, length.out = 102),
         main = sprintf("%d DEGs, row z-score, 1 - Pearson / ward.D2", length(dg)))
dev.off()
saveRDS(list(fit = fit2, tt = tt, deg = deg, design = design, params = P), file.path(res, "02_limma_objects.rds"))

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 02_sessionInfo.txt beside the other results.
sink(file.path(res, "02_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
