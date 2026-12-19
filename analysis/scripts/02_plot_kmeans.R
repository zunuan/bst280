## 02_plot_kmeans.R : figures for the k-means results saved by 01_preprocess_eda.R (no re-clustering)
suppressPackageStartupMessages({ library(ggplot2) })
base <- "/PHShome_actual/z/za145/bst280"
res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")

kt   <- read.csv(file.path(res, "01_kmeans_summary.csv"))
meta <- read.csv(file.path(res, "01_sample_table_with_outlier_flags.csv"))
meta$group <- factor(meta$group, levels = c("GTEx", "LUAD", "LUSC"))
pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17")  # fixed categorical order
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())

## 1. Model-selection metrics vs k (one panel per metric, own y-axis each)
long <- rbind(data.frame(k = kt$k, metric = "Mean silhouette width", value = kt$silhouette),
              data.frame(k = kt$k, metric = "ARI vs LUAD/LUSC/GTEx", value = kt$ARI_vs_group),
              data.frame(k = kt$k, metric = "Total within-cluster SS (x1e6)", value = kt$tot_withinss / 1e6))
long$metric <- factor(long$metric, levels = unique(long$metric))
p1 <- ggplot(long, aes(k, value)) +
  geom_vline(xintercept = 3, colour = "grey70", linetype = 2) +
  geom_line(colour = pal[1], linewidth = 0.8) + geom_point(colour = pal[1], size = 2.5) +
  facet_wrap(~metric, scales = "free_y") + scale_x_continuous(breaks = kt$k) +
  labs(x = "k", y = NULL, title = "k-means on top 2,000 HVGs (nstart = 25)") + th
ggsave(file.path(fig, "02_kmeans_metrics_vs_k.png"), p1, width = 9, height = 3.4, dpi = 150)

## 2. PCA (PC1/PC2) coloured by k-means cluster, one panel per k; shape = true group
pk <- do.call(rbind, lapply(kt$k, function(k) data.frame(PC1 = meta$PC1, PC2 = meta$PC2, group = meta$group,
  k = paste0("k = ", k), cluster = factor(meta[[paste0("km", k)]], levels = 1:max(kt$k)))))
pk$k <- factor(pk$k, levels = paste0("k = ", kt$k))
p2 <- ggplot(pk, aes(PC1, PC2, colour = cluster, shape = group)) +
  geom_point(size = 1, alpha = 0.7) + facet_wrap(~k, nrow = 2) +
  scale_colour_manual(values = pal, drop = FALSE) + scale_shape_manual(values = c(16, 17, 15)) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)),
         shape  = guide_legend(override.aes = list(size = 2.5))) +
  labs(colour = "k-means cluster", shape = "Group") + th
ggsave(file.path(fig, "02_kmeans_pca_by_k.png"), p2, width = 11, height = 7, dpi = 150)

## 3. k = 3 in detail: PCA with clusters, mismatched samples ringed
m3 <- meta; m3$cluster <- factor(m3$km3)
majg <- tapply(as.character(m3$group), m3$km3, function(g) names(which.max(table(g))))
m3$mismatch <- majg[as.character(m3$km3)] != as.character(m3$group)
p3 <- ggplot(m3, aes(PC1, PC2)) +
  geom_point(aes(colour = cluster, shape = group), size = 1.3, alpha = 0.7) +
  geom_point(data = m3[m3$mismatch, ], shape = 21, size = 3, colour = "black", stroke = 0.6) +
  scale_colour_manual(values = setNames(pal[1:3], 1:3),
                      labels = paste0(1:3, " (mostly ", majg, ")")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(colour = "k-means cluster", shape = "Group",
       title = sprintf("k-means, k = 3: %d samples sit in a cluster led by another group (ringed)", sum(m3$mismatch))) + th
ggsave(file.path(fig, "02_kmeans_k3_pca.png"), p3, width = 7.5, height = 5.5, dpi = 150)

## 4. Cluster x group contingency for every k
ct <- do.call(rbind, lapply(kt$k, function(k) { t <- as.data.frame(table(cluster = meta[[paste0("km", k)]], group = meta$group))
  t$k <- paste0("k = ", k); t$frac <- t$Freq / ave(t$Freq, t$cluster, FUN = sum); t }))
ct$k <- factor(ct$k, levels = paste0("k = ", kt$k))
p4 <- ggplot(ct, aes(group, cluster, fill = frac)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = Freq, colour = frac > 0.6), size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "#191919", `TRUE` = "white")) +
  scale_fill_gradient(low = "#f4f8fe", high = "#1757ac", limits = c(0, 1), name = "Fraction of\ncluster") +
  facet_wrap(~k, nrow = 1, scales = "free_y") +
  labs(x = "Group", y = "k-means cluster", title = "Cluster composition (cell = number of samples)") + th +
  theme(panel.grid = element_blank())
ggsave(file.path(fig, "02_kmeans_contingency.png"), p4, width = 12, height = 3.8, dpi = 150)

cat("k = 3 mismatches by group:\n"); print(table(m3$group[m3$mismatch]))

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 02k_sessionInfo.txt beside the other results.
sink(file.path(res, "02k_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
