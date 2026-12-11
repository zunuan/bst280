## 01_preprocess_eda.R : preprocessing + exploratory data analysis (proposal section I)
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(matrixStats); library(ggplot2)
  library(pheatmap); library(cluster)
})
set.seed(280)
base <- "/PHShome_actual/z/za145/bst280"
data_dir <- file.path(base, "data"); res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")

## ---- parameters (all confirmed with the team) ----
P <- list(
  gtex_keep_flag   = "RNASEQ",        # drop gtex.smafrze == "EXCLUDE"
  biotype          = "protein_coding",
  drop_chr         = "chrM",
  expr_thr_ln      = log(2),          # TPM > 1  <=>  ln(TPM+1) > ln(2)
  expr_min_frac    = 0.20,            # in >= 20% of samples of >= 1 group
  n_hvg            = 2000,
  pca_center = TRUE, pca_scale = FALSE,
  hc_dist = "1 - Pearson", hc_linkage = "ward.D2",
  km_k = 2:6, km_nstart = 25, km_itermax = 100, seed = 280,
  map_flag_thr     = 70,              # % uniquely mapped reads, flag only
  out_mad = 3, out_npc = 5, out_sd = 3)

## ---- load ----
se <- list(LUAD = readRDS(file.path(data_dir, "tcga_cancer/tcga_luad.rds")),
           LUSC = readRDS(file.path(data_dir, "tcga_cancer/tcga_lusc.rds")),
           GTEx = readRDS(file.path(data_dir, "gtex_normal/gtex_lung.rds")))
se$GTEx <- se$GTEx[, se$GTEx$gtex.smafrze == P$gtex_keep_flag]
cat("samples:", sapply(se, ncol), "\n")

## ---- harmonised sample table ----
stage_simple <- function(x) { x <- toupper(gsub("stage ", "", tolower(x))); x <- sub("[AB]$", "", x); x[!x %in% c("I","II","III","IV")] <- NA; x }
tc <- function(o, g) { cd <- as.data.frame(colData(o)); data.frame(
  sample = colnames(o), group = g, study = "TCGA",
  sex = ifelse(cd$tcga.gdc_cases.demographic.gender == "male", "M", "F"),
  age = as.numeric(cd$tcga.cgc_case_age_at_diagnosis),
  stage = stage_simple(cd$tcga.gdc_cases.diagnoses.tumor_stage),
  barcode = cd$tcga.tcga_barcode, batch = as.character(cd$tcga.cgc_case_batch_number),
  uniq_map = cd$`recount_qc.star.uniquely_mapped_reads_.`, chrM_pct = cd$recount_qc.aligned_reads..chrm,
  rin = NA_real_, stringsAsFactors = FALSE) }
gt <- function(o) { cd <- as.data.frame(colData(o)); data.frame(
  sample = colnames(o), group = "GTEx", study = "GTEx",
  sex = ifelse(cd$gtex.sex == 1, "M", "F"),
  age = as.numeric(substr(cd$gtex.age, 1, 2)) + 5,   # midpoint of the 10-year bin (plots only)
  stage = NA, barcode = cd$gtex.sampid, batch = as.character(cd$gtex.smgebtch),
  uniq_map = cd$`recount_qc.star.uniquely_mapped_reads_.`, chrM_pct = cd$recount_qc.aligned_reads..chrm,
  rin = cd$gtex.smrin, stringsAsFactors = FALSE) }
meta <- rbind(tc(se$LUAD, "LUAD"), tc(se$LUSC, "LUSC"), gt(se$GTEx))
rownames(meta) <- meta$sample
meta$group <- factor(meta$group, levels = c("GTEx", "LUAD", "LUSC"))
meta$low_map <- meta$uniq_map < P$map_flag_thr

## ---- gene filter ----
shared <- Reduce(intersect, lapply(se, rownames))
rd <- as.data.frame(rowData(se$LUAD))[shared, c("gene_id", "gene_name", "gene_type", "bp_length")]
rd$chr <- as.character(seqnames(rowRanges(se$LUAD)[shared]))
rd$ensembl <- sub("\\..*", "", rd$gene_id)
n0 <- length(shared)
keep <- rd$gene_type == P$biotype;            n1 <- sum(keep)
keep <- keep & rd$chr != P$drop_chr;          n2 <- sum(keep)
X <- do.call(cbind, lapply(se, function(o) assay(o[shared[keep], ], "logtpm")))
stopifnot(identical(colnames(X), meta$sample))
frac <- sapply(levels(meta$group), function(g) rowMeans(X[, meta$group == g] > P$expr_thr_ln))
ok <- rowMaxs(frac) >= P$expr_min_frac
X <- X[ok, ]; rd <- rd[rownames(X), ]
cat(sprintf("genes: shared %d -> protein-coding %d -> non-chrM %d -> expressed %d\n", n0, n1, n2, nrow(X)))
cat("duplicated gene symbols after filter:", sum(duplicated(rd$gene_name)), "\n")
saveRDS(list(X = X, meta = meta, genes = rd, params = P), file.path(res, "01_filtered_logtpm.rds"))

## ---- PCA on top HVGs ----
v <- rowVars(X); names(v) <- rownames(X)
hvg <- names(sort(v, decreasing = TRUE))[seq_len(P$n_hvg)]
pca <- prcomp(t(X[hvg, ]), center = P$pca_center, scale. = P$pca_scale)
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
cat("variance explained PC1-10 (%):", round(ve[1:10], 2), "\n")
pc <- cbind(meta, pca$x[, 1:10])
cols <- c(GTEx = "#4477AA", LUAD = "#EE6677", LUSC = "#228833")
pp <- function(a, b, colour = "group") ggplot(pc, aes(.data[[a]], .data[[b]], colour = .data[[colour]])) +
  geom_point(size = 1, alpha = 0.7) + theme_bw(base_size = 11) +
  labs(x = sprintf("%s (%.1f%%)", a, ve[as.integer(sub("PC", "", a))]), y = sprintf("%s (%.1f%%)", b, ve[as.integer(sub("PC", "", b))]))
ggsave(file.path(fig, "01_pca_group_PC1_PC2.png"), pp("PC1", "PC2") + scale_colour_manual(values = cols) +
  geom_point(data = pc[pc$low_map, ], shape = 1, size = 3, colour = "black") +
  labs(title = "PCA, top 2,000 HVGs", subtitle = "black rings: < 70% uniquely mapped reads"), width = 7, height = 5.5, dpi = 150)
ggsave(file.path(fig, "01_pca_group_PC3_PC4.png"), pp("PC3", "PC4") + scale_colour_manual(values = cols) +
  geom_point(data = pc[pc$low_map, ], shape = 1, size = 3, colour = "black"), width = 7, height = 5.5, dpi = 150)
ggsave(file.path(fig, "01_pca_sex_PC1_PC2.png"), pp("PC1", "PC2", "sex"), width = 7, height = 5.5, dpi = 150)
ggsave(file.path(fig, "01_pca_scree.png"), ggplot(data.frame(PC = 1:20, ve = ve[1:20]), aes(PC, ve)) + geom_col() +
  theme_bw() + labs(y = "% variance explained"), width = 6, height = 4, dpi = 150)

## ---- PC ~ covariate association (R^2 from lm, p from F test / Kruskal) ----
assoc <- function(pcv, x) { ok <- !is.na(x); if (length(unique(x[ok])) < 2) return(c(NA, NA))
  f <- summary(lm(pcv[ok] ~ x[ok])); c(f$r.squared, pf(f$fstatistic[1], f$fstatistic[2], f$fstatistic[3], lower.tail = FALSE)) }
covs <- list(all = c("group", "study", "sex", "age", "uniq_map", "chrM_pct"),
             tumor = c("group", "sex", "age", "stage", "batch", "uniq_map", "chrM_pct"),
             GTEx = c("sex", "age", "rin", "uniq_map", "chrM_pct"))
sub <- list(all = rep(TRUE, nrow(pc)), tumor = pc$study == "TCGA", GTEx = pc$study == "GTEx")
at <- do.call(rbind, lapply(names(covs), function(s) do.call(rbind, lapply(covs[[s]], function(cv) do.call(rbind, lapply(1:5, function(i) {
  a <- assoc(pc[sub[[s]], paste0("PC", i)], pc[sub[[s]], cv]); data.frame(subset = s, covariate = cv, PC = i, R2 = a[1], p = a[2]) }))))))
write.csv(at, file.path(res, "01_pc_covariate_association.csv"), row.names = FALSE)
cat("\nPC ~ covariate R^2 (rows = subset:covariate, cols = PC1..5)\n")
print(round(xtabs(R2 ~ paste(subset, covariate, sep = ":") + PC, at), 3))

## ---- hierarchical clustering + heatmap ----
Z <- t(scale(t(X[hvg, ]))); Z[Z > 3] <- 3; Z[Z < -3] <- -3
d_s <- as.dist(1 - cor(X[hvg, ])); hc_s <- hclust(d_s, method = P$hc_linkage)
d_g <- as.dist(1 - cor(t(X[hvg, ]))); hc_g <- hclust(d_g, method = P$hc_linkage)
ann <- meta[, c("group", "sex", "low_map")]; ann$low_map <- ifelse(ann$low_map, "yes", "no")
png(file.path(fig, "01_heatmap_hvg.png"), width = 1800, height = 1500, res = 150)
pheatmap(Z, cluster_rows = hc_g, cluster_cols = hc_s, annotation_col = ann,
         annotation_colors = list(group = cols, sex = c(F = "#CC79A7", M = "#56B4E9"), low_map = c(no = "grey90", yes = "black")),
         show_rownames = FALSE, show_colnames = FALSE, color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
         breaks = seq(-3, 3, length.out = 102), main = "Top 2,000 HVGs, row z-score, 1 - Pearson / ward.D2")
dev.off()
hc3 <- cutree(hc_s, 3)
cat("\nhierarchical clustering cut at k = 3 vs group\n"); print(table(hc = hc3, group = meta$group))

## ---- k-means k = 2..6 on PCs of the HVGs (same information as HVG matrix; first 50 PCs) ----
ari <- function(a, b) { t <- table(a, b); n <- sum(t); s <- sum(choose(t, 2)); ra <- sum(choose(rowSums(t), 2)); cb <- sum(choose(colSums(t), 2))
  e <- ra * cb / choose(n, 2); (s - e) / ((ra + cb) / 2 - e) }
Xk <- t(X[hvg, ]); dE <- dist(Xk)
km <- lapply(P$km_k, function(k) { set.seed(P$seed); kmeans(Xk, centers = k, nstart = P$km_nstart, iter.max = P$km_itermax) })
kt <- data.frame(k = P$km_k,
  silhouette = sapply(km, function(m) mean(silhouette(m$cluster, dE)[, 3])),
  ARI_vs_group = sapply(km, function(m) ari(m$cluster, meta$group)),
  tot_withinss = sapply(km, function(m) m$tot.withinss))
cat("\nk-means summary\n"); print(kt, digits = 4)
write.csv(kt, file.path(res, "01_kmeans_summary.csv"), row.names = FALSE)
km3 <- km[[which(P$km_k == 3)]]$cluster
cat("\nk-means k = 3 vs group\n"); print(table(kmeans = km3, group = meta$group))
for (k in P$km_k) meta[[paste0("km", k)]] <- km[[which(P$km_k == k)]]$cluster
meta$hc3 <- hc3

## ---- outlier nomination ----
# Rule A1: > 3 MAD from own-group median on any of PC1..PC5
A1 <- rep(FALSE, nrow(meta)); A1_pcs <- rep("", nrow(meta))
for (g in levels(meta$group)) { i <- which(meta$group == g)
  for (p in seq_len(P$out_npc)) { x <- pca$x[i, p]; z <- abs(x - median(x)) / mad(x); hit <- z > P$out_mad
    A1[i[hit]] <- TRUE; A1_pcs[i[hit]] <- paste0(A1_pcs[i[hit]], "PC", p, " ") } }
# Rule A2: sample clusters (k-means k=3 or hclust k=3) with a cluster whose majority group is not its own
maj <- function(cl) { t <- table(cl, meta$group); setNames(colnames(t)[apply(t, 1, which.max)], rownames(t))[as.character(cl)] }
A2 <- maj(km3) != meta$group | maj(hc3) != meta$group
# Rule B: mean within-group Pearson correlation (all filtered genes) > 3 SD below group mean
mc <- rep(NA_real_, nrow(meta)); B <- rep(FALSE, nrow(meta))
for (g in levels(meta$group)) { i <- which(meta$group == g); C <- cor(X[, i]); diag(C) <- NA; m <- rowMeans(C, na.rm = TRUE)
  mc[i] <- m; B[i] <- m < mean(m) - P$out_sd * sd(m) }
meta$out_A_pca <- A1; meta$out_A_pcs <- trimws(A1_pcs); meta$out_A_mismatch <- A2; meta$out_B_cor <- B; meta$mean_within_cor <- mc
meta <- cbind(meta, pca$x[, 1:5])
cat("\nOutlier nominations by group\n")
print(rbind(A_pca_3MAD = table(meta$group[A1]), A_cluster_mismatch = table(meta$group[A2]), B_low_correlation = table(meta$group[B]),
            A_and_B = table(meta$group[(A1 | A2) & B]), any = table(meta$group[A1 | A2 | B]), low_map_flag = table(meta$group[meta$low_map]),
            low_map_and_any = table(meta$group[meta$low_map & (A1 | A2 | B)])))
cat("\nRule A (3 MAD) hits per PC:\n"); print(table(unlist(strsplit(meta$out_A_pcs[A1], " ")), rep(meta$group[A1], lengths(strsplit(meta$out_A_pcs[A1], " ")))))
cat("\nSamples nominated by cluster mismatch or by rule B:\n")
print(meta[A2 | B, c("group", "sex", "uniq_map", "chrM_pct", "rin", "km3", "hc3", "mean_within_cor", "out_A_pca", "out_A_mismatch", "out_B_cor", "barcode")], row.names = FALSE, digits = 3)
cat("\nLow-mapping samples: mean within-group correlation vs rest\n")
print(aggregate(mean_within_cor ~ group + low_map, meta, function(x) round(c(n = length(x), mean = mean(x), min = min(x)), 3)))
write.csv(meta, file.path(res, "01_sample_table_with_outlier_flags.csv"), row.names = FALSE)
meta$outlier_class <- ifelse((A1 | A2) & B, "A and B", ifelse(B, "B only", ifelse(A2, "A: cluster mismatch", ifelse(A1, "A: 3 MAD only", "none"))))
ggsave(file.path(fig, "01_pca_outlier_candidates.png"),
  ggplot(meta, aes(PC1, PC2, colour = outlier_class, shape = group)) + geom_point(data = meta[meta$outlier_class == "none", ], size = 0.8, alpha = 0.4) +
    geom_point(data = meta[meta$outlier_class != "none", ], size = 2) + theme_bw(base_size = 11) +
    scale_colour_manual(values = c(none = "grey75", "A: 3 MAD only" = "#E69F00", "A: cluster mismatch" = "#0072B2", "B only" = "#CC79A7", "A and B" = "#D55E00")) +
    labs(title = "Outlier candidates"), width = 7.5, height = 5.5, dpi = 150)
saveRDS(list(pca = pca, ve = ve, hvg = hvg, hc_s = hc_s, hc_g = hc_g, km = km, meta = meta), file.path(res, "01_eda_objects.rds"))
sessionInfo()
