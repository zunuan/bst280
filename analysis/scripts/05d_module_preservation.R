## 05d_module_preservation.R : do a module's genes stay co-expressed in the other subtype? (evidence for III.c module calls; no call made here)
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results")
P <- list(n_perm = 200, seed = 280, cor.method = "pearson")
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); de <- read.csv(file.path(res, "02_DEG_classification.csv"))
gm <- list(LUAD = read.csv(file.path(res, "03_wgcna_LUAD_gene_modules.csv")), LUSC = read.csv(file.path(res, "03_wgcna_LUSC_gene_modules.csv")))
stopifnot(identical(gm$LUAD$gene_id, gm$LUSC$gene_id)); ids <- gm$LUAD$gene_id
Z <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) scale(t(d$X[ids, d$meta$group == s])))   # samples x genes, z-scored within subtype
mcor <- function(z, g) { r <- crossprod(z[, g]) / (nrow(z) - 1); r[upper.tri(r)] }               # pairwise Pearson correlations
dens <- function(z, g) { k <- length(g); s <- rowSums(z[, g]); (sum(s^2) / (nrow(z) - 1) - k) / (k * (k - 1)) }  # mean pairwise r without the matrix
set.seed(P$seed)
tab <- do.call(rbind, lapply(names(gm), function(s) { o <- setdiff(names(gm), s); do.call(rbind, lapply(setdiff(unique(gm[[s]]$module), "grey"), function(m) {
  g <- ids[gm[[s]]$module == m]; a <- mcor(Z[[s]], g); b <- mcor(Z[[o]], g); rnd <- replicate(P$n_perm, dens(Z[[o]], sample(ids, length(g))))
  pc <- svd(Z[[o]][, g], nu = 1, nv = 0)$u[, 1]; if (cor(pc, rowMeans(Z[[o]][, g])) < 0) pc <- -pc; kme <- cor(Z[[o]][, g], pc)[, 1]
  fc <- de$LUADvsLUSC_log2FC[match(g, de$gene_id)]
  data.frame(module = paste(s, m, sep = ":"), n_genes = length(g), mean_r_own = mean(a), mean_r_other = mean(b), density_retained = mean(b) / mean(a), z_density_other = (mean(b) - mean(rnd)) / sd(rnd),
             cor_of_cor = cor(a, b), cor_kME = cor(gm[[s]]$kME[gm[[s]]$module == m], kme), median_log2FC_LUAD_vs_LUSC = median(fc)) })) }))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 3); write.csv(tab, file.path(res, "05_module_preservation.csv"), row.names = FALSE); print(tab, row.names = FALSE)
## chromosome concentration of the strongest candidate modules
chr <- setNames(de$chr, de$gene_id); for (m in c("red", "purple", "magenta", "pink")) { t <- sort(table(chr[ids[gm$LUSC$module == m]]), decreasing = TRUE); cat("LUSC", m, ":", paste(names(t)[1:3], t[1:3], collapse = ", "), "\n") }

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 05d_sessionInfo.txt beside the other results.
sink(file.path(res, "05d_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
