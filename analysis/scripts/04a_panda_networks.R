## 04a_panda_networks.R : PANDA regulatory networks for GTEx lung, LUAD and LUSC (proposal III.b)
suppressPackageStartupMessages({ library(netZooR); library(data.table) })
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results"); net_in <- file.path(base, "data/network_inputs")
P <- list(alpha = 0.1, hamming = 0.001, cor.method = "pearson", zScale = TRUE, mode = "intersection", output = "regulatory")
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); X <- d$X; rownames(X) <- d$genes$ensembl   # motif prior uses unversioned Ensembl IDs
motif <- as.data.frame(fread(file.path(net_in, "motif_997TFs_ensembl.txt"), header = FALSE)); ppi <- as.data.frame(fread(file.path(net_in, "ppi_997TFs.txt"), header = FALSE))
tfs <- intersect(unique(motif$V1), d$genes$gene_name)                 # TFs that pass the expression filter
motif <- motif[motif$V1 %in% tfs & motif$V2 %in% rownames(X), ]; ppi <- ppi[ppi$V1 %in% tfs & ppi$V2 %in% tfs, ]
genes <- intersect(rownames(X), unique(motif$V2)); X <- X[genes, ]
cat("TFs:", length(unique(motif$V1)), " genes:", length(genes), " motif edges:", nrow(motif), " PPI edges:", nrow(ppi), "\n")
groups <- commandArgs(TRUE); if (!length(groups)) groups <- c("GTEx", "LUAD", "LUSC")   # optional: name the group(s) to run
stopifnot(groups %in% c("GTEx", "LUAD", "LUSC"))
for (s in groups) { f <- file.path(res, paste0("04_panda_", s, "_regnet.rds")); if (file.exists(f)) next
  t0 <- Sys.time(); E <- as.data.frame(X[, d$meta$group == s]); cat("\n==", s, ":", ncol(E), "samples; started", format(t0), "\n")
  p <- panda(motif, expr = E, ppi = ppi, alpha = P$alpha, hamming = P$hamming, cor.method = P$cor.method, zScale = P$zScale, mode = P$mode, output = P$output, progress = TRUE)
  R <- p@regNet; cat(s, "regNet dim:", dim(R), " range:", round(range(R), 2), " elapsed min:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
  saveRDS(R, f, compress = FALSE) }

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 04a_sessionInfo.txt beside the other results.
sink(file.path(res, "04a_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
