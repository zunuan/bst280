## 03a_wgcna_soft_threshold.R : scale-free fit scan for LUAD and LUSC networks (proposal III.a)
suppressPackageStartupMessages({ library(WGCNA) }); options(stringsAsFactors = FALSE); enableWGCNAThreads(2)
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(powers = 1:20, networkType = "signed", corFnc = "bicor", maxPOutliers = 0.1, r2_cut = 0.80)
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); deg <- read.csv(file.path(res, "02_DEG_classification.csv"))
g <- deg$gene_id[deg$class != "not DE"]
out <- list()
for (s in c("LUAD", "LUSC")) { E <- t(d$X[g, d$meta$group == s])
  gsg <- goodSamplesGenes(E, verbose = 0); cat(s, ":", nrow(E), "samples x", ncol(E), "genes; goodSamplesGenes allOK =", gsg$allOK, "; zero-variance genes:", sum(apply(E, 2, sd) == 0), "; genes with MAD = 0:", sum(apply(E, 2, mad) == 0), "\n")
  sft <- pickSoftThreshold(E, powerVector = P$powers, networkType = P$networkType, corFnc = P$corFnc, corOptions = list(maxPOutliers = P$maxPOutliers), verbose = 0)
  f <- sft$fitIndices; f$signedR2 <- -sign(f$slope) * f$SFT.R.sq; f$subtype <- s; out[[s]] <- f
  print(round(f[, c("Power", "signedR2", "slope", "mean.k.", "median.k.", "max.k.")], 3))
  cat(s, "lowest power with signed R^2 >=", P$r2_cut, ":", f$Power[which(f$signedR2 >= P$r2_cut)[1]], "| WGCNA powerEstimate (0.85):", sft$powerEstimate, "\n\n") }
f <- do.call(rbind, out); write.csv(f, file.path(res, "03_wgcna_soft_threshold.csv"), row.names = FALSE)
png(file.path(fig, "03_wgcna_soft_threshold.png"), width = 1500, height = 700, res = 150); par(mfrow = c(1, 2))
plot(f$Power, f$signedR2, type = "n", xlab = "Soft-threshold power", ylab = "Scale-free fit, signed R^2", main = "Scale independence"); abline(h = P$r2_cut, lty = 2)
for (s in names(out)) text(out[[s]]$Power, out[[s]]$signedR2, out[[s]]$Power, col = c(LUAD = "#EE6677", LUSC = "#228833")[s])
plot(f$Power, f$mean.k., type = "n", log = "y", xlab = "Soft-threshold power", ylab = "Mean connectivity", main = "Mean connectivity")
for (s in names(out)) text(out[[s]]$Power, out[[s]]$mean.k., out[[s]]$Power, col = c(LUAD = "#EE6677", LUSC = "#228833")[s]); legend("topright", names(out), text.col = c("#EE6677", "#228833"), bty = "n")
dev.off()

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 03a_sessionInfo.txt beside the other results.
sink(file.path(res, "03a_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
