## 02b_direct_subtype_contrast.R : direct LUAD - LUSC contrast and strict subtype-specific DEG lists
suppressPackageStartupMessages({ library(limma) })
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results")
P <- list(contrast = "LUAD - LUSC", trend = TRUE, robust = TRUE, adjust = "BH", fdr = 0.05, lfc_log2 = 1)
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); X <- d$X; meta <- d$meta
design <- model.matrix(~ 0 + group + sex, data = data.frame(group = meta$group, sex = factor(meta$sex))); colnames(design) <- sub("^group", "", colnames(design))
# same model and same three-contrast fit as 02, so the empirical-Bayes prior is estimated once for all contrasts
cm <- makeContrasts(LUAD_vs_GTEx = LUAD - GTEx, LUSC_vs_GTEx = LUSC - GTEx, LUAD_vs_LUSC = LUAD - LUSC, levels = design)
fit <- eBayes(contrasts.fit(lmFit(X, design), cm), trend = P$trend, robust = P$robust)
t <- topTable(fit, coef = "LUAD_vs_LUSC", number = Inf, adjust.method = P$adjust, sort.by = "none"); t$log2FC <- t$logFC / log(2)
deg <- read.csv(file.path(res, "02_DEG_classification.csv")); stopifnot(identical(deg$gene_id, rownames(t)))
old <- readRDS(file.path(res, "02_limma_objects.rds"))$tt   # check the tumor-vs-normal results are unchanged by adding a contrast
cat("max |difference| in tumor-vs-GTEx log2FC vs script 02:", max(abs(topTable(fit, coef = "LUAD_vs_GTEx", number = Inf, sort.by = "none")$logFC / log(2) - old$LUAD_vs_GTEx$log2FC)), "\n")
deg$LUADvsLUSC_log2FC <- t$log2FC; deg$LUADvsLUSC_FDR <- t$adj.P.Val
deg$LUADvsLUSC_DE <- ifelse(t$adj.P.Val < P$fdr & t$log2FC > P$lfc_log2, "LUAD>LUSC", ifelse(t$adj.P.Val < P$fdr & t$log2FC < -P$lfc_log2, "LUSC>LUAD", "ns"))
cat("LUAD vs LUSC: FDR<0.05 only:", sum(t$adj.P.Val < P$fdr), "\n"); print(table(deg$LUADvsLUSC_DE))
# strict: proposal class AND direct difference in the direction that matches the subtype's own change
sgn <- function(x) ifelse(x == "up", 1, ifelse(x == "down", -1, 0))
deg$strict_class <- "not specific"
i <- deg$class == "LUAD-specific" & deg$LUADvsLUSC_DE != "ns" & sign(deg$LUADvsLUSC_log2FC) == sgn(deg$LUAD_DE); deg$strict_class[i] <- paste0("LUAD-specific ", deg$LUAD_DE[i])
i <- deg$class == "LUSC-specific" & deg$LUADvsLUSC_DE != "ns" & sign(-deg$LUADvsLUSC_log2FC) == sgn(deg$LUSC_DE); deg$strict_class[i] <- paste0("LUSC-specific ", deg$LUSC_DE[i])
i <- deg$class == "shared (opposite direction)" & deg$LUADvsLUSC_DE != "ns"; deg$strict_class[i] <- "opposite direction"
cat("\nproposal class x direct contrast\n"); print(table(deg$class, deg$LUADvsLUSC_DE))
cat("\nstrict classes\n"); print(table(deg$strict_class))
cat("shared same-direction DEGs that also differ between subtypes (magnitude differs):", sum(deg$class == "shared (same direction)" & deg$LUADvsLUSC_DE != "ns"), "\n")
for (s in setdiff(unique(deg$strict_class), "not specific")) { x <- deg[deg$strict_class == s, ]; cat("\n", s, "top 15 by |LUAD-LUSC log2FC|:", head(x$gene_name[order(-abs(x$LUADvsLUSC_log2FC))], 15), "\n") }
cat("strict specific genes on chrX/chrY:", sum(deg$strict_class != "not specific" & deg$chr %in% c("chrX", "chrY")), "\n")
write.csv(deg, file.path(res, "02_DEG_classification.csv"), row.names = FALSE)
write.csv(data.frame(gene_id = rownames(t), gene_name = deg$gene_name, log2FC = t$log2FC, AveExpr = t$AveExpr, t = t$t, P.Value = t$P.Value, adj.P.Val = t$adj.P.Val, DE = deg$LUADvsLUSC_DE)[order(t$adj.P.Val), ], file.path(res, "02_limma_LUAD_vs_LUSC.csv"), row.names = FALSE)

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 02b_sessionInfo.txt beside the other results.
sink(file.path(res, "02b_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
