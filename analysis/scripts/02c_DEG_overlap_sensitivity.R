# DEG overlap and sensitivity analysis: LUAD vs LUSC
# Uses the existing limma results; does not refit the models.
# Run from the repository root, analysis/, analysis/scripts/, or a folder
# containing the two limma CSVs. No additional R packages are required.

input_files <- c("02_limma_LUAD_vs_GTEx.csv",
                 "02_limma_LUSC_vs_GTEx.csv")
candidates <- c("analysis/results", "results", "../results", ".")
found <- vapply(candidates, function(d) {
  all(file.exists(file.path(d, input_files)))
}, logical(1))
if (!any(found)) {
  stop("Cannot find both limma CSVs. Set the working directory to the bst280 repository or the folder containing the CSV files.")
}
result_dir <- normalizePath(candidates[which(found)[1]])
fig_dir <- result_dir
if (basename(result_dir) == "results" &&
    dir.exists(file.path(result_dir, "..", "figures"))) {
  fig_dir <- normalizePath(file.path(result_dir, "..", "figures"))
}

a <- read.csv(file.path(result_dir, input_files[1]))
b <- read.csv(file.path(result_dir, input_files[2]))
stopifnot(!anyDuplicated(a$gene_id), !anyDuplicated(b$gene_id),
          setequal(a$gene_id, b$gene_id))

# Keep BH FDR fixed at 0.05; vary the absolute log2 fold-change cutoff.
get_de <- function(d, t) {
  d$gene_id[which(d$adj.P.Val < 0.05 & abs(d$log2FC) > t)]
}

cutoffs <- c(0.5, 1, 1.5, 2)
res <- do.call(rbind, lapply(cutoffs, function(t) {
  x <- get_de(a, t)
  y <- get_de(b, t)
  z <- intersect(x, y)
  n_union <- length(union(x, y))

  # Match by gene ID. A positive product means the same direction.
  same <- sum(a$log2FC[match(z, a$gene_id)] *
              b$log2FC[match(z, b$gene_id)] > 0)

  data.frame(abs_log2FC_cutoff = t,
             LUAD = length(x), LUSC = length(y),
             shared = length(z), union = n_union,
             jaccard = if (n_union > 0) length(z) / n_union else NA_real_,
             same_direction = same,
             same_direction_fraction = if (length(z) > 0) same / length(z) else NA_real_)
}))

print(res)
write.csv(res, file.path(result_dir, "sensitivity_results_R.csv"),
          row.names = FALSE)

# Figure 1: original Venn diagram (schematic, not area-scaled).
x <- get_de(a, 1)
y <- get_de(b, 1)
png(file.path(fig_dir, "DEG_overlap_R.png"),
    width = 1200, height = 800, res = 150)
par(mar = c(2, 1, 4, 1))
plot.new()
plot.window(xlim = c(-2, 2), ylim = c(-1.3, 1.3), asp = 1)
symbols(c(-0.55, 0.55), c(0, 0), circles = c(1, 1),
        inches = FALSE, add = TRUE,
        bg = adjustcolor(c("#C65A80", "#4A9C78"), alpha.f = 0.5),
        fg = NA)
text(c(-1.05, 0, 1.05), 0,
     format(c(length(setdiff(x, y)), length(intersect(x, y)),
              length(setdiff(y, x))), big.mark = ",", trim = TRUE),
     cex = 1.4)
text(c(-0.85, 0.85), 1.12, c("LUAD", "LUSC"))
title("DEG overlap at |log2FC| > 1")
mtext("BH FDR < 0.05", side = 1, line = 0)
dev.off()

# Figure 2: Jaccard similarity, on its own.
# The denominator is the union of the two DEG lists.
png(file.path(fig_dir, "DEG_jaccard_overlap_R.png"),
    width = 1300, height = 850, res = 150)
par(mar = c(5, 5.5, 4, 2), las = 1)
plot(cutoffs, 100 * res$jaccard, type = "b",
     pch = 19, lwd = 2.5, col = "#365E83",
     xlim = c(0.35, 2.15), ylim = c(0, 100),
     xaxt = "n", yaxs = "i",
     xlab = "Absolute log2 fold-change cutoff",
     ylab = "Jaccard overlap (%)",
     main = "DEG overlap across fold-change cutoffs")
axis(1, at = cutoffs, labels = format(cutoffs, nsmall = 1))
text(cutoffs, 100 * res$jaccard,
     labels = sprintf("%.1f%%", 100 * res$jaccard),
     pos = 3, cex = 0.9)
mtext("BH FDR < 0.05", side = 3, line = 0.2, cex = 0.8)
dev.off()

# Figure 3: directional agreement, on its own.
# The denominator is only the shared DEGs at the specified cutoff.
png(file.path(fig_dir, "DEG_direction_agreement_R.png"),
    width = 1300, height = 850, res = 150)
par(mar = c(5, 5.5, 4, 2), las = 1)
plot(cutoffs, 100 * res$same_direction_fraction, type = "b",
     pch = 15, lwd = 2.5, col = "#4A9C78",
     xlim = c(0.35, 2.15), ylim = c(0, 100),
     xaxt = "n", yaxs = "i",
     xlab = "Absolute log2 fold-change cutoff",
     ylab = "Directional agreement (%)",
     main = "Directional agreement among shared DEGs")
axis(1, at = cutoffs, labels = format(cutoffs, nsmall = 1))
text(cutoffs, 100 * res$same_direction_fraction,
     labels = paste0(sprintf("%.1f%%", 100 * res$same_direction_fraction),
                     "\n(n = ", format(res$shared, big.mark = ",", trim = TRUE), ")"),
     pos = 1, offset = 0.65, cex = 0.85)
mtext("BH FDR < 0.05; n = number of shared DEGs", side = 3,
      line = 0.2, cex = 0.8)
dev.off()

# Interpretation: The overlap changes with the fold-change cutoff.
# Directional agreement is consistently high among the genes shared
# at each cutoff, but the set of shared genes itself changes.
# These descriptive comparisons do not establish subtype specificity
# or remove possible TCGA/GTEx study-source confounding.

cat("\nFigures saved in:", fig_dir, "\n")
cat("Sensitivity results saved in:", result_dir, "\n")
