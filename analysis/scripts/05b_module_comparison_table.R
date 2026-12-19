## 05b_module_comparison_table.R : evidence table for calling modules common / subtype-specific (no call made here)
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results")
ov <- read.csv(file.path(res, "03_wgcna_module_overlap.csv")); sig <- read.csv(file.path(res, "05_module_ORA_significant.csv")); sm <- read.csv(file.path(res, "03_wgcna_module_summary.csv"))
pw <- split(sig$pathway, sig$list); mods <- with(sm[sm$module != "grey", ], paste(subtype, module, sep = ":"))
pj <- function(a, b) { A <- pw[[a]]; B <- pw[[b]]; if (is.null(A) || is.null(B)) return(c(0, 0)); c(length(intersect(A, B)), length(intersect(A, B)) / length(union(A, B))) }
tab <- do.call(rbind, lapply(mods, function(m) { s <- sub(":.*", "", m); col <- sub(".*:", "", m); o <- if (s == "LUAD") "LUSC" else "LUAD"
  x <- ov[ov[[paste0(s, "_module")]] == col, ]; x$other <- paste(o, x[[paste0(o, "_module")]], sep = ":")
  g <- x[which.max(x$jaccard), ]; pjs <- t(sapply(x$other, function(b) pj(m, b))); bp <- which.max(pjs[, 2]); r <- sm[sm$subtype == s & sm$module == col, ]
  top <- sig[sig$list == m, ]; top <- top[order(top$FDR), ]
  data.frame(module = m, n_genes = r$n_genes, n_hubs = r$n_hubs, n_strict_LUAD = r$n_strict_LUAD, n_strict_LUSC = r$n_strict_LUSC, n_sig_pathways = length(pw[[m]]),
             best_gene_match = g$other, gene_jaccard = round(g$jaccard, 3), gene_overlap = g$overlap, gene_FDR = signif(g$FDR, 2), n_matches_FDR05_J0.2 = sum(x$FDR < 0.05 & x$jaccard >= 0.2),
             pathways_shared_with_gene_match = pj(m, g$other)[1], pathway_jaccard_with_gene_match = round(pj(m, g$other)[2], 3),
             best_pathway_match = x$other[bp], best_pathway_jaccard = round(pjs[bp, 2], 3),
             top_pathway = if (nrow(top)) sub("^(GOBP|KEGG|REACTOME)_", "", top$pathway[1]) else NA) }))
write.csv(tab, file.path(res, "05_module_comparison_evidence.csv"), row.names = FALSE)
print(tab[, c("module", "n_genes", "n_strict_LUAD", "n_strict_LUSC", "n_sig_pathways", "best_gene_match", "gene_jaccard", "gene_FDR", "pathway_jaccard_with_gene_match", "best_pathway_match", "best_pathway_jaccard")], row.names = FALSE)

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 05b_sessionInfo.txt beside the other results.
sink(file.path(res, "05b_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
