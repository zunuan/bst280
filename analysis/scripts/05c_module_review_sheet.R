## 05c_module_review_sheet.R : side-by-side material for the manual review of modules (no thresholds applied)
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results")
ev <- read.csv(file.path(res, "05_module_comparison_evidence.csv")); sig <- read.csv(file.path(res, "05_module_ORA_significant.csv"))
gm <- list(LUAD = read.csv(file.path(res, "03_wgcna_LUAD_gene_modules.csv")), LUSC = read.csv(file.path(res, "03_wgcna_LUSC_gene_modules.csv")))
get <- function(m) { s <- sub(":.*", "", m); x <- gm[[s]][gm[[s]]$module == sub(".*:", "", m), ]; x[order(-x$kME), ] }
clean <- function(p) sub("^(GOBP|KEGG|REACTOME)_", "", p)
topp <- function(m, n = 6) sapply(c("GOBP", "KEGG", "REACTOME"), function(cc) { x <- sig[sig$list == m & sig$collection == cc, ]; x <- x[order(x$FDR), ]
  if (nrow(x)) paste(sprintf("%s (%s, FDR %.0e)", clean(head(x$pathway, n)), head(x$GeneRatio, n), head(x$FDR, n)), collapse = "; ") else "none" })
out <- c("# WGCNA module review sheet", "", "Material for the manual comparison of LUAD and LUSC modules. Jaccard and hypergeometric values are supplementary, not thresholds.", "")
for (i in seq_len(nrow(ev))) { m <- ev$module[i]; b <- ev$best_gene_match[i]; A <- get(m); B <- get(b)
  shared <- intersect(A$gene_id, B$gene_id); hubA <- A$gene_name[A$hub]; hubB <- B$gene_name[B$hub]
  pA <- sig[sig$list == m, ]; pB <- sig[sig$list == b, ]; sp <- intersect(pA$pathway, pB$pathway); sp <- sp[order(pA$FDR[match(sp, pA$pathway)])]
  onlyA <- pA[!pA$pathway %in% pB$pathway, ]; onlyA <- onlyA[order(onlyA$FDR), ]
  tp <- topp(m)
  out <- c(out, sprintf("## %s (%d genes, %d hubs)", m, ev$n_genes[i], ev$n_hubs[i]), "",
    sprintf("- Top genes by kME: %s", paste(sprintf("%s (%.2f)", head(A$gene_name, 15), head(A$kME, 15)), collapse = ", ")),
    sprintf("- DEG content: %d shared same-direction, %d strict LUAD-specific, %d strict LUSC-specific", sum(A$class == "shared (same direction)"), ev$n_strict_LUAD[i], ev$n_strict_LUSC[i]),
    sprintf("- Strict subtype-specific genes in module: %s", paste(head(A$gene_name[A$strict_class != "not specific"], 25), collapse = ", ")),
    sprintf("- GOBP: %s", tp["GOBP"]), sprintf("- KEGG: %s", tp["KEGG"]), sprintf("- Reactome: %s", tp["REACTOME"]),
    sprintf("- Closest module in the other subtype by genes: %s (%d shared genes; supplementary: Jaccard %.3f, hypergeometric FDR %.1e)", b, length(shared), ev$gene_jaccard[i], ev$gene_FDR[i]),
    sprintf("- Hubs of this module that are also hubs there: %d of %d: %s", length(intersect(hubA, hubB)), length(hubA), paste(head(intersect(hubA, hubB), 15), collapse = ", ")),
    sprintf("- Pathways significant in both: %d of %d here and %d there (supplementary pathway Jaccard %.3f): %s", length(sp), nrow(pA), nrow(pB), ev$pathway_jaccard_with_gene_match[i], paste(clean(head(sp, 8)), collapse = "; ")),
    sprintf("- Pathways significant here only: %s", paste(clean(head(onlyA$pathway, 8)), collapse = "; ")),
    sprintf("- Where this module's genes sit in the other subtype: %s", { o <- if (sub(":.*", "", m) == "LUAD") "LUSC" else "LUAD"; t <- sort(table(gm[[o]]$module[match(A$gene_id, gm[[o]]$gene_id)]), decreasing = TRUE); paste(sprintf("%s %d", names(t), t), collapse = ", ") }), "") }
writeLines(out, file.path(res, "05_module_review_sheet.md")); cat(length(out), "lines written\n")

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 05c_sessionInfo.txt beside the other results.
sink(file.path(res, "05c_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
