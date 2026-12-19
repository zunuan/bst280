## 05a_enrichment_modules_DE.R : gene sets, module over-representation (III.c) and DE GSEA (II.c, deferred)
suppressPackageStartupMessages({ library(msigdbr); library(clusterProfiler); library(fgsea) })
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results")
P <- list(collections = list(GOBP = c("C5", "GO:BP"), KEGG = c("C2", "CP:KEGG_LEGACY"), REACTOME = c("C2", "CP:REACTOME")),
          minSize = 15, maxSize = 500, fdr = 0.05, adjust = "BH", eps = 0, seed = 280)
## ---- gene sets: download once, keep a local copy ----
gsf <- file.path(res, "05_msigdb_gene_sets.rds")
if (!file.exists(gsf)) { gs <- lapply(P$collections, function(cc) { m <- msigdbr(species = "Homo sapiens", collection = cc[1], subcollection = cc[2])
    unique(data.frame(gs_name = m$gs_name, ensembl = m$ensembl_gene, db_version = m$db_version)) }); saveRDS(gs, gsf) }
gs <- readRDS(gsf); for (n in names(gs)) cat(n, ": sets", length(unique(gs[[n]]$gs_name)), " genes", length(unique(gs[[n]]$ensembl)), " MSigDB", unique(gs[[n]]$db_version), "\n")
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); ens <- setNames(d$genes$ensembl, d$genes$gene_id); sym <- setNames(d$genes$gene_name, d$genes$ensembl)

## ---- over-representation helper (hypergeometric via clusterProfiler::enricher), FDR within collection and list ----
ora <- function(genes, universe, label) do.call(rbind, lapply(names(gs), function(n) {
  e <- enricher(genes, universe = universe, TERM2GENE = gs[[n]][, 1:2], minGSSize = P$minSize, maxGSSize = P$maxSize, pAdjustMethod = P$adjust, pvalueCutoff = 1, qvalueCutoff = 1)
  if (is.null(e) || nrow(e@result) == 0) return(NULL); r <- e@result
  data.frame(list = label, collection = n, pathway = r$ID, GeneRatio = r$GeneRatio, BgRatio = r$BgRatio, overlap = r$Count, p = r$pvalue, FDR = r$p.adjust,
             genes = sapply(strsplit(r$geneID, "/"), function(x) paste(sym[x], collapse = " "))) }))
saveRDS(list(ora = ora, gs = gs, P = P, sym = sym), file.path(res, "05_enrichment_helpers.rds"))

## ---- modules: background = the 5,622 DEGs that entered WGCNA ----
mods <- list(LUAD = read.csv(file.path(res, "03_wgcna_LUAD_gene_modules.csv")), LUSC = read.csv(file.path(res, "03_wgcna_LUSC_gene_modules.csv")))
uni <- unname(ens[mods$LUAD$gene_id]); cat("\nmodule background:", length(uni), "genes; annotated in GOBP/KEGG/REACTOME:", sapply(gs, function(x) sum(uni %in% x$ensembl)), "\n")
mo <- do.call(rbind, lapply(names(mods), function(s) do.call(rbind, lapply(setdiff(unique(mods[[s]]$module), "grey"), function(m)
  ora(unname(ens[mods[[s]]$gene_id[mods[[s]]$module == m]]), uni, paste(s, m, sep = ":"))))))
write.csv(mo, file.path(res, "05_module_ORA_all.csv"), row.names = FALSE)
sig <- mo[mo$FDR < P$fdr, ]; write.csv(sig, file.path(res, "05_module_ORA_significant.csv"), row.names = FALSE)
cat("\nSignificant pathways (FDR < 0.05) per module and collection\n"); print(table(factor(sig$list, unique(mo$list)), sig$collection))
cat("\nTop 4 pathways per module (by FDR, any collection)\n")
for (l in unique(mo$list)) { x <- sig[sig$list == l, ]; x <- x[order(x$FDR), ]; n <- sum(mods[[sub(":.*", "", l)]]$module == sub(".*:", "", l))
  cat(sprintf("%-18s n=%4d | %s\n", l, n, if (nrow(x)) paste(sprintf("%s (%s, %.1e)", substr(sub("^(GOBP|KEGG|REACTOME)_", "", head(x$pathway, 4)), 1, 48), head(x$GeneRatio, 4), head(x$FDR, 4)), collapse = "; ") else "none")) }

## ---- DE GSEA: limma moderated t, tumor vs GTEx ----
tt <- readRDS(file.path(res, "02_limma_objects.rds"))$tt
gse <- do.call(rbind, lapply(names(tt), function(cn) { st <- setNames(tt[[cn]]$t, ens[rownames(tt[[cn]])]); st <- sort(st, decreasing = TRUE)
  do.call(rbind, lapply(names(gs), function(n) { set.seed(P$seed); pw <- split(gs[[n]]$ensembl, gs[[n]]$gs_name)
    f <- fgseaMultilevel(pw, st, minSize = P$minSize, maxSize = P$maxSize, eps = P$eps, nproc = 1)
    data.frame(ranking = paste0("DE_", cn), collection = n, pathway = f$pathway, size = f$size, ES = f$ES, NES = f$NES, p = f$pval, FDR = f$padj,
               leadingEdge = sapply(f$leadingEdge, function(x) paste(sym[head(x, 30)], collapse = " "))) })) }))
write.csv(gse, file.path(res, "05_GSEA_DE.csv"), row.names = FALSE)
cat("\nDE GSEA: sets tested and significant (FDR < 0.05), by direction\n")
print(with(gse, table(ranking, collection))); print(with(gse[gse$FDR < P$fdr, ], table(ranking, collection, direction = ifelse(NES > 0, "up in tumor", "down in tumor"))))
for (r in unique(gse$ranking)) for (dirn in c(1, -1)) { x <- gse[gse$ranking == r & gse$FDR < P$fdr & sign(gse$NES) == dirn, ]; x <- x[order(-abs(x$NES)), ]
  cat("\n", r, if (dirn > 0) "UP" else "DOWN", ":", paste(sprintf("%s (%.2f)", substr(head(x$pathway, 8), 1, 55), head(x$NES, 8)), collapse = "; "), "\n") }
a <- gse[gse$ranking == "DE_LUAD_vs_GTEx", ]; b <- gse[gse$ranking == "DE_LUSC_vs_GTEx", ]; k <- merge(a, b, by = c("collection", "pathway"))
cat("\nNES correlation LUAD vs LUSC across", nrow(k), "sets:", round(cor(k$NES.x, k$NES.y), 3), "\n")
cat("sets significant in both, same direction:", sum(k$FDR.x < .05 & k$FDR.y < .05 & sign(k$NES.x) == sign(k$NES.y)), " opposite:", sum(k$FDR.x < .05 & k$FDR.y < .05 & sign(k$NES.x) != sign(k$NES.y)),
    " LUAD only:", sum(k$FDR.x < .05 & k$FDR.y >= .05), " LUSC only:", sum(k$FDR.x >= .05 & k$FDR.y < .05), "\n")

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 05a_sessionInfo.txt beside the other results.
sink(file.path(res, "05a_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
