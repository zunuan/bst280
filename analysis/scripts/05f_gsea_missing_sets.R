## 05f_gsea_missing_sets.R : retest the gene sets that fgsea left without a p-value (sensitivity analysis for 05a and 05e)
## In 05_GSEA_DE.csv (112 LUAD, 13 LUSC sets) and 05_PANDA_targeting_GSEA.csv (398 LUAD, 304 LUSC sets) fgseaMultilevel returned NA
## because the gene-level statistics are unbalanced. fgsea's own advice is to raise nPermSimple. Here only those sets are rerun with a
## larger nPermSimple; everything else is unchanged. BH FDR is then recomputed within each ranking and collection over all sets.
## The original result files are not modified.
suppressPackageStartupMessages(library(fgsea))
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results")
P <- list(minSize = 15, maxSize = 500, eps = 0, seed = 280, nPermSimple = c(1e4, 1e5))
gs <- readRDS(file.path(res, "05_msigdb_gene_sets.rds"))

## ---- rankings, as in 05a (limma t) and 05e (in-degree change) ----
rank_DE <- function(s) { tt <- read.csv(file.path(res, paste0("02_limma_", s, "_vs_GTEx.csv"))); sort(setNames(tt$t, sub("\\..*", "", tt$gene_id)), decreasing = TRUE) }
ind <- read.csv(file.path(res, "05_PANDA_indegree.csv"))
rank_PANDA <- function(s) sort(setNames(ind[[paste0("diff_", s, "_vs_GTEx")]], ind$ensembl), decreasing = TRUE)
de <- read.csv(file.path(res, "05_GSEA_DE.csv")); de$method <- "DE"; de$contrast <- sub("^DE_", "", de$ranking)
pa <- read.csv(file.path(res, "05_PANDA_targeting_GSEA.csv")); pa$method <- "PANDA"
keep <- c("method", "contrast", "collection", "pathway", "size", "NES", "p")
all <- rbind(de[keep], pa[keep])

## ---- rerun the missing sets with a larger nPermSimple (second value only for sets still missing) ----
redo <- unique(all[is.na(all$p), c("method", "contrast", "collection")])
new <- do.call(rbind, lapply(seq_len(nrow(redo)), function(i) { r <- redo[i, ]; s <- sub("_vs_GTEx", "", r$contrast)
  st <- if (r$method == "DE") rank_DE(s) else rank_PANDA(s)
  todo <- all$pathway[all$method == r$method & all$contrast == r$contrast & all$collection == r$collection & is.na(all$p)]
  pw <- split(gs[[r$collection]]$ensembl, gs[[r$collection]]$gs_name)[todo]; out <- NULL
  for (np in P$nPermSimple) { if (!length(pw)) break; set.seed(P$seed)
    f <- suppressWarnings(fgseaMultilevel(pw, st, minSize = P$minSize, maxSize = P$maxSize, eps = P$eps, nPermSimple = np, nproc = 1))
    ok <- !is.na(f$pval); out <- rbind(out, data.frame(r, pathway = f$pathway[ok], size_new = f$size[ok], NES_new = f$NES[ok], p_new = f$pval[ok], nPermSimple = np))
    pw <- pw[f$pathway[!ok]] }
  if (length(pw)) out <- rbind(out, data.frame(r, pathway = names(pw), size_new = NA, NES_new = NA, p_new = NA, nPermSimple = NA))
  cat(r$method, r$contrast, r$collection, ": missing", length(todo), " still missing", length(pw), "\n"); out }))

## ---- merge back and recompute BH within ranking x collection ----
m <- merge(all, new, by = c("method", "contrast", "collection", "pathway"), all.x = TRUE)
m$rerun <- is.na(m$p)
m$NES_final <- ifelse(m$rerun, m$NES_new, m$NES); m$p_final <- ifelse(m$rerun, m$p_new, m$p)
m$FDR_final <- ave(m$p_final, m$method, m$contrast, m$collection, FUN = function(x) p.adjust(x, "BH"))
m <- m[order(m$method, m$contrast, m$collection, m$pathway), c("method", "contrast", "collection", "pathway", "size", "NES", "p", "rerun", "nPermSimple", "NES_final", "p_final", "FDR_final")]
write.csv(m, file.path(res, "05_GSEA_missing_sets_rerun.csv"), row.names = FALSE)

cat("\nsets rerun / recovered / still missing:\n")
print(do.call(rbind, lapply(split(m, list(m$method, m$contrast), drop = TRUE), function(x)
  c(rerun = sum(x$rerun), recovered = sum(x$rerun & !is.na(x$p_final)), still_missing = sum(is.na(x$p_final)),
    recovered_FDR05 = sum(x$rerun & x$FDR_final < 0.05, na.rm = TRUE), recovered_FDR05_up = sum(x$rerun & x$FDR_final < 0.05 & x$NES_final > 0, na.rm = TRUE)))))
cat("fgsea", as.character(packageVersion("fgsea")), "\n")
