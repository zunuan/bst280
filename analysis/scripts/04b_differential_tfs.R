## 04b_differential_tfs.R : differential TF targeting on the subtype-specific ("unique") WGCNA modules (proposal III.b, III.d)
## Every choice below was confirmed by the team on 2026-12-12 (PROCEDURES.md section 17).
##  - Unique modules: calls in 05_module_calls_proposed.csv (team_decision where filled, else proposed_call) containing "specific".
##  - Score: for TF t and module genes G, mean over G of (tumor edge weight - GTEx edge weight); all 802 TFs ranked per module.
##  - Comparisons: LUAD vs GTEx, LUSC vs GTEx (each tumor PANDA network minus the GTEx network).
##  - Null: the same mean over 1,000 random same-size gene sets from the 5,622 WGCNA (DE) genes scored by PANDA;
##    z = (observed - null mean) / null sd; p = two-sided normal p from z; BH across the 802 TFs within module x comparison.
##    The empirical p (1,000 sets) is reported beside it.
##  - Top TFs: 20 gained + 20 lost per module x comparison, FDR < 0.05 flagged.
##  - Extra steps on the top TFs: targets = top / bottom 5% of the TF's edge change over all 16,195 genes;
##    targets onto all 24 WGCNA modules (hypergeometric, universe = the 5,622 DE genes scored by PANDA);
##    targets vs DEGs (Fisher, two-sided, universe = the 16,195 PANDA genes); TF DE status from the limma tables.
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(patchwork) })
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(n_null = 1000, seed = 280, top_n = 20, target_q = 0.05, fdr = 0.05,
          comparisons = c(LUAD = "LUAD vs GTEx", LUSC = "LUSC vs GTEx"),
          candidates = c("SOX2", "FOXE1", "HNF1B", "TCF21", "PKNOX2"))
t_start <- Sys.time(); cat("04b started", format(t_start), "\n"); print(P)

## ---- 1. inputs ---------------------------------------------------------------------------------------------------------
W <- lapply(c(GTEx = "GTEx", LUAD = "LUAD", LUSC = "LUSC"), function(s) readRDS(file.path(res, sprintf("04_panda_%s_regnet.rds", s))))
stopifnot(identical(dimnames(W$GTEx), dimnames(W$LUAD)), identical(dimnames(W$GTEx), dimnames(W$LUSC)))
tfs <- rownames(W$GTEx); genes <- colnames(W$GTEx)                                        # TF symbols x unversioned Ensembl IDs
D <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) W[[s]] - W$GTEx)                  # edge-weight change, tumor minus GTEx
cat("PANDA networks:", length(tfs), "TFs x", length(genes), "genes\n")

deg <- read.csv(file.path(res, "02_DEG_classification.csv")); deg$ens <- sub("\\.\\d+$", "", deg$gene_id)
stopifnot(!anyDuplicated(deg$ens), all(genes %in% deg$ens))
gm <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) { x <- read.csv(file.path(res, sprintf("03_wgcna_%s_gene_modules.csv", s))); x$ens <- sub("\\.\\d+$", "", x$gene_id); x })
stopifnot(identical(gm$LUAD$ens, gm$LUSC$ens))
calls <- read.csv(file.path(res, "05_module_calls_proposed.csv"))
calls$call <- ifelse(is.na(calls$team_decision) | calls$team_decision == "", calls$proposed_call, calls$team_decision)
uniq <- calls$module[grepl("specific", calls$call)]
theme_of <- setNames(calls$theme, calls$module)
cat("Unique modules:", paste0(uniq, " (", calls$call[match(uniq, calls$module)], ")", collapse = ", "), "\n")

U <- intersect(gm$LUAD$ens, genes)                                                         # universe for the null and module overlaps
mod_genes <- function(m) { s <- sub(":.*", "", m); k <- sub(".*:", "", m); intersect(gm[[s]]$ens[gm[[s]]$module == k], genes) }
all_mods <- unlist(lapply(names(gm), function(s) paste(s, setdiff(sort(unique(gm[[s]]$module)), "grey"), sep = ":")))
cat("Universe (WGCNA DE genes scored by PANDA):", length(U), "of", nrow(gm$LUAD), "\n")

## TF membership in the WGCNA networks (a TF is a gene of a module only if it was one of the 5,622 DE genes)
memb <- function(s) { x <- gm[[s]][match(tfs, gm[[s]]$gene_name), c("module", "kME", "hub")]; names(x) <- paste0(s, "_", names(x)); x }
tf_info <- data.frame(tf = tfs, memb("LUAD"), memb("LUSC"), row.names = NULL)
tf_info$unique_module <- sapply(seq_along(tfs), function(i) { m <- c(paste0("LUAD:", tf_info$LUAD_module[i]), paste0("LUSC:", tf_info$LUSC_module[i])); paste(m[m %in% uniq], collapse = "; ") })
tf_info$candidate <- tf_info$tf %in% P$candidates
stopifnot(all(P$candidates %in% tfs))

## ---- 2. module-restricted targeting change, ranking and gene-set null ---------------------------------------------------
set.seed(P$seed)
DU <- lapply(D, function(x) x[, U])                                                        # 802 x |U|, reused for every module
tab <- list()
for (m in uniq) {
  g <- mod_genes(m); n <- length(g)
  idx <- replicate(P$n_null, sample(length(U), n))                                         # the same random sets for both comparisons
  M <- matrix(0, length(U), P$n_null); M[cbind(as.vector(idx), rep(seq_len(P$n_null), each = n))] <- 1 / n
  for (s in names(D)) {
    obs <- rowMeans(D[[s]][, g, drop = FALSE]); nul <- DU[[s]] %*% M                        # observed and 802 x 1,000 null means
    mu <- rowMeans(nul); sdv <- sqrt(rowSums((nul - mu)^2) / (P$n_null - 1)); z <- (obs - mu) / sdv
    p <- 2 * pnorm(-abs(z)); p_emp <- (1 + rowSums(abs(nul - mu) >= abs(obs - mu))) / (P$n_null + 1)
    sk <- rowMeans(((nul - mu) / sdv)^3)                                                    # null skewness, a check on the normal p
    tab[[paste(m, s)]] <- data.frame(module = m, theme = theme_of[[m]], n_genes = n, comparison = P$comparisons[[s]], tf = tfs,
      mean_GTEx = rowMeans(W$GTEx[, g, drop = FALSE]), mean_tumor = rowMeans(W[[s]][, g, drop = FALSE]), delta = obs,
      delta_all_genes = rowMeans(D[[s]]), delta_DE_universe = rowMeans(DU[[s]]),
      rank_gained = rank(-obs, ties.method = "first"), rank_lost = rank(obs, ties.method = "first"),
      rank_z_gained = rank(-z, ties.method = "first"), rank_z_lost = rank(z, ties.method = "first"),   # alternative ranking, reported only
      null_mean = mu, null_sd = sdv, null_skew = sk, z = z, p = p, FDR = p.adjust(p, "BH"), p_emp = p_emp, FDR_emp = p.adjust(p_emp, "BH"),
      row.names = NULL)
  }
}
tab <- do.call(rbind, tab); rownames(tab) <- NULL
tab$top20 <- ifelse(tab$rank_gained <= P$top_n, "gained", ifelse(tab$rank_lost <= P$top_n, "lost", ""))
tab$sig <- tab$FDR < P$fdr
tab <- cbind(tab, tf_info[match(tab$tf, tf_info$tf), -1])
tab$member_of_this_module <- mapply(function(u, m) m %in% strsplit(u, "; ")[[1]], tab$unique_module, tab$module)
num <- sapply(tab, is.numeric); out <- tab; out[num] <- lapply(out[num], function(x) signif(x, 4))
write.csv(out, file.path(res, "04b_tf_module_targeting.csv"), row.names = FALSE)

cat("\n== Gene-set null checks\n")
cat("median |null skewness|:", round(median(abs(tab$null_skew)), 3), "; 99th percentile:", round(quantile(abs(tab$null_skew), 0.99), 3), "\n")
cat("Spearman rho, -log10 p (normal) vs -log10 p (empirical):", round(cor(-log10(tab$p), -log10(tab$p_emp), method = "spearman"), 3), "\n")
cat("TFs at FDR < 0.05 (normal p) that also have empirical p <= 0.01:", sum(tab$sig & tab$p_emp <= 0.01), "of", sum(tab$sig), "\n")

cat("\n== Per module x comparison: genes, TFs at FDR < 0.05 (gained / lost), top-20 TFs at FDR < 0.05\n")
smry <- do.call(rbind, lapply(split(tab, list(tab$module, tab$comparison), drop = TRUE), function(x) data.frame(
  module = x$module[1], comparison = x$comparison[1], n_genes = x$n_genes[1],
  sig_gained = sum(x$sig & x$delta > 0), sig_lost = sum(x$sig & x$delta < 0),
  top20_sig = sum(x$top20 != "" & x$sig), median_delta = median(x$delta), sd_delta = sd(x$delta))))
smry <- smry[order(smry$module, smry$comparison), ]; rownames(smry) <- NULL
smry[sapply(smry, is.numeric)] <- lapply(smry[sapply(smry, is.numeric)], function(x) signif(x, 3)); print(smry, row.names = FALSE)
agree <- sapply(uniq, function(m) cor(tab$delta[tab$module == m & tab$comparison == P$comparisons[["LUAD"]]], tab$delta[tab$module == m & tab$comparison == P$comparisons[["LUSC"]]]))
cat("\n== Do the 802 TF changes on a module agree between LUAD and LUSC? Pearson r of LUAD change vs LUSC change\n"); print(round(agree, 3))

cat("\n== Top 5 gained and lost TFs per module x comparison (delta, z, FDR; * = FDR < 0.05; [m] = gene of this module)\n")
fmt <- function(x) paste0(x$tf, ifelse(x$member_of_this_module, "[m]", ""), " ", sprintf("%+.3f", x$delta), " z=", sprintf("%.1f", x$z), ifelse(x$sig, "*", ""))
for (k in unique(paste(tab$module, tab$comparison, sep = " | "))) {
  x <- tab[paste(tab$module, tab$comparison, sep = " | ") == k, ]
  cat(k, "\n   gained:", paste(fmt(x[order(x$rank_gained), ][1:5, ]), collapse = "; "), "\n   lost:  ", paste(fmt(x[order(x$rank_lost), ][1:5, ]), collapse = "; "), "\n")
}

## module-member TFs, reported separately ("Both" decision): each TF on its own unique module
mm <- tab[tab$member_of_this_module, c("module", "comparison", "tf", "candidate", "LUAD_module", "LUAD_kME", "LUAD_hub", "LUSC_module", "LUSC_kME", "LUSC_hub",
                                       "delta", "rank_gained", "rank_lost", "top20", "z", "FDR", "sig")]
mm <- mm[order(mm$module, mm$tf, mm$comparison), ]
num <- sapply(mm, is.numeric); mm_out <- mm; mm_out[num] <- lapply(mm_out[num], function(x) signif(x, 4))
write.csv(mm_out, file.path(res, "04b_module_member_tfs.csv"), row.names = FALSE)
cat("\n== Module-member TFs:", length(unique(mm$tf)), "distinct TFs in", nrow(mm) / 2, "TF-module pairs;",
    sum(mm$sig), "of", nrow(mm), "TF-module-comparison results at FDR < 0.05;", sum(mm$top20 != ""), "in a top 20\n")

cat("\n== Highlighted candidates on their own module (delta, rank of 802 gained / lost, z, FDR)\n")
cc <- mm[mm$candidate, ]
for (i in seq_len(nrow(cc))) with(cc[i, ], cat(sprintf("%-7s %-13s %-13s delta %+.4f  rank gained %3d / lost %3d  z %6.2f  FDR %.2g %s\n",
                                                        tf, module, comparison, delta, rank_gained, rank_lost, z, FDR, ifelse(top20 != "", paste("TOP20", top20), ""))))
cat("\n== Highlighted candidates: best rank on any of the 6 unique modules\n")
for (t in P$candidates) { x <- tab[tab$tf == t, ]; b <- x[which.min(pmin(x$rank_gained, x$rank_lost)), ]
  cat(sprintf("%-7s best: %s, %s, %s rank %d (delta %+.4f, z %.2f, FDR %.2g)\n", t, b$module, b$comparison,
              ifelse(b$rank_gained < b$rank_lost, "gained", "lost"), min(b$rank_gained, b$rank_lost), b$delta, b$z, b$FDR)) }

## ---- 3. extra steps on the top TFs -------------------------------------------------------------------------------------
deg_any <- lapply(c(LUAD = "LUAD_DE", LUSC = "LUSC_DE"), function(cl) deg$ens[deg[[cl]] != "ns"])
lim <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) read.csv(file.path(res, sprintf("02_limma_%s_vs_GTEx.csv", s))))
mg <- setNames(lapply(all_mods, mod_genes), all_mods)
ov <- list(); fi <- list()
for (s in names(D)) {
  top_tfs <- unique(tab$tf[tab$comparison == P$comparisons[[s]] & tab$top20 != ""])
  dg <- intersect(deg_any[[s]], genes)
  for (t in top_tfs) {
    d <- D[[s]][t, ]; q <- quantile(d, c(P$target_q, 1 - P$target_q))
    for (dir in c("gained", "lost")) {
      tg <- if (dir == "gained") genes[d >= q[2]] else genes[d <= q[1]]
      n11 <- sum(tg %in% dg); n21 <- length(tg) - n11; n12 <- length(dg) - n11; n22 <- length(genes) - n11 - n21 - n12   # targets x DE
      ft <- fisher.test(matrix(c(n11, n21, n12, n22), 2))
      fi[[paste(s, t, dir)]] <- data.frame(comparison = P$comparisons[[s]], tf = t, targets = dir, n_targets = length(tg), n_targets_DE = n11,
                                           pct_targets_DE = 100 * n11 / length(tg), pct_background_DE = 100 * length(dg) / length(genes),
                                           odds_ratio = unname(ft$estimate), p = ft$p.value)
      TU <- intersect(tg, U)
      ov[[paste(s, t, dir)]] <- do.call(rbind, lapply(all_mods, function(m) { k <- sum(TU %in% mg[[m]])
        data.frame(comparison = P$comparisons[[s]], tf = t, targets = dir, module = m, n_targets_in_universe = length(TU), module_size = length(mg[[m]]),
                   overlap = k, fold = k / (length(TU) * length(mg[[m]]) / length(U)),
                   p = phyper(k - 1, length(mg[[m]]), length(U) - length(mg[[m]]), length(TU), lower.tail = FALSE)) }))
    }
  }
}
fi <- do.call(rbind, fi); ov <- do.call(rbind, ov)
fi$FDR <- ave(fi$p, fi$comparison, FUN = function(x) p.adjust(x, "BH"))
ov$FDR <- ave(ov$p, ov$comparison, FUN = function(x) p.adjust(x, "BH")); ov$unique_module <- ov$module %in% uniq
rownames(fi) <- rownames(ov) <- NULL
num <- sapply(fi, is.numeric); fo <- fi; fo[num] <- lapply(fo[num], function(x) signif(x, 4)); write.csv(fo, file.path(res, "04b_targets_vs_DEGs_fisher.csv"), row.names = FALSE)
num <- sapply(ov, is.numeric); oo <- ov; oo[num] <- lapply(oo[num], function(x) signif(x, 4)); write.csv(oo, file.path(res, "04b_targets_onto_modules.csv"), row.names = FALSE)

## top-TF table: the 20 gained + 20 lost per module x comparison, with DE status, Fisher and module-overlap summaries
top <- tab[tab$top20 != "", ]
top <- top[order(top$module, top$comparison, ifelse(top$top20 == "gained", top$rank_gained, 100 + top$rank_lost)), ]
key <- ifelse(top$comparison == P$comparisons[["LUAD"]], "LUAD", "LUSC")
lk <- function(s, t, col) { x <- lim[[s]]; x[[col]][match(t, x$gene_name)] }
top$TF_log2FC <- mapply(lk, key, top$tf, MoreArgs = list(col = "log2FC")); top$TF_FDR <- mapply(lk, key, top$tf, MoreArgs = list(col = "adj.P.Val"))
top$TF_DE <- mapply(lk, key, top$tf, MoreArgs = list(col = "DE"))
fx <- function(t, cmp, dir, col) fi[[col]][fi$tf == t & fi$comparison == cmp & fi$targets == dir]
for (dir in c("gained", "lost")) {
  top[[paste0(dir, "_targets_DE_OR")]] <- mapply(fx, top$tf, top$comparison, dir, MoreArgs = list(col = "odds_ratio"))
  top[[paste0(dir, "_targets_DE_FDR")]] <- mapply(fx, top$tf, top$comparison, dir, MoreArgs = list(col = "FDR"))
  top[[paste0(dir, "_targets_best_module")]] <- mapply(function(t, cmp) { x <- ov[ov$tf == t & ov$comparison == cmp & ov$targets == dir & ov$FDR < P$fdr & ov$fold > 1, ]
    if (!nrow(x)) return("none"); x <- x[order(x$p), ][1, ]; sprintf("%s (x%.1f, FDR %.1g)", x$module, x$fold, x$FDR) }, top$tf, top$comparison)
}
cols <- c("module", "theme", "comparison", "top20", "rank_gained", "rank_lost", "tf", "candidate", "member_of_this_module", "unique_module",
          "delta", "z", "FDR", "sig", "delta_all_genes", "TF_log2FC", "TF_FDR", "TF_DE",
          "gained_targets_DE_OR", "gained_targets_DE_FDR", "gained_targets_best_module", "lost_targets_DE_OR", "lost_targets_DE_FDR", "lost_targets_best_module")
top <- top[, cols]; rownames(top) <- NULL
num <- sapply(top, is.numeric); to <- top; to[num] <- lapply(to[num], function(x) signif(x, 4)); write.csv(to, file.path(res, "04b_top_differential_tfs.csv"), row.names = FALSE)

cat("\n== Extra steps on the top TFs (union of top 20 gained + lost over the 6 modules)\n")
for (s in names(D)) { cmp <- P$comparisons[[s]]; x <- top[top$comparison == cmp, ]; u <- x[!duplicated(x$tf), ]; f <- fi[fi$comparison == cmp, ]; o <- ov[ov$comparison == cmp, ]
  cat(cmp, ":", nrow(u), "distinct top TFs;", sum(u$TF_DE != "ns"), "are themselves DE (", sum(u$TF_DE == "up"), "up,", sum(u$TF_DE == "down"), "down );",
      sum(u$TF_DE == "ns"), "are not DE\n")
  cat("   targets vs DEGs (Fisher): gained sets enriched at FDR < 0.05:", sum(f$targets == "gained" & f$FDR < P$fdr & f$odds_ratio > 1), "of", sum(f$targets == "gained"),
      "; lost sets:", sum(f$targets == "lost" & f$FDR < P$fdr & f$odds_ratio > 1), "of", sum(f$targets == "lost"), "; background DE share", round(f$pct_background_DE[1], 1), "%\n")
  cat("   targets onto modules: significant enrichments (FDR < 0.05, fold > 1):", sum(o$FDR < P$fdr & o$fold > 1), "of", nrow(o), "tests; involving unique modules:",
      sum(o$FDR < P$fdr & o$fold > 1 & o$unique_module), "\n")
  hits <- o[o$FDR < P$fdr & o$fold > 1, ]; if (nrow(hits)) { hm <- sort(table(hits$module), decreasing = TRUE)[1:min(8, length(unique(hits$module)))]
    cat("   modules most often enriched among top-TF targets:", paste(names(hm), hm, collapse = ", "), "\n") }
}

## ---- 4. figures ---------------------------------------------------------------------------------------------------------
lab_mod <- function(m) sprintf("%s %s: %s (%d genes)", sub(":.*", "", m), sub(".*:", "", m), theme_of[[m]], length(mod_genes(m)))
mod_order <- c(uniq[startsWith(uniq, "LUSC")], uniq[startsWith(uniq, "LUAD")])

## 4a. scatter: change in LUAD vs change in LUSC, one panel per unique module
wide <- merge(tab[tab$comparison == P$comparisons[["LUAD"]], c("module", "tf", "delta", "sig", "member_of_this_module", "candidate")],
              tab[tab$comparison == P$comparisons[["LUSC"]], c("module", "tf", "delta", "sig")], by = c("module", "tf"), suffixes = c("_LUAD", "_LUSC"))
wide <- merge(wide, tab[tab$comparison == P$comparisons[["LUAD"]], c("module", "tf", "top20")], by = c("module", "tf"))
wide <- merge(wide, setNames(tab[tab$comparison == P$comparisons[["LUSC"]], c("module", "tf", "top20")], c("module", "tf", "top20_LUSC")), by = c("module", "tf"))
wide$class <- factor(ifelse(wide$top20 != "" & wide$top20_LUSC != "", "top 20 in both", ifelse(wide$top20 != "", "top 20 in LUAD vs GTEx only", ifelse(wide$top20_LUSC != "", "top 20 in LUSC vs GTEx only", "not in a top 20"))),
                     levels = c("top 20 in both", "top 20 in LUAD vs GTEx only", "top 20 in LUSC vs GTEx only", "not in a top 20"))
lab_r <- function(m) sprintf("%s; r = %.2f", lab_mod(m), agree[[m]])
wide$panel <- factor(sapply(wide$module, lab_r), levels = sapply(mod_order, lab_r))
wide$label_type <- ifelse(wide$candidate, "candidate", ifelse(wide$member_of_this_module, "member", NA))
cl <- c("top 20 in both" = "#6A3D9A", "top 20 in LUAD vs GTEx only" = "#E08214", "top 20 in LUSC vs GTEx only" = "#1B7837", "not in a top 20" = "grey75")
lab <- wide[!is.na(wide$label_type), ]
p1 <- ggplot(wide, aes(delta_LUAD, delta_LUSC)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_point(data = wide[wide$class == "not in a top 20", ], aes(colour = class), size = 0.7, alpha = 0.6) +
  geom_point(data = wide[wide$class != "not in a top 20", ], aes(colour = class), size = 1.6, alpha = 0.95) +
  geom_point(data = lab, shape = 21, size = 2.2, stroke = 0.7, fill = NA, colour = "black") +
  geom_text_repel(data = lab[lab$label_type == "member", ], aes(label = tf), size = 2.3, colour = "black", max.overlaps = Inf, min.segment.length = 0,
                  segment.size = 0.2, segment.colour = "grey40", box.padding = 0.25, seed = 280) +
  geom_label_repel(data = lab[lab$label_type == "candidate", ], aes(label = tf), size = 2.7, fontface = "bold", colour = "#B2182B", fill = "white",
                   label.size = 0.2, max.overlaps = Inf, min.segment.length = 0, segment.colour = "#B2182B", box.padding = 0.4, seed = 280) +
  facet_wrap(~panel, ncol = 3, scales = "free") + scale_colour_manual(values = cl, name = NULL, drop = FALSE) +
  labs(x = "Change in mean edge weight to module genes, LUAD vs GTEx", y = "Change in mean edge weight to module genes, LUSC vs GTEx",
       title = "Differential TF targeting of the six unique modules: LUAD change vs LUSC change (802 TFs per panel)",
       subtitle = "Colour = among the 20 most gained or 20 most lost TFs on the module (ranked by change). Circled and labelled = TFs that are genes of the panel's module; red boxes = deep-dive candidates.\nDashed line: equal change in both tumors. r = correlation of the 802 TF changes between LUAD and LUSC (high r = shared tumor-vs-GTEx change; low r = subtype-specific).") +
  theme_bw(base_size = 10) + theme(legend.position = "top", strip.text = element_text(face = "bold", size = 8.5), plot.subtitle = element_text(size = 8.5),
                                   panel.grid.minor = element_blank()) + guides(colour = guide_legend(override.aes = list(size = 2.5)))
ggsave(file.path(fig, "04b_scatter_LUAD_vs_LUSC_change.png"), p1, width = 15, height = 10.5, dpi = 150)

## 4b. ranked lollipops: top 20 gained + 20 lost per module, one file per module, one panel per comparison
lolli <- function(m, s) {
  x <- tab[tab$module == m & tab$comparison == P$comparisons[[s]] & tab$top20 != "", ]
  x <- x[order(x$delta), ]; x$y <- seq_len(nrow(x)); x$dir <- ifelse(x$delta > 0, "gained", "lost")
  x$face <- ifelse(x$candidate | x$member_of_this_module, "bold", "plain")
  x$txtcol <- ifelse(x$candidate, "#B2182B", ifelse(x$member_of_this_module, "black", "grey35"))
  x$name <- paste0(x$tf, ifelse(x$member_of_this_module, " *", ""))
  pad <- 0.03 * max(abs(x$delta))
  ggplot(x, aes(y = y)) + geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = delta, yend = y, colour = dir), linewidth = 0.6) +
    geom_point(data = x[x$sig, ], aes(x = delta, colour = dir), size = 2.4) +
    geom_point(data = x[!x$sig, ], aes(x = delta, colour = dir), size = 2.4, shape = 21, fill = "white", stroke = 0.8) +
    geom_text(aes(x = ifelse(delta > 0, -pad, pad), label = name, hjust = ifelse(delta > 0, 1, 0)), size = 2.7, fontface = x$face, colour = x$txtcol) +
    scale_colour_manual(values = c(gained = "#B2182B", lost = "#2166AC"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.35, 0.35))) + scale_y_continuous(expand = expansion(add = 0.8)) +
    labs(title = P$comparisons[[s]], x = "Change in mean edge weight to module genes (tumor minus GTEx)", y = NULL) +
    theme_bw(base_size = 10) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
                                     panel.grid.minor = element_blank(), legend.position = "none", plot.title = element_text(face = "bold", size = 10))
}
for (m in mod_order) {
  p2 <- (lolli(m, "LUAD") | lolli(m, "LUSC")) + plot_annotation(
    title = sprintf("Top 20 gained and 20 lost TFs on %s", lab_mod(m)),
    subtitle = "Ranked by change in mean edge weight to the module's genes. Filled point = FDR < 0.05 vs 1,000 random same-size DE-gene sets; open = not significant.\nBold with * = TF is a gene of this module; red name = deep-dive candidate.",
    theme = theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.5)))
  ggsave(file.path(fig, sprintf("04b_ranked_%s.png", sub(":", "_", m))), p2, width = 12, height = 8.5, dpi = 150)
}
cat("\nFigures written:", paste(c("04b_scatter_LUAD_vs_LUSC_change.png", sprintf("04b_ranked_%s.png", sub(":", "_", mod_order))), collapse = ", "), "\n")
cat("04b finished", format(Sys.time()), "; elapsed min:", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "\n")
print(sessionInfo())
