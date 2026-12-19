## 06_sox2_deep_dive.R : SOX2 deep dive (proposal section IV) on this repo's data, plus public data saved in
## analysis/results/06_sox2_external/ (see 06_sox2_external/SOURCES.md for where each file came from).
## Choices confirmed by the team on 2026-12-12 (PROCEDURES.md section 18):
##  - Comparisons: LUSC vs GTEx and LUAD vs GTEx only (tumor minus GTEx; positive = higher / stronger in the tumor).
##    No LUAD vs LUSC contrast and no clinical variables (stage, sex, age, survival).
##  - Predicted regulators of SOX2: the 10 TFs with the largest PANDA edge gain to SOX2 in LUSC vs GTEx among the TFs
##    whose motif prior links them to SOX2's promoter.
##  - SOX2's own targets: top / bottom 5% of SOX2's out-edge change over all 16,195 PANDA genes (the rule of 04b).
##  - hg38 windows: promoter = TSS -1 kb / +500 bp; enhancer window = gene +-50 kb; overview = gene +-2 Mb.
##  - Motif hits: JASPAR 2024 matrices of those regulators, where JASPAR has one, scanned on the hg38 window with
##    motifmatchr (MOODS), p < 5e-5, background = the window's own base composition; UCSC's JASPAR 2024 track beside it.
## Inputs from this repo: 01_filtered_logtpm.rds, 02_limma_*_vs_GTEx.csv, 02_DEG_classification.csv,
##   03_wgcna_*_gene_modules.csv, 05_module_calls_proposed.csv, 04_panda_*_regnet.rds, data/network_inputs/motif_997TFs_ensembl.txt.
## Run: BST280_BASE=<repo> Rscript analysis/scripts/06_sox2_deep_dive.R > analysis/results/06_sox2_log.txt
##   (BST280_OUT, default BST280_BASE, is where analysis/results and analysis/figures are written.)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results")
out <- Sys.getenv("BST280_OUT", base); ores <- file.path(out, "analysis/results"); ofig <- file.path(out, "analysis/figures")
ext <- file.path(ores, "06_sox2_external"); dir.create(ofig, recursive = TRUE, showWarnings = FALSE)
P <- list(gene = "SOX2", ens = "ENSG00000181449", chr = "chr3", tss = 181711925L, tes = 181714436L,   # GRCh38, + strand, 1 exon
          prom = c(-1000L, 500L), flank = 50000L, overview = 2000000L, n_reg = 10, target_q = 0.05,
          motif_p = 5e-5, n_partners = 25,
          agreed_regulators = c("ZNF22", "ZNF613", "ZKSCAN2", "ZNF879", "ZNF182", "HMG20B", "ZNF418", "ARID5B", "FOXD2", "IRF1"))
P$prom_win <- P$tss + P$prom; P$enh_win <- c(P$tss - P$flank, P$tes + P$flank); P$ov_win <- c(P$tss - P$overview, P$tes + P$overview)
t0 <- Sys.time(); cat("06 started", format(t0), "\n"); str(P)
col <- c(GTEx = "#8C8C8C", LUAD = "#0072B2", LUSC = "#D55E00")                  # one colour per group, in every figure
tf_col <- c(IRF1 = "#009E73", FOXD2 = "#CC79A7", ZNF418 = "#E69F00", ZNF879 = "#56B4E9", ZNF182 = "#6A3D9A")
theme_set(theme_classic(base_size = 9) + theme(
  axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 9), legend.text = element_text(size = 8),
  legend.title = element_text(size = 8), plot.title = element_text(size = 9, face = "plain", hjust = 0), plot.title.position = "plot",
  strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0), plot.tag = element_text(size = 10, face = "bold"),
  legend.key.size = unit(3, "mm"), legend.background = element_blank()))
save_fig <- function(p, name, w, h) { ggsave(file.path(ofig, name), p, width = w, height = h, dpi = 400, bg = "white"); cat("figure:", name, w, "x", h, "in\n") }
fmt_p <- function(p) ifelse(p < 1e-300, "< 1e-300", formatC(p, format = "g", digits = 2))
ttl <- function(pre = "", gene = NULL, post = "") if (is.null(gene)) pre else bquote(.(pre) * italic(.(gene)) * .(post))
S <- list()                                                                         # numbers for the summary file

## ---- 1. SOX2 expression in GTEx lung, LUAD and LUSC -----------------------------------------------------------------
d <- readRDS(file.path(res, "01_filtered_logtpm.rds"))
cat("01 params:", paste(names(d$params), sapply(d$params, function(x) paste(head(unlist(x), 4), collapse = ",")), sep = "=", collapse = "; "), "\n")
X <- d$X; grp <- factor(d$meta$group, c("GTEx", "LUAD", "LUSC")); ens_all <- d$genes$ensembl; sym_all <- d$genes$gene_name
i_sox2 <- match(P$ens, ens_all); stopifnot(!is.na(i_sox2), sym_all[i_sox2] == P$gene)
lim <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) { x <- read.csv(file.path(res, sprintf("02_limma_%s_vs_GTEx.csv", s))); x$ens <- sub("\\.\\d+$", "", x$gene_id); x })
deg <- read.csv(file.path(res, "02_DEG_classification.csv")); deg$ens <- sub("\\.\\d+$", "", deg$gene_id)
cat("DE labels:", paste(names(table(lim$LUSC$DE)), table(lim$LUSC$DE), collapse = ", "), "| DEG table LUSC_DE:", paste(names(table(deg$LUSC_DE)), table(deg$LUSC_DE), collapse = ", "), "\n")
sx <- do.call(rbind, lapply(names(lim), function(s) { x <- lim[[s]][lim[[s]]$ens == P$ens, ]
  data.frame(comparison = paste(s, "vs GTEx"), log2FC = x$log2FC, fold = 2^x$log2FC, t = x$t, P = x$P.Value, FDR = x$adj.P.Val, DE = x$DE,
             rank_log2FC_among_up = sum(lim[[s]]$log2FC >= x$log2FC & lim[[s]]$DE == "up"), n_up = sum(lim[[s]]$DE == "up")) }))
ex <- data.frame(sample = colnames(X), group = grp, y = X[i_sox2, ])
es <- do.call(rbind, lapply(levels(grp), function(g) { v <- ex$y[ex$group == g]
  data.frame(group = g, n = length(v), median = median(v), q1 = unname(quantile(v, .25)), q3 = unname(quantile(v, .75)), mean = mean(v),
             pct_tpm_above_1 = 100 * mean(v > 1)) }))                                # values are log2(TPM + 1): > 1 means TPM > 1
fwrite(merge(es, data.frame(group = c("LUAD", "LUSC"), sx), all.x = TRUE), file.path(ores, "06_sox2_expression_summary.csv"))
fwrite(ex, file.path(ores, "06_sox2_expression_per_sample.csv"))                        # one row per sample, for 07
print(es, digits = 3); print(sx, digits = 3)
S$expr <- list(es = es, sx = sx)
lab_n <- setNames(sprintf("%s\n(n = %d)", c("GTEx lung", "LUAD", "LUSC"), es$n), levels(grp))
ymax <- max(ex$y)
ann <- data.frame(x1 = 1, x2 = c(2, 3), y = ymax + c(0.5, 1.4),
                  lab = sprintf("%s: log2FC %.2f (%.1f-fold), FDR %s", sx$comparison, sx$log2FC, sx$fold, fmt_p(sx$FDR)))
p1 <- ggplot(ex, aes(group, y)) +
  geom_violin(aes(fill = group, colour = group), alpha = .25, linewidth = .3, scale = "width", width = .8) +
  geom_jitter(aes(colour = group), width = .15, height = 0, size = .3, alpha = .4, stroke = 0) +
  geom_boxplot(width = .16, outlier.shape = NA, fill = "white", colour = "black", linewidth = .3) +
  geom_segment(data = ann, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = .3) +
  geom_text(data = ann, aes(x = (x1 + x2) / 2, y = y, label = lab), inherit.aes = FALSE, vjust = -.45, size = 7 / .pt) +
  scale_fill_manual(values = col, guide = "none") + scale_colour_manual(values = col, guide = "none") +
  scale_x_discrete(labels = lab_n) + scale_y_continuous(expand = expansion(mult = c(.03, .08))) +
  labs(x = NULL, y = bquote(italic(SOX2) ~ "expression, log"[2] * "(TPM + 1)"),
       title = ttl("", "SOX2", sprintf(" rises %.1f-fold in LUAD and %.0f-fold in LUSC over normal lung (limma)", sx$fold[1], sx$fold[2])))
# Methods: 06_sox2_expression_by_group.png
# 1. recount3 TPM for GTEx lung, TCGA LUAD and TCGA LUSC, filtered and log2(TPM + 1)-transformed in 01 (one point per sample).
# 2. Violins show each group's distribution, boxes its median and interquartile range (whiskers 1.5 IQR).
# 3. Fold changes and FDRs are 02's limma-trend contrasts of each tumour against GTEx lung (BH across genes).
save_fig(p1, "06_sox2_expression_by_group.png", 7.2, 3.6)

## ---- 2. Co-expression partners and WGCNA module ---------------------------------------------------------------------
cor_in <- function(g) { Z <- X[, grp == g]; Z <- Z - rowMeans(Z); x <- Z[i_sox2, ]; as.vector((Z %*% x) / sqrt(rowSums(Z^2) * sum(x^2))) }
cr <- sapply(levels(grp), cor_in)                                                 # Pearson r with SOX2 within each group
gm <- lapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) { x <- read.csv(file.path(res, sprintf("03_wgcna_%s_gene_modules.csv", s))); x$ens <- sub("\\.\\d+$", "", x$gene_id); x })
calls <- read.csv(file.path(res, "05_module_calls_proposed.csv"))
calls$call <- ifelse(is.na(calls$team_decision) | calls$team_decision == "", calls$proposed_call, calls$team_decision)
co <- data.frame(ens = ens_all, gene = sym_all, chr = d$genes$chr, cor_GTEx = cr[, "GTEx"], cor_LUAD = cr[, "LUAD"], cor_LUSC = cr[, "LUSC"])
for (s in c("LUAD", "LUSC")) { k <- match(co$ens, gm[[s]]$ens); co[[paste0(s, "_module")]] <- gm[[s]]$module[k]; co[[paste0(s, "_kME")]] <- gm[[s]]$kME[k]; co[[paste0(s, "_hub")]] <- gm[[s]]$hub[k]
  co[[paste0("log2FC_", s)]] <- lim[[s]]$log2FC[match(co$ens, lim[[s]]$ens)]; co[[paste0("DE_", s)]] <- lim[[s]]$DE[match(co$ens, lim[[s]]$ens)] }
sox2_mod <- list(LUAD = gm$LUAD[gm$LUAD$ens == P$ens, ], LUSC = gm$LUSC[gm$LUSC$ens == P$ens, ])
co <- co[co$ens != P$ens, ]; co <- co[order(-co$cor_LUSC), ]; co$rank_LUSC <- seq_len(nrow(co))
fwrite(co, file.path(ores, "06_sox2_coexpression.csv"))
top <- head(co, 100)
mag <- gm$LUSC[gm$LUSC$module == sox2_mod$LUSC$module, ]; mag <- mag[order(-mag$kME), ]
S$coexp <- list(r_LUSC_LUAD = cor(co$cor_LUSC, co$cor_LUAD, use = "complete.obs"),
  top100_median = sapply(c("cor_LUSC", "cor_LUAD", "cor_GTEx"), function(v) median(top[[v]], na.rm = TRUE)),
  top100_in_sox2_module = sum(top$LUSC_module == sox2_mod$LUSC$module, na.rm = TRUE), top100_chr3 = sum(top$chr == "chr3"),
  top100_luad_r_gt_0.3 = sum(top$cor_LUAD > 0.3, na.rm = TRUE), n_r_gt_0.5_LUSC = sum(co$cor_LUSC > 0.5, na.rm = TRUE),
  n_r_gt_0.5_LUAD = sum(co$cor_LUAD > 0.5, na.rm = TRUE), module = sox2_mod, module_size = nrow(mag),
  kME_rank = match(P$ens, mag$ens), module_call = calls[calls$module == paste0("LUSC:", sox2_mod$LUSC$module), c("module", "call", "theme")],
  top_module_by_kME = head(mag$gene_name, 10), top10 = head(co[, c("gene", "cor_LUSC", "cor_LUAD", "cor_GTEx", "LUSC_module")], 10))
str(S$coexp[c("r_LUSC_LUAD", "top100_median", "top100_in_sox2_module", "top100_chr3", "top100_luad_r_gt_0.3", "n_r_gt_0.5_LUSC", "n_r_gt_0.5_LUAD", "module_size", "kME_rank")])
print(S$coexp$module_call); print(S$coexp$top10, digits = 2); print(sox2_mod)
mod_lab <- sprintf("LUSC %s module (SOX2's module, n = %d)", sox2_mod$LUSC$module, nrow(mag))
co$grp <- ifelse(co$LUSC_module %in% sox2_mod$LUSC$module, mod_lab, "other genes")
lims <- range(c(co$cor_LUSC, co$cor_LUAD), na.rm = TRUE) + c(-.04, .04)
lab <- unique(rbind(head(co, 10), head(co[order(-co$cor_LUAD), ], 4), co[which.min(co$cor_LUSC), ], co[which.min(co$cor_LUAD), ]))
pa <- ggplot(co, aes(cor_LUSC, cor_LUAD)) +
  geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
  geom_point(data = co[co$grp == "other genes", ], colour = "grey75", size = .35, stroke = 0) +
  geom_point(data = co[co$grp != "other genes", ], aes(colour = grp), size = .7, stroke = 0) +
  geom_point(data = lab, shape = 21, fill = NA, colour = "black", size = 1.3, stroke = .3) +
  geom_text_repel(data = lab, aes(label = gene), fontface = "italic", size = 7 / .pt, segment.size = .2, min.segment.length = 0, max.overlaps = 50, seed = 1) +
  scale_colour_manual(values = setNames("#CC79A7", mod_lab), name = NULL) +
  coord_equal(xlim = lims, ylim = lims) + theme(legend.position = "inside", legend.position.inside = c(.02, .98), legend.justification = c(0, 1)) +
  labs(x = bquote("Pearson r with" ~ italic(SOX2) ~ "across LUSC tumours (n =" ~ .(es$n[3]) * ")"),
       y = bquote("r across LUAD tumours (n =" ~ .(es$n[2]) * ")"),
       title = "All genes: r with SOX2 in LUSC vs LUAD")
tp <- head(co, P$n_partners); tp$gene <- factor(tp$gene, rev(tp$gene))
tpl <- melt(as.data.table(tp)[, .(gene, LUSC = cor_LUSC, LUAD = cor_LUAD, GTEx = cor_GTEx)], id.vars = "gene", variable.name = "group", value.name = "r")
pb <- ggplot(tpl, aes(r, gene)) + geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
  geom_line(aes(group = gene), colour = "grey80", linewidth = .4) + geom_point(aes(colour = group, shape = group), size = 1.4) +
  scale_colour_manual(values = col, name = NULL) + scale_shape_manual(values = c(LUSC = 16, LUAD = 17, GTEx = 15), name = NULL) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.justification = "left") +
  labs(x = bquote("Pearson r with" ~ italic(SOX2)), y = NULL, title = sprintf("Top %d LUSC partners", P$n_partners))
p2 <- (pa | pb) + plot_layout(widths = c(1.45, 1)) + plot_annotation(tag_levels = "a",
  title = sprintf("SOX2's partners in LUSC are weak partners in LUAD (top 100: median r %.2f vs %.2f; genome-wide profiles r = %.2f)", S$coexp$top100_median[1], S$coexp$top100_median[2], S$coexp$r_LUSC_LUAD))
# Methods: 06_sox2_coexpression.png
# 1. Within each group separately (GTEx lung, LUAD, LUSC), Pearson r between SOX2 and every other filtered gene, on log2(TPM + 1).
# 2. a: every gene as a point; genes of SOX2's LUSC WGCNA module (03) coloured; ringed and named: the top 10 in LUSC, top 4 in LUAD and the most negative in each.
# 3. b: the genes with the highest r in LUSC, with their r in LUAD and GTEx lung.
save_fig(p2, "06_sox2_coexpression.png", 7.2, 4.4)

## ---- 3. The 3q26.33 neighbourhood (gene +-2 Mb) -------------------------------------------------------------------
eg <- read.csv(file.path(ext, "ensembl_genes_gene+-2Mb.csv"))
eg$label <- ifelse(is.na(eg$external_name) | eg$external_name == "", eg$id, eg$external_name); eg$mid_Mb <- (eg$start + eg$end) / 2e6
for (s in c("LUAD", "LUSC")) { k <- match(eg$id, lim[[s]]$ens); eg[[paste0("log2FC_", s)]] <- lim[[s]]$log2FC[k]; eg[[paste0("FDR_", s)]] <- lim[[s]]$adj.P.Val[k]; eg[[paste0("DE_", s)]] <- lim[[s]]$DE[k] }
eg$cor_with_SOX2_LUSC <- c(co$cor_LUSC, 1)[match(eg$id, c(co$ens, P$ens))]; eg$cor_with_SOX2_LUAD <- c(co$cor_LUAD, 1)[match(eg$id, c(co$ens, P$ens))]
eg$LUSC_module <- gm$LUSC$module[match(eg$id, gm$LUSC$ens)]; eg$LUAD_module <- gm$LUAD$module[match(eg$id, gm$LUAD$ens)]
eg$tested <- !is.na(eg$log2FC_LUSC)
fwrite(eg[order(eg$start), ], file.path(ores, "06_sox2_neighbourhood_2Mb.csv"))
nbt <- eg[eg$tested, ]
S$nb <- list(n_genes = nrow(eg), n_tested = nrow(nbt), n_pc = sum(eg$biotype == "protein_coding"),
  rank_LUSC = rank(-nbt$log2FC_LUSC, ties.method = "first")[nbt$id == P$ens], rank_LUAD = rank(-nbt$log2FC_LUAD, ties.method = "first")[nbt$id == P$ens],
  up_LUSC = sum(nbt$DE_LUSC == "up"), up_LUAD = sum(nbt$DE_LUAD == "up"), down_LUSC = sum(nbt$DE_LUSC == "down"), down_LUAD = sum(nbt$DE_LUAD == "down"),
  median_r_LUSC = median(nbt$cor_with_SOX2_LUSC[nbt$id != P$ens], na.rm = TRUE), median_r_LUAD = median(nbt$cor_with_SOX2_LUAD[nbt$id != P$ens], na.rm = TRUE),
  modules_LUSC = table(nbt$LUSC_module))
print(S$nb); print(nbt[order(-nbt$log2FC_LUSC), c("label", "biotype", "log2FC_LUSC", "DE_LUSC", "log2FC_LUAD", "DE_LUAD", "cor_with_SOX2_LUSC", "LUSC_module")], digits = 2)
nbl <- rbind(data.frame(panel = "LUSC vs GTEx", nbt[, c("label", "mid_Mb", "biotype")], y = nbt$log2FC_LUSC, de = nbt$DE_LUSC %in% c("up", "down"), grp = "LUSC"),
             data.frame(panel = "LUAD vs GTEx", nbt[, c("label", "mid_Mb", "biotype")], y = nbt$log2FC_LUAD, de = nbt$DE_LUAD %in% c("up", "down"), grp = "LUAD"))
nbl$panel <- factor(nbl$panel, c("LUSC vs GTEx", "LUAD vs GTEx")); nbl$sig <- ifelse(nbl$de, "DE (02 calls)", "not DE")
nbl$show <- nbl$biotype == "protein_coding" | nbl$label == P$gene
untested <- eg[!eg$tested, ]
xr <- c(P$ov_win[1], P$ov_win[2]) / 1e6
gene_bar <- ggplot() + annotate("rect", xmin = P$tss / 1e6, xmax = P$tes / 1e6, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = .5)
p3a <- gene_bar + geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
  geom_point(data = nbl, aes(mid_Mb, y, colour = grp, shape = sig), size = 1.3, stroke = .5) +
  geom_point(data = nbl[nbl$label == P$gene, ], aes(mid_Mb, y), shape = 21, colour = "black", fill = NA, size = 2.6, stroke = .5) +
  geom_text_repel(data = nbl[nbl$show, ], aes(mid_Mb, y, label = label), fontface = "italic", size = 7 / .pt, segment.size = .2, min.segment.length = 0, max.overlaps = 40, seed = 2) +
  facet_wrap(~panel, ncol = 1) + scale_colour_manual(values = col, guide = "none") + scale_shape_manual(values = c("DE (02 calls)" = 16, "not DE" = 1), name = NULL) +
  coord_cartesian(xlim = xr) + theme(legend.position = "top", legend.justification = "left") +
  labs(x = NULL, y = "log2 fold change vs GTEx lung",
       title = ttl("", "SOX2", if (S$nb$rank_LUSC == 1 && S$nb$rank_LUAD == 1) sprintf(" has the largest rise of the %d expressed genes within 2 Mb, in both LUSC and LUAD", S$nb$n_tested)
                   else sprintf(" ranks %d (LUSC) and %d (LUAD) by rise among the %d expressed genes within 2 Mb", S$nb$rank_LUSC, S$nb$rank_LUAD, S$nb$n_tested)))
p3b <- gene_bar + geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") +
  geom_point(data = nbt, aes(mid_Mb, cor_with_SOX2_LUSC), colour = col[["LUSC"]], size = 1.2) +
  geom_point(data = nbt, aes(mid_Mb, cor_with_SOX2_LUAD), colour = col[["LUAD"]], shape = 17, size = 1.1) +
  geom_rug(data = untested, aes(x = mid_Mb), sides = "b", length = unit(1.5, "mm"), colour = "grey50", linewidth = .3) +
  annotate("text", x = xr[2], y = 1.1, hjust = 1, vjust = 0, size = 7 / .pt, label = "circles LUSC, triangles LUAD; ticks: genes filtered as not expressed") +
  coord_cartesian(xlim = xr, ylim = c(-.6, 1.25)) +
  labs(x = sprintf("chr3 position (Mb, GRCh38); grey band = %s", P$gene), y = bquote("r with" ~ italic(SOX2)))
p3 <- (p3a / p3b) + plot_layout(heights = c(2.3, 1)) + plot_annotation(tag_levels = "a")
# Methods: 06_sox2_neighbourhood_2Mb.png
# 1. Genes within 2 Mb of SOX2 from Ensembl's region listing (GRCh38); those filtered out in 01 as not expressed appear as ticks in b.
# 2. a: limma log2 fold change of each tested gene against GTEx lung (02), filled where 02 calls it DE.
# 3. b: Pearson r of each tested gene with SOX2 across LUSC (circles) and LUAD (triangles) tumours, log2(TPM + 1).
save_fig(p3, "06_sox2_neighbourhood_2Mb.png", 7.2, 5.6)

## ---- 4. PANDA: predicted regulators of SOX2 (in-edges) ------------------------------------------------------------
W <- lapply(c(GTEx = "GTEx", LUAD = "LUAD", LUSC = "LUSC"), function(s) readRDS(file.path(res, sprintf("04_panda_%s_regnet.rds", s))))
stopifnot(identical(dimnames(W$GTEx), dimnames(W$LUAD)), identical(dimnames(W$GTEx), dimnames(W$LUSC)))
tfs <- rownames(W$GTEx); genes <- colnames(W$GTEx); j <- match(P$ens, genes); iS <- match(P$gene, tfs); stopifnot(!is.na(j), !is.na(iS))
pri <- fread(file.path(base, "data/network_inputs/motif_997TFs_ensembl.txt"), header = FALSE, col.names = c("tf", "gene", "w"))
motif_tfs <- intersect(unique(pri$tf[pri$gene == P$ens & pri$w > 0]), tfs)
inE <- data.frame(tf = tfs, w_GTEx = W$GTEx[, j], w_LUAD = W$LUAD[, j], w_LUSC = W$LUSC[, j], motif_prior = tfs %in% motif_tfs)
gain_all <- list()
for (s in c("LUAD", "LUSC")) {
  Dm <- W[[s]] - W$GTEx
  inE[[paste0("d_", s)]] <- Dm[, j]
  inE[[paste0("rank_", s)]] <- rank(-Dm[, j], ties.method = "first")
  inE[[paste0("z_within_tf_", s)]] <- (Dm[, j] - rowMeans(Dm)) / apply(Dm, 1, sd)          # how unusual SOX2 is among the TF's 16,195 targets
  inE[[paste0("pct_within_tf_", s)]] <- 100 * rowMeans(Dm <= Dm[, j])
  gain_all[[s]] <- colSums(Dm)                                                             # each gene's summed in-edge change over the 802 TFs
  rm(Dm); invisible(gc())
}
for (s in c("LUAD", "LUSC")) { k <- match(inE$tf, lim[[s]]$gene_name); inE[[paste0("tf_log2FC_", s)]] <- lim[[s]]$log2FC[k]; inE[[paste0("tf_DE_", s)]] <- lim[[s]]$DE[k]
  inE[[paste0("tf_cor_with_SOX2_", s)]] <- co[[paste0("cor_", s)]][match(inE$tf, co$gene)] }
reg <- head(inE$tf[inE$motif_prior][order(-inE$d_LUSC[inE$motif_prior])], P$n_reg)
cat("Motif-supported top", P$n_reg, "regulators (LUSC vs GTEx):", reg, "\n"); stopifnot(setequal(reg, P$agreed_regulators))
jm <- read.csv(file.path(ext, "jaspar_matrices_for_regulators.csv"))
inE$predicted_regulator <- inE$tf %in% reg
jm$matrix_id[jm$matrix_id %in% ""] <- NA; jm$collection[jm$collection %in% ""] <- NA
inE$jaspar_matrix <- jm$matrix_id[match(inE$tf, jm$tf)]; inE$jaspar_collection <- jm$collection[match(inE$tf, jm$tf)]
inE <- inE[order(-inE$d_LUSC), ]
fwrite(inE, file.path(ores, "06_sox2_panda_regulators.csv"))
in_rank <- sapply(gain_all, function(g) c(rank = unname(rank(-g)[j]), of = length(g), value = unname(g[j]), pct = 100 * mean(g <= g[j])))
rg <- inE[inE$predicted_regulator, ]
S$panda_in <- list(n_tf = length(tfs), n_motif = length(motif_tfs), in_strength = colSums(cbind(GTEx = W$GTEx[, j], LUAD = W$LUAD[, j], LUSC = W$LUSC[, j])),
  in_rank = in_rank, cor_dLUSC_dLUAD = cor(inE$d_LUSC, inE$d_LUAD), reg = rg[, c("tf", "d_LUSC", "rank_LUSC", "d_LUAD", "rank_LUAD", "z_within_tf_LUSC", "pct_within_tf_LUSC", "tf_log2FC_LUSC", "tf_DE_LUSC", "tf_cor_with_SOX2_LUSC", "jaspar_matrix")],
  top_any = head(inE[, c("tf", "d_LUSC", "motif_prior")], 5), motif_mean_d = tapply(inE$d_LUSC, inE$motif_prior, mean),
  reg_in_top_LUAD = sum(rg$rank_LUAD <= 50))
print(S$panda_in[c("n_tf", "n_motif", "in_strength", "in_rank", "cor_dLUSC_dLUAD", "motif_mean_d", "reg_in_top_LUAD")]); print(S$panda_in$reg, digits = 3)
lab4 <- unique(rbind(rg, inE[which.max(inE$d_LUSC), ], inE[which.min(inE$d_LUSC), ], inE[which.max(inE$d_LUAD), ], inE[which.min(inE$d_LUAD), ]))
inE$cls <- ifelse(inE$predicted_regulator, "predicted regulator (top 10 with motif)", ifelse(inE$motif_prior, "SOX2 motif in prior", "no SOX2 motif in prior"))
cls_col <- c("predicted regulator (top 10 with motif)" = "#000000", "SOX2 motif in prior" = "#E69F00", "no SOX2 motif in prior" = "grey75")
p4a <- ggplot(inE, aes(d_LUSC, d_LUAD)) + geom_hline(yintercept = 0, linewidth = .25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linewidth = .25, linetype = 2, colour = "grey60") +
  geom_point(data = inE[order(inE$cls != "no SOX2 motif in prior", inE$predicted_regulator), ], aes(colour = cls, shape = cls, size = cls), stroke = .4) +
  geom_text_repel(data = lab4, aes(label = tf), size = 7 / .pt, segment.size = .2, min.segment.length = 0, max.overlaps = 50, seed = 3) +
  scale_colour_manual(values = cls_col, name = NULL) + scale_shape_manual(values = setNames(c(18, 16, 1), names(cls_col)), name = NULL) +
  scale_size_manual(values = setNames(c(1.6, 1, .6), names(cls_col)), name = NULL) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1), size = guide_legend(ncol = 1)) +
  theme(legend.position = "bottom", legend.justification = "left") +
  labs(x = "Edge change to SOX2, LUSC vs GTEx (PANDA)", y = "Edge change to SOX2, LUAD vs GTEx", title = sprintf("All %d TFs", length(tfs)))
rgl <- melt(as.data.table(rg)[, .(tf, LUSC = d_LUSC, LUAD = d_LUAD)], id.vars = "tf", variable.name = "group", value.name = "d")
rgl$tf_lab <- factor(paste0(rgl$tf, ifelse(is.na(jm$matrix_id[match(rgl$tf, jm$tf)]), "  (no JASPAR)", paste0("  (", jm$matrix_id[match(rgl$tf, jm$tf)], ")"))),
                     rev(paste0(rg$tf, ifelse(is.na(jm$matrix_id[match(rg$tf, jm$tf)]), "  (no JASPAR)", paste0("  (", jm$matrix_id[match(rg$tf, jm$tf)], ")")))))
p4b <- ggplot(rgl, aes(d, tf_lab)) + geom_vline(xintercept = 0, linewidth = .25, colour = "grey60") + geom_line(aes(group = tf_lab), colour = "grey80", linewidth = .4) +
  geom_point(aes(colour = group, shape = group), size = 1.6) + scale_colour_manual(values = col, name = NULL) + scale_shape_manual(values = c(LUSC = 16, LUAD = 17), name = NULL) +
  theme(legend.position = "top", legend.justification = "left") + labs(x = "Edge change to SOX2 vs GTEx", y = NULL, title = "The 10 predicted regulators all lose edges in LUAD")
p4 <- (p4a | p4b) + plot_layout(widths = c(1.35, 1)) + plot_annotation(tag_levels = "a",
  title = sprintf("TF edges gained on SOX2 in LUSC are mostly lost in LUAD (r = %.2f over %d TFs)", S$panda_in$cor_dLUSC_dLUAD, length(tfs)))
# Methods: 06_sox2_panda_regulators.png
# 1. PANDA networks (04) for GTEx lung, LUAD and LUSC: edge weight of each of 802 TFs to SOX2; change = tumour minus GTEx.
# 2. Motif support = the TF-SOX2 pair is in PANDA's motif prior (data/network_inputs); the 10 predicted regulators are the motif-supported TFs with the largest LUSC gain.
# 3. a: every TF; named: the 10 predicted regulators and the largest gain and loss in each comparison. Dashed line: equal change in both.
# 4. b: the 10 predicted regulators' change in each comparison; JASPAR 2024 matrix used for the motif scan in brackets.
save_fig(p4, "06_sox2_panda_regulators.png", 7.2, 4.8)

## ---- 5. PANDA: SOX2's own targets (out-edges) ---------------------------------------------------------------------
dS <- sapply(c(LUAD = "LUAD", LUSC = "LUSC"), function(s) W[[s]][iS, ] - W$GTEx[iS, ])
tg <- data.frame(ens = genes, gene = deg$gene_name[match(genes, deg$ens)], w_GTEx = W$GTEx[iS, ], w_LUAD = W$LUAD[iS, ], w_LUSC = W$LUSC[iS, ], d_LUAD = dS[, "LUAD"], d_LUSC = dS[, "LUSC"])
for (s in c("LUAD", "LUSC")) { hi <- quantile(dS[, s], 1 - P$target_q); lo <- quantile(dS[, s], P$target_q)
  tg[[paste0("target_", s)]] <- ifelse(dS[, s] >= hi, "gained", ifelse(dS[, s] <= lo, "lost", "")) }
tg$sox2_motif_prior <- tg$ens %in% pri$gene[pri$tf == P$gene & pri$w > 0]
for (s in c("LUAD", "LUSC")) { k <- match(tg$ens, gm[[s]]$ens); tg[[paste0(s, "_module")]] <- gm[[s]]$module[k]; tg[[paste0("DE_", s)]] <- deg[[paste0(s, "_DE")]][match(tg$ens, deg$ens)] }
tg <- tg[order(-tg$d_LUSC), ]; fwrite(tg, file.path(ores, "06_sox2_targets.csv"))
U <- intersect(gm$LUAD$ens, genes)                                                 # the 5,622 WGCNA DE genes scored by PANDA (as in 04b)
all_mods <- unlist(lapply(names(gm), function(s) paste(s, setdiff(sort(unique(gm[[s]]$module)), "grey"), sep = ":")))
mod_genes <- function(m) { s <- sub(":.*", "", m); k <- sub(".*:", "", m); intersect(gm[[s]]$ens[gm[[s]]$module == k], U) }
mo <- rbindlist(lapply(c("LUAD", "LUSC"), function(s) rbindlist(lapply(c("gained", "lost"), function(dir) {
  tset <- intersect(tg$ens[tg[[paste0("target_", s)]] == dir], U)
  rbindlist(lapply(all_mods, function(m) { g <- mod_genes(m); k <- length(intersect(tset, g))
    data.table(comparison = paste(s, "vs GTEx"), targets = dir, module = m, module_size = length(g), n_targets_in_U = length(tset), overlap = k,
               fold = (k / length(tset)) / (length(g) / length(U)), p = phyper(k - 1, length(g), length(U) - length(g), length(tset), lower.tail = FALSE)) })) }))))
mo$FDR <- p.adjust(mo$p, "BH"); mo$call <- calls$call[match(mo$module, calls$module)]; mo$theme <- calls$theme[match(mo$module, calls$module)]
fwrite(mo, file.path(ores, "06_sox2_targets_onto_modules.csv"))
fi <- rbindlist(lapply(c("LUAD", "LUSC"), function(s) rbindlist(lapply(c("gained", "lost"), function(dir) rbindlist(lapply(c("up", "down"), function(de) {
  a <- tg[[paste0("target_", s)]] == dir; b <- tg[[paste0("DE_", s)]] %in% de; ft <- fisher.test(table(factor(a, c(TRUE, FALSE)), factor(b, c(TRUE, FALSE))))
  data.table(comparison = paste(s, "vs GTEx"), targets = dir, DE = de, n_targets = sum(a), n_DE = sum(b), overlap = sum(a & b), odds_ratio = unname(ft$estimate),
             ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p = ft$p.value) }))))))
fi$FDR <- p.adjust(fi$p, "BH"); fwrite(fi, file.path(ores, "06_sox2_targets_vs_DEGs.csv"))
outdeg <- sapply(c("LUAD", "LUSC"), function(s) { D <- W[[s]] - W$GTEx; m <- rowMeans(D); a <- rowMeans(abs(D)); r <- c(rank_mean_change = rank(-m)[iS], rank_mean_abs_change = rank(-a)[iS], mean_change = m[iS], mean_abs_change = a[iS]); rm(D); invisible(gc()); r })
mot <- sapply(c("LUAD", "LUSC"), function(s) { a <- tg[[paste0("target_", s)]] == "gained"; ft <- fisher.test(table(a, tg$sox2_motif_prior)); c(pct_gained_with_motif = 100 * mean(tg$sox2_motif_prior[a]), pct_all_with_motif = 100 * mean(tg$sox2_motif_prior), OR = unname(ft$estimate), p = ft$p.value) })
S$targets <- list(n_each = table(tg$target_LUSC), overlap_gained = sum(tg$target_LUSC == "gained" & tg$target_LUAD == "gained"), overlap_lost = sum(tg$target_LUSC == "lost" & tg$target_LUAD == "lost"),
  r_dLUSC_dLUAD = cor(tg$d_LUSC, tg$d_LUAD), outdeg = outdeg, motif = mot, top_mod = head(mo[order(p)], 8), fisher = fi,
  top_gained_LUSC = head(tg$gene[tg$target_LUSC == "gained"], 15), top_lost_LUSC = head(rev(tg$gene[tg$target_LUSC == "lost"]), 15),
  context = tg[tg$gene %in% c("TP63", "ETV4", "FOXE1", "KRT5", "PRKCI", "HHAT", "NKX2-1"), c("gene", "d_LUSC", "d_LUAD", "target_LUSC", "target_LUAD")])
print(S$targets[c("n_each", "overlap_gained", "overlap_lost", "r_dLUSC_dLUAD", "outdeg", "motif")]); print(S$targets$top_mod); print(fi, digits = 3); print(S$targets$context, digits = 3)
mo$set <- factor(paste0(sub(" vs GTEx", "", mo$comparison), "\n", mo$targets), c("LUSC\ngained", "LUSC\nlost", "LUAD\ngained", "LUAD\nlost"))
mo$mod_lab <- paste0(mo$module, ifelse(grepl("specific", mo$call), " *", ""))
ord <- mo[set == "LUSC\ngained"][order(fold)]$mod_lab; mo$mod_lab <- factor(mo$mod_lab, ord)
mo$txt <- ifelse(mo$overlap == 0, "0", sprintf("%.1f", mo$fold)); mo$face <- ifelse(mo$FDR < 0.05, "bold", "plain")
p5a <- ggplot(mo, aes(set, mod_lab, fill = log2(pmax(fold, 1 / 8)))) + geom_tile(colour = "white", linewidth = .4) +
  geom_text(aes(label = txt, fontface = face), size = 7 / .pt) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-3, 3), breaks = -3:3, labels = c("1/8", "1/4", "1/2", "1", "2", "4", "8"), name = "fold\nenrichment") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = "WGCNA module (* = subtype-specific call)",
  title = "Module overlap (fold; bold = FDR < 0.05)") + theme(axis.line = element_blank(), axis.ticks = element_blank())
fi$set <- factor(paste0(sub(" vs GTEx", "", fi$comparison), " ", fi$targets, " vs ", fi$DE), rev(c("LUSC gained vs up", "LUSC gained vs down", "LUSC lost vs up", "LUSC lost vs down", "LUAD gained vs up", "LUAD gained vs down", "LUAD lost vs up", "LUAD lost vs down")))
fi$grp <- sub(" .*", "", fi$comparison)
p5b <- ggplot(fi, aes(odds_ratio, set, colour = grp, shape = grp)) + geom_vline(xintercept = 1, linewidth = .25, colour = "grey60") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = .4, orientation = "y") + geom_point(size = 1.6) +
  scale_x_log10() + scale_colour_manual(values = col, guide = "none") + scale_shape_manual(values = c(LUSC = 16, LUAD = 17), guide = "none") +
  labs(x = "Odds ratio (95% CI), log scale", y = NULL, title = "Targets vs DE genes (Fisher)")
p5 <- (p5a | p5b) + plot_layout(widths = c(1.25, 1)) + plot_annotation(tag_levels = "a",
  title = sprintf("SOX2's gained targets fall in cell-cycle modules and up-regulated genes (top/bottom 5%% of out-edge change, n = %d each)", sum(tg$target_LUSC == "gained")))
# Methods: 06_sox2_targets.png
# 1. SOX2's PANDA out-edge change (tumour minus GTEx) to each of 16,195 genes; gained / lost targets = top / bottom 5% in each comparison.
# 2. a: fold enrichment of each target set in each WGCNA module (hypergeometric, universe = the WGCNA DE genes scored by PANDA), BH over all 96 tests; bold = FDR < 0.05.
# 3. b: Fisher's exact odds ratio of target sets against 02's up and down DE calls in the same comparison (universe = 16,195 PANDA genes), 95% CI.
save_fig(p5, "06_sox2_targets.png", 7.2, 5.2)
rm(W); invisible(gc())

## ---- 6. Motif scan of the predicted regulators on the hg38 window (JASPAR 2024) -----------------------------------
suppressPackageStartupMessages({ library(Biostrings); library(TFBSTools); library(motifmatchr); library(IRanges) })
fa <- readDNAStringSet(file.path(ext, "SOX2_gene+-50kb_GRCh38.fa")); cat("sequence:", names(fa), width(fa), "\n")
stopifnot(width(fa) == diff(P$enh_win) + 1, grepl(sprintf("3:%d:%d", P$enh_win[1], P$enh_win[2]), names(fa)))
pf <- read.csv(file.path(ext, "jaspar_pfms_for_regulators.csv"))
mk <- function(x) { x <- x[order(x$pos), ]; m <- rbind(A = x$A, C = x$C, G = x$G, T = x$T); m <- round(m); storage.mode(m) <- "integer"
  PFMatrix(ID = x$matrix_id[1], name = x$tf[1], profileMatrix = m) }
pfl <- do.call(PFMatrixList, lapply(split(pf, pf$matrix_id), mk)); names(pfl) <- sapply(pfl, ID)
bg <- letterFrequency(fa[[1]], c("A", "C", "G", "T"), as.prob = TRUE); print(round(bg, 3))
mm <- matchMotifs(pfl, fa, out = "positions", p.cutoff = P$motif_p, bg = bg)
hits <- rbindlist(lapply(names(pfl), function(id) { r <- mm[[id]]; if (!is(r, "IRanges")) r <- r[[1]]; if (!length(r)) return(NULL)
  data.table(matrix_id = id, tf = name(pfl[[id]]), start = P$enh_win[1] + start(r) - 1L, end = P$enh_win[1] + end(r) - 1L, strand = as.character(mcols(r)$strand), score = mcols(r)$score) }))
hits$region <- ifelse(hits$end >= P$prom_win[1] & hits$start <= P$prom_win[2], "promoter (-1 kb/+500 bp)",
                ifelse(hits$start >= P$tss & hits$end <= P$tes, "SOX2 gene body", ifelse(hits$end < P$tss, "upstream flank", "downstream flank")))
hits$dist_to_TSS <- hits$start - P$tss
rd <- function(f) { x <- fread(file.path(ext, f)); x }                                   # UCSC tables are 0-based, half-open
ccre <- rd("ucsc_encodeCcreCombined_gene+-50kb.csv"); ccre[, `:=`(s = chromStart + 1L, e = chromEnd)]
ghe <- rd("ucsc_geneHancerRegElementsDoubleElite_gene+-50kb.csv"); ghe[, `:=`(s = chromStart + 1L, e = chromEnd)]
phc <- rd("ucsc_phastConsElements100way_gene+-50kb.csv"); phc[, `:=`(s = chromStart + 1L, e = chromEnd)]
cpg <- rd("ucsc_cpgIslandExt_gene+-50kb.csv"); cpg[, `:=`(s = chromStart + 1L, e = chromEnd)]
erb <- rd("ensembl_regulatory_build_gene+-50kb.csv"); erb[, `:=`(s = start, e = end)]
tfc <- rd("ucsc_encRegTfbsClustered_gene+-50kb.csv"); tfc[, `:=`(s = chromStart + 1L, e = chromEnd)]
ov_lab <- function(a, b, tab, lab) vapply(seq_along(a), function(i) { k <- which(tab$e >= a[i] & tab$s <= b[i]); if (length(k)) paste(unique(lab[k]), collapse = ";") else "" }, "")
hits$cCRE <- ov_lab(hits$start, hits$end, ccre, ccre$encodeLabel)
hits$GeneHancer_DE <- ov_lab(hits$start, hits$end, ghe, ghe$name)
hits$Ensembl_regulatory <- ov_lab(hits$start, hits$end, erb, erb$description)
hits$phastCons_element <- ov_lab(hits$start, hits$end, phc, rep("yes", nrow(phc)))
hits$CpG_island <- ov_lab(hits$start, hits$end, cpg, cpg$name)
rmk <- rd("ucsc_rmsk_gene+-50kb.csv"); rmk[, `:=`(s = genoStart + 1L, e = genoEnd)]
hits$repeat_class <- ov_lab(hits$start, hits$end, rmk, rmk$repClass); hits$repeat_name <- ov_lab(hits$start, hits$end, rmk, rmk$repName)
hits$n_ENCODE_TF_clusters <- vapply(seq_len(nrow(hits)), function(i) sum(tfc$e >= hits$start[i] & tfc$s <= hits$end[i]), 0L)
hits <- hits[order(start)]; fwrite(hits, file.path(ores, "06_sox2_motif_hits.csv"))
L <- width(fa); rep_bp <- sum(width(reduce(IRanges(rmk$s, rmk$e)))); rep_frac <- rep_bp / L        # repeat-masked share of the window
jm2 <- read.csv(file.path(ext, "jaspar_matrices_for_regulators.csv"))
msum <- rbindlist(lapply(names(pfl), function(id) { h <- hits[matrix_id == id]; n_rep <- sum(h$repeat_class != "")
  data.table(tf = name(pfl[[id]]), matrix_id = id, collection = jm2$collection[match(id, jm2$matrix_id)], species = jm2$species[match(id, jm2$matrix_id)],
             hits = nrow(h), expected_by_chance = 2 * L * P$motif_p, obs_over_exp = nrow(h) / (2 * L * P$motif_p), in_promoter = sum(h$region == "promoter (-1 kb/+500 bp)"),
             pct_in_repeats = 100 * n_rep / max(1, nrow(h)), p_repeat_enrichment = if (nrow(h)) binom.test(n_rep, nrow(h), rep_frac, alternative = "greater")$p.value else NA_real_,
             top_repeats = paste(head(names(sort(table(unlist(strsplit(h$repeat_name[h$repeat_name != ""], ";"))), decreasing = TRUE)), 3), collapse = ", "),
             pct_in_cCRE = 100 * mean(h$cCRE != ""), pct_in_conserved = 100 * mean(h$phastCons_element != "")) }))
fwrite(msum, file.path(ores, "06_sox2_motif_summary.csv")); cat("repeat-masked share of the window:", round(100 * rep_frac, 1), "%\n"); print(msum, digits = 3)
jt <- rd("ucsc_jaspar2024_promoter.csv")[name %in% names(pfl)]; jt[, `:=`(s = chromStart + 1L, e = chromEnd)]
thr <- ceiling(-100 * log10(P$motif_p))                                                     # UCSC JASPAR score = -100 log10(p)
ph <- hits[region == "promoter (-1 kb/+500 bp)"]
cmp <- rbindlist(lapply(unique(c(jt$name, ph$matrix_id)), function(id) { a <- ph[matrix_id == id]; b <- jt[name == id]; b2 <- b[score >= thr]
  data.table(matrix_id = id, tf = name(pfl[[id]]), our_hits_promoter = nrow(a), ucsc_track_rows_promoter = nrow(b), ucsc_rows_at_our_threshold = nrow(b2),
             ours_found_in_track = sum(paste(a$start, a$strand) %in% paste(b$s, b$strand)), track_at_threshold_found_by_us = sum(paste(b2$s, b2$strand) %in% paste(a$start, a$strand))) }))
fwrite(cmp, file.path(ores, "06_sox2_motif_vs_ucsc_jaspar2024.csv"))
S$motif <- list(msum = msum, rep_frac = rep_frac, n_scanned = length(pfl), hits = hits[, .N, by = .(tf, region)][order(tf, region)], n_total = nrow(hits), in_ccre = sum(hits$cCRE != ""), in_cons = sum(hits$phastCons_element != ""),
  in_prom = nrow(ph), cmp = cmp, thr = thr)
print(S$motif$hits); print(cmp); cat("motif hits in cCREs:", S$motif$in_ccre, "of", nrow(hits), "| in conserved elements:", S$motif$in_cons, "\n")

## ---- 7. Locus plots: gene +-50 kb and the promoter ------------------------------------------------------------------
kb <- function(x) (x - P$tss) / 1e3
egw <- eg[eg$end >= P$enh_win[1] & eg$start <= P$enh_win[2], ]; egw$s <- pmax(egw$start, P$enh_win[1]); egw$e <- pmin(egw$end, P$enh_win[2])
egw$row <- seq_len(nrow(egw))
xw <- kb(P$enh_win); xp <- c(P$prom[1], P$prom[2]) / 1e3
trk <- function(p, ylab, xlim) p + coord_cartesian(xlim = xlim, expand = FALSE) + labs(x = NULL, y = ylab) +
  theme(axis.title.y = element_text(angle = 0, vjust = .5, hjust = 1, size = 8), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(), legend.position = "right")
egw$named <- !grepl("^ENSG", egw$label); egw <- egw[order(!egw$named, egw$start), ]; egw$row <- seq_len(nrow(egw))
g1 <- trk(ggplot(egw) + geom_segment(aes(x = kb(s), xend = kb(e), y = row, yend = row, colour = named), linewidth = 1.6) +
  geom_text(data = egw[egw$named, ], aes(x = pmin(pmax(kb(s), xw[1] + 1), xw[2] - 12), y = row + .5, label = paste0(label, ifelse(strand == 1, " (+)", " (-)"))), hjust = 0, size = 7 / .pt, fontface = "italic") +
  annotate("text", x = xw[2], y = nrow(egw) + .9, hjust = 1, size = 7 / .pt, label = sprintf("light: %d unnamed Ensembl genes", sum(!egw$named))) +
  scale_colour_manual(values = c(`TRUE` = "grey20", `FALSE` = "grey75"), guide = "none") + scale_y_continuous(limits = c(.5, nrow(egw) + 1.2), breaks = NULL), "genes", xw)
ccre$cls <- factor(ccre$ucscLabel, c("prom", "enhP", "enhD", "CTCF"), c("promoter-like", "proximal enhancer-like", "distal enhancer-like", "CTCF-only"))
ccre_col <- c("promoter-like" = "#FF0000", "proximal enhancer-like" = "#FFA700", "distal enhancer-like" = "#FFCD00", "CTCF-only" = "#00B0F0")
g2 <- trk(ggplot(ccre) + geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = as.numeric(cls) - .4, ymax = as.numeric(cls) + .4, fill = cls), colour = NA) +
  scale_y_continuous(breaks = 1:4, labels = levels(ccre$cls), limits = c(.5, 4.5)) + scale_fill_manual(values = ccre_col, guide = "none"), "ENCODE\ncCREs", xw)
regl <- rbind(data.frame(src = "GeneHancer (elite)", s = ghe$s, e = ghe$e), data.frame(src = paste("Ensembl", erb$description), s = erb$s, e = erb$e))
regl$src <- factor(regl$src); g3 <- trk(ggplot(regl) + geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = as.numeric(src) - .4, ymax = as.numeric(src) + .4), fill = "grey35") +
  scale_y_continuous(breaks = seq_along(levels(regl$src)), labels = gsub("_", " ", levels(regl$src))), "regulatory\nannotation", xw)
g4 <- trk(ggplot(phc) + geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = 0, ymax = 1), fill = "grey20") + scale_y_continuous(breaks = NULL), "conserved\nelements", xw)
bins <- data.table(b = seq(P$enh_win[1], P$enh_win[2], by = 1000)); bins$n <- vapply(bins$b, function(b) sum(tfc$e >= b & tfc$s < b + 1000), 0L)
rmk$cls <- factor(ifelse(rmk$repClass %in% c("SINE", "LINE", "LTR", "DNA"), rmk$repClass, "simple / low complexity / other"), c("SINE", "LINE", "LTR", "DNA", "simple / low complexity / other"))
g4b <- trk(ggplot(rmk) + geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = as.numeric(cls) - .4, ymax = as.numeric(cls) + .4), fill = "grey35") +
  scale_y_continuous(breaks = seq_along(levels(rmk$cls)), labels = levels(rmk$cls), limits = c(.5, length(levels(rmk$cls)) + .5)), "repeats\n(RepeatMasker)", xw)
g5 <- trk(ggplot(bins) + geom_col(aes(kb(b + 500), n), width = 1, fill = "grey40") + scale_y_continuous(breaks = pretty(c(0, max(bins$n)), 3)), "ENCODE TF\nChIP clusters\nper kb", xw)
hits$tf <- factor(hits$tf, names(tf_col))
g6 <- ggplot(hits) + geom_segment(aes(x = kb(start), xend = kb(start), y = as.numeric(tf) - .38, yend = as.numeric(tf) + .38, colour = tf), linewidth = .5) +
  scale_y_continuous(breaks = seq_along(levels(hits$tf)), labels = paste0(levels(hits$tf), " (", sapply(levels(hits$tf), function(t) names(pfl)[sapply(pfl, name) == t]), ")"), limits = c(.5, length(levels(hits$tf)) + .5)) +
  scale_colour_manual(values = tf_col, guide = "none") + coord_cartesian(xlim = xw, expand = FALSE) +
  labs(x = sprintf("Position relative to the SOX2 TSS (kb; chr3:%s, GRCh38)", format(P$tss, big.mark = ",")), y = sprintf("motif hits\np < %g", P$motif_p)) +
  theme(axis.title.y = element_text(angle = 0, vjust = .5, hjust = 1, size = 8))
p7 <- (g1 / g2 / g3 / g4 / g4b / g5 / g6) + plot_layout(heights = c(1.1, 1.2, 1.2, .3, 1.2, .8, 1.4)) +
  plot_annotation(title = sprintf("The SOX2 locus (gene +-50 kb): %d ENCODE cCREs, %d conserved elements and %d motif hits of 5 predicted regulators", nrow(ccre), nrow(phc), nrow(hits)))
# Methods: 06_sox2_locus_50kb.png
# 1. Genes from Ensembl's region listing; ENCODE cCREs (combined), GeneHancer elite elements, 100-vertebrate phastCons elements and ENCODE TF ChIP-seq clusters from the UCSC Genome Browser (hg38); Ensembl Regulatory Build features.
# 2. Motif hits: JASPAR 2024 matrices (CORE where it has one, else UNVALIDATED) of the 5 predicted regulators that JASPAR covers, scanned on both strands of the GRCh38 sequence with motifmatchr, p < 5e-5, background = the window's base composition.
# 3. Repeats from UCSC's RepeatMasker track. The other 5 predicted regulators (ZNF22, ZNF613, ZKSCAN2, HMG20B, ARID5B) have no JASPAR matrix and are not drawn.
save_fig(p7, "06_sox2_locus_50kb.png", 7.2, 7.6)
cons <- fread(file.path(ext, "ucsc_phyloP100way_promoter.csv")); cons$pos <- cons$start + 1L
g7a <- trk(ggplot(cons) + geom_col(aes(kb(pos), value), width = .001, fill = "grey30", colour = NA) + geom_hline(yintercept = 0, linewidth = .2), "phyloP\n(100 vert.)", xp) + theme(axis.text.x = element_blank())
pr_ann <- rbind(data.frame(src = "CpG island", s = cpg$s, e = cpg$e), data.frame(src = paste("cCRE", as.character(ccre$cls)), s = ccre$s, e = ccre$e), data.frame(src = "GeneHancer (elite)", s = ghe$s, e = ghe$e),
                data.frame(src = "SOX2 exon", s = P$tss, e = P$tes))
pr_ann <- pr_ann[pr_ann$e >= P$prom_win[1] & pr_ann$s <= P$prom_win[2], ]; pr_ann$src <- factor(pr_ann$src)
g7b <- trk(ggplot(pr_ann) + geom_rect(aes(xmin = kb(pmax(s, P$prom_win[1])), xmax = kb(pmin(e, P$prom_win[2])), ymin = as.numeric(src) - .38, ymax = as.numeric(src) + .38), fill = "grey35") +
  scale_y_continuous(breaks = seq_along(levels(pr_ann$src)), labels = levels(pr_ann$src)), "annotation", xp)
jt2 <- jt[score >= thr]
mp <- rbind(if (nrow(ph)) data.frame(src = "this scan", tf = as.character(ph$tf), s = ph$start, e = ph$end),
            if (nrow(jt)) data.frame(src = "UCSC JASPAR 2024 track, all rows", tf = vapply(jt$name, function(id) name(pfl[[id]]), ""), s = jt$s, e = jt$e))
mp$row <- factor(paste0(mp$tf, ": ", mp$src)); mp$tf <- factor(mp$tf, names(tf_col))
g7c <- ggplot(mp) + geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = as.numeric(row) - .38, ymax = as.numeric(row) + .38, fill = tf)) +
  scale_y_continuous(breaks = seq_along(levels(mp$row)), labels = levels(mp$row)) + scale_fill_manual(values = tf_col, guide = "none") + coord_cartesian(xlim = xp, expand = FALSE) +
  labs(x = "Position relative to the SOX2 TSS (kb); promoter window -1 kb/+500 bp", y = "motif hits") + theme(axis.title.y = element_text(angle = 0, vjust = .5, hjust = 1, size = 8))
pp <- (g7a / g7b / g7c) + plot_layout(heights = c(1, 1.2, 1.4)) +
  plot_annotation(title = sprintf("The SOX2 promoter is highly conserved (mean phyloP %.2f) and holds %d hits of the scanned regulators", mean(cons$value), nrow(ph)))
# Methods: 06_sox2_locus_promoter.png
# 1. Per-base phyloP (100 vertebrates), CpG islands, ENCODE cCREs and GeneHancer elite elements from the UCSC Genome Browser (hg38) over TSS -1 kb/+500 bp.
# 2. Motif hits of this scan (p < 5e-5, as in 06_sox2_locus_50kb.png) beside every row of UCSC's JASPAR 2024 track for the same CORE matrices (the track keeps weaker hits; none reaches p < 5e-5 here).
save_fig(pp, "06_sox2_locus_promoter.png", 7.2, 4.6)

## ---- 8. Public data: cBioPortal (TCGA PanCancer Atlas), GTEx v8 and the protein ------------------------------------
cb <- fread(file.path(ext, "cbioportal_SOX2_cna_mrna_per_sample.csv")); cbs <- fread(file.path(ext, "cbioportal_SOX2_summary.csv")); cbm <- fread(file.path(ext, "cbioportal_SOX2_mutations.csv"))
cb <- cb[!is.na(alteration) & !is.na(mrna_rsem)]; cb$y <- log2(cb$mrna_rsem + 1)
cb$study <- factor(ifelse(grepl("^lusc", cb$study_id), "LUSC", "LUAD"), c("LUSC", "LUAD"))
cb$cna <- factor(cb$alteration_label, c("deep_deletion", "shallow_deletion", "diploid", "gain", "amplification"), c("deep\ndeletion", "shallow\ndeletion", "diploid", "gain", "amplifi-\ncation"))
cn <- cb[, .(n = .N, med = median(y)), by = .(study, cna)]
rho <- cb[, { ct <- suppressWarnings(cor.test(alteration, y, method = "spearman")); .(rho = unname(ct$estimate), p = ct$p.value) }, by = study]; print(rho)
pct <- cbs[, .(study = factor(ifelse(grepl("^lusc", study_id), "LUSC", "LUAD"), c("LUSC", "LUAD")), amp_pct, gain_or_amp_pct, cna_profiled)]
p8a <- ggplot(cb, aes(cna, y, colour = study)) + geom_jitter(width = .18, height = 0, size = .35, alpha = .5, stroke = 0) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "black", width = .4, linewidth = .3) + geom_text(data = cn, aes(cna, -0.6, label = paste0("n=", n)), colour = "black", size = 7 / .pt) +
  facet_wrap(~study, scales = "free_x", labeller = labeller(study = setNames(sprintf("%s (n = %d tumours)\namplified %.1f%%, gain or amp %.1f%%, rho %.2f",
    pct$study, pct$cna_profiled, pct$amp_pct, pct$gain_or_amp_pct, rho$rho[match(pct$study, rho$study)]), pct$study))) +
  scale_colour_manual(values = col, guide = "none") + labs(x = "SOX2 copy-number call (GISTIC)", y = bquote(italic(SOX2) ~ "mRNA, log"[2] * "(RSEM + 1)"),
  title = sprintf("SOX2 mRNA tracks copy number in LUSC (rho %.2f) more than in LUAD (rho %.2f); amplification is a LUSC event", rho[study == "LUSC"]$rho, rho[study == "LUAD"]$rho))
gt <- as.data.table(read.csv(gzfile(file.path(ext, "gtex_v8_SOX2_per_sample_tpm.csv.gz")))); gts <- fread(file.path(ext, "gtex_v8_SOX2_tissue_summary.csv"))
gt$focal <- ifelse(gt$tissue == "Lung", "Lung", "other"); gt$tissue <- factor(gsub("_", " ", gt$tissue), rev(gsub("_", " ", gts$tissue)))
p8b <- ggplot(gt, aes(log2(tpm + 1), tissue, fill = focal)) + geom_boxplot(outlier.size = .15, outlier.stroke = 0, linewidth = .2, width = .7) +
  scale_fill_manual(values = c(Lung = col[["LUSC"]], other = "grey85"), guide = "none") +   labs(x = "SOX2 expression, log2(TPM + 1)", y = NULL, title = sprintf("Normal lung expresses little SOX2 (median %.2f TPM, rank %d of %d tissues; GTEx v8, %s samples)",
       gts[tissue == "Lung"]$median_tpm, match("Lung", gts$tissue), nrow(gts), format(sum(gts$n_samples), big.mark = ",")))
dom <- fread(file.path(ext, "interpro_SOX2_P48431_domains.csv"))[source_db %in% c("interpro") & type %in% c("domain", "family") & accession %in% c("IPR009071", "IPR022097")]
dom$lab <- c(IPR009071 = "HMG box (IPR009071)", IPR022097 = "SOX TF region (IPR022097, PF12336)")[dom$accession]
cbm$study <- factor(ifelse(grepl("^lusc", cbm$study_id), "LUSC", "LUAD"), c("LUSC", "LUAD")); cbm$h <- 1 + 0.35 * (seq_len(nrow(cbm)) %% 2)
plen <- unique(fread(file.path(ext, "interpro_SOX2_P48431_domains.csv"))$protein_length)
p8c <- ggplot() + annotate("rect", xmin = 1, xmax = plen, ymin = -.12, ymax = .12, fill = "grey85") +
  geom_rect(data = dom, aes(xmin = start, xmax = end, ymin = -.25, ymax = .25), fill = c("#56B4E9", "#E69F00")) +
  geom_text(data = dom, aes(x = (start + end) / 2, y = -.45, label = lab), size = 7 / .pt) +
  geom_segment(data = cbm, aes(x = protein_pos_start, xend = protein_pos_start, y = .25, yend = h), linewidth = .3, colour = "grey40") +
  geom_point(data = cbm, aes(protein_pos_start, h, colour = study, shape = study), size = 2) +
  geom_text(data = cbm, aes(protein_pos_start, h + .22, label = protein_change), size = 7 / .pt) +
  scale_colour_manual(values = col, name = NULL) + scale_shape_manual(values = c(LUSC = 16, LUAD = 17), name = NULL) +
  scale_x_continuous(breaks = c(1, 50, 100, 150, 200, 250, 300, plen)) + scale_y_continuous(limits = c(-.65, 1.75), breaks = NULL) +
  theme(axis.line.y = element_blank(), legend.position = "inside", legend.position.inside = c(.98, .95), legend.justification = c(1, 1)) +
  labs(x = sprintf("SOX2 protein position (aa; UniProt P48431, %d aa)", plen), y = NULL,
       title = sprintf("SOX2 is rarely mutated: %d missense changes in LUSC and %d in LUAD (TCGA PanCancer Atlas)", sum(cbm$study == "LUSC"), sum(cbm$study == "LUAD")))
# Methods: 06_sox2_public_data.png
# 1. a: TCGA PanCancer Atlas LUSC and LUAD from cBioPortal: SOX2 GISTIC copy-number call and RNA-seq V2 RSEM per tumour sample (samples with both); boxes = median and IQR.
# 2. b: GTEx v8 per-sample TPM for SOX2 in each of 54 normal tissues (GTEx Portal), ordered by median; lung highlighted.
# 3. c: protein domains from InterPro for UniProt P48431; missense mutations from cBioPortal's mutation calls in the same two cohorts.
p8 <- (p8a / p8c) + plot_layout(heights = c(1.5, 1)) + plot_annotation(tag_levels = "a")
save_fig(p8, "06_sox2_cbioportal_protein.png", 7.2, 5.4)
# Methods: 06_sox2_gtex_tissues.png
# 1. GTEx v8 per-sample TPM for SOX2 (ENSG00000181449.3) in each of 54 normal tissues from the GTEx Portal; boxes = median and IQR, whiskers 1.5 IQR; lung highlighted.
save_fig(p8b, "06_sox2_gtex_tissues.png", 7.2, 7.6)
S$public <- list(cbio = cbs, cn = cn, rho = rho, gtex_lung = gts[tissue == "Lung"], gtex_top = head(gts, 3), muts = cbm[, .(study, protein_change, sample_id)])

## ---- 9. UCSC custom tracks (loaded from this repo's raw GitHub URL, or uploaded by hand under My Data > Custom Tracks) ---
rgb_of <- function(h) apply(col2rgb(h), 2, paste, collapse = ",")
bed_lfc <- function(s) { x <- eg; v <- x[[paste0("log2FC_", s)]]; de <- x[[paste0("DE_", s)]]
  data.table(chrom = P$chr, chromStart = x$start - 1L, chromEnd = x$end, name = ifelse(is.na(v), paste0(x$label, "_n.t."), sprintf("%s_%+.2f", x$label, v)),
             score = ifelse(is.na(v), 0L, pmin(1000L, as.integer(round(abs(v) * 200)))), strand = ifelse(x$strand == 1, "+", "-"), thickStart = x$start - 1L, thickEnd = x$end,
             itemRgb = ifelse(is.na(v), "200,200,200", ifelse(de == "up", "213,94,0", ifelse(de == "down", "0,114,178", "140,140,140")))) }
bed_hits <- hits[, .(chrom = P$chr, chromStart = start - 1L, chromEnd = end, name = paste0(tf, "_", matrix_id), score = pmin(1000L, as.integer(round(score * 40))), strand,
                     thickStart = start - 1L, thickEnd = end, itemRgb = rgb_of(tf_col[as.character(tf)]))]
bed_win <- data.table(chrom = P$chr, chromStart = c(P$prom_win[1], P$enh_win[1]) - 1L, chromEnd = c(P$prom_win[2], P$enh_win[2]), name = c("SOX2_promoter_-1kb_+500bp", "SOX2_gene_+-50kb"),
                      score = 0L, strand = "+", thickStart = c(P$prom_win[1], P$enh_win[1]) - 1L, thickEnd = c(P$prom_win[2], P$enh_win[2]), itemRgb = c("0,0,0", "120,120,120"))
ucsc_file <- file.path(ores, "06_sox2_ucsc_custom_tracks.txt")
con <- file(ucsc_file, "w")
writeLines(sprintf("browser position %s:%d-%d", P$chr, P$enh_win[1], P$enh_win[2]), con)
# Native hg38 tracks. "hide all" first, so the view does not depend on whatever the
# browser session happened to be showing; then switch on only what the slide needs.
# Every track id below was checked against UCSC's own hg38 track list.
# "hide all" alone did not stick when the file was re-uploaded into an existing
# session (the hg38 default tracks all came back), so each unwanted track is also
# named explicitly below. One more, the olive "H3K27ac (Layered)" organ/tissue
# average, has no id confirmed against UCSC's track list and must go from the UI.
writeLines(c(
  "browser hide all",
  "browser hide refSeqComposite",        # RefSeq Curated + the rest of the RefSeq composite
  "browser hide mane",                   # MANE Select
  "browser hide omimContainer",          # OMIM Alleles and OMIM Genes
  "browser hide dbSnp155Common",         # Common dbSNP(155)
  "browser hide gtexGeneV8",             # GTEx Gene V8 expression bars
  "browser hide cCREregistry",           # ENCODE4 cCREs; ENCODE3 is the registry the 99-cCRE count came from
  "browser hide multiz100way",           # the per-species alignment rows inside Conservation
  "browser hide rmsk",                   # RepeatMasker
  "browser pack knownGene",                  # GENCODE V50
  "browser dense encodeCcreCombined",        # ENCODE3 cCREs: the registry the 99-cCRE count came from
  "browser full wgEncodeRegMarkH3k27ac",     # Layered H3K27Ac
  "browser dense phyloP100way"               # conservation, phyloP only
), con)
# left hidden by "hide all": cCREregistry (ENCODE4, the second registry), multiz100way
# (the per-species alignment rows inside the Conservation composite), phastCons100way, rmsk.
w_trk <- function(name, desc, bed, vis = "pack") { writeLines(sprintf('track name="%s" description="%s" visibility=%s itemRgb="On"', name, desc, vis), con)
  write.table(bed, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE) }
w_trk("BST280 LUSC vs GTEx", "BST280 SOX2 deep dive: LUSC vs GTEx lung log2FC (limma; orange up, blue down, grey not DE, n.t. not tested)", bed_lfc("LUSC"))
w_trk("BST280 LUAD vs GTEx", "BST280 SOX2 deep dive: LUAD vs GTEx lung log2FC (limma; orange up, blue down, grey not DE, n.t. not tested)", bed_lfc("LUAD"))
core_ids <- jm$matrix_id[jm$collection %in% "CORE"]
w_trk("BST280 motifs CORE", "BST280 SOX2 deep dive: JASPAR 2024 CORE hits (p<5e-5) of predicted regulators IRF1, FOXD2, ZNF418", bed_hits[sub(".*_", "", name) %in% core_ids], "dense")
w_trk("BST280 motifs UNVALIDATED", "BST280 SOX2 deep dive: JASPAR UNVALIDATED hits (p<5e-5) of ZNF182, ZNF879; about 85% fall in repeats", bed_hits[!sub(".*_", "", name) %in% core_ids], "hide")
## UniBind Robust ChIP-seq sites (committed in 06_sox2_external): SOX2 on its own locus, and its squamous partners
ub_dir  <- file.path(base, "analysis/results/06_sox2_external"); sq_re <- "hnsc|kyse|^tt$"
ub_self <- fread(file.path(ub_dir, "unibind_SOX2_selfbinding_sites.csv"))
bed_ub_sox2 <- ub_self[, .(chrom, chromStart = start, chromEnd = end, name = paste0("SOX2_", gsub("[^A-Za-z0-9._-]+", "_", cell_line)), score = 1000L, strand,
                           thickStart = start, thickEnd = end, itemRgb = ifelse(grepl(sq_re, cell_line, ignore.case = TRUE), "213,94,0", "140,140,140"))]
ub_all  <- fread(file.path(ub_dir, "unibind_robust_gene+-50kb.csv"))
partner_col <- c(TP63 = "#CC79A7", KLF5 = "#009E73", GRHL2 = "#56B4E9", ELF3 = "#E69F00")
bed_ub_part <- unique(ub_all[tf_name %in% names(partner_col), .(chrom, chromStart = start, chromEnd = end, name = paste0(tf_name, "_", gsub("[^A-Za-z0-9._-]+", "_", cell_line)),
                                                               score = 1000L, strand, thickStart = start, thickEnd = end, itemRgb = rgb_of(partner_col[tf_name]))])
w_trk("BST280 UniBind SOX2", "BST280 SOX2 deep dive: UniBind Robust SOX2 ChIP-seq sites (orange = squamous carcinoma lines HNSCC, KYSE70, TT; grey = other cells)", bed_ub_sox2, "dense")
w_trk("BST280 UniBind partners", "BST280 SOX2 deep dive: UniBind Robust sites of squamous partners TP63 (pink), KLF5 (green), GRHL2 (blue), ELF3 (orange)", bed_ub_part, "dense")
w_trk("BST280 windows", "BST280 SOX2 deep dive: promoter (-1 kb/+500 bp) and gene +-50 kb windows", bed_win)
close(con); cat("UCSC custom track file:", ucsc_file, length(readLines(ucsc_file)), "lines\n")

## ---- 10. Summary ------------------------------------------------------------------------------------------------------
saveRDS(S, file.path(ores, "06_sox2_summary_numbers.rds"))
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
sm <- c("# SOX2 deep dive: numbers from 06_sox2_deep_dive.R", "",
  sprintf("Generated %s from this repo's data (01-05) and the public data in 06_sox2_external/ (see SOURCES.md there).", format(Sys.Date())), "",
  "## Expression (log2(TPM + 1), recount3)",
  sprintf("- %s: n = %d, median %s, IQR %s-%s, %.0f%% of samples with TPM > 1", es$group, es$n, f(es$median), f(es$q1), f(es$q3), es$pct_tpm_above_1),
  sprintf("- %s: log2FC %s (%.1f-fold), FDR %s; rank %d by log2FC among %d up-regulated genes", sx$comparison, f(sx$log2FC), sx$fold, fmt_p(sx$FDR), sx$rank_log2FC_among_up, sx$n_up), "",
  "## Co-expression and module",
  sprintf("- LUSC WGCNA: %s module (%s, %s), kME %s, hub; kME rank %d of %d members", sox2_mod$LUSC$module, S$coexp$module_call$call, S$coexp$module_call$theme, f(sox2_mod$LUSC$kME), S$coexp$kME_rank, S$coexp$module_size),
  sprintf("- LUAD WGCNA: %s (kME %s)", sox2_mod$LUAD$module, f(sox2_mod$LUAD$kME)),
  sprintf("- Genes with r > 0.5 with SOX2: %d in LUSC, %d in LUAD; r between the two genome-wide profiles %s", S$coexp$n_r_gt_0.5_LUSC, S$coexp$n_r_gt_0.5_LUAD, f(S$coexp$r_LUSC_LUAD)),
  sprintf("- Top 100 LUSC partners: median r %s in LUSC, %s in LUAD, %s in GTEx; %d in SOX2's module; %d on chr3", f(S$coexp$top100_median[1]), f(S$coexp$top100_median[2]), f(S$coexp$top100_median[3]), S$coexp$top100_in_sox2_module, S$coexp$top100_chr3),
  sprintf("- Top 10 in LUSC: %s", paste(sprintf("%s (%s)", S$coexp$top10$gene, f(S$coexp$top10$cor_LUSC)), collapse = ", ")), "",
  "## Neighbourhood (gene +-2 Mb)",
  sprintf("- %d genes (%d protein-coding); %d tested after filtering", S$nb$n_genes, S$nb$n_pc, S$nb$n_tested),
  sprintf("- SOX2 rank by log2FC among tested genes: %d in LUSC, %d in LUAD; DE up / down: LUSC %d / %d, LUAD %d / %d", S$nb$rank_LUSC, S$nb$rank_LUAD, S$nb$up_LUSC, S$nb$down_LUSC, S$nb$up_LUAD, S$nb$down_LUAD), "",
  "## PANDA regulators of SOX2 (in-edges)",
  sprintf("- %d TFs; %d have SOX2 in their motif prior", S$panda_in$n_tf, S$panda_in$n_motif),
  sprintf("- Summed in-edge weight to SOX2: GTEx %s, LUAD %s, LUSC %s", f(S$panda_in$in_strength["GTEx"], 1), f(S$panda_in$in_strength["LUAD"], 1), f(S$panda_in$in_strength["LUSC"], 1)),
  sprintf("- SOX2's summed in-edge change ranks %d of %d genes in LUSC and %d in LUAD", S$panda_in$in_rank["rank", "LUSC"], S$panda_in$in_rank["of", "LUSC"], S$panda_in$in_rank["rank", "LUAD"]),
  sprintf("- r between LUSC and LUAD in-edge changes over the 802 TFs: %s", f(S$panda_in$cor_dLUSC_dLUAD)),
  sprintf("- Predicted regulator %s: change %s in LUSC (rank %d), %s in LUAD (rank %d); JASPAR %s", rg$tf, f(rg$d_LUSC), rg$rank_LUSC, f(rg$d_LUAD), rg$rank_LUAD, ifelse(is.na(rg$jaspar_matrix), "none (no matrix in any JASPAR collection)", rg$jaspar_matrix)), "",
  "## SOX2's targets (out-edges)",
  sprintf("- %d gained and %d lost targets per comparison; LUSC and LUAD share %d gained and %d lost; r between the two out-edge profiles %s", S$targets$n_each["gained"], S$targets$n_each["lost"], S$targets$overlap_gained, S$targets$overlap_lost, f(S$targets$r_dLUSC_dLUAD)),
  sprintf("- Module overlaps at FDR < 0.05: %s", paste(sprintf("%s %s in %s (%.1f-fold, FDR %s)", mo[FDR < .05]$comparison, mo[FDR < .05]$targets, mo[FDR < .05]$module, mo[FDR < .05]$fold, fmt_p(mo[FDR < .05]$FDR)), collapse = "; ")),
  sprintf("- %s %s targets vs %s genes: OR %s (95%% CI %s-%s), FDR %s", fi$comparison, fi$targets, fi$DE, f(fi$odds_ratio), f(fi$ci_low), f(fi$ci_high), fmt_p(fi$FDR)), "",
  "## Motif scan (JASPAR 2024, p < 5e-5)",
  sprintf("- %d of the 10 predicted regulators have a JASPAR matrix; %d hits in the gene +-50 kb window, %d in the promoter, %d in ENCODE cCREs, %d in conserved elements", S$motif$n_scanned, S$motif$n_total, S$motif$in_prom, S$motif$in_ccre, S$motif$in_cons),
  sprintf("- %s (%s): %d hits", S$motif$hits$tf, S$motif$hits$region, S$motif$hits$N),
  sprintf("- %s %s: %d hits = %.1fx chance; %.0f%% in repeats (window %.0f%%, binomial p %s); top repeats %s", msum$tf, msum$matrix_id, msum$hits, msum$obs_over_exp, msum$pct_in_repeats, 100 * rep_frac, fmt_p(msum$p_repeat_enrichment), msum$top_repeats), "",
  "## Public data",
  sprintf("- cBioPortal %s: amplified %.1f%%, gained or amplified %.1f%% of %d tumours; %d mutated samples", cbs$study_id, cbs$amp_pct, cbs$gain_or_amp_pct, cbs$cna_profiled, cbs$mutated_samples),
  sprintf("- SOX2 copy number vs mRNA (Spearman), %s: rho %s, p %s", rho$study, f(rho$rho), fmt_p(rho$p)),
  sprintf("- GTEx v8 lung: median %s TPM, rank %d of %d tissues", f(gts[tissue == "Lung"]$median_tpm), match("Lung", gts$tissue), nrow(gts)))
writeLines(sm, file.path(ores, "06_sox2_summary.md"))
cat("06 finished", format(Sys.time()), "| took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); graphics.off()

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 06_sessionInfo.txt beside the other results.
sink(file.path(res, "06_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
