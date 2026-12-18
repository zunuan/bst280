## 06b_network_vs_expression_concordance.R : do the PANDA network and the expression data point to the same pathways? (proposal III.d)
## Pathway level: GSEA on the limma t (05a) vs GSEA on the PANDA in-degree change (05e), each tumour vs GTEx; LUAD and LUSC are never
## compared to each other here. The concordance table repeats the logic of run_3d.R (BST280_3d), so its counts match the slides.
## Added: (1) a flag for gene sets dominated by replication-dependent histone genes or HLA genes, which explain almost all disagreements;
## (2) gene-level evidence for those two families; (3) whether HLA class II tracks immune-cell content (PTPRC);
## (4) the same counts after retesting the sets fgsea left without a p-value (05f).
suppressPackageStartupMessages(library(ggplot2))
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
P <- list(fdr = 0.05, histone_regex = "^HIST[1-4]H", hla_regex = "^HLA-", hla2_regex = "^HLA-D", histone_min_frac = 0.20, hla_min_frac = 0.10,
          bottom_pct = 5, top_n = 20, immune_marker = "PTPRC")
d <- readRDS(file.path(res, "01_filtered_logtpm.rds")); genes <- d$genes; sym <- setNames(genes$gene_name, genes$ensembl)
ind <- read.csv(file.path(res, "05_PANDA_indegree.csv")); uni <- ind$ensembl

## ---- 1. concordance table (as run_3d.R) ----
keys <- c("contrast", "collection", "pathway")
a <- read.csv(file.path(res, "05_PANDA_targeting_GSEA.csv"))[c(keys, "size", "NES", "FDR")]
b <- read.csv(file.path(res, "05_GSEA_DE.csv")); b$contrast <- sub("^DE_", "", b$ranking); b <- b[b$contrast %in% c("LUAD_vs_GTEx", "LUSC_vs_GTEx"), c(keys, "size", "NES", "FDR")]
concord <- function(a, b) { g <- merge(a, b, by = keys, all = TRUE, suffixes = c("_PANDA", "_DE"))
  ok <- with(g, is.finite(NES_PANDA) & is.finite(FDR_PANDA) & is.finite(NES_DE) & is.finite(FDR_DE)); stopifnot(all(g$size_PANDA[ok] == g$size_DE[ok]))
  g$status <- "unavailable_either"
  g$status[ok] <- with(g[ok, ], ifelse(FDR_PANDA < P$fdr & FDR_DE < P$fdr, ifelse(sign(NES_PANDA) == sign(NES_DE), "both_same", "both_opposite"),
                                       ifelse(FDR_PANDA < P$fdr, "PANDA_only", ifelse(FDR_DE < P$fdr, "DE_only", "neither")))); g }
g <- concord(a, b)

## ---- 2. histone / HLA flag: share of the set's genes (within the PANDA gene universe) that are histone or HLA genes ----
gs <- readRDS(file.path(res, "05_msigdb_gene_sets.rds"))
cls <- do.call(rbind, lapply(names(gs), function(n) { pw <- split(gs[[n]]$ensembl, gs[[n]]$gs_name)
  do.call(rbind, lapply(names(pw), function(p) { s <- sym[intersect(unique(pw[[p]]), uni)]
    data.frame(collection = n, pathway = p, n_in_universe = length(s), histone_frac = if (length(s)) mean(grepl(P$histone_regex, s)) else 0,
               HLA_frac = if (length(s)) mean(grepl(P$hla_regex, s)) else 0) })) }))
cls$family <- ifelse(cls$histone_frac >= P$histone_min_frac, "histone", ifelse(cls$HLA_frac >= P$hla_min_frac, "HLA", "other"))
g <- merge(g, cls, by = c("collection", "pathway"), all.x = TRUE); g$histone_or_HLA <- g$family %in% c("histone", "HLA")
g <- g[order(g$contrast, g$collection, g$pathway), c(keys, setdiff(names(g), keys))]
write.csv(g, file.path(res, "06b_pathway_concordance.csv"), row.names = FALSE)
cat("gene sets flagged:", table(cls$family)[c("histone", "HLA")], "(histone, HLA); histone genes in universe:", sum(grepl(P$histone_regex, sym[uni])),
    " HLA genes:", sum(grepl(P$hla_regex, sym[uni])), "\n\n"); print(table(g$contrast, g$status))

## ---- 3. summary per contrast ----
summ <- function(g) do.call(rbind, lapply(split(g, g$contrast), function(z) { ok <- z$status != "unavailable_either"; zz <- z[ok, ]
  pa <- zz$FDR_PANDA < P$fdr; de <- zz$FDR_DE < P$fdr; both <- zz[pa & de, ]; ft <- fisher.test(table(pa, de))
  po <- z[z$status == "PANDA_only", ]; po <- po[order(po$FDR_PANDA, -abs(po$NES_PANDA)), ]; opp <- both[both$status == "both_opposite", ]
  data.frame(contrast = z$contrast[1], sets_with_both_results = nrow(zz), sig_PANDA = sum(pa), sig_DE = sum(de), sig_both = nrow(both),
             expected_both = sum(pa) * sum(de) / nrow(zz), odds_ratio = unname(ft$estimate), fisher_p = ft$p.value,
             same_direction = sum(both$status == "both_same"), opposite = nrow(opp), agreement = mean(both$status == "both_same"),
             opposite_PANDA_neg_DE_pos = sum(opp$NES_PANDA < 0 & opp$NES_DE > 0), opposite_histone_or_HLA = sum(opp$histone_or_HLA),
             sig_both_excl_hh = sum(!both$histone_or_HLA), same_direction_excl_hh = sum(both$status == "both_same" & !both$histone_or_HLA),
             agreement_excl_hh = mean(both$status[!both$histone_or_HLA] == "both_same"),
             PANDA_only = nrow(po), PANDA_only_histone_or_HLA = sum(po$histone_or_HLA), PANDA_only_top_n = min(P$top_n, nrow(po)),
             PANDA_only_top_n_histone_or_HLA = sum(head(po$histone_or_HLA, P$top_n))) }))
s1 <- summ(g); write.csv(s1, file.path(res, "06b_concordance_summary.csv"), row.names = FALSE); cat("\n"); print(t(s1), digits = 4)
cat("\nstrongest PANDA-only sets (by FDR, then |NES|):\n")
for (cn in unique(g$contrast)) { po <- g[g$contrast == cn & g$status == "PANDA_only", ]; po <- po[order(po$FDR_PANDA, -abs(po$NES_PANDA)), ]
  cat(cn, ":", paste0(head(po$pathway, 8), " [", head(po$family, 8), "]", collapse = "; "), "\n") }

## ---- 4. gene level: where do histone and HLA genes fall in the in-degree change, and do they change in expression? ----
gl <- do.call(rbind, lapply(c("LUAD", "LUSC"), function(s) { tt <- read.csv(file.path(res, paste0("02_limma_", s, "_vs_GTEx.csv"))); tt$ens <- sub("\\..*", "", tt$gene_id)
  fam <- ifelse(grepl(P$histone_regex, ind$gene_name), "histone", ifelse(grepl(P$hla_regex, ind$gene_name), "HLA", NA)); k <- !is.na(fam)
  data.frame(contrast = paste0(s, "_vs_GTEx"), ensembl = ind$ensembl[k], gene_name = ind$gene_name[k], family = fam[k],
             indeg_change = ind[[paste0("diff_", s, "_vs_GTEx")]][k], indeg_change_percentile = ind[[paste0("pct_", s, "_vs_GTEx")]][k],
             log2FC = tt$log2FC[match(ind$ensembl[k], tt$ens)], FDR_DE = tt$adj.P.Val[match(ind$ensembl[k], tt$ens)]) }))
write.csv(gl, file.path(res, "06b_histone_HLA_genes.csv"), row.names = FALSE)
gs2 <- aggregate(cbind(indeg_change_percentile, log2FC) ~ contrast + family, gl, median); names(gs2)[3:4] <- c("median_percentile", "median_log2FC")
gs2$n_genes <- aggregate(indeg_change_percentile ~ contrast + family, gl, length)[, 3]
gs2$frac_in_bottom_pct <- aggregate(indeg_change_percentile ~ contrast + family, gl, function(x) mean(x < P$bottom_pct))[, 3]
cat("\ngene level (percentile 0 = largest loss of incoming TF edges among", nrow(ind), "genes):\n"); print(gs2, row.names = FALSE, digits = 3)

## ---- 5. HLA class II and immune-cell content: median correlation of each HLA-D gene with PTPRC, per group ----
X <- d$X; grp <- as.character(d$meta$group); h2 <- genes$gene_id[grepl(P$hla2_regex, genes$gene_name)]; pt <- genes$gene_id[genes$gene_name == P$immune_marker]
imm <- do.call(rbind, lapply(c("GTEx", "LUAD", "LUSC"), function(s) data.frame(group = s, n_HLA_II_genes = length(h2),
  median_cor_HLAII_vs_PTPRC = median(sapply(h2, function(k) cor(X[k, grp == s], X[pt, grp == s]))))))
imm$PTPRC_log2FC_vs_GTEx <- c(NA, sapply(c("LUAD", "LUSC"), function(s) { tt <- read.csv(file.path(res, paste0("02_limma_", s, "_vs_GTEx.csv"))); tt$log2FC[tt$gene_name == P$immune_marker] }))
write.csv(imm, file.path(res, "06b_HLAII_immune_correlation.csv"), row.names = FALSE); cat("\n"); print(imm, row.names = FALSE, digits = 3)

## ---- 6. sensitivity: the same counts after retesting the sets without a p-value (05f) ----
rr <- read.csv(file.path(res, "05_GSEA_missing_sets_rerun.csv"))
fin <- function(m) { x <- rr[rr$method == m, ]; data.frame(contrast = x$contrast, collection = x$collection, pathway = x$pathway, size = x$size, NES = x$NES_final, FDR = x$FDR_final) }
g2 <- merge(concord(fin("PANDA"), fin("DE")), cls, by = c("collection", "pathway"), all.x = TRUE); g2$histone_or_HLA <- g2$family %in% c("histone", "HLA")
s2 <- summ(g2); s2$unavailable <- as.vector(table(g2$contrast[g2$status == "unavailable_either"])[s2$contrast])
s1$unavailable <- as.vector(table(g$contrast[g$status == "unavailable_either"])[s1$contrast])
sens <- rbind(cbind(version = "original", s1), cbind(version = "missing_sets_retested", s2))
write.csv(sens, file.path(res, "06b_concordance_sensitivity.csv"), row.names = FALSE)
cat("\nsensitivity (05f):\n"); print(t(sens[, c("version", "contrast", "unavailable", "sig_both", "same_direction", "opposite", "agreement", "opposite_histone_or_HLA",
                                                 "agreement_excl_hh", "PANDA_only", "PANDA_only_histone_or_HLA", "PANDA_only_top_n_histone_or_HLA")]), digits = 4)

## ---- figures ----
dir.create(fig, showWarnings = FALSE)
bb <- g[g$status %in% c("both_same", "both_opposite"), ]; bb$colour <- ifelse(bb$histone_or_HLA, "histone or HLA set", sub("_vs_GTEx", "", bb$contrast))
p1 <- ggplot(bb, aes(NES_DE, NES_PANDA, colour = colour)) + geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(alpha = 0.75, size = 1.6) + facet_wrap(~sub("_vs_GTEx", " vs GTEx", contrast)) +
  scale_colour_manual(values = c(LUAD = "#3B7DD8", LUSC = "#E08E2B", "histone or HLA set" = "#7B3FA0"), name = NULL) +
  labs(x = "NES, expression ranking (limma t)", y = "NES, network ranking (PANDA in-degree change)", title = "Gene sets significant in both rankings (FDR < 0.05)") +
  theme_minimal(11) + theme(legend.position = "bottom")
ggsave(file.path(fig, "06b_concordance_scatter.png"), p1, width = 9, height = 4.8, dpi = 200)
ag <- rbind(data.frame(contrast = s1$contrast, set = "all gene sets", agreement = s1$agreement), data.frame(contrast = s1$contrast, set = "without histone / HLA sets", agreement = s1$agreement_excl_hh))
p2 <- ggplot(ag, aes(sub("_vs_GTEx", "", contrast), 100 * agreement, fill = set)) + geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * agreement)), position = position_dodge(0.75), vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = c("all gene sets" = "grey75", "without histone / HLA sets" = "grey35"), name = NULL) + coord_cartesian(ylim = c(0, 105)) +
  labs(x = NULL, y = "same direction (%)", title = "Direction agreement among sets significant in both") + theme_minimal(11) + theme(legend.position = "bottom")
ggsave(file.path(fig, "06b_concordance_agreement.png"), p2, width = 5.5, height = 4.5, dpi = 200)
gl$row <- paste(sub("_vs_GTEx", "", gl$contrast), gl$family)
p3 <- ggplot(gl, aes(indeg_change_percentile, row, colour = family)) + annotate("rect", xmin = 0, xmax = P$bottom_pct, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_point(shape = "|", size = 7) + scale_colour_manual(values = c(histone = "#7B3FA0", HLA = "#B86BD0"), guide = "none") + scale_x_continuous(limits = c(0, 100)) +
  labs(x = "percentile of in-degree change among all genes (0 = largest loss of incoming TF edges)", y = NULL,
       title = "Histone and HLA genes sit at the bottom of the network ranking (shaded: bottom 5%)") + theme_minimal(11)
ggsave(file.path(fig, "06b_histone_HLA_barcode.png"), p3, width = 9, height = 3.2, dpi = 200)
