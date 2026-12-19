## 07_sox2_slides.R : two slide-ready figures for the SOX2 deep dive (proposal section IV).
## Sized for a 16:9 slide (13.33 x 7.5 in); smallest text 18 pt, so each panel carries few elements.
## Reads only files written by 06_sox2_deep_dive.R and the committed public data in 06_sox2_external/.
## Run: BST280_BASE=<repo> Rscript analysis/scripts/07_sox2_slides.R > analysis/results/07_sox2_slides_log.txt
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280"); res <- file.path(base, "analysis/results")
out <- Sys.getenv("BST280_OUT", base); ores <- file.path(out, "analysis/results"); ofig <- file.path(out, "analysis/figures")
ext <- file.path(res, "06_sox2_external"); dir.create(ofig, recursive = TRUE, showWarnings = FALSE)
P <- list(tss = 181711925L, prom = c(181710925L, 181712425L), win = c(181661925L, 181764436L))
col <- c(GTEx = "#8C8C8C", LUAD = "#0072B2", LUSC = "#D55E00")
S18 <- 18; S20 <- 20; S23 <- 23                                   # three sizes; smallest 18 pt
theme_set(theme_classic(base_size = S20) + theme(
  axis.text = element_text(size = S18, colour = "black"), axis.title = element_text(size = S20),
  legend.text = element_text(size = S18), legend.title = element_blank(),
  plot.title = element_text(size = S20, face = "bold", hjust = 0), plot.title.position = "plot",
  plot.subtitle = element_text(size = S18, colour = "grey30"),
  strip.background = element_blank(), strip.text = element_text(size = S18, hjust = .5),
  plot.tag = element_text(size = S23, face = "bold"), legend.key.size = unit(6, "mm"), legend.background = element_blank()))
sv <- function(p, name, w = 13.33, h = 7.5) { ggsave(file.path(ofig, name), p, width = w, height = h, dpi = 300, bg = "white"); cat("figure:", name, w, "x", h, "in\n") }
cat("07 started", format(Sys.time()), "\n")

## ---------------------------------------------------------------- SLIDE 1
ex <- fread(file.path(res, "06_sox2_expression_per_sample.csv")); ex[, group := factor(group, c("GTEx", "LUAD", "LUSC"))]
es <- fread(file.path(res, "06_sox2_expression_summary.csv")); n <- setNames(es$n, es$group); fc <- setNames(es$fold, es$group)
lab <- c(GTEx = sprintf("normal lung\nn = %d", n["GTEx"]), LUAD = sprintf("LUAD\nn = %d", n["LUAD"]), LUSC = sprintf("LUSC\nn = %d", n["LUSC"]))
ann <- data.table(group = factor(c("LUAD", "LUSC"), c("GTEx", "LUAD", "LUSC")), y = c(6.4, 7.6), t = c("3.8x", "38x"))
p1a <- ggplot(ex, aes(group, y)) +
  geom_violin(aes(fill = group), colour = NA, alpha = .35, scale = "width", width = .85) +
  geom_jitter(aes(colour = group), width = .14, height = 0, size = .3, alpha = .3, stroke = 0) +
  geom_boxplot(width = .16, outlier.shape = NA, fill = "white", colour = "black", linewidth = .5) +
  geom_text(data = ann, aes(group, y, label = t, colour = group), size = S20 / .pt, fontface = "bold") +
  scale_fill_manual(values = col, guide = "none") + scale_colour_manual(values = col, guide = "none") +
  scale_x_discrete(labels = lab) + scale_y_continuous(limits = c(0, 8.2), breaks = seq(0, 8, 2)) +
  labs(x = NULL, y = "log2(TPM + 1)", title = "Switched on in LUSC",
       subtitle = "fold change vs normal lung, FDR < 1e-50")

cb <- fread(file.path(ext, "cbioportal_SOX2_cna_mrna_per_sample.csv"))[!is.na(alteration) & !is.na(mrna_rsem)]
cb[, `:=`(y = log2(mrna_rsem + 1), study = factor(fifelse(grepl("^lusc", study_id), "LUSC", "LUAD"), c("LUSC", "LUAD")),
          cna = factor(alteration_label, c("deep_deletion", "shallow_deletion", "diploid", "gain", "amplification"),
                       c("loss", "loss", "2n", "gain", "amp")))]
sm <- cb[, .(rho = suppressWarnings(cor(alteration, y, method = "spearman")), pct = 100 * mean(alteration == 2)), by = study]
fl <- setNames(sprintf("%s:  %.0f%% amplified", sm$study, sm$pct), sm$study)
p1b <- ggplot(cb, aes(cna, y, colour = study)) +
  geom_jitter(width = .17, height = 0, size = .3, alpha = .3, stroke = 0) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "black", width = .5, linewidth = .5) +
  facet_wrap(~study, labeller = labeller(study = fl)) +
  scale_colour_manual(values = col, guide = "none") + scale_y_continuous(breaks = seq(0, 15, 5)) +
  scale_x_discrete(expand = expansion(add = .75)) +
  labs(x = "SOX2 copy number in TCGA", y = "log2(RSEM + 1)", title = "Because 3q26.33 is amplified",
       subtitle = sprintf("mRNA tracks copy number: rho %.2f vs %.2f",
                          sm$rho[sm$study == "LUSC"], sm$rho[sm$study == "LUAD"]))

## mechanism schematic: three steps, left to right, one column each
hd  <- function(x, t) annotate("text", x = x, y = 99, label = t, size = S20 / .pt, fontface = "bold", hjust = .5)
cap <- function(x, t) annotate("text", x = x, y = 23, label = t, size = S18 / .pt, colour = "grey30", hjust = .5, lineheight = 1)
bx  <- function(x0, x1, y0, y1, fill, lab, lcol = "white", sz = S18) list(
  annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill, colour = NA),
  annotate("text", x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = lab, colour = lcol, size = sz / .pt, fontface = "bold"))
d1 <- data.table(x = seq(14, 86, length.out = 300)); d1[, y := 52 - 13 * exp(-((x - 50) / 12)^2)]
p1c <- ggplot() +
  annotate("segment", x = 100, xend = 100, y = 12, yend = 94, colour = "grey85", linewidth = .8) +
  annotate("segment", x = 200, xend = 200, y = 12, yend = 94, colour = "grey85", linewidth = .8) +
  hd(50, "1.  Binds and bends DNA") +
  geom_line(data = d1, aes(x, y), colour = "grey45", linewidth = 2.6, lineend = "round") +
  bx(34, 66, 64, 80, "#56B4E9", "HMG box") +
  annotate("text", x = 50, y = 87, label = "aa 40 to 110", size = S18 / .pt, colour = "grey30") +
  annotate("segment", x = 50, xend = 50, y = 62, yend = 44, linewidth = 1, colour = "#56B4E9",
           arrow = arrow(length = unit(3, "mm"), type = "closed")) +
  cap(50, "minor-groove contact,\nbends the helix ~70 deg") +
  hd(150, "2.  Switches partner") +
  bx(110, 142, 72, 88, "#999999", "OCT4") +
  annotate("text", x = 126, y = 66, label = "stem cells", size = S18 / .pt, colour = "grey35") +
  bx(158, 190, 72, 88, "#CC79A7", "p63") +
  annotate("text", x = 176, y = 66, label = "squamous", size = S18 / .pt, colour = "grey35") +
  annotate("text", x = 150, y = 81, label = "→", size = (S23 + 8) / .pt, colour = "grey40") +
  bx(128, 172, 42, 58, "#56B4E9", "SOX2") +
  annotate("segment", x = 124, xend = 136, y = 62, yend = 59, linewidth = 1, colour = "grey70", linetype = "22") +
  annotate("segment", x = 176, xend = 164, y = 62, yend = 59, linewidth = 1, colour = "#CC79A7") +
  cap(150, "no OCT4 in LUSC; p63 sits\n~25 bp away, 2,426 sites") +
  hd(250, "3.  Drives the programme") +
  bx(208, 244, 80, 94, "#E69F00", "PKC-iota") +
  annotate("segment", x = 245, xend = 256, y = 87, yend = 87, linewidth = 1.1, colour = "#E69F00",
           arrow = arrow(length = unit(3, "mm"), type = "closed")) +
  annotate("text", x = 276, y = 87, label = "P on T118", size = S18 / .pt, colour = "#8a6100", fontface = "bold") +
  bx(206, 294, 56, 72, "#009E73", "HHAT  >  Hedgehog") +
  bx(206, 294, 38, 54, "#009E73", "ETV4") +
  annotate("segment", x = 250, xend = 250, y = 78, yend = 74, linewidth = 1, colour = "grey45",
           arrow = arrow(length = unit(2.6, "mm"), type = "closed")) +
  cap(250, "stem-like state; needs\nETV4 to survive") +
  coord_cartesian(xlim = c(0, 300), ylim = c(8, 108), expand = FALSE) +
  theme_void(base_size = S20) + theme(plot.margin = margin(2, 2, 2, 2))
# Methods: 07_slide1_sox2_what_and_why.png
# 1. a: recount3 log2(TPM+1), one point per sample (01); fold changes and FDRs from 02's limma-trend contrasts against GTEx lung.
# 2. b: TCGA PanCancer Atlas LUSC and LUAD from cBioPortal: GISTIC copy-number call and RNA-seq V2 RSEM per tumour; Spearman rho of the call against log2(RSEM+1); the two deletion classes are drawn as one.
# 3. c: schematic drawn by hand from the cited papers, not from data. HMG-box position from InterPro (IPR009071); the partner switch, the ~25 bp spacing, the 2,426 co-occupied regions and the ETV4 dependency from Watanabe 2014 (JCI); T118 phosphorylation and the HHAT link from Justilien 2014 (Cancer Cell); the ~70 degree bend is the established value for SOX HMG boxes.
p1 <- ((p1a | p1b) / p1c) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a", title = "SOX2: a 3q26.33 lineage oncogene, specific to lung squamous carcinoma",
                  theme = theme(plot.title = element_text(size = S23, face = "bold", hjust = 0)))
sv(p1, "07_slide1_sox2_what_and_why.png")

## ---------------------------------------------------------------- SLIDE 2
kb <- function(x) (x - P$tss) / 1e3
xw <- kb(P$win)
ub    <- fread(file.path(ext, "unibind_SOX2_selfbinding_sites.csv"))
uball <- fread(file.path(ext, "unibind_robust_gene+-50kb.csv"))
ccre  <- fread(file.path(ext, "ucsc_encodeCcreCombined_gene+-50kb.csv"))[, .(s = chromStart + 1L, e = chromEnd, cls = ucscLabel)]
hits  <- fread(file.path(res, "06_sox2_motif_hits.csv"))
ub[, squam := fifelse(grepl("hnsc|kyse|^tt$", cell_line, ignore.case = TRUE), "squamous", "other")]
pb  <- annotate("rect", xmin = kb(P$prom[1]), xmax = kb(P$prom[2]), ymin = -Inf, ymax = Inf, fill = "#FFD966", alpha = .55)
lft <- function(t) annotate("text", x = xw[1] + 1, y = 1.50, label = t, hjust = 0, vjust = 1, size = S18 / .pt, fontface = "bold")
base_trk <- function(p) p + coord_cartesian(xlim = xw, expand = FALSE) +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), plot.margin = margin(2, 6, 2, 6)) + labs(x = NULL, y = NULL)
ccre[, enh := cls %in% c("enhP", "enhD")]
g1 <- base_trk(ggplot(ccre) + pb +
  geom_rect(aes(xmin = kb(s), xmax = kb(e), ymin = .25, ymax = .85, fill = enh)) +
  scale_fill_manual(values = c("TRUE" = "#FFA700", "FALSE" = "#D7191C"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.6))) +
  lft("ENCODE regulatory elements:  promoter-like (red), enhancer-like (orange)")
g2 <- base_trk(ggplot(ub) + pb +
  geom_point(aes(kb(start), .5, colour = squam), size = 4.6, alpha = .9) +
  scale_colour_manual(values = c(squamous = "#D55E00", other = "#8C8C8C"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.6))) +
  lft("SOX2 binds its own locus: 39 ChIP-seq sites, 23 of them in squamous lines (orange)")
hb <- hits[, .(n = .N), by = .(bin = floor((start - P$win[1]) / 2500))]
g3 <- ggplot(hb) + pb + geom_col(aes(kb(P$win[1] + bin * 2500 + 1250), n), width = 2.5, fill = "grey55") +
  coord_cartesian(xlim = xw, expand = FALSE) +
  scale_y_continuous(breaks = c(0, 40), limits = c(0, max(hb$n) * 1.75)) +
  theme(plot.margin = margin(2, 6, 2, 6), axis.title.y = element_blank()) +
  labs(x = "distance from the SOX2 TSS (kb)          yellow band = promoter") +
  annotate("text", x = xw[1] + 1, y = max(hb$n) * 1.70, hjust = 0, vjust = 1, size = S18 / .pt, fontface = "bold",
           label = "our predicted-regulator motif hits per 2.5 kb: none confirmed by ChIP-seq")
p2a <- wrap_elements(full = (g1 / g2 / g3) + plot_layout(heights = c(1, 1, 1.4)))

reg <- fread(file.path(res, "06_sox2_panda_regulators.csv"))[predicted_regulator == TRUE]
rl <- melt(reg[, .(tf, LUSC = d_LUSC, LUAD = d_LUAD)], id.vars = "tf", variable.name = "grp", value.name = "d")
rl[, tf := factor(tf, rev(reg[order(-d_LUSC)]$tf))]
p2b <- ggplot(rl, aes(d, tf)) + geom_vline(xintercept = 0, linewidth = .4, colour = "grey55") +
  geom_line(aes(group = tf), colour = "grey78", linewidth = 1) + geom_point(aes(colour = grp), size = 3.8) +
  scale_colour_manual(values = col) + scale_x_continuous(breaks = c(-3, -2, -1, 0, 1, 2)) +
  theme(legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0), axis.text.y = element_text(size = S18)) +
  labs(x = "change in PANDA edge to SOX2 vs normal lung", y = NULL, title = "Its 10 predicted regulators flip sign")

fi <- fread(file.path(res, "06_sox2_targets_vs_DEGs.csv"))[targets == "gained"]
fi[, `:=`(grp = sub(" .*", "", comparison),
          lab = factor(paste0(sub(" vs GTEx", "", comparison), ",  vs ", DE, "-regulated"),
                       c("LUAD,  vs down-regulated", "LUAD,  vs up-regulated", "LUSC,  vs down-regulated", "LUSC,  vs up-regulated")))]
p2c <- ggplot(fi, aes(odds_ratio, lab, colour = grp)) +
  geom_vline(xintercept = 1, linewidth = .4, colour = "grey55") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 1, orientation = "y") +
  geom_point(size = 3.8) + scale_x_log10(breaks = c(.03, .1, .3, 1, 3)) +
  scale_colour_manual(values = col, guide = "none") + theme(axis.text.y = element_text(size = S18)) +
  labs(x = "odds ratio (95% CI), log scale", y = NULL, title = "The genes it gains are the tumour's up-genes")
# Methods: 07_slide2_sox2_where_it_acts.png
# 1. a: ENCODE cCREs from the UCSC Genome Browser (hg38); SOX2's own binding sites are UniBind Robust ChIP-seq calls in this window, one point per distinct position, coloured by whether the dataset's cell line is a squamous carcinoma line; the bottom track counts this project's JASPAR 2024 motif hits (p < 5e-5) for the five predicted regulators JASPAR covers, per 2.5 kb.
# 2. a, bottom track label: from 06c and results/06_sox2_regulator_evidence.csv, not computed here. Only IRF1, ZNF22 and ZNF418 have public binding data (UniBind or GEO; none in lung) and none binds at the SOX2 promoter or on these motif hits; the other 7 have no binding data.
# 3. b: PANDA edge weight from each predicted regulator to SOX2 (04), tumour minus GTEx lung.
# 4. c: Fisher's exact odds ratio, with 95% CI, of SOX2's gained targets (top 5% of out-edge change) against 02's up- and down-regulated calls in the same comparison; universe = the 16,195 PANDA genes.
p2 <- (p2a / (p2b | p2c)) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
    title = "Where SOX2 acts: its own locus, and a network that flips between subtypes",
    theme = theme(plot.title = element_text(size = S23, face = "bold", hjust = 0)))
sv(p2, "07_slide2_sox2_where_it_acts.png")

nums <- list(fold = fc, n = n, cbio = sm, ub_sites = nrow(ub), ub_squam = ub[, sum(squam == "squamous")],
             ub_ccre = ub[, sum(in_cCRE)], ub_cons = ub[, sum(in_cons)], ub_prom = ub[, sum(in_promoter)],
             prom_factors = uball[(end > P$prom[1] - 1) & (start < P$prom[2]), uniqueN(tf_name)],
             prom_sites = uball[(end > P$prom[1] - 1) & (start < P$prom[2]), .N], fisher = fi)
saveRDS(nums, file.path(ores, "07_slide_numbers.rds"))
print(nums[c("ub_sites", "ub_squam", "ub_ccre", "ub_cons", "ub_prom", "prom_factors", "prom_sites")])
cat("07 finished", format(Sys.time()), "\n"); graphics.off()

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 07_sessionInfo.txt beside the other results.
sink(file.path(res, "07_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
