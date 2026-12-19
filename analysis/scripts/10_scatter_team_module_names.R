## 10_scatter_team_module_names.R : redraw the differential-TF scatter with the team's module numbers
##
## Purpose
##   04b_differential_tfs.R writes 04b_scatter_LUAD_vs_LUSC_change.png, whose panel headers carry the
##   WGCNA colour names (LUSC:red, LUAD:green, ...). Slides 9-11 of the group deck name the same modules
##   LUSC-6, LUSC-9, LUSC-10, LUSC-8, LUAD-5 and LUAD-3, so the colour-named version clashed with them.
##   This script redraws the same figure with the team's numbers, and cuts the LUSC-9 panel out at slide size.
##
##   Nothing about the data or the encoding changes: same table, same axes, same colours, same labels.
##   Only the six panel headers differ. The module number <-> WGCNA colour map below was confirmed against
##   the gene counts in 03_wgcna_module_summary.csv (see README.md, "Module naming").
##
## Input   analysis/results/04b_tf_module_targeting.csv   (802 TFs x 6 modules x 2 comparisons)
## Output  analysis/figures/04b_scatter_LUAD_vs_LUSC_change_teamnames.png   (15 x 10.5 in, 200 dpi)
##         analysis/figures/04b_scatter_LUSC9_slide.png                     (13.33 x 7.5 in, 150 dpi)
##
## Run     Rscript analysis/scripts/10_scatter_team_module_names.R
##         (set BST280_BASE if the repo is not at the path below)

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })

base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280")
res  <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
t_start <- Sys.time(); cat("10 started", format(t_start), "\n")

## ---- 1. module naming ---------------------------------------------------------------------------
## WGCNA colour -> the team's module number used on slides 9-11.
TEAM <- c("LUSC:red" = "LUSC-6", "LUSC:magenta" = "LUSC-9", "LUSC:purple" = "LUSC-10",
          "LUSC:pink" = "LUSC-8", "LUAD:green" = "LUAD-5", "LUAD:brown" = "LUAD-3")
ORDER <- names(TEAM)                       # reading order of the 2 x 3 grid: four LUSC panels, then two LUAD
CMP   <- c(LUAD = "LUAD vs GTEx", LUSC = "LUSC vs GTEx")

## ---- 2. input -----------------------------------------------------------------------------------
tab <- read.csv(file.path(res, "04b_tf_module_targeting.csv"))
stopifnot(setequal(tab$module, ORDER), setequal(tab$comparison, CMP))

keep <- c("module", "tf", "delta", "member_of_this_module", "candidate")
wide <- merge(tab[tab$comparison == CMP[["LUAD"]], keep],
              tab[tab$comparison == CMP[["LUSC"]], c("module", "tf", "delta")],
              by = c("module", "tf"), suffixes = c("_LUAD", "_LUSC"))
wide <- merge(wide, setNames(tab[tab$comparison == CMP[["LUAD"]], c("module", "tf", "top20")],
                             c("module", "tf", "top20_LUAD")), by = c("module", "tf"))
wide <- merge(wide, setNames(tab[tab$comparison == CMP[["LUSC"]], c("module", "tf", "top20")],
                             c("module", "tf", "top20_LUSC")), by = c("module", "tf"))
wide$top20_LUAD[is.na(wide$top20_LUAD)] <- ""; wide$top20_LUSC[is.na(wide$top20_LUSC)] <- ""
cat("TFs per module:", unique(table(wide$module)), "\n")

wide$class <- factor(
  ifelse(wide$top20_LUAD != "" & wide$top20_LUSC != "", "top 20 in both",
  ifelse(wide$top20_LUAD != "", "top 20 in LUAD vs GTEx only",
  ifelse(wide$top20_LUSC != "", "top 20 in LUSC vs GTEx only", "not in a top 20"))),
  levels = c("top 20 in both", "top 20 in LUAD vs GTEx only", "top 20 in LUSC vs GTEx only", "not in a top 20"))

## r per module: correlation of the 802 TF changes between the two tumour types (as in 04b)
RR <- sapply(ORDER, function(m) { x <- wide[wide$module == m, ]; cor(x$delta_LUAD, x$delta_LUSC) })
NG <- sapply(ORDER, function(m) tab$n_genes[match(m, tab$module)])
TH <- sapply(ORDER, function(m) tab$theme  [match(m, tab$module)])
cat("\nmodule            team      genes       r\n")
for (m in ORDER) cat(sprintf("%-17s %-9s %5d   %+5.2f\n", m, TEAM[[m]], NG[[m]], RR[[m]]))

## two-line panel header: "LUSC-9   SOX2 / xenobiotic metabolism" / "218 genes;   r = 0.37"
hdr <- setNames(sprintf("%s   %s\n%d genes;   r = %.2f", TEAM[ORDER], TH[ORDER], NG[ORDER], RR[ORDER]), ORDER)
wide$panel <- factor(hdr[wide$module], levels = hdr[ORDER])

wide$label_type <- ifelse(wide$candidate, "candidate", ifelse(wide$member_of_this_module, "member", NA))
lab <- wide[!is.na(wide$label_type), ]

## Equal x and y limits within each panel, so the dashed y = x line reads as a true 45 degrees and
## "gained more in LUSC than in LUAD" is the half-plane above it. facet_wrap(scales = "free") would
## otherwise scale the two axes independently; geom_blank on these corners pins them together.
sq_lims <- do.call(rbind, lapply(ORDER, function(m) {
  x <- wide[wide$module == m, ]; r <- range(c(x$delta_LUAD, x$delta_LUSC)); pad <- 0.06 * diff(r)
  data.frame(module = m, panel = hdr[[m]], delta_LUAD = r + c(-pad, pad), delta_LUSC = r + c(-pad, pad))
}))
sq_lims$panel <- factor(sq_lims$panel, levels = hdr[ORDER])
CL <- c("top 20 in both" = "#6A3D9A", "top 20 in LUAD vs GTEx only" = "#E08214",
        "top 20 in LUSC vs GTEx only" = "#1B7837", "not in a top 20" = "grey75")
CAND <- "#B2182B"

## ---- 3. the six-panel figure --------------------------------------------------------------------
# Methods: 04b_scatter_LUAD_vs_LUSC_change_teamnames.png
# 1. Data: analysis/results/04b_tf_module_targeting.csv - the PANDA mean-edge-weight change of each of
#    802 TFs toward each module's genes, tumour minus GTEx.
# 2. x = change in LUAD vs GTEx, y = change in LUSC vs GTEx; one panel per unique module, axes free.
# 3. Colour = whether the TF is among the 20 most gained or 20 most lost on that module; circled = the
#    TF is itself a gene of that module; red box = one of the five deep-dive candidates.
# 4. r in each header is the Pearson correlation of the 802 TF changes between LUAD and LUSC,
#    recomputed here from the same table.
# 5. Redraw of 04b_scatter_LUAD_vs_LUSC_change.png: only the panel headers changed, from the WGCNA
#    colour names to the team's module numbers.
scatter_layer <- function(p, pt_small, pt_big, circ, member_fs, cand_fs, seg) {
  p +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(data = function(d) d[d$class == "not in a top 20", ], aes(colour = class),
               size = pt_small, alpha = 0.6) +
    geom_point(data = function(d) d[d$class != "not in a top 20", ], aes(colour = class),
               size = pt_big, alpha = 0.95) +
    geom_point(data = function(d) d[!is.na(d$label_type), ], shape = 21, size = circ,
               stroke = 0.7, fill = NA, colour = "black") +
    geom_text_repel(data = function(d) d[which(d$label_type == "member"), ], aes(label = tf),
                    size = member_fs, colour = "black", max.overlaps = Inf, min.segment.length = 0,
                    segment.size = seg, segment.colour = "grey40", box.padding = 0.45,
                    point.padding = 0.2, force = 6, max.iter = 200000, max.time = 4, seed = 280) +
    geom_label_repel(data = function(d) d[which(d$label_type == "candidate"), ], aes(label = tf),
                     size = cand_fs, fontface = "bold", colour = CAND, fill = "white", label.size = 0.2,
                     max.overlaps = Inf, min.segment.length = 0, segment.colour = CAND,
                     box.padding = 0.9, point.padding = 0.35, force = 30, force_pull = 0.25,
                     max.iter = 200000, max.time = 4, seed = 280) +
    scale_colour_manual(values = CL, name = NULL, drop = FALSE)
}

p6 <- scatter_layer(ggplot(wide, aes(delta_LUAD, delta_LUSC)), 0.7, 1.6, 2.2, 2.3, 2.7, 0.2) +
  geom_blank(data = sq_lims) +
  facet_wrap(~panel, ncol = 3, scales = "free") +
  labs(x = "Change in mean edge weight to module genes, LUAD vs GTEx",
       y = "Change in mean edge weight to module genes, LUSC vs GTEx",
       title = "Differential TF targeting of the six unique modules: LUAD change vs LUSC change",
       subtitle = paste0(
         "802 TFs per panel.  Colour = among the 20 most gained or 20 most lost TFs on that module.  ",
         "Circled and labelled = TFs that are genes of the panel's own module;  red boxes = deep-dive candidates.\n",
         "Dashed line: equal change in both tumours.  r = correlation of the 802 TF changes between LUAD ",
         "and LUSC (high r = shared tumour-vs-GTEx change; low r = subtype-specific).")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", legend.justification = "left",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8.5, hjust = 0, lineheight = 1.35),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 8.5, colour = "#4A4A4A"),
        panel.grid = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size = 2.5)))

f6 <- file.path(fig, "04b_scatter_LUAD_vs_LUSC_change_teamnames.png")
ggsave(f6, p6, width = 15, height = 10.5, dpi = 200, bg = "white")
cat("\nwrote", basename(f6), "\n")

## ---- 4. the LUSC-9 panel at slide size ----------------------------------------------------------
# Methods: 04b_scatter_LUSC9_slide.png
# 1. Same data and encoding as the figure above, restricted to the LUSC-9 (LUSC:magenta) panel.
# 2. Drawn at 13.33 x 7.5 in for a 16:9 slide, with the smallest text at 18 pt.
m9 <- "LUSC:magenta"; w9 <- wide[wide$module == m9, ]
p9 <- scatter_layer(ggplot(w9, aes(delta_LUAD, delta_LUSC)), 1.6, 3.4, 5.0, 6.2, 7.0, 0.35) +
  geom_blank(data = sq_lims[sq_lims$module == m9, ]) +
  labs(x = "Change in mean edge weight to module genes, LUAD vs GTEx",
       y = "Change in mean edge weight to module genes, LUSC vs GTEx",
       title = sprintf("%s (%s, %d genes):  SOX2 gains targeting of its own module only in LUSC",
                       TEAM[[m9]], TH[[m9]], NG[[m9]]),
       subtitle = sprintf(paste0("Each dot is one of 802 TFs.  r = %.2f between the LUAD and LUSC changes, ",
                                 "the second-lowest of the six modules.\nCircled = the TF is itself a gene of %s;  ",
                                 "red box = deep-dive candidate;  dashed line = equal change in both tumours."),
                          RR[[m9]], TEAM[[m9]])) +
  theme_bw(base_size = 18) +
  theme(legend.position = "right", legend.text = element_text(size = 18),
        plot.title = element_text(face = "bold", size = 24),
        plot.subtitle = element_text(size = 18, colour = "#5A5A5A"),
        axis.title = element_text(size = 18), axis.text = element_text(size = 18),
        panel.grid = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size = 4), ncol = 1))

f9 <- file.path(fig, "04b_scatter_LUSC9_slide.png")
ggsave(f9, p9, width = 13.333, height = 7.5, dpi = 150, bg = "white")
cat("wrote", basename(f9), "\n")

cat("\n10 finished", format(Sys.time()), "; elapsed s:",
    round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), "\n")
sink(file.path(res, "10_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
