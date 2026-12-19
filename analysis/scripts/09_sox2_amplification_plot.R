## 09_sox2_amplification_plot.R : pan-cancer SOX2 amplification figure (deep dive, slide 14 panel C)
##
## R port of 09_sox2_amplification_plot.py, kept so the whole deep dive renders from R alone.
## The Python version is retained in the repo only as the record of what first drew the figure.
##
## Input   analysis/results/06_sox2_external/cbioportal_SOX2_amplification_by_cancer_type.csv
## Output  analysis/figures/06_sox2_amplification_pancancer.png   (13.33 x 7.5 in, 400 dpi)
##
## Run     Rscript analysis/scripts/09_sox2_amplification_plot.R
##
## The input CSV is committed. It was fetched once from cBioPortal by 06_sox2_deep_dive.R;
## the query is recorded in analysis/results/06_sox2_external/SOURCES.md. This script does not
## go to the network, so it reproduces the figure from the repo alone.

suppressPackageStartupMessages({ library(ggplot2) })

base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280")
res  <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
cat("09 started", format(Sys.time()), "\n")

## ---- 1. data ------------------------------------------------------------------------------------
d <- read.csv(file.path(res, "06_sox2_external/cbioportal_SOX2_amplification_by_cancer_type.csv"))
stopifnot(all(c("code", "profiled", "pct_amplified", "pct_gain_or_amp") %in% names(d)))
d <- d[order(-d$pct_amplified), ]
N_SHOW <- 20
omitted <- d[-seq_len(N_SHOW), ]
cat(nrow(d), "TCGA PanCancer Atlas cohorts with a CNA profile; showing the top", N_SHOW, "\n")
cat("omitted:", paste(omitted$code, collapse = ", "),
    "- max amplified among them:", max(omitted$pct_amplified), "%\n")
top <- d[seq_len(N_SHOW), ]

SHORT <- c(LUSC = "Lung squamous", OV = "Ovarian serous", ESCA = "Oesophageal",
           HNSC = "Head & neck sq.", CESC = "Cervical sq.", GBM = "Glioblastoma",
           BLCA = "Bladder", BRCA = "Breast", PAAD = "Pancreatic", LUAD = "Lung adeno.",
           KIRC = "Kidney clear", PRAD = "Prostate", LGG = "Glioma (LGG)", LIHC = "Liver",
           SARC = "Sarcoma", KIRP = "Kidney papillary", SKCM = "Melanoma",
           ACC = "Adrenocortical", CHOL = "Bile duct", COADREAD = "Colorectal")
stopifnot(all(top$code %in% names(SHORT)))

FOCAL <- "#D55E00"; SQ <- "#E8A87C"; LUAD_C <- "#0072B2"; OTHER <- "#BFBFBF"; PALE_TXT <- "#9A6A3A"
SQUAM <- c("LUSC", "HNSC", "CESC")
top$colour <- ifelse(top$code == "LUSC", FOCAL,
              ifelse(top$code %in% SQUAM, SQ, ifelse(top$code == "LUAD", LUAD_C, OTHER)))
top$label <- sprintf("%s  (%d)", SHORT[top$code], top$profiled)
top$y     <- rev(seq_len(nrow(top)))          # highest amplification at the top

## ---- 2. figure ----------------------------------------------------------------------------------
# Methods: 06_sox2_amplification_pancancer.png
# 1. Data: SOX2 discrete copy-number (GISTIC) calls for all 25 TCGA PanCancer Atlas 2018 studies
#    carrying a CNA profile, fetched from cBioPortal (query in SOURCES.md).
# 2. Each bar is a share of that study's profiled samples: solid = amplification,
#    pale = gain or amplification.
# 3. Sorted by amplification share; the top 20 of 25 are drawn. The five omitted
#    (DLBC, KICH, LAML, MESO, PCPG) all have 0% amplified.
# 4. Colour marks lung squamous (focal), the other squamous cohorts, and lung adenocarcinoma;
#    every other cohort is grey.
# 5. The two series are direct-labelled in the blank row above the top bar instead of a legend box.
ytop <- max(top$y)                # the highest bar; the labels go in the blank row above it
hdr_y <- ytop + 1.42
a0 <- top$pct_amplified[1]; g0 <- top$pct_gain_or_amp[1]
hdr <- data.frame(x = c(a0 / 2, (a0 + g0) / 2), lab = c("amplified", "gained or amplified"),
                  col = c(FOCAL, PALE_TXT), bold = c(TRUE, FALSE))
val <- top[top$code %in% c("LUSC", "LUAD"), ]

p <- ggplot(top, aes(y = y)) +
  geom_col(aes(x = pct_gain_or_amp), fill = top$colour, alpha = 0.26, width = 0.76,
           orientation = "y", position = "identity") +
  geom_col(aes(x = pct_amplified),   fill = top$colour,               width = 0.76,
           orientation = "y", position = "identity") +
  geom_text(data = val, aes(x = pct_amplified + 1.6, label = sprintf("%.0f%%", pct_amplified)),
            hjust = 0, size = 20 / .pt, fontface = "bold", colour = val$colour) +
  geom_segment(data = hdr, aes(x = x, xend = x, y = ytop + 0.96, yend = ytop + 0.55),
               colour = hdr$col, linewidth = 0.45) +
  geom_text(data = hdr, aes(x = x, y = hdr_y, label = lab), colour = hdr$col,
            fontface = ifelse(hdr$bold, "bold", "plain"), size = 19 / .pt) +
  scale_y_continuous(breaks = top$y, labels = top$label, expand = expansion(add = c(0.7, 1.9))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = c(0, 97), clip = "off") +
  labs(x = "Tumours carrying the alteration (%)", y = NULL,
       title = "SOX2 amplification is highest in lung squamous carcinoma",
       caption = paste0("orange = squamous cohorts,  blue = lung adenocarcinoma,  grey = all others\n",
                        "TCGA PanCancer Atlas 2018 (GISTIC calls) via cBioPortal; n in brackets.")) +
  theme_classic(base_size = 20) +
  theme(plot.title = element_text(size = 24, hjust = 0, margin = margin(b = 14)),
        plot.caption = element_text(size = 18, colour = "#5A5A5A", hjust = 0, lineheight = 1.3),
        plot.caption.position = "plot", plot.title.position = "plot",
        axis.text = element_text(size = 18, colour = "black"),
        axis.title.x = element_text(size = 24, margin = margin(t = 8)),
        panel.grid.major.x = element_line(colour = "#DDDDDD", linewidth = 0.3),
        plot.margin = margin(12, 18, 10, 12))

out <- file.path(fig, "06_sox2_amplification_pancancer.png")
ggsave(out, p, width = 13.333, height = 7.5, dpi = 400, bg = "white", limitsize = FALSE)
cat("wrote", basename(out), "\n")

cat("09 finished", format(Sys.time()), "\n")
sink(file.path(res, "09_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
