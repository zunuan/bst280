## 11_ucsc_panel_crops.R : cut the UCSC Genome Browser export of the SOX2 locus into six panels
##
## Slides 15-17 of the deck show the SOX2 +-50 kb UCSC view as six bands, A to F. This script cuts
## them out of the committed PDF export so the panels are reproducible from the repo alone.
## The browser image is never redrawn, recoloured or annotated: each panel is a straight crop.
##
## Input   analysis/figures/ucsc_exports/10_ucsc_gene_50kb_final.pdf
##           the gene +-50 kb view with all 7 BST280 custom tracks in pack mode
##           (how it was made: analysis/results/06_sox2_ucsc_links.md and the track file
##            analysis/results/06_sox2_ucsc_custom_tracks.txt, written by 06_sox2_deep_dive.R)
## Output  analysis/figures/ucsc_exports/11_ucsc_A.png ... 11_ucsc_F.png
##
## Run     Rscript analysis/scripts/11_ucsc_panel_crops.R
##
## Band boundaries
##   The six bands tile the whole 836 pt page. Each boundary sits in the white gap above a track
##   group's first row; the values below were read off the PDF's own text layer (pdf_data), whose
##   left-margin track labels fall at these y positions:
##     y  90  BST280 motifs CORE / UNVALIDATED      -> B starts just above
##     y 256  BST280 UniBind SOX2 / partners        -> C
##     y 494  SOX2_gene_+-50kb, SOX2-OT, RefSeq     -> D
##     y 617  Layered H3K27Ac, ENCODE3 cCREs        -> E
##     y 808  Cons 100 Verts, RepeatMasker          -> F
##   Re-run the label dump at the bottom of this file if the export is ever replaced.

suppressPackageStartupMessages({ library(pdftools); library(png) })

base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280")
ex   <- file.path(base, "analysis/figures/ucsc_exports")
res  <- file.path(base, "analysis/results")
src  <- file.path(ex, "10_ucsc_gene_50kb_final.pdf")
cat("11 started", format(Sys.time()), "\n")
stopifnot(file.exists(src))

PAGE_H <- 836; PAGE_W <- 540                      # pt, checked below
DPI    <- 414.5                                   # gives 3028 px across the trimmed width
TRIM   <- 7.05                                    # pt cut off each side (UCSC's own page margin)

## top of each band, in points down the page; the last entry is the page foot
BANDS <- c(A = 0, B = 85.5, C = 250.7, D = 484.9, E = 598.3, F = 797.5, end = PAGE_H)
WHAT  <- c(A = "your expression data (LUSC and LUAD log2FC tracks)",
           B = "predicted regulator motifs (JASPAR CORE and UNVALIDATED)",
           C = "real ChIP-seq binding (UniBind SOX2 and partners)",
           D = "windows and genes (promoter, +-50 kb, SOX2 inside SOX2-OT)",
           E = "regulatory elements (layered H3K27ac, ENCODE3 cCREs)",
           F = "conservation and repeats (phyloP 100 vertebrates, RepeatMasker)")

ps <- pdf_pagesize(src)
stopifnot(abs(ps$width[1] - PAGE_W) < 1, abs(ps$height[1] - PAGE_H) < 1)

## ---- render once, then slice -------------------------------------------------------------------
raw <- pdf_render_page(src, page = 1, dpi = DPI, numeric = FALSE)
a   <- array(as.integer(raw), dim = dim(raw))
Wpx <- dim(a)[2]; Hpx <- dim(a)[3]
img <- array(0, c(Hpx, Wpx, 3)); for (k in 1:3) img[, , k] <- t(a[k, , ]) / 255
cat("rendered page:", Wpx, "x", Hpx, "px at", DPI, "dpi\n")

px <- function(pt) round(pt * DPI / 72)
x0 <- px(TRIM) + 1; x1 <- Wpx - px(TRIM)
cat("horizontal crop: columns", x0, "to", x1, "(", x1 - x0 + 1, "px )\n\n")

for (L in names(BANDS)[1:6]) {
  y0 <- px(BANDS[[L]]) + 1
  y1 <- min(px(BANDS[[which(names(BANDS) == L) + 1]]), Hpx)
  band <- img[y0:y1, x0:x1, , drop = FALSE]
  out  <- file.path(ex, sprintf("11_ucsc_%s.png", L))
  writePNG(band, out)
  cat(sprintf("%s  rows %5d-%5d  %d x %d px  %s\n", L, y0, y1, dim(band)[2], dim(band)[1], WHAT[[L]]))
}

## ---- track labels, for checking the boundaries if the export is replaced -------------------------
d <- pdf_data(src)[[1]]; d <- d[order(d$y, d$x), ]; lab <- d[d$x < 130, ]
lab$line <- cumsum(c(1, diff(lab$y) > 3))
ag <- aggregate(text ~ line, lab, function(z) paste(z, collapse = " "))
ag$y <- aggregate(y ~ line, lab, min)$y
write.csv(ag[, c("y", "text")], file.path(res, "11_ucsc_track_labels.csv"), row.names = FALSE)
cat("\nleft-margin track labels written to 11_ucsc_track_labels.csv (", nrow(ag), "lines )\n")

cat("11 finished", format(Sys.time()), "\n")
sink(file.path(res, "11_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
