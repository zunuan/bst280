## 12_cnv_driver_ranking.R : rank the canonical CNV driver genes by how often they are amplified
##                           or deleted across tumours, and place SOX2 among them
##
## Answers the question behind slide 14: SOX2 is a copy-number driver, but how big a one?
## No figure: the deliverable is a ranked table.
##
## Input   analysis/results/06_sox2_external/cnv_driver_genes_pancancer.csv
##           78 canonical CNV driver genes x 2 cBioPortal cohorts, fetched once by the deep dive;
##           the query and the gene list's provenance are in 06_sox2_external/SOURCES.md.
## Output  analysis/results/12_cnv_driver_ranking.csv       (one row per gene, ranked)
##         analysis/results/12_cnv_driver_ranking.md        (the two top-20 lists, for the slides)
##
## Run     Rscript analysis/scripts/12_cnv_driver_ranking.R
##
## Which cohort to rank on
##   msk_impact_2017 (n = 10,945) is a targeted panel: a gene that is not on the panel comes back
##   with 0 of everything, which would read as "never altered". pancan_pcawg_2020 (n = 2,703) is
##   whole-genome, so every gene is measured in every sample. The ranking therefore uses PCAWG;
##   MSK is carried along as a second column and the off-panel genes are flagged, not dropped.

base <- Sys.getenv("BST280_BASE", "/PHShome_actual/z/za145/bst280")
res  <- file.path(base, "analysis/results")
cat("12 started", format(Sys.time()), "\n")

d <- read.csv(file.path(res, "06_sox2_external/cnv_driver_genes_pancancer.csv"))
cat("genes:", nrow(d), "| classes:", paste(sort(unique(d$class)), collapse = ", "), "\n")

## ---- 1. flag the genes MSK-IMPACT does not carry -------------------------------------------------
d$off_panel_msk <- d$msk_impact_2017_amp == 0 & d$msk_impact_2017_del == 0
cat("returning 0 in MSK-IMPACT (not on the panel):", sum(d$off_panel_msk), "genes:",
    paste(d$gene[d$off_panel_msk], collapse = ", "), "\n")

## ---- 2. rank within each class on the whole-genome cohort ---------------------------------------
d$pcawg_pct <- ifelse(d$class == "amplified", d$pancan_pcawg_2020_amp_pct, d$pancan_pcawg_2020_del_pct)
d$msk_pct   <- ifelse(d$class == "amplified", d$msk_impact_2017_amp_pct,   d$msk_impact_2017_del_pct)
d <- d[order(d$class, -d$pcawg_pct), ]
d$rank_in_class <- ave(d$pcawg_pct, d$class, FUN = function(x) rank(-x, ties.method = "min"))

keep <- c("gene", "class", "rank_in_class", "pcawg_pct", "msk_pct", "off_panel_msk",
          "pancan_pcawg_2020_amp", "pancan_pcawg_2020_del",
          "msk_impact_2017_amp", "msk_impact_2017_del")
write.csv(d[, keep], file.path(res, "12_cnv_driver_ranking.csv"), row.names = FALSE)

## ---- 3. where SOX2 lands -------------------------------------------------------------------------
s <- d[d$gene == "SOX2", ]
stopifnot(nrow(s) == 1)
cat(sprintf("\nSOX2: %s in %.1f%% of PCAWG whole genomes - rank %d of %d %s drivers\n",
            s$class, s$pcawg_pct, s$rank_in_class, sum(d$class == s$class), s$class))

## ---- 4. the two lists, written out for the slides ------------------------------------------------
fmt <- function(cls, n = 20) {
  x <- head(d[d$class == cls, ], n)
  paste(sprintf("%2d. %-9s %5.1f%%%s", x$rank_in_class, x$gene, x$pcawg_pct,
                ifelse(x$off_panel_msk, "   (not on the MSK-IMPACT panel)", "")), collapse = "\n")
}
md <- c("# Canonical CNV driver genes, ranked",
        "",
        sprintf("Share of tumours carrying the alteration in pancan_pcawg_2020 (n = %s whole genomes).",
                format(2703, big.mark = ",")),
        "MSK-IMPACT is a targeted panel, so it is not used for ranking; see the script header.",
        "", "## Most often amplified", "", "```", fmt("amplified"), "```",
        "", "## Most often deleted", "", "```", fmt("deleted"), "```",
        "", sprintf("SOX2 is %s in %.1f%% of tumours, rank %d of %d amplification drivers.",
                    s$class, s$pcawg_pct, s$rank_in_class, sum(d$class == "amplified")))
writeLines(md, file.path(res, "12_cnv_driver_ranking.md"))

cat("\n-- most often amplified --\n"); cat(fmt("amplified", 15), "\n")
cat("\n-- most often deleted --\n");   cat(fmt("deleted", 11), "\n")

cat("\n12 finished", format(Sys.time()), "\n")
sink(file.path(res, "12_sessionInfo.txt")); print(sessionInfo()); sink()
