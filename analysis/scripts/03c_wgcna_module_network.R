## 03c_wgcna_module_network.R : gene co-expression network graph of WGCNA module hub genes, LUAD and LUSC (proposal III.a, visualisation only)
## Nodes = top hub genes per non-grey module (by kME); edges = signed TOM recomputed with the exact 03b network parameters.
suppressPackageStartupMessages({ library(WGCNA); library(igraph); library(ggraph); library(ggplot2) }); options(stringsAsFactors = FALSE); enableWGCNAThreads(2)
cor <- WGCNA::cor
base <- "/PHShome_actual/z/za145/bst280"; res <- file.path(base, "analysis/results"); fig <- file.path(base, "analysis/figures")
o <- readRDS(file.path(res, "03_wgcna_objects.rds")); P <- o$params
V <- list(n_per_module = 10, k_neighbours = 4, seed = 280)   # graph display choices: 10 top-kME genes per module; each gene keeps its 4 strongest TOM edges
d <- readRDS(file.path(res, "01_filtered_logtpm.rds"))
ev <- read.csv(file.path(res, "05_module_comparison_evidence.csv"))
pw <- setNames(tolower(gsub("_", " ", ev$top_pathway)), ev$module)
plots <- list(); edges_all <- list()
for (s in c("LUAD", "LUSC")) { t <- o$tab[[s]]; g <- t$gene_id
  Xs <- t(d$X[g, d$meta$group == s])
  TOM <- TOMsimilarityFromExpr(Xs, power = P$power[[s]], networkType = P$networkType, TOMType = P$TOMType, corType = P$corType, maxPOutliers = P$maxPOutliers, nThreads = 2, verbose = 0)
  dimnames(TOM) <- list(g, g)
  sel <- do.call(rbind, lapply(split(t[t$module != "grey", ], t$module[t$module != "grey"]), function(x) head(x[order(-x$kME), ], V$n_per_module)))
  Ts <- TOM[sel$gene_id, sel$gene_id]; diag(Ts) <- 0
  keep <- matrix(FALSE, nrow(Ts), ncol(Ts)); for (i in seq_len(nrow(Ts))) keep[i, order(-Ts[i, ])[seq_len(V$k_neighbours)]] <- TRUE
  keep <- keep | t(keep); idx <- which(keep & upper.tri(keep), arr.ind = TRUE)
  ed <- data.frame(subtype = s, from = sel$gene_id[idx[, 1]], to = sel$gene_id[idx[, 2]], from_name = sel$gene_name[idx[, 1]], to_name = sel$gene_name[idx[, 2]],
                   from_module = sel$module[idx[, 1]], to_module = sel$module[idx[, 2]], TOM = Ts[idx])
  edges_all[[s]] <- ed
  nodes <- data.frame(name = sel$gene_id, label = sel$gene_name, module = sel$module, kME = sel$kME)
  gr <- graph_from_data_frame(ed[, c("from", "to", "TOM")], directed = FALSE, vertices = nodes)
  set.seed(V$seed); lay <- create_layout(gr, layout = "fr", weights = E(gr)$TOM / max(E(gr)$TOM))
  mods <- sort(unique(nodes$module)); leg <- paste0(mods, ": ", pw[paste0(s, ":", mods)])
  within <- mean(ed$from_module == ed$to_module)
  cat(sprintf("%s: %d nodes, %d edges (%.0f%% within-module), TOM range %.3f-%.3f\n", s, nrow(nodes), nrow(ed), 100 * within, min(ed$TOM), max(ed$TOM)))
  plots[[s]] <- ggraph(lay) +
    geom_edge_link(aes(edge_alpha = TOM, edge_width = TOM), colour = "grey45", show.legend = FALSE) +
    scale_edge_alpha(range = c(0.15, 0.8)) + scale_edge_width(range = c(0.2, 1.4)) +
    geom_node_point(aes(fill = module, size = kME), shape = 21, colour = "grey20", stroke = 0.3) +
    geom_node_text(aes(label = label), size = 2.1, repel = TRUE, max.overlaps = 30, segment.size = 0.15, segment.colour = "grey60") +
    scale_fill_manual(values = setNames(mods, mods), labels = leg, name = "Module: top pathway") +
    scale_size_continuous(range = c(1.8, 5), name = "kME") +
    guides(fill = guide_legend(override.aes = list(size = 4), ncol = 1)) +
    labs(title = paste(s, "co-expression network, top", V$n_per_module, "hub genes per module"),
         subtitle = sprintf("Edges: each gene's %d strongest signed-TOM neighbours (power %d); colours are assigned per network", V$k_neighbours, P$power[[s]])) +
    theme_graph(base_family = "sans", base_size = 9) + theme(legend.text = element_text(size = 7), plot.title = element_text(size = 11)) }
write.csv(do.call(rbind, edges_all), file.path(res, "03_wgcna_module_network_edges.csv"), row.names = FALSE)
for (s in names(plots)) ggsave(file.path(fig, paste0("03_wgcna_", s, "_module_network.png")), plots[[s]], width = 11, height = 8.5, dpi = 200, bg = "white")

## ---- session record -----------------------------------------------------------------------------
## R and package versions as this script actually ran, for the methods appendix of the Quarto report
## and for renv. Added 2026-12-17; writes 03c_sessionInfo.txt beside the other results.
sink(file.path(res, "03c_sessionInfo.txt")); print(sessionInfo()); sink()
print(sessionInfo())
