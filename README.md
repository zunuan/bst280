# BST 280 group project — LUAD and LUSC against normal lung

TCGA lung adenocarcinoma (LUAD) and lung squamous cell carcinoma (LUSC) compared with GTEx normal
lung, through differential expression, co-expression modules and regulatory networks, ending in a
deep dive on one gene (SOX2).

Everything in `analysis/results` and `analysis/figures` is committed, so **the whole project can be
read, re-plotted and written up without re-running the slow steps.** That is what the Quarto report
is built on; see [Building the Quarto report](#building-the-quarto-report).

---

## Final report notebook

`analysis/LUAD_LUSC_GTEx_analysis.ipynb` is the full project as one executed R notebook (Introduction, Methods with
code and figures for every step, Results). `analysis/LUAD_LUSC_GTEx_analysis.html` is the same notebook rendered for
reading in a browser.

- It runs from `analysis/` with the R kernel (IRkernel) and takes about 4 minutes.
- Preprocessing, exploratory analysis, differential expression, module comparison, differential TF targeting,
  concordance and the SOX2 deep dive are computed live.
- WGCNA network construction, PANDA, over-representation and GSEA are loaded from `analysis/results/`; their code is in
  the notebook behind `RUN_HEAVY <- FALSE`.

---

## Layout

```
data/                     raw and derived data (see .gitattributes for what is tracked)
load_data.Rmd             how the recount3 data was pulled
analysis/LUAD_LUSC_GTEx_analysis.ipynb   the final report notebook (and .html)
analysis/scripts/         the pipeline, numbered in run order
analysis/results/         tables, logs, .rds objects, session records
analysis/figures/         every figure, plus ucsc_exports/ for the Genome Browser panels
analysis/env/packages.R   the full package list, for renv
```

Scripts take the repo root from the `BST280_BASE` environment variable:

```bash
export BST280_BASE=/path/to/bst280
Rscript analysis/scripts/02_differential_expression.R
```

---

## Run order

Steps 01–05 are the group pipeline; 06–12 are the SOX2 deep dive (proposal part IV).
"Heavy" means it needs the raw data and takes more than a few minutes — those steps are the reason
the results are committed.

| # | Script | Reads | Writes | Heavy |
|---|---|---|---|---|
| 01 | `01_preprocess_eda.R` | recount3 counts | `01_filtered_logtpm.rds`, PCA and heatmap figures | yes |
| 02 | `02_differential_expression.R` | 01 | `02_limma_*_vs_GTEx.csv`, `02_DEG_classification.csv`, volcanoes | yes |
| 02 | `02_plot_kmeans.R` | 01, 02 | k-means figures | |
| 02b | `02b_direct_subtype_contrast.R` | 01 | `02_limma_LUAD_vs_LUSC.csv` | |
| 03a | `03a_wgcna_soft_threshold.R` | 02 | `03_wgcna_soft_threshold.csv` | yes |
| 03b | `03b_wgcna_modules.R` | 02, 03a | `03_wgcna_*_gene_modules.csv`, dendrograms | yes |
| 03c | `03c_wgcna_module_network.R` | 03b | module-network figures | |
| 04a | `04a_panda_networks.R` | 01, 02, motif prior | `04_panda_*_regnet.rds` | yes, hours |
| 04b | `04b_differential_tfs.R` | 03b, 04a | `04b_tf_module_targeting.csv`, scatter, lollipops | yes |
| 05a–d | `05*_*.R` | 02, 03b | enrichment, module tables, preservation | |
| 06 | `06_sox2_deep_dive.R` | 01–05 + external APIs | `06_sox2_*`, `06_sox2_external/*`, UCSC track file | yes, network |
| 07 | `07_sox2_slides.R` | 06 | two composite slide figures | |
| 09 | `09_sox2_amplification_plot.R` | `06_sox2_external/` | `06_sox2_amplification_pancancer.png` | |
| 10 | `10_scatter_team_module_names.R` | `04b_tf_module_targeting.csv` | the two scatter figures with the team's module names | |
| 11 | `11_ucsc_panel_crops.R` | the UCSC PDF export | `ucsc_exports/11_ucsc_A–F.png` | |
| 12 | `12_cnv_driver_ranking.R` | `06_sox2_external/` | `12_cnv_driver_ranking.csv` and `.md` | |

Steps **09–12 need nothing but the committed files**: no raw data, no network. They are the ones
that rebuild the deep-dive figures, so they are safe to re-run any time.

Two scripts are Python and have been superseded by R:
`09_sox2_amplification_plot.py` (now `09_..._plot.R`) and `08_ucsc_sections.py` (an earlier,
annotated version of the UCSC panels, replaced by `11_ucsc_panel_crops.R`).
`06c_regulator_chip_at_sox2.py` recorded the GEO ChIP-seq lookup; its output is committed as
`06_sox2_external/geo_*.csv` and nothing downstream re-runs it.

---

## Module naming

WGCNA names modules by colour; slides 9–11 name them by number. They are the same modules — the map
was checked on the gene counts in `03_wgcna_module_summary.csv`.

| Slides | WGCNA | Genes | Theme |
|---|---|---|---|
| LUSC-6 | `LUSC:red` | 275 | keratinization / squamous differentiation |
| LUSC-8 | `LUSC:pink` | 243 | alveolar lineage / surfactant (NKX2-1) |
| LUSC-9 | `LUSC:magenta` | 218 | SOX2 / xenobiotic metabolism |
| LUSC-10 | `LUSC:purple` | 197 | chr3q genes (likely copy gain) |
| LUAD-3 | `LUAD:brown` | 659 | Rho GTPase / phosphoinositide signalling |
| LUAD-5 | `LUAD:green` | 445 | normal-lung genes (ADH1B, TCF21) |

`10_scatter_team_module_names.R` holds this map in code; change it there, not by editing figures.

---

## Which figure is on which deck slide (part IV)

| Slide | Figure | Made by |
|---|---|---|
| 13 | `04b_scatter_LUAD_vs_LUSC_change_teamnames.png` | `10_scatter_team_module_names.R` |
| 14 | `06_sox2_expression_by_group.png` | `06_sox2_deep_dive.R` |
| 14 | `06_sox2_amplification_pancancer.png` | `09_sox2_amplification_plot.R` |
| 14 | `06_sox2_cbioportal_protein.png` | `06_sox2_deep_dive.R` |
| 14 | GTEx tissue-rank dot plot | **not in this repo** — see Known gaps |
| 15 | `ucsc_exports/11_ucsc_A.png`, `11_ucsc_B.png` | `11_ucsc_panel_crops.R` |
| 16 | `ucsc_exports/11_ucsc_C.png`, `11_ucsc_D.png` | `11_ucsc_panel_crops.R` |
| 17 | `ucsc_exports/11_ucsc_E.png`, `11_ucsc_F.png` | `11_ucsc_panel_crops.R` |
| 18 | `figures/slides/slide19_what_sox2_regulates.png` | a slide composite — see Known gaps |

---

## Building the Quarto report

The report covers **part IV, the SOX2 deep dive**, and is built to render in seconds: it reads the
committed tables and shows the committed figures rather than recomputing. Nothing in it needs the
raw data, a network connection, or the HPC.

Suggested skeleton — put `analysis/report/sox2_deep_dive.qmd` beside a `_quarto.yml`:

```yaml
project:
  type: default
format:
  html:
    toc: true
    code-fold: true
    embed-resources: true
```

```r
#| label: setup
#| include: false
base <- Sys.getenv("BST280_BASE", here::here())
res  <- file.path(base, "analysis/results")
fig  <- file.path(base, "analysis/figures")
knitr::opts_chunk$set(echo = TRUE, eval = TRUE, message = FALSE, warning = FALSE)
```

Three ways to put something in the report, in order of preference:

1. **A number** — read it from the committed table so the text can never drift from the result:
   ```r
   tab <- read.csv(file.path(res, "04b_tf_module_targeting.csv"))
   sox2 <- subset(tab, tf == "SOX2" & module == "LUSC:magenta")
   ```
   then write it inline with `` `r round(sox2$z[2], 2)` `` rather than typing `5.94` into prose.
2. **A figure already in the repo** — show it and say which script made it:
   ```r
   knitr::include_graphics(file.path(fig, "06_sox2_expression_by_group.png"))
   ```
3. **Code the reader should see but that should not run** — paste the relevant block from the
   script with `#| eval: false`, so the heavy steps are documented without being executed.

For the methods appendix, read the session records rather than describing versions from memory:

```r
cat(readLines(file.path(res, "06_sessionInfo.txt")), sep = "\n")
```

---

## Package versions

`analysis/env/packages.R` lists all 22 packages the pipeline loads, with the step that needs each.
To record the versions actually installed, run this on the machine where the pipeline ran:

```r
install.packages("renv")
renv::init(bare = TRUE)
renv::snapshot(packages = renv::dependencies("analysis")$Package, prompt = FALSE)
file.rename("renv.lock", "analysis/env/renv.lock")
```

The lock file is deliberately **not** committed yet: it has to come from a real installation, and a
hand-written one would record versions nobody ever ran. Every script now also writes its own
`analysis/results/<step>_sessionInfo.txt`, so the next run of any step leaves an honest record.

---

## Known gaps

- **The GTEx tissue-rank dot plot on slide 14** (normal lung 34th of 54 tissues, LUSC tumours
  reaching 16th) exists only inside the PowerPoint. The repo has the data it was drawn from
  (`06_sox2_external/gtex_v8_SOX2_tissue_summary.csv`) and a different view of the same thing
  (`06_sox2_gtex_tissues.png`, a box plot per tissue), but not that figure or a script for it.
  Either rebuild it from the CSV or use the box plot in the report.
- **`figures/slides/*.png` are slide composites**, not analysis figures: each lays an analysis
  figure out beside text at 16:9. They were built interactively and have no script. For the report
  use the underlying figures instead — slide 18's composite is built from `06_sox2_targets.png`,
  which `06_sox2_deep_dive.R` makes.
- **`ucsc_exports/11_ucsc_A–F.png` were re-cut by `11_ucsc_panel_crops.R`** on 2026-12-17. They show
  the same six bands as the versions pasted into the deck and are sharper, but the earlier ones
  carried a faint highlight band over SOX2 that the script does not draw. If the deck is rebuilt,
  re-paste these.
- **Tumour status is confounded with study source** (TCGA vs GTEx) throughout. This is stated on
  slide 5 and belongs in the report's limitations too.
