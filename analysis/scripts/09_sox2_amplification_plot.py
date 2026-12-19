#!/usr/bin/env python3
"""Pan-cancer SOX2 amplification figure (BST 280 deep dive, backup slide).

Reads   analysis/results/06_sox2_external/cbioportal_SOX2_amplification_by_cancer_type.csv
Writes  analysis/figures/06_sox2_amplification_pancancer.png

Methods (also recorded as a comment block in the analysis cell):
 1. Data: SOX2 discrete copy-number (GISTIC) calls for all 25 TCGA PanCancer Atlas
    2018 studies carrying a CNA profile, fetched from cBioPortal (see
    06_sox2_deep_dive.R / SOURCES.md for the query).
 2. Each bar is the share of that study's profiled samples: solid = amplification,
    pale = gain or amplification.
 3. Sorted by amplification share; the top 20 of 25 are shown. The 5 omitted
    (DLBC, KICH, LAML, MESO, PCPG) all have 0% amplified.
 4. Colour marks lung squamous (focal), the other squamous cohorts, and lung
    adenocarcinoma; all others grey.

Sized 13.33 x 7.5 in (16:9 slide), smallest text 18 pt.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results" / "06_sox2_external" / "cbioportal_SOX2_amplification_by_cancer_type.csv"
OUT = ROOT / "figures" / "06_sox2_amplification_pancancer.png"

# --- style (plain matplotlib; smallest text 18 pt, three sizes only) ----------
plt.rcParams.update({
    "font.size": 20, "axes.labelsize": 24, "axes.titlesize": 24,
    "xtick.labelsize": 18, "ytick.labelsize": 18, "legend.fontsize": 18,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "standard",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

# --- data --------------------------------------------------------------------
rows = list(csv.DictReader(SRC.open()))
for r in rows:
    r["pct_amplified"] = float(r["pct_amplified"])
    r["pct_gain_or_amp"] = float(r["pct_gain_or_amp"])
    r["profiled"] = int(r["profiled"])
top = sorted(rows, key=lambda r: -r["pct_amplified"])[:20]

SHORT = {
    "LUSC": "Lung squamous", "OV": "Ovarian serous", "ESCA": "Oesophageal",
    "HNSC": "Head & neck sq.", "CESC": "Cervical sq.", "GBM": "Glioblastoma",
    "BLCA": "Bladder", "BRCA": "Breast", "PAAD": "Pancreatic",
    "LUAD": "Lung adeno.", "KIRC": "Kidney clear", "PRAD": "Prostate",
    "LGG": "Glioma (LGG)", "LIHC": "Liver", "SARC": "Sarcoma",
    "KIRP": "Kidney papillary", "SKCM": "Melanoma", "ACC": "Adrenocortical",
    "CHOL": "Bile duct", "COADREAD": "Colorectal",
}
SQUAM = {"LUSC", "HNSC", "CESC"}
FOCAL, SQ, LUAD_C, OTHER, PALE_TXT = "#D55E00", "#E8A87C", "#0072B2", "#BFBFBF", "#9A6A3A"


def colour(code):
    if code == "LUSC":
        return FOCAL
    if code in SQUAM:
        return SQ
    if code == "LUAD":
        return LUAD_C
    return OTHER


# --- figure ------------------------------------------------------------------
FW, FH = 13.33, 7.5
fig = plt.figure(figsize=(FW, FH))
ax = fig.add_axes([0.255, 0.205, 0.73, 0.68])
y = list(range(len(top)))[::-1]

for yi, r in zip(y, top):
    c = colour(r["code"])
    ax.barh(yi, r["pct_gain_or_amp"], color=c, alpha=0.26, height=0.76, edgecolor="none", zorder=2)
    ax.barh(yi, r["pct_amplified"], color=c, height=0.76, edgecolor="none", zorder=3)
    if r["code"] in ("LUSC", "LUAD"):
        ax.text(r["pct_amplified"] + 1.6, yi, f'{r["pct_amplified"]:.0f}%',
                va="center", ha="left", fontsize=20, fontweight="bold", color=c, zorder=4)

# direct labels (no legend box) in the blank row above the top bar
a0, g0 = top[0]["pct_amplified"], top[0]["pct_gain_or_amp"]
for xc, txt, c in ((a0 / 2, "amplified", FOCAL),
                   ((a0 + g0) / 2, "gained or amplified", PALE_TXT)):
    ax.text(xc, len(top) + 0.42, txt, ha="center", va="center", fontsize=19, color=c,
            fontweight="bold" if c == FOCAL else "normal", zorder=4)
    ax.plot([xc, xc], [len(top) - 0.04, len(top) - 0.42], color=c, lw=1.3, zorder=4, clip_on=False)

ax.set_yticks(y)
ax.set_yticklabels([f'{SHORT[r["code"]]}  ({r["profiled"]})' for r in top])
ax.set_xlabel("Tumours carrying the alteration (%)", labelpad=6)
ax.set_xlim(0, 97)
ax.set_ylim(-0.7, len(top) + 0.85)
ax.grid(axis="x", color="#DDDDDD", lw=0.8, zorder=0)
ax.set_axisbelow(True)

fig.text(0.012, 0.965, "SOX2 amplification is highest in lung squamous carcinoma",
         fontsize=24, va="top")
fig.text(0.012, 0.052, "orange = squamous cohorts,  blue = lung adenocarcinoma,  grey = all others",
         fontsize=18, color="#5A5A5A")
fig.text(0.012, 0.010, "TCGA PanCancer Atlas 2018 (GISTIC calls) via cBioPortal; n in brackets.",
         fontsize=18, color="#5A5A5A")

OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT)
plt.close(fig)
print(f"wrote {OUT}")
