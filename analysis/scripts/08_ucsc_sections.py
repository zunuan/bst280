#!/usr/bin/env python3
"""08: cut a UCSC Genome Browser PDF export of the SOX2 locus into six annotated section images.

The browser image is never redrawn or recoloured. Section boundaries are UCSC's own track-title
positions, read from the PDF's text layer, and the genomic axis is fitted on the PDF's tick labels
then anchored to the drawn promoter box, so the SOX2 TSS marker lands where UCSC drew it. Every
annotation sits in the left margin. All counts quoted in the notes come from this repo's committed
result files (06_sox2_motif_hits.csv, unibind_robust_gene+-50kb.csv, unibind_SOX2_selfbinding_sites.csv,
ucsc_encodeCcreCombined_gene+-50kb.csv, ucsc_rmsk_gene+-50kb.csv).

The input PDF must be the gene +-50 kb view with all 7 BST280 custom tracks visible; see
analysis/figures/ucsc_exports/README.md.

Usage:  python3 -I analysis/scripts/08_ucsc_sections.py <export.pdf> [outdir]
Needs:  pypdfium2, matplotlib, numpy
"""
import os, sys
import numpy as np
import pypdfium2 as pdfium
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

TSS, DPI = 181_711_925, 400
FW, IMG_W, LINE, TITLE_H, PAD, FS = 13.33, 7.45, 0.285, 0.60, 0.42, 15.5

def main(src, outdir="."):
    os.makedirs(outdir, exist_ok=True)
    page = pdfium.PdfDocument(src)[0]; H_pt = page.get_size()[1]; S = DPI / 72
    im = page.render(scale=S).to_pil(); W, H = im.size; tp = page.get_textpage()

    def ybox(s):
        m = tp.search(s, match_case=True).get_next()
        if not m: raise SystemExit(f"not found in the PDF's text layer: {s!r}")
        i, n = m; bs = [tp.get_charbox(j) for j in range(i, i + n)]
        return dict(x0=min(b[0] for b in bs) * S, x1=max(b[2] for b in bs) * S,
                    y0=(H_pt - max(b[3] for b in bs)) * S, y1=(H_pt - min(b[1] for b in bs)) * S)

    # genomic axis: fit the tick labels, then anchor on the promoter box UCSC actually drew
    g, xr = [], []
    for gg in range(181_670_000, 181_770_000, 10_000):
        try: bb = ybox(f"{gg:,}")
        except SystemExit: continue
        g.append(gg); xr.append(bb["x1"])
    slope, icpt = np.polyfit(np.array(g), np.array(xr), 1)
    arr = np.asarray(im.convert("RGB")).astype(int); pw = ybox("SOX2_promoter_-1kb_+500bp")
    blk = np.where((arr[int(pw["y0"]):int(pw["y1"])].sum(axis=2) < 120).any(axis=0))[0]
    off = blk[blk > pw["x1"] + 5].min() - (icpt + slope * 181_710_924)
    X = lambda G: icpt + off + slope * G

    T = {k: ybox(s)["y0"] for k, s in {
        "core": "BST280 SOX2 deep dive: JASPAR 2024 CORE",
        "ubsox2": "BST280 SOX2 deep dive: UniBind Robust SOX2",
        "win": "BST280 SOX2 deep dive: promoter",
        "ccre4": "ENCODE4 Registry", "multiz": "UCSC 100 Vertebrates"}.items()}
    P = 9
    SEC = [
     ("A", 0, T["core"] - P, "#0072B2", "Your expression data",
      ["Two rows: your limma log2 fold change,", "one box per gene.",
       "SOX2 is the only coloured gene;", "orange = significantly up.",
       "Top row   SOX2_+5.26   LUSC, 38-fold", "Bottom row   SOX2_+1.93   LUAD, 3.8-fold",
       "Every neighbour reads n.t. = not tested,", "filtered for low expression before DE.",
       "TAKEAWAY: the subtype difference,", "written on the chromosome."]),
     ("B", T["core"] - P, T["ubsox2"] - P, "#CC79A7", "Predicted-regulator motifs",
      ["Where your PANDA-predicted regulators", "COULD bind, by sequence match alone.",
       "Nothing here is measured binding.", "",
       "Upper block, CORE: 111 hits", "   IRF1 46 | FOXD2 44 | ZNF418 21",
       "Thin lower row, UNVALIDATED: 674 hits", "   ZNF182 518 | ZNF879 156", "",
       "Only 2 hits fall in the promoter, at -326", "and -309 bp. Both are UNVALIDATED,",
       "whose matrices put 85% and 84% of hits", "in repeats (the window is 26.5% repeat).",
       "TAKEAWAY: prediction, not evidence.", "The dense row is noise."]),
     ("C", T["ubsox2"] - P, T["win"] - P, "#D55E00", "Real ChIP-seq binding",
      ["Where factors DO bind, measured by", "ChIP-seq (UniBind).", "",
       "Upper: SOX2 on its own locus. 39 sites,", "13 of them within 5 kb of the TSS.",
       "Read the cell-line names:", "   kyse70 / tt / hnsc = squamous carcinoma",
       "   HUES64 / esc / ipsc = stem cells", "",
       "Lower: the squamous partners", "   ELF3 13 | GRHL2 7 | KLF5 6 | TP63 6",
       "Within 5 kb of the TSS: ELF3 7, TP63 4,", "KLF5 3, GRHL2 1.",
       "Note KLF5_HCC95, a squamous LUNG line.",
       "TAKEAWAY: the real binding here is", "SOX2 itself and its partners."]),
     ("D", T["win"] - P, T["ccre4"] - P, "#009E73", "Windows and genes",
      ["Your two reference boxes, then the gene", "annotation.",
       "Grey bar = the gene +-50 kb window.", "Small black box = the promoter window,",
       "-1 kb to +500 bp.", "SOX2 (blue) is tiny: 2.5 kb, single-exon.",
       "The long green gene spanning the view is", "SOX2-OT. SOX2 sits inside one of its introns.",
       "TAKEAWAY: orientation. Everything else", "aligns to this."]),
     ("E", T["ccre4"] - P, T["multiz"] - P, "#E69F00", "Regulatory elements",
      ["ENCODE cCREs, shown twice (the 2024 and", "2020 registries), plus H3K27Ac activity.", "",
       "99 elements in the window:", "   63 distal enhancer", "   30 proximal enhancer",
       "   5 promoter-like (red) | 1 CTCF", "",
       "The promoter-like elements sit at -12.7,", "-12.3, -10.7 kb, -267 bp and +3.2 kb.",
       "H3K27Ac marks active regulation; the tall", "yellow peak is H1 embryonic stem cells,",
       "where SOX2 is a master regulator.",
       "TAKEAWAY: a dense regulatory field,", "not a bare gene."]),
     ("F", T["multiz"] - P, H, "#56B4E9", "Conservation and repeats",
      ["The bottom three rows of the browser.", "",
       "Cons 100 Verts: evolutionary constraint", "across 100 vertebrate genomes.",
       "Multiz Align: which species align here,", "one row per species.",
       "RepeatMasker: repetitive DNA, covering", "26.5% of this window.",
       "TAKEAWAY: this track is why the", "UNVALIDATED motif hits in B are discounted."]),
    ]
    gut_in = FW - IMG_W - 0.12
    for tag, y0, y1, col, name, notes in SEC:
        crop = im.crop((0, int(y0), W, int(y1))); cw, ch = crop.size
        img_h = IMG_W * ch / cw
        fh = max(img_h, TITLE_H + len(notes) * LINE) + PAD
        fig = plt.figure(figsize=(FW, fh))
        ia = fig.add_axes([gut_in / FW, (fh - PAD - img_h) / fh, IMG_W / FW, img_h / fh]); ia.axis("off")
        ia.imshow(crop, interpolation="antialiased"); ia.set_xlim(0, cw); ia.set_ylim(ch, 0)
        ia.add_patch(Rectangle((1, 1), cw - 2, ch - 2, facecolor="none", edgecolor=col, lw=2))
        xt = X(TSS)
        ia.plot([xt, xt], [0, ch], color="#444444", lw=1.2, ls=(0, (5, 4)), zorder=5, clip_on=False)
        ia.annotate("SOX2 TSS", xy=(xt, 0), xytext=(xt, -ch * 0.02), ha="center", va="bottom",
                    fontsize=15, color="#444444", annotation_clip=False)
        y = fh - PAD * 0.55
        fig.text(0.012, y / fh, tag, fontsize=38, fontweight="bold", color=col, va="top")
        fig.text(0.052, (y - 0.055) / fh, name, fontsize=22, fontweight="bold", va="top")
        arts = []
        for i, line in enumerate(notes):
            if not line: continue
            arts.append(fig.text(0.012, (y - TITLE_H - i * LINE) / fh, line, fontsize=FS, va="top",
                        color=col if line.startswith("TAKEAWAY") else "#1a1a1a",
                        fontweight="bold" if line.startswith("TAKEAWAY") else "normal"))
        fig.canvas.draw()
        over = [a.get_text()[:40] for a in arts if a.get_window_extent().x1 / fig.dpi > gut_in - 0.08]
        f = os.path.join(outdir, f"10_ucsc_section_{tag}_{name.lower().replace(' ','_').replace('-','_')}.png")
        fig.savefig(f, dpi=150); plt.close(fig)
        print(f"{tag}  {name:28s} {fh:4.1f}in  " + (f"TEXT OVERFLOWS: {over}" if over else "fits"))

if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else ".")
