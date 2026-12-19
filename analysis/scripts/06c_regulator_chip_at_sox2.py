#!/usr/bin/env python3
"""06c: do the PANDA-predicted SOX2 regulators bind the SOX2 locus in public binding data?

Of the 10 predicted regulators, only IRF1 has ChIP-seq in UniBind (checked separately, no site in the window),
and only ZNF22 and ZNF418 have ChIP-seq or CUT&RUN peak files in GEO. This script reads those GEO files and
counts peaks in the SOX2 gene +-50 kb window and the promoter (-1 kb/+500 bp), against the count expected by
chance, and reports how well the ZNF22 replicates agree genome-wide. Standard library only.

Download these into one folder (GEO sample pages, "Supplementary file"):
  GSE76494  ChIP-seq of GFP-tagged C2H2-ZF proteins in HEK293; MACS v1.4 output; hg19 (Schmitges et al. 2016, PMID 27852650)
            GSM2026765_ZNF22_rep1 ... GSM2026769_ZNF22_rep5 .macs.out.txt.gz, GSM2026842_ZNF418_rep1.macs.out.txt.gz
  GSE249245 CUT&RUN of V5-tagged ZNFs in HEK293T; MACS2 narrowPeak; hg38 (PMID 39303722)
            GSM7932029_ZNF22_1_peaks.narrowPeak.gz, GSM7932030_ZNF22_2_peaks.narrowPeak.gz
The builds are those the series' own data-processing lines state.

Usage:  python3 -I analysis/scripts/06c_regulator_chip_at_sox2.py <folder> [out.csv]
"""
import bisect, csv, gzip, os, sys

TSS = {"hg19": 181_429_713, "hg38": 181_711_925}     # SOX2, RefSeq NM_003106, + strand, 1-based (UCSC refGene)
WINDOW, PROMOTER = (-50_000, 52_511), (-1_000, 500)   # relative to the TSS; the gene itself is 2,511 bp long
GENOME = 2.9e9                                         # mappable genome, for the chance expectation
FILES = {
    "GSM7932029_ZNF22_1_peaks.narrowPeak.gz": ("ZNF22", "hg38", "GSE249245 CUT&RUN HEK293T rep1"),
    "GSM7932030_ZNF22_2_peaks.narrowPeak.gz": ("ZNF22", "hg38", "GSE249245 CUT&RUN HEK293T rep2"),
    **{f"GSM202676{i}_ZNF22_rep{i - 4}.macs.out.txt.gz": ("ZNF22", "hg19", f"GSE76494 ChIP-seq HEK293 rep{i - 4}") for i in range(5, 10)},
    "GSM2026842_ZNF418_rep1.macs.out.txt.gz": ("ZNF418", "hg19", "GSE76494 ChIP-seq HEK293 rep1"),
}

def read_peaks(path):
    """(chrom, start, end) of every peak; MACS 1.4 starts are 1-based, narrowPeak 0-based: a 1 bp difference, ignored."""
    out = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not line.startswith("#") and len(f) >= 3 and f[1].isdigit():
                out.append((f[0], int(f[1]), int(f[2])))
    return out

def share_overlapping(a, b):
    """Share of peaks in a that overlap any peak in b."""
    idx = {}
    for c, s, e in b: idx.setdefault(c, []).append((s, e))
    for c in idx: idx[c].sort()
    hit = 0
    for c, s, e in a:
        iv = idx.get(c, []); i = bisect.bisect_left(iv, (s, -1))
        hit += any(iv[j][0] <= e and iv[j][1] >= s for j in range(max(0, i - 3), min(len(iv), i + 3)))
    return hit / len(a) if a else float("nan")

def main(folder, out_csv=None):
    rows, reps = [], {}
    for fn, (tf, build, label) in FILES.items():
        pk = read_peaks(os.path.join(folder, fn)); t = TSS[build]
        rel = [(s - t, e - t) for c, s, e in pk if c == "chr3" and abs(s - t) < 3_000_000]
        win = [r for r in rel if r[1] >= WINDOW[0] and r[0] <= WINDOW[1]]
        prom = [r for r in rel if r[1] >= PROMOTER[0] and r[0] <= PROMOTER[1]]
        width = sum(e - s for _, s, e in pk) / max(1, len(pk))
        rows.append({"factor": tf, "source": label, "build": build, "peaks_genome": len(pk),
                     "peaks_in_gene_pm50kb": len(win), "expected_by_chance": round(len(pk) * (WINDOW[1] - WINDOW[0] + width) / GENOME, 2),
                     "peaks_in_promoter": len(prom),
                     "nearest_peak_to_TSS_bp": min((max(0, a, -b) for a, b in rel), default=""),
                     "window_peaks_rel_TSS": ";".join(f"{a:+d}..{b:+d}" for a, b in win)})
        if label.startswith("GSE76494") and tf == "ZNF22": reps[label[-4:]] = pk
    for r in rows: print({k: r[k] for k in ("factor", "source", "peaks_genome", "peaks_in_gene_pm50kb", "expected_by_chance", "peaks_in_promoter", "nearest_peak_to_TSS_bp")})
    for a, b in (("rep1", "rep2"), ("rep4", "rep5"), ("rep5", "rep2"), ("rep5", "rep3")):
        print(f"ZNF22 GSE76494 {a} peaks overlapping {b}: {share_overlapping(reps[a], reps[b]):.1%}")
    if out_csv:
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    if len(sys.argv) < 2: sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
