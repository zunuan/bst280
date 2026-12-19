# SOX2 deep dive: numbers from 06_sox2_deep_dive.R

Generated 2026-12-13 from this repo's data (01-05) and the public data in 06_sox2_external/ (see SOURCES.md there).

## Expression (log2(TPM + 1), recount3)
- GTEx: n = 564, median 0.42 log2(TPM+1) = 0.34 TPM, IQR 0.15-1.05, 27% of samples with TPM > 1
- LUAD: n = 515, median 1.99 log2(TPM+1) = 2.98 TPM, IQR 0.82-3.06, 71% of samples with TPM > 1
- LUSC: n = 498, median 4.80 log2(TPM+1) = 26.9 TPM, IQR 3.47-5.51, 95% of samples with TPM > 1
- LUAD vs GTEx: log2FC 1.93 (3.8-fold), FDR 4.7e-60; rank 187 by log2FC among 1013 up-regulated genes
- LUSC vs GTEx: log2FC 5.26 (38.3-fold), FDR < 1e-300; rank 21 by log2FC among 1614 up-regulated genes

## Co-expression and module
- LUSC WGCNA: magenta module (LUSC-specific, SOX2 / xenobiotic metabolism), kME 0.86, hub; kME rank 2 of 220 members
- LUAD WGCNA: grey (kME 0.01)
- Genes with r > 0.5 with SOX2: 362 in LUSC, 5 in LUAD; r between the two genome-wide profiles 0.42
- Top 100 LUSC partners: median r 0.64 in LUSC, 0.19 in LUAD, 0.08 in GTEx; 47 in SOX2's module; 37 on chr3
- Top 10 in LUSC: ABCC5 (0.79), SOX21 (0.78), NTRK2 (0.78), C3orf58 (0.72), FOXE1 (0.70), RASSF9 (0.70), ADAM23 (0.70), ADH7 (0.69), CHST7 (0.69), DMRT2 (0.69)

## Neighbourhood (gene +-2 Mb)
- 109 genes (17 protein-coding); 15 tested after filtering
- SOX2 rank by log2FC among tested genes: 1 in LUSC, 1 in LUAD; DE up / down: LUSC 5 / 3, LUAD 1 / 3

## PANDA regulators of SOX2 (in-edges)
- 802 TFs; 52 have SOX2 in their motif prior
- Summed in-edge weight to SOX2: GTEx -279.6, LUAD -182.8, LUSC -89.5
- SOX2's summed in-edge change ranks 2782 of 16195 genes in LUSC and 6447 in LUAD
- r between LUSC and LUAD in-edge changes over the 802 TFs: -0.64
- Predicted regulator ZNF22: change 1.77 in LUSC (rank 4), -1.83 in LUAD (rank 780); JASPAR none (no matrix in any JASPAR collection)
- Predicted regulator ZNF613: change 1.64 in LUSC (rank 5), -2.29 in LUAD (rank 790); JASPAR none (no matrix in any JASPAR collection)
- Predicted regulator ZKSCAN2: change 1.61 in LUSC (rank 6), -0.96 in LUAD (rank 745); JASPAR none (no matrix in any JASPAR collection)
- Predicted regulator ZNF879: change 1.49 in LUSC (rank 14), -2.57 in LUAD (rank 795); JASPAR UN1262.1
- Predicted regulator ZNF182: change 1.49 in LUSC (rank 15), -2.42 in LUAD (rank 794); JASPAR UN0597.1
- Predicted regulator HMG20B: change 1.42 in LUSC (rank 21), -1.01 in LUAD (rank 749); JASPAR none (no matrix in any JASPAR collection)
- Predicted regulator ZNF418: change 1.36 in LUSC (rank 32), -2.79 in LUAD (rank 797); JASPAR MA1980.1
- Predicted regulator ARID5B: change 1.31 in LUSC (rank 41), -0.70 in LUAD (rank 718); JASPAR none (no matrix in any JASPAR collection)
- Predicted regulator FOXD2: change 1.29 in LUSC (rank 43), -1.24 in LUAD (rank 761); JASPAR MA0847.4
- Predicted regulator IRF1: change 1.28 in LUSC (rank 44), -2.22 in LUAD (rank 788); JASPAR MA0050.4

## SOX2's targets (out-edges)
- 810 gained and 810 lost targets per comparison; LUSC and LUAD share 441 gained and 340 lost; r between the two out-edge profiles 0.76
- Module overlaps at FDR < 0.05: LUAD vs GTEx gained in LUAD:turquoise (3.3-fold, FDR 5e-37); LUAD vs GTEx gained in LUSC:blue (3.8-fold, FDR 5.8e-35); LUAD vs GTEx gained in LUSC:purple (2.4-fold, FDR 0.0043); LUAD vs GTEx lost in LUAD:blue (2.5-fold, FDR 5.8e-31); LUAD vs GTEx lost in LUAD:magenta (2.4-fold, FDR 0.0014); LUAD vs GTEx lost in LUAD:purple (2.6-fold, FDR 0.00044); LUAD vs GTEx lost in LUSC:tan (3.4-fold, FDR 1.1e-05); LUAD vs GTEx lost in LUSC:turquoise (1.8-fold, FDR 3.2e-13); LUSC vs GTEx gained in LUAD:turquoise (4.5-fold, FDR 5.3e-117); LUSC vs GTEx gained in LUSC:blue (5.7-fold, FDR 2.1e-125); LUSC vs GTEx lost in LUAD:green (1.8-fold, FDR 8.8e-06); LUSC vs GTEx lost in LUAD:magenta (4.4-fold, FDR 9.9e-15); LUSC vs GTEx lost in LUAD:purple (3.2-fold, FDR 4.2e-07); LUSC vs GTEx lost in LUSC:black (2.0-fold, FDR 8.7e-05); LUSC vs GTEx lost in LUSC:brown (1.6-fold, FDR 3.1e-05); LUSC vs GTEx lost in LUSC:tan (3.9-fold, FDR 2.5e-08); LUSC vs GTEx lost in LUSC:yellow (1.9-fold, FDR 2.2e-08)
- LUAD vs GTEx gained targets vs up genes: OR 1.76 (95% CI 1.37-2.23), FDR 1.5e-05
- LUAD vs GTEx gained targets vs down genes: OR 0.16 (95% CI 0.10-0.23), FDR 5e-36
- LUAD vs GTEx lost targets vs up genes: OR 0.53 (95% CI 0.35-0.77), FDR 0.00043
- LUAD vs GTEx lost targets vs down genes: OR 2.28 (95% CI 1.94-2.67), FDR 5.2e-23
- LUSC vs GTEx gained targets vs up genes: OR 4.27 (95% CI 3.62-5.03), FDR 1.1e-57
- LUSC vs GTEx gained targets vs down genes: OR 0.05 (95% CI 0.02-0.08), FDR 2.1e-65
- LUSC vs GTEx lost targets vs up genes: OR 0.42 (95% CI 0.29-0.59), FDR 1.6e-08
- LUSC vs GTEx lost targets vs down genes: OR 3.10 (95% CI 2.67-3.59), FDR 4e-48

## Motif scan (JASPAR 2024, p < 5e-5)
- 5 of the 10 predicted regulators have a JASPAR matrix; 785 hits in the gene +-50 kb window, 2 in the promoter, 141 in ENCODE cCREs, 126 in conserved elements
- FOXD2 (downstream flank): 28 hits
- FOXD2 (upstream flank): 16 hits
- IRF1 (downstream flank): 20 hits
- IRF1 (upstream flank): 26 hits
- ZNF182 (SOX2 gene body): 3 hits
- ZNF182 (downstream flank): 362 hits
- ZNF182 (promoter (-1 kb/+500 bp)): 1 hits
- ZNF182 (upstream flank): 152 hits
- ZNF418 (downstream flank): 13 hits
- ZNF418 (upstream flank): 8 hits
- ZNF879 (downstream flank): 103 hits
- ZNF879 (promoter (-1 kb/+500 bp)): 1 hits
- ZNF879 (upstream flank): 52 hits
- IRF1 MA0050.4: 46 hits = 4.5x chance; 37% in repeats (window 27%, binomial p 0.08); top repeats AluSx1, A-rich, AluJr
- FOXD2 MA0847.4: 44 hits = 4.3x chance; 66% in repeats (window 27%, binomial p 5.5e-08); top repeats AluSp, AluJr, L2a
- ZNF418 MA1980.1: 21 hits = 2.0x chance; 10% in repeats (window 27%, binomial p 0.99); top repeats (TTTTG)n, MIR3
- ZNF182 UN0597.1: 518 hits = 50.5x chance; 85% in repeats (window 27%, binomial p 4.4e-168); top repeats (T)n, AluSx, AluJo
- ZNF879 UN1262.1: 156 hits = 15.2x chance; 84% in repeats (window 27%, binomial p 1e-50); top repeats (T)n, AluSx, AluSp

## Public data
- cBioPortal lusc_tcga_pan_can_atlas_2018: amplified 39.8%, gained or amplified 91.0% of 487 tumours; 3 mutated samples
- cBioPortal luad_tcga_pan_can_atlas_2018: amplified 2.0%, gained or amplified 28.0% of 511 tumours; 1 mutated samples
- SOX2 copy number vs mRNA (Spearman), LUSC: rho 0.57, p 1.1e-42
- SOX2 copy number vs mRNA (Spearman), LUAD: rho 0.08, p 0.073
- GTEx v8 lung: median 0.64 TPM, rank 34 of 54 tissues
