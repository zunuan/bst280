# SOX2 deep dive: two slides, what to show and what to say

Figures: `analysis/figures/07_slide1_sox2_what_and_why.png` and `07_slide2_sox2_where_it_acts.png`,
both 13.33 x 7.5 in (16:9), 300 dpi, smallest text 18 pt. Drop one per slide, full-bleed, and keep
the figure's own title as the slide title (or delete the figure title and retype it in your template).

Every number below comes from `06_sox2_summary.md`, `07_slide_numbers.rds` or the CSVs beside them.
Article records and abstracts were retrieved from PubMed; DOIs are linked at each citation.

---

## Slide 1 — "SOX2: a 3q26.33 lineage oncogene, specific to lung squamous carcinoma"

### What the three panels show

| Panel | Shows | The one number |
|---|---|---|
| a | SOX2 expression in GTEx lung, LUAD and LUSC, one point per sample | **38x** in LUSC vs normal lung, 3.8x in LUAD |
| b | SOX2 mRNA against its GISTIC copy-number call, TCGA LUSC and LUAD | **40%** of LUSC amplified vs 2% of LUAD; rho 0.57 vs 0.08 |
| c | How the protein works: binds and bends DNA, switches partner, drives the programme | partner switch **OCT4 to p63** |

### Bullets for the slide (pick four)

- SOX2 is a single-exon HMG-box transcription factor at 3q26.33, inside an intron of SOX2-OT.
- It rises 38-fold over normal lung in LUSC and only 3.8-fold in LUAD (limma, FDR < 1e-300 and 4.7e-60).
- Normal lung barely expresses it: median 0.64 TPM, rank 34 of 54 GTEx tissues.
- The cause is copy number: amplified in 40% of TCGA LUSC against 2% of LUAD, and mRNA follows the call
  in LUSC (Spearman rho 0.57) but not in LUAD (0.08).
- It is almost never mutated: three missense changes in 487 LUSC and one in 511 LUAD.

### Speaker notes

Open on the subtype split, because that is the whole point of the gene. Both tumours raise SOX2, so a
reader who only sees "SOX2 is up in lung cancer" learns nothing; what separates them is the size of the
rise and, in panel b, its cause. In LUSC the gene is amplified and the mRNA tracks the amplification. In
LUAD the few gains are passenger-level, and the mRNA does not follow them.

Panel c is the mechanism, and it is drawn from the literature, not from our data — say so. Three steps:

1. **Binds and bends DNA.** The HMG box (aa 40-110) contacts the **minor** groove, not the major groove,
   and bends the helix roughly 70 degrees, so SOX2 acts partly as an architectural factor that brings
   distant elements together. Single-molecule FRET shows it imposes a sequence of bend states, and that
   the bend depends on how much SOX2 is present ([Moosa 2018](https://doi.org/10.3390/ijms19123865)).
2. **Switches partner.** In stem cells SOX2 pairs with OCT4; the crystal structure of the POU/HMG/DNA
   ternary complex shows the two dimerising on DNA in arrangements that the enhancer sequence itself
   dictates ([Reményi 2003](https://doi.org/10.1101/gad.269303)). In squamous carcinoma that partnership is
   gone: ChIP-seq in three SOX2-amplified SCC lines (the oesophageal lines KYSE70 and TT and the lung line
   HCC95) found **2,426 high-confidence SOX2-p63 co-occupied regions**, with the p63 motif sitting about
   25 bp from the SOX2 motif, while OCT4 protein was undetectable and its motif not enriched
   ([Watanabe 2014](https://doi.org/10.1172/JCI71545)). Same protein, different partner, different target set.
3. **Drives the programme.** PKC-iota, encoded by PRKCI and co-amplified on 3q26, phosphorylates SOX2 at
   **T118**; a non-phosphorylatable T118A mutant fails to put SOX2 on the HHAT promoter, fails to turn on
   HHAT and GLI1, and fails to restore clonal expansion and soft-agar growth
   ([Justilien 2014](https://doi.org/10.1016/j.ccr.2014.01.008)). T118 sits right at the start of the SOX
   transcription-factor region (aa 110-200), just past the HMG box. Separately, SOX2 and p63 jointly drive
   ETV4, which SOX2-amplified SCC cells need to survive (Watanabe 2014).

If asked why SOX2 can open closed chromatin at all: it is a pioneer factor. It binds partial motifs
displayed on the nucleosome surface rather than needing naked DNA
([Soufi 2015](https://doi.org/10.1016/j.cell.2015.03.017)), and at hard-to-reach loci PARP-1 stabilises
that binding, independently of its enzymatic activity
([Liu 2017](https://doi.org/10.1016/j.molcel.2017.01.017)).

If asked about prognosis: do not claim one. Two papers disagree by subtype, SOX2 amplification went with
*better* outcome in squamous tumours ([Wilbertz 2011](https://doi.org/10.1038/modpathol.2011.49)) and Sox2
protein with *worse* outcome in stage I adenocarcinoma ([Sholl 2010](https://doi.org/10.1097/PAS.0b013e3181e5e024)),
and the Human Protein Atlas calls it unprognostic in both TCGA cohorts. We ran no survival analysis.

---

## Slide 2 — "Where SOX2 acts: its own locus, and a network that flips between subtypes"

### What the three panels show

| Panel | Shows | The one number |
|---|---|---|
| a | The locus, gene +-50 kb: ENCODE regulatory elements, SOX2's own ChIP-seq sites, our motif hits | **39** SOX2 binding sites at its own locus, 23 in squamous lines |
| b | PANDA edge change to SOX2 for the 10 predicted regulators, in each tumour vs normal lung | all 10 **gain** in LUSC and **lose** in LUAD |
| c | SOX2's gained targets against the tumour's own DE genes (Fisher) | OR **4.3** for up-regulated genes in LUSC |

### Bullets for the slide (pick four)

- The +-50 kb window is a dense regulatory field: 99 ENCODE cCREs (5 promoter-like, 93 enhancer-like),
  901 conserved elements, a CpG island over the TSS, and ENCODE ChIP clusters for 105 factors.
- **SOX2 binds its own locus.** UniBind lists 39 distinct SOX2 ChIP-seq sites in the window, 23 of them
  from squamous carcinoma lines (HNSCC, KYSE70, TT); 29 of 39 fall in ENCODE cCREs and 34 of 39 in
  conserved elements. One sits in the promoter, 476 bp upstream of the TSS.
- The promoter carries 236 binding sites from 69 factors, among them **TP63, KLF5, GRHL2 and ELF3** —
  the squamous lineage set.
- In the network, the 10 predicted regulators all gain edges to SOX2 in LUSC and all lose them in LUAD;
  across all 802 TFs the two comparisons are anticorrelated (r = -0.64).
- The genes SOX2 gains in LUSC are the genes the tumour turns up (OR 4.3) and not the ones it turns down
  (OR 0.05); the strongest module overlap is cell cycle (LUSC blue, 5.7-fold, FDR 2e-125).

### Speaker notes

Panel a is the honest centrepiece. Two findings sit side by side and they point opposite ways.

The positive one: SOX2 occupies its own locus, and mostly in squamous cells. That is consistent with the
autoregulatory loop the literature implies — Watanabe found that SOX2 ChIP enrichment **at the SOX2 locus
itself** drops when TP63 is knocked down in KYSE70 ([Watanabe 2014](https://doi.org/10.1172/JCI71545)), and
KYSE70 and TT are two of the very lines whose binding sites appear in our panel. So the amplified gene is
also a target of its own squamous partner network, not just a passenger of the amplicon.

The negative one, which you should say out loud: **no ChIP-seq confirms any of the 10 PANDA-predicted
regulators at this locus**, and for 7 of them there is no public binding data to test it with. Only 3 of the
10 have been profiled at all, none in lung: IRF1 (UniBind; blood and endothelial cells) has no site in the
window; ZNF22 (GEO; HEK293T CUT&RUN) has no peak within 1.4 Mb of SOX2, and its older HEK293 ChIP-seq sits at
chance; ZNF418 (GEO; one HEK293 ChIP-seq) has two peaks in the window, neither at the promoter and neither on
any of its 21 motif hits. Only 5 of the 10 have a JASPAR matrix (in UCSC's JASPAR track, 3), and two of those
are low-complexity matrices whose hits are ~85% inside repeats. Our motif hits also overlap real binding sites
of any factor only 4.8% of the time against a 9.1% background. The regulator list is a network prediction:
present it as a hypothesis that ChIP-seq in a squamous line would test. Full table:
`06_sox2_regulator_evidence.csv`.

Panel b is the cleanest subtype result in the whole deep dive: the sign flip is unanimous across ten
independent TFs. Panel c shows SOX2's targets behave as a driver's should — it gains the genes the tumour
turns on. One caveat worth a sentence: those gained targets are *depleted* of genes carrying SOX2's own
prior motif (7.2% vs 17.0%), so PANDA reached them through co-expression structure rather than through
SOX2 sites.

---

## If you have a third slide, or questions

- **Co-expression.** 362 genes correlate above r = 0.5 with SOX2 across LUSC tumours; 5 do across LUAD.
  SOX2 is a hub of the LUSC magenta module (kME 0.86, rank 2 of 220) and sits in grey in LUAD.
  Figure: `06_sox2_coexpression.png`.
- **The amplicon.** `06_sox2_neighbourhood_2Mb.png`. SOX2 has the largest rise of the 15 expressed genes
  within 2 Mb, in both subtypes. Note that 94 of the 109 genes there were filtered out as not expressed,
  so this is not a copy-number profile.
- **Normal tissue.** `06_sox2_gtex_tissues.png`. Brain and oesophageal mucosa are the high-SOX2 tissues;
  lung is 34th of 54. The LUSC level is a squamous-foregut programme appearing where it is normally absent.
- **If asked whether the predicted regulators are real.** Nothing public supports them yet. Per regulator:
  motif, binding data and literature are in `06_sox2_regulator_evidence.csv`. PubMed links none of the 10 to
  SOX2 regulation: no paper pairs SOX2 with 8 of them, and the 3 papers each with FOXD2 and IRF1 are incidental
  (listed in `06_sox2_literature.md`).
- **Mouse genetics, if asked whether SOX2 is sufficient.** Not alone: Sox2 delivered to mouse lung gives
  squamous tumours only against Lkb1 loss ([Mukhopadhyay 2014](https://doi.org/10.1016/j.celrep.2014.05.036)),
  and with Pten and Cdkn2ab loss SOX2, not FGFR1, produces tumours resembling human LUSC
  ([Ferone 2016](https://doi.org/10.1016/j.ccell.2016.09.001)).
- **Immune angle, if asked.** Tumour-intrinsic SOX2 excludes cytotoxic T cells via CCL2 and regulatory
  T cells and blunts checkpoint blockade ([Torres-Mejia 2025](https://doi.org/10.1158/2326-6066.CIR-24-0184)).
  Our own lost-target sets fall in the immune modules, which matches the direction but is bulk-expression
  correlation, not mechanism.

## The caveats to keep in your pocket

1. Half the predicted regulators have no JASPAR matrix. Only IRF1, ZNF22 and ZNF418 have public binding data,
   none of it from lung, and none binds at SOX2; the other 7 cannot be tested with public data.
2. Two of the five scanned matrices are low-complexity; their hits are repeat artefacts.
3. One normal control, GTEx lung, from a different study than TCGA: subtype biology and study effect are
   not separable here.
4. A PANDA edge is inferred from co-expression plus a motif prior. No binding, no perturbation.
5. No clinical variables anywhere, by decision.
