# SOX2 deep dive: 5-minute presentation notes

Two slides: `07_slide1_sox2_what_and_why.png`, `07_slide2_sox2_where_it_acts.png`.
Everything in **bold** is a number from our own analysis; everything cited is from the literature.
Article records and abstracts were retrieved from PubMed; DOIs are linked at each citation.

**Budget:** intro 0:30 · slide 1 2:00 · slide 2 2:00 · close 0:30. That is about 700 spoken words.
Say the bold numbers and skip the rest if you run long.

---

## 0:00–0:30 — Opening

> SOX2 is an HMG-box transcription factor at 3q26.33, normally used to keep stem cells
> undifferentiated and to pattern the proximal airway. We picked it because our network
> analysis flagged it as the top subtype-specific regulator in LUSC: it is the **#2 hub
> (kME 0.86 of 220 genes)** of a LUSC-specific module, and its targeting of that module
> gains in LUSC but not LUAD.

Skip if short on time: the gene is single-exon and sits inside an intron of the lncRNA SOX2-OT.

---

## 0:30–2:30 — Slide 1: what SOX2 is and why it is the LUSC gene

### Panel a — expression (say all four numbers)

- Normal lung barely uses it: **median 0.34 TPM, only 27% of samples above 1 TPM** (n = 564).
- LUAD: **median 3.0 TPM, 71% above 1 TPM** (n = 515) → **log2FC 1.93, a 3.8-fold rise, FDR 4.7e-60**.
- LUSC: **median 26.9 TPM, 95% above 1 TPM** (n = 498) → **log2FC 5.26, a 38-fold rise, FDR < 1e-300**.
- *Units:* the violin plot's axis is log2(TPM + 1), and on that axis the three medians read
  0.42, 1.99 and 4.80. Those are not TPM; quote TPM as above, or say "on the log scale".
- Context: **21st largest fold change of the 1,614 genes up in LUSC**.

> Both tumours turn SOX2 on, so the subtype story is not *whether* but *how much*, and *why*.

One caveat to pre-empt: 38-fold is large partly because the baseline is near zero. In GTEx,
**lung ranks 34th of 54 tissues (median 0.64 TPM)**; brain and oesophageal mucosa are far higher.
So LUSC is switching on a squamous–foregut programme in a tissue that normally lacks it.

### Panel b — why: copy number

- **LUSC: 39.8% of 487 tumours amplified, 91% gained or amplified.**
- **LUAD: 2.0% of 511 amplified, 28% gained or amplified.**
- mRNA follows the copy-number call in LUSC (**Spearman rho 0.57, p 1.1e-42**) but not in LUAD
  (**rho 0.08, p 0.073**).
- It is almost never mutated: **4 missense changes in ~1,000 tumours** (M45L, R53S, K124R in LUSC;
  G144R in LUAD).

> In LUSC, SOX2 is a dosage event. In LUAD, whatever raises it is not copy number.

This is also why we chose SOX2 over TP53 if asked: TP53 is broken by mutation in both subtypes,
which expression-based methods cannot see, and it does not separate LUAD from LUSC.

### Panel c — mechanism (literature, not our data: say so)

Three steps:

1. **Binds and bends.** The HMG box (aa 40–110) reads the **minor** groove and bends DNA ~70°, so
   SOX2 is partly architectural. Single-molecule FRET shows the bend state shifts with SOX2 dosage
   ([Moosa 2018](https://doi.org/10.3390/ijms19123865)) — which matters when the gene is amplified.
2. **Switches partner.** OCT4 in stem cells ([Reményi 2003](https://doi.org/10.1101/gad.269303)).
   In squamous carcinoma the partner is p63: **2,426 SOX2–p63 co-occupied regions**, motifs about
   25 bp apart, with OCT4 protein undetectable
   ([Watanabe 2014](https://doi.org/10.1172/JCI71545)). Same protein, different target set.
3. **Is switched on by a co-amplified kinase.** PKCι (PRKCI, also on 3q26) phosphorylates SOX2 at
   **T118**; the T118A mutant cannot occupy the HHAT promoter, cannot induce HHAT/GLI1 (Hedgehog),
   and cannot restore clonal or soft-agar growth
   ([Justilien 2014](https://doi.org/10.1016/j.ccr.2014.01.008)). T118 sits just past the HMG box.
   SOX2 and p63 jointly drive ETV4, which SOX2-amplified cells need to survive (Watanabe 2014).

---

## 2:30–4:30 — Slide 2: where SOX2 acts

### Panel a — the locus (the centrepiece; give both results)

The ±50 kb window is dense regulatory territory: **99 ENCODE cCREs (5 promoter-like, 93
enhancer-like), 901 conserved elements**, a CpG island over the TSS.

**The positive result — SOX2 binds its own locus.** UniBind lists **39 distinct SOX2 ChIP-seq
sites** here, **23 of them from squamous carcinoma lines** (HNSCC, KYSE70, TT); **29 of 39 fall in
cCREs, 34 of 39 in conserved elements**, and one sits **476 bp upstream of the TSS**. The promoter
alone carries **236 sites from 69 factors**, including **TP63, KLF5, GRHL2 and ELF3** — the
squamous lineage set.

> This converges with the literature: Watanabe found SOX2 ChIP enrichment *at the SOX2 locus itself*
> fell after TP63 knockdown in KYSE70 — one of the very lines whose sites appear here. So the
> amplified gene is also a target of its own squamous partner network, not just a passenger on the
> amplicon.

**The negative result — say it out loud.** **No ChIP-seq confirms any of our 10 predicted
regulators at this locus, and 7 of them have never been profiled anywhere.** Only IRF1, ZNF22 and
ZNF418 have public binding data, none of it from lung, and none binds the SOX2 promoter. Only
**5 of 10 have a JASPAR matrix at all**, and two of those are low-complexity matrices whose hits are
**~85% inside repeats**. Our motif hits overlap a real binding site only **4.8%** of the time
against a **9.1%** background.

> The regulator list is a network prediction, and ChIP-seq in a squamous line is the experiment
> that would test it.

### Panel b — the sign flip (our cleanest subtype result)

All **10 predicted regulators gain** their PANDA edge to SOX2 in LUSC (+1.77 ZNF22 down to +1.28
IRF1) and **all 10 lose** it in LUAD. Across all **802 TFs the two comparisons are anticorrelated,
r = −0.64**. Ten independent TFs agreeing on direction is the strongest signal we have.

### Panel c — SOX2's own targets behave like a driver's

- Genes SOX2 **gains** in LUSC are enriched for the tumour's **up**-regulated genes
  (**OR 4.27, 95% CI 3.62–5.03**) and depleted of its down-regulated genes (**OR 0.05**).
- Strongest module overlap: **LUSC blue, cell cycle, 5.7-fold, FDR 2e-125**. Lost targets fall in
  the immune modules.
- Honest caveat: those gained targets are **depleted** of SOX2's own prior motif
  (**7.2% vs 17.0%**), so PANDA reached them through co-expression, not through SOX2 sites.

---

## 4:30–5:00 — Close

> SOX2 is the clearest subtype-specific regulator we found. It is amplified in 40% of LUSC and
> rises 38-fold; its copy number drives its expression; it binds its own locus alongside the
> squamous factors TP63 and KLF5; and the genes it gains are the genes LUSC turns on. The upstream
> regulators our network proposes remain a hypothesis — nothing in the public binding data supports
> them yet.

---

## Q&A backup

**"Is it prognostic?"** Don't claim it. Two papers disagree by subtype — amplification went with
*better* outcome in squamous tumours ([Wilbertz 2011](https://doi.org/10.1038/modpathol.2011.49)),
protein with *worse* outcome in stage I adenocarcinoma
([Sholl 2010](https://doi.org/10.1097/PAS.0b013e3181e5e024)) — and the Human Protein Atlas calls it
unprognostic in both TCGA cohorts. We ran no survival analysis, by decision.

**"Is SOX2 sufficient to cause LUSC?"** No. In mice it needs a cooperating loss: Sox2 gives squamous
tumours against Lkb1 loss ([Mukhopadhyay 2014](https://doi.org/10.1016/j.celrep.2014.05.036)), and
with Pten/Cdkn2ab loss it produces tumours resembling human LUSC
([Ferone 2016](https://doi.org/10.1016/j.ccell.2016.09.001)).

**"What raises SOX2 in LUAD, if not copy number?"** The best-supported answer is adaptive
induction, not amplification: inhibiting mutant EGFR with erlotinib relieves suppression of FOXO6,
which induces SOX2, which represses the pro-apoptotic genes BIM and BMF and so blunts drug-induced
death ([Rothenberg 2015](https://doi.org/10.7554/eLife.06132)). Note this is a *survival* response
in treated cells, and our GTEx-vs-TCGA data cannot test it.

**"Can LUAD become LUSC?"** In mouse models, yes. Lkb1 (Stk11) loss in KRAS-driven adenocarcinoma
drives lineage switching to squamous carcinoma, with loss of H3K27me3 and gain of active marks at
Sox2, ΔNp63 and Ngfr ([Zhang 2017](https://doi.org/10.1038/ncomms14922); this paper carries a
published correction, [Nat Commun 8:15901](https://doi.org/10.1038/ncomms15901)). Present it as a
model system, not as the usual origin of human LUSC.

**"What about NKX2-1?"** It is the competing alveolar lineage factor, and in our data it is a
top LUSC-specific *down* gene and a LUSC pink hub — consistent with competing lineage programmes.
Flag the limitation: NKX2-1 is absent from our TF prior, so PANDA could not score it.

**"Why is the UCSC browser view not showing a 38-fold jump?"** Because no public UCSC track measures
tumour expression. The BED track draws every gene the same size and puts the value in the label
(`SOX2_+5.26`); UCSC's GTEx track shows normal tissue only; and the H3K27Ac track has no lung
cell line in it. The fold change lives in our violin plot.

**"Immune angle?"** Tumour-intrinsic SOX2 has been reported to exclude cytotoxic T cells via CCL2
and regulatory T cells and to blunt checkpoint blockade
([Torres-Mejia 2025](https://doi.org/10.1158/2326-6066.CIR-24-0184)). Our lost-target sets fall in
the immune modules, which matches the direction — but that is bulk correlation, not mechanism.

---

## The caveats to keep in your pocket

1. Half the predicted regulators have no JASPAR matrix; only 3 have any binding data, none in lung.
2. Two of the five scanned matrices are low-complexity; their hits are repeat artefacts.
3. One normal control (GTEx lung) from a different study than TCGA: subtype biology and study
   effect are not separable here.
4. A PANDA edge is co-expression plus a motif prior. No binding, no perturbation.
5. No clinical variables anywhere, by decision.

---

## What I cut from the draft, and why

| Cut | Why |
|---|---|
| The 11-row LUAD/LUSC mechanism table | Far too much for 5 minutes; most rows are "context-dependent". Keep it as an appendix slide if the Q&A goes long |
| The EGF → wild-type EGFR → SOX2 → BCL2L1/Bcl-xL diagram | The verified survival mechanism is SOX2 **repressing BIM and BMF** after *mutant EGFR inhibition* (Rothenberg 2015), not Bcl-xL induction after EGF stimulation. Replaced by the Q&A answer above |
| PIK3CA/PI3K cooperation diagram | Overlaps with the better-supported 3q26 story. PKCι (PRKCI) is also on 3q26, is co-amplified, and has a direct, verified mechanism on SOX2 (T118) — use that instead |
| Sections 10, 10.1, 10.2 (lineage plasticity, AST) as main content | Interesting but mouse-model biology, and not what our data show. Moved to Q&A |
| "Other cancers it affects" | Only worth one clause if asked: the Human Protein Atlas puts glioblastoma (224.8 pTPM) just above LUSC (120.1) as the two highest-expressing cancers |

## What I corrected

- The draft cited "Nature" for the STK11 work; it is *Nature Communications* 2017, and that paper
  has a published correction, now noted.
- "38x over normal samples" is ours — it is specifically **LUSC vs GTEx normal lung, log2FC 5.26,
  FDR < 1e-300**, so attribute it to our limma analysis rather than to the literature.
