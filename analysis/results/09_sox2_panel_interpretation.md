# Reading the six UCSC panels (`11_ucsc_A.png` to `11_ucsc_F.png`)

Written 15 Dec 2026. Every number here comes from a committed result file; nothing is read off
the picture. The panels are the clean crops of `10_ucsc_gene_50kb_final.pdf`, highlight band only.

## One drawing convention to know first

In UCSC `pack` mode the label is drawn **to the left of its feature**, and the feature is the thin
`|` at the right-hand end of the text. So in panel B the `IRF1_MA0050.4` and `FOXD2_MA0847.4` text
sprawling across the orange promoter band belongs to hits whose ticks are elsewhere. **Text over
the band does not mean a hit in the band.** The committed count is the truth: two hits in the
promoter, at -326 and -309 bp, both UNVALIDATED. Say the number aloud; the picture suggests the
opposite.

The same convention is used correctly in E: `E2262669/prom` has its red tick inside the band, and
that is the -267 bp promoter element.

In both panels the vertical stacking is collision avoidance only. Height carries no information,
and the diamond shape in E is a drawing artefact, not a density profile.

## Panel by panel

| Panel | Proves | Does not prove |
|---|---|---|
| A | SOX2 is the only DE gene in the 100 kb window, in both subtypes | anything about magnitude: both rows are the same orange, and 38x vs 3.8x lives only in the text labels |
| B | motif hits are scattered with no concentration at the promoter, and the promoter's two hits come from the two untrustworthy matrices | that the regulators do not bind: absence of motif is not absence of binding, and 5 of the 10 have no matrix at all |
| C | measured binding at the locus is SOX2 on itself plus the squamous programme | that the self-binding is squamous-specific: the band also holds ESC and fibroblast datasets |
| D | SOX2 is 2.5 kb, single-exon, inside a SOX2-OT intron | nothing on its own; it is orientation |
| E | the promoter sits in a dense regulatory neighbourhood, with a promoter-like element at -267 bp | that the H3K27Ac peak is relevant: it is H1 embryonic stem cells |
| F | repeats cover 26.5% of the window, which is the baseline that makes B's 85% mean something | that the two promoter hits are themselves repeat junk - they are not (see below) |

### Detail that matters in C

**The self-binding inside the +-5 kb band is a mix of lineages.** Squamous (orange): `SOX2_tt`,
`SOX2_hnsc` x3, `SOX2_kyse70`. Stem and fibroblast (grey): `SOX2_bj-induced`,
`SOX2_HUES64--embryonic-stem-cells` x2. SOX2 autoregulating at its own promoter is a known
pluripotency feature and is not by itself a squamous finding.

**The four partners are not equally well supported here.**

| Partner | Sites in window / within 5 kb | Quality of the evidence on this panel |
|---|---|---|
| TP63 | 6 / 4 | strongest: a keratinocyte differentiation series (d0, d2, d4, d7), `TP63_JHU-029--laryngeal-squamous-cell-carcinoma`, `TP63_kyse70`, surface ectoderm. All stratified-epithelial lineage |
| KLF5 | 6 / 3 | `KLF5_HCC95--squamous-cell-lung-carcinoma` is the single most on-point dataset on the figure: squamous, and lung. Also BICR31 tongue squamous. KATO III (gastric) and HEK293T are not |
| GRHL2 | 7 / 1 | mostly MCF7 breast cancer, but the one site inside the band is `GRHL2_hbe`, human bronchial epithelial, which is the airway-relevant one |
| ELF3 | 13 / 7 | weakest: almost every site is `pdac-shctr` or `pdac-koklf5`, pancreatic ductal adenocarcinoma. Calling ELF3 a squamous partner rests on literature, not on this panel |

### Detail that matters in F, and a correction to the argument

26.5% is the share of the 102,512 bp window that RepeatMasker annotates as repeat. On its own it
says nothing; it is the **null expectation**. If motif hits fell at random, about 26.5% would land
in repeats. Against that baseline:

| TF | hits | in repeats | |
|---|---|---|---|
| ZNF182 | 518 | 438 | 85% |
| ZNF879 | 156 | 131 | 84% |
| FOXD2 | 44 | 29 | 66% |
| IRF1 | 46 | 17 | 37% |
| ZNF418 | 21 | 2 | 10% |
| **all** | **785** | **617** | **79%** |

So the scan as a whole is repeat-driven - 79% against a 26.5% baseline, three times over - and the
two UNVALIDATED matrices are the worst offenders. ZNF418 is the one that behaves well: at 10% it is
repeat-*depleted*. FOXD2 at 66% deserves more caution than it has been given, since it contributes
44 of the 111 CORE hits.

For scale: roughly half the human genome is repeat-derived, so at 26.5% this window is actually
repeat-*poor*. That makes 85% more striking, not less.

**The correction.** It is accurate to say the promoter's two hits come from matrices whose hits are
84-85% repeat. It would be wrong to let that be heard as "those two hits are repeat junk". They are
not. Checked individually, both have an empty `repeat_class`, both fall inside an Ensembl
Regulatory Build **enhancer**, both overlap **11 and 12 ENCODE TF clusters**, and the ZNF879 hit at
-326 bp also sits on a **phastCons conserved element**. The position is a genuinely occupied
regulatory spot; what is weak is the claim that *these particular matrices* explain it. State it
that way - it is both more honest and harder to attack:

> Only two of 785 hits fall in the promoter. Both come from UNVALIDATED matrices that put 84-85% of
> their hits in repeats, so I do not trust the factor assignment. The two positions themselves are
> real - not repeat, inside an annotated enhancer, with 11 to 12 ENCODE factors bound there - but
> nothing ties them to the regulators PANDA predicted.

What 26.5% does **not** indicate: that the region is junk. Transposable elements are co-opted as
genuine regulatory elements often enough that "in a repeat" is a reason for caution, not dismissal.

### Detail that matters in E

Besides the -267 bp element, there is a cluster of three *promoter-like* cCREs well upstream, at
-12.7, -12.3 and -10.7 kb. Promoter-like that far out usually means an alternative promoter or an
unusually strong enhancer cluster. The 99-element breakdown is 63 distal enhancer, 30 proximal
enhancer, 5 promoter-like, 1 CTCF, and it comes from the ENCODE3 registry; the panel draws ENCODE4
as well, which gives a different count.

### Detail that matters in A and D

SOX2-OT reads `n.t.`: the host lncRNA was filtered for low expression before DE, so there is no
result either way for it. And since SOX2 sits inside a SOX2-OT intron, SOX2-OT transcription runs
straight through the promoter being drawn; the two cannot be cleanly separated.

## The argument, and the objection it has to survive

Read B and C together: sequence predicts motifs for the ten regulators across the window, but
measured binding belongs to SOX2 itself and its squamous partners, and in the promoter the ten
contribute only two hits, from the two matrices F shows are the least trustworthy - though those
two positions are themselves real regulatory ground, as the F section above sets out.

The stem-cell signal running through C and E means the argument needs one more move, or it walks
into the obvious objection: *this locus is a known pluripotency hub, so what makes it about lung
squamous carcinoma?* The answer is that the stem signal is background and the squamous signal is
the finding - TP63 from keratinocytes and laryngeal carcinoma, KLF5 from a squamous lung line,
GRHL2 from bronchial epithelium, none of them ESC features - and that the subtype claim rests on
data that is not on these panels at all: 39.8% amplified in LUSC against 2.0% in LUAD, log2FC 5.26
against 1.93, hub of the LUSC magenta module (kME 0.86, rank 2 of 220) and nothing in LUAD. The
browser panels establish where and with whom; your own data makes the subtype claim.

## Questions to have an answer ready for

- **Why is SOX2-OT not tested?** Filtered for low expression before DE. No result either way.
- **Ten regulators predicted, none show up. Does that sink PANDA?** Three of the ten have ever been
  ChIP'd, none in lung or a squamous line, and seven have no public data at all. B is a negative on
  the motif side only; it is not a test of the prediction.
- **Isn't this just the ESC autoregulatory region?** See the paragraph above.

## Labels to add to the panels

Short enough to read at slide size. Place each as its own text box with a thin leader to the
feature; keep them to one font, 18 pt or larger, in dark grey except where a colour is named.

### A - your expression data
Panel title: **SOX2 is the only differentially expressed gene in 100 kb**

| Label | Where |
|---|---|
| `LUSC +5.26 = 38x up` | above right of the orange box, top row, in the project orange |
| `LUAD +1.93 = 3.8x up` | below right of the orange box, bottom row, in blue |
| `grey, n.t. = filtered out before testing` | left margin, pointing at any grey gene |
| `host lncRNA SOX2-OT: not tested` | pointing at the SOX2-OT bar |

### B - predicted-regulator motifs
Panel title: **Motif hits everywhere except where it matters**

| Label | Where |
|---|---|
| `111 CORE hits across 100 kb` | top left, over the upper block |
| `promoter: 2 hits, both UNVALIDATED` | directly above the highlight band, with a leader down to it |
| `674 UNVALIDATED hits, 85% inside repeats` | at the left of the thin bottom row |
| `labels sit left of their tick` | small, bottom right corner |

### C - real ChIP-seq binding
Panel title: **Measured binding: SOX2 on itself, plus the squamous programme**

| Label | Where |
|---|---|
| `orange = squamous carcinoma, grey = stem cells` | top right of the upper track |
| `13 SOX2 sites within 5 kb of the TSS` | above the band, upper track |
| `KLF5 in squamous lung carcinoma (HCC95)` | leader to the `KLF5_HCC95` tick, lower track |
| `TP63 across keratinocyte differentiation` | leader to the keratinocyte cluster, lower track |
| `ELF3 sites here are pancreatic` | small, at the ELF3 cluster, as a caveat |

### D - windows and genes
Panel title: **SOX2: 2.5 kb, single exon, inside a SOX2-OT intron**

| Label | Where |
|---|---|
| `SOX2: 2.5 kb, single exon` | above the short blue gene |
| `SOX2-OT runs through the promoter` | along the long green gene |
| `grey bar = gene +-50 kb` | left end of the grey bar |
| `black box = promoter, -1 kb/+500 bp` | leader to the small black box |

### E - regulatory elements
Panel title: **A dense regulatory neighbourhood**

| Label | Where |
|---|---|
| `99 cCREs: 63 distal, 30 proximal, 5 promoter, 1 CTCF` | top left |
| `promoter element at -267 bp` | leader to the red tick inside the band |
| `3 more promoter-like at -13 to -11 kb` | leader to the upstream red ticks |
| `H3K27Ac peak is H1 stem cells, not squamous` | at the tall peak, as a caveat |

### F - conservation and repeats
Panel title: **Repeats cover 26.5% of this window**

| Label | Where |
|---|---|
| `26.5% of the window is repeat` | over the RepeatMasker row |
| `this is why B's UNVALIDATED hits are discounted` | below, smaller |

If a panel has to carry only one label, use the second row of each table: that is the one the
argument rests on.
