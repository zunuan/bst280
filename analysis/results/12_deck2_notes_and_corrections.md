# Deck 2 (bst280-2.pptx), slides 13-19: corrections and full speaker notes

Checked 15 Dec 2026. Every image matched to its source by pixel comparison; every number checked
against a committed result file.

## 0. What you fixed since the last version — all confirmed

- Panel **E is in** (slide 17); the duplicate of panel B is gone.
- Slide 13 uses the **corrected six-panel scatter** with the team's module names.
- "SOX2 present in all the unique modules" is now "**SOX2 present in the LUSC-9**". Correct.
- "The CNV causes 40% of LUSC" is now "**in 40% of LUSC ... SOX2 gene is amplified**". Correct.
- Panel D's note now says SOX2-OT is "the **green** line". Correct — it was grey before.
- The targets slide is in as slide 18, and the mechanism (HMG box, OCT4 to p63) has reached the notes.
- Slide 17 now lists **all five** promoter-like elements, downstream one included.

## 1. Two passages

### 1a. The biology, from NCBI  (for the function slide / to speak)

> An intronless, single-exon gene lying inside a SOX2-OT intron. Its HMG box binds the DNA **minor
> groove and bends the helix**, so SOX2 shapes chromatin as much as it recruits machinery. NCBI
> describes it as a regulator of embryonic development and cell fate, required for stem-cell
> maintenance in the CNS. Losing one copy prevents an eye forming — **dosage, not presence, is the
> biologically active variable.**

The respiratory-epithelium role is well established in the literature but is *not* in NCBI's RefSeq
summary, which names the CNS and the stomach. Attribute it to the literature, not to NCBI.

### 1b. Closing summary — you close the talk, so this covers the whole presentation  (slide `09_summary.png`)

One-line summary of the presentation:

> **LUAD and LUSC change many of the same genes but wire them differently — and SOX2 is where that
> difference is sharpest.**

Spoken close, about 60 seconds:

> We asked what separates lung adenocarcinoma from lung squamous carcinoma. At the level of single
> genes, less than you might expect: both change thousands against normal lung, 3,119 of them shared,
> and over 97% of those move in the same direction whatever threshold we use.
>
> The difference is in the wiring. Built separately, most co-expression modules have a counterpart in
> the other subtype — but a few have none, and the clearest is a keratinization programme that only
> LUSC builds. The regulatory networks agreed with the expression ranking almost everywhere the two
> could be compared.
>
> That pointed us at SOX2: of 802 transcription factors, the one that hubs a module existing only in
> LUSC, gains targeting there and not in LUAD, and belongs to no LUAD module at all. A stem-cell
> factor that normal lung switches off, amplified back on in 40% of squamous tumours, swapping its
> partner from OCT4 to p63 and rebuilding a proliferative programme around itself.
>
> So these two cancers differ less in **which** genes they change than in **how** those genes are
> connected — and SOX2 is where that difference is sharpest.

The 3,119 shared genes and the 97% direction agreement are from slide 6; the keratinization module
with no LUAD twin is slide 11; the network-versus-expression agreement is slide 12. Check those three
with whoever presented them before you quote them.

## 2. Rubric gaps still open

The rubric is: *deep dive into functional role, (a) using NCBI, (b) making a UCSC track.*

**2.1 NCBI is still named nowhere.** Slides credit cBioPortal, GTEx, UniBind, JASPAR, ENCODE, UCSC —
not NCBI, which the rubric names explicitly. You have the full record (Gene ID 6657). The slide
`01_what_sox2_is.png` carries it and is not in the deck. If you add only one thing, add that.

**2.2 You never say the UCSC tracks are yours.** Every panel's track titles read "BST280 SOX2 deep
dive:", but nobody is told those were built and uploaded by you. One line on slide 15:

> Seven custom tracks built from our own limma, JASPAR and UniBind results and uploaded to UCSC.
> Every track named "BST280" is ours; GENCODE, cCREs, H3K27Ac, conservation and RepeatMasker are UCSC's.

**2.3 Slide 13's scatter is unreadable at that size.** Six panels shrunk to half a slide puts the
labels near 7 pt — fine printed, invisible projected. `02_why_sox2.png` is the LUSC-9 panel alone at
18 pt and carries SOX2's hub numbers.

## 3. Speaker notes, slide by slide

Timed for five minutes. Figures in brackets are what to point at.

### Slide 13 — why SOX2 (about 50 s)

> SOX2 is a stem-cell transcription factor. Normal lung switches it off as cells mature, and it sits
> on chromosome 3q26.33 as a single-exon gene inside an intron of the long non-coding RNA SOX2-OT.
>
> We picked it from the differential transcription-factor analysis. [point at LUSC-9, top middle]
> Each dot is one of 802 TFs; the axes are how much that factor's targeting of the module changes in
> LUAD and in LUSC. SOX2 is the second-strongest hub of LUSC-9 — a module that exists only in
> squamous tumours — and its targeting of its own module rises significantly in LUSC but not in LUAD.
> In the LUAD network it belongs to no module at all.
>
> Of the five candidates we looked at, only SOX2 and FOXE1 were cleanly LUSC-specific, and SOX2 beat
> FOXE1 on hub rank, on re-wiring strength and on fold change.

*If asked why it is not one of the coloured top-20 dots:* by raw size of change it is 138th of 802.
We chose it for being a hub **and** re-wired in one subtype only, not for the biggest change.

### Slide 14 — how much, and why (about 60 s)

> [violin] SOX2 rises 3.8-fold in LUAD and 38-fold in LUSC over normal lung. In LUSC that is a log2
> fold change of 5.26, with an FDR below 1e-300, and it is the 21st largest increase of 1,614
> up-regulated genes.
>
> [copy number] The reason is copy number. In LUSC, SOX2 mRNA tracks the GISTIC copy-number call with
> a correlation of 0.57; in LUAD that correlation is 0.08. And SOX2 is almost never mutated — three
> missense changes in LUSC and one in LUAD across the whole PanCancer Atlas. So this is an
> amplification story, not a mutation story.
>
> [pan-cancer] Across 25 TCGA cohorts, lung squamous has the highest SOX2 amplification of any
> cancer: 40% amplified, 91% with at least a gain, against 2% in lung adenocarcinoma. Four of the top
> five are squamous. Ovarian serous, second, is not — worth saying before someone asks.
>
> [tissue rank] And the amount matters: normal lung ranks 34th of 54 GTEx tissues for SOX2, while LUSC
> tumours reach the level of the 16th-highest normal tissue.

*Mechanism, if there is time:* the HMG box binds the minor **groove** and bends the DNA by about 70
degrees, so SOX2 is an architectural factor. In stem cells its partner is OCT4; in squamous carcinoma
it switches to p63. And PKC-iota, which sits on 3q26 next to SOX2, phosphorylates it at T118 — so the
amplicon delivers both the factor and its activating kinase.

### Slide 15 — our data on the genome, and the predicted regulators (about 45 s)

> These next three slides are the UCSC Genome Browser. Seven of the tracks are ours: we built them
> from our own limma results, our JASPAR motif scan and UniBind, and uploaded them as custom tracks.
> Everything labelled BST280 is ours; GENCODE, the cCREs, H3K27Ac, conservation and RepeatMasker are
> UCSC's own.
>
> [panel a] This is our differential expression drawn on the chromosome. SOX2 is the only coloured
> gene in the whole 100 kb window — plus 5.26 in LUSC, plus 1.93 in LUAD. Every neighbour reads "n.t.",
> not tested, because they were filtered for low expression.
>
> [panel b] These are sequence matches for the ten regulators PANDA predicted for SOX2 — where they
> *could* bind, not where they do. 111 CORE hits across the window, 674 from unvalidated matrices.
> But in the promoter itself, highlighted, there are only two hits, and both are from the unvalidated
> set.

*Watch out:* the labels sprawl across the highlight band, which makes it look like many hits are in
the promoter. UCSC draws each label to the left of its hit. Say the number — two — out loud.

### Slide 16 — measured binding (about 50 s)

> [panel c] This is measured binding, from UniBind's ChIP-seq collection. The top track is SOX2 on its
> own locus: 39 sites, 23 of them from squamous carcinoma lines, and 13 within 5 kb of the start site.
> The bottom track is the squamous partners — TP63, KLF5, GRHL2 and ELF3.
>
> The strongest single dataset here is KLF5 in HCC95, a squamous **lung** carcinoma line, and TP63
> across a keratinocyte differentiation series. I should flag that the ELF3 sites come from pancreatic
> lines, so ELF3 as a squamous partner rests on the literature rather than on this panel.
>
> [panel d] And for orientation: SOX2 is the short blue gene, 2.5 kb and a single exon, sitting inside
> an intron of SOX2-OT, the long green gene running the full width.

*The objection to expect:* this locus is a known pluripotency hub — SOX2 binds its own promoter in
embryonic stem cells too, and you can see the HUES64 and iPSC datasets in the band. The squamous
signal is the finding: TP63 from keratinocytes, KLF5 from squamous lung, GRHL2 from bronchial
epithelium. None of those are stem-cell features.

### Slide 17 — the regulatory landscape, and why the motifs do not count (about 40 s)

> [panel e] The promoter sits in a dense regulatory neighbourhood: 99 ENCODE candidate regulatory
> elements in 100 kb — 63 distal enhancers, 30 proximal enhancers, 5 promoter-like and one CTCF site.
> The promoter-like ones are in red: three well upstream at 12.7, 12.3 and 10.7 kb, one at 267 bases
> upstream, and one 3.2 kb downstream.
>
> One caveat: the tall H3K27Ac peak is H1 embryonic stem cells, not a squamous cell type.
>
> [panel f] And this is why we discount the motif hits. Repeats cover 26.5% of this window, so a motif
> placed at random lands in one about a quarter of the time. In our scan 79% of the hits land in
> repeats, and for the two unvalidated matrices it is 85% and 84%. A matrix that matches a repeat
> consensus hits everywhere in the genome, so those hits tell us about the matrix, not about SOX2.

*An honest point if pressed:* the two promoter hits themselves are **not** in repeats — they sit in an
annotated enhancer with 11 to 12 ENCODE factors bound. The position is real; what is weak is the claim
that those particular matrices explain it.

### Slide 18 — what SOX2 regulates (about 35 s)

> Finally, what it does. We took the top and bottom 5% of SOX2's outgoing edge change — 810 targets
> each way — and asked where they land.
>
> In LUSC, the genes SOX2 gains are the genes that go up: odds ratio 4.27, and only 0.05 against the
> down-regulated genes. The targets it loses go the other way.
>
> And they are not random: the gained targets sit in cell-cycle modules, the lost targets in immune
> and motile-cilia modules. So in squamous tumours SOX2 turns toward proliferation and away from the
> immune and ciliated-airway programmes of normal lung.
>
> One honest caveat: these are network-inferred edges. The gained targets are actually depleted of
> SOX2's own binding motif, so we are not claiming direct binding at each one.

## 4. Corrections

| Slide | Now | Change to |
|---|---|---|
| 17 | caption "f. Predicted regulator motifs" | **"f. Conservation and repeats — 26.5% of the window is repeat"**. Panel f is not motifs; it is the only caption in the section naming the wrong data |
| 17 note | "a motif placed at random ... about probability of 79% in out case" | **79% is our figure, not chance.** Chance is 26.5%. Use the wording in the slide-17 notes above — as written it inverts the argument |
| 17 note | "63 distal, 30 proximal, 5 promoter-like" (= 98) | add "**and 1 CTCF-only element**" so the count reaches 99 |
| 14 | four figures, no title | title it, or split expression from cause |
| 13 / 14 vs 15-17 | "A", "B", "C" then "a"-"f" | one scheme: letter everything in presentation order, or drop letters |
| 14 | "Cancer's ranked by SOX2 amplification" | "Cancers ranked by SOX2 amplification" |
| 14 note | "minor grove" | "minor groove" |
| 14 note | "increased enrichement" | "enrichment" |
| 14 note | trailing duplicate "In the normal Lung is 34th among other;" | delete |
| 14 note | "Main mechanism is the CNV; the HMG box binds..." | two separate points: amplification is the *cause of the rise*; the HMG box is *how the protein works* |
| 16 | "Real CHIP-seq binding" | "Real ChIP-seq binding" |
| 16 | "SOX-OT intron region" | "SOX2-OT intron region" |
| 15 note | "log-fold chances" | "log-fold changes" |
| 17 note | "in out case", "repreat" | "in our case", "repeat" |

## 5. If you are over time

Cut **slide 17**. It is the most contextual, and its H3K27Ac peak needs a caveat anyway. That leaves
13, 14, 15, 16, 18 — and the argument still runs end to end. Do not cut 18: it is the only slide that
shows what SOX2 *does*, which is the rubric's main clause.
