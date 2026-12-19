# Review of the SOX2 section, slides 13-17 of bst280.pptx

15 Dec 2026. Slides 18-19 left out as asked. Every image was matched to its source file by pixel
comparison, and every number below was checked against the committed result files.

## 1. Must fix before presenting

1. **Slide 17's "e. Regulatory elements" is the wrong picture.** It is the same embedded file as
   slide 15's panel b (the motif track). Panel E - `11_ucsc_E.png`, the 99 cCREs and H3K27Ac - is not
   in the deck at all. Your speaker note for e already describes E correctly; only the image is wrong.
2. **Slide 17's caption "f. Predicted regulator motifs - 26.5%" is wrong.** F is conservation and
   repeats, not motifs.
3. **Slide 14 note: "The CNV of SOX2 gene causes 40% of LUSC".** The data show SOX2 is *amplified in*
   39.8% of LUSC tumours, not that amplification causes them. Say: "SOX2 is amplified in 40% of LUSC
   tumours, and gained or amplified in 91%; in LUAD only 2% are amplified."
4. **Slide 13 note: "SOX2 present in all the unique modules".** SOX2 is a member of one: it is the #2
   hub of LUSC magenta = LUSC-9 (kME 0.86, rank 2 of 220). In LUAD it belongs to no module (grey,
   kME 0.01). It appears in all six scatter panels because PANDA scores every TF against every gene.
5. **Your module names do not match your teammates'.** Slide 13 uses WGCNA colours; slides 9-11 use
   numbers. The colour words also clash with how slide 10 *draws* them: your scatter says "LUSC pink:
   Alveolar", while slide 10 draws LUSC-8 Alveolar in green.

| Slide 13 (WGCNA colour) | Slides 9-11 (team name) | Genes |
|---|---|---|
| LUSC red | LUSC-6 Keratinization | 275 |
| LUSC magenta | LUSC-9 SOX2, xenobiotic metabolism | 220 |
| LUSC purple | LUSC-10 Chr3q genes | 197 |
| LUSC pink | LUSC-8 Alveolar identity/surfactant | 244 |
| LUAD brown | LUAD-3 Rho GTPase signalling | 661 |
| LUAD green | LUAD-5 Normal lung genes | 446 |

## 2. Suggested order

Now: 13 [TF scatter + copy-number figure + targets figure] -> 14 [violin + tissue rank + pan-cancer +
co-expression] -> 15 [A, B] -> 16 [C, D] -> 17 [B again, F].

The story should run: why SOX2 -> it is up in LUSC -> why it is up -> where it sits and what
regulates it -> what it regulates.

| Slide | Message | Images |
|---|---|---|
| 13 | Why SOX2 | the TF scatter (ideally only the LUSC-9 panel, enlarged) |
| 14 | 38-fold up in LUSC, and copy number explains it | violin; copy-number boxplot (moved from 13); pan-cancer bars |
| 15 | Where SOX2 sits, and only SOX2 changes | D, then A |
| 16 | Predicted regulators: motifs everywhere but the promoter | B, then F |
| 17 | Measured regulation: SOX2 on itself, plus squamous partners | E, then C |
| 18 (optional) | What SOX2 regulates | targets figure (moved from 13) |

- D before A: the map before the data on it.
- B with F: F's only job is to discount B, so they belong on one slide.
- E with C: both are measured, the regulatory landscape and who binds it. Ending on C ends on the
  strongest panel.
- **Move to backup:** the co-expression figure (no speaker note covers it, and slide 11 already makes
  the "co-expression differs by subtype" point) and, if 14 feels crowded, the tissue-rank figure.
- **Timing:** that is five figure-heavy slides, six with targets. In a 5-minute slot that is about a
  minute each. If it runs over, cut slide 18 to one sentence on 17 and fold D into 15's caption.
- **Panel letters:** in the new order the analysis letters run D,A / B,F / E,C. Either re-letter in
  presentation order or drop letters and rely on captions. Slides 13 and 14 also carry "A." twice
  while the figures inside have their own "a" and "b" - drop the slide-level letters there.

## 3. Titles and captions, slide by slide

Match slides 5, 6, 11 and 12: bold message title, top left, same position on every slide.
Slides 14, 16 and 17 have no title; 15's "Using UCSC Genome Browser :" names a tool, not a finding.

### Slide 13
- **Title:** "SOX2: hub of LUSC-9, and re-wired only in LUSC"
- **Subtitle (keep):** "Chr 3q26.33 · single-exon transcription factor · activator or repressor"
- **Scatter caption:** "Each dot is one of 802 TFs: change in its PANDA targeting of the module,
  LUAD (x) vs LUSC (y)"
- **Label on SOX2 in the LUSC-9 panel:** "SOX2: hub (kME 0.86); targeting up in LUSC (z 5.9), not
  LUAD"
- Have ready: SOX2 is not one of the coloured top-20 points. By size of change it is 138th of 802 for
  its own module. It was chosen for being both a hub and significantly re-wired only in LUSC, not for
  the biggest change.

### Slide 14
- **Title:** "SOX2 rises 38-fold in LUSC, and copy number explains it"
- **Violin:** "SOX2 expression, log2(TPM+1): 3.8-fold up in LUAD, 38-fold in LUSC". The axis is log2,
  so the medians on it (0.42, 1.99, 4.80) are not TPM; in TPM they are 0.34, 3.0 and 26.9.
- **Copy-number boxplot (moved from 13):** "mRNA tracks copy number in LUSC (rho 0.57), not LUAD
  (rho 0.08)"
- **Pan-cancer bars:** "Cancer's ranked by SOX2 amplification" -> "Cancers ranked by SOX2
  amplification: LUSC first, at 40%"
- **Tissue rank, if kept:** "LUSC tumours express SOX2 like the 16th-highest normal tissue; normal
  lung is 34th". The figure is correct (checked: LUSC 26.9 TPM ranks 16th, LUAD 3.0 TPM 27th).
  One subtlety: lung's 34th is the GTEx portal's value; our own recount3 lung would rank about 39th.
  The figure's footnote already says ranks are approximate.

### Slide 15 (D + A)
- **Title:** "Only SOX2 changes in its 100 kb neighbourhood"
- **D:** "SOX2: 2.5 kb, single exon, inside a SOX2-OT intron"
- **A:** "a. Expression Data - Log-fold changes in LUSC and LUAD" -> "Our log2 fold changes: SOX2
  +5.26 in LUSC (38x), +1.93 in LUAD (3.8x); neighbours filtered out (n.t.)"

### Slide 16 (B + F)
- **Title:** "Predicted regulators' motifs: everywhere except the promoter"
- **One line the audience needs:** where the regulators came from - "PANDA's 10 strongest predicted
  regulators of SOX2; all 10 gain edges in LUSC".
- **B:** "b. Predicted regulator motifs" -> "JASPAR hits for the predicted regulators: 111 CORE, 674
  UNVALIDATED; only 2 in the promoter, both UNVALIDATED"
- **F:** "Conservation and repeats: 26.5% of the window is repeat, but 79% of motif hits are"

### Slide 17 (E + C)
- **Title:** "Measured regulation: SOX2 binds itself, alongside the squamous programme"
- **E:** "e. Regulatory elements" -> "99 ENCODE cCREs; a promoter-like element at -267 bp; the H3K27Ac
  peak is H1 stem cells"
- **C:** "c. Real CHIP-seq binding : measured binding" -> "Measured binding (UniBind ChIP-seq): SOX2 at
  its own promoter, with TP63, KLF5, GRHL2 and ELF3". "CHIP" is "ChIP".

The on-panel labels for A-F are in `09_sox2_panel_interpretation.md`.

## 4. Speaker notes, line by line

- **13:** replace "SOX2 present in all the unique modules" with: "SOX2 is a member of one of the six
  modules - it is the second-strongest hub of LUSC-9. But because PANDA scores every TF against every
  gene, we can place it in all six: in LUSC it gains targeting of its own module and the chr3q module,
  and loses targeting of normal-lung and alveolar genes."
- **14:** the CNV sentence (item 3 above); delete the stray duplicate last line "In the normal Lung is
  34th among other"; "nrichement" -> "enrichment". If you quote medians, use TPM: 0.34, 3.0, 26.9.
- **15:** fine. Add "only 2 of those hits are in the promoter, both UNVALIDATED" - the panel visually
  suggests many, because UCSC draws each label to the left of its hit.
- **16 (d):** "the SOX2-OT's intron region (represented by the grey line)" is wrong: the grey bar is
  the +-50 kb window; SOX2-OT is the long green gene.
- **17 (e):** "5 promoter like regions at 12.7, 12.3, 10.7 kb upstream and 267 bp upstream" lists four
  positions for five elements; the fifth is +3.2 kb, downstream. And 63 + 30 + 5 = 98; the 99th is one
  CTCF-only element.
- **17 (f):** "26.5% of it is in repeats i.e a motif has a probability of 26% to be in the repeats" ->
  "26.5% of the window's DNA is repeat, so a hit placed at random would land in a repeat about a
  quarter of the time. 79% of ours do - three times chance."

## 5. Small fixes

- Slide 14: "Cancer's" -> "Cancers".
- Slide 15 title: trailing " :".
- Slide 16 caption: "SOX-OT" -> "SOX2-OT".
- Slide 13: six pen-ink strokes are embedded on the scatter, one per panel (probably marking SOX2).
  They do not render outside PowerPoint, so check them there. One is a 1.3-inch vertical stroke in the
  top-left panel, which looks accidental.

## 6. To check with the team

- **Six modules, or seven?** Slide 9 shows three LUAD-specific modules (LUAD-3, LUAD-5, LUAD-7), but
  the differential-TF analysis used two (LUAD-3 and LUAD-5). With slide 10's four, an attentive viewer
  counts seven while slide 13 says six. LUAD-7 is WGCNA `LUAD:black` (256 genes). Its best match in
  LUSC overlaps about as weakly (gene Jaccard 0.20) as LUAD-5's does (0.21), and LUAD-5 was counted
  as unique, so the files do not show why LUAD-7 was left out. Agree on one count, or say on slide 13
  why it is six.

## 7. Outside your section, quick catches

- Slide 3: the text box says "6,263 genes", but the chart beside it says 16,263 genes analysed. It
  looks like a dropped leading "1".
- Slide 11 ends "(SOX2 slides next)", but slide 12 (PANDA) comes first.
- Slides 1 and 4 have no message title ("BST 280"; "Keep all data").
