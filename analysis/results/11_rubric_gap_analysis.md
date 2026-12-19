# Does the SOX2 deep dive meet the rubric?

Rubric: *"Select a gene and perform a deep dive into its functional role, including (a) using NCBI to
find relevant information, (b) making a track on the UCSC Genome Browser."*

Checked 15 Dec 2026 against the deck (slides 13-18 as redrawn) and the repo. Every fact below is from
a committed result file or was re-verified today; sources named.

## Verdict

| Rubric clause | State | What is missing |
|---|---|---|
| (b) Make a UCSC track | **Met in full** | but never *claimed*: no slide says the BST280 tracks are ours |
| (a) Use NCBI | **Done, but invisible** | the NCBI Gene record is in `06_sox2_literature.md`; not one slide names NCBI |
| Deep dive into **functional role** | **The real gap** | the deck says where SOX2 is and how much; barely what it *does* |

The work exists. The deck does not show it. All three fixes are presentational.

## 1. Claim the UCSC track (one line, zero new work)

Seven custom tracks were built and uploaded: LUSC log2FC, LUAD log2FC, JASPAR CORE motifs, JASPAR
UNVALIDATED motifs, UniBind SOX2 sites, UniBind partner sites, and the two analysis windows
(`results/06_sox2_ucsc_custom_tracks.txt`, 1,115 lines). Every panel's track titles already begin
"BST280 SOX2 deep dive:", but a marker skimming the slides sees browser screenshots and may assume
the browser was only *read*.

Add to slide 15, under the first panel:

> Seven custom tracks built from our own limma, JASPAR and UniBind results and uploaded to UCSC.
> Every track named "BST280" is ours; GENCODE, cCREs, H3K27Ac, conservation and RepeatMasker are UCSC's.

Worth one extra sentence aloud: the track file sets its own display settings (`browser hide all`,
per-track visibility), so the view is reproducible from the file rather than hand-configured.

## 2. Make NCBI visible — it is named in the rubric and appears nowhere on the slides

The deck currently credits cBioPortal, GTEx, UniBind, JASPAR, ENCODE and UCSC. Not NCBI. Yet the full
NCBI Gene record was read and recorded (`06_sox2_literature.md` section 1, Gene ID 6657, updated
6 Dec 2026). Re-verified today through MyGene.info, which serves NCBI's record.

What to put on a slide, all of it from NCBI:

| Field | Value | Why it earns slide space |
|---|---|---|
| Gene ID | **6657**, SRY-box transcription factor 2, HGNC:11195 | the identifier that says NCBI was used |
| RefSeq | **NM_003106.4 -> NP_003097.1**, 317 aa; RefSeqGene NG_009080.1; CCDS3239.1 | the canonical transcript behind every coordinate in the deck |
| Structure | **intronless, single exon**, inside an intron of SOX2-OT | already shown in panel D — credit it to NCBI |
| Conserved domains (NCBI CDD) | **cd01388 SOX-TCF_HMG-box, aa 40-111**; **pfam12336 SOXp, aa 110-200** | the lollipop figure already draws these |
| Phenotype | **SOX2 anophthalmia syndrome, OMIM 206900**; ClinGen: haploinsufficiency, *sufficient evidence* | see below - the best single functional fact in the deck |
| RefSeq summary | stem-cell maintenance in the CNS; regulates gene expression in the stomach; mutations cause optic nerve hypoplasia and syndromic microphthalmia | NCBI's own one-paragraph statement of function |
| Interactions | 1,369 records; BioGRID includes **ACTL6A** | ACTL6A is itself a 3q26 gene and a member of this project's LUSC-10 (chr3q) module |

**The dosage argument.** Losing one copy of SOX2 causes a severe eye malformation
(haploinsufficiency, ClinGen "sufficient"); gaining copies is what 40% of LUSC tumours do. The same
gene is damaging in both directions, which is exactly why a copy-number story is the right frame for
it. No other fact in the deck ties the normal biology to the cancer biology so directly, and it costs
one sentence.

## 3. The functional-role gap: what SOX2 *does*

The deck answers where SOX2 sits, how much of it there is, and who binds its promoter. It barely
answers what the protein does. Slide 13's "Can act as transcriptional activator or repressor" is the
only line on function, and it is vague.

### 3a. Mechanism — already researched, never presented

`06_sox2_literature.md` section 2b has four mechanism papers, all PMID-verified, and none reaches a
slide. The three-step account:

1. **Binds the minor groove and bends the DNA.** The HMG box (aa 40-110) bends the helix by about 70
   degrees, so SOX2 is an architectural factor, not only a recruiter. Single-molecule FRET shows the
   bend is not one fixed state and shifts with SOX2 dosage - [Moosa 2018](https://doi.org/10.3390/ijms19123865) (not read in full).
2. **Switches partner between tissues.** In stem cells the partner is OCT4, and the crystal structure
   shows the DNA sequence choosing the arrangement - [Reményi 2003](https://doi.org/10.1101/gad.269303) (not read in full).
   In squamous carcinoma the partner is **p63**: 2,426 high-confidence SOX2-p63 co-occupied regions in
   KYSE70, TT and HCC95, with OCT4 protein undetectable - [Watanabe 2014](https://doi.org/10.1172/JCI71545).
   **This is the single most relevant mechanism fact for this project**, and panel C already shows
   TP63 binding at the locus, so slide and mechanism corroborate each other.
3. **Switched on by a co-amplified kinase.** PKCι (PRKCI), *itself on 3q26*, phosphorylates SOX2 at
   T118; the T118A mutant cannot occupy the HHAT promoter or restore clonal growth -
   [Justilien 2014](https://doi.org/10.1016/j.ccr.2014.01.008). T118 sits just past the HMG box, at the
   start of the SOXp region. So the 3q26 amplicon delivers both the transcription factor and its
   activating kinase.

Also worth a clause: SOX2 is a **pioneer factor** - it binds nucleosomal DNA and opens silent
chromatin - [Soufi 2015](https://doi.org/10.1016/j.cell.2015.03.017) (not read in full). That explains how one
amplified TF can rewire a whole programme.

### 3b. Gene Ontology (NCBI/QuickGO) — fetched 15 Dec 2026, UniProt P48431

35 biological-process annotations, 24 distinct terms, 16 of them experimentally supported. The ones
that matter here:

- **somatic stem cell population maintenance** (IDA, IMP)
- **positive regulation of transcription by RNA polymerase II** (IDA)
- **negative regulation of cell cycle G1/S phase transition** (IDA)
- **negative regulation of canonical Wnt signaling** (IDA)
- **endodermal cell fate specification** (IDA); **response to growth factor** (IDA)
- eye, forebrain, inner-ear and pituitary development (IEP) - the developmental role behind the OMIM phenotype

Note the tension worth naming: GO records SOX2 as a *negative* regulator of G1/S, yet in LUSC its
gained targets are enriched in cell-cycle modules. Different context, opposite sign - that is the
partner-switching story again, and raising it yourself is better than being asked.

### 3c. What SOX2 regulates **in your own data** — the figure currently cut

`06_sox2_targets.png` is the project's own evidence of functional role, and my reordering dropped it.
From `06_sox2_summary.md`:

- LUSC: gained targets vs up-regulated genes **OR 4.27** (95% CI 3.62-5.03, FDR 1.1e-57); gained vs
  down **OR 0.05**; lost vs down **OR 3.10**. The direction is clean.
- Gained targets land in cell-cycle modules: **LUSC:blue 5.7-fold** (FDR 2.1e-125), LUAD:turquoise
  4.5-fold. Lost targets land in **immune (LUAD:magenta 4.4-fold)** and **motile-cilia (LUSC:tan
  3.9-fold)** modules.
- In LUAD the same ORs are 1.76 / 0.16 / 2.28 - same signs, a third of the effect.

One sentence: *in LUSC, SOX2 turns toward proliferation and away from the immune and ciliated-airway
programmes of normal lung.* That is a functional-role claim from the project's own network, and it is
the only place the deck earns the word "role".

Keep the honest negative with it: the gained targets are **depleted** of SOX2's own motif (7.2% vs
17.0%), so these are network-inferred edges, not demonstrated direct binding.

### 3d. Two external cross-checks already downloaded, never shown

From `hpa_SOX2_full_record.json` (Human Protein Atlas): protein class **cancer-related / transcription
factor**; molecular function **activator, DNA-binding, developmental protein**; subcellular location
**nucleoplasm**; RNA specificity **cancer enhanced**, highest in glioblastoma (224.8 pTPM) and
**lung squamous cell carcinoma (120.1)**. An independent dataset putting LUSC second across all
cancers is a one-line external validation of the headline result.

## 4. Recommended running order

Eight slides is too many for five minutes, so the function slide replaces narration elsewhere.

| # | Slide | Change |
|---|---|---|
| 13 | **What SOX2 is and what it does** | **NEW** - NCBI identity block, domain diagram, GO terms, the OMIM dosage point |
| 14 | SOX2: hub of LUSC-9, re-wired only in LUSC | the redrawn LUSC-9 scatter |
| 15 | 38-fold up in LUSC, amplified in 40% | violin + pan-cancer bars |
| 16 | Only SOX2 changes in its neighbourhood | D + A, **plus the "our seven tracks" line** |
| 17 | Motifs everywhere except the promoter | B + F |
| 18 | Measured binding: SOX2 + the squamous programme | C (E to backup if time is short) |
| 19 | **What SOX2 regulates** | **RESTORED** - the targets figure |

If it must stay at six slides: fold the NCBI identity block into the existing slide 13 as a left-hand
column, and put the targets result on the same slide as C. Do not drop both - between them they are
the only slides that address "functional role", which is the rubric's main clause.

## 5. Priority

1. **Add the NCBI identity + function slide.** The rubric names NCBI; the deck never does. Highest
   risk, lowest effort - the content is already written in `06_sox2_literature.md`.
2. **Restore the targets figure.** It is the only evidence of what SOX2 *does* in this dataset.
3. **Say the tracks are yours.** One sentence protects a rubric point that is already fully earned.
4. **Add the p63 partner-switch and the PKCι/3q26 co-amplification.** Two sentences; they convert the
   deck from descriptive to mechanistic, and both corroborate panels already on screen.
