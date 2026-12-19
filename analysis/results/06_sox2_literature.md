# SOX2: the NCBI Gene record and the literature (proposal section IV.a)

Read 12–13 December 2026. The NCBI Gene record was read on NCBI; every paper below was verified on PubMed
(title, journal, year, PMID), and Europe PMC returned an abstract for all 13. Findings are paraphrased.

## 1. The NCBI Gene record (Gene ID 6657, updated 6 Dec 2026)

| Field | Value |
|---|---|
| Official symbol / name | SOX2, SRY-box transcription factor 2 (HGNC:11195); also known as ANOP3, MCOPS3 |
| Type, RefSeq status | protein coding; REVIEWED |
| Location | 3q26.33; GRCh38.p14 NC_000003.12 (181,711,925–181,714,436), + strand, **1 exon**; GRCh37.p13 NC_000003.11 (181,429,713–181,432,224); T2T-CHM13v2.0 NC_060927.1 (184,516,501–184,519,012) |
| Identifiers | Ensembl ENSG00000181449; MIM 184429; RefSeqGene NG_009080.1; CCDS3239.1 |
| Transcript / protein | NM_003106.4 → NP_003097.1, transcription factor SOX-2, 317 aa; ENST00000325404.3 / ENSP00000323588.1; UniProtKB/Swiss-Prot P48431 |
| Conserved domains | cd01388 SOX-TCF_HMG-box (aa 40→111); pfam12336 SOXp (aa 110→200) |
| Interactions | 1,369 records. HPRD lists NR5A1, POU2F1 and POU5F1; BioGRID adds ACTL6A, itself a 3q26 gene and a member of the LUSC purple (3q) module in this project |
| Orthologs | 869 (NCBI Datasets) |
| Phenotype | SOX2 anophthalmia syndrome (OMIM 206900); ClinGen rates haploinsufficiency as having sufficient evidence |
| Pathways | 32: 17 Reactome, including transcriptional regulation of pluripotent stem cells (R-HSA-452723) and the POU5F1/SOX2/NANOG pair that activates proliferation genes (R-HSA-2892247) and represses differentiation genes (R-HSA-2892245); 15 WikiPathways, including Wnt signalling and pluripotency (WP399) and the three germ-layer differentiation maps (WP2857, WP2853, WP2858) |
| RefSeq summary | An intronless member of the SOX family; keeps stem cells going in the central nervous system and takes part in stomach epithelium; mutations cause optic nerve hypoplasia and microphthalmia; the gene sits inside an intron of SOX2-OT |

Two facts above matter for how the rest of the deep dive reads. SOX2 is a **single-exon gene inside the SOX2-OT
intron**, so its promoter is one small window rather than several alternative first exons; and the protein's DNA
contact is the HMG box, the region this project's data say nothing about, since no cohort here carries a recurrent
coding change in it.

## 2. Papers: the cancer genetics (13)

Ordered by what they establish. Every claim is this folder's paraphrase of the paper's own abstract or result.

| # | Paper | PMID | What it shows |
|---|---|---|---|
| 1 | Bass AJ et al., *Nat Genet* 2009;41(11):1238–42 | [19801978](https://pubmed.ncbi.nlm.nih.gov/19801978/) | The amplification peak at 3q26.33 in lung and oesophageal squamous carcinoma contains SOX2. Knocking SOX2 down stops lung and oesophageal lines from growing and from growing without anchorage; forcing it into immortalised tracheobronchial cells transforms them when FOXE1 or FGFR2 is raised alongside. The authors call SOX2 a lineage-survival oncogene. |
| 2 | Hussenet T et al., *PLoS One* 2010;5(1):e8960 | [20126410](https://pubmed.ncbi.nlm.nih.gov/20126410/) | Array CGH over 136 lung squamous tumours puts recurrent 3q26.3 amplification in a fifth of them, inside a 2 Mb core that holds SOX2. Nuclear SOX2 staining is common. Raising SOX2 in non-tumorigenic bronchial epithelial cells makes them tumorigenic in mice. |
| 3 | McCaughan F et al., *Am J Respir Crit Care Med* 2010;182(1):83–91 | [20299530](https://pubmed.ncbi.nlm.nih.gov/20299530/) | Molecular copy-number counting across 19 preinvasive bronchial biopsies: every high-grade lesion carries 3q amplification and no low-grade one does. In three patients followed over time, SOX2 copy number climbed as the lesion progressed. The minimal amplified region holds 17 genes, SOX2 and PIK3CA among them. |
| 4 | Cancer Genome Atlas Research Network, *Nature* 2012;489(7417):519–25 (Crossref lists an erratum for this record) | [22960745](https://pubmed.ncbi.nlm.nih.gov/22960745/) | The reference LUSC genome paper: 178 tumours, TP53 mutated in nearly all, and squamous differentiation genes altered in 44%, the class SOX2 amplification belongs to. It is the cohort this project's TCGA LUSC samples come from. |
| 5 | Wilbertz T et al., *Mod Pathol* 2011;24(7):944–53 | [21460799](https://pubmed.ncbi.nlm.nih.gov/21460799/) | FISH and immunohistochemistry over 891 samples in two population cohorts. High-level SOX2 amplification occurs in 8% of squamous carcinomas and in none of the adenocarcinomas. Within squamous tumours, higher SOX2 went with lower grade, smaller size and less metastasis, and with longer overall survival. |
| 6 | Sholl LM et al., *Am J Surg Pathol* 2010;34(8):1193–8 | [20631605](https://pubmed.ncbi.nlm.nih.gov/20631605/) | The opposite sign in adenocarcinoma: among 104 stage I LUAD, half stained for Sox2, and those patients progressed sooner (49% vs 82% free at 5 years) and lived less long (54% vs 79%). So the prognostic direction of SOX2 depends on the subtype. |
| 7 | Justilien V et al., *Cancer Cell* 2014;25(2):139–51 | [24525231](https://pubmed.ncbi.nlm.nih.gov/24525231/) | PRKCI and SOX2, co-amplified on 3q26, work together: PKCι phosphorylates SOX2 and brings it to the HHAT promoter, which turns on Hedgehog ligand production and keeps a stem-like state. Primary LUSC tumours over-express all three. |
| 8 | Watanabe H et al., *J Clin Invest* 2014;124(4):1636–45 | [24590290](https://pubmed.ncbi.nlm.nih.gov/24590290/) | ChIP-seq shows SOX2 binding different places in squamous carcinoma than in embryonic stem cells: it partners p63 rather than OCT4, the two occupy many loci together, and they jointly drive ETV4, which SOX2-amplified lines need to survive. |
| 9 | Mukhopadhyay A et al., *Cell Rep* 2014;8(1):40–9 | [24953650](https://pubmed.ncbi.nlm.nih.gov/24953650/) | Delivering Sox2 to the mouse lung produces squamous tumours only where Lkb1 is lost. The tumours look like human LUSC by histology and markers, and they turn on STAT and mTOR. |
| 10 | Ferone G et al., *Cancer Cell* 2016;30(4):519–32 | [27728803](https://pubmed.ncbi.nlm.nih.gov/27728803/) | In mice carrying combinations of human LUSC lesions, SOX2 over-expression with Pten and Cdkn2ab loss gives tumours resembling human LUSC, while FGFR1 does not. Targeting club or AT2 cells instead of basal cells still gives squamous tumours, in a more peripheral location, so SOX2 sets the squamous fate from several cells of origin. |
| 11 | Kim BR et al., *PLoS Biol* 2016;14(11):e1002581 | [27880766](https://pubmed.ncbi.nlm.nih.gov/27880766/) | In primary human tracheobronchial basal cells, SOX2 and smoking-activated PI3K together start the squamous injury response, with SOX9 repressed. Because copy-number gains of SOX2 and PIK3CA at 3q26-28 co-occur in dysplasia and appear in the great majority of LUSC, the authors argue that the gains lock cells in that state instead of letting them return to mucociliary differentiation. |
| 12 | Mollaoglu G et al., *Immunity* 2018;49(4):764–779.e9 | [30332632](https://pubmed.ncbi.nlm.nih.gov/30332632/) | Sox2 over-expression with Lkb1 loss reproduces the gene expression and the immune infiltrate of human squamous NSCLC, neutrophils included, with NKX2-1 down. Mis-expressing Sox2 in Kras adenocarcinomas recruits neutrophils through CXCL5, and NKX2-1 holds back the adeno-to-squamous switch that SOX2 drives. |
| 13 | Torres-Mejia E et al., *Cancer Immunol Res* 2025;13(4):496–516 | [39745382](https://pubmed.ncbi.nlm.nih.gov/39745382/) | Tumour-intrinsic SOX2 keeps cytotoxic T cells out of the tumour core and makes checkpoint blockade fail. The route runs through CCL2 and the regulatory T cells it recruits; depleting those restores CD8 infiltration and, with checkpoint blockade, slows growth. |

## 2b. Mechanism of action: how the protein works

Four further papers, verified the same way, cover the molecular mechanism rather than the cancer genetics.
They are what the slide schematic is drawn from.

| # | Paper | PMID | What it shows |
|---|---|---|---|
| 14 | Reményi A et al., *Genes Dev* 2003;17(16):2048–59 | [12923055](https://pubmed.ncbi.nlm.nih.gov/12923055/) | The crystal structure of a POU/HMG/DNA ternary complex. Oct4 and Sox2 dimerise on DNA in more than one arrangement, and which one forms is set by the enhancer sequence rather than by the proteins alone, so the same pair can be wired differently at different targets |
| 15 | Soufi A et al., *Cell* 2015;161(3):555–68 | [25892221](https://pubmed.ncbi.nlm.nih.gov/25892221/) | Why SOX2 can open silent chromatin. Oct4, Sox2 and Klf4 bind nucleosomes in vitro and prefer silent, nucleosome-rich sites in vivo; pioneer activity comes down to whether the DNA-binding domain can read a partial motif on the nucleosome surface |
| 16 | Liu Z, Kraus WL, *Mol Cell* 2017;65(4):589–603 | [28212747](https://pubmed.ncbi.nlm.nih.gov/28212747/) | PARP-1 lets Sox2 reach loci it otherwise cannot, stabilising its binding at suboptimal nucleosomal sites. The effect does not need PARP-1's enzymatic activity, so Sox2's pioneer activity is partly conditional on another nucleosome-binding protein |
| 17 | Moosa MM et al., *Int J Mol Sci* 2018;19(12):3865 | [30518054](https://pubmed.ncbi.nlm.nih.gov/30518054/) | Single-molecule FRET on the Sox2 HMG box: Sox2 alone reshapes DNA through a sequence of bend states, and the state depends on how much Sox2 is present, so its regulatory output can vary with dosage and not only with which partner it recruits |

Put together with Watanabe and Justilien above, the mechanism reads as three steps.

**It binds the minor groove and bends the helix.** The HMG box (aa 40–110, IPR009071) is the DNA-contacting
part; SOX-family HMG boxes enter the minor groove and bend DNA by roughly 70°, which makes SOX2 an
architectural factor as much as a recruiter. Moosa 2018 adds that the bend is not a single fixed state and
that SOX2 dosage shifts it.

**It switches partner between tissues.** In stem cells the partner is OCT4, and the structure of that
complex shows the DNA sequence choosing the arrangement (Reményi 2003). In squamous carcinoma the partner
is p63: ChIP-seq in KYSE70, TT and HCC95 gave 2,426 high-confidence SOX2–p63 co-occupied regions, with the
p63 motif about 25 bp from the SOX2 motif, while OCT4 protein was undetectable and the OCT4 motif was not
enriched at SCC SOX2 sites (Watanabe 2014). The same protein therefore reads a different target set.

**It is switched on by a co-amplified kinase, and it drives a stem-like programme.** PKCι (PRKCI), itself
on 3q26, phosphorylates SOX2 at T118; the non-phosphorylatable T118A mutant cannot occupy the HHAT
promoter, cannot restore HHAT and GLI1 expression, and cannot restore clonal expansion or soft-agar growth
(Justilien 2014). T118 lies just past the HMG box, at the start of the SOX transcription-factor region
(aa 110–200, IPR022097). SOX2 and p63 jointly drive ETV4, which SOX2-amplified SCC cells need to survive
(Watanabe 2014).

A note on where this came from: the records and abstracts here were retrieved from PubMed, and Watanabe
2014 and Justilien 2014 were read in full through their PubMed Central copies.

## 2c. Searched for, and not found: the predicted regulators with SOX2

Each of the 10 PANDA-predicted regulators was searched in PubMed together with SOX2, as `<TF>[tiab] AND SOX2[tiab]`
(13 Dec 2026). No paper pairs SOX2 with ZNF22, ZNF613, ZKSCAN2, ZNF182, HMG20B (or its alias BRAF35), ZNF418 or
ARID5B, and ZNF879 appears in no PubMed record at all. The six papers that mention SOX2 with FOXD2 or IRF1 are
incidental: none shows either factor regulating SOX2, and none is about lung. Records retrieved from PubMed.

| Factor | Paper | PMID | Why it matched |
|---|---|---|---|
| FOXD2 | Zhang C et al., *FEBS J* 2025;292(4):851–63, [doi](https://doi.org/10.1111/febs.17369) | [39704783](https://pubmed.ncbi.nlm.nih.gov/39704783/) | mouse palate: Sox2 and Foxd2 both fall when Isl1 is deleted |
| FOXD2 | Jiang M et al., *Int J Oncol* 2019;54(3):1043–52, [doi](https://doi.org/10.3892/ijo.2019.4671) | [30628646](https://pubmed.ncbi.nlm.nih.gov/30628646/) | about the lncRNA FOXD2-AS1, not FOXD2; SOX2 as a breast-cancer stemness marker |
| FOXD2 | Wang Y et al., *J Cell Mol Med* 2022;26(9):2620–32, [doi](https://doi.org/10.1111/jcmm.17268) | [35419917](https://pubmed.ncbi.nlm.nih.gov/35419917/) | about FOXD2-AS1 in glioma stem cells; SOX2 as a marker |
| IRF1 | Juszczak GR, Stankiewicz AM, *Prog Neuropsychopharmacol Biol Psychiatry* 2018;82:136–68, [doi](https://doi.org/10.1016/j.pnpbp.2017.11.020) | [29180230](https://pubmed.ncbi.nlm.nih.gov/29180230/) | review listing both among glucocorticoid-regulated genes in brain |
| IRF1 | Chaudhary JK et al., *Mol Biol Rep* 2024;51(1):97, [doi](https://doi.org/10.1007/s11033-023-09025-9) | [38194130](https://pubmed.ncbi.nlm.nih.gov/38194130/) | mouse mesenchymal stem cells express both |
| IRF1 | Wang G et al., *J Biol Chem* 2019;294(50):18969–79, [doi](https://doi.org/10.1074/jbc.RA119.009783) | [31615841](https://pubmed.ncbi.nlm.nih.gov/31615841/) | the closest: cytoplasmic dsRNA induces OCT3/4 in human fibroblasts in an IRF1-dependent way; SOX2 rises too, but its IRF1 dependence is not shown |

## 3. How this bears on the project's own results

- Papers 1–4 say the LUSC side of our data is the expected one: SOX2 rises 38-fold in LUSC and 3.8-fold in LUAD
  against GTEx lung, and in the TCGA cohorts it is amplified in 39.8% of LUSC against 2.0% of LUAD.
- Paper 3 is why the ±2 Mb overview is in the figures at all: the driver event is regional, and our neighbourhood
  panel shows SOX2 with by far the largest rise of the 15 expressed genes in that window.
- Papers 7 and 8 name partners that our network results also touch: PRKCI and HHAT sit in the 3q26 window, and
  ETV4 is a member of the LUSC greenyellow module from the earlier differential-TF work. None of the three is a
  top-5% SOX2 target in our PANDA comparison, which is worth stating plainly rather than glossing over.
- Papers 5 and 6 disagree on prognosis between the subtypes. We ran no clinical analysis, so this deep dive takes
  no position; the Human Protein Atlas record calls SOX2 unprognostic in both TCGA LUAD and LUSC.
- Watanabe's observation that SOX2 ChIP enrichment at the *SOX2* locus itself falls after TP63 knockdown
  in KYSE70 is borne out at our locus: UniBind lists 39 distinct SOX2 ChIP-seq sites in the gene ±50 kb
  window, 23 of them from squamous lines including KYSE70 and TT, and TP63 itself binds the SOX2 promoter
  in keratinocytes. SOX2 occupies its own locus, so the amplified gene also sits inside the squamous
  regulatory circuit rather than only being carried by the amplicon.
- No paper supports any of the 10 PANDA-predicted regulators as a regulator of SOX2 (section 2c), and public
  binding data test only 3 of them, none in lung (`06_sox2_regulator_evidence.csv`). The regulator list is
  this project's network prediction, not a literature-backed one.
- Papers 12 and 13 concern the immune microenvironment. Our targets analysis puts SOX2's lost targets in the
  immune-themed modules (LUAD magenta 4.4-fold, LUSC yellow 1.9-fold, both FDR < 0.05), which is consistent with
  those papers in direction but is a correlation in bulk expression, not evidence of the mechanism they describe.
