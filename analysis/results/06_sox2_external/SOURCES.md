# Public data used by the SOX2 deep dive (section IV of the proposal)

Every file in this folder was fetched on 2026-12-13 by the Claude Science plugin's service calls
(JASPAR, UCSC Genome Browser, Ensembl, Human Protein Atlas, InterPro, cBioPortal, GTEx Portal, Europe PMC).
`analysis/scripts/06_sox2_deep_dive.R` reads them; it fetches nothing itself, so the script re-runs offline.
Coordinates are GRCh38 / hg38. UCSC tables keep UCSC's 0-based, half-open `chromStart`; Ensembl files are 1-based.

| File | Source | What it holds |
|---|---|---|
| `ensembl_SOX2_record.json` | Ensembl REST (GRCh38) | SOX2 gene record: ENSG00000181449, chr3:181,711,925-181,714,436, + strand, 1 transcript ENST00000325404.3 |
| `SOX2_gene+-50kb_GRCh38.fa` | Ensembl REST | 102,512 bp of chr3 (the gene ±50 kb), the sequence the motif scan runs on |
| `windows_hg38.csv` | computed from the record | the three windows: promoter (TSS −1 kb/+500 bp), gene ±50 kb, gene ±2 Mb, in 1-based and UCSC coordinates |
| `ensembl_genes_gene+-2Mb.csv` | Ensembl REST | 109 genes overlapping the ±2 Mb overview window, with biotype and coordinates |
| `ensembl_regulatory_build_gene+-50kb.csv` | Ensembl Regulatory Build | 33 features in the ±50 kb window: 18 enhancers, 10 CTCF binding sites, 5 promoters |
| `ucsc_encodeCcreCombined_gene+-50kb.csv` | UCSC `encodeCcreCombined` | 99 ENCODE cCREs (63 distal and 30 proximal enhancer-like, 5 promoter-like, 1 CTCF-only) |
| `ucsc_geneHancerRegElementsDoubleElite_gene+-50kb.csv` | UCSC GeneHancer (double elite) | 3 regulatory elements in the ±50 kb window |
| `ucsc_geneHancerInteractionsDoubleElite_gene+-2Mb.csv` | UCSC GeneHancer (double elite) | 87 element-gene interactions in ±2 Mb; 3 name SOX2 as the target gene |
| `ucsc_phastConsElements100way_gene+-50kb.csv` | UCSC phastCons (100 vertebrates) | 901 conserved elements |
| `ucsc_phyloP100way_promoter.csv` | UCSC phyloP (100 vertebrates) | per-base conservation over the promoter window (1,501 bases, mean 1.28) |
| `ucsc_cpgIslandExt_gene+-50kb.csv` | UCSC CpG islands | 4 islands; one covers the SOX2 TSS |
| `ucsc_knownGene_gene+-50kb.csv` | UCSC knownGene | 124 transcript models in the ±50 kb window |
| `ucsc_rmsk_gene+-50kb.csv` | UCSC RepeatMasker | 148 repeats covering 26.6% of the window (54 SINE, 41 simple, 29 LINE, 11 DNA, 10 low-complexity, 3 LTR) |
| `ucsc_encRegTfbsClustered_gene+-50kb.csv` | UCSC ENCODE TF ChIP-seq clusters | 356 clusters of 105 factors; 43 clusters of 34 factors over the promoter. SOX2 itself is not among them |
| `ucsc_jaspar2024_promoter.csv` | UCSC `jaspar2024` track | 6,674 predicted sites in the promoter window, for the comparison with this scan |
| `jaspar_matrices_for_regulators.csv` | JASPAR (release 11, 2026 API) | which of the 10 predicted regulators has a matrix: 3 CORE (IRF1 MA0050.4, FOXD2 MA0847.4, ZNF418 MA1980.1) and 2 UNVALIDATED (ZNF879 UN1262.1, ZNF182 UN0597.1); the other 5 have none |
| `jaspar_pfms_for_regulators.csv` | JASPAR | the position frequency matrices behind those 5, as the counts the scan uses |
| `hpa_SOX2_full_record.json` | Human Protein Atlas (release 25 or later) | SOX2's Atlas record: nucleoplasm (reliability Enhanced), cancer-enhanced with LUSC among its two highest cancers, unprognostic in both TCGA LUAD and LUSC |
| `interpro_SOX2_P48431_domains.csv` | InterPro (+ Pfam, CDD) | domains on UniProt P48431 (317 aa): HMG box 40–110 (IPR009071, PF00505) and SOX TF region 110–200 (IPR022097, PF12336) |
| `cbioportal_SOX2_summary.csv` | cBioPortal | per-study counts for TCGA PanCancer Atlas LUSC and LUAD (Cell 2018) |
| `cbioportal_SOX2_cna_mrna_per_sample.csv` | cBioPortal | per-tumour GISTIC copy-number call and RNA-seq V2 RSEM for SOX2 |
| `cbioportal_SOX2_mutations.csv` | cBioPortal | the 4 SOX2 missense mutations across both cohorts (M45L, R53S, K124R in LUSC; G144R in LUAD) |
| `gtex_v8_SOX2_tissue_summary.csv`, `gtex_v8_SOX2_per_sample_tpm.csv.gz` | GTEx Portal, release v8 | SOX2 TPM in each of 54 normal tissues, 17,382 samples |

## Binding evidence for the 10 predicted regulators (13 Dec 2026)

Gathered to test whether any PANDA-predicted regulator binds the SOX2 locus. The combined verdict is in
`../06_sox2_regulator_evidence.csv`; the peak check reruns offline with `scripts/06c_regulator_chip_at_sox2.py`.

| File | Source | What it holds |
|---|---|---|
| `unibind_robust_gene+-50kb.csv`, `unibind_SOX2_selfbinding_sites.csv` | UniBind Robust collection, via its UCSC track hub | every ChIP-seq-derived TF binding site in the gene ±50 kb window (4,360 from 170 factors), and SOX2's own 39. UniBind lists ChIP-seq only for factors with a JASPAR matrix: of the 10 regulators only IRF1 has datasets (9 human: K562, monocyte-derived macrophages, HAEC, CD14+ monocytes) |
| `geo_chip_samples_per_regulator.csv` | NCBI GEO, E-utilities search of sample titles (`"<TF>"[Title] AND (chip OR chip-exo OR cut&run)[Title] AND gsm[ETYP] AND "Homo sapiens"[Organism]`) | ChIP-seq or CUT&RUN samples per regulator: IRF1 27, ZNF22 7, ZNF418 1, all others 0. FOXD2's 7 title hits are H3K4me1 ChIP in FOXD2-perturbed HCT116 cells, not FOXD2 binding. A title search can miss samples named otherwise, and ENCODE's own portal was not searched |
| `geo_peaks_at_sox2.csv` | NCBI GEO supplementary peak files: GSE76494 (GFP-tagged ChIP-seq in HEK293, MACS v1.4, **hg19**; Schmitges et al. 2016, PMID 27852650) and GSE249245 (V5-tagged CUT&RUN in HEK293T, MACS2 narrowPeak, **hg38**; PMID 39303722) | per sample: peaks genome-wide, in the SOX2 gene ±50 kb window and in the promoter, the count expected by chance, and the nearest peak. Builds are those each series' data-processing lines state; the SOX2 TSS in each build is RefSeq NM_003106 from UCSC `refGene` (hg19 181,429,713; hg38 181,711,925) |

The UCSC `jaspar2026` track (UCSC's current default JASPAR subtrack) was also queried over the window: it holds sites
for IRF1, FOXD2 and ZNF418 only, the same 3 as JASPAR 2024 CORE, so JASPAR 2026 adds no matrix for the other 7.
PubMed was searched as `<TF>[tiab] AND SOX2[tiab]` for each regulator (counts in the evidence table).
NCBI's data come with its [disclaimer and copyright notice](https://www.ncbi.nlm.nih.gov/home/about/policies/).

## SOX2 amplification across cancer types (14 Dec 2026)

`cbioportal_SOX2_amplification_by_cancer_type.csv` — SOX2 GISTIC calls for all 25 TCGA PanCancer Atlas
(2018) studies that carry a copy-number profile, as share of profiled samples. LUSC reproduces the
39.8% of `cbioportal_SOX2_summary.csv`, which is the check the script asserts before writing.
Counts come from cBioPortal's `alteration_counts` (keys `amplification`, `gain`, `diploid`,
`shallow_deletion`, `deep_deletion`); `pct_gain_or_amp` adds gain to amplification.
Background for the talk only: no number here enters the deep-dive results.

## Attribution and terms

- JASPAR is CC BY 4.0 and asks for attribution; matrices are cited by their versioned IDs above.
- UCSC Genome Browser tracks carry the terms of the source each track's long label names (ENCODE, GeneHancer, RepeatMasker, phastCons/phyloP).
  GeneHancer is licensed for academic use through the UCSC browser.
- The Human Protein Atlas licenses the copyrightable parts of its database under CC BY 4.0; third-party data within it may add terms.
- InterPro and Pfam data are CC0; the CDD entry keeps NCBI's terms.
- cBioPortal data are ODbL-1.0, except where a study's own metadata adds terms. Both studies are TCGA, Cell 2018.
- GTEx's licence, on its portal, prescribes an attribution statement wherever GTEx results are shown; take the current wording from the portal.
- Europe PMC abstracts (used only to verify the papers in `06_sox2_literature.md`) keep their publishers' copyright.
- UniBind data are free to use with citation of the UniBind papers; GEO data keep the terms of NCBI's notice above and of each submitter.

## Not fetched

The NCBI Gene record (Gene ID 6657) was read in the browser rather than saved here; `06_sox2_literature.md` records its contents.
No clinical variable (stage, sex, age, survival) was used anywhere in this deep dive.

## cnv_driver_genes_pancancer.csv

Amplification and deep-deletion counts for 78 canonical CNV driver genes in two pan-cancer cBioPortal
cohorts, fetched 2026-12-14 with `cbioportal_cna_in_gene(gene, study, event_type="HOMDEL_AND_AMP")`.

- `msk_impact_2017` — MSK-IMPACT Clinical Sequencing Cohort, 10,945 samples with CNA. Targeted panel, so a
  gene the panel does not cover returns 0. Twelve genes come back as a flat 0 here while PCAWG shows 1-9%
  (ZNF217, SKP2, KAT6A, GATA6, KLF5, MTAP, FHIT, CSMD1, WWOX, MACROD2, LRP1B, RBFOX1): read those as
  not covered, not as unaltered.
- `pancan_pcawg_2020` — ICGC/TCGA Pan-cancer Analysis of Whole Genomes, 2,703 samples with CNA. Whole
  genomes, so every gene is covered; this is the column to rank on.

The two cohorts disagree on absolute level by roughly three- to eightfold (PCAWG higher) because the
calling thresholds and the cohort composition differ: MSK-IMPACT is advanced and metastatic clinical
disease on a panel, PCAWG is primary tumours on whole genomes. The *ranking* agrees for genes both
cover; the percentages are not interchangeable and should not be mixed in one statement.

Gene list drawn from the pan-cancer SCNA literature (Beroukhim 2010 doi:10.1038/nature08822;
Zack 2013 doi:10.1038/ng.2760; Taylor 2018 doi:10.1016/j.ccell.2018.03.007) and the COSMIC Cancer Gene
Census (Sondka 2018 doi:10.1038/s41568-018-0060-1). Frequencies are computed here, not taken from those
papers. Frequency alone does not establish driver status: the fragile-site genes (FHIT, CSMD1, WWOX,
MACROD2, LRP1B, RBFOX1, PTPRD) rank high on deletion because they are large and sit on unstable regions,
and several high-ranking amplifications (MCL1 and MDM4 on 1q, ZNF217 on 20q13, SKP2 near TERT on 5p) are
at least partly broad-gain passengers. GISTIC-style focality testing (Mermel 2011
doi:10.1186/gb-2011-12-4-r41) is what separates the two.

SOX2 sits 12th of the 40 amplified candidates pan-cancer (7.33%, 198 of 2,703 in PCAWG), against 39.8%
in LUSC alone — the lineage-restricted pattern the deep dive rests on.
