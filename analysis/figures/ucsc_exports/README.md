# Live UCSC Genome Browser exports (hg38)

Exported by hand from genome.ucsc.edu after uploading `analysis/results/06_sox2_ucsc_custom_tracks.txt`
under My Data > Custom Tracks. UCSC answers automated requests with a Cloudflare human check, so these
could not be captured from a script; the same underlying data is drawn in R in
`../06_sox2_locus_50kb.png` and `../06_sox2_locus_promoter.png`.

The custom tracks are this project's own (LUSC and LUAD log2FC from limma, JASPAR motif hits for the
predicted regulators) plus UniBind Robust ChIP-seq sites; the rest are UCSC's own tracks (GENCODE,
ENCODE cCREs, Layered H3K27Ac, Conservation, RepeatMasker).

| File | Window | State |
|---|---|---|
| `09_ucsc_overview_2Mb_no_custom_tracks.pdf` | gene +-2 Mb | superseded: custom tracks were hidden; too dense to read at slide size (674 GENCODE items filtered) |
| `09_ucsc_promoter_no_custom_tracks.pdf` | promoter, -1 kb/+500 bp | superseded: custom tracks hidden. Still shows the sharp phyloP rise at the TSS and H3K27Ac in H1 embryonic stem cells |
| `09_ucsc_gene_50kb_no_LUSC_track.pdf` | gene +-50 kb | superseded: custom tracks visible but the LUSC log2FC track was hidden, so only `SOX2_+1.93` (LUAD) is labelled |
| `09_ucsc_gene_50kb_draft1.jpg` | gene +-50 kb | all 7 custom tracks visible, `SOX2_+5.26` present. Every track is in `full`, so each of the 111 motif hits and 39 UniBind sites carries its own label: unreadable at slide size |

## Final export and its annotated sections (14 Dec 2026)

`10_ucsc_gene_50kb_final.pdf` is the finished view: all 7 custom tracks visible, `SOX2_+5.26` present,
UNVALIDATED motifs and RepeatMasker left on but the view readable. From it,
`scripts/08_ucsc_sections.py` cuts six annotated section images, `10_ucsc_section_A..F_*.png`:

| Section | Tracks it covers | What it shows |
|---|---|---|
| A Your expression data | BST280 LUSC and LUAD log2FC | SOX2 the only coloured gene: +5.26 LUSC, +1.93 LUAD; neighbours n.t. |
| B Predicted-regulator motifs | motifs CORE, motifs UNVALIDATED | 111 CORE hits (IRF1 46, FOXD2 44, ZNF418 21); 674 UNVALIDATED (ZNF182 518, ZNF879 156); only 2 promoter hits, both UNVALIDATED |
| C Real ChIP-seq binding | UniBind SOX2, UniBind partners | SOX2's 39 self-binding sites, 13 within 5 kb of the TSS; partners ELF3 13, GRHL2 7, KLF5 6, TP63 6 |
| D Windows and genes | BST280 windows, GENCODE V50 | the promoter and +-50 kb boxes; SOX2 inside a SOX2-OT intron |
| E Regulatory elements | ENCODE4 and ENCODE3 cCREs, Layered H3K27Ac | 99 cCREs (63 enhD, 30 enhP, 5 prom, 1 CTCF); prom elements at -12.7, -12.3, -10.7 kb, -267 bp, +3.2 kb |
| F Conservation and repeats | Conservation, Multiz, RepeatMasker | repeats cover 26.5% of the window, which is why B's UNVALIDATED hits are discounted |

Section boundaries are UCSC's own track-title positions read from the PDF's text layer, and the genomic
axis is fitted on the PDF's tick labels then anchored to the drawn promoter box, so the SOX2 TSS marker
lands within a pixel of where UCSC drew it. The browser image itself is never redrawn or recoloured;
every annotation sits in the left margin. All counts come from the committed result files.

## Export settings (15 Dec 2026)

`../../results/06_sox2_ucsc_custom_tracks.txt` now carries the display settings itself, so a fresh
upload comes out slide-ready with no clicking in the track list. Its header is:

    browser position chr3:181661925-181764436
    browser hide all
    browser pack knownGene                 GENCODE V50
    browser dense encodeCcreCombined       ENCODE3 cCREs (the registry the 99-cCRE count came from)
    browser full wgEncodeRegMarkH3k27ac    Layered H3K27Ac
    browser dense phyloP100way             conservation, phyloP only

`hide all` is what removes the clutter of the earlier exports: it switches off the ENCODE4 registry
`cCREregistry` (so only one cCRE row is drawn), `multiz100way` (the per-species alignment rows inside
the Conservation composite), `phastCons100way` and `rmsk`. Every id was checked against UCSC's own
hg38 track list, because UCSC ignores an unrecognised id in a `browser` line without an error.

Custom-track visibility: `BST280 motifs CORE`, `BST280 UniBind SOX2` and `BST280 UniBind partners`
dropped from `pack` to `dense`. In `pack` each of the 111 motif hits, 39 SOX2 sites and 62 partner
sites draws its own label, which is what made `09_ucsc_gene_50kb_draft1.jpg` unreadable; `dense` draws
one row of coloured ticks per track and keeps the item colours, so the legend still carries the
meaning. `BST280 LUSC vs GTEx`, `BST280 LUAD vs GTEx` and `BST280 windows` stay `pack`, because the
`SOX2_+5.26` label and the window labels are the point of those three.

Four settings cannot be set from the file and have to be changed once in the browser, under the
`View > Configuration` page (they then stick for the session):

| Setting | Set to | Why |
|---|---|---|
| Text size | 14 (from the default 8) | the single biggest gain in legibility at slide size |
| Light blue vertical guidelines | off | they print as stripes across every track |
| Next/previous item navigation arrows | off | the arrows crowd the GENCODE row |
| Browser image width | 1600-1800 px | more room per track before labels collide |

Two windows are worth exporting with these settings, by typing the position into the search box:

- `chr3:181661925-181764436` — gene +-50 kb, the main view
- `chr3:181710925-181712425` — promoter, -1 kb/+500 bp. At 1.5 kb the tracks are sparse, so this one
  can be read with the motif and UniBind tracks put back to `pack` for their labels.

One substitution to consider for the squamous argument: the Layered H3K27Ac track draws seven ENCODE
cell lines at once, and the signal called out in section E is H1 embryonic stem cells, which is not
the lineage this project is about. Clicking the track opens its cell-line checkboxes; NHEK (normal
human epidermal keratinocyte, a squamous lineage) and NHLF (normal human lung fibroblast) are the two
that bear on the argument. This has not been exported or counted yet, so the current section E text
still describes the H1 signal.

## 12_ucsc_gene_50kb_dense_tracks.pdf (15 Dec 2026) — what the dense setting bought, and what still failed

Exported after re-uploading the track file with the `browser` block and the three `dense` tracks.
Measured against `10_ucsc_gene_50kb_final.pdf`:

| | 10_final | 12_dense |
|---|---|---|
| page height | 836 pt | 461 pt |
| characters of text on the page | 7,419 | 2,441 |
| per-hit `IRF1_*` motif labels | 46 | 0 |
| `BST280 motifs UNVALIDATED` | shown | hidden |
| `SOX2_+5.26` present | yes | yes |
| most common glyph height | 3.6 pt | 3.4 pt |

The custom-track half worked: 45% shorter page, a third of the text, and no per-feature label soup.

Two things did not. **`browser hide all` was ignored** on re-upload into an existing session: every hg38
default track came back, and six that were not in `10_final` appeared for the first time (RefSeq Curated,
MANE, OMIM Alleles, OMIM Genes, Common dbSNP(155), GTEx Gene V8, plus the organ/tissue-averaged H3K27ac).
So the native-track clutter is worse in `12_dense` than in `10_final`, even though the custom tracks are
better. Each unwanted track is now also named in its own `browser hide <id>` line, which is the ordinary
documented use and more likely to stick than the global form; the olive "H3K27ac (Layered)" organ/tissue
average has no id confirmed against UCSC's track list and has to be hidden from the UI.

**The `View > Configuration` settings were not applied.** Glyph height went 3.6 pt to 3.4 pt, so text size
is still at the default 8, not 14; and the light blue vertical guidelines are still drawn across every
track. Those two are the remaining legibility gap and cannot be set from the file.

## Corrected scatter (15 Dec 2026)

`../04b_scatter_LUAD_vs_LUSC_change_teamnames.png` redraws `04b_scatter_LUAD_vs_LUSC_change.png` from
`results/04b_tf_module_targeting.csv`. Only the panel headers changed: WGCNA colour names became the
team's module numbers, mapped by gene count and confirmed against slides 9-11.

| WGCNA | team | genes | r |
|---|---|---|---|
| LUSC:red | LUSC-6 Keratinization / squamous differentiation | 275 | -0.25 |
| LUSC:magenta | LUSC-9 SOX2 / xenobiotic metabolism | 218 | 0.37 |
| LUSC:purple | LUSC-10 Chr3q genes (likely copy gain) | 197 | 0.91 |
| LUSC:pink | LUSC-8 Alveolar lineage / surfactant (NKX2-1) | 243 | 0.80 |
| LUAD:green | LUAD-5 Normal-lung genes (ADH1B, TCF21) | 445 | 0.97 |
| LUAD:brown | LUAD-3 Rho GTPase / phosphoinositide signalling | 659 | 0.94 |

All six r values recomputed here match the original figure exactly, so the redraw reproduces the
analysis and changes only the labels. Gene counts are the DE universe scored by PANDA, which is why
LUSC-9 reads 218 here and 220 on slide 10.

`../04b_scatter_LUSC9_slide.png` is the LUSC-9 panel alone at 13.33 x 7.5 in with 18 pt text, for the
talk; it is also `slides/slide13_why_sox2.png`. The six-panel version is a backup figure: at slide
size its labels fall to about 7 pt, which is print size, not projection size.
