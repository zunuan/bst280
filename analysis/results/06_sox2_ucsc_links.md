# Live UCSC Genome Browser views for the SOX2 deep dive (proposal IV.b)

Each link opens hg38 at one of the three agreed windows with this branch's four custom tracks loaded straight
from GitHub, so anyone with the link sees the same view without downloading anything. The tracks are:

| Track | What it shows |
|---|---|
| BST280 LUSC vs GTEx | every gene in the +-2 Mb window, coloured by its limma call (orange up, blue down, grey not DE, `n.t.` filtered out before testing); the item name carries the log2 fold change |
| BST280 LUAD vs GTEx | the same for LUAD |
| BST280 regulator motifs | the 785 JASPAR 2024 hits (p < 5e-5) of the five predicted regulators JASPAR covers, one colour per TF |
| BST280 windows | the promoter and +-50 kb windows, as reference boxes |

## The three views

**Overview, SOX2 gene +-2 Mb** (`chr3:179711925-183714436`) - the 3q26.33 neighbourhood; the two log2FC tracks show which genes move with SOX2

<https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr3%3A179711925-183714436&hgt.customText=https%3A%2F%2Fraw.githubusercontent.com%2FJeremiah-PG%2Fbst280-dd%2Fdeep-dive-sox2%2Fanalysis%2Fresults%2F06_sox2_ucsc_custom_tracks.txt>

**Locus, SOX2 gene +-50 kb** (`chr3:181661925-181764436`) - the enhancer window: cCREs, GeneHancer, conservation and our motif hits

<https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr3%3A181661925-181764436&hgt.customText=https%3A%2F%2Fraw.githubusercontent.com%2FJeremiah-PG%2Fbst280-dd%2Fdeep-dive-sox2%2Fanalysis%2Fresults%2F06_sox2_ucsc_custom_tracks.txt>

**Promoter, TSS -1 kb/+500 bp** (`chr3:181710925-181712425`) - the promoter itself, beside UCSC's own JASPAR 2024 track

<https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr3%3A181710925-181712425&hgt.customText=https%3A%2F%2Fraw.githubusercontent.com%2FJeremiah-PG%2Fbst280-dd%2Fdeep-dive-sox2%2Fanalysis%2Fresults%2F06_sox2_ucsc_custom_tracks.txt>

## Tracks worth turning on beside ours

In the browser's track controls, under Regulation: *ENCODE cCREs*, *GeneHancer Regulatory Elements (Double Elite)*,
*JASPAR Transcription Factor Binding Site Predictions* (the 2024 track, to compare with ours) and *Layered H3K27Ac*;
under Comparative Genomics, *Conservation* (100 vertebrates, phyloP and phastCons); under Repeats, *RepeatMasker*,
since a quarter of this window is repeat sequence and two of our five matrices hit mostly repeats.

## A note on loading

UCSC answers automated requests with a Cloudflare human check, so these links were not opened from this session;
they are built from the window coordinates and the file's raw URL, both verified (the file returns HTTP 200).
Opening one in a normal browser clears the check and loads the tracks.

The same views are drawn from the same data, without the browser, in `figures/06_sox2_locus_50kb.png` and
`figures/06_sox2_locus_promoter.png`.
