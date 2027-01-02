---
title: Tracks
layout: default
parent: User guide
nav_order: 3
description: Feature tracks in GW
---

# Tracks
{: .no_toc }

Tracks show annotations below the alignments: VCF, BCF, BED, GFF3, GTF, bigBed, bigWig, bedGraph,
SEG, BEDPE and GW_TRACK files.

![Alignments with a feature track and ideogram]({{ site.baseurl }}/assets/images/v2/tracks.png)

## Opening tracks

Drag-and-drop a file onto the window, or use **Main menu → Open file**. For the common annotation
tracks of hg38, hg19 and T2T (genes, ClinVar, dbSNP, repeats, conservation and more), tick them in
**Main menu → Tracks** — see [Browsing tracks]({{ site.baseurl }}/guide/remote.html#browsing-tracks).

For a VCF/BCF, GW asks whether to load it as an annotation track, as
[tiled images]({{ site.baseurl }}/guide/labelling.html#reviewing-variants) for reviewing variants, or
both.

Files may be plain or compressed (`.gz`, `.bgz`). A compressed BED file with a tabix index is read a
region at a time; without one it is read whole, and for a large file GW offers to build the index. narrowPeak and broadPeak files open as BED. A file that
names chromosomes `1` where the genome has `chr1`, or the other way round, still lines up.

BED features with an `itemRgb` colour are drawn in it.

Type the name of a feature to go to it. In a bigBed this works if the file has a name index, as many from
UCSC do (made with `bedToBigBed -extraIndex=name`): give the whole name.

## Working with tracks

- **Click** a feature for a popup with its fields. VCF/BCF, GFF/GTF and bigBed records are shown
  as a table; a VCF record lists INFO fields and per-sample FORMAT values
- **Drag** the line above the tracks to resize the track area
- **Click** a track's name label to rename it. Point at the label, or the small `›` beside it, for buttons to close (`x`) or hide
  (eye) the track; show it again from **Hide** in the display options, or with `unhide`
- Tick **Expand tracks** in the display options to draw overlapping features on separate rows

**Main menu → Tracks** lists every track: set its height, move it up or down, hide it or close it.

![The track manager]({{ site.baseurl }}/assets/images/v2/track_manager.png)

Tracks to load at every startup are set in **Settings → Tracks**.

## Amino acids on genes

![Codons and amino acids on a coding exon of OR4F5]({{ site.baseurl }}/assets/images/v2/amino_acids.png)

Zoom in to see the coding exons of a gene as codons, with the one-letter code of each amino acid. They are read
along the transcript, so codons split by an intron and genes on the minus strand come out right. Alternate codons are shaded, start and
stop codons take the translation track's colours. The coding part comes from `CDS` rows in GFF3/GTF (using their phase, and adding a GTF
`stop_codon` row), or from `thickStart`–`thickEnd` in BED12, bigBed and UCSC gene tables such as
MANE Select. The genetic code is the one set for the translation track (`translate`). A codon whose
bases are far away across a long intron is left blank.

## Signal, copy-number and link tracks

- **bedGraph** (`.bedgraph`, `.bdg`) is drawn as a signal, like bigWig. Large files can be
  bgzipped and tabix-indexed (`tabix -p bed x.bedgraph.gz`) so only the region on screen is read
- **SEG** (`.seg`, as written by CNVkit, GISTIC and IGV) draws one row per sample, red for gains and
  blue for losses; the fourth column onwards is read as start, end, number of markers and value
- **BEDPE** (`.bedpe`) draws each pair of regions as an arc. When both ends are in different
  region views side by side, the arc spans the views; when one end is off screen, a stub is drawn
  with the partner's position

## Splice junctions

`introns` adds a junction track for a BAM, drawn as bars. `introns sashimi` draws the same
junctions as arcs with read counts (forward strand above, reverse below); `introns bars` switches
back.

## Scrolling tracks

With **Expand tracks** on, overlapping features stack in rows. By default a track fits all of its
rows into its height, so with many rows they get thin and lose their labels. Click **Fit** on the
track's row in **Main menu → Tracks**, or the matching button beside the track's label on screen
(with the close and hide buttons), to switch it to **Scroll**: rows keep a readable height with
labels, and when there are more than fit, the track gets a scroll bar on the right. Drag the bar,
click above or below it to page, or use the mouse wheel over the track (ctrl + wheel still zooms).
The same switch is the `track-scroll` command:

    track-scroll 0 scroll
    track-scroll genes fit

## Signal scales

A bigWig or bedGraph track shows the top of its scale as a number (and the bottom, when that is not
0). Each region follows its own values unless you choose another scale: click the number, or
**Scale** on the track's row in **Main menu → Tracks**.

| Scale | |
|-------|---|
| Automatic | Each region follows the values in it |
| Same in every region | One scale for this track, from the values in view |
| Shared between tracks | One scale for all the tracks with this choice, in every region |
| Fixed | From the bottom to the top you type. Values that run off it are capped with a line |

**Use for every signal track** gives the same choice to all of them. In a grid of variant images, each
image has its own shared scale; use a fixed one to compare images. The same is the `track-scale`
command:

    track-scale 0 10          # 0 to 10
    track-scale 0 -5 5
    track-scale all shared
    track-scale 0 auto

## Feature labels

By default a feature is labelled with its ID (VCF/BCF), gene name (GFF3/GTF) or name column
(bigBed). To show other fields, open **Main menu → Tracks** and click **Labels** on the track's
row, then tick the fields to show. The label lists them in the order they were ticked; **Default**
clears the choice.

| Track | Fields offered |
|-------|----------------|
| VCF/BCF | `ID`, `TYPE`, `REF`, `ALT`, `QUAL`, `FILTER`, and every `INFO` and `FORMAT` field declared in the header. `FORMAT` values are taken from the first sample |
| GFF3/GTF | The attributes of the features in view. Any other attribute name can be typed in |
| bigBed | The columns named in the file's schema |

With one field the label is the value alone; with several, each value is shown as `KEY=value`.
Fields missing from a record are left out.

The `track-labels` command does the same, taking a track index or name and a comma-separated list:

```shell
track-labels 0 INFO:SVTYPE,INFO:SVLEN,FORMAT:SU
track-labels genes gene_name,gene_biotype
track-labels 0 auto        # back to the default label
track-labels 0             # list the fields the track offers
```

To set the fields for every track of a format, use `--track-labels` at launch, or the
`track_label_parser_rules` option in **Settings**. Formats are separated by `;`:

```shell
gw hg38 -b your.bam --track svs.vcf.gz --track genes.gtf.gz \
   --track-labels "VCF:INFO:SVTYPE,INFO:SVLEN;GTF:gene_name,gene_biotype"
```

## Genotypes

A VCF/BCF track with samples draws a genotype row per sample beneath its features. Each bar is one
haplotype: a heterozygous variant has one bar, a homozygous variant a second bar stacked on top.
Click a bar to highlight its variant.

## From the command line

```shell
gw hg19 -r chr1 -b HG002.bwa.bam --track test.gff3.gz
```

The `load track`, `hide`, `track-height` and `expand-tracks` commands do the same from the command bar.

## Ideograms

Many reference genomes come with a preset ideogram for matching genome-tags (e.g. `hg19`, `hg38`,
`t2t`). Click the chromosome name beside the ideogram to jump to another chromosome. To manage
ideograms manually, use the command bar:

```shell
load ideogram hg19
remove ideogram
```

Set a custom ideogram for a genome-tag in the `[tracks]` section of `.gw.ini`:

```ini
[tracks]
hg38_ideogram=path_to_ideogram.bed
```

Any BED file works as an ideogram; multiple ideograms stack. Colour records with `#gw` header
lines (ARGB):

```
#gw LTR5 255,255,0,0
chr1    10000   20000
```
