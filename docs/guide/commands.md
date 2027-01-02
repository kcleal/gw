---
title: Commands
layout: default
parent: User guide
nav_order: 11
description: GW version 2 command reference
---

# Commands
{: .no_toc }

Commands are an optional, faster route to actions that are also in the menus and the
[Tools panel]({{ site.baseurl }}/guide/interface.html#tools-panel).

Open the command bar with `/` (or click it at the bottom of the window). A list of every command
appears, with what each does, and narrows as you type. `↑` / `↓` cycles through command history.
Unrecognised text is echoed to the terminal — useful for notes.

- `help` lists every command and hot key
- `help COMMAND` or `man COMMAND` gives the details, with examples
- `help key` explains the colours and symbols

In the GW window these open the Help window. The text is also printed to the terminal. There, click
the name of a command, one of its options or an example to put it in the command bar, ready to
change or run.

Commands ignore case, and a mistyped one is met with the closest match. Commands that switch something
take `on` or `off`, and are toggled without: `mismatches`, `mismatches off`.

Where a command takes a position or region, `k` and `mb` stand for thousands and millions
(`chr1:1.5mb-1.6mb`), and a position without a chromosome (`15,000` or `15000-15200`) is on the
chromosome of the active region. Where a command takes a file or track, give its index (`bam0`,
`track0`), its name, or part of its name if nothing else has it.

Commands can also be applied at launch: `gw hg38 -b a.bam -r chr1 -c 'sort strand'`.

---

- ## [locus / feature]

Navigate to a genomic locus, or feature of interest.
You can use chromosome names or chromosome coordinates to change the current view point to a new location.

```shell
chr1:1-20000
chr1
chr1:10000
chr1:1.5mb-1.6mb
15,000             # on the present chromosome, at the present zoom
15000-15200
```

Additionally, if you have tracks loaded, such as a bed file of genes, you can type the name of a gene
or feature into the command box to navigate to that feature. Names are read from every loaded
BED, GFF3 and GTF track, indexed ones included (gene names, gene and transcript ids), and the
command bar suggests matching names once two letters are typed. Case is ignored.

In hg38, hg19 and T2T-CHM13 (hs1), genes are found by name with no track open: GW has a built-in table of
protein-coding genes, miRNAs and other non-coding genes with an approved symbol. It is used when no open
track has the name. GW recognises the genome by its chromosome lengths; in any other, open a gene track.
A gene that is in more than one place, such as those shared by chrX and chrY, opens at one of them (chrX
here), and the others are printed. `gw hg38 -r TP53` works too.

```shell
TP53
```

The built-in genes are from GENCODE v47 (hg38), and NCBI RefSeq release 2024_08 (T2T-CHM13) and 2021-05-17
from UCSC (hg19).
<br>

- ## add

This will add a new region view to the right-hand-side of your screen.

Without a region, the active region is opened a second time.

```shell
add chr1:1-20000
add 30000-31000
add
```
<br>

- ## alignments

Toggle alignments. Alignment drawing is turned on or off (`alignments on`, `alignments off`).
<br>

- ## back, forward

Go back or forward through the places you have visited, as in a web browser. Panning and zooming
are part of the visit to a place, so `back` returns to where you left the view.
`ALT` + `LEFT` / `RIGHT` do the same.
<br>

- ## bam-fit

Choose how an alignment pane shows more reads than fit its height. `scroll` (the default) keeps
rows at a readable height and you scroll to deeper reads. `fit` autoscales the pane: rows shrink
so the whole pileup is shown, down to one device pixel per row (two rows per point on a HiDPI
screen). Deeper reads still scroll, and a shallow pileup keeps the normal row height. Fit is not
used for very large regions (`low_memory`) or with `tlen-y`. The third button beside an
alignment file's label switches it too.

```shell
bam-fit               # list files and their mode
bam-fit 0             # switch bam0 between fit and scroll
bam-fit 1 fit
bam-fit all scroll
```
<br>

- ## bam-height

Set the height of each alignment pane, as a share of the space for alignments. A taller pane
shows more rows of reads; the row height, read height and coverage height stay the same in every
pane. With no argument, the current shares are listed. You can also drag the line between two
panes, and double-click it to make them equal.

```shell
bam-height            # list the panes and their shares
bam-height 1 0.6      # pane 1 takes 60%, the others share the rest
bam-height 2,1        # pane 0 is twice as tall as pane 1
bam-height equal
```
<br>

- ## build-index

Make the index of a file that has none, then open it. Works for sorted BAM, CRAM and BCF, and for VCF,
GFF, GTF and BED compressed with bgzip. An index that is already there is not replaced. GW also offers
this when you open such a file, and `--build-index` does it from the command line.

    build-index reads.bam
<br>

- ## centre-line, center-line

Draw a line down the middle of each region. When zoomed in far enough to see bases, two lines
frame the centre base instead. The command applies to this session only; the tick box in the
display menu (the second button at the top left) also saves it as your default.

```shell
centre-line           # switch it on or off
centre-line on
centre-line off
```
<br>

- ## circos

Open or close the [Circos plot]({{ site.baseurl }}/guide/circos.html)
of the current variant file, and set its options. Opening it also opens the Variants panel,
which it docks below. Each option opens the plot too.

```shell
circos                    # open or close it
circos on
circos off
circos chroms chr1,chr2   # the chromosomes to draw ("1" and "chr1" are the same)
circos chroms main        # or all, autosomes, variants (those with variants), default
circos clusters 500kb     # only regions with variants; a bare number is kb, e.g. 'circos clusters 500'
circos clusters on        # or off; on keeps the last size
circos coverage on        # or off: the ring of read depth from the alignment files
```

The chromosome choice is kept for variant files opened later, so it works in a start-up
command: `gw hg38 -v svs.vcf -c "circos chroms chr1,chr2" -c "circos clusters 2mb"`.
<br>

- ## clear-markers

Remove all user-added markers from the plot.
<br>

- ## colour

Set the colour of one of the plot elements, selected by name (see below). The colour is a common
name, `#RRGGBB`, `#RRGGBBAA`, or red, green and blue in the range [0, 255]. Four numbers have alpha
first; without it, the opacity stays as it is. Each of these sets the face-colour of normal reads to red:

    colour fcNormal red
    colour fcNormal #ff0000
    colour fcNormal 255 0 0
    colour fcNormal 255 255 0 0

```
bgPaint        - background paint
bgMenu         - background of menu
fcNormal       - face-colour normal reads
fcDel          - face-colour deletion pattern reads
fcDup          - face-colour duplication pattern reads
fcInvF         - face-colour inversion-forward pattern reads (++ pairs)
fcInvR         - face-colour inversion-reverse pattern reads (-- pairs)
fcTra          - face-colour translocation pattern reads
fcIns          - face-colour insertion blocks
fcSoftClip     - face-colour soft-clips when zoomed-out
fcA            - face-colour A mismatch
fcT            - face-colour T mismatch
fcC            - face-colour C mismatch
fcG            - face-colour G mismatch
fcN            - face-colour N mismatch
fcCoverage     - face-colour coverage track
fcTrack        - face-colour tracks
fcBigWig       - face-colour bigWig files
fcNormal0      - face-colour normal reads with mapq=0
fcDel0         - face-colour deletion pattern reads with mapq=0
fcDup0         - face-colour duplication pattern reads with mapq=0
fcInvF0        - face-colour inversion-forward pattern reads (++ pairs) with mapq=0
fcInvR0        - face-colour inversion-reverse pattern reads (-- pairs) with mapq=0
fcTra0         - face-colour translocation pattern reads with mapq=0
fcSoftClip0    - face-colour soft-clips when zoomed-out with mapq=0
fcMarkers      - face-colour of markers
fc5mc          - face-colour of 5-Methylcytosine
fc5hmc         - face-colour of 5-Hydroxymethylcytosine
fcOther        - face-colour of other base modifications
fcUnmod        - face-colour of bases called as unmodified
ecMateUnmapped - edge-colour mate unmapped reads
ecSplit        - edge-colour split reads
ecSelected     - edge-colour selected reads
lcJoins        - line-colour of joins
lcCoverage     - line-colour of coverage profile
lcLightJoins   - line-colour of lighter joins
lcLabel        - line-colour of labels
lcBright       - line-colour of bright edges
tcDel          - text-colour of deletions
tcIns          - text-colour of insertions
tcLabels       - text-colour of labels
tcBackground   - text-colour of background
```
<br>

- ## colour-by, color-by

Colour reads by the value of a tag. Each value gets its own colour, so `colour-by HP` shows the
haplotypes and `colour-by RG` the read groups. Tags are case-sensitive, but `hp` is taken for `HP`
if that is what the reads have. Reads without the tag keep their usual colour.

    colour-by HP
    colour-by off

<br>

- ## count

Counts the visible reads in each view.
A summary output will be displayed for each view on the screen.
Optionally a filter expression may be added to the command. See the section for 'filter' for more details.

```shell
count
...
File	HG002.bwa.bam
Region	chr1:1-20000
Total	4220
Paired	4220
Proper-pair	3791
Read-unmapped	0
Mate-unmapped	6
Read-reverse	2024
Mate-reverse	2107
First-in-pair	2118
Second-in-pair	2102
Not-primary	0
Fails-qc	0
Duplicate	60
Supplementary	76
Deletion-pattern	6
Duplication-pattern	3
Translocation-pattern	356
F-inversion-pattern	26
R-inversion-pattern	40
```

Count after applying a filter expression:

```shell
count flag & 2
count flag & proper-pair
```
<br>

- ## cov

Toggles the coverage track, turning it off/on. Use `cov NUMBER` to cap the coverage scale.
<br>

- ## dock

Dock Tools, the Variants table, the Circos plot and the info popups down the right of the window,
or float them. It does what the `dock_windows` setting does, for this session only. Each window
also has a **D** button in its title bar to dock or float it on its own.

```shell
dock         # switch between docked and floating
dock on
dock off
```
<br>

- ## edges

Toggles the edges of tracks, turning them off/on. Edge-highlights are used to indicate split-reads, or
reads that have an unmapped mate-pair.
<br>

- ## expand-ins

Open an insertion as a gap in the reference, showing the inserted bases of every read that has
an insertion at that position. Reads that span the position without one get a line across the
gap, and the coverage shows the insertion size. Several insertions can be open at once; a gap is
as wide as the longest insertion there.

You can also click an insertion in the CIGAR or sequence of the Read info dialog, or use the
"Open in view" button over its list of insertions. A click on the gap's marker above the
reference, or anywhere in the gap outside the reads, closes it. The position is the base the
insertion follows, numbered as on the ruler.

```shell
expand-ins                    # list open insertions
expand-ins chr1:10108         # open, or close if open
expand-ins 10108              # on the selected region's chromosome
expand-ins clear              # close all
```
<br>

- ## expand-tracks

Toggle expand-tracks. Features in the tracks panel are expanded so overlapping features can be seen.
<br>

## filter

Filter visible reads.

Reads can be filtered using an expression '{property} {operation} {value}'. The spaces can be left out
around operators such as `>=` and `&` (`filter mapq>=20`). The filters in use are shown in the command bar while
`filter` is typed.
For example, here are some useful expressions:

    filter mapq >= 20
    filter flag & 2048
    filter seq contains TTAGGG

Properties are interpreted as either Numeric-like or String-like.

### Numeric Properties

These properties can be used with numeric operators:

- `mapq` - Mapping quality
- `flag` - Bit flag
- `~flag` - Bit-wise NOT flag
- `tlen` - Template-length
- `abs-tlen` - Absolute template-length
- `pos` - Alignment start position
- `ref-end` - Alignment end position
- `soft-clips` - Maximum of the left and right soft-clip lengths on the alignment
- `pnext` - Position of mate
- `seq-len` - Sequence length
- `NM`, `CM`, `FI`, `HO`, `MQ`, `SM`, `TC`, `UQ`, `AS`, `HP` - BAM tags

### String Properties

These properties can be used with string operators:

- `name` - Read name
- `rname` - Chromosome name
- `rnext` - Chromosome name of mate
- `cigar` - CIGAR string of alignment
- `seq` - Sequence of this alignment
- `seq-rc` - Reverse-complement sequence of this alignment
- `RG`, `BC`, `BX`, `RX`, `LB`, `MD`, `MI`, `PU`, `SA`, `MC` - BAM tags

### Numeric Operators

Numeric types can be combined with these operators:

- `==` - Equal to; or use `=` or `eq`
- `!=` - Not equal to; or `ne`
- `>` - Greater than; `gt`
- `<` - Less than; `lt`
- `>=` - Greater-or-equal; `ge`
- `<=` - Less-or-equal; `le`

### String Operators

String types can be combined with these operators:

- `==` - Equal to; or use `=` or `eq`
- `!=` - Not equal to; or `ne`
- `contains` - String contains substring
- `omit` - Removes read if string contains substring

### SA Location Operator

The `SA` tag also supports a location-style operator:

- `at` - Matches reads with an SA alignment at a chromosome, point, or interval

Examples:

    filter sa at chr1
    filter sa at chr1:20000
    filter sa at chr1:1-20000

For `sa at ...` filters, all alignments from the same read are kept if any alignment from that read matches the SA-location test.

### Missing Values

If you want to filter using missing values, you can use `none` or `''`, e.g:

    filter SA == none  # Only reads with no SA tag are kept

### Pattern Filtering

Reads can be filtered on their mapping orientation/pattern:

    filter pattern == del    # deletion-like pattern
    filter pattern == inv_f  # inversion-forward, both reads +
    filter pattern == inv_r  # inversion-reverse, both reads -
    filter pattern != tra    # translocation

### Bitwise Flag Names

Bitwise flags can also be applied with named values:

`paired`, `proper-pair`, `unmapped`, `munmap`, `reverse`, `mreverse`, `read1`, `read2`, `secondary`, `dup`, `supplementary`

Examples:

    filter paired
    filter read1

### Special Examples

    filter soft-clips >= 30
    filter sa at chr1
    filter sa at chr1:20000
    filter sa at chr1:1-20000

### Chaining Expressions

Expressions can be chained together providing all expressions are 'AND' or 'OR' blocks:

    filter mapq >= 20 and mapq < 30
    filter mapq >= 20 or flag & supplementary

### Panel-Specific Filtering

You can apply filters to specific panels using array indexing notation:

    filter mapq > 0 [:, 0]   # All rows, column 0 (all bams, first region only)
    filter mapq > 0 [0, :]   # Row 0, all columns (the first bam only, all regions)
    filter mapq > 0 [1, -1]  # Row 1, last column

### Example Commands

Here are some example filtering commands:

    filter mapq >= 20                    # only reads with mapping quality >= 20 will be shown
    filter flag & 2048                   # only supplementary alignments are shown
    filter supplementary                 # same as above
    filter ~supplementary                # supplementary reads will be removed
    filter seq contains TTAGGG           # Only reads with TTAGGG kmer will be shown
    filter seq omit AAAAAA               # Reads with this kmer will be removed
    filter mapq > 30 and ~dup            # also removes duplicate reads
    filter mapq > 10 or seq-len > 100    # multiple conditions with OR

<br>

- ## export-bundle

Save the view and the data in it as one `.gw.zip` file, for someone to open in GW or in a web browser. On its
own it opens the Export bundle window. See
[Export a bundle]({{ site.baseurl }}/guide/sharing.html#export-a-bundle).

- all: the places of every variant in the open variant files, rather than the view
- pad=N: also this many bases on each side (1000 unless given)
- no-mates: leave out mates and split parts that are somewhere else

```shell
export-bundle view.gw.zip
export-bundle calls.gw.zip all pad=500
load view.gw.zip
```

<br>

- ## find, f

Find a read with target name.

All alignments with the same name will be highlighted with a bright edge border.
If the name is that of a gene or feature instead, GW goes there, as `goto` does.

```shell
find D00360:18:H8VC6ADXX:1:1107:5538:24033
```
<br>

- ## font-size

Set the font size of data labels, the ruler and feature names, e.g. for a projector.
`auto`, the default, follows the text size set in your desktop's or browser's preferences.
The current size is shown beside the command as you type it.

    font-size 20
    font-size auto
<br>

- ## goto

Navigate to a locus or track feature.

This moves the current region to a new view point, or adds a new view point if one is not already open.
You can also give the name of a gene, or of a feature in one of the loaded tracks (see [locus / feature](#locus--feature)).
Chromosome names work with or without `chr`, whichever the genome uses.

    goto chr1
    goto TERT

<br>

- ## grid

Set the grid size for viewing image tiles.

    grid 8x8   # this will display 64 image tiles

<br>

- ## header

Prints the header of the current selected bam to the terminal. Use `header names` to print only the @SQ lines.

    header        # print the full header
    header names  # prints only the @SQ lines (chromosome names)

<br>

- ## hide, unhide

Hide alignment files and tracks, or show them again. Hidden files and tracks stay open but take no
space in the view, and reads of hidden files are not loaded. A splice-junction track is hidden along
with its bam. Use `hide` alone to list what is hidden, `unhide` alone to show everything again, and
`name` to list the names and indexes; either can be given, or part of a name.

    hide bam0
    hide genes         # the track with 'genes' in its name
    hide bam1 track0   # several can be given
    unhide track0
    unhide             # show everything
<br>

- ## ideogram

Show chromosome bands (the ideogram) at the bottom of the window. Built-in ideograms
cover hg38, GRCh38, hg19, GRCh37, hs1 (T2T-CHM13), mm39, danRer11 and ce11; native GW can
also fetch others from the IGV genome catalogue. `ideogram auto` picks the built-in
ideogram whose chromosome lengths match the open reference; GW does this by itself when
a genome is opened by path or URL. Use `ideogram` alone to list the choices.

    ideogram hg38
    ideogram auto
    ideogram cytoBandIdeo.txt   # a UCSC/IGV cytoband file
    ideogram off
<br>

- ## indel-length

Set the minimum indel-length.

Indels (gaps in alignments) will be labelled with text if they have length ≥ 'indel-length'

    indel-length 30

<br>

- ## indels, insertions, ins

Toggle small indels: insertions, and the cuts that mark deletions too small to show as a gap.
Indels of 'indel-length' or longer are always shown.

Click a read at an insertion to see every read's inserted sequence at that site, stacked and
coloured by base, at the bottom of the read popup.

<br>

- ## introns

Add or remove the splice-junction track for a BAM. Junctions are drawn as bars by default;
`introns sashimi` draws them as arcs labelled with their read counts instead, and `introns bars`
switches back.

    introns            # toggle for the first BAM
    introns 1          # the second BAM
    introns sashimi
    introns bars

<br>

- ## labels

Toggle labels. Label drawing is turned on or off.

<br>

- ## line

Toggles a vertical line drawn over cursor position.

<br>

- ## link, l

Link alignments.

This will change how alignments are linked, options are 'none', 'sv', 'all'. Linking by 'sv' will draw
links between alignments that have either a discordant flag, or have a supplementary mapping. Unpaired
reads, such as long reads and contigs, are linked when they are split.

<br>


- ## load

Load a file into the current session.

The type of file is inferred from the extension, or set explicitly with `load ideogram`, `load track`
or `load genome`. Use `load` alone to choose a file.

    load ~/Desktop/your.bam
    load ideogram hg19       # preset ideogram for a genome tag
    load track a.bed
    load genome hg38         # switch reference genome by tag
    load hg38.2bit           # a .2bit genome is converted once to an indexed FASTA

Tracks can be bedGraph (`.bedgraph`, `.bdg`), SEG copy number (`.seg`) and BEDPE (`.bedpe`), as
well as BED, GFF3, GTF, VCF/BCF, bigWig and bigBed. Files can be remote: `http(s)://`, `ftp://`,
`sftp://`, `scp://`, `s3://` and `gs://` are read directly; see
[remote access]({{ site.baseurl }}/guide/remote.html#direct-remote-data-access).

**Main menu → Open file → Recent** and **Main menu → Go to recent** list the last files and regions
you opened.

<br>

- ## log2-cov

Toggle log2-coverage. The coverage track will be scaled by log2.
<br>

- ## marker

Add a marker to the plot. Markers persist across navigation. Without a position, the middle of the
active region is marked, where [`centre-line`](#centre-line-center-line) draws its line.

    marker                    # the middle of the active region
    marker chr1:15000
    marker chr1:15000-20000
    marker chr1 15000 20000

<br>

- ## mate

Goto mate alignment.

Either moves the current view to the mate locus, or adds a new view of the mate locus. The reads are
scrolled if the mate is stacked out of view.

    mate
    mate add

<br>

- ## max-view

Regions longer than this show coverage only, so a large region opens quickly: reads are not
loaded. The default is 10 Mb. For a BAM file the coverage is estimated from its index, in one
bar per screen point: the index records where in the file each 16 kb window's reads begin, so
the bytes between windows follow the depth, and a few exact depth counts set the scale. For
CRAM files, or a limit below about 5 Mb, depth is counted exactly at evenly spaced points. The
peak is shown with a `~` because it is estimated. Also in Settings
(`view_thresholds` › `max_view`); `off` or 0 removes the limit.

```shell
max-view              # show the current value
max-view 10mb
max-view 500kb
max-view off
```
<br>

- ## min-junction-reads

Set the minimum number of reads supporting a splice junction before it is drawn.

    min-junction-reads 3

<br>

- ## mismatches, mm

Toggle mismatches. Mismatches with the reference genome are turned on or off.
<br>

- ## mods

Toggle base modifications (MM/ML tags), or set them with `mods on` / `mods off`.
<br>

- ## motif

Find a sequence in the reference genome. Matches on either strand are drawn as a track, in regions
of up to 5 Mb. If none is in view, GW moves to the next one. IUPAC codes stand for several bases:
`W` is A or T, `N` is any base.

    motif GAATTC
    motif CCWGG
    motif next      # or motif prev
    motif off       # remove the motif tracks

<br>

- ## move-bam

Reorder the alignment files. The bam at from-index is moved to to-index;
the others shift to make room.

    move-bam 1 0   # move the second bam to the top
<br>

- ## move-track

Reorder the tracks. The track at from-index is moved to to-index;
the others shift to make room.

    move-track 1 0       # move the second track to the top
    move-track genes 0   # by name, or part of it
<br>

- ## name

Name a file's data label. Alignment names belong to the file, so they stay put when
panes are added or files reordered. Use `name` alone to list the current names; a
name left empty restores the file name.

    name bam1 Father (NA12891)
    name track0 Genes
<br>

- ## next-feature, prev-feature

Go to the next or previous feature of a track. The feature is centred in the selected region, which
keeps its size unless the feature is longer. The transcripts of a gene count as one feature. After
the last feature of a chromosome comes the first of the next chromosome.

The first track shown is used unless you give an index or a name. `CTRL` + `F` and `CTRL` + `B` do the
same (`COMMAND` on a Mac).

    next-feature
    next-feature 1       # the second track
    prev-feature genes

<br>

- ## next-unlabelled, next-unlabeled

Go to the next variant you have not labelled, down the Variants table from the variant in view and then
once more from the top. The table's filter and sort are followed. `N` does the same.
See [Working through the list]({{ site.baseurl }}/guide/labelling.html#working-through-the-list).

<br>

- ## next-variant, prev-variant

Go to the next or previous variant, in the order of the Variants table with its filter and sort. In the
tile view, turn the page. `CTRL` + `RIGHT` and `CTRL` + `LEFT` do the same (`COMMAND` on a Mac).

<br>

- ## online

Show links to online browsers for the current region.

This function is mainly implemented for human reference genomes including hg19/GRCh37, hg38/GRCh38
and hs1/t2t. If you are not using a genome tag, you can add one as an additional argument:

    online
    online GRCh37

For human references, links to databases with the same region as the current view are provided. Supported
databases include:

| UCSC Genome Browser [link](https://genome.ucsc.edu/cgi-bin/hgGateway)
| DECIPHER Genome Browser [link](https://www.deciphergenomics.org/browser)
| Gnomad Browser [link](https://gnomad.broadinstitute.org)
| Ensemble Genome Browser [link](https://www.ensembl.org/index.html)
| NCBI Genome Data Viewer [link](https://www.ncbi.nlm.nih.gov/genome/gdv/)

If you would like to see more databases added, please get in touch.
<br>

- ## pangenome

Open the [Pangenome window]({{ site.baseurl }}/guide/pangenome.html), which compares your haplotypes with the human
pangenome, and set its options.

```shell
pangenome                    # open or close
pangenome graph.vcf.gz       # use this file or web address
pangenome default            # back to the HPRC pangenome
pangenome hap HG00438#1      # compare with this assembly; 'none' stops
pangenome next               # the next variant; or 'prev'
pangenome graph on           # draw the graph under the haplotypes
pangenome support on         # count your reads on its paths
```

`help pangenome` lists them all.
<br>

- ## quit, q

Simply quits GW
<br>

- ## redo

Redo the last change that was undone, see [undo](#undo).
<br>

- ## refresh, r

Refresh the screen and re-draws everything. All filters will also be removed.
<br>

- ## region-width

Set the width of each region column, as a share of the window. A wider column shows more bases at
the same scale, centred on the middle of the region. With no argument, the current shares are
listed. You can also drag the line between two columns, and double-click it to make them equal.

```shell
region-width          # list the columns and their shares
region-width 0 0.7    # column 0 takes 70%, the others share the rest
region-width 2,1,1
region-width equal
```
<br>

- ## remove-marker

Remove a single marker from the plot.

Without a position, the marker nearest the middle of the active region is removed, if one is in view.

    remove-marker
    remove-marker chr1:15000
    remove-marker chr1 15000

<br>

- ## remove, rm

Remove a region, bam or track by index, or a file or track by its whole name.

To remove a bam or track add a 'bam' or 'track' prefix.

    rm 0        # this will remove REGION at index 0
    rm bam1     # this will remove BAM FILE at index 1
    rm track2   # removes track at index 2
    rm genes.bed

<br>

- ## remove-filter

Remove one active filter, leaving other filters and the view in place. Without an expression, the
last filter added is removed.

    remove-filter
    remove-filter mapq > 0

<br>

- ## remove-roi, clear-roi

`remove-roi chr1:1-20000` removes one region of interest; `remove-roi` alone removes the one nearest
the middle of the active region, if one is in view, and `clear-roi` removes them all.

<br>

- ## roi

Add a region of interest. If no arguments are added, the visible region will be added to the roi track.
A name can follow the region, and last a colour as `#RRGGBB` or `#RRGGBBAA` (hex, with opacity last);
without one the theme's region-of-interest colour is used.

    roi
    roi chr1:1-20000
    roi 15000-15200    # on the chromosome of the active region
    roi chr1:1-20000 promoter #2E86DE
    roi chr1:1-20000 deletion #E60A2DB4

<br>

- ## sam

Print the selected read to the terminal, or save in a file.

First select a read using the mouse then type `sam`. Alternatively, use the the `>` key to redirect to a file, or `>>`
to append to a file. Note, the header will also be written, and the output file will be unsorted:

    sam
    sam > single_read.sam       # save in sam format
    sam >> multiple_reads.bam   # Append read to a bam file
    sam >> multiple_reads.cram  # Append in cram format

<br>

- ## save

This command can be used to save visible reads, a snapshot, or a session file. The suffix is used to determine the output format:

    save reads.bam   # visible reads output to bam file
    save reads.cram  # saved in cram format
    save reads.bam [:, 1]  # Pane-indexing supported, see filter command for more details

    save region.png  # Image saved, same as snapshot command

    save current_session.ini  # Save a session file

Sub-commands save specific data:

    save tiled out.png       # image tiles for the open variant file
    save track 0 out.bed     # a track, by index
    save ideogram out.bed    # the ideogram
    save genome hg38         # reference genome by tag
    save labels labels.tsv   # label table
    save session s.ini       # session file

<br>

- ## set

Change a setting and save it, as in the settings panel. It applies straight away and is kept in
`.gw.ini`, while commands such as `ylim` last until GW closes. The saved value is
shown beside what you type. `undo` does not change a saved setting back. The names are those of the settings panel; `on` and `off` also work for `true` and
`false`. Settings can only be changed from the GW window, not in a script.

    set                      # list every setting and its value
    set ylim 100
    set mouse_wheel scroll
    set labels PASS,FAIL

<br>

- ## settings

Opens the settings panel. Each settings section can be opened directly:

    settings        # general
    genomes
    interaction
    labelling
    navigation
    tracks
    thresholds
    keymap

<br>

- ## share

Let people open your files in their web browser, through a link.

    share            # open the Share window
    share network    # share every open file with other computers on your network
    share local      # share only with this computer
    share follow     # while sharing: let people see this window as you use it
    share follow off
    share stop

A network link opens only for computers that can reach yours, such as those on the same wifi or VPN.
See [Sharing]({{ site.baseurl }}/guide/sharing.html).

<br>

- ## snapshot, s

Save an image of the screen.

If no name is provided, the image name will be 'chrom_start_end.png' and will be saved
in the current working directory,
or if you are in tiled-mode, the image name will be 'index_start_end.png'

    snapshot
    snapshot my_image.png

If you have a vcf/bcf open in 'single' mode (not 'tiled') it is also possible to parse info
from the vcf record. Use curley braces to select what fields to use in the filename:

    snapshot {pos}_{qual}.png        # parse the position and qual fields
    snapshot {info.SU}.png           # parse SU from info field
    s {format[samp1].SU}.png         # samp1 sample, SU column from format field

Valid fields are chrom, pos, id, ref, alt, qual, filter, info, format. Just to note,
you can press the repeat key (R by default) to repeat the last command, which can save typing this
command over and over.
<br>

- ## soft-clips, sc

Soft-clipped bases or hard-clips are turned on or off.
<br>

- ## sort

Sort reads into groups, by the base at a position, or both. Sorting by position also has a hotkey - pressing `S` will sort based on cursor position.

| Group | Reads are separated by |
|-------|------------------------|
| `strand` | Forward or reverse strand |
| `hap` | Haplotype (the `HP` tag) |
| `orientation` | Pair orientation: normal, deletion, inversion, duplication or translocation |
| `first-strand` | Strand of the first read in the pair |
| `read-order` | First or second in pair |
| `supplementary` | Supplementary flag |
| `duplicate` | Duplicate flag |
| `split` | Reads that have a supplementary alignment |
| `tag XX` | The value of any SAM tag, such as `RG`, `BX` or `NM`. `sort RG` is short for `sort tag RG` |

Each group is labelled at the right-hand edge of the plot. `sort none` resets the view.

`sort tag RG` names the groups by sample, from the header. Numbers are ordered by size, and reads without the
tag come last. A tag can have more values than there are rows, as a UMI does: the commonest values then have a
group each (at most 22) and the others share one. Decimal values are rounded to two significant figures.

    sort hap
    sort strand
    sort orientation
    sort 6400234       # Sorting based on genomic position
    sort pos           # The base at the middle of the active region, as marked by centre-line
    sort strand 120000 # By strand and then position
    sort hap 120000    # Haplotype then position
    sort tag RG        # Read group
    sort tag RX 120000 # UMI then position

<br>

- ## strand

Toggle or set the strand shown, for the reference and the translation track. Clicking the triangle
by the reference does the same. On the - strand each reference base is drawn as its complement in
the same column (read 3' to 5'), and the translation track translates the - strand. Read
right-to-left the reference gives the reverse complement, e.g. to match soft-clipped bases from an
inverted or opposite-strand partner. Display only.

    strand          # toggle
    strand -        # minus strand
    strand +

<br>

- ## sync-regions

Link the region views: panning or zooming one region moves or zooms the others on the same
chromosome by the same amount.

    sync-regions        # toggle
    sync-regions on
    sync-regions off

<br>

- ## tab-track-height

Set the track pane height as a fraction of the window (0.0–1.0).

    tab-track-height 0.3

<br>

- ## tags

This will print all the tags of the selected read (select a read with the mouse first).

Alternatively supply a list of tags to print out:

    tags NM RG

<br>

- ## theme

Switch the theme.

Choose `igv`, `dark`, `slate`, `tide`, `frost`, `okabe` or `okabe-light` (colour-blind safe, dark and light), or a named theme from `.gw.theme.json` beside
`.gw.ini`. Names with spaces can be entered directly or quoted. Run `theme`
without a name to list available themes.

```text
theme slate
theme Ocean blue
theme "Ocean blue"
```

Use `theme custom:<name>` if a custom name matches a built-in name:

```text
theme custom:dark
```

<br>

- ## tiles

Switch between tiled variant images (from `load tiled FILE`) and the alignment view;
`tiles on` / `tiles off` choose one. A variant file opens in the alignment view, so use
`tiles on` to see the tiles. This is the same as the tile view button in the Variants panel.

    load tiled variants.vcf.gz
    tiles off
<br>

- ## tlen-y

Toggle `tlen-y` option.

This will scale the read position by template length, so will apply to paired-end reads only. Reads
with a shorter template-length will be drawn towards the top of the screen, and reads with a longer
template-length will be drawn below.

While it is on, `ylim` sets the largest template length shown:

    tlen-y
    ylim 50000

<br>

- ## track-height

Set the height of one track, or of the alignments, as a share of the drawing area. Without a value, the heights are
listed. You can also drag the line above a track.

    track-height                   # list the heights
    track-height 0 0.2             # the first track takes 20%
    track-height genes 0.15        # a track by name
    track-height alignments 0.5

<br>

- ## track-labels

Choose the fields shown as feature labels on a VCF/BCF, GFF3, GTF or bigBed track. Takes a track
index or name, then a comma-separated list of fields; `auto` restores the default label. See
[Feature labels]({{ site.baseurl }}/guide/tracks.html#feature-labels).

    track-labels
    track-labels 0 INFO:SVTYPE,INFO:SVLEN
    track-labels genes gene_name,gene_biotype
    track-labels 0 auto

<br>

- ## track-scale

Set the scale of a bigWig or bedGraph track. `auto` follows the values in each region (the default);
`regions` uses one scale for the track in every region; `shared` uses one scale for all the tracks
set to shared, in every region; numbers fix it, as the top or as the bottom and the top. Use `all`
for every signal track. See [Signal scales]({{ site.baseurl }}/guide/tracks.html#signal-scales).

    track-scale
    track-scale 0 10
    track-scale 0 -5 5
    track-scale all shared
    track-scale 0 auto

<br>

- ## track-scroll

Choose how a track shows more feature rows than fit its height: `fit` shrinks the rows so every
row is shown (the default); `scroll` keeps them readable, with labels, and gives the track a scroll
bar. With only a track, switches between the two. See
[Scrolling tracks]({{ site.baseurl }}/guide/tracks.html#scrolling-tracks).

    track-scroll
    track-scroll 0
    track-scroll genes scroll

<br>

- ## translate, translate_frame, translate_strand, translate_code

Translate reads into amino acids. `translate` toggles translation; the sub-commands set the reading
frame, strand and genetic code.

The track has a thin lane per reading frame, marking start and stop codons. Hover over a lane to
see its amino acids in a row underneath. Click a lane to pick it: it grows to hold its amino acids,
one cell per codon. Click it again to put it back. Several lanes can be picked at once.
Shift-click a lane, or click the row of amino acids, to open that frame's amino-acid sequence.

    translate on
    translate frame 2        # reading frame 1-3
    translate frame 1,3      # pick several frames, each showing its amino acids
    translate strand -       # + or -, the same as 'strand -'
    translate code 1         # NCBI genetic code table
    translate_frame 3        # alias form
    translate_strand +
    translate_code 5

<br>

- ## undo

Undo the last change; `redo` puts it back. The last 100 changes are kept while GW is open.

    undo   # also Ctrl+Z or Cmd+Z, and Undo in the main menu
    redo   # also Ctrl+Shift+Z or Cmd+Shift+Z, Ctrl+Y, and Redo in the main menu

| Can be undone | Can not be undone |
|---------------|-------------------|
| Moving to a locus or feature, adding and closing regions, opening a variant, switching to tiles | Panning, zooming, scrolling and stepping through variants |
| Display options, theme, font size, grid, link mode and translation | Custom colours, and edits in the Settings dialog |
| Filters, sorting, markers and regions of interest | Variant labels and comments |
| Opening and closing alignment files and tracks | Opening and closing variant files |
| The order, names, hiding and `track-height` of files and tracks | Track heights changed by dragging |

Dragging the chromosome at the bottom of the window, or selecting on the scale bar, is one change
made when the button is released. Other dragging, including sliders, is not recorded. Undoing a
change leaves other regions where you have moved them. Moving to another locus after an undo keeps
what was undone, so it can still be redone; any other change drops it.

Closed files stay open in the background so that they can be put back, up to 8 of them; closing more
drops the oldest changes. Loading a genome or a session clears the history.
<br>

- ## var, v

Print variant information.

This function requires a VCF file to be opened as a variant file, which can be added
using the `-v` option on command line, or by dragging-and-dropping a VCF into the window.

Using `var` will print the full record of the selected variant (use mouse to select).
If you are viewing a VCF then columns can be parsed e.g:

    var pos              # position
    var info.SU          # SU column from info
    v chrom pos info.SU  # list of variables to print
    v format.SU          # SU column from format
    v format[samp1].SU   # using sample name to select SU

Valid fields are chrom, pos, id, ref, alt, qual, filter, info, format. Just to note,
you can press ENTER to repeat the last command, which can save typing this
command over and over.
<br>

- ## view-command

Print the `gw` command that reopens the current view: reference, BAMs, regions, tracks, theme,
filters and display commands. It is also copied to the clipboard.

    view-command

<br>

- ## web-link

Copy a link that opens the current view in the online GW, for files that are already on the web. Files
on your computer, and addresses holding a password or key, are left out and listed. See
[A link to data on the web]({{ site.baseurl }}/guide/sharing.html#a-link-to-data-on-the-web).

    web-link

<br>

- ## ylim

Set the y limit.
The y limit is the maximum height of stacked reads shown on the drawing.
When alignment panes have different heights (see `bam-height`), the y limit is the number of rows
of a pane at the default height; taller panes show more rows and shorter ones fewer.

```shell
ylim 100
```
<br>
