---
title: Labelling
layout: default
parent: User guide
nav_order: 6
description: Labelling variants and images in GW
---

# Labelling
{: .no_toc }

GW makes manually labelling hundreds–thousands of variants as pain-free as possible. Labels save
to a tab-separated file and can be re-opened later, supporting labelling over multiple sessions.
GW can also write a modified VCF with labels in the filter column.

![The Variants panel]({{ site.baseurl }}/assets/images/v2/label_table.png){: width="260" }

## Basic workflow

1. Open a variant file (VCF, BCF, BED or a GW label file) — drag it onto the window and choose
   **Variant file as tiled images**, or start GW with `-v variants.vcf`
2. GW opens the first variant in the alignment view, with the Variants panel alongside (docked on
   the right when GW starts with `-v`)
3. Step through the variants and label each one — see [Reviewing variants](#reviewing-variants)
4. [Save the labels](#saving-and-loading-labels) with the file icon in the **Variant List** header

Ensure all variant IDs in the input VCF/BCF are unique.

To set label files at launch:

```shell
gw hg38 -b your.bam -v variants.vcf --in-labels labels.tsv --out-labels labels.tsv
```

## Reviewing variants

Variants can be reviewed one at a time in the live alignment view, or many at a time as static
image tiles. Both views share the Variants panel, and labels set in one show in the other.

### One at a time: the alignment view

![A variant open in the alignment view, with the label chip and step arrows]({{ site.baseurl }}/assets/images/v2/variant_review.png)

This is the view a variant file opens in. The plot is fully interactive — pan, zoom, click reads —
and three controls tie it to the variant list:

| Control | What it does |
|---------|--------------|
| **Step arrows** | The triangles at the left and right edges of the plot go to the previous and next variant. So does `Cmd`/`Ctrl` + `←`/`→` |
| **Next unlabelled** | The button beside the label chip, or `N`, goes to the next variant you have not labelled |
| **Label chip** | The pill below the tracks, in its own strip above the ideogram, shows the variant's label, type, genotype and position. Click it to cycle the label |
| **Number keys** | `1` sets the first label, `2` the second, and so on |

The arrows are faint until the pointer is over them. With the `hide_icons` setting on, they also fade
out after five seconds without pointer movement; move the pointer to bring them back.

Once you pan or zoom away from the variant, the chip shrinks to the label alone. Clicking it then
returns to the variant instead of changing the label. The number keys always label the variant
you stepped to, wherever the view has moved.

The Variant list follows along: the row of the variant in view is selected, and **Variant
Details** shows its fields, INFO values and per-sample FORMAT values, with buttons to jump to its
position. The filled triangle beside a position marks the variant in the alignment view; click
the triangle on any other row to open that variant.

`PASS` is drawn as the chip that stands out — bright on dark themes, dark on light themes — and
every other label is subdued.

### Working through the list

The step arrows follow the Variant list as it is shown: filter it, and they visit only the variants that
pass; sort it, and they go down the rows in that order. This is so with the panel closed too, and the
arrows' tooltips say when a filter or a sort is on. Setting a filter or a sort never moves the view. If the
variant in view is not in the list, the arrows go to its neighbours that are. In the tile view the arrows
turn the pages, which stay in the order of the file.

Above the list, a count such as "12 of 340 labelled" and a thin bar show how far you have come, for the
variants listed. GW reads the file as you go, so the count reads "12 labelled so far" until all of it has
been read.

**Next unlabelled** (also `N`, or the `next-unlabelled` command) goes down the list from the variant in view
to the next one without a label, then once more from the top, and says when all are done. In the
tile view it turns to the page with that variant and marks its tile. A variant counts as labelled once you
have set its label, even to the label it already had, or when the label file you loaded has a
date for it.

### Many at a time: the tile view

![Variant image tiles with the Variants panel]({{ site.baseurl }}/assets/images/v2/tiles.png)

Each variant is drawn as a static image tile. Two buttons in the Variants panel title bar control
it:

| Button | What it does |
|--------|--------------|
| **Grid** (four squares) | Sets how many tiles are shown, and switches to the tile view. Choosing 1 x 1 returns to the alignment view |
| **Tile view** (picture) | Turns the tile view on or off at any grid size, including 1 x 1. Highlighted while on |

In the tile view:

- **Scroll** the mouse wheel, use `←`/`→`, or click the step arrows to page through the tiles
- **Click** a tile, or its label in the Variant list, to cycle through the labels. Number keys
  label the tile under the pointer
- Click a position in the Variant list to go to the page holding that variant
- The triangle beside a position opens that variant in the alignment view; click it again to
  return to the tiles
- `Tab` switches between the tiles and the alignment view

With a 1 x 1 grid there is normally no tile view: the single variant is shown live in the
alignment view and `Tab` does nothing. Turn on the **Tile view** button if you want a single
static tile, for example to page through variants with the mouse wheel.

Folders of pre-made images (`-i`) are always shown as tiles.

### The whole file at once: the Circos plot

![The Circos plot of a structural variant file]({{ site.baseurl }}/assets/images/v2/circos.png){: width="520" }

The ring icon at the right of the **Variant List** header opens a Circos plot of the variant file:
the whole genome as a circle, with every variant in its place. It opens docked below the
Variants panel; press `D` in its title bar to float it as a window of its own, which you can move
and make as large as you like.

Chromosomes go round the circle in the order of the first alignment file's header, then any
others in the reference; without an alignment file, in the reference's order.

From the outside in, the plot shows:

- **Chromosome names and ticks.** Tick labels appear once the plot is large or zoomed in
- **The ideogram.** Cytobands are drawn when an ideogram is loaded (see
  [Ideograms]({{ site.baseurl }}/guide/tracks.html#ideograms)), otherwise a plain segment per
  chromosome
- **Coverage** (off by default). Tick **Coverage** to sample read depth from the open alignment
  files. GW reads a short window at the middle of each of about 720 bins through the index, so it
  is quick even for whole genomes, and fills in the ring while you carry on. Zoom in and the
  profile sharpens, down to 16 bp bins: once the view settles, GW reads finer bins for what is on
  screen in the background and swaps them in when they are all read, so zooming stays smooth
- **Variant rings.** One ring each for insertions (with any other structural variants that are
  not arcs), small indels and SNVs. Each variant is a short block at its position
- **Arcs.** A structural variant with two breakpoints is an arc joining them, at every zoom:
  deletions, duplications and inversions join their start and `END`, and translocations and
  breakends (`BND`, or an SV whose `CHR2` names another chromosome) often join two chromosomes.
  Longer arcs reach further in, so variants that overlap or sit inside each other can all be seen,
  and one too small for a curve is a short tick in the same place

Colours follow the theme's colours for read pairs: deletions, duplications, inversions and
insertions as in the alignment view. Translocations and breakends are dark grey on light themes and
gold on dark ones, so they stand out against the plot's background, with small indels and SNVs in two quieter
colours. A legend in the corner gives the number of each kind.

| To... | Do this |
|-------|---------|
| See a variant's ID, type, position and length | Hover over its block or arc |
| Visit a variant | Click its block or arc. GW opens it in the alignment view, whatever the tile grid, and selects its row |
| Zoom | Click the magnifiers in the toolbar (hold one to keep going), or scroll the mouse wheel over the plot, which zooms about the pointer |
| Zoom to where you are | Click the target button beside the magnifiers. The plot zooms in on the region the alignment view shows (the active one, when there are several). It is greyed out when that region is not drawn in the plot |
| Pan | Drag the plot |
| Return to the whole circle | **Reset view** |
| Choose the chromosomes drawn | **Chromosomes**: tick them one by one, or pick **All**, **Main** (1-22, X and Y), **Autosomes**, **With variants** or **None** |
| Draw only the regions with variants | Tick **Clusters**, and type the cluster size in kb in the box beside it |
| Do any of these from the command bar | The [`circos` command]({{ site.baseurl }}/guide/commands.html#circos), e.g. `circos chroms chr1`, `circos clusters 500kb` |

The variant shown in the alignment view, or selected in the Variant list, is highlighted with a
small dot (a block) or circles at both ends (an arc).

The plot follows the Variants panel's filters: with a **Filter** or **Expr** filter applied, only
the variants that pass it are drawn, and the count at the top right reads, for example,
"1,204 of 5,000 variants, filtered". A filter covers the whole file, so GW reads the rest of it a
slice at a time, and the plot fills in as matches are found. Clusters are formed from the
variants that pass.

The plot reads the variant file again by itself, a slice at a time, so GW stays responsive while
a large file is drawn; the count at the top right shows progress. Before drawing more than 100,000
variants GW asks whether to go on: **Draw all**, **First 100,000** or **Cancel**. Use
`--vcf-filter` to draw a subset.

#### Clusters: hotspots only

![Chromosomes 1 and 2 cut down to their clusters of variants]({{ site.baseurl }}/assets/images/v2/circos_clusters.png){: width="420" }

Tick **Clusters** to draw only the parts of chromosomes that have variants. Variants on a
chromosome less than the cluster size apart (1000 kb by default) are grouped into a cluster. Each
cluster is drawn with a little padding (a quarter of the cluster size each side), and the rest of
the chromosome is left out, so hotspots fill the ring. A chromosome with no variants is left out
too.

Where a chromosome has been cut, a broken-axis mark `//` sits in the gap, with a dashed line when
you zoom in far enough for there to be room. Gaps between chromosomes are wider and have no mark.
Tick labels still give real positions on the chromosome, and each cluster is labelled with where
it starts once there is room for the label. Arcs join their two breakpoints even when they are
in different clusters. Hover, click, zoom, coverage and the chromosome choice work as before, and
coverage is sampled only inside the clusters. A smaller cluster size cuts the chromosomes into
more, tighter clusters.

### Choosing which variants to review

`--vcf-filter` shows only the records of the `-v` file that match `FIELD OP VALUE`. Fields are
`CHROM`, `ID`, `QUAL`, `FILTER`, `TYPE` (SNP, INDEL, MNP, BND, OTHER) and any INFO or FORMAT tag,
written plainly (`SVTYPE`) or as `INFO.SVTYPE` / `FORMAT.GQ`. Operators are `=`, `!=`, `>`, `>=`,
`<` and `<=`; `=` and `!=` take a comma-separated list. A FORMAT field matches if any sample does.
Repeat the option, or join conditions with `&&`, to require all of them.

```shell
gw hg38 -b a.bam -v calls.vcf.gz --vcf-filter "FILTER=PASS" --vcf-filter "QUAL>=30"
gw hg38 -b a.bam -v sv.vcf.gz --vcf-filter "SVTYPE=DEL,DUP && SVLEN<-1000"
```

Benchmarking output from hap.py, vcfeval (`--output-mode ga4gh`) or Aardvark marks each call TP,
FP or FN in `FORMAT/BD`. To step through the errors, labelled by their class:

```shell
gw hg38 -b sample.bam -v happy.vcf.gz --vcf-filter "BD=FP,FN" --parse-label bd --labels FP,FN,TP
gw hg38 -b sample.bam -v happy.vcf.gz --vcf-filter "BD=TP"                  # true positives
gw hg38 -b sample.bam -v happy.vcf.gz --vcf-filter "BD=FP,FN" -n -o out/   # an image of each error
```

## Saving and loading labels

The file icon at the right of the **Variant List** header saves labels to a file and loads them
back, so labelling can be spread over several sessions.

![The label file menu in the Variant List header]({{ site.baseurl }}/assets/images/v2/label_file_menu.png){: width="260" }

| Menu item | What it does |
|-----------|--------------|
| **Save labels...** | Opens a file browser to choose where to save. The name defaults to `labels.tsv` |
| **Save to *file*** | Saves straight to the current label file. Shown once a label file is set |
| **Save labels as...** | Saves to a different file, which becomes the current label file |
| **Load labels...** | Opens a file browser to pick a label file, and applies its labels to the open variant files |

A short message beside the icon confirms the result — **Labels saved** or **Labels loaded** — or
reports a problem, such as a file that is not a label file.

Only the variants you have visited are saved: those shown in the alignment view or as a tile on
screen, plus any you labelled or commented. Variants that GW has read from the file but not yet
shown are left out. Labels loaded from an earlier label file are always kept, including those for
variants not reached in this session.

A label file is set by saving once from this menu, or at launch with `--out-labels`. Once set, GW
also saves to it automatically every minute. Labels are matched to variants by variant file name, position, ID and
alleles, so load a label file alongside the variant file it was made from. `--resume` starts at the last
variant you labelled.

The same actions are available from the command bar: `save labels.tsv` and
`load labels labels.tsv`.

## File and label information

The info icon next to the file icon opens a window describing the variant file in view:

- **File** — path, format, size, the number of variants read and the sample names, with a count of
  each variant type
- **Labels** — the label file in use, how many labels it holds for this variant file, how many
  labels you have changed in this session, and a count of each label
- **VCF header** — for VCF and BCF files, the header laid out as tables of `FILTER`, `INFO` and
  `FORMAT` fields, contigs and other lines. **Copy header** copies the raw header text

Large files are read as you scroll, so the counts cover the variants read so far until the whole
file has been loaded.

## Labels and comments

By default GW parses the VCF `filter` column as the label. Parse another field with
`--parse-label`:

```shell
gw hg38 -b your.bam -v variants.vcf --parse-label info.SU
```

Custom label list:

```shell
gw hg38 -b your.bam -v variants.vcf --labels Yes,No,Maybe
```

Both can also be changed while GW is running, in **Settings → Labelling**, and take effect
straight away:

- **labels** — the new choices replace the old ones on every variant. A variant keeps the label it
  has now, even if that label is no longer one of the choices
- **parse_label** — the variant files are read again with the new field. Variants you labelled by
  hand keep your label; the rest take the newly parsed value

To add a comment, select the variant (open it in the alignment view, or move the mouse over its
tile), open the command box and type `"` or `'` followed by the comment. The comment attaches to
the label and is saved in the output. A comment can also be added or edited by clicking at the
right-hand end of a row in the Variant list.

Each row of the Variant list carries up to two marks at its right-hand end:

| Mark | Meaning |
|------|---------|
| `|` upright bar | The variant has been labelled by hand |
| `–` level bar | The variant has a comment |
| `+` cross | Both |

Adding a comment does not count as labelling, so a variant can keep its original label and carry
only the comment mark.

### Variant list columns

The columns button (three bars) in the **Variant List** header chooses which optional columns are
shown:

- **Type** — the variant type, such as `DEL` or `SNP`
- **Label** — the variant's label (the VCF `filter` column unless `--parse-label` is used). Untick
  it to hide the labels, for example to review variants without seeing the existing calls
- **Comment** — the comment text. Click a cell to add or edit the comment

### Sorting the variant list

Click a column header to sort by it: once for ascending, again for descending, and a third time for
the order of the file.

### Labelling many variants at once

The tag button in the **Variant List** header gives one label to every variant listed. Filter the
list first to choose which. To pick rows by hand, hold `SHIFT` and click for a range, or `CTRL` /
`COMMAND` and click to add or remove one.

Variants you have already labelled keep their labels unless you untick **Keep labels already given**.
**Undo the last** puts back the labels as they were.

### Filtering the variant list

For VCF and BCF files, the **Expr** box under the list filters it by an expression. Each clause
is `FIELD OP VALUE` with `==`, `!=`, `<`, `<=`, `>` or `>=`. Fields are the VCF columns (`FILTER`,
`QUAL`, ...), INFO and FORMAT tags (optionally as `INFO.SU` or `FORMAT.PE`) and `Label`, the
variant's current label. Field names are matched in any case (`filter` finds `FILTER`), though an
exact match comes first. Put a value in quotes if it has spaces, or the words `and` or `or`.

Join clauses with `AND` (or `&`, `&&`) and `OR` (or `|`, `||`), in any case, and group them with
brackets. `AND` binds tighter than `OR`, so `A OR B AND C` is `A OR (B AND C)`:

```
FILTER == PASS
INFO.SU > 3 & FORMAT.PE >= 2
FILTER == PASS & Label == FAIL
(SVTYPE == DEL OR SVTYPE == DUP) AND QUAL >= 30
Label == FAIL || (FILTER != PASS && INFO.SU < 3)
```

If the expression can't be read, for example a bracket is missing, the list is not filtered and a
line under the box says why.

Both the **Filter** box and **Expr** cover the whole file, not only the variants read so far.
While one is set, GW reads the rest of the file a little each frame, so even a large file never
stops the window: the list fills in as matching variants are found, with "Filtering..." and the
number of variants read shown until it is done. A `Label` clause follows your labelling as you
go. The other clauses are worked out once per variant, from that same pass through the file.

## Label file format

Tab-separated columns:

| chrom | pos | variant_ID | label | var_type | labelled_date | variant_filename | comment | alleles | coordinates |
|-------|-----|-----------|-------|----------|---------------|------------------|---------|---------|-------------|
| chr1 | 200000 | 27390 | PASS | DEL | | test.vcf | | N>&lt;DEL&gt; | 1-based |
| chr1 | 250000 | 2720 | FAIL | SNP | 14-10-2022_16-05-46 | test.vcf | | A>T | 1-based |

`pos` is the position in the VCF. Label files saved by earlier versions have no `coordinates`
column, and their positions are one less than in the VCF. They still load, and are updated when
saved again. Earlier versions of GW do not match the positions in the new files.

`labelled_date` is only filled when a label was set by hand, if only to confirm the one it had — blank means the variant was visited
but kept the label parsed from the file. `--out-labels` auto-saves every minute. If you close GW with
labels that have no file to go to, it asks where to save them.

## Writing labels to a VCF

Writes the whole VCF to `--out-vcf`, with the final label in the `filter` column, without opening a
window. No reference genome is needed. Date and
previous filter are kept under `GW_DATE` and `GW_PREV`:

```shell
gw -v input_variants.vcf --in-labels labels.tsv --out-vcf output_variants.vcf
```
