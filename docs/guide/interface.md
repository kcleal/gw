---
title: The interface
layout: default
parent: User guide
nav_order: 1
description: A tour of the GW version 2 window
---

# The interface
{: .no_toc }

Everything in GW can be done with the mouse: menus, panels and popups sit on top of the plot.
The command bar and the command line are optional shortcuts to the same actions.

![GW window with numbered interface regions]({{ site.baseurl }}/assets/images/v2/interface_overview.png)

| | Part | What it does |
|---|------|--------------|
| **1** | [Main menu](#main-menu) | Open and close files, the Tracks and Tools panels, Settings and Help |
| **2** | [Quick display options](#quick-display-options) | Switch plot elements on or off; sort, hide and link reads |
| **3** | Region box | Shows the locus in view. Click it, type a locus or feature name and press `Enter` to go there. The magnifiers to its right zoom that region out (−) and in (+), and work with a tap on touch screens |
| **4** | Region buttons | `+` adds a copy of the region as a new column; `x` closes the region |
| **5** | Scale bar and reference | Drag along the scale bar to zoom to a selection. Bases are drawn when zoomed in |
| **6** | Coverage | Read depth; the number on the left is the top of the scale. Click it to set the scale for that file, or click the coverage for per-base counts |
| **7** | Alignments | One row of reads per level. Click a read for its details |
| **8** | Scrollbar | Scroll through the read rows when they do not all fit |
| **9** | Tracks | Annotation tracks. Click a feature for its details; drag the line above to resize |
| **10** | Ideogram | Position on the chromosome. Click the chromosome name to pick another |
| **11** | [Command bar](#command-bar) | Shows the position under the pointer; press `/` to type a command |

File-name labels (for example `demo1.bam`) can be clicked to rename them. In the same way, click the number at
the top of a file's coverage to type the top of its scale (for example `200`) and press `Enter`: deeper coverage
is drawn at the top, and the scale stays put as you move. It applies to that file in every region. Clear the box
and press `Enter` to follow the data again.

## Moving around

- **Drag** left or right to pan; **scroll** to zoom at the pointer
- **Drag on the scale bar** (5) to zoom to the selected interval
- Type a locus (`chr1:1-20000`) or a feature name in the region box (3)
- **Main menu → Go** goes back and forward through the places visited, steps between the features of
  a track, and finds a sequence in the reference
- Arrow keys pan and zoom — see [Hotkeys]({{ site.baseurl }}/guide/hotkeys.html)

Add regions with the `+` button (4) to view several loci side-by-side. Several alignment files
stack vertically.

Each alignment file keeps a pane at least 160 pixels tall (scaled with the display). When the
files need more height than the window has, the part of the view between the reference and the
ideogram scrolls; the menu, scale bar, reference and ideogram stay in place, and a scrollbar
appears at the right edge of the plot. Drag it or click above or below its thumb, use the mouse
wheel over it, or hold `SHIFT` and use the wheel or `PAGE_DOWN` / `PAGE_UP` anywhere. An image
saved from the window shows the page as it is scrolled; headless output never scrolls. A small
downward arrow sits in the middle of the foot of the lowest track (or alignment pane, with no tracks)
when that is in view. It becomes a tab when the pointer is near the foot: drag it down to make that track taller and run the page on below
the window, or up to make it shorter again.

Drag the line between two regions to make one column wider. Drag the line between two alignment
files, or between the lowest alignment file and the first track, to make one taller and the other
shorter. The data keeps its scale: a wider column shows more bases around the
same centre, and a taller pane shows more rows of reads at the same height. Double-click a line
to make the sizes equal again. The [`region-width`]({{ site.baseurl }}/guide/commands.html#region-width)
and [`bam-height`]({{ site.baseurl }}/guide/commands.html#bam-height) commands set them exactly.

![Two regions side by side]({{ site.baseurl }}/assets/images/v2/regions.png)

## Main menu

The button at the top-left (1).

![The main menu]({{ site.baseurl }}/assets/images/v2/top_menu.png){: width="288" }

| Item | Purpose |
|------|---------|
| **Open file** | **Local file** opens a file browser; **Online file** opens a file from a web address |
| **Go to recent** | Loci and features typed before |
| **Go** | Back, forward, next and previous feature, and sequence search |
| **Close file** | Choose loaded files to close |
| **Undo**, **Redo** | [Undo]({{ site.baseurl }}/guide/commands.html#undo) the last change, or put it back |
| **Tracks** | The [Tracks window](#tracks-panel): the genome, the open files and tracks, and annotation tracks to add |
| **Variants** | The Variants panel — shown once a variant file is open for review |
| **Tools** | The [Tools panel](#tools-panel): count, filter, find, markers, save and sort |
| **Command bar** | Show or hide the command bar |
| **Output** | Text output from tools and commands |
| **Share** | Let people open your files in their web browser, [through a link]({{ site.baseurl }}/guide/sharing.html) |
| **Settings** | The [settings dialog]({{ site.baseurl }}/guide/settings.html) |
| **Help** | What every colour and symbol means, all the commands with examples, hot keys, settings, and a search over them all |

Files can also be dropped onto the window.

### The file browser

**Open file → Local file** opens GW's file browser.

- **Shortcuts** along the top jump to Home, Desktop, Documents and the folder GW downloads to.
  The path buttons below them go to any parent folder; `#` lets you type a path
- Folders are marked with a folder icon. Double-click a folder to enter it, or a file to open it.
  `Ctrl`-click and `Shift`-click select several files
- Only the file types GW recognises are listed, including two-part extensions such as `.vcf.gz`
  and `.bed.gz`. Tick **All files** to list everything, or pick a single type from the list
  beside it
- Files and folders whose name starts with a dot are hidden; tick **Hidden files** to show them
- A path or URL can be typed in the box at the bottom

If you open a file whose name GW does not recognise, it asks what kind of file it is —
alignments, VCF, BCF, BED, GFF3, GTF, bigWig, bigBed, PAF or a reference FASTA — and reads it as
that type for the rest of the session.

## Quick display options

The second button (2) holds switches for what is drawn.

![The display options menu]({{ site.baseurl }}/assets/images/v2/view_menu.png){: width="289" }

- **Tick boxes** — alignments, coverage, indels, mismatches, edges, soft-clips, base
  modifications, the cursor line, template-length y-axis, expanded tracks, log2 coverage and
  amino-acid translation
- **Sort** — group reads by strand, haplotype, pair orientation, first-in-pair strand, read order,
  the supplementary, duplicate or split-read status, or the read group (`RG`) and other tags of the reads
- **Hide** — duplicates, secondary or supplementary reads, MAPQ 0 reads; **Clear filters** removes
  them. Alignment files and tracks are listed below: ticked ones are hidden
- **Link** — draw lines between reads of a structural variant, or all read pairs
- **Refresh** — reset the view, including filters

## Tools panel

**Main menu → Tools**. Each section opens to a small form. The `D` button docks the panel to the
right of the window, where it shares the dock with the popups and the Variants table.

![The Tools panel]({{ site.baseurl }}/assets/images/v2/tools.png){: width="272" }

| Section | Purpose |
|---------|---------|
| **Count** | Count reads in view, optionally matching an expression; copy the table as TSV |
| **Filter** | Build and apply read filters |
| **Find read** | Highlight reads by name |
| **Introns** | Toggle the splice-junction track |
| **Markers & ROI** | Add, visit and clear markers and regions of interest. Type a position, or press **Select on plot** and click the plot to place a marker, or **Drag on plot** and drag across it to mark a region of interest (`ESC` cancels). Pick a region of interest's **Colour** before adding it; **Theme colour** goes back to the theme's |
| **Save** | Save a PNG, SVG or PDF image, the visible alignments (BAM/SAM), or the session |
| **Sort** | Group reads (strand, haplotype, pair orientation, read group or any tag) and sort by the base at a position |

## Tracks panel

**Main menu → Tracks** opens the Tracks window. **Visible tracks** lists every loaded file: move
files up or down, set panel heights, show a BAM header, switch on the intron track, hide a file
with the eye button, or close it. **Fit** / **Scroll** on a track sets how it shows more feature
rows than fit ([Scrolling tracks]({{ site.baseurl }}/guide/tracks.html#scrolling-tracks)).
Below, under **Add tracks**, choose the genome and filter the lists: annotation tracks for the
genome are grouped as in the UCSC Genome Browser; tick one to add it
([Browsing tracks]({{ site.baseurl }}/guide/remote.html#browsing-tracks)).

![The track manager]({{ site.baseurl }}/assets/images/v2/track_manager.png)

## Popups

Click a read to open its popup: SAM fields, tags, and the sequence around the clicked base. The
buttons in the title bar go to the mate, add the mate as a new region, find the read's other
alignments, or copy the record as SAM. Popups stay open while you browse.

![Read popup with the sequence around the clicked base]({{ site.baseurl }}/assets/images/v2/read_popup.png)

Click the coverage for per-base counts, or a track feature for its fields.

The coverage popup counts the reads in the coverage plot, so those hidden by a filter are left out. The depth is the
reads with a base there, and each base is a percentage of it. Reads with a deletion there are not part of the
depth: deletions, and insertions just before the base, are percentages of the depth and deletions together. In a
view too large to load reads only the depth is shown, estimated from the index beyond `max-view`.

![Coverage popup]({{ site.baseurl }}/assets/images/v2/coverage_popup.png){: width="489" }

### Docked popups

Popups open as floating windows by default. Docked, they sit on the right, one window for each
kind: **Read info**, **Coverage**,
**Track info**, **Sequence** and **Amino acids**. The windows stack under the Tools panel, and
the plot narrows to make room. Each window shows one popup at a time. A new popup is shown as it
opens, and the drop-down at the top switches back to earlier ones (`2/3` is the second of three
opened). **Close all** closes every popup of that kind, and the close button closes the one
shown. Drag the dock's left edge to make it wider, and click the arrow in a title to collapse its window.

Press `D` in a floating popup's title bar to dock that kind, and `D` in a docked window's title
bar to undock it again: each popup becomes a window of its own that you can move. Set
`dock_windows` in **Settings → General** (or the `[general]` section of `.gw.ini`) to `true` to
start with Tools, the Variants table, the Circos plot and every popup docked, or `false` (the
default) to start with them all floating. When GW starts with a variant file (`-v`), the Variants
table and Circos plot are docked either way: press `D` in the title bar, or use `dock off`, to float them.

## Command bar

The command bar (11) runs along the bottom of the window. Press `/` or click it to type; a list of
every command appears and narrows as you type (ticks mark switches that are on).
For a command that sets something, the bar also says what it is now, e.g. `mods` *currently on*, or
`set ylim` *saved as 50*. Hide the bar from
**Main menu → Command bar**; output appears in **Main menu → Output**.

![The command bar with its command list]({{ site.baseurl }}/assets/images/v2/command_bar.png){: width="560" }

`↑` / `↓` step through command history. See
[Commands]({{ site.baseurl }}/guide/commands.html) for the full list.

## Messages

When something goes wrong, such as a file that cannot be opened, a message appears above the command
bar for a few seconds. Click it to close it sooner. Some have a button that helps, such as **Try again** or
**Open reference**. The answer to a command you typed is in **Main menu → Output** instead.

## Choosing a reference genome

When GW starts without a reference, a **Reference genome** chooser opens: pick a configured or
online genome, filter the list, or open a local FASTA.

If you have used GW before, a **Previous session...** button sits next to Online genomes. It
shows the genome, files and region of your last session, and **Open** reopens them. GW saves the session
when it closes, unless nothing was open, so closing the chooser without choosing keeps the
previous session for next time. A session restores the view you left: the tiled page or the
variant open in the alignment view, the selected variant file, hidden files and tracks, and track
heights you set by dragging or with `track-height`.

![The reference genome chooser]({{ site.baseurl }}/assets/images/v2/genome_chooser.png){: width="540" }

Starting with `gw --wait` opens an empty window with no chooser, for when GW is driven by another
program.
