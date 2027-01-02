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
| **3** | Region box | The place in view. Click it and type another to go there. The magnifiers beside it zoom out and in |
| **4** | Region buttons | `+` adds a copy of the region as a new column; `x` closes the region |
| **5** | Scale bar and reference | Drag along the scale bar to zoom to a selection. Bases are drawn when zoomed in |
| **6** | Coverage | Read depth. Click it for the count of each base. The number on the left is the top of the scale |
| **7** | Alignments | One row of reads per level. Click a read for its details |
| **8** | Scrollbar | Scroll through the read rows when they do not all fit |
| **9** | Tracks | Annotation tracks. Click a feature for its details; drag the line above to resize |
| **10** | Ideogram | Position on the chromosome. Click the chromosome name to pick another |
| **11** | [Command bar](#command-bar) | Shows the position under the pointer; press `/` to type a command |

Click a file's name to rename it. Click the number on its coverage to fix the top of the scale, and clear the box to
follow the data again.

Faint arrows, such as the `›` beside a name, mark places where buttons open when you point at them.

## Moving around

| To | Do this |
|----|---------|
| Move | Drag the plot, or use `LEFT` / `RIGHT` |
| Zoom | Scroll, use `UP` / `DOWN`, or click the magnifiers (3) |
| Zoom to an interval | Drag along the scale bar (5) |
| Go to a place or gene | Type it in the region box (3), e.g. `chr1:1-20000` or `TP53` |
| Go back, or to the next feature | **Main menu → Go** |
| Find a sequence | **Main menu → Go**, or `motif GAATTC` |
| See several places at once | `+` (4) adds a region beside this one |

Gene names work for hg38, hg19 and T2T-CHM13 without opening a track. All the keys are in
[Hotkeys]({{ site.baseurl }}/guide/hotkeys.html).

![Two regions side by side]({{ site.baseurl }}/assets/images/v2/regions.png)

### Resizing regions and files

- **Drag the line between two regions, or between two files,** to make one larger and the other smaller. Double-click it to
  make them equal. The data keeps its scale: a wider region shows more bases, and a taller file shows more reads.
- **With many files open,** the page scrolls. Use the scroll bar at the right, or hold `SHIFT` and scroll.
- **To make the lowest track taller,** point at the foot of it and drag the tab that appears.

## Main menu

The button at the top-left (1).

![The main menu]({{ site.baseurl }}/assets/images/v2/top_menu.png){: width="380" }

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
| **Share** | Show your data to other people in their web browser, [with a link]({{ site.baseurl }}/guide/sharing.html) |
| **Export bundle** | Save the view and its data [as one file]({{ site.baseurl }}/guide/sharing.html#export-a-bundle) to send to someone |
| **Settings** | The [settings dialog]({{ site.baseurl }}/guide/settings.html) |
| **Help** | The [Help window](#help): every colour and symbol, command, hot key and setting, with a search |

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

![The display options menu]({{ site.baseurl }}/assets/images/v2/view_menu.png){: width="320" }

- **Tick boxes** — alignments, coverage, indels, mismatches, edges, soft-clips, base
  modifications, a line at the cursor or the centre, template-length y-axis, expanded tracks, log2 coverage,
  amino-acid translation, and the [Pangenome window]({{ site.baseurl }}/guide/pangenome.html)
- **Sort** — group reads by strand, haplotype, pair orientation, first-in-pair strand, read order,
  the supplementary, duplicate or split-read status, or the read group (`RG`) and other tags of the reads
- **Hide** — duplicates, secondary or supplementary reads, MAPQ 0 reads; **Clear filters** removes
  them. Alignment files and tracks are listed below: ticked ones are hidden
- **Link** — draw lines between reads of a structural variant, or all read pairs
- **Introns** — draw splice junctions
- **Refresh** — reset the view, including filters

## Tools panel

**Main menu → Tools**. Each section opens to a small form. The `D` button docks the panel to the
right of the window, where it shares the dock with the popups and the Variants table.

![The Tools panel]({{ site.baseurl }}/assets/images/v2/tools.png){: width="265" }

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

It counts reads by base, strand and haplotype (`HP` tag). Click a row to sort the reads by that base. Reads hidden by a filter
are not counted, and deletions are not part of the depth.

![Coverage popup]({{ site.baseurl }}/assets/images/v2/coverage_popup.png){: width="550" }

### Docked popups

Popups float over the plot. Press `D` in the title bar to dock that kind on the right instead, and `D` again to float it. Docked,
each kind has one window: the list at the top goes back to earlier popups, and **Close all** closes them.

To dock everything from the start, tick **Dock side panels** in **Settings → General**. With a variant file (`-v`), the Variants
table and Circos plot start docked either way.

## Command bar

The command bar (11) runs along the bottom of the window. Press `/` or click it to type; a list of
every command appears and narrows as you type (ticks mark switches that are on).
For a command that sets something, the bar also says what it is now, e.g. `mods` *currently on*, or
`set ylim` *saved as 50*. Hide the bar from
**Main menu → Command bar**; output appears in **Main menu → Output**.

![The command bar with its command list]({{ site.baseurl }}/assets/images/v2/command_bar.png){: width="600" }

`↑` / `↓` step through command history. See
[Commands]({{ site.baseurl }}/guide/commands.html) for the full list.

## Help

**Main menu → Help** explains every colour and symbol, in the theme you are using, and lists all the commands, hot keys and
settings. Type in the box at the top to search them. Click a command or setting to put it in the command bar.

![The Help window]({{ site.baseurl }}/assets/images/v2/help.png){: width="520" }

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

![The reference genome chooser]({{ site.baseurl }}/assets/images/v2/genome_chooser.png){: width="445" }

Starting with `gw --wait` opens an empty window with no chooser, for when GW is driven by another
program.
