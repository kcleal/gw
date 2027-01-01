//
// GW's help text, and its terminal output. See help.h for the format of the manuals
//
#include "help.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <ostream>
#include <sstream>
#include <unordered_map>

#include "glfw_keys.h"
#include "termcolor.h"

namespace Help {

using C = Category;

const char* categoryName(Category c) {
    switch (c) {
        case C::Navigate: return "Moving around";
        case C::Reads: return "Finding and filtering reads";
        case C::Display: return "What is drawn";
        case C::Layout: return "Layout";
        case C::Tracks: return "Tracks and markers";
        case C::Variants: return "Variants";
        case C::Files: return "Files and sessions";
        case C::General: return "General";
    }
    return "";
}

const std::vector<Category>& categories() {
    static const std::vector<Category> all = {C::Navigate, C::Reads, C::Display, C::Layout, C::Tracks, C::Variants, C::Files, C::General};
    return all;
}

const std::vector<Command>& commands() {
    static const std::vector<Command> all = {

    // ---------------------------------------------------------------- Moving around

    {"[locus]", "locus", "", "Go to a place, gene or feature: just type it, e.g. 'chr1:1-20000'", C::Navigate, Unlisted, R"(
Type a chromosome, a position, a range, or the name of a gene or feature. Names are looked for in the open tracks. In hg38, hg19 and T2T-CHM13, genes are found without a track too.
> chr1
> chr1:10000
> chr1:1-20000
> TERT
)"},
    {"add", "", "region(s)?", "Add a view of another region beside the current one", C::Navigate, BasicMenu, R"(
The new region goes on the right. Several can be given at once. Without a region, the active one is opened a second time.
> add chr1:1-20000
> add chr2
> add 30000-31000      # on the chromosome of the active region
> add                  # a second view of the active region
)"},
    {"back", "", "", "Go back through the places visited", C::Navigate, RunsNow, R"(
Works like a web browser. Panning and zooming are part of the visit to a place, so 'back' returns to where the view was left. ALT + LEFT does the same.
)"},
    {"forward", "", "", "Go forward again after 'back'", C::Navigate, RunsNow, R"(
ALT + RIGHT does the same.
)"},
    {"goto", "", "region/feature", "Go to a region, gene or feature", C::Navigate, NoFlags, R"(
Moves the current region. Names are looked for in every open track, then among the genes GW knows in hg38, hg19 and T2T-CHM13. The word 'goto' can be left out, k and mb stand for thousands and millions, and without a chromosome the present one is used.
> goto chr1
> goto chr1:1-20000
> goto chr1:1.5mb-1.6mb
> goto 15,000      # on the present chromosome, at the present zoom
> goto TERT      # a gene, or a feature of an open track
)"},
    {"mate", "", "", "Go to the mate of the selected read", C::Navigate, RunsNow | BasicMenu, R"(
Click a read first. 'mate add' opens the mate in a new region instead of moving this one. The reads are scrolled if the mate is stacked out of view.
> mate
> mate add
)"},
    {"mate add", "", "", "Show the mate of the selected read in a new region", C::Navigate, RunsNow | BasicMenu, R"(
Click a read first.
)"},
    {"motif", "", "sequence", "Find a sequence in the reference genome", C::Navigate, NoFlags, R"(
Matches on either strand are drawn as a track, in regions of up to 5 Mb. If none is in view, the view moves to the next one. IUPAC codes stand for several bases, e.g. W is A or T.
> motif GAATTC
> motif CCWGG
> motif next     # or 'motif prev'
> motif off      # remove the tracks
)"},
    {"next-feature", "", "track?", "Go to the next feature of a track", C::Navigate, RunsNow, R"(
The feature is centred in the selected region, which keeps its size unless the feature is longer. The transcripts of a gene count as one feature. After the last feature of a chromosome comes the first of the next. The first track shown is used unless an index or name is given. CTRL + F does the same (CMD on a Mac).
> next-feature
> next-feature 1       # the second track
> next-feature genes
)"},
    {"prev-feature", "", "track?", "Go to the previous feature of a track", C::Navigate, RunsNow, R"(
As 'next-feature', the other way. CTRL + B does the same (CMD on a Mac).
> prev-feature
> prev-feature genes
)"},
    {"online", "", "genome?", "Links to online genome browsers for this region", C::Navigate, BasicMenu, R"(
A genome tag may be needed if GW does not know the genome.
> online hg38
)"},
    {"sync-regions", "", "on/off?", "Pan and zoom all regions together", C::Navigate, NoFlags, R"(
When on, moving or zooming one region moves every other region by the same distance and zooms it by the same factor, so side-by-side views stay lined up, e.g. a tumour and normal sample, or the two ends of a rearrangement. A jump to another chromosome is not followed.
> sync-regions        # toggle
> sync-regions on
)"},

    // ---------------------------------------------------------------- Finding and filtering reads

    {"count", "", "expression?", "Count the reads in each region", C::Reads, RunsNow | BasicMenu, R"(
A summary is printed for each region on the screen. A filter expression counts only the reads that match; see 'filter'.
> count
> count flag & 2
> count flag & proper-pair
)"},
    {"filter", "", "expression", "Show only the reads that match an expression", C::Reads, BasicMenu, R"(
An expression is '{property} {operation} {value}'. The filters in use are shown in the command bar while 'filter' is typed.
> filter mapq >= 20
> filter flag & 2048
> filter seq contains TTAGGG
# Numeric properties
+ mapq | Mapping quality
+ flag | Bit flag
+ ~flag | Bit-wise NOT flag
+ tlen | Template length
+ abs-tlen | Absolute template length
+ pos | Alignment start position
+ ref-end | Alignment end position
+ soft-clips | The longer of the left and right soft-clips
+ pnext | Position of the mate
+ seq-len | Sequence length
- tags | NM, CM, FI, HO, MQ, SM, TC, UQ, AS, HP
# Text properties
+ name | Read name
+ rname | Chromosome name
+ rnext | Chromosome name of the mate
+ cigar | CIGAR string
+ seq | Read sequence
+ seq-rc | Reverse complement of the read sequence
- tags | RG, BC, BX, RX, LB, MD, MI, PU, SA, MC
# Operations
- == | Equal to; also '=' or 'eq'
- != | Not equal to; also 'ne'
- > >= < <= | Compare numbers; also gt, ge, lt, le
- contains | The text contains this
- omit | The text does not contain this
- at | For SA tags: a split alignment at a chromosome, point or interval
# Flags by name
+ paired | Paired-end read
+ proper-pair | Both reads of the pair align as expected
+ unmapped | The read is not aligned
+ munmap | The mate is not aligned
+ reverse | Reverse strand
+ mreverse | The mate is on the reverse strand
+ read1 | First read of the pair
+ read2 | Second read of the pair
+ secondary | Secondary alignment
+ duplicate | Marked as a duplicate
+ supplementary | Supplementary alignment
# Pair patterns
> filter pattern == del      # deletion-like
> filter pattern == inv_f    # inversion, both reads forward
> filter pattern == inv_r    # inversion, both reads reverse
> filter pattern != tra      # translocation
# Split reads and missing values
All alignments of a read are kept if any of them matches 'sa at'.
> filter soft-clips >= 30
> filter sa at chr1
> filter sa at chr1:1-20000
> filter SA == none          # only reads with no SA tag
# Combining expressions
Use all 'and', or all 'or'.
> filter mapq >= 20 and mapq < 30
> filter mapq >= 20 or flag & supplementary
# Only some panels
Rows are alignment files and columns are regions, counted from 0.
> filter mapq > 0 [:, 0]     # all files, first region
> filter mapq > 0 [0, :]     # first file, all regions
> filter mapq > 0 [1, -1]    # second file, last region
)"},
    {"find", "f", "read name?", "Highlight all alignments of a read", C::Reads, BasicMenu, R"(
Alignments with the same name get an outline. Without a name, the selected read is used. The name of a gene or feature goes there, as 'goto' does.
> find
> find D00360:18:H8VC6ADXX:1:1107:5538:24033
)"},
    {"header", "", "names?", "Print the header of the current alignment file", C::Reads, NoFlags, R"(
'header names' prints only the SQ lines.
> header
> header names
)"},
    {"remove-filter", "", "expression?", "Remove one filter, leaving the others in place", C::Reads, NoFlags, R"(
Without an expression, the last filter added is removed.
> remove-filter
> remove-filter mapq > 0
)"},
    {"sam", "", "> file?", "Print the selected read, or save it to a file", C::Reads, RunsNow | BasicMenu, R"(
Click a read first.
> sam
> sam > single_read.sam      # a new file, with the header
> sam >> collection.bam      # add to an unsorted file, .bam or .sam
)"},
    {"sort", "", "group/position", "Sort reads into groups, by the base at a position, or both", C::Reads, BasicMenu, R"(
A group sorts every region shown. A position sorts the regions that contain it; 'pos' is the middle of the active region, where 'centre-line' draws its line.
+ strand | Forward and reverse
+ hap | Haplotype (HP tag)
+ orientation | Pair orientation
+ first-strand | Strand of the first read in the pair
+ read-order | First or second in the pair
+ supplementary | Supplementary alignments
+ duplicate | Duplicates
+ split | Reads with a supplementary alignment
+ tag XX | The value of a tag, such as RG for the read group; 'sort RG' also works
+ pangenome | Haplotypes worked out by the Pangenome window, for reads without HP tags
+ none | Back to the usual order
> sort pos              # the base at the centre line
> sort hap
> sort 6400234         # by the base at this position
> sort strand 120000   # by strand, then position
> sort hap 120000
> sort tag RG            # by read group, named by sample
> sort tag RX pos        # by UMI, then the base at the centre line
A tag gives each value a group, numbers in order, with reads that lack it last. If there are too many values for the rows, the commonest get a group and the others share one. Decimals are rounded to two figures.
Sorting by position puts reads soft-clipped at that position on top, grouped by their clipped sequence, so reads with the same clip sit together. The S key sorts at the pointer.
)"},
    {"tags", "", "", "Print all the tags of the selected read", C::Reads, RunsNow | BasicMenu, ""},

    // ---------------------------------------------------------------- What is drawn

    {"alignments", "", "on/off?", "Show or hide alignments", C::Display, RunsNow | BasicMenu, ""},
    {"centre-line", "center-line", "on/off?", "Show or hide a line down the middle of each region", C::Display, RunsNow, R"(
Zoomed in far enough to see bases, two lines frame the centre base. This lasts for the session; the tick box in the display menu also saves it.
> centre-line
> centre-line on
)"},
    {"colour", "color", "name + colour", "Set the colour of one part of the plot", C::Display, NoFlags, R"(
Give a name from the list, then a colour: a common name such as red, #RRGGBB, #RRGGBBAA, or red, green and blue from 0 to 255, with alpha before them if there are four numbers. Tracks are named by index. Settings has a colour editor that does the same.
> colour fcNormal red
> colour fcNormal #ff0000
> colour fcNormal 255 0 0
> colour fcNormal 255 255 0 0    # alpha first
> colour track0 255 0 200 0      # the first track in green
# Background and menus
+ bgPaint | Background
+ bgMenu | Menu background
+ fcAccent | Accent of the menus and dialogs
# Reads
+ fcNormal | Normal reads
+ fcDel | Deletion-pattern pairs
+ fcDup | Duplication-pattern pairs
+ fcInvF | Inversion-pattern pairs, both reads forward
+ fcInvR | Inversion-pattern pairs, both reads reverse
+ fcTra | Translocation-pattern pairs
+ fcIns | Insertions
+ fcSoftClip | Soft-clips when zoomed out
+ fcDelDot | Dot marking a large deletion when zoomed out
+ lcGap | Line across a gap within a read
Add 0 to a read colour for reads with mapping quality 0: fcNormal0, fcDel0, fcDup0, fcInvF0, fcInvR0, fcTra0, fcSoftClip0.
# Read outlines
+ ecMateUnmapped | Reads whose mate is unmapped
+ ecSplit | Split reads
+ ecSelected | Selected reads
# Bases
+ fcA | Base A, in the reference and mismatches
+ fcT | Base T
+ fcC | Base C
+ fcG | Base G
+ fcN | Base N
+ fc5mc | 5-Methylcytosine
+ fc5hmc | 5-Hydroxymethylcytosine
+ fcOther | Other base modifications
+ fcUnmod | Bases called as unmodified
+ fcSelectedBase | Column of the selected reference base
+ fcSelectedCodon | Codon of the selected base
+ lcSelectedBase | Outline of the selected base and codon
+ lcCodonTick | Codon boundaries
# Coverage, tracks and markers
+ fcCoverage | Coverage
+ fcTrack | Tracks
+ fcBigWig | BigWig signal
+ fcMarkers | Markers
# Lines and text
+ lcCoverage | Outline of coverage
+ lcJoins | Joins
+ lcLightJoins | Lighter joins
+ lcGTFJoins | Joins within genes
+ lcLabel | Label outlines
+ lcBright | Bright edges
+ tcDel | Deletion sizes
+ tcIns | Insertion sizes
+ tcLabels | Labels
+ tcBackground | Text background
)"},
    {"colour-by", "color-by", "tag/off", "Colour reads by the value of a tag", C::Display, NoFlags, R"(
Each value gets its own colour. Whole numbers 1, 2, 3... take the colours in order, so haplotypes HP 1 and 2 are always blue and orange. Other values, such as read groups and cell barcodes, are given one of 12 colours. Tags are case-sensitive, but hp is taken for HP if that is what the reads have. Reads without the tag keep their usual colour, and reads with mapping quality 0 stay faint.
> colour-by HP     # haplotype
> colour-by RG     # read group
> colour-by off
)"},
    {"cov", "", "on/off/maximum?", "Show or hide coverage, or cap its scale", C::Display, RunsNow | BasicMenu, R"(
> cov          # show or hide
> cov off
> cov 100      # the scale stops at 100
)"},
    {"edges", "", "on/off?", "Show or hide outlines on split reads and reads with an unmapped mate", C::Display, RunsNow | BasicMenu, ""},
    {"expand-ins", "", "position?", "Open an insertion as a gap showing each read's inserted bases", C::Display, NoFlags, R"(
The position is the reference base the insertion follows, numbered as on the ruler. Several insertions can be open at once. Click the marker above a gap, or the gap outside the reads, to close it. In a read's details, click an insertion in the CIGAR or sequence to open or close it.
> expand-ins                # list the open insertions
> expand-ins chr1:10352     # open or close the one after this base
> expand-ins 10352          # the same, on the current chromosome
> expand-ins clear          # close them all
)"},
    {"indel-length", "", "length", "Label indels at least this long with their size", C::Display, BasicMenu, R"(
> indel-length 30
)"},
    {"indels", "insertions ins", "on/off?", "Show or hide small indels", C::Display, RunsNow | BasicMenu, R"(
These are insertions, and the cuts that mark deletions too small to show as a gap. Indels of 'indel-length' or longer are always shown.
)"},
    {"labels", "", "on/off?", "Show or hide the names of files and tracks", C::Display, RunsNow, ""},
    {"line", "", "on/off?", "Show or hide a vertical line at the pointer", C::Display, RunsNow | BasicMenu, ""},
    {"link", "", "none/sv/all", "Put the alignments of a read or pair on one row, joined by a line", C::Display, BasicMenu, R"(
Works for read pairs, and for the parts of a split read, including long reads and contigs.
> link sv      # only pairs and split reads that suggest a structural variant
> link all
> link none
)"},
    {"log2-cov", "", "on/off?", "Switch coverage between a linear and a log2 scale", C::Display, RunsNow | BasicMenu, ""},
    {"max-view", "", "size?", "Beyond this region size, show coverage only", C::Display, NoFlags, R"(
Coverage is then estimated from the index and no reads are loaded, so very large views stay quick. The default is 10 Mb; 'off' or 0 removes the limit.
> max-view 10mb
> max-view off
)"},
    {"mismatches", "mm", "on/off?", "Show or hide mismatches with the reference", C::Display, RunsNow | BasicMenu, ""},
    {"mods", "", "on/off?", "Show or hide base modifications (MM/ML tags)", C::Display, RunsNow | BasicMenu, R"(
> mods
> mods on
)"},
    {"soft-clips", "sc", "on/off?", "Show or hide soft-clips", C::Display, RunsNow | BasicMenu, ""},
    {"strand", "", "+/-?", "Choose the strand shown by the reference and translation", C::Display, BasicMenu, R"(
Clicking the triangle by the reference does the same. On the - strand each reference base is drawn as its complement in the same column, read 3' to 5', and the translation is of the - strand. Read right to left it is the reverse complement, e.g. to match soft-clipped bases from an inverted partner. The data are not changed.
> strand       # toggle
> strand -
> strand +
)"},
    {"theme", "", "name", "Switch the colour theme", C::Display, NoFlags, R"(
The themes are igv, dark, slate, tide, frost, okabe and okabe-light, as well as any you have saved. okabe (dark) and okabe-light use colours chosen for colour-blind users.
> theme igv
> theme okabe
)"},
    {"tlen-y", "", "on/off?", "Place paired reads by template length", C::Display, RunsNow | BasicMenu, R"(
The height of a read then shows how far apart its pair is. For paired-end reads only.
)"},
    {"translate", "", "on/off/frame/...", "Show amino acids under the reference, in three frames", C::Display, NoFlags, R"(
Click a frame's lane to pick it and show its amino acids.
> translate              # show or hide
> translate frame 1
> translate frame 1,3    # several frames
> translate strand -     # same as 'strand -'
> translate code 1       # NCBI genetic code (only 1 so far)
)"},
    {"translate_code", "", "number", "Set the NCBI genetic code used for translation", C::Display, NoFlags, R"(
The same as 'translate code'. Only code 1 is available so far.
> translate_code 1
)"},
    {"translate_frame", "", "1-3", "Pick the translation frames that show amino acids", C::Display, NoFlags, R"(
The same as 'translate frame'.
> translate_frame 1,3
)"},
    {"translate_strand", "", "+/-", "Set the strand that is translated", C::Display, NoFlags, R"(
The same as 'strand'.
> translate_strand -
)"},

    // ---------------------------------------------------------------- Layout

    {"bam-fit", "", "file? mode?", "Fit all reads into an alignment pane, or scroll", C::Layout, NoFlags, R"(
- scroll | Rows keep a readable height and deeper reads are scrolled to (the default)
- fit | Rows shrink to show the whole pileup, down to one device pixel per row. Deeper reads still scroll, and a shallow pileup keeps its normal row height
Fit is not used for very large regions (low_memory) or with 'tlen-y'.
> bam-fit                # list files and their mode
> bam-fit 0              # switch the first file
> bam-fit 1 fit
> bam-fit all scroll
)"},
    {"bam-height", "", "file? share?", "Resize the alignment panes", C::Layout, NoFlags, R"(
With an index, that file gets the given share of the height and the others divide the rest as they are now. A list gives every file a relative height. Reads keep their height, so a taller pane shows more rows. The lines between panes can also be dragged; double-click one to make all panes equal.
> bam-height             # list heights
> bam-height 0 0.7       # the first file takes 70%
> bam-height 2,1         # the first of two is twice as tall
> bam-height equal
)"},
    {"dock", "", "on/off?", "Dock the side panels on the right, or float them", C::Layout, NoFlags, R"(
This applies to Tools, the Variants table, the Circos plot and the info popups, for this session, and to the Pangenome window, which docks under the reads. The dock_windows setting is permanent.
> dock
> dock on
)"},
    {"font-size", "", "number", "Set the text size of labels and the ruler", C::Layout, BasicMenu, R"(
By default it follows the text size set in your desktop's or browser's preferences.
> font-size 20
> font-size auto         # follow the system again
)"},
    {"hide", "", "name/index?", "Hide alignment files or tracks without closing them", C::Layout, NoFlags, R"(
Hidden files and tracks stay open but take no space, and reads of hidden files are not loaded. A splice-junction track is hidden along with its alignment file. Give a name, part of one, or an index; 'name' lists both.
> hide                   # list what is hidden
> hide bam0
> hide genes             # the track with 'genes' in its name
> hide bam1 track0       # several at once
)"},
    {"unhide", "", "name/index?", "Show hidden files or tracks again", C::Layout, NoFlags, R"(
> unhide track0
> unhide                 # show everything
)"},
    {"ideogram", "", "genome/file/off?", "Choose the chromosome bands along the bottom", C::Layout, BasicMenu, R"(
> ideogram               # list the ones built in
> ideogram hg38
> ideogram auto
> ideogram bands.bed
> ideogram off
)"},
    {"move-bam", "", "from to", "Change the order of alignment files", C::Layout, NoFlags, R"(
The first file moves to the place of the second, and the others make room. Each is an index, a name or part of a name.
> move-bam 1 0           # the second file to the top
)"},
    {"move-track", "", "from to", "Change the order of tracks", C::Layout, NoFlags, R"(
The first track moves to the place of the second, and the others make room. Each is an index, a name or part of a name.
> move-track 1 0
> move-track genes 0
)"},
    {"name", "", "bam0/track0 text", "Rename the label of a file or track", C::Layout, BasicMenu, R"(
> name                   # list the current names
> name bam1 Father
> name track0 Genes
)"},
    {"region-width", "", "region? share?", "Resize the region columns", C::Layout, NoFlags, R"(
With an index, that region gets the given share of the width and the others divide the rest as they are now. A list gives every region a relative width. Each keeps its scale and centre, so a wider column shows more bases. The lines between regions can also be dragged; double-click one to make all equal.
> region-width           # list widths
> region-width 0 0.7     # the first region takes 70%
> region-width 2,1,1
> region-width equal
)"},
    {"tab-track-height", "", "share", "Set the share of the window used by all tracks", C::Layout, BasicMenu, R"(
Applies to tracks with no height of their own; 'track-height' sizes a single track.
> tab-track-height 0.25
)"},
    {"track-height", "", "track? share?", "Resize one track, or the alignment panel", C::Layout, BasicMenu, R"(
Shares are of the drawing area: the window without the reference row and the bottom slider. Alignments take whatever the tracks leave, so sizing one resizes the other. The lines between tracks can also be dragged.
> track-height                   # list heights
> track-height alignments 0.5
> track-height 0 0.2             # the first track
> track-height introns 0.15      # a track by name
)"},
    {"ylim", "", "rows", "Set the number of rows of reads", C::Layout, BasicMenu, R"(
Deeper reads are scrolled to.
> ylim 100
)"},

    // ---------------------------------------------------------------- Tracks and markers

    {"clear-markers", "", "", "Remove all markers", C::Tracks, NoFlags, ""},
    {"clear-roi", "", "", "Remove all regions of interest", C::Tracks, NoFlags, ""},
    {"expand-tracks", "", "on/off?", "Show overlapping features on separate rows, or together", C::Tracks, RunsNow | BasicMenu, ""},
    {"introns", "", "style? file?", "Show splice junctions from the reads of a file", C::Tracks, NoFlags, R"(
Junctions come from the reads loaded, and nearby ends on the same strand are merged into one. Colour and thickness show the number of reads, from 1 to 30 or more. Bars point in the direction of the strand. 'introns sashimi' draws arcs with read counts instead: forward-strand above the line, reverse below. The track is empty when the view is too large for reads to be loaded.
> introns              # show or hide, first file
> introns 1            # second file
> introns sashimi
> introns bars 1
# Settings
> set splice_cluster_eps 5    # merge junction ends this close (bp)
> set min_junction_reads 10   # reads needed to draw a junction
)"},
    {"marker", "", "region?", "Mark a position or region with triangles", C::Tracks, NoFlags, R"(
Without a position, the middle of the active region is marked, where 'centre-line' draws its line. Markers stay in place when you move elsewhere.
> marker                  # the middle of the active region
> marker 15,000            # on the chromosome of the active region
> marker chr1:15000
> marker chr1:15000-20000
> marker chr1 15000 20000
)"},
    {"min-junction-reads", "", "number", "Set the reads needed to draw a splice junction", C::Tracks, BasicMenu, R"(
Used by 'introns'.
> min-junction-reads 10
)"},
    {"remove-marker", "", "position?", "Remove one marker", C::Tracks, NoFlags, R"(
Without a position, the marker nearest the middle of the active region is removed, if one is in view.
> remove-marker
> remove-marker chr1:15000
> remove-marker chr1 15000
)"},
    {"remove-roi", "", "region?", "Remove one region of interest", C::Tracks, NoFlags, R"(
Without a region, the one nearest the middle of the active region is removed, if one is in view.
> remove-roi
> remove-roi chr1:1-20000
)"},
    {"roi", "", "region? name? colour?", "Highlight a region of interest on its own track", C::Tracks, NoFlags, R"(
Without a region, the one in view is used. A name may follow, and last a colour as #RRGGBB or #RRGGBBAA.
> roi
> roi chr1:1-20000
> roi 15000-15200          # on the chromosome of the active region
> roi chr1:1-20000 promoter #2E86DE
)"},
    {"track-labels", "", "track? fields?", "Choose the fields shown as labels on a track", C::Tracks, NoFlags, R"(
Works for VCF/BCF, GFF3, GTF and bigBed tracks. Fields are separated by commas.
- VCF/BCF | INFO:KEY, FORMAT:KEY (first sample), ID, TYPE, REF, ALT, QUAL, FILTER
- GFF3/GTF | Attribute names
- bigBed | Column names
> track-labels                            # list tracks and their fields
> track-labels 0                          # the fields the first track offers
> track-labels 0 INFO:SVTYPE,INFO:SVLEN
> track-labels genes gene_name,gene_biotype
> track-labels 0 auto                     # back to the default
The track_label_parser_rules setting, or --track-labels, sets the default for every track of a format.
)"},
    {"track-scale", "", "track? scale?", "Set the scale of a bigWig or bedGraph track", C::Tracks, NoFlags, R"(
The number at the top of the track is the top of its scale. Click it to change the scale there.
- auto | Each region follows the values in it (the default)
- regions | One scale for the track in every region, from the values in view
- shared | One scale for all the tracks set to shared, in every region
- 10 | A fixed scale from 0 to 10. Give two numbers for the bottom and the top
Values that run off a fixed scale are capped with a line at the edge of the track. Use 'all' in place of a track for every bigWig and bedGraph.
> track-scale                    # list tracks and their scale
> track-scale 0 10
> track-scale 0 -5 5
> track-scale all shared
> track-scale 0 auto             # back to following the values
)"},
    {"track-scroll", "", "track? mode?", "Fit all rows of a track, or scroll them", C::Tracks, NoFlags, R"(
- fit | Rows shrink so that all are shown (the default)
- scroll | Rows keep a readable height, with labels, and the mouse wheel scrolls them
> track-scroll                   # list tracks and their mode
> track-scroll 0                 # switch the first track
> track-scroll genes scroll
)"},

    // ---------------------------------------------------------------- Variants

    {"circos", "", "on/off/chroms/...", "Show the variant file as a Circos plot", C::Variants, NoFlags, R"(
It docks under the Variants table and follows the table's filters.
Zoom with the wheel or the magnifier buttons; the target button zooms to the region in the alignment view.
> circos                       # open or close
> circos chroms chr1,chr2      # kept for files opened later
> circos chroms main           # or all, autosomes, variants, default
> circos clusters 500kb        # only regions with variants; those closer than this are one cluster
> circos clusters off
> circos coverage on           # a ring of read depth from the alignment files
)"},
    {"grid", "", "width x height", "Set how many variant images are shown at once", C::Variants, BasicMenu, R"(
> grid 8x8     # 64 images
)"},
    {"next-unlabelled", "next-unlabeled", "", "Go to the next variant you have not labelled", C::Variants, RunsNow, R"(
It looks down the Variants table from the variant shown, in the table's order and with its filters, then once more from the top. A variant counts as labelled when it was given a label by hand, here or in the label file loaded. N does the same.
)"},
    {"next-variant", "", "", "Go to the next variant, or page of images", C::Variants, RunsNow, R"(
The variants come in the order of the Variants table, with its filters and its sort. Pages of images are always in the order of the file. CTRL + RIGHT does the same (CMD on a Mac).
)"},
    {"prev-variant", "", "", "Go to the previous variant, or page of images", C::Variants, RunsNow, R"(
As 'next-variant', the other way. CTRL + LEFT does the same (CMD on a Mac).
)"},
    {"pangenome", "", "on/off/file?", "Compare your haplotypes with a pangenome", C::Variants, NoFlags, R"(
Opens a window with a row for each haplotype of the sample, its variants, and how much of a pangenome has them. The haplotypes come from HP tags or, without them, are the likeliest by the reads and the pangenome. Works for long and short reads.
On each row are the assembly most like it, the share of SNVs and SVs the two have in common, and how many of its variants are not in the pangenome. Click a variant for its reads and the assemblies with it.
The HPRC minigraph-cactus graph on the open genome (GRCh38 or CHM13) is streamed. Any other VCF with genotypes will do, compressed with bgzip and indexed with 'tabix -p vcf': from vg deconstruct, or a phased panel.
> pangenome                    # open or close
> pangenome graph.vcf.gz       # use this file or URL
> pangenome default            # back to the HPRC graph
> pangenome hap HG00438#1      # compare with this assembly; 'none' stops
> pangenome colour type        # colour variants as in the reads
> pangenome colour differences # colour what is not shared, as it starts
> pangenome haplotypes 4       # draw up to so many, 2 to 8, for a polyploid without HP tags; needs long reads
> pangenome next               # the dialog on the next variant; or 'prev'
> pangenome dock off           # float the window; it starts docked under the reads
> pangenome options on         # the row of options in the window
Options changed in the window are kept for the next run; those set by a command are not. With the pangenome read, clicking an insertion in a read, or a variant of a VCF track, tells how many of the assemblies have it.
# The graph
> pangenome graph on           # under the haplotypes; 'only', without them
> pangenome variants off       # hide the haplotypes and show the graph
> pangenome support on         # count the reads on the paths at each site
> pangenome paths haplotypes   # where reads have HP tags, the path most reads of each haplotype are on
> pangenome paths all          # every path a read is on
> pangenome alleles 4          # paths off the reference drawn at each site
> pangenome ends both          # a curve at both ends of a path; or 'one'
> pangenome min-support 2      # reads a path needs to count as supported; 'auto' is 1 in 20 of those across it
> pangenome align              # the dialog on the largest path in view that reads are on; clicking a path does the same
)"},
    {"tiles", "", "on/off?", "Switch between variant images and the alignment view", C::Variants, BasicMenu, R"(
Needs a variant file opened as images, e.g. with 'load tiled variants.vcf'. TAB does the same.
> tiles
> tiles on
)"},
    {"var", "v", "fields?", "Print the selected variant, or some of its fields", C::Variants, BasicMenu, R"(
The fields are chrom, pos, id, ref, alt, qual, filter, info and format.
> var
> var pos
> var info.SU                  # one key from INFO
> var chrom pos info.SU
> var format.SU
> var format[samp1].SU         # for one sample
CTRL + R repeats the last command, to save typing it for each variant.
)"},

    // ---------------------------------------------------------------- Files and sessions

    {"load", "", "type? file?", "Open alignments, tracks, variants, a session or an ideogram", C::Files, BasicMenu, R"(
The type is worked out from the file name unless given. Without a file, one can be chosen from a list.
> load reads.bam               # or .cram
> load repeats.bed
> load variants.vcf
> load session.ini             # a saved session
> load view.gw.zip                # a bundle, see 'export-bundle'
# Give the type
> load bam a.bam
> load track a.bed
> load tiled a.vcf             # variants as images
> load ideogram a.bed
# Other formats
> load signal.bedgraph         # .bedgraph, .bdg, or .gz with a tabix index
> load copy_number.seg         # copy number, one row per sample
> load links.bedpe             # paired regions, drawn as arcs
> load hg38.2bit               # a genome, converted once to FASTA
# Remote files
http(s), ftp, sftp, scp, s3 and gs addresses work. Sign-in details go in Settings, Remote access.
> load sftp://host/data/a.bed
> load s3://bucket/a.bam
VCF, BCF and BED files open as tracks or as images, as set by vcf_as_tracks and bed_as_tracks in Settings.
BAM, CRAM, BCF and compressed VCF, GFF and GTF files need an index beside them. GW offers to build a missing one.
)"},
    {"build-index", "", "file", "Make the index of a file that has none", C::Files, NoFlags, R"(
Works for BAM, CRAM and BCF, and for VCF, GFF, GTF and BED compressed with bgzip. The file must be sorted by position. An index that is already there is not replaced.
> build-index reads.bam
> build-index "my variants.vcf.gz"
The file opens when its index is ready. From the command line, --build-index does the same for all the files given.
)"},
    {"remove", "rm", "name/index", "Close a region, file, track or ideogram", C::Files, BasicMenu, R"(
A number alone is a region. A file or track can be given by its whole name.
> remove 0             # the first region
> remove genes.bed
> remove bam1          # the second alignment file
> remove track2        # the third track
> remove ideogram
)"},
    {"save", "", "file", "Save reads, an image, the session or the labels", C::Files, BasicMenu, R"(
The file name's ending chooses what is saved.
- .bam .cram .sam | The reads in the regions shown
- .png .pdf .svg | An image of the view, as 'snapshot'
- .ini | The session, to open again later
- .tsv .txt | The variant labels
- .gw.zip | A bundle of the view and its data, see 'export-bundle'
> save reads.bam
> save reads.bam [0, 1]        # first file, second region
> save view.pdf
> save session.ini
> save labels.tsv
Filters apply when saving reads. Reads are written in order, and once each if regions overlap. Files whose headers do not agree may not combine well.
)"},
    {"snapshot", "s", "file?", "Save an image of the window", C::Files, BasicMenu, R"(
Saves a .png, .pdf or .svg. Without a name it is 'chrom_start_end.png', or 'index_start_end.png' for variant images.
> snapshot
> snapshot my_image.png
# Names from a variant
With a VCF or BCF open and one variant in view, fields in curly brackets are filled in: chrom, pos, id, ref, alt, qual, filter, info and format.
> snapshot {pos}_{qual}.png
> snapshot {info.SU}.png
> snapshot {format[samp1].SU}.png
CTRL + R repeats the last command, to save typing it for each variant.
)"},
    {"share", "", "network/local/follow/stop? no-encryption/off?", "Let people open your files in their web browser, with a link", C::Files, RunsNow, R"(
On its own it opens the Share window, also in the main menu, where you choose the files and who can connect. Viewers need only a browser: each gets a GW of their own that reads the parts of the files it needs from yours, and starts at the view you have open. The files are read only.
+ network | Share every open file with other computers on your network
+ network no-encryption | The same with a plain http link: no warning in the browser, but others on the network could read the data, and GW is slow in Safari
+ local | Share only with this computer
+ follow | While sharing: people with the link see this window, and what you do in it, until 'share follow off'. Menus, pop-ups and your mouse pointer are shown too. Each can look around on their own at any time and come back
+ stop | Stop sharing. The link no longer works
A link for the network is encrypted. The first time, each browser warns that it can not check who runs the link, as no authority can vouch for a computer on a private network. In the browser, choose Advanced or Show Details, then continue. 'Local' in the Share window, or 'share local', gives a link for this computer with no warning. The Advanced tab of the Share window lets you choose a certificate from a recognised authority, which avoids the warning for everyone.

Anyone with the link can see and copy the data. On a server, share without a window:
- gw hg38 -b your.bam --serve-network | Print a link for other computers on your network, and wait. Over SSH, it also prints what to do if a firewall is in the way
- gw hg38 -b your.bam --serve-local | Only this computer can connect, or yours through an SSH tunnel
- --port 8090 | Use this port
With GW_NO_ENCRYPTION=1 in the environment, network links are plain http. With GW_SHARE_PASSWORD set to a password, people must enter it to open the link; in the Share window, set one in the Advanced tab.
)"},
    {"export-bundle", "", "file? all? pad=N? no-mates?", "Save the view and the data in it as one file, to send to someone", C::Files, BasicMenu, R"(
On its own it opens the Export bundle window, also in the main menu, where you choose the files. The other person drops the .gw.zip file on GW, or on the web version of GW at kcleal.github.io/gw/app, and sees what you see. In a browser the file stays on their computer.
+ all | The places of every variant in the open variant files, rather than the view
+ pad=N | Also this many bases on each side. The usual is 1000
+ no-mates | Leave out mates and split parts of the reads that are somewhere else
> export-bundle view.gw.zip
> export-bundle calls.gw.zip all pad=500
> load view.gw.zip
The bundle has the reads, variants, tracks, reference and labels of these places, and the regions, theme, filters and other settings of the view. Moving elsewhere shows nothing, and N for the reference.

It is a zip file of ordinary BAM, VCF, BED and FASTA files, so other programs can read them too.

Anyone who has the file can read the data, with the names of the samples. Command lines and comments are taken out of BAM headers.
)"},
    {"web-link", "", "", "Copy a link that opens this view in the online GW", C::Files, RunsNow, R"(
For data that is already on the web, at https:// addresses. The link has the genome, files, regions, theme, filters, sorting and track scales, and opens in any web browser.

Files on your computer are left out; use 'share' or 'export-bundle' for those. So is any file whose address has a password, a key or a private Share link in it, as anyone with the link could read it. GW lists what was left out.

The website a file is on has to let web pages read it (CORS). GW can not check that, so try the link before you send it.
)"},
    {"view-command", "", "", "Print and copy the command line that opens this view", C::Files, RunsNow, R"(
It has the reference, alignment files, regions, tracks, theme, link mode, filters, intron tracks and colour-by tag, so a view can be shared, scripted, or saved as an image with '-n'.
)"},

    // ---------------------------------------------------------------- General

    {"help", "h man", "command?", "Show this help, or the manual of one command", C::General, RunsNow, R"(
> help
> help filter
> help key         # what the colours and symbols mean
> help hotkeys
)"},
    {"quit", "q", "", "Quit GW", C::General, NoFlags, ""},
    {"undo", "", "", "Undo the last change", C::General, RunsNow, R"(
Covers the view, display options, filters, sorting, markers, regions of interest, opening and closing alignment files and tracks, and their order, names, heights and hiding.

Panning, zooming and dragging are not recorded, except for a jump made on the chromosome at the bottom of the window or a selection on the scale bar. Opening variant files, colours and the Settings dialog can not be undone.
)"},
    {"redo", "", "", "Redo the last change that was undone", C::General, RunsNow, ""},
    {"refresh", "r", "", "Remove all filters and draw again", C::General, RunsNow | BasicMenu, ""},
    {"set", "", "setting? value?", "Change a setting and save it", C::General, NoFlags, R"(
The same as changing it in the Settings window: it applies now, and is kept in .gw.ini for next time. Commands such as 'ylim' last only until GW closes. The saved value is shown beside what you type. For settings that are on or off, 'on' and 'off' also work. Saved settings are not changed back by 'undo'.
> set                      # list every setting and its value
> set ylim 100
> set mouse_wheel scroll
> set labels PASS,FAIL
)"},
    {"settings", "general genomes interaction labelling navigation tracks thresholds keymap", "", "Open Settings", C::General, RunsNow, R"(
The name of a page opens Settings there: general, genomes, interaction, labelling, navigation, tracks, thresholds or keymap.
> settings
> thresholds
)"},
    };
    return all;
}

static std::string lower(std::string s) {
    for (auto& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}

const Command* findCommand(const std::string& text) {
    static const std::unordered_map<std::string, const Command*> index = [] {
        std::unordered_map<std::string, const Command*> m;
        for (const auto& c : commands()) {
            m.emplace(c.name, &c);
            std::istringstream names(c.aliases);
            for (std::string alias; names >> alias;) m.emplace(alias, &c);
        }
        return m;
    }();
    std::istringstream words(lower(text));
    std::string first, second;
    words >> first >> second;
    if (!second.empty()) {
        auto two = index.find(first + " " + second);
        if (two != index.end()) return two->second;
    }
    auto one = index.find(first);
    return one == index.end() ? nullptr : one->second;
}

static std::vector<const char*> namesWhere(bool (*wanted)(const Command&)) {
    std::vector<const char*> names;
    for (const auto& c : commands()) if (wanted(c)) names.push_back(c.name);
    std::sort(names.begin(), names.end(), [](const char* a, const char* b) { return std::strcmp(a, b) < 0; });
    return names;
}

const std::vector<const char*>& listedCommands() {
    static const auto names = namesWhere([](const Command& c) { return !(c.flags & Unlisted); });
    return names;
}

const std::vector<const char*>& basicCommands() {
    // Drawn upwards from the command box, so the first name is the lowest
    static const auto names = [] {
        auto n = namesWhere([](const Command& c) { return (c.flags & BasicMenu) != 0; });
        std::reverse(n.begin(), n.end());
        return n;
    }();
    return names;
}

bool runsNow(const std::string& name) {
    const Command* c = findCommand(name);
    return c && c->name == name && (c->flags & RunsNow);
}

static std::string trimmed(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t");
    return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}

std::vector<ManualLine> parseManual(const char* manual) {
    std::vector<ManualLine> lines;
    std::istringstream in(manual);
    bool joining = false;  // the last line was prose, so prose that follows continues it
    for (std::string raw; std::getline(in, raw);) {
        const std::string line = trimmed(raw);
        if (line.empty()) {
            if (!lines.empty() && lines.back().kind != ManualLine::Gap) lines.push_back({ManualLine::Gap, "", ""});
            joining = false;
        } else if (line.compare(0, 2, "# ") == 0) {
            lines.push_back({ManualLine::Heading, line.substr(2), ""});
            joining = false;
        } else if (line.compare(0, 2, "- ") == 0 || line.compare(0, 2, "+ ") == 0) {
            const size_t bar = line.find(" | ");
            lines.push_back({ManualLine::Term, trimmed(line.substr(2, bar == std::string::npos ? bar : bar - 2)),
                             bar == std::string::npos ? "" : trimmed(line.substr(bar + 3)), line[0] == '+'});
            joining = false;
        } else if (line.compare(0, 2, "> ") == 0) {
            const std::string body = line.substr(2);
            const size_t note = body.find(" # ");  // a colour such as #2E86DE is not a comment
            lines.push_back({ManualLine::Example, trimmed(body.substr(0, note)),
                             note == std::string::npos ? "" : trimmed(body.substr(note + 3))});
            joining = false;
        } else if (joining) {
            lines.back().text += " " + line;
        } else {
            lines.push_back({ManualLine::Text, line, ""});
            joining = true;
        }
    }
    while (!lines.empty() && lines.back().kind == ManualLine::Gap) lines.pop_back();
    return lines;
}

std::string startOf(const Command& c, const std::string& argument) {
    std::string text = c.name;
    if (!argument.empty()) return text + " " + argument + " ";
    return c.args[0] ? text + " " : text;
}

// ---------------------------------------------------------------- Hot keys

const std::vector<HotKey>& hotKeys() {
    using O = Themes::IniOptions;
    static const std::vector<HotKey> all = {
        {C::Navigate, "Scroll left", "{}", &O::scroll_left},
        {C::Navigate, "Scroll right", "{}", &O::scroll_right},
        {C::Navigate, "Scroll reads down", "{}, CTRL + ]", &O::scroll_down},
        {C::Navigate, "Scroll reads up", "{}, CTRL + [", &O::scroll_up},
        {C::Navigate, "Scroll the page", "SHIFT + PAGE_DOWN / PAGE_UP, SHIFT + wheel", nullptr},
        {C::Navigate, "Zoom in", "{}", &O::zoom_in},
        {C::Navigate, "Zoom out", "{}", &O::zoom_out},
        {C::Navigate, "Zoom, or scroll the reads (mouse_wheel setting)", "wheel; CTRL + wheel always zooms", nullptr},
        {C::Navigate, "Zoom to the pointer", "CTRL + LEFT_MOUSE", nullptr},
        {C::Navigate, "Back / forward through places visited", "ALT + LEFT / RIGHT", nullptr},
        {C::Navigate, "Next / previous feature of a track", "CTRL/CMD + F / B", nullptr},
        {C::Navigate, "Next region view", "{}", &O::next_region_view},
        {C::Navigate, "Previous region view", "{}", &O::previous_region_view},
        {C::Reads, "Sort at the pointer", "S", nullptr},
        {C::Reads, "Highlight all alignments of the selected read", "{}", &O::find_alignments},
        {C::Display, "Cycle link mode", "{}", &O::cycle_link_mode},
        {C::Layout, "Fewer / more rows of reads (ylim)", "CTRL + - / =", nullptr},
        {C::Layout, "Resize the window", "SHIFT + ARROW_KEY", nullptr},
        {C::Variants, "Next / previous variant, or page of images", "CTRL/CMD + RIGHT / LEFT", nullptr},
        {C::Variants, "Next variant without a label", "N", nullptr},
        {C::Variants, "Switch between images and alignments", "TAB", nullptr},
        {C::Variants, "Label the variant", "1 - 9", nullptr},
        {C::General, "Type a command", "/", nullptr},
        {C::General, "Repeat the last command", "CTRL + {}", &O::repeat_command},
        {C::General, "Undo / redo", "CTRL/CMD + Z, with SHIFT to redo", nullptr},
        {C::General, "Close the front window", "ESCAPE", nullptr},
    };
    return all;
}

std::string keyName(int glfwKey) {
    std::unordered_map<std::string, int> table;
    Keys::getKeyTable(table);
    for (const auto& k : table) if (k.second == glfwKey) return k.first;
    return "?";
}

std::string keyText(const HotKey& key, const Themes::IniOptions& opts) {
    std::string text = key.keys;
    const size_t at = text.find("{}");
    if (at != std::string::npos && key.binding) text.replace(at, 2, keyName(opts.*key.binding));
    return text;
}

// ---------------------------------------------------------------- Settings

const std::vector<Setting>& settings() {
    static const std::vector<Setting> all = {
        {"General", "theme", "Choose a built-in or saved custom theme", "Appearance", "Theme"},
        {"General", "ui_scale", "Scale of the interface: auto grows it, and the space around things, in a large window; or a number from 0.5 to 4", "Appearance", "Interface scale"},
        {"General", "system_font_size", "Follow the text size set in your desktop's or browser's preferences [true, false]", "Appearance", "Follow system text size"},
        {"General", "font_size", "Font size. Setting it turns system_font_size off", "Appearance", "Text size"},
        {"General", "font", "Font name, used from the next start", "Appearance", "Font (next start)"},
        {"General", "dimensions", "Starting window size in pixels (width x height), used from the next start", "Window and panels", "Window size (next start)"},
        {"General", "dock_windows", "Dock Tools, Variants and the info popups (read, coverage, track, sequence) on the right [true, false]. With -v, Variants always starts docked", "Window and panels", "Dock side panels"},
        {"General", "hide_icons", "Hide the buttons on the plot until the mouse is near, without the small arrows that mark where they are [true, false]", "Window and panels", "Hide buttons until near"},
        {"General", "data_labels", "Show the names of files and tracks [true, false]", "Plot", "File and track names"},
        {"General", "scale_bar", "Show scale bars [true, false]", "Plot", "Scale bars"},
        {"General", "centre_line", "Draw a line down the middle of each region; zoomed in, it frames the centre base [true, false]", "Plot", "Centre line"},
        {"General", "translation_code", "NCBI genetic code used for translation (1 is the default)", "Plot", "Genetic code"},
        {"General", "scroll_speed", "Scrolling speed (higher is faster)", "Moving around", "Scroll speed"},
        {"General", "pad", "Bases of padding added around a region", "Moving around", "Padding around region (bp)"},
        {"General", "split_view_size", "Structural variants larger than this are drawn as two regions", "Moving around", "Split variants over (bp)"},
        {"General", "ylim", "Number of rows of reads shown", "Reads", "Rows of reads"},
        {"General", "read_y_gap", "Vertical gap between rows of reads", "Reads", "Gap between rows"},
        {"General", "link", "Link reads by [none, sv, all]", "Reads", "Link reads"},
        {"General", "indel_length", "Indels at least this long are labelled with their size", "Reads", "Label indels from (bp)"},
        {"General", "coverage", "Show coverage [true, false]", "Coverage", "Show coverage"},
        {"General", "log2_cov", "Log2 scale for coverage [true, false]", "Coverage", "Log2 scale"},
        {"General", "mods", "Show base modifications [true, false]", "Base modifications", "Show modifications"},
        {"General", "mods_qual_threshold", "Show modifications with a probability above this [0-255]", "Base modifications", "Minimum probability (0-255)"},
        {"General", "mods_unmodified", "Experimental: also draw bases called as unmodified, in their own colour", "Base modifications", "Show unmodified bases"},
        {"General", "tabix_track_height", "Share of the window used by tracks", "Tracks", "Share of window (0-1)"},
        {"General", "expand_tracks", "Show overlapping track features on separate rows [true, false]", "Tracks", "Overlaps on separate rows"},
        {"General", "track_label_parser_rules", "Fields used as labels, by track format, e.g. GTF:gene_name;GFF3:Name", "Tracks", "Feature label fields"},
        {"General", "sv_arcs", "Draw arcs instead of blocks on VCF/BCF tracks [true, false]", "Tracks", "Variants as arcs"},
        {"General", "min_junction_reads", "Reads needed to draw a splice junction", "Splice junctions", "Reads needed"},
        {"General", "splice_cluster_eps", "Splice junction ends this close (bp) are merged", "Splice junctions", "Merge ends within (bp)"},
        {"General", "threads", "Number of threads for reading files, used from the next start", "Files", "Threads (next start)"},
        {"General", "session_file", "Where the session is saved and restored from", "Files", "Session file"},
        {"View thresholds", "soft_clip", "Soft-clips are shown in regions up to this size (bp)"},
        {"View thresholds", "small_indel", "Small indels are shown in regions up to this size (bp)"},
        {"View thresholds", "snp", "Mismatches are shown in regions up to this size (bp)"},
        {"View thresholds", "mod", "Base modifications are shown in regions up to this size (bp)"},
        {"View thresholds", "edge_highlights", "Read outlines are shown in regions up to this size (bp)"},
        {"View thresholds", "variant_distance", "Variants longer than this (bp) are left out of VCF/BCF tracks"},
        {"View thresholds", "low_memory", "Reads are not kept in memory for regions above this size (bp)"},
        {"View thresholds", "max_view", "Regions longer than this (bp) show coverage only, estimated from the index, and no reads (default 10 Mb); 0 is off"},
        {"Navigation", "mouse_wheel", "What the mouse wheel does: zoom in and out, or scroll the reads, track or page under the pointer (CTRL + wheel then zooms) [zoom, scroll]"},
        {"Navigation", "scroll_right", "Key to scroll right"},
        {"Navigation", "scroll_left", "Key to scroll left"},
        {"Navigation", "scroll_up", "Key to scroll the reads up"},
        {"Navigation", "scroll_down", "Key to scroll the reads down"},
        {"Navigation", "zoom_out", "Key to zoom out"},
        {"Navigation", "zoom_in", "Key to zoom in"},
        {"Interaction", "cycle_link_mode", "Key to cycle link mode (none, sv, all)"},
        {"Interaction", "find_alignments", "Key to highlight all alignments of the selected read"},
        {"Interaction", "repeat_command", "Key that, with CTRL, repeats the last command"},
        {"Interaction", "vcf_as_tracks", "Open dropped VCF/BCF files as tracks instead of images [true, false]"},
        {"Interaction", "bed_as_tracks", "Open dropped BED files as tracks instead of images [true, false]"},
        {"Labelling", "number", "Number of variant images shown at once, e.g. 3x3"},
        {"Labelling", "labels", "Labels to choose from, separated by commas"},
        {"Labelling", "parse_label", "Field of the variant file read as the label, e.g. filter, qual or info.SU"},
    };
    return all;
}

const Setting* findSetting(const std::string& key) {
    std::string name = lower(key);
    std::replace(name.begin(), name.end(), '-', '_');
    for (const auto& s : settings()) if (name == s.key) return &s;
    return nullptr;
}

const char* settingSummary(const std::string& key) {
    const Setting* s = findSetting(key);
    return s ? s->summary : nullptr;
}

// ---------------------------------------------------------------- Colours and symbols

const std::vector<Symbol>& symbols() {
    using G = Glyph;
    using namespace Themes;
    static const char *reads = "Reads", *gaps = "Within reads", *mods = "Base modifications", *cov = "Coverage",
                      *ref = "Reference and translation", *tracks = "Tracks", *variants = "Variants", *marks = "Markers and lines";
    static const std::vector<Symbol> all = {
        {reads, G::Read, fcNormal, "Read on the forward strand: the point shows its direction"},
        {reads, G::ReadReverse, fcNormal, "Read on the reverse strand"},
        {reads, G::ReadFaint, fcNormal0, "Faint: mapping quality 0, so it may belong elsewhere"},
        {reads, G::Read, fcDel, "Deletion pattern: the pair faces inwards but does not fit the library's insert size"},
        {reads, G::Read, fcDup, "Duplication pattern: the pair faces outwards"},
        {reads, G::Read, fcInvF, "Inversion pattern: both reads forward"},
        {reads, G::ReadReverse, fcInvR, "Inversion pattern: both reads reverse"},
        {reads, G::ReadMateColour, -1, "Translocation pattern: the mate is on another chromosome, which sets the colour"},
        {reads, G::ReadTagColours, -1, "After 'colour-by': a colour for each value of a tag"},
        {reads, G::EdgeSplit, ecSplit, "Outline: split read, with another part aligned elsewhere"},
        {reads, G::EdgeMateUnmapped, ecMateUnmapped, "Outline: the mate is unmapped"},
        {reads, G::EdgeSelected, ecSelected, "Outline: the selected read"},
        {reads, G::LinkedReads, fcNormal, "Line: alignments of the same read or pair ('link')"},

        {gaps, G::Mismatch, -1, "Mismatches: the base that differs from the reference. Paler is lower base quality"},
        {gaps, G::DeletionGap, lcGap, "Gap: a deletion, or an intron in RNA. The number is its size in bases"},
        {gaps, G::DeletionCut, fcNormal, "Thin cut: a deletion too small to draw as a gap"},
        {gaps, G::DeletionDot, fcDelDot, "Dot: a large deletion, seen zoomed out"},
        {gaps, G::InsertionBar, fcIns, "Insertion"},
        {gaps, G::InsertionText, fcIns, "Longer insertion, with its size in bases"},
        {gaps, G::SoftClip, fcSoftClip, "Soft-clip, zoomed out: the end of the read that does not align here"},
        {gaps, G::SoftClipBases, -1, "Soft-clip, zoomed in: its bases"},

        {mods, G::ModTop, fc5mc, "5mC, in the top third of the read. Fainter is less certain"},
        {mods, G::ModMiddle, fcOther, "Other modifications, in the middle"},
        {mods, G::ModBottom, fc5hmc, "5hmC, in the bottom third"},
        {mods, G::ModUnmodified, fcUnmod, "Called as unmodified (mods_unmodified setting)"},

        {cov, G::Coverage, fcCoverage, "Read depth. The number at the top left is the top of the scale"},
        {cov, G::CoverageMismatch, -1, "Bases that differ from the reference, as tall as their share of the depth"},
        {cov, G::CoverageEstimate, fcCoverage, "'~' by the number: depth estimated from the index, in very large regions"},

        {ref, G::Bases, -1, "Reference bases A, C, G and T"},
        {ref, G::StrandArrow, lcJoins, "The strand shown. Click it to switch"},
        {ref, G::CodonStart, fcCodonStart, "Start codon"},
        {ref, G::CodonStop, fcCodonStop, "Stop codon"},
        {ref, G::CodonSelected, lcSelectedBase, "The codon of the base you clicked"},

        {tracks, G::TrackBlock, fcTrack, "Feature. A point shows its strand"},
        {tracks, G::Gene, fcTrack, "Gene: thick blocks are coding, thin blocks are untranslated, lines are introns"},
        {tracks, G::GeneChevrons, lcGTFJoins, "Chevrons: the direction of the gene"},
        {tracks, G::Signal, fcBigWig, "Signal, such as bigWig or bedGraph"},
        {tracks, G::IntronBar, -1, "Splice junction ('introns'): green to orange, and thicker, with more reads"},
        {tracks, G::Sashimi, -1, "Splice junctions as arcs with read counts ('introns sashimi')"},
        {tracks, G::CopyNumber, -1, "Copy number (.seg): blue is loss, red is gain"},

        {variants, G::SvArc, fcT, "Deletion on a VCF track, as an arc or a block"},
        {variants, G::SvArc, fcC, "Duplication on a VCF track"},
        {variants, G::SvArc, fcA, "Inversion on a VCF track"},
        {variants, G::GenotypeHomRef, -1, "Genotype: no copies of the variant"},
        {variants, G::GenotypeHet, -1, "Genotype: one copy. If phased, its place shows the haplotype"},
        {variants, G::GenotypeHomAlt, -1, "Genotype: two copies"},
        {variants, G::GenotypeMissing, -1, "Genotype: missing"},
        {variants, G::TileLabel, -1, "The label of a variant image. Click it to change"},
        {variants, G::TileRelabelled, lcJoins, "Box around an image: its label was changed"},
        {variants, G::TileComment, fcG, "Dot on an image: it has a comment"},
        {variants, G::CircosSwatch, fcDel, "Circos: deletion"},
        {variants, G::CircosSwatch, fcDup, "Circos: duplication"},
        {variants, G::CircosSwatch, fcInvF, "Circos: inversion"},
        {variants, G::CircosSwatch, fcIns, "Circos: insertion"},

        {marks, G::Marker, fcMarkers, "Marker, or the ends of the variant in view"},
        {marks, G::Roi, fcRoi, "Region of interest"},
        {marks, G::CentreLine, lcJoins, "The centre of the region ('centre-line')"},
    };
    return all;
}

bool matches(const std::string& query, std::initializer_list<const char*> texts) {
    std::string all;
    for (const char* t : texts) if (t) (all += lower(t)) += '\n';
    std::istringstream words(lower(query));
    for (std::string w; words >> w;) if (all.find(w) == std::string::npos) return false;
    return true;
}

// ---------------------------------------------------------------- Terminal

// Characters shown, as opposed to bytes
static size_t width(const std::string& s) {
    return (size_t)std::count_if(s.begin(), s.end(), [](unsigned char c) { return (c & 0xC0) != 0x80; });
}

// Prose wrapped to 'columns', each line after the first starting with 'indent' spaces
static void wrapped(std::ostream& out, const std::string& text, size_t indent, size_t columns) {
    std::istringstream words(text);
    size_t at = indent;
    bool first = true;
    for (std::string w; words >> w;) {
        if (!first && at + 1 + width(w) > columns) {
            out << '\n' << std::string(indent, ' ');
            at = indent;
            first = true;
        }
        if (!first) { out << ' '; ++at; }
        out << w;
        at += width(w);
        first = false;
    }
    out << '\n';
}

static std::string padded(const std::string& s, size_t n) {
    return width(s) < n ? s + std::string(n - width(s), ' ') : s + " ";
}

void printHotKeys(const Themes::IniOptions& opts, std::ostream& out) {
    out << termcolor::underline << "\nHot keys" << termcolor::reset << '\n';
    for (const auto& k : hotKeys()) {
        out << padded(k.action, 50) << termcolor::bright_yellow << keyText(k, opts) << termcolor::reset << '\n';
    }
}

void printOverview(const Themes::IniOptions& opts, std::ostream& out) {
    out << termcolor::italic << "\n* Get more help using 'man [COMMAND]' or 'help [COMMAND]'\n"
        << "* 'help key' lists what the colours and symbols mean\n" << termcolor::reset;
    constexpr size_t nameCol = 22, argCol = 24;
    for (Category category : categories()) {
        out << '\n' << termcolor::underline << categoryName(category) << termcolor::reset << '\n';
        for (const auto& c : commands()) {
            if (c.category != category) continue;
            std::string names = c.name;
            std::istringstream aliases(c.aliases);
            for (std::string a; aliases >> a;) if (a.size() < 4) names += ", " + a;  // the short forms
            out << termcolor::green << padded(names, nameCol) << termcolor::reset << padded(c.args, argCol);
            wrapped(out, c.summary, nameCol + argCol, 110);
        }
    }
    printHotKeys(opts, out);
    out << "\nUser guide: " << guideUrl << "\n\n";
}

static void printKey(std::ostream& out) {
    const char* section = "";
    for (const auto& s : symbols()) {
        if (std::strcmp(section, s.section) != 0) {
            section = s.section;
            out << '\n' << termcolor::underline << section << termcolor::reset << '\n';
        }
        out << "    ";
        wrapped(out, s.text, 8, 96);
    }
    out << "\nThe Help window in GW shows each one as it is drawn.\n\n";
}

void printManual(const std::string& topic, std::ostream& out) {
    if (topic == "key") {
        printKey(out);
        return;
    }
    const Command* c = findCommand(topic);
    if (!c) {
        out << termcolor::red << "Error:" << termcolor::reset << " no manual for command " << topic << std::endl;
        return;
    }
    out << '\n' << termcolor::bold << c->name << termcolor::reset << (c->args[0] ? " " : "") << c->args << '\n';
    out << "    ";
    wrapped(out, c->summary, 4, 96);
    if (c->aliases[0] && std::strcmp(c->name, "[locus]") != 0) out << "    Also: " << c->aliases << '\n';
    const auto lines = parseManual(c->manual);
    if (!lines.empty()) out << '\n';
    // Terms, and the comments after examples, line up within each run of them
    size_t column = 0;
    for (size_t i = 0; i < lines.size(); ++i) {
        const auto& l = lines[i];
        if (i == 0 || lines[i - 1].kind != l.kind) {
            column = 0;
            for (size_t j = i; j < lines.size() && lines[j].kind == l.kind; ++j) column = std::max(column, std::min<size_t>(width(lines[j].text), 40));
        }
        const auto before = i ? lines[i - 1].kind : ManualLine::Gap;  // a list or examples end with a blank line
        if (before != l.kind && (before == ManualLine::Term || before == ManualLine::Example) &&
            l.kind != ManualLine::Gap && l.kind != ManualLine::Heading) out << '\n';
        switch (l.kind) {
            case ManualLine::Gap: out << '\n'; break;
            case ManualLine::Heading: out << "\n    " << termcolor::underline << l.text << termcolor::reset << '\n'; break;
            case ManualLine::Text: out << "    "; wrapped(out, l.text, 4, 96); break;
            case ManualLine::Term:
                out << "        " << termcolor::green << padded(l.text, column + 2) << termcolor::reset;
                wrapped(out, l.meaning, 8 + column + 2, 96);
                break;
            case ManualLine::Example:
                out << "        " << (l.meaning.empty() ? l.text : padded(l.text, column + 2) + "# " + l.meaning) << '\n';
                break;
        }
    }
    out << '\n';
}

}  // namespace Help
