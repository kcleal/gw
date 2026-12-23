#include <array>
//
// Created by Kez Cleal on 07/12/2022.
// Collection of terminal printing functions
//
#include <climits>
#include <cassert>
#include <filesystem>
#include <htslib/sam.h>
#include <string>
#include <iterator>
#include <limits>
#include <regex>
#include <vector>
#include <unordered_set>

#if !defined(__EMSCRIPTEN__)
    #include <curl/curl.h>
    #include <curl/easy.h>
#endif

#include "htslib/hts.h"
#include "drawing.h"
#include "hts_funcs.h"
#include "plot_manager.h"
#include "segments.h"
#include "ankerl_unordered_dense.h"
#include "termcolor.h"
#include "term_out.h"
#include "themes.h"
#include "gw_version.h"


namespace Term {

    void help(Themes::IniOptions &opts, std::ostream& out) {
        out << termcolor::italic << "\n* Get more help using 'man [COMMAND]' or 'help [COMMAND]'\n" << termcolor::reset;
        out << termcolor::underline << "\nCommand          Modifier        Description                                            \n" << termcolor::reset;
        out << termcolor::green << "[locus]                          " << termcolor::reset << "e.g. 'chr1' or 'chr1:1-20000'\n";
        out << termcolor::green << "add              region(s)       " << termcolor::reset << "Add one or more regions e.g. 'add chr1:1-20000'\n";
        out << termcolor::green << "alignments                       " << termcolor::reset << "Turn display alignments on or off\n";
        out << termcolor::green << "back, forward                    " << termcolor::reset << "Go back or forward through the places visited\n";
        out << termcolor::green << "clear-markers, clear-roi         " << termcolor::reset << "Remove all markers, or all regions of interest\n";
        out << termcolor::green << "circos           on/off/chroms?  " << termcolor::reset << "Circos plot of the variant file e.g. 'circos', 'circos chroms chr1',\n                                 'circos clusters 500kb'\n";
        out << termcolor::green << "colour           name + ARGB     " << termcolor::reset << "Set a colour for a plot component\n";
        out << termcolor::green << "colour-by        tag             " << termcolor::reset << "Colour reads by a tag e.g. 'colour-by HP', 'colour-by off'\n";
        out << termcolor::green << "view-command                     " << termcolor::reset << "Print and copy the gw command line that opens this view\n";
        out << termcolor::green << "sync-regions     on/off?         " << termcolor::reset << "Pan and zoom all regions together\n";
        out << termcolor::green << "count            expression?     " << termcolor::reset << "Count reads. See filter for example expressions'\n";
        out << termcolor::green << "cov              value?          " << termcolor::reset << "Change max coverage value. Use 'cov' to toggle coverage\n";
        out << termcolor::green << "dock             on/off?         " << termcolor::reset << "Dock Tools, Variants, Circos and info popups on the right,\n                                 or float them\n";
        out << termcolor::green << "edges                            " << termcolor::reset << "Toggle edges\n";
        out << termcolor::green << "expand-tracks                    " << termcolor::reset << "Toggle showing expanded tracks\n";
        out << termcolor::green << "filter           expression      " << termcolor::reset << "Examples 'filter mapq > 0', 'filter soft-clips >= 30'\n                                 'filter sa at chr1:1-20000'\n";
        out << termcolor::green << "find, f          qname?          " << termcolor::reset << "To find other alignments from selected read use 'find'\n                                 Or use 'find [QNAME]' to find target read'\n";
        out << termcolor::green << "goto             loci/feature    " << termcolor::reset << "e.g. 'goto chr1:1-20000'. 'goto hTERT' \n";
        out << termcolor::green << "font-size        number          " << termcolor::reset << "Set the font size of labels and the ruler e.g. 'font-size 20'\n";
        out << termcolor::green << "grid             width x height  " << termcolor::reset << "Set the grid size for --variant images 'grid 8x8' \n";
        out << termcolor::green << "header           names?          " << termcolor::reset << "Prints the header of the current bam to terminal\n";
        out << termcolor::green << "hide             bam0/track0     " << termcolor::reset << "Hide alignment files or tracks without closing them\n                                 e.g. 'hide bam1 track0'. Use 'hide' alone to list them\n";
        out << termcolor::green << "ideogram         assembly/file?  " << termcolor::reset << "Show chromosome bands e.g. 'ideogram hg38', 'ideogram auto',\n                                 'ideogram off'. Use 'ideogram' alone to list them\n";
        out << termcolor::green << "indel-length     int             " << termcolor::reset << "Label indels >= length\n";
        out << termcolor::green << "indels, ins                      " << termcolor::reset << "Toggle small indels\n";
        out << termcolor::green << "introns          bam_index?      " << termcolor::reset << "Toggle splice-junction track for a BAM e.g. 'introns 0'\n";
        out << termcolor::green << "labels                           " << termcolor::reset << "Toggle data labels\n";
        out << termcolor::green << "line                             " << termcolor::reset << "Toggle mouse position vertical line\n";
        out << termcolor::green << "link             none/sv/all     " << termcolor::reset << "Switch read-linking 'link all'\n";
        out << termcolor::green << "load             type? file      " << termcolor::reset << "Load bams, tracks, tiles, session file or ideogram\n";
        out << termcolor::green << "log2-cov                         " << termcolor::reset << "Toggle scale coverage by log2\n";
        out << termcolor::green << "marker           region          " << termcolor::reset << "Mark a position or region e.g. 'marker chr1:15000-20000'\n";
        out << termcolor::green << "mate             add?            " << termcolor::reset << "Use 'mate' to navigate to mate-pair, or 'mate add' \n                                 to add a new region with mate \n";
        out << termcolor::green << "mods             on/off?         " << termcolor::reset << "Toggle base modifications (MM/ML tags), or set 'mods on'\n";
        out << termcolor::green << "mismatches, mm                   " << termcolor::reset << "Toggle mismatches\n";
        out << termcolor::green << "motif            sequence        " << termcolor::reset << "Find a sequence in the reference e.g. 'motif GAATTC',\n                                 'motif next', 'motif prev', 'motif off'\n";
        out << termcolor::green << "move-bam         from to         " << termcolor::reset << "Change the order of alignment files e.g. 'move-bam 1 0'\n";
        out << termcolor::green << "move-track       from to         " << termcolor::reset << "Change the order of tracks e.g. 'move-track 1 0'\n";
        out << termcolor::green << "name             bam0/track0 text" << termcolor::reset << "Name a file's data label e.g. 'name bam1 Father'.\n                                 Use 'name' alone to list the current names\n";
        out << termcolor::green << "next-feature     track?          " << termcolor::reset << "Go to the next feature of a track; 'prev-feature' goes back\n";
        out << termcolor::green << "online                           " << termcolor::reset << "Show links to online genome browsers\n";
        out << termcolor::green << "quit, q          -               " << termcolor::reset << "Quit GW\n";
        out << termcolor::green << "redo                             " << termcolor::reset << "Redo the last undone change\n";
        out << termcolor::green << "refresh, r       -               " << termcolor::reset << "Refresh and re-draw the window\n";
        out << termcolor::green << "remove, rm       index           " << termcolor::reset << "Remove a region by index e.g. 'rm 1'. To remove a bam \n                                 use the bam index 'rm bam1', or track 'rm track1'\n";
        out << termcolor::green << "remove-filter    expression      " << termcolor::reset << "Remove one filter e.g. 'remove-filter mapq > 0'\n";
        out << termcolor::green << "remove-marker    chrom:pos       " << termcolor::reset << "Remove one marker\n";
        out << termcolor::green << "remove-roi       region          " << termcolor::reset << "Remove one region of interest\n";
        out << termcolor::green << "roi              region? name?   " << termcolor::reset << "Add a region of interest, with an optional #RRGGBB colour last\n";
        out << termcolor::green << "sam                              " << termcolor::reset << "Print selected read to screen or save to file\n";
        out << termcolor::green << "save             filename        " << termcolor::reset << "Save reads (bam/cram), snapshot (png/pdf/svg), session (ini), or labels (tsv)\n";
        out << termcolor::green << "settings                         " << termcolor::reset << "Open the settings menu'\n";
		out << termcolor::green << "snapshot, s      path?           " << termcolor::reset << "Save current window as image e.g. 's', or 's view.png',\n                                 or vcf columns can be used 's {pos}_{info.SU}.png'\n";
        out << termcolor::green << "soft-clips, sc                   " << termcolor::reset << "Toggle soft-clips\n";
        out << termcolor::green << "bam-fit          index? mode?    " << termcolor::reset << "Fit an alignment pane's rows to its height (autoscale), or\n                                 keep them readable and scroll e.g. 'bam-fit 0 fit'\n";
        out << termcolor::green << "centre-line      on/off?         " << termcolor::reset << "Toggle a line down the middle of each region; zoomed in, it\n                                 frames the centre base\n";
        out << termcolor::green << "expand-ins       chrom:pos?      " << termcolor::reset << "Open an insertion as a gap showing the inserted bases, or\n                                 close it e.g. 'expand-ins chr1:10352', 'expand-ins clear'\n";
        out << termcolor::green << "max-view         size?           " << termcolor::reset << "Beyond this region size show coverage only e.g. 'max-view 10mb',\n                                 or 'max-view off'\n";
        out << termcolor::green << "bam-height       index? number?  " << termcolor::reset << "Resize alignment panes e.g. 'bam-height 0 0.7', '2,1',\n                                 or 'equal'. Use 'bam-height' alone to list heights\n";
        out << termcolor::green << "region-width     index? number?  " << termcolor::reset << "Resize region columns e.g. 'region-width 0 0.7', '2,1',\n                                 or 'equal'. Use 'region-width' alone to list widths\n";
        out << termcolor::green << "sort             strand/hap/pos  " << termcolor::reset << "Sort reads by strand, haplotype, and/or pos\n";
        out << termcolor::green << "strand           +/-?            " << termcolor::reset << "Toggle or set the strand shown: on - the reference is\n                                 complemented and the - strand translated (or click the triangle)\n";
        out << termcolor::green << "tab-track-height number          " << termcolor::reset << "Fraction of the window used by all tabix tracks\n";
        out << termcolor::green << "tags                             " << termcolor::reset << "Print selected sam tags\n";
        out << termcolor::green << "theme            name            " << termcolor::reset << "Switch color theme: igv, dark, slate, tide, frost, okabe or okabe-light (both colour-blind safe)\n";
        out << termcolor::green << "translate        on/off/frame/   " << termcolor::reset << "Toggle translation track. 'translate frame 1-3',\n";
        out << termcolor::green << "                 strand/code     " << termcolor::reset << "'translate strand +/-', 'translate code N'\n";
        out << termcolor::green << "tiles            on/off?         " << termcolor::reset << "Switch between tiled variant images and the alignment view\n";
        out << termcolor::green << "tlen-y                           " << termcolor::reset << "Toggle --tlen-y option\n";
        out << termcolor::green << "track-height     target? number? " << termcolor::reset << "Resize one track or the alignment panel. Use\n                                 'track-height' alone to list current heights\n";
        out << termcolor::green << "track-labels     track? fields?  " << termcolor::reset << "Choose the fields shown as feature labels on a track e.g.\n                                 'track-labels 0 INFO:SVTYPE,INFO:SVLEN', or 'auto' to reset\n";
        out << termcolor::green << "track-scroll     track? mode?    " << termcolor::reset << "Fit a track's rows to its height, or keep them readable\n                                 and scroll e.g. 'track-scroll 0 scroll'\n";
        out << termcolor::green << "undo                             " << termcolor::reset << "Undo the last change to the view, display, filters or layout\n";
        out << termcolor::green << "unhide           bam0/track0?    " << termcolor::reset << "Show hidden files or tracks e.g. 'unhide bam1', or 'unhide' for all\n";
        out << termcolor::green << "var, v           vcf_column?     " << termcolor::reset << "Print variant information e.g. 'var', 'var info',\n                                 or a list of columns 'var pos qual format.SU'\n";
        out << termcolor::green << "ylim             number          " << termcolor::reset << "The maximum y-limit for the image e.g. 'ylim 100'\n";
        out << termcolor::green << "min-junction-reads  number       " << termcolor::reset << "The minimum support for junction/intron drawing e.g. 'min-junction-reads 10'\n";

        out << termcolor::underline << "\nHot keys                      \n" << termcolor::reset;
        out << "scroll left          " << termcolor::bright_yellow; Term::printKeyFromValue(opts.scroll_left, out); out << "\n" << termcolor::reset;
        out << "scroll right         " << termcolor::bright_yellow; Term::printKeyFromValue(opts.scroll_right, out); out << "\n" << termcolor::reset;
        out << "scroll down          " << termcolor::bright_yellow; Term::printKeyFromValue(opts.scroll_down, out); out << ", CTRL + ]\n" << termcolor::reset;
        out << "scroll up            " << termcolor::bright_yellow; Term::printKeyFromValue(opts.scroll_up, out); out << ", CTRL + [\n" << termcolor::reset;
        out << "scroll the page      " << termcolor::bright_yellow; out << "SHIFT + PAGE_DOWN / PAGE_UP, SHIFT + mouse wheel" << "\n" << termcolor::reset;
        out << "zoom in              " << termcolor::bright_yellow; Term::printKeyFromValue(opts.zoom_in, out); out << "\n" << termcolor::reset;
        out << "zoom out             " << termcolor::bright_yellow; Term::printKeyFromValue(opts.zoom_out, out); out << "\n" << termcolor::reset;
        out << "zoom to cursor       " << termcolor::bright_yellow; out << "CTRL + LEFT_MOUSE" << "\n" << termcolor::reset;
        out << "sort at cursor       " << termcolor::bright_yellow; out << "S" << "\n" << termcolor::reset;
        out << "decrease ylim        " << termcolor::bright_yellow; out << "CTRL + KEY_MINUS" << "\n" << termcolor::reset;
        out << "increase ylim        " << termcolor::bright_yellow; out << "CTRL + KEY_EQUALS" << "\n" << termcolor::reset;
        out << "next region view     " << termcolor::bright_yellow; Term::printKeyFromValue(opts.next_region_view, out); out << "\n" << termcolor::reset;
        out << "previous region view " << termcolor::bright_yellow; Term::printKeyFromValue(opts.previous_region_view, out); out << "\n" << termcolor::reset;
        out << "cycle link mode      " << termcolor::bright_yellow; Term::printKeyFromValue(opts.cycle_link_mode, out); out << "\n" << termcolor::reset;
        out << "find all alignments  " << termcolor::bright_yellow; Term::printKeyFromValue(opts.find_alignments, out); out << "\n" << termcolor::reset;
        out << "repeat last command  " << termcolor::bright_yellow; out << "CTRL + "; Term::printKeyFromValue(opts.repeat_command, out); out << "\n" << termcolor::reset;
        out << "undo / redo          " << termcolor::bright_yellow; out << "CTRL/CMD + Z / CTRL/CMD + SHIFT + Z" << "\n" << termcolor::reset;
        out << "resize window        " << termcolor::bright_yellow; out << "SHIFT + ARROW_KEY" << "\n" << termcolor::reset;
        out << "switch viewing mode  " << termcolor::bright_yellow; out << "TAB" << "\n" << termcolor::reset;
        out << "back / forward       " << termcolor::bright_yellow; out << "ALT + LEFT/RIGHT" << "\n" << termcolor::reset;
        out << "next/prev feature    " << termcolor::bright_yellow; out << "CTRL/CMD + F / CTRL/CMD + B" << "\n" << termcolor::reset;
        out << "next/previous variant " << termcolor::bright_yellow; out << "CTRL + LEFT/RIGHT" << "\n" << termcolor::reset;
        out << "label variant        " << termcolor::bright_yellow; out << "1-9" << "\n" << termcolor::reset;

        out << "\n";
    }

    void manuals(std::string &s, std::ostream& out) {
        out << "\nManual for command '" << s << "'\n";
        out << "--------------------"; for (int i=0; i<(int)s.size(); ++i) out << "-"; out << "-\n\n";
        if (s == "[locus]" || s == "locus") {
            out << "    Navigate to a genomic locus.\n        You can use chromosome names or chromosome coordinates.\n    Examples:\n        'chr1:1-20000', 'chr1', 'chr1:10000'\n\n";
        } else if (s == "add") {
            out << "    Add a genomic locus.\n        This will add a new locus to the right-hand-side of your view.\n    Examples:\n        'add chr1:1-20000', 'add chr2'\n\n";
        } else if (s == "alignments") {
            out << "    Toggle alignments.\n        Alignments will be shown or hidden.\n\n";
        } else if (s == "colour" || s == "color") {
            out << "    Set the (alpha, red, green, blue) colour for one of the plot elements.\n"
                   "        Elements are selected by name (see below) and values are in the range [0, 255].\n"
                   "        For example 'colour fcNormal 255 255 0 0' sets face-colour of normal reads to red.\n"
                   "        Also, tracks can be coloured using thier index e.g. 'colour track0 255 0 200 0' sets \n"
                   "        the face-colour of track 0 to green.\n\n"
                   "          track[index]   - Paint for track at index, e.g. track0 or track1 etc\n\n"
                   "          bgPaint        - background paint\n"
                   "          bgMenu         - background of menu\n"
                   "          fcNormal       - face-colour normal reads\n"
                   "          fcDel          - face-colour deletion pattern reads\n"
                   "          fcDup          - face-colour duplication pattern reads\n"
                   "          fcInvF         - face-colour inversion-forward pattern reads (++ pairs)\n"
                   "          fcInvR         - face-colour inversion-reverse pattern reads (-- pairs)\n"
                   "          fcTra          - face-colour translocation pattern reads\n"
                   "          fcIns          - face-colour insertion blocks\n"
                   "          fcSoftClip     - face-colour soft-clips when zoomed-out\n"
                   "          fcA            - face-colour A mismatch\n"
                   "          fcT            - face-colour T mismatch\n"
                   "          fcC            - face-colour C mismatch\n"
                   "          fcG            - face-colour G mismatch\n"
                   "          fcN            - face-colour N mismatch\n"
                   "          fcCoverage     - face-colour coverage track\n"
                   "          fcTrack        - face-colour tracks\n"
                   "          fcBigWig       - face-colour bigWig files\n"
                   "          fcNormal0      - face-colour normal reads with mapq=0\n"
                   "          fcDel0         - face-colour deletion pattern reads with mapq=0\n"
                   "          fcDup0         - face-colour duplication pattern reads with mapq=0\n"
                   "          fcInvF0        - face-colour inversion-forward pattern reads (++ pairs) with mapq=0\n"
                   "          fcInvR0        - face-colour inversion-reverse pattern reads (-- pairs) with mapq=0\n"
                   "          fcTra0         - face-colour translocation pattern reads with mapq=0\n"
                   "          fcSoftClip0    - face-colour soft-clips when zoomed-out with mapq=0\n"
                   "          fcMarkers      - face-colour of markers\n"
                   "          fc5mc          - face-colour of 5-Methylcytosine\n"
                   "          fc5hmc         - face-colour of 5-Hydroxymethylcytosine\n"
                   "          fcOther        - face-colour of other base modifications\n"
                   "          fcUnmod        - face-colour of bases called as unmodified\n"
                   "          fcDelDot       - face-colour of the dot marking a large deletion when zoomed out\n"
                   "          fcAccent       - accent colour of the menus and dialogs\n"
                   "          ecMateUnmapped - edge-colour mate unmapped reads\n"
                   "          ecSplit        - edge-colour split reads\n"
                   "          ecSelected     - edge-colour selected reads\n"
                   "          fcSelectedBase - face-colour of the selected reference base column\n"
                   "          fcSelectedCodon - face-colour of the selected base's codon\n"
                   "          lcSelectedBase - line-colour of the selected base and codon outlines\n"
                   "          lcCodonTick    - line-colour of codon boundary ticks\n"
                   "          lcJoins        - line-colour of joins\n"
                   "          lcCoverage     - line-colour of coverage profile\n"
                   "          lcLightJoins   - line-colour of lighter joins\n"
                   "          lcGTFJoins     - line-colour of joins for GTF/GFF3\n"
                   "          lcLabel        - line-colour of labels\n"
                   "          lcBright       - line-colour of bright edges\n"
                   "          lcGap         - line-colour of within-read gaps\n"
                   "          tcDel          - text-colour of deletions\n"
                   "          tcIns          - text-colour of insertions\n"
                   "          tcLabels       - text-colour of labels\n"
                   "          tcBackground   - text-colour of background\n\n";
        } else if (s == "count") {
            out << "    Count the visible reads in each view.\n        A summary output will be displayed for each view on the screen.\n        Optionally a filter expression may be added to the command. See the man page for 'filter' for mote details\n    Examples:\n        'count', 'count flag & 2', 'count flag & proper-pair' \n\n";
        } else if (s == "cov") {
            out << "    Toggle coverage track.\n        This will turn on/off coverage tracks.\n\n";
        } else if (s == "edges") {
            out << "    Toggle edge highlights.\n        Edge highlights are turned on or off.\n\n";
        } else if (s == "expand-tracks") {
                out << "    Toggle expand-tracks.\n        Features in the tracks panel are expanded so overlapping features can be seen.\n\n";
        } else if (s == "filter") {
            out << "    Filter visible reads.\n"
                         "        Reads can be filtered using an expression '{property} {operation} {value}' (the white-spaces are also needed).\n"
                         "        For example, here are some useful expressions:\n"
                         "            filter mapq >= 20\n"
                         "            filter flag & 2048\n"
                         "            filter seq contains TTAGGG\n\n"
                         "        Properties are interpreted as either Numeric-like or String-like.\n"
                         "        Here are a list of '{property}' values you can use:\n"
                         "        --> 'Numeric' properties:\n"
                         "             mapq       # Mapping quality\n"
                         "             flag       # Bit flag\n"
                         "             ~flag      # Bit-wise NOT flag\n"
                         "             tlen       # Template-length\n"
                         "             abs-tlen   # Absolute template-length\n"
                         "             pos        # Alignment start position\n"
                         "             ref-end    # Alignment end position\n"
                         "             soft-clips # Max left/right soft-clip length on the alignment\n"
                         "             pnext      # Position of mate\n"
                         "             seq-len    # Sequence length\n"
                         "             NM, CM, FI, HO, MQ, SM, TC, UQ, AS, HP  # Bam-tags\n\n"
                         "         --> 'String' properties:\n"
                         "             name       # Read name\n"
                         "             rname      # Chromosome name\n"
                         "             rnext      # Chromosome name of mate\n"
                         "             cigar      # Cigar-string of alignment\n"
                         "             seq        # Sequence of this alignment\n"
                         "             seq-rc     # Reverse-complement sequence of this alignment\n"
                         "             RG, BC, BX, RX, LB, MD, MI, PU, SA, MC  # Bam-tags\n\n"
                         "        SA tags also support a location-style operator:\n"
                         "            at         # Matches reads with an SA alignment at a chrom / point / interval\n\n"
                         "        Numeric types can be combined with operators:\n"
                         "            ==         # Equal to; or use '=' or 'eq'\n"
                         "            !=         # Not equal to; or 'ne'\n"
                         "            >          # Greater than; gt\n"
                         "            <          # Less than; lt\n"
                         "            >=         # Greater-or-equal; ge\n"
                         "            <=         # Less-or-equal; le\n\n"
                         "        String typed can be combined with operators:\n"
                         "            ==         # Equal to; or use '=' or 'eq'\n"
                         "            !=         # Not equal to; or 'ne'\n"
                         "            contains   # String contains substring\n"
                         "            omit       # Removes read if string contains substring\n\n"
                         "        If you want to filter using missing values, you can use 'none' or '', e.g:\n"
                         "            filter SA == none  # Only reads with no SA tag are kept\n\n"
                         "        Special filter examples:\n"
                         "            filter soft-clips >= 30\n"
                         "            filter sa at chr1\n"
                         "            filter sa at chr1:20000\n"
                         "            filter sa at chr1:1-20000\n"
                         "        For 'sa at ...' filters, all alignments from the same read are kept if any alignment from that read matches.\n\n"
                         "        Reads can be filtered on their mapping orientation/pattern e.g:\n"
                         "            filter pattern == del    # deletion-like pattern\n"
                         "            filter pattern == inv_f  # inversion-forward, both reads +\n"
                         "            filter pattern == inv_r  # inversion-reverse, both reads -\n"
                         "            filter pattern != tra    # translocation\n\n"
                         "        Bitwise flags can also be applied with named values:\n"
                         "            paired, proper-pair, unmapped, munmap, reverse, mreverse, read1, read2, secondary, dup, supplementary\n\n"
                         "            filter paired\n"
                         "            filter read1\n\n"
                         "        Expressions can be chained together providing all expressions are 'AND' or 'OR' blocks:\n"
                         "            filter mapq >= 20 and mapq < 30\n"
                         "            filter mapq >= 20 or flag & supplementary\n\n"
                         "        Finally, you can apply filters to specific panels using array indexing notation:\n"
                         "            filter mapq > 0 [:, 0]   # All rows, column 0 (all bams, first region only)\n"
                         "            filter mapq > 0 [0, :]   # Row 0, all columns (the first bam only, all regions)\n"
                         "            filter mapq > 0 [1, -1]  # Row 1, last column\n\n";
        } else if (s == "find" || s == "f") {
            out << "    Find a read with name.\n        All alignments with the same name will be highlighted with a black border\n    Examples:\n        'find D00360:18:H8VC6ADXX:1:1107:5538:24033'\n\n";
        } else if (s == "goto") {
            out << "    Navigate to a locus or track feature.\n        This moves the current region to a new view point. You can specify a genome locus, or a feature name from one of the loaded tracks\n    Examples:\n        'goto chr1'   \n        'goto hTERT'   # this will search all tracks for an entry called 'hTERT' \n\n";
        } else if (s == "back" || s == "forward") {
            out << "    Go back or forward through the places visited.\n"
                   "        Works like a web browser. Panning and zooming are part of the visit to a place, so 'back'\n"
                   "        returns to where the view was left. ALT + LEFT and ALT + RIGHT do the same.\n\n";
        } else if (s == "next-feature" || s == "prev-feature") {
            out << "    Go to the next or previous feature of a track.\n"
                   "        The feature is centred in the selected region, which keeps its size unless the feature is\n"
                   "        longer. The transcripts of a gene count as one feature. After the last feature of a\n"
                   "        chromosome comes the first of the next chromosome. The first track shown is used unless\n"
                   "        an index or name is given. CTRL + F and CTRL + B do the same (CMD on a Mac).\n"
                   "    Examples:\n        'next-feature'\n        'next-feature 1'       # the second track\n        'prev-feature genes'\n\n";
        } else if (s == "motif") {
            out << "    Find a sequence in the reference genome.\n"
                   "        Matches on either strand are drawn as a track, in regions of up to 5 Mb. If none is in view,\n"
                   "        the view moves to the next one. IUPAC codes stand for several bases, e.g. W is A or T.\n"
                   "    Examples:\n        'motif GAATTC'\n        'motif CCWGG'\n        'motif next'   # or 'motif prev'\n        'motif off'    # remove the tracks\n\n";
        } else if (s == "marker") {
            out << "    Add a marker.\n        Markers stay on the plot when you move elsewhere.\n    Examples:\n        'marker chr1:15000-20000'\n        'marker chr1 15000 20000'\n\n";
        } else if (s == "remove-marker") {
            out << "    Remove one marker.\n    Examples:\n        'remove-marker chr1:15000'\n        'remove-marker chr1 15000'\n\n";
        } else if (s == "clear-markers") {
            out << "    Remove all markers.\n\n";
        } else if (s == "remove-roi") {
            out << "    Remove one region of interest.\n    Examples:\n        'remove-roi chr1:1-20000'\n\n";
        } else if (s == "clear-roi") {
            out << "    Remove all regions of interest.\n\n";
        } else if (s == "remove-filter") {
            out << "    Remove one filter, leaving the others in place.\n    Examples:\n        'remove-filter mapq > 0'\n\n";
        } else if (s == "move-bam" || s == "move-track") {
            out << "    Change the order of alignment files or tracks.\n        The one at the first index moves to the second; the others make room.\n"
                   "    Examples:\n        'move-bam 1 0'     # move the second alignment file to the top\n        'move-track 1 0'\n\n";
        } else if (s == "grid") {
            out << "    Set the grid size.\n        Set the number of images displayed in a grid when using --variant option\n    Examples:\n        'grid 8x8'   # this will display 64 image tiles\n\n";
        } else if (s == "header") {
            out << "    Prints the header of the current selected bam to the terminal.\n"
                   "    Using 'header names' will only print the SQ lines of the header\n\n";
        } else if (s == "hide" || s == "unhide") {
            out << "    Hide or show alignment files and tracks.\n"
                   "        Hidden files and tracks stay open, but take no space in the view. Reads of hidden\n"
                   "        files are not loaded. A splice-junction track is hidden along with its bam.\n"
                   "        Use 'hide' alone to list what is hidden, 'unhide' alone to show everything,\n"
                   "        and 'name' to list indexes.\n"
                   "    Examples:\n"
                   "        'hide bam0'           # hide the first bam\n"
                   "        'hide bam1 track0'    # several can be given\n"
                   "        'unhide track0'\n"
                   "        'unhide'              # show everything again\n\n";
        } else if (s == "undo" || s == "redo") {
            out << "    Undo the last change, or redo the last change that was undone.\n"
                   "        Covers the view, display options, filters, sorting, markers, regions of interest,\n"
                   "        opening and closing alignment files and tracks, and their order, names, heights and\n"
                   "        hiding. Panning, zooming and dragging are not recorded, except for a jump made on the chromosome at the bottom\n"
                   "        of the window or a selection on the scale bar.\n"
                   "        Variant files, colours, labels and the Settings dialog can not be undone.\n\n";
        } else if (s == "indel-length") {
            out << "    Set the minimum indel-length.\n        Indels (gaps in alignments) will be labelled with text if they have length >= 'indel-length'\n    Examples:\n        'indel-length 30'\n\n";
        } else if (s == "indels" || s == "insertions" || s == "ins") {
            out << "    Toggle small indels.\n        Insertions, and the cuts that mark deletions too small to show as a gap, are\n"
                   "        turned on or off. Indels of 'indel-length' or longer are always shown. 'insertions'\n"
                   "        and 'ins' do the same.\n\n";
        } else if (s == "sync-regions") {
            out << "    Pan and zoom all regions together.\n"
                   "        When on, moving or zooming one region (with the keys, a drag or the\n"
                   "        mouse wheel) moves every other region by the same distance and zooms\n"
                   "        it by the same factor, so side-by-side views stay lined up, e.g. a\n"
                   "        tumour and normal sample or the two ends of a rearrangement.\n"
                   "        A jump to another chromosome is not followed.\n\n"
                   "    Examples:\n"
                   "        'sync-regions'       # toggle\n"
                   "        'sync-regions on'\n\n";
        } else if (s == "view-command") {
            out << "    Print the gw command line that opens the current view, and copy it.\n"
                   "        The command has the reference, alignment files, regions, tracks, theme,\n"
                   "        link mode, read filters, intron tracks and colour-by tag, so the view can\n"
                   "        be shared, scripted or saved as an image with '-n'.\n\n"
                   "    Example:\n"
                   "        'view-command'\n\n";
        } else if (s == "colour-by" || s == "color-by") {
            out << "    Colour reads by the value of a SAM tag.\n"
                   "        Each value of the tag gets its own colour. Integer values 1, 2, 3...\n"
                   "        take the colours in order, so haplotypes HP 1 and 2 are always blue and\n"
                   "        orange; other values (read groups, cell barcodes...) are hashed to one of\n"
                   "        12 colours. Reads without the tag keep their usual colour, and mapq 0\n"
                   "        reads stay faint.\n\n"
                   "    Examples:\n"
                   "        'colour-by HP'     # haplotype\n"
                   "        'colour-by RG'     # read group\n"
                   "        'colour-by off'    # usual colours\n\n";
        } else if (s == "introns") {
            out << "    Toggle a splice-junction (intron) track for a BAM.\n"
                   "        Extracts N-op CIGAR segments from alignments in view. Donor and\n"
                   "        acceptor positions are clustered per-strand so that noisy boundaries\n"
                   "        aggregate into one canonical intron. Each intron is drawn as a bar\n"
                   "        whose colour (matplotlib Purples) and thickness encode read support,\n"
                   "        clamped to the range 1..30. The strand is shown as an arrow-pointed\n"
                   "        bar.\n\n"
                   "        Two settings control aggregation and visibility:\n"
                   "            splice_cluster_eps   # max bp gap merged into one junction\n"
                   "            min_junction_reads   # min reads to draw a junction\n\n"
                   "        Use 'introns sashimi' to draw the junctions as Sashimi arcs instead:\n"
                   "        forward-strand arcs above a line and reverse-strand below, labelled\n"
                   "        with the read count. 'introns bars' goes back to bars (the default).\n\n"
                   "        Introns are extracted from the in-memory alignments, so when the\n"
                   "        view is zoomed out past the low-memory threshold (reads not loaded)\n"
                   "        the track is cleared rather than estimated.\n\n"
                   "    Examples:\n"
                   "        'introns'          # toggle for bam 0\n"
                   "        'introns 1'        # toggle for bam index 1\n"
                   "        'introns sashimi'  # Sashimi arcs for bam 0\n"
                   "        'introns bars 1'   # bars for bam 1\n\n";
        } else if (s == "labels") {
            out << "    Toggle data labels.\n        Text labels will be displayed next to data tracks.\n\n";
        } else if (s == "line") {
            out << "    Toggle line.\n        A vertical line will turn on/off.\n\n";
        } else if (s == "link" || s == "l") {
            out << "    Link alignments.\n        This will change how alignments are linked, options are 'none', 'sv', 'all'.\n    Examples:\n        'link sv', 'link all'\n\n";
        } else if (s == "load") {
            out << "    Load reads, tracks, tiles, session file or ideogram.\n"
                   "        The type identifier is optional, and if not supplied then the filepath extension will.\n"
                   "        will determine which type of file to load.\n\n"
                   "    Examples:\n"
                   "        'load reads.bam'        # Load reads.bam file.\n"
                   "        'load reads.cram'       # Load a cram file\n"
                   "        'load repeats.bed'      # Load a bed file\n"
                   "        'load variants.vcf'     # Load a vcf file\n"
                   "        'load session.xml'      # Load a previous session\n\n"
                   "        'load bam a.bam'        # Load alignments (bam, cram)\n"
                   "        'load track a.bed'      # Load a track (bed, vcf/bcf, gtf/gff3)\n"
                   "        'load tiled a.bed'      # Load a file to generate image-tiled from (vcf, bed)\n\n"
                   "        'load ideogram a.bed'   # Load an ideogram file (bed)\n\n"
                   "        'load signal.bedgraph'  # A signal track (.bedgraph/.bdg, .gz with tabix index for big files)\n"
                   "        'load copy_number.seg'  # Copy-number segments, one row per sample (.seg)\n"
                   "        'load links.bedpe'      # Paired regions drawn as arcs (.bedpe)\n"
                   "        'load hg38.2bit'        # A .2bit genome, converted once to an indexed FASTA\n\n"
                   "        'load sftp://host/data/a.bed'   # Remote files: http(s), ftp, sftp, scp, s3, gs\n"
                   "        'load s3://bucket/a.bam'\n\n"
                   "    Notes:\n"
                   "        Vcfs/bcfs/beds can be loaded as a track or image tiles. Control this behavior using the\n"
                   "        settings option Settings -> Interaction -> vcf_as_tracks and bed_as_tracks\n"
                   "        Sign-in for sftp, s3 and gs is set in Settings -> Remote access."
                   "\n\n";
        } else if (s == "log2-cov") {
            out << "    Toggle log2-coverage.\n        The coverage track will be scaled by log2.\n\n";
        } else if (s == "mate") {
            out << "    Goto mate alignment.\n        Either moves the current view to the mate locus, or adds a new view of the mate locus.\n    Examples:\n        'mate', 'mate add'\n\n";
        } else if (s == "mismatches" || s == "mm") {
            out << "    Toggle mismatches.\n        Mismatches with the reference genome are turned on or off.\n\n";
        } else if (s == "online") {
            out << "    Show links to online browsers for the current region.\n        A genome tag may need to be added e.g. 'online hg38'\n\n";
        } else if (s == "refresh" || s == "r") {
            out << "    Refresh the drawing.\n        All filters will be removed any everything will be redrawn.\n\n";
        } else if (s == "remove" || s == "rm") {
            out << "    Remove a region, bam, ideogram or track.\n"
                   "        Remove a region, bam, track or ideogram. To remove a bam or track add a 'bam' or 'track' prefix.\n"
                   "    Examples:\n"
                   "        'rm 0'         # This will remove region 0 (left-most region)\n"
                   "        'rm bam1'      # This will remove bam index 1 (second from top)'\n"
                   "        'rm track2'    # This will remove track 2 (3rd from top)\n"
                   "        'rm ideogram'  # This will remove the ideogram\n\n";
        } else if (s == "roi") {
            out << "    Add a region of interest as a new track. If no region is supplied, the visible active window is used.\n    A name may follow, and last a colour as #RRGGBB or #RRGGBBAA\n    Examples:\n        'roi', 'roi chr1:1-20000', 'roi chr1:1-20000 promoter #2E86DE'\n\n";
        } else if (s == "sam") {
            out << "    Print the sam format of the read.\n"
                   "        First select a read using the mouse then type 'sam'.\n"
                   "        The selected read can also be written or appended to a file:\n"
                   "    Examples:\n"
                   "        sam\n"
                   "        sam > single_read.sam   # Save read to a file - the header will be written\n"
                   "        sam >> collection.bam   # Append reads to an unsorted bam file\n"
                   "        sam >> collection.cram  # save reads in cram format\n\n";
        } else if (s == "save") {
            out << "    Save reads, snapshot, session file, or labels file.\n"
                         "        The filepath extension will determine the output file type.\n\n"
                         "    Examples:\n"
                         "        'save reads.bam'        # Save visible reads to reads.bam file.\n"
                         "        'save reads.bam [0, 1]' # Indexing can be used - here reads from row 0, column 1 will be saved\n"
                         "        'save reads.cram'       # Reads saved in cram format\n"
                         "        'save reads.sam'        # Reads saved in sam format (human readable)\n\n"
                         "        'save view.pdf'         # The current view is saved to view.png. Same functionality as 'snapshot'\n"
                         "        'save session.ini'      # The current session will be saved, allowing this session to be revisited\n"
                         "        'save labels.tsv'       # The output label file will be saved here\n\n"
                         "    Notes:\n"
                         "        Any read-filters are applied when saving reads\n"
                         "        Reads are saved in sorted order, however issues may arise if different bam headers\n"
                         "        are incompatible.\n"
                         "        If two regions overlap, then reads in both regions are only written once."
                         "\n\n";
		} else if (s == "snapshot" || s == "s") {
            out << "    Save an image of the screen.\n"
                         "        Saves current window. If no name is provided, the image name will be 'chrom_start_end.png', \n"
                         "        or if you are in tile-mode, the image name will be 'index_start_end.png'.\n"
                         "        Supported file extensions are .png, .pdf and .svg\n"
                         "            snapshot\n"
                         "            snapshot my_image.png\n\n"
                         "        If you have a vcf/bcf open in 'single' mode (not 'tiled') it is also possible to parse info\n"
                         "        from the vcf record. Use curley braces to select what fields to use in the filename:\n"
                         "            snapshot {pos}_{qual}.png        # parse the position and qual fields\n"
                         "            snapshot {info.SU}.png           # parse SU from info field\n"
                         "            s {format[samp1].SU}.png         # samp1 sample, SU column from format field\n\n"
                         "        Valid fields are chrom, pos, id, ref, alt, qual, filter, info, format. Just to note,\n"
                         "        you can press the repeat key (R) to repeat the last command, which can save typing this\n"
                         "        command over and over.\n\n";
        } else if (s == "soft-clips" || s == "sc") {
            out << "    Toggle soft-clips.\n        Soft-clipped bases or hard-clips are turned on or off.\n\n";
        } else if (s == "sort") {
            out << "    Sort reads into groups, by the base at a position, or both.\n"
                   "        Groups: strand, hap (HP tag), orientation (pair orientation), first-strand\n"
                   "        (strand of the first read in the pair), read-order (first or second in pair),\n"
                   "        supplementary, duplicate, split (reads with a supplementary alignment).\n"
                   "        Use 'sort none' to reset. A group sorts every region shown; a position sorts\n"
                   "        the regions that contain it.\n\n"
                   "    Examples:\n"
                   "        sort hap\n"
                   "        sort strand\n"
                   "        sort orientation\n"
                   "        sort 6400234       # Sorting based on genomic position\n"
                   "        sort strand 120000 # By strand and then position\n"
                   "        sort hap 120000    # Haplotype then position\n"
				   "    Notes:\n"
                   "        Sorting by position puts reads soft-clipped at that position on top, grouped by\n"
                   "        their clipped sequence read outward from the alignment, so reads with the same\n"
                   "        clip sit together.\n";
        } else if (s == "strand") {
            out << "    Toggle or set the strand shown, for the reference and the translation track.\n"
                   "        Clicking the triangle by the reference does the same. On the - strand each reference\n"
                   "        base is drawn as its complement in the same column (read 3' to 5'), and the\n"
                   "        translation track translates the - strand. Read right-to-left the reference gives the\n"
                   "        reverse complement, e.g. to match soft-clipped bases from an inverted or\n"
                   "        opposite-strand partner. Display only.\n"
                   "    Examples:\n"
                   "        strand      # toggle\n"
                   "        strand -    # minus strand ('translate strand -' is the same)\n"
                   "        strand +\n\n";
        } else if (s == "tab-track-height") {
            out << "    Set the fraction of the window used by the tabix track panel.\n"
                   "        Applies to tracks that have no individual height set.\n"
                   "        Use 'track-height' to size a single track.\n"
                   "    Examples:\n"
                   "        tab-track-height 0.25\n\n";
        } else if (s == "tags") {
            out << "    Print selected sam tags.\n        This will print all the tags of the selected read\n\n";
        } else if (s == "bam-fit") {
            out << "    Choose how an alignment pane shows more reads than fit its height.\n"
                   "        scroll  rows keep a readable height; deeper reads are scrolled to (the default)\n"
                   "        fit     rows shrink so the whole pileup is shown, down to one device pixel\n"
                   "                per row (two rows per point on a HiDPI screen); deeper reads still\n"
                   "                scroll. A shallow pileup keeps the normal row height\n"
                   "    Fit is not used for very large regions (low_memory) or with tlen-y.\n"
                   "    Examples:\n"
                   "        bam-fit                  # list files and their mode\n"
                   "        bam-fit 0                # switch bam0 between fit and scroll\n"
                   "        bam-fit 1 fit            # fit bam1\n"
                   "        bam-fit all scroll       # every file back to scrolling\n\n";
        } else if (s == "expand-ins") {
            out << "    Open an insertion as a gap in the view, showing each read's inserted bases.\n"
                   "        The position is the reference base the insertion follows, numbered as on the\n"
                   "        ruler. Several insertions can be open at once. Click the marker above\n"
                   "        a gap, or the gap outside the reads, to close it; in a read's details, click an\n"
                   "        insertion in the cigar or sequence to open or close it.\n"
                   "    Examples:\n"
                   "        expand-ins                # list open insertions\n"
                   "        expand-ins chr1:10352     # open or close the insertion after base chr1:10352\n"
                   "        expand-ins 10352          # the same, on the current region's chromosome\n"
                   "        expand-ins clear          # close them all\n\n";
        } else if (s == "centre-line" || s == "center-line") {
            out << "    Toggle a line down the middle of each region view. Zoomed in far enough to see\n"
                   "        bases, two lines frame the centre base. For this session only; the tick box\n"
                   "        in the display menu also saves it.\n"
                   "    Examples:\n"
                   "        centre-line\n"
                   "        centre-line on\n\n";
        } else if (s == "dock") {
            out << "    Dock Tools, the Variants table, the Circos plot and the info popups on the right of\n"
                   "        the window, or float them. Like the dock_windows setting, for this session only.\n"
                   "    Examples:\n"
                   "        dock\n"
                   "        dock on\n\n";
        } else if (s == "circos") {
            out << "    Open or close the Circos plot of the current variant file.\n"
                   "        It docks under the Variants table and follows the table's filters.\n"
                   "        circos                      # toggle\n"
                   "        circos on|off\n"
                   "        circos chroms chr1,chr2     # chromosomes to draw, kept for files opened later\n"
                   "        circos chroms all|main|autosomes|variants|default\n"
                   "        circos clusters 500kb       # only regions with variants: those closer than\n"
                   "                                    # the size are one cluster (a bare number is kb)\n"
                   "        circos clusters on|off\n"
                   "        circos coverage on|off      # ring of read depth from the alignment files\n\n";
        } else if (s == "max-view") {
            out << "    Regions longer than this show coverage only, estimated from the alignment index, so\n"
                   "        very large views stay quick. Reads are not loaded. The default is 10 Mb; 'off' or\n"
                   "        0 removes the limit.\n"
                   "    Examples:\n"
                   "        max-view                  # show the current limit\n"
                   "        max-view 10mb\n"
                   "        max-view off\n\n";
        } else if (s == "bam-height") {
            out << "    Resize the alignment panes when several alignment files are shown.\n"
                   "        With one index, that file gets the fraction of the alignment area given and the\n"
                   "        other shown files share the rest in their current proportions. A comma-separated\n"
                   "        list gives every file a relative height. Reads keep their height: a taller pane\n"
                   "        shows more rows and a shorter one fewer ('ylim' rows at the default height).\n"
                   "        The lines between panes can also be dragged; double-click a line to make all\n"
                   "        panes equal.\n"
                   "    Examples:\n"
                   "        bam-height                       # list heights\n"
                   "        bam-height 0 0.7                 # bam0 takes 70% of the alignment area\n"
                   "        bam-height 2,1                   # the first of two files is twice as tall\n"
                   "        bam-height equal                 # all the same height\n\n";
        } else if (s == "region-width") {
            out << "    Resize the region columns.\n"
                   "        With one index, that region gets the fraction of the plot width given and the\n"
                   "        other regions share the rest in their current proportions. A comma-separated\n"
                   "        list gives every region a relative width. Each region keeps its scale and its\n"
                   "        centre: a wider column shows more bases. The lines between regions can also be\n"
                   "        dragged with the mouse; double-click a line to make all regions equal.\n"
                   "    Examples:\n"
                   "        region-width                     # list widths\n"
                   "        region-width 0 0.7               # region 0 takes 70% of the width\n"
                   "        region-width 2,1,1               # the first of three regions is twice as wide\n"
                   "        region-width equal               # all the same width\n\n";
        } else if (s == "track-height") {
            out << "    Resize a single track, or the alignment panel.\n"
                   "        Fractions are of the drawing area (the window minus the reference\n"
                   "        row and the bottom slider). The alignment panel takes whatever the\n"
                   "        tracks leave over, so sizing the alignments resizes the tracks and\n"
                   "        vice versa. Track dividers can also be dragged with the mouse.\n"
                   "    Examples:\n"
                   "        track-height                     # list current heights\n"
                   "        track-height alignments 0.5      # half the area for reads\n"
                   "        track-height 0 0.2               # tabix track 0\n"
                   "        track-height introns 0.15        # match a track by name\n\n";
        } else if (s == "track-labels") {
            out << "    Choose which fields are shown as the label of each feature on a track.\n"
                   "        Works for VCF/BCF, GFF3, GTF and bigBed tracks. Fields are a comma-separated\n"
                   "        list: INFO:KEY, FORMAT:KEY (first sample), ID, TYPE, REF, ALT, QUAL, FILTER\n"
                   "        for VCF/BCF; attribute names for GFF3/GTF; column names for bigBed.\n"
                   "        The same lists set the default for every track of a format with the\n"
                   "        'track_label_parser_rules' option or --track-labels.\n"
                   "    Examples:\n"
                   "        track-labels                          # list tracks and their fields\n"
                   "        track-labels 0                        # list the fields track 0 offers\n"
                   "        track-labels 0 INFO:SVTYPE,INFO:SVLEN # show SV type and length\n"
                   "        track-labels genes gene_name,gene_biotype\n"
                   "        track-labels 0 auto                   # back to the default label\n\n";
        } else if (s == "track-scroll") {
            out << "    Choose how a track shows more feature rows than fit its height.\n"
                   "        fit     rows shrink so that every row is shown (the default)\n"
                   "        scroll  rows keep a readable height, with labels; the track gets a scroll\n"
                   "                bar, and the mouse wheel over it scrolls its rows\n"
                   "    Examples:\n"
                   "        track-scroll                 # list tracks and their mode\n"
                   "        track-scroll 0               # switch track 0 between fit and scroll\n"
                   "        track-scroll genes scroll    # match a track by name\n\n";
        } else if (s == "theme") {
            out << "    Switch the theme.\n        Currently 'igv', 'dark', 'slate', 'tide', 'frost', 'okabe' or 'okabe-light' themes are supported.\n        'okabe' (dark) and 'okabe-light' use colours chosen for colour-blind users.\n\n";
        } else if (s == "translate") {
            out << "    Toggle the translation track.\n"
                   "        Shows a compact 3-frame translation track below the reference.\n"
                   "        Click a frame's lane to pick it and show its amino acids in it.\n"
                   "        Sub-commands:\n"
                   "            translate on|off\n"
                   "            translate frame 1-3\n"
                   "            translate frame 1,3    # pick several frames, each showing its amino acids\n"
                   "            translate strand +|-  # same as 'strand +|-' (the reference's strand too)\n"
                   "            translate code N    # NCBI genetic code (1 implemented)\n\n";
        } else if (s == "tlen-y") {
            out << "    Toggle --tlen-y option.\n        The --tlen-y option scales reads by template length. Applies to paired-end reads only.\n\n";
        } else if (s == "var" || s == "v") {
            out << "    Print variant information.\n"
                         "        Using 'var' will print the selected variant.\n"
                         "        If you are viewing a vcf/bcf then columns can be parsed e.g:\n"
                         "            var pos              # position\n"
                         "            var info.SU          # SU column from info\n"
                         "            v chrom pos info.SU  # list of variables to print\n"
                         "            v format.SU          # SU column from format\n"
                         "            v format[samp1].SU   # using sample name to select SU\n\n"
                         "        Valid fields are chrom, pos, id, ref, alt, qual, filter, info, format. Just to note,\n"
                         "        you can press ENTER to repeat the last command, which can save typing this\n"
                         "        command over and over.\n\n";
        } else if (s == "ylim") {
            out << "    Set the y limit.\n        The y limit is the maximum depth shown on the drawing e.g. 'ylim 100'.\n\n";
        } else if (s == "min-junction-reads") {
            out << "    Set the minimum required support for intron/junction drawing.\n        This sets the limit for the minimum required read support for intron/junction\n        drawing with the 'introns' command e.g. 'min-junction-reads 10'\n\n";
        } else {
            out << termcolor::red << "Error:" << termcolor::reset << " no manual for command " << s << std::endl;
        }
    }
    constexpr char basemap[] = {'.', 'A', 'C', '.', 'G', '.', '.', '.', 'T', '.', '.', '.', '.', '.', 'N', 'N', 'N'};


    void clearLine(std::ostream& out) {
        std::string s(Utils::get_terminal_width(), ' ');
        out << "\r" << s << std::flush;
    }

    void editInputText(std::string &inputText, const char *letter, int &charIndex) {
        if (charIndex != (int)inputText.size()) {
            inputText.insert(charIndex, letter);
            charIndex += 1;
        } else {
            inputText.append(letter);
            charIndex = inputText.size();
        }
    }

    void printCigar(std::vector<Segs::Align>::iterator r, std::ostream& out) {
        uint32_t l, cigar_l, op, k;
        uint32_t *cigar_p;
        cigar_l = r->delegate->core.n_cigar;
        cigar_p = bam_get_cigar(r->delegate);
        bool print_dots = true;
        for (k = 0; k < cigar_l; k++) {
            op = cigar_p[k] & BAM_CIGAR_MASK;
            l = cigar_p[k] >> BAM_CIGAR_SHIFT;

            if (cigar_l > 30 && !(k == 0 || k == cigar_l - 1)) {
                if (print_dots) {
                    out << " ... ";
                    print_dots = false;

                }
                continue;
            }
            switch (op) {
                case 0:
                    out << l << "M";
                    break;
                case 1:
                    out << termcolor::magenta << l << "I" << termcolor::reset;
                    break;
                case 2:
                    out << termcolor::red << l << "D" << termcolor::reset;
                    break;
                case 3:
                    out << termcolor::bright_magenta << l << "N" << termcolor::reset;
                    break;
                case 4:
                    out << termcolor::bright_blue << l << "S" << termcolor::reset;
                    break;
                case 5:
                    out << termcolor::blue << l << "H" << termcolor::reset;
                    break;
                case 6:
                    out << termcolor::blue << l << "P" << termcolor::reset;
                    break;
                case 7:
                    out << termcolor::blue << l << "=" << termcolor::reset;
                    break;
                case 8:
                    out << l << "X";
                    break;
                default:
                    out << termcolor::blue << l << "?" << termcolor::reset;
                    break;
            }
        }
    }

    void printSeq(std::vector<Segs::Align>::iterator r, const char *refSeq, int refStart, int refEnd, int max, std::ostream& out, int pos, int indel_length, bool show_mod, const char* target_mod) {
        auto l_seq = (int)r->delegate->core.l_qseq;
        if (l_seq == 0) {
            out << "*";
            return;
        }
        auto mod_it = r->any_mods.begin();
        auto mod_end = r->any_mods.end();

        uint32_t cigar_l, op, k;
        int l;
        uint32_t *cigar_p;
        cigar_l = r->delegate->core.n_cigar;
        cigar_p = bam_get_cigar(r->delegate);
        uint8_t *ptr_seq = bam_get_seq(r->delegate);
        int i = 0;
        int p = r->pos;
        bool started = false;
        bool done_final_op = false;
        int printed = 0;
        for (k = 0; k < cigar_l; k++) {
            op = cigar_p[k] & BAM_CIGAR_MASK;
            l = (int)(cigar_p[k] >> BAM_CIGAR_SHIFT);

            int block_end = p + l;
            bool overlaps = (pos >= p && pos <= block_end);

            if (show_mod) {
                while (mod_it != mod_end && mod_it->index < i) {
                    ++mod_it;
                }
            }

            if (op == BAM_CHARD_CLIP) {
                continue;
            } else if (op == BAM_CDEL) {
                if (started || std::abs(pos - p) < max / 2 || std::abs(pos - block_end) < max / 2 || overlaps) {
                    started = true;
                } else {
                    p += l;
                    continue;
                }
                printed += l;
                std::string str = std::to_string(l);
                if (l > max) {
                    for (int n = 0; n < 100; ++n) {
                        out << "-";
                    }
                    out << str;
                    for (int n = 0; n < 100; ++n) {
                        out << "-";
                    }
                } else if (l < (int)str.size() + 6) {
                    for (int n = 0; n < l; ++n) {
                        out << "-";
                    }
                } else {
                    int n_dash = ((l - (int)str.size()) / 2);
                    for (int n = 0; n < n_dash; ++n) {
                        out << "-";
                    }
                    out << str;
                    for (int n = 0; n < n_dash; ++n) {
                        out << "-";
                    }
                }
                p += l;
                if (printed > max) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CMATCH) {
                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2  || overlaps) {
                    started = true;
                } else {
                    p += l;
                    i += l;
                    continue;
                }

                printed += l;
                for (int n = 0; n < l; ++n) {
                    uint8_t base = bam_seqi(ptr_seq, i);
                    bool mm = false;
                    if (p >= refStart && p < refEnd && refSeq != nullptr && std::toupper(refSeq[p - refStart]) != basemap[base]) {
                        mm = true;
                    }
                    if (p == pos) {
                        out << termcolor::bold;
                    }
                    if (!show_mod) {
                        if (mm) {
                            out << termcolor::underline;
                            switch (basemap[base]) {
                                case 65 :
                                    out << termcolor::green << "A" << termcolor::reset;
                                    break;
                                case 67 :
                                    out << termcolor::blue << "C" << termcolor::reset;
                                    break;
                                case 71 :
                                    out << termcolor::yellow << "G" << termcolor::reset;
                                    break;
                                case 78 :
                                    out << termcolor::grey << "N" << termcolor::reset;
                                    break;
                                case 84 :
                                    out << termcolor::red << "T" << termcolor::reset;
                                    break;
                            }
                        } else {
                            switch (basemap[base]) {
                                case 65 :
                                    out << "A";
                                    break;
                                case 67 :
                                    out << "C";
                                    break;
                                case 71 :
                                    out << "G";
                                    break;
                                case 78 :
                                    out << "N";
                                    break;
                                case 84 :
                                    out << "T";
                                    break;
                            }
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "M" << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }

                    i += 1;
                    if (p == pos) {
                        out << termcolor::reset ;
                    }
                    p += 1;

                }
                if (printed > max*2) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CEQUAL) {
                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2  || overlaps) {
                    started = true;
                } else {
                    p += l;
                    i += l;
                    continue;
                }
                printed += l;
                for (int n = 0; n < (int)l; ++n) {
                    uint8_t base = bam_seqi(ptr_seq, i);
                    if (p == pos) {
                        out << termcolor::bold;
                    }
                    if (!show_mod) {
                        switch (basemap[base]) {
                            case 65 :
                                out << "A";
                                break;
                            case 67 :
                                out << "C";
                                break;
                            case 71 :
                                out << "G";
                                break;
                            case 78 :
                                out << "N";
                                break;
                            case 84 :
                                out << "T";
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {

                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "=" << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                    p += 1;
                    out << termcolor::reset;
                }
//                p += l;
                if (printed > max / 2) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CDIFF || op == BAM_CINS) {

                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2 || overlaps) {
                    started = true;
                } else {
                    if (op == BAM_CDIFF) {
                        p += l;
                    }
                    i += l;
                    continue;
                }

                if (op == BAM_CINS && l > indel_length) {
                    out << termcolor::magenta << "[" << std::to_string(l) << "]" << termcolor::reset;
                }
                for (int n = 0; n < l; ++n) {

                    if (!show_mod) {
                        uint8_t base = bam_seqi(ptr_seq, i);
                        switch (basemap[base]) {
                            case 65 :
                                out << termcolor::green << "A" << termcolor::reset;
                                break;
                            case 67 :
                                out << termcolor::blue << "C" << termcolor::reset;
                                break;
                            case 71 :
                                out << termcolor::yellow << "G" << termcolor::reset;
                                break;
                            case 78 :
                                out << termcolor::grey << "N" << termcolor::reset;
                                break;
                            case 84 :
                                out << termcolor::red << "T" << termcolor::reset;
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            char o = (op == BAM_CINS) ? 'I' : 'X';

                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << o << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                }
                if (op == BAM_CDIFF) {
                    p += l;
                    printed += l;
                }
                if (printed > max) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else {  // soft-clips
                if (k == 0) {
                    if (pos - p > max) {
                        i = l;
                        continue;
                    } else {
                        started = true;
                    }
                }
                int n = 0;
                int stop = l;
                if (l > max) {
                    if (k == 0) {
                        n = (int)l - max;
                        out << "...";
                    } else {
                        stop = max;
                    }
                }
                i += n;
                for (; n < stop; ++n) {  // soft-clips
                    if (!show_mod) {
                        uint8_t base = bam_seqi(ptr_seq, i);
                        switch (basemap[base]) {
                            case 65 :
                                out << termcolor::green << "A" << termcolor::reset;
                                break;
                            case 67 :
                                out << termcolor::blue << "C" << termcolor::reset;
                                break;
                            case 71 :
                                out << termcolor::yellow << "G" << termcolor::reset;
                                break;
                            case 78 :
                                out << termcolor::grey << "N" << termcolor::reset;
                                break;
                            case 84 :
                                out << termcolor::red << "T" << termcolor::reset;
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "S" << termcolor::reset;
                                }
                            }
                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                }
                if (l > max && k > 0) {
                    out << "...";
                }
            }
        }
    }

    // Writes styled text, changing the terminal colour only when the style changes
    struct SeqWriter {
        enum Style { PLAIN, BASE_A, BASE_C, BASE_G, BASE_T, BASE_N, INSERTION, DELETION };
        std::ostream& out;
        int style = PLAIN;
        bool highlight = false;
        bool dim = false;  // low base quality

        static Style baseStyle(char base) {
            switch (base) {
                case 'A': return BASE_A;
                case 'C': return BASE_C;
                case 'G': return BASE_G;
                case 'T': return BASE_T;
                default: return BASE_N;
            }
        }
        void set(int newStyle, bool newHighlight = false, bool newDim = false) {
            if (newStyle == style && newHighlight == highlight && newDim == dim) return;
            out << termcolor::reset;
            if (newDim) out << termcolor::dark;
            if (newHighlight) out << termcolor::reverse;
            switch (newStyle) {
                case BASE_A: out << termcolor::green; break;
                case BASE_C: out << termcolor::blue; break;
                case BASE_G: out << termcolor::yellow; break;
                case BASE_T: out << termcolor::red; break;
                case BASE_N: out << termcolor::grey; break;
                case INSERTION: out << termcolor::magenta; break;
                case DELETION: out << termcolor::red; break;
                default: break;
            }
            style = newStyle;
            highlight = newHighlight;
            dim = newDim;
        }
        void finish() { set(PLAIN); }
    };

    // Longest insertion near the clicked position, for showing in full
    struct SeqWindowInsertion {
        int length = 0;
        int queryStart = 0;
    };

    /* The read's sequence around the clicked reference position 'pos': leftFlank reference
     * columns before it and rightFlank after, with the clicked base highlighted.
     *   matches       plain
     *   mismatches    coloured
     *   insertions    [5:ACGTA], or [1200:ACGTACGTAC...ACGTACGTAC] when longer than maxInsertion
     *   deletions     dashes, or ---1200bp--- when long
     *   soft-clips    coloured by base
     *   low quality   bases under Q10 are dimmed
     * Soft-clips are laid out past the ends of the alignment, as they are drawn in the plot.
     * Returns the insertion closest to pos that was shortened, if any. */
    static SeqWindowInsertion printSeqWindow(std::vector<Segs::Align>::iterator r, const char *refSeq, int refStart, int refEnd,
                                             std::ostream& out, int pos, int leftFlank, int rightFlank, int maxInsertion,
                                             std::vector<int> *insPositions = nullptr) {
        SeqWindowInsertion nearest;
        const bam1_t *b = r->delegate;
        const int l_seq = (int)b->core.l_qseq;
        if (l_seq == 0) {
            out << "*";
            return nearest;
        }
        const uint32_t n_cigar = b->core.n_cigar;
        const uint32_t *cigar = bam_get_cigar(b);
        const uint8_t *seq = bam_get_seq(b);
        auto baseAt = [&](int i) -> char { return (i >= 0 && i < l_seq) ? basemap[bam_seqi(seq, i)] : 'N'; };
        const uint8_t *qual = bam_get_qual(b);
        const bool hasQual = qual[0] != 0xff;
        auto lowQual = [&](int i) -> bool { return hasQual && i >= 0 && i < l_seq && qual[i] < 10; };

        // Where the read starts and ends on the reference once its soft-clips are laid out
        int layoutStart = (int)b->core.pos, layoutEnd = (int)b->core.pos;
        for (uint32_t k = 0; k < n_cigar; ++k) {
            const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
            if (op == BAM_CSOFT_CLIP) {
                if (layoutEnd == (int)b->core.pos && layoutStart == (int)b->core.pos) layoutStart -= l;
                else layoutEnd += l;
            } else if (bam_cigar_type(op) & 2) {
                layoutEnd += l;
            }
        }
        // Keep the window on the read when the click is at or beyond one end
        pos = std::clamp(pos, layoutStart, std::max(layoutStart, layoutEnd - 1));
        // A long deletion or skip is written as one short token, so it does not use up the
        // flanks: the window is widened by its length and sequence shows on both sides of it.
        const int longGap = 12;
        std::vector<std::pair<int, int>> gaps;  // reference start and end of each long gap
        {
            int g = (int)b->core.pos;
            for (uint32_t k = 0; k < n_cigar; ++k) {
                const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
                if ((op == BAM_CDEL || op == BAM_CREF_SKIP) && l > longGap) gaps.emplace_back(g, g + l);
                if (bam_cigar_type(op) & 2) g += l;
            }
        }
        int leftEdge = pos, rightEdge = pos + 1;
        for (const auto &gap : gaps) {  // clicked inside a gap: flank the whole gap
            if (pos >= gap.first && pos < gap.second) { leftEdge = gap.first; rightEdge = gap.second; }
        }
        int winStart = leftEdge - leftFlank, winEnd = rightEdge + rightFlank;  // half open
        for (const auto &gap : gaps) {
            if (gap.first >= rightEdge && gap.first < winEnd) winEnd += gap.second - gap.first;
        }
        for (auto gap = gaps.rbegin(); gap != gaps.rend(); ++gap) {
            if (gap->second <= leftEdge && gap->second > winStart) winStart -= gap->second - gap->first;
        }

        SeqWriter w{out};
        if (winStart > layoutStart) out << "...";
        int p = layoutStart;  // reference column, including soft-clip columns
        int i = 0;            // query index
        int nearestDistance = INT_MAX;
        for (uint32_t k = 0; k < n_cigar; ++k) {
            const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
            if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
            if (p >= winEnd) break;
            if (op == BAM_CINS) {
                if (p >= winStart && p <= winEnd) {
                    if (insPositions) insPositions->push_back(p);  // reference position of each [n:...] token
                    w.set(SeqWriter::INSERTION);
                    out << "[" << l << ":";
                    const bool shortened = l > maxInsertion;
                    const int edge = shortened ? std::max(1, maxInsertion / 3) : l;
                    for (int n = 0; n < l; ++n) {
                        if (shortened && n == edge) {
                            w.set(SeqWriter::INSERTION);
                            out << "...";
                            n = l - edge;
                        }
                        const char base = baseAt(i + n);
                        w.set(SeqWriter::baseStyle(base), false, lowQual(i + n));
                        out << base;
                    }
                    w.set(SeqWriter::INSERTION);
                    out << "]";
                    if (shortened && std::abs(p - pos) < nearestDistance) {
                        nearestDistance = std::abs(p - pos);
                        nearest.length = l;
                        nearest.queryStart = i;
                    }
                }
                i += l;
                continue;
            }
            const int from = std::max(p, winStart), to = std::min(p + l, winEnd);
            if (from < to) {
                if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                    const char gap = op == BAM_CDEL ? '-' : '~';
                    const bool clicked = pos >= p && pos < p + l;
                    if (l <= longGap) {
                        for (int c = from; c < to; ++c) {
                            w.set(SeqWriter::DELETION, c == pos);
                            out << gap;
                        }
                    } else {  // one token, whatever part of it falls in the window
                        w.set(SeqWriter::DELETION, clicked);
                        out << gap << gap << gap << l << "bp" << gap << gap << gap;
                    }
                } else if (op == BAM_CSOFT_CLIP) {
                    for (int c = from; c < to; ++c) {
                        const char base = baseAt(i + (c - p));
                        w.set(SeqWriter::baseStyle(base), c == pos, lowQual(i + (c - p)));
                        out << base;
                    }
                } else {  // M, =, X
                    for (int c = from; c < to; ++c) {
                        const char base = baseAt(i + (c - p));
                        bool mismatch = op == BAM_CDIFF;
                        if (op == BAM_CMATCH && refSeq != nullptr && c >= refStart && c < refEnd) {
                            mismatch = std::toupper((unsigned char)refSeq[c - refStart]) != base;
                        }
                        w.set(mismatch ? SeqWriter::baseStyle(base) : SeqWriter::PLAIN, c == pos, lowQual(i + (c - p)));
                        out << base;
                    }
                }
            }
            p += l;
            if (bam_cigar_type(op) & 1) i += l;
        }
        w.finish();
        if (winEnd < layoutEnd) out << "...";
        return nearest;
    }

    void read2sam(std::vector<Segs::Align>::iterator r, const sam_hdr_t* hdr, std::string &sam, bool low_mem, std::ostream& out) {
        kstring_t kstr = {0, 0, nullptr};
        int res = sam_format1(hdr, r->delegate, &kstr);
        if (res < 0) {
            out << termcolor::red << "Error:" << termcolor::reset << " failed to parse alignment record\n";
        }
        sam = kstr.s;
        ks_free(&kstr);
        return;
    }

    void printRead(std::vector<Segs::Align>::iterator r, const sam_hdr_t* hdr, std::string &sam, const char *refSeq, int refStart, int refEnd, bool low_mem, std::ostream& out, int pos, int indel_length, bool show_mod, std::vector<int> *seqInsPositions) {
        const char *rname = sam_hdr_tid2name(hdr, r->delegate->core.tid);
        const char *rnext = sam_hdr_tid2name(hdr, r->delegate->core.mtid);

        int term_width = std::max(Utils::get_terminal_width() - 9, 50);

        out << std::endl << std::endl;
        out << termcolor::bold << "qname    " << termcolor::reset << bam_get_qname(r->delegate) << std::endl;
        out << termcolor::bold << "span     " << termcolor::reset << (rname ? rname : "*") << ":" << r->pos << "-" << r->reference_end << std::endl;
        if (rnext) {
            out << termcolor::bold << "mate     " << termcolor::reset << rnext << ":" << r->delegate->core.mpos << std::endl;
        }
        out << termcolor::bold << "flag     " << termcolor::reset << r->delegate->core.flag << std::endl;
        out << termcolor::bold << "mapq     " << termcolor::reset << (int)r->delegate->core.qual << std::endl;
        out << termcolor::bold << "len      " << termcolor::reset << (int)r->delegate->core.l_qseq << std::endl;
        out << termcolor::bold << "cigar    " << termcolor::reset; printCigar(r, out); out << std::endl;
        // The sequence around the clicked position; the read popup wraps it over several lines
        out << termcolor::bold << "seq      " << termcolor::reset;
        const SeqWindowInsertion insertion = printSeqWindow(r, refSeq, refStart, refEnd, out, pos, 100, 200, 30, seqInsPositions);
        out << std::endl;
        if (insertion.length > 0) {  // a long insertion by the click, in full
            const int maxShown = 20000;
            out << termcolor::bold << "ins      " << termcolor::reset << insertion.length << " bp  ";
            SeqWriter w{out};
            const uint8_t *seq = bam_get_seq(r->delegate);
            const uint8_t *qual = bam_get_qual(r->delegate);
            const bool hasQual = qual[0] != 0xff;
            const int shown = std::min(insertion.length, maxShown);
            for (int n = 0; n < shown; ++n) {
                const char base = basemap[bam_seqi(seq, insertion.queryStart + n)];
                w.set(SeqWriter::baseStyle(base), false, hasQual && qual[insertion.queryStart + n] < 10);
                out << base;
            }
            w.finish();
            if (shown < insertion.length) out << "...";
            out << std::endl;
        }
        out << std::endl;

        if (show_mod) {
            std::unordered_set<char> mods;  // make a list of mods in this read
            for (const auto& m : r->any_mods) {
                for (int n=0; n < m.n_mods; ++n) {
                    mods.insert(m.mods[n]);
                }
            }
            for (const auto& mod_type : mods) {

                out << termcolor::bold << "mod '" << mod_type << "'  " << termcolor::reset; printSeq(r, refSeq, refStart, refEnd, term_width, out, pos, indel_length, true, &mod_type); out << std::endl << std::endl;
            }
//
        }
        read2sam(r, hdr, sam, low_mem, out);
    }

    void printSelectedSam(std::string &sam, std::ostream& out) {
        out << std::endl << sam << std::endl << std::endl;
    }

    void printKeyFromValue(int v, std::ostream& out) {
        std::unordered_map<std::string, int> key_table;
        Keys::getKeyTable(key_table);
        for (auto &p: key_table) {
            if (p.second == v) {
                out << p.first;
                break;
            }
        }
    }

    void printRefSeq(Utils::Region *region, float x, float xOffset, float xScaling, std::ostream& out) {
        if (region == nullptr) {
            return;
        }
        float min_x = xOffset;
        float max_x = xScaling * ((float)(region->end - region->start)) + min_x;
        int size = region->end - region->start;

        if (region->end - region->start > region->refSeqLen) {
            if (region->end < region->chromLen) {
                return;  // refseq not fully loaded from region. user needs to zoom in to fetch refseq
            }
        }
        if (x > min_x && x < max_x && size <= 20000) {
            const char *s = region->refSeq;
            if (s == nullptr) {
                return;
            }
            out << "\n\n>" << region->chrom << ":" << region->start << "-" << region->end << "\n";
            const char* end = s + region->refSeqLen;
            while (s < end) {
                switch ((unsigned int)*s) {
                    case 65: out << termcolor::green << "a"; break;
                    case 67: out << termcolor::blue << "c"; break;
                    case 71: out << termcolor::yellow << "g"; break;
                    case 78: out << termcolor::bright_grey << "n"; break;
                    case 84: out << termcolor::red << "t"; break;
                    case 97: out << termcolor::green << "A"; break;
                    case 99: out << termcolor::blue << "C"; break;
                    case 103: out << termcolor::yellow << "G"; break;
                    case 110: out << termcolor::bright_grey << "N"; break;
                    case 116: out << termcolor::red << "T"; break;
                    default: out << "?"; break;
                }
                ++s;
            }
            out << termcolor::reset << std::endl << std::endl;
            return;
        }
    }

    std::string intToStringCommas(int pos) {
        auto s = std::to_string(pos + 1);
        int n = (int)s.length() - 3;
        int end = (pos + 1 >= 0) ? 0 : 1;
        while (n > end) {
            s.insert(n, ",");
            n -= 3;
        }
        return s;
    }

	void printCoverage(int pos, Segs::ReadCollection &cl, std::ostream& out, std::string* summary) {
        int mA = 0, mT = 0, mC = 0, mG = 0, mN = 0;
        // The queue is start-sorted. Include every read starting at or before the
        // clicked position, even when the click is beyond the last read's start.
        auto end = std::upper_bound(cl.readQueue.begin(), cl.readQueue.end(), pos,
            [](int position, const Segs::Align& a) { return position < (int)a.pos; });
        for (auto it = cl.readQueue.begin(); it != end; ++it) {
            const auto& align = *it;
            if (!align.delegate || align.y == -2 || pos < (int)align.pos ||
                pos >= (int)align.reference_end) continue;
            const bam1_t* record = align.delegate;
            const auto* cigar = bam_get_cigar(record);
            const auto* sequence = bam_get_seq(record);
            int referencePos = align.pos;
            int queryPos = 0;
            // Only the CIGAR operation containing this position needs a base
            // lookup; neither a reference fetch nor a whole-read scan is needed.
            for (uint32_t k = 0; k < record->core.n_cigar; ++k) {
                const int op = bam_cigar_op(cigar[k]);
                const int length = bam_cigar_oplen(cigar[k]);
                const int consumes = bam_cigar_type(op);
                if ((consumes & 2) && pos < referencePos + length) {
                    if (consumes & 1) {
                        const int index = queryPos + pos - referencePos;
                        if (index >= 0 && index < record->core.l_qseq) {
                            switch (bam_seqi(sequence, index)) {
                                case 1: ++mA; break;
                                case 2: ++mC; break;
                                case 4: ++mG; break;
                                case 8: ++mT; break;
                                default: ++mN; break;
                            }
                        }
                    }
                    break;
                }
                if (consumes & 1) queryPos += length;
                if (consumes & 2) referencePos += length;
            }
        }
		int totCov = mA + mT + mC + mG + mN;

        // These are total base counts, independent of the drawing mismatch cache.
        if (summary != nullptr) {
            *summary = "Coverage\tPosition\t" + cl.region->chrom + ":" + intToStringCommas(pos)
                     + "\tDepth\t" + std::to_string(totCov)
                     + "\tA\t" + std::to_string(mA)
                     + "\tC\t" + std::to_string(mC)
                     + "\tG\t" + std::to_string(mG)
                     + "\tT\t" + std::to_string(mT);
        }

        // Popup capture must be complete regardless of terminal width.
        int term_space = summary ? std::numeric_limits<int>::max() : Utils::get_terminal_width();
        std::string line = "Coverage    " + std::to_string(totCov);
        if (term_space < (int)line.size()) return;
        out << termcolor::bold << "\rCoverage    " << termcolor::reset << totCov << "    ";
        term_space -= (int)line.size();
        line = "  A:" + std::to_string(mA) + "  T:" + std::to_string(mT) +
               "  C:" + std::to_string(mC) + "  G:" + std::to_string(mG);
        if (term_space < (int)line.size()) {
            out << std::flush;
            return;
        }
        term_space -= (int)line.size();

		if (mA > 0 || mT > 0 || mC > 0 || mG > 0) {
			if (mA) {
				out << termcolor::green << "  A" << termcolor::reset << ":" << mA;
			}
			if (mT) {
				out << termcolor::red << "  T" << termcolor::reset << ":"<< mT;
			}
			if (mC) {
				out << termcolor::blue << "  C" << termcolor::reset << ":" << mC;
			}
			if (mG) {
				out << termcolor::yellow << "  G" << termcolor::reset << ":" << mG;
			}
		}
        line.clear();
        std::string s = intToStringCommas(pos);
        line = "    Pos  " + s;
        if (term_space < (int)line.size()) {
            out << std::flush;
            return;
        }
        out << termcolor::bold << "    Pos  " << termcolor::reset << s;
		out << std::flush;
	}

	void printTrack(float x, HGW::GwTrack &track, Utils::Region *rgn, bool mouseOver, int targetLevel, int trackIdx, std::string &target_name, int *target_pos, std::ostream& out) {
        if (rgn == nullptr) {
            return;
        }
		int target = (int)((float)(rgn->end - rgn->start) * x) + rgn->start;
        int jitter = (rgn->end - rgn->start) * 0.025;
		std::filesystem::path p = track.path;
        bool isGFF = (track.kind == HGW::FType::GFF3_NOI || track.kind == HGW::FType::GFF3_IDX || track.kind == HGW::FType::GTF_NOI || track.kind == HGW::FType::GTF_IDX );
        if (trackIdx >= (int)rgn->featuresInView.size()) {
            return;
        }
        bool same_pos, same_name = false;
        for (auto &b : rgn->featuresInView.at(trackIdx)) {
            if (b.start - jitter <= target && b.end + jitter >= target && b.level == targetLevel) {
                clearLine(out);
                if (target_name == b.name) {
                    same_name = true;
                } else {
                    target_name = b.start;
                }
                if (*target_pos == b.start) {
                    same_pos = true;
                } else {
                    *target_pos = b.start;
                }

                out << "\r" << termcolor::bold << p.filename().string() << termcolor::reset << "    " << \
                    termcolor::cyan << b.chrom << ":" << b.start << "-" << b.end << termcolor::reset;

                if (!b.parent.empty()) {
                    out << termcolor::bold << "    Parent  " << termcolor::reset << b.parent;
                } else if (!b.name.empty()) {
                    out << termcolor::bold << "    ID  " << termcolor::reset << b.name;
                    target_name = b.name;
                }
                if (!b.vartype.empty()) {
                    out << termcolor::bold << "    Type  " << termcolor::reset << b.vartype;
                }
                out << std::flush;

                if (same_name && same_pos && !mouseOver && !b.line.empty()) {
                    out << "\n" << b.line << std::endl;
                    return;
                }

                if (!mouseOver) {
                    out << std::endl;
                    std::vector<std::string> &parts = b.parts;
                    if (isGFF) {
                        int i = 0; int j = 0;
                        while (i < (int)parts.size()) {
                            for (j = i; j < (int)parts.size(); ++j ) {
                                if (parts[j] == "\n") {
                                    int start = std::stoi(parts[i + 3]);
                                    int end = std::stoi(parts[i + 4]);
                                    if (start <= target && end >= target) {
                                        bool first = true;
                                        assert (j >=9);
                                        for (int k=j-9; k <= j; ++k) {
                                            if (first) { out << parts[k]; first = false;}
                                            else { out << "\t" << parts[k]; }
                                        }
                                    }
                                    break;
                                }
                            }
                            i = j + 1;
                        }

                    } else if (track.kind == HGW::FType::BIGBED && !b.line.empty()) {
                        out << b.line;  // full BED record (parts lacks chrom/start/end)
                    } else {
                        bool first = true;
                        for (auto &p: parts) {
                            if (first) { out << p; first = false; }
                            else { out << "\t" << p; }
                        }
                    }
                    out << std::endl;
                } else {
                    break;
                }
            }
        }

        if (!mouseOver) {
            out << std::endl;
        }
	}

    void printVariantFileInfo(Utils::Label *label, int index, std::ostream& out) {
        if (label->pos < 0) {
            return;
        }
        Term::clearLine(out);
        std::string v = "\rPos     ";

        int term_space = Utils::get_terminal_width();
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        if (label->pos != -1) {
            v = label->chrom + ":" + std::to_string(label->pos);
            if (term_space < (int)v.size()) {
                out << std::flush; return;
            }
            out << v;
            term_space -= (int)v.size();
        }
        v = "    ID  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        v = label->variantId;
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << v;
        term_space -= (int)v.size();

        v = "    Type  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        if (!label->vartype.empty()) {
            v = label->vartype;
            if (term_space < (int)v.size()) {
                out << std::flush; return;
            }
            out << v;
            term_space -= (int)v.size();
        }

        v = "    Index  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        v = std::to_string(index);
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << v;
        term_space -= (int)v.size();
        out << std::flush;
        // The label's comment is not printed: it can be long and overruns the line
    }

    int check_url(const char *url) {
# if !defined(__EMSCRIPTEN__)
        CURL *curl;
        CURLcode response;
        curl = curl_easy_init();
        if (!curl) {
            return 0;
        }
        curl_easy_setopt(curl, CURLOPT_URL, url);
        curl_easy_setopt(curl, CURLOPT_NOBODY, 1);
        response = curl_easy_perform(curl);
        curl_easy_cleanup(curl);
        return (response == CURLE_OK) ? 1 : 0;
#else
        return 1;
#endif
    }

    void replaceRegionInLink(std::regex &chrom_pattern, std::regex &start_pattern, std::regex &end_pattern, std::string &link, std::string &chrom, int start, int end) {
        link = std::regex_replace(link, chrom_pattern, chrom);
        link = std::regex_replace(link, start_pattern, std::to_string(start));
        link = std::regex_replace(link, end_pattern, std::to_string(end));
    }

    int checkAndPrintRegionLink(std::string &link, const char *info, std::ostream& out) {
        if (check_url(link.c_str())) {
            out << termcolor::green << "\n" << info << "\n" << termcolor::reset;
            out << link << std::endl;
            return 1;
        }
        return 0;
    }

    void printOnlineLinks(std::vector<HGW::GwTrack> &tracks, Utils::Region &rgn, std::string &genome_tag, std::ostream& out) {
        if (genome_tag.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset
                      << " a 'genome_tag' must be provided for the current reference genome e.g. hg19 or hs1"
                      << std::endl;
            return;
        }
        out << "\nFetching online resources for genome: " << termcolor::bold << genome_tag << termcolor::reset
                  << std::endl;

        std::string chrom = rgn.chrom;
        std::string chrom_no_chr = chrom;
        if (Utils::startsWith(chrom_no_chr, "chr")) {
            chrom_no_chr.erase(0, 3);
        }
        std::string link;

        std::regex genome_pattern("GENOME");
        std::regex chrom_pattern("CHROM");
        std::regex start_pattern("START");
        std::regex end_pattern("END");

        bool is_hg19 = (genome_tag == "grch37" || Utils::startsWith(genome_tag, "GRCh37") || genome_tag == "hg19");
        bool is_hg38 = (genome_tag == "grch38" || Utils::startsWith(genome_tag, "GRCh38") || genome_tag == "hg38");
        bool is_t2t = (Utils::startsWith(genome_tag, "t2t") || Utils::startsWith(genome_tag, "T2T") ||
                       Utils::startsWith(genome_tag, "chm13v2") || genome_tag == "hs1");
        int p = 0;
        // Ucsc, Decipher, Gnomad, ensemble, ncbi
        if (is_hg19) {
            link = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg19&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791027784_UAbj7DxAIuZZsoF0z5BQmYQgoS6j";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser GRCh37", out);

            link = "https://www.deciphergenomics.org/browser#q/grch37:CHROM:START-END/location/CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "DECIPHER Genome Browser GRCh37", out);

            link = "https://gnomad.broadinstitute.org/region/CHROM-START-END?dataset=gnomad_r2_1";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Gnomad Genome Browser v2.1", out);

            link = "http://grch37.ensembl.org/Homo_sapiens/Location/View?r=CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser GRCh37", out);

            link = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_000001405.40";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser GRCh37", out);

        } else if (is_hg38) {
            link  = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791027784_UAbj7DxAIuZZsoF0z5BQmYQgoS6j";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser GRCh38", out);

            link = "https://www.deciphergenomics.org/browser#q/CHROM:START-END/location/CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "DECIPHER Genome Browser GRCh38", out);

            link = "https://gnomad.broadinstitute.org/region/CHROM-START-END?dataset=gnomad_sv_r4";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Gnomad Genome Browser v4", out);

            link = "http://www.ensembl.org/Homo_sapiens/Location/View?r=CHROM%3ASTART-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser GRCh38", out);

            link = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_000001405.40";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser GRCh38", out);

        } else if (is_t2t) {
            link  = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hub_3267197_GCA_009914755.4&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791153048_ztJI6SNAA8eGqv01Z11jfkDfa76v";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser T2T v2.0", out);

            link = "https://rapid.ensembl.org/Homo_sapiens_GCA_009914755.4/Location/View?r=CHROM%3ASTART-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser T2T v2.0", out);

            link  = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_009914755.1";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser T2T v2.0", out);
        } else {
            link  = "https://genome-euro.ucsc.edu/cgi-bin/hgTracks?db=GENOME&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=308573407_B0yK8LZQyOQXcYLjPy7a3u2IW7an";
            link = std::regex_replace(link, genome_pattern, genome_tag);
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, genome_tag.c_str(), out);
        }
        if (!p) {
            out << "Could not find find any valid links, invalid genome_tag? Should be e.g. hg19 or mm39 etc\n";
        } else {
            out << std::endl;
        }
    }

    void updateRefGenomeSeq(Utils::Region *region, float xW, float xOffset, float xScaling, std::ostream& out) {
        if (region->refSeqLen == 0) {
            return;
        }

        if ((region->end - region->start) < region->refSeqLen) {
            if (region->end < region->chromLen) {
                return;  // refseq not fully loaded from region. user needs to zoom in to fetch refseq
            }
        }

        float min_x = xOffset;
        float max_x = xScaling * ((float)(region->end - region->start)) + min_x;
        if (xW > min_x && xW < max_x) {
            int pos = (int) (((xW - (float)xOffset) / xScaling) + (float)region->start);
            int chars =  Utils::get_terminal_width() - 11;
            if (chars <= 0) {
                return;
            }
            int i = chars / 2;
            int startIdx = pos - region->start - i;
            if (startIdx < 0) {
                i += startIdx;
                startIdx = 0;
            }
            if (startIdx > region->end - region->start) {
                return;  // something went wrong
            }
            if (region->refSeq == nullptr || startIdx >= region->refSeqLen) {
                return;
            }
            const char * s = &region->refSeq[startIdx];
            Term::clearLine(out);
            out << termcolor::bold << "\rRef       " << termcolor::reset ;
            int l = 0;
            const char* end = region->refSeq + region->refSeqLen;
            while (s < end && l < chars) {
                switch ((unsigned int)*s) { // this is a bit of mess, but gets the job done
                    case 65: ((l == i) ? (out << termcolor::underline << termcolor::green << "a" << termcolor::reset) : (out << termcolor::green << "a") ); break;
                    case 67: ((l == i) ? (out << termcolor::underline << termcolor::blue << "c" << termcolor::reset) : (out << termcolor::blue << "c") ); break;
                    case 71: ((l == i) ? (out << termcolor::underline << termcolor::yellow << "g" << termcolor::reset) : (out << termcolor::yellow << "g") ); break;
                    case 78: ((l == i) ? (out << termcolor::underline << termcolor::bright_grey << "n" << termcolor::reset) : (out << termcolor::bright_grey << "n") ); break;
                    case 84: ((l == i) ? (out << termcolor::underline << termcolor::red << "t" << termcolor::reset) : (out << termcolor::red << "t") ); break;
                    case 97: ((l == i) ? (out << termcolor::underline << termcolor::green << "A" << termcolor::reset) : (out << termcolor::green << "A") ); break;
                    case 99: ((l == i) ? (out << termcolor::underline << termcolor::blue << "C" << termcolor::reset) : (out << termcolor::blue << "C") ); break;
                    case 103: ((l == i) ? (out << termcolor::underline << termcolor::yellow << "G" << termcolor::reset) : (out << termcolor::yellow << "G") ); break;
                    case 110: ((l == i) ? (out << termcolor::underline << termcolor::bright_grey << "N" << termcolor::reset) : (out << termcolor::bright_grey << "N") ); break;
                    case 116: ((l == i) ? (out << termcolor::underline << termcolor::red << "T" << termcolor::reset) : (out << termcolor::red << "T") ); break;
                    default: out << "?"; break;
                }
                ++s;
                l += 1;
            }
            out << termcolor::reset << std::flush;
            return;
        }
    }

#if !defined(__EMSCRIPTEN__)

    size_t WriteCallback(void* contents, size_t size, size_t nmemb, void* userp) {
        ((std::string*)userp)->append((char*)contents, size * nmemb);
        return size * nmemb;
    }

    std::string getLatestVersion() {
        CURL* curl;
        CURLcode res;
        std::string readBuffer;

        curl = curl_easy_init();
        if (curl) {
            struct curl_slist* headers = nullptr;
            headers = curl_slist_append(headers, "User-Agent: gw-app");

            curl_easy_setopt(curl, CURLOPT_URL, "https://api.github.com/repos/kcleal/gw/tags");
            curl_easy_setopt(curl, CURLOPT_HTTPHEADER, headers);
            curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, WriteCallback);
            curl_easy_setopt(curl, CURLOPT_WRITEDATA, &readBuffer);
            res = curl_easy_perform(curl);
            curl_easy_cleanup(curl);
            curl_slist_free_all(headers);

            if (res == CURLE_OK) {
                // Simple JSON parsing to find the latest version
                size_t pos = readBuffer.find("\"name\"");
                if (pos != std::string::npos) {
                    size_t start = readBuffer.find("\"", pos + 7);
                    if (start == std::string::npos) {
                        return "";
                    }
                    start += 1;
                    size_t end = readBuffer.find("\"", start);
                    if (end == std::string::npos || end <= start) {
                        return "";
                    }
                    return readBuffer.substr(start, end - start);
                }
            }
        }
        return "";
    }

    void checkVersion() {
        std::string latestVersion = getLatestVersion();
        if (!latestVersion.empty()) {
            // "v1.2.6" or "2.0.0" -> {major, minor, patch}; trailing text such as "beta" is ignored
            auto parse = [](std::string v, std::array<int, 3>& out) {
                if (!v.empty() && (v[0] == 'v' || v[0] == 'V')) v.erase(0, 1);
                std::vector<std::string> parts = Utils::split(v, '.');
                if (parts.size() < 3) return false;
                for (int i = 0; i < 3; ++i) {
                    if (parts[i].empty() || !std::isdigit((unsigned char)parts[i][0])) return false;
                    out[i] = std::atoi(parts[i].c_str());
                }
                return true;
            };
            std::array<int, 3> latest{}, current{};
            if (parse(latestVersion, latest) && parse(GW_VERSION, current) && latest > current) {
                std::cout << "\nA new update is available: https://github.com/kcleal/gw/releases/tag/" << latestVersion << std::endl;
            }
        }
    }

    void startVersionCheck() {
        std::thread versionCheckThread(checkVersion);
        versionCheckThread.detach(); // Detach the thread to run independently
    }
#endif

}
