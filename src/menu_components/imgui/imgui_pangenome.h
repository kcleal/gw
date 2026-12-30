// imgui_pangenome.h
// Pangenome window: the bubbles of a pangenome graph over the region in view, drawn off the
// linear reference (the graph's backbone). Read from a deconstructed pangenome VCF (pangenome.h),
// by default the published HPRC graph whose backbone is the open genome, streamed.
//
// Over the graph, and by itself unless the graph is asked for, the sample's haplotypes: a row
// each, with its variants and how many of the graph's assemblies have them (sample_haplotypes.h,
// drawn by imgui_pangenome_rows.cpp).
#pragma once

#include <atomic>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "imgui.h"
#include "pangenome.h"
#include "sample_haplotypes.h"

namespace Manager { class GwPlot; }

namespace Menu {

    // The Pangenome window (Manager::GwPlot::pangenomeOpen), floating over the alignments
    void drawImGuiPangenome(Manager::GwPlot* plot, bool& redraw);

namespace PangenomeView {

    // Regions wider than this are not read: the window asks to zoom in
    constexpr int maxSpan = 2000000;
    // and wider than this, the sample's haplotypes are not worked out
    constexpr int maxRowsSpan = 500000;

    struct Job {
        std::shared_ptr<Pangenome::Source> source;
        bool open{false};            // open the source first
        std::string chrom;
        int start{0}, end{0};
        std::atomic<bool> cancel{false}, done{false};
        std::shared_ptr<Pangenome::Window> result;
    };

    // One thing drawn for a bubble, for hit tests: an allele's node or arc, the reference node,
    // or a column of the small-variant strip
    struct Item {
        int bubble{-1}, allele{0};
        ImVec2 min, max;
    };

    // The path one of the sample's haplotypes takes through a bubble: the one most of the reads
    // with its HP tag are on. The rest are mostly slips of a base or two in a repeat
    struct Haplotype {
        int allele{-2};              // -1: what they have is not in the graph; -2: no read has the tag
        int on{0}, of{0};            // the reads on it, of those with the tag
        int second{-2}, secondOn{0}; // another path a good share of them are on; -2: none
    };

    // Loaded reads that span a bubble, by the allele they are on: each read's bases across the
    // bubble are aligned to every allele, and the read is given to the one it differs from least
    struct Support {
        std::vector<int> reads;   // per allele; those under the least asked for count as none
        std::vector<int> raw;     // per allele, as counted
        int spanning{0};          // reads across the whole bubble
        // Of the unexplained, those a path is closest to, though not close enough for them to be on it
        std::vector<int> closeBy;
        // Per allele: the share of bases that agree in each read aligned to it, summed, and how
        // many reads that is over
        std::vector<float> identSum;
        std::vector<int> identN;
        int unexplained{0};       // reads across the bubble on no path: what they have is not in the graph
        int clipped{0};           // reads counted that end soft-clipped inside the bubble
        std::vector<int> hp1, hp2;  // per allele, the reads tagged HP 1 and HP 2
        bool phased{false};       // some read counted carries an HP tag
        int off[3]{0, 0, 0};      // of the unexplained: untagged, HP 1, HP 2
        Haplotype hap[2];         // the path of HP 1 and of HP 2
        bool counted{false};      // false: alleles all the same length, or no read spans it
        bool stale{false};        // the reads have changed since: shown until it is counted again
    };

    // A read on a path through a bubble, and a path with its reads, for the paths dialog
    struct PathRead {
        std::string qname;
        float identity{-1.0f};  // share of its bases that agree with the path; below 0: not aligned
        bool clipped{false};
        int hp{0};              // its HP tag, 0 none
        int length{0};          // its bases across the bubble, for a read on no path
        int closest{-1};        // where it fits several paths about as well and is on the one with
        int over{0};            // the most reads: the closest, and how many fewer differences that has
        int allele{-1};         // the path it is on, -1 none
        int fits{-1};           // for an untagged read: the haplotype whose path is closest to it,
                                // 0 both alike, -1 where there are not two to choose from
    };
    struct PathRow {
        int allele{0};
        std::vector<PathRead> reads;
        float identity{-1.0f};  // the mean over its reads
        int number{0};          // 'Path 1' ... for those reads are on, 0 for the rest. Kept while
                                // the dialog stays on the bubble, so the view can pan under it
        int hp1{0}, hp2{0};     // its reads tagged HP 1 and HP 2
        int moved{0};           // of its reads, those a little closer to another path
    };

    // The allele dialog: what is known of one allele of a bubble, the reads across it, and one
    // of them laid against the allele (with the reference bases either side of it), base by base
    constexpr int noAllele = -3;  // AlignView::allele with no path chosen
    constexpr int untagged = -4;  // and with the reads that have no HP tag chosen

    struct AlignView {
        bool open{false};
        std::shared_ptr<Pangenome::Window> win;  // kept while the dialog is on one of its bubbles
        int bi{-1};
        int allele{0};                  // the path chosen; -1: the reads that are on none; noAllele: nothing is
        int against{0};                 // the path the read is laid against: its own, or the closest
        std::string chrom;
        std::string qname;              // the read aligned; empty: none yet
        std::string lastClicked;        // read last clicked in the alignment view, to follow it
        std::string markedKey;          // what the marks in the alignment view were made for
        int markedCount{0};             // reads marked
        std::vector<PathRow> paths;     // the bubble's paths and the reads on each, as listed
        std::string pathsKey;           // what they were listed for
        std::vector<PathRead> unlike;   // reads across the bubble that are unlike every path
        bool phased{false};             // some read listed carries an HP tag
        Haplotype hap[2];               // the path of HP 1 and of HP 2
        std::vector<PathRead> hapReads[3];  // the reads by HP tag, [0] those without
        bool showEmpty{false};          // list the paths without reads too
        int listMax{50};                // reads listed under each path, until more are asked for
        bool place{false};              // just opened: put the dialog clear of its bubble
        int scrollTo{-1};               // alignment column to bring into view
        int lo{0};                      // reference position of the first base either is taken from
        std::string read, flankL, flankR, refSeq;
        std::string rowAllele, rowRead; // the alignment, '-' where one has no base
        std::vector<uint8_t> inAllele;  // per column: the allele's own bases, not its flanks
        std::string note;               // why there is none
        int matches{0}, mismatches{0}, insertions{0}, insertedBases{0}, deletions{0}, deletedBases{0};
    };

    // The rows of the sample's haplotypes
    struct RowsJob {
        std::shared_ptr<SampleHaplotypes::Input> in;
        std::atomic<bool> cancel{false}, done{false};
        std::shared_ptr<SampleHaplotypes::Result> result;
    };

    struct RowItem { int row{0}, variant{0}; float x{0}; ImVec2 min, max; float x0{0}, x1{0}; };  // x: its middle; x0, x1: the feet of an arc, which may be out of view, else the same. Of those under the line, variant is into extras

    constexpr int rowsPast = 10000;  // how far past the view haplotypes are worked out, to compare by
    struct RowsView {
        std::shared_ptr<SampleHaplotypes::Result> result;
        std::vector<uint64_t> resultReads;  // what it was made from: a read each, as readMark has it
        std::vector<std::pair<int, int>> resultSpans;  // and where those are
        const void* resultWindow{nullptr};
        int resultBam{-1}, resultHaps{0};
        std::string key;                    // the reads and region it is of, or that are being worked on
        std::shared_ptr<RowsJob> job;
        std::shared_ptr<SampleHaplotypes::Input> gather;  // reads being taken in, a few each frame
        size_t atCollection{0}, atRead{0};
        std::string gatherKey;
        int keepOneIn{1};                   // at very high coverage only so many of the reads are used
        std::string ref, refChrom;          // reference bases about the view, from refLo
        int refLo{0};
        int bam{0};                         // the file whose reads these are, where several are open
        std::vector<RowItem> items, under;  // last frame, for hit tests: variants, and what only the assembly compared has
        ImVec2 min{0, 0}, max{0, 0};
        // The label of each row, and the name in it of the closest assembly, which can be clicked
        struct Label { ImVec2 min{0, 0}, max{0, 0}; float nameL{0}, nameR{0}; int hap{-1}; };
        Label labels[SampleHaplotypes::mostHaps];
        struct Nearest { const void* of{nullptr}; int lo{0}, hi{0}, only{-1}; SampleHaplotypes::Closest c; };
        Nearest nearest[SampleHaplotypes::mostHaps];  // as last worked out
        int rowsRoom{2};                    // the most rows drawn so far of this file: the window keeps room for them
        int roomBam{-1}, roomHaps{0};       // and what that was for

        // The variant dialog. It keeps the result its variant is of
        bool open{false}, place{false};
        std::shared_ptr<SampleHaplotypes::Result> of;
        int row{0}, variant{-1};
        bool marked{false};                 // its reads are outlined in the alignment view
        std::string only;                   // just this one of them
        std::string markedKey;
        int markedCount{0};
    };

    struct State {
        RowsView rows;
        bool showRows{true};                 // the haplotype rows, wherever reads are open
        bool showGraph{false};               // the graph under them. With no reads it is all there is
        // Of the rows, what has a colour: variants the pangenome, or the assembly compared, does
        // not share; or, off, those it does
        bool colourDiffs{true};
        // 'sort pangenome' by the haplotypes of this result, not by paths of the graph
        std::shared_ptr<SampleHaplotypes::Result> sortSides;
        AlignView align;
        bool alignWanted{false};             // 'pangenome align', until the reads are counted
        int stepWanted{0};                   // 'pangenome next' (1) or 'prev' (-1), the same
        std::string requested;        // file given to the 'pangenome' command; empty: the published one
        std::string path, name;       // file in use
        std::string cacheDir;         // where a remote file's index is kept
        std::shared_ptr<Pangenome::Source> source;
        std::shared_ptr<Pangenome::Window> window;
        std::shared_ptr<Job> job;
        std::string error;
        int maxHaps{2};               // of a sample without HP tags: rows for as many haplotypes as this, if its reads show them
        bool autoHeight{true};        // the window is as high as what it shows needs, until it is dragged to another height
        float setHeight{0};           // what it was last set to
        std::vector<int> haplotypes;  // haplotypes with data, as indices into source->haplotypes
        int hap{-1};                  // selected haplotype, -1 none
        std::string lengthChecked;    // file and chromosome last compared for length
        std::string hapWanted;        // chosen by name before the file is read
        int maxAlleles{4};            // alternative alleles drawn per bubble, commonest first
        bool showOptions{false};      // the row of options under the title bar
        bool optionsLoaded{false};
        std::set<const void*> optionsChanged;  // by hand, and not yet in the settings file
        bool bothEnds{false};         // a curve back to the backbone from the allele's end as well
        // Reads of the region in view counted on the alleles of each bubble drawn
        bool showSupport{true};
        // The reads of a phased BAM: false, each haplotype has the one path most of its reads are
        // on; true, every path a read is on is shown
        bool allPaths{false};
        bool phased{false};           // reads with HP tags have been seen, so there is that choice
        int minSupport{0};            // reads an allele or a base needs before it counts as seen; 0: by depth (leastReads)
        std::unordered_map<int, Support> support;  // by bubble index in the window
        std::string supportKey;                    // the reads the counts are of
        std::shared_ptr<Pangenome::Window> supportWindow;  // the window its indices are into
        int supportLeast{-1};                      // the minSupport the counts were trimmed with
        bool supportAll{false};                    // and the allPaths
        int supportPending{0};                     // bubbles drawn whose reads are still being counted
        double supportSince{0};                    // when that counting began
        // First lane of each bubble's block, packed once per window (packLanes)
        std::vector<int> baseLane;
        const void* lanesWindow{nullptr};
        int lanesAlleles{0};
        bool lanesBothEnds{false};
        std::vector<int> delLane;  // lane below the backbone of each bubble's deletion allele
        int delLanes{0};

        // Reads sorted by the path they take through the bubbles ('sort pangenome'): the
        // bubbles where the loaded reads split, and the allele of each path at each (-1: none)
        std::vector<Pangenome::Bubble> pathBubbles;
        std::vector<std::vector<int>> paths;
        std::vector<std::vector<int>> pathClasses;  // per path bubble: alleles of one length as one
        std::string pathsChrom, pathsTried, sortNote;
        // The sort is by the paths of one bubble, as the paths dialog lists them, not by all
        // the bubbles in view. sortSiteNext: asked for, for the next 'sort pangenome'
        bool sortSite{false}, sortSiteNext{false};
        uint64_t sortBubble{0};
        int pathsStart{0}, pathsEnd{0};  // extent of the reads the paths were made from

        bool dragged{false};   // the press in the canvas became a drag
        double panCarry{0};    // part of a base left over from panning

        // Last frame, for hit tests and the UI tests
        ImVec2 canvasMin{0, 0}, canvasMax{0, 0};
        std::vector<Item> items;
        int drawnBubbles{0}, smallBubbles{0}, lanes{0};
        int lanesDown{0};             // lanes taken below the backbone
        float scrollY{0}, scrollMax{0}, scrollMin{0};  // vertical scroll of the lanes, for stacks taller than the window
    };
    State& state();

    // Puts back the marks on the reads of the path chosen in the paths dialog, once reads have
    // been loaded again
    void remarkReads(Manager::GwPlot* plot);

    // Reads an allele needs, of those across its bubble, before it is drawn as one the sample has:
    // State::minSupport, or with that at 0 one in twenty, so that at high coverage the odd read
    // with an error in it does not put every allele forward
    int leastReads(int across);

    // Takes the options as they were left, from the settings file. Only the first time: before a
    // command changes one, or the window is drawn
    void loadOptions(Manager::GwPlot* plot);

    // How much of the pangenome has a variant, "4 of 88 (5%)", for the popups of the reads and of
    // variant tracks. kind: 'S' to the base seq, 'I' or 'D' of len bases; pos the first base
    // changed, or that the inserted ones are before. Empty where the pangenome is not read there
    std::string frequencyOf(const std::string& chrom, int pos, char kind, int len, const std::string& seq);
    // The same for the ALTs of a line of a VCF; empty for those with no size or place to go by
    std::string frequencyOfVcf(const std::string& line);

    // Forgets the file in use, so the next frame opens it again
    void reset();

    // Works out the paths the loaded reads of the selected region take through the bubbles of
    // the window read, for 'sort pangenome'. False, with State::sortNote, when there are none
    bool computePaths(Manager::GwPlot* plot);

}  // namespace PangenomeView
}  // namespace Menu
