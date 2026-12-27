// imgui_circos.h
// Circos plot of the current variant file, opened from the Variants table. Chromosomes are laid
// round a circle; variants at one place are blocks on variant rings, and SVs with two breakpoints
// are chords between their breakpoints. Drawn with ImGui draw lists in a dockable window.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "imgui.h"

namespace Manager { class GwPlot; }
namespace HGW { class VCFfile; class GwTrack; }

namespace Menu {

    // The Circos window (Manager::GwPlot::circosOpen), docked below the Variants table or floating
    void drawImGuiCircos(Manager::GwPlot* plot, bool& redraw);

    // Shows variant `index` of the current variant file as clicking its row in the Variants
    // table does, and selects that row
    void visitVariantRow(Manager::GwPlot* plot, int index);  // opens it in the alignment view

    // Rows of a variant file's labels that pass the Variants table's filters (the text filter and
    // the Expr filter, Label clauses included), as the table last worked them out
    struct VariantTableFilter {
        bool active{false};      // a filter is set
        bool complete{true};     // every record is read and decided; else the matches so far
        std::vector<int> rows;   // indices into the track's labels
        unsigned version{0};     // changes whenever active or rows change
    };
    // The filter of the track keyed as the table keys it (file name, else path)
    const VariantTableFilter& variantTableFilter(const std::string& trackKey);

namespace Circos {

    enum Kind { Del = 0, Dup, Inv, Ins, Bnd, Indel, Snv, Other, KindCount };
    const char* kindName(int kind);

    // Kind of a variant from its type (SVTYPE, or the VCF record class such as SNP or INDEL);
    // otherChrom: its second locus is on another chromosome
    int classify(const std::string& vartype, bool otherChrom);

    // Partner of a VCF breakend ALT such as "N]chr2:321]" or "[chr2:321[N" (1-based position
    // returned 0-based); false for single breakends and other alleles
    bool parseBreakend(const std::string& alt, std::string& chrom, int64_t& pos);

    struct Variant {
        int chrom{-1}, chrom2{-1};
        int64_t pos{0}, end{0};   // 0-based; end is on chrom2
        int ordinal{0};           // record number in the file, '--vcf-filter' applied
        uint8_t kind{Other};
        std::string id, vartype;
    };

    struct Chrom {
        std::string name;
        int64_t length{0};
        bool shown{false};
        bool fromData{false};     // length known only from the variants
        int variants{0};
    };

    // Past this many variants the plot asks before drawing them
    constexpr int guardLimit = 100000;

    // A stretch of a chromosome drawn on the ring, [start, end) 0-based: the whole chromosome, or
    // with clusters on, one cluster of variants with a little padding
    struct Segment {
        int chrom{-1};
        int64_t start{0}, end{0};
    };

    struct State {
        std::string source;                       // file drawn
        std::vector<Chrom> chroms;
        std::unordered_map<std::string, int> chromIndex;
        std::vector<Variant> variants;
        std::unordered_map<std::string, int> byLocus;  // chrom:pos:id -> variant
        int kindCounts[KindCount]{};
        bool scanning{false}, scanDone{false};
        bool guardPending{false};   // waiting for "Are you sure?" past guardLimit
        bool guardAccepted{false};
        bool truncated{false};      // the user chose to draw only the first guardLimit
        std::shared_ptr<HGW::VCFfile> vcf;
        std::shared_ptr<HGW::GwTrack> track;

        // View: zoom about the canvas centre, pan in screen pixels
        float zoom{1};
        ImVec2 pan{0, 0};
        // Asked for by the toolbar, done when the plot is next laid out
        int zoomSteps{0};        // presses of zoom in (+) or zoom out (-)
        bool zoomToView{false};  // to the region shown in the alignment view
        bool showCoverage{false};
        int hovered{-1}, selected{-1};

        // Clusters: only the parts of chromosomes with variants are drawn; variants within
        // clusterKb of each other on a chromosome are one cluster
        bool clusters{false};
        int clusterKb{1000};
        // Chromosomes chosen by the 'circos chroms' command, kept for files read later: names
        // ("chr1" or "1"), or one of all / main / autosomes / variants. Empty: the default
        std::vector<std::string> chromChoice;

        // The Variants table's filters: only the variants whose rows pass them are drawn
        bool filtered{false};
        bool filterComplete{true};   // the table has decided every record
        std::vector<uint8_t> pass;   // per variant, while filtered
        int passCount{0};
        int passKindCounts[KindCount]{};
        unsigned filterVersion{0};   // the table's version last applied
        unsigned filterStamp{0};     // changes whenever what passes changes
        size_t filterVariants{0};

        // Last frame, for hit tests and the UI tests
        ImVec2 canvasMin{0, 0}, canvasMax{0, 0};
        ImVec2 buttonMin{0, 0}, buttonMax{0, 0};  // Circos button in the Variants table
        ImVec2 zoomOutAt{0, 0}, zoomInAt{0, 0}, zoomViewAt{0, 0};  // middles of the zoom buttons
        ImVec2 clusterFieldMin{0, 0}, clusterFieldMax{0, 0};  // cluster size field in the toolbar
        int drawnVariants{0}, hiddenVariants{0};  // hidden: chromosome not shown; filtered ones are neither
        float dockWant{0};          // height the docked window asks for: a square plot under the toolbar
        int coverageSampled{0};     // coverage bins read so far
        bool coverageDone{false};
        float coverageMax{0};       // deepest bin sampled
    };
    State& state();

    // Forgets the file drawn, so the next frame reads it again
    void reset();

    // Shows the chromosomes named, or a preset (all, main, autosomes, variants), now and in
    // files read later; an empty list goes back to the default (the main chromosomes)
    void chooseChromosomes(const std::vector<std::string>& choice);

    // Segments drawn round the ring, in order, for the chromosomes shown
    const std::vector<Segment>& segments();

    // Screen point to click to visit variant i, as laid out in the last frame; false when it is
    // not drawn (a hidden chromosome, off screen)
    bool variantPoint(int i, ImVec2& out);

    // Screen point in the middle of the rings at a position, as laid out in the last frame; false
    // when its chromosome is not drawn. The point may be off screen
    bool ringPoint(const std::string& chrom, int64_t pos, ImVec2& out);

}  // namespace Circos
}  // namespace Menu
