// imgui_pangenome.h
// Pangenome window: the bubbles of a pangenome graph over the region in view, drawn off the
// linear reference (the graph's backbone). Read from a deconstructed pangenome VCF (pangenome.h),
// by default the published HPRC graph whose backbone is the open genome, streamed.
#pragma once

#include <atomic>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "imgui.h"
#include "pangenome.h"

namespace Manager { class GwPlot; }

namespace Menu {

    // The Pangenome window (Manager::GwPlot::pangenomeOpen), floating over the alignments
    void drawImGuiPangenome(Manager::GwPlot* plot, bool& redraw);

namespace PangenomeView {

    // Regions wider than this are not read: the window asks to zoom in
    constexpr int maxSpan = 2000000;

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

    // Loaded reads that span a bubble, by the allele whose length they match: a read's
    // insertions less its deletions across the bubble against each allele's length less the
    // reference's. Only bubbles whose alleles differ in length can be told apart this way
    struct Support {
        std::vector<int> reads;   // per allele
        int spanning{0};          // reads across the whole bubble
        int unmatched{0};         // of those, reads no allele's length fits
        bool counted{false};      // false: alleles all the same length, or no read spans it
    };

    struct State {
        std::string requested;        // file given to the 'pangenome' command; empty: the published one
        std::string path, name;       // file in use
        std::shared_ptr<Pangenome::Source> source;
        std::shared_ptr<Pangenome::Window> window;
        std::shared_ptr<Job> job;
        std::string error;
        std::vector<int> haplotypes;  // haplotypes with data, as indices into source->haplotypes
        int hap{-1};                  // selected haplotype, -1 none
        std::string hapWanted;        // chosen by name before the file is read
        int maxAlleles{4};            // alternative alleles drawn per bubble, commonest first
        // Reads of the region in view counted on the alleles of each bubble drawn
        bool showSupport{true};
        std::unordered_map<int, Support> support;  // by bubble index in the window
        std::string supportKey;                    // what the counts were worked out for
        // First lane of each bubble's block, packed once per window (packLanes)
        std::vector<int> baseLane;
        const void* lanesWindow{nullptr};
        int lanesAlleles{0};
        std::vector<int> delLane;  // lane below the backbone of each bubble's deletion allele
        int delLanes{0};

        // Reads sorted by the path they take through the bubbles ('sort pangenome'): the
        // bubbles where the loaded reads split, and the allele of each path at each (-1: none)
        std::vector<Pangenome::Bubble> pathBubbles;
        std::vector<std::vector<int>> paths;
        std::vector<std::vector<int>> pathClasses;  // per path bubble: alleles of one length as one
        std::string pathsChrom, pathsTried, sortNote;
        int pathsStart{0}, pathsEnd{0};  // extent of the reads the paths were made from

        bool dragged{false};   // the press in the canvas became a drag
        double panCarry{0};    // part of a base left over from panning

        // Last frame, for hit tests and the UI tests
        ImVec2 canvasMin{0, 0}, canvasMax{0, 0};
        std::vector<Item> items;
        int drawnBubbles{0}, smallBubbles{0}, lanes{0};
        float scrollY{0}, scrollMax{0};  // vertical scroll of the lanes, for stacks taller than the window
    };
    State& state();

    // Forgets the file in use, so the next frame opens it again
    void reset();

    // Works out the paths the loaded reads of the selected region take through the bubbles of
    // the window read, for 'sort pangenome'. False, with State::sortNote, when there are none
    bool computePaths(Manager::GwPlot* plot);

}  // namespace PangenomeView
}  // namespace Menu
