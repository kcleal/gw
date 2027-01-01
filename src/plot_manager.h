//
// Created by Kez Cleal on 25/07/2022.
//

#pragma once

#include <set>
#include <iostream>
#ifdef __APPLE__
    #include <OpenGL/gl.h>
#endif

#include "htslib/faidx.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/vcf.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"

#include <chrono>
#include <cmath>
#include <future>
#include <functional>
#include <filesystem>
#include <GLFW/glfw3.h>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

struct ImFont;  // Forward declaration for Dear ImGui font handle

#include "ankerl_unordered_dense.h"
#include "BS_thread_pool.h"
#include "drawing.h"
#include "glfw_keys.h"
#include "hts_funcs.h"
#include "index_build.h"
#include "navigation.h"
#include "notices.h"
#include "menu.h"
#include "parser.h"
#include "utils.h"
#include "segments.h"
#include "themes.h"
#include "undo.h"
#include "export_definitions.h"

#define SK_GL
#if !defined(OLD_SKIA) || OLD_SKIA == 0
    #include "include/gpu/ganesh/GrBackendSurface.h"
    #include "include/gpu/ganesh/gl/GrGLDirectContext.h"
    #include "include/gpu/ganesh/gl/GrGLInterface.h"
    #include "include/gpu/ganesh/gl/GrGLBackendSurface.h"
    #include "include/gpu/ganesh/SkSurfaceGanesh.h"
#else
    #include "include/gpu/GrBackendSurface.h"
    #include "include/gpu/GrDirectContext.h"
    #include "include/gpu/gl/GrGLInterface.h"
#endif
#include "include/encode/SkPngEncoder.h"
#include "include/core/SkCanvas.h"
#include "include/core/SkColorSpace.h"
#include "include/core/SkSurface.h"


namespace Manager {

    // A .2bit genome is converted once to an indexed FASTA in the GW downloads folder and
    // 'reference' becomes that FASTA. False (with a message) if the conversion failed
    bool resolveTwoBitReference(std::string &reference, const std::string &iniPath);

    // A named feature (gene, transcript, BED name) from the loaded tracks, for typing a name
    struct FeatureName {
        std::string name, chrom;
        int start{0}, end{0};
    };


    // For a name that is not found, in a genome that GW has no gene names for
    inline constexpr const char *noGeneNames = "Genes can be found by name in hg38, hg19 and T2T-CHM13. In this genome, open a gene track first";


    class CloseException : public std::exception {};

    typedef ankerl::unordered_dense::map< std::string, std::vector<int>> map_t;
    typedef std::vector< map_t > linked_t;

    enum Show {
        SINGLE,
        TILED,
        SETTINGS
    };


    class HiddenWindow {
    public:
        HiddenWindow () = default;
        ~HiddenWindow () = default;
        GLFWwindow *window{nullptr};
        void init(int width, int height);
    };

    /*
     * Deals with managing all data and plotting
     */
    class EXPORT GwPlot {
    public:
        GwPlot(std::string reference, std::vector<std::string> &bampaths, Themes::IniOptions &opts, std::vector<Utils::Region> &regions,
               std::vector<std::string> &track_paths);
        ~GwPlot();
        long frameId;  // number of frames rendered
        int fb_width, fb_height;  // frame buffer size
        double xPos_fb, yPos_fb;  // mouse position in frame buffer coords
        float monitorScale, gap;
        // monitorScale is the screen's content scale times uiScale (--scale). displayScale is the
        // content scale alone: window size x displayScale = framebuffer size where the OS scales.
        // uiScale 0 leaves the scale to the 'ui_scale' setting, which by default follows the window size.
        float uiScale{0}, displayScale{1};
        // How much more space than usual goes between and around things (bars, gaps between tracks,
        // icon buttons): 1 on a laptop sized window, more in one that fills a large monitor
        float roomy{1};
        float wantedUiScale(float &room) const;  // for the current window size; sets room as well
        int systemFontSize();        // GW's text size, following the system's own text size setting
        void syncDisplaySettings();  // applies a changed ui_scale, font_size or system_font_size
        bool multisample{false};     // the window has multisampling, see init()
        bool glIsES{false};          // drawing with OpenGL ES, not desktop OpenGL
        void useMultisample();       // call before drawing ImGui
        int samMaxY;
        int regionSelection, variantFileSelection;
        bool drawToBackWindow;
        bool triggerClose;
        bool redraw;
        bool processed;
        bool drawLine;
        bool drawLocation;
        bool commandDialogOpen{false};
        bool commandBarVisible{true};  // ImGui command bar docked along the bottom edge
        float commandBarSpace{0};      // framebuffer pixels reserved for the command bar, set by setScaling()
        bool openDialogOpen{false};
        bool helpDialogOpen{false};
        std::string helpTopic;         // what the Help window should turn to: a command, "key" or "hotkeys"
        void openHelp(const std::string& topic) { helpTopic = topic; helpDialogOpen = true; }
        bool closeDialogOpen{false};
        bool shareDialogOpen{false};
        bool bundleDialogOpen{false};
        // The bundle these files came from, and where they were unpacked, see bundle.h
        std::string bundlePath, bundleFolder;
        // Messages shown over the plot, see notices.h. Any thread may call notify(): what went wrong, the
        // file it is about, and a button that runs a command. It does not write to the terminal
        Notices::Queue notices;
        void notify(const std::string& text, const std::string& path = "", const std::string& button = "", const std::string& command = "") {
            notices.push({text, path, button, command});
        }
        // Shows what a command printed when it came from a menu, button or key: errors as a notice, anything
        // else in the Output window. 'held' has the notices made while it ran
        void showCommandOutput(const std::string& captured, Notices::Held& held);
        // Files opened with no index beside them, see index_build.h
        Index::Waiting indexing;
        bool askForIndex(const std::string& path, bool vcf_as_track, bool bed_as_track);  // true: it opens later, if at all
        void updateIndexing();  // once a frame
        void noteIndexState(const std::string& path);  // of a file just opened: a notice if its index is out of date
        bool quitPending{false};    // asking what to do with unsaved labels before closing
        bool quitConfirmed{false};
        bool trackManagerOpen{false};
        bool labelTableDialogOpen{false};
        bool labelTableDocked{true};
        bool toolsDocked{true};     // Tools shares the right-hand dock with the Variants table
        bool toolsCollapsed{false};
        bool labelTableCollapsed{false};
        float labelTableWidth{260.0f}; // logical pixels; dock width, resized from the left edge
        // Circos plot of the current variant file, opened from the Variants table (imgui_circos.cpp)
        bool circosOpen{false};
        bool circosDocked{true};
        bool circosCollapsed{false};
        // Pangenome window: graph bubbles over the region in view (imgui_pangenome.cpp)
        bool pangenomeOpen{false};
        bool pangenomeDocked{true}, pangenomeCollapsed{false};  // docked above the chromosome bar
        float pangenomeDockHeight{260.0f}, pangenomeTitleHeight{26.0f};  // logical pixels
        // Its paths dialog, which shares the right-hand dock
        bool pangenomePathsOpen{false}, pangenomePathsDocked{false}, pangenomePathsCollapsed{false};
        int lastDrawingWidth{0};
        std::string cachedTileLayout;
        // Info popups (Read info, coverage, Track info, Sequence, Amino acids). Docked, each kind
        // is one window in the right-hand dock showing one popup, with a drop-down for the rest.
        enum PopupKind { PopupRead = 0, PopupCoverage, PopupTrack, PopupSequence, PopupAminoAcid, PopupKindCount };
        bool popupDocked[PopupKindCount]{};
        bool popupCollapsed[PopupKindCount]{};
        int popupShown[PopupKindCount]{-1, -1, -1, -1, -1};   // uid each docked group shows
        int popupNewest[PopupKindCount]{-1, -1, -1, -1, -1};  // newest uid seen, so a new popup is shown
        float popupDockWant[PopupKindCount]{};                 // height each docked group's contents want
        bool hasPopups(int kind) const {
            switch (kind) {
                case PopupRead: return !readPopups.empty();
                case PopupCoverage: return !covPopups.empty();
                case PopupTrack: return !trackPopups.empty();
                default:
                    for (const auto& sp : seqPopups)
                        if ((sp.kind == SeqPopup::AminoAcid) == (kind == PopupAminoAcid)) return true;
                    return false;
            }
        }
        bool dockedPopupsOpen() const {
            for (int k = 0; k < PopupKindCount; ++k)
                if (popupDocked[k] && hasPopups(k)) return true;
            return false;
        }
        // Docks or floats Tools, Variants and every kind of info popup ('dock_windows' in .gw.ini)
        void setAllDocked(bool docked) {
            toolsDocked = labelTableDocked = circosDocked = pangenomeDocked = pangenomePathsDocked = docked;
            for (bool& d : popupDocked) d = docked;
        }
        bool rightDockOpen() const {
            return showUIOverlay && !drawToBackWindow &&
                   ((labelTableDialogOpen && labelTableDocked) || (commandDialogOpen && toolsDocked) ||
                    (circosOpen && circosDocked && !variantTracks.empty()) ||
                    (pangenomeOpen && pangenomePathsOpen && pangenomePathsDocked) ||
                    dockedPopupsOpen());
        }
        // Framebuffer pixels the docked Pangenome window takes between the tracks and the chromosome
        // bar: no more than leaves the rest of the view to the reads
        float pangenomeDockSpace() const {
            if (!pangenomeOpen || !pangenomeDocked || !showUIOverlay || drawToBackWindow || mode != Show::SINGLE) return 0;
            const float h = (pangenomeCollapsed ? pangenomeTitleHeight : pangenomeDockHeight) * monitorScale;
            return std::floor(std::min(h, (float)fb_height * 0.6f));
        }
        // Framebuffer width of the right-hand dock, 0 when nothing is docked
        int dockWidth() const {
            return rightDockOpen() ? (int)(std::min(labelTableWidth * monitorScale, fb_width * 0.5f)) : 0;
        }
        int drawingWidth() const {
            // The page scroll bar sits between the plot and the dock
            return std::max(1, fb_width - (int)pageScrollBarWidth() - dockWidth());
        }
        // Page scrolling. In the interactive single view, when the alignment panes and tracks need
        // more height than the window has (each pane keeps at least MIN_PANE_PX), the part between
        // the reference rows and the chromosome slider scrolls; the rows above and below stay put,
        // and a scroll bar appears at the right of the plot.
        // The layout (panes, collections, tracksTop) is in window pixels with the scroll applied,
        // so drawing and every hit test need no conversion. Headless drawing never scrolls.
        float pageScroll{0};  // framebuffer pixels scrolled down, 0..pageExtra
        float pageExtra{0};   // framebuffer pixels of the page below the window; 0 when it all fits
        // Framebuffer pixels of page below the window that the user set, by dragging the grip at
        // the foot of the page (the lowest track, or pane, grows and the page runs on below the
        // window) or a line that moves height between a pane and a track. Once set (pagePinned)
        // the page keeps its height and panes only keep MIN_ALIGN_PX each; it is dropped when
        // files or tracks are opened or closed. Runtime only.
        float pageGrow{0};
        bool pagePinned{false};
        void pinPage();  // keep the page at its current height from now on
        float pageFootY() const { return pageViewBottom() + pageExtra - pageScroll; }  // window y of the page's foot
        bool pageFootGripShown() const;  // the foot of the page can be dragged
        void beginPageFootDrag(float y);  // a press on the grip at the foot, at window y
        void dragPageFoot(float y);       // the grip moved to window y: the lowest track or pane follows
        bool dragPanelTop(float y);       // the line between the panes and the tracks moved to y
        static constexpr float MIN_PANE_PX = 160.0f;      // per alignment pane (x monitorScale)
        static constexpr float PAGE_SCROLLBAR_PX = 14.0f;  // width kept for the page scroll bar (x monitorScale)
        bool pageScrollEnabled() const {
            return showUIOverlay && !drawToBackWindow && !remoteCommand && mode != Show::TILED;
        }
        // The page scroll bar takes a strip at the right only while the page is taller than the window
        float pageScrollBarWidth() const {
            return (pageScrollEnabled() && pageExtra > 0) ? PAGE_SCROLLBAR_PX * std::max(1.0f, monitorScale) : 0.0f;
        }
        float pageViewTop() const { return refSpace; }                     // top of the scrolling part
        float pageViewBottom() const { return (float)fb_height - sliderSpace; }  // its bottom
        void setPageScroll(float y);  // clamps, then redraws if it moved
        void wheelScroll(double yoffset);  // mouse_wheel = scroll: the reads under the pointer, else the page
        // The selector in Tools > Markers & ROI. Once armed, the next drag across the plot marks a
        // region of interest, or the next click places a marker; Esc cancels
        enum class PlotPick { NONE, ROI, MARKER };
        PlotPick plotPick{PlotPick::NONE};
        std::string plotPickName;      // the name given to the region of interest
        uint32_t plotPickColour{0};    // its ARGB colour; 0 = the theme's region-of-interest colour
        bool plotPickDragging{false};  // pressed on the plot with the selector armed
        float plotPickStartX{0}, plotPickCurX{0};  // framebuffer x where it was pressed and is now
        int plotPickRegion{0};         // the region column it started in
        bool plotPickAt(float x, float y) const;  // a pick can start at (x, y)
        int basePosAt(int regionIdx, float x) const;  // 1-based position under x in that region
        void finishPlotPick(float x);  // released at x: add the marker or region of interest
        double wheelRows{0};  // part rows of wheel movement not yet scrolled
        struct PageFootDrag { float startPageY{0}, startH{0}, startGrow{0}, lastDelta{0}; int track{-1}; };
        PageFootDrag pageFootDrag;
        int pagePinBams{-1}, pagePinTracks{-1};  // what was open when the page was pinned
        void clipToPage(SkCanvas *canvas) const;  // clip to the scrolling part, when the page scrolls
        // The reads and coverage of a page taller than the window are drawn on pageSurface, page
        // tall, in page pixels (window y + pageScroll). It keeps them between frames like the
        // cached frame does, so a scroll step copies other rows of it rather than redrawing.
        sk_sp<SkSurface> pageSurface;
        bool pageSurfaceValid{false};  // false: pageSurface holds nothing usable
        bool pageFitsInMemory() const;
        bool usePageCanvas();                       // whether this frame draws on pageSurface; sizes it
        void copyPageToWindow(SkCanvas *canvas);    // the page rows in view onto the window raster
        // Collections out of view in the frame being drawn, with the draw flags they had
        struct PageDeferred { size_t index; bool coverage, reads; };
        std::vector<PageDeferred> pageDeferred;
        void scrollPage(float dy) { setPageScroll(pageScroll + dy); }
        bool terminalOutput;  // recoverable runtime errors and output sent to terminal or outStr
        bool debug_gw{false};    // general debug information
        bool showUIOverlay{false};  // set to true when startUI loop is entered, reserves top menu space
        int translation_hover_frame{-1};   // -1 = no hover preview
        bool translation_hover_active{false};
        bool translation_row_locked{false};  // set while any frame is picked in translationFrames
        int translationFrames{0};  // frames picked by clicking the lanes, one bit each
        float translationHeight() const;
        // The pieces of the line tool's guide in the translation track: through the lanes, leaving
        // out the amino-acid letters (the row under the lanes, or the picked lanes that hold them)
        std::vector<std::pair<float, float>> translationGuideSpans() const;
        Drawing::TranslationLayout translationLayout() const;
        float totalCovY, covY, totalTabixY, tabixY, trackY, regionWidth, bamHeight, refSpace,
              bamGap{0},  // space below the line between alignment files
              sliderSpace, topMenuSpace{0};

        // Layout of the region columns and alignment panes, filled by setScaling(). Columns and
        // panes are laid out here once; drawing and every hit test read them, so they always agree.
        struct PaneLayout {
            float top{0};        // top of the coverage area
            float readTop{0};    // top of the read area (a collection's yOffset)
            float covH{0}, readH{0};
            double yScaling{0};
            float pH{0}, pointSlop{0}, textDrop{0};
            int rows{0};  // read rows shown; 0 means opts.ylim
        };
        std::vector<float> regionLefts, regionWidths;  // one per region, in framebuffer pixels
        std::vector<PaneLayout> panes;                 // one per visible alignment file, top to bottom
        float regionLeft(int i) const { return (i >= 0 && i < (int)regionLefts.size()) ? regionLefts[i] : 0.0f; }
        float regionW(int i) const { return (i >= 0 && i < (int)regionWidths.size()) ? regionWidths[i] : 0.0f; }
        int regionAt(float x) const;  // the column under x, clamped to the first and last
        int paneAt(float y) const;    // the pane whose coverage or reads span y, or -1
        // Region widths. A region's share of the plot width is its widthWeight over the sum of all
        // weights; a non-positive or non-finite weight counts as 1.
        static double regionWeight(const Utils::Region &rgn) {
            return (std::isfinite(rgn.widthWeight) && rgn.widthWeight > 0) ? (double)rgn.widthWeight : 1.0;
        }
        static constexpr float MIN_REGION_PX = 60.0f;  // narrowest column a divider drag allows (x monitorScale)
        int regionDividerAt(float x, float y) const;   // i when (x, y) is on the line between regions i-1 and i, else -1
        void dragRegionDivider(int i, float x);        // move that line to x, keeping both columns usable
        void setRegionWidths(const std::vector<float> &weights);  // empty: equal widths
        void normalizeRegionWeights();  // rescale widthWeights to average 1, so a new region (weight 1) gets an average width
        // After a change of column widths: rescale each changed region's span about its centre so
        // its bases per pixel stay as they were with `widths` and `spans` (one per region).
        void keepRegionScale(const std::vector<std::pair<int,int>> &spans, const std::vector<float> &widths);
        std::vector<std::pair<int,int>> dividerBaseSpans;  // regions and column widths when a divider was pressed
        std::vector<float> dividerBaseWidths;
        void layoutChanged();                          // re-lay out and redraw after a width or height weight change
        int regionDividerDrag{-1};                     // the divider being dragged, or -1
        // Alignment pane heights. A visible file's share of the alignment area is its weight over the
        // sum for the visible files. Kept by path, like bam_labels, so a weight survives reordering,
        // hiding and reopening; absent means 1.
        std::map<std::string, float> bam_height_weights;
        float bamHeightWeight(int bamIdx) const;
        int paneDividerAt(float x, float y) const;  // s when (x, y) is on the line between panes s-1 and s, else -1
        void dragPaneDivider(int s, float y);       // move that line to y, keeping both panes usable
        void setBamHeights(const std::vector<float> &weights);  // by file index; empty: equal heights
        int paneDividerDrag{-1};                    // the line being dragged, or -1
        // Alignment panes whose reads are fitted to the pane (autoscale), by path like bam_labels.
        // A fitted pane packs reads to their true depth and shrinks the row pitch to show them,
        // down to one device pixel per row; deeper reads scroll as usual.
        std::set<std::string> bam_fit;

        // Insertions opened up as gaps in the view, so the inserted bases show beside the
        // reference. Drawing stays linear: the gaps are opened when the frame image is copied out
        // (drawFrameWithGaps), and mouse x is mapped back across them (gapScreenToLinear).
        struct ExpandedInsertion { std::string chrom; int pos{0}; };  // pos: reference base the insertion precedes
        std::vector<ExpandedInsertion> expandedIns;
        struct InsGap {
            int regionIdx{0}, pos{0};
            int bases{0};    // longest insertion here among loaded reads
            int reads{0};    // reads with an insertion here
            float x{0};      // linear x of the insertion point
            float w{0};      // gap width in pixels
            float shift{0};  // width of the gaps before it in the same column
        };
        std::vector<InsGap> insGaps;
        // With gaps open, hover lookups map the pointer to the linear frame under the gaps; drags,
        // dividers and the slider keep screen pixels. xPos_fb holds the mapped x only after a hover.
        double xPosRaw_fb{0}, xPosMapped_fb{-1e9};
        bool xPosIsMapped{false};  // for the current frame, by column then position
        bool toggleExpandedInsertion(const std::string &chrom, int pos);
        void updateInsertionGaps();
        float gapBandTop() const;
        float gapBandBottom() const;
        float gapScreenToLinear(float x, float y, int *inGap = nullptr) const;
        float gapLinearToScreen(float x, int regionIdx) const;
        // The finished frame with the opened insertions and the centre line, as on screen
        void drawFrameWithGaps(SkCanvas *canvas, const sk_sp<SkImage> &image);
        void drawPictureWithGaps(SkCanvas *canvas, const sk_sp<SkPicture> &picture);
        void openGaps(SkCanvas *canvas, float bottom, const std::function<void(const SkRect &part, float shift)> &copy);
        void drawInsertionGap(SkCanvas *canvas, const InsGap &g);
        void drawCentreLines(SkCanvas *canvas);
        // max-view: regions longer than opts.max_view show coverage sampled from the index, no reads
        bool coverageOnly(const Utils::Region &rgn) const { return opts.max_view > 0 && rgn.end - rgn.start > opts.max_view; }
        void sampleCoverage(Segs::ReadCollection &cl, int bamIdx);
        bool coverageOnlyStale() const;
        void drawCoverageOnlyNote(SkCanvas *canvas, const Segs::ReadCollection &cl);
        bool bamFit(int bamIdx) const;
        void setBamFit(int bamIdx, bool fit);
        bool fitApplies(int bamIdx, int regionLen) const;  // fit is on and possible for this view
        int fitCapacity(float readH) const;                // most rows a pane of this height can fit
        void fitCollection(Segs::ReadCollection &cl, const PaneLayout &pane, bool &repack);
        double lastPaneDividerPress{-1};
        int lastPaneDividerIdx{-1};
        double lastDividerPress{-1};                   // seconds, for double-click to reset
        int lastDividerIdx{-1};
        int boundaryIndex{0};
        // Minimum vertical extents (multiply by monitorScale). Shared by setScaling()
        // and the divider-drag handler so the annotation panel can never squeeze the
        // alignment area out and paint over the reference row.
        static constexpr float MIN_TRACK_PX = 20.0f;  // per annotation track
        static constexpr float MIN_ALIGN_PX = 60.0f;  // reserved for coverage + reads

        // track pixel heights are determined by the below cached values. Here we cache them
        // and if they change the track heights are re-calculated
        void computeTrackHeights(float availableHeight);
        // Canvas y where the first annotation track starts. Drawing, borders, dividers
        // and click handling must all use this so they agree.
        float tracksTop() const;
        // A track's share of the drawing area (its height_fraction, or the default share).
        double trackFraction(const HGW::GwTrack &trk) const;
        // Canvas y where annotation track `trackIdx` starts.
        float trackTopOf(int trackIdx) const;
        // The feature row of a track under canvas y, laid out as drawTracks() draws it.
        int trackLevelAt(int trackIdx, int regionIdx, float y) const;
        // Scroll a track's feature rows by dy pixels (scrolling tracks only); true if it moved
        bool scrollTrackRows(int trackIdx, float dy);
        // How far a track's rows can scroll (0 when they fit)
        float trackScrollRange(int trackIdx) const;
        bool   tracksLayoutDirty{true};
        float  cachedAvailableHeight{-1.0f};
        size_t cachedNbams{SIZE_MAX};
        size_t cachedNTracks{SIZE_MAX};
        double cachedTabTrackHeight{-1.0};
        float  cachedMonitorScale{-1.0f};
        bool   cachedPageScroll{false};

        Drawing::drawContext ctx;

        std::ostringstream outStr;

        std::string lastCommandOutputAnsi;
        long lastCommandOutputFrame{0};
        size_t lastCommandOutputLatest{0};  // where the newest output starts in lastCommandOutputAnsi
        bool showCommandStatus{false};

        std::vector<char> pixelMemory;

        std::string reference;

        std::string ideogram_path;

        std::string inputText;

        std::string target_qname;
        // Highlighted, with all its alignments, once reads are next loaded (a jump from the split-read view)
        std::string pendingHighlightQname;
        // An alignment to scroll to once reads are next loaded, if it is stacked out of view. pos is 0-based
        struct PendingReveal {
            int regionIdx{-1};  // none
            std::string qname;
            long long pos{-1};
        };
        PendingReveal pendingReveal;
        // Views left by jumping between the alignments of a split read (Read info's locations), so
        // going back to one restores its place, sort and scroll instead of a fresh view
        struct AlignmentJumpView {
            int regionIdx{0};
            std::string chrom;
            int start{0}, end{0};
            Utils::SortType sortOption{Utils::SortType::NONE};
            int sortPos{-1};
            std::vector<std::pair<int, int>> scroll;  // bam index, vScroll
        };
        std::vector<AlignmentJumpView> alignmentJumpViews;

        std::vector<std::string> bam_paths;
        // Display names for alignment files, keyed by their bam_paths entry. Kept per
        // file, not per read collection, so names follow files when panes are added.
        std::map<std::string, std::string> bam_labels;
        std::string bamLabel(int bamIdx) const;  // the name, or the file name if unset
        // The top of each file's coverage scale, keyed by bam_paths entry like bam_labels; absent =
        // the deepest coverage in view. Set by clicking the number at the top of the coverage
        std::map<std::string, int> bam_cov_max;
        int bamCovMax(int bamIdx) const;           // 0 when the scale follows the data
        void setBamCovMax(int bamIdx, int value);  // value <= 0 goes back to following the data
        std::vector<htsFile* > bams;
        std::vector<sam_hdr_t* > headers;
        std::vector<hts_idx_t* > indexes;
        // Alignment files that stay open but are not loaded or drawn, held by header so that
        // reordering the files needs no bookkeeping.
        std::set<const sam_hdr_t*> hiddenBams;
        bool bamHidden(int bamIdx) const;
        int visibleBams() const;
        void setBamHidden(int bamIdx, bool hide);
        // Hidden by the user, or a splice-junction track whose alignment file is hidden
        bool trackHidden(const HGW::GwTrack &trk) const;
        void setTrackHidden(int trackIdx, bool hide);
        void refreshHidden();  // redraw after a change to either

        std::vector<HGW::GwTrack> tracks;  // tracks that are plotted at the bottom of screen
        std::string outLabelFile;
        std::string labelsSaved;                  // what saveLabels() last wrote, to skip saves that change nothing
        std::vector<std::string> labelFilesRead;  // label files whose rows are in inputLabels

        std::vector<Utils::Region> regions;

        std::vector<Utils::Marker> markers;  // persistent markers, see the "marker" command

        std::vector<std::string> labelChoices;  // enumeration of labels to use

        std::vector<Segs::ReadCollection> collections;  // stores alignments

        std::vector<HGW::GwVariantTrack> variantTracks; // make image tiles from these

        std::unordered_map<std::string, std::vector<Ideo::Band>> ideogram;

        std::vector< std::string > commandHistory, commandsApplied;

        std::shared_ptr<Undo::History> undo;  // null unless the interactive UI is running

        HGW::GwVariantTrack *currentVarTrack;  // var track with current focus/event
        int mouseOverTileIndex;  // tile with mouse over

        std::vector<Parse::Parser> filters;

        std::unordered_map< int, sk_sp<SkImage>> imageCache;  // Cace of tiled images
        std::deque< std::pair<long, sk_sp<SkImage> > > imageCacheQueue;  // cache of previously draw main screen images
        // Sorting applied to every variant tile (tiles get their regions from the variant file)
        Utils::SortType tileSortOption{Utils::SortType::NONE};
        int tileSortPos{-1};

        // Labels read from label files, and those of variant files since closed, by variant file name.
        // An open variant file works on its own copy: see commitLabels()
        Utils::LabelFiles inputLabels;
        ankerl::unordered_dense::map< std::string, ankerl::unordered_dense::set<std::string>> seenLabels;

        Themes::IniOptions opts;
        Themes::Fonts fonts;

        ImFont* monoFont{nullptr};  // Monospace font for ImGui (reference sequence popup)

        faidx_t* fai{nullptr};
        GLFWwindow* window;

        sk_sp<SkSurface> rasterSurface;
        sk_sp<SkSurface>* rasterSurfacePtr{nullptr};  // option to use externally managed surface (faster)
        SkCanvas* rasterCanvas;

        Show mode;
        Show last_mode;

        std::string selectedAlign;  // SAM text of most-recently clicked read (used by commands)
        int selectedAlignBamIdx{0};  // index into bams/headers of the file selectedAlign came from
        std::string selectedIntron;  // TSV (chrom,start,end,strand,count) of most-recently clicked intron
        std::string selectedFeature;  // TAB record "TITLE\tkey\tval..." for a clicked gff/coverage/reference element
        std::string selectedIntronChrom;  // identity of the highlighted intron (persists across redraws)
        int selectedIntronStart{-1};
        int selectedIntronEnd{-1};
        int selectedIntronStrand{-2};  // -2 = none (0/1/2 are valid gw strands)
        // Identity of the highlighted annotation feature (persists across redraws, since
        // track blocks are rebuilt from the file on every frame).
        std::string selectedFeatureChrom;
        std::string selectedFeatureName;   // transcript name, to disambiguate overlapping features
        std::string selectedFeatureParent; // unique GFF transcript id (Parent), to isolate one isoform
        std::string selectedFeatureLine;   // source record, to tell apart features sharing name/span (e.g. bigBed isoforms labelled by gene)
        int selectedFeatureStart{-1};
        int selectedFeatureEnd{-1};
        int selectedFeatureTrack{-1};
        // Identity of a clicked reference base (persists across redraws). 0-based position, -1 = none.
        std::string selectedBaseChrom;
        uint64_t sharedPicture{0};  // stands for what people who follow were last sent, see sharePicture()
        int selectedBasePos{-1};

        struct ReadPopup {
            std::string ansi;  // ANSI-coded read info text
            std::string sam;   // plain SAM text for clipboard copy
            std::string qname; // read name captured when the popup was opened
            float x{0}, y{0};
            int uid{0};
            int regionSelection{-1};
            int bamIdx{0};  // bams/headers index of the read
            // The clicked insertion, expanded across every loaded read that has one there
            // One row per inserted sequence, with the reads that have it
            struct InsPileRow { std::string seq; std::string qname; int reads{0}; int rev{0}; bool clicked{false}; };
            std::vector<InsPileRow> insPile;
            int insPileReads{0};       // reads with an insertion near the site, over all rows
            std::string insPileLocus;  // e.g. "chr1:10,240"
            int insPilePos{-1};        // reference position of the clicked insertion
            int insPileSpanning{0};    // reads spanning the insertion site, with an insertion or not
            std::string chrom;               // the read's chromosome, for expanding its insertions
            std::vector<int> seqInsPositions;  // reference position of each insertion shown in the seq row
        };
        std::vector<ReadPopup> readPopups;

        struct CovPopup {
            std::string ansi;      // ANSI-coded coverage text
            std::string chromPos;  // e.g. "chr1:28,440"
            float x{0}, y{0};     // screen position for initial placement
            int uid{0};
        };
        std::vector<CovPopup> covPopups;

        struct TrackPopup {
            bool detailsOpen{false};
            bool fitHeight{true};  // size the window to its contents on the next frame
            std::string details;  // captured source feature data
            std::string ansi;     // ANSI-coded track info text
            float x{0}, y{0};    // screen position near click
            int uid{0};
            bool isVcf{false};   // true for VCF/BCF tracks (changes copy-all behaviour)
            // Where the click was, so the feature data can mark the clicked line and
            // pan the view to a line's feature.
            enum class DataFormat { Other, Bed, Gff, BigBed, Vcf } format{DataFormat::Other};
            // bigBed column names/descriptions from the file's autoSql (empty = plain BED names).
            // For VCF/BCF: "INFO/<id>" and "FORMAT/<id>" with the header's descriptions.
            std::vector<std::string> fieldNames, fieldDescs;
            std::vector<std::string> sampleNames;  // VCF/BCF sample columns, in file order
            int sampleIdx{0};    // sample whose FORMAT values are shown
            std::string chrom;
            int clickPos{-1};    // 0-based genomic position of the click
            int regionIdx{0};    // region (split view panel) that was clicked
        };
        std::vector<TrackPopup> trackPopups;

        struct SeqPopup {
            std::string ansi;    // ANSI-coded sequence output (reference or amino-acid)
            float x{0}, y{0};   // screen position near click
            int uid{0};
            enum Kind { Reference, AminoAcid } kind{Reference};
            // Amino-acid specific metadata (ignored for reference popups).
            int aaFrame{0};      // 0,1,2 -> +1,+2,+3 or -1,-2,-3 depending on strand
            bool aaStrand{true}; // true = forward
            int aaCode{1};       // NCBI genetic code
        };
        std::vector<SeqPopup> seqPopups;

        // Cache for Ctrl+click point-zoom toggle: stores the original view's
        // region bounds, read collections, and rendered image so a second
        // Ctrl+click in the zoomed area can restore it without reloading BAMs
        // or redrawing.
        bool zoomCacheActive{false};
        int zoomCacheOriginalSelection{0};
        int zoomCacheOriginalStart{0};
        int zoomCacheOriginalEnd{0};
        int zoomCacheZoomedSelection{0};
        int zoomCacheZoomedStart{0};
        int zoomCacheZoomedEnd{0};
        int zoomCacheSamMaxY{0};
        std::string zoomCacheChrom;
        std::vector<Segs::ReadCollection> zoomCacheCollections;
        sk_sp<SkImage> zoomCacheImage;

        int nextPopupUid{0};

        // Initialisation functions
        void init(int width, int height);
        void initBack(int width, int height);
        void setGlfwFrameBufferSize();
        void setImageSize(int width, int height);
        int makeRasterSurface();
        // Resize the off-screen canvas (headless use, e.g. gwplot) and redo what a window
        // resize redoes. Filters, selections and scroll are kept. Returns makeRasterSurface's
        // byte count (0 if the surface couldn't be made).
        int resizeCanvas(int width, int height);

        // Data loading functions
        void loadGenome(std::string genome_tag_or_path, std::ostream& outerr);
        void loadGenomeTracks(std::ostream& outerr);
        bool addBam(std::string &bam_path);
        void removeBam(int index);
        bool addTrack(std::string &path, bool print_message, bool vcf_as_track, bool bed_as_track);
        void removeTrack(int index);
        // addRegion missing todo
        void removeRegion(int index);
        void addVariantTrack(std::string &path, int startIndex, bool cacheStdin, bool useFullPath);
        void removeVariantTrack(int index);
        void reloadPathBackedTracks();
        bool selectVariantFile(int index);
        bool toggleCurrentVariantTiledView();
        // With a 1 x 1 grid the "tile" is the live alignment view: there is no static tile view
        // to switch to. Image sets have nothing live to draw, so they always stay as tiles
        // tileViewPinned: the tile view was asked for by name (the Variants window toggle), so it is
        // shown at any grid size
        bool tileViewPinned{false};
        bool singleTileIsLive() const {
            return !tileViewPinned && opts.number.x * opts.number.y <= 1 && !variantTracks.empty() &&
                   variantFileSelection >= 0 && variantFileSelection < (int)variantTracks.size() &&
                   variantTracks[variantFileSelection].type != HGW::TrackType::IMAGES;
        }
        bool openVariantInAlignmentView(int index);  // as right-clicking that variant's tile
        // Variant shown in the alignment view, as an index into the current variant file; -1 when
        // the alignment view was not opened from a variant
        int liveVariantIndex{-1};
        bool stepVariant(int delta);          // next / previous variant in the alignment view, or page of tiles
        bool keyInKeymap(int key) const;
        // Show the current variant file's first variant (its blockStart) in the alignment view;
        // false for image sets and files with no usable variant, which stay as tiles
        bool showVariantFileInAlignmentView();
        void resumeLabelling();  // start from the last variant given a label (--resume)
        bool setLiveVariantLabel(int choice); // label the variant shown in the alignment view
        // Overlays that change with time (fades) ask for a frame at this ImGui time; 0 = none
        // Framebuffer pixels kept free between the tracks and the ideogram for the variant label
        // chip; part of sliderSpace, and 0 unless a variant is open in the alignment view
        float variantChipSpace{0};
        // The same for the docked Pangenome window, below the chip, with room under it for the
        // position written over the ideogram at the pointer
        float pangenomeSpace{0};
        float wantPangenomeSpace() const {
            const float dock = pangenomeDockSpace();
            return dock > 0 ? dock + sliderLabelRoom() : 0;
        }
        float sliderLabelRoom() const { return std::max(0.0f, fonts.overlayHeight * 2 - gap * 1.5f); }
        // With that room there, the band under it is raised by half of it, to the middle of its space
        float sliderLift() const { return pangenomeSpace > 0 ? std::floor(sliderLabelRoom() * 0.5f) : 0; }
        // Top of the band with the ideogram and the chromosome names
        float sliderTop() const { return (float)fb_height - commandBarSpace - gap * 4 - sliderLift(); }
        double uiWakeAt{0};
        unsigned lastScaledMouseEvent{0};
        bool uiHadInput{false};     // ImGui had input events this frame
        double uiLastInput{-10};    // ImGui time of the last frame with input
        int uiSettleFrames{0};      // frames still to draw after that input
        bool remoteDisplay{false};  // an X display reached over the network ('ssh -X/-Y')
        // Window size and pointer position. On a remote display each glfwGetWindowSize or
        // glfwGetCursorPos is a round trip to the X server (tens of ms over ssh), so these keep
        // the values the window-size and cursor callbacks last reported, and ask the server only
        // locally or before the first callback.
        int winW{0}, winH{0};
        double cursorX{0}, cursorY{0};
        bool cursorKnown{false};
        void windowSize(int &w, int &h);
        void cursorPos(double &x, double &y);
        void requestUiWake(double atTime) { if (uiWakeAt <= 0 || atTime < uiWakeAt) uiWakeAt = atTime; }
        void addIdeogram(const std::string &path);
        bool loadIdeogramTag();

        // Embedded or online (IGV/UCSC) ideogram for an assembly id such as hg38, hs1 or mm10
        void loadIdeogramForAssembly(const std::string& assembly);
        std::string matchIdeogramToReference();  // embedded ideogram matching the reference, or ""
        // removeIdeogram missing todo
        void loadSession();
        void openSession(const std::string &path);  // throws, with nothing changed, if it can not be used
        static std::string sessionProblem(mINI::INIStructure &s);
        std::vector<std::string> sessionCommands() const;

        // State functions
        void fetchRefSeq(Utils::Region &rgn);
        // Moves a region by a number of bases, loading reads as a drag over the reads does
        void panRegionBy(int regionIdx, int bases);
        void fetchRefSeqs();
        void addFilter(std::string &filter_str);
        void setLabelChoices(std::vector<std::string> & labels);
        void setOutLabelFile(const std::string &path);
        void clearCollections();
        void showRegions(const std::vector<Utils::Region> &r);
        void relinkCollections();
        void processBam();
        void resetCollectionRegionPtrs();
        void setScaling();
        bool tileDataLabelsEnabled() const;
        void prepareTileCache();
        std::vector<Utils::BoundingBox> tileBoundingBoxes() const;
        sk_sp<SkImage> renderVariantTile(int index, const Utils::BoundingBox& box);
        void setVariantSite(std::string &chrom, long start, std::string &chrom2, long stop);
        int startUI(GrDirectContext* sContext, SkSurface *sSurface, int delay, std::vector<std::string> &extra_commands);
#ifdef __EMSCRIPTEN__
        int startUIwasm(GrDirectContext* sContext, SkSurface* sSurface, GLFWwindow* wind, int delay,
                        std::chrono::high_resolution_clock::time_point autoSaveTimer);
#endif

        // Interactions
        void keyPress(int key, int scancode, int action, int mods);
        void wheelZoom(bool in, bool byOneBase) {  // of the region selected, as the wheel does over the reads
            ctrlPress = byOneBase;
            keyPress(in ? opts.zoom_in : opts.zoom_out, 0, GLFW_PRESS, 0);
        }
        void viewKey(int key, int mods);
        void mouseButton(int button, int action, int mods);
        void pointerEvent(const std::string& kind, double x, double y, int button, int mods, double dx, double dy);
#ifdef __EMSCRIPTEN__
        void cancelPointerPress();
#endif
        void mousePos(double x, double y);
        void scrollGesture(double xoffset, double yoffset);
        void windowResize(int x, int y);
        void pathDrop(int count, const char** paths);
        bool commandProcessed(bool typed = true);
        int commandErrors{0};  // commands that failed; a run without a window then ends with an error
        BS::thread_pool& threadPool() { return pool; }  // for work done within a frame, by parts of the menu

        // Adds a command's output to the Output window's history (kept to the last 64 KB) and
        // marks it as the newest output
        void appendCommandOutput(const std::string& text);
        bool commandBoxOpen() const { return captureText; }
        void toggleCommandCapture();  // open/close the '/' command box
        // Used by the ImGui command bar, which edits the text itself
        void setCommandCapture(bool on);
        void setCommandText(const std::string& text);
        bool submitCommand(const std::string& text);
        bool tabCompleteCommand(std::string& text);  // genome tags and file paths; false if neither applies
        bool commandBoxReady() const { return processText && !captureText; }
        std::string commandBoxState() const { return inputText + "|" + std::to_string(charIndex) + "|" + std::to_string(commandToolTipIndex); }
        bool commandKey(int key, int scancode, int action, int mods);
        void commandChar(unsigned int codepoint);
        void drawCommandBox(SkCanvas* canvas);
        bool beginScaleBarSelection(double x, double y);
        void endScaleBarSelection() { scaleBarDragging = false; }
        bool scaleBarSelectionActive() const { return scaleBarDragging; }
        void prepareSelectedRegion();
        void addAlignmentToSelectedRegion();
        void setCollectionVScroll(size_t index, int value);
        void setYlimValue(int value);  // set ylim (or max tlen in tlen-y mode) without reloading reads
        void restackAlignments();
        void resizeTrackBoundary(size_t index, float y);
        void setVScroll(int value);  // set absolute vertical read-scroll offset and re-layout

        // Draw functions
        void drawBackground();
        void sharePicture(bool changed);  // when people follow this window, after each frame of it
        void drawScreen(bool force_buffered_reads=false);
        void drawScreenNoBuffer();
        // With opts.sync_regions, a pan or zoom of one region is applied to every other region
        void syncLinkedRegions();
        // Recently opened files ("recent-files") and visited regions ("recent-regions"), newest first,
        // kept in .gw.ini for the menus and the genome chooser
        void rememberRecent(const std::string &section, const std::string &value);
        std::vector<std::string> recentItems(const std::string &section) const;
        // Names of features in the loaded tracks, sorted case-insensitively. Rebuilt in the
        // background when the tracks change; call updateFeatureNames() once a frame
        void updateFeatureNames();
        void waitForFeatureNames();  // finish a background scan (a name was typed and entered)
        const FeatureName* findFeatureName(const std::string &name) const;
        std::vector<const FeatureName*> featureNamesStartingWith(const std::string &prefix, size_t max) const;
        std::shared_ptr<const std::vector<FeatureName>> featureNames;
        std::future<std::shared_ptr<std::vector<FeatureName>>> featureNamesJob;
        std::string featureNamesKey;
        // The names of genes built into GW for hg38, hg19 and T2T-CHM13 (gene_names.cpp), for when no open
        // track has the name. geneAssembly: which of them the open reference is (hg38, hg19, hs1), or ""
        std::string geneAssembly();
        std::vector<FeatureName> builtInGenes(const std::string &name);  // the place to go to first
        std::vector<std::string> builtInGenesStartingWith(const std::string &prefix, size_t max);  // not in a track
        std::string geneAssemblyKey, geneAssemblyName;
        // Where a feature or gene is: in the open tracks, then the built-in names. 'out' is told of any other
        // places. wholeName leaves out variant ids and parts of names
        bool findNamedPlace(std::string name, Utils::Region &rgn, std::ostream &out, bool wholeName=false);
        bool goToNamedRegions(std::vector<Utils::Region> &asked);  // '-r TP53' at startup: true if any was a name
        std::vector<Utils::Region> syncSnapshot;
        Navigate::History visited;  // for the back and forward commands
        void drawSelectedBase(SkCanvas *canvas);
        bool holdReads{false};  // keep the reads of every view, however long: the force_buffered_reads option
        bool streamsReads(int regionLen) const;
        void streamReads(Segs::ReadCollection &cl, SkCanvas *canvas);
        void runDraw(bool force_buffered_reads=false);
        void runDrawOnCanvas(SkCanvas *canvas, bool force_buffered_reads=false);
        void runDrawNoBuffer();  // draws to canvas managed by GwPlot (slower)
        void runDrawNoBufferOnCanvas(SkCanvas* canvas);  // draws to external canvas (faster)
        void syncImageCacheQueue();
        void clearImageCacheQueue();
        void clearZoomCache();
        bool collectionsNeedRedrawing();

        // Printing information functions
        void printIndexInfo();
        int printRegionInfo();
        void highlightQname();
        void revealAlignment(int regionIdx, const std::string &qname, long long pos);
        // Shows one alignment of a read (1-based pos) in a region, keeping filters, the other
        // regions and their scroll, and highlighting the read; see alignmentJumpViews
        void jumpToAlignment(int regionIdx, const std::string &chrom, long long pos, int refLen, const std::string &qname);
        std::string flushLog();
        // One frame's redraw bookkeeping for the main loops: runs ui (the ImGui pass) with redraw
        // cleared, and returns whether the scene is to be drawn this frame, because it was asked
        // for before the frame or by the UI. uiRedraw is what the UI asked for, which the loop sets
        // redraw back to after drawing, for one more frame.
        bool uiFrame(const std::function<void()>& ui, bool& uiRedraw);
        // Build UI and finish any lazy file reads before drawing to the GPU framebuffer.
        void prepareImGui(bool& pending_settings_close, void (*background)() = nullptr, void (*input)() = nullptr);
        // Existing overlay, reusable above a locally or remotely rendered frame.
        void overlayImGui(bool& pending_settings_close, void (*background)() = nullptr, void (*input)() = nullptr);
        // Genome shortcuts and the "drag-and-drop" message of an empty
        // view. Off when GW is embedded or driven by another program and should just wait (--wait).
        bool startupHints = true;
        // Optional UI-only transport. Never consulted by drawing/read-packing loops.
        std::function<void(const std::string&)> remoteCommand;
        struct RemoteScrollbar { float xOffset, yOffset, regionPixels; int maximum, value; bool live; };
        std::vector<RemoteScrollbar> remoteScrollbars;
        struct RemoteTrack { float top, height; std::string name; };
        std::vector<RemoteTrack> remoteTracks;

        // Output functions
        sk_sp<SkImage> makeImage();
        void saveSession(const std::string &out_session);
        void rasterToPng(const char* path);
#ifndef __EMSCRIPTEN__
        void saveToPdf(const char* path, bool force_buffered_reads=false);
        void saveToSvg(const char* path, bool force_buffered_reads=false);
#endif

        std::pair<const uint8_t*, size_t> encodeToPng(int compression_level=6);
        std::pair<const uint8_t*, size_t> encodeToJpeg(int quality=80);
        // Writes outLabelFile. False when there is none or it could not be written
        bool saveLabels();
        std::string labelText();  // what saveLabels() writes
        // Saves the labels, and says whether some made in this session still have nowhere to go
        bool labelsWouldBeLost();
        unsigned long labelEditsSaved{0};  // Utils::labelEdits when the labels were last written
        void commitLabels();  // the labels of the open variant files into inputLabels, before a file is closed
        void reopenVariantTracks();
        void applyLabelChoices();  // opts.labels changed
        void applyParseLabel();  // opts.parse_label changed
        // Throws std::runtime_error, changing nothing, when the file holds no labels
        void loadLabels(const std::string &path);  // read a label file and re-apply it to the open variant files

        // Get properties
        size_t sizeOfBams();
        size_t sizeOfRegions();

//        void getTerminalSize();

    private:

        bool resizeTriggered;
        bool regionSelectionTriggered;
        bool textFromSettings;

        std::chrono::high_resolution_clock::time_point resizeTimer, regionTimer;

        std::string cursorGenomePos;

        int target_pos;

        bool captureText, shiftPress, ctrlPress, processText;
        bool tabBorderPress;
        bool skipNextChar;  // suppress the activating '/' or ':' from landing in the command box

        int commandIndex, charIndex;

        double pointSlop, textDrop, pH;

        double xDrag, xOri, lastX, yDrag, yOri, lastY;
        bool leftMouseDown{false};  // Button state for windowless cursor-event replay.
        // The WASM build replays queued input a frame or more later, possibly after a
        // suspended file read, so it supplies the cursor and button state at queue time.
        bool replayingInput{false};
        double replayX{0}, replayY{0};
        int replayLeftState{0};
        bool mouseDragged;  // true if any significant drag (x or y) occurred since last press
        int windowW, windowH;  // Window width dn height

        double yScaling;

        uint32_t minGapSize;

        sk_sp<SkData> m_encodedPngData, m_encodedJpegData;

        GLFWcursor* vCursor;
        GLFWcursor* hCursor{nullptr};
        GLFWcursor* normalCursor;

        Utils::Region clicked;
        int clickedIdx;
        int commandToolTipIndex;

        // Scale-bar drag-to-zoom state
        bool scaleBarDragging{false};
        double scaleBarDragStartX{0};
        int scaleBarDragRegionIdx{0};

        std::vector<Utils::BoundingBox> bboxes;

        BS::thread_pool pool;

        void drawOverlay(SkCanvas* canvas);

        void tileDrawingThread();

        void tileLoadingThread();

        void drawTiles();

        int registerKey(GLFWwindow* window, int key, int scancode, int action, int mods);

        void updateSettings();

        int getCollectionIdx(float x, float y);

        void updateSlider(float xPos);

        void drawCursorPosOnRefSlider(SkCanvas *canvas);

        void setDrawContext(Drawing::drawContext& ctx);

        // Helper methods for mouse interaction
        void calculateCursorCoordinates(int button, int action, float& xW, float& yW);
        void toggleSettingsMode();
        bool handleCommandTooltipInteraction(int button, int action, float xW, float yW);
        void updateDragState();
        void updateCursorGenomePos(float xOffset, float xScaling, float xPos_fb, Utils::Region* region, int bamIdx);

        // Mode-specific handlers
        void handleSingleModeLeftClick(int button, int action, float xW, float yW);
        void handleSingleModeRightClick();
        void handleTiledModeRightClick(float xW, float yW);
        void handleTiledModeLeftClick(float xW, float yW);
        void handleSettingsModeClick();

        // Track-specific handlers
        bool handleTrackClick(int idx, int action, float xW, float yW);
        void printReferenceSequence(float xW, float yW);
        void printAminoAcidSequence(float xW, float yW, int frame = -1);
        void printTrackInformation(int idx, float xW, float yW);

        // Region handlers
        void selectRegion(int idx);
        void handleReadSelection(int idx, float xW, float yW);
        void zoomToPosition(int pos);
        void selectReadAtPosition(Segs::ReadCollection &cl, int pos, float xW, float yW);
        void toggleReadHighlight(std::vector<Segs::Align>::iterator bnd, Segs::ReadCollection &cl, int pos);
        void handleRegionDragging();
        void updateRegionReads(bool lt_last);

        // Mode switching
        void switchToTiledMode();
        void switchToSingleMode();

        // UI helpers
        int findBoxIndex(float xW, float yW);
        void resetDragState();
        void resetTextCapture();

        // Tiled mode handlers
        void handleMultiRegionSelection(int boxIdx);
        void handleImageSelection(int boxIdx, float xW);
        void handleTiledModeScroll();
        void handleTiledModeBoxClick(float xW, float yW);

    };

    // These say why on stderr, and return false, when the image could not be written
    bool imageToPng(sk_sp<SkImage> &img, std::filesystem::path &outdir);

    bool imagePngToStdOut(sk_sp<SkImage> &img);  // nothing is written to a terminal, only NO_IMAGE

    // For people who ran 'gw -n' to use GW without a screen, and those who forgot to name a file
    constexpr const char* NO_IMAGE = "No image was saved: add '-f view.png' to save one.\n"
                                     "To look at the files in a web browser instead, use --serve-network\n";

    bool imagePngToFile(sk_sp<SkImage> &img, const std::string &path);

    void savePlotToPdfFile(Manager::GwPlot *plot, std::string path);

    struct VariantJob {
        std::string chrom;
        std::string chrom2;
        std::string rid;
        std::string varType;
        long start;
        long stop;
    };

    void drawImageCommands(Manager::GwPlot &p, SkCanvas *canvas, std::vector<std::string> &extra_commands);

}
