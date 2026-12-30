//
// Created by Kez Cleal on 12/08/2022.
//

#pragma once

#include <GLFW/glfw3.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "htslib/sam.h"

#define SK_GL
#ifdef OLD_SKIA
    #include "include/gpu/GrBackendSurface.h"
    #include "include/gpu/GrDirectContext.h"
    #include "include/gpu/gl/GrGLInterface.h"
#else
    #include "include/gpu/ganesh/GrBackendSurface.h"
    #include "include/gpu/ganesh/GrDirectContext.h"
    #include "include/gpu/ganesh/gl/GrGLInterface.h"
#endif
#include "include/core/SkCanvas.h"
#include "include/core/SkColorSpace.h"
#include "include/core/SkSurface.h"

#include "BS_thread_pool.h"
#include "ankerl_unordered_dense.h"
#include "hts_funcs.h"
#include "utils.h"
#include "segments.h"
#include "themes.h"


namespace Drawing {

    SkColor getIntronColor(float support);  // of a splice junction with this many reads
    SkColor getTagColour(int i);            // of the i-th value with 'colour-by TAG'

    void drawFrameImage(SkCanvas* canvas, const sk_sp<SkImage>& image);

    struct drawContext {
        float fb_width;
        float fb_height;
        float covYh;
        float refSpace;
        float sliderSpace;
        float commandBarSpace{0};  // strip below the slider kept clear for the command bar
        float sliderLift{0};       // GwPlot::sliderLift()
        float gap;
        float bamGap{0};  // space below the line between alignment files, see GwPlot::bamGap
        float monitorScale;
        float hintSpace{0};  // kept clear at the right of the reads, where the scroll bar and its mark are
        float trackY;
        float covY;
        float yScaling;
        int linkOp;
        float totalTabixY;
        float tracksTop{0};  // canvas y of the first annotation track (GwPlot::tracksTop())
        const std::map<std::string, int> *covMax{nullptr};  // GwPlot::bam_cov_max: a fixed coverage scale by file
        float pointSlop;
        float textDrop;
        float pH;
        size_t nRegions;
        // Region columns from GwPlot::regionLefts / regionWidths. When unset (a hand-built context),
        // columns split fb_width equally.
        const std::vector<float> *regionLefts{nullptr};
        const std::vector<float> *regionWidths{nullptr};
        std::vector<float> paneSeparators;  // y of the line below each alignment pane but the last
        // The scrolling part of the view (GwPlot::pageScroll): track lines outside it are not drawn
        float pageTop{-1e9f}, pageBottom{1e9f};
        float colLeft(size_t i) const {
            if (regionLefts && i < regionLefts->size()) return (*regionLefts)[i];
            return nRegions ? fb_width / (float)nRegions * (float)i : 0.0f;
        }
        float colWidth(size_t i) const {
            if (regionWidths && i < regionWidths->size()) return (*regionWidths)[i];
            return nRegions ? fb_width / (float)nRegions : fb_width;
        }
        size_t nbams;
        size_t nTracks;
        bool scale_bar;
        float totalCovY;
        float topMenuSpace;
        float overlayHeight;
        bool drawLocation;
        const std::vector<Utils::Marker> *markers{nullptr};
        // Expanded insertions: maps a frame x in region r to where it shows across the gaps, for the
        // scale bar, which is not shifted with the rest of the frame. Empty when no gaps are open.
        std::function<float(float, int)> gapX;  // persistent markers, drawn on matching chromosomes
        std::string selectedIntronChrom;  // identity of the highlighted intron (empty = none)
        int selectedIntronStart = -1;
        int selectedIntronEnd = -1;
        int selectedIntronStrand = -2;
        std::string selectedFeatureChrom;  // identity of the highlighted gff exon/intron (empty = none)
        std::string selectedFeatureName;
        std::string selectedFeatureParent;
        std::string selectedFeatureLine;
        int selectedFeatureStart = -1;
        int selectedFeatureEnd = -1;
        int selectedFeatureTrack = -1;
        std::string selectedBaseChrom;  // identity of the clicked reference base (empty = none)
        int selectedBasePos = -1;
        float translationTrackHeight{0};
        float translationButtonPanelWidth{0};
        bool show_translation{false};
        int translation_frame{0};
        bool forward_strand{true};
        bool translation_row_locked{false};
        int translationFrames{0};  // frames picked in the lanes, one bit each; 0 shows one frame
        bool drawLine{false};
        float mouseX{0};
    };

    void drawCoverage(const Themes::IniOptions &opts, std::vector<Segs::ReadCollection> &collections,
                      SkCanvas * const canvas, const Themes::Fonts &fonts,
                      std::vector<std::string> &bam_paths, const drawContext& ctx);

    void drawCollection(const Themes::IniOptions &opts, Segs::ReadCollection &cl,
                  SkCanvas *const canvas, const Themes::Fonts &fonts,
                  std::vector<std::string> &bam_paths, const drawContext& ctx, bool drawName = true);

    // The file's name over its reads. Streamed views draw it once, after their last batch
    void drawCollectionName(const Themes::IniOptions &opts, Segs::ReadCollection &cl, SkCanvas *const canvas,
                            const Themes::Fonts &fonts, std::vector<std::string> &bam_paths, const drawContext& ctx);

    void drawRef(const Themes::IniOptions &opts,
                 std::vector<Utils::Region> &regions,
                 SkCanvas *const canvas, const Themes::Fonts &fonts, const drawContext& ctx);

    // Whether the strand triangle by the reference row is drawn (and clickable): when the
    // translation track is shown or a reference sequence is drawn.
    bool strandArrowShown(const std::vector<Utils::Region> &regions, const drawContext& ctx);

    void drawTranslationTrack(const Themes::IniOptions &opts,
                              std::vector<Utils::Region> &regions,
                              SkCanvas *const canvas, const Themes::Fonts &fonts,
                              const drawContext& ctx,
                              int hover_frame, bool hover_active);

    void drawBorders(const Themes::IniOptions &opts,
                     SkCanvas *const canvas, std::vector<HGW::GwTrack> &tracks, const drawContext& ctx);

    void drawLabel(const Themes::IniOptions &opts, SkCanvas *const canvas, SkRect &rect, Utils::Label &label, const Themes::Fonts &fonts,
              const ankerl::unordered_dense::set<std::string> &seenLabels, const std::vector<std::string> &srtLabels,
              float bottomInset = 0);


    void drawTracks(Themes::IniOptions &opts, SkCanvas *const canvas, std::vector<HGW::GwTrack> &tracks,
                    std::vector<Utils::Region> &regions, const Themes::Fonts &fonts, const drawContext& ctx,
                    std::vector<Segs::ReadCollection>* collections = nullptr);
        
    void drawChromLocation(const Themes::IniOptions &opts,
                           const Themes::Fonts &fonts,
                           std::vector<Utils::Region> &regions,
                           const std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                           SkCanvas *const canvas, const drawContext& ctx);

    // Vertical layout of the feature rows inside one annotation track. drawTracks() and
    // the click/hover handlers both use it, so a click resolves to the row drawn there.
    // Each row holds a block of height h and, when labels are shown, a label below it;
    // that content is centred within the row.
    // A track that scrolls (GwTrack::scrollRows) keeps rows at least this tall, with labels,
    // and scrolls through the rest; a track that fits shrinks its rows to show them all.
    struct TrackRowLayout {
        float top;        // canvas y of the first row (scrolled)
        float rowStep;    // height of each row
        float h;          // block height
        float contentPad; // offset from a row's top to its block's top
        bool labels;      // whether feature labels are drawn
        float content;    // height of all the rows; more than pxHeight when they scroll
        float offset;     // how far they are scrolled
    };

    // The box with a track's name: a gap below the top of the track, or higher and then shorter in
    // a track too short for that, so the name is not cut off. The buttons beside it use this too.
    inline float trackNameHeight(float pxHeight, float overlayHeight, float monitorScale) {
        return std::clamp(pxHeight - 2 * monitorScale, overlayHeight, overlayHeight * 2);
    }
    inline float trackNameTop(float trackTop, float pxHeight, float boxHeight, float gap, float monitorScale) {
        return trackTop + monitorScale + std::clamp(pxHeight - boxHeight - 2 * monitorScale, 0.0f, std::max(gap, 0.0f));
    }

    // The number at the top or bottom of a signal track's scale, and where its text starts: clear of the
    // track's name and the buttons beside that, where 'named' says it is drawn in this region
    std::string signalScaleText(const HGW::GwTrack &trk, float value);
    float signalScaleLeft(const HGW::GwTrack &trk, const Themes::Fonts &fonts, float padX, float right, float textWidth,
                          bool named, float monitorScale);

    inline float trackScrollRowStep(float overlayHeight, float gap, float monitorScale) {
        return 10 * monitorScale + overlayHeight + 2 * monitorScale + gap * 0.5f;
    }

    inline TrackRowLayout trackRowLayout(float trackTop, float pxHeight, int nLevels,
                                         float overlayHeight, float gap, float monitorScale,
                                         bool scroll = false, float scrollPx = 0) {
        nLevels = std::max(nLevels, 1);
        const float pad = gap * 0.5f;
        TrackRowLayout L{};
        L.top = trackTop + pad;
        L.rowStep = std::fmax((pxHeight - pad - pad) / (float)nLevels, 1.0f);
        L.h = std::fmin(L.rowStep * 0.35f, 10 * monitorScale);
        L.labels = overlayHeight * (float)nLevels < pxHeight / 2;
        L.content = pxHeight;
        L.offset = 0;
        const float step = trackScrollRowStep(overlayHeight, gap, monitorScale);
        if (scroll && L.rowStep < step) {  // too many rows to show at a readable height
            L.rowStep = step;
            L.h = std::fmin(step * 0.35f, 10 * monitorScale);
            L.labels = true;
            L.content = step * (float)nLevels + pad + pad;
            L.offset = std::clamp(scrollPx, 0.0f, std::fmax(L.content - pxHeight, 0.0f));
            L.top -= L.offset;
        }
        const float content = L.h + (L.labels ? overlayHeight + monitorScale * 2 : 0);
        L.contentPad = std::fmax((L.rowStep - content) * 0.5f, 0.0f);
        return L;
    }

    inline float trackRowBlockTop(const TrackRowLayout &L, int level) {
        return L.top + L.rowStep * (float)level + L.contentPad;
    }

    inline int trackRowAt(const TrackRowLayout &L, float y, int nLevels) {
        int level = (int)std::floor((y - L.top) / L.rowStep);
        return std::clamp(level, 0, std::max(nLevels, 1) - 1);
    }

    // Height of the reference row when its bases are drawn as blocks, and of a picked frame's lane in
    // the translation track, so that the two match at every zoom
    inline float refRowHeight(const Themes::Fonts &fonts) { return fonts.overlayHeight * 1.3f; }

    // Height given to the scale bar's ticks, which are drawn over the upper 70% of it. Follows the
    // window's height, but stays clear of the reference row below
    inline float scaleBarTickHeight(float fb_height, float gap, float monitorScale) {
        return std::fmin(std::fmax(fb_height * 0.0175f, 10.0f * monitorScale), gap * 1.6f);
    }

    // Layout of the translation track, shared by the renderer, the click and hover handlers and the
    // line tool. Three frame lanes, one per reading frame. With no frame picked the lanes are thin
    // and the amino acids of one frame (hovered, or the set frame) are written in a row below them.
    // A picked frame's lane is as tall as the reference row and holds its amino acids, and there is no row below.
    struct TranslationLayout {
        float top{0}, height{0};      // the track
        float laneTop[3]{}, laneH[3]{};
        bool letterRow{true};         // nothing picked: the letters are in a row under the lanes
        float rowTop{0}, rowBottom{0}, rowBaseline{0};  // that row
        float lanesTop() const { return laneTop[0]; }
        float lanesBottom() const { return laneTop[2] + laneH[2]; }
        // The lane at y (in the lane area), the nearest when y falls between two
        int laneAt(float y) const {
            for (int f = 0; f < 3; ++f) {
                const float next = f < 2 ? laneTop[f + 1] : lanesBottom();
                if (y < next) return f;
            }
            return 2;
        }
    };
    inline TranslationLayout translationLayout(float trackTop, const Themes::Fonts &fonts, float gap, float monitorScale, int frames) {
        TranslationLayout L;
        const float oh = fonts.overlayHeight;
        const float thin = oh * 0.55f, tall = refRowHeight(fonts), spacing = gap * 0.35f;
        L.top = trackTop;
        L.letterRow = (frames & 7) == 0;
        float y = trackTop + gap * 1.5f;
        for (int f = 0; f < 3; ++f) {
            L.laneTop[f] = y;
            L.laneH[f] = (frames & (1 << f)) ? tall : thin;
            y += L.laneH[f] + (f < 2 ? spacing : 0.0f);
        }
        if (L.letterRow) {
            L.rowTop = y + spacing;
            L.rowBaseline = L.rowTop + oh * 0.8f + 2.5f * monitorScale;
            L.rowBottom = L.rowTop + oh + 2.5f * monitorScale;
        } else {
            L.rowTop = L.rowBottom = L.rowBaseline = y;
        }
        // Never shorter than with the letter row, so picking a frame does not move the view below
        L.height = std::max(oh * 4.0f + gap * 2.0f, y - trackTop + gap * 0.5f);
        return L;
    }
    inline float translationTrackHeight(const Themes::Fonts &fonts, float gap, float monitorScale, int frames) {
        return translationLayout(0, fonts, gap, monitorScale, frames).height;
    }

}