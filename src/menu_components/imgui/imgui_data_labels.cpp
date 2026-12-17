// imgui_data_labels.cpp
// Editable data-label overlays for BAMs and tracks
// Extracted from menu.cpp with no functional changes.

#include <cstring>
#include <string>

#include "menu.h"
#include "plot_manager.h"
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "imfilebrowser.h"

namespace Menu {

// Small close or hide pill shown beside a data label while the pointer is over the label
// (or in the label's place when data labels are hidden).
// Borderless pill in the Skia label colours (bgPaint fill, tcDel glyph).
enum class LabelGlyph { Close, Eye, Fit, Scroll };
static bool drawLabelButton(Manager::GwPlot* plot, const char* id, ImVec2 pos, float side, const char* tooltip, LabelGlyph glyphKind) {
    auto toImCol = [](SkColor c, float alpha = 1.f) {
        return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), (int)(255 * alpha));
    };
    const auto& theme = plot->opts.theme;
    // Whole-pixel position and no border, so the window clip doesn't trim one side
    pos = ImVec2(IM_ROUND(pos.x), IM_ROUND(pos.y));
    side = IM_ROUND(side);
    ImGui::SetNextWindowPos(pos, ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(side, side), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
    ImGui::Begin(id, nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoBackground |
                 ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
                 ImGuiWindowFlags_NoSavedSettings);
    ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 p1(pos.x + side, pos.y + side);
    bool clicked = ImGui::InvisibleButton("##button", ImVec2(side, side));
    bool hovered = ImGui::IsItemHovered();
    dl->AddRectFilled(pos, p1, toImCol(theme.bgPaint.getColor()), 2.5f);
    if (hovered) dl->AddRectFilled(pos, p1, toImCol(theme.tcDel.getColor(), 0.12f), 2.5f);
    const ImU32 glyph = toImCol(theme.tcDel.getColor());
    const ImVec2 c(pos.x + side * 0.5f, pos.y + side * 0.5f);
    if (glyphKind == LabelGlyph::Eye) {
        strokeEyeGlyph(dl, c, side * 0.28f, glyph, 1.5f, false);
    } else if (glyphKind == LabelGlyph::Fit) {
        // Rows squeezed between two inward chevrons
        const float a = side * 0.16f, top = c.y - side * 0.26f, bot = c.y + side * 0.26f;
        dl->PathLineTo(ImVec2(c.x - a, top)); dl->PathLineTo(ImVec2(c.x, top + a)); dl->PathLineTo(ImVec2(c.x + a, top));
        dl->PathStroke(glyph, 0, 1.5f);
        dl->PathLineTo(ImVec2(c.x - a, bot)); dl->PathLineTo(ImVec2(c.x, bot - a)); dl->PathLineTo(ImVec2(c.x + a, bot));
        dl->PathStroke(glyph, 0, 1.5f);
        strokeGlyphLine(dl, ImVec2(c.x - side * 0.22f, c.y), ImVec2(c.x + side * 0.22f, c.y), glyph, 1.5f);
    } else if (glyphKind == LabelGlyph::Scroll) {
        // Rows beside a scroll bar
        const float l = c.x - side * 0.24f, r = c.x + side * 0.06f;
        for (float dy : {-0.18f, 0.0f, 0.18f})
            strokeGlyphLine(dl, ImVec2(l, c.y + side * dy), ImVec2(r, c.y + side * dy), glyph, 1.5f);
        const float bx = c.x + side * 0.2f;
        strokeGlyphLine(dl, ImVec2(bx, c.y - side * 0.26f), ImVec2(bx, c.y + side * 0.26f), toImCol(theme.tcDel.getColor(), 0.4f), 1.5f);
        strokeGlyphLine(dl, ImVec2(bx, c.y - side * 0.26f), ImVec2(bx, c.y - side * 0.02f), glyph, 2.5f);
    } else {
        const float arm = side * 0.18f;
        strokeGlyphLine(dl, ImVec2(c.x - arm, c.y - arm), ImVec2(c.x + arm, c.y + arm), glyph, 1.5f);
        strokeGlyphLine(dl, ImVec2(c.x + arm, c.y - arm), ImVec2(c.x - arm, c.y + arm), glyph, 1.5f);
    }
    if (hovered) ImGui::SetTooltip("%s", tooltip);
    ImGui::End();
    ImGui::PopStyleVar(3);
    return clicked;
}

// True when the pointer is over a label or the pills to its right (two, or three for a
// track that can fit or scroll its rows)
static bool overLabelOrButtons(float sx, float sy, float sw, float sh, int pills = 2) {
    if (pointerOverOtherWindow()) return false;
    const ImVec2 m = ImGui::GetIO().MousePos;
    return m.x >= sx && m.x <= sx + sw + pills * (2.0f + sh) && m.y >= sy && m.y <= sy + sh;
}

// Close then hide pills, the first at pos; then, for a track drawn as rows (fitRows >= 0), a
// pill showing whether its rows fit (0) or scroll (1), which switches between the two
struct LabelButtons { bool close, hide, fit; };
static LabelButtons drawLabelButtons(Manager::GwPlot* plot, const char* kind, int index, ImVec2 pos, float side, int fitRows = -1) {
    char id[64];
    std::snprintf(id, sizeof(id), "##datalabel_close_%s%d", kind, index);
    const bool isBam = std::strcmp(kind, "bam") == 0;
    LabelButtons hit{};
    hit.close = drawLabelButton(plot, id, pos, side, isBam ? "Close file" : "Close track", LabelGlyph::Close);
    std::snprintf(id, sizeof(id), "##datalabel_hide_%s%d", kind, index);
    hit.hide = drawLabelButton(plot, id, ImVec2(pos.x + side + 2.0f, pos.y), side,
                               "Hide. Show it again from View > Hide", LabelGlyph::Eye);
    if (fitRows >= 0) {
        std::snprintf(id, sizeof(id), "##datalabel_fit_%s%d", kind, index);
        hit.fit = drawLabelButton(plot, id, ImVec2(pos.x + 2 * (side + 2.0f), pos.y), side,
                                  fitRows == 1 ? "Rows scroll at a readable height. Click to fit every row instead"
                                  : isBam ? "Rows fit the pane (autoscale). Click to keep them readable and scroll instead"
                                          : "Rows fit the track. Click to keep them readable and scroll instead",
                                  fitRows == 1 ? LabelGlyph::Scroll : LabelGlyph::Fit);
    }
    return hit;
}

void drawImGuiDataLabels(Manager::GwPlot* plot,
                         float gap,
                         float overlayHeight,
                         bool& redraw)
{
    if (plot->mode != Manager::Show::SINGLE) {
        return;
    }
    // With labels hidden only the close pills are drawn, in the label's place
    const bool labels = plot->opts.data_labels;

    float ms = plot->monitorScale;

    // Track which label is currently being edited
    static int editingIndex = -1;   // -1 = none, otherwise global index
    static bool editJustOpened = false;
    static char editBuf[256] = {};
    if (!labels) editingIndex = -1;

    static std::string confirmName;  // file or track awaiting close confirmation
    static std::string confirmCommand;
    static bool confirmBam = false;
    auto askClose = [&](bool isBam, int index, const std::string& name) {
        confirmName = name;
        confirmBam = isBam;
        confirmCommand = std::string(isBam ? "rm bam" : "rm track") + std::to_string(index);
    };

    ImGuiWindowFlags flags =
        ImGuiWindowFlags_NoDecoration |
        ImGuiWindowFlags_NoBackground |
        ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoFocusOnAppearing |
        ImGuiWindowFlags_NoNav |
        ImGuiWindowFlags_NoSavedSettings |
        ImGuiWindowFlags_NoBringToFrontOnFocus;

    // Opaque background for edit boxes (matches Skia theme)
    SkColor bgClr = plot->opts.theme.bgPaint.getColor();
    ImVec4 editBg(
        SkColorGetR(bgClr) / 255.f,
        SkColorGetG(bgClr) / 255.f,
        SkColorGetB(bgClr) / 255.f,
        1.0f
    );

    int labelIdx = 0;
    std::string pending;  // run after all label windows are drawn
    // A label (framebuffer y and height) is only offered while it is inside the scrolling part
    // of the view, so it never sits over the reference rows or the slider
    auto inPageView = [&](float y, float h) {
        return !plot->pageScrollEnabled() || (y >= plot->pageViewTop() - 1 && y + h <= plot->pageViewBottom() + 1);
    };

    // ---------------------------------------------------------------------
    // BAM labels (only regionIdx == 0 collections)
    // ---------------------------------------------------------------------

    for (auto& cl : plot->collections) {
        if (cl.regionIdx != 0 || cl.bamIdx < 0) continue;

        if (cl.name.empty() && labels) {
            labelIdx++;
            continue;
        }

        float lx, ly, lw, lh;

        if (plot->opts.alignments) {
            lx = cl.xOffset + ms * 4;
            ly = cl.yOffset + ms * 4;
            lw = plot->fonts.overlay.measureText(
                     cl.name.c_str(),
                     cl.name.size(),
                     SkTextEncoding::kUTF8) + 8 * ms;
            lh = overlayHeight * 2;
        }
        else {
            float text_width =
                plot->fonts.overlay.measureText(
                    cl.name.c_str(),
                    cl.name.size(),
                    SkTextEncoding::kUTF8);

            lx = cl.xOffset - 20;
            ly = cl.yOffset - overlayHeight * 3;
            lw = text_width + 20 + 16 * ms;
            lh = overlayHeight * 2;
        }

        float sx = lx / ms;
        float sy = ly / ms;
        float sw = lw / ms;
        float sh = lh / ms;
        if (!inPageView(ly, lh)) {  // scrolled under the reference rows or the slider
            labelIdx++;
            continue;
        }

        // Fit (autoscale) or scroll the reads; not offered for the insert-size layout
        const int fitRows = plot->opts.alignments && !plot->opts.tlen_yscale ? (plot->bamFit(cl.bamIdx) ? 0 : 1) : -1;
        const int pills = fitRows >= 0 ? 3 : 2;
        auto bamButtons = [&](ImVec2 pos) {
            const LabelButtons hit = drawLabelButtons(plot, "bam", cl.bamIdx, pos, sh, fitRows);
            if (hit.close) askClose(true, cl.bamIdx, plot->bamLabel(cl.bamIdx));
            if (hit.hide) pending = "hide bam" + std::to_string(cl.bamIdx);
            if (hit.fit) pending = "bam-fit " + std::to_string(cl.bamIdx) + (fitRows == 1 ? " fit" : " scroll");
        };

        char winLabel[64];
        if (!labels) {
            if (overLabelOrButtons(sx, sy, std::max(0.0f, sw - pills * (2.0f + sh)), sh, pills)) bamButtons(ImVec2(sx, sy));
            labelIdx++;
            continue;
        }
        std::snprintf(winLabel, sizeof(winLabel),
                      "##datalabel_bam%d", labelIdx);

        if (editingIndex == labelIdx) {
            // ── Editing mode ─────────────────────────────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(
                ImVec2(std::max(sw, 150.0f), sh + 4),
                ImGuiCond_Always);

            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::PushStyleColor(ImGuiCol_FrameBg, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgActive, editBg);

            ImGui::Begin(
                winLabel,
                nullptr,
                (flags & ~ImGuiWindowFlags_NoBringToFrontOnFocus) &
                ~ImGuiWindowFlags_NoBackground
            );

            ImGui::SetCursorPos(ImVec2(0, 0));
            ImGui::PushItemWidth(std::max(sw, 150.0f));

            if (editJustOpened) {
                ImGui::SetKeyboardFocusHere();
                editJustOpened = false;
            }

            if (ImGui::InputText("##edit",
                                 editBuf,
                                 sizeof(editBuf),
                                 ImGuiInputTextFlags_EnterReturnsTrue))
            {
                cl.name = editBuf;
                if (cl.bamIdx >= 0 && cl.bamIdx < (int) plot->bam_paths.size())
                    plot->bam_labels[plot->bam_paths[cl.bamIdx]] = editBuf;
                editingIndex = -1;
                redraw = true;
                plot->processed = false;
            }

            if (ImGui::IsItemDeactivated() &&
                editingIndex == labelIdx)
            {
                editingIndex = -1;
            }

            ImGui::PopItemWidth();
            ImGui::End();
            ImGui::PopStyleColor(3);
            ImGui::PopStyleVar();
        }
        else {
            // ── Invisible click area ─────────────────────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(ImVec2(sw, sh), ImGuiCond_Always);

            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::Begin(winLabel, nullptr, flags);
            ImGui::SetCursorPos(ImVec2(0, 0));

            if (ImGui::InvisibleButton("##click", ImVec2(sw, sh))) {
                editingIndex = labelIdx;
                editJustOpened = true;
                std::strncpy(editBuf,
                             cl.name.c_str(),
                             sizeof(editBuf) - 1);
                editBuf[sizeof(editBuf) - 1] = '\0';
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("Click to edit label");

            ImGui::End();
            ImGui::PopStyleVar();

            if (overLabelOrButtons(sx, sy, sw, sh, pills)) bamButtons(ImVec2(sx + sw + 2.0f, sy));
        }

        labelIdx++;
    }

    // ---------------------------------------------------------------------
    // Coverage scale: the number at the top of each coverage track. Click it to type the
    // top of the scale for that file (every region); empty or 0 follows the data again
    // ---------------------------------------------------------------------

    static int covEditing = -1;  // collection index being edited, or -1
    static bool covJustOpened = false;
    static char covBuf[16] = {};
    if (!labels || plot->opts.max_coverage == 0) covEditing = -1;
    for (size_t ci = 0; labels && plot->opts.max_coverage != 0 && ci < plot->collections.size(); ++ci) {
        auto& cl = plot->collections[ci];
        if (cl.bamIdx < 0 || cl.covH <= 0 || (cl.covArr.empty() && cl.sampledCov.empty())) continue;
        const int fixed = plot->bamCovMax(cl.bamIdx);
        // Where drawCoverage() writes it: 8 px in, its baseline a line below 30% of the coverage
        int autoMax = std::max(10, cl.maxCoverage);
        if (!plot->opts.log2_cov && plot->opts.max_coverage > 0) autoMax = std::min(autoMax, plot->opts.max_coverage);
        const std::string shown = fixed > 0 ? std::to_string(fixed)
                                : (cl.sampledCov.empty() ? std::to_string(autoMax) : "~" + std::to_string(cl.maxCoverage));
        const float baseline = cl.paneTop + cl.covH * 0.95f * 0.3f + plot->fonts.overlayHeight;
        const float lx = cl.xOffset + 4 * ms;
        const float ly = baseline - plot->fonts.overlayHeight - 3 * ms;
        const float lw = plot->fonts.overlay.measureText(shown.c_str(), shown.size(), SkTextEncoding::kUTF8) + 8 * ms;
        const float lh = plot->fonts.overlayHeight + 6 * ms;
        if (!inPageView(ly, lh)) {
            if (covEditing == (int)ci) covEditing = -1;  // scrolled away
            continue;
        }
        const float sx = lx / ms, sy = ly / ms, sw = lw / ms, sh = lh / ms;
        char winLabel[64];
        std::snprintf(winLabel, sizeof(winLabel), "##datalabel_cov%d", (int)ci);
        if (covEditing == (int)ci) {
            // ── Editing mode, as for the file names ───────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(ImVec2(std::max(sw, 80.0f), sh + 4), ImGuiCond_Always);
            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::PushStyleColor(ImGuiCol_FrameBg, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgActive, editBg);
            ImGui::Begin(winLabel, nullptr,
                         (flags & ~ImGuiWindowFlags_NoBringToFrontOnFocus) & ~ImGuiWindowFlags_NoBackground);
            ImGui::SetCursorPos(ImVec2(0, 0));
            ImGui::PushItemWidth(std::max(sw, 80.0f));
            if (covJustOpened) {
                ImGui::SetKeyboardFocusHere();
                covJustOpened = false;
            }
            if (ImGui::InputTextWithHint("##edit", "auto", covBuf, sizeof(covBuf),
                                         ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_CharsDecimal)) {
                int v = 0;
                try { v = std::stoi(covBuf); } catch (...) { v = 0; }
                plot->setBamCovMax(cl.bamIdx, v);
                covEditing = -1;
                redraw = true;
                plot->processed = false;
            }
            if (ImGui::IsItemDeactivated() && covEditing == (int)ci) covEditing = -1;
            ImGui::PopItemWidth();
            ImGui::End();
            ImGui::PopStyleColor(3);
            ImGui::PopStyleVar();
        } else {
            // ── Invisible click area over the number ─────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(ImVec2(sw, sh), ImGuiCond_Always);
            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::Begin(winLabel, nullptr, flags);
            ImGui::SetCursorPos(ImVec2(0, 0));
            if (ImGui::InvisibleButton("##click", ImVec2(sw, sh))) {
                covEditing = (int)ci;
                covJustOpened = true;
                std::snprintf(covBuf, sizeof(covBuf), "%s", fixed > 0 ? std::to_string(fixed).c_str() : "");
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                if (fixed > 0) ImGui::SetTooltip("Coverage scale fixed at %d. Click to change; leave it empty to follow the data", fixed);
                else ImGui::SetTooltip("Click to set the top of the coverage scale");
            }
            ImGui::End();
            ImGui::PopStyleVar();
        }
    }

    // ---------------------------------------------------------------------
    // Track labels
    // ---------------------------------------------------------------------

    int nbams = static_cast<int>(plot->bams.size());
    float trackY = plot->tracksTop();  // where drawTracks() starts the panel, on a page that scrolls too
    float padY = gap;

    for (size_t ti = 0; ti < plot->tracks.size(); ++ti) {
        auto& trk = plot->tracks[ti];
        if (trk.px_height <= 0) continue;  // hidden

        int thisIdx = nbams + static_cast<int>(ti);

        float text_width = plot->fonts.measureTextWidth(trk.name);

        float lx = gap + ms;
        float ly = trackY + padY + ms;
        float lw = text_width + 16 * ms;
        float lh = overlayHeight * 2;

        float sx = lx / ms;
        float sy = ly / ms;
        float sw = lw / ms;
        float sh = lh / ms;
        const bool nameShown = inPageView(ly, lh);  // false: scrolled out of view

        const int pills = trk.drawsRows() ? 3 : 2;
        auto trackButtons = [&](ImVec2 pos) {
            const LabelButtons hit = drawLabelButtons(plot, "trk", (int)ti, pos, sh,
                                                      trk.drawsRows() ? (int)trk.scrollRows : -1);
            if (hit.close)
                askClose(false, (int)ti, trk.name.empty() ? std::filesystem::path(trk.path).filename().string() : trk.name);
            if (hit.hide) pending = "hide track" + std::to_string(ti);
            if (hit.fit) pending = "track-scroll " + std::to_string(ti) + (trk.scrollRows ? " fit" : " scroll");
        };

        char winLabel[64];
        if (!labels) {
            if (nameShown && overLabelOrButtons(sx, sy, std::max(0.0f, sw - pills * (2.0f + sh)), sh, pills)) trackButtons(ImVec2(sx, sy));
            trackY += trk.px_height;
            continue;
        }
        std::snprintf(winLabel, sizeof(winLabel),
                      "##datalabel_trk%zu", ti);

        if (!nameShown) {
            if (editingIndex == thisIdx) editingIndex = -1;  // its box has scrolled away
        } else if (editingIndex == thisIdx) {
            // ── Editing mode ─────────────────────────────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(
                ImVec2(std::max(sw, 150.0f), sh + 4),
                ImGuiCond_Always);

            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::PushStyleColor(ImGuiCol_FrameBg, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, editBg);
            ImGui::PushStyleColor(ImGuiCol_FrameBgActive, editBg);

            ImGui::Begin(
                winLabel,
                nullptr,
                (flags & ~ImGuiWindowFlags_NoBringToFrontOnFocus) &
                ~ImGuiWindowFlags_NoBackground
            );

            ImGui::SetCursorPos(ImVec2(0, 0));
            ImGui::PushItemWidth(std::max(sw, 150.0f));

            if (editJustOpened) {
                ImGui::SetKeyboardFocusHere();
                editJustOpened = false;
            }

            if (ImGui::InputText("##edit",
                                 editBuf,
                                 sizeof(editBuf),
                                 ImGuiInputTextFlags_EnterReturnsTrue))
            {
                trk.name = editBuf;
                editingIndex = -1;
                redraw = true;
                plot->processed = false;
            }

            if (ImGui::IsItemDeactivated() &&
                editingIndex == thisIdx)
            {
                editingIndex = -1;
            }

            ImGui::PopItemWidth();
            ImGui::End();
            ImGui::PopStyleColor(3);
            ImGui::PopStyleVar();
        }
        else {
            // ── Invisible click area ─────────────────────────────────
            ImGui::SetNextWindowPos(ImVec2(sx, sy), ImGuiCond_Always);
            ImGui::SetNextWindowSize(ImVec2(sw, sh), ImGuiCond_Always);

            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::Begin(winLabel, nullptr, flags);
            ImGui::SetCursorPos(ImVec2(0, 0));

            if (ImGui::InvisibleButton("##click", ImVec2(sw, sh))) {
                editingIndex = thisIdx;
                editJustOpened = true;
                std::strncpy(editBuf,
                             trk.name.c_str(),
                             sizeof(editBuf) - 1);
                editBuf[sizeof(editBuf) - 1] = '\0';
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("Click to edit label");

            ImGui::End();
            ImGui::PopStyleVar();

            if (overLabelOrButtons(sx, sy, sw, sh, pills)) trackButtons(ImVec2(sx + sw + 2.0f, sy));
        }

        // "GT: sample" labels of a VCF/BCF track's genotype rows: same box as drawTrackGenotypes()
        const int nSamples = (int)trk.sampleNames.size();
        const float gtLabelH = plot->fonts.overlayHeight + 4 * ms;
        const float gtBand = nSamples > 0 ? (trk.genotypePx - gap * 0.5f) / (float)nSamples : 0;
        if (trk.genotypePx > 0 && gtBand >= gtLabelH) {
            const float gtTop = trackY + trk.px_height - trk.genotypePx;
            for (int sample = 0; sample < nSamples; ++sample) {
                const int gtIdx = 100000 + (int)ti * 64 + sample;
                const std::string label = trk.genotypeLabel((size_t)sample);
                const float gx = (gap + ms) / ms;
                const float gy = (gtTop + ((float)sample + 0.5f) * gtBand - gtLabelH * 0.5f) / ms;
                if (!inPageView(gy * ms, gtLabelH)) continue;  // scrolled out of view
                const float gw = (plot->fonts.measureTextWidth(label) + 16 * ms) / ms;
                const float gh = gtLabelH / ms;
                std::snprintf(winLabel, sizeof(winLabel), "##datalabel_gt%zu_%d", ti, sample);
                ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
                if (editingIndex == gtIdx) {
                    ImGui::SetNextWindowPos(ImVec2(gx, gy - 2), ImGuiCond_Always);
                    ImGui::SetNextWindowSize(ImVec2(std::max(gw, 150.0f), gh + 4), ImGuiCond_Always);
                    ImGui::PushStyleColor(ImGuiCol_FrameBg, editBg);
                    ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, editBg);
                    ImGui::PushStyleColor(ImGuiCol_FrameBgActive, editBg);
                    ImGui::Begin(winLabel, nullptr,
                                 (flags & ~ImGuiWindowFlags_NoBringToFrontOnFocus) & ~ImGuiWindowFlags_NoBackground);
                    ImGui::SetCursorPos(ImVec2(0, 0));
                    ImGui::PushItemWidth(std::max(gw, 150.0f));
                    if (editJustOpened) {
                        ImGui::SetKeyboardFocusHere();
                        editJustOpened = false;
                    }
                    if (ImGui::InputText("##edit", editBuf, sizeof(editBuf), ImGuiInputTextFlags_EnterReturnsTrue)) {
                        trk.genotypeLabels.resize(trk.sampleNames.size());
                        trk.genotypeLabels[sample] = editBuf;  // emptied: back to "GT: <sample>"
                        editingIndex = -1;
                        redraw = true;
                        plot->processed = false;
                    }
                    if (ImGui::IsItemDeactivated() && editingIndex == gtIdx) editingIndex = -1;
                    ImGui::PopItemWidth();
                    ImGui::End();
                    ImGui::PopStyleColor(3);
                } else {
                    ImGui::SetNextWindowPos(ImVec2(gx, gy), ImGuiCond_Always);
                    ImGui::SetNextWindowSize(ImVec2(gw, gh), ImGuiCond_Always);
                    ImGui::Begin(winLabel, nullptr, flags);
                    ImGui::SetCursorPos(ImVec2(0, 0));
                    if (ImGui::InvisibleButton("##click", ImVec2(gw, gh))) {
                        editingIndex = gtIdx;
                        editJustOpened = true;
                        std::strncpy(editBuf, label.c_str(), sizeof(editBuf) - 1);
                        editBuf[sizeof(editBuf) - 1] = '\0';
                    }
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                        ImGui::SetTooltip("Click to edit label");
                    ImGui::End();
                }
                ImGui::PopStyleVar();
            }
        }

        trackY += trk.px_height;
    }

    if (confirmItemClose(confirmBam ? "Close file?" : "Close track?", confirmBam ? "the file" : "the track",
                         confirmName, redraw)) {
        pending = confirmCommand;
    }

    if (!pending.empty()) {
        execCommand(plot, pending, redraw);
        editingIndex = -1;
    }
}

} // namespace Menu