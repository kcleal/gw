#include "menu.h"

#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "imfilebrowser.h"
#include "plot_commands.h"
#include "utils.h"
#include "ui_style.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif

#include "../../web_link.h"

namespace Menu {

static std::string trackManagerLabel(const HGW::GwTrack& trk);  // imgui_track_manager.cpp

// -----------------------------------------------------------------------------
// Icon drawing helpers (local to this translation unit)
// -----------------------------------------------------------------------------

// Per-button icon stroke thickness scales with monitorScale / DisplayFramebufferScale
// so that on Linux HiDPI (where ImGui's framebuffer scale is 1 but content scale is >1)
// strokes don't render as 1-pixel hairlines inside oversized buttons.
// Menu button sizes come in framebuffer pixels, while ImGui works in framebuffer / monitorScale
// units. They were drawn as framebuffer pixels used as ImGui pixels, which is right on a 2x
// screen, but at 1x (most Windows and Linux monitors) the icons came out at half that size
// beside full-size ImGui text, and at 3x they spilled out of the menu bar. Keep the 2x look
// at every scale: twice the framebuffer size, in ImGui units.
static float menuButtonFit(float monitorScale) {
    return monitorScale > 0.f ? 2.f / monitorScale : 1.f;
}

// Icon buttons and marks grow a little beyond the interface's scale in a roomy window
static float iconRoom(const Manager::GwPlot* plot) { return 1.0f + (plot->roomy - 1.0f) * 0.6f; }

static float iconStrokeThickness(float monitorScale) {
    float fbScale = ImGui::GetIO().DisplayFramebufferScale.x;
    if (fbScale <= 0.f) fbScale = 1.f;
    // A one pixel line looks thin and broken on a slant, so a little more on low resolution screens
    return std::max(monitorScale < 1.75f ? 1.25f : 1.0f, monitorScale / fbScale);
}

static void drawCloseIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float pad = (max.x - min.x) * 0.30f;
    float l = min.x + pad, r = max.x - pad;
    float t = min.y + pad, b = max.y - pad;
    dl->AddLine(ImVec2(l, t), ImVec2(r, b), col, thickness);
    dl->AddLine(ImVec2(r, t), ImVec2(l, b), col, thickness);
}

static void drawPlusIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float pad = (max.x - min.x) * 0.30f;
    float l = min.x + pad, r = max.x - pad;
    float t = min.y + pad, b = max.y - pad;
    float midX = (l + r) * 0.5f;
    float midY = (t + b) * 0.5f;
    dl->AddLine(ImVec2(midX, t), ImVec2(midX, b), col, thickness);
    dl->AddLine(ImVec2(l, midY), ImVec2(r, midY), col, thickness);
}

// Zoom icons, for the region boxes and the Circos plot: a magnifier with a minus or plus in its
// lens, and a target for zooming to the region in view. Skia draws each one at the exact pixel
// size it is shown at, anti-aliased with round ends, every straight stroke on the pixel grid. The
// glyph is white and ImGui tints it, so one texture serves every colour (normal, hover)
enum class ZoomIcon { Out = 0, In, Target };

namespace {
struct ZoomIcons {
    ImTextureData tex[3];  // by ZoomIcon
    int sizePx{0}, strokePx{0};
    int usedFrame{0};
    void release() {
        for (auto& t : tex) {
            if (t.GetTexID() != ImTextureID_Invalid) {
                t.WantDestroyNextFrame = true;
                t.UnusedFrames = 1;
                t.SetStatus(ImTextureStatus_WantDestroy);
                ImGui_ImplOpenGL3_UpdateTexture(&t);
            }
            t.DestroyPixels();
        }
        sizePx = strokePx = 0;
    }
};
std::vector<std::unique_ptr<ZoomIcons>> zoomIcons;  // one per size in use

sk_sp<SkImage> renderZoomIcon(int size, int stroke, ZoomIcon kind) {
#if !defined(OLD_SKIA) || OLD_SKIA == 0
    auto surface = SkSurfaces::Raster(SkImageInfo::MakeN32Premul(size, size));
#else
    auto surface = SkSurface::MakeRasterN32Premul(size, size);
#endif
    if (!surface) return nullptr;
    SkCanvas* canvas = surface->getCanvas();
    canvas->clear(SK_ColorTRANSPARENT);
    SkPaint paint;
    paint.setAntiAlias(true);
    paint.setColor(SK_ColorWHITE);
    paint.setStyle(SkPaint::kStroke_Style);
    paint.setStrokeWidth((float)stroke);
    paint.setStrokeCap(SkPaint::kRound_Cap);
    // A magnifier: lens, a handle down to the right, and a minus (out) or plus (in) in the lens.
    // The lens centre is on the pixel grid (a half pixel for a stroke an odd number of pixels
    // wide), so the sign's strokes are crisp and sit exactly in the middle of the lens
    const float S = (float)size, w = (float)stroke;
    const float off = (stroke % 2) ? 0.5f : 0.f;
    if (kind == ZoomIcon::Target) {
        // A ring with a dot in the middle and four ticks across the ring, as map apps use for
        // "where am I"
        const float c = std::floor(S * 0.5f) + off;
        const float r = std::round(S * 0.3f), tick = std::max(1.f, std::round(S * 0.13f));
        canvas->drawCircle(c, c, r, paint);
        for (int k = 0; k < 4; ++k) {
            const float dx = k == 0 ? 1.f : k == 1 ? -1.f : 0.f, dy = k == 2 ? 1.f : k == 3 ? -1.f : 0.f;
            canvas->drawLine(c + dx * (r - tick * 0.5f), c + dy * (r - tick * 0.5f), c + dx * (r + tick), c + dy * (r + tick), paint);
        }
        paint.setStyle(SkPaint::kFill_Style);
        canvas->drawCircle(c, c, std::max(w, S * 0.1f), paint);
        return surface->makeImageSnapshot();
    }
    const float d = 0.70710678f;
    const float r = std::round(S * 0.3f);       // lens radius, to the middle of the stroke
    const float handle = S * 0.32f;             // handle length beyond the lens
    // Centre lens and handle together in the square
    float c = S * 0.5f - ((r + handle) * d - r) * 0.5f;
    c = std::round(c - off) + off;
    canvas->drawCircle(c, c, r, paint);
    canvas->drawLine(c + r * d, c + r * d, c + (r + handle) * d, c + (r + handle) * d, paint);
    const float a = std::max(1.f, std::round(r * 0.5f));
    paint.setStrokeCap(SkPaint::kButt_Cap);  // square ends keep the sign's arms exactly equal
    canvas->drawLine(c - a, c, c + a, c, paint);
    if (kind == ZoomIcon::In) canvas->drawLine(c, c - a, c, c + a, paint);
    return surface->makeImageSnapshot();
}
}  // namespace

void clearZoomIcons() {
    for (auto& icons : zoomIcons) icons->release();
    zoomIcons.clear();
}

// Draws the icon centred in [min, max], on whole pixels, sized to the button
static void drawZoomIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness, ZoomIcon kind) {
    if (!ImGui::GetIO().BackendRendererUserData) return;  // no GL (tests): nothing to show
    float fbs = ImGui::GetIO().DisplayFramebufferScale.x;
    if (fbs <= 0.f) fbs = 1.f;
    const float side = std::min(max.x - min.x, max.y - min.y);
    const int sizePx = std::max(8, (int)std::lround(side * 0.6f * fbs));
    const int strokePx = std::max(1, (int)std::lround(thickness * fbs));
    const int frame = ImGui::GetFrameCount();
    auto found = std::find_if(zoomIcons.begin(), zoomIcons.end(), [&](const auto& z) { return z->sizePx == sizePx && z->strokePx == strokePx; });
    if (found == zoomIcons.end()) {
        // Sizes not drawn lately, from before the window moved to another screen, are let go; one
        // drawn this frame is still to be shown
        for (size_t i = 0; i < zoomIcons.size();) {
            if (zoomIcons[i]->usedFrame < frame - 1) { zoomIcons[i]->release(); zoomIcons.erase(zoomIcons.begin() + (long)i); }
            else ++i;
        }
        auto made = std::make_unique<ZoomIcons>();
        auto& icons = *made;
        for (int i = 0; i < 3; ++i) {
            sk_sp<SkImage> img = renderZoomIcon(sizePx, strokePx, (ZoomIcon)i);
            if (!img) return;
            auto& t = icons.tex[i];
            t.WantDestroyNextFrame = false;
            t.SetStatus(ImTextureStatus_Destroyed);
            t.Create(ImTextureFormat_RGBA32, sizePx, sizePx);
            const auto info = SkImageInfo::Make(sizePx, sizePx, kRGBA_8888_SkColorType, kUnpremul_SkAlphaType);
            if (!img->readPixels(info, t.Pixels, t.GetPitch(), 0, 0)) { t.DestroyPixels(); return; }
        }
        icons.sizePx = sizePx;
        icons.strokePx = strokePx;
        zoomIcons.push_back(std::move(made));
        found = zoomIcons.end() - 1;
    }
    (*found)->usedFrame = frame;
    auto& t = (*found)->tex[(int)kind];
    if (!t.Pixels) return;
    ImGui_ImplOpenGL3_UpdateTexture(&t);
    // Whole pixels, so the texture is shown one texel per pixel, unblurred
    const float x0 = std::round((min.x + max.x) * 0.5f * fbs - sizePx * 0.5f) / fbs;
    const float y0 = std::round((min.y + max.y) * 0.5f * fbs - sizePx * 0.5f) / fbs;
    dl->AddImage(t.GetTexRef(), ImVec2(x0, y0), ImVec2(x0 + sizePx / fbs, y0 + sizePx / fbs), ImVec2(0, 0), ImVec2(1, 1), col);
}

static void drawClipboardIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float w = max.x - min.x;
    float h = max.y - min.y;
    float hPad = w * 0.20f;
    float tabH = h * 0.26f;
    float tabW = w * 0.38f;
    dl->AddRect(ImVec2(min.x + hPad, min.y + tabH * 0.5f),
                ImVec2(max.x - hPad, max.y - hPad * 0.5f),
                col, 0, 0, thickness);
    float tx = min.x + (w - tabW) * 0.5f;
    dl->AddRectFilled(ImVec2(tx, min.y + hPad * 0.4f),
                      ImVec2(tx + tabW, min.y + tabH),
                      col);
}

static void drawHamburgerIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float w = max.x - min.x;
    float h = max.y - min.y;
    float hPad = w * 0.25f;
    float vPad = h * 0.30f;
    float l = min.x + hPad, r = max.x - hPad;
    float t = min.y + vPad, b = max.y - vPad;
    float midY = (t + b) * 0.5f;
    dl->AddLine(ImVec2(l, t),    ImVec2(r, t),    col, thickness);
    dl->AddLine(ImVec2(l, midY), ImVec2(r, midY), col, thickness);
    dl->AddLine(ImVec2(l, b),    ImVec2(r, b),    col, thickness);
}

static void drawSquareIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float pad = (max.x - min.x) * 0.28f;
    dl->AddRect(ImVec2(min.x + pad, min.y + pad),
                ImVec2(max.x - pad, max.y - pad),
                col, 0.0f, 0, thickness);
}

static void drawArrowRightIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    float w = max.x - min.x;
    float h = max.y - min.y;
    float padX = w * 0.22f;
    float padY = h * 0.30f;
    float x0 = min.x + padX;
    float x1 = max.x - padX;
    float y0 = min.y + padY;
    float y1 = max.y - padY;
    float cy = (y0 + y1) * 0.5f;
    // Shaft
    dl->AddLine(ImVec2(x0, cy), ImVec2(x1 - (x1 - x0) * 0.35f, cy), col, thickness);
    // Arrowhead
    dl->AddLine(ImVec2(x1 - (x1 - x0) * 0.35f, y0), ImVec2(x1, cy), col, thickness);
    dl->AddLine(ImVec2(x1 - (x1 - x0) * 0.35f, y1), ImVec2(x1, cy), col, thickness);
}

// Local exec helper (execCommand in imgui_command_dialog.cpp is file-static)
//static void execCmd(Manager::GwPlot* plot, const std::string& cmd_str, bool& redraw) {
//    std::string cmd = cmd_str;
//    std::ostream& out = plot->terminalOutput ? std::cout : plot->outStr;
//    Commands::run_command_map(plot, cmd, out);
//    redraw = true;
//}

// -----------------------------------------------------------------------------
// Helpers
// -----------------------------------------------------------------------------

static std::string formatRegion(const Utils::Region& r) {
    return r.chrom + ":" +
           Utils::formatNum(r.start) + "-" +
           Utils::formatNum(r.end);
}

// -----------------------------------------------------------------------------
// Top menu + region boxes
// -----------------------------------------------------------------------------

void drawImGuiTopMenu(Manager::GwPlot* plot, float gap, float overlayHeight, bool& redraw) {
    // Settings fills the viewport and provides its own close button.
    if (plot->mode == Manager::Show::SETTINGS) return;
    float ms = plot->monitorScale;
    float scrGap = gap / ms;
    float scrOverlay = overlayHeight / ms;
    gap *= menuButtonFit(ms);
    overlayHeight *= menuButtonFit(ms) * iconRoom(plot);
    // Centred in the bar
    float menuY = std::max(1.0f, (plot->topMenuSpace / ms - overlayHeight) * 0.5f);
    ImGui::SetNextWindowPos(ImVec2(scrGap * 0.5f, menuY), ImGuiCond_Always);
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration
                            | ImGuiWindowFlags_NoBackground
                            | ImGuiWindowFlags_AlwaysAutoResize
                            | ImGuiWindowFlags_NoMove
                            | ImGuiWindowFlags_NoFocusOnAppearing
                            | ImGuiWindowFlags_NoNav;

    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(gap * 0.5f, 0));
    ImGui::Begin("##TopMenu", nullptr, flags);

    float btnSide = overlayHeight;
    ImVec2 btnSize(btnSide, btnSide);
    float iconStroke = iconStrokeThickness(ms);
    ImU32 iconCol = Themes::UI::u32(Themes::UI::palette().textMuted);
    ImU32 iconHoverCol = Themes::UI::u32(Themes::UI::palette().text);

    // Hamburger and view buttons: icon only, no fill or outline until hovered
    Themes::UI::pushIconButtonStyle();

    // Hamburger button
    ImVec2 cursor = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##hamburger", btnSize)) {
        ImGui::OpenPopup("##TopMenuPopup");
    }
    bool hovered = ImGui::IsItemHovered();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Menu");
    drawHamburgerIcon(ImGui::GetWindowDrawList(), cursor,
                        ImVec2(cursor.x + btnSide, cursor.y + btnSide),
                        hovered ? iconHoverCol : iconCol, iconStroke);

    // View button — to the right of the burger (tight spacing like + and X buttons)
    ImGui::SameLine(0, gap * 0.25f);
    ImVec2 viewCursor = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##viewbtn", btnSize)) {
        ImGui::OpenPopup("##ViewPopup");
    }
    bool viewHovered = ImGui::IsItemHovered();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("View options");
    drawSquareIcon(ImGui::GetWindowDrawList(), viewCursor,
                    ImVec2(viewCursor.x + btnSide, viewCursor.y + btnSide),
                    viewHovered ? iconHoverCol : iconCol, iconStroke);
#ifndef __EMSCRIPTEN__
    // Shown only while files are shared, in the accent colour
    const bool sharing = Share::running();
    if (sharing) {
        ImGui::SameLine(0, gap * 0.25f);
        const ImVec2 at = ImGui::GetCursorScreenPos();
        if (ImGui::Button("##sharebtn", btnSize)) plot->shareDialogOpen = !plot->shareDialogOpen;
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Sharing. %s", peopleViewing().c_str());
        drawShareIcon(ImGui::GetWindowDrawList(), at, ImVec2(at.x + btnSide, at.y + btnSide), Themes::UI::u32(Themes::UI::palette().accent), iconStroke);
    }
#else
    const bool sharing = false;
#endif
    Themes::UI::popIconButtonStyle();



    // Hamburger popup — increased padding for tablet-friendly touch targets
    ImGui::SetNextWindowPos(ImVec2(cursor.x, cursor.y + btnSide), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(gap * 0.75f, gap * 0.5f));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(gap * 0.5f, gap * 0.4f));
    if (ImGui::BeginPopup("##TopMenuPopup")) {
        if (ImGui::BeginMenu("Open file")) {
        if (ImGui::MenuItem("Local file")) {
            if(plot->remoteCommand) plot->remoteCommand("open");
#ifdef __EMSCRIPTEN__
            else plot->openDialogOpen = true;
#else
            else plot->openDialogOpen = true;
#endif
        }
        if(ImGui::MenuItem("Online file",nullptr,false,!plot->remoteCommand)) onlineFileDialogOpen=true;
        if (!plot->remoteCommand) {
            const std::vector<std::string> recent = plot->recentItems("recent-files");
            if (!recent.empty()) {
                ImGui::SeparatorText("Recent");
                for (size_t i = 0; i < recent.size(); ++i) {
                    const std::string &path = recent[i];
                    std::string name = std::filesystem::path(path).filename().string();
                    if (name.empty()) name = path;
                    ImGui::PushID((int) i);
                    if (ImGui::MenuItem(name.c_str())) execCommand(plot, "load \"" + path + "\"", redraw);
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", path.c_str());
                    ImGui::PopID();
                }
            }
        }
        ImGui::EndMenu();
        }
        if (!plot->remoteCommand) {
            const std::vector<std::string> places = plot->recentItems("recent-regions");
            ImGui::BeginDisabled(places.empty());
            if (ImGui::BeginMenu("Go to recent")) {
                for (size_t i = 0; i < places.size(); ++i) {
                    ImGui::PushID((int) i);
                    if (ImGui::MenuItem(places[i].c_str())) execCommand(plot, "goto " + places[i], redraw);
                    ImGui::PopID();
                }
                ImGui::EndMenu();
            }
            ImGui::EndDisabled();
        }
        if (!plot->remoteCommand && ImGui::BeginMenu("Go", !plot->regions.empty())) {
            auto item = [&](const char* text, const char* keys, const char* command, bool on) {
                if (ImGui::MenuItem(text, keys, false, on)) execCommand(plot, command, redraw);
            };
#ifdef __APPLE__
            const char *altKeys[] = {"Option+Left", "Option+Right"}, *ctrlKeys[] = {"Cmd+F", "Cmd+B"};
#else
            const char *altKeys[] = {"Alt+Left", "Alt+Right"}, *ctrlKeys[] = {"Ctrl+F", "Ctrl+B"};
#endif
            item("Back", altKeys[0], "back", plot->visited.canGo(-1));
            item("Forward", altKeys[1], "forward", plot->visited.canGo(1));
            ImGui::Separator();
            item("Next feature", ctrlKeys[0], "next-feature", !plot->tracks.empty());
            item("Previous feature", ctrlKeys[1], "prev-feature", !plot->tracks.empty());
            ImGui::Separator();
            // Sequence search; the matches become a track
            static char motif[256] = "";
            ImGui::TextDisabled("Find a sequence");
            ImGui::SetNextItemWidth(ImGui::GetFontSize() * 12);
            const bool enter = ImGui::InputTextWithHint("##motif", "e.g. GAATTC or CCWGG", motif, sizeof(motif), ImGuiInputTextFlags_EnterReturnsTrue);
            const bool motifShown = std::any_of(plot->tracks.begin(), plot->tracks.end(),
                                                [](const HGW::GwTrack& t) { return t.kind == HGW::FType::MOTIF; });
            if ((ImGui::Button("Find") || enter) && motif[0]) execCommand(plot, std::string("motif ") + motif, redraw);
            ImGui::SameLine();
            ImGui::BeginDisabled(!motifShown);
            if (ImGui::Button("<##motif")) execCommand(plot, "motif prev", redraw);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Previous match");
            ImGui::SameLine();
            if (ImGui::Button(">##motif")) execCommand(plot, "motif next", redraw);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Next match");
            ImGui::SameLine();
            if (ImGui::Button("Clear##motif")) execCommand(plot, "motif off", redraw);
            ImGui::EndDisabled();
            ImGui::EndMenu();
        }
        bool hasFiles = !plot->bam_paths.empty() || !plot->tracks.empty() || !plot->variantTracks.empty() || (plot->remoteCommand && !plot->remoteTracks.empty());
        if (ImGui::MenuItem("Close file", nullptr, false, hasFiles)) {
            plot->closeDialogOpen = true;
        }
        if (plot->undo) {
            // No shortcut text here: its column would widen the whole menu
            auto stepItem = [&](const char* verb, bool available) {
                if (ImGui::MenuItem(verb, nullptr, false, available && plot->mode != Manager::Show::SETTINGS)) {
                    std::string cmd = verb[0] == 'U' ? "undo" : "redo";
                    std::ostringstream ignored;  // as for the shortcut, don't open the output window
                    Commands::run_command_map(plot, cmd, ignored);
                    redraw = true;
                }
            };
            stepItem("Undo", !plot->undo->undoLabel().empty());
            stepItem("Redo", !plot->undo->redoLabel().empty());
        }
        if (ImGui::MenuItem("Tracks", nullptr, plot->trackManagerOpen)) {
            plot->trackManagerOpen = !plot->trackManagerOpen;
        }
        if (!plot->variantTracks.empty() && ImGui::MenuItem("Variants", nullptr, plot->labelTableDialogOpen)) {
            plot->labelTableDialogOpen = !plot->labelTableDialogOpen;
        }
        if (plot->variantTracks.size() > 1 && ImGui::BeginMenu("Variant files")) {
            for (int i = 0; i < (int)plot->variantTracks.size(); ++i) {
                const std::string& name = plot->variantTracks[i].fileName.empty()
                                            ? plot->variantTracks[i].path
                                            : plot->variantTracks[i].fileName;
                bool selected = (plot->variantFileSelection == i);
                // Separate entries can have the same filename (or be the same file).
                ImGui::PushID(i);
                if (ImGui::MenuItem(name.c_str(), nullptr, selected)) {
                    plot->selectVariantFile(i);
                    redraw = true;
                }
                ImGui::PopID();
            }
            ImGui::EndMenu();
        }
        if (ImGui::MenuItem("Tools", nullptr, plot->commandDialogOpen)) {
            plot->commandDialogOpen = !plot->commandDialogOpen;
        }
        if (ImGui::MenuItem("Command bar", "/", plot->commandBarVisible)) {
            plot->commandBarVisible = !plot->commandBarVisible;
            if (!plot->commandBarVisible) plot->setCommandCapture(false);
            redraw = true;
        }
        if (ImGui::MenuItem("Output", nullptr, plot->showCommandStatus)) {
            plot->showCommandStatus = !plot->showCommandStatus;
            redraw = true;
        }
#ifndef __EMSCRIPTEN__
        if (!plot->remoteCommand && ImGui::MenuItem("Share", nullptr, plot->shareDialogOpen)) {
            plot->shareDialogOpen = !plot->shareDialogOpen;
        }
#endif
        if (!plot->remoteCommand) {
            const bool possible = !WebLink::make(*plot).url.empty();
            if (ImGui::MenuItem("Copy web link", nullptr, false, possible)) execCommand(plot, "web-link", redraw);
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled)) {
                ImGui::SetTooltip(possible ? "Copy a link that opens this view in the online GW"
                                           : "Needs files that are on the web, or an online genome and a region");
            }
        }
        if (ImGui::MenuItem("Settings")) {
            if (plot->mode != Manager::Show::SETTINGS) {
                plot->last_mode = plot->mode;
                plot->mode = Manager::Show::SETTINGS;
                plot->opts.menu_table = Themes::MenuTable::MAIN;
                plot->opts.menu_level = "";
            } else {
                plot->mode = plot->last_mode;
                plot->opts.editing_underway = false;
            }
        }
        if (ImGui::MenuItem("Help")) {
            plot->helpDialogOpen = !plot->helpDialogOpen;
        }
        ImGui::EndPopup();
    }
    ImGui::PopStyleVar(2);  // item spacing, popup padding

    // View popup — display toggles, link mode, refresh, find
    ImGui::SetNextWindowPos(ImVec2(viewCursor.x, viewCursor.y + btnSide), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(gap * 0.5f, gap * 0.5f));
    if (ImGui::BeginPopup("##ViewPopup")) {
        Themes::IniOptions &opts = plot->opts;

        // Display toggles
        Themes::UI::sectionHeading("Display", false);
        bool b_alignments = opts.alignments;
        if (ImGui::Checkbox("Alignments", &b_alignments)) {
            opts.alignments = b_alignments;
            redraw = true; plot->processed = false;
        }
        bool b_cov = opts.max_coverage > 0;
        if (ImGui::Checkbox("Coverage", &b_cov)) {
            execCommand(plot, b_cov ? "cov 10000000" : "cov 0", redraw);
            plot->processed = false;
        }
        bool b_insertions = opts.small_indel_threshold > 0;
        if (ImGui::Checkbox("Indels", &b_insertions)) {  // small insertions and deletion cuts
            opts.small_indel_threshold = b_insertions ? opts.savedThreshold("small_indel") : 0;
            redraw = true; plot->processed = false;
        }
        bool b_mismatches = opts.snp_threshold > 0;
        if (ImGui::Checkbox("Mismatches", &b_mismatches)) {
            opts.snp_threshold = b_mismatches ? opts.savedThreshold("snp") : 0;
            redraw = true; plot->processed = false;
        }
        bool b_edges = opts.edge_highlights > 0;
        if (ImGui::Checkbox("Edges", &b_edges)) {
            opts.edge_highlights = b_edges ? opts.savedThreshold("edge_highlights") : 0;
            redraw = true; plot->processed = false;
        }
        bool b_softclips = opts.soft_clip_threshold > 0;
        if (ImGui::Checkbox("Soft-clips", &b_softclips)) {
            opts.soft_clip_threshold = b_softclips ? opts.savedThreshold("soft_clip") : 0;
            redraw = true; plot->processed = false;
        }
        bool b_mods = opts.parse_mods;
        if (ImGui::Checkbox("Mods", &b_mods)) {
            opts.parse_mods = b_mods;
            redraw = true; plot->processed = false;
        }
        if (ImGui::Checkbox("Line", &plot->drawLine)) {
            redraw = true;
        }
        bool b_centre = opts.centre_line;
        if (ImGui::Checkbox("Centre line", &b_centre)) {
            execCommand(plot, b_centre ? "centre-line on" : "centre-line off", redraw);
            opts.myIni["general"]["centre_line"] = b_centre ? "true" : "false";
        }
        bool b_tlen_y = opts.tlen_yscale;
        if (ImGui::Checkbox("Tlen-y", &b_tlen_y)) {
            execCommand(plot, "tlen-y", redraw);
            plot->processed = false;
        }
        if (ImGui::Checkbox("Expand tracks", &opts.expand_tracks)) {
            redraw = true; plot->processed = false;
        }
        if (ImGui::Checkbox("Log2 coverage", &opts.log2_cov)) {
            redraw = true; plot->processed = false;
        }
        if (ImGui::Checkbox("Translation", &opts.show_translation)) {
            plot->setScaling();
            redraw = true; plot->processed = false;
        }
        if (ImGui::Checkbox("Pangenome", &plot->pangenomeOpen)) redraw = true;

        // Read sorting and quick filters, backed by the sort / filter / remove-filter commands
        bool haveReads = !plot->bam_paths.empty() || (plot->remoteCommand && !plot->remoteScrollbars.empty());
        // Give menu rows the same pitch as the checkboxes above (frame height + spacing);
        // pushed before the separator so it is spaced like the one above Refresh
        const ImGuiStyle& style = ImGui::GetStyle();
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing,
                            ImVec2(style.ItemSpacing.x, style.ItemSpacing.y + style.FramePadding.y * 2));
        ImGui::Separator();
        const bool tiled = plot->mode == Manager::Show::TILED;
        ImGui::BeginDisabled(!haveReads || (!tiled && plot->regions.empty()));
        if (ImGui::BeginMenu("Sort")) {
            ImGui::PushItemFlag(ImGuiItemFlags_AutoClosePopups, false);
            const Utils::SortType current = Utils::sortGroup(currentSort(plot));
            auto sortBy = [&](Utils::SortType sort) {
                execCommand(plot, sort == Utils::SortType::NONE ? "sort none" : sortCommand(sort), redraw);
            };
            bool byNone = current == Utils::SortType::NONE;
            if (ImGui::MenuItem("None", nullptr, byNone) && !byNone) sortBy(Utils::SortType::NONE);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Resets the view, including filters");
            for (const auto& g : Utils::sortGroups()) {
                bool on = current == g.type;
                if (ImGui::MenuItem(g.label, nullptr, on) && !on) sortBy(g.type);
            }
            // The read group, and the tag in use, beside the others; the rest one step further
            const auto tags = sortTagChoices(plot);
            const Utils::SortType rg = Utils::sortByTag("RG");
            for (const auto& t : tags) {
                const bool on = current == t.sort;
                if ((on || t.sort == rg) && ImGui::MenuItem(t.label.c_str(), nullptr, on) && !on) sortBy(t.sort);
            }
            if (ImGui::BeginMenu("Other tag")) {
                for (const auto& t : tags) {
                    if (t.sort == rg || t.sort == current) continue;
                    if (ImGui::MenuItem(t.label.c_str())) sortBy(t.sort);
                }
                const std::string tag = sortTagField(ImGui::GetFontSize() * 9.f);
                if (!tag.empty()) sortBy(sortForTag(tag));
                ImGui::EndMenu();
            }
            ImGui::PopItemFlag();
            ImGui::EndMenu();
        }
        ImGui::EndDisabled();
        // Alignment files and tracks can be hidden as well as classes of read
        const bool haveTracks = !plot->tracks.empty() || (plot->remoteCommand && !plot->remoteTracks.empty());
        ImGui::BeginDisabled(!haveReads && !haveTracks);
        if (ImGui::BeginMenu("Hide")) {
            ImGui::PushItemFlag(ImGuiItemFlags_AutoClosePopups, false);
            struct QuickFilter { const char* label; const char* expr; };
            static const QuickFilter quickFilters[] = {
                {"Duplicates", "~flag & 1024"},
                {"Secondary", "~flag & 256"},
                {"Supplementary", "~flag & 2048"},
                {"MAPQ 0", "mapq > 0"},
            };
            ImGui::BeginDisabled(!haveReads || (!tiled && plot->regions.empty()));
            for (const auto& qf : quickFilters) {
                bool on = std::any_of(plot->filters.begin(), plot->filters.end(),
                                      [&](const Parse::Parser& f) { return f.filter_str == qf.expr; });
                if (ImGui::MenuItem(qf.label, nullptr, on)) {
                    execCommand(plot, std::string(on ? "remove-filter " : "filter ") + qf.expr, redraw);
                }
            }
            if (!plot->filters.empty()) {
                ImGui::Separator();
                if (ImGui::MenuItem("Clear filters")) execCommand(plot, "refresh", redraw);
                if (ImGui::IsItemHovered()) {
                    std::string active;
                    for (auto& f : plot->filters) active += f.filter_str + "\n";
                    ImGui::SetTooltip("Active filters:\n%s", active.c_str());
                }
            }
            ImGui::EndDisabled();
            // Ticked items are hidden, as for the filters above
            std::string toggle;
            auto hideItem = [&](const std::string& target, const std::string& name, bool hidden) {
                const std::string item = (name.empty() ? target : name) + "##" + target;  // names may repeat
                if (ImGui::MenuItem(item.c_str(), nullptr, hidden)) toggle = (hidden ? "unhide " : "hide ") + target;
                if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", target.c_str());
            };
            if (!plot->remoteCommand && !plot->bams.empty()) {
                Themes::UI::sectionHeading("Alignments");
                for (int i = 0; i < (int)plot->bams.size(); ++i)
                    hideItem("bam" + std::to_string(i), plot->bamLabel(i), plot->bamHidden(i));
            }
            if (haveTracks) {
                Themes::UI::sectionHeading("Tracks");
                for (int i = 0; i < (int)plot->tracks.size(); ++i)
                    hideItem("track" + std::to_string(i), trackManagerLabel(plot->tracks[i]), plot->tracks[i].hidden);
                if (plot->remoteCommand) {
                    for (int i = 0; i < (int)plot->remoteTracks.size(); ++i)
                        hideItem("track" + std::to_string(i), plot->remoteTracks[i].name, plot->remoteTracks[i].height <= 0);
                }
            }
            if (!toggle.empty()) execCommand(plot, toggle, redraw);
            ImGui::PopItemFlag();
            ImGui::EndMenu();
        }
        ImGui::EndDisabled();
        ImGui::BeginDisabled(!haveReads || (!tiled && plot->regions.empty()));
        if (ImGui::BeginMenu("Link")) {
            ImGui::PushItemFlag(ImGuiItemFlags_AutoClosePopups, false);
            const char* linkModes[] = {"none", "sv", "all"};
            const char* linkLabels[] = {"None", "Structural variants", "All reads"};
            for (int i = 0; i < 3; ++i) {
                if (ImGui::MenuItem(linkLabels[i], nullptr, opts.link_op == i) && opts.link_op != i) {
                    execCommand(plot, std::string("link ") + linkModes[i], redraw);
                    plot->processed = false;
                }
            }
            ImGui::PopItemFlag();
            ImGui::EndMenu();
        }
        ImGui::EndDisabled();
        // Splice junctions for every alignment file: none, bars (the usual style) or sashimi arcs
        ImGui::BeginDisabled(plot->bam_paths.empty() && !plot->remoteCommand);
        if (ImGui::BeginMenu("Introns")) {
            ImGui::PushItemFlag(ImGuiItemFlags_AutoClosePopups, false);
            const int nBams = (int) plot->bam_paths.size();
            int shown = 0, sashimi = 0;  // intron tracks, and how many are drawn as arcs
            std::vector<bool> has(nBams, false);
            for (const auto& t : plot->tracks) {
                if (t.kind != HGW::FType::INTRON || t.bamIndex < 0 || t.bamIndex >= nBams || has[t.bamIndex]) continue;
                has[t.bamIndex] = true;
                ++shown;
                sashimi += t.sashimi ? 1 : 0;
            }
            const bool local = !plot->remoteCommand;
            const bool off = local && shown == 0;
            const bool bars = local && shown == nBams && nBams > 0 && sashimi == 0;
            const bool arcs = local && shown == nBams && nBams > 0 && sashimi == nBams;
            std::vector<std::string> cmds;
            if (ImGui::MenuItem("Off", nullptr, off) && !off) {
                if (local) {
                    for (int i = 0; i < nBams; ++i) if (has[i]) cmds.push_back("introns " + std::to_string(i));
                } else {
                    cmds.push_back("introns");
                }
            }
            for (int style = 0; style < 2; ++style) {
                const bool on = style == 0 ? bars : arcs;
                const char* name = style == 0 ? "bars" : "sashimi";
                if (ImGui::MenuItem(style == 0 ? "Bars" : "Sashimi", nullptr, on) && !on) {
                    if (local) {
                        for (int i = 0; i < nBams; ++i) cmds.push_back(std::string("introns ") + name + " " + std::to_string(i));
                    } else {
                        cmds.push_back(std::string("introns ") + name);
                    }
                }
                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip(style == 0 ? "Junctions as bars, shaded by read support"
                                                 : "Junctions as arcs labelled with read counts:\nforward strand above, reverse below");
                }
            }
            for (const auto& c : cmds) execCommand(plot, c, redraw);
            if (!cmds.empty()) plot->processed = false;
            ImGui::PopItemFlag();
            ImGui::EndMenu();
        }
        ImGui::EndDisabled();
        ImGui::Separator();
        if (ImGui::MenuItem("Refresh")) {
            execCommand(plot, "refresh", redraw);
            plot->processed = false;
        }
        ImGui::PopStyleVar();

        ImGui::EndPopup();
    }
    ImGui::PopStyleVar();  // popup padding

    ImGui::End();
    ImGui::PopStyleVar(2);  // item spacing, window padding

    // Region text boxes — one per region, positioned according to regionWidth
    // Always show at least one box even if no regions are loaded
    if (plot->mode != Manager::Show::SETTINGS) {
        ImGuiIO& io = ImGui::GetIO();
        // scrGap and scrOverlay convert the unscaled framebuffer sizes to screen coords
        float rw = plot->regionWidth / ms;

        // Background color from Skia theme (use bgMenu to match the Skia menu bar)
        SkColor bgClr = plot->opts.theme.bgMenu.getColor();
        ImVec4 bgCol(SkColorGetR(bgClr) / 255.f, SkColorGetG(bgClr) / 255.f,
                        SkColorGetB(bgClr) / 255.f, 1.0f);

        // Persistent buffers for region text inputs (up to 64 regions)
        static char regionBufs[64][128] = {};
        static bool regionActive[64] = {};

        // Minimum width: 15 characters worth
        float minTextBoxWidth = ImGui::CalcTextSize("XXXXXXXXXXXXXXX").x + scrGap;
        size_t nRegions = plot->regions.size();
        size_t nBoxes = std::max(nRegions, (size_t)1);

        float burgerEnd = scrGap * 0.5f + overlayHeight + gap * 0.25f + overlayHeight + scrGap * 0.5f
                          + (sharing ? gap * 0.25f + overlayHeight : 0.f);

        bool hasTileTracks = !plot->variantTracks.empty();
        bool inTiled = (plot->mode == Manager::Show::TILED);

        // Single window spanning the full width for all region text boxes
        ImGui::SetNextWindowPos(ImVec2(0, menuY), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(io.DisplaySize.x, std::max(scrOverlay + 4, overlayHeight + 2)), ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
        ImGuiWindowFlags boxFlags = ImGuiWindowFlags_NoDecoration
                                    | ImGuiWindowFlags_NoBackground
                                    | ImGuiWindowFlags_NoMove
                                    | ImGuiWindowFlags_NoFocusOnAppearing
                                    | ImGuiWindowFlags_NoNav
                                    | ImGuiWindowFlags_NoSavedSettings
                                    | ImGuiWindowFlags_NoBringToFrontOnFocus;
        ImGui::Begin("##RegionBoxes", nullptr, boxFlags);

        ImGui::PushStyleColor(ImGuiCol_FrameBg, bgCol);
        ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, bgCol);
        ImGui::PushStyleColor(ImGuiCol_FrameBgActive, bgCol);
        ImGui::PushStyleColor(ImGuiCol_Border, ImVec4(0.5f, 0.5f, 0.5f, 0.5f));
        // Text color matching the Skia theme's tcDel (used in command box text too)
        SkColor tcClr = plot->opts.theme.tcDel.getColor();
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(SkColorGetR(tcClr) / 255.f, SkColorGetG(tcClr) / 255.f,
                                                        SkColorGetB(tcClr) / 255.f, 1.0f));
        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.f);

        float cbSide = overlayHeight;
        float btnGap = gap * 0.25f;
        // Base space for dup + close buttons; tile button adds one more slot in last column
        float rightBtnsWidth_base = cbSide + btnGap + cbSide + gap * 0.5f;
        // Zoom out and in, side by side right of each location box: as tall as the bar, a little wider,
        // so they are easy to hit with a finger as well as the mouse
        const float zoomW = cbSide * 1.4f;
        const float zoomGap = btnGap;

        if (!inTiled) {
            // First pass: draw all text boxes
            for (size_t i = 0; i < nBoxes && i < 64; ++i) {
                // Build display string
                std::string display;
                bool emptyRegion = (i >= nRegions);
                if (!emptyRegion) {
                    display = formatRegion(plot->regions[i]);
                }

                float textBoxWidth = std::max(minTextBoxWidth,
                    ImGui::CalcTextSize(display.c_str()).x + scrGap);

                // Last column reserves extra space for tile button when present
                float rightBtnsWidth = rightBtnsWidth_base;
                if (hasTileTracks && i == nBoxes - 1) {
                    rightBtnsWidth += cbSide + btnGap;
                }

                // Center on the region column, then clamp width and position to avoid buttons
                // This region's column (GwPlot::regionLefts / regionWidths), in screen units
                const bool hasCol = i < nRegions;
                float rwI = hasCol ? plot->regionW((int)i) / ms : rw;
                float colWidth = (nRegions > 0) ? rwI : io.DisplaySize.x;
                float regionLeft = hasCol ? plot->regionLeft((int)i) / ms : colWidth * (float)i;
                float regionCenter = regionLeft + colWidth * 0.5f;
                float leftEdge = (i == 0) ? burgerEnd : regionLeft;
                float rightEdge = (!emptyRegion) ? (regionLeft + rwI - rightBtnsWidth) : (regionLeft + colWidth);
                // Room for the zoom buttons, side by side right of the box, when the column has it
                const float zoomGroup = zoomGap + 2 * zoomW;
                const bool zoomBtns = !emptyRegion && rightEdge - leftEdge >= minTextBoxWidth * 0.6f + zoomGroup;
                if (zoomBtns) rightEdge -= zoomGroup;
                float maxTextBoxWidth = rightEdge - leftEdge;
                if (maxTextBoxWidth > 0 && textBoxWidth > maxTextBoxWidth) {
                    textBoxWidth = maxTextBoxWidth;
                }

                // Position centered on the region, then clamp to stay within bounds (the zoom
                // buttons follow it on the right)
                float textBoxX = regionCenter - textBoxWidth * 0.5f;
                if (textBoxX < leftEdge) {
                    textBoxX = leftEdge;
                }
                if (textBoxX + textBoxWidth > rightEdge) {
                    textBoxX = rightEdge - textBoxWidth;
                }

                // If the input is not being actively edited, update with current region
                if (!regionActive[i]) {
                    if (emptyRegion) {
                        regionBufs[i][0] = '\0';
                    } else {
                        std::strncpy(regionBufs[i], display.c_str(), sizeof(regionBufs[i]) - 1);
                        regionBufs[i][sizeof(regionBufs[i]) - 1] = '\0';
                    }
                }

                // Position each box at the top of the window using window-local coords
                ImGui::SetCursorPos(ImVec2(textBoxX, std::max(0.0f, (cbSide - ImGui::GetFrameHeight()) * 0.5f)));
                ImGui::PushItemWidth(textBoxWidth);
                char label[32];
                std::snprintf(label, sizeof(label), "##region%zu", i);
                bool entered;
                if (emptyRegion) {
                    entered = ImGui::InputTextWithHint(label, "enter region here", regionBufs[i],
                                                        sizeof(regionBufs[i]),
                                                        ImGuiInputTextFlags_EnterReturnsTrue);
                } else {
                    entered = ImGui::InputText(label, regionBufs[i], sizeof(regionBufs[i]),
                                                ImGuiInputTextFlags_EnterReturnsTrue);
                }
                ImGui::PopItemWidth();

                regionActive[i] = ImGui::IsItemActive();

                if (zoomBtns) {
                    // The same zoom as the keyboard (and wheel), for this region
                    auto zoomButton = [&](float x, bool in) {
                        ImGui::SetCursorPos(ImVec2(x, 0));
                        char zl[32];
                        std::snprintf(zl, sizeof(zl), in ? "##zoomin%zu" : "##zoomout%zu", i);
                        const ImVec2 at = ImGui::GetCursorScreenPos();
                        const bool hit = ImGui::Button(zl, ImVec2(zoomW, cbSide));
                        const bool hov = ImGui::IsItemHovered();
                        const bool held = ImGui::IsItemActive();
                        drawZoomIcon(ImGui::GetWindowDrawList(), at, ImVec2(at.x + zoomW, at.y + cbSide),
                                     (hov || held) ? iconHoverCol : iconCol, iconStroke, in ? ZoomIcon::In : ZoomIcon::Out);
                        if (!held && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip(in ? "Zoom in" : "Zoom out");
                        if (!hit) return;
                        if (plot->remoteCommand) {  // the remote viewer: ask for the zoomed region
                            const Utils::Region& r = plot->regions[i];
                            const int len = r.end - r.start;
                            int st = r.start, en = r.end;
                            if (in) {
                                if (len <= 50) return;
                                const int sh = (int)((float)len * plot->opts.scroll_speed);
                                st += sh; en = std::max(st + 1, en - sh);
                            } else {
                                const int sh = (int)((float)len * plot->opts.scroll_speed) + 10;
                                st = std::max(0, st - sh); en += sh;
                            }
                            int prevSel = plot->regionSelection;
                            plot->regionSelection = (int)i;
                            execCommand(plot, r.chrom + ":" + std::to_string(st + 1) + "-" + std::to_string(en), redraw);
                            plot->regionSelection = prevSel;
                        } else {
                            plot->regionSelection = (int)i;
                            plot->keyPress(in ? plot->opts.zoom_in : plot->opts.zoom_out, 0, GLFW_PRESS, 0);
                        }
                        redraw = true;
                    };
                    Themes::UI::pushIconButtonStyle();
                    ImGui::PushStyleColor(ImGuiCol_ButtonActive, Themes::UI::palette().accentSoft);
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, cbSide * 0.3f);
                    zoomButton(textBoxX + textBoxWidth + zoomGap, false);
                    zoomButton(textBoxX + textBoxWidth + zoomGap + zoomW, true);
                    ImGui::PopStyleVar();
                    ImGui::PopStyleColor();
                    Themes::UI::popIconButtonStyle();
                }

                if (entered) {
                    std::string cmd(regionBufs[i]);
                    if (!cmd.empty()) {
                        if (emptyRegion) {
                            // No regions yet — use goto to navigate
                            cmd = std::string("goto ") + cmd;
                        }
                        int prevSel = plot->regionSelection;
                        plot->regionSelection = (int)i;
                        execCommand(plot, cmd, redraw);
                        plot->regionSelection = prevSel;
                        plot->processed = false;
                    }
                }
            }

            // Second pass: draw close and duplicate buttons, styled like the menu and view buttons
            Themes::UI::pushIconButtonStyle();
            for (size_t i = 0; i < nBoxes && i < 64; ++i) {
                if (i >= nRegions) {
                    continue;
                }
                const float rwI = plot->regionW((int)i) / ms;
                float regionLeft = plot->regionLeft((int)i) / ms;

                // Close button (rightmost)
                float cbX = regionLeft + rwI - cbSide - gap * 0.5f;
                ImGui::SetCursorPos(ImVec2(cbX, 0));
                char closeLabel[32];
                std::snprintf(closeLabel, sizeof(closeLabel), "##close%zu", i);
                ImVec2 cbCursor = ImGui::GetCursorScreenPos();
                if (ImGui::Button(closeLabel, ImVec2(cbSide, cbSide))) {
                    std::string cmd = "rm " + std::to_string(i);
                    if (plot->remoteCommand) plot->remoteCommand(cmd);
                    else execCommand(plot, cmd, redraw);
                    plot->processed = false;
                }
                bool cbHovered = ImGui::IsItemHovered();
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Close region");
                ImU32 xCol = cbHovered ? iconHoverCol : iconCol;
                drawCloseIcon(ImGui::GetWindowDrawList(), cbCursor,
                                ImVec2(cbCursor.x + cbSide, cbCursor.y + cbSide), xCol, iconStroke);

                // Duplicate region button (to the left of close, with small gap)
                float dupX = cbX - cbSide - btnGap;
                ImGui::SetCursorPos(ImVec2(dupX, 0));
                char dupLabel[32];
                std::snprintf(dupLabel, sizeof(dupLabel), "##dup%zu", i);
                ImVec2 dupCursor = ImGui::GetCursorScreenPos();
                if (ImGui::Button(dupLabel, ImVec2(cbSide, cbSide))) {
                    Utils::Region &rgn = plot->regions[i];
                    std::string cmd = "add " + rgn.chrom + ":" + std::to_string(rgn.start) + "-" + std::to_string(rgn.end);
                    execCommand(plot, cmd, redraw);
                    plot->processed = false;
                }
                bool dupHovered = ImGui::IsItemHovered();
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Duplicate region");
                ImU32 plusCol = dupHovered ? iconHoverCol : iconCol;
                drawPlusIcon(ImGui::GetWindowDrawList(), dupCursor,
                                ImVec2(dupCursor.x + cbSide, dupCursor.y + cbSide), plusCol, iconStroke);
            }
            Themes::UI::popIconButtonStyle();
        }  // end if (!inTiled)

        ImGui::PopStyleVar();   // FrameBorderSize
        ImGui::PopStyleColor(5);

        ImGui::End();
        ImGui::PopStyleVar();  // window padding
    }
}

} // namespace Menu
