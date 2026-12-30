#include <algorithm>
#include <chrono>
#include <string>
#include <unordered_map>
#include "menu.h"
#include "plot_manager.h"
#include "imgui.h"
#include "imgui_internal.h"

// Per-collection read scrollbars, shown on hover and whenever the reads are scrolled. Range estimates are deliberately
// approximate because read stacking depends on the current viewport and sorting.
namespace Menu {

void drawImGuiCursorLine(Manager::GwPlot* plot) {
    const auto& io=ImGui::GetIO();
    if (!plot->drawLine || plot->mode==Manager::SETTINGS || plot->regions.empty() ||
        plot->commandBoxOpen() || io.WantCaptureMouse || !ImGui::IsMousePosValid(&io.MousePos)) return;
    const float scale=std::max(1.f,plot->monitorScale);
    const float x=io.MousePos.x;
    const float bottom=(plot->fb_height-plot->sliderSpace)/scale;
    if (x<0 || x>=plot->drawingWidth()/scale || io.MousePos.y<plot->topMenuSpace/scale || io.MousePos.y>bottom) return;
    const SkColor c=plot->opts.theme.lcJoins.getColor();
    const ImU32 color=IM_COL32(SkColorGetR(c),SkColorGetG(c),SkColorGetB(c),SkColorGetA(c));
    auto* list=ImGui::GetBackgroundDrawList();
    const float width=std::max(1.f,plot->opts.theme.lcJoins.getStrokeWidth()/scale);
    float top=plot->refSpace;
    if (plot->mode==Manager::SINGLE && plot->opts.show_translation) {
        // Through the frame lanes, leaving out the amino-acid letters
        for (const auto& span:plot->translationGuideSpans())
            if (span.second>span.first) list->AddLine(ImVec2(x,span.first/scale),ImVec2(x,span.second/scale),color,width);
    }
    list->AddLine(ImVec2(x,top/scale),ImVec2(x,bottom),color,width);
}

void drawImGuiTrackSeparators(Manager::GwPlot* plot) {
    if (!plot->remoteCommand || plot->mode!=Manager::SINGLE || plot->regions.empty()) return;
    struct Drag { float y=0,start=0; bool moved=false,cancelled=false; int width=0,height=0; };
    static std::unordered_map<size_t,Drag> drags;
    const float scale=std::max(1.f,plot->monitorScale);
    auto& io=ImGui::GetIO();
    for (size_t i=0;i<plot->remoteTracks.size();++i) {
        if (plot->remoteTracks[i].height<=0) continue;  // hidden
        auto& drag=drags[i];
        const float top=plot->remoteTracks[i].top/scale;
        ImGui::SetNextWindowPos(ImVec2(0,top-4),ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(plot->drawingWidth()/scale,8),ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding,ImVec2(0,0));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize,ImVec2(1,1));
        char name[48];  // window name built without a heap string every frame
        std::snprintf(name,sizeof(name),"##track_separator_%zu",i);
        ImGui::Begin(name,nullptr,ImGuiWindowFlags_NoDecoration|ImGuiWindowFlags_NoBackground|ImGuiWindowFlags_NoMove|ImGuiWindowFlags_NoSavedSettings|ImGuiWindowFlags_NoNav|ImGuiWindowFlags_NoFocusOnAppearing);
        ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());
        ImGui::InvisibleButton("##drag",ImVec2(plot->drawingWidth()/scale,8));
        if (ImGui::IsItemActivated()) {
            drag.start=io.MousePos.y; drag.y=top; drag.moved=false; drag.cancelled=false;
            drag.width=plot->fb_width; drag.height=plot->fb_height;
        }
        const bool active=ImGui::IsItemActive();
        if (active) {
            drag.y=std::clamp(io.MousePos.y,plot->refSpace/scale,(plot->fb_height-plot->sliderSpace)/scale);
            drag.moved=drag.moved || std::abs(io.MousePos.y-drag.start)>1;
            if (ImGui::IsKeyPressed(ImGuiKey_Escape) || io.AppFocusLost || drag.width!=plot->fb_width || drag.height!=plot->fb_height) drag.cancelled=true;
        }
        if (ImGui::IsItemHovered() || active) ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeNS);
        if (active && !drag.cancelled) ImGui::GetBackgroundDrawList()->AddLine(ImVec2(0,drag.y),ImVec2(plot->drawingWidth()/scale,drag.y),IM_COL32(90,155,245,255),2);
        if (ImGui::IsItemDeactivated() && drag.moved && !drag.cancelled && !io.AppFocusLost)
            plot->remoteCommand("track-resize "+std::to_string(i)+" "+std::to_string(drag.y*scale));
        ImGui::End(); ImGui::PopStyleVar(2);
    }
}

// A thin rounded scroll bar in the theme's scrollbar colours, as the read and track scroll
// bars draw it: a faint trough and a thumb that widens a little while hovered or dragged
static void drawScrollBarShape(ImDrawList* dl, ImVec2 p0, float width, float height, float thumbY, float thumbH,
                               bool hovered, bool active) {
    const float rounding = width * 0.5f;
    // These bars sit over busy data, so unlike ImGui's own window scroll bars they need to stand
    // out: a trough in the window colour with a border line, and a thumb in the text colour
    // (lifted to full strength on hover, the accent while dragged)
    ImVec4 trough = ImGui::GetStyleColorVec4(ImGuiCol_WindowBg);
    trough.w = 0.85f;
    dl->AddRectFilled(p0, ImVec2(p0.x + width, p0.y + height), ImGui::GetColorU32(trough), rounding);
    dl->AddRect(p0, ImVec2(p0.x + width, p0.y + height), ImGui::GetColorU32(ImGuiCol_Border), rounding);
    ImVec4 text = ImGui::GetStyleColorVec4(ImGuiCol_Text);
    ImVec4 idle = text;
    idle.w *= 0.72f;
    const ImVec4 grab = active ? ImGui::GetStyleColorVec4(ImGuiCol_ScrollbarGrabActive) : hovered ? text : idle;
    const float inset = hovered || active ? 1.0f : 2.0f;
    dl->AddRectFilled(ImVec2(p0.x + inset, thumbY + inset), ImVec2(p0.x + width - inset, thumbY + thumbH - inset),
                      ImGui::GetColorU32(grab), rounding);
}

// Trims a bar's span (ImGui units) to the part of the page in view, when the page scrolls, so
// bars never sit over the reference rows or the slider. False when too little is left to use.
static bool trimToPageView(const Manager::GwPlot* plot, float& top, float& height) {
    if (!plot->pageScrollEnabled()) return true;
    const float ms = std::max(1.0f, plot->monitorScale);
    const float t = std::max(top, plot->pageViewTop() / ms);
    const float b = std::min(top + height, plot->pageViewBottom() / ms);
    if (b - t < 24.0f) return false;
    top = t;
    height = b - t;
    return true;
}

// The mark at the top right of a pane's reads, left of where the scroll bar goes, that marks the
// scroll bar and the row limit box while they are hidden (see drawHintMark). An empty rect when
// it is not drawn: with the hide_icons setting, or in a column too narrow for it
static ImRect paneHintRect(const Manager::GwPlot* plot, float left, float right, float top) {
    const float side = plot->fonts.overlayHeight * 2 / plot->monitorScale * iconRoom(plot);
    const ImVec2 size = hintMarkSize(side);
    if (plot->opts.hide_icons || right - left < size.x * 4) return ImRect(right - 20.0f, top, right - 20.0f, top);
    const ImVec2 at(IM_ROUND(right - 20.0f - size.x), IM_ROUND(top + 2.0f + (side - size.y) * 0.5f));
    return ImRect(at, ImVec2(at.x + size.x, at.y + size.y));
}

// The page scroll bar: at the right of the plot in the single view, between the reference rows
// and the slider, while the page is taller than the window. Drag the thumb, click above or below
// it to page, or use the wheel over it (or shift + wheel anywhere).
void drawImGuiPageScrollbar(Manager::GwPlot* plot) {
    if (plot->mode != Manager::Show::SINGLE || plot->pageScrollBarWidth() <= 0) return;
    struct Drag { float startMouse{0}, startScroll{0}; };
    static Drag drag;
    auto& io = ImGui::GetIO();
    const float ms = std::max(1.0f, plot->monitorScale);
    const float stripW = plot->pageScrollBarWidth() / ms;
    const float left = (float)plot->drawingWidth() / ms;
    const float top = plot->pageViewTop() / ms;
    const float height = std::max(1.0f, (plot->pageViewBottom() - plot->pageViewTop()) / ms);
    const float extra = std::max(0.0f, plot->pageExtra) / ms;  // ImGui units below the window
    ImGui::SetNextWindowPos(ImVec2(left, top), ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(stripW, height), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::Begin("##page_scroll", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
        ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoScrollWithMouse);
    ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());  // below every dialog
    const ImVec2 w0 = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("##bar", ImVec2(stripW, height));
    const bool scrolls = extra > 0.5f;
    const bool hovered = ImGui::IsItemHovered() && scrolls, active = ImGui::IsItemActive() && scrolls;
    const float barW = std::min(10.0f, stripW - 2.0f);
    const ImVec2 p0(w0.x + (stripW - barW) * 0.5f, w0.y);
    // Thumb: the share of the page in view, at least a finger's height
    const float thumbH = scrolls ? std::clamp(height * height / (height + extra), std::min(28.0f, height), height) : height;
    const float travel = std::max(height - thumbH, 1.0f);
    const float scroll = std::clamp(plot->pageScroll / ms, 0.0f, extra);
    const float thumbY = p0.y + (scrolls ? travel * (scroll / extra) : 0.0f);
    if (scrolls) {
        if (ImGui::IsItemActivated()) {
            const float my = io.MousePos.y;
            if (my < thumbY || my > thumbY + thumbH) {  // page towards the click
                const float page = 0.9f * (plot->pageViewBottom() - plot->pageViewTop());
                plot->scrollPage(my < thumbY ? -page : page);
            }
            drag.startMouse = my;
            drag.startScroll = plot->pageScroll;
        } else if (active && io.MouseDelta.y != 0.0f) {
            plot->setPageScroll(drag.startScroll + (io.MousePos.y - drag.startMouse) * (extra / travel) * ms);
        }
        if (ImGui::IsItemHovered() && io.MouseWheel != 0.0f) {
            plot->scrollPage(-io.MouseWheel * plot->fonts.overlayHeight * 3.0f);
        }
    }
    if (scrolls) drawScrollBarShape(ImGui::GetWindowDrawList(), p0, barW, height, thumbY, thumbH, hovered, active);
    ImGui::End();
    ImGui::PopStyleVar(2);
}

// The tab at the foot of the page: a short rounded bar centred under the lowest track (or pane,
// with no tracks), shown while the pointer is near the foot; until then a small arrow marks it,
// unless the hide_icons setting is on. Dragging either sizes that track and the page with it:
// down runs the page on below the window (the page scroll bar appears), up gives
// the height back.
void drawImGuiPageFootGrip(Manager::GwPlot* plot) {
    static bool dragging = false;
    if (!plot->pageFootGripShown() && !dragging) return;
    auto& io = ImGui::GetIO();
    const float ms = std::max(1.0f, plot->monitorScale);
    const float width = (float)plot->drawingWidth() / ms;
    const float foot = plot->pageFootY() / ms;
    const ImVec2 hit(std::min(96.0f, width), 14.0f);  // what can be grabbed: wider than the bar
    const ImVec2 bar(std::min(56.0f, width), 6.0f);
    const ImVec2 at(std::floor((width - hit.x) * 0.5f), foot - hit.y);
    const bool nearby = io.MousePos.x >= 0 && io.MousePos.x <= width &&
                        io.MousePos.y >= foot - 32.0f && io.MousePos.y <= foot + 4.0f;
    static double lastNear = -1;
    const bool mark = !dragging && (pointerOverOtherWindow() || !nearOrLingering(plot, nearby, lastNear));
    if (mark && plot->opts.hide_icons) return;
    ImGui::SetNextWindowPos(at, ImGuiCond_Always);
    ImGui::SetNextWindowSize(hit, ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::Begin("##page_foot_tab", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
        ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoScrollWithMouse);
    ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());  // below every dialog
    const ImVec2 p0 = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("##tab", hit);
    const bool hovered = ImGui::IsItemHovered(), active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) plot->beginPageFootDrag(io.MousePos.y * ms);
    else if (active) plot->dragPageFoot(io.MousePos.y * ms);  // also while the page scrolls on under a still pointer
    dragging = active;
    if (hovered || active) ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeNS);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    if (mark) {
        const float height = hintMarkSize(plot->fonts.overlayHeight * 2 / plot->monitorScale * iconRoom(plot)).y;
        drawHintArrow(dl, plot->opts.theme, ImVec2(p0.x + hit.x * 0.5f, p0.y + hit.y * 0.5f), height, ImGuiDir_Down);
        ImGui::End();
        ImGui::PopStyleVar(2);
        return;
    }
    // A rounded bar in the scroll bar colours, with a border so it reads over the data
    const ImVec2 b0(p0.x + std::floor((hit.x - bar.x) * 0.5f), p0.y + hit.y - bar.y - 3.0f);
    const ImVec2 b1(b0.x + bar.x, b0.y + bar.y);
    const ImU32 fill = ImGui::GetColorU32(active ? ImGuiCol_ScrollbarGrabActive
                                          : hovered ? ImGuiCol_ScrollbarGrabHovered : ImGuiCol_ScrollbarGrab);
    dl->AddRectFilled(b0, b1, fill, bar.y * 0.5f);
    ImVec4 edge = ImGui::GetStyleColorVec4(ImGuiCol_Text);  // the grab colour is the border's, so a lighter rim
    edge.w *= 0.45f;
    dl->AddRect(b0, b1, ImGui::GetColorU32(edge), bar.y * 0.5f);
    ImGui::End();
    ImGui::PopStyleVar(2);
}

void drawImGuiAlignmentScrollbars(Manager::GwPlot* plot) {
    if (plot->mode != Manager::Show::SINGLE || !plot->opts.alignments ||
            plot->opts.tlen_yscale || plot->trackY <= 0) return;
    // layoutMs is the cost of the last re-stack; it decides whether the view
    // follows the drag or only updates on release (deep pileups).
    struct DragState { int value{0}; int maximum{0}; int rows{1}; bool active{false}; bool edited{false};
                       double lastNear{-1};
                       float startMouse{0}; int startValue{0}; double layoutMs{-1}; size_t layoutReads{0}; };
    static std::unordered_map<size_t, DragState> drags;
    auto& io = ImGui::GetIO();
    float ms = plot->monitorScale;
    const bool remote = static_cast<bool>(plot->remoteCommand);
    const size_t count = remote ? plot->remoteScrollbars.size() : plot->collections.size();
    for (size_t i = 0; i < count; ++i) {
        auto* cl = remote ? nullptr : &plot->collections[i];
        const auto* meta = remote ? &plot->remoteScrollbars[i] : nullptr;
        auto& drag = drags[i];
        float right = (remote ? meta->xOffset + meta->regionPixels : cl->xOffset + cl->regionPixels) / ms;
        float top = (remote ? meta->yOffset : cl->yOffset) / ms;
        float height = std::max(1.0f, ((remote ? plot->trackY : cl->readH) - plot->gap) / ms);  // this pane's reads
        if (!trimToPageView(plot, top, height)) continue;
        bool nearby = io.MousePos.x >= right - 28.0f && io.MousePos.x <= right + 6.0f &&
                      io.MousePos.y >= top && io.MousePos.y <= top + height;
        const float left = (remote ? meta->xOffset : cl->xOffset) / ms;
        nearby = nearby || paneHintRect(plot, left, right, top).Contains(io.MousePos);
        // Shown while the pointer is near and a little after, and always once the reads are scrolled, so a pane that
        // is not at the top says so (as track scroll bars stay while there are rows to scroll)
        const int offset = remote ? meta->value : cl->vScroll;
        const bool shown = nearOrLingering(plot, nearby || drag.active, drag.lastNear) && !pointerOverOtherWindow();
        if (!shown && !drag.active && offset == 0) continue;
        if (!drag.active) {
            // covArr stores depth deltas. Use the peak already calculated by
            // the coverage renderer instead of scanning large regions on hover.
            int peak = remote ? 0 : (cl->covArr.empty() ? 0 : cl->maxCoverage);
            // Coverage gives a useful initial estimate; allow the user to scroll
            // further as hidden stacks are reached, even without coverage data.
            int rows = std::max(remote ? plot->opts.ylim : cl->rowLimit(plot->opts.ylim), 1);
            int estimate = peak > 0 ? peak * 2 : (remote ? 0 : (int)cl->readQueue.size());
            drag.maximum = remote ? meta->maximum : std::max(rows, std::max(estimate - rows, cl->vScroll + rows));
            drag.value = (remote ? meta->value : cl->vScroll);
            drag.rows = rows;
        }
        ImGui::SetNextWindowPos(ImVec2(right - 16.0f, top), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(16.0f, height), ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
        char id[48];  // window name built without a heap string every frame
        std::snprintf(id, sizeof(id), "##alignment_scroll_%d", (int)i);
        ImGui::Begin(id, nullptr, ImGuiWindowFlags_NoDecoration |
            ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
            ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
            ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoBackground);
        // These controls belong to the plot background, below every dialog even
        // after a slider drag has focused their window.
        ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());
        // Same look as the track scroll bars: the thumb is the share of rows in view, at the top
        // for offset 0. The window is 16 wide for an easy grab; the bar sits at its right.
        const ImVec2 w0 = ImGui::GetCursorScreenPos();
        ImGui::InvisibleButton("##offset", ImVec2(16.0f, height));
        const bool hovered = ImGui::IsItemHovered();
        const float barW = 10.0f;
        const ImVec2 p0(w0.x + 16.0f - barW, w0.y);
        const int maximum = std::max(drag.maximum, 1);
        const float thumbH = std::clamp(height * (float)drag.rows / (float)(drag.rows + maximum), std::min(28.0f, height), height);
        const float travel = std::max(height - thumbH, 1.0f);
        const int before = drag.value;
        float thumbY = p0.y + travel * ((float)std::clamp(drag.value, 0, maximum) / (float)maximum);
        if (ImGui::IsItemActivated()) {
            const float my = io.MousePos.y;
            if (my < thumbY || my > thumbY + thumbH)  // page towards the click
                drag.value = std::clamp(drag.value + (my < thumbY ? -drag.rows : drag.rows), 0, drag.maximum);
            drag.startMouse = my;
            drag.startValue = drag.value;
            drag.edited = false;
        } else if (ImGui::IsItemActive() && io.MouseDelta.y != 0.0f) {
            drag.value = std::clamp(drag.startValue + (int)std::lround((io.MousePos.y - drag.startMouse) * (float)maximum / travel),
                                    0, drag.maximum);
        }
        const bool changed = drag.value != before;
        drag.edited = drag.edited || changed;
        drag.active = ImGui::IsItemActive();
        const bool released = ImGui::IsItemDeactivated() && drag.edited;
        thumbY = p0.y + travel * ((float)std::clamp(drag.value, 0, maximum) / (float)maximum);
        drawScrollBarShape(ImGui::GetWindowDrawList(), p0, barW, height, thumbY, thumbH, hovered, drag.active);
        // Follow the drag only while re-stacking is cheap, so shallow regions
        // stay smooth and very deep ones cannot queue up slow updates.
        bool smallView = false;
        if (!remote && cl->region && cl->region->end - cl->region->start < plot->opts.low_memory) {
            const size_t reads = cl->readQueue.size();
            // A timing only describes a view of similar depth
            const bool timed = drag.layoutMs >= 0 && reads <= drag.layoutReads * 2 && drag.layoutReads <= reads * 2;
            smallView = timed ? drag.layoutMs < 12.0 : reads <= 50000;
        }
        if ((changed && smallView) || released) {
            const auto t0 = std::chrono::steady_clock::now();
            plot->setCollectionVScroll(i, drag.value);
            if (!remote) {
                drag.layoutMs = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - t0).count();
                drag.layoutReads = cl->readQueue.size();
            }
        }
        if (hovered || drag.active)
            ImGui::SetTooltip("Offset: %d", drag.value);
        ImGui::End();
        ImGui::PopStyleVar(2);
    }
}

// Scroll bars for annotation tracks whose rows scroll (Fit / Scroll in the Tracks window) and
// have more rows than fit. Always shown while they overflow: a thin bar at the right of the
// track, drawn in the theme's scrollbar colours. Drag the thumb, click above or below it to
// page, or use the wheel over the track.
void drawImGuiTrackScrollbars(Manager::GwPlot* plot) {
    if (plot->mode != Manager::Show::SINGLE || plot->remoteCommand || plot->regions.empty()) return;
    struct Drag { float startMouse{0}, startScroll{0}; };
    static std::unordered_map<size_t, Drag> drags;
    const float ms = std::max(1.0f, plot->monitorScale);
    auto& io = ImGui::GetIO();
    const int last = (int)plot->regions.size() - 1;
    const float right = (plot->regionLeft(last) + plot->regionW(last) - plot->gap) / ms;
    for (int i = 0; i < (int)plot->tracks.size(); ++i) {
        const float range = plot->trackScrollRange(i);
        if (range <= 0) continue;
        const auto& t = plot->tracks[i];
        float top = plot->trackTopOf(i) / ms;
        float height = std::max(1.0f, float(t.px_height - t.genotypePx) / ms);
        if (!trimToPageView(plot, top, height)) continue;
        const float content = t.contentPx / ms;
        const float width = 10.0f;
        ImGui::SetNextWindowPos(ImVec2(right - width, top), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(width, height), ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
        char id[48];
        std::snprintf(id, sizeof(id), "##track_scroll_%d", i);
        ImGui::Begin(id, nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
            ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav |
            ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoScrollWithMouse);
        ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());  // below every dialog
        const ImVec2 p0 = ImGui::GetCursorScreenPos();
        ImGui::InvisibleButton("##bar", ImVec2(width, height));
        const bool hovered = ImGui::IsItemHovered(), active = ImGui::IsItemActive();
        // Thumb: the visible share of the rows, at least a finger's height
        const float scroll = std::min(t.scrollPx, range * ms) / ms;
        const float thumbH = std::clamp(height * height / std::max(content, height), std::min(28.0f, height), height);
        const float travel = std::max(height - thumbH, 1.0f);
        const float thumbY = p0.y + travel * (scroll / (range / ms));
        auto& drag = drags[(size_t)i];
        if (ImGui::IsItemActivated()) {
            const float my = io.MousePos.y;
            if (my < thumbY || my > thumbY + thumbH) {  // page towards the click
                plot->scrollTrackRows(i, (my < thumbY ? -1.f : 1.f) * float(t.px_height - t.genotypePx) * 0.9f);
            }
            drag.startMouse = my;
            drag.startScroll = plot->tracks[i].scrollPx;
        } else if (active && io.MouseDelta.y != 0.0f) {
            const float wanted = drag.startScroll + (io.MousePos.y - drag.startMouse) * (range / travel);
            plot->scrollTrackRows(i, wanted - plot->tracks[i].scrollPx);
        }
        if (hovered && io.MouseWheel != 0.0f) plot->scrollTrackRows(i, -io.MouseWheel * plot->fonts.overlayHeight * 2.0f);
        drawScrollBarShape(ImGui::GetWindowDrawList(), p0, width, height, thumbY, thumbH, hovered, active);
        ImGui::End();
        ImGui::PopStyleVar(2);
    }
}

// Small ylim box at the top of the read scrollbar. It only appears when the pointer is near the
// scrollbar, the mark that stands for it, or the box itself.
void drawImGuiYlimBox(Manager::GwPlot* plot) {
    if (plot->mode != Manager::Show::SINGLE || !plot->opts.alignments || plot->trackY <= 0) return;
    static int shownFor = -1;       // collection whose box is visible
    static double lastNear = -1.0;  // keep the box briefly after the pointer leaves
    static double openedAt = 0;
    static bool editing = false;
    auto& io = ImGui::GetIO();
    const float ms = plot->monitorScale;
    const bool remote = static_cast<bool>(plot->remoteCommand);
    const size_t count = remote ? plot->remoteScrollbars.size() : plot->collections.size();
    // Same pill as the Skia track labels: label height, rounded, theme label colours
    const float boxH = plot->fonts.overlayHeight * 2 / ms;
    const float valueW = ImGui::CalcTextSize("00000").x + 8.0f;
    const float boxW = boxH * 2 + valueW;
    auto boxPos = [&](size_t i, float& right, float& top, float& height, ImRect& hint) {
        const auto* cl = remote ? nullptr : &plot->collections[i];
        const auto* meta = remote ? &plot->remoteScrollbars[i] : nullptr;
        right = (remote ? meta->xOffset + meta->regionPixels : cl->xOffset + cl->regionPixels) / ms;
        top = (remote ? meta->yOffset : cl->yOffset) / ms;
        height = std::max(1.0f, ((remote ? plot->trackY : cl->readH) - plot->gap) / ms);  // this pane's reads
        if (!trimToPageView(plot, top, height)) { top = -1e6f; height = 0; }  // scrolled out of view
        hint = paneHintRect(plot, (remote ? meta->xOffset : cl->xOffset) / ms, right, top);
        return ImVec2(right - 20.0f - boxW, top + 2.0f);  // over the mark, which it replaces
    };
    ImRect hint;
    int nearIdx = -1;
    const bool blocked = pointerOverOtherWindow();
    if (blocked) editing = false;
    for (size_t i = 0; i < count && nearIdx < 0 && !blocked; ++i) {
        float right, top, height;
        ImVec2 p0 = boxPos(i, right, top, height, hint);
        bool nearBar = io.MousePos.x >= right - 28.0f && io.MousePos.x <= right + 6.0f &&
                       io.MousePos.y >= top && io.MousePos.y <= top + height;
        bool nearBox = io.MousePos.x >= p0.x - 6.0f && io.MousePos.x <= right + 6.0f &&
                       io.MousePos.y >= p0.y - 6.0f && io.MousePos.y <= p0.y + boxH + 6.0f;
        if (nearBar || nearBox) nearIdx = (int)i;
    }
    const double now = ImGui::GetTime();
    if (nearIdx >= 0) {
        if (shownFor != nearIdx) openedAt = now;
        shownFor = nearIdx;
        lastNear = now;
    }
    if (shownFor >= (int)count || blocked || (!nearOrLingering(plot, nearIdx >= 0, lastNear) && !editing)) shownFor = -1;
    for (size_t i = 0; i < count; ++i) {
        float r, t, h;
        boxPos(i, r, t, h, hint);
        if (h <= 0 || hint.GetWidth() <= 0 || shownFor == (int)i) continue;
        char id[48];
        std::snprintf(id, sizeof(id), "##ylim_box_more_%d", (int)i);
        drawHintMark(plot, id, hint, true);
    }
    if (shownFor < 0) { editing = false; return; }
    float right, top, height;
    ImVec2 pos = boxPos(shownFor, right, top, height, hint);

    auto toImCol = [](SkColor c, float alpha = 1.f) {
        return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), (int)(255 * alpha));
    };
    const ImU32 bgCol = toImCol(plot->opts.theme.bgPaint.getColor());
    const ImU32 textCol = toImCol(plot->opts.theme.tcDel.getColor());
    const ImU32 hoverCol = toImCol(plot->opts.theme.tcDel.getColor(), 0.12f);
    const float rr = 2.5f;

    pos = ImVec2(IM_ROUND(pos.x), IM_ROUND(pos.y));
    ImGui::SetNextWindowPos(pos, ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(boxW, boxH), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(2, std::max(0.f, (boxH - ImGui::GetFontSize()) * 0.5f)));
    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.f);
    ImGui::Begin("##ylim_box", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove |
                 ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing |
                 ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoBackground);
    ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());  // stays below dialogs and popups
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 p0 = ImGui::GetWindowPos(), p1(p0.x + boxW, p0.y + boxH);
    dl->AddRectFilled(p0, p1, bgCol, rr);

    const bool tlen = plot->opts.tlen_yscale;
    int value = tlen ? plot->opts.max_tlen : plot->opts.ylim;
    const int step = std::max(2, (int)(value * 0.1));
    int newValue = value;
    auto stepButton = [&](const char* id, bool plus) {
        ImVec2 c = ImGui::GetCursorScreenPos();
        bool clicked = ImGui::InvisibleButton(id, ImVec2(boxH, boxH));
        if (ImGui::IsItemHovered()) dl->AddRectFilled(c, ImVec2(c.x + boxH, c.y + boxH), hoverCol, rr);
        const float m = boxH * 0.5f, arm = boxH * 0.2f;
        strokeGlyphLine(dl, ImVec2(c.x + m - arm, c.y + m), ImVec2(c.x + m + arm, c.y + m), textCol, 1.5f);
        if (plus) strokeGlyphLine(dl, ImVec2(c.x + m, c.y + m - arm), ImVec2(c.x + m, c.y + m + arm), textCol, 1.5f);
        return clicked;
    };
    if (stepButton("##ylim_minus", false)) newValue = value - step;
    ImGui::SameLine();
    ImGui::PushStyleColor(ImGuiCol_FrameBg, IM_COL32(0, 0, 0, 0));
    ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, hoverCol);
    ImGui::PushStyleColor(ImGuiCol_FrameBgActive, hoverCol);
    ImGui::PushStyleColor(ImGuiCol_Text, textCol);
    ImGui::SetNextItemWidth(valueW);
    int typed = value;
    if (ImGui::InputInt("##ylim", &typed, 0, 0, ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_AutoSelectAll))
        newValue = typed;
    editing = ImGui::IsItemActive();
    ImGui::PopStyleColor(4);
    ImGui::SameLine();
    if (stepButton("##ylim_plus", true) && !tapOpenedButtons(hint, openedAt)) newValue = value + step;
    editing = editing || ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows);
    if (ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows) && !ImGui::IsAnyItemActive())
        ImGui::SetTooltip(tlen ? "Max template length (y axis)" : "Max read rows (ylim)");
    if (newValue != value && newValue > 0) {
        if (remote) plot->remoteCommand("ylim " + std::to_string(newValue));
        else plot->setYlimValue(newValue);
        lastNear = now;
    }
    ImGui::End();
    ImGui::PopStyleVar(6);
}

} // namespace Menu
