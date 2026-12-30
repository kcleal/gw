// imgui_track_manager.cpp
// The Tracks window. "Visible tracks" lists the open alignment
// files, tracks and variant files with per-item height, order and removal (every action runs
// an existing command); below it, "Add tracks": the genome, a filter, and the UCSC-style
// browse panels for that genome (imgui_track_browser.cpp).

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <vector>

#include "menu.h"
#include "plot_manager.h"
#include "plot_commands.h"
#include "imgui.h"
#include "ui_style.h"

namespace Menu {

// imgui_track_browser.cpp
static void drawTrackBrowserGenome(Manager::GwPlot* plot, bool& redraw);
static void drawTrackBrowserGroups(Manager::GwPlot* plot, std::string& pending, bool& redraw);

static std::string trackManagerLabel(const HGW::GwTrack& trk) {
    if (trk.kind == HGW::FType::ROI) return "Regions of interest";
    if (!trk.name.empty()) return trk.name;
    return std::filesystem::path(trk.path).filename().string();
}

// Square icon-sized button that keeps rows aligned
static bool trackManagerButton(const char* label, const char* tooltip) {
    bool clicked = ImGui::SmallButton(label);
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", tooltip);
    return clicked;
}

// Eye that shows or hides a file or track; crossed out while hidden
static bool trackManagerEye(bool hidden) {
    const float side = ImGui::GetFrameHeight();
    bool clicked = ImGui::InvisibleButton("##eye", ImVec2(side, side));
    const bool hovered = ImGui::IsItemHovered();
    const ImVec2 p = ImGui::GetItemRectMin();
    if (hovered) ImGui::GetWindowDrawList()->AddRectFilled(p, ImGui::GetItemRectMax(),
                                                           ImGui::GetColorU32(ImGuiCol_ButtonHovered), ImGui::GetStyle().FrameRounding);
    strokeEyeGlyph(ImGui::GetWindowDrawList(), ImVec2(p.x + side * 0.5f, p.y + side * 0.5f), side * 0.32f,
                   ImGui::GetColorU32(hidden ? ImGuiCol_TextDisabled : ImGuiCol_Text), 1.5f, hidden);
    if (hovered) ImGui::SetTooltip(hidden ? "Show" : "Hide");
    return clicked;
}

// Popup listing the fields a track can show as feature labels. Ticking a field appends it,
// so the label follows the order the fields were chosen in.
static void trackLabelFieldsPopup(Manager::GwPlot* plot, int trackIdx, std::string& pending) {
    ImGui::SetNextWindowSizeConstraints(ImVec2(0, 0), ImVec2(ImGui::GetFontSize() * 26.f, ImGui::GetFontSize() * 24.f));
    if (!ImGui::BeginPopup("##label_fields")) return;
    HGW::GwTrack& trk = plot->tracks[trackIdx];
    const bool gff = trk.kind == HGW::FType::GFF3_NOI || trk.kind == HGW::FType::GFF3_IDX
                  || trk.kind == HGW::FType::GTF_NOI || trk.kind == HGW::FType::GTF_IDX;
    if (gff) {  // GFF3/GTF declare no fields: offer the attributes of the features in view
        for (auto& rgn : plot->regions) {
            if (trackIdx < (int)rgn.featuresInView.size())
                for (auto& f : rgn.featuresInView[trackIdx]) trk.noteAttributeKeys(f);
        }
    }
    trk.resolveLabelFields();
    std::vector<std::string> chosen;
    for (auto& f : trk.labelFieldList)
        chosen.push_back(f.source == 1 ? "INFO:" + f.key : (f.source == 2 ? "FORMAT:" + f.key : f.key));
    auto apply = [&]() {
        std::string spec;
        for (auto& c : chosen) spec += (spec.empty() ? "" : ",") + c;
        pending = "track-labels " + std::to_string(trackIdx) + " " + (spec.empty() ? "auto" : spec);
    };

    ImGui::TextDisabled("Label shows");
    ImGui::SameLine();
    if (chosen.empty()) {
        ImGui::TextUnformatted("default");
    } else {
        std::string order;
        for (auto& c : chosen) order += (order.empty() ? "" : ", ") + c.substr(c.find(':') == std::string::npos ? 0 : c.find(':') + 1);
        ImGui::TextWrapped("%s", order.c_str());
        if (ImGui::SmallButton("Default")) {
            chosen.clear();
            apply();
        }
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Clear the chosen fields");
    }
    ImGui::Separator();

    auto fields = trk.availableLabelFields();
    for (auto& c : chosen) {  // keep fields typed by hand, or not seen in this view, in the list
        if (std::none_of(fields.begin(), fields.end(), [&](const auto& f) { return f.first == c; }))
            fields.emplace_back(c, "");
    }
    const char* group = "";
    ImGui::BeginChild("##fields", ImVec2(ImGui::GetFontSize() * 16.f,
                      std::min((float)(fields.size() + (gff ? 0.3f : 2.5f)) * ImGui::GetFrameHeightWithSpacing(), ImGui::GetFontSize() * 15.f)));
    if (fields.empty()) ImGui::TextDisabled("No fields found in view");
    for (auto& f : fields) {
        const size_t colon = f.first.find(':');
        const char* g = colon == std::string::npos ? "" : (f.first[0] == 'I' ? "INFO" : "FORMAT");
        if (std::strcmp(g, group) != 0) {
            group = g;
            ImGui::SeparatorText(g[0] == 'F' ? "FORMAT (first sample)" : g);
        }
        auto it = std::find(chosen.begin(), chosen.end(), f.first);
        bool on = it != chosen.end();
        const std::string shown = colon == std::string::npos ? f.first : f.first.substr(colon + 1);
        ImGui::PushID(f.first.c_str());
        if (ImGui::Checkbox(shown.c_str(), &on)) {
            if (on) chosen.push_back(f.first);
            else chosen.erase(it);
            apply();
        }
        ImGui::PopID();
        if (!f.second.empty() && ImGui::IsItemHovered()) ImGui::SetTooltip("%s", f.second.c_str());
    }
    ImGui::EndChild();

    if (gff) {  // any attribute name can be typed, e.g. one not present in this view
        static char custom[64] = "";
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 11.f);
        bool enter = ImGui::InputTextWithHint("##custom", "attribute name", custom, sizeof(custom), ImGuiInputTextFlags_EnterReturnsTrue);
        ImGui::SameLine();
        if ((ImGui::SmallButton("Add") || enter) && custom[0]) {
            if (std::find(chosen.begin(), chosen.end(), custom) == chosen.end()) chosen.emplace_back(custom);
            custom[0] = '\0';
            apply();
        }
    }
    ImGui::EndPopup();
}

// The choices for the scale of a signal track, in a popup opened from the track's row or its number
// on the plot. Typing a top and Enter fixes the scale; an empty top follows the values again
static void trackScalePopup(Manager::GwPlot* plot, int trackIdx, int regionIdx, std::string& pending) {
    if (!ImGui::BeginPopup("##track_scale")) return;
    using Scale = HGW::GwTrack::Scale;
    HGW::GwTrack& trk = plot->tracks[trackIdx];
    static char low[24], high[24];
    static bool bad = false;
    const std::string target = "track-scale " + std::to_string(trackIdx) + " ";
    const bool opened = ImGui::IsWindowAppearing();
    if (opened) {
        std::pair<float, float> shown{trk.scaleMin, trk.scaleMax};
        if (trk.scale != Scale::Fixed) shown = regionIdx < (int)trk.scaleShown.size() ? trk.scaleShown[regionIdx] : std::pair<float, float>{0, 1};
        if (shown.second <= shown.first) shown = {0.0f, 1.0f};
        std::snprintf(low, sizeof(low), "%s", Drawing::signalScaleText(trk, shown.first).c_str());
        std::snprintf(high, sizeof(high), "%s", Drawing::signalScaleText(trk, shown.second).c_str());
        bad = false;
    }
    Themes::UI::sectionHeading("Scale", false);
    auto choice = [&](const char* name, Scale scale, const char* command) {
        if (ImGui::RadioButton(name, trk.scale == scale) && trk.scale != scale) pending = target + command;
    };
    choice("Automatic", Scale::Auto, "auto");
    choice("Same in every region", Scale::Regions, "regions");
    choice("Shared between tracks", Scale::Shared, "shared");
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("One scale for all the tracks with this choice");
    auto fix = [&]() {
        std::string lo = low, hi = high;
        Utils::trim(lo);
        Utils::trim(hi);
        if (hi.empty()) { pending = target + "auto"; ImGui::CloseCurrentPopup(); return true; }
        if (lo.empty()) lo = "0";
        HGW::GwTrack trial;
        bad = !trial.setScale(lo + " " + hi) || trial.scale != Scale::Fixed;
        if (!bad) pending = target + lo + " " + hi;
        return !bad;
    };
    if (ImGui::RadioButton("Fixed, from", trk.scale == Scale::Fixed) && trk.scale != Scale::Fixed) fix();
    const float w = ImGui::GetFontSize() * 4.5f;
    ImGui::SameLine();
    ImGui::SetNextItemWidth(w);
    bool enter = ImGui::InputText("##low", low, sizeof(low), ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_CharsScientific);
    bool left = ImGui::IsItemDeactivatedAfterEdit();
    ImGui::SameLine();
    ImGui::TextUnformatted("to");
    ImGui::SameLine();
    ImGui::SetNextItemWidth(w);
    if (opened) ImGui::SetKeyboardFocusHere();
    enter |= ImGui::InputTextWithHint("##high", "auto", high, sizeof(high), ImGuiInputTextFlags_EnterReturnsTrue |
                                      ImGuiInputTextFlags_CharsScientific | ImGuiInputTextFlags_AutoSelectAll);
    left |= ImGui::IsItemDeactivatedAfterEdit();
    if (enter) {
        if (fix()) ImGui::CloseCurrentPopup();
    } else if (left && trk.scale == Scale::Fixed) {
        fix();  // tapping away from a number keeps what was typed
    }
    if (bad) ImGui::TextDisabled("The second number must be the higher one");
    const auto signals = std::count_if(plot->tracks.begin(), plot->tracks.end(), [](const HGW::GwTrack& t) { return t.isSignal(); });
    if (signals > 1 && ImGui::Button("Use for every signal track")) {
        pending = "track-scale all " + trk.scaleText();
        ImGui::CloseCurrentPopup();
    }
    ImGui::EndPopup();
}

void drawImGuiTrackManager(Manager::GwPlot* plot, bool* p_open, bool& redraw) {
    if (!p_open || !*p_open) return;

    ImGuiIO& io = ImGui::GetIO();
    float ms = plot->remoteCommand ? 1.0f : std::max(plot->monitorScale, 1.0f);
    ImGui::SetNextWindowSize(ImVec2(std::min(540.f * ms, io.DisplaySize.x * 0.9f),
                                    std::min(640.f * ms, io.DisplaySize.y * 0.85f)),
                             ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f),
                            ImGuiCond_FirstUseEver, ImVec2(0.5f, 0.5f));

    bool visible = Themes::UI::begin("Tracks", p_open, ImGuiWindowFlags_NoCollapse);
    if (closeOnEscape(p_open)) redraw = true;
    if (!visible) {
        ImGui::End();
        return;
    }

    std::string pending;  // run after the widgets so indexes stay valid this frame
    static std::string confirmName;  // file or track awaiting close confirmation
    static int confirmIdx = -1;
    static bool confirmBam = false, confirmVar = false;
    const float drawingArea = (float)plot->fb_height - plot->refSpace - plot->sliderSpace;
    auto fractionOf = [&](const HGW::GwTrack& trk) -> float {
        if (trk.height_fraction > 0.0) return (float)trk.height_fraction;
        if (drawingArea > 0 && trk.px_height > 0) return (float)(trk.px_height / drawingArea);
        return plot->tracks.empty() ? 0.f : (float)(plot->opts.tab_track_height / (double)plot->tracks.size());
    };
    // Slider values are held while dragging and applied once on release
    static std::unordered_map<int, float> dragValues;
    auto heightSlider = [&](int key, float current, float lo, float hi, const std::string& target) {
        auto it = dragValues.find(key);
        float v = it != dragValues.end() ? it->second : current;
        ImGui::SetNextItemWidth(ImGui::GetFrameHeight() * 4.f);
        ImGui::SliderFloat("##h", &v, lo, hi, "%.2f");
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Fraction of the window height");
        if (ImGui::IsItemActive()) {
            dragValues[key] = v;
        } else if (it != dragValues.end()) {
            pending = "track-height " + target + " " + std::to_string(v);
            dragValues.erase(key);
        }
    };

    ImGui::BeginChild("##tracks_body", ImVec2(0, 0), ImGuiChildFlags_None);
    const bool visibleOpen = Themes::UI::collapsingHeader("Visible tracks###visible", ImGuiTreeNodeFlags_DefaultOpen);

    // Alignments ---------------------------------------------------------------
    if (visibleOpen && !plot->bam_paths.empty()) {
        Themes::UI::sectionHeading("Alignments");
        ImGui::PushID("alignments");  // rows in each section share index-based IDs
        for (int i = 0; i < (int)plot->bam_paths.size(); ++i) {
            ImGui::PushID(i);
            std::filesystem::path path(plot->bam_paths[i]);
            ImGui::AlignTextToFramePadding();
            ImGui::TextUnformatted(path.filename().string().c_str());
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", plot->bam_paths[i].c_str());
            ImGui::SameLine();
            bool hasIntrons = std::any_of(plot->tracks.begin(), plot->tracks.end(), [&](const HGW::GwTrack& t) {
                return t.kind == HGW::FType::INTRON && t.bamIndex == i;
            });
            if (ImGui::Checkbox("Introns", &hasIntrons)) {
                pending = "introns " + std::to_string(i);
            }
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Show splice junctions as a track");
            ImGui::SameLine();
            if (!plot->remoteCommand && i < (int)plot->headers.size() &&
                    trackManagerButton("Header", "Show the file header in the Output window")) {
                const char* text = sam_hdr_str(plot->headers[i]);
                if (text) appendCommandOutput(plot, std::string("\n") + text);
            }
            ImGui::SameLine();
            ImGui::BeginDisabled(i == 0);
            if (ImGui::ArrowButton("##up", ImGuiDir_Up)) pending = "move-bam " + std::to_string(i) + " " + std::to_string(i - 1);
            ImGui::EndDisabled();
            ImGui::SameLine();
            ImGui::BeginDisabled(i == (int)plot->bam_paths.size() - 1);
            if (ImGui::ArrowButton("##down", ImGuiDir_Down)) pending = "move-bam " + std::to_string(i) + " " + std::to_string(i + 1);
            ImGui::EndDisabled();
            ImGui::SameLine();
            if (trackManagerButton("x", "Close file")) {
                confirmName = plot->bamLabel(i);
                confirmIdx = i;
                confirmBam = true; confirmVar = false;
            }
            if (!plot->remoteCommand) {
                ImGui::SameLine();
                const bool hidden = plot->bamHidden(i);
                if (trackManagerEye(hidden)) pending = (hidden ? "unhide bam" : "hide bam") + std::to_string(i);
            }
            ImGui::PopID();
        }
        if (!plot->bam_paths.empty() && !plot->tracks.empty()) {
            float used = 0.f;
            for (auto& t : plot->tracks) used += fractionOf(t);
            ImGui::PushID("align_height");
            ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("Alignment panel height");
            ImGui::SameLine();
            heightSlider(-1, std::clamp(1.f - used, 0.1f, 0.9f), 0.1f, 0.9f, "alignments");
            ImGui::PopID();
        }
        ImGui::PopID();
    }

    // Tracks -------------------------------------------------------------------
    if (visibleOpen) {
        Themes::UI::sectionHeading("Tracks");
        ImGui::PushID("tracks");  // rows in each section share index-based IDs
        if (plot->remoteCommand) {
            for (int i = 0; i < (int)plot->remoteTracks.size(); ++i) {
                ImGui::PushID(i);
                ImGui::AlignTextToFramePadding();
                ImGui::TextUnformatted(plot->remoteTracks[i].name.c_str());
                ImGui::SameLine();
                if (trackManagerButton("x", "Close track")) {
                    confirmName = plot->remoteTracks[i].name;
                    confirmIdx = i;
                    confirmBam = false; confirmVar = false;
                }
                ImGui::SameLine();
                const bool hidden = plot->remoteTracks[i].height <= 0;
                if (trackManagerEye(hidden)) pending = (hidden ? "unhide track" : "hide track") + std::to_string(i);
                ImGui::PopID();
            }
        }
        if (plot->tracks.empty() && (!plot->remoteCommand || plot->remoteTracks.empty())) {
            ImGui::TextDisabled("No tracks");
        } else if (!plot->tracks.empty() &&
                   ImGui::BeginTable("##tracks", 3, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingFixedFit)) {
            ImGui::TableSetupColumn("Name", ImGuiTableColumnFlags_WidthStretch);
            ImGui::TableSetupColumn("Height");
            ImGui::TableSetupColumn("");
            const int n = (int)plot->tracks.size();
            for (int i = 0; i < n; ++i) {
                const HGW::GwTrack& trk = plot->tracks[i];
                ImGui::PushID(i);
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                ImGui::AlignTextToFramePadding();
                std::string label = trackManagerLabel(trk);
                ImGui::TextUnformatted(label.c_str());
                if (ImGui::IsItemHovered() && !trk.path.empty() && trk.kind != HGW::FType::INTRON)
                    ImGui::SetTooltip("%s", trk.path.c_str());
                ImGui::TableSetColumnIndex(1);
                heightSlider(i, std::clamp(fractionOf(trk), 0.02f, 0.9f), 0.02f, 0.9f, std::to_string(i));
                ImGui::TableSetColumnIndex(2);
                {   // Fit / Scroll: how the track shows more rows than fit (feature tracks only)
                    const float w = ImGui::CalcTextSize("Scroll").x + ImGui::GetStyle().FramePadding.x * 2;
                    if (trk.drawsRows()) {
                        ImGui::PushStyleVar(ImGuiStyleVar_ButtonTextAlign, ImVec2(0.5f, 0.5f));
                        if (ImGui::Button(trk.scrollRows ? "Scroll" : "Fit", ImVec2(w, 0)))
                            pending = "track-scroll " + std::to_string(i) + (trk.scrollRows ? " fit" : " scroll");
                        ImGui::PopStyleVar();
                        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                            ImGui::SetTooltip(trk.scrollRows
                                ? "Scroll: rows keep a readable height, and the track gets a scroll bar\nwhen there are more than fit. Click to fit every row instead"
                                : "Fit: rows shrink so every row is shown. Click to keep them readable\nand scroll through the rest instead");
                    } else {
                        ImGui::Dummy(ImVec2(w, 1));
                    }
                    ImGui::SameLine();
                }
                if (trk.supportsLabelFields()) {
                    if (trackManagerButton("Labels", "Choose the fields shown as feature labels"))
                        ImGui::OpenPopup("##label_fields");
                    trackLabelFieldsPopup(plot, i, pending);
                } else if (trk.isSignal()) {  // as wide as the other rows' button
                    if (ImGui::Button("Scale", ImVec2(ImGui::CalcTextSize("Labels").x + ImGui::GetStyle().FramePadding.x * 2, 0)))
                        ImGui::OpenPopup("##track_scale");
                    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Choose the scale: automatic, shared or fixed");
                    trackScalePopup(plot, i, 0, pending);
                } else {
                    ImGui::Dummy(ImVec2(ImGui::CalcTextSize("Labels").x + ImGui::GetStyle().FramePadding.x * 2, 1));
                }
                ImGui::SameLine();
                ImGui::BeginDisabled(i == 0);
                if (ImGui::ArrowButton("##up", ImGuiDir_Up)) pending = "move-track " + std::to_string(i) + " " + std::to_string(i - 1);
                ImGui::EndDisabled();
                ImGui::SameLine();
                ImGui::BeginDisabled(i == n - 1);
                if (ImGui::ArrowButton("##down", ImGuiDir_Down)) pending = "move-track " + std::to_string(i) + " " + std::to_string(i + 1);
                ImGui::EndDisabled();
                ImGui::SameLine();
                if (trackManagerButton("x", "Close track")) {
                    confirmName = trackManagerLabel(trk);
                    confirmIdx = i;
                    confirmBam = false; confirmVar = false;
                }
                ImGui::SameLine();
                if (trackManagerEye(trk.hidden)) pending = (trk.hidden ? "unhide track" : "hide track") + std::to_string(i);
                ImGui::PopID();
            }
            ImGui::EndTable();
        }
        ImGui::PopID();
    }

    // Variant files ------------------------------------------------------------
    if (visibleOpen && !plot->variantTracks.empty()) {
        Themes::UI::sectionHeading("Variant files");
        ImGui::PushID("variants");  // rows in each section share index-based IDs
        for (int i = 0; i < (int)plot->variantTracks.size(); ++i) {
            const auto& vt = plot->variantTracks[i];
            std::string name = std::filesystem::path(vt.fileName.empty() ? vt.path : vt.fileName).filename().string();
            ImGui::PushID(i);
            if (ImGui::RadioButton(name.c_str(), plot->variantFileSelection == i)) {
                plot->selectVariantFile(i);
                redraw = true;
            }
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", vt.path.c_str());
            ImGui::SameLine();
            if (trackManagerButton("x", "Close variant file")) {
                confirmName = name;
                confirmIdx = i;
                confirmBam = false;
                confirmVar = true;
            }
            ImGui::PopID();
        }
        ImGui::PopID();
    }

    // Browse: the genome and filter, then UCSC-style track groups for that genome
    ImGui::Spacing();
    Themes::UI::sectionHeading("Add tracks");
    drawTrackBrowserGenome(plot, redraw);
    ImGui::Spacing();
    drawTrackBrowserGroups(plot, pending, redraw);
    ImGui::EndChild();

    if (confirmItemClose(confirmBam || confirmVar ? "Close file?" : "Close track?",
                         confirmVar ? "the variant file" : confirmBam ? "the file" : "the track", confirmName, redraw)) {
        if (confirmIdx >= 0) pending = (confirmVar ? "rm var" : confirmBam ? "rm bam" : "rm track") + std::to_string(confirmIdx);
        confirmIdx = -1;
    }

    ImGui::End();

    if (!pending.empty()) {
        execCommand(plot, pending, redraw);
        plot->processed = false;
    }
}

} // namespace Menu
