// imgui_coverage_popup.cpp
// What the reads show at a position of the coverage plot: bases, strands, haplotypes,
// insertions and deletions. Opened by clicking the coverage.

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "base_counts.h"
#include "menu.h"
#include "plot_manager.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "ui_style.h"

namespace Menu {

namespace {

typedef Segs::BaseCounts Counts;

struct CovColumn {
    std::string name;
    const char* tip;
    std::vector<std::string> cells;  // one for each row
    float width;
};

struct CovRow {
    int kind;  // a Counts::Kind, or -1 for the depth
    const char* name;
    ImVec4 colour;
};

std::string covPercent(int n, int of) {
    if (of <= 0) return "";
    char text[16];
    const double v = 100.0 * n / of;
    if (n > 0 && v < 1) return "<1%";
    if (n < of && v > 99) return ">99%";
    std::snprintf(text, sizeof(text), "%.0f%%", v);
    return text;
}

// "ATx3, 120bpx1, 2 more"
std::string covCommon(const Counts::Common& common, int more, const char* title) {
    if (common.empty()) return "";
    std::string text = title;
    for (const auto& c : common) {
        const bool length = c.first[0] >= '0' && c.first[0] <= '9';
        text += (&c == &common.front() ? " " : ", ") + c.first + (length ? "bp" : "") + "\xc3\x97" + std::to_string(c.second);
    }
    return more ? text + ", " + std::to_string(more) + " more" : text;
}

// The region in view that holds a position, the active one if it does, or -1
int covRegion(const Manager::GwPlot* plot, const std::string& chrom, int pos) {
    if (plot->mode != Manager::Show::SINGLE) return -1;
    auto holds = [&](int i) {
        const Utils::Region& r = plot->regions[i];
        return r.chrom == chrom && pos >= r.start && pos + 1 < r.end;
    };
    const int n = (int)plot->regions.size();
    if (plot->regionSelection >= 0 && plot->regionSelection < n && holds(plot->regionSelection)) return plot->regionSelection;
    for (int i = 0; i < n; ++i) if (holds(i)) return i;
    return -1;
}

} // namespace

void drawImGuiCovPopup(Manager::GwPlot* plot) {
    popupTheme = &plot->opts.theme;
    if (plot->covPopups.empty()) return;

    const auto& style = ImGui::GetStyle();
    const auto& io = ImGui::GetIO();
    const Themes::BaseTheme& theme = plot->opts.theme;
    auto textW = [](const std::string& s) { return ImGui::CalcTextSize(s.c_str()).x; };

    // Bases in the theme's base colours
    const ImVec4 covText = ImGui::GetStyleColorVec4(ImGuiCol_Text);
    const ImVec4 kindColours[Counts::Kinds] = {
        themeTextColor(theme.fcA, covText), themeTextColor(theme.fcC, covText), themeTextColor(theme.fcG, covText),
        themeTextColor(theme.fcT, covText), covText, covText, themeTextColor(theme.fcIns, covText)};
    static const char* kindNames[Counts::Kinds] = {"A", "C", "G", "T", "N", "Del", "Ins"};

    const float kWinPad = 5.f;
    const float titleH = ImGui::GetFrameHeight();
    const float rowH = ImGui::GetTextLineHeight() + style.CellPadding.y * 2.f;
    const float cellPad = style.CellPadding.x * 2.f + 1.f;

    std::vector<int> toRemove;
    std::string command;  // of a clicked row, run once the windows are drawn
    int commandRegion = -1;

    const int kind = Manager::GwPlot::PopupCoverage;
    const bool docked = plot->popupDocked[kind];
    std::vector<PopupItem> items;
    for (const auto& p : plot->covPopups) items.push_back({p.uid, p.chromPos});
    const int shownUid = docked ? shownPopupUid(plot, kind, items) : -1;

    for (auto& cp : plot->covPopups) {
        if (docked && cp.uid != shownUid) continue;
        Counts c;
        const bool understood = c.fromText(cp.ansi);
        const std::string clipText = std::to_string(c.depth) + "\t" + std::to_string(c.reads[Counts::A]) + "\t" +
            std::to_string(c.reads[Counts::T]) + "\t" + std::to_string(c.reads[Counts::C]) + "\t" +
            std::to_string(c.reads[Counts::G]) + "\t" + cp.chromPos;

        const std::string chrom = cp.chromPos.substr(0, cp.chromPos.rfind(':'));
        const int regionIdx = covRegion(plot, chrom, c.pos);
        const bool canSort = regionIdx >= 0 && (plot->remoteCommand || plot->regions[regionIdx].refSeq != nullptr);

        // ── What is shown ─────────────────────────────────────────────────────
        std::vector<CovRow> rows;
        std::vector<CovColumn> columns;
        std::vector<std::string> notes;
        const int across = c.depth + c.reads[Counts::Deleted];  // reads with a base or a deletion here
        if (!understood) {
            notes.push_back(stripAnsiCodes(cp.ansi));
        } else if (c.source == Counts::Reads) {
            rows.push_back({-1, "Depth", covText});
            for (int k = 0; k < Counts::Kinds; ++k) {
                if (k <= Counts::T || c.reads[k] > 0) rows.push_back({k, kindNames[k], kindColours[k]});
            }
            auto addColumn = [&](const std::string& name, const char* tip, auto value) {
                CovColumn col{name, tip, {}, std::max(textW(name), textW("000"))};
                for (const auto& row : rows) {
                    col.cells.push_back(value(row.kind));
                    col.width = std::max(col.width, textW(col.cells.back()));
                }
                col.width += cellPad;
                columns.push_back(std::move(col));
            };
            // The depth is the bases together; deletions are not part of it
            auto bases = [](const std::array<int, Counts::Kinds>& n) {
                return n[Counts::A] + n[Counts::C] + n[Counts::G] + n[Counts::T] + n[Counts::N];
            };
            addColumn("Reads", "", [&](int k) { return std::to_string(k < 0 ? c.depth : c.reads[k]); });
            addColumn("%", "", [&](int k) {
                return k < 0 ? "" : covPercent(c.reads[k], k < Counts::Deleted ? c.depth : across);
            });
            addColumn("Fwd", "Forward strand", [&](int k) { return std::to_string(k < 0 ? bases(c.forward) : c.forward[k]); });
            addColumn("Rev", "Reverse strand", [&](int k) {
                return std::to_string(k < 0 ? c.depth - bases(c.forward) : c.reads[k] - c.forward[k]);
            });
            for (const auto& h : c.haplotypes) {
                addColumn(h.hp > 0 ? "HP" + std::to_string(h.hp) : h.hp == 0 ? "None" : "HP+",
                          h.hp > 0 ? "Haplotype, from the HP tag" : h.hp == 0 ? "Reads without a haplotype" : "Other haplotypes",
                          [&](int k) { return std::to_string(k < 0 ? bases(h.reads) : h.reads[k]); });
            }
            notes.push_back(covCommon(c.insertions, c.moreInsertions, "Inserted before it:"));
            notes.push_back(covCommon(c.deletions, c.moreDeletions, "Deleted across it:"));
            if (c.spliced) notes.push_back("Spliced over it: " + std::to_string(c.spliced) + (c.spliced == 1 ? " read" : " reads"));
            const bool indels = c.reads[Counts::Deleted] + c.reads[Counts::Inserted] > 0;
            notes.push_back(indels ? "% of the depth; for Del and Ins, of depth + deletions." : "% of the depth.");
            if (canSort) notes.back() += " Click a row to sort the reads by it.";
        } else if (c.source == Counts::Estimate) {
            notes.push_back("Depth about " + std::to_string(c.depth));
            notes.push_back("Estimated from the index: no reads are loaded in a view this large. Zoom in to see the bases.");
        } else {
            notes.push_back("Depth " + std::to_string(c.depth));
            notes.push_back("The reads are not kept in a view this large. Zoom in to see the bases.");
        }
        notes.erase(std::remove(notes.begin(), notes.end(), std::string()), notes.end());

        // ── Size: in a narrow window the columns are split between tables ─
        float nameW = 0;
        for (const auto& row : rows) nameW = std::max(nameW, textW(row.name) + (c.ref == row.name[0] && !row.name[1] ? textW(" ref") : 0));
        nameW += cellPad;
        auto widthOf = [&](size_t from, size_t to) {
            float w = nameW;
            for (size_t i = from; i < to; ++i) w += columns[i].width;
            return w;
        };
        const float frame = kWinPad * 2.f + style.WindowBorderSize * 2.f;
        const float room = docked ? popupDockWidth(plot) - frame - style.ScrollbarSize : io.DisplaySize.x - frame;
        // Where each table starts: the reads and %, the strands and the haplotypes stay together
        std::vector<size_t> tables{0};
        for (size_t from : {(size_t)2, (size_t)4}) {
            if (from >= columns.size()) break;
            const size_t to = from == 2 ? 4 : columns.size();
            if (widthOf(tables.back(), to) > room) tables.push_back(from);
        }
        const float tableCount = (float)tables.size();
        tables.push_back(columns.size());
        float tableW = columns.empty() ? textW("0") * 34.f : 0.f;
        for (size_t i = 0; i + 1 < tables.size(); ++i) tableW = std::max(tableW, widthOf(tables[i], tables[i + 1]));
        // room in the title bar for the copy and dock buttons beside the close button
        const float wantW = std::max({tableW, textW(cp.chromPos) + titleH * 4.f, textW("0") * 30.f});
        const float innerW = docked ? room : std::min(room, wantW);
        float innerH = rows.empty() ? 0.f : (rowH * (float)(rows.size() + 1) + style.ItemSpacing.y) * tableCount;
        for (size_t i = 0; i < notes.size(); ++i) {
            innerH += ImGui::CalcTextSize(notes[i].c_str(), nullptr, false, innerW).y + (i ? style.ItemSpacing.y : 0.f);
        }
        const float winW = innerW + frame, winH = titleH + innerH + frame;

        // ── Position near click, clamped to screen ────────────────────────────
        float posX = cp.x + 8.f;
        float posY = cp.y - winH - 4.f;
        if (posY < 0.f) posY = cp.y + 4.f;
        posX = std::max(0.f, std::min(posX, io.DisplaySize.x - winW));
        posY = std::max(0.f, std::min(posY, io.DisplaySize.y - winH));

        if (docked) {
            placeDockedPopup(plot, kind, cp.uid);
        } else {
            ImGui::SetNextWindowPos(ImVec2(posX, posY), ImGuiCond_Appearing);
            ImGui::SetNextWindowSize(ImVec2(winW, winH), ImGuiCond_Appearing);
        }
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(kWinPad, kWinPad));

        ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing
                               | ImGuiWindowFlags_NoNav
                               | ImGuiWindowFlags_NoCollapse
                               | ImGuiWindowFlags_NoResize
                               | ImGuiWindowFlags_NoScrollbar;

        bool windowOpen = true;
        std::string winTitle = docked ? popupGroupTitle(kind) : cp.chromPos + "##covpopup" + std::to_string(cp.uid);
        beginInfoPopup(plot, kind, docked, winTitle.c_str(), &windowOpen, flags);
        closeOnEscape(&windowOpen);
        ImGui::PopStyleVar();  // WindowPadding

        // ── Clipboard icon in the title bar ───────────────────────────────────
        {
            float titleBarH = ImGui::GetFrameHeight();
            float iconSide  = titleBarH - 4.f;
            ImVec2 winPos   = ImGui::GetWindowPos();
            float  winWidth = ImGui::GetWindowWidth();
            ImVec2 iconMin(winPos.x + winWidth - titleBarH * 2.f, winPos.y + 2.f);
            ImVec2 iconMax(iconMin.x + iconSide, iconMin.y + iconSide);

            ImVec2 mp  = ImGui::GetIO().MousePos;
            bool   hov = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem) && mp.x >= iconMin.x && mp.x <= iconMax.x
                      && mp.y >= iconMin.y && mp.y <= iconMax.y;

            PopupTitleIconClip titleIconClip;
            ImDrawList* fgDl = titleIconClip.drawList;
            if (hov) {
                fgDl->AddRectFilled(iconMin, iconMax,
                                    ImGui::GetColorU32(ImGuiCol_ButtonHovered),
                                    style.FrameRounding);
                ImGui::SetTooltip("Copy the depth and the A, T, C and G counts");
            }
            ImU32 iconCol = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
            drawClipboardIcon(fgDl, iconMin, iconMax, iconCol,
                              iconStrokeThickness(plot->monitorScale));

            if (hov && ImGui::IsMouseClicked(0))
                ImGui::SetClipboardText(clipText.c_str());
        }
        const bool closeAll = drawPopupGroupControls(plot, kind, docked, 1, items, cp.uid);

        // ── Tables ────────────────────────────────────────────────────────────
        auto rightAligned = [&](const std::string& text) {
            ImGui::SetCursorPosX(ImGui::GetCursorPosX() + std::max(0.f, ImGui::GetContentRegionAvail().x - textW(text)));
            ImGui::TextUnformatted(text.c_str());
        };
        auto table = [&](size_t from, size_t to) {
            const std::string id = "##covtable" + std::to_string(from);
            if (!ImGui::BeginTable(id.c_str(), (int)(to - from) + 1, ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_BordersInnerV |
                                                             ImGuiTableFlags_NoHostExtendX)) return;
            ImGui::TableSetupColumn("##name", ImGuiTableColumnFlags_WidthFixed, nameW - cellPad);
            for (size_t i = from; i < to; ++i)
                ImGui::TableSetupColumn(columns[i].name.c_str(), ImGuiTableColumnFlags_WidthFixed, columns[i].width - cellPad);
            ImGui::TableNextRow();
            for (size_t i = from; i < to; ++i) {
                ImGui::TableSetColumnIndex((int)(i - from) + 1);
                ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
                rightAligned(columns[i].name);
                ImGui::PopStyleColor();
                if (columns[i].tip[0] && ImGui::IsItemHovered()) ImGui::SetTooltip("%s", columns[i].tip);
            }
            for (size_t r = 0; r < rows.size(); ++r) {
                const CovRow& row = rows[r];
                const bool any = row.kind < 0 || c.reads[row.kind] > 0;
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                ImGui::PushID((int)r);
                ImGui::PushStyleColor(ImGuiCol_Text, any ? row.colour : ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
                if (any && canSort && row.kind >= 0) {
                    if (ImGui::Selectable(row.name, false, ImGuiSelectableFlags_SpanAllColumns)) {
                        command = "sort " + std::to_string(c.pos + 1);
                        commandRegion = regionIdx;
                    }
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                        ImGui::PushStyleColor(ImGuiCol_Text, covText);
                        ImGui::SetTooltip("Sort the reads by what they have here, with those that\n"
                                          "differ from the reference on top. 'undo' puts them back");
                        ImGui::PopStyleColor();
                    }
                } else {
                    ImGui::TextUnformatted(row.name);
                }
                if (row.kind >= 0 && row.kind <= Counts::T && c.ref == row.name[0]) {
                    ImGui::SameLine(0, 0);
                    ImGui::TextDisabled(" ref");
                }
                for (size_t i = from; i < to; ++i) {
                    ImGui::TableSetColumnIndex((int)(i - from) + 1);
                    rightAligned(columns[i].cells[r]);
                }
                ImGui::PopStyleColor();
                ImGui::PopID();
            }
            ImGui::EndTable();
        };
        for (size_t i = 0; !rows.empty() && i + 1 < tables.size(); ++i) table(tables[i], tables[i + 1]);
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + innerW);
        for (size_t i = 0; i < notes.size(); ++i) {
            // The last says how to read the numbers above
            if (i + 1 == notes.size()) ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
            ImGui::TextUnformatted(notes[i].c_str());
            if (i + 1 == notes.size()) ImGui::PopStyleColor();
        }
        ImGui::PopTextWrapPos();

        if (docked) plot->popupDockWant[kind] = winH + popupGroupControlsH();
        ImGui::End();

        if (!windowOpen)
            toRemove.push_back(cp.uid);
        if (closeAll)
            for (const auto& it : items) toRemove.push_back(it.uid);
    }

    // Remove closed popups.
    if (!toRemove.empty()) {
        plot->covPopups.erase(
            std::remove_if(plot->covPopups.begin(), plot->covPopups.end(),
                           [&](const Manager::GwPlot::CovPopup& p) {
                               return std::find(toRemove.begin(), toRemove.end(),
                                                p.uid) != toRemove.end();
                           }),
            plot->covPopups.end());
    }
    if (!command.empty()) {
        const int previous = plot->regionSelection;
        plot->regionSelection = commandRegion;  // a position is looked for on the active region's chromosome
        execCommand(plot, command, plot->redraw);
        plot->regionSelection = previous;
    }
}

} // namespace Menu
