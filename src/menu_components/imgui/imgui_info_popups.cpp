// imgui_info_popups.cpp
// Info, coverage, track, and reference sequence popups
// Extracted from menu.cpp with no functional changes.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "menu.h"
#include "plot_manager.h"
#include "plot_commands.h"
#include "segments.h"
#include "utils.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "imfilebrowser.h"
#include "ui_style.h"

namespace Menu {

struct PopupTitleIconClip {
    ImDrawList* drawList=ImGui::GetWindowDrawList();
    PopupTitleIconClip(){
        const auto pos=ImGui::GetWindowPos(),size=ImGui::GetWindowSize();
        drawList->PushClipRect(pos,ImVec2(pos.x+size.x,pos.y+size.y),false);
    }
    ~PopupTitleIconClip(){drawList->PopClipRect();}
};


// ─────────────────────────────────────────────────────────────────────────────
// Docked popup groups
// ─────────────────────────────────────────────────────────────────────────────
// Docked, every popup of one kind shares a window in the right-hand dock (see dockSlot). The
// window shows one popup at a time and a drop-down picks among them; a new popup is shown as
// it arrives. Undocked, each popup is a window of its own, as before.

struct PopupItem { int uid; std::string label; };

// Where a floating popup of this size opens: beside the click at x, y, leaving what was clicked in
// view, on whichever side has room for it, and inside the plot's part of the window
static ImVec2 besideClick(const Manager::GwPlot* plot, float x, float y, ImVec2 size) {
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float ms = std::max(0.01f, plot->monitorScale);
    const float away = 16.0f, edge = 4.0f;
    const float right = std::max(1.0f, std::min(screen.x, (float)plot->drawingWidth() / ms)) - edge;
    const float top = plot->topMenuSpace / ms, bottom = screen.y - plot->commandBarSpace / ms;
    float px = x + away;
    if (px + size.x > right) {
        const float left = x - away - size.x;
        px = left >= edge || x > right - x ? left : px;
    }
    const float py = std::min(y - 24.0f, bottom - size.y);
    return ImVec2(std::floor(std::max(edge, std::min(px, right - size.x))), std::floor(std::max(top, py)));
}

// Width of the right-hand dock in ImGui coordinates
static float popupDockWidth(const Manager::GwPlot* plot) {
    return (float)plot->dockWidth() / plot->monitorScale;
}

// The popup a docked group shows: a newly opened one, else the one picked, else the newest
static int shownPopupUid(Manager::GwPlot* plot, int kind, const std::vector<PopupItem>& items) {
    int newest = -1;
    for (const auto& it : items) newest = std::max(newest, it.uid);
    int& shown = plot->popupShown[kind];
    if (newest > plot->popupNewest[kind]) {
        shown = newest;
        plot->popupNewest[kind] = newest;
    }
    if (std::none_of(items.begin(), items.end(), [&](const PopupItem& it) { return it.uid == shown; }))
        shown = newest;
    return shown;
}

static const char* popupGroupTitle(int kind) {
    switch (kind) {
        case Manager::GwPlot::PopupRead: return "Read info##dock_popup_read";
        case Manager::GwPlot::PopupCoverage: return "Coverage##dock_popup_cov";
        case Manager::GwPlot::PopupTrack: return "Track info##dock_popup_track";
        case Manager::GwPlot::PopupSequence: return "Sequence##dock_popup_seq";
        default: return "Amino acids##dock_popup_aa";
    }
}

// Before Begin: a docked group fills its slot of the dock, and starts at the top when it
// switches to another popup
static void placeDockedPopup(Manager::GwPlot* plot, int kind, int shownUid) {
    static int lastShown[Manager::GwPlot::PopupKindCount]{-1, -1, -1, -1, -1};
    const float dockW = popupDockWidth(plot);
    const DockSlotRect slot = dockSlot(plot, DockRead + kind);
    ImGui::SetNextWindowPos(ImVec2(ImGui::GetIO().DisplaySize.x - dockW, slot.y), ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(dockW, slot.h), ImGuiCond_Always);
    if (lastShown[kind] != shownUid) ImGui::SetNextWindowScroll(ImVec2(0, 0));
    lastShown[kind] = shownUid;
}

// Begin for an info popup, docked or floating
static bool beginInfoPopup(Manager::GwPlot* plot, int kind, bool docked, const char* title,
                           bool* open, ImGuiWindowFlags flags) {
    if (!docked) return Themes::UI::begin(title, open, flags);
    flags |= ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize;
    flags &= ~(ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoScrollbar);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
    pushDockTitleColors();
    const bool visible = Themes::UI::begin(title, open, flags);
    ImGui::PopStyleColor(3);
    ImGui::PopStyleVar(2);
    plot->popupCollapsed[kind] = ImGui::IsWindowCollapsed();
    return visible;
}

// After the title-bar icons: the dock toggle (in title-bar slot `slot`), and when docked the
// resize handle and a row with the drop-down and Close all. Returns true for Close all.
static bool drawPopupGroupControls(Manager::GwPlot* plot, int kind, bool docked, int slot,
                                   const std::vector<PopupItem>& items, int shownUid) {
    bool dockedNow = plot->popupDocked[kind];
    drawDockTitleButton(dockedNow, slot);
    plot->popupDocked[kind] = dockedNow;
    if (!docked) return false;
    drawDockResizeHandle(plot, popupDockWidth(plot));

    // Newest first, numbered in the order they were opened
    int shownIdx = 0;
    for (int i = 0; i < (int)items.size(); ++i) if (items[i].uid == shownUid) shownIdx = i;
    auto itemLabel = [&](int i) {
        return std::to_string(i + 1) + "/" + std::to_string(items.size()) + "  " + items[i].label;
    };
    bool closeAll = false;
    const char* closeAllLabel = "Close all";
    const float closeAllW = items.size() > 1
        ? ImGui::CalcTextSize(closeAllLabel).x + ImGui::GetStyle().FramePadding.x * 2 + ImGui::GetStyle().ItemSpacing.x
        : 0.0f;
    ImGui::SetNextItemWidth(std::max(60.0f, ImGui::GetContentRegionAvail().x - closeAllW));
    const std::string preview = itemLabel(shownIdx);
    ImGui::BeginDisabled(items.size() < 2);
    if (ImGui::BeginCombo("##popup_pick", preview.c_str())) {
        for (int i = (int)items.size() - 1; i >= 0; --i) {
            ImGui::PushID(items[i].uid);
            if (ImGui::Selectable(itemLabel(i).c_str(), items[i].uid == shownUid))
                plot->popupShown[kind] = items[i].uid;
            ImGui::PopID();
        }
        ImGui::EndCombo();
    }
    ImGui::EndDisabled();
    if (items.size() > 1) {
        ImGui::SameLine();
        if (ImGui::Button(closeAllLabel)) closeAll = true;
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("Close every popup in this window");
    }
    return closeAll;
}

// Height of the controls row drawPopupGroupControls adds to a docked window
static float popupGroupControlsH() { return ImGui::GetFrameHeightWithSpacing(); }

static std::string withCommas(long long v) {
    std::string s = std::to_string(v < 0 ? -v : v), out;
    for (size_t i = 0; i < s.size(); ++i) {
        if (i && (s.size() - i) % 3 == 0) out += ',';
        out += s[i];
    }
    return v < 0 ? "-" + out : out;
}

// "qname  chr1:12,345" from the SAM text of a read popup
static std::string readPopupLabel(const Manager::GwPlot::ReadPopup& rp) {
    std::vector<std::string> f;
    size_t p = 0;
    while (f.size() < 4 && p <= rp.sam.size()) {
        size_t t = rp.sam.find('\t', p);
        if (t == std::string::npos) t = rp.sam.size();
        f.push_back(rp.sam.substr(p, t - p));
        p = t + 1;
    }
    std::string label = !rp.qname.empty() ? rp.qname : (f.empty() ? std::string() : f[0]);
    if (f.size() >= 4) {
        try { label += "  " + f[2] + ":" + withCommas(std::stoll(f[3])); } catch (...) {}
    }
    return label.empty() ? "Read" : label;
}

// "chr1:10,000-10,100" from the header line of a sequence popup
static std::string seqPopupLabel(const Manager::GwPlot::SeqPopup& sp) {
    size_t hdr = sp.ansi.find('>');
    if (hdr == std::string::npos) return sp.kind == Manager::GwPlot::SeqPopup::AminoAcid ? "Amino acids" : "Sequence";
    size_t eol = sp.ansi.find('\n', hdr);
    std::string region = sp.ansi.substr(hdr + 1, eol == std::string::npos ? std::string::npos : eol - hdr - 1);
    while (!region.empty() && (region.back() == '\r' || region.back() == ' ')) region.pop_back();
    return region;
}


// ─────────────────────────────────────────────────────────────────────────────
// Helpers
// ─────────────────────────────────────────────────────────────────────────────

static std::string stripAnsiCodes(const std::string& s)
{
    std::string out;
    out.reserve(s.size());

    for (size_t i = 0; i < s.size();) {
        if (s[i] == '\033' && i + 1 < s.size() && s[i + 1] == '[') {
            while (i < s.size() && s[i] != 'm')
                ++i;
            if (i < s.size())
                ++i;
        }
        else {
            out += s[i++];
        }
    }
    return out;
}

struct RowData {
    std::string label;
    std::string plainValue;
    std::string ansiValue;
    bool hasColor = false;

    std::vector<char> inputBuf;

    bool navigable = false;
    std::string navChrom;
    int navPos = 0;

    bool isSection = false;
    std::string sectionKey;

    // Sequence rows of the read popup, wrapped to the value column
    std::vector<std::string> wrapped;
    int wrapChars = 0;
    bool scrollToHighlight = false;
};

static void execReadPopupCommand(Manager::GwPlot* plot,
                                     const Manager::GwPlot::ReadPopup& rp,
                                     const std::string& cmd_str,
                                     bool& redraw) {
        if (plot->remoteCommand) {
            const auto action = cmd_str.rfind("find", 0) == 0 ? "find" : cmd_str;
            plot->remoteCommand("read-popup " + std::to_string(rp.uid) + " " + action);
            return;
        }
        int previousRegionSelection = plot->regionSelection;
        if (!rp.sam.empty()) {
            plot->selectedAlign = rp.sam;
            plot->selectedAlignBamIdx = rp.bamIdx;
        }
        if (!rp.qname.empty()) {
            plot->target_qname = rp.qname;
        }
        if (rp.regionSelection >= 0 && rp.regionSelection < (int)plot->regions.size()) {
            plot->regionSelection = rp.regionSelection;
        }
        execCommand(plot, cmd_str, redraw);
        plot->regionSelection = previousRegionSelection;
        // a split-read jump that failed (e.g. a chromosome missing from the reference) loads no
        // reads, so its highlight would wait for some later, unrelated reload
        if (plot->processed) {
            plot->pendingHighlightQname.clear();
            plot->pendingReveal = {};
        }
    }

// Magnifying glass icon (Find)
    static void drawMagnifyIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
        float w = max.x - min.x;
        float h = max.y - min.y;
        float r  = std::min(w, h) * 0.24f;
        float cx = min.x + w * 0.40f;
        float cy = min.y + h * 0.36f;
        dl->AddCircle(ImVec2(cx, cy), r, col, 12, thickness);
        // Handle: 45° from circle centre toward bottom-right
        float hx1 = cx + r * 0.707f;
        float hy1 = cy + r * 0.707f;
        float hx2 = max.x - w * 0.2f;
        float hy2 = max.y - h * 0.22f;
        dl->AddLine(ImVec2(hx1, hy1), ImVec2(hx2, hy2), col, thickness + 0.5f);
    }

// Theme of the plot whose popups are being drawn; set by each popup before it draws
static const Themes::BaseTheme* popupTheme = nullptr;

// A theme paint as text on the popup background. Fill colours can sit close to the
// background, so a colour without enough contrast is pulled towards the normal text colour.
static ImVec4 themeTextColor(const SkPaint& paint, const ImVec4& defaultColor) {
    const SkColor c = paint.getColor();
    ImVec4 col(SkColorGetR(c) / 255.f, SkColorGetG(c) / 255.f, SkColorGetB(c) / 255.f, 1.0f);
    auto luminance = [](const ImVec4& v) { return 0.2126f * v.x + 0.7152f * v.y + 0.0722f * v.z; };
    const ImVec4 bg = ImGui::GetStyleColorVec4(ImGuiCol_WindowBg);
    if (std::fabs(luminance(col) - luminance(bg)) < 0.25f) {
        col = ImVec4((col.x + defaultColor.x) * 0.5f, (col.y + defaultColor.y) * 0.5f,
                     (col.z + defaultColor.z) * 0.5f, 1.0f);
    }
    return col;
}

// Terminal colours are shown in the theme's own colours: bases as drawn in the plot,
// and CIGAR operations in the colours of the features they describe.
static ImVec4 ansiCodeToColor(const std::string& code, const ImVec4& defaultColor) {
    if (code == "0" || code == "00") return defaultColor;  // reset
    if (code == "1") return defaultColor;  // bold — keep current
    if (code == "3") return defaultColor;  // italic — ignore
    if (code == "4") return defaultColor;  // underline — ignore
    if (popupTheme) {
        const Themes::BaseTheme& t = *popupTheme;
        if (code == "31" || code == "91") return themeTextColor(t.fcT, defaultColor);         // T, deletions
        if (code == "32" || code == "92") return themeTextColor(t.fcA, defaultColor);         // A
        if (code == "33" || code == "93") return themeTextColor(t.fcG, defaultColor);         // G
        if (code == "34") return themeTextColor(t.fcC, defaultColor);                         // C, clips
        if (code == "94" || code == "36" || code == "96") return themeTextColor(t.fcSoftClip, defaultColor);  // soft clips
        if (code == "35" || code == "95") return themeTextColor(t.fcIns, defaultColor);       // insertions, skips
        if (code == "30" || code == "90") return themeTextColor(t.fcN, defaultColor);         // N
        if (code == "37" || code == "97") return defaultColor;
        return defaultColor;
    }
    // Standard foreground colors
    if (code == "30") return ImVec4(0.40f, 0.40f, 0.40f, 1);  // grey/black
    if (code == "31") return ImVec4(0.90f, 0.20f, 0.20f, 1);  // red
    if (code == "32") return ImVec4(0.20f, 0.75f, 0.20f, 1);  // green
    if (code == "33") return ImVec4(0.85f, 0.75f, 0.15f, 1);  // yellow
    if (code == "34") return ImVec4(0.30f, 0.50f, 1.00f, 1);  // blue
    if (code == "35") return ImVec4(0.70f, 0.40f, 1.00f, 1);  // magenta
    if (code == "36") return ImVec4(0.20f, 0.80f, 0.80f, 1);  // cyan
    if (code == "37") return ImVec4(0.90f, 0.90f, 0.90f, 1);  // white
    return defaultColor;
}

// Renders ANSI-colored text directly to a draw list at a given screen position,
// clipped to [clipMin, clipMax].  Used to paint colored text beneath a transparent
// InputText overlay so that mouse text-selection still works.
static void drawAnsiTextAtPos(ImDrawList* dl, ImVec2 origin,
                                const std::string& ansiText,
                                ImVec2 clipMin, ImVec2 clipMax) {
    ImVec4 defaultColor = ImGui::GetStyleColorVec4(ImGuiCol_Text);
    ImVec4 currentColor = defaultColor;
    bool   reversed     = false;  // reverse video: the clicked base, drawn on a filled background
    bool   dimmed       = false;  // faint: low base quality
    ImFont* font        = ImGui::GetFont();
    float   fontSize    = ImGui::GetFontSize();
    float   x           = origin.x;
    ImVec4  clip(clipMin.x, clipMin.y, clipMax.x, clipMax.y);

    size_t i = 0;
    while (i < ansiText.size()) {
        if (ansiText[i] == '\r' || ansiText[i] == '\n') { ++i; continue; }
        if (ansiText[i] == '\033' && i + 1 < ansiText.size() && ansiText[i + 1] == '[') {
            size_t j = i + 2;
            while (j < ansiText.size() && ansiText[j] != 'm') ++j;
            if (j < ansiText.size()) {
                std::string code = ansiText.substr(i + 2, j - (i + 2));
                size_t semi = code.rfind(';');
                if (semi != std::string::npos) code = code.substr(semi + 1);
                if (code == "7") {
                    reversed = true;
                } else if (code == "2") {
                    dimmed = true;
                } else {
                    if (code == "0" || code == "00") reversed = dimmed = false;
                    currentColor = ansiCodeToColor(code, defaultColor);
                }
                i = j + 1;
            } else {
                ++i;
            }
        } else {
            size_t start = i;
            while (i < ansiText.size() &&
                    ansiText[i] != '\033' && ansiText[i] != '\n' && ansiText[i] != '\r') {
                ++i;
            }
            if (i > start) {
                const char* tb = ansiText.c_str() + start;
                const char* te = ansiText.c_str() + i;
                const float width = font->CalcTextSizeA(fontSize, FLT_MAX, 0.0f, tb, te).x;
                if (x > clipMax.x) return;  // the rest is out of view
                if (x + width >= clipMin.x) {
                    ImVec4 shade = currentColor;
                    if (dimmed && !reversed) shade.w *= 0.45f;
                    ImU32 col = ImGui::ColorConvertFloat4ToU32(shade);
                    if (reversed) {
                        const ImVec2 a(std::max(x, clipMin.x), std::max(origin.y, clipMin.y));
                        const ImVec2 b(std::min(x + width, clipMax.x), std::min(origin.y + fontSize, clipMax.y));
                        if (a.x < b.x && a.y < b.y) dl->AddRectFilled(a, b, col, 2.0f);
                        col = ImGui::GetColorU32(ImGuiCol_WindowBg, 1.0f);
                    }
                    dl->AddText(font, fontSize, ImVec2(x, origin.y), col, tb, te, 0.0f, &clip);
                }
                x += width;
            }
        }
    }
}

// Splits ANSI text into lines of perLine visible characters. The style in force at a break is
// carried onto the next line.
static std::vector<std::string> wrapAnsiText(const std::string& ansi, int perLine) {
    std::vector<std::string> lines;
    std::string current, active;  // active: codes since the last reset
    int visible = 0;
    for (size_t i = 0; i < ansi.size();) {
        if (ansi[i] == '\033' && i + 1 < ansi.size() && ansi[i + 1] == '[') {
            size_t j = ansi.find('m', i);
            if (j == std::string::npos) break;
            const std::string code = ansi.substr(i, j - i + 1);
            if (code == "\033[0m" || code == "\033[00m") active.clear();
            else active += code;
            current += code;
            i = j + 1;
            continue;
        }
        if (visible == perLine) {
            lines.push_back(std::move(current));
            current = active;
            visible = 0;
        }
        current += ansi[i++];
        ++visible;
    }
    if (visible > 0) lines.push_back(std::move(current));
    return lines;
}

static std::vector<RowData> parseAnsiRows(const std::string& ansiText)
{
    std::vector<RowData> rows;
    size_t start = 0;

    while (start < ansiText.size()) {
        size_t end = ansiText.find('\n', start);
        if (end == std::string::npos)
            end = ansiText.size();

        std::string line = ansiText.substr(start, end - start);
        start = end + 1;

        while (!line.empty() && line.back() == '\r')
            line.pop_back();

        if (line.size() < 4 ||
            line[0] != '\033' ||
            line[1] != '[' ||
            line[2] != '1' ||
            line[3] != 'm')
            continue;

        size_t resetPos = line.find("\033[", 4);
        if (resetPos == std::string::npos)
            continue;

        std::string label = line.substr(4, resetPos - 4);
        while (!label.empty() && label.back() == ' ')
            label.pop_back();

        size_t mPos = resetPos + 2;
        while (mPos < line.size() && line[mPos] != 'm')
            ++mPos;
        if (mPos < line.size())
            ++mPos;

        std::string ansiVal = line.substr(mPos);
        std::string plainVal = stripAnsiCodes(ansiVal);
        bool hasColor = (ansiVal != plainVal);

        if (!label.empty()) {
            RowData rd;
            rd.label = label;
            rd.plainValue = plainVal;
            rd.ansiValue = ansiVal;
            rd.hasColor = hasColor;

            rd.inputBuf.assign(plainVal.begin(), plainVal.end());
            rd.inputBuf.push_back('\0');

            rows.push_back(std::move(rd));
        }
    }

    return rows;
}

// Parses ANSI-coded output from Term::printTrack into display rows.
    // The track output format is a single line:
    //   \r[bold]filename[reset]    [cyan]chrom:start-end[reset][bold]    Key  [reset]value ...
    // followed optionally by a second line with tab-separated feature fields.
    // Explain a SAM flag: each set bit, plus the strand of the read and its mate
    static void drawSamFlagTooltip(const std::string& value) {
        int flag = 0;
        try { flag = std::stoi(value); } catch (...) { return; }
        static const std::pair<int, const char*> bits[] = {
            {0x1, "Paired"}, {0x2, "Proper pair"}, {0x4, "Read unmapped"}, {0x8, "Mate unmapped"},
            {0x10, "Read reverse strand"}, {0x20, "Mate reverse strand"}, {0x40, "First in pair"},
            {0x80, "Second in pair"}, {0x100, "Secondary"}, {0x200, "Fails QC"},
            {0x400, "Duplicate"}, {0x800, "Supplementary"},
        };
        ImGui::BeginTooltip();
        if (ImGui::BeginTable("##samflag", 2, ImGuiTableFlags_SizingFixedFit)) {
            auto row = [](const char* bit, const char* meaning, bool dim) {
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                ImGui::TextDisabled("%s", bit);
                ImGui::TableSetColumnIndex(1);
                if (dim) ImGui::TextDisabled("%s", meaning); else ImGui::TextUnformatted(meaning);
            };
            for (const auto& b : bits) {
                if (!(flag & b.first)) continue;
                char hex[16];
                std::snprintf(hex, sizeof(hex), "%d", b.first);
                row(hex, b.second, false);
            }
            // Strands are implied by unset bits, so name them too
            if (!(flag & 0x4) && !(flag & 0x10)) row("", "Read forward strand", true);
            if ((flag & 0x1) && !(flag & 0x8) && !(flag & 0x20)) row("", "Mate forward strand", true);
            if (flag == 0) row("0", "Unpaired, forward strand", false);
            ImGui::EndTable();
        }
        ImGui::EndTooltip();
    }

    static std::vector<RowData> parseTrackRows(const std::string& ansiText) {
        std::vector<RowData> rows;

        // Split into lines, stripping \r
        std::vector<std::string> lines;
        {
            size_t pos = 0;
            while (pos < ansiText.size()) {
                size_t nl = ansiText.find('\n', pos);
                if (nl == std::string::npos) nl = ansiText.size();
                std::string line = ansiText.substr(pos, nl - pos);
                while (!line.empty() && (line.front() == '\r')) line = line.substr(1);
                while (!line.empty() && line.back() == '\r') line.pop_back();
                if (!line.empty()) lines.push_back(std::move(line));
                pos = nl + 1;
            }
        }
        if (lines.empty()) return rows;

        auto makeRow = [](const std::string& label, const std::string& plain) -> RowData {
            RowData rd{label, plain, plain, false, {}};
            rd.inputBuf.assign(plain.begin(), plain.end());
            rd.inputBuf.push_back('\0');
            return rd;
        };

        // Tokenize the first line into (ANSI-code, following-text) pairs
        struct Token { std::string code; std::string text; };
        std::vector<Token> tokens;
        {
            Token cur;
            const std::string& line = lines[0];
            size_t i = 0;
            while (i < line.size()) {
                if (line[i] == '\033' && i + 1 < line.size() && line[i + 1] == '[') {
                    if (!cur.text.empty() || !tokens.empty()) {
                        tokens.push_back(std::move(cur));
                        cur = {};
                    }
                    size_t j = i + 2;
                    while (j < line.size() && line[j] != 'm') ++j;
                    cur.code = line.substr(i + 2, j - (i + 2));
                    i = (j < line.size()) ? j + 1 : j;
                } else {
                    cur.text += line[i++];
                }
            }
            if (!cur.text.empty()) tokens.push_back(std::move(cur));
        }

        // Interpret tokens: first bold → filename (skipped), first cyan → region,
        // then alternating bold/reset pairs → label/value rows.
        bool foundFile = false, foundRegion = false;
        std::string pendingLabel;

        for (auto& tok : tokens) {
            if (tok.code == "1") {
                if (!foundFile) {
                    // First bold segment is the filename — skip, don't display
                    foundFile = true;
                } else {
                    // Subsequent bold segments are labels (Parent, ID, Type, …)
                    pendingLabel = tok.text;
                    while (!pendingLabel.empty() && pendingLabel.front() == ' ')
                        pendingLabel = pendingLabel.substr(1);
                    while (!pendingLabel.empty() && pendingLabel.back() == ' ')
                        pendingLabel.pop_back();
                }
            } else if (tok.code == "36") {
                // Cyan segment is the genomic region — show as plain text
                if (!foundRegion && !tok.text.empty()) {
                    rows.push_back(makeRow("region", tok.text));
                    foundRegion = true;
                }
            } else if (tok.code == "0" || tok.code == "00") {
                // Reset: text after reset is the value for the pending label
                if (!pendingLabel.empty()) {
                    std::string val = tok.text;
                    while (!val.empty() && val.front() == ' ') val = val.substr(1);
                    while (!val.empty() && val.back() == ' ') val.pop_back();
                    if (!val.empty()) {
                        rows.push_back(makeRow(pendingLabel, val));
                        pendingLabel.clear();
                    }
                }
            }
        }

        // Second+ lines: tab-separated feature fields — extract length and strand
        for (size_t li = 1; li < lines.size(); ++li) {
            const std::string& feat = lines[li];
            if (feat.empty()) continue;

            // Split by tab
            std::vector<std::string> fields;
            {
                size_t p = 0;
                while (p <= feat.size()) {
                    size_t tab = feat.find('\t', p);
                    if (tab == std::string::npos) tab = feat.size();
                    fields.push_back(feat.substr(p, tab - p));
                    p = tab + 1;
                }
            }
            // Remove trailing empty / "\n" marker fields
            while (!fields.empty() && (fields.back().empty() || fields.back() == "\n"))
                fields.pop_back();

            // Detect GFF3 (9 standard columns, strand at index 6)
            // vs BED (3+ columns, strand at index 5 if present)
            bool isGFF = false;
            if (fields.size() >= 9) {
                const auto& s = fields[6];
                if ((s == "+" || s == "-" || s == ".")) {
                    try { std::stoi(fields[3]); std::stoi(fields[4]); isGFF = true; }
                    catch (...) {}
                }
            }

            std::string lenStr, strandStr;
            if (isGFF) {
                try {
                    int start = std::stoi(fields[3]);
                    int end   = std::stoi(fields[4]);
                    lenStr    = std::to_string(end - start);
                } catch (...) {}
                strandStr = fields[6];
            } else if (fields.size() >= 3) {
                try {
                    int start = std::stoi(fields[1]);
                    int end   = std::stoi(fields[2]);
                    lenStr    = std::to_string(end - start);
                } catch (...) {}
                if (fields.size() >= 6) strandStr = fields[5];
            }

            if (!lenStr.empty())    rows.push_back(makeRow("length", lenStr));
            if (!strandStr.empty()) rows.push_back(makeRow("strand", strandStr));
        }

        return rows;
    }

// ─────────────────────────────────────────────────────────────────────────────
// Info popup draw
// ─────────────────────────────────────────────────────────────────────────────

// ── Split-read view ─────────────────────────────────────────────────────────
// A read with an SA tag: one row per alignment, in the order the pieces occur along the read.
// Clicking a row goes to that alignment.
struct SplitPiece {
    std::string chrom;
    long long pos{0};     // 1-based leftmost reference position
    int refLen{0};
    int qs{0}, qe{0};     // query interval, in the read's original orientation
    int mapq{0};
    int readLen{0};       // the whole read, clips included
    bool rev{false};
    bool clicked{false};  // the alignment the popup was opened on
};

static bool cigarSpan(const std::string& cigar, int& lead, int& aligned, int& total, int& refLen) {
    lead = aligned = total = refLen = 0;
    long n = 0;
    bool seenAligned = false;
    for (char c : cigar) {
        if (std::isdigit((unsigned char)c)) { n = n * 10 + (c - '0'); continue; }
        switch (c) {
            case 'M': case '=': case 'X': aligned += n; total += n; refLen += n; seenAligned = true; break;
            case 'I': aligned += n; total += n; break;
            case 'D': case 'N': refLen += n; break;
            case 'S': case 'H': total += n; if (!seenAligned) lead += n; break;
            case 'P': break;
            default: return false;
        }
        n = 0;
    }
    return total > 0 && aligned > 0;
}

static bool makePiece(const std::string& chrom, long long pos, bool rev, const std::string& cigar, int mapq, SplitPiece& out) {
    int lead, aligned, total, refLen;
    if (!cigarSpan(cigar, lead, aligned, total, refLen)) return false;
    out.chrom = chrom;
    out.pos = pos;
    out.rev = rev;
    out.mapq = mapq;
    out.refLen = refLen;
    out.readLen = total;
    out.qs = rev ? total - (lead + aligned) : lead;
    out.qe = out.qs + aligned;
    return true;
}

// The clicked alignment and its SA pieces, read from the popup's SAM line; empty if no SA tag
static std::vector<SplitPiece> splitPieces(const std::string& sam, int& readLen) {
    std::vector<SplitPiece> pieces;
    std::vector<std::string> f;
    size_t start = 0;
    const std::string line = sam.substr(0, sam.find('\n'));
    while (start <= line.size()) {
        size_t tab = line.find('\t', start);
        if (tab == std::string::npos) tab = line.size();
        f.push_back(line.substr(start, tab - start));
        start = tab + 1;
    }
    if (f.size() < 12) return pieces;
    std::string sa;
    for (size_t i = 11; i < f.size(); ++i) {
        if (f[i].rfind("SA:Z:", 0) == 0) { sa = f[i].substr(5); break; }
    }
    if (sa.empty()) return pieces;
    try {
        SplitPiece self;
        if (!makePiece(f[2], std::stoll(f[3]), (std::stoi(f[1]) & 16) != 0, f[5], std::stoi(f[4]), self)) return {};
        self.clicked = true;
        pieces.push_back(self);
    } catch (...) { return {}; }
    size_t p = 0;
    while (p < sa.size()) {
        size_t semi = sa.find(';', p);
        if (semi == std::string::npos) semi = sa.size();
        const std::string entry = sa.substr(p, semi - p);
        p = semi + 1;
        std::vector<std::string> e;
        size_t q = 0;
        while (q <= entry.size()) {
            size_t comma = entry.find(',', q);
            if (comma == std::string::npos) comma = entry.size();
            e.push_back(entry.substr(q, comma - q));
            q = comma + 1;
        }
        if (e.size() < 5) continue;
        SplitPiece piece;
        try {
            if (makePiece(e[0], std::stoll(e[1]), e[2] == "-", e[3], std::stoi(e[4]), piece)) pieces.push_back(piece);
        } catch (...) {}
    }
    readLen = 0;
    for (const auto& piece : pieces) readLen = std::max(readLen, std::max(piece.readLen, piece.qe));
    std::sort(pieces.begin(), pieces.end(), [](const SplitPiece& a, const SplitPiece& b) { return a.qs < b.qs; });
    return pieces;
}

// "chr1:1,234,567"
static std::string splitLocus(const SplitPiece& pc) {
    std::string n = std::to_string(pc.pos);
    for (int i = (int) n.size() - 3; i > 0; i -= 3) n.insert((size_t) i, ",");
    return pc.chrom + ":" + n;
}

static float splitRowHeight() { return ImGui::GetTextLineHeight() + 6.0f; }

// Height the split-read view takes for 'n' alignments
static float splitMapHeight(size_t n) {
    return ImGui::GetTextLineHeight() + 6.0f + (float) n * splitRowHeight() + 4.0f;
}

// One row per alignment, top to bottom in the order of the read (5' to 3' as sequenced): its
// location on the left, and on the right where it lies along the read, pointing the way it maps.
// Rows whose alignment is in a shown region are drawn at full strength. Returns the row clicked, or -1
static int drawSplitMap(const std::vector<SplitPiece>& pieces, int readLen, float width,
                        const std::vector<Utils::Region>& shown) {
    int clickedRow = -1;
    if (pieces.size() < 2 || readLen <= 0) return clickedRow;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 origin = ImGui::GetCursorScreenPos();
    const float lineH = ImGui::GetTextLineHeight();
    const float rowH = splitRowHeight();
    const ImU32 textCol = ImGui::GetColorU32(ImGuiCol_Text);
    const ImU32 dimCol = ImGui::GetColorU32(ImGuiCol_TextDisabled);
    const ImU32 accent = ImGui::GetColorU32(ImGuiCol_CheckMark);
    const ImU32 barCol = ImGui::GetColorU32(ImGuiCol_CheckMark, 0.45f);  // one in view is full strength
    const ImU32 barHov = ImGui::GetColorU32(ImGuiCol_CheckMark, 0.7f);
    const ImU32 trackCol = ImGui::GetColorU32(ImGuiCol_Separator);
    const ImU32 rowHov = ImGui::GetColorU32(ImGuiCol_HeaderHovered);

    // Columns: locus | mapq | diagram
    float locW = ImGui::CalcTextSize("Location").x, mqW = ImGui::CalcTextSize("q60").x;
    std::vector<std::string> loci;
    for (const auto& pc : pieces) {
        loci.push_back(splitLocus(pc));
        locW = std::max(locW, ImGui::CalcTextSize(loci.back().c_str()).x);
        mqW = std::max(mqW, ImGui::CalcTextSize(("q" + std::to_string(pc.mapq)).c_str()).x);
    }
    const float pad = 4.0f, gap = 12.0f, tipW = 6.0f;
    const float locX = origin.x + pad;
    const float mqX = locX + locW + gap;
    const float left = mqX + mqW + gap + tipW;      // room for a tip pointing left
    const float right = origin.x + width - pad - tipW;
    const float scale = std::max(0.0f, right - left) / (float) readLen;

    char head[96];
    std::snprintf(head, sizeof(head), "Read order, %d bp", readLen);
    dl->AddText(ImVec2(locX, origin.y + 2.0f), dimCol, "Location");
    dl->AddText(ImVec2(left - tipW, origin.y + 2.0f), dimCol, head);

    float y = origin.y + lineH + 6.0f;
    const ImVec2 mouse = ImGui::GetIO().MousePos;
    const bool hoveredWin = ImGui::IsWindowHovered();
    for (size_t i = 0; i < pieces.size(); ++i) {
        const SplitPiece& pc = pieces[i];
        bool inView = false;
        for (const auto& r : shown) {
            inView = inView || (r.chrom == pc.chrom && pc.pos - 1 < r.end && r.start < pc.pos - 1 + std::max(1, pc.refLen));
        }
        const float yTop = y, yBot = y + rowH, mid = (yTop + yBot) * 0.5f;
        const bool hov = hoveredWin && mouse.x >= origin.x && mouse.x <= origin.x + width && mouse.y >= yTop && mouse.y < yBot;
        if (hov) dl->AddRectFilled(ImVec2(origin.x, yTop), ImVec2(origin.x + width, yBot), rowHov, 3.0f);

        const float ty = yTop + (rowH - lineH) * 0.5f;
        dl->AddText(ImVec2(locX, ty), inView ? accent : textCol, loci[i].c_str());
        const std::string mq = "q" + std::to_string(pc.mapq);
        dl->AddText(ImVec2(mqX + mqW - ImGui::CalcTextSize(mq.c_str()).x, ty), dimCol, mq.c_str());

        // the read, then this alignment's part of it; the tip sits outside the bar so it always shows
        dl->AddLine(ImVec2(left, mid), ImVec2(right, mid), trackCol, 1.0f);
        const float x0 = left + (float) pc.qs * scale;
        const float x1 = std::max(x0 + 3.0f, left + (float) pc.qe * scale);
        const float h = std::max(4.0f, (rowH - 6.0f) * 0.5f);
        ImVec2 poly[5];
        if (pc.rev) {
            poly[0] = ImVec2(x0 - tipW, mid); poly[1] = ImVec2(x0, mid - h); poly[2] = ImVec2(x1, mid - h);
            poly[3] = ImVec2(x1, mid + h); poly[4] = ImVec2(x0, mid + h);
        } else {
            poly[0] = ImVec2(x0, mid - h); poly[1] = ImVec2(x1, mid - h); poly[2] = ImVec2(x1 + tipW, mid);
            poly[3] = ImVec2(x1, mid + h); poly[4] = ImVec2(x0, mid + h);
        }
        dl->AddConvexPolyFilled(poly, 5, inView ? accent : (hov ? barHov : barCol));

        if (hov) {
            ImGui::SetTooltip("Read bases %d-%d, %s:%lld-%lld (%c strand)%s%s\nClick to go there", pc.qs + 1, pc.qe,
                              pc.chrom.c_str(), pc.pos, pc.pos + std::max(1, pc.refLen) - 1, pc.rev ? '-' : '+',
                              pc.clicked ? "\nThe alignment you clicked" : "", inView ? "\nIn view" : "");
            if (ImGui::IsMouseClicked(0)) clickedRow = (int) i;
        }
        y += rowH;
    }
    ImGui::Dummy(ImVec2(width, splitMapHeight(pieces.size())));
    return clickedRow;
}

static ImU32 baseColour(char b, const Themes::BaseTheme& t) {
    auto conv = [](const SkPaint& p) {
        const SkColor c = p.getColor();
        return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), 255);
    };
    switch (b) {
        case 'A': return conv(t.fcA);
        case 'C': return conv(t.fcC);
        case 'G': return conv(t.fcG);
        case 'T': return conv(t.fcT);
        default:  return conv(t.fcN);
    }
}

// How much of the pangenome has the insertion clicked: the length most of the reads have
static std::string insPileFrequency(const Manager::GwPlot::ReadPopup& rp) {
    if (rp.insPile.empty() || rp.insPilePos < 0) return "";
    std::vector<int> lens;
    for (const auto& r : rp.insPile) lens.insert(lens.end(), (size_t)std::max(1, r.reads), (int)r.seq.size());
    std::sort(lens.begin(), lens.end());
    for (const auto& r : rp.insPile)
        if (r.clicked) return PangenomeView::frequencyOf(rp.chrom, rp.insPilePos, 'I', (int)r.seq.size(), r.seq);
    return PangenomeView::frequencyOf(rp.chrom, rp.insPilePos, 'I', lens[lens.size() / 2], "");
}

static void pangenomeLine(const std::string& known) {
    ImGui::TextDisabled("Pangenome");
    ImGui::SameLine();
    ImGui::TextUnformatted(known.c_str());
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Assemblies of the pangenome that have it");
}

// Every loaded read's insertion at the clicked site, stacked and left-aligned, longest first
static float insPileHeight(const Manager::GwPlot::ReadPopup& rp, float lineH) {
    if (rp.insPile.empty()) return 0.0f;
    const int shown = std::min<int>((int) rp.insPile.size(), 12);
    const float button = rp.insPilePos >= 0 ? ImGui::GetTextLineHeightWithSpacing() : 0.0f;  // "Open in view"
    const float known = insPileFrequency(rp).empty() ? 0.0f : ImGui::GetTextLineHeightWithSpacing();
    return ImGui::GetFrameHeightWithSpacing() + known + button + shown * lineH + ImGui::GetStyle().ScrollbarSize + 8.0f;
}

// ── Expanding insertions from the read popup ────────────────────────────────

static bool insertionExpanded(const Manager::GwPlot* plot, const std::string& chrom, int pos) {
    for (const auto& e : plot->expandedIns) if (e.pos == pos && e.chrom == chrom) return true;
    return false;
}

static std::string expandCommand(const std::string& chrom, int pos) {
    return "expand-ins " + chrom + ":" + std::to_string(pos);
}

// Hand cursor and a tooltip over an insertion; true when it is clicked (not dragged over)
static bool insertionHover(const Manager::GwPlot* plot, const std::string& chrom, int pos, int len) {
    ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
    const bool open = insertionExpanded(plot, chrom, pos);
    ImGuiIO& io = ImGui::GetIO();
    ImFont* ui = io.FontDefault ? io.FontDefault : (io.Fonts->Fonts.empty() ? nullptr : io.Fonts->Fonts[0]);
    const bool pushUi = ui && ui != ImGui::GetFont();  // the seq row draws in the monospace font
    if (pushUi) ImGui::PushFont(ui);
    if (len > 0) ImGui::SetTooltip("%d bp insertion after %s:%d\nClick to %s it in the view", len, chrom.c_str(), pos,
                                   open ? "close" : "open");
    else ImGui::SetTooltip("Insertion after %s:%d\nClick to %s it in the view", chrom.c_str(), pos, open ? "close" : "open");
    if (pushUi) ImGui::PopFont();
    return ImGui::IsMouseReleased(ImGuiMouseButton_Left) && ImGui::GetIO().MouseDragMaxDistanceSqr[0] < 16.0f;
}

// Index of the character of s under x offset dx, or npos
static size_t charIndexAt(ImFont* font, float size, const std::string& s, float dx) {
    if (dx < 0 || s.empty()) return std::string::npos;
    size_t lo = 0, hi = s.size();
    while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        const float w = font->CalcTextSizeA(size, FLT_MAX, 0.0f, s.c_str(), s.c_str() + mid + 1).x;
        if (w <= dx) lo = mid + 1; else hi = mid;
    }
    return lo < s.size() ? lo : std::string::npos;
}

// Each CIGAR operation of a SAM record with the reference position it starts at
struct CigarOpPos { int len; char op; int refPos; };
static std::vector<CigarOpPos> samCigarOps(const std::string& sam) {
    std::vector<CigarOpPos> ops;
    size_t begin = sam.find_first_not_of(" \r\n");
    if (begin == std::string::npos) return ops;
    std::string fields[6];
    int n = 0;
    for (size_t i = begin; n < 6; ++i) {
        if (i == sam.size() || sam[i] == '\t' || sam[i] == '\n') {
            fields[n++] = sam.substr(begin, i - begin);
            begin = i + 1;
            if (i == sam.size() || sam[i] == '\n') break;
        }
    }
    if (n < 6) return ops;
    int ref = 0;
    try { ref = std::stoi(fields[3]) - 1; } catch (...) { return ops; }
    int len = 0;
    for (char c : fields[5]) {
        if (std::isdigit((unsigned char)c)) { len = len * 10 + (c - '0'); continue; }
        ops.push_back({len, c, ref});
        if (c == 'M' || c == 'D' || c == 'N' || c == '=' || c == 'X') ref += len;
        len = 0;
    }
    return ops;
}

// The insertion under character ci of the cigar row, as shown (a long cigar shows only its first
// and last operations either side of "..."): its position and length, or false
static bool cigarInsertionAt(const std::string& shown, size_t ci, const std::vector<CigarOpPos>& ops, int& pos, int& len) {
    if (ci == std::string::npos || ops.empty()) return false;
    const bool abbreviated = shown.find("...") != std::string::npos;
    size_t i = 0;
    int token = 0;
    while (i < shown.size()) {
        if (!std::isdigit((unsigned char)shown[i])) { ++i; continue; }
        const size_t start = i;
        while (i < shown.size() && std::isdigit((unsigned char)shown[i])) ++i;
        if (i >= shown.size()) break;
        const size_t end = i + 1;  // the operation letter
        if (ci >= start && ci < end) {
            if (shown[i] != 'I') return false;
            const size_t k = abbreviated ? (token == 0 ? 0 : ops.size() - 1) : (size_t)token;
            if (k >= ops.size() || ops[k].op != 'I') return false;
            pos = ops[k].refPos;
            len = ops[k].len;
            return true;
        }
        ++token;
        i = end;
    }
    return false;
}

// Characters shown by an ANSI-coded string
static size_t visibleLength(const std::string& ansi) {
    size_t n = 0;
    for (size_t i = 0; i < ansi.size(); ++i) {
        if (ansi[i] == '\033') {
            while (i < ansi.size() && ansi[i] != 'm') ++i;
            continue;
        }
        if (((unsigned char)ansi[i] & 0xC0) != 0x80) ++n;
    }
    return n;
}

// Index of the [n:...] insertion token covering character ci of the seq row, or -1, and its length n
static int seqInsertionTokenAt(const std::string& plain, size_t ci, int& len) {
    int k = -1;
    bool inside = false;
    for (size_t i = 0; i < plain.size(); ++i) {
        if (plain[i] == '[') {
            ++k;
            inside = true;
            len = std::atoi(plain.c_str() + i + 1);
        }
        if (i == ci) return inside ? k : -1;
        if (plain[i] == ']') inside = false;
    }
    return -1;
}

static std::string drawInsertionPile(const Manager::GwPlot* plot, const Manager::GwPlot::ReadPopup& rp, ImFont* mono,
                                     const Themes::BaseTheme& theme) {
    std::string command;
    if (rp.insPile.empty()) return command;
    size_t minLen = SIZE_MAX, maxLen = 0;
    for (const auto& r : rp.insPile) { minLen = std::min(minLen, r.seq.size()); maxLen = std::max(maxLen, r.seq.size()); }
    char head[160];
    if (minLen == maxLen) {
        std::snprintf(head, sizeof(head), "Insertions at %s: %d of %d reads, %zu bp###inspile", rp.insPileLocus.c_str(),
                      rp.insPileReads, std::max(rp.insPileSpanning, rp.insPileReads), maxLen);
    } else {
        std::snprintf(head, sizeof(head), "Insertions at %s: %d of %d reads, %zu-%zu bp###inspile", rp.insPileLocus.c_str(),
                      rp.insPileReads, std::max(rp.insPileSpanning, rp.insPileReads), minLen, maxLen);
    }
    const bool pileOpen = ImGui::CollapsingHeader(head, ImGuiTreeNodeFlags_DefaultOpen);
    const std::string known = insPileFrequency(rp);
    if (!known.empty()) pangenomeLine(known);
    if (!pileOpen) return command;
    if (!plot->remoteCommand && rp.insPilePos >= 0 && !rp.chrom.empty()) {
        const bool open = insertionExpanded(plot, rp.chrom, rp.insPilePos);
        if (ImGui::SmallButton(open ? "Close in view##inspileexp" : "Open in view##inspileexp")) {
            command = expandCommand(rp.chrom, rp.insPilePos);
        }
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
            ImGui::SetTooltip(open ? "Close the gap showing this insertion in the view"
                                   : "Open the insertion as a gap in the view, showing every read's inserted bases");
        }
    }
    ImGui::PushFont(mono);
    const float lineH = ImGui::GetTextLineHeight() + 2.0f;
    const float charW = ImGui::CalcTextSize("NNNNNNNNNN").x / 10.0f;
    const int shown = std::min<int>((int) rp.insPile.size(), 12);
    const float countColW = ImGui::CalcTextSize("00000 reads  ").x;
    const float lenColW = countColW + ImGui::CalcTextSize("00000 bp  ").x;
    const float contentW = lenColW + (float) std::min<size_t>(maxLen, 5000) * charW + 8.0f;
    ImGui::SetNextWindowContentSize(ImVec2(contentW, (float) rp.insPile.size() * lineH));
    ImGui::BeginChild("##inspilechild", ImVec2(0, shown * lineH + ImGui::GetStyle().ScrollbarSize + 4.0f),
                      ImGuiChildFlags_None, ImGuiWindowFlags_HorizontalScrollbar | ImGuiWindowFlags_NoNav);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImU32 dim = ImGui::GetColorU32(ImGuiCol_TextDisabled);
    const ImU32 accent = ImGui::GetColorU32(ImGuiCol_CheckMark);
    const float scrollX = ImGui::GetScrollX();
    const float winW = ImGui::GetWindowWidth();
    ImGuiListClipper clipper;
    clipper.Begin((int) rp.insPile.size(), lineH);
    while (clipper.Step()) {
        for (int i = clipper.DisplayStart; i < clipper.DisplayEnd; ++i) {
            const auto& row = rp.insPile[i];
            const ImVec2 c = ImGui::GetCursorScreenPos();
            char count[24], len[24];
            std::snprintf(count, sizeof(count), "%5d %s", row.reads, row.reads == 1 ? "read" : "reads");
            std::snprintf(len, sizeof(len), "%5zu bp", row.seq.size());
            dl->AddText(ImVec2(c.x, c.y + 1.0f), row.clicked ? accent : dim, count);
            dl->AddText(ImVec2(c.x + countColW, c.y + 1.0f), row.clicked ? accent : dim, len);
            // only the bases that are on screen
            const int first = std::max(0, (int)((scrollX - lenColW) / charW));
            const int last = std::min((int) std::min<size_t>(row.seq.size(), 5000), first + (int)(winW / charW) + 2);
            char b[2] = {0, 0};
            for (int k = first; k < last; ++k) {
                b[0] = row.seq[k];
                dl->AddText(ImVec2(c.x + lenColW + (float) k * charW, c.y + 1.0f), baseColour(row.seq[k], theme), b);
            }
            ImGui::Dummy(ImVec2(contentW, lineH));
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                if (row.reads == 1) {
                    ImGui::SetTooltip("%s (%c)%s", row.qname.c_str(), row.rev ? '-' : '+', row.clicked ? "\nthe clicked read" : "");
                } else {
                    ImGui::SetTooltip("%d reads, %d forward and %d reverse%s", row.reads, row.reads - row.rev, row.rev,
                                      row.clicked ? "\nincluding the clicked read" : "");
                }
            }
        }
    }
    clipper.End();
    ImGui::EndChild();
    ImGui::PopFont();
    return command;
}

void drawImGuiInfoPopup(Manager::GwPlot* plot) {
    popupTheme = &plot->opts.theme;
        if (plot->readPopups.empty()) return;

        // Per-popup row cache keyed on popup UID.
        static std::unordered_map<int, std::vector<RowData>> rowCache;
        if (rowCache.size() > plot->readPopups.size()) {  // popups closed elsewhere, e.g. by de-selecting the read
            for (auto it = rowCache.begin(); it != rowCache.end();) {
                const bool open = std::any_of(plot->readPopups.begin(), plot->readPopups.end(),
                                              [&](const Manager::GwPlot::ReadPopup& p) { return p.uid == it->first; });
                it = open ? std::next(it) : rowCache.erase(it);
            }
        }

        auto& style = ImGui::GetStyle();
        float ms    = std::max(plot->monitorScale, 1.0f);

        // Shared row-height metrics (same for all popups since font is shared).
        float valColW     = 360.f;
        float rowContentH = ImGui::GetTextLineHeight() + style.FramePadding.y * 2;
        float scrollH_sz  = style.ScrollbarSize;
        float rowH_plain  = rowContentH + style.CellPadding.y * 2;
        float rowH_color  = rowContentH + scrollH_sz + style.CellPadding.y * 2;
        float titleH      = ImGui::GetFrameHeight();

        std::vector<int> toRemove;
        struct PendingReadPopupAction {
            Manager::GwPlot::ReadPopup popup;
            std::string command;
        };
        std::optional<PendingReadPopupAction> pendingAction;

        const int kind = Manager::GwPlot::PopupRead;
        const bool docked = plot->popupDocked[kind];
        std::vector<PopupItem> items;
        for (const auto& p : plot->readPopups) items.push_back({p.uid, readPopupLabel(p)});
        const int shownUid = docked ? shownPopupUid(plot, kind, items) : -1;

        for (size_t popupIdx = 0; popupIdx < plot->readPopups.size(); ++popupIdx) {
            auto& rp = plot->readPopups[popupIdx];
            // Build row cache once per popup.
            if (rowCache.find(rp.uid) == rowCache.end())
                rowCache[rp.uid] = parseAnsiRows(rp.ansi);
            auto& rows = rowCache[rp.uid];
            if (rows.empty()) { toRemove.push_back(rp.uid); continue; }
            if (docked && rp.uid != shownUid) continue;

            // ── Per-popup column widths and window size ───────────────────────
            float labelColW = 0;
            for (auto& row : rows) {
                float w = ImGui::CalcTextSize(row.label.c_str()).x
                        + style.FramePadding.x * 2 + 4;
                if (w > labelColW) labelColW = w;
            }
            if (docked) {  // values take the width the dock leaves
                valColW = std::max(120.0f, popupDockWidth(plot) - labelColW - style.ScrollbarSize
                                           - style.WindowPadding.x * 2 - style.CellPadding.x * 4 - 2);
            }
            // Sequence rows wrap over up to seqMaxLines lines in the monospace font
            ImFont* seqFont = plot->monoFont ? plot->monoFont : ImGui::GetFont();
            ImGui::PushFont(seqFont);
            const float seqCharW = ImGui::GetFont()->CalcTextSizeA(ImGui::GetFontSize(), FLT_MAX, 0.f, "NNNNNNNNNN").x / 10.0f;
            const float seqLineH = ImGui::GetTextLineHeight() + 2.0f;
            ImGui::PopFont();
            const int seqMaxLines = 6;
            const int seqChars = std::max(10, (int)((valColW - style.ScrollbarSize - style.FramePadding.x * 2) / seqCharW));
            auto isSeqRow = [](const RowData& r) { return r.label == "seq" || r.label == "ins"; };
            auto seqRowH = [&](const RowData& r) {
                const int lines = std::max(1, ((int)r.plainValue.size() + seqChars - 1) / seqChars);
                return std::min(lines, seqMaxLines) * seqLineH + style.FramePadding.y * 2;
            };
            float tableH = 0;
            for (auto& r : rows) {
                tableH += isSeqRow(r) ? seqRowH(r) + style.CellPadding.y * 2
                                      : r.hasColor ? rowH_color : rowH_plain;
            }
            float winW = labelColW + valColW
                       + style.ScrollbarSize
                       + style.WindowPadding.x * 2
                       + style.CellPadding.x * 2 + 2;
            int splitReadLen = 0;
            const std::vector<SplitPiece> split = splitPieces(rp.sam, splitReadLen);
            const float splitH = split.size() >= 2 ? splitMapHeight(split.size()) + style.ItemSpacing.y : 0.0f;
            float winH = titleH + style.WindowPadding.y * 2 + tableH + splitH;
            if (!rp.insPile.empty()) {
                ImGui::PushFont(seqFont);
                winH += insPileHeight(rp, ImGui::GetTextLineHeight() + 2.0f) + style.ItemSpacing.y;
                ImGui::PopFont();
            }

            if (docked) {
                placeDockedPopup(plot, kind, rp.uid);
            } else {
                ImGui::SetNextWindowPos(besideClick(plot, rp.x, rp.y, ImVec2(winW, winH)), ImGuiCond_Appearing);
                ImGui::SetNextWindowSize(ImVec2(winW, winH), ImGuiCond_Appearing);
                ImGui::SetNextWindowSizeConstraints(ImVec2(300, 100), ImVec2(FLT_MAX, FLT_MAX));
            }

            bool windowOpen = true;
            ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing
                                   | ImGuiWindowFlags_NoNav;

            std::string winTitle = docked ? popupGroupTitle(kind) : "Read info##readpopup" + std::to_string(rp.uid);
            beginInfoPopup(plot, kind, docked, winTitle.c_str(), &windowOpen, flags);
            closeOnEscape(&windowOpen);

            // ── Read action buttons in title bar ──────────────────────────────
            {
                float titleBarH = ImGui::GetFrameHeight();
                float iconSide  = titleBarH - 6.0f;
                ImVec2 winPos   = ImGui::GetWindowPos();
                float  winWidth = ImGui::GetWindowWidth();
                float rightInset = 2.0f;
                float topInset = 3.0f;
                float slotWidth = titleBarH * 0.95f;
                PopupTitleIconClip titleIconClip;
                ImDrawList* fgDl = titleIconClip.drawList;
                ImVec2 mp  = ImGui::GetIO().MousePos;

                float titleIconStroke = iconStrokeThickness(ms);
                auto drawTitleIconButton = [&](const char* tooltip,
                                               int slotFromRight,
                                               const auto& iconDrawer) {
                    float minX = winPos.x + winWidth - titleBarH - rightInset - slotWidth * slotFromRight;
                    ImVec2 iconMin(minX, winPos.y + topInset);
                    ImVec2 iconMax(iconMin.x + iconSide, iconMin.y + iconSide);
                    bool hov = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem) && mp.x >= iconMin.x && mp.x <= iconMax.x
                            && mp.y >= iconMin.y && mp.y <= iconMax.y;
                    if (hov) {
                        fgDl->AddRectFilled(iconMin, iconMax,
                                            ImGui::GetColorU32(ImGuiCol_ButtonHovered),
                                            style.FrameRounding);
                        ImGui::SetTooltip("%s", tooltip);
                    }
                    ImU32 col = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                    : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
                    iconDrawer(fgDl, iconMin, iconMax, col, titleIconStroke);
                    return hov && ImGui::IsMouseClicked(0);
                };

                if (drawTitleIconButton("Go to mate", 4, drawArrowRightIcon)) {
                    pendingAction = PendingReadPopupAction{rp, "mate"};
                }

                if (!plot->remoteCommand && drawTitleIconButton("Add mate", 3, drawPlusIcon)) {
                    pendingAction = PendingReadPopupAction{rp, "mate add"};
                }

                if (drawTitleIconButton("Find reads", 2, drawMagnifyIcon)) {
                    if (!rp.qname.empty()) {
                        pendingAction = PendingReadPopupAction{rp, "find " + rp.qname};
                    } else {
                        pendingAction = PendingReadPopupAction{rp, "find"};
                    }
                }

                if (drawTitleIconButton("Copy as SAM", 1, drawClipboardIcon) && !rp.sam.empty()) {
                    ImGui::SetClipboardText(rp.sam.c_str());
                }
            }
            const bool closeAll = drawPopupGroupControls(plot, kind, docked, 4, items, rp.uid);

            if (split.size() >= 2) {
                const int row = drawSplitMap(split, splitReadLen, ImGui::GetContentRegionAvail().x, plot->regions);
                if (row >= 0) {
                    const SplitPiece& pc = split[row];
                    if (plot->remoteCommand) {
                        const long long padBp = std::max(50LL, (long long) pc.refLen / 5);
                        plot->remoteCommand("goto " + pc.chrom + ":" + std::to_string(std::max(1LL, pc.pos - padBp)) + "-"
                                            + std::to_string(pc.pos + pc.refLen + padBp));
                    } else {
                        // Keeps the sort, filters and the other regions; a place visited before comes back as it was left
                        plot->jumpToAlignment(rp.regionSelection >= 0 ? rp.regionSelection : plot->regionSelection, pc.chrom, pc.pos, pc.refLen, rp.qname);
                    }
                }
            }

            // ── Two-column table: label button | value ────────────────────────
            ImGuiTableFlags tflags = ImGuiTableFlags_SizingFixedFit
                                   | ImGuiTableFlags_BordersInnerV;
            if (ImGui::BeginTable("##rtable", 2, tflags)) {
                ImGui::TableSetupColumn("##lbl", ImGuiTableColumnFlags_WidthFixed, labelColW);
                ImGui::TableSetupColumn("##val", ImGuiTableColumnFlags_WidthFixed, valColW);

                for (size_t i = 0; i < rows.size(); ++i) {
                    auto& row = rows[i];
                    ImGui::TableNextRow();

                    // Column 0: transparent button — click copies value to clipboard.
                    // Shift cursor down by FramePadding.y so the SmallButton text
                    // (which uses FramePadding.y = 0) aligns with InputText text.
                    ImGui::TableSetColumnIndex(0);
                    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + style.FramePadding.y);
                    ImGui::PushID(rp.uid * 10000 + (int)i);
                    ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0, 0, 0, 0));
                    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.4f, 0.4f, 0.4f, 0.2f));
                    ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.4f, 0.4f, 0.4f, 0.4f));
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                    if (ImGui::SmallButton(row.label.c_str())) {
                        if (row.label == "seq" || row.label == "ins") {
                            std::string seq;
                            seq.reserve(row.plainValue.size());
                            for (unsigned char c : row.plainValue) {
                                char u = (char)std::toupper(c);
                                if (u=='A'||u=='T'||u=='C'||u=='G'||u=='N') seq += u;
                            }
                            ImGui::SetClipboardText(seq.c_str());
                        } else {
                            ImGui::SetClipboardText(row.plainValue.c_str());
                        }
                    }
                    ImGui::PopStyleColor(3);
                    ImGui::PopStyleVar();
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                        if (row.label == "seq") ImGui::SetTooltip("Copy the sequence shown around the click (bases only)");
                        else if (row.label == "ins") ImGui::SetTooltip("Copy the insertion sequence");
                        else ImGui::SetTooltip("Copy %s", row.label.c_str());
                    }
                    ImGui::PopID();

                    // Column 1: value
                    ImGui::TableSetColumnIndex(1);
                    char inputId[64];
                    std::snprintf(inputId, sizeof(inputId), "##iv%d_%zu", rp.uid, i);
                    if (isSeqRow(row)) {
                        if (row.wrapChars != seqChars) {
                            row.wrapped = wrapAnsiText(row.ansiValue, seqChars);
                            row.wrapChars = seqChars;
                            row.scrollToHighlight = true;
                        }
                        const int numLines = (int)row.wrapped.size();
                        char childId[72];
                        std::snprintf(childId, sizeof(childId), "##seqchild%d_%zu", rp.uid, i);
                        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(style.FramePadding.x, style.FramePadding.y));
                        ImGui::BeginChild(childId, ImVec2(valColW, seqRowH(row)), ImGuiChildFlags_AlwaysUseWindowPadding,
                                          ImGuiWindowFlags_NoNav);
                        ImGui::PopStyleVar();
                        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
                        ImGui::PushFont(seqFont);
                        if (row.scrollToHighlight) {  // start with the clicked base in view
                            row.scrollToHighlight = false;
                            for (int li = 0; li < numLines; ++li) {
                                if (row.wrapped[li].find("\033[7m") != std::string::npos) {
                                    ImGui::SetScrollY(std::max(0.0f, (li - seqMaxLines / 2 + 1) * seqLineH));
                                    break;
                                }
                            }
                        }
                        const ImVec2 childPos = ImGui::GetWindowPos();
                        const ImVec2 childMax(childPos.x + ImGui::GetWindowWidth(), childPos.y + ImGui::GetWindowHeight());
                        ImGuiListClipper clipper;
                        clipper.Begin(numLines, seqLineH);
                        while (clipper.Step()) {
                            for (int li = clipper.DisplayStart; li < clipper.DisplayEnd; ++li) {
                                const ImVec2 cursor = ImGui::GetCursorScreenPos();
                                drawAnsiTextAtPos(ImGui::GetWindowDrawList(), ImVec2(cursor.x, cursor.y + 1.0f),
                                                  row.wrapped[li], childPos, childMax);
                                ImGui::Dummy(ImVec2(seqChars * seqCharW, seqLineH));
                                // An insertion, written [n:BASES], opens or closes as a gap in the view
                                if (row.label == "seq" && !rp.seqInsPositions.empty() && !plot->remoteCommand &&
                                        ImGui::IsItemHovered()) {
                                    size_t ci = 0;
                                    for (int k = 0; k < li; ++k) ci += visibleLength(row.wrapped[k]);
                                    const float dx = ImGui::GetIO().MousePos.x - cursor.x;
                                    const int col = (int)(dx / seqCharW);
                                    if (col >= 0 && col < (int)visibleLength(row.wrapped[li])) {
                                        int insLen = 0;
                                        const int tok = seqInsertionTokenAt(row.plainValue, ci + (size_t)col, insLen);
                                        if (tok >= 0 && tok < (int)rp.seqInsPositions.size() &&
                                                insertionHover(plot, rp.chrom, rp.seqInsPositions[tok], insLen)) {
                                            pendingAction = PendingReadPopupAction{rp, expandCommand(rp.chrom, rp.seqInsPositions[tok])};
                                        }
                                    }
                                }
                            }
                        }
                        clipper.End();
                        ImGui::PopFont();
                        ImGui::PopStyleVar();
                        ImGui::EndChild();
                    } else if (row.hasColor) {
                        char childId[72];
                        std::snprintf(childId, sizeof(childId), "##colorchild%d_%zu", rp.uid, i);
                        ImVec2 childSz(valColW, rowContentH + scrollH_sz);
                        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
                        ImGui::BeginChild(childId, childSz, ImGuiChildFlags_None,
                                          ImGuiWindowFlags_HorizontalScrollbar
                                          | ImGuiWindowFlags_NoScrollWithMouse);
                        ImGui::PopStyleVar();

                        ImVec2 cellScreen  = ImGui::GetCursorScreenPos();
                        ImVec2 childWinPos = ImGui::GetWindowPos();
                        ImVec2 clipMin(childWinPos.x, childWinPos.y);
                        ImVec2 clipMax(childWinPos.x + valColW, childWinPos.y + rowContentH);
                        ImVec2 textOrigin(cellScreen.x + style.FramePadding.x,
                                          cellScreen.y + style.FramePadding.y);
                        drawAnsiTextAtPos(ImGui::GetWindowDrawList(),
                                          textOrigin, row.ansiValue, clipMin, clipMax);

                        ImFont* font      = ImGui::GetFont();
                        float   fontSize  = ImGui::GetFontSize();
                        const char* bufB  = row.inputBuf.data();
                        const char* bufE  = bufB + row.inputBuf.size() - 1;
                        float textPixelW  = font->CalcTextSizeA(fontSize, FLT_MAX, 0.0f,
                                                                 bufB, bufE).x
                                            + style.FramePadding.x * 2 + 2.0f;
                        ImGui::SetNextItemWidth(textPixelW);
                        ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
                        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                        ImGui::PushStyleColor(ImGuiCol_Text,    ImVec4(0, 0, 0, 0));
                        ImGui::InputText(inputId,
                                         row.inputBuf.data(), row.inputBuf.size(),
                                         ImGuiInputTextFlags_ReadOnly);
                        ImGui::PopStyleColor(2);
                        ImGui::PopStyleVar();
                        // An I operation opens or closes that insertion as a gap in the view
                        if (row.label == "cigar" && !plot->remoteCommand && !rp.chrom.empty() && ImGui::IsItemHovered()) {
                            const size_t ci = charIndexAt(font, fontSize, row.plainValue,
                                                          ImGui::GetIO().MousePos.x - textOrigin.x);
                            int insPos, insLen;
                            if (cigarInsertionAt(row.plainValue, ci, samCigarOps(rp.sam), insPos, insLen) &&
                                    insertionHover(plot, rp.chrom, insPos, insLen)) {
                                pendingAction = PendingReadPopupAction{rp, expandCommand(rp.chrom, insPos)};
                            }
                        }
                        ImGui::EndChild();
                    } else {
                        ImGui::SetNextItemWidth(valColW);
                        ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
                        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                        ImGui::InputText(inputId,
                                         row.inputBuf.data(), row.inputBuf.size(),
                                         ImGuiInputTextFlags_ReadOnly);
                        ImGui::PopStyleColor();
                        ImGui::PopStyleVar();
                        if (row.label == "flag" && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                            drawSamFlagTooltip(row.plainValue);
                        }
                    }
                }
                ImGui::EndTable();
            }
            {
                const std::string pileCommand = drawInsertionPile(plot, rp, seqFont, plot->opts.theme);
                if (!pileCommand.empty()) pendingAction = PendingReadPopupAction{rp, pileCommand};
            }

            if (docked) plot->popupDockWant[kind] = winH + popupGroupControlsH();
            ImGui::End();

            if (!windowOpen) {
                toRemove.push_back(rp.uid);
                rowCache.erase(rp.uid);
            }
            if (closeAll) {
                for (const auto& it : items) { toRemove.push_back(it.uid); rowCache.erase(it.uid); }
            }
        }

        // Remove closed popups.
        if (!toRemove.empty()) {
            plot->readPopups.erase(
                std::remove_if(plot->readPopups.begin(), plot->readPopups.end(),
                               [&](const Manager::GwPlot::ReadPopup& p) {
                                   return std::find(toRemove.begin(), toRemove.end(),
                                                    p.uid) != toRemove.end();
                               }),
                plot->readPopups.end());
        }

        if (pendingAction.has_value()) {
            execReadPopupCommand(plot, pendingAction->popup, pendingAction->command, plot->redraw);
        }
    }

// ─────────────────────────────────────────────────────────────────────────────
// Coverage popup
// ─────────────────────────────────────────────────────────────────────────────

// Parse key:value integers from the plain-text coverage line.
    // e.g. "Coverage    45      A:20  T:3    Pos  1,234,567" → returns value for key
    static int parseCovInt(const std::string& plain, const std::string& key) {
        size_t p = plain.find(key);
        if (p == std::string::npos) return 0;
        p += key.size();
        while (p < plain.size() && plain[p] == ' ') ++p;
        int v = 0;
        while (p < plain.size() && std::isdigit((unsigned char)plain[p]))
            v = v * 10 + (plain[p++] - '0');
        return v;
    }

    void drawImGuiCovPopup(Manager::GwPlot* plot) {
    popupTheme = &plot->opts.theme;
        if (plot->covPopups.empty()) return;

        ImFont* font     = ImGui::GetFont();
        float   fontSize = ImGui::GetFontSize();
        auto&   style    = ImGui::GetStyle();
        auto&   io       = ImGui::GetIO();

        auto textW = [&](const char* s) {
            return font->CalcTextSizeA(fontSize, FLT_MAX, 0.f, s).x;
        };
        auto valW = [&](int v) {
            std::string sv = std::to_string(v);
            return font->CalcTextSizeA(fontSize, FLT_MAX, 0.f,
                                       sv.c_str(), sv.c_str() + sv.size()).x;
        };
        float minW = textW("000");  // 3-char floor

        // Base counts in the theme's base colours
        const ImVec4 covText = ImGui::GetStyleColorVec4(ImGuiCol_Text);
        const ImVec4 clrA = themeTextColor(plot->opts.theme.fcA, covText);
        const ImVec4 clrT = themeTextColor(plot->opts.theme.fcT, covText);
        const ImVec4 clrC = themeTextColor(plot->opts.theme.fcC, covText);
        const ImVec4 clrG = themeTextColor(plot->opts.theme.fcG, covText);

        const float kWinPad = 3.f;
        float lineH  = ImGui::GetTextLineHeight();
        float cpy2   = style.CellPadding.y * 2.f;
        float tableH = (lineH + cpy2) * 2.f;
        float titleH = ImGui::GetFrameHeight();

        std::vector<int> toRemove;

        const int kind = Manager::GwPlot::PopupCoverage;
        const bool docked = plot->popupDocked[kind];
        std::vector<PopupItem> items;
        for (const auto& p : plot->covPopups) items.push_back({p.uid, p.chromPos});
        const int shownUid = docked ? shownPopupUid(plot, kind, items) : -1;

        for (auto& cp : plot->covPopups) {
            if (docked && cp.uid != shownUid) continue;
            // ── Parse the captured coverage line ─────────────────────────────
            std::string plain = stripAnsiCodes(cp.ansi);
            size_t s0 = 0;
            while (s0 < plain.size() && (plain[s0] == '\r' || plain[s0] == '\n')) ++s0;
            if (s0) plain.erase(0, s0);

            int totCov = parseCovInt(plain, "Coverage    ");
            int mA     = parseCovInt(plain, "A:");
            int mT     = parseCovInt(plain, "T:");
            int mC     = parseCovInt(plain, "C:");
            int mG     = parseCovInt(plain, "G:");

            // ── Clipboard text ────────────────────────────────────────────────
            std::string clipText = std::to_string(totCov) + "\t"
                                 + std::to_string(mA)     + "\t"
                                 + std::to_string(mT)     + "\t"
                                 + std::to_string(mC)     + "\t"
                                 + std::to_string(mG)     + "\t"
                                 + cp.chromPos;

            // ── Per-column widths: max(3-char min, header, value) + padding ──
            float cpx2 = style.CellPadding.x * 2.f;
            auto colW = [&](int val, const char* hdr) -> float {
                return std::max({minW, valW(val), textW(hdr)}) + cpx2;
            };
            float wCov = colW(totCov, "Cov");
            float wA   = colW(mA,     "A");
            float wT   = colW(mT,     "T");
            float wC   = colW(mC,     "C");
            float wG   = colW(mG,     "G");

            // 4 inner separators + window border on each side
            float tableW = wCov + wA + wT + wC + wG + 4.f;
            // room in the title bar for the copy and dock buttons beside the close button
            float winW   = std::max(tableW + kWinPad * 2.f + style.WindowBorderSize * 2.f + 30.f,
                                    textW(cp.chromPos.c_str()) + titleH * 4.f);
            float winH   = titleH + tableH + kWinPad * 2.f;

            // ── Position near click, clamped to screen ────────────────────────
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

            // ── Clipboard icon in the title bar ───────────────────────────────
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
                    ImGui::SetTooltip("Copy coverage data");
                }
                ImU32 iconCol = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                    : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
                drawClipboardIcon(fgDl, iconMin, iconMax, iconCol,
                                  iconStrokeThickness(plot->monitorScale));

                if (hov && ImGui::IsMouseClicked(0))
                    ImGui::SetClipboardText(clipText.c_str());
            }
            const bool closeAll = drawPopupGroupControls(plot, kind, docked, 1, items, cp.uid);

            // ── Compact 2-row table: header + counts ─────────────────────────
            ImGuiTableFlags tflags = ImGuiTableFlags_SizingFixedFit
                                   | ImGuiTableFlags_BordersInnerV;
            ImGui::PushStyleColor(ImGuiCol_TableHeaderBg, ImVec4(0, 0, 0, 0));
            if (ImGui::BeginTable("##covtable", 5, tflags)) {
                ImGui::TableSetupColumn("Cov", ImGuiTableColumnFlags_WidthFixed, wCov);
                ImGui::TableSetupColumn("A",   ImGuiTableColumnFlags_WidthFixed, wA);
                ImGui::TableSetupColumn("T",   ImGuiTableColumnFlags_WidthFixed, wT);
                ImGui::TableSetupColumn("C",   ImGuiTableColumnFlags_WidthFixed, wC);
                ImGui::TableSetupColumn("G",   ImGuiTableColumnFlags_WidthFixed, wG);
                ImGui::TableHeadersRow();
                ImGui::PopStyleColor();  // TableHeaderBg

                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0); ImGui::Text("%d", totCov);
                ImGui::TableSetColumnIndex(1); ImGui::TextColored(clrA, "%d", mA);
                ImGui::TableSetColumnIndex(2); ImGui::TextColored(clrT, "%d", mT);
                ImGui::TableSetColumnIndex(3); ImGui::TextColored(clrC, "%d", mC);
                ImGui::TableSetColumnIndex(4); ImGui::TextColored(clrG, "%d", mG);

                ImGui::EndTable();
            } else {
                ImGui::PopStyleColor();
            }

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
    }

// ─────────────────────────────────────────────────────────────────────────────
// Track popup
// ─────────────────────────────────────────────────────────────────────────────

    // The "Feature data" of a track popup: the source lines of the clicked feature (a
    // GFF transcript's exon/CDS/UTR lines, or a BED line), split into columns. Values
    // that are identical on every line are listed once, as `shared`, so each row only
    // shows what differs between lines.
    struct FeatureDataView {
        std::vector<std::pair<std::string, std::string>> shared;  // name, value
        std::vector<std::string> sharedTips;                      // optional hover text per shared row
        std::vector<std::string> header;                          // names of the per-line columns
        std::vector<std::string> headerTips;                      // optional hover text per column
        std::vector<std::vector<std::string>> cells;              // per line, per column
        std::vector<int> starts, ends;                            // 0-based half-open; -1 = unknown
        int clicked{-1};                                          // line under the click
        // VCF/BCF records are drawn like the Variant details panel: `shared` holds the fixed
        // columns then, from infoStart, the INFO keys; FORMAT values are shown for one sample.
        bool vcf{false};
        size_t infoStart{0};
        std::vector<std::string> formatKeys, formatTips;
        std::vector<std::vector<std::string>> sampleValues;      // per sample, per FORMAT key
    };

    // bigBed records: one key/value row per field (named from the file's autoSql schema,
    // descriptions as tooltips), and the comma-separated block columns turned into an exon
    // table whose rows pan the view. Empty and "none" values are left out.
    static FeatureDataView parseBigBedData(const Manager::GwPlot::TrackPopup& tp) {
        FeatureDataView v;
        std::string line;
        for (size_t pos = 0; pos < tp.details.size();) {
            size_t nl = tp.details.find('\n', pos);
            if (nl == std::string::npos) nl = tp.details.size();
            line = tp.details.substr(pos, nl - pos);
            while (!line.empty() && line.back() == '\r') line.pop_back();
            pos = nl + 1;
            if (!line.empty() && line[0] != '#') break;
        }
        std::vector<std::string> cols;
        Utils::split(line, '\t', cols);
        if (cols.size() < 3) return v;

        static const char* bedNames[] = {"chrom", "chromStart", "chromEnd", "name", "score", "strand",
                                         "thickStart", "thickEnd", "itemRgb", "blockCount",
                                         "blockSizes", "chromStarts"};
        const bool haveSchema = tp.fieldNames.size() >= 3;
        auto colName = [&](size_t c) -> std::string {
            if (haveSchema && c < tp.fieldNames.size()) return tp.fieldNames[c];
            if (!haveSchema && c < 12) return bedNames[c];
            return "col" + std::to_string(c + 1);
        };
        auto colDesc = [&](size_t c) -> std::string {
            return (haveSchema && c < tp.fieldDescs.size()) ? tp.fieldDescs[c] : std::string();
        };
        auto findCol = [&](std::initializer_list<const char*> names) -> int {
            for (size_t c = 0; c < cols.size(); ++c) {
                std::string n = colName(c);
                for (const char* want : names) if (n == want) return (int)c;
            }
            return -1;
        };
        auto toInt = [](const std::string& s, long& out) {
            if (s.empty()) return false;
            char* end = nullptr;
            out = std::strtol(s.c_str(), &end, 10);
            return *end == '\0';
        };
        auto splitList = [](const std::string& s) {
            std::vector<std::string> out;
            Utils::split(s, ',', out);
            while (!out.empty() && out.back().empty()) out.pop_back();
            return out;
        };

        long fStart = 0;
        toInt(cols[1], fStart);
        const int iStrand = findCol({"strand"});
        const int iThickS = findCol({"thickStart"}), iThickE = findCol({"thickEnd"});
        const int iRgb = findCol({"itemRgb", "reserved"});
        const int iCount = findCol({"blockCount"});
        const int iSizes = findCol({"blockSizes"});
        const int iStarts = findCol({"chromStarts", "blockStarts"});
        const int iFrames = findCol({"exonFrames"});
        const bool minus = iStrand >= 0 && cols[iStrand] == "-";

        long thickS = -1, thickE = -1;
        if (iThickS >= 0 && iThickE >= 0 && toInt(cols[iThickS], thickS) && toInt(cols[iThickE], thickE)
                && thickE <= thickS) {
            thickS = thickE = -1;  // no coding region
        }

        auto add = [&](const std::string& k, const std::string& val, const std::string& tip) {
            v.shared.emplace_back(k, val);
            v.sharedTips.push_back(tip);
        };
        for (size_t c = 3; c < cols.size(); ++c) {
            const int ci = (int)c;
            // strand is already in the summary rows above (the summary ID is the gene name
            // when there is one, so the name column stays); block columns go in the exon table
            if (ci == iStrand) continue;
            if (ci == iThickE || ci == iSizes || ci == iStarts || ci == iFrames || ci == iCount) continue;
            const std::string& val = cols[c];
            if (val.empty() || val == "none" || val == ".") continue;
            if (ci == iThickS) {
                if (thickS >= 0)
                    add("coding", std::to_string(thickS) + "-" + std::to_string(thickE) + "  ("
                        + std::to_string(thickE - thickS) + " bp)", "thickStart-thickEnd: the coding (thick) part");
                else
                    add("coding", "none", "thickStart equals thickEnd: no coding (thick) part");
                continue;
            }
            if (ci == iRgb) {
                long rgb;
                if (val.find(',') == std::string::npos && toInt(val, rgb) && rgb > 0) {
                    add("colour", std::to_string((rgb >> 16) & 255) + "," + std::to_string((rgb >> 8) & 255)
                        + "," + std::to_string(rgb & 255), colDesc(c));
                } else if (val != "0") {
                    add("colour", val, colDesc(c));
                }
                continue;
            }
            std::string shown = val;
            if (shown.find(',') != std::string::npos) {  // lists read better with spaces
                auto items = splitList(shown);
                shown.clear();
                for (auto& it : items) { if (!shown.empty()) shown += ", "; shown += it; }
            }
            add(colName(c), shown, colDesc(c));
        }

        // Exon table from blockSizes/chromStarts (relative to chromStart)
        if (iSizes < 0 || iStarts < 0) return v;
        auto sizes = splitList(cols[iSizes]);
        auto starts = splitList(cols[iStarts]);
        if (sizes.empty() || sizes.size() != starts.size()) return v;
        std::vector<std::string> frames;
        if (iFrames >= 0) frames = splitList(cols[iFrames]);
        const bool showFrames = frames.size() == sizes.size()
            && std::any_of(frames.begin(), frames.end(), [](const std::string& f) { return f != "-1"; });
        const size_t n = sizes.size();
        v.header = {minus ? "exon (-)" : "exon", "start", "end", "length"};
        if (thickS >= 0) v.header.push_back("part");
        if (showFrames) v.header.push_back("frame");
        for (size_t i = 0; i < n; ++i) {
            long rel, len;
            if (!toInt(starts[i], rel) || !toInt(sizes[i], len)) { v = {}; return v; }
            long s = fStart + rel, e = s + len;
            std::vector<std::string> row;
            row.push_back(std::to_string(minus ? n - i : i + 1));  // numbered in transcription order
            row.push_back(std::to_string(s));
            row.push_back(std::to_string(e));
            row.push_back(std::to_string(len));
            if (thickS >= 0) {
                if (e <= thickS || s >= thickE) row.push_back("UTR");
                else if (s >= thickS && e <= thickE) row.push_back("CDS");
                else row.push_back("CDS+UTR");
            }
            if (showFrames) row.push_back(frames[i]);
            v.cells.push_back(std::move(row));
            v.starts.push_back((int)s);
            v.ends.push_back((int)e);
            if (cols[0] == tp.chrom && s <= tp.clickPos && tp.clickPos < e) v.clicked = (int)i;
        }
        return v;
    }

    // The non-comment lines of a popup's feature data, split into tab-separated columns
    static std::vector<std::vector<std::string>> featureDataLines(const std::string& details) {
        std::vector<std::vector<std::string>> lines;
        for (size_t pos = 0; pos < details.size();) {
            size_t nl = details.find('\n', pos);
            if (nl == std::string::npos) nl = details.size();
            std::string line = details.substr(pos, nl - pos);
            while (!line.empty() && line.back() == '\r') line.pop_back();
            pos = nl + 1;
            if (line.empty() || line[0] == '#') continue;
            std::vector<std::string> cols;
            Utils::split(line, '\t', cols);
            lines.push_back(std::move(cols));
        }
        return lines;
    }

    // Long values (inserted sequence, long lists) are cut for display; Copy gives the full record
    static std::string shortenValue(const std::string& s, size_t maxLen = 72) {
        if (s.size() <= maxLen) return s;
        return s.substr(0, maxLen) + "... (" + std::to_string(s.size()) + " chars)";
    }

    static std::string spaceCommas(const std::string& s) {
        std::string out;
        out.reserve(s.size() + 8);
        for (char c : s) {
            out += c;
            if (c == ',') out += ' ';
        }
        return out;
    }

    // VCF/BCF records: the fixed columns, one row per INFO key (header descriptions as
    // tooltips) and the FORMAT values of each sample, shown one sample at a time.
    static FeatureDataView parseVcfData(const Manager::GwPlot::TrackPopup& tp) {
        FeatureDataView v;
        auto lines = featureDataLines(tp.details);
        if (lines.empty() || lines[0].size() < 8) return v;
        const std::vector<std::string>& cols = lines[0];
        v.vcf = true;
        auto describe = [&](const std::string& name) -> std::string {
            for (size_t i = 0; i < tp.fieldNames.size() && i < tp.fieldDescs.size(); ++i)
                if (tp.fieldNames[i] == name) return tp.fieldDescs[i];
            return {};
        };
        auto add = [&](const std::string& k, const std::string& val, const std::string& tip) {
            v.shared.emplace_back(k, val);
            v.sharedTips.push_back(tip);
        };
        add("POS", cols[1], "1-based position of the first reference base");
        add("REF", cols[3], "");
        add("ALT", spaceCommas(cols[4]), "");
        if (cols[5] != ".") add("QUAL", cols[5], "Phred-scaled quality of the ALT assertion");
        if (cols[6] != ".") add("FILTER", cols[6], "");
        v.infoStart = v.shared.size();
        if (cols[7] != ".") {
            std::vector<std::string> items;
            Utils::split(cols[7], ';', items);
            for (const std::string& item : items) {
                if (item.empty()) continue;
                const size_t eq = item.find('=');
                const std::string key = item.substr(0, eq);
                // a flag has no value
                add(key, eq == std::string::npos ? "yes" : spaceCommas(item.substr(eq + 1)), describe("INFO/" + key));
            }
        }
        if (cols.size() < 10) return v;
        Utils::split(cols[8], ':', v.formatKeys);
        for (const std::string& k : v.formatKeys) v.formatTips.push_back(describe("FORMAT/" + k));
        for (size_t c = 9; c < cols.size(); ++c) {
            std::vector<std::string> vals;
            Utils::split(cols[c], ':', vals);
            for (auto& val : vals) val = spaceCommas(val);
            vals.resize(v.formatKeys.size(), ".");
            v.sampleValues.push_back(std::move(vals));
        }
        return v;
    }

    // A VCF/BCF record laid out like the Variant details panel: field | value rows (click a
    // field name to copy its value), an INFO section, and a FORMAT section whose drop-down
    // picks the sample. Values too long for the column are clipped and shown in full on hover.
    static float drawVcfFeatureData(Manager::GwPlot::TrackPopup& tp, const FeatureDataView& fd) {
        auto& style = ImGui::GetStyle();
        float keyW = ImGui::CalcTextSize("FORMAT").x, valW = 0;
        for (auto& kv : fd.shared) {
            keyW = std::max(keyW, ImGui::CalcTextSize(kv.first.c_str()).x);
            valW = std::max(valW, ImGui::CalcTextSize(kv.second.c_str()).x);
        }
        for (auto& k : fd.formatKeys) keyW = std::max(keyW, ImGui::CalcTextSize(k.c_str()).x);
        for (auto& vals : fd.sampleValues)
            for (auto& val : vals) valW = std::max(valW, ImGui::CalcTextSize(val.c_str()).x);
        for (auto& name : tp.sampleNames)
            valW = std::max(valW, ImGui::CalcTextSize(name.c_str()).x + ImGui::GetFrameHeight() + style.FramePadding.x * 2);
        keyW += style.FramePadding.x * 2;
        valW = std::clamp(valW + style.FramePadding.x * 2, 150.0f, 260.0f);
        const float needW = keyW + valW + style.CellPadding.x * 4;
        if (!ImGui::BeginTable("##fd_vcf", 2, ImGuiTableFlags_SizingFixedFit)) return needW;
        ImGui::TableSetupColumn("##k", ImGuiTableColumnFlags_WidthFixed, keyW);
        ImGui::TableSetupColumn("##v", ImGuiTableColumnFlags_WidthFixed, valW);
        int rowId = 0;
        auto row = [&](const std::string& key, const std::string& val, const std::string& tip) {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::PushID(rowId++);
            if (ImGui::Selectable(key.c_str(), false, 0, ImVec2(keyW, 0)))
                ImGui::SetClipboardText(val.c_str());
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                ImGui::BeginTooltip();
                ImGui::PushTextWrapPos(ImGui::GetFontSize() * 24);
                if (!tip.empty()) ImGui::TextUnformatted(tip.c_str());
                ImGui::TextDisabled("Click to copy %s", key.c_str());
                ImGui::PopTextWrapPos();
                ImGui::EndTooltip();
            }
            ImGui::PopID();
            ImGui::TableSetColumnIndex(1);
            ImGui::TextUnformatted(val.c_str());
            if (ImGui::CalcTextSize(val.c_str()).x > valW && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                ImGui::BeginTooltip();
                ImGui::PushTextWrapPos(ImGui::GetFontSize() * 30);
                // very long values (inserted sequence) are cut here too; Copy gives all of it
                ImGui::TextUnformatted(shortenValue(val, 600).c_str());
                ImGui::PopTextWrapPos();
                ImGui::EndTooltip();
            }
        };
        auto section = [&](const char* name) {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::TextDisabled("%s", name);
            ImGui::TableSetColumnIndex(1);
        };
        for (size_t i = 0; i < fd.shared.size(); ++i) {
            if (i == fd.infoStart) section("INFO");
            row(fd.shared[i].first, fd.shared[i].second, i < fd.sharedTips.size() ? fd.sharedTips[i] : std::string());
        }
        if (!fd.formatKeys.empty() && !fd.sampleValues.empty()) {
            const int nSamples = (int)fd.sampleValues.size();
            tp.sampleIdx = std::clamp(tp.sampleIdx, 0, nSamples - 1);
            auto sampleName = [&](int i) {
                return i < (int)tp.sampleNames.size() ? tp.sampleNames[i] : "sample " + std::to_string(i + 1);
            };
            section("FORMAT");
            ImGui::SetNextItemWidth(valW);
            if (ImGui::BeginCombo("##sample", sampleName(tp.sampleIdx).c_str())) {
                for (int i = 0; i < nSamples; ++i) {
                    ImGui::PushID(i);
                    if (ImGui::Selectable(sampleName(i).c_str(), tp.sampleIdx == i)) tp.sampleIdx = i;
                    ImGui::PopID();
                }
                ImGui::EndCombo();
            }
            const auto& vals = fd.sampleValues[tp.sampleIdx];
            for (size_t k = 0; k < fd.formatKeys.size(); ++k)
                row(fd.formatKeys[k], k < vals.size() ? vals[k] : ".", k < fd.formatTips.size() ? fd.formatTips[k] : std::string());
        }
        ImGui::EndTable();
        return needW;
    }

    // GFF3/GTF: the source lines of a feature (one, or a transcript's exon/CDS/UTR lines).
    // Columns and attributes with the same value on every line are listed once as key/value
    // rows; the rest become one table column each, so every attribute has its own cell.
    static FeatureDataView parseGffData(const Manager::GwPlot::TrackPopup& tp) {
        FeatureDataView v;
        auto lines = featureDataLines(tp.details);
        lines.erase(std::remove_if(lines.begin(), lines.end(),
                                   [](const std::vector<std::string>& l) { return l.size() < 8; }), lines.end());
        if (lines.empty()) return v;
        const size_t n = lines.size();

        // attributes: "key=value;..." (GFF3, %XX escapes) or "key \"value\"; ..." (GTF)
        typedef std::vector<std::pair<std::string, std::string>> Attrs;
        auto parseAttrs = [](const std::string& s) {
            Attrs out;
            size_t p = 0;
            while (p < s.size()) {
                size_t q = p;
                bool quoted = false;
                while (q < s.size() && (quoted || s[q] != ';')) { if (s[q] == '"') quoted = !quoted; ++q; }
                std::string a = s.substr(p, q - p);
                p = q + 1;
                const size_t b = a.find_first_not_of(' '), e = a.find_last_not_of(' ');
                if (b == std::string::npos) continue;
                a = a.substr(b, e - b + 1);
                const size_t sep = a.find_first_of("= ");
                std::string key = a.substr(0, sep), val;
                if (sep != std::string::npos) {
                    val = a.substr(sep + 1);
                    if (val.size() >= 2 && val.front() == '"' && val.back() == '"') val = val.substr(1, val.size() - 2);
                    if (a[sep] == '=') {
                        std::string dec;
                        for (size_t i = 0; i < val.size(); ++i) {
                            if (val[i] == '%' && i + 2 < val.size() && std::isxdigit((unsigned char)val[i + 1])
                                    && std::isxdigit((unsigned char)val[i + 2])) {
                                dec += (char)std::strtol(val.substr(i + 1, 2).c_str(), nullptr, 16);
                                i += 2;
                            } else dec += val[i];
                        }
                        val = spaceCommas(dec);
                    }
                }
                auto it = std::find_if(out.begin(), out.end(), [&](const auto& kv) { return kv.first == key; });
                if (it != out.end()) it->second += ", " + val;  // repeated GTF keys such as tag
                else out.emplace_back(std::move(key), std::move(val));
            }
            return out;
        };
        std::vector<Attrs> attrs(n);
        for (size_t i = 0; i < n; ++i)
            if (lines[i].size() > 8) attrs[i] = parseAttrs(lines[i][8]);
        auto attrOf = [&](size_t i, const std::string& key) -> const std::string* {
            for (auto& kv : attrs[i]) if (kv.first == key) return &kv.second;
            return nullptr;
        };
        auto num = [](const std::string& s, long& out) {
            if (s.empty()) return false;
            char* end = nullptr;
            out = std::strtol(s.c_str(), &end, 10);
            return *end == '\0' && out >= 0;
        };

        static const char* names[] = {"seqid", "source", "type", "start", "end", "score", "strand", "phase"};
        static const char* tips[] = {"", "Program or database that produced the feature", "", "1-based, inclusive",
                                     "1-based, inclusive", "", "", "Bases to skip to reach the first complete codon"};
        auto addShared = [&](const std::string& k, const std::string& val, const std::string& tip) {
            v.shared.emplace_back(k, shortenValue(val));
            v.sharedTips.push_back(tip);
        };
        struct Column { int fixed; std::string key; };  // fixed column index, -2 = length, -1 = attribute `key`
        std::vector<Column> columns;
        for (int c = 0; c < 8; ++c) {
            bool same = true;
            for (auto& l : lines) if (l[c] != lines[0][c]) { same = false; break; }
            if (!same) {
                columns.push_back({c, ""});
                if (c == 4) columns.push_back({-2, ""});
                continue;
            }
            if (lines[0][c] == ".") continue;
            addShared(names[c], lines[0][c], tips[c]);
            long s, e;
            if (c == 4 && num(lines[0][3], s) && num(lines[0][4], e) && e >= s) {
                bool startsSame = true;
                for (auto& l : lines) if (l[3] != lines[0][3]) { startsSame = false; break; }
                if (startsSame) addShared("length", std::to_string(e - s + 1) + " bp", "");
            }
        }
        // attribute keys in order of first appearance
        std::vector<std::string> keys;
        for (auto& a : attrs)
            for (auto& kv : a)
                if (std::find(keys.begin(), keys.end(), kv.first) == keys.end()) keys.push_back(kv.first);
        std::vector<std::string> other;  // keys beyond the column limit share one column
        const size_t maxAttrColumns = 6;
        size_t nAttrColumns = 0;
        for (const std::string& key : keys) {
            const std::string* first = attrOf(0, key);
            bool same = first != nullptr;
            for (size_t i = 1; same && i < n; ++i) {
                const std::string* val = attrOf(i, key);
                same = val != nullptr && *val == *first;
            }
            if (same) addShared(key, *first, "");
            else if (nAttrColumns < maxAttrColumns) { columns.push_back({-1, key}); ++nAttrColumns; }
            else other.push_back(key);
        }
        if (columns.empty() && other.empty()) return v;  // a single line: everything is in the key/value rows

        for (auto& col : columns) {
            v.header.push_back(col.fixed >= 0 ? names[col.fixed] : col.fixed == -2 ? "length" : col.key);
            v.headerTips.push_back(col.fixed >= 0 ? tips[col.fixed] : "");
        }
        if (!other.empty()) { v.header.push_back("other attributes"); v.headerTips.emplace_back(); }
        long bestSpan = -1;
        for (size_t i = 0; i < n; ++i) {
            const auto& l = lines[i];
            long s = -1, e = -1;
            const bool span = num(l[3], s) && num(l[4], e) && e >= s;
            std::vector<std::string> row;
            for (auto& col : columns) {
                if (col.fixed >= 0) row.push_back(l[col.fixed]);
                else if (col.fixed == -2) row.push_back(span ? std::to_string(e - s + 1) : "");
                else {
                    const std::string* val = attrOf(i, col.key);
                    row.push_back(val != nullptr ? shortenValue(*val, 48) : "");
                }
            }
            if (!other.empty()) {
                std::string rest;
                for (auto& key : other) {
                    const std::string* val = attrOf(i, key);
                    if (val == nullptr) continue;
                    if (!rest.empty()) rest += "; ";
                    rest += key + "=" + *val;
                }
                row.push_back(rest);
            }
            v.cells.push_back(std::move(row));
            // Feature coordinates (GFF is 1-based, inclusive), to mark the clicked line and to pan to it
            const int start = span ? (int)s - 1 : -1, end = span ? (int)e : -1;
            v.starts.push_back(start);
            v.ends.push_back(end);
            // The narrowest feature under the click, e.g. the exon rather than the mRNA
            if (span && l[0] == tp.chrom && start <= tp.clickPos && tp.clickPos < std::max(end, start + 1)) {
                if (bestSpan < 0 || e - s < bestSpan) { bestSpan = e - s; v.clicked = (int)i; }
            }
        }
        return v;
    }

    static FeatureDataView parseFeatureData(const Manager::GwPlot::TrackPopup& tp) {
        using Fmt = Manager::GwPlot::TrackPopup::DataFormat;
        if (tp.format == Fmt::BigBed) return parseBigBedData(tp);
        if (tp.format == Fmt::Vcf) {
            FeatureDataView vcf = parseVcfData(tp);
            if (!vcf.shared.empty()) return vcf;
        }
        if (tp.format == Fmt::Gff) {
            FeatureDataView gff = parseGffData(tp);
            if (!gff.shared.empty() || !gff.cells.empty()) return gff;
        }
        FeatureDataView v;
        std::vector<std::vector<std::string>> lines = featureDataLines(tp.details);
        size_t nCols = 0;
        for (auto& l : lines) nCols = std::max(nCols, l.size());
        if (lines.empty()) return v;
        // One BED line reads best as key/value rows, with its blocks as an exon table
        if (tp.format == Fmt::Bed && lines.size() == 1 && nCols > 3) {
            FeatureDataView bed = parseBigBedData(tp);
            if (!bed.shared.empty() || !bed.cells.empty()) return bed;
        }

        static const char* gffNames[] = {"seqid", "source", "type", "start", "end", "score",
                                         "strand", "phase", "attributes"};
        static const char* bedNames[] = {"chrom", "start", "end", "name", "score", "strand",
                                         "thickStart", "thickEnd", "itemRgb", "blockCount",
                                         "blockSizes", "blockStarts"};
        auto colName = [&](size_t c) -> std::string {
            if (tp.format == Fmt::Gff && c < 9) return gffNames[c];
            if (tp.format == Fmt::Bed && c < 12) return bedNames[c];
            return "col" + std::to_string(c + 1);
        };
        const bool gff = tp.format == Fmt::Gff;
        const size_t attrCol = 8;
        const bool multi = lines.size() > 1;

        // GFF attributes are "key=value;..." (GFF3) or "key \"value\"; ..." (GTF). Split
        // them so attributes shared by every line (e.g. Parent) are only shown once.
        auto splitAttrs = [](const std::string& s) {
            std::vector<std::string> out;
            size_t p = 0;
            while (p <= s.size()) {
                size_t q = s.find(';', p);
                if (q == std::string::npos) q = s.size();
                std::string a = s.substr(p, q - p);
                size_t b = a.find_first_not_of(' '), e = a.find_last_not_of(' ');
                if (b != std::string::npos) out.push_back(a.substr(b, e - b + 1));
                p = q + 1;
            }
            return out;
        };
        std::vector<std::vector<std::string>> attrs(lines.size());
        if (gff) {
            for (size_t i = 0; i < lines.size(); ++i)
                if (lines[i].size() > attrCol) attrs[i] = splitAttrs(lines[i][attrCol]);
        }
        auto inAll = [&](const std::string& a) {
            for (auto& l : attrs)
                if (std::find(l.begin(), l.end(), a) == l.end()) return false;
            return true;
        };

        std::vector<size_t> varying;
        for (size_t c = 0; c < nCols; ++c) {
            bool same = multi;
            for (auto& l : lines) {
                if (l.size() <= c || l[c] != lines[0][c]) { same = false; break; }
            }
            if (gff && c == attrCol) {
                // Shared attributes go in the shared list; the rest stay per line.
                bool anyLeft = false;
                if (multi && lines[0].size() > attrCol) {
                    for (auto& a : attrs[0]) {
                        if (!inAll(a)) continue;
                        size_t eq = a.find_first_of("= ");
                        if (eq == std::string::npos) v.shared.emplace_back(a, "");
                        else {
                            std::string val = a.substr(eq + 1);
                            if (val.size() >= 2 && val.front() == '"' && val.back() == '"') val = val.substr(1, val.size() - 2);
                            v.shared.emplace_back(a.substr(0, eq), val);
                        }
                    }
                }
                for (auto& l : attrs) {
                    for (auto& a : l) if (!multi || !inAll(a)) { anyLeft = true; break; }
                    if (anyLeft) break;
                }
                if (anyLeft) varying.push_back(c);
            } else if (same) {
                v.shared.emplace_back(colName(c), lines[0][c]);
            } else {
                varying.push_back(c);
            }
        }

        for (size_t c : varying) v.header.push_back(colName(c));
        long bestSpan = -1;
        for (size_t i = 0; i < lines.size(); ++i) {
            const auto& l = lines[i];
            std::vector<std::string> row;
            for (size_t c : varying) {
                if (gff && c == attrCol) {
                    std::string rest;
                    for (auto& a : attrs[i]) {
                        if (multi && inAll(a)) continue;
                        if (!rest.empty()) rest += "; ";
                        rest += a;
                    }
                    row.push_back(rest);
                } else {
                    row.push_back(c < l.size() ? l[c] : "");
                }
            }
            v.cells.push_back(std::move(row));

            // Feature coordinates, to mark the clicked line and to pan to a line
            int s = -1, e = -1;
            auto num = [&](size_t c, int& out) {
                if (c >= l.size() || l[c].empty()) return false;
                char* end = nullptr;
                long n = std::strtol(l[c].c_str(), &end, 10);
                if (*end != '\0' || n < 0) return false;
                out = (int)n;
                return true;
            };
            if (gff && num(3, s) && num(4, e)) {
                s -= 1;  // GFF is 1-based, inclusive
            } else if (tp.format == Fmt::Bed && num(1, s) && num(2, e)) {
            } else {
                s = e = -1;
            }
            if (e < s) s = e = -1;
            v.starts.push_back(s);
            v.ends.push_back(e);
            // The narrowest feature under the click, e.g. the exon rather than the mRNA
            if (s >= 0 && !l.empty() && l[0] == tp.chrom && s <= tp.clickPos && tp.clickPos < std::max(e, s + 1)) {
                long span = (long)e - s;
                if (bestSpan < 0 || span < bestSpan) { bestSpan = span; v.clicked = (int)i; }
            }
        }
        return v;
    }

    // Pan the clicked region so feature [start, end) is centred, keeping the zoom level.
    static void panToFeature(Manager::GwPlot* plot, const Manager::GwPlot::TrackPopup& tp, int start, int end) {
        if (tp.regionIdx < 0 || tp.regionIdx >= (int)plot->regions.size()) return;
        const Utils::Region& rgn = plot->regions[tp.regionIdx];
        if (rgn.chrom != tp.chrom) return;  // the view has moved to another chromosome
        const int width = rgn.end - rgn.start;
        const int mid = start + (end - start) / 2;
        int newStart = std::max(0, mid - width / 2);
        std::string cmd = rgn.chrom + ":" + std::to_string(newStart) + "-" + std::to_string(newStart + width);
        if (plot->remoteCommand) {
            plot->remoteCommand(cmd);
            return;
        }
        const int previous = plot->regionSelection;
        plot->regionSelection = tp.regionIdx;
        std::ostringstream out;
        Commands::run_command_map(plot, cmd, out);
        plot->regionSelection = std::min(previous, (int)plot->regions.size() - 1);
        plot->processed = false;
        plot->redraw = true;
    }

    // Read-only, frameless text field: looks like text, but can be selected with the mouse.
    static void selectableText(const char* id, const std::string& text, float width) {
        ImGui::SetNextItemWidth(width);
        ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
        ImGui::InputText(id, const_cast<char*>(text.c_str()), text.size() + 1, ImGuiInputTextFlags_ReadOnly);
        ImGui::PopStyleColor();
        ImGui::PopStyleVar();
    }

    // Feature data as tables: values shared by every line once, then one row per line
    // with only the columns that differ. Each row starts with a play button that pans
    // the view to that line's feature; the clicked feature's row is highlighted.
    // Returns the width the tables need, so the popup can open wide enough.
    static float drawFeatureData(Manager::GwPlot* plot, const Manager::GwPlot::TrackPopup& tp,
                                 const FeatureDataView& fd) {
        auto& style = ImGui::GetStyle();
        const float padW = style.FramePadding.x * 2 + 2;
        auto textW = [&](const std::string& s) { return ImGui::CalcTextSize(s.c_str()).x + padW; };

        float needW = 0;
        if (!fd.shared.empty()) {
            float keyW = 0, valW = 0;
            for (auto& kv : fd.shared) {
                keyW = std::max(keyW, ImGui::CalcTextSize(kv.first.c_str()).x);
                valW = std::max(valW, textW(kv.second));
            }
            if (ImGui::BeginTable("##fd_shared", 2, ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_BordersInnerV)) {
                ImGui::TableSetupColumn("##k", ImGuiTableColumnFlags_WidthFixed, keyW);
                ImGui::TableSetupColumn("##v", ImGuiTableColumnFlags_WidthFixed, valW);
                for (size_t i = 0; i < fd.shared.size(); ++i) {
                    ImGui::TableNextRow();
                    ImGui::TableSetColumnIndex(0);
                    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + style.FramePadding.y);
                    ImGui::TextDisabled("%s", fd.shared[i].first.c_str());
                    if (i < fd.sharedTips.size() && !fd.sharedTips[i].empty()
                            && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                        ImGui::SetTooltip("%s", fd.sharedTips[i].c_str());
                    ImGui::TableSetColumnIndex(1);
                    ImGui::PushID((int)i);
                    selectableText("##sv", fd.shared[i].second, valW);
                    ImGui::PopID();
                }
                ImGui::EndTable();
            }
            needW = keyW + valW + style.CellPadding.x * 4;
            if (!fd.cells.empty()) ImGui::Spacing();
        }
        if (fd.cells.empty()) return needW;

        const size_t nCols = fd.header.size();
        std::vector<float> colW(nCols, 0);
        for (size_t c = 0; c < nCols; ++c) {
            colW[c] = ImGui::CalcTextSize(fd.header[c].c_str()).x + padW;
            for (auto& row : fd.cells)
                if (c < row.size()) colW[c] = std::max(colW[c], textW(row[c]));
        }
        const float btnW = ImGui::GetFrameHeight();
        float rowsW = btnW + style.CellPadding.x * 2;
        for (float w : colW) rowsW += w + style.CellPadding.x * 2;
        needW = std::max(needW, rowsW);
        ImGuiTableFlags tflags = ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_BordersInnerV;
        if (!ImGui::BeginTable("##fd_rows", (int)nCols + 1, tflags)) return needW;
        ImGui::TableSetupColumn("##go", ImGuiTableColumnFlags_WidthFixed, btnW);
        for (size_t c = 0; c < nCols; ++c)
            ImGui::TableSetupColumn(fd.header[c].c_str(), ImGuiTableColumnFlags_WidthFixed, colW[c]);

        // Header: dimmed column names
        ImGui::TableNextRow();
        for (size_t c = 0; c < nCols; ++c) {
            ImGui::TableSetColumnIndex((int)c + 1);
            ImGui::SetCursorPosX(ImGui::GetCursorPosX() + style.FramePadding.x);
            ImGui::TextDisabled("%s", fd.header[c].c_str());
            if (c < fd.headerTips.size() && !fd.headerTips[c].empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("%s", fd.headerTips[c].c_str());
        }

        const ImU32 accent = ImGui::GetColorU32(ImGuiCol_CheckMark);
        for (size_t i = 0; i < fd.cells.size(); ++i) {
            ImGui::TableNextRow();
            ImGui::PushID((int)i);
            const bool clicked = (int)i == fd.clicked;
            if (clicked)
                ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, ImGui::GetColorU32(ImGuiCol_Header, 0.6f));

            // Play button: pan to this feature
            ImGui::TableSetColumnIndex(0);
            if (fd.starts[i] >= 0) {
                ImVec2 p = ImGui::GetCursorScreenPos();
                const float side = ImGui::GetFrameHeight();
                if (ImGui::InvisibleButton("##go", ImVec2(side, side)))
                    panToFeature(plot, tp, fd.starts[i], fd.ends[i]);
                const bool hov = ImGui::IsItemHovered();
                if (hov) ImGui::SetTooltip("Move the view to this feature");
                ImDrawList* dl = ImGui::GetWindowDrawList();
                if (hov)
                    dl->AddRectFilled(p, ImVec2(p.x + side, p.y + side),
                                      ImGui::GetColorU32(ImGuiCol_ButtonHovered), style.FrameRounding);
                const float h = side * 0.36f;
                const ImVec2 c(p.x + side * 0.5f + h * 0.15f, p.y + side * 0.5f);
                const ImVec2 a(c.x - h * 0.5f, c.y - h * 0.58f), b(c.x - h * 0.5f, c.y + h * 0.58f), t(c.x + h * 0.5f, c.y);
                if (clicked || hov) {
                    dl->AddTriangleFilled(a, b, t, clicked ? accent : ImGui::GetColorU32(ImGuiCol_Text));
                } else {
                    dl->AddTriangle(a, b, t, ImGui::GetColorU32(ImGuiCol_Text, 0.6f), 1.0f);
                }
            }
            for (size_t c = 0; c < nCols; ++c) {
                ImGui::TableSetColumnIndex((int)c + 1);
                ImGui::PushID((int)c);
                static const std::string empty;
                selectableText("##cell", c < fd.cells[i].size() ? fd.cells[i][c] : empty, colW[c]);
                ImGui::PopID();
            }
            ImGui::PopID();
        }
        ImGui::EndTable();
        return needW;
    }

// How much of the pangenome has the variant clicked: of the lines there, the nearest to the click
static std::string trackFrequency(const Manager::GwPlot::TrackPopup& tp) {
    std::string best;
    long long least = LLONG_MAX;
    std::istringstream in(tp.details);
    for (std::string line; std::getline(in, line);) {
        const size_t t = line.find('\t');
        if (line.empty() || line[0] == '#' || t == std::string::npos) continue;
        const long long off = std::llabs(std::atoll(line.c_str() + t + 1) - 1 - tp.clickPos);
        if (off < least) { least = off; best = line; }
    }
    return best.empty() ? "" : PangenomeView::frequencyOfVcf(best);
}

void drawImGuiTrackPopup(Manager::GwPlot* plot) {
    popupTheme = &plot->opts.theme;
        if (plot->trackPopups.empty()) return;

        static std::unordered_map<int, std::vector<RowData>> rowCache;
        static std::unordered_map<int, FeatureDataView> featureCache;

        auto& style = ImGui::GetStyle();

        float valColW     = 180.f;
        float rowContentH = ImGui::GetTextLineHeight() + style.FramePadding.y * 2;
        float rowH_plain  = rowContentH + style.CellPadding.y * 2;
        float titleH      = ImGui::GetFrameHeight();

        std::vector<int> toRemove;

        // Drop-down labels: the feature's name, where it has one, and the region
        const int kind = Manager::GwPlot::PopupTrack;
        const bool docked = plot->popupDocked[kind];
        std::vector<PopupItem> items;
        for (const auto& p : plot->trackPopups) {
            if (rowCache.find(p.uid) == rowCache.end())
                rowCache[p.uid] = parseTrackRows(p.ansi);
            std::string name, region;
            for (const auto& row : rowCache[p.uid]) {
                if (row.label == "region" && region.empty()) region = row.plainValue;
                else if (name.empty() && (row.label == "Name" || row.label == "name" || row.label == "ID" ||
                                          row.label == "gene_name" || row.label == "gene" || row.label == "Parent"))
                    name = row.plainValue;
            }
            if (region.empty() && !p.chrom.empty()) region = p.chrom + ":" + withCommas(p.clickPos + 1);
            std::string label = name.empty() ? region : region.empty() ? name : name + "  " + region;
            items.push_back({p.uid, label.empty() ? "Feature" : label});
        }
        const int shownUid = docked ? shownPopupUid(plot, kind, items) : -1;

        for (auto& tp : plot->trackPopups) {
            if (rowCache.find(tp.uid) == rowCache.end())
                rowCache[tp.uid] = parseTrackRows(tp.ansi);
            auto& rows = rowCache[tp.uid];
            if (rows.empty()) { toRemove.push_back(tp.uid); continue; }
            if (docked && tp.uid != shownUid) continue;

            // Compute column widths and window size
            float labelColW = 0;
            for (auto& row : rows) {
                float w = ImGui::CalcTextSize(row.label.c_str()).x
                        + style.FramePadding.x * 2 + 4;
                if (w > labelColW) labelColW = w;
            }
            if (docked) {  // values take the width the dock leaves
                valColW = std::max(100.0f, popupDockWidth(plot) - labelColW - style.ScrollbarSize
                                           - style.WindowPadding.x * 2 - style.CellPadding.x * 4 - 2);
            }
            float tableH = (float)rows.size() * rowH_plain;
            float winW = labelColW + valColW
                       + style.ScrollbarSize
                       + style.WindowPadding.x * 2
                       + style.CellPadding.x * 2 + 2;
            float winH = titleH + style.WindowPadding.y * 2 + tableH
                       + (tp.details.empty() ? 0 : ImGui::GetFrameHeightWithSpacing());

            if (docked) {
                placeDockedPopup(plot, kind, tp.uid);
            } else {
                ImGui::SetNextWindowPos(besideClick(plot, tp.x, tp.y, ImVec2(winW, winH)), ImGuiCond_Appearing);
                ImGui::SetNextWindowSize(ImVec2(winW, winH), ImGuiCond_Appearing);
                ImGui::SetNextWindowSizeConstraints(ImVec2(300, 0), ImVec2(FLT_MAX, FLT_MAX));
            }

            bool windowOpen = true;
            ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing
                                   | ImGuiWindowFlags_NoNav;

            std::string winTitle = docked ? popupGroupTitle(kind) : "Track info##trackpopup" + std::to_string(tp.uid);
            beginInfoPopup(plot, kind, docked, winTitle.c_str(), &windowOpen, flags);
            closeOnEscape(&windowOpen);

            // Clipboard icon in title bar
            {
                float titleBarH = ImGui::GetFrameHeight();
                float iconSide  = titleBarH - 4.0f;
                ImVec2 winPos   = ImGui::GetWindowPos();
                float  winWidth = ImGui::GetWindowWidth();
                ImVec2 iconMin(winPos.x + winWidth - titleBarH * 2.0f, winPos.y + 2.0f);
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
                    ImGui::SetTooltip(tp.isVcf ? "Copy var command" : "Copy all");
                }
                ImU32 col = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
                drawClipboardIcon(fgDl, iconMin, iconMax, col,
                                  iconStrokeThickness(plot->monitorScale));

                if (hov && ImGui::IsMouseClicked(0)) {
                    if (tp.isVcf) {
                        // Copy the 'var' command for the clicked region
                        std::string regionStr;
                        for (auto& row : rows) {
                            if (row.label == "region") { regionStr = row.plainValue; break; }
                        }
                        ImGui::SetClipboardText(("var " + regionStr).c_str());
                    } else {
                        std::string allText;
                        for (auto& row : rows) {
                            allText += row.label + "\t" + row.plainValue + "\n";
                        }
                        ImGui::SetClipboardText(allText.c_str());
                    }
                }
            }
            const bool closeAll = drawPopupGroupControls(plot, kind, docked, 1, items, tp.uid);

            // Two-column table: label button | value (all plain text, no color rows)
            ImGuiTableFlags tflags = ImGuiTableFlags_SizingFixedFit
                                   | ImGuiTableFlags_BordersInnerV;
            if (ImGui::BeginTable("##tktable", 2, tflags)) {
                ImGui::TableSetupColumn("##lbl", ImGuiTableColumnFlags_WidthFixed, labelColW);
                ImGui::TableSetupColumn("##val", ImGuiTableColumnFlags_WidthFixed, valColW);

                for (size_t i = 0; i < rows.size(); ++i) {
                    auto& row = rows[i];
                    ImGui::TableNextRow();

                    // Column 0: label button — click copies value to clipboard.
                    // Shift cursor down by FramePadding.y so the SmallButton text
                    // (which uses FramePadding.y = 0) aligns with InputText text.
                    ImGui::TableSetColumnIndex(0);
                    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + style.FramePadding.y);
                    ImGui::PushID(tp.uid * 10000 + (int)i);
                    ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0, 0, 0, 0));
                    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.4f, 0.4f, 0.4f, 0.2f));
                    ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.4f, 0.4f, 0.4f, 0.4f));
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                    if (ImGui::SmallButton(row.label.c_str()))
                        ImGui::SetClipboardText(row.plainValue.c_str());
                    ImGui::PopStyleColor(3);
                    ImGui::PopStyleVar();
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                        ImGui::SetTooltip("Copy %s", row.label.c_str());
                    ImGui::PopID();

                    // Column 1: read-only InputText for selectable value display
                    ImGui::TableSetColumnIndex(1);
                    char inputId[64];
                    std::snprintf(inputId, sizeof(inputId), "##tkiv%d_%zu", tp.uid, i);
                    ImGui::SetNextItemWidth(valColW);
                    ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                    ImGui::InputText(inputId,
                                     row.inputBuf.data(), row.inputBuf.size(),
                                     ImGuiInputTextFlags_ReadOnly);
                    ImGui::PopStyleColor();
                    ImGui::PopStyleVar();
                }
                ImGui::EndTable();
            }
            if (tp.isVcf) {
                const std::string known = trackFrequency(tp);
                if (!known.empty()) {
                    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + style.CellPadding.x);
                    pangenomeLine(known);
                }
            }

            float fitW = ImGui::GetWindowWidth();  // widened when feature data opens
            float dockWant = 0;  // docked: height the window wants, with the feature data shown in full
            if (!tp.details.empty()) {
                ImGui::SetNextItemOpen(tp.detailsOpen, ImGuiCond_Always);
                bool open = ImGui::TreeNodeEx("Feature data", ImGuiTreeNodeFlags_NoTreePushOnOpen);
                if (open != tp.detailsOpen) {
                    tp.detailsOpen = open;
                    tp.fitHeight = true;  // grow to show the data, or shrink back when closed
                }
                if (tp.detailsOpen) {
                    ImGui::SameLine();
                    if (ImGui::SmallButton("Copy"))
                        ImGui::SetClipboardText(tp.details.c_str());
                    auto fdIt = featureCache.find(tp.uid);
                    if (fdIt == featureCache.end())
                        fdIt = featureCache.emplace(tp.uid, parseFeatureData(tp)).first;
                    const FeatureDataView& fd = fdIt->second;
                    const float lineH = rowH_plain;
                    const float frameH = style.WindowPadding.y * 2 + style.ScrollbarSize;
                    float dataHeight;
                    if (docked) {
                        // The data fills the dock window and scrolls; the window asks for room
                        // to show it all
                        int nLines = (int)fd.shared.size() + (fd.header.empty() ? 0 : 1) + (int)fd.cells.size();
                        if (fd.vcf) nLines += (fd.shared.size() > fd.infoStart ? 1 : 0) + (fd.formatKeys.empty() ? 0 : 1 + (int)fd.formatKeys.size());
                        const float rowLineH = fd.vcf ? ImGui::GetTextLineHeight() + style.CellPadding.y * 2 : lineH;
                        const float wantData = (float)std::max(nLines, 1) * rowLineH + frameH
                                             + (fd.vcf && !fd.formatKeys.empty() ? style.FramePadding.y * 2 : 0.0f);
                        dockWant = ImGui::GetCursorPosY() + wantData + style.WindowPadding.y;
                        dataHeight = std::max(ImGui::GetContentRegionAvail().y, lineH + frameH);
                    } else if (tp.fitHeight) {
                        // Opening: show up to ~14 rows (shared values, header, one row per
                        // GFF child line), but keep the window on screen. The user can drag
                        // it taller afterwards.
                        int nLines = (int)fd.shared.size() + (fd.header.empty() ? 0 : 1) + (int)fd.cells.size();
                        if (fd.vcf) nLines += (fd.shared.size() > fd.infoStart ? 1 : 0) + (fd.formatKeys.empty() ? 0 : 1 + (int)fd.formatKeys.size());
                        // bigBed popups show one feature's fields plus its exons, so allow more
                        const int maxLines = tp.format == Manager::GwPlot::TrackPopup::DataFormat::BigBed ? 30 : 20;
                        dataHeight = (float)std::clamp(nLines, 1, maxLines) * lineH + frameH;
                        if (fd.vcf)  // plain text rows, plus the taller sample drop-down row
                            dataHeight = (float)std::clamp(nLines, 1, maxLines + 6) * (ImGui::GetTextLineHeight() + style.CellPadding.y * 2)
                                       + (fd.formatKeys.empty() ? 0 : style.FramePadding.y * 2) + style.WindowPadding.y * 2;
                        float roomBelow = ImGui::GetIO().DisplaySize.y - ImGui::GetWindowPos().y
                                        - ImGui::GetCursorPosY() - style.WindowPadding.y;
                        if (roomBelow < dataHeight) {
                            // Move the window up to make room, as far as the top of the screen
                            float shift = std::min(dataHeight - roomBelow, ImGui::GetWindowPos().y);
                            if (shift > 0) {
                                ImGui::SetWindowPos(ImVec2(ImGui::GetWindowPos().x, ImGui::GetWindowPos().y - shift));
                                roomBelow += shift;
                            }
                        }
                        dataHeight = std::max(std::min(dataHeight, roomBelow), lineH + frameH);
                    } else {
                        // Afterwards the data fills the window, so resizing the window
                        // resizes the data view.
                        dataHeight = std::max(ImGui::GetContentRegionAvail().y, lineH + frameH);
                    }
                    ImGui::BeginChild("##feature_data", ImVec2(0, dataHeight), true,
                                      ImGuiWindowFlags_HorizontalScrollbar);
                    float needW = fd.vcf ? drawVcfFeatureData(tp, fd) : drawFeatureData(plot, tp, fd);
                    ImGui::EndChild();
                    if (tp.fitHeight && !docked) {
                        // Opening: widen to show every column, within the screen
                        float want = needW + style.WindowPadding.x * 4 + style.ScrollbarSize + 4;
                        float room = ImGui::GetIO().DisplaySize.x - ImGui::GetWindowPos().x;
                        fitW = std::max(fitW, std::min(want, room));
                    }
                }
            }
            // Keep the top anchored and fit the contents: always while the feature data
            // is closed, and once when it opens. While open the height is the user's, so
            // the window can be dragged taller to see every exon.
            if (docked) {
                plot->popupDockWant[kind] = dockWant > 0 ? dockWant
                    : ImGui::GetCursorPosY() + style.WindowPadding.y - style.ItemSpacing.y;
            } else if (!ImGui::IsWindowCollapsed() && (tp.fitHeight || !tp.detailsOpen)) {
                ImGui::SetWindowSize(ImVec2(fitW,
                    ImGui::GetCursorPosY() + style.WindowPadding.y - style.ItemSpacing.y));
            }
            tp.fitHeight = false;
            ImGui::End();

            if (!windowOpen) {
                toRemove.push_back(tp.uid);
                rowCache.erase(tp.uid);
            }
            if (closeAll)
                for (const auto& it : items) toRemove.push_back(it.uid);
        }

        if (!toRemove.empty()) {
            for (int uid : toRemove) {
                rowCache.erase(uid);
                featureCache.erase(uid);
            }
            plot->trackPopups.erase(
                std::remove_if(plot->trackPopups.begin(), plot->trackPopups.end(),
                               [&](const Manager::GwPlot::TrackPopup& p) {
                                   return std::find(toRemove.begin(), toRemove.end(),
                                                    p.uid) != toRemove.end();
                               }),
                plot->trackPopups.end());
        }
    }

// ─────────────────────────────────────────────────────────────────────────────
// Reference sequence popup
// ─────────────────────────────────────────────────────────────────────────────

// Complement (and optionally reverse) an ANSI-coloured base sequence. Each base keeps the colour
// code its new letter has elsewhere in the sequence, so A/C/G/T stay their usual colours.
static std::string complementAnsiSeq(const std::string& ansi, bool reverse) {
    std::vector<std::pair<std::string, char>> bases;  // colour code in effect, base
    std::unordered_map<char, std::string> codeFor;
    std::string code;
    for (size_t i = 0; i < ansi.size(); ) {
        if (ansi[i] == '\033' && i + 1 < ansi.size() && ansi[i + 1] == '[') {
            size_t j = i + 2;
            while (j < ansi.size() && ansi[j] != 'm') ++j;
            const size_t len = (j < ansi.size()) ? j - i + 1 : j - i;
            code = ansi.substr(i, len);
            i += len;
        } else if (ansi[i] == '\n' || ansi[i] == '\r') {
            ++i;
        } else {
            const char b = (char)std::toupper((unsigned char)ansi[i]);
            bases.emplace_back(code, b);
            codeFor.emplace(b, code);
            ++i;
        }
    }
    auto comp = [](char b) {
        switch (b) {
            case 'A': return 'T'; case 'T': return 'A'; case 'C': return 'G'; case 'G': return 'C';
            case 'R': return 'Y'; case 'Y': return 'R'; case 'K': return 'M'; case 'M': return 'K';
            case 'B': return 'V'; case 'V': return 'B'; case 'D': return 'H'; case 'H': return 'D';
            default: return b;  // N, S, W and anything else
        }
    };
    // Colours for bases the sequence never shows, matching Term::printRefSeq
    const std::unordered_map<char, std::string> fallback = {
        {'A', "\033[32m"}, {'C', "\033[34m"}, {'G', "\033[33m"}, {'T', "\033[31m"}, {'N', "\033[90m"}};
    const bool coloured = !codeFor.empty() && !codeFor.begin()->second.empty();
    if (reverse) std::reverse(bases.begin(), bases.end());
    std::string out;
    out.reserve(ansi.size());
    std::string last;
    for (auto& [oldCode, b] : bases) {
        const char c = comp(b);
        std::string want = oldCode;
        if (coloured) {
            auto it = codeFor.find(c);
            if (it != codeFor.end()) want = it->second;
            else if (fallback.count(c)) want = fallback.at(c);
        }
        if (want != last) { out += want; last = want; }
        out += c;
    }
    return out;
}

// Displays the colored, wrapped reference sequence when the user clicks the
    // reference track (< 20 kb region).  Each wrapped line is rendered using the
    // same technique as the 'seq' row in drawImGuiInfoPopup: ANSI-colored text
    // painted directly to the draw list with a transparent InputText overlay so
    // the user can drag-select individual lines.  ImGuiListClipper keeps only
    // visible lines in flight so large sequences are cheap to render.

    void drawImGuiSeqPopup(Manager::GwPlot* plot) {
    popupTheme = &plot->opts.theme;
        if (plot->seqPopups.empty()) return;

        struct LineCache { std::string ansi; };
        struct RefCache {
            std::string              region;
            std::string              fasta;
            std::vector<LineCache>   lines;
            std::vector<std::string> plainLines;  // plain text per wrapped line
            int                      charsPerLine{0};
            int                      strand{-1};  // strand the lines were built for
        };
        struct SelectionState {
            int  startLine{-1}, startCol{0};
            int  endLine{-1},   endCol{0};
            bool active{false};
            bool dragging{false};
        };
        static std::unordered_map<int, RefCache>       cache;
        static std::unordered_map<int, SelectionState> selStates;
        // Reference popups only: 0 = sequence as in the reference, 1 = complement, 2 = reverse complement
        static std::unordered_map<int, int> strandModes;

        auto& style    = ImGui::GetStyle();
        ImFont* font   = plot->monoFont ? plot->monoFont : ImGui::GetFont();
        const float maxSeqH = 400.f;

        std::vector<int> toRemove;

        // Reference and amino-acid popups dock as two groups
        std::vector<PopupItem> groupItems[2];
        for (const auto& p : plot->seqPopups)
            groupItems[p.kind == Manager::GwPlot::SeqPopup::AminoAcid].push_back({p.uid, seqPopupLabel(p)});
        int groupShown[2]{-1, -1};
        for (int g = 0; g < 2; ++g) {
            const int k = g ? Manager::GwPlot::PopupAminoAcid : Manager::GwPlot::PopupSequence;
            if (plot->popupDocked[k] && !groupItems[g].empty()) groupShown[g] = shownPopupUid(plot, k, groupItems[g]);
        }

        for (auto& rp : plot->seqPopups) {
            auto& rc  = cache[rp.uid];
            auto& sel = selStates[rp.uid];

            const bool isAA = (rp.kind == Manager::GwPlot::SeqPopup::AminoAcid);
            const int kind = isAA ? Manager::GwPlot::PopupAminoAcid : Manager::GwPlot::PopupSequence;
            const bool docked = plot->popupDocked[kind];
            const std::vector<PopupItem>& items = groupItems[isAA];
            if (docked && rp.uid != groupShown[isAA]) continue;
            int& strand = strandModes[rp.uid];
            if (isAA) strand = 0;
            const char* strandNote = strand == 1 ? " complement" : strand == 2 ? " reverse complement" : "";
            // Length of the whole sequence, for mapping reverse-complement offsets back to the reference
            auto seqLength = [&]() {
                int n = 0;
                for (const auto& row : rc.plainLines) n += (int)row.size();
                return n;
            };
            const char* winSuffix = isAA ? "##aapopup" : "##refpopup";
            const char* defaultTitle = isAA ? "Amino Acids" : "Sequence";

            // Helpers for the few places where reference vs amino-acid popups differ.
            auto parseRefRegion = [&](int& regionStart, std::string& chrom) {
                regionStart = 0;
                chrom.clear();
                size_t colonPos = rc.region.find(':');
                if (colonPos != std::string::npos) {
                    chrom = rc.region.substr(0, colonPos);
                    size_t dashPos = rc.region.find('-', colonPos);
                    if (dashPos != std::string::npos) {
                        try {
                            regionStart = std::stoi(rc.region.substr(colonPos + 1, dashPos - colonPos - 1));
                        } catch (...) {}
                    }
                }
            };
            auto formatHeader = [&](int selStart, int selEnd) -> std::string {
                if (!isAA) {
                    if (strand == 2) {  // reversed: the first base shown is the last reference base
                        const int n = seqLength();
                        const int a = n - selEnd, b = n - selStart;
                        selStart = a; selEnd = b;
                    }
                    std::string chrom;
                    int regionStart = 0;
                    parseRefRegion(regionStart, chrom);
                    if (!chrom.empty()) {
                        return ">" + chrom + ":" + std::to_string(regionStart + selStart) + "-" + std::to_string(regionStart + selEnd) + strandNote;
                    }
                    return ">" + rc.region + ":" + std::to_string(selStart) + "-" + std::to_string(selEnd) + strandNote;
                }
                return ">" + rc.region + ":" + std::to_string(selStart) + "-" + std::to_string(selEnd);
            };
            auto formatTooltip = [&](int offset) -> std::string {
                if (!isAA) {
                    if (strand == 2) offset = seqLength() - 1 - offset;
                    std::string chrom;
                    int regionStart = 0;
                    parseRefRegion(regionStart, chrom);
                    if (!chrom.empty()) {
                        return chrom + ":" + std::to_string(regionStart + offset);
                    }
                    return "offset " + std::to_string(offset);
                }
                return "codon " + std::to_string(offset) + "  (" + std::to_string(offset * 3) + " bp)";
            };

            // ── Open the window first so we can measure the actual content width ──
            {
                float defW = 380.f + style.WindowPadding.x * 2;
                float defH = ImGui::GetFrameHeight() + style.WindowPadding.y * 2 + maxSeqH;
                if (docked) {
                    placeDockedPopup(plot, kind, rp.uid);
                } else {
                    ImGui::SetNextWindowPos(besideClick(plot, rp.x, rp.y, ImVec2(defW, defH)), ImGuiCond_Appearing);
                    ImGui::SetNextWindowSize(ImVec2(defW, defH), ImGuiCond_Appearing);
                    ImGui::SetNextWindowSizeConstraints(ImVec2(200, 100), ImVec2(FLT_MAX, FLT_MAX));
                }
            }
            bool windowOpen = true;
            // Keep the window title stable so ImGui doesn't recreate the window
            // every frame (which would reset focus and break text selection).
            std::string winTitle = docked ? std::string(popupGroupTitle(kind))
                                 : (rc.region.empty() ? defaultTitle : rc.region)
                                 + winSuffix + std::to_string(rp.uid);
            beginInfoPopup(plot, kind, docked, winTitle.c_str(), &windowOpen,
                           ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav);
            closeOnEscape(&windowOpen);

            // ── Clipboard icon in title bar ───────────────────────────────────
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
                    ImGui::SetTooltip(sel.active && sel.startLine >= 0
                                      ? "Copy selected sequence"
                                      : "Copy full sequence");
                }
                ImU32 iconCol = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                    : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
                drawClipboardIcon(fgDl, iconMin, iconMax, iconCol,
                                  iconStrokeThickness(plot->monitorScale));

                if (hov && ImGui::IsMouseClicked(0)) {
                    std::string seqText;
                    int selStart = 0, selEnd = 0;
                    if (sel.active && sel.startLine >= 0) {
                        int nSL = sel.startLine, nSC = sel.startCol;
                        int nEL = sel.endLine,   nEC = sel.endCol;
                        if (nSL > nEL || (nSL == nEL && nSC > nEC)) {
                            std::swap(nSL, nEL); std::swap(nSC, nEC);
                        }
                        for (int li = 0; li <= nEL && li < (int)rc.plainLines.size(); ++li) {
                            int lineLen = (int)rc.plainLines[li].size();
                            if (li < nSL) selStart += lineLen;
                            if (li == nSL) selStart += nSC;
                            if (li < nEL) selEnd += lineLen;
                            if (li == nEL) selEnd += nEC;
                        }
                        for (int li = nSL; li <= nEL && li < (int)rc.plainLines.size(); ++li) {
                            const auto& row = rc.plainLines[li];
                            int cs = std::clamp(li == nSL ? nSC : 0, 0, (int)row.size());
                            int ce = std::clamp(li == nEL ? nEC : (int)row.size(), 0, (int)row.size());
                            if (cs < ce) seqText += row.substr(cs, ce - cs);
                        }
                    } else {
                        selEnd = 0;
                        for (const auto& row : rc.plainLines) {
                            selEnd += (int)row.size();
                            seqText += row;
                        }
                    }
                    std::string fastaHeader = formatHeader(selStart, selEnd);
                    ImGui::SetClipboardText((fastaHeader + "\n" + seqText + "\n").c_str());
                }
            }

            // ── Dynamic title-bar text (drawn over the stable title) ──────────
            {
                std::string displayRegion = rc.region.empty() ? defaultTitle : rc.region;
                if (!isAA && strand != 0) displayRegion += strand == 2 ? "  reverse complement" : "  complement";
                if (sel.active && sel.startLine >= 0) {
                    int nSL = sel.startLine, nSC = sel.startCol;
                    int nEL = sel.endLine,   nEC = sel.endCol;
                    if (nSL > nEL || (nSL == nEL && nSC > nEC)) {
                        std::swap(nSL, nEL); std::swap(nSC, nEC);
                    }
                    int selStart = 0, selEnd = 0;
                    for (int li = 0; li <= nEL && li < (int)rc.plainLines.size(); ++li) {
                        int lineLen = (int)rc.plainLines[li].size();
                        if (li < nSL) selStart += lineLen;
                        if (li == nSL) selStart += nSC;
                        if (li < nEL) selEnd += lineLen;
                        if (li == nEL) selEnd += nEC;
                    }
                    std::string header = formatHeader(selStart, selEnd);
                    if (!header.empty() && header[0] == '>') header.erase(header.begin());
                    displayRegion = header;
                }
                // Draw over the built-in title text so it updates every frame
                // without changing the window ID.
                float titleBarH = ImGui::GetFrameHeight();
                ImVec2 winPos   = ImGui::GetWindowPos();
                float padL      = style.WindowPadding.x;
                float textY     = winPos.y + (titleBarH - ImGui::GetTextLineHeight()) * 0.5f;
                ImDrawList* dl  = ImGui::GetWindowDrawList();
                ImU32 titleCol  = ImGui::GetColorU32(ImGuiCol_Text);
                // Cover the original title with the title bar colour (the dock's own when docked)
                if (docked) pushDockTitleColors();
                const ImU32 titleBg = ImGui::GetColorU32(ImGuiCol_TitleBgActive);
                if (docked) ImGui::PopStyleColor(3);
                dl->AddRectFilled(
                    ImVec2(winPos.x + padL, winPos.y + 1),
                    ImVec2(winPos.x + padL + ImGui::CalcTextSize(winTitle.c_str()).x + 20, winPos.y + titleBarH - 1),
                    titleBg);
                dl->AddText(ImVec2(winPos.x + padL, textY), titleCol, displayRegion.c_str());
            }

            // ── Complement / reverse-complement toggles in the title bar ──────
            // Left of the clipboard icon. Clicking the active one goes back to the reference strand.
            if (!isAA) {
                float titleBarH = ImGui::GetFrameHeight();
                float iconSide  = titleBarH - 4.f;
                ImVec2 winPos   = ImGui::GetWindowPos();
                float  winWidth = ImGui::GetWindowWidth();
                float  right    = winPos.x + winWidth - titleBarH * 2.f - 4.f;
                ImVec2 mp       = ImGui::GetIO().MousePos;
                PopupTitleIconClip titleIconClip;
                ImDrawList* fgDl = titleIconClip.drawList;
                struct Toggle { const char* text; int mode; const char* tip; };
                const Toggle toggles[2] = {{"RC", 2, "Reverse complement"}, {"C", 1, "Complement"}};
                for (const auto& t : toggles) {
                    const float w = std::max(iconSide, ImGui::CalcTextSize(t.text).x + 8.f);
                    ImVec2 bMin(right - w, winPos.y + 2.f), bMax(right, winPos.y + 2.f + iconSide);
                    right = bMin.x - 3.f;
                    const bool on  = strand == t.mode;
                    const bool hov = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem)
                                  && mp.x >= bMin.x && mp.x <= bMax.x && mp.y >= bMin.y && mp.y <= bMax.y;
                    if (on || hov) {
                        fgDl->AddRectFilled(bMin, bMax, ImGui::GetColorU32(on ? ImGuiCol_ButtonActive : ImGuiCol_ButtonHovered),
                                            style.FrameRounding);
                    }
                    const ImVec2 ts = ImGui::CalcTextSize(t.text);
                    fgDl->AddText(ImVec2((bMin.x + bMax.x - ts.x) * 0.5f, (bMin.y + bMax.y - ts.y) * 0.5f),
                                  ImGui::GetColorU32(ImGuiCol_Text, on || hov ? 1.0f : 0.7f), t.text);
                    if (hov) {
                        ImGui::SetTooltip("%s", on ? "Show the reference strand" : t.tip);
                        if (ImGui::IsMouseClicked(0)) {
                            strand = on ? 0 : t.mode;
                            strandNote = strand == 1 ? " complement" : strand == 2 ? " reverse complement" : "";
                        }
                    }
                }
            }

            // Dock toggle left of the clipboard icon, or of the strand toggles
            const bool closeAll = drawPopupGroupControls(plot, kind, docked, isAA ? 1 : 3, items, rp.uid);
            if (closeAll)
                for (const auto& it : items) toRemove.push_back(it.uid);

            // Block key events (e.g. Cmd+C) from reaching GwPlot while this window is focused
            if (ImGui::IsWindowFocused(ImGuiFocusedFlags_ChildWindows))
                ImGui::GetIO().WantCaptureKeyboard = true;

            // Ensure region name is available for a stable window title from frame 1
            if (rc.region.empty()) {
                size_t hdr = rp.ansi.find('>');
                if (hdr != std::string::npos) {
                    size_t eol = rp.ansi.find('\n', hdr);
                    if (eol != std::string::npos) {
                        rc.region = rp.ansi.substr(hdr + 1, eol - hdr - 1);
                        while (!rc.region.empty() && (rc.region.back() == '\r' || rc.region.back() == ' '))
                            rc.region.pop_back();
                    }
                }
            }

            // ── Scrollable sequence area ───────────────────────────────────────
            // Docked, the sequence fills the dock window
            const float seqTop = ImGui::GetCursorPosY();
            float seqH = docked ? std::max(ImGui::GetTextLineHeightWithSpacing() * 2, ImGui::GetContentRegionAvail().y)
                                : std::min(maxSeqH, ImGui::GetContentRegionAvail().y);
            ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
            ImGui::BeginChild("##refseq", ImVec2(0, seqH), ImGuiChildFlags_None,
                              ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoNav |
                              ImGuiWindowFlags_AlwaysVerticalScrollbar);
            ImGui::PopStyleVar();
            // Zero item spacing so each Dummy advances the cursor by exactly rowH,
            // keeping the clipper item height and the hit-test divisor in sync.
            ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
            // Push the monospace font so the sequence text is perfectly uniform.
            ImGui::PushFont(font);

            // Compute char width and row height using the ACTUAL font size that
            // ImGui will use for rendering (GetFontSize() after PushFont).
            // Measuring a longer run and averaging irons out subpixel rounding.
            float fontSize = ImGui::GetFontSize();
            float charW    = ImGui::GetFont()->CalcTextSizeA(fontSize, FLT_MAX, 0.f, "NNNNNNNNNN").x / 10.0f;
            const float rowH = ImGui::GetTextLineHeight() + style.FramePadding.y * 2;

            // Measure actual child content width.  GetContentRegionAvail().x
            // already accounts for a vertical scrollbar when one is present,
            // so we must NOT subtract ScrollbarSize again.
            float contentW = ImGui::GetContentRegionAvail().x;
            float availW   = contentW;
            int newCharsPerLine = std::max(1, (int)(availW / charW));
            // Tighten: measure a probe line and greedily add chars while they fit.
            {
                std::string probe(newCharsPerLine, 'N');
                float probeW = ImGui::GetFont()->CalcTextSizeA(fontSize, FLT_MAX, 0.f,
                                                                probe.c_str(),
                                                                probe.c_str() + probe.size()).x;
                while (probeW + charW <= availW) {
                    ++newCharsPerLine;
                    probeW += charW;
                }
            }

            // ── Build (or rebuild) line cache ──────────────────────────────────
            if (rc.charsPerLine != newCharsPerLine || rc.lines.empty() || rc.strand != strand) {
                rc.charsPerLine = newCharsPerLine;
                rc.strand = strand;
                rc.lines.clear();
                rc.plainLines.clear();

                std::string ansiSeq, plainSeq;
                {
                    size_t hdr = rp.ansi.find('>');
                    if (hdr == std::string::npos) {
                        ImGui::PopFont();
                        ImGui::PopStyleVar(); // ItemSpacing
                        ImGui::EndChild();
                        ImGui::End();
                        toRemove.push_back(rp.uid);
                        continue;
                    }
                    size_t eol = rp.ansi.find('\n', hdr);
                    if (eol == std::string::npos) {
                        ImGui::PopFont();
                        ImGui::PopStyleVar(); // ItemSpacing
                        ImGui::EndChild();
                        ImGui::End();
                        toRemove.push_back(rp.uid);
                        continue;
                    }
                    rc.region = rp.ansi.substr(hdr + 1, eol - hdr - 1);
                    while (!rc.region.empty() && (rc.region.back() == '\r' || rc.region.back() == ' '))
                        rc.region.pop_back();
                    ansiSeq = rp.ansi.substr(eol + 1);
                    size_t s = ansiSeq.find_first_not_of("\n\r ");
                    if (s != std::string::npos) ansiSeq = ansiSeq.substr(s);
                    size_t e = ansiSeq.find_last_not_of("\n\r ");
                    if (e != std::string::npos) ansiSeq = ansiSeq.substr(0, e + 1);
                    if (strand != 0) ansiSeq = complementAnsiSeq(ansiSeq, strand == 2);
                    plainSeq = stripAnsiCodes(ansiSeq);
                }
                {
                    std::string upper;
                    upper.reserve(plainSeq.size());
                    for (unsigned char c : plainSeq) upper += (char)std::toupper(c);
                    rc.fasta = ">" + rc.region + "\n" + upper + "\n";
                }
                {
                    std::string curAnsi, curPlain;
                    int vis = 0;
                    for (size_t i = 0; i < ansiSeq.size(); ) {
                        if (ansiSeq[i] == '\033' && i + 1 < ansiSeq.size() && ansiSeq[i+1] == '[') {
                            size_t j = i + 2;
                            while (j < ansiSeq.size() && ansiSeq[j] != 'm') ++j;
                            size_t len = (j < ansiSeq.size()) ? j - i + 1 : j - i;
                            curAnsi += ansiSeq.substr(i, len);
                            i += len;
                        } else if (ansiSeq[i] == '\n' || ansiSeq[i] == '\r') {
                            ++i;
                        } else {
                            char uc = (char)std::toupper((unsigned char)ansiSeq[i]);
                            curAnsi += uc; curPlain += uc;
                            ++i; ++vis;
                            if (vis >= newCharsPerLine) {
                                rc.lines.push_back({std::move(curAnsi)});
                                rc.plainLines.push_back({std::move(curPlain)});
                                curAnsi.clear(); curPlain.clear(); vis = 0;
                            }
                        }
                    }
                    if (!curAnsi.empty()) {
                        rc.lines.push_back({std::move(curAnsi)});
                        rc.plainLines.push_back({std::move(curPlain)});
                    }
                }
                sel = SelectionState{};  // clear stale selection after reflow
            }

            if (rc.lines.empty()) {
                ImGui::PopFont();
                ImGui::PopStyleVar(); // ItemSpacing
                ImGui::EndChild();
                ImGui::End();
                toRemove.push_back(rp.uid);
                continue;
            }

            int numLines = (int)rc.lines.size();

            // With a monospace font the pixel width of a line is simply
            // chars * charW — no per-line recalibration is needed.
            float textW = rc.charsPerLine * charW;

            ImVec2 childPos = ImGui::GetWindowPos();
            float  scrollY  = ImGui::GetScrollY();
            ImDrawList* dl  = ImGui::GetWindowDrawList();

            // Capture the actual x-origin where text is drawn (may differ from childPos.x
            // by a few pixels due to borders / internal ImGui spacing).
            float textOriginX = ImGui::GetCursorScreenPos().x;

            // ── Mouse hit detection: screen → (line, col) ─────────────────────
            auto hitTest = [&]() -> std::pair<int,int> {
                ImVec2 mp  = ImGui::GetMousePos();
                float relY = (mp.y - childPos.y) + scrollY;
                float relX = mp.x - textOriginX;
                int line = std::clamp((int)(relY / rowH), 0, numLines - 1);
                int col  = std::clamp((int)std::floor(relX / charW), 0,
                                      (int)rc.plainLines[line].size());
                return {line, col};
            };

            bool hovered = ImGui::IsWindowHovered();
            if (hovered && ImGui::IsMouseClicked(0)) {
                auto [line, col] = hitTest();
                sel = {line, col, line, col, true, true};
            }
            if (sel.dragging && ImGui::IsMouseDown(0)) {
                auto [line, col] = hitTest();
                sel.endLine = line; sel.endCol = col;
            }
            if (sel.dragging && ImGui::IsMouseReleased(0)) {
                sel.dragging = false;
            }

            // ── Hover tooltip showing genomic position ────────────────────────
            if (hovered) {
                auto [line, col] = hitTest();
                int offset = 0;
                for (int li = 0; li < line && li < (int)rc.plainLines.size(); ++li)
                    offset += (int)rc.plainLines[li].size();
                offset += col;

                ImGui::SetTooltip("%s", formatTooltip(offset).c_str());
            }

            // ── Keyboard copy (Ctrl+C / Cmd+C) ────────────────────────────────
            // Check focus on the parent popup (not just the child) so the
            // shortcut works even when the child scrollbar is interacted with.
            if (ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows)) {
                ImGuiIO& io = ImGui::GetIO();
                bool copyPressed = (io.KeyCtrl || io.KeySuper) && ImGui::IsKeyPressed(ImGuiKey_C, false);
                if (copyPressed && sel.active && sel.startLine >= 0) {
                    int nSL = sel.startLine, nSC = sel.startCol;
                    int nEL = sel.endLine,   nEC = sel.endCol;
                    if (nSL > nEL || (nSL == nEL && nSC > nEC)) {
                        std::swap(nSL, nEL); std::swap(nSC, nEC);
                    }
                    std::string selText;
                    for (int li = nSL; li <= nEL && li < (int)rc.plainLines.size(); ++li) {
                        const auto& row = rc.plainLines[li];
                        int cs = std::clamp(li == nSL ? nSC : 0, 0, (int)row.size());
                        int ce = std::clamp(li == nEL ? nEC : (int)row.size(), 0, (int)row.size());
                        if (cs < ce) selText += row.substr(cs, ce - cs);
                        if (li < nEL) selText += '\n';
                    }
                    if (!selText.empty())
                        ImGui::SetClipboardText(selText.c_str());
                }
            }

            // ── Normalised selection bounds for rendering ─────────────────────
            int normSL = -1, normSC = 0, normEL = -1, normEC = 0;
            if (sel.active && sel.startLine >= 0) {
                normSL = sel.startLine; normSC = sel.startCol;
                normEL = sel.endLine;   normEC = sel.endCol;
                if (normSL > normEL || (normSL == normEL && normSC > normEC)) {
                    std::swap(normSL, normEL); std::swap(normSC, normEC);
                }
            }

            // ── Per-row rendering via list clipper ────────────────────────────
            ImGuiListClipper clipper;
            clipper.Begin(numLines, rowH);
            while (clipper.Step()) {
                for (int li = clipper.DisplayStart; li < clipper.DisplayEnd; ++li) {
                    ImVec2 cursor = ImGui::GetCursorScreenPos();

                    // Selection highlight behind text
                    if (normSL >= 0 && li >= normSL && li <= normEL) {
                        int cs = (li == normSL) ? normSC : 0;
                        int ce = (li == normEL) ? normEC : (int)rc.plainLines[li].size();
                        if (cs < ce) {
                            dl->AddRectFilled(
                                ImVec2(cursor.x + cs * charW, cursor.y),
                                ImVec2(cursor.x + ce * charW, cursor.y + rowH),
                                ImGui::GetColorU32(ImGuiCol_TextSelectedBg));
                        }
                    }

                    // ANSI colored text
                    ImVec2 clipMin(childPos.x, cursor.y);
                    ImVec2 clipMax(childPos.x + textW, cursor.y + rowH);
                    drawAnsiTextAtPos(dl,
                        ImVec2(cursor.x, cursor.y + style.FramePadding.y),
                        rc.lines[li].ansi, clipMin, clipMax);

                    ImGui::Dummy(ImVec2(textW, rowH));
                }
            }
            clipper.End();
            ImGui::PopFont();
            ImGui::PopStyleVar();  // ItemSpacing
            ImGui::EndChild();
            if (docked) plot->popupDockWant[kind] = seqTop + numLines * rowH + style.WindowPadding.y + 4.0f;
            ImGui::End();

            if (!windowOpen) {
                toRemove.push_back(rp.uid);
                cache.erase(rp.uid);
                selStates.erase(rp.uid);
            }
        }

        if (!toRemove.empty()) {
            for (int uid : toRemove) {
                cache.erase(uid);
                selStates.erase(uid);
                strandModes.erase(uid);
            }
            plot->seqPopups.erase(
                std::remove_if(plot->seqPopups.begin(), plot->seqPopups.end(),
                               [&](const Manager::GwPlot::SeqPopup& p) {
                                   return std::find(toRemove.begin(), toRemove.end(),
                                                    p.uid) != toRemove.end();
                               }),
                plot->seqPopups.end());
        }
    }

    void drawImGuiCommandStatus(Manager::GwPlot* plot) {
        if (!plot->showCommandStatus) return;

        static std::string displayedText;
        static std::vector<char> textBuf;  // InputText needs a writable buffer
        static long displayedFrame = -1;
        static bool scrollToBottom = false;
        static bool contentJustChanged = false;
        static float prevScrollY = 0.0f;
        static float prevScrollMaxY = 0.0f;
        static size_t latestStart = 0;  // where the newest output starts in displayedText

        if (displayedFrame != plot->lastCommandOutputFrame) {
            displayedFrame = plot->lastCommandOutputFrame;
            displayedText = stripAnsiCodes(plot->lastCommandOutputAnsi);
            const size_t latest = std::min(plot->lastCommandOutputLatest, plot->lastCommandOutputAnsi.size());
            latestStart = stripAnsiCodes(plot->lastCommandOutputAnsi.substr(0, latest)).size();
            while (latestStart < displayedText.size() && (displayedText[latestStart] == '\n' || displayedText[latestStart] == '\r')) {
                ++latestStart;
            }
            textBuf.assign(displayedText.begin(), displayedText.end());
            textBuf.push_back('\0');
            // Only auto-scroll if the user was already at the bottom.
            if (prevScrollMaxY <= 0.0f || prevScrollY >= prevScrollMaxY - 2.0f) {
                scrollToBottom = true;
            }
            contentJustChanged = true;
        }

        if (textBuf.empty()) textBuf.assign(1, '\0');

        auto clearHistory = [&]() {
            plot->lastCommandOutputAnsi.clear();
            plot->lastCommandOutputLatest = 0;
            displayedText.clear();
            latestStart = 0;
            textBuf.assign(1, '\0');
            plot->lastCommandOutputFrame = -1;
            displayedFrame = -1;
        };

        // Outline bin: a lid across the top with a small handle on it, and a body with rounded
        // bottom corners and two stripes. Drawn on an 18-unit grid inside the icon box, with
        // lines centred on screen pixels (not ImGui units, which are 2 pixels on a retina
        // display) so they stay sharp and symmetric at this small size
        auto drawTrashIcon = [](ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
            const float w = max.x - min.x;
            const float h = max.y - min.y;
            const float side = std::min(w, h) * 0.70f;
            const float u = side / 18.0f;
            const float ox = min.x + (w - side) * 0.5f;
            const float oy = min.y + (h - side) * 0.5f;
            float fb = ImGui::GetIO().DisplayFramebufferScale.x;
            if (fb <= 0.0f) fb = 1.0f;
            // A line 'thickness' wide covers whole pixels when its centre is on a pixel edge
            // (even width) or a pixel centre (odd width)
            const float lineOffset = (int(std::lround(thickness * fb)) % 2) ? 0.5f : 0.0f;
            auto snap = [&](float v) { return (std::floor(v * fb) + lineOffset) / fb; };
            auto X = [&](float gx) { return snap(ox + gx * u); };
            auto Y = [&](float gy) { return snap(oy + gy * u); };
            // AddLine and AddRect shift their points by half a unit; undo that so every line is
            // centred where snap() put it
            auto line = [&](float x1, float y1, float x2, float y2) {
                dl->AddLine(ImVec2(x1 - 0.5f, y1 - 0.5f), ImVec2(x2 - 0.5f, y2 - 0.5f), col, thickness);
            };

            const float lidY = Y(3.5f);
            line(X(0.0f), lidY, X(18.0f), lidY);                       // lid
            dl->PathLineTo(ImVec2(X(6.0f), lidY));                     // handle, standing on the lid
            dl->PathLineTo(ImVec2(X(6.0f), Y(0.5f)));
            dl->PathLineTo(ImVec2(X(12.0f), Y(0.5f)));
            dl->PathLineTo(ImVec2(X(12.0f), lidY));
            dl->PathStroke(col, 0, thickness);
            // Body, hanging from the lid (its top edge sits on the lid line)
            dl->AddRect(ImVec2(X(2.5f) - 0.5f, lidY - 0.5f), ImVec2(X(15.5f) + 0.5f, Y(18.0f) + 0.5f),
                        col, 2.5f * u, ImDrawFlags_RoundCornersBottom, thickness);
            line(X(6.5f), Y(6.5f), X(6.5f), Y(15.0f));                 // stripes
            line(X(11.5f), Y(6.5f), X(11.5f), Y(15.0f));
        };

        auto& io = ImGui::GetIO();
        auto& style = ImGui::GetStyle();
        // Output appears independently in the bottom-right corner.
        float pad = 10.0f;
        const float maxW = std::max(1.f, io.DisplaySize.x - pad * 2);
        const float maxH = std::max(1.f, io.DisplaySize.y - pad * 2);
        const float minW = std::min(320.f, maxW);
        const float minH = std::min(80.f, maxH);
        // Never give ImGui a minimum greater than the maximum. On narrow
        // canvases that made the Output window alternate widths every frame.
        const float limitW = std::min(maxW, std::max(minW, io.DisplaySize.x * 0.5f));
        const float limitH = std::min(maxH, std::max(minH, io.DisplaySize.y * 0.5f));
        float winW = std::min(480.f, limitW);
        float winH = std::min(400.f, limitH);
        ImVec2 pos(io.DisplaySize.x - pad, io.DisplaySize.y - pad - plot->commandBarSpace / std::max(1.f, plot->monitorScale));
        ImGui::SetNextWindowPos(pos, ImGuiCond_Appearing, ImVec2(1, 1));
        ImGui::SetNextWindowBgAlpha(plot->remoteCommand ? 1.0f : 0.85f);
        ImGui::SetNextWindowSize(ImVec2(winW, winH), ImGuiCond_Appearing);
        ImGui::SetNextWindowSizeConstraints(
            ImVec2(minW, minH),
            ImVec2(limitW, limitH));
        ImGuiWindowFlags flags = ImGuiWindowFlags_NoNav
                               | ImGuiWindowFlags_NoSavedSettings;
        bool visible = Themes::UI::begin("Output", &plot->showCommandStatus, flags);
        if (closeOnEscape(&plot->showCommandStatus)) plot->redraw = true;
        if (visible) {
            // ── Title-bar icons (copy left of trash, trash left of close) ─────
            {
                float titleBarH = ImGui::GetFrameHeight();
                float iconSide = titleBarH - 6.0f;
                ImVec2 winPos = ImGui::GetWindowPos();
                float winWidth = ImGui::GetWindowWidth();
                float rightInset = 2.0f;
                float topInset = 3.0f;
                PopupTitleIconClip titleIconClip;
                ImDrawList* fgDl = titleIconClip.drawList;
                ImVec2 mp = io.MousePos;
                float iconStroke = iconStrokeThickness(plot->monitorScale);

                auto drawTitleIcon = [&](float slotFromRight, const char* tooltip,
                                         const auto& iconDrawer, auto&& onClick) {
                    float minX = winPos.x + winWidth - titleBarH * (1.0f + slotFromRight) - rightInset;
                    ImVec2 iconMin(minX, winPos.y + topInset);
                    ImVec2 iconMax(iconMin.x + iconSide, iconMin.y + iconSide);
                    bool hov = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem) && mp.x >= iconMin.x && mp.x <= iconMax.x
                            && mp.y >= iconMin.y && mp.y <= iconMax.y;
                    if (hov) {
                        fgDl->AddRectFilled(iconMin, iconMax,
                                            ImGui::GetColorU32(ImGuiCol_ButtonHovered),
                                            style.FrameRounding);
                        ImGui::SetTooltip("%s", tooltip);
                    }
                    ImU32 col = hov ? ImGui::GetColorU32(ImGuiCol_Text)
                                    : ImGui::GetColorU32(ImGuiCol_Text, 0.7f);
                    iconDrawer(fgDl, iconMin, iconMax, col, iconStroke);
                    if (hov && ImGui::IsMouseClicked(0)) {
                        onClick();
                    }
                };

                drawTitleIcon(2.0f, "Copy output", drawClipboardIcon, [&]() {
                    ImGui::SetClipboardText(displayedText.c_str());
                });

                drawTitleIcon(1.0f, "Clear output history", drawTrashIcon, [&]() {
                    clearHistory();
                });
            }

            ImVec2 avail = ImGui::GetContentRegionAvail();
            ImVec2 size(avail.x, std::max(40.0f, avail.y));

            ImFont* font = plot->monoFont ? plot->monoFont : ImGui::GetFont();
            ImGui::PushFont(font);

            // One read-only, word-wrapped text box filling the window: selectable with the
            // mouse, and its own scrollbar is the only one
            ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
            ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);
            if (displayedText.empty()) {
                const ImVec2 start = ImGui::GetCursorPos();
                ImGui::SetCursorPos(ImVec2(start.x + style.FramePadding.x, start.y + style.FramePadding.y));
                ImGui::TextDisabled("No output yet");
                ImGui::SetCursorPos(start);
            }
            ImGui::InputTextMultiline("##cmdoutput", textBuf.data(), textBuf.size(), size,
                                      ImGuiInputTextFlags_ReadOnly | ImGuiInputTextFlags_WordWrap);
            ImGui::PopStyleVar();
            ImGui::PopStyleColor();
            auto& children = ImGui::GetCurrentWindow()->DC.ChildWindows;
            ImGuiWindow* scrollChild = children.empty() ? nullptr : children.back();

            // Older output is drawn in a softer grey, and a chevron in the margin marks where the
            // newest output begins. The text stays one selectable box: the glyphs InputText drew
            // above the newest output's first line are recoloured afterwards
            if (scrollChild && latestStart > 0 && latestStart < displayedText.size()) {
                ImGuiContext& g = *GImGui;
                // The line the newest output starts on, laid out as InputText lays out wrapped text:
                // inset by FramePadding inside its child window, with room kept for the scrollbar
                const ImVec2 textOrigin(scrollChild->ContentRegionRect.Min.x + style.FramePadding.x,
                                        scrollChild->ContentRegionRect.Min.y + style.FramePadding.y);
                const float wrapW = std::max(1.0f, scrollChild->ContentRegionRect.Max.x - textOrigin.x
                                                   + (scrollChild->ScrollbarY ? 0.0f : -style.ScrollbarSize));
                const char* buf = displayedText.c_str();
                const char* end = buf + displayedText.size();
                int line = 0;
                for (const char* s = buf; s < end && (size_t)(s - buf) < latestStart; s = (*s == '\n') ? s + 1 : s) {
                    ++line;
                    s = ImFontCalcWordWrapPositionEx(g.Font, g.FontSize, s, end, wrapW, ImDrawTextFlags_WrapKeepBlanks);
                }
                const float latestY = textOrigin.y + line * g.FontSize;

                const auto& pal = Themes::UI::palette();
                const ImU32 textCol = ImGui::GetColorU32(ImGuiCol_Text);
                const ImU32 olderCol = ImGui::GetColorU32(ImLerp(pal.text, pal.textMuted, 0.75f));
                ImDrawList* textDl = scrollChild->DrawList;
                for (int i = 0; i + 3 < textDl->VtxBuffer.Size;) {
                    ImDrawVert* v = &textDl->VtxBuffer[i];
                    if (v[0].col == textCol && v[1].col == textCol && v[2].col == textCol && v[3].col == textCol) {
                        if ((v[0].pos.y + v[2].pos.y) * 0.5f < latestY) {
                            for (int k = 0; k < 4; ++k) v[k].col = olderCol;
                        }
                        i += 4;
                    } else {
                        ++i;
                    }
                }

                // Chevron in the left margin, on the newest output's first line
                const float h = std::round(g.FontSize * 0.45f);
                const float cy = std::floor(latestY + g.FontSize * 0.5f) + 0.5f;
                const float x1 = std::floor(textOrigin.x) - 3.5f;
                const float x0 = x1 - h * 0.5f;
                ImDrawList* dl = ImGui::GetWindowDrawList();
                dl->PushClipRect(scrollChild->Rect().Min, scrollChild->Rect().Max, true);
                dl->PathLineTo(ImVec2(x0, cy - h * 0.5f));
                dl->PathLineTo(ImVec2(x1, cy));
                dl->PathLineTo(ImVec2(x0, cy + h * 0.5f));
                dl->PathStroke(ImGui::GetColorU32(pal.accent), 0, std::max(1.5f, iconStrokeThickness(plot->monitorScale) * 1.5f));
                dl->PopClipRect();
            }

            if (scrollChild) {
                if (scrollToBottom) {
                    ImGui::SetScrollY(scrollChild, scrollChild->ScrollMax.y);
                    if (!contentJustChanged &&
                        scrollChild->Scroll.y >= scrollChild->ScrollMax.y - 2.0f) {
                        scrollToBottom = false;
                    }
                }
                contentJustChanged = false;
                prevScrollY = scrollChild->Scroll.y;
                prevScrollMaxY = scrollChild->ScrollMax.y;
            } else {
                contentJustChanged = false;
            }

            ImGui::PopFont();
        }
        ImGui::End();
    }

} // namespace Menu
