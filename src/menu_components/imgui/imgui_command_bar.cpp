// imgui_command_bar.cpp
// Command bar docked along the bottom edge. Replaces the Skia command box when the
// ImGui overlay is running, and keeps its look: menu-coloured strip, plain text, a
// list of commands above it with a dot on the selected one and a tick on switches
// that are on.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <strings.h>
#include <vector>

#include "help.h"
#include "menu.h"
#include "plot_manager.h"

#include "imgui.h"
#include "imgui_internal.h"

namespace Menu {

namespace {

struct CommandBarState {
    char buf[1024] = {};
    std::string lastText;             // text after the previous frame, to spot user edits
    std::vector<std::string> matches; // commands, then feature names, offered for the current text
    size_t commandMatches = 0;        // matches before this index are commands
    size_t trackMatches = 0;          // then before this one features of the tracks, then genes GW knows itself
    std::vector<std::string> choices; // what each match does, when they are the ways to sort, else empty
    std::string matchedFor;           // the text 'matches' was made for
    int selected = -1;                // row in matches, -1 for none
    int historyPos = -1;              // index into commandHistory, -1 when not browsing
    bool focusInput = false;          // give the text box the keyboard
    bool cursorToEnd = false;
    bool scrollToSelected = false;
    bool wasActive = false;
    bool wasCapturing = false;
    bool popupHeld = false;           // pointer is down on the list, so the text box lost the keyboard
    bool popupShown = false;
    ImRect popupRect;
    std::string replace;              // text to put in the active text box
    bool hasReplace = false;
    Manager::GwPlot* plot = nullptr;
};

CommandBarState& barState() {
    static CommandBarState s;
    return s;
}

ImVec4 paintColor(const SkPaint& paint, float alpha = 1.0f) {
    const SkColor c = paint.getColor();
    return ImVec4(SkColorGetR(c) / 255.f, SkColorGetG(c) / 255.f, SkColorGetB(c) / 255.f, alpha);
}

void setBarText(CommandBarState& s, const std::string& text) {
    std::snprintf(s.buf, sizeof(s.buf), "%s", text.c_str());
    s.lastText = s.buf;
    if (s.plot) s.plot->setCommandText(s.buf);
}

void updateMatches(CommandBarState& s) {
    s.plot->updateFeatureNames();
    // the index finishing in the background also changes the list
    const std::string key = std::string(s.buf) + (s.plot->featureNames ? "#" + std::to_string(s.plot->featureNames->size()) : "") +
                            "#" + s.plot->reference;
    if (key == s.matchedFor) return;
    s.matchedFor = key;
    s.matches.clear();
    const size_t len = std::strlen(s.buf);
    for (const char* cmd : Help::listedCommands()) {
        if (std::strncmp(cmd, s.buf, len) == 0 && cmd[len] != '\0') s.matches.emplace_back(cmd);
    }
    s.choices.clear();
    if (std::strncmp(s.buf, "sort ", 5) == 0) {  // the ways to sort, with the tags of the reads in view
        auto offer = [&](Utils::SortType sort, const std::string& label) {
            const std::string text = sortCommand(sort);
            if (text.compare(0, len, s.buf) != 0 || text.size() == len) return;
            s.matches.push_back(text);
            s.choices.push_back(label);
        };
        for (const auto& g : Utils::sortGroups()) offer(g.type, g.label);
        for (const auto& t : sortTagChoices(s.plot)) offer(t.sort, t.label);
    }
    s.commandMatches = s.trackMatches = s.matches.size();
    // Feature names (genes...) once two characters of a single word are typed
    if (len >= 2 && std::strchr(s.buf, ' ') == nullptr && std::strchr(s.buf, ':') == nullptr) {
        for (const auto* f : s.plot->featureNamesStartingWith(s.buf, 40)) s.matches.push_back(f->name);
        s.trackMatches = s.matches.size();
        for (auto& name : s.plot->builtInGenesStartingWith(s.buf, 20)) s.matches.push_back(std::move(name));
    }
    if (s.selected >= (int)s.matches.size()) s.selected = -1;
}

bool isFeatureRow(const CommandBarState& s, int i) { return i >= (int)s.commandMatches; }

// Commands that run as soon as they are picked from the list
bool runsWithoutArguments(const Manager::GwPlot* plot, const char* cmd) {
    return Help::runsNow(cmd) || (std::strcmp(cmd, "online") == 0 && !plot->opts.genome_tag.empty());
}

int commandBarCallback(ImGuiInputTextCallbackData* data) {
    auto& s = *static_cast<CommandBarState*>(data->UserData);
    auto replaceText = [&](const std::string& text) {
        data->DeleteChars(0, data->BufTextLen);
        data->InsertChars(0, text.c_str());
        data->CursorPos = data->SelectionStart = data->SelectionEnd = data->BufTextLen;
        s.lastText = text;
    };
    if (data->EventFlag == ImGuiInputTextFlags_CallbackAlways) {
        if (s.hasReplace) {
            replaceText(s.replace);
            s.hasReplace = false;
            s.cursorToEnd = false;
        } else if (s.cursorToEnd) {
            data->CursorPos = data->SelectionStart = data->SelectionEnd = data->BufTextLen;
            s.cursorToEnd = false;
        }
    } else if (data->EventFlag == ImGuiInputTextFlags_CallbackCompletion) {
        std::string text(data->Buf, data->BufTextLen);
        if (s.plot->tabCompleteCommand(text)) {
            replaceText(text);
            s.selected = -1;
        } else if (s.matches.size() == 1 || (s.commandMatches == 1 && s.trackMatches == 1)) {
            replaceText(s.matches.front());
            s.selected = -1;
        } else if (!s.matches.empty()) {
            s.selected = (s.selected + 1) % (int)s.matches.size();
            s.scrollToSelected = true;
        }
    } else if (data->EventFlag == ImGuiInputTextFlags_CallbackHistory) {
        const auto& history = s.plot->commandHistory;
        const bool up = data->EventKey == ImGuiKey_UpArrow;
        const int n = (int)s.matches.size();
        if (s.selected >= 0) {  // moving through the list
            s.selected += up ? -1 : 1;
            if (s.selected >= n) s.selected = n - 1;
            s.scrollToSelected = true;
        } else if (up && !history.empty()) {
            s.historyPos = s.historyPos < 0 ? (int)history.size() - 1 : std::max(0, s.historyPos - 1);
            replaceText(history[s.historyPos]);
        } else if (!up && s.historyPos >= 0) {
            ++s.historyPos;
            if (s.historyPos >= (int)history.size()) {
                s.historyPos = -1;
                replaceText("");
            } else {
                replaceText(history[s.historyPos]);
            }
        } else if (!up && n > 0) {
            s.selected = 0;
            s.scrollToSelected = true;
        }
    }
    return 0;
}

// "chr1:1,234,567" for the pointer over a region of the plot, else empty
std::string positionUnderPointer(const Manager::GwPlot* plot) {
    const ImGuiIO& io = ImGui::GetIO();
    if (plot->mode != Manager::Show::SINGLE || plot->regions.empty() || !ImGui::IsMousePosValid(&io.MousePos) ||
        pointerOverOtherWindow()) return "";
    const float ms = std::max(1.f, plot->monitorScale);
    const float x = io.MousePos.x * ms, y = io.MousePos.y * ms;
    if (x < 0 || x >= plot->drawingWidth() || y < plot->topMenuSpace || y > plot->fb_height - plot->sliderSpace) return "";
    const int idx = std::clamp(plot->regionAt(x), 0, (int)plot->regions.size() - 1);
    const Utils::Region& rgn = plot->regions[idx];
    const double span = (double)rgn.end - (double)rgn.start;
    const double width = plot->regionW(idx) - plot->gap * 2;
    if (span <= 0 || width <= 0) return "";
    const double offset = plot->regionLeft(idx) + plot->gap;
    if (x < offset || x > offset + width) return "";
    const int pos = (int)((x - offset) / (width / span)) + rgn.start;
    return rgn.chrom + ":" + Utils::formatNum(pos);
}

void runCommand(Manager::GwPlot* plot, CommandBarState& s, const std::string& text, bool& redraw) {
    s.buf[0] = '\0';
    s.lastText.clear();
    s.selected = s.historyPos = -1;
    s.popupHeld = false;
    try {
        plot->submitCommand(text);
    } catch (Manager::CloseException&) {
        if (plot->window) glfwSetWindowShouldClose(plot->window, GLFW_TRUE);
    }
    ImGui::SetWindowFocus(nullptr);  // keys go back to the plot
    redraw = true;
}

// A list row was chosen with Enter or the pointer
void chooseCommand(Manager::GwPlot* plot, CommandBarState& s, int row, bool& redraw) {
    if (row < 0 || row >= (int)s.matches.size()) return;
    const std::string picked = s.matches[row];
    if (isFeatureRow(s, row)) {  // a gene or other named feature: go there
        runCommand(plot, s, picked, redraw);
        return;
    }
    const char* cmd = picked.c_str();
    if (!s.choices.empty() || runsWithoutArguments(plot, cmd)) {
        runCommand(plot, s, cmd, redraw);
        return;
    }
    setBarText(s, std::string(cmd) + " ");
    s.replace = s.buf;
    s.hasReplace = true;
    s.selected = s.historyPos = -1;
    s.focusInput = true;
}

// List of commands above the bar. Returns the row chosen with the pointer, or -1.
int drawCommandList(Manager::GwPlot* plot, CommandBarState& s, float barTop) {
    const ImGuiIO& io = ImGui::GetIO();
    const Themes::BaseTheme& theme = plot->opts.theme;
    const float ms = std::max(1.f, plot->monitorScale);
    const float lineH = ImGui::GetTextLineHeight();
    const float charW = ImGui::CalcTextSize("0").x;
    const float padT = lineH * 0.3f;
    const float step = lineH + padT;
    const float textX = 25.f + charW * 3.f;  // the bar's text starts at 25 + 14 / scale
    const int n = (int)s.matches.size();

    float longest = 0;
    for (const char* cmd : Help::listedCommands()) longest = std::max(longest, ImGui::CalcTextSize(cmd).x);
    for (const auto& text : s.matches) if (!s.choices.empty()) longest = std::max(longest, ImGui::CalcTextSize(text.c_str()).x);
    const float tagW = ImGui::CalcTextSize("  feature").x;
    for (int i = (int)s.commandMatches; i < n; ++i) longest = std::max(longest, ImGui::CalcTextSize(s.matches[i].c_str()).x + tagW);
    const float roomAbove = barTop - plot->topMenuSpace / ms - padT * 2;
    const int rows = std::max(1, std::min({n, 12, (int)((roomAbove - padT * 2) / step)}));
    const float scrollbar = n > rows ? ImGui::GetStyle().ScrollbarSize : 0;
    // What each command does goes beside its name where there is room. Widths are of every command, so
    // the list does not change size as the text is typed
    float widest = 0;
    for (const char* cmd : Help::listedCommands()) widest = std::max(widest, ImGui::CalcTextSize(Help::findCommand(cmd)->summary).x);
    const float summaryX = textX + longest + charW * 3;
    const bool summaries = s.commandMatches > 0 && io.DisplaySize.x - summaryX > charW * 30;
    const float width = std::min(io.DisplaySize.x, (summaries ? summaryX + widest : textX + longest) + charW * 2 + scrollbar);
    const float height = std::floor(rows * step + padT * 2);

    ImGui::SetNextWindowPos(ImVec2(0, barTop - height), ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(width, height), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, padT));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 10.f / ms);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
    ImGui::PushStyleColor(ImGuiCol_WindowBg, paintColor(theme.bgMenu));
    ImGui::PushStyleColor(ImGuiCol_ScrollbarBg, ImVec4(0, 0, 0, 0));
    ImGui::Begin("##command_list", nullptr,
                 ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
                 ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoSavedSettings |
                 ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav);
    ImGui::BringWindowToDisplayFront(ImGui::GetCurrentWindow());
    s.popupRect = ImGui::GetCurrentWindow()->Rect();

    const ImU32 textCol = ImGui::GetColorU32(paintColor(theme.tcDel));
    const ImU32 markCol = ImGui::GetColorU32(paintColor(theme.lcBright));
    const bool pointerMoved = io.MouseDelta.x != 0 || io.MouseDelta.y != 0;
    const float rowW = ImGui::GetContentRegionAvail().x;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    int chosen = -1;
    const ImU32 dimCol = ImGui::GetColorU32(ImGuiCol_TextDisabled);
    for (int i = 0; i < n; ++i) {
        const char* cmd = s.matches[i].c_str();
        const ImVec2 p = ImGui::GetCursorScreenPos();
        ImGui::PushID(i);
        if (ImGui::InvisibleButton("##row", ImVec2(rowW, step))) chosen = i;
        ImGui::PopID();
        if (ImGui::IsItemHovered() && pointerMoved) s.selected = i;  // the dot follows the pointer
        const float midY = p.y + step * 0.5f;
        if (i == s.selected) {
            dl->AddCircleFilled(ImVec2(25.f + charW * 0.5f, midY), std::max(2.f, 3.f / ms + 1.f), markCol);
            if (s.scrollToSelected) {
                ImGui::SetScrollHereY(0.5f);
                s.scrollToSelected = false;
            }
        }
        std::string name = cmd;
        if (isFeatureRow(s, i)) {
            dl->AddText(ImVec2(textX, p.y + padT * 0.5f), textCol, cmd);
            const float w = ImGui::CalcTextSize(cmd).x;
            dl->AddText(ImVec2(textX + w + charW, p.y + padT * 0.5f), dimCol, i < (int)s.trackMatches ? "feature" : "gene");
            continue;
        }
        if (getCommandSwitchValue(plot->opts, name, plot->drawLine) == 1) {
            const float x = 25.f;
            dl->PathLineTo(ImVec2(x + charW * 1.5f, midY));
            dl->PathLineTo(ImVec2(x + charW * 1.8f, midY + lineH * 0.25f));
            dl->PathLineTo(ImVec2(x + charW * 2.4f, midY - lineH * 0.35f));
            dl->PathStroke(markCol, 0, std::max(1.f, 1.5f / ms + 0.5f));
        }
        dl->AddText(ImVec2(textX, p.y + padT * 0.5f), textCol, cmd);
        if (summaries) {
            const ImVec2 at(summaryX, p.y + padT * 0.5f);
            const float right = p.x + rowW - charW;
            ImGui::PushStyleColor(ImGuiCol_Text, dimCol);
            ImGui::RenderTextEllipsis(dl, at, ImVec2(right, p.y + step), right, s.choices.empty() ? Help::findCommand(name)->summary : s.choices[i].c_str(), nullptr, nullptr);
            ImGui::PopStyleColor();
        }
    }
    ImGui::End();
    ImGui::PopStyleColor(2);
    ImGui::PopStyleVar(5);
    return chosen;
}

// Above the bar once a command is typed: its arguments, and what it does
void drawUsage(Manager::GwPlot* plot, const CommandBarState& s, float barTop) {
    const Help::Command* c = Help::findCommand(s.buf);
    if (!c) return;
    const Themes::BaseTheme& theme = plot->opts.theme;
    const float ms = std::max(1.f, plot->monitorScale);
    const float padT = ImGui::GetTextLineHeight() * 0.3f, charW = ImGui::CalcTextSize("0").x;
    ImGui::SetNextWindowPos(ImVec2(0, barTop), ImGuiCond_Always, ImVec2(0, 1));
    ImGui::SetNextWindowSizeConstraints(ImVec2(0, 0), ImVec2(ImGui::GetIO().DisplaySize.x, FLT_MAX));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(25.f + 14.f / ms, padT * 1.5f));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 10.f / ms);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.f);
    ImGui::PushStyleColor(ImGuiCol_WindowBg, paintColor(theme.bgMenu));
    ImGui::PushStyleColor(ImGuiCol_Text, paintColor(theme.tcDel));
    ImGui::Begin("##command_usage", nullptr,
                 ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoInputs | ImGuiWindowFlags_NoSavedSettings |
                 ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_AlwaysAutoResize);
    ImGui::BringWindowToDisplayFront(ImGui::GetCurrentWindow());
    const Help::Setting* setting = nullptr;
    if (std::strcmp(c->name, "set") == 0) {  // once one is named, what that is
        std::istringstream words(s.buf);
        std::string name;
        words >> name >> name;
        setting = Help::findSetting(name);
    }
    if (setting) ImGui::Text("set %s value", setting->key);
    else ImGui::Text("%s %s", c->name, c->args);
    const std::string more = setting ? setting->summary : std::string(c->summary) + ".  'help " + c->name + "' for more";
    if (ImGui::GetIO().DisplaySize.x - ImGui::GetItemRectMax().x > ImGui::CalcTextSize(more.c_str()).x + charW * 5) ImGui::SameLine(0, charW * 3);
    ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
    ImGui::PushTextWrapPos(ImGui::GetIO().DisplaySize.x - charW);
    ImGui::TextUnformatted(more.c_str());
    ImGui::PopTextWrapPos();
    ImGui::PopStyleColor();
    ImGui::End();
    ImGui::PopStyleColor(2);
    ImGui::PopStyleVar(3);
}

// In the bar after the text, what the command is set to now
void drawCurrentValue(Manager::GwPlot* plot, const CommandBarState& s, const ImRect& box) {
    const std::string value = currentValue(plot, s.buf);
    if (value.empty()) return;
    const float charW = ImGui::CalcTextSize("0").x;
    const ImVec2 pad = ImGui::GetStyle().FramePadding;
    const ImVec2 at(box.Min.x + pad.x + ImGui::CalcTextSize(s.buf).x + charW * 3, box.Min.y + pad.y);
    const float right = box.Max.x - pad.x;
    if (right - at.x < std::min(charW * 14, ImGui::CalcTextSize(value.c_str()).x)) return;  // no room beside a long command
    ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
    ImGui::RenderTextEllipsis(ImGui::GetWindowDrawList(), at, ImVec2(right, box.Max.y), right, value.c_str(), nullptr, nullptr);
    ImGui::PopStyleColor();
}

} // namespace

void drawImGuiCommandBar(Manager::GwPlot* plot, bool& redraw) {
    auto& s = barState();
    s.plot = plot;
    const bool capturing = plot->commandBoxOpen();
    if (plot->mode == Manager::Show::SETTINGS || (!plot->commandBarVisible && !capturing && !s.wasActive)) {
        s.wasCapturing = capturing;
        s.popupShown = false;
        return;
    }
    const ImGuiIO& io = ImGui::GetIO();
    const Themes::BaseTheme& theme = plot->opts.theme;
    const float ms = std::max(1.f, plot->monitorScale);

    // '/' or ':' was pressed, or the legacy key path changed the text
    if (capturing && !s.wasCapturing && !s.wasActive) {
        s.selected = s.historyPos = -1;
        s.focusInput = true;
        s.cursorToEnd = true;
    }
    if (!s.wasActive && !s.hasReplace) {
        if (capturing && plot->inputText != s.buf) {
            std::snprintf(s.buf, sizeof(s.buf), "%s", plot->inputText.c_str());
            s.lastText = s.buf;
        } else if (!capturing && s.wasCapturing) {
            s.buf[0] = '\0';
            s.lastText.clear();
        }
    }

    // Same height as the top menu bar. When hidden it only appears while typing, over the slider.
    float barH = plot->topMenuSpace / ms;
    if (barH <= 0) barH = ImGui::GetFrameHeight() + 8.f;
    const float barTop = io.DisplaySize.y - barH;
    const float barW = (float)(plot->fb_width - plot->dockWidth()) / ms;  // under the plot and the page scroll bar

    ImGui::SetNextWindowPos(ImVec2(0, barTop), ImGuiCond_Always);
    ImGui::SetNextWindowSize(ImVec2(barW, barH), ImGuiCond_Always);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.f);
    ImGui::PushStyleColor(ImGuiCol_WindowBg, paintColor(theme.bgMenu));
    ImGui::PushStyleColor(ImGuiCol_FrameBg, ImVec4(0, 0, 0, 0));
    ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, ImVec4(0, 0, 0, 0));
    ImGui::PushStyleColor(ImGuiCol_FrameBgActive, ImVec4(0, 0, 0, 0));
    ImGui::PushStyleColor(ImGuiCol_Text, paintColor(theme.tcDel));
    ImGui::PushStyleColor(ImGuiCol_TextDisabled, ImVec4(0.5f, 0.5f, 0.5f, 1.0f));
    ImGui::PushStyleColor(ImGuiCol_InputTextCursor, paintColor(theme.lcBright));
    ImGui::Begin("##command_bar", nullptr,
                 ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                 ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoScrollWithMouse);
    ImGuiWindow* barWindow = ImGui::GetCurrentWindow();

    const float textX = 25.f + 14.f / ms - ImGui::GetStyle().FramePadding.x;
    ImGui::SetCursorPos(ImVec2(textX, (barH - ImGui::GetFrameHeight()) * 0.5f));
    ImGui::SetNextItemWidth(std::max(1.f, barW - textX - 14.f / ms));
    if (s.focusInput) {
        ImGui::SetKeyboardFocusHere();
        s.focusInput = false;
        s.cursorToEnd = true;
    }
    std::string hint = positionUnderPointer(plot);
    if (hint.empty() && plot->startupHints) hint = "Enter command  /";
    commandBarInputId = ImGui::GetID("##command_input");
    const bool entered = ImGui::InputTextWithHint(
        "##command_input", hint.c_str(), s.buf, sizeof(s.buf),
        ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_CallbackAlways |
        ImGuiInputTextFlags_CallbackCompletion | ImGuiInputTextFlags_CallbackHistory,
        commandBarCallback, &s);
    const bool active = ImGui::IsItemActive();
    const bool focused = active || ImGui::IsWindowFocused();
    if (active) drawCurrentValue(plot, s, ImRect(ImGui::GetItemRectMin(), ImGui::GetItemRectMax()));
    ImGui::End();
    ImGui::PopStyleColor(7);
    ImGui::PopStyleVar(5);

    // Sits beneath other windows until it is selected
    if (!focused) ImGui::BringWindowToDisplayBack(barWindow);

    if (active) {
        if (!plot->commandBoxOpen()) plot->setCommandCapture(true);
        if (s.lastText != s.buf) {  // typed, pasted or deleted
            s.lastText = s.buf;
            s.selected = s.historyPos = -1;
        }
        if (plot->inputText != s.buf) plot->setCommandText(s.buf);
    }
    updateMatches(s);

    if (entered) {
        if (s.selected >= 0 && s.selected < (int)s.matches.size()) {
            chooseCommand(plot, s, s.selected, redraw);
        } else if (!plot->remoteCommand && needsValue(s.buf)) {  // the bar shows the value: wait for a new one
            std::string text = s.buf;
            Utils::rtrim(text);
            setBarText(s, text + " ");
            s.replace = s.buf;
            s.hasReplace = s.focusInput = true;
        } else {
            runCommand(plot, s, s.buf, redraw);
        }
    } else if (!active && s.wasActive) {
        if (s.popupShown && s.popupRect.Contains(io.MousePos) && ImGui::IsMouseDown(0)) {
            s.popupHeld = true;  // scrolling or picking from the list
        } else {
            if (ImGui::IsKeyPressed(ImGuiKey_Escape, false)) {
                s.buf[0] = '\0';
                s.lastText.clear();
                ImGui::SetWindowFocus(nullptr);
            }
            s.selected = s.historyPos = -1;
            plot->setCommandCapture(false);
            plot->setCommandText(s.buf);
            redraw = true;
        }
    }

    const bool listWanted = plot->commandBoxOpen() && !s.matches.empty() &&
                            (active || s.popupHeld || s.focusInput || s.hasReplace);
    s.popupShown = false;
    if (listWanted) {
        const int chosen = drawCommandList(plot, s, barTop);
        s.popupShown = true;
        if (chosen >= 0) {
            s.popupHeld = false;
            chooseCommand(plot, s, chosen, redraw);
        } else if (s.popupHeld && !ImGui::IsMouseDown(0)) {
            s.popupHeld = false;
            s.focusInput = true;
        }
    } else {
        s.popupHeld = false;
        if (active) drawUsage(plot, s, barTop);
    }

    // The loop sleeps between events; a pending focus change needs one more frame
    if ((s.focusInput || s.hasReplace || s.popupHeld) && plot->window) glfwPostEmptyEvent();

    s.wasActive = active;
    s.wasCapturing = plot->commandBoxOpen();
}

} // namespace Menu
