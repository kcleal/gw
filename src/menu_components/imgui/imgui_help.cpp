// imgui_help.cpp
// Help window: what the colours and symbols mean, the commands, hot keys and settings, and links to
// the website. All the text comes from help.cpp, which the terminal and command box use too

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif

#include "help.h"
#include "menu.h"
#include "plot_manager.h"
#include "plot_commands.h"
#include "imgui.h"
#include "ui_style.h"

namespace Menu {

namespace {

ImU32 paintU32(const SkPaint& p, float alpha = 1.0f) {
    const SkColor c = p.getColor();
    return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), (int)(SkColorGetA(c) * alpha));
}

ImU32 colorU32(SkColor c) { return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), SkColorGetA(c)); }

ImU32 themeU32(Themes::BaseTheme& theme, int paint) {
    int a = 255, r = 128, g = 128, b = 128;
    if (paint >= 0) theme.getPaintARGB(paint, a, r, g, b);
    return IM_COL32(r, g, b, a);
}

// Text centred on c, in the plot's ink
void glyphText(ImDrawList* dl, ImVec2 c, ImU32 col, const char* text, float size = 11.5f) {
    ImFont* font = ImGui::GetFont();
    const ImVec2 ts = font->CalcTextSizeA(size, FLT_MAX, 0.0f, text);
    dl->AddText(font, size, ImVec2(c.x - ts.x * 0.5f, c.y - ts.y * 0.5f), col, text);
}

// A read from x0 to x1, pointed at the end it faces
void readShape(ImDrawList* dl, float x0, float x1, float y, ImU32 fill, bool reverse, ImU32 edge = 0) {
    const float h = 5.0f, slop = 5.0f;
    ImVec2 pts[5];
    if (reverse) {
        const ImVec2 p[5] = {{x0 + slop, y - h}, {x1, y - h}, {x1, y + h}, {x0 + slop, y + h}, {x0, y}};
        std::copy(p, p + 5, pts);
    } else {
        const ImVec2 p[5] = {{x0, y - h}, {x1 - slop, y - h}, {x1, y}, {x1 - slop, y + h}, {x0, y + h}};
        std::copy(p, p + 5, pts);
    }
    dl->AddConvexPolyFilled(pts, 5, fill);
    if (edge) dl->AddPolyline(pts, 5, edge, ImDrawFlags_Closed, 1.5f);
}

// Each mark as the plot draws it, with the theme's colours
void drawGlyph(ImDrawList* dl, ImVec2 c, const Help::Symbol& symbol, Manager::GwPlot* plot) {
    using G = Help::Glyph;
    auto& t = plot->opts.theme;
    const ImU32 col = themeU32(t, symbol.paint);
    const ImU32 read = paintU32(t.fcNormal), back = paintU32(t.bgPaint), ink = paintU32(t.tcDel), line = paintU32(t.lcJoins);
    const float w = 32.0f;  // half the length of a read
    const float l = c.x - w, r = c.x + w, top = c.y - 5.0f, bottom = c.y + 5.0f;
    auto block = [&](float x0, float y0, float x1, float y1, ImU32 fill) { dl->AddRectFilled(ImVec2(x0, y0), ImVec2(x1, y1), fill); };
    auto rule = [&](float x0, float x1, float y, ImU32 k, float thick = 1.0f) { dl->AddLine(ImVec2(x0, y), ImVec2(x1, y), k, thick); };
    auto genotype = [&](int kind) {
        const auto* k = Utils::GENOTYPE_RGBA[kind];
        return IM_COL32(k[0], k[1], k[2], k[3]);
    };
    switch (symbol.glyph) {
        case G::Read:
        case G::ReadFaint: readShape(dl, l, r, c.y, col, false); break;
        case G::ReadReverse: readShape(dl, l, r, c.y, col, true); break;
        case G::ReadMateColour:
            for (int i = 0; i < 3; ++i) readShape(dl, l + i * 22.0f, l + i * 22.0f + 20.0f, c.y, paintU32(t.mate_fc[(size_t)(3 + i * 7)]), false);
            break;
        case G::ReadTagColours:
            for (int i = 0; i < 3; ++i) readShape(dl, l + i * 22.0f, l + i * 22.0f + 20.0f, c.y, colorU32(Drawing::getTagColour(i)), false);
            break;
        case G::EdgeSplit:
        case G::EdgeMateUnmapped:
        case G::EdgeSelected: readShape(dl, l, r, c.y, read, false, col); break;
        case G::LinkedReads:
            rule(c.x - 12, c.x + 12, c.y, col);
            readShape(dl, l, c.x - 10, c.y, col, false);
            readShape(dl, c.x + 10, r, c.y, col, true);
            break;
        case G::DeletionGap:
            block(l, top, c.x - 14, bottom, read);
            readShape(dl, c.x + 14, r, c.y, read, false);
            rule(c.x - 14, c.x - 8, c.y, col, 1.5f);
            rule(c.x + 8, c.x + 14, c.y, col, 1.5f);
            glyphText(dl, c, ink, "52");
            break;
        case G::DeletionCut:
            readShape(dl, l, r, c.y, col, false);
            block(c.x - 1.5f, top, c.x + 1.5f, bottom, back);
            break;
        case G::DeletionDot:
            readShape(dl, l, r, c.y, read, false);
            dl->AddCircleFilled(c, 3.5f, col);
            break;
        case G::InsertionBar:
            readShape(dl, l, r, c.y, read, false);
            block(c.x - 1, top, c.x + 1, bottom, col);
            block(c.x - 3, top, c.x + 3, top + 1.5f, col);
            block(c.x - 3, bottom - 1.5f, c.x + 3, bottom, col);
            break;
        case G::InsertionText:
            readShape(dl, l, r, c.y, read, false);
            block(c.x - 9, top, c.x + 9, bottom, col);
            glyphText(dl, c, paintU32(t.tcIns), "52", 10.5f);
            break;
        case G::SoftClip:
            readShape(dl, l, r, c.y, read, false);
            block(l, top, l + 20, bottom, col);
            break;
        case G::SoftClipBases: {
            readShape(dl, l + 20, r, c.y, read, false);
            const SkPaint* bases[] = {&t.fcA, &t.fcC, &t.fcT, &t.fcG};
            for (int i = 0; i < 4; ++i) block(l + i * 5.0f, top, l + i * 5.0f + 4.5f, bottom, paintU32(*bases[i]));
            break;
        }
        case G::Mismatch: {
            readShape(dl, l, r, c.y, read, false);
            const SkPaint* bases[] = {&t.fcA, &t.fcC, &t.fcG, &t.fcT};
            for (int i = 0; i < 4; ++i) block(c.x - 24 + i * 13.0f, top, c.x - 21 + i * 13.0f, bottom, paintU32(*bases[i]));
            break;
        }
        case G::ModTop:
        case G::ModMiddle:
        case G::ModBottom:
        case G::ModUnmodified: {
            readShape(dl, l, r, c.y, read, false);
            const float third = 10.0f / 3.0f;
            const float y = symbol.glyph == G::ModTop ? top : symbol.glyph == G::ModBottom ? bottom - third : top + third;
            const float x[] = {c.x - 20, c.x - 6, c.x + 8, c.x + 18};
            for (int i = 0; i < 4; ++i) {
                const float a = symbol.glyph == G::ModUnmodified || i != 2 ? 1.0f : 0.4f;
                block(x[i], y, x[i] + 4, y + third, IM_COL32((col >> IM_COL32_R_SHIFT) & 0xFF, (col >> IM_COL32_G_SHIFT) & 0xFF,
                                                         (col >> IM_COL32_B_SHIFT) & 0xFF, (int)(((col >> IM_COL32_A_SHIFT) & 0xFF) * a)));
            }
            break;
        }
        case G::Coverage: {
            const float depth[] = {9, 13, 12, 16, 14, 10, 7, 11};
            for (int i = 0; i < 8; ++i) block(l + i * 8.0f, c.y + 9 - depth[i], l + i * 8.0f + 8.0f, c.y + 9, col);
            break;
        }
        case G::CoverageMismatch:
            block(l, c.y - 7, r, c.y + 9, paintU32(t.fcCoverage));
            block(c.x - 12, c.y + 1, c.x - 8, c.y + 9, paintU32(t.fcC));
            block(c.x + 8, c.y - 7, c.x + 12, c.y + 9, paintU32(t.fcT));
            break;
        case G::CoverageEstimate:
            block(l + 22, c.y - 2, r, c.y + 9, col);
            block(c.x + 6, c.y - 6, c.x + 18, c.y + 9, col);
            glyphText(dl, ImVec2(l + 9, c.y - 4), ink, "~40");
            break;
        case G::Bases: {
            const SkPaint* bases[] = {&t.fcA, &t.fcC, &t.fcG, &t.fcT};
            const char* letters[] = {"A", "C", "G", "T"};
            for (int i = 0; i < 4; ++i) glyphText(dl, ImVec2(c.x - 24 + i * 16.0f, c.y), paintU32(*bases[i]), letters[i], 15.0f);
            break;
        }
        case G::StrandArrow:
            dl->AddTriangleFilled(ImVec2(c.x - 5, c.y - 6), ImVec2(c.x + 6, c.y), ImVec2(c.x - 5, c.y + 6), col);
            break;
        case G::CodonStart: block(c.x - 12, top - 1, c.x + 12, bottom + 1, col); break;
        case G::CodonStop: block(c.x - 12, top - 1, c.x + 12, bottom + 1, col); break;
        case G::CodonSelected:
            dl->AddRectFilled(ImVec2(c.x - 12, top - 1), ImVec2(c.x + 12, bottom + 1), paintU32(t.fcSelectedCodon));
            dl->AddRect(ImVec2(c.x - 12, top - 1), ImVec2(c.x + 12, bottom + 1), col);
            break;
        case G::TrackBlock: readShape(dl, l + 8, r - 8, c.y, col, false); break;
        case G::Gene:
            rule(l, r, c.y, paintU32(t.lcGTFJoins));
            block(l, c.y - 2.5f, l + 10, c.y + 2.5f, col);
            block(l + 10, top, l + 22, bottom, col);
            block(c.x, top, c.x + 14, bottom, col);
            block(r - 10, c.y - 2.5f, r, c.y + 2.5f, col);
            break;
        case G::GeneChevrons:
            rule(l, r, c.y, col);
            for (int i = -1; i <= 1; ++i) {
                const float x = c.x + i * 16.0f;
                dl->AddLine(ImVec2(x - 3, c.y - 3), ImVec2(x, c.y), col, 1.2f);
                dl->AddLine(ImVec2(x, c.y), ImVec2(x - 3, c.y + 3), col, 1.2f);
            }
            break;
        case G::Signal: {
            const float height[] = {2, 4, 9, 15, 11, 6, 3, 8, 12, 5};
            for (int i = 0; i < 10; ++i) block(l + i * 6.4f, c.y + 9 - height[i], l + i * 6.4f + 6.4f, c.y + 9, col);
            break;
        }
        case G::SvArc:
            dl->AddBezierCubic(ImVec2(l, c.y + 7), ImVec2(l + 6, c.y - 13), ImVec2(c.x - 14, c.y - 13), ImVec2(c.x - 8, c.y + 7), col, 1.5f, 24);
            block(c.x + 4, top, r, bottom, col);
            break;
        case G::IntronBar:
            for (int i = 0; i < 3; ++i) {
                const float h = 1.0f + i * 1.2f, y = c.y - 7.5f + i * 7.0f;
                block(l + 6, y - h, r - 6, y + h, colorU32(Drawing::getIntronColor(1.0f + i * 14.0f)));
            }
            break;
        case G::Sashimi: {
            const ImU32 k = colorU32(Drawing::getIntronColor(16.0f));
            dl->AddBezierCubic(ImVec2(l + 4, c.y + 9), ImVec2(l + 12, c.y - 12), ImVec2(r - 12, c.y - 12), ImVec2(r - 4, c.y + 9), k, 1.8f, 24);
            glyphText(dl, ImVec2(c.x, c.y + 3), ink, "16", 10.5f);
            break;
        }
        case G::CopyNumber:
            block(l, top, l + 20, bottom, IM_COL32(40, 96, 214, 255));
            block(l + 22, top, r - 22, bottom, IM_COL32(128, 128, 128, 90));
            block(r - 20, top, r, bottom, IM_COL32(214, 55, 55, 255));
            break;
        case G::GenotypeMissing: dl->AddRect(ImVec2(c.x - 12, c.y - 6), ImVec2(c.x + 12, c.y + 6), genotype(0), 2.0f); break;
        case G::GenotypeHomRef: block(c.x - 12, c.y - 1, c.x + 12, c.y + 1, genotype(1)); break;
        case G::GenotypeHet: dl->AddRectFilled(ImVec2(c.x - 12, c.y - 6), ImVec2(c.x + 12, c.y - 1), genotype(2), 2.0f); break;
        case G::GenotypeHomAlt:
            dl->AddRectFilled(ImVec2(c.x - 12, c.y - 6), ImVec2(c.x + 12, c.y - 1), genotype(2), 2.0f);
            dl->AddRectFilled(ImVec2(c.x - 12, c.y + 1), ImVec2(c.x + 12, c.y + 6), genotype(3), 2.0f);
            break;
        case G::Marker: dl->AddTriangleFilled(ImVec2(c.x - 6, c.y - 6), ImVec2(c.x + 6, c.y - 6), ImVec2(c.x, c.y + 6), col); break;
        case G::Roi: block(l + 8, top, r - 8, bottom, col); break;
        case G::CentreLine:
            for (int i = 0; i < 4; ++i) block(c.x - 0.5f, c.y - 12 + i * 7.0f, c.x + 0.5f, c.y - 8 + i * 7.0f, col);
            break;
        case G::TileLabel: {
            const auto& pl = Themes::UI::palette();
            dl->AddRectFilled(ImVec2(c.x - 20, c.y - 8), ImVec2(c.x + 20, c.y + 8), Themes::UI::u32(pl.card), 8.0f);
            dl->AddRect(ImVec2(c.x - 20, c.y - 8), ImVec2(c.x + 20, c.y + 8), Themes::UI::u32(pl.border), 8.0f);
            glyphText(dl, c, Themes::UI::u32(pl.text), "PASS", 10.5f);
            break;
        }
        case G::TileRelabelled: dl->AddRect(ImVec2(c.x - 18, c.y - 9), ImVec2(c.x + 18, c.y + 9), line, 0.0f, 0, 1.5f); break;
        case G::TileComment: dl->AddCircleFilled(c, 3.5f, col); break;
        case G::CircosSwatch: dl->AddBezierQuadratic(ImVec2(c.x - 22, c.y + 8), ImVec2(c.x, c.y - 20), ImVec2(c.x + 22, c.y + 8), col, 2.0f, 24); break;
    }
}

const ImVec2 buttonPad(6, 2);  // around the text of the buttons for the command box

void openUrl(const char* url) {
#ifdef __EMSCRIPTEN__
    EM_ASM({ window.open(UTF8ToString($0), '_blank', 'noopener'); }, url);
#else
    auto& platform = ImGui::GetPlatformIO();
    if (platform.Platform_OpenInShellFn) platform.Platform_OpenInShellFn(ImGui::GetCurrentContext(), url);
#endif
}

// Put a command in the command box, to be changed or run from there
void fillCommandBox(Manager::GwPlot* plot, const std::string& text) {
    if (plot->mode == Manager::Show::SETTINGS) {  // which covers the command box
        plot->mode = plot->last_mode;
        plot->processed = false;
        plot->redraw = true;
    }
    plot->setCommandCapture(true);  // clears the text
    plot->setCommandText(text);
}

// Everything that can be put in the command box is one of these: an outlined button with its name
void commandButton(Manager::GwPlot* plot, const char* label, const std::string& command, bool accent) {
    const auto& pl = Themes::UI::palette();
    ImGui::PushStyleColor(ImGuiCol_Button, pl.card);
    if (accent) ImGui::PushStyleColor(ImGuiCol_Text, pl.accent);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, buttonPad);
    const bool picked = ImGui::Button(label);
    ImGui::PopStyleVar();
    ImGui::PopStyleColor(accent ? 2 : 1);
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("Put '%s' in the command box", command.c_str());
    if (picked) fillCommandBox(plot, command);
}

void mutedText(const char* text) {
    ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
    ImGui::TextWrapped("%s", text);
    ImGui::PopStyleColor();
}

float buttonWidth(const char* label) { return ImGui::CalcTextSize(label).x + buttonPad.x * 2; }

// A command to try
void example(Manager::GwPlot* plot, const Help::ManualLine& l) {
    commandButton(plot, l.text.c_str(), l.text, false);
    if (l.meaning.empty()) return;
    if (ImGui::GetContentRegionMax().x - ImGui::GetItemRectSize().x > 160.0f) ImGui::SameLine();
    ImGui::PushStyleColor(ImGuiCol_Text, Themes::UI::palette().textMuted);
    ImGui::TextWrapped("%s", l.meaning.c_str());
    ImGui::PopStyleColor();
}

// The command with one of its arguments. Colours come with their value now, ready to change
std::string withArgument(Manager::GwPlot* plot, const Help::Command& c, const std::string& argument) {
    std::string text = Help::startOf(c, argument);
    const int paint = std::strcmp(c.name, "colour") == 0 ? Commands::colourFromName(argument) : -1;
    if (paint >= 0) {
        int a = 0, r = 0, g = 0, b = 0;
        plot->opts.theme.getPaintARGB(paint, a, r, g, b);
        text += std::to_string(a) + " " + std::to_string(r) + " " + std::to_string(g) + " " + std::to_string(b);
    }
    return text;
}

void drawManual(Manager::GwPlot* plot, const Help::Command& c) {
    const auto& pl = Themes::UI::palette();
    ImGui::PushID(c.name);
    if (c.aliases[0] && std::strcmp(c.name, "[locus]") != 0) ImGui::TextDisabled("Also: %s", c.aliases);
    int id = 0;
    float termW = 0;
    const auto lines = Help::parseManual(c.manual);
    for (size_t i = 0; i < lines.size(); ++i) {
        const auto& l = lines[i];
        ImGui::PushID(id++);
        switch (l.kind) {
            case Help::ManualLine::Gap: ImGui::Spacing(); break;
            case Help::ManualLine::Heading: ImGui::Spacing(); Themes::UI::sectionHeading(l.text.c_str(), false); break;
            case Help::ManualLine::Text: ImGui::TextWrapped("%s", l.text.c_str()); break;
            case Help::ManualLine::Term: {
                if (i == 0 || lines[i - 1].kind != l.kind) {
                    termW = 0;
                    for (size_t j = i; j < lines.size() && lines[j].kind == l.kind; ++j) termW = std::max(termW, lines[j].fills ? buttonWidth(lines[j].text.c_str()) : ImGui::CalcTextSize(lines[j].text.c_str()).x);
                    termW = std::min(termW, ImGui::GetContentRegionAvail().x * 0.45f) + 16.0f;
                }
                const float x = ImGui::GetCursorPosX();
                if (l.fills) {
                    commandButton(plot, l.text.c_str(), withArgument(plot, c, l.text), true);
                    ImGui::SameLine(x + termW - ImGui::GetWindowContentRegionMin().x + ImGui::GetStyle().WindowPadding.x);
                    ImGui::TextWrapped("%s", l.meaning.c_str());
                    break;
                }
                ImGui::PushStyleColor(ImGuiCol_Text, pl.accent);
                ImGui::PushTextWrapPos(x + termW - 8.0f);
                ImGui::TextUnformatted(l.text.c_str());
                ImGui::PopTextWrapPos();
                ImGui::PopStyleColor();
                ImGui::SameLine(x + termW - ImGui::GetWindowContentRegionMin().x + ImGui::GetStyle().WindowPadding.x);
                ImGui::TextWrapped("%s", l.meaning.c_str());
                break;
            }
            case Help::ManualLine::Example: example(plot, l); break;
        }
        ImGui::PopID();
    }
    if (lines.empty() && !(c.aliases[0])) ImGui::TextDisabled("Just type '%s'", c.name);
    ImGui::PopID();
}

struct HelpState {
    char search[128] = {};
    std::string open;      // the command whose manual is shown
    bool scrollToOpen = false;
    const char* tab = nullptr;  // to turn to on this frame
};

HelpState& helpState() {
    static HelpState s;
    return s;
}

// A name that goes in the command box when clicked, and what it means: beside it, or under it in a narrow
// window. 'open' is null if there is no more to see, else the rest of the row was clicked when it returns true
bool helpRow(Manager::GwPlot* plot, const char* name, const std::string& command, const char* summary, float nameCol, const bool* open) {
    const auto& pl = Themes::UI::palette();
    const float full = ImGui::GetContentRegionAvail().x, pad = open ? 5.0f : 3.0f, arrow = open ? 18.0f : 0.0f;
    const float lineH = ImGui::GetTextLineHeight(), buttonH = lineH + buttonPad.y * 2;
    if (full < nameCol + 270.0f) nameCol = 0.0f;
    const float textX = arrow + (nameCol > 0 ? nameCol : buttonPad.x), wrap = std::max(60.0f, full - textX - 6.0f);
    const float textY = nameCol > 0 ? buttonPad.y : buttonH + 2.0f;
    const float h = std::max(buttonH, textY + ImGui::CalcTextSize(summary, nullptr, false, wrap).y) + pad * 2;
    const ImVec2 p = ImGui::GetCursorScreenPos();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    bool clicked = false;
    if (open) {
        ImGui::SetNextItemAllowOverlap();  // the button is on top of the row
        clicked = ImGui::InvisibleButton("##row", ImVec2(full, h));
        if (ImGui::IsItemHovered() || *open) dl->AddRectFilled(p, ImVec2(p.x + full, p.y + h), Themes::UI::u32(*open ? pl.accentSoft : pl.hover), 5.0f);
        ImGui::RenderArrow(dl, ImVec2(p.x + 3, p.y + pad + buttonPad.y + lineH * 0.15f), Themes::UI::u32(pl.textMuted), *open ? ImGuiDir_Down : ImGuiDir_Right, 0.7f);
    } else {
        ImGui::Dummy(ImVec2(full, h));
    }
    dl->AddText(ImGui::GetFont(), ImGui::GetFontSize(), ImVec2(p.x + textX, p.y + pad + textY), Themes::UI::u32(pl.text), summary, nullptr, wrap);
    // The button is inside the space just taken, so the layout carries on from after the row
    const ImGuiWindowTempData after = ImGui::GetCurrentWindow()->DC;
    ImGui::SetCursorScreenPos(ImVec2(p.x + arrow, p.y + pad));
    commandButton(plot, name, command, true);
    auto& dc = ImGui::GetCurrentWindow()->DC;
    dc.CursorPos = after.CursorPos;
    dc.CursorPosPrevLine = after.CursorPosPrevLine;
    dc.CurrLineSize = after.CurrLineSize;
    dc.PrevLineSize = after.PrevLineSize;
    dc.CurrLineTextBaseOffset = after.CurrLineTextBaseOffset;
    dc.PrevLineTextBaseOffset = after.PrevLineTextBaseOffset;
    dc.IsSameLine = after.IsSameLine;
    dc.IsSetPos = after.IsSetPos;
    return clicked;
}

// The place in view, for the row about typing one
std::string placeInView(const Manager::GwPlot* plot) {
    if (plot->regions.empty()) return "chr1:1-20000";
    auto region = plot->regions[std::clamp(plot->regionSelection, 0, (int)plot->regions.size() - 1)];
    return region.toString();
}

// The command and what it does on one row, and its manual under it once clicked
void commandRow(Manager::GwPlot* plot, const Help::Command& c) {
    auto& s = helpState();
    ImGui::PushID(c.name);
    const bool isOpen = s.open == c.name, isPlace = std::strcmp(c.name, "[locus]") == 0;
    const float arrow = 18.0f, top = ImGui::GetCursorPosY();
    if (helpRow(plot, c.name, isPlace ? placeInView(plot) : Help::startOf(c), c.summary, 160.0f, &isOpen)) s.open = isOpen ? "" : c.name;
    if (isOpen && s.scrollToOpen) {
        ImGui::SetScrollFromPosY(top - ImGui::GetScrollY(), 0.0f);
        s.scrollToOpen = false;
    }
    if (isOpen) {
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(ImGui::GetStyle().ItemSpacing.x, 5.0f));
        ImGui::Indent(arrow);
        ImGui::Spacing();
        if (c.args[0]) {
            ImGui::TextDisabled("Type");
            ImGui::SameLine();
            ImGui::Text("%s %s", c.name, c.args);
        }
        drawManual(plot, c);
        ImGui::Unindent(arrow);
        ImGui::Dummy(ImVec2(0, 8));
        ImGui::PopStyleVar();
    }
    ImGui::PopID();
}

// Each of these lists what matches the query, everything if it is empty, and returns how many
int drawSymbols(Manager::GwPlot* plot, const char* query) {
    const ImU32 back = paintU32(plot->opts.theme.bgPaint) | IM_COL32_A_MASK;
    const char* section = "";
    int n = 0;
    for (const auto& symbol : Help::symbols()) {
        if (!Help::matches(query, {symbol.section, symbol.text})) continue;
        if (std::strcmp(section, symbol.section) != 0) {
            section = symbol.section;
            if (n) ImGui::Dummy(ImVec2(0, 8));
            Themes::UI::sectionHeading(section);
        }
        ++n;
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
        Themes::UI::keyRow(symbol.text, back, [&](ImDrawList* dl, ImVec2 c) { drawGlyph(dl, c, symbol, plot); });
        ImGui::PopStyleVar();
    }
    return n;
}

int drawCommands(Manager::GwPlot* plot, const char* query) {
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(ImGui::GetStyle().ItemSpacing.x, 2.0f));
    int n = 0;
    if (query[0]) {  // those named or summed up by the words, then those that mention them
        for (bool mentions : {false, true}) {
            for (const auto& c : Help::commands()) {
                const bool close = Help::matches(query, {c.name, c.aliases, c.summary});
                if (close == mentions || !Help::matches(query, {c.name, c.aliases, c.summary, c.manual})) continue;
                if (!n++) Themes::UI::sectionHeading("Commands");
                commandRow(plot, c);
            }
        }
    } else {
        for (auto category : Help::categories()) {
            if (n++) ImGui::Dummy(ImVec2(0, 8));
            Themes::UI::sectionHeading(Help::categoryName(category));
            for (const auto& c : Help::commands()) if (c.category == category) commandRow(plot, c);
        }
    }
    ImGui::PopStyleVar();
    return n;
}

// Two columns: actions, and their keys
bool beginPairs(const char* id) {
    if (!ImGui::BeginTable(id, 2, ImGuiTableFlags_SizingStretchProp)) return false;
    ImGui::TableSetupColumn("a", ImGuiTableColumnFlags_WidthStretch, 0.42f);
    ImGui::TableSetupColumn("b", ImGuiTableColumnFlags_WidthStretch, 0.58f);
    return true;
}

void pairRow(const char* a, const char* b) {
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::TextWrapped("%s", a);
    ImGui::TableNextColumn();
    ImGui::PushStyleColor(ImGuiCol_Text, Themes::UI::palette().accent);
    ImGui::TextWrapped("%s", b);
    ImGui::PopStyleColor();
}

int drawHotKeys(Manager::GwPlot* plot, const char* query) {
    int n = 0;
    const bool searching = query[0] != 0;
    bool open = false;
    const char* heading = "";
    for (auto category : Help::categories()) {
        for (const auto& k : Help::hotKeys()) {
            const std::string keys = Help::keyText(k, plot->opts);
            if (k.category != category || !Help::matches(query, {k.action, keys.c_str()})) continue;
            const char* wanted = searching ? "Hot keys" : Help::categoryName(category);
            if (std::strcmp(heading, wanted) != 0) {
                if (open) ImGui::EndTable();
                if (n) ImGui::Dummy(ImVec2(0, 8));
                heading = wanted;
                Themes::UI::sectionHeading(heading);
                open = beginPairs(heading);
            }
            ++n;
            if (open) pairRow(k.action, keys.c_str());
        }
    }
    if (open) ImGui::EndTable();
    return n;
}

int drawSettingsHelp(Manager::GwPlot* plot, const char* query) {
    int n = 0;
    std::string section;
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(ImGui::GetStyle().ItemSpacing.x, 2.0f));
    for (const auto& setting : Help::settings()) {
        if (!Help::matches(query, {setting.key, setting.summary})) continue;
        const std::string wanted = query[0] ? "Settings" : setting.group ? std::string(setting.section) + ": " + setting.group
                                                                        : setting.section;
        if (section != wanted) {
            if (n) ImGui::Dummy(ImVec2(0, 8));
            section = wanted;
            Themes::UI::sectionHeading(section.c_str());
        }
        ++n;
        ImGui::PushID(setting.key);
        ImGui::BeginDisabled(static_cast<bool>(plot->remoteCommand));  // these are saved here, not on the server
        helpRow(plot, setting.key, std::string("set ") + setting.key + " " + settingValue(plot->opts, setting.key), setting.summary, 200.0f, nullptr);
        ImGui::EndDisabled();
        ImGui::PopID();
    }
    ImGui::PopStyleVar();
    return n;
}

void drawAbout(Manager::GwPlot* plot, bool& redraw) {
    static int copied = -1;
    static double copiedAt = 0;
    ImGui::Text("GW %s", GW_VERSION);
    ImGui::TextWrapped("The website has the full user guide, with tutorials and pictures.");
    ImGui::Spacing();
    const std::string guide = Help::guideUrl;
    const std::pair<const char*, std::string> links[] = {
        {"User guide", guide},
        {"Commands", guide + "commands.html"},
        {"Sharing", guide + "sharing.html"},
        {"Remote files", guide + "remote.html"},
        {"Report a problem", "https://github.com/kcleal/gw/issues"},
    };
    const float buttonW = 150.0f;
    for (int i = 0; i < (int)IM_ARRAYSIZE(links); ++i) {
        ImGui::PushID(i);
        if (ImGui::Button(links[i].first, ImVec2(buttonW, 0))) openUrl(links[i].second.c_str());
        ImGui::SameLine();
        const bool recent = copied == i && ImGui::GetTime() - copiedAt < 2.0;
        if (ImGui::Button(recent ? "Copied###copy" : "Copy link###copy")) {
            ImGui::SetClipboardText(links[i].second.c_str());
            copied = i;
            copiedAt = ImGui::GetTime();
        }
        if (ImGui::GetContentRegionMax().x > 520.0f) {
            ImGui::SameLine();
            ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("%s", links[i].second.c_str());
        }
        ImGui::PopID();
    }

    ImGui::Dummy(ImVec2(0, 8));
    Themes::UI::sectionHeading("Demo");
    ImGui::TextWrapped("Opens example reads from the internet, at a deletion in hg19: chr8:37,047,270-37,055,161.");
    ImGui::Spacing();
    if (ImGui::Button("Load Demo") && !plot->remoteCommand) {
        std::ostream& out = plot->terminalOutput ? std::cout : plot->outStr;
        if (plot->reference.empty()) plot->loadGenome("hg19", out);
        execCommand(plot, "load https://github.com/kcleal/gw/releases/download/v1.0.0/demo1.bam", redraw);
        execCommand(plot, "chr8:37047270-37055161", redraw);
        plot->processed = false;
    }
}

} // namespace

void drawImGuiHelpDialog(Manager::GwPlot* plot, bool* p_open, bool& redraw) {
    if (!p_open || !*p_open) return;
    auto& s = helpState();
    const ImGuiIO& io = ImGui::GetIO();

    static const char *keyTab = "Colours and symbols", *commandTab = "Commands", *hotKeyTab = "Hot keys", *settingTab = "Settings", *aboutTab = "About";
    if (!plot->helpTopic.empty()) {  // opened at something in particular
        s.search[0] = '\0';
        if (plot->helpTopic == "key") s.tab = keyTab;
        else if (plot->helpTopic == "hotkeys") s.tab = hotKeyTab;
        else if (const auto* c = Help::findCommand(plot->helpTopic)) {
            s.tab = commandTab;
            s.open = c->name;
            s.scrollToOpen = true;
        }
        plot->helpTopic.clear();
        ImGui::SetNextWindowFocus();
    }

    ImGui::SetNextWindowSize(ImVec2(std::min(640.0f, io.DisplaySize.x * 0.94f), std::min(620.0f, io.DisplaySize.y * 0.85f)), ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f), ImGuiCond_FirstUseEver, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSizeConstraints(ImVec2(260, 200), ImVec2(FLT_MAX, FLT_MAX));
    const bool visible = Themes::UI::begin("Help", p_open, ImGuiWindowFlags_NoCollapse);
    if (closeOnEscape(p_open)) redraw = true;
    if (!visible) {
        ImGui::End();
        return;
    }

    ImGui::SetNextItemWidth(-FLT_MIN);
    ImGui::InputTextWithHint("##help_search", "Search the help", s.search, sizeof(s.search));
    ImGui::Spacing();

    if (s.search[0]) {  // everything that matches, in place of the tabs
        ImGui::BeginChild("##help_results");
        int found = 0;
        auto group = [&](int n) {
            found += n;
            if (n) ImGui::Dummy(ImVec2(0, 12));
        };
        group(drawCommands(plot, s.search));
        group(drawHotKeys(plot, s.search));
        group(drawSymbols(plot, s.search));
        group(drawSettingsHelp(plot, s.search));
        if (!found) ImGui::TextDisabled("Nothing found");
        ImGui::EndChild();
    } else if (ImGui::BeginTabBar("##help_tabs", ImGuiTabBarFlags_FittingPolicyScroll)) {
        auto tab = [&](const char* name, auto contents) {
            if (!Themes::UI::tabItem(name, nullptr, s.tab == name ? ImGuiTabItemFlags_SetSelected : 0)) return;
            ImGui::BeginChild(name);
            contents();
            ImGui::EndChild();
            ImGui::EndTabItem();
        };
        const char* turnTo = s.tab;
        tab(keyTab, [&] { drawSymbols(plot, ""); });
        tab(commandTab, [&] {
            mutedText("Click a name to put it in the command box, or its row for examples.");
            ImGui::Spacing();
            drawCommands(plot, "");
        });
        tab(hotKeyTab, [&] {
            if (ImGui::Button("Change keys")) execCommand(plot, "navigation", redraw);
            ImGui::Spacing();
            drawHotKeys(plot, "");
        });
        tab(settingTab, [&] {
            if (ImGui::Button("Open Settings")) execCommand(plot, "settings", redraw);
            ImGui::Spacing();
            mutedText("Click a name to change it from the command box: it comes with the value it has now.");
            ImGui::Spacing();
            drawSettingsHelp(plot, "");
        });
        tab(aboutTab, [&] { drawAbout(plot, redraw); });
        if (s.tab == turnTo) s.tab = nullptr;
        ImGui::EndTabBar();
    }
    ImGui::End();
}

} // namespace Menu
