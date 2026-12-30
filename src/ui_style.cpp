//
// ImGui look derived from the active theme. See ui_style.h.
//
#include <algorithm>
#include <cctype>
#include <cfloat>
#include <string>

#include "imgui.h"
#include "imgui_internal.h"
#include "gw_fonts.h"
#include "themes.h"
#include "ui_style.h"

namespace Themes {

    namespace {
        UI::Palette g_palette;
        float g_hairline = 1.0f;  // border width in ImGui units: one device pixel
        ImFont* g_bold = nullptr;

        void setHairlines(ImGuiStyle& style, float w) {
            style.WindowBorderSize  = w;
            style.ChildBorderSize   = w;
            style.PopupBorderSize   = w;
            style.FrameBorderSize   = w;   // subtle outline on buttons and inputs, and under window titles
            style.SeparatorTextBorderSize = w;
        }

        ImVec4 fromSk(SkColor c) {
            return ImVec4(SkColorGetR(c) / 255.f, SkColorGetG(c) / 255.f, SkColorGetB(c) / 255.f, 1.f);
        }
        ImVec4 mix(const ImVec4& a, const ImVec4& b, float t) {
            return ImVec4(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t, 1.f);
        }
        ImVec4 alpha(const ImVec4& c, float a) { return ImVec4(c.x, c.y, c.z, a); }
        float luma(const ImVec4& c) { return 0.2126f * c.x + 0.7152f * c.y + 0.0722f * c.z; }
        const ImVec4 kBlack(0, 0, 0, 1), kWhite(1, 1, 1, 1);
    }

    namespace UI {

        const Palette& palette() { return g_palette; }

        void loadFonts(float sizePixels) {
            ImFontAtlas* atlas = ImGui::GetIO().Fonts;
            // FontDataOwnedByAtlas=false because the data are constexpr arrays
            ImFontConfig cfg;
            cfg.FontDataOwnedByAtlas = false;
            cfg.OversampleH = 3;
            cfg.OversampleV = 3;
            // the first font added is ImGui's default
            atlas->AddFontFromMemoryTTF((void*)GwFonts::Aileron_Regular_otf,
                                        (int)sizeof(GwFonts::Aileron_Regular_otf), sizePixels, &cfg);
            g_bold = atlas->AddFontFromMemoryTTF((void*)GwFonts::Aileron_Bold_otf,
                                                 (int)sizeof(GwFonts::Aileron_Bold_otf), sizePixels, &cfg);
        }

        ImFont* boldFont() { return g_bold ? g_bold : ImGui::GetFont(); }

        void newFrame() {
            ImGuiContext* ctx = ImGui::GetCurrentContext();
            if (!ctx) return;
            const float fb = ImGui::GetIO().DisplayFramebufferScale.x;
            const float hair = fb > 1.0f ? std::max(0.25f, 1.0f / fb) : 1.0f;
            // ImGui resets this to 1 in NewFrame; windows pick it up when they begin
            ctx->DrawListSharedData.InitialFringeScale = hair;
            if (hair != g_hairline) {
                g_hairline = hair;
                setHairlines(ImGui::GetStyle(), hair);
            }
        }

        bool collapsingHeader(const char* label, ImGuiTreeNodeFlags flags) {
            const Palette& p = g_palette;
            ImGui::PushStyleColor(ImGuiCol_Header, p.subhead);
            ImGui::PushStyleColor(ImGuiCol_HeaderHovered, p.hover);
            ImGui::PushStyleColor(ImGuiCol_HeaderActive, p.hover);
            ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);
            ImGui::PushStyleColor(ImGuiCol_Text, p.textStrong);
            const bool open = ImGui::CollapsingHeader(label, flags);
            ImGui::PopStyleVar();
            ImGui::PopStyleColor(4);
            return open;
        }

        // The title bar is drawn inside Begin(), so the bold font and strong colour pushed around it
        // reach only the title
        bool begin(const char* name, bool* p_open, ImGuiWindowFlags flags) {
            ImGui::PushFont(boldFont(), 0.0f);
            ImGui::PushStyleColor(ImGuiCol_Text, g_palette.textStrong);
            const bool visible = ImGui::Begin(name, p_open, flags);
            ImGui::PopStyleColor();
            ImGui::PopFont();
            return visible;
        }

        bool beginPopupModal(const char* name, bool* p_open, ImGuiWindowFlags flags) {
            ImGui::PushFont(boldFont(), 0.0f);
            ImGui::PushStyleColor(ImGuiCol_Text, g_palette.textStrong);
            const bool open = ImGui::BeginPopupModal(name, p_open, flags);
            ImGui::PopStyleColor();
            ImGui::PopFont();
            return open;
        }

        void pushIconButtonStyle() {
            ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, g_palette.hover);
        }

        void popIconButtonStyle() {
            ImGui::PopStyleColor(2);
            ImGui::PopStyleVar();
        }

        void pushStrongTitleColors() {
            const Palette& p = g_palette;
            ImGui::PushStyleColor(ImGuiCol_TitleBg, p.titleStrong);
            ImGui::PushStyleColor(ImGuiCol_TitleBgActive, p.titleStrong);
            ImGui::PushStyleColor(ImGuiCol_TitleBgCollapsed, p.titleStrong);
        }

        ImU32 u32(const ImVec4& c, float alphaMul) {
            return ImGui::ColorConvertFloat4ToU32(ImVec4(c.x, c.y, c.z, c.w * alphaMul));
        }

        void apply(const BaseTheme& theme) {
            Palette& p = g_palette;
            const ImVec4 bg = fromSk(theme.bgPaint.getColor());
            const ImVec4 menu = fromSk(theme.bgMenu.getColor());
            p.light = luma(bg) > 0.5f;
            // Panels sit on the more extreme of the two backgrounds: near-black on dark themes
            // (slate's menu background is black), near-white on light ones
            const ImVec4 base = p.light ? (luma(menu) > luma(bg) ? menu : bg)
                                        : (luma(menu) < luma(bg) ? menu : bg);
            p.canvas = bg;

            ImVec4 text = fromSk(theme.tcLabels.getColor());
            if (p.light != (luma(text) < 0.5f)) text = p.light ? ImVec4(0.10f, 0.11f, 0.18f, 1) : ImVec4(0.89f, 0.90f, 0.94f, 1);
            p.text = mix(text, base, 0.08f);  // soften pure white/black a touch
            // Titles stand out: brighter on dark themes, darker (stronger) on light ones
            p.textStrong = p.light ? mix(text, kBlack, 0.55f) : mix(text, kWhite, 0.70f);

            if (p.light) {
                p.panel  = mix(base, p.text, 0.035f);
                p.popup  = mix(base, p.text, 0.0f);
                p.card   = mix(base, p.text, 0.0f);
                p.hover  = mix(base, p.text, 0.075f);
                p.border = mix(base, p.text, 0.17f);
                p.textMuted = mix(p.text, base, 0.40f);
            } else {
                p.panel  = mix(base, p.text, 0.045f);
                p.popup  = mix(base, p.text, 0.065f);
                p.card   = mix(base, p.text, 0.085f);
                p.hover  = mix(base, p.text, 0.13f);
                p.border = mix(base, p.text, 0.15f);
                p.textMuted = mix(p.text, base, 0.42f);
            }

            ImVec4 accent = fromSk(theme.fcAccent.getColor());
            // Keep a custom accent readable against the panels
            if (p.light && luma(accent) > 0.55f) accent = mix(accent, kBlack, 0.45f);
            if (!p.light && luma(accent) < 0.25f) accent = mix(accent, kWhite, 0.45f);
            p.accent = accent;
            p.accentHover = mix(accent, p.light ? kBlack : kWhite, 0.15f);
            p.accentSoft = alpha(accent, p.light ? 0.14f : 0.16f);
            // Filled shapes use a deeper shade so a selected tab or main button doesn't glare: on dark
            // themes the accent sunk part way into the panel, on light themes the accent itself.
            // Text on it is near white, like the "gw" lettering on the logo's blue faces
            p.accentFill = p.light ? accent : mix(accent, p.panel, 0.42f);
            if (p.light && luma(p.accentFill) > 0.45f) p.accentFill = mix(p.accentFill, kBlack, 0.35f);
            p.accentFillHover = mix(p.accentFill, p.light ? kBlack : accent, p.light ? 0.12f : 0.30f);
            p.accentFillInk = mix(kWhite, p.text, p.light ? 0.0f : 0.15f);
            p.subhead = mix(p.panel, p.text, p.light ? 0.055f : 0.06f);
            // Dark themes: a step darker than the panels; light themes: a faint grey, never mid-grey
            p.titleStrong = p.light ? mix(p.panel, p.text, 0.04f) : mix(p.panel, kBlack, 0.35f);

            ImGuiStyle& style = ImGui::GetStyle();

            // Geometry: compact padding, small rounding, hairline borders
            style.WindowPadding     = ImVec2(12, 10);
            style.FramePadding      = ImVec2(8, 4);
            style.CellPadding       = ImVec2(6, 3);
            style.ItemSpacing       = ImVec2(8, 6);
            style.ItemInnerSpacing  = ImVec2(6, 4);
            style.IndentSpacing     = 16;
            style.ScrollbarSize     = 10;
            style.GrabMinSize       = 12;
            style.WindowRounding    = 8;
            style.ChildRounding     = 6;
            style.FrameRounding     = 5;
            style.PopupRounding     = 8;
            style.ScrollbarRounding = 8;
            style.GrabRounding      = 6;   // round slider thumb
            style.TabRounding       = 5;
            setHairlines(style, g_hairline);
            style.TabBorderSize     = 0;
            style.TabBarBorderSize  = 0;
            style.TabBarOverlineSize = 0;
            style.SeparatorTextPadding = ImVec2(0, 4);
            style.WindowTitleAlign  = ImVec2(0.0f, 0.5f);
            style.DisabledAlpha     = 0.45f;
            style.AntiAliasedLines  = true;
            style.AntiAliasedFill   = true;
            style.AntiAliasedLinesUseTex = false;

            const ImVec4 clear(0, 0, 0, 0);
            ImVec4* c = style.Colors;
            c[ImGuiCol_Text]                 = p.text;
            c[ImGuiCol_TextDisabled]         = p.textMuted;
            // Opaque, like the PointillViz panels: reads must not show through dialogs
            c[ImGuiCol_WindowBg]             = p.panel;
            c[ImGuiCol_ChildBg]              = clear;
            c[ImGuiCol_PopupBg]              = p.popup;
            // Window outlines need more weight than dividers to show on a light canvas
            c[ImGuiCol_Border]               = p.light ? mix(p.border, p.text, 0.2f) : p.border;
            c[ImGuiCol_BorderShadow]         = clear;
            c[ImGuiCol_FrameBg]              = p.card;
            c[ImGuiCol_FrameBgHovered]       = p.hover;
            c[ImGuiCol_FrameBgActive]        = mix(p.hover, p.accent, 0.12f);
            c[ImGuiCol_TitleBg]              = p.panel;   // flat header row
            c[ImGuiCol_TitleBgActive]        = p.panel;
            c[ImGuiCol_TitleBgCollapsed]     = alpha(p.panel, 0.90f);
            c[ImGuiCol_MenuBarBg]            = p.panel;
            c[ImGuiCol_ScrollbarBg]          = clear;
            c[ImGuiCol_ScrollbarGrab]        = p.border;
            c[ImGuiCol_ScrollbarGrabHovered] = p.textMuted;
            c[ImGuiCol_ScrollbarGrabActive]  = p.accent;
            c[ImGuiCol_CheckMark]            = p.accent;
            c[ImGuiCol_SliderGrab]           = p.accent;
            c[ImGuiCol_SliderGrabActive]     = p.accentHover;
            c[ImGuiCol_Button]               = p.card;
            c[ImGuiCol_ButtonHovered]        = p.hover;
            c[ImGuiCol_ButtonActive]         = mix(p.hover, p.accent, 0.22f);
            c[ImGuiCol_Header]               = mix(p.popup, p.accent, 0.18f);  // selected rows
            c[ImGuiCol_HeaderHovered]        = mix(p.hover, p.accent, p.light ? 0.10f : 0.12f);  // hovered rows: a hint of blue
            c[ImGuiCol_HeaderActive]         = mix(p.popup, p.accent, 0.28f);
            c[ImGuiCol_Separator]            = p.border;
            c[ImGuiCol_SeparatorHovered]     = alpha(p.accent, 0.60f);
            c[ImGuiCol_SeparatorActive]      = p.accent;
            c[ImGuiCol_ResizeGrip]           = alpha(p.border, 0.0f);
            c[ImGuiCol_ResizeGripHovered]    = alpha(p.accent, 0.50f);
            c[ImGuiCol_ResizeGripActive]     = p.accent;
            c[ImGuiCol_InputTextCursor]      = p.accent;
            // Tabs are drawn as pills by UI::tabItem()
            c[ImGuiCol_Tab]                       = clear;
            c[ImGuiCol_TabHovered]                = clear;
            c[ImGuiCol_TabSelected]               = clear;
            c[ImGuiCol_TabSelectedOverline]       = clear;
            c[ImGuiCol_TabDimmed]                 = clear;
            c[ImGuiCol_TabDimmedSelected]         = clear;
            c[ImGuiCol_TabDimmedSelectedOverline] = clear;
            c[ImGuiCol_PlotLines]            = p.accent;
            c[ImGuiCol_PlotLinesHovered]     = p.accentHover;
            c[ImGuiCol_PlotHistogram]        = p.accent;
            c[ImGuiCol_PlotHistogramHovered] = p.accentHover;
            c[ImGuiCol_TableHeaderBg]        = mix(p.panel, p.text, 0.04f);
            c[ImGuiCol_TableBorderStrong]    = p.border;
            c[ImGuiCol_TableBorderLight]     = mix(p.panel, p.border, 0.6f);
            c[ImGuiCol_TableRowBg]           = clear;
            c[ImGuiCol_TableRowBgAlt]        = alpha(p.text, 0.025f);
            c[ImGuiCol_TextLink]             = p.accent;
            c[ImGuiCol_TextSelectedBg]       = alpha(p.accent, 0.30f);
            c[ImGuiCol_TreeLines]            = p.border;
            c[ImGuiCol_DragDropTarget]       = p.accent;
            c[ImGuiCol_DragDropTargetBg]     = clear;
            c[ImGuiCol_UnsavedMarker]        = p.text;
            c[ImGuiCol_NavCursor]            = p.accent;
            c[ImGuiCol_NavWindowingHighlight] = alpha(p.accent, 0.70f);
            c[ImGuiCol_NavWindowingDimBg]    = p.light ? ImVec4(0.2f, 0.2f, 0.25f, 0.20f) : ImVec4(0, 0, 0, 0.35f);
            c[ImGuiCol_ModalWindowDimBg]     = p.light ? ImVec4(0.2f, 0.2f, 0.25f, 0.25f) : ImVec4(0, 0, 0, 0.45f);
        }

        void sectionHeading(const char* label, bool rule) {
            ImGuiWindow* window = ImGui::GetCurrentWindow();
            if (window->SkipItems) return;
            std::string upper(label);
            for (auto& ch : upper) ch = (char)std::toupper((unsigned char)ch);

            ImFont* font = boldFont();
            const float size = ImGui::GetFontSize() * 0.80f;
            const float tracking = size * 0.16f;  // wide letter spacing, as PointillViz's eyebrow labels
            const float lineH = ImGui::GetTextLineHeight();
            const ImVec2 pos = ImGui::GetCursorScreenPos();
            const float y = pos.y + (lineH - size) * 0.5f;
            ImDrawList* dl = window->DrawList;
            const ImU32 col = u32(g_palette.textStrong);

            float x = pos.x;
            const char* s = upper.c_str();
            const char* end = s + upper.size();
            while (s < end) {
                unsigned int cp = 0;
                int n = ImTextCharFromUtf8(&cp, s, end);
                if (n <= 0) break;
                dl->AddText(font, size, ImVec2(x, y), col, s, s + n);
                x += font->CalcTextSizeA(size, FLT_MAX, 0.0f, s, s + n).x + tracking;
                s += n;
            }
            const float textW = std::max(0.0f, x - pos.x - tracking);
            const float avail = ImGui::GetContentRegionAvail().x;
            const float gap = size * 0.7f;
            if (rule && avail > textW + gap * 2) {
                const float ry = IM_ROUND(pos.y + lineH * 0.5f) + 0.5f;
                // Brighter than other borders (about a third of the way to the text colour), so it reads as a divider
                dl->AddLine(ImVec2(pos.x + textW + gap, ry), ImVec2(pos.x + avail, ry), u32(mix(g_palette.border, g_palette.text, 0.22f)));
            }
            ImGui::Dummy(ImVec2(rule ? std::max(textW, avail) : textW, lineH));
        }

        bool tabItem(const char* label, bool* p_open, ImGuiTabItemFlags flags) {
            ImGuiContext& g = *GImGui;
            ImGuiWindow* window = g.CurrentWindow;
            ImGuiTabBar* bar = g.CurrentTabBar;
            if (!bar || window->SkipItems) return ImGui::BeginTabItem(label, p_open, flags);

            // Same id ImGui gives the tab; its layout from the last frame places the pill
            const ImGuiID id = window->GetID(label);
            const bool selected = bar->SelectedTabId == id;
            bool hovered = false;
            ImGuiTabItem* tab = ImGui::TabBarFindTabByID(bar, id);
            if (tab && tab->Width > 0.0f) {
                const float x = bar->BarRect.Min.x + IM_TRUNC(tab->Offset - bar->ScrollingAnim);
                const ImRect bb(ImVec2(x, bar->BarRect.Min.y + 1.0f), ImVec2(x + tab->Width, bar->BarRect.Max.y - 1.0f));
                hovered = ImGui::IsWindowHovered() && ImGui::IsMouseHoveringRect(bb.Min, bb.Max);
                const bool clip = bar->ScrollingRectMaxX > bar->ScrollingRectMinX;
                if (clip) window->DrawList->PushClipRect(ImVec2(bar->ScrollingRectMinX, bb.Min.y - 1),
                                                          ImVec2(bar->ScrollingRectMaxX, bb.Max.y + 1), true);
                const float r = bb.GetHeight() * 0.5f;
                if (selected) {
                    window->DrawList->AddRectFilled(bb.Min, bb.Max, u32(g_palette.accentFill), r);
                } else if (hovered) {
                    window->DrawList->AddRectFilled(bb.Min, bb.Max, u32(g_palette.hover), r);
                    window->DrawList->AddRect(bb.Min, bb.Max, u32(g_palette.border), r);
                }
                if (clip) window->DrawList->PopClipRect();
            }
            const ImVec4& textCol = selected ? g_palette.accentFillInk : (hovered ? g_palette.text : g_palette.textMuted);
            ImGui::PushStyleColor(ImGuiCol_Text, textCol);
            const bool open = ImGui::BeginTabItem(label, p_open, flags);
            ImGui::PopStyleColor();
            return open;
        }

        bool primaryButton(const char* label, const ImVec2& size) {
            const Palette& p = g_palette;
            ImGui::PushStyleColor(ImGuiCol_Button, p.accentFill);
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, p.accentFillHover);
            ImGui::PushStyleColor(ImGuiCol_ButtonActive, p.accentFill);
            ImGui::PushStyleColor(ImGuiCol_Border, p.accentFill);
            ImGui::PushStyleColor(ImGuiCol_Text, p.accentFillInk);
            const bool pressed = ImGui::Button(label, size);
            ImGui::PopStyleColor(5);
            return pressed;
        }
    }

    void applyImGuiTheme(const BaseTheme& theme) {
        if (ImGui::GetCurrentContext() == nullptr) {
            return;  // headless mode has no ImGui context
        }
        UI::apply(theme);
    }

    void applyImGuiTheme(const std::string& theme_name) {
        if (theme_name == "igv") applyImGuiTheme(IgvTheme());
        else if (theme_name == "slate") applyImGuiTheme(SlateTheme());
        else if (theme_name == "tide") applyImGuiTheme(TideTheme());
        else if (theme_name == "frost") applyImGuiTheme(FrostTheme());
        else if (theme_name == "okabe") applyImGuiTheme(OkabeTheme());
        else if (theme_name == "okabe-light") applyImGuiTheme(OkabeLightTheme());
        else applyImGuiTheme(DarkTheme());
    }
}
