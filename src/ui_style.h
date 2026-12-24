//
// Look of the Dear ImGui menus and dialogs: dark, minimal panels with thin borders and one
// accent colour, in the manner of PointillViz. Every colour is derived from the active
// Themes::BaseTheme (background, menu background, label text and the fcAccent paint), so
// light themes get light panels and a custom theme recolours the menus too.
//
#pragma once

#include "imgui.h"
#include "imgui_internal.h"  // ImMax

namespace Themes {
    class BaseTheme;

    namespace UI {
        // Colours of the current ImGui look, set by Themes::applyImGuiTheme()
        struct Palette {
            ImVec4 canvas;      // theme background
            ImVec4 panel;       // windows
            ImVec4 popup;       // popups, menus, tooltips
            ImVec4 card;        // frames: inputs, buttons, checkbox boxes
            ImVec4 hover;       // hovered rows and frames
            ImVec4 border;      // thin outlines and dividers
            ImVec4 text;
            ImVec4 textMuted;   // secondary text
            ImVec4 textStrong;  // a few eye-catching labels: window titles, section headings
            ImVec4 accent;
            ImVec4 accentHover;
            ImVec4 accentSoft;  // translucent accent: selected rows, focus rings
            ImVec4 accentFill;  // quieter, deeper accent behind selected tabs and primary buttons
            ImVec4 accentFillHover;
            ImVec4 accentFillInk; // text on accentFill
            ImVec4 subhead;     // band behind collapsing section headers
            ImVec4 titleStrong; // title bars of the docked Tools and Variants windows
            bool light{false};
        };

        const Palette& palette();

        // Adds Aileron Regular (the default font) and Aileron Bold to the ImGui font atlas.
        // Call once, after ImGui::CreateContext()
        void loadFonts(float sizePixels = 14.0f);

        // Aileron Bold, used sparingly for window titles and section headings. Falls back to the
        // current font when loadFonts() has not been called
        ImFont* boldFont();

        // Fills palette() from the theme and sets ImGuiStyle sizes and colours.
        // Sizes are in ImGui (logical) units, so HiDPI and --scale apply as for the rest of the UI.
        void apply(const BaseTheme& theme);

        // Call right after ImGui::NewFrame(): keeps borders and anti-aliasing one device pixel wide
        // on HiDPI displays and with --scale (ImGui otherwise draws 1 logical px plus a 1 logical px
        // fringe, which looks heavy and soft at 2x)
        void newFrame();

        ImU32 u32(const ImVec4& c, float alphaMul = 1.0f);

        // ImGui::Begin() / BeginPopupModal() with the title bar text bold and in textStrong (the
        // window's contents keep the normal font and text colour)
        bool begin(const char* name, bool* p_open = nullptr, ImGuiWindowFlags flags = 0);
        bool beginPopupModal(const char* name, bool* p_open = nullptr, ImGuiWindowFlags flags = 0);

        // Small bold uppercase heading with wide letter spacing in the strong text colour, e.g. "COLOR BY",
        // followed by a hairline that runs to the right edge when rule is true
        void sectionHeading(const char* label, bool rule = true);

        // Drop-in for ImGui::BeginTabItem() that draws tabs as pills: the selected one is filled
        // with the accent, others show a subtle fill on hover
        bool tabItem(const char* label, bool* p_open = nullptr, ImGuiTabItemFlags flags = 0);

        // One line of a key: a mark drawn as it is in the plot, on the plot's background, beside its
        // meaning, which wraps to the window. draw(drawList, centre) is given the middle of a box
        // keyGlyphSize wide and high. Call with no vertical item spacing, so the backgrounds join up
        inline constexpr ImVec2 keyGlyphSize{84.0f, 26.0f};
        template <class Draw>
        void keyRow(const char* text, ImU32 background, Draw&& draw) {
            const ImVec2 p = ImGui::GetCursorScreenPos();
            const float gap = 14.0f, pad = 4.0f;
            const float wrap = ImMax(80.0f, ImGui::GetContentRegionAvail().x - keyGlyphSize.x - gap);
            const ImVec2 size = ImGui::CalcTextSize(text, nullptr, false, wrap);
            const float h = ImMax(keyGlyphSize.y, size.y + pad * 2);
            ImDrawList* dl = ImGui::GetWindowDrawList();
            dl->AddRectFilled(p, ImVec2(p.x + keyGlyphSize.x, p.y + h), background);
            draw(dl, ImVec2(p.x + keyGlyphSize.x * 0.5f, p.y + h * 0.5f));
            dl->AddText(ImGui::GetFont(), ImGui::GetFontSize(), ImVec2(p.x + keyGlyphSize.x + gap, p.y + (h - size.y) * 0.5f),
                        ImGui::GetColorU32(ImGuiCol_Text), text, nullptr, wrap);
            ImGui::Dummy(ImVec2(keyGlyphSize.x + gap + size.x, h));
        }

        // ImGui::CollapsingHeader() on a flat, neutral band from the theme, without an outline
        bool collapsingHeader(const char* label, ImGuiTreeNodeFlags flags = 0);

        // Icon-only buttons (menu, view, add region, close region): no fill or outline until
        // hovered. Pair with popIconButtonStyle().
        void pushIconButtonStyle();
        void popIconButtonStyle();

        // Pushes the three title-bar colours of a docked panel (pop with ImGui::PopStyleColor(3))
        void pushStrongTitleColors();

        // Button filled with the accent, for the main action of a dialog
        bool primaryButton(const char* label, const ImVec2& size = ImVec2(0, 0));
    }
}
