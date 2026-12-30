// Errors and other short messages at the foot of the plot (see notices.h), and the window that asks
// about files with no index (see index_build.h)
#include "../../index_build.h"
#include "../../notices.h"

namespace Menu {

void drawImGuiNotices(Manager::GwPlot* plot, bool& redraw) {
    const double now = ImGui::GetTime();
    auto& showing = plot->notices.collect(now);
    if (showing.empty()) return;
    static int hovered = -1;  // id of the message under the pointer, which stays for as long
    const auto& pal = Themes::UI::palette();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float em = ImGui::GetFontSize(), bar = em * 0.25f;
    const float width = std::min(em * 34.0f, screen.x * 0.92f);
    const bool modal = ImGui::GetTopMostPopupModal() != nullptr;
    float bottom = screen.y - em * 3.4f;  // clear of the command bar
    int nowHovered = -1, gone = -1;
    std::string command;

    for (auto n = showing.rbegin(); n != showing.rend(); ++n) {  // the newest is the lowest
        if (n->id == hovered) n->shownAt = std::max(n->shownAt, now - 4);
        const std::string text = Notices::shortText(*n);
        const double life = 8 + std::min(12.0, text.size() / 20.0) + (n->button.empty() ? 0 : 4);
        const double left = n->shownAt + life - now;
        if (left <= 0) { gone = n->id; continue; }
        const float alpha = (float)std::min(1.0, left / 0.6);
        plot->requestUiWake(left > 0.6 ? now + left - 0.6 : now + 1.0 / 30);

        const std::string name = "##notice" + std::to_string(n->id);
        ImGui::SetNextWindowPos(ImVec2(screen.x * 0.5f, bottom), ImGuiCond_Always, ImVec2(0.5f, 1.0f));
        ImGui::SetNextWindowSize(ImVec2(width, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_Alpha, alpha);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(em * 0.9f, em * 0.6f));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, pal.popup);
        ImGui::Begin(name.c_str(), nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoMove |
                     ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoSavedSettings);
        if (!modal) ImGui::BringWindowToDisplayFront(ImGui::GetCurrentWindow());
        const ImVec2 at = ImGui::GetWindowPos(), size = ImGui::GetWindowSize();
        ImGui::GetWindowDrawList()->AddRectFilled(at, ImVec2(at.x + bar, at.y + size.y), Themes::UI::u32(pal.accent, alpha));
        const float buttonW = n->button.empty() ? 0 : ImGui::CalcTextSize(n->button.c_str()).x + ImGui::GetStyle().FramePadding.x * 2 + em;
        ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x - buttonW);
        ImGui::BeginGroup();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(text.c_str());
        ImGui::EndGroup();
        ImGui::PopTextWrapPos();
        if (buttonW > 0) {
            ImGui::SameLine(ImGui::GetWindowWidth() - ImGui::GetStyle().WindowPadding.x - buttonW + em);
            if (Themes::UI::primaryButton(n->button.c_str())) { command = n->command; gone = n->id; }
        }
        if (ImGui::IsWindowHovered()) {
            nowHovered = n->id;
            if (ImGui::IsMouseReleased(ImGuiMouseButton_Left) && !ImGui::IsAnyItemHovered()) gone = n->id;
        }
        bottom -= size.y + em * 0.4f;
        ImGui::End();
        ImGui::PopStyleColor();
        ImGui::PopStyleVar(2);
    }
    hovered = nowHovered;
    if (gone >= 0) {
        showing.erase(std::remove_if(showing.begin(), showing.end(), [&](const Notices::Notice& n) { return n.id == gone; }), showing.end());
        plot->requestUiWake(now);
    }
    if (!command.empty()) execCommand(plot, command, redraw);
}

#ifndef __EMSCRIPTEN__

void drawImGuiIndexDialog(Manager::GwPlot* plot, bool& redraw) {
    auto& w = plot->indexing;
    const size_t before = w.files.size();
    plot->updateIndexing();
    if (w.files.size() != before) redraw = true;
    if (w.files.empty() && w.problems.empty()) return;

    const float em = ImGui::GetFontSize();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float width = std::min(em * 30.0f, screen.x * 0.92f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(width, 0), ImVec2(width, screen.y * 0.9f));
    ImGui::SetNextWindowPos(ImVec2(screen.x * 0.5f, screen.y * 0.4f), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    bool open = true;
    // While an index is being made only its Cancel button stops it, not a stray Escape
    const bool visible = Themes::UI::begin("Missing index", w.build ? nullptr : &open, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_AlwaysAutoResize);
    if (!w.build) closeOnEscape(&open);
    if (visible) {
        auto nameOf = [](const std::string& path) { return std::filesystem::path(path).filename().string(); };
        ImGui::PushTextWrapPos(0.0f);
        if (!w.problems.empty()) {
            ImGui::TextUnformatted(w.problems.c_str());
            ImGui::Spacing();
        }
        if (w.files.empty()) {
            if (Themes::UI::primaryButton("Close")) open = false;
        } else if (w.build) {
            const float part = w.build->progress();
            std::string text = "Building the index of " + nameOf(w.files.front().path);
            const size_t all = w.made + w.files.size();
            if (all > 1) text += " (" + std::to_string(w.made + 1) + " of " + std::to_string(all) + ")";
            ImGui::TextUnformatted(text.c_str());
            // A negative value is ImGui's bar for a length that is not known
            ImGui::ProgressBar(part >= 0 ? part : -1.0f * (float)ImGui::GetTime(), ImVec2(-FLT_MIN, 0), part >= 0 ? nullptr : "");
            ImGui::TextDisabled("The file opens when this is done. You can carry on using GW.");
            if (ImGui::Button("Cancel")) open = false;
        } else {
            if (w.files.size() == 1) {
                ImGui::TextUnformatted(("No index for " + nameOf(w.files[0].path) + ". Build one now?").c_str());
            } else {
                ImGui::TextUnformatted("These files have no index. Build them now?");
                const size_t most = 8;
                for (size_t i = 0; i < w.files.size() && i < most; ++i) ImGui::BulletText("%s", nameOf(w.files[i].path).c_str());
                if (w.files.size() > most) ImGui::TextDisabled("and %d more", (int)(w.files.size() - most));
            }
            ImGui::TextDisabled("GW needs an index to open part of a file. It is saved beside the file, and is only made once.");
            ImGui::Spacing();
            if (Themes::UI::primaryButton("Build index")) w.agreed = true;
            ImGui::SameLine();
            if (ImGui::Button("Cancel")) open = false;
        }
        ImGui::PopTextWrapPos();
    }
    ImGui::End();
    if (!open) {
        w.stop();
        w.problems.clear();
    }
    if (w.build) plot->requestUiWake(ImGui::GetTime() + 0.1);
    else if (w.agreed || !open) plot->requestUiWake(ImGui::GetTime());
}

#endif

} // namespace Menu
