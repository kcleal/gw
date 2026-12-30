// imgui_close_dialog.cpp
// Close-file dialog: lists open BAM/track/variant files for removal
// Extracted from menu.cpp with no functional changes.

#include <algorithm>
#include <filesystem>
#include <string>
#include <vector>

#include "menu.h"
#include "plot_manager.h"
#include "plot_commands.h"
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "imfilebrowser.h"
#include "ui_style.h"

namespace Menu {

// Ask-before-close confirmation for destructive track/file actions.
// 'pending' holds the item's display name; set it where the user triggers the
// action, then call this each frame while it is non-empty. Returns true once
// when the user confirms — the caller then performs the action. Cancel,
// Escape or dismissing the dialog just clears 'pending'.
bool confirmItemClose(const char* title, const char* what, std::string& pending, bool& redraw) {
    if (pending.empty()) return false;
    bool confirmed = false;
    if (!ImGui::IsPopupOpen(title, ImGuiPopupFlags_None))
        ImGui::OpenPopup(title);
    ImVec2 center = ImGui::GetMainViewport()->GetCenter();
    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (Themes::UI::beginPopupModal(title, nullptr, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoNav)) {
        ImGui::Text("Close %s '%s'?", what, pending.c_str());
        ImGui::Separator();
        if (ImGui::Button("Close", ImVec2(120, 0))) {
            confirmed = true;
            pending.clear();
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120, 0)) || closeOnEscape()) {
            pending.clear();
            ImGui::CloseCurrentPopup();
        }
        ImGui::EndPopup();
    } else {
        // Dismissed without choosing (host window gone); don't leave a stale request
        pending.clear();
    }
    if (confirmed) redraw = true;
    return confirmed;
}

void drawImGuiCloseDialog(Manager::GwPlot* plot, bool* p_open, bool& redraw)
{
    if (!p_open || !*p_open)
        return;

    ImGuiIO& io = ImGui::GetIO();
    float ms = std::max(plot->monitorScale, 1.0f);

    ImGui::SetNextWindowSize(
        ImVec2(std::min(480.f * ms, io.DisplaySize.x * 0.85f),
               std::min(320.f * ms, io.DisplaySize.y * 0.70f)),
        ImGuiCond_FirstUseEver);

    ImGui::SetNextWindowPos(
        ImVec2(io.DisplaySize.x * 0.5f,
               io.DisplaySize.y * 0.5f),
        ImGuiCond_FirstUseEver,
        ImVec2(0.5f, 0.5f));

    bool visible = Themes::UI::begin("Close File", p_open, ImGuiWindowFlags_NoCollapse);
    if (closeOnEscape(p_open)) redraw = true;
    if (!visible)
    {
        ImGui::End();
        return;
    }

    // Build flat list of files
    enum class FileEntryType {
        Bam,
        Track,
        Variant
    };

    struct FileEntry {
        FileEntryType type;
        int index;
        std::string label;
    };

    std::vector<FileEntry> entries;

    for (int i = 0; i < (int)plot->bam_paths.size(); ++i) {
        std::filesystem::path p(plot->bam_paths[i]);
        entries.push_back({
            FileEntryType::Bam,
            i,
            "[BAM] " + p.filename().string()
        });
    }

    if(plot->remoteCommand) for(int i=0;i<int(plot->remoteTracks.size());++i)
        entries.push_back({FileEntryType::Track,i,"[Track] "+plot->remoteTracks[i].name});
    for (int i = 0; i < (int)plot->tracks.size(); ++i) {
        std::filesystem::path p(plot->tracks[i].path);
        entries.push_back({
            FileEntryType::Track,
            i,
            "[Track] " + p.filename().string()
        });
    }

    for (int i = 0; i < (int)plot->variantTracks.size(); ++i) {
        const std::string& name =
            plot->variantTracks[i].fileName.empty()
                ? plot->variantTracks[i].path
                : plot->variantTracks[i].fileName;

        std::filesystem::path p(name);
        entries.push_back({
            FileEntryType::Variant,
            i,
            "[Var] " + p.filename().string()
        });
    }

    static std::vector<char> selected;
    if (selected.size() != entries.size()) {
        selected.assign(entries.size(), 0);
    }

    ImGui::TextDisabled("Select files to close:");
    ImGui::Spacing();

    float listH =
        ImGui::GetContentRegionAvail().y -
        ImGui::GetFrameHeightWithSpacing() - 8.f;

    if (ImGui::BeginListBox("##filelist", ImVec2(-FLT_MIN, listH))) {
        for (int i = 0; i < (int)entries.size(); ++i) {
            ImGui::PushID(i);
            bool checked = selected[i] != 0;
            if (ImGui::Checkbox(entries[i].label.c_str(), &checked)) {
                selected[i] = checked ? 1 : 0;
            }
            ImGui::PopID();
        }
        ImGui::EndListBox();
    }

    ImGui::Spacing();

    bool canClose = false;
    for (char s : selected) {
        if (s) { canClose = true; break; }
    }

    if (!canClose)
        ImGui::BeginDisabled();

    if (ImGui::Button("Close selected")) {

        std::ostream& out =
            plot->terminalOutput ? std::cout : plot->outStr;

        std::vector<int> bamIdx, trackIdx, varIdx;

        for (int i = 0; i < (int)entries.size(); ++i) {
            if (!selected[i]) continue;

            const auto& e = entries[i];
            if (e.type == FileEntryType::Bam)
                bamIdx.push_back(e.index);
            else if (e.type == FileEntryType::Track)
                trackIdx.push_back(e.index);
            else
                varIdx.push_back(e.index);
        }

        auto closeDescending =
            [&](std::vector<int>& idxs, const char* prefix)
        {
            std::sort(idxs.begin(), idxs.end(), std::greater<int>());
            for (int idx : idxs) {
                std::string cmd =
                    std::string("rm ") + prefix + std::to_string(idx);
                if(plot->remoteCommand) plot->remoteCommand(cmd);
                else Commands::run_command_map(plot, cmd, out);
            }
        };

        closeDescending(varIdx, "var");
        closeDescending(trackIdx, "track");
        closeDescending(bamIdx, "bam");

        selected.clear();
        *p_open = false;
        redraw = true;
        plot->processed = false;
    }

    if (!canClose)
        ImGui::EndDisabled();

    ImGui::SameLine();

    if (ImGui::Button("Cancel")) {
        selected.clear();
        *p_open = false;
    }

    ImGui::End();
}

// GW was asked to close while labels or comments made in this session have no file to go to
void drawImGuiQuitDialog(Manager::GwPlot* plot, bool& redraw) {
    if (!plot->quitPending) return;
    static char path[1024] = "";
    static std::string error;
    const char* title = "Save labels?";
    if (!ImGui::IsPopupOpen(title)) {
        std::string suggested = plot->outLabelFile;
        if (suggested.empty()) {  // beside the variant file
            std::filesystem::path file("labels.tsv");
            for (const auto& vt : plot->variantTracks) {
                std::error_code ec;
                if (Utils::isRemote(vt.path) || !std::filesystem::is_regular_file(vt.path, ec)) continue;
                file = std::filesystem::path(vt.path);
                file += ".labels.tsv";
                break;
            }
            std::error_code ec;
            const auto full = std::filesystem::absolute(file, ec);
            suggested = (ec ? file : full).string();
        }
        std::snprintf(path, sizeof(path), "%s", suggested.c_str());
        error.clear();
        ImGui::OpenPopup(title);
    }
    ImGui::SetNextWindowPos(ImGui::GetMainViewport()->GetCenter(), ImGuiCond_Always, ImVec2(0.5f, 0.5f));
    if (!Themes::UI::beginPopupModal(title, nullptr, ImGuiWindowFlags_AlwaysAutoResize)) return;
    ImGui::TextUnformatted("The labels and comments you made have not been saved.");
    const float em = ImGui::GetFontSize();
    ImGui::SetNextItemWidth(std::min(em * 34.0f, ImGui::GetIO().DisplaySize.x * 0.85f));
    ImGui::InputText("##quit_label_path", path, sizeof(path));
    if (!error.empty()) ImGui::TextWrapped("%s", error.c_str());
    ImGui::Separator();
    auto done = [&]() {
        plot->quitPending = false;
        redraw = true;
        ImGui::CloseCurrentPopup();
    };
    ImGui::BeginDisabled(path[0] == '\0');
    if (ImGui::Button("Save and quit")) {
        const std::string before = plot->outLabelFile;
        plot->setOutLabelFile(path);
        if (plot->saveLabels()) {
            plot->quitConfirmed = plot->triggerClose = true;
            done();
        } else {
            plot->setOutLabelFile(before);
            error = "The labels could not be written there. Choose another place.";
        }
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Quit without saving")) {
        plot->quitConfirmed = plot->triggerClose = true;
        done();
    }
    ImGui::SameLine();
    if (ImGui::Button("Cancel") || closeOnEscape()) done();
    ImGui::EndPopup();
}

} // namespace Menu
