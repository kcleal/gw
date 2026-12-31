// The Export bundle window (Main menu > Export bundle): saves the view and the part of each file it shows as
// one file, for someone else to open. See bundle.h
#include "../../bundle.h"

namespace Menu {

static ImGui::FileBrowser& bundleFileBrowser() {
    static ImGui::FileBrowser browser(ImGuiFileBrowserFlags_EnterNewFilename | ImGuiFileBrowserFlags_CreateNewDir
                                      | ImGuiFileBrowserFlags_CloseOnEsc | ImGuiFileBrowserFlags_ConfirmOnEnter
                                      | ImGuiFileBrowserFlags_EditPathString | ImGuiFileBrowserFlags_SkipItemsCausingError);
    static bool initialised = false;
    if (!initialised) {
        browser.SetTitle("Export bundle");
        browser.SetOkButtonLabel("Save");
        browser.SetTypeFilters({".gw.zip"});
        browser.AddStandardShortcuts();
        initialised = true;
    }
    return browser;
}

static std::string bundleName(const Manager::GwPlot* plot, bool all) {
    if (all && !plot->variantTracks.empty()) {
        const std::string name = std::filesystem::path(plot->variantTracks[0].path).filename().string();
        return name.substr(0, name.find('.')) + ".gw.zip";
    }
    if (plot->regions.empty()) return "view.gw.zip";
    const auto& r = plot->regions[0];
    std::string name = r.chrom + "_" + std::to_string(r.start) + "_" + std::to_string(r.end);
    for (char& c : name) if (std::strchr("<>:\"|?*\\/", c)) c = '_';
    return name + ".gw.zip";
}

void drawImGuiBundleDialog(Manager::GwPlot* plot, bool* p_open) {
    auto& job = Bundle::current();
    if (job.active()) plot->requestUiWake(ImGui::GetTime() + 0.1);
    if (!p_open || !*p_open) return;
    static Bundle::Options options;
    static std::string error;

    ImGui::FileBrowser& browser = bundleFileBrowser();
    browser.Display();
    std::string target;
    if (browser.HasSelected()) {
        target = browser.GetSelected().string();
        browser.ClearSelected();
    }

    const float em = ImGui::GetFontSize();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float width = std::min(em * 32.0f, screen.x * 0.92f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(width, 0), ImVec2(width, screen.y * 0.9f));
    ImGui::SetNextWindowPos(ImVec2(screen.x * 0.5f, screen.y * 0.5f), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    const bool visible = Themes::UI::begin("Export bundle", p_open, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_AlwaysAutoResize);
    if (!browser.IsOpened()) closeOnEscape(p_open);
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowAppearing()) {
        error.clear();
        if (!job.active() && !job.fresh()) job.clear();
    }

    ImGui::PushTextWrapPos(0.0f);
    if (job.active()) {
        ImGui::TextUnformatted(("Writing " + std::filesystem::path(job.target()).filename().string()).c_str());
        ImGui::ProgressBar(job.progress(), ImVec2(-FLT_MIN, 0));
        ImGui::TextDisabled("You can carry on using GW.");
        ImGui::Spacing();
        if (ImGui::Button("Cancel")) job.stop();
    } else if (const Bundle::Result* done = job.result(); done && done->error.empty()) {
        ImGui::TextUnformatted(("Saved " + std::filesystem::path(job.target()).filename().string() + ", " + Bundle::sizeText(done->bytes)).c_str());
#ifndef __EMSCRIPTEN__
        ImGui::TextDisabled("%s", job.target().c_str());
#endif
        ImGui::Spacing();
        ImGui::TextUnformatted("To see it, drop it on a GW window, or on the web version of GW:\nkcleal.github.io/gw/app");
        for (const auto& note : done->notes) ImGui::TextDisabled("%s", note.c_str());
        ImGui::Spacing();
        if (Themes::UI::primaryButton("Close")) { *p_open = false; job.clear(); }
        ImGui::SameLine();
        if (ImGui::Button("Export another")) job.clear();
    } else {
        if (done && done->error != "stopped") error = done->error;
        if (done) job.clear();
        ImGui::TextUnformatted("Saves this view and the data in it as one file, for someone to open in GW or in a web browser.");
        ImGui::Spacing();

        Themes::UI::sectionHeading("Files");
        struct Row { std::string path; const char* note; };
        std::vector<Row> rows;
        if (!plot->reference.empty()) rows.push_back({plot->reference, "reference"});
        for (const auto& path : plot->bam_paths) rows.push_back({path, ""});
        for (const auto& t : plot->tracks) if (t.kind != HGW::ROI && t.kind != HGW::INTRON && t.kind != HGW::MOTIF) rows.push_back({t.path, ""});
        bool variants = false;
        for (const auto& v : plot->variantTracks) {
            if (v.type == HGW::TrackType::IMAGES) continue;
            rows.push_back({v.path, "variants"});
            variants = variants || !options.leave.count(v.path);
        }
        if (rows.empty()) ImGui::TextDisabled("No files are open");
        const float rowH = ImGui::GetFrameHeightWithSpacing();
        ImGui::BeginChild("##bundlefiles", ImVec2(0, std::min((float)rows.size() * rowH + em * 0.3f, std::max(rowH * 3, screen.y * 0.3f))));
        for (size_t i = 0; i < rows.size(); ++i) {
            ImGui::PushID((int)i);
            bool tick = !options.leave.count(rows[i].path);
            const std::string name = std::filesystem::path(rows[i].path).filename().string();
            if (ImGui::Checkbox(name.c_str(), &tick)) {
                if (tick) options.leave.erase(rows[i].path);
                else options.leave.insert(rows[i].path);
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", rows[i].path.c_str());
            if (*rows[i].note) { ImGui::SameLine(); ImGui::TextDisabled("%s", rows[i].note); }
            ImGui::PopID();
        }
        ImGui::EndChild();

        Themes::UI::sectionHeading("Places");
        if (!variants) options.allVariants = false;
        if (ImGui::RadioButton("What is in view", !options.allVariants)) options.allVariants = false;
        ImGui::BeginDisabled(!variants);
        if (ImGui::RadioButton("Every variant in the open variant files", options.allVariants)) options.allVariants = true;
        ImGui::EndDisabled();
        ImGui::SetNextItemWidth(em * 9.0f);
        if (ImGui::InputInt("bases more on each side", &options.pad, 500, 5000)) options.pad = std::clamp(options.pad, 0, 1000000);
        ImGui::Checkbox("Mates and split parts of these reads", &options.mates);
        ImGui::Spacing();
        ImGui::TextDisabled("The file has the reads and variants of these places, with the names of the samples. Send it only to people who may see them.");
        ImGui::Spacing();
        ImGui::BeginDisabled(rows.empty());
        if (Themes::UI::primaryButton("Export")) {
            error.clear();
#ifdef __EMSCRIPTEN__
            target = "/tmp/" + bundleName(plot, options.allVariants);
#else
            browser.SetInputName(bundleName(plot, options.allVariants));
            browser.Open();
#endif
        }
        ImGui::EndDisabled();
        if (!target.empty()) error = job.start(Bundle::prepare(*plot, target, options));
        if (!error.empty()) { ImGui::Spacing(); ImGui::TextUnformatted(("Could not export: " + error).c_str()); }
    }
    ImGui::PopTextWrapPos();
    ImGui::End();
}

} // namespace Menu
