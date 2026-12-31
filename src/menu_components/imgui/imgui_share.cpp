// The Share window (Main menu > Share): which open files web browsers can see, who can connect,
// and the link to give them. See share.h
#include "../../share.h"

namespace Menu {

#ifndef __EMSCRIPTEN__

// A dot sending out waves, for the button shown in the top bar while sharing
static void drawShareIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, ImU32 col, float thickness) {
    const float side = std::min(max.x - min.x, max.y - min.y);
    const ImVec2 c((min.x + max.x) * 0.5f, (min.y + max.y) * 0.5f);
    dl->AddCircleFilled(c, std::max(1.5f, side * 0.085f), col);
    for (const float r : {side * 0.2f, side * 0.33f}) {
        for (const float facing : {0.f, IM_PI}) {
            dl->PathArcTo(c, r, facing - 0.85f, facing + 0.85f);
            dl->PathStroke(col, 0, thickness);
        }
    }
}

static std::string peopleViewing() {
    const int n = Share::viewers();
    return n == 0 ? "Nobody is viewing yet" : n == 1 ? "1 person viewing" : std::to_string(n) + " people viewing";
}

void drawImGuiShareDialog(Manager::GwPlot* plot, bool* p_open) {
    if (!p_open || !*p_open) return;
    static bool network = true, encrypt = Share::encryptByDefault();
    static std::string error, copied;
    static double copiedAt = -10;
    static std::vector<Share::File> files;
    static double filesAt = -10;

    const float em = ImGui::GetFontSize();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float width = std::min(em * 32.0f, screen.x * 0.92f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(width, 0), ImVec2(width, screen.y * 0.9f));
    ImGui::SetNextWindowPos(ImVec2(screen.x * 0.5f, screen.y * 0.5f), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    const bool visible = Themes::UI::begin("Share", p_open, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_AlwaysAutoResize);
    closeOnEscape(p_open);
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowAppearing()) { error.clear(); filesAt = -10; }
    // Looks at the files on disk, so not on every frame
    if (ImGui::GetTime() - filesAt > 1.0) { files = Share::openFiles(*plot); filesAt = ImGui::GetTime(); }

    ImGui::PushTextWrapPos(0.0f);
    const bool on = Share::running();
    ImGui::TextUnformatted(on ? "Anyone with the link can see and copy the ticked files."
                              : "Let people open these files in their web browser, each with their own view. They need only a link.");
    ImGui::Spacing();

    Themes::UI::sectionHeading("Files");
    if (files.empty()) ImGui::TextDisabled("No files are open");
    static std::set<std::string> left;  // unticked before sharing starts
    int ticked = 0;
    const float rowH = ImGui::GetFrameHeightWithSpacing();
    ImGui::BeginChild("##sharefiles", ImVec2(0, std::min((float)files.size() * rowH + em * 0.3f, std::max(rowH * 3, screen.y * 0.35f))));
    for (const auto& f : files) {
        ImGui::PushID(f.path.c_str());
        bool tick = f.problem.empty() && (on ? Share::isShared(f.path) : !left.count(f.path));
        ImGui::BeginDisabled(!f.problem.empty());
        if (ImGui::Checkbox(f.name.c_str(), &tick)) {
            if (on) Share::setShared(f.path, tick);
            else if (tick) left.erase(f.path);
            else left.insert(f.path);
        }
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled)) {
            ImGui::SetTooltip("%s", f.problem.empty() ? f.path.c_str() : (f.problem + "\n" + f.path).c_str());
        }
        const char* note = !f.problem.empty() ? f.problem.c_str() : f.kind == Share::File::Genome ? "reference" : f.remote ? "from the web" : "";
        if (*note) { ImGui::SameLine(); ImGui::TextDisabled("%s", note); }
        if (tick) ++ticked;
        ImGui::PopID();
    }
    ImGui::EndChild();
    if (on && ImGui::IsItemVisible()) ImGui::TextDisabled("People already viewing see changes here when they reload the page.");

    if (!on) {
        Themes::UI::sectionHeading("Who can connect");
        if (ImGui::RadioButton("Computers on my network", network)) network = true;
        if (ImGui::RadioButton("This computer only", !network)) network = false;
        const bool encrypting = network && encrypt && Share::canEncrypt();
        if (network) {
            ImGui::Spacing();
            bool tick = encrypting;
            ImGui::BeginDisabled(!Share::canEncrypt());
            if (ImGui::Checkbox("Encrypt the link", &tick)) encrypt = tick;
            ImGui::EndDisabled();
            ImGui::TextDisabled("%s", !Share::canEncrypt() ? "This GW was built without encryption. Use the link on a network you trust."
                                      : tick ? Share::ENCRYPTED_NOTE
                                      : "Others on the network could read the data, so use one you trust. GW is slow in Safari this way.");
        }
        ImGui::Spacing();
        ImGui::BeginDisabled(ticked == 0);
        if (Themes::UI::primaryButton("Start sharing")) {
            error.clear();
            if (Share::start(*plot, network, encrypting, 0, error)) {
                for (const auto& path : left) Share::setShared(path, false);
                Share::update(*plot);
            }
        }
        ImGui::EndDisabled();
    } else {
        Themes::UI::sectionHeading("Link");
        std::string link = Share::link();
        ImGui::SetNextItemWidth(-ImGui::CalcTextSize("Copied").x - ImGui::GetStyle().FramePadding.x * 2 - ImGui::GetStyle().ItemSpacing.x);
        ImGui::InputText("##sharelink", link.data(), link.size() + 1, ImGuiInputTextFlags_ReadOnly | ImGuiInputTextFlags_AutoSelectAll);
        ImGui::SameLine();
        const bool justCopied = ImGui::GetTime() - copiedAt < 2.0 && copied == link;
        if (ImGui::Button(justCopied ? "Copied###copylink" : "Copy###copylink", ImVec2(-FLT_MIN, 0))) {
            ImGui::SetClipboardText(link.c_str());
            copied = link;
            copiedAt = ImGui::GetTime();
        }
        ImGui::TextDisabled("%s", Share::onNetwork() ? "Works for computers on your network while GW is open."
                                                      : "Works on this computer only, or through an SSH tunnel to it.");
        if (Share::encrypted()) ImGui::TextDisabled("%s", Share::ENCRYPTED_NOTE);
        ImGui::Spacing();
        ImGui::TextUnformatted(peopleViewing().c_str());
        ImGui::Spacing();
        if (ImGui::Button("Stop sharing")) Share::stop();
        plot->requestUiWake(ImGui::GetTime() + 1.0);  // keeps the count up to date
    }
    if (!error.empty()) { ImGui::Spacing(); ImGui::TextUnformatted(("Could not start: " + error).c_str()); }
    ImGui::PopTextWrapPos();
    ImGui::End();
}

#endif

} // namespace Menu
