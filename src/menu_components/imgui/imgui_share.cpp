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

// The same on a disc of the accent colour while people can follow this window
static void drawFollowedIcon(ImDrawList* dl, ImVec2 min, ImVec2 max, float thickness) {
    const auto& p = Themes::UI::palette();
    dl->AddCircleFilled(ImVec2((min.x + max.x) * 0.5f, (min.y + max.y) * 0.5f), std::min(max.x - min.x, max.y - min.y) * 0.47f, Themes::UI::u32(p.accentFill));
    drawShareIcon(dl, min, max, Themes::UI::u32(p.accentFillInk), thickness);
}

static std::string peopleViewing() {
    const int n = Share::viewers();
    const int following = Share::followers();
    return (n == 0 ? "Nobody is viewing yet" : n == 1 ? "1 person viewing" : std::to_string(n) + " people viewing")
           + (following ? ", " + std::to_string(following) + " following you" : "");
}

// What the two tabs of the window share
struct ShareChoices {
    bool network{true}, encrypt{Share::encryptByDefault()}, follow{false};
    std::string error;
    std::vector<Share::File> files;
    Share::Certificate certificate;
    double readAt{-10};
    // While sharing, a choice takes effect at once
    void apply(Manager::GwPlot* plot) {
        error.clear();
        readAt = -10;
        if (Share::running() && !Share::change(*plot, network, encrypt && Share::canEncrypt(), error)) error = "Nothing was changed: " + error;
    }
};

static const char* NOT_ENCRYPTED_NOTE = "Not encrypted: others on the network could read the data, so use one you trust. GW is slow in Safari this way.";

static void drawShareTab(Manager::GwPlot* plot, ShareChoices& now, float em, const ImVec2& screen) {
    static std::string copied;
    static double copiedAt = -10;
    const bool on = Share::running();
    const auto& files = now.files;
    bool& follow = now.follow;
    ImGui::TextUnformatted(on ? (Share::password().empty() ? "Anyone with the link can see and copy the ticked files." : "Anyone with the link and the password can see and copy the ticked files.")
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

    Themes::UI::sectionHeading("Follow");
    bool followed = on ? Share::following() : follow;
    if (ImGui::Checkbox("Let people follow my view", &followed)) {
        if (on) Share::setFollowing(followed);
        follow = followed;
        plot->redraw = true;
    }
    ImGui::TextDisabled("%s", followed ? "People see everything in this window as you use it, with its menus and your pointer, and can look around on their own when they like."
                                       : "Each person looks around on their own, starting from your view.");


    Themes::UI::sectionHeading("Link");
    if (on) {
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
    }
    if (!Share::password().empty()) ImGui::TextDisabled("People also need the password, which is in the Advanced tab.");
    bool local = !now.network;
    if (ImGui::Checkbox("Local (this computer only)", &local)) {
        now.network = !local;
        now.apply(plot);
    }
    const bool encrypted = on ? Share::encrypted() : now.encrypt && Share::canEncrypt();
    if (!now.network) ImGui::TextDisabled("For a browser on this computer, which does not warn, or through an SSH tunnel to it.");
    else {
        ImGui::TextDisabled("Works for computers on your network while GW is open.");
        if (!encrypted) ImGui::TextDisabled("%s", NOT_ENCRYPTED_NOTE);
        else if (on ? Share::browsersWarn() : !now.certificate.vouched) ImGui::TextDisabled("%s", Share::ENCRYPTED_NOTE);
    }
    ImGui::Spacing();
    if (on) {
        ImGui::TextUnformatted(peopleViewing().c_str());
        ImGui::Spacing();
        if (ImGui::Button("Stop sharing")) Share::stop();
        plot->requestUiWake(ImGui::GetTime() + 1.0);  // keeps the count up to date
    } else {
        ImGui::BeginDisabled(ticked == 0);
        if (Themes::UI::primaryButton("Start sharing")) {
            now.error.clear();
            if (Share::start(*plot, now.network, encrypted, 0, now.error)) {
                for (const auto& path : left) Share::setShared(path, false);
                Share::setFollowing(follow);
                Share::update(*plot);
            } else now.error = "Could not start: " + now.error;
        }
        ImGui::EndDisabled();
    }
}

static ImGui::FileBrowser& certificateBrowser() {
    static ImGui::FileBrowser browser(ImGuiFileBrowserFlags_CloseOnEsc | ImGuiFileBrowserFlags_ConfirmOnEnter
                                      | ImGuiFileBrowserFlags_EditPathString | ImGuiFileBrowserFlags_SkipItemsCausingError);
    static bool initialised = false;
    if (!initialised) {
        browser.AddStandardShortcuts();
        initialised = true;
    }
    return browser;
}

// Typed out of sight, as people who follow see this window
static void drawSharePassword(const ShareChoices& now) {
    static char typed[128] = "";
    static bool visible = false;
    Themes::UI::sectionHeading("Password");
    if (!Share::password().empty()) {
        ImGui::TextUnformatted("People must enter the password before they see anything.");
        ImGui::TextDisabled("Send it separately from the link. GW forgets it when it closes.");
        if (now.network && !(now.encrypt && Share::canEncrypt())) ImGui::TextDisabled("Without encryption, others on the network could read it.");
        ImGui::Spacing();
        if (ImGui::Button("Copy password")) ImGui::SetClipboardText(Share::password().c_str());
        ImGui::SameLine();
        if (ImGui::Button("Remove password")) Share::setPassword("");
        return;
    }
    ImGui::TextDisabled("%s", Share::running() ? "Anyone with the link can see the files. Setting a password asks everyone for it, also those viewing now."
                                               : "Anyone with the link can see the files. With a password, people must enter that too.");
    const auto& style = ImGui::GetStyle();
    ImGui::SetNextItemWidth(-ImGui::CalcTextSize("Set password").x - style.FramePadding.x * 2 - style.ItemSpacing.x);
    bool set = ImGui::InputTextWithHint("##sharepassword", "New password", typed, sizeof(typed),
                                        ImGuiInputTextFlags_EnterReturnsTrue | (visible ? 0 : ImGuiInputTextFlags_Password));
    ImGui::SameLine();
    ImGui::BeginDisabled(!*typed);
    set |= ImGui::Button("Set password");
    ImGui::EndDisabled();
    ImGui::Checkbox("Show what I type", &visible);
    if (set && *typed) {
        Share::setPassword(typed);
        std::memset(typed, 0, sizeof(typed));
        visible = false;
    }
}

static void drawShareAdvancedTab(Manager::GwPlot* plot, ShareChoices& now, bool& choosingKey) {
    drawSharePassword(now);
    const auto& c = now.certificate;
    Themes::UI::sectionHeading("Encryption");
    ImGui::BeginDisabled(!Share::canEncrypt());
    bool encrypt = now.encrypt && Share::canEncrypt();
    if (ImGui::Checkbox("Encrypt links for the network", &encrypt)) {
        now.encrypt = encrypt;
        if (now.network) now.apply(plot);
    }
    ImGui::EndDisabled();
    ImGui::TextDisabled("%s", !Share::canEncrypt() ? "This GW was built without encryption." : encrypt ? "Others on the network can not read what is sent." : NOT_ENCRYPTED_NOTE);

    Themes::UI::sectionHeading("Certificate");
    ImGui::BeginDisabled(!encrypt);
    ImGui::TextDisabled("Browsers warn about the certificate GW makes for itself. To avoid that, use one from a recognised authority "
                        "for this computer's name. Your IT team may be able to give you one.");
    ImGui::Spacing();
    auto choose = [&](const char* title, bool key) {
        choosingKey = key;
        certificateBrowser().SetTitle(title);
        certificateBrowser().Open();
    };
    auto fileName = [](const std::string& path) { return std::filesystem::path(path).filename().string(); };
    auto shown = [&](const std::string& path, const char* otherwise) {
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(path.empty() ? otherwise : fileName(path).c_str());
        if (!path.empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", path.c_str());
    };
    shown(c.file, "Made by GW");
    if (ImGui::Button("Choose certificate...")) choose("Choose a certificate (PEM)", false);
    if (!c.file.empty()) {
        ImGui::SameLine();
        if (ImGui::Button("Use GW's own")) {
            Share::setCertificate(*plot, "", "");
            now.certificate = {};
            if (Share::encrypted()) now.apply(plot);
        }
        ImGui::Spacing();
        shown(c.key, "Private key in the same file");
        if (ImGui::Button("Choose private key...")) choose("Choose its private key (PEM)", true);
        ImGui::Spacing();
        if (!c.problem.empty()) ImGui::TextUnformatted(("Can not be used: " + c.problem).c_str());
        else {
            ImGui::TextUnformatted(("For " + c.name + ", until " + c.until).c_str());
            ImGui::TextDisabled("%s", !c.vouched ? "It is signed by itself, so browsers still warn unless they were told to trust it."
                                      : c.chain ? "Links start with this name, so it must lead to this computer on your network."
                                      : "Links start with this name, so it must lead to this computer on your network. If browsers still warn, "
                                        "choose the file with the full chain.");
        }
    }
    ImGui::EndDisabled();
}

void drawImGuiShareDialog(Manager::GwPlot* plot, bool* p_open) {
    if (!p_open || !*p_open) return;
    static ShareChoices now;
    static bool choosingKey = false;

    ImGui::FileBrowser& browser = certificateBrowser();
    browser.Display();
    if (browser.HasSelected()) {
        const std::string picked = browser.GetSelected().string();
        browser.ClearSelected();
        Share::setCertificate(*plot, choosingKey ? now.certificate.file : picked, choosingKey ? picked : "");
        now.certificate = Share::certificate(*plot);
        if (Share::encrypted() && now.certificate.problem.empty()) now.apply(plot);
    }

    const float em = ImGui::GetFontSize();
    const ImVec2 screen = ImGui::GetIO().DisplaySize;
    const float width = std::min(em * 32.0f, screen.x * 0.92f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(width, 0), ImVec2(width, screen.y * 0.9f));
    ImGui::SetNextWindowPos(ImVec2(screen.x * 0.5f, screen.y * 0.5f), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    const bool visible = Themes::UI::begin("Share", p_open, ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_AlwaysAutoResize);
    if (!browser.IsOpened()) closeOnEscape(p_open);
    if (!visible) { ImGui::End(); return; }
    if (ImGui::IsWindowAppearing()) { now.error.clear(); now.readAt = -10; }
    if (Share::running()) {  // which a command may have started
        now.network = Share::onNetwork();
        if (now.network) now.encrypt = Share::encrypted();
    }
    // Looks at the files on disk, so not on every frame
    if (ImGui::GetTime() - now.readAt > 1.0) {
        now.files = Share::openFiles(*plot);
        now.certificate = Share::certificate(*plot);
        now.readAt = ImGui::GetTime();
    }

    ImGui::PushTextWrapPos(0.0f);
    if (ImGui::BeginTabBar("##share_tabs")) {
        if (Themes::UI::tabItem("Share", nullptr, ImGuiTabItemFlags_NoPushId)) {
            drawShareTab(plot, now, em, screen);
            ImGui::EndTabItem();
        }
        if (Themes::UI::tabItem("Advanced", nullptr, ImGuiTabItemFlags_NoPushId)) {
            drawShareAdvancedTab(plot, now, choosingKey);
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
    if (!now.error.empty()) { ImGui::Spacing(); ImGui::TextUnformatted(now.error.c_str()); }
    ImGui::PopTextWrapPos();
    ImGui::End();
}

#endif

} // namespace Menu
