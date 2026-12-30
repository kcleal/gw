// imgui_sort_menu.cpp
// The ways to sort reads, shared by the menus that offer them: the top menu, the Tools panel
// and the list above the command bar.

#include <algorithm>
#include <set>
#include <string>
#include <vector>

#include "menu.h"
#include "plot_manager.h"
#include "tag_groups.h"

#include "imgui.h"

namespace Menu {

struct SortChoice {
    Utils::SortType sort;
    std::string label;
};

// How the active region, or the tiles, are sorted, with any position. The browser viewer is not
// told by its server, so there it is always NONE
static Utils::SortType currentSort(const Manager::GwPlot* plot) {
    if (plot->mode == Manager::Show::TILED) return plot->tileSortOption;
    if (plot->regions.empty()) return Utils::SortType::NONE;
    return plot->regions[std::clamp(plot->regionSelection, 0, (int)plot->regions.size() - 1)].sortOption;
}

// The command for a grouping, with a position if one is given
static std::string sortCommand(Utils::SortType group, const std::string& position = "") {
    const std::string words = Utils::sortWords(group);
    return "sort" + (words.empty() ? "" : " " + words) + (position.empty() ? "" : " " + position);
}

// The tags of the loaded reads: the read group first, then those with a name, then the rest.
// A tag being sorted by is always among them
static std::vector<SortChoice> sortTagChoices(const Manager::GwPlot* plot) {
    std::set<std::string> tags;
    for (const auto& cl : plot->collections) Segs::collectTags(cl, tags);
    if (plot->remoteCommand) tags.insert("RG");
    if (tags.empty()) {  // no reads are kept, as with tiles: ask the headers
        for (auto* hdr : plot->headers) if (hdr && sam_hdr_count_lines(hdr, "RG") > 0) tags.insert("RG");
    }
    const std::string current = Utils::sortTag(currentSort(plot));
    if (!current.empty()) tags.insert(current);
    std::vector<SortChoice> choices;
    for (const auto& tag : tags) {
        const std::string name = Segs::tagDescription(tag);
        choices.push_back({Utils::sortByTag(tag), name.empty() ? tag : name + " (" + tag + ")"});
    }
    const Utils::SortType rg = Utils::sortByTag("RG");
    std::stable_sort(choices.begin(), choices.end(), [&](const SortChoice& a, const SortChoice& b) {
        auto order = [&](const SortChoice& c) { return c.sort == rg ? 0 : c.label.size() > 2 ? 1 : 2; };
        return order(a) < order(b);
    });
    return choices;
}

// Text field and button to sort by a tag that is not listed. Returns the tag once it is asked for
static std::string sortTagField(float width) {
    static char tag[3] = {};
    const float buttonW = ImGui::CalcTextSize("Sort").x + ImGui::GetStyle().FramePadding.x * 2 + ImGui::GetStyle().ItemSpacing.x;
    ImGui::SetNextItemWidth(std::max(ImGui::GetFrameHeight() * 2.f, width - buttonW));
    bool go = ImGui::InputTextWithHint("##sort_tag", "other tag", tag, sizeof(tag),
                                       ImGuiInputTextFlags_CharsNoBlank | ImGuiInputTextFlags_EnterReturnsTrue);
    ImGui::SameLine();
    ImGui::BeginDisabled(!Utils::isTagName(tag));
    go = ImGui::Button("Sort##sort_tag_go") || go;
    ImGui::EndDisabled();
    if (!go || !Utils::isTagName(tag)) return "";
    const std::string picked = tag;
    tag[0] = '\0';
    return picked;
}

static Utils::SortType sortForTag(const std::string& tag) {
    return tag == "HP" ? Utils::SortType::HP : Utils::sortByTag(tag);
}

} // namespace Menu
