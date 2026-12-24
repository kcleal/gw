// menu_commands.cpp
// Command switch state helpers
// Extracted from menu.cpp with no functional changes.

#include <cstdio>
#include <sstream>
#include <string>
#include <unordered_set>

#include "help.h"
#include "menu.h"
#include "plot_commands.h"
#include "plot_manager.h"
#include "themes.h"

namespace Menu {

int getCommandSwitchValue(Themes::IniOptions &opts,
                          std::string &cmd_s,
                          bool &drawLine)
{
    if (cmd_s == "tlen-y") {
        return (int)opts.tlen_yscale;
    } else if (cmd_s == "soft-clips") {
        return (int)(opts.soft_clip_threshold > 0);
    } else if (cmd_s == "mismatches") {
        return (int)(opts.snp_threshold > 0);
    } else if (cmd_s == "log2-cov") {
        return (int)(opts.log2_cov);
    } else if (cmd_s == "expand-tracks") {
        return (int)(opts.expand_tracks);
    } else if (cmd_s == "line") {
        return (int)drawLine;
    } else if (cmd_s == "indels" || cmd_s == "insertions") {
        return (int)(opts.small_indel_threshold > 0);
    } else if (cmd_s == "edges") {
        return (int)(opts.edge_highlights > 0);
    } else if (cmd_s == "cov") {
        return (int)(opts.max_coverage > 0);
    } else if (cmd_s == "mods") {
        return (int)(opts.parse_mods);
    } else if (cmd_s == "alignments") {
        return (int)(opts.alignments);
    } else if (cmd_s == "labels") {
        return (int)(opts.data_labels);
    } else if (cmd_s == "centre-line") {
        return (int)(opts.centre_line);
    } else if (cmd_s == "sync-regions") {
        return (int)(opts.sync_regions);
    } else if (cmd_s == "translate") {
        return (int)(opts.show_translation);
    }
    return -1;
}

std::string currentValue(Manager::GwPlot* plot, const std::string& command) {
    if (plot->remoteCommand) return "";  // the values are on the server
    const Help::Command* c = Help::findCommand(command);
    if (!c) return "";
    Themes::IniOptions& opts = plot->opts;
    std::istringstream words(command);
    std::string name, argument;
    words >> name >> argument;
    name = c->name;
    if (name == "set") {  // the saved setting, which a command such as 'ylim' may have changed for now
        const Help::Setting* setting = Help::findSetting(argument);
        if (!setting) return "";
        const std::string value = settingValue(opts, setting->key);
        return value.empty() ? "not set" : "saved as " + value;
    }
    if (name == "translate" && (argument == "code" || argument == "strand" || argument == "frame")) name += "_" + argument;

    std::string value;
    const int on = getCommandSwitchValue(opts, name, plot->drawLine);
    if (name == "cov" && on == 1 && opts.max_coverage < 100000) value = "on, up to " + std::to_string(opts.max_coverage);
    else if (on >= 0) value = on ? "on" : "off";
    else if (name == "dock") value = plot->labelTableDocked ? "on" : "off";
    else if (name == "tiles" && !plot->variantTracks.empty()) value = plot->mode == Manager::Show::TILED ? "on" : "off";
    else if (name == "ylim") value = std::to_string(opts.tlen_yscale ? opts.max_tlen : opts.ylim);
    else if (name == "indel-length") value = std::to_string(opts.indel_length);
    else if (name == "min-junction-reads") value = std::to_string(opts.min_junction_reads);
    else if (name == "font-size") value = std::to_string(opts.font_size);
    else if (name == "max-view") value = opts.max_view > 0 ? Utils::formatNum(opts.max_view) + " bp" : "off";
    else if (name == "link") value = opts.link;
    else if (name == "theme") value = opts.custom_theme_enabled ? opts.custom_theme_name : opts.theme_str;
    else if (name == "colour-by") value = opts.colour_by_tag.empty() ? "off" : opts.colour_by_tag;
    else if (name == "strand" || name == "translate_strand") value = opts.forward_strand ? "+" : "-";
    else if (name == "translate_code") value = std::to_string(opts.translation_code);
    else if (name == "grid") value = std::to_string(opts.number.x) + "x" + std::to_string(opts.number.y);
    else if (name == "filter" || name == "remove-filter") {
        for (const auto& f : plot->filters) value += (value.empty() ? "" : "; ") + f.filter_str;
        if (value.empty()) value = "none";
    } else if (name == "tab-track-height") {
        char text[32];
        std::snprintf(text, sizeof(text), "%g", (double)opts.tab_track_height);
        value = text;
    } else if (name == "colour") {
        const int paint = Commands::colourFromName(argument);
        if (paint < 0) return "";
        int a = 0, r = 0, g = 0, b = 0;
        opts.theme.getPaintARGB(paint, a, r, g, b);
        value = std::to_string(a) + " " + std::to_string(r) + " " + std::to_string(g) + " " + std::to_string(b);
    }
    return value.empty() ? "" : "currently " + value;
}

bool needsValue(const std::string& command) {
    const Help::Command* c = Help::findCommand(command);
    if (!c) return false;
    std::istringstream words(command);
    std::string first, second, third;
    words >> first >> second >> third;
    const std::string name = c->name;
    if (name == "set") return third.empty() && Help::findSetting(second);
    if (name == "colour") return third.empty() && (second.empty() || Commands::colourFromName(second) >= 0);
    if (name == "translate") return third.empty() && (second == "code" || second == "strand" || second == "frame");
    static const std::unordered_set<std::string> names = {
        "ylim", "indel-length", "min-junction-reads", "font-size", "max-view", "colour-by", "grid", "tab-track-height",
        "translate_code", "translate_strand", "translate_frame", "filter", "goto", "save", "remove", "move-bam", "move-track"};
    return second.empty() && names.count(name) > 0;
}

} // namespace Menu
