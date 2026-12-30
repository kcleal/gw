#include "menu.h"
#include "help.h"
#include "menu_components/online_genome_utils.h"

#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "imfilebrowser.h"

#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cctype>
#include "ui_style.h"

namespace Menu {

#if !defined(__EMSCRIPTEN__)
// Flag shared between renderNamePathTable (button) and drawImGuiSettings (popup).
static bool openOnlineGenomesPopup = false;
#endif

// ----------------------------------------------------------------------------
// Applying typed values
//
// Fields apply without Enter: cheap options apply on every edit; options with
// costly or disruptive effects (paths, keys, label reloads, window size) apply
// when the field loses focus, which covers Enter, Tab, tapping elsewhere,
// switching tab and closing Settings. The text being typed is kept as a draft
// until then, so the field does not jump back to the stored value.
// ----------------------------------------------------------------------------
struct SettingDraft {
    std::string key;
    Themes::MenuTable mt;
    OptionKind kind;
    std::string value;
    int frame;  // last frame its widget was drawn
};
static std::unordered_map<std::string, SettingDraft> settingDrafts;

static std::string draftId(Themes::MenuTable mt, const std::string& key) {
    return getMenuKey(mt) + "/" + key;
}

static bool isDigits(const std::string& v) {
    return !v.empty() && std::all_of(v.begin(), v.end(), [](unsigned char c) { return std::isdigit(c); });
}

// Whether a value may be applied while it is still being typed
static bool applyWhileTyping(const std::string& key, OptionKind kind, const std::string& value) {
    switch (kind) {
        case Int:
            if (!isDigits(value) || value.size() > 9) return false;
            return key != "font_size" || std::stoi(value) >= 6;  // skip "1" on the way to "14"
        case Float:
            return true;
        case IntByInt: {
            if (key != "number") return false;  // dimensions take effect at the next start
            try {
                std::string v = value;
                Utils::Dims d = Utils::parseDimensions(v);
                return d.x > 0 && d.y > 0 && d.x <= 50 && d.y <= 50;
            } catch (...) { return false; }
        }
        case String:
            return key != "ui_scale" && key != "labels" && key != "parse_label" && key != "track_label_parser_rules";
        default:  // Path, KeyboardKey
            return false;
    }
}

// Store a value and run its side effects
static void applySettingValue(const std::string& key, Themes::MenuTable mt, OptionKind kind,
                              const std::string& value, Themes::IniOptions& opts, Manager::GwPlot* plot) {
    Option opt(key, kind, value, mt);
    switch (kind) {
        case Int:
            if (!isDigits(value)) return;  // an emptied field keeps its stored value
            applyIntOption(opt, opts);
            if (key == "font_size" && plot) {
                plot->fonts.setTypeface(opts.font_str, opts.font_size);
                plot->fonts.setOverlayHeight(plot->monitorScale);
            }
            break;
        case Float:
            applyFloatOption(opt, opts);
            break;
        case IntByInt:
            applyIntByIntOption(opt, opts);
            if (key == "number" && plot) {  // tile grid: lay out again straight away
                plot->imageCache.clear();
                plot->imageCacheQueue.clear();
                plot->processed = false;
            }
            break;
        case KeyboardKey:
            applyKeyboardKeyOption(opt, opts);
            break;
        case Path:
            applyPathOption(opt, opts);
            break;
        case Bool:
            applyBoolOption(opt, opts);
            if (plot && key == "dock_windows") plot->setAllDocked(opts.dock_windows);
            if (plot && key == "mods_unmodified") {
                plot->processed = false;  // reads are drawn again, not just the cached image
                plot->imageCache.clear();
                plot->imageCacheQueue.clear();
            }
            break;
        case ThemeOption: applyThemeOption(opt, opts); break;
        case LinkOption: applyLinkOption(opt, opts); break;
        case WheelOption: applyWheelOption(opt, opts); break;
        default:
            applyStringOption(opt, opts);
            if (plot) {
                if (key == "track_label_parser_rules") plot->reloadPathBackedTracks();
                if (key == "labels") plot->applyLabelChoices();
                if (key == "parse_label") plot->applyParseLabel();
            }
            break;
    }
    if (plot) plot->redraw = true;
}

static bool settingTable(const std::string& key, Themes::MenuTable& mt) {
    const Help::Setting* s = Help::findSetting(key);
    if (!s) return false;
    static const std::unordered_map<std::string, Themes::MenuTable> tables = {
        {"General", Themes::MenuTable::GENERAL}, {"View thresholds", Themes::MenuTable::VIEW_THRESHOLDS},
        {"Navigation", Themes::MenuTable::NAVIGATION}, {"Interaction", Themes::MenuTable::INTERACTION},
        {"Labelling", Themes::MenuTable::LABELLING}};
    auto it = tables.find(s->section);
    if (it == tables.end()) return false;
    mt = it->second;
    return true;
}

std::string settingValue(const Themes::IniOptions& opts, const std::string& key) {
    Themes::MenuTable mt;
    if (!settingTable(key, mt)) return "";
    if (key == "theme" && opts.custom_theme_enabled) return "custom:" + opts.custom_theme_name;
    const auto section = opts.myIni.get(getMenuKey(mt));
    return section.has(key) ? section.get(key) : "";
}

std::string changeSetting(Manager::GwPlot* plot, const std::string& key, const std::string& typed) {
    Themes::MenuTable mt;
    if (!settingTable(key, mt)) return "no setting called '" + key + "'";
    std::string name = key, value = typed;
    const OptionKind kind = optionFromStr(name, mt, value).kind;
    auto number = [&](double low, double high) {
        double v = 0;
        size_t used = 0;
        try { v = std::stod(value, &used); } catch (...) {}
        return used == value.size() && v >= low && v <= high;  // false for nan
    };
    switch (kind) {
        case Bool:
            for (const char* yes : {"on", "yes", "1", "True"}) if (value == yes) value = "true";
            for (const char* no : {"off", "no", "0", "False"}) if (value == no) value = "false";
            if (value != "true" && value != "false") return key + " is true or false";
            break;
        case Int: {
            const bool zero = key == "soft_clip" || key == "max_view" || key == "mods_qual_threshold" || key == "splice_cluster_eps";
            int low = zero ? 0 : 1, high = 999999999;
            if (key == "font_size") { low = 6; high = 48; }
            if (key == "mods_qual_threshold") high = 255;
            if (!isDigits(value) || !number(low, high))
                return key + " is a whole number" + (high < 999999999 ? " from " + std::to_string(low) + " to " + std::to_string(high)
                                                                      : ", " + std::to_string(low) + " or more");
            break;
        }
        case Float: {
            const bool share = key == "tabix_track_height";
            if (!number(0, share ? 1 : 1000)) return key + (share ? " is a number from 0 to 1" : " is a number, 0 or more");
            break;
        }
        case IntByInt: {
            const int most = key == "number" ? 50 : 20000;
            int x = 0, y = 0, end = 0;
            if (std::sscanf(value.c_str(), "%dx%d%n", &x, &y, &end) != 2 || end != (int)value.size() || x < 1 || y < 1 || x > most || y > most)
                return key + " is a width and height, such as " + (key == "number" ? "3x3" : "1366x768");
            break;
        }
        case KeyboardKey: {
            std::unordered_map<std::string, int> keys;
            Keys::getKeyTable(keys);
            for (auto& c : value) c = (char)std::toupper((unsigned char)c);
            if (!keys.count(value)) return "there is no key called " + value;
            break;
        }
        case LinkOption:
            if (value != "none" && value != "sv" && value != "all") return "link is none, sv or all";
            break;
        case WheelOption:
            if (value != "zoom" && value != "scroll") return "mouse_wheel is zoom or scroll";
            break;
        case ThemeOption: {
            plot->opts.ensureCustomThemesLoaded();
            const auto base = Themes::baseThemeNames();
            const std::string own = value.rfind("custom:", 0) == 0 ? value.substr(7) : value;
            bool known = std::find(base.begin(), base.end(), value) != base.end();
            for (const auto& saved : plot->opts.custom_themes) known = known || saved.name == own;
            if (!known) return "no theme called '" + value + "'";
            break;
        }
        default: break;
    }
    applySettingValue(key, mt, kind, value, plot->opts, plot);
    if (kind == ThemeOption) {
        for (auto& t : plot->tracks) t.setPaint(t.isSignal() ? plot->opts.theme.fcBigWig : plot->opts.theme.fcTrack);
    }
    return "";
}

// Call straight after the field's widget. Returns true when a value was applied.
static bool trackSettingEdit(const std::string& key, Themes::MenuTable mt, OptionKind kind,
                             bool edited, const std::string& typed,
                             Themes::IniOptions& opts, Manager::GwPlot* plot) {
    const std::string id = draftId(mt, key);
    bool applied = false;
    if (edited) {
        settingDrafts[id] = {key, mt, kind, typed, ImGui::GetFrameCount()};
        if (applyWhileTyping(key, kind, typed)) {
            applySettingValue(key, mt, kind, typed, opts, plot);
            applied = true;
        }
    } else {
        auto it = settingDrafts.find(id);
        if (it != settingDrafts.end()) it->second.frame = ImGui::GetFrameCount();
    }
    if (ImGui::IsItemDeactivatedAfterEdit()) {
        auto it = settingDrafts.find(id);
        if (it != settingDrafts.end()) {
            applySettingValue(key, mt, kind, it->second.value, opts, plot);
            settingDrafts.erase(it);
            applied = true;
        }
    }
    return applied;
}

static const std::string* settingDraft(Themes::MenuTable mt, const std::string& key) {
    auto it = settingDrafts.find(draftId(mt, key));
    return it == settingDrafts.end() ? nullptr : &it->second.value;
}

// Apply drafts whose field is no longer drawn (tab switched, window closed)
static void commitSettingDrafts(Themes::IniOptions& opts, Manager::GwPlot* plot, bool all) {
    const int frame = ImGui::GetFrameCount();
    for (auto it = settingDrafts.begin(); it != settingDrafts.end();) {
        if (all || it->second.frame != frame) {
            const SettingDraft d = it->second;
            it = settingDrafts.erase(it);
            applySettingValue(d.key, d.mt, d.kind, d.value, opts, plot);
        } else {
            ++it;
        }
    }
}

// ----------------------------------------------------------------------------
// Render a single ini key/value widget
// ----------------------------------------------------------------------------
// What a setting does and, where it is shown under a readable name, its key in the config file
static void settingTooltip(const char* summary, const char* key) {
    if (!ImGui::BeginTooltip()) return;
    ImGui::PushTextWrapPos(ImGui::GetFontSize() * 26.0f);
    ImGui::TextUnformatted(summary);
    if (key) ImGui::TextDisabled("%s", key);
    ImGui::PopTextWrapPos();
    ImGui::EndTooltip();
}

static bool renderIniWidget(
    const std::string& key,
    Themes::MenuTable mt,
    Themes::IniOptions& opts,
    bool& redraw,
    Manager::GwPlot* plot,
    float fieldWidth = 0  // set where the caller shows the name: only the field is drawn, this wide
) {
    std::string section = getMenuKey(mt);
    std::string val = opts.myIni[section][key];
    Option opt = optionFromStr(const_cast<std::string&>(key), mt, val);
    const std::string* draft = settingDraft(mt, key);
    // While the text size follows the system's, the size in use rather than the saved one
    const std::string shown = draft ? *draft : key == "font_size" && opts.system_font_size && !plot->remoteCommand
                                                   ? std::to_string(opts.font_size) : val;
    const bool bare = fieldWidth > 0;
    const char* name = bare ? "##value" : key.c_str();
    auto width = [&](float usual) { ImGui::SetNextItemWidth(bare ? fieldWidth : usual); };

    bool changed = false;
    ImGui::PushID(key.c_str());

    if (opt.kind == Bool) {
        bool b = (val == "true" || val == "1" || val == "on" || val == "t");
        if (ImGui::Checkbox(name, &b)) {
            applySettingValue(key, mt, Bool, b ? "true" : "false", opts, plot);
            changed = true;
        }

    } else if (opt.kind == ThemeOption) {
        opts.ensureCustomThemesLoaded();
        const std::string selected = opts.custom_theme_enabled ? opts.custom_theme_name : opts.theme_str;
        width(200.f);
        if (ImGui::BeginCombo(name, selected.c_str())) {
            for (const auto& baseName : Themes::baseThemeNames()) {
                const char* base = baseName.c_str();
                if (ImGui::Selectable(base, !opts.custom_theme_enabled && opts.theme_str == base)) {
                    applySettingValue(key, mt, ThemeOption, base, opts, plot); changed = true;
                }
            }
            if (!opts.custom_themes.empty()) ImGui::Separator();
            for (size_t i = 0; i < opts.custom_themes.size(); ++i) {
                const auto name = opts.custom_themes[i].name;
                ImGui::PushID((int)i);
                if (ImGui::Selectable(name.c_str(), opts.custom_theme_enabled && opts.custom_theme_name == name)) {
                    applySettingValue(key, mt, ThemeOption, "custom:" + name, opts, plot); changed = true;
                }
                ImGui::PopID();
            }
            ImGui::EndCombo();
        }

    } else if (opt.kind == LinkOption) {
        static const char* links[] = {"none", "sv", "all"};
        int cur = 0;
        for (int i = 0; i < 3; ++i)
            if (val == links[i]) cur = i;

        width(130.f);
        if (ImGui::Combo(name, &cur, links, 3)) {
            applySettingValue(key, mt, LinkOption, links[cur], opts, plot);
            changed = true;
        }

    } else if (opt.kind == WheelOption) {
        static const char* modes[] = {"zoom", "scroll"};
        int cur = val == "scroll" ? 1 : 0;
        width(130.f);
        if (ImGui::Combo(name, &cur, modes, 2)) {
            applySettingValue(key, mt, WheelOption, modes[cur], opts, plot);
            changed = true;
        }

    } else if (key == "ui_scale") {
        static const char* scales[] = {"auto", "0.75", "1", "1.25", "1.5", "1.75", "2", "2.5", "3"};
        width(130.f);
        if (ImGui::BeginCombo(name, val.empty() ? "auto" : val.c_str())) {
            for (const char* s : scales) {
                if (ImGui::Selectable(s, val == s) && val != s) {
                    applySettingValue(key, mt, String, s, opts, plot);
                    changed = true;
                }
            }
            ImGui::EndCombo();
        }

    } else if (opt.kind == Int) {
        int v = 0;
        try { v = std::stoi(shown); } catch (...) {}
        width(130.f);
        const bool edited = ImGui::InputInt(name, &v, 1, 10);
        changed = trackSettingEdit(key, mt, Int, edited, std::to_string(std::max(0, v)), opts, plot);

    } else if (opt.kind == Float) {
        float v = 0.f;
        try { v = std::stof(shown); } catch (...) {}
        width(130.f);
        const bool edited = ImGui::InputFloat(name, &v, 0.1f, 1.f, "%.2f");
        changed = trackSettingEdit(key, mt, Float, edited, std::to_string(v), opts, plot);

    } else {
        char buf[512];
        strncpy(buf, shown.c_str(), sizeof(buf) - 1);
        buf[sizeof(buf) - 1] = '\0';

        width(opt.kind == Path ? 350.f : 130.f);
        const bool edited = ImGui::InputText(name, buf, sizeof(buf));
        changed = trackSettingEdit(key, mt, opt.kind, edited, buf, opts, plot);
    }

    const char* tip = Help::settingSummary(key);
    if (tip && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | (bare ? ImGuiHoveredFlags_AllowWhenDisabled : 0)))
        settingTooltip(tip, bare ? key.c_str() : nullptr);

    if (changed) redraw = true;

    ImGui::PopID();
    return changed;
}

// Settings a remote viewer can change; the others belong to the machine GW runs on
static bool settingUnavailable(const Manager::GwPlot* plot, const std::string& key) {
    static const std::set<std::string> remote = {
        "theme", "font_size", "ylim", "indel_length", "log2_cov", "expand_tracks", "scale_bar", "coverage", "link",
        "read_y_gap", "tabix_track_height", "mods", "mods_qual_threshold", "soft_clip", "small_indel", "snp", "mod",
        "edge_highlights"};
    return plot->remoteCommand && !remote.count(key);
}

// ----------------------------------------------------------------------------
// General: the settings under headings, in the order of Help::settings(), names on the left and
// fields lined up beside them. As many columns as fit, each read from top to bottom.
// ----------------------------------------------------------------------------
static void drawGeneralSettings(Themes::IniOptions& opts, bool& redraw, Manager::GwPlot* plot) {
    struct Group { std::string heading; std::vector<const Help::Setting*> rows; };
    auto& ini = opts.myIni["general"];
    std::vector<Group> groups;
    std::set<std::string> listed = {"fmt", "miny"};  // no longer used, left in older files
    int total = 0;
    const int headingRows = 2;  // a heading and the space above it, in rows
    for (const auto& s : Help::settings()) {
        if (!s.group || !ini.has(s.key)) continue;
        if (groups.empty() || groups.back().heading != s.group) { groups.push_back({s.group, {}}); total += headingRows; }
        groups.back().rows.push_back(&s);
        listed.insert(s.key);
        ++total;
    }

    const float avail = ImGui::GetContentRegionAvail().x;
    const float em = ImGui::GetFontSize();
    const int columns = std::clamp((int)(avail / (em * 31.0f)), 1, 3);
    // Wide enough for the fields without stretching over a large window
    const float tableW = std::min(avail, (float)columns * em * 42.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_CellPadding, ImVec2(columns > 1 ? em * 1.2f : 0.0f, 0));
    if (ImGui::BeginTable("##general", columns, ImGuiTableFlags_SizingStretchSame | ImGuiTableFlags_NoPadOuterX, ImVec2(tableW, 0))) {
        ImGui::TableNextRow();
        int column = 0, above = 0;
        ImGui::TableSetColumnIndex(0);
        for (const auto& g : groups) {
            // On to the next column where that divides the rows most evenly
            const int size = headingRows + (int)g.rows.size();
            if (column + 1 < columns && above + size / 2 >= total * (column + 1) / columns) ImGui::TableSetColumnIndex(++column);
            above += size;
            Themes::UI::sectionHeading(g.heading.c_str());
            const float left = ImGui::GetCursorPosX(), room = ImGui::GetContentRegionAvail().x;
            const bool stacked = room < em * 24.0f;  // too narrow for the names and fields side by side
            const float nameW = std::min(em * 15.5f, room * 0.55f);
            for (const auto* s : g.rows) {
                const std::string key = s->key;
                const bool sizeFollows = key == "font_size" && opts.system_font_size && !plot->remoteCommand;
                ImGui::BeginDisabled(settingUnavailable(plot, key) || sizeFollows);
                const std::string value = ini[key];
                const bool tick = value == "true" || value == "false";
                ImGui::PushID(s->key);
                ImGui::AlignTextToFramePadding();
                ImGui::TextUnformatted(s->label);
                // The name of a tick box ticks it too
                if (tick && ImGui::IsItemClicked()) {
                    applySettingValue(key, Themes::MenuTable::GENERAL, Bool, value == "true" ? "false" : "true", opts, plot);
                    redraw = true;
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
                    settingTooltip(s->summary, s->key);
                ImGui::PopID();
                if (!stacked || tick) {
                    ImGui::SameLine();
                    ImGui::SetCursorPosX(left + (stacked ? room - ImGui::GetFrameHeight() : nameW));
                }
                const float field = stacked ? room : room - nameW;
                const bool text = key == "session_file" || key == "track_label_parser_rules";
                renderIniWidget(key, Themes::MenuTable::GENERAL, opts, redraw, plot, std::min(field, em * (text ? 22.0f : 13.0f)));
                ImGui::EndDisabled();
            }
            ImGui::Dummy(ImVec2(0, em * 0.5f));
        }
        ImGui::EndTable();
    }
    ImGui::PopStyleVar();

    // Anything else in the file's [general] section
    bool heading = false;
    for (auto& kv : ini) {
        if (listed.count(kv.first)) continue;
        if (!heading) Themes::UI::sectionHeading("Other");
        heading = true;
        ImGui::BeginDisabled(settingUnavailable(plot, kv.first));
        renderIniWidget(kv.first, Themes::MenuTable::GENERAL, opts, redraw, plot);
        ImGui::EndDisabled();
    }
}

// ----------------------------------------------------------------------------
// Genomes / Tracks name→path table
// ----------------------------------------------------------------------------
static void renderNamePathTable(
    const std::string& section,
    Themes::MenuTable mt,
    Themes::IniOptions& opts,
    bool& redraw,
    Manager::GwPlot* plot = nullptr
) {
    static char add_name[128] = {};
    static char add_path[8192] = {};
    static std::string genomeLoadError;  // modal error message
    static std::string pendingDelete;    // item awaiting confirmation

    constexpr ImGuiTableFlags flags =
        ImGuiTableFlags_Borders |
        ImGuiTableFlags_RowBg |
        ImGuiTableFlags_ScrollY |
        ImGuiTableFlags_SizingStretchProp;

    if (ImGui::BeginTable(("##tbl_" + section).c_str(), 3, flags, ImVec2(0.f, 240.f))) {
        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableSetupColumn("Name", ImGuiTableColumnFlags_WidthFixed, 140.f);
        ImGui::TableSetupColumn("Path", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableSetupColumn("", ImGuiTableColumnFlags_WidthFixed, 58.f);
        ImGui::TableHeadersRow();

        for (auto& pair : opts.myIni[section]) {
            const std::string& name = pair.first;
            ImGui::PushID(name.c_str());
            ImGui::TableNextRow();

            ImGui::TableSetColumnIndex(0);
            // Genome names are clickable buttons; the active one is underlined.
            bool isActiveGenome = (section == "genomes" && name == opts.genome_tag);
            if (isActiveGenome) {
                ImVec4 textColor = ImGui::GetStyleColorVec4(ImGuiCol_Text);
                ImGui::Text("%s  *", name.c_str());
                // Draw an underline beneath the active-genome label.
                {
                    ImVec2 rMin = ImGui::GetItemRectMin();
                    ImVec2 rMax = ImGui::GetItemRectMax();
                    ImGui::GetWindowDrawList()->AddLine(
                        ImVec2(rMin.x, rMax.y),
                        ImVec2(rMin.x + ImGui::CalcTextSize(name.c_str()).x, rMax.y),
                        ImGui::ColorConvertFloat4ToU32(textColor), 1.0f);
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                    ImGui::SetTooltip("Active genome");
            } else if (section == "genomes") {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.4f, 0.4f, 0.4f, 0.2f));
                ImGui::PushStyleColor(ImGuiCol_ButtonActive, ImVec4(0.4f, 0.4f, 0.4f, 0.4f));
                ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // frameless
                if (ImGui::SmallButton(name.c_str())) {
                    if (plot) {
                        std::ostringstream capture;
                        Notices::Held held;  // errors have a window of their own
                        plot->loadGenome(name, capture);
                        std::string output = capture.str();
                        if (output.find("Error:") != std::string::npos) {
                            genomeLoadError = output;
                        } else {
                            held.show(plot->notices);
                        }
                        redraw = true;
                        plot->processed = false;
                    }
                }
                ImGui::PopStyleColor(3);
                ImGui::PopStyleVar();
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                    ImGui::SetTooltip("Load %s", name.c_str());
            } else {
                ImGui::TextUnformatted(name.c_str());
            }

            ImGui::TableSetColumnIndex(1);
            static char buf[8192];  // a genome's tracks are one long list
            const std::string* draft = settingDraft(mt, name);
            strncpy(buf, (draft ? *draft : pair.second).c_str(), sizeof(buf) - 1);
            buf[sizeof(buf) - 1] = '\0';
            ImGui::SetNextItemWidth(-1.f);
            const bool edited = ImGui::InputText("##path", buf, sizeof(buf));
            if (trackSettingEdit(name, mt, Path, edited, buf, opts, plot)) redraw = true;

            ImGui::TableSetColumnIndex(2);
            if (ImGui::SmallButton("Delete")) {
                pendingDelete = name;
            }

            ImGui::PopID();
        }

        ImGui::EndTable();
    }

    // ── Delete confirmation modal ─────────────────────────────────────────────
    // Opened here, not at the button: inside the row's ID it would be another popup
    if (!pendingDelete.empty()) {
        if (!ImGui::IsPopupOpen("Delete entry?")) ImGui::OpenPopup("Delete entry?");
        ImVec2 center = ImGui::GetMainViewport()->GetCenter();
        ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
        if (Themes::UI::beginPopupModal("Delete entry?", nullptr,
                                   ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoNav)) {
            ImGui::Text("Delete '%s' from %s?", pendingDelete.c_str(), section.c_str());
            ImGui::Separator();
            if (ImGui::Button("Delete", ImVec2(120, 0))) {
                opts.myIni[section].remove(pendingDelete);
                if (section == "genomes" && opts.genome_tag == pendingDelete)
                    opts.genome_tag.clear();
                pendingDelete.clear();
                redraw = true;
                ImGui::CloseCurrentPopup();
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel", ImVec2(120, 0)) || closeOnEscape()) {
                pendingDelete.clear();
                ImGui::CloseCurrentPopup();
            }
            ImGui::EndPopup();
        } else {
            // Modal didn't open this frame (e.g. window was closed) – clear pending state
            pendingDelete.clear();
        }
    }

    // ── Error modal for genome load failures ────────────────────────────────
    if (!genomeLoadError.empty()) {
        if (!ImGui::IsPopupOpen("Genome Load Error")) ImGui::OpenPopup("Genome Load Error");
        ImVec2 center = ImGui::GetMainViewport()->GetCenter();
        ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
        if (Themes::UI::beginPopupModal("Genome Load Error", nullptr,
                                   ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoNav)) {
            ImGui::TextUnformatted(genomeLoadError.c_str());
            ImGui::Separator();
            if (ImGui::Button("OK", ImVec2(120, 0)) || closeOnEscape()) {
                genomeLoadError.clear();
                ImGui::CloseCurrentPopup();
            }
            ImGui::EndPopup();
        }
    }

#if !defined(__EMSCRIPTEN__)
    // ── Online genomes button (Genomes tab only) ────────────────────────────
    if (section == "genomes") {
        ImGui::Separator();
        if (ImGui::Button("Online genomes"))
            openOnlineGenomesPopup = true;
    }
#endif

    ImGui::Separator();
    ImGui::TextDisabled("Add");
    ImGui::InputText("Name", add_name, sizeof(add_name));
    ImGui::InputText("Path", add_path, sizeof(add_path));

    if (ImGui::Button("Add") && add_name[0] && add_path[0]) {
        Option opt(add_name, Path, add_path, mt);
        applyPathOption(opt, opts);
        add_name[0] = add_path[0] = '\0';
        redraw = true;
    }
}

// ----------------------------------------------------------------------------
// Settings window
// ----------------------------------------------------------------------------
#if !defined(__EMSCRIPTEN__)
static void drawOnlineGenomesDialog(
    Themes::IniOptions& opts,
    bool& redraw,
    Manager::GwPlot* plot
);
#endif

// Short description shown under the tab bar of each Settings tab
static void settingsTabAbout(const char* heading, const char* text) {
    ImGui::Spacing();
    Themes::UI::sectionHeading(heading);
    ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
    ImGui::TextWrapped("%s", text);
    ImGui::PopStyleColor();
    ImGui::Spacing();
}

// ----------------------------------------------------------------------------
// Remote access: the [remote] section, applied to the environment as it is edited
// ----------------------------------------------------------------------------
static void drawRemoteAccess(Themes::IniOptions& opts, Manager::GwPlot* plot) {
    struct Field { const char* key; const char* label; const char* hint; const char* env; float width; };
    static const Field fields[] = {
        {"ssh_key", "SSH private key", "~/.ssh/id_ed25519 (default: id_ed25519, id_ecdsa or id_rsa)", "GW_SSH_KEY", 420.f},
        {"ssh_known_hosts", "SSH known hosts", "~/.ssh/known_hosts", "GW_SSH_KNOWN_HOSTS", 420.f},
        {"aws_profile", "AWS profile", "default", "AWS_PROFILE", 200.f},
        {"aws_region", "AWS region", "us-east-1", "AWS_DEFAULT_REGION", 200.f},
        {"gcs_project", "GCS requester-pays project", "my-project", "GCS_REQUESTER_PAYS_PROJECT", 200.f},
        {"gcs_token_command", "GCS token command", "gcloud auth print-access-token", "", 420.f},
    };
    static char bufs[6][512];
    static bool loaded = false;
    if (!loaded) {
        // get(), not [], so looking does not add an empty [remote] to .gw.ini
        const auto sec = opts.myIni.get("remote");
        for (int i = 0; i < 6; ++i) {
            const std::string v = sec.has(fields[i].key) ? sec.get(fields[i].key) : "";
            std::snprintf(bufs[i], sizeof(bufs[i]), "%s", v.c_str());
        }
        loaded = true;
    }
    bool changed = false;
    for (int i = 0; i < 6; ++i) {
        const Field& f = fields[i];
        ImGui::PushID(i);
        ImGui::SetNextItemWidth(f.width);
        if (ImGui::InputTextWithHint(f.label, f.hint, bufs[i], sizeof(bufs[i]))) {
            opts.myIni["remote"][f.key] = bufs[i];
            changed = true;
        }
        if (f.env[0] && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
            const char* now = std::getenv(f.env);
            ImGui::SetTooltip("Sets %s%s%s", f.env, now ? ", now " : "", now ? now : "");
        }
        ImGui::PopID();
    }
    if (changed) opts.applyRemoteSettings(true);

    ImGui::Spacing();
    ImGui::SeparatorText("Signed in now");
    auto status = [](const char* what, bool ok, const char* how) {
        ImGui::TextUnformatted(what);
        ImGui::SameLine(220.f);
        if (ok) ImGui::TextUnformatted(how);
        else ImGui::TextDisabled("%s", how);
    };
    const char* gcs = std::getenv("GCS_OAUTH_TOKEN");
    status("Google Cloud Storage", gcs && *gcs, gcs && *gcs ? "token set" : "no token: public buckets only");
    ImGui::SameLine();
    ImGui::BeginDisabled(bufs[5][0] == '\0');
    const bool getToken = ImGui::SmallButton("Get token");
    ImGui::EndDisabled();
    if (getToken) {
        std::string err;
        if (!Utils::ensureGcsToken(err) && plot) plot->appendCommandOutput("Error: " + err + "\n");
    }
    const bool awsEnv = std::getenv("AWS_ACCESS_KEY_ID") != nullptr;
    const char* home = std::getenv("HOME");
    const bool awsFile = home && std::filesystem::exists(std::string(home) + "/.aws/credentials");
    status("Amazon S3", awsEnv || awsFile,
           awsEnv ? "keys from the environment" : awsFile ? "keys from ~/.aws/credentials" : "no keys: public buckets only");
    const char* agent = std::getenv("SSH_AUTH_SOCK");
    status("SSH (sftp, scp)", true, agent && *agent ? "ssh-agent, then the key file" : "the key file");
    ImGui::TextDisabled("Alignment and variant files read over sftp use ssh-agent or ~/.ssh/id_rsa.");
}

void drawImGuiSettings(
    Manager::GwPlot* plot,
    bool* p_open,
    bool& redraw,
    bool* /*drawLine*/
) {
    Themes::IniOptions& opts = plot->opts;
    if (!p_open || !*p_open) {
        if (!settingDrafts.empty()) {
            commitSettingDrafts(opts, plot, true);
            opts.settings_save_pending = true;
        }
        clearThemePreview();
        if (opts.settings_save_pending) opts.saveSettings();
        return;
    }
    // Include edits from every tab and its modal dialogs, including deletions.
    auto snapshot = [&]() {
        std::ostringstream out;
        for (const auto& section : opts.myIni) {
            out << std::quoted(section.first);
            for (const auto& kv : section.second)
                out << std::quoted(kv.first) << std::quoted(kv.second);
        }
        return out.str();
    };
    const auto before = snapshot();
    const unsigned revisionBefore = opts.theme_revision;
    ImGuiIO& io = ImGui::GetIO();
    ImGui::SetNextWindowPos(ImVec2(0, 0), ImGuiCond_Always);
    ImGui::SetNextWindowSize(io.DisplaySize, ImGuiCond_Always);

    bool visible = Themes::UI::begin("Settings", p_open, ImGuiWindowFlags_NoCollapse |
            ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize |
            ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoScrollbar |
            ImGuiWindowFlags_NoScrollWithMouse);
    if (closeOnEscape(p_open)) redraw = true;
    if (!visible) {
        ImGui::End();
        return;
    }

    ImGui::TextDisabled("Config file: %s", opts.ini_path.c_str());
    ImGui::SameLine();
    if (ImGui::SmallButton("Copy"))
        ImGui::SetClipboardText(opts.ini_path.c_str());
    // GW's version, at the right of the header row
    {
        const std::string version = std::string("GW v") + GW_VERSION;
        const float w = ImGui::CalcTextSize(version.c_str()).x;
        ImGui::SameLine(std::max(ImGui::GetCursorPosX() + ImGui::GetStyle().ItemSpacing.x,
                                 ImGui::GetWindowContentRegionMax().x - w));
        ImGui::TextDisabled("%s", version.c_str());
    }

    ImGui::Separator();

    // Reserve the footer before sizing the scrolling content. A fill-height
    // child followed by footer widgets makes the parent overflow and can cause
    // scrollbar/layout feedback when the viewport is narrow.
    const float footerHeight = ImGui::GetFrameHeightWithSpacing() +
                               ImGui::GetStyle().ItemSpacing.y + 1.0f;
    ImGui::BeginChild("##settings_content",
        ImVec2(0, std::max(1.0f, ImGui::GetContentRegionAvail().y - footerHeight)));
    if (ImGui::BeginTabBar("##settings_tabs")) {
        struct Tab {
            const char* label;
            const char* section;
            Themes::MenuTable mt;
            bool namePath;
            const char* about;  // shown under the tab bar
        };

        static const Tab tabs[] = {
            {"General", "general", Themes::MenuTable::GENERAL, false,
             "How GW looks and what it shows. Point at a setting for what it does and its name in the config file."},
            {"Genomes", "genomes", Themes::MenuTable::GENOMES, true,
             "Reference genomes, each saved under a short tag such as hg19. A genome is opened by its tag, "
             "from here, the genome chooser or the command line."},
            {"Interaction", "interaction", Themes::MenuTable::INTERACTION, false,
             "Keys for common actions, and how VCF, BED and annotation files are opened and labelled."},
            {"Labelling", "labelling", Themes::MenuTable::LABELLING, false,
             "Defaults for reviewing variant files: the tile grid, the field read as the label, and the label choices."},
            {"Navigation", "navigation", Themes::MenuTable::NAVIGATION, false,
             "Keys for scrolling and zooming the view, and what the mouse wheel does."},
            {"Tracks", "tracks", Themes::MenuTable::TRACKS, true,
             "Tracks opened automatically with a genome. The name is a genome tag from the Genomes tab, "
             "so opening hg19 also opens the tracks listed for hg19. Separate several files with commas."},
            {"View Thresholds", "view_thresholds", Themes::MenuTable::VIEW_THRESHOLDS, false,
             "Region sizes, in base pairs, below which each kind of detail is drawn, and memory limits."},
            {"Shift Keymap", "shift_keymap", Themes::MenuTable::SHIFT_KEYMAP, false,
             "The character each Shift + key combination types. Change these if your keyboard layout differs."}
        };

        for (const auto& tab : tabs) {
            if (!Themes::UI::tabItem(tab.label)) continue;
            settingsTabAbout(tab.label, tab.about);

            const bool remoteUnavailable = plot->remoteCommand &&
                tab.mt != Themes::MenuTable::GENERAL && tab.mt != Themes::MenuTable::VIEW_THRESHOLDS;
            ImGui::BeginDisabled(remoteUnavailable);
            if (tab.namePath) {
                renderNamePathTable(tab.section, tab.mt, opts, redraw, plot);
            } else if (tab.mt == Themes::MenuTable::GENERAL) {
                drawGeneralSettings(opts, redraw, plot);
            } else {
                for (auto& kv : opts.myIni[tab.section]) {
                    if (kv.first == "fmt" || kv.first == "miny") continue;
                    ImGui::BeginDisabled(settingUnavailable(plot, kv.first));
                    renderIniWidget(kv.first, tab.mt, opts, redraw, plot);
                    ImGui::EndDisabled();
                }
            }

            ImGui::EndDisabled();
            ImGui::EndTabItem();
        }

        if (Themes::UI::tabItem("Remote access")) {
            settingsTabAbout("Remote access",
                "How GW signs in to files given as sftp://, scp://, s3:// or gs:// paths. Nothing secret is kept "
                "here: keys stay in their files or ssh-agent, AWS keys in ~/.aws/credentials or the environment. "
                "Variables already set in your shell take precedence when GW starts.");
            ImGui::BeginDisabled(static_cast<bool>(plot->remoteCommand));
            drawRemoteAccess(opts, plot);
            ImGui::EndDisabled();
            ImGui::EndTabItem();
        }
        if (Themes::UI::tabItem("Custom theme")) {
            settingsTabAbout("Custom theme", "Build your own colour theme. The preview updates as you edit.");
            ImGui::BeginDisabled(static_cast<bool>(plot->remoteCommand));
            drawCustomTheme(opts, redraw);
            ImGui::EndDisabled();
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
    ImGui::EndChild();
    commitSettingDrafts(opts, plot, false);  // fields hidden by a tab switch

#if !defined(__EMSCRIPTEN__)
    // Online genomes modal is triggered from renderNamePathTable but rendered here
    // so it isn't clipped by the tab content window.
    if (openOnlineGenomesPopup) {
        ImGui::OpenPopup("Online Genomes");
        openOnlineGenomesPopup = false;
    }
    drawOnlineGenomesDialog(opts, redraw, plot);
#endif

    ImGui::Separator();
    if (before != snapshot() || revisionBefore != opts.theme_revision)
        opts.settings_save_pending = true;
    // Avoid disk writes on every frame while dragging a picker or typing.
    if (opts.settings_save_pending && !ImGui::IsAnyItemActive()) opts.saveSettings();
    if (!opts.settings_save_error.empty()) {
        if (ImGui::SmallButton("Retry saving")) opts.settings_save_pending = true;
        ImGui::SameLine();
        ImGui::TextUnformatted("Save failed");
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", opts.settings_save_error.c_str());
    } else {
        ImGui::TextDisabled(opts.settings_save_pending ? "Saving after editing..." : "Changes save automatically");
    }

    ImGui::End();
}

#if !defined(__EMSCRIPTEN__)
// ----------------------------------------------------------------------------
// Online genomes dialog
// ----------------------------------------------------------------------------
static void drawOnlineGenomesDialog(
    Themes::IniOptions& opts,
    bool& redraw,
    Manager::GwPlot* plot
) {
    static std::vector<OnlineGenome> onlineGenomes;
    static bool fetchInProgress = false;
    static std::string fetchError;
    static char filterBuf[128] = {};

    ImVec2 center = ImGui::GetMainViewport()->GetCenter();
    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSize(ImVec2(520, 420), ImGuiCond_Appearing);

    bool popupOpen = true;
    if (!Themes::UI::beginPopupModal("Online Genomes", &popupOpen,
                                ImGuiWindowFlags_NoCollapse))
        return;

    if (closeOnEscape()) {
        ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
        return;
    }

    // ── Fetch on first open ─────────────────────────────────────────────────
    if (onlineGenomes.empty() && !fetchInProgress && fetchError.empty()) {
        fetchInProgress = true;
        try {
            std::string json = Utils::fetchOnlineFileContent(
                "https://s3.amazonaws.com/igv.org.genomes/genomes.json");
            onlineGenomes = parseIgvGenomes(json);
            fetchInProgress = false;
        } catch (const std::exception& e) {
            fetchError = e.what();
            fetchInProgress = false;
        }
    }

    if (fetchInProgress) {
        ImGui::Text("Loading genome list…");
        ImGui::EndPopup();
        return;
    }

    if (!fetchError.empty()) {
        ImGui::TextColored(ImVec4(1, 0, 0, 1), "Error: %s", fetchError.c_str());
        if (ImGui::Button("Retry")) {
            fetchError.clear();
            onlineGenomes.clear();
        }
        ImGui::SameLine();
        if (ImGui::Button("Close"))
            ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
        return;
    }

    // ── Filter ──────────────────────────────────────────────────────────────
    ImGui::InputTextWithHint("##filter", "Filter genomes…", filterBuf,
                             sizeof(filterBuf));

    // ── Table ───────────────────────────────────────────────────────────────
    constexpr ImGuiTableFlags tflags =
        ImGuiTableFlags_Borders |
        ImGuiTableFlags_RowBg |
        ImGuiTableFlags_ScrollY |
        ImGuiTableFlags_SizingStretchProp;

    std::string selectedId;   // genome to add this frame
    bool closePopup = false;

    if (ImGui::BeginTable("##online_genomes_tbl", 3, tflags,
                          ImVec2(0, -ImGui::GetFrameHeightWithSpacing()))) {
        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableSetupColumn("ID",   ImGuiTableColumnFlags_WidthFixed, 90.f);
        ImGui::TableSetupColumn("Name", ImGuiTableColumnFlags_WidthStretch);
        ImGui::TableSetupColumn("",     ImGuiTableColumnFlags_WidthFixed, 60.f);
        ImGui::TableHeadersRow();

        std::string filterLower = filterBuf;
        std::transform(filterLower.begin(), filterLower.end(),
                       filterLower.begin(), ::tolower);

        for (const auto& g : onlineGenomes) {
            // apply filter
            if (!filterLower.empty()) {
                std::string idLower = g.id;
                std::string nameLower = g.name;
                std::transform(idLower.begin(), idLower.end(), idLower.begin(), ::tolower);
                std::transform(nameLower.begin(), nameLower.end(), nameLower.begin(), ::tolower);
                if (idLower.find(filterLower) == std::string::npos &&
                    nameLower.find(filterLower) == std::string::npos)
                    continue;
            }

            ImGui::TableNextRow();

            ImGui::TableSetColumnIndex(0);
            ImGui::TextUnformatted(g.id.c_str());

            ImGui::TableSetColumnIndex(1);
            ImGui::TextUnformatted(g.name.c_str());
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("%s", g.fastaURL.c_str());

            ImGui::TableSetColumnIndex(2);
            // If already in ini, show "Update" instead of "Add & load"
            bool alreadyExists = opts.myIni["genomes"].has(g.id);
            const char* btnLabel = alreadyExists ? "Update" : "Add & load";
            ImGui::PushID(g.id.c_str());
            if (ImGui::SmallButton(btnLabel)) {
                selectedId = g.id;
                // add / update in ini
                opts.myIni["genomes"][g.id] = g.fastaURL;
                opts.genome_tag = g.id;
                redraw = true;
                if (plot) {
                    std::ostringstream capture;
                    plot->loadGenome(g.id, capture);
                    std::string output = capture.str();
                    if (output.find("Error:") != std::string::npos) {
                        // Show error inline – the modal is about to close,
                        // so we rely on the Genome Load Error modal in
                        // renderNamePathTable to catch it.  To trigger it
                        // we would need a shared static, but for simplicity
                        // just print to the terminal output stream.
                        if (plot->terminalOutput)
                            std::cout << output << "\n";
                        else
                            plot->outStr << output << "\n";
                    } else {
                        plot->processed = false;
                    }
                }
                closePopup = true;
            }
            ImGui::PopID();
        }
        ImGui::EndTable();
    }

    if (closePopup || !popupOpen)
        ImGui::CloseCurrentPopup();

    ImGui::EndPopup();
}
#endif

} // namespace Menu
