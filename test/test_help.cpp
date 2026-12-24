// Checks that the help in src/help.cpp keeps up with what GW can do. Run with 'make test-help'
#include <cstdio>
#include <cstring>
#include <set>
#include <sstream>
#include <string>

#include "help.h"
#include "plot_commands.h"
#include "menu.h"
#include "parser.h"

static int failures = 0;
#define CHECK(ok, ...) do { if (!(ok)) { ++failures; std::printf("FAILED: " __VA_ARGS__); std::printf("\n"); } } while (0)

static bool ascii(const std::string& s) {
    for (unsigned char c : s) if (c > 126 || (c < 32 && c != '\n')) return false;
    return true;
}

int main() {
    // Every command has help, and every name in the help is a command
    std::set<std::string> known;
    for (const auto& name : Commands::commandNames()) {
        known.insert(name);
        if (name == ":" || name == "/") continue;
        CHECK(Help::findCommand(name), "no help for the command '%s'", name.c_str());
    }
    std::set<std::string> seen;
    for (const auto& c : Help::commands()) {
        std::istringstream names(std::string(c.name) + " " + c.aliases);
        if (std::strcmp(c.name, "[locus]") != 0 && std::strcmp(c.name, "mate add") != 0) {
            for (std::string n; names >> n;) {
                CHECK(known.count(n), "the help has '%s', which is not a command", n.c_str());
                CHECK(seen.insert(n).second, "'%s' is in the help twice", n.c_str());
            }
        }
        CHECK(c.summary[0] && c.summary[std::strlen(c.summary) - 1] != '.', "summary of '%s'", c.name);
        CHECK(ascii(std::string(c.summary) + c.args + c.manual), "'%s' has characters some terminals can not show", c.name);
        std::string heading;
        for (const auto& l : Help::parseManual(c.manual)) {
            if (l.kind == Help::ManualLine::Heading) heading = l.text;
            CHECK(l.kind == Help::ManualLine::Gap || !l.text.empty(), "empty line kind %d in '%s'", (int)l.kind, c.name);
            CHECK(l.kind != Help::ManualLine::Term || !l.meaning.empty(), "'%s': '%s' has no meaning", c.name, l.text.c_str());
            if (l.fills && std::strcmp(c.name, "filter") == 0) {  // a flag alone is a filter, a property needs a value
                std::string expression = l.text;
                if (l.text == "flag" || l.text == "~flag") expression += " & 1";
                else if (heading == "Numeric properties") expression += " > 1";
                else if (heading == "Text properties") expression += " == a";
                std::ostringstream out;
                Parse::Parser parser(out);
                CHECK(parser.set_filter(expression, 1, 1) > 0, "'filter %s' does not work: %s", expression.c_str(), out.str().c_str());
            }
            if (l.fills && std::strcmp(c.name, "colour") == 0) CHECK(Commands::colourFromName(l.text) >= 0, "no colour '%s'", l.text.c_str());
            // Examples are commands, or places to go
            if (l.kind != Help::ManualLine::Example || std::strcmp(c.name, "[locus]") == 0) continue;
            const Help::Command* used = Help::findCommand(l.text);
            CHECK(used && std::strcmp(used->name, "[locus]") != 0, "'%s': the example '%s' is not a command", c.name, l.text.c_str());
        }
    }
    CHECK(Help::startOf(*Help::findCommand("filter")) == "filter " && Help::startOf(*Help::findCommand("sort"), "hap") == "sort hap " &&
          Help::startOf(*Help::findCommand("edges")) == "edges", "what the buttons put in the command box");
    for (const char* name : Help::listedCommands()) CHECK(Help::findCommand(name), "listed '%s'", name);
    CHECK(std::string(Help::findCommand("mate add")->name) == "mate add", "'mate add'");
    CHECK(std::string(Help::findCommand("filter mapq > 1")->name) == "filter", "a whole command line");
    CHECK(!Help::findCommand("nonsense") && !Help::findCommand(""), "unknown names");

    // Every setting is described: those of the ini file GW comes with, and any added when it is read
    Themes::IniOptions opts;
    mINI::INIFile file(".gw.ini");
    CHECK(file.read(opts.myIni), "run this from the top of the repository");
    opts.getOptionsFromIni();
    for (const char* section : {"general", "view_thresholds", "navigation", "interaction", "labelling"}) {
        for (const auto& entry : opts.myIni[section]) {
            CHECK(Help::settingSummary(entry.first), "no help for the setting '%s' in %s", entry.first.c_str(), section);
        }
    }

    // Every setting in the help can be changed with 'set', and takes the value it has now
    std::vector<std::string> bams, tracks;
    std::vector<Utils::Region> regions;
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    for (const auto& s : Help::settings()) {
        const std::string value = Menu::settingValue(plot.opts, s.key);
        CHECK(!value.empty(), "the setting '%s' has no value", s.key);
        const std::string problem = Menu::changeSetting(&plot, s.key, value);
        CHECK(problem.empty(), "'set %s %s': %s", s.key, value.c_str(), problem.c_str());
        CHECK(Menu::settingValue(plot.opts, s.key) == value, "'%s' became '%s'", s.key, Menu::settingValue(plot.opts, s.key).c_str());
    }
    auto change = [&](const char* key, const char* value) { return Menu::changeSetting(&plot, key, value).empty(); };
    CHECK(change("ylim", "77") && plot.opts.ylim == 77 && change("sv_arcs", "off") && !plot.opts.sv_arcs, "settings applied");
    CHECK(change("splice_cluster_eps", "9") && plot.opts.splice_cluster_eps == 9 && change("zoom_in", "z"), "settings applied");
    const char* wrong[][2] = {{"ylim", "0"}, {"ylim", "many"}, {"ylim", "10 20"}, {"font_size", "100"}, {"coverage", "maybe"}, {"scroll_speed", "nan"},
                              {"tabix_track_height", "3"}, {"zoom_in", "nokey"}, {"theme", "nosuch"}, {"link", "x"}, {"mouse_wheel", "x"},
                              {"number", "3xthree"}, {"dimensions", "0x0"}, {"nonsense", "1"}};
    for (const auto& w : wrong) CHECK(!change(w[0], w[1]), "'set %s %s' was accepted", w[0], w[1]);
    CHECK(plot.opts.ylim == 77, "a wrong value changed the setting");
    std::ostringstream refused;
    std::string command = "set ylim 5";
    Commands::run_command_map(&plot, command, refused);  // there is no window
    CHECK(plot.opts.ylim == 77 && plot.commandsApplied.empty() && refused.str().find("GW window") != std::string::npos, "'set' in a script");

    // The terminal output has everything
    for (const auto& s : Help::symbols()) CHECK(s.text[0] && ascii(s.text), "symbol '%s'", s.text);
    std::ostringstream all;
    Help::printOverview(opts, all);
    for (const auto& c : Help::commands()) CHECK(all.str().find(c.name) != std::string::npos, "'%s' is not in 'help'", c.name);
    CHECK(all.str().find("{}") == std::string::npos && all.str().find("? ,") == std::string::npos, "a hot key without a name");
    std::ostringstream unknown;
    Help::printManual("nonsense", unknown);
    CHECK(unknown.str().find("no manual for command nonsense") != std::string::npos, "unknown topic");

    std::printf("%s\n", failures ? "help: some checks failed" : "help: every command and setting is described");
    return failures ? 1 : 0;
}
