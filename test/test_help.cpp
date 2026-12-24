// Checks that the help in src/help.cpp keeps up with what GW can do. Run with 'make test-help'
#include <cstdio>
#include <cstring>
#include <set>
#include <sstream>
#include <string>

#include "help.h"
#include "plot_commands.h"
#include "menu.h"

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
        for (const auto& l : Help::parseManual(c.manual)) {
            CHECK(l.kind == Help::ManualLine::Gap || !l.text.empty(), "empty line kind %d in '%s'", (int)l.kind, c.name);
            CHECK(l.kind != Help::ManualLine::Term || !l.meaning.empty(), "'%s': '%s' has no meaning", c.name, l.text.c_str());
            // Examples are commands, or places to go
            if (l.kind != Help::ManualLine::Example || std::strcmp(c.name, "[locus]") == 0) continue;
            const Help::Command* used = Help::findCommand(l.text);
            CHECK(used && std::strcmp(used->name, "[locus]") != 0, "'%s': the example '%s' is not a command", c.name, l.text.c_str());
        }
    }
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
