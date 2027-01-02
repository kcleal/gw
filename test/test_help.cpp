// Checks that the help in src/help.cpp keeps up with what GW can do. Run with 'make test-help'
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <string>

#include "help.h"
#include "plot_commands.h"
#include "menu.h"
#include "parser.h"

namespace DefaultIni { std::string defaultIniString(); }  // in themes.cpp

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
          Help::startOf(*Help::findCommand("back")) == "back" && Help::startOf(*Help::findCommand("edges")) == "edges ", "what the buttons put in the command box");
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

    // A new user's settings file leaves some settings out. The first start adds them, and the second must come out the same
    Themes::IniOptions first, second;
    const std::string newIni = (std::filesystem::temp_directory_path() / "gw-help-test.ini").string();
    std::ofstream(newIni) << DefaultIni::defaultIniString();
    CHECK(mINI::INIFile(newIni).read(first.myIni), "could not read the default settings");
    std::filesystem::remove(newIni);
    first.getOptionsFromIni();
    second.myIni = first.myIni;
    second.getOptionsFromIni();
#define SAME(option) CHECK(first.option == second.option, "the option " #option " changes after the first start")
    SAME(data_labels); SAME(dock_windows); SAME(hide_icons); SAME(centre_line); SAME(scale_bar); SAME(expand_tracks); SAME(sv_arcs);
    SAME(vcf_as_tracks); SAME(bed_as_tracks); SAME(log2_cov); SAME(tlen_yscale); SAME(parse_mods); SAME(mods_qual_threshold);
    SAME(mods_unmodified); SAME(read_y_gap); SAME(max_coverage); SAME(ylim); SAME(link); SAME(pad); SAME(split_view_size);
    SAME(font_size); SAME(ui_scale); SAME(theme_str); SAME(translation_code); SAME(indel_length); SAME(tab_track_height);
#undef SAME
    CHECK(first.data_labels, "file and track names are shown to start with");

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

    // 'marker' alone marks the middle of the active region, and is remembered with that position
    std::ostringstream said;
    auto run = [&](std::string text) { said.str(""); Commands::run_command_map(&plot, text, said); };
    run("marker");
    CHECK(plot.markers.empty() && plot.commandsApplied.empty() && !said.str().empty(), "'marker' with no region open");
    for (std::string place : {"chr1:1000-2000", "chr2:5000-5101"}) plot.regions.push_back(Utils::parseRegion(place));
    plot.regionSelection = 1;
    run("marker");
    plot.regionSelection = 0;
    run("marker ");
    run("marker chr3:70");
    CHECK(said.str().empty() && plot.markers.size() == 3 && plot.markers[0].chrom == "chr2" && plot.markers[0].start == 5050 && plot.markers[0].end == 5051 &&
          plot.markers[1].chrom == "chr1" && plot.markers[1].start == 1500 && plot.markers[2].start == 70, "'marker' alone");
    CHECK(plot.commandsApplied == (std::vector<std::string>{"marker chr2:5050", "marker chr1:1500", "marker chr3:70"}), "'marker' as remembered");
    plot.regions.clear();
    plot.markers.clear();
    plot.commandsApplied.clear();

    // What the command box says a command is set to now
    auto now = [&](const char* text) { return Menu::currentValue(&plot, text); };
    for (const char* name : {"alignments", "centre-line", "colour-by", "cov", "dock", "edges", "expand-tracks", "font-size", "grid", "indel-length",
                             "indels", "labels", "line", "link", "log2-cov", "max-view", "min-junction-reads", "mismatches", "mods", "soft-clips",
                             "strand", "sync-regions", "tab-track-height", "theme", "tlen-y", "translate", "translate_code", "ylim", "colour fcNormal"})
        CHECK(now(name).rfind("currently ", 0) == 0, "no current value for '%s': '%s'", name, now(name).c_str());
    for (const auto& s : Help::settings()) CHECK(now((std::string("set ") + s.key).c_str()).rfind("saved as ", 0) == 0, "'set %s'", s.key);
    for (const char* name : {"", "mod", "goto", "set", "set nonsense", "colour", "chr1:1-100"}) CHECK(now(name).empty(), "'%s' has a value", name);
    plot.opts.parse_mods = true;
    CHECK(now("mods") == "currently on" && now("mods off") == "currently on" && now("ylim") == "currently 77", "current values");
    plot.opts.parse_mods = false;
    CHECK(now("mods") == "currently off" && now("set YLIM 5") == "saved as 77" && now("set sv-arcs") == "saved as false", "current values");
    for (const char* text : {"ylim", "ylim ", "font-size", "color-by", "set ylim", "set mouse-wheel ", "translate code"}) CHECK(Menu::needsValue(text), "'%s' runs", text);
    for (const char* text : {"filter", "goto ", "save", "remove", "move-bam", "move-track", "colour", "color fcNormal"}) CHECK(Menu::needsValue(text), "'%s' runs", text);
    for (const char* text : {"ylim 5", "mods", "set", "set ylim 5", "set nonsense", "theme", "link", "translate", "colour-by HP", "", "filter mapq > 1", "remove-filter", "load", "add", "colour fcNormal red"}) CHECK(!Menu::needsValue(text), "'%s' waits", text);

    // Filters are kept with single spaces, however they were typed
    std::ostringstream parserErrors;
    const Parse::Parser parser(parserErrors);
    const char* spaced[][2] = {{"mapq>10", "mapq > 10"}, {"mapq>=10&&flag&4", "mapq >= 10 && flag & 4"}, {"mapq >10", "mapq > 10"}, {"mapq> 10", "mapq > 10"},
                               {" mapq  >  10 ", "mapq > 10"}, {"~flag&1024", "~flag & 1024"}, {"paired||mapq==0", "paired || mapq == 0"}, {"qname==a>b=c", "qname == a>b=c"},
                               {"qname contains x>y", "qname contains x>y"}, {"RG eq a=b and mapq!=0", "RG eq a=b and mapq != 0"}, {"nonsense>4", "nonsense>4"}, {"paired", "paired"},
                               {"abs-tlen>500&&mapq>1&&mapq<9", "abs-tlen > 500 && mapq > 1 && mapq < 9"}, {"mapq > 10 [:, 0]", "mapq > 10 [:, 0]"}};
    for (const auto& f : spaced) CHECK(parser.spaced(f[0]) == f[1], "filter '%s' became '%s'", f[0], parser.spaced(f[0]).c_str());

    // Commands with less typed than they could have, on real files
    {
        std::vector<std::string> reads{"test/test.bam"}, files{"test/test.bed", "test/test.gff3.gz"};
        std::vector<Utils::Region> views{Utils::Region("chr1", 10000, 11000), Utils::Region("chr1", 20000, 21000)};
        Themes::IniOptions defaults;
        defaults.threads = 1;
        Manager::GwPlot gw("test/test.fa", reads, defaults, views, files);
        gw.terminalOutput = false;
        std::string output;
        auto does = [&](std::string text) {  // runs it, and gives it as it is remembered
            std::ostringstream o;
            gw.commandsApplied.clear();
            Commands::run_command_map(&gw, text, o);
            output = o.str();
            return gw.commandsApplied.empty() ? std::string() : gw.commandsApplied.back();
        };
        auto fails = [&](const char* text) { return does(text).empty() && !output.empty(); };
        auto view = [&](size_t i) { const auto& r = gw.regions.at(i); return r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end); };

        for (const char* name : {"mismatches", "indels", "soft-clips", "edges", "alignments", "labels", "line", "log2-cov", "expand-tracks", "tlen-y", "cov", "mm", "sc"}) {
            const std::string c = name;
            auto state = [&]() { return Menu::currentValue(&gw, c); };
            does(c + " on");
            const std::string on = state();
            does(c + " ON");
            CHECK(on.rfind("currently ", 0) == 0 && on != "currently off" && state() == on, "'%s on' twice: %s, %s", name, on.c_str(), state().c_str());
            does(c + " off");
            does(c + " off");
            CHECK(state() == "currently off", "'%s off' twice: %s", name, state().c_str());
            does(c);
            CHECK(state() != "currently off", "'%s' does not switch", name);
            CHECK(fails((c + " maybe").c_str()), "'%s maybe' was accepted", name);
        }
        does("tlen-y off");

        does("goto 10700");
        CHECK(view(0) == "chr1:10200-11200", "goto a position: %s", view(0).c_str());
        does("10k-11kb");
        CHECK(view(0) == "chr1:10000-11000", "a range alone: %s", view(0).c_str());
        does("chr1:0.02mb-20,500");
        CHECK(view(0) == "chr1:20000-20500", "units: %s", view(0).c_str());
        does("10000 11000");
        CHECK(view(0) == "chr1:10000-11000", "a range with a space: %s", view(0).c_str());
        for (const char* text : {"goto nochr:5", "goto", "1.5", "11000-10000", "marker nochr:5", "marker x y z", "add nochr:1-5", "remove-marker", "remove-roi", "remove-filter", "ylim -5", "ylim 5x", "ylim 0", "indel-length -1", "min-junction-reads x", "cov -1", "link foo", "sort nogroup", "remove", "remove 9", "remove test", "remove bam4",
                                 "hide test", "hide nothing", "move-track 0", "move-track 0 5", "move-bam 0 1", "colour fcNormal", "colour nope red", "colour fcNormal 256 0 0", "colour fcNormal #ff00",
                                 "colour fcNormal reddish", "load", "sotr strand", "frobnicate"})
            CHECK(fails(text), "'%s' was accepted", text);
        CHECK(view(0) == "chr1:10000-11000" && gw.regions.size() == 2 && gw.tracks.size() == 2 && gw.bams.size() == 1, "a wrong command changed something");
        CHECK(!fails("sort strand") && fails("sotr strand") && output.find("'sort'") != std::string::npos, "closest command: %s", output.c_str());
        does("MODS on");
        CHECK(gw.opts.parse_mods, "commands in capitals");

        CHECK(does("marker 10,300") == "marker chr1:10300" && does("marker 10.5k-10.6k") == "marker chr1:10500-10600" && does("marker 0.9mb") == "marker chr1:900000", "marker positions");
        CHECK(gw.markers.size() == 3 && does("remove-marker") == "remove-marker chr1:10500" && gw.markers.size() == 2, "the nearest marker");
        CHECK(does("remove-marker 10300") == "remove-marker chr1:10300" && fails("remove-marker") && gw.markers.size() == 1, "the marker out of view stays");
        does("roi 10100-10200");
        does("roi 10450-10460 name");
        CHECK(does("remove-roi") == "remove-roi chr1:10450-10460" && does("remove-roi 10100-10200") == "remove-roi chr1:10100-10200" && fails("remove-roi"), "regions of interest");
        while (gw.tracks.size() > 2) gw.removeTrack((int)gw.tracks.size() - 1);

        CHECK(does("sort pos") == "sort 10501" && gw.regions[0].sortPos == 10501 && does("sort strand pos") == "sort strand 10501", "sort at the centre line");
        CHECK(does("add") == "add chr1:10000-11000" && view(2) == "chr1:10000-11000" && does("add chr1 30k 31k") == "add chr1:30000-31000" && view(3) == "chr1:30000-31000", "add");
        does("remove 3");
        does("remove 2");
        CHECK(gw.regions.size() == 2, "remove a region");

        CHECK(does("filter mapq>10") == "filter mapq>10" && does("filter flag & 2") != "" && Menu::currentValue(&gw, "filter") == "currently mapq > 10; flag & 2", "filters: %s", Menu::currentValue(&gw, "filter").c_str());
        CHECK(does("remove-filter") == "remove-filter flag & 2" && gw.filters.size() == 1 && does("remove-filter mapq>10") != "" && gw.filters.empty(), "remove filters");

        auto label = [&](int i) { return gw.tracks[i].name; };
        does("name TEST.BED My genes");
        CHECK(label(0) == "My genes", "name by name: %s", label(0).c_str());
        does("hide my genes");
        CHECK(gw.tracks[0].hidden, "hide a name with a space");
        does("unhide genes");
        CHECK(!gw.tracks[0].hidden, "unhide by part of a name");
        does("move-track genes 1");
        CHECK(label(1) == "My genes", "move by name");
        CHECK(fails("remove genes") && does("remove My genes") != "" && gw.tracks.size() == 1, "remove by whole name");

        const int paint = Commands::colourFromName("fcNormal");
        auto colour = [&](const char* text) {
            does(std::string("colour fcNormal ") + text);
            int a, r, g, b;
            gw.opts.theme.getPaintARGB(paint, a, r, g, b);
            char s[40];
            std::snprintf(s, sizeof(s), "%d %d %d %d", a, r, g, b);
            return std::string(s);
        };
        CHECK(colour("200 1 2 3") == "200 1 2 3" && colour("Red") == "200 255 0 0" && colour("#0a0B0c") == "200 10 11 12" && colour("#01020304") == "4 1 2 3" && colour("7 8 9") == "4 7 8 9", "colours");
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
