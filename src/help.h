//
// All of GW's help, in one place. The terminal ('help', 'man COMMAND'), the Help window, the
// command box and the Settings tooltips all read from here, so nothing is described twice.
//
// To document a new command, add it to commands() in help.cpp. 'make test-help' fails while a
// command that GW runs is missing here.
//
#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "export_definitions.h"
#include "themes.h"

namespace Help {

    constexpr const char* guideUrl = "https://kcleal.github.io/gw/guide/";

    enum class Category { Navigate, Reads, Display, Layout, Tracks, Variants, Files, General };
    const char* categoryName(Category c);
    const std::vector<Category>& categories();  // in the order shown

    enum CommandFlags : unsigned {
        NoFlags = 0,
        RunsNow = 1,     // picking it from a list runs it; others wait for their arguments
        Unlisted = 2,    // not offered by the command box
        BasicMenu = 4,   // also in the short list drawn when the ImGui interface is off
    };

    // The manual is plain text in a small format that each reader lays out for itself:
    //   prose         consecutive lines are one paragraph, blank lines separate paragraphs
    //   # Heading
    //   - term | meaning
    //   + term | meaning     a term that can follow the command, so the Help window can fill it in
    //   > example     # comment
    struct Command {
        const char* name;
        const char* aliases;  // separated by spaces
        const char* args;     // '?' marks an optional one
        const char* summary;  // one line
        Category category;
        unsigned flags;
        const char* manual;   // what the summary leaves out
    };
    EXPORT const std::vector<Command>& commands();
    // By name or alias, or for a whole command line by its first word(s); nullptr if unknown
    EXPORT const Command* findCommand(const std::string& text);
    const std::vector<const char*>& listedCommands();  // names for the command box, in order
    const std::vector<const char*>& basicCommands();   // names for the short list
    bool runsNow(const std::string& name);

    struct ManualLine {
        enum Kind { Text, Heading, Term, Example, Gap } kind;
        std::string text;     // paragraph, heading, term, or the command to type
        std::string meaning;  // of a term, or the comment after an example
        bool fills = false;   // a term given with '+'
    };
    EXPORT std::vector<ManualLine> parseManual(const char* manual);
    // What the Help window puts in the command box: the command, ready for its arguments or the one given
    EXPORT std::string startOf(const Command& c, const std::string& argument = "");

    struct HotKey {
        Category category;
        const char* action;
        const char* keys;                     // "{}" stands for the key chosen in Settings
        int Themes::IniOptions::* binding;    // nullptr when it can not be changed
    };
    EXPORT const std::vector<HotKey>& hotKeys();
    std::string keyText(const HotKey& key, const Themes::IniOptions& opts);
    std::string keyName(int glfwKey);

    struct Setting {
        const char* section;  // as on the pages of the Settings window
        const char* key;
        const char* summary;
        const char* group{nullptr};  // heading within the page, and the name shown there. General only;
        const char* label{nullptr};  // the other pages list their settings by key
    };
    EXPORT const std::vector<Setting>& settings();  // in the order they are shown
    EXPORT const Setting* findSetting(const std::string& key);  // any case, '-' or '_'; nullptr if unknown
    EXPORT const char* settingSummary(const std::string& key);

    // What the marks in the plot mean. The Help window draws each glyph with the theme's colours
    enum class Glyph {
        Read, ReadReverse, ReadFaint, ReadMateColour, ReadTagColours, EdgeSplit, EdgeMateUnmapped, EdgeSelected,
        DeletionGap, DeletionDot, DeletionCut, InsertionBar, InsertionText, SoftClip, SoftClipBases, Mismatch, LinkedReads,
        ModTop, ModMiddle, ModBottom, ModUnmodified,
        Coverage, CoverageMismatch, CoverageEstimate,
        Bases, StrandArrow, CodonStart, CodonStop, CodonSelected,
        TrackBlock, Gene, GeneChevrons, Signal, SvArc, IntronBar, Sashimi, CopyNumber,
        GenotypeMissing, GenotypeHomRef, GenotypeHet, GenotypeHomAlt,
        Marker, Roi, CentreLine, TileLabel, TileRelabelled, TileComment, CircosSwatch,
    };
    struct Symbol {
        const char* section;
        Glyph glyph;
        int paint;         // Themes::GwPaint for the glyph, or -1 where it has its own colours
        const char* text;
    };
    EXPORT const std::vector<Symbol>& symbols();

    // True if every word of the query is in one of the texts, whatever the case
    bool matches(const std::string& query, std::initializer_list<const char*> texts);

    // Terminal output
    void printOverview(const Themes::IniOptions& opts, std::ostream& out);
    void printHotKeys(const Themes::IniOptions& opts, std::ostream& out);
    void printManual(const std::string& topic, std::ostream& out);
}
