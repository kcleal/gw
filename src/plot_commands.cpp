//
// Created by kez on 10/05/24.
//

#include <algorithm>
#include <array>
#include <cctype>
#include <iomanip>
#include <cstdlib>
#include <cstdio>
#include <string>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <functional>
#include <vector>
#include <queue>
#include <cmath>
#include <cstring>
#include <regex>
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/cram.h>
#include <hts_funcs.h>
#include <filesystem>
#include <iostream>

#if defined(_WIN32)

#else
    #include <pwd.h>
#endif

#include "parser.h"
#include "plot_commands.h"
#include "plot_manager.h"
#include "bundle.h"
#include "share.h"
#include "web_link.h"
#include "menu_components/imgui/imgui_circos.h"
#include "menu_components/imgui/imgui_variant_queue.h"
#include "help.h"
#include "menu_components/imgui/imgui_pangenome.h"
#include "term_out.h"
#include "themes.h"


#include "include/core/SkCanvas.h"
#include "include/core/SkSurface.h"
#include "include/core/SkDocument.h"
#include "pdf_document.h"
#include "include/core/SkStream.h"
#include "include/core/SkPictureRecorder.h"
#include "include/core/SkPicture.h"
#ifndef __EMSCRIPTEN__
#include "include/svg/SkSVGCanvas.h"
#endif


/* Notes for adding new commands:
 * 1. Make a new function, accepting a pointer to a GwPlot instance and any other args
 * 2. Add function to run_command_map below
 * 3. Describe it in commands() in help.cpp. The terminal help, the Help window and the command box all
 *    use that entry, and its flags say whether it is listed and if it runs as soon as it is picked
 * 4. For a new setting, add the setting to settings() in help.cpp and register it with optionFromStr,
 *    getCommandSwitchValue, applyBoolOption, applyKeyboardKeyOption etc as needed
 * 5. Optionally add a setting to .gw.ini
 * 6. If new option should be saved in a session add it to saveCurrentSession in themes.cpp
 *    Loading from a session should also be detailed in loadSession in plot_manager.cpp
*/

namespace Commands {

    enum Err {
        NONE = 0,
        UNKNOWN,
        SILENT,

        TOO_MANY_OPTIONS,
        CHROM_NOT_IN_REFERENCE,
        NO_REFERENCE,
        FEATURE_NOT_IN_TRACKS,
        BAD_REGION,
        OPTION_NOT_SUPPORTED,
        OPTION_NOT_UNDERSTOOD,
        INVALID_PATH,
        EMPTY_TRACKS,
        EMPTY_BAMS,
        EMPTY_REGIONS,
        EMPTY_VARIANTS,

        PARSE_VCF,
        PARSE_INPUT,

    };

    using Plot = Manager::GwPlot;

    // Whether a chromosome can be shown: it is in the reference or, before a reference has been
    // chosen, in one of the open alignment files' headers
    bool chromKnown(Plot* p, const std::string& chrom) {
        if (p->fai) return faidx_has_seq(p->fai, chrom.c_str()) > 0;
        for (auto* header : p->headers) {
            if (HGW::bamContigId(header, chrom) >= 0) return true;
        }
        return false;
    }

    // A chromosome may be typed, or named in a track, as 1 where the genome has chr1
    void toGenomeName(Plot* p, std::string& chrom) {
        if (!p->fai || chrom.empty() || faidx_has_seq(p->fai, chrom.c_str())) return;
        const std::string alias = Utils::startsWith(chrom, "chr") ? chrom.substr(3) : "chr" + chrom;
        if (!alias.empty() && faidx_has_seq(p->fai, alias.c_str())) chrom = alias;
    }

    // The error for a chromosome that chromKnown() rejected
    Err unknownChrom(Plot* p) {
        return (p->fai || !p->headers.empty()) ? Err::CHROM_NOT_IN_REFERENCE : Err::NO_REFERENCE;
    }

    static Err problem(std::ostream& out, const std::string& text) {
        out << termcolor::red << "Error:" << termcolor::reset << " " << text << "\n";
        return Err::SILENT;
    }

    static std::string lowerCase(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        return s;
    }

    // The arguments of a command as one string
    static std::string argumentText(const std::vector<std::string>& parts) {
        std::string text;
        for (size_t i = 1; i < parts.size(); ++i) text += (i > 1 ? " " : "") + parts[i];
        return text;
    }

    static bool parseOnOff(const std::string& text, bool& on) {
        const std::string v = lowerCase(text);
        if (v == "on" || v == "true" || v == "1") on = true;
        else if (v == "off" || v == "false" || v == "0") on = false;
        else return false;
        return true;
    }

    // All of the text is a whole number of at least 'low'
    static bool wholeNumber(const std::string& text, int low, int& value) {
        try {
            size_t used = 0;
            const int v = std::stoi(text, &used);
            if (used != text.size() || v < low) return false;
            value = v;
            return true;
        } catch (...) {
            return false;
        }
    }

    static Utils::Region* activeRegion(Plot* p) {
        if (p->regions.empty()) return nullptr;
        return &p->regions[std::clamp(p->regionSelection, 0, (int)p->regions.size() - 1)];
    }

    static int centreOf(const Utils::Region& r) { return r.start + (r.end - r.start) / 2; }  // where the centre line is

    // A place as typed: "chr1:100-200", with k and mb for thousands and millions, or only a position or
    // range, which is then on the chromosome of the active region. Throws when it is not a place
    struct Place {
        Utils::Region region;
        bool relative = false;  // no chromosome was given
        bool single = false;    // one position, when relative
        std::string text() const {
            return region.chrom + ":" + std::to_string(region.start) + (region.end == region.start + 1 ? "" : "-" + std::to_string(region.end));
        }
    };

    static Place readPlace(Plot* p, std::string text) {
#define NUMBER "([0-9][0-9,]*(?:\\.[0-9]+)?)([kKmM][bB]?)?"
        static const std::regex numbers(NUMBER "(?:[- \t]" NUMBER ")?");
        static const std::regex located("(.+?)[: \t]" NUMBER "(?:[-: \t]" NUMBER ")?");
#undef NUMBER
        auto bases = [](std::string digits, const std::string& unit) {
            digits.erase(std::remove(digits.begin(), digits.end(), ','), digits.end());
            if (unit.empty() && digits.find('.') != std::string::npos) throw std::runtime_error("not a position");
            const double scale = unit.empty() ? 1 : (unit[0] == 'k' || unit[0] == 'K') ? 1e3 : 1e6;
            return (int)std::min(std::round(std::stod(digits) * scale), 2e9);
        };
        Utils::trim(text);
        Place place;
        std::smatch m;
        std::string asName = text;
        toGenomeName(p, asName);
        if (std::regex_match(text, m, numbers) && !chromKnown(p, asName)) {  // 10 is a chromosome if there is one
            const Utils::Region* active = activeRegion(p);
            if (!active) throw std::runtime_error("no region is open");
            place.relative = true;
            place.single = !m[3].matched;
            place.region.chrom = active->chrom;
            place.region.start = bases(m[1], m[2]);
            place.region.end = place.single ? place.region.start + 1 : bases(m[3], m[4]);
            if (place.region.start > place.region.end) throw std::runtime_error("the end is before the start");
            return place;
        }
        if (std::regex_match(text, m, located) && (m[3].matched || m[5].matched)) {
            const std::string start = std::to_string(bases(m[2], m[3]));
            text = m[1].str() + ":" + start + (m[4].matched ? "-" + std::to_string(bases(m[4], m[5])) : "");
        }
        place.region = Utils::parseRegion(text);
        toGenomeName(p, place.region.chrom);
        return place;
    }

    // To look at a position given without a chromosome: a window of the active region's size around it
    static void widenToView(Plot* p, Place& place) {
        const Utils::Region* active = activeRegion(p);
        if (!place.relative || !place.single || !active) return;
        const int size = std::max(1, active->end - active->start);
        Utils::Region& r = place.region;
        r.start = std::max(1, r.start - size / 2);
        r.end = r.start + size;
        if (active->chromLen > 0 && r.end > active->chromLen) {
            r.end = active->chromLen;
            r.start = std::max(1, r.end - size);
        }
    }

    // False only when it is certain that there is no such chromosome
    static bool chromPossible(Plot* p, const std::string& chrom) {
        return chromKnown(p, chrom) || (!p->fai && p->headers.empty());
    }

    static std::string trackLabel(const HGW::GwTrack& trk);

    // A file or track named by a command: bam0, track0 or var0, a number alone when only one kind is
    // meant, or its label. Part of a label will do if 'partly' and nothing else has it. Any case.
    // 'kinds' has a letter for each kind allowed: b, t, v
    struct DataRef {
        char kind = 0;
        int index = -1;
    };

    static bool findData(Plot* p, const std::string& target, const std::string& kinds, bool partly, DataRef& found, std::ostream& out) {
        auto allowed = [&](char kind) { return kinds.find(kind) != std::string::npos; };
        auto count = [&](char kind) { return kind == 'b' ? (int)p->bam_paths.size() : kind == 't' ? (int)p->tracks.size() : (int)p->variantTracks.size(); };
        auto label = [&](char kind, int i) {
            return kind == 'b' ? p->bamLabel(i) : kind == 't' ? trackLabel(p->tracks[i]) : p->variantTracks[i].fileName;
        };
        const std::string wanted = lowerCase(target);
        static const std::pair<const char*, char> prefixes[] = {{"bam", 'b'}, {"track", 't'}, {"var", 'v'}, {"", 0}};
        for (const auto& prefix : prefixes) {
            const char kind = prefix.second ? prefix.second : kinds.size() == 1 ? kinds[0] : 0;
            if (!allowed(kind) || !kind || !Utils::startsWith(wanted, prefix.first)) continue;
            const std::string digits = wanted.substr(std::strlen(prefix.first));
            if (digits.empty() || digits.find_first_not_of("0123456789") != std::string::npos) continue;
            int index = -1;
            if (!wholeNumber(digits, 0, index) || index >= count(kind)) {
                problem(out, std::string("there is no ") + (kind == 'b' ? "bam" : kind == 't' ? "track" : "var") + digits + "; 'name' lists what is open");
                return false;
            }
            found = {kind, index};
            return true;
        }
        std::vector<DataRef> same, exact, part;
        for (const char kind : kinds) {
            for (int i = 0; i < count(kind); ++i) {
                const std::string name = label(kind, i), lower = lowerCase(name);
                if (name == target) same.push_back({kind, i});
                if (lower == wanted) exact.push_back({kind, i});
                else if (partly && !wanted.empty() && lower.find(wanted) != std::string::npos) part.push_back({kind, i});
            }
        }
        const auto& hits = !same.empty() ? same : !exact.empty() ? exact : part;
        if (hits.size() == 1) {
            found = hits[0];
            return true;
        }
        if (hits.empty()) problem(out, "nothing open is called '" + target + "'; 'name' lists what is");
        else problem(out, "'" + target + "' matches " + std::to_string(hits.size()) + " names; 'name' lists them with numbers");
        return false;
    }

    Err noOp(Plot* p) {
        p->redraw = false;
        p->processed = true;
        return Err::NONE;
    }

    Err triggerClose(Plot* p) {
        p->triggerClose = true;
        p->redraw = false;
        p->processed = true;
        return Err::NONE;
    }

    // In the GW window the Help window opens at the topic. The terminal gets the text as well if there is
    // one, but not the Output window. Anything without a window of its own just gets the text
    Err getHelp(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        std::string topic;
        for (size_t i = 1; i < parts.size(); ++i) topic += (i > 1 ? " " : "") + parts[i];
        const bool known = topic.empty() || topic == "key" || topic == "hotkeys" || Help::findCommand(topic);
        const bool inWindow = known && p->showUIOverlay && p->window;
        if (inWindow) p->openHelp(topic);
        if (!inWindow || p->terminalOutput) {
            std::ostream& text = inWindow ? std::cout : out;
            if (topic.empty()) Term::help(p->opts, text);
            else if (topic == "hotkeys") Help::printHotKeys(p->opts, text);
            else Term::manuals(topic, text);
        }
        p->redraw = false;
        p->processed = true;
        return Err::NONE;
    }

    // Redraws from scratch: re-reads the alignments, drops the caches, selections, scroll
    // and sorting, and re-derives the track layout, but keeps the read filters.
    Err refreshView(Plot* p) {
        p->redraw = true;
        p->processed = false;
        if (p->frameId >= 0) {
            p->imageCache.clear();
            p->imageCacheQueue.clear();
            p->clearZoomCache();
            p->target_qname = "";
            // Clear the GFF exon/intron and splice-junction highlight identities so
            // the selection outline is dropped on refresh (mirrors read deselection).
            p->selectedFeatureChrom.clear();
            p->selectedFeatureName.clear();
            p->selectedFeatureParent.clear();
            p->selectedFeatureLine.clear();
            p->selectedFeatureStart = -1;
            p->selectedFeatureEnd = -1;
            p->selectedFeatureTrack = -1;
            p->selectedIntronChrom.clear();
            p->selectedIntronStart = -1;
            p->selectedIntronEnd = -1;
            p->selectedIntronStrand = -2;
            p->selectedBaseChrom.clear();
            p->selectedBasePos = -1;
            for (auto &cl: p->collections) {
                cl.vScroll = 0;
                cl.resetDrawState();
            }
            for (auto &rgn: p->regions) {
                rgn.sortOption = Utils::SortType::NONE, rgn.sortPos = -1;
                rgn.refBaseAtPos = '\0';
            }
            p->tileSortOption = Utils::SortType::NONE;
            p->tileSortPos = -1;
            p->tracksLayoutDirty = true;  // re-derive track heights on refresh
        }
        return Err::NONE;
    }

    // For display options (colours, soft-clips, tracks...): the view stays sorted and scrolled as it was
    Err refreshKeepingOrder(Plot* p) {
        struct Order { Utils::SortType option; int pos; char base; };
        std::vector<Order> orders;
        for (const auto &r : p->regions) orders.push_back({r.sortOption, r.sortPos, r.refBaseAtPos});
        std::vector<int> scrolls;
        for (const auto &c : p->collections) scrolls.push_back(c.vScroll);
        const auto tileOption = p->tileSortOption;
        const auto tilePos = p->tileSortPos;
        refreshView(p);
        for (size_t i = 0; i < orders.size() && i < p->regions.size(); ++i) {
            p->regions[i].sortOption = orders[i].option;
            p->regions[i].sortPos = orders[i].pos;
            p->regions[i].refBaseAtPos = orders[i].base;
        }
        for (size_t i = 0; i < scrolls.size() && i < p->collections.size(); ++i) p->collections[i].vScroll = scrolls[i];
        p->tileSortOption = tileOption;
        p->tileSortPos = tilePos;
        return Err::NONE;
    }

    // Redraws after a change of view (goto, load, add, ...). Read filters are kept
    Err refreshGw(Plot* p) {
        refreshView(p);
        return Err::NONE;
    }

    // The 'refresh' command: redraws everything and, as documented, removes the read filters
    Err refreshClearingFilters(Plot* p) {
        refreshView(p);
        if (p->frameId >= 0) {
            p->filters.clear();
        }
        return Err::NONE;
    }

    Err line(Plot* p) {
        p->drawLine = !p->drawLine;
        p->redraw = false;
        p->processed = true;
        return Err::NONE;
    }

    Err settings(Plot* p, const std::string& subHeading) {
        p->last_mode = p->mode;
        p->mode = Manager::Show::SETTINGS;
        p->redraw = true;
        p->processed = true;
        if (subHeading == "settings") {
            p->opts.menu_table = Themes::MenuTable::MAIN;
        } else if (subHeading == "general") {
            p->opts.menu_table = Themes::MenuTable::GENERAL;
        }
        else if (subHeading == "genomes") {
            p->opts.menu_table = Themes::MenuTable::GENOMES;
        }
        else if (subHeading == "interaction") {
            p->opts.menu_table = Themes::MenuTable::INTERACTION;
        }
        else if (subHeading == "labelling") {
            p->opts.menu_table = Themes::MenuTable::LABELLING;
        }
        else if (subHeading == "navigation") {
            p->opts.menu_table = Themes::MenuTable::NAVIGATION;
        }
        else if (subHeading == "tracks") {
            p->opts.menu_table = Themes::MenuTable::TRACKS;
        }
        else if (subHeading == "thresholds") {
            p->opts.menu_table = Themes::MenuTable::VIEW_THRESHOLDS;
        }
        else if (subHeading == "keymap") {
            p->opts.menu_table = Themes::MenuTable::SHIFT_KEYMAP;
        }
        return Err::NONE;
    }

    Err sam(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        if (!p->selectedAlign.empty()) {
            if (command == "sam") {
                Term::printSelectedSam(p->selectedAlign, out);
                return Err::NONE;
            } else if (parts.size() == 3 && (Utils::endsWith(parts[2], ".sam") || Utils::endsWith(parts[2], ".bam") || Utils::endsWith(parts[2], ".cram"))) {
                std::string o_str = parts[2];
                const int bamIdx = p->selectedAlignBamIdx;
                if (bamIdx < 0 || bamIdx >= (int)p->headers.size()) {
                    return Err::SILENT;
                }
                if (parts[1] != ">" && parts[1] != ">>") {
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                sam_hdr_t *hdr = sam_hdr_dup(p->headers[bamIdx]);
                if (hdr == nullptr) {
                    return Err::SILENT;
                }

                htsFile *h_out = nullptr;
                bool write_cram = false;
                int res;
                std::string full_path = Parse::tilde_to_home(parts[2]);
                const char* outf = full_path.c_str();
                const bool create = parts[1] == ">" || !Utils::is_file_exist(full_path);
                for (const auto &open : p->bam_paths) {
                    if (Utils::samePath(open, full_path)) {
                        out << termcolor::red << "Error:" << termcolor::reset << " " << full_path << " is open here, save to another file name\n";
                        sam_hdr_destroy(hdr);
                        return Err::SILENT;
                    }
                }
                if (!create && Utils::endsWith(o_str, ".cram")) {  // htslib cannot append to a CRAM file
                    out << termcolor::red << "Error:" << termcolor::reset << " appending to a CRAM file is not supported; use > to write a new file, or append to .bam or .sam\n";
                    sam_hdr_destroy(hdr);
                    return Err::NONE;
                }
                if (create) {
                    out << "Creating new file: " << outf << "\n";
                    h_out = hts_open(outf, Utils::endsWith(o_str, ".sam") ? "w" : Utils::endsWith(o_str, ".bam") ? "wb" : "wc");
                } else {
                    out << "Appending to file: " << outf << "\n";
                    h_out = hts_open(outf, Utils::endsWith(o_str, ".sam") ? "a" : Utils::endsWith(o_str, ".bam") ? "ab" : "ac");
                }
                if (h_out == nullptr) {
                    out << termcolor::red << "Error:" << termcolor::reset << " Could not open " << outf << (create ? " for writing\n" : " for appending\n");
                    sam_hdr_destroy(hdr);
                    return Err::NONE;
                }
                if (!Utils::endsWith(o_str, ".sam") && !Utils::endsWith(o_str, ".bam")) {
                    write_cram = true;
                }
                // CRAM stores reads as differences from the reference, so htslib needs the FASTA path
                // before the header is written (sam_hdr_write loads the reference from it)
                if (write_cram) {
                    if (p->reference.empty() || hts_set_fai_filename(h_out, p->reference.c_str()) < 0) {
                        out << termcolor::red << "Error:" << termcolor::reset << " writing CRAM needs a reference genome; choose a genome or open a FASTA file first\n";
                        sam_close(h_out);
                        sam_hdr_destroy(hdr);
                        return Err::NONE;
                    }
                }
                if (create) {
                    res = sam_hdr_write(h_out, hdr);
                    if (res < 0) {
                        out << termcolor::red << "Error:" << termcolor::reset << " Failed to copy header\n";
                        sam_close(h_out);
                        sam_hdr_destroy(hdr);
                        return Err::NONE;
                    }
                }
                bam1_t* b = bam_init1();
                kstring_t kstr = {0, 0, nullptr};
                std::string& stdStr = p->selectedAlign;
                kstr.l = stdStr.size();
                kstr.m = stdStr.size() + 1;
                kstr.s = (char*)malloc(kstr.m);
                memcpy(kstr.s, stdStr.data(), stdStr.size());
                kstr.s[kstr.l] = '\0';
                res = sam_parse1(&kstr, hdr, b);
                free(kstr.s);
                if (res < 0) {
                    out << termcolor::red << "Error:" << termcolor::reset << " Could not convert str to bam1_t\n";
                    bam_destroy1(b);
                    sam_close(h_out);
                    sam_hdr_destroy(hdr);
                    return Err::NONE;
                }
                hts_set_threads(h_out, p->opts.threads);
                res = sam_write1(h_out, hdr, b);
                if (res < 0) {
                    out << termcolor::red << "Error:" << termcolor::reset << "Write failed\n";
                }
                bam_destroy1(b);
                sam_close(h_out);
                sam_hdr_destroy(hdr);
            }
        }
        return Err::NONE;
    }

    // Small insertions, and the cuts marking small deletions
    Err insertions(Plot* p) {
        p->opts.small_indel_threshold = (p->opts.small_indel_threshold == 0) ? p->opts.savedThreshold("small_indel") : 0;
        p->processed = false;
        p->redraw = true;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err mismatches(Plot* p) {
        p->opts.snp_threshold = (p->opts.snp_threshold == 0) ? p->opts.savedThreshold("snp") : 0;
        p->processed = false;
        p->redraw = true;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    // 'mods' toggles base-modification drawing; 'mods on' / 'mods off' set it
    Err mods(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() > 2 || (parts.size() == 2 && parts[1] != "on" && parts[1] != "off")) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'mods', 'mods on' or 'mods off'\n";
            return Err::SILENT;
        }
        p->opts.parse_mods = parts.size() == 2 ? parts[1] == "on" : !(p->opts.parse_mods);
        p->processed = false;
        p->redraw = true;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err edges(Plot* p) {
        p->opts.edge_highlights = (p->opts.edge_highlights == 0) ? p->opts.savedThreshold("edge_highlights") : 0;
        p->processed = false;
        p->redraw = true;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err soft_clips(Plot* p) {
        p->opts.soft_clip_threshold = (p->opts.soft_clip_threshold == 0) ? p->opts.savedThreshold("soft_clip") : 0;
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    Err log2_cov(Plot* p) {
        p->opts.log2_cov = !(p->opts.log2_cov);
        if (p->frameId >= 0) {
            p->redraw = true;
            if (p->mode == Manager::Show::SINGLE) {
                p->processed = true;
                for (auto &cl : p->collections) {
                    cl.resetDrawState();
                }
            } else {
                p->processed = false;
            }
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        return Err::NONE;
    }

    static std::string shellQuote(const std::string &s) {
        bool plain = !s.empty();
        for (unsigned char c : s) {
            if (!(std::isalnum(c) || std::strchr("_-./:,=+@%", c))) { plain = false; break; }
        }
        if (plain) return s;
        std::string q = "'";
        for (char c : s) {
            if (c == '\'') q += "'\\''";
            else q += c;
        }
        return q + "'";
    }

    // The command line that opens GW on what is on screen now
    std::string viewAsCommand(Plot* p) {
        std::vector<std::string> args{"gw"};
        if (!p->reference.empty()) args.push_back(p->reference);
        for (const auto &b : p->bam_paths) { args.push_back("-b"); args.push_back(b); }
        for (const auto &r : p->regions) {
            args.push_back("-r");
            args.push_back(r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end));
        }
        std::vector<std::string> commands;
        for (const auto &t : p->tracks) {
            if (t.kind == HGW::FType::INTRON) {
                std::string c = "introns";
                if (t.sashimi) c += " sashimi";
                if (t.bamIndex > 0 || t.sashimi) c += " " + std::to_string(std::max(0, t.bamIndex));
                commands.push_back(c);
            } else if (t.kind == HGW::FType::MOTIF) {
                commands.push_back("motif " + t.motif + " stay");
            } else if (!t.path.empty() && t.kind != HGW::FType::ROI) {
                args.push_back("--track");
                args.push_back(t.path);
                if (t.isSignal() && t.scale != HGW::GwTrack::Scale::Auto) {
                    commands.push_back("track-scale " + std::to_string(std::count(args.begin(), args.end(), "--track") - 1) + " " + t.scaleText());
                }
            }
        }
        if (!p->opts.theme_str.empty() && p->opts.theme_str != "dark") { args.push_back("--theme"); args.push_back(p->opts.theme_str); }
        if (p->opts.link_op == 1) { args.push_back("--link"); args.push_back("sv"); }
        else if (p->opts.link_op == 2) { args.push_back("--link"); args.push_back("all"); }
        for (const auto &f : p->filters) {
            if (!f.filter_str.empty()) { args.push_back("--filter"); args.push_back(f.filter_str); }
        }
        if (!p->opts.colour_by_tag.empty()) commands.push_back("colour-by " + p->opts.colour_by_tag);
        for (const auto &c : commands) { args.push_back("-c"); args.push_back(c); }
        std::string cmd;
        for (const auto &a : args) {
            if (!cmd.empty()) cmd += ' ';
            cmd += a == "gw" && cmd.empty() ? a : shellQuote(a);
        }
        return cmd;
    }

    // 'view-command' prints (and copies) the gw command line for the current view
    Err view_command(Plot* p, std::ostream& out) {
        const std::string cmd = viewAsCommand(p);
        out << cmd << "\n";
        if (p->window) {
            glfwSetClipboardString(p->window, cmd.c_str());
            out << termcolor::italic << "Copied to the clipboard" << termcolor::reset << "\n";
        }
        return Err::NONE;
    }

    // 'web-link' prints (and copies) a link that opens the current view in the online GW
    Err web_link(Plot* p, std::ostream& out) {
        const WebLink::Link link = WebLink::make(*p);
        if (!link.url.empty()) {
            out << link.url << "\n";
            if (p->window && p->showUIOverlay) {  // not from a script
                glfwSetClipboardString(p->window, link.url.c_str());
                out << termcolor::italic << "Copied to the clipboard" << termcolor::reset << "\n";
            }
            for (const auto& note : link.notes) out << note << "\n";
        }
        std::vector<std::pair<std::string, std::string>> why;  // the names for each reason
        for (const auto& f : link.leftOut) {
            auto it = std::find_if(why.begin(), why.end(), [&](const auto& w) { return w.first == f.second; });
            if (it == why.end()) why.emplace_back(f.second, f.first);
            else it->second += ", " + f.first;
        }
        for (const auto& w : why) out << "Left out: " << w.second << " (" << w.first << ")\n";
#ifdef __EMSCRIPTEN__
        if (link.localFiles) out << "To let others see files on this computer, use Share in the desktop GW\n";
#else
        if (link.localFiles) out << "To let others see files on this computer, use Share in the main menu\n";
#endif
        if (link.url.empty()) return problem(out, "a link needs files that are on the web, or an online genome and a region");
        return Err::NONE;
    }

    // 'share' opens the Share window; 'share network|local|stop' does it from the command line, and
    // 'share network no-encryption' gives a plain http link
    Err share(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
#ifdef __EMSCRIPTEN__
        return problem(out, "sharing needs the desktop GW");
#else
        const std::string what = parts.size() > 1 ? parts[1] : "";
        const bool plain = parts.size() == 3 && what == "network" && parts[2] == "no-encryption";
        if (what == "follow") {
            if (parts.size() > 3 || (parts.size() == 3 && parts[2] != "on" && parts[2] != "off")) return problem(out, "usage 'share follow' or 'share follow off'");
            const bool on = parts.size() < 3 || parts[2] == "on";
            if (!Share::running()) return problem(out, "nothing is being shared, use 'share network' first");
            Share::setFollowing(on);
            out << (on ? "People with the link now see this window. Stop with 'share follow off'\n" + Share::link() + "\n" : std::string("People no longer see this window\n"));
            p->redraw = true;
            return Err::NONE;
        }
        if ((parts.size() > 2 && !plain) || (!what.empty() && what != "local" && what != "network" && what != "stop")) {
            return problem(out, "usage 'share', 'share network', 'share network no-encryption', 'share local', 'share follow' or 'share stop'");
        }
        if (!p->window) return problem(out, "use 'gw --serve-network' to share without a window");
        if (what.empty()) {
            p->shareDialogOpen = true;
        } else if (what == "stop") {
            out << (Share::running() ? "Sharing stopped\n" : "Nothing is being shared\n");
            Share::stop();
        } else {
            std::string error;
            if (!Share::start(*p, what == "network", !plain && Share::encryptByDefault(), 0, error)) return problem(out, error);
            glfwSetClipboardString(p->window, Share::link().c_str());
            out << "Sharing. The link was copied to the clipboard\n" << Share::link() << "\n";
            if (!Share::password().empty()) out << "People also need the password, which is in Share > Advanced\n";
            if (Share::browsersWarn()) out << Share::ENCRYPTED_NOTE << "\n";
        }
        p->redraw = true;
        return Err::NONE;
#endif
    }

    // 'export-bundle' opens its window; 'export-bundle FILE [all] [pad=N] [no-mates]' writes the bundle
    Err export_bundle(Plot* p, const std::string& command, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1) {
            if (!p->window) return problem(out, "give a name for the file, for example 'export-bundle view.gw.zip'");
            p->bundleDialogOpen = true;
            p->redraw = true;
            return Err::NONE;
        }
        Bundle::Options options;
        size_t end = parts.size();  // the name may have spaces, so the options are taken from the end
        for (; end > 2; --end) {
            const std::string& o = parts[end - 1];
            if (o == "all") options.allVariants = true;
            else if (o == "no-mates") options.mates = false;
            else if (o.rfind("pad=", 0) == 0) {
                const std::string n = o.substr(4);
                if (n.empty() || n.size() > 7 || n.find_first_not_of("0123456789") != std::string::npos) return problem(out, "pad needs a number of bases, for example pad=2000");
                options.pad = std::stoi(n);
            } else break;
        }
        std::string name = parts[1];
        for (size_t i = 2; i < end; ++i) name += " " + parts[i];
        if (name.size() > 1 && (name[0] == '"' || name[0] == '\'') && name.back() == name[0]) name = name.substr(1, name.size() - 2);
        const auto job = Bundle::prepare(*p, Parse::tilde_to_home(name), options);
        if (p->window) {
            const std::string why = Bundle::current().start(job);
            if (!why.empty()) return problem(out, why);
            p->bundleDialogOpen = true;
            p->redraw = true;
            return Err::NONE;
        }
        const Bundle::Result done = Bundle::write(*job);
        if (!done.error.empty()) return problem(out, done.error);
        out << "Saved " << job->target << ", " << Bundle::sizeText(done.bytes) << "\n";
        for (const auto& note : done.notes) out << note << "\n";
        return Err::NONE;
    }

    // 'sync-regions' toggles moving all regions together; 'sync-regions on|off' sets it
    Err sync_regions(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() > 2 || (parts.size() == 2 && parts[1] != "on" && parts[1] != "off")) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'sync-regions', 'sync-regions on' or 'sync-regions off'\n";
            return Err::SILENT;
        }
        p->opts.sync_regions = parts.size() == 2 ? parts[1] == "on" : !p->opts.sync_regions;
        p->syncSnapshot.clear();
        p->redraw = true;
        return Err::NONE;
    }

    // 'colour-by TAG' colours reads by the value of a SAM tag (e.g. HP, RG); 'colour-by off' stops
    Err colour_by(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1) {
            if (p->opts.colour_by_tag.empty()) {
                out << "Reads are coloured as usual. Use e.g. 'colour-by HP' to colour them by a tag\n";
            } else {
                out << "Reads are coloured by the " << p->opts.colour_by_tag << " tag. Use 'colour-by off' to stop\n";
            }
            return Err::SILENT;
        }
        if (parts.size() != 2) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'colour-by TAG' or 'colour-by off'\n";
            return Err::SILENT;
        }
        std::string tag = parts[1];
        // Tags are case-sensitive: hp is taken for HP when that is what the reads have
        auto onReads = [&](const std::string& name) {
            for (const auto& cl : p->collections) {
                for (const auto& read : cl.readQueue) if (bam_aux_get(read.delegate, name.c_str())) return true;
            }
            return false;
        };
        if (tag.size() == 2) {
            std::string upper = tag;
            for (auto& c : upper) c = (char)std::toupper((unsigned char)c);
            if (upper != tag && !onReads(tag) && onReads(upper)) tag = upper;
        }
        if (tag == "off" || tag == "none") {
            p->opts.colour_by_tag.clear();
        } else if (tag.size() == 2 && std::isalpha((unsigned char) tag[0]) && std::isalnum((unsigned char) tag[1])) {
            p->opts.colour_by_tag = tag;
            const bool loaded = std::any_of(p->collections.begin(), p->collections.end(), [](const Segs::ReadCollection& cl) { return !cl.readQueue.empty(); });
            if (loaded && !onReads(tag)) out << "None of the reads in view have the tag " << tag << "\n";
        } else {
            out << termcolor::red << "Error:" << termcolor::reset << " '" << tag << "' is not a SAM tag; tags are two characters, e.g. HP or RG\n";
            return Err::SILENT;
        }
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    Err expand_tracks(Plot* p) {
        p->opts.expand_tracks = !(p->opts.expand_tracks);
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    Err tlen_y(Plot* p) {
        if (!p->opts.tlen_yscale) {
            p->opts.max_tlen = 2000;
            p->opts.ylim = 2000;
            p->samMaxY = 2000;
        } else {
            p->opts.ylim = 60;
            p->samMaxY = 60;
        }
        p->opts.tlen_yscale = !p->opts.tlen_yscale;
        p->processed = false;
        p->redraw = true;
        if (p->mode != Manager::Show::SINGLE) {
            refreshView(p);
        }
        return Err::NONE;
    }

    Err alignments(Plot* p) {
        p->opts.alignments = !p->opts.alignments;
        if (p->frameId >= 0) {
            for (auto &cl: p->collections) {
                cl.resetDrawState();
            }
            p->redraw = true;
        }
        if (p->mode != Manager::Show::SINGLE) {
            refreshKeepingOrder(p);
        }
        return Err::NONE;
    }

    Err labels(Plot* p) {
        p->opts.data_labels = !p->opts.data_labels;
        if (p->frameId >= 0) {
            for (auto &cl: p->collections) {
                cl.resetDrawState();
            }
            p->redraw = true;
        }
        return Err::NONE;
    }

    // "+"/"forward"/"f"/"plus" or "-"/"reverse"/"r"/"minus"; false if neither
    static bool parseStrand(const std::string& arg, bool& forward) {
        if (arg == "+" || arg == "forward" || arg == "f" || arg == "plus") {
            forward = true;
        } else if (arg == "-" || arg == "reverse" || arg == "r" || arg == "minus") {
            forward = false;
        } else {
            return false;
        }
        return true;
    }

    // The strand shown, for the reference row and the translation track (as the strand
    // triangle by the reference): 'strand' toggles it, 'strand +|-' sets it
    Err strand_command(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() > 2) {
            return Err::TOO_MANY_OPTIONS;
        }
        if (parts.size() == 1) {
            p->opts.forward_strand = !p->opts.forward_strand;
        } else {
            bool forward;
            if (!parseStrand(parts[1], forward)) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected '+' or '-', got '" << parts[1] << "'\n";
                return Err::OPTION_NOT_UNDERSTOOD;
            }
            p->opts.forward_strand = forward;
        }
        p->redraw = true;
        return Err::NONE;
    }

    Err translate_command(Plot* p, std::string& /*command*/, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() >= 2) {
            const std::string& sub = parts[1];
            if (sub == "frame") {
                if (parts.size() < 3) {
                    out << termcolor::red << "Error:" << termcolor::reset << " expected frame number 1-3\n";
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                // One frame, or a comma-separated list, each shown in its own row
                int frames = 0, first = -1;
                for (const auto &tok : Utils::split(parts[2], ',')) {
                    int frame;
                    try {
                        frame = std::stoi(tok);
                    } catch (...) {
                        out << termcolor::red << "Error:" << termcolor::reset << " expected frame number 1-3\n";
                        return Err::OPTION_NOT_UNDERSTOOD;
                    }
                    if (frame < 1 || frame > 3) {
                        out << termcolor::red << "Error:" << termcolor::reset << " frame must be 1, 2, or 3\n";
                        return Err::OPTION_NOT_UNDERSTOOD;
                    }
                    if (first < 0) first = frame - 1;
                    frames |= 1 << (frame - 1);
                }
                if (first < 0) return Err::OPTION_NOT_UNDERSTOOD;
                p->opts.translation_frame = first;
                if (frames != (1 << first) || p->translationFrames) {
                    p->translationFrames = frames;  // picked, as by clicking the lanes
                    p->translation_row_locked = true;
                    p->translation_hover_active = false;
                }
                p->setScaling();
                p->redraw = true;
                return Err::NONE;
            } else if (sub == "strand") {
                if (parts.size() < 3) {
                    out << termcolor::red << "Error:" << termcolor::reset << " expected '+' or '-'\n";
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                const std::string& arg = parts[2];
                bool forward;
                if (!parseStrand(arg, forward)) {
                    out << termcolor::red << "Error:" << termcolor::reset << " expected '+' or '-', got '" << arg << "'\n";
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                p->opts.forward_strand = forward;  // the shared strand, as 'strand +|-'
                p->redraw = true;
                return Err::NONE;
            } else if (sub == "code") {
                if (parts.size() < 3) {
                    out << "Current translation code: " << p->opts.translation_code << "\n";
                    return Err::NONE;
                }
                int code;
                try {
                    code = std::stoi(parts[2]);
                } catch (...) {
                    out << termcolor::red << "Error:" << termcolor::reset << " expected integer genetic code\n";
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                if (code < 1) {
                    out << termcolor::red << "Error:" << termcolor::reset << " genetic code must be >= 1\n";
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
                p->opts.translation_code = code;
                p->opts.myIni["general"]["translation_code"] = std::to_string(code);
                p->redraw = true;
                return Err::NONE;
            } else if (sub == "on" || sub == "true" || sub == "1") {
                p->opts.show_translation = true;
            } else if (sub == "off" || sub == "false" || sub == "0") {
                p->opts.show_translation = false;
            } else {
                out << termcolor::red << "Error:" << termcolor::reset << " unknown translate sub-command '" << sub << "'\n";
                return Err::OPTION_NOT_UNDERSTOOD;
            }
        } else {
            p->opts.show_translation = !p->opts.show_translation;
        }
        p->setScaling();
        p->processed = false;
        p->redraw = true;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err translate_frame_command(Plot* p, std::string& /*command*/, std::vector<std::string>& parts, std::ostream& out) {
        std::string cmd = "translate frame";
        for (size_t i = 1; i < parts.size(); ++i) { cmd += " " + parts[i]; }
        auto subParts = Utils::split(cmd, ' ');
        return translate_command(p, cmd, subParts, out);
    }

    Err translate_strand_command(Plot* p, std::string& /*command*/, std::vector<std::string>& parts, std::ostream& out) {
        std::string cmd = "translate strand";
        for (size_t i = 1; i < parts.size(); ++i) { cmd += " " + parts[i]; }
        auto subParts = Utils::split(cmd, ' ');
        return translate_command(p, cmd, subParts, out);
    }

    Err translate_code_command(Plot* p, std::string& /*command*/, std::vector<std::string>& parts, std::ostream& out) {
        std::string cmd = "translate code";
        for (size_t i = 1; i < parts.size(); ++i) { cmd += " " + parts[i]; }
        auto subParts = Utils::split(cmd, ' ');
        return translate_command(p, cmd, subParts, out);
    }

    void markers_changed(Plot* p) {
        if (p->frameId >= 0) {
            for (auto& cl : p->collections) {
                cl.resetDrawState();
            }
        }
        p->redraw = true;
    }

    // 'marker' alone marks the centre of the active region, where the centre line is drawn. The command is
    // remembered with its full position, as the view may be elsewhere when it is run again
    Err add_marker_command(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        Place place;
        if (parts.size() < 2) {
            const Utils::Region* view = activeRegion(p);
            if (!view) return Err::EMPTY_REGIONS;
            place.region.chrom = view->chrom;
            place.region.start = std::max(1, centreOf(*view));
            place.region.end = place.region.start + 1;
        } else {
            try {
                place = readPlace(p, argumentText(parts));
            } catch (...) {
                return problem(out, "'" + argumentText(parts) + "' is not a position, such as chr1:15000 or 15,000");
            }
            if (!chromPossible(p, place.region.chrom)) return unknownChrom(p);
        }
        command = "marker " + place.text();
        // Markers are kept on the plot, not the regions, so they persist across navigation
        p->markers.push_back({place.region.chrom, place.region.start, place.region.end});
        markers_changed(p);
        return Err::NONE;
    }

    // Of the intervals of the active region that are in view, how far each is from the centre line: used to
    // find the nearest, and of those the shortest. False when it is out of view
    static bool distanceFromCentre(const Utils::Region& view, const std::string& chrom, int start, int end, std::pair<int, int>& distance) {
        if (chrom != view.chrom || start > view.end || end < view.start) return false;
        const int centre = centreOf(view);
        distance = {centre < start ? start - centre : centre >= end ? centre - end + 1 : 0, end - start};
        return true;
    }

    // 'remove-marker' alone removes the one nearest the centre line
    Err remove_marker_command(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            const Utils::Region* view = activeRegion(p);
            if (!view) return Err::EMPTY_REGIONS;
            int nearest = -1;
            std::pair<int, int> best, d;
            for (int i = 0; i < (int)p->markers.size(); ++i) {
                const auto& m = p->markers[i];
                if (distanceFromCentre(*view, m.chrom, m.start, m.end, d) && (nearest < 0 || d < best)) { best = d; nearest = i; }
            }
            if (nearest < 0) return problem(out, "there is no marker in view");
            command = "remove-marker " + p->markers[nearest].chrom + ":" + std::to_string(p->markers[nearest].start);
            p->markers.erase(p->markers.begin() + nearest);
            markers_changed(p);
            return Err::NONE;
        }
        Place place;
        try {
            place = readPlace(p, argumentText(parts));
        } catch (...) {
            return problem(out, "'" + argumentText(parts) + "' is not a position, such as chr1:15000 or 15,000");
        }
        const size_t before = p->markers.size();
        p->markers.erase(std::remove_if(p->markers.begin(), p->markers.end(),
                                        [&](const Utils::Marker& m) { return m.chrom == place.region.chrom && m.start == place.region.start; }),
                         p->markers.end());
        if (p->markers.size() == before) return problem(out, "there is no marker at " + place.region.chrom + ":" + std::to_string(place.region.start));
        command = "remove-marker " + place.region.chrom + ":" + std::to_string(place.region.start);
        markers_changed(p);
        return Err::NONE;
    }

    Err clear_markers_command(Plot* p) {
        // Only the persistent markers are cleared; region markers, e.g. from a variant file, are kept
        p->markers.clear();
        markers_changed(p);
        return Err::NONE;
    }

    Err link(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        bool relink = false;
        if (command == "link" || command == "link all") {
            relink = p->opts.link_op != 2;
            p->opts.link_op = 2;
            p->opts.link = "all";
        } else if (parts.size() != 2 || (parts[1] != "sv" && parts[1] != "none" && parts[1] != "off")) {
            return problem(out, "usage 'link none', 'link sv' or 'link all'");
        } else {
            if (parts[1] == "sv") {
                relink = p->opts.link_op != 1;
                p->opts.link_op = 1;
                p->opts.link = "sv";
            } else {
                relink = p->opts.link_op != 0;
                p->opts.link_op = 0;
                p->opts.link = "none";
            }
        }
        if (relink && p->frameId >= 0) {
            refreshGw(p);
        }
        return Err::NONE;
    }

    Err var_info(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out, int selectedRow = -1, bool plainOutput = false) {
        if (!plainOutput) p->redraw = false;
        if (p->variantFileSelection < 0 || p->variantFileSelection >= (int)p->variantTracks.size()) {
            return Err::EMPTY_VARIANTS;
        }
        p->currentVarTrack = &p->variantTracks[p->variantFileSelection];
        if (p->currentVarTrack->multiLabels.empty()) {
            return Err::EMPTY_VARIANTS;
        }
        int row = selectedRow >= 0 ? selectedRow
                                  : p->currentVarTrack->blockStart + p->mouseOverTileIndex;
        if ((selectedRow < 0 && p->mouseOverTileIndex == -1) || row < 0 ||
                row >= (int)p->currentVarTrack->multiLabels.size())
            return Err::SILENT;
        Utils::Label &lbl = p->currentVarTrack->multiLabels[row];
        if (!plainOutput) Term::clearLine(out);
        if (p->currentVarTrack->type == HGW::TrackType::VCF) {
            p->currentVarTrack->vcf.printTargetRecord(lbl);
            std::string variantStringCopy = p->currentVarTrack->vcf.variantString;
            p->currentVarTrack->vcf.get_samples();
            std::vector<std::string> sample_names_copy = p->currentVarTrack->vcf.sample_names;
            if (variantStringCopy.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not parse vcf/bcf line";
                return Err::PARSE_VCF;
            } else {
                size_t requests = parts.size();
                if (requests == 1) {
                    if (plainOutput) out << variantStringCopy;
                    else {
                        Term::clearLine(out);
                        out << "\r" << variantStringCopy << std::endl;
                    }
                } else {
                    std::string requestedVars;
                    std::vector<std::string> vcfCols = Utils::split(variantStringCopy, '\t');
                    for (size_t i = 1; i < requests; ++i) {
                        std::string result;
                        try {
                            Parse::parse_vcf_split(result, vcfCols, parts[i], sample_names_copy, out);
                        } catch (...) {
                            out << termcolor::red << "Error:" << termcolor::reset << " could not parse " << parts[i] << ". Valid fields are chrom, pos, id, ref, alt, qual, filter, info, format\n";
                            return Err::PARSE_VCF;
                        }
                        if (i != requests-1) {
                            requestedVars += parts[i] + ": " + result + "\t";
                        } else {
                            requestedVars += parts[i] + ": " + result;
                        }
                    }
                    if (!requestedVars.empty()) {
                        Term::clearLine(out);
                        out << "\r" << requestedVars << std::endl;
                    }
                }
            }
        } else {
            p->currentVarTrack->variantTrack.printTargetRecord(lbl);
            if (p->currentVarTrack->variantTrack.variantString.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not parse variant line";
                return Err::PARSE_VCF;
            } else {
                if (plainOutput) out << p->currentVarTrack->variantTrack.variantString;
                else {
                    Term::clearLine(out);
                    out << "\r" << p->currentVarTrack->variantTrack.variantString << std::endl;
                }
            }
        }
        return Err::NONE;
    }

    bool var_record(Plot* p, int selectedRow, std::string& record) {
        if (selectedRow < 0) return false;
        std::string command = "var";
        std::vector<std::string> parts{command};
        std::ostringstream output;
        if (var_info(p, command, parts, output, selectedRow, true) != Err::NONE) return false;
        record = output.str();
        while (!record.empty() && (record.back() == '\n' || record.back() == '\r'))
            record.pop_back();
        return !record.empty();
    }

    Err count(Plot* p, std::string& command, std::ostream& out) {
        p->redraw = false;
        std::string str = command;
        str.erase(0, 6);
        Parse::countExpression(p->collections, str, p->headers, p->bam_paths, (int)p->bams.size(), (int)p->regions.size(), out);
        p->processed = true;
        return Err::NONE;
    }

    Err addFilter(Plot* p, std::string& command, std::ostream& out) {
        p->redraw = true;
        std::string str = command;
        str.erase(0, 7);
        Utils::trim(str);
        if (str.empty()) {
            for (const auto& f : p->filters) out << "filter " << f.filter_str << "\n";
            if (p->filters.empty()) out << "No filters\n";
            return Err::SILENT;
        }
        bool added = false, refused = false;
        for (auto &s: Utils::split(str, ';')) {
            Parse::Parser ps = Parse::Parser(out);
            int rr = ps.set_filter(s, (int)p->bams.size(), (int)p->regions.size());
            if (rr > 0) {
                p->filters.push_back(std::move(ps));
                added = true;
            } else if (rr < 0) {
                refused = true;
            }
        }
        // The parser has said why, but not that it is an error
        if (refused) problem(out, added ? "not every filter was applied" : "the filter was not applied");
        if (!added) return Err::SILENT;
        if (p->frameId >= 0) {
            p->imageCache.clear();
            p->imageCacheQueue.clear();
            p->processed = false;
        }
        return Err::NONE;
    }

    Err tags(Plot* p, std::string& command, std::ostream& out) {
        if (!p->selectedAlign.empty()) {
            std::string str = command;
            str.erase(0, 4);
            std::vector<std::string> splitTags = Utils::split(str, ' ');
            std::vector<std::string> splitA = Utils::split(p->selectedAlign, '\t');
            if (splitA.size() > 11) {
                Term::clearLine(out);
                out << "\r";
                int i = 0;
                for (auto &s : splitA) {
                    if (i > 11) {
                        const size_t colon = s.find(':');
                        if (colon == std::string::npos) {
                            i += 1;
                            continue;
                        }
                        std::string t = s.substr(0, colon);
                        if (splitTags.empty()) {
                            std::string rest = s.substr(colon);
                            out << termcolor::green << t << termcolor::reset << rest << "\t";
                        } else {
                            for (auto &target : splitTags) {
                                if (target == t) {
                                    std::string rest = s.substr(colon);
                                    out << termcolor::green << t << termcolor::reset << rest << "\t";
                                }
                            }
                        }
                    }
                    i += 1;
                }
                out << std::endl;
            }
        }
        if (p->frameId >= 0) {
            p->processed = true;
            p->redraw = false;
        }
        return Err::NONE;
    }

    Err mate(Plot* p, std::string& command, std::ostream& out) {
        p->redraw = true;
        std::string mate;
        Utils::parseMateLocation(p->selectedAlign, mate, p->target_qname);
        if (mate.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " no read has been selected\n";
            return Err::SILENT;
        }
        // The mate is scrolled to if it is stacked out of view
        auto revealMate = [&](size_t regionIdx) {
            const std::vector<std::string> fields = Utils::split(p->selectedAlign, '\t');
            int pos = 0;
            if (fields.size() > 7 && wholeNumber(fields[7], 1, pos)) p->pendingReveal = {(int)regionIdx, p->target_qname, pos - 1};
        };
        if (p->regionSelection >= 0 && p->regionSelection < (int)p->regions.size()) {
            if (command == "mate") {
                {  // a new locus in the same column keeps the column's width
                    const float keepWidth = p->regions[p->regionSelection].widthWeight;
                    p->regions[p->regionSelection] = Utils::parseRegion(mate);
                    p->regions[p->regionSelection].widthWeight = keepWidth;
                }
                p->fetchRefSeq(p->regions[p->regionSelection]);
                p->processed = false;
                for (auto &cl: p->collections) {
                    if (cl.regionIdx == p->regionSelection) {
                        cl.region = &(p->regions)[p->regionSelection];
                        cl.readQueue.clear();
                        cl.covArr.clear();
                        cl.levelsStart.clear();
                        cl.levelsEnd.clear();
                        cl.vScroll = 0;
                    }
                }
                revealMate((size_t)p->regionSelection);
                p->processBam();
                p->highlightQname();
                p->redraw = true;
                if (p->mode == Manager::Show::SINGLE) {
                    p->processed = true;
                } else {
                    p->processed = false;
                }
                p->imageCache.clear();
                p->imageCacheQueue.clear();
            } else if (command == "mate add" && p->mode == Manager::Show::SINGLE) {
                p->regions.push_back(Utils::parseRegion(mate));
                p->fetchRefSeq(p->regions.back());
                p->processed = false;
                revealMate(p->regions.size() - 1);
                p->processBam();
                p->highlightQname();
                p->redraw = true;
                p->processed = true;
                p->imageCache.clear();
                p->imageCacheQueue.clear();
            }
        }
        return Err::NONE;
    }

    Err goto_command(Plot* p, std::vector<std::string>& parts, std::ostream& out);

    static bool readInView(Plot* p, const std::string& qname) {
        for (const auto &cl : p->collections) {
            for (const auto &a : cl.readQueue) {
                if (a.delegate && qname == bam_get_qname(a.delegate)) return true;
            }
        }
        return false;
    }

    Err findRead(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        // Without the ':' or '/' of most read names, it may be a gene or feature instead
        if (parts.size() == 2 && parts[1].find_first_of(":/") == std::string::npos && !readInView(p, parts[1])) {
            Utils::Region place;
            std::ostringstream discard;
            if (p->findNamedPlace(parts[1], place, discard, true)) {
                std::vector<std::string> go = {"goto", parts[1]};
                return goto_command(p, go, out);
            }
        }
        if (!p->target_qname.empty() && parts.size() == 1) {
            return Err::NONE;
        } else if (parts.size() == 2) {
            p->target_qname = parts.back();
        } else {
            out << termcolor::red << "Error:" << termcolor::reset << " please provide one qname\n";
            return Err::NONE;
        }
        p->highlightQname();
        p->processed = true;
//        p->imageCache.clear();
//        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err setYlim(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        int most = 0;
        if (parts.size() != 2 || !wholeNumber(parts[1], 1, most)) return problem(out, "ylim is a whole number, 1 or more");
        (p->opts.tlen_yscale ? p->opts.max_tlen : p->opts.ylim) = most;
        p->samMaxY = most;
        refreshView(p);
        return Err::NONE;
    }

    Err indelLength(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        int indel_length = 0;
        if (parts.size() != 2 || !wholeNumber(parts[1], 0, indel_length)) return problem(out, "indel-length is a whole number, 0 or more");
        p->opts.indel_length = indel_length;
        if (p->frameId >= 0) {
            p->processed = false;
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        return Err::NONE;
    }

    Err setTabTrackHeight(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            out << "Usage: tab-track-height <value>  (0.0–1.0)\n";
            return Err::NONE;
        }
        double value;
        try {
            value = std::stod(parts[1]);
        } catch (...) {
            out << termcolor::red << "Error:" << termcolor::reset << " tab-track-height invalid value\n";
            return Err::NONE;
        }
        if (value < 0.0 || value > 1.0) {
            out << termcolor::red << "Error:" << termcolor::reset << " tab-track-height must be between 0.0 and 1.0\n";
            return Err::NONE;
        }
        double old_th = p->opts.tab_track_height;
        p->opts.tab_track_height = value;
        if (old_th > 0.0 && !p->tracks.empty()) {
            double ratio = value / old_th;
            double consumedHeight = 0;
            for (auto& trk : p->tracks) {
                trk.px_height *= ratio;
                consumedHeight += trk.px_height;
            }
            p->totalTabixY = consumedHeight;
        }
        p->imageCacheQueue.clear();
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        p->redraw = true;
        return Err::NONE;
    }

    // Set the minimum supporting-read count for drawing an intron/splice junction.
    // Introns are re-extracted every frame (see drawTracks -> extractCanonicalIntrons),
    // so changing this and refreshing re-filters the track live.
    Err minJunctionReads(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        int n = 0;
        if (parts.size() != 2 || !wholeNumber(parts[1], 1, n)) return problem(out, "min-junction-reads is a whole number, 1 or more");
        p->opts.min_junction_reads = n;
        if (p->frameId >= 0) {
            p->processed = false;
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        return Err::NONE;
    }

    Err remove(Plot* p, std::vector<std::string> parts, std::ostream& out) {
        p->redraw = true;
        const std::string target = argumentText(parts);
        if (target.empty()) return problem(out, "say what to close: a region's number, or the name of a file or track");
        if (target.find_first_not_of("0123456789") == std::string::npos) {
            int index = -1;
            if (!wholeNumber(target, 0, index) || index >= (int)p->regions.size()) return problem(out, "there is no region " + target + "; they are counted from 0");
            p->removeRegion(index);
        } else if (target == "ideogram") {
            p->ideogram.clear();
            p->ideogram_path.clear();
        } else {  // whole names only, so that nothing is closed by mistake
            DataRef data;
            if (!findData(p, target, "btv", false, data, out)) return Err::SILENT;
            if (data.kind == 'b') p->removeBam(data.index);
            else if (data.kind == 't') p->removeTrack(data.index);
            else p->removeVariantTrack(data.index);
        }

        bool clear_filters = false; // removing a region can invalidate indexes so remove them
        for (auto &f : p->filters) {
            if (!f.targetIndexes.empty()) {
                clear_filters = true;
                break;
            }
        }
        if (clear_filters) {
            p->filters.clear();
        }
        for (auto &cl : p->collections) {
            cl.resetDrawState();
        }

        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err cov(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        if (parts.size() > 2) {
            return problem(out, "usage 'cov', 'cov on', 'cov off' or 'cov NUMBER' for the top of its scale");
        } else if (parts.size() == 1) {
            if (p->opts.max_coverage == 0) {
                p->opts.max_coverage = 10000000;
            } else {
                p->opts.max_coverage = 0;
            }
        } else {
            if (!wholeNumber(parts[1], 0, p->opts.max_coverage)) return problem(out, "usage 'cov', 'cov on', 'cov off' or 'cov NUMBER' for the top of its scale");
        }
        if (p->frameId >= 0) {
            for (auto &cl: p->collections) {
                cl.resetDrawState();
            }
            p->processed = false;
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        return Err::NONE;
    }

    Err theme(Plot* p, const std::string& command, std::ostream& out) {
        p->opts.ensureCustomThemesLoaded();
        const auto separator = command.find_first_of(" \t");
        std::string name = separator == std::string::npos ? "" : command.substr(separator + 1);
        const auto first = name.find_first_not_of(" \t");
        name = first == std::string::npos ? "" : name.substr(first, name.find_last_not_of(" \t") - first + 1);
        bool selected = !name.empty() && p->opts.selectThemeByName(name);
        if (!selected && name.size() >= 2 && (name.front() == '"' || name.front() == '\'') && name.back() == name.front())
            selected = p->opts.selectThemeByName(name.substr(1, name.size() - 2));
        if (!selected) {
            out << "Available themes: dark, igv, slate, tide, frost, okabe, okabe-light";
            for (const auto& saved : p->opts.custom_themes) out << ", " << saved.name;
            out << "\nUsage: theme <name>\n";
            if (!p->opts.custom_theme_error.empty()) out << p->opts.custom_theme_error << "\n";
            return name.empty() ? Err::NONE : Err::OPTION_NOT_UNDERSTOOD;
        }
        Themes::applyImGuiTheme(p->opts.theme);
        p->clearZoomCache();
        p->imageCache.clear(); p->imageCacheQueue.clear();
        for (auto &t: p->tracks)
            t.setPaint(t.isSignal() ? p->opts.theme.fcBigWig : p->opts.theme.fcTrack);
        p->processed = false;
        p->redraw = true;
        return Err::NONE;
    }

    // The error for text that is not a place, feature or command
    static Err notFound(Plot* p, const std::string& text, std::ostream& out, bool command);

    Err goto_command(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        Err reason = Err::NONE;
        p->redraw = true;
        if (parts.size() < 2) return problem(out, "say where to go: a region, position or feature");
        std::string where = argumentText(parts);
        {
            int index = p->regionSelection;
            Utils::Region rgn;
            try {
                Place place = readPlace(p, where);
                widenToView(p, place);
                rgn = place.region;
                if (place.relative) where = place.text();
                if (!chromKnown(p, rgn.chrom)) {
                    reason = unknownChrom(p);
                }
            } catch (...) {
                reason = Err::BAD_REGION;
            }
            parts = {parts[0], where};  // kept in the recent places
            if (reason == Err::NONE) {
                if (p->mode != Manager::Show::SINGLE) { p->mode = Manager::Show::SINGLE; }
                if (p->regions.empty()) {
                    p->regions.push_back(rgn);
                    p->fetchRefSeq(p->regions.back());
                } else {
                    if (index < 0 || index >= (int)p->regions.size()) index = p->regionSelection = 0;
                    {
                        if (p->regions[index].chrom == rgn.chrom) {
                            rgn.markers = p->regions[index].markers;
                        }
                        {  // a new locus in the same column keeps the column's width
                            const float keepWidth = p->regions[index].widthWeight;
                            p->regions[index] = rgn;
                            p->regions[index].widthWeight = keepWidth;
                        }
                        p->fetchRefSeq(p->regions[index]);
                    }
                }
            } else {  // search all tracks for matching name, slow but ok for small tracks
                {
                    bool res = p->findNamedPlace(where, rgn, out);
                    toGenomeName(p, rgn.chrom);
                    if (res) {
                        reason = Err::NONE;
                        if (p->mode != Manager::Show::SINGLE) { p->mode = Manager::Show::SINGLE; }
                        if (p->regions.empty()) {
                            p->regions.push_back(rgn);
                            p->fetchRefSeq(p->regions.back());
                        } else {
                            if (index < 0 || index >= (int)p->regions.size()) index = p->regionSelection = 0;
                            {
                                {  // a new locus in the same column keeps the column's width
                                    const float keepWidth = p->regions[index].widthWeight;
                                    p->regions[index] = rgn;
                                    p->regions[index].widthWeight = keepWidth;
                                }
                                p->fetchRefSeq(p->regions[index]);
                            }
                        }
                    } else if (p->fai || !p->tracks.empty()) {
                        reason = notFound(p, where, out, false);
                    }
                }
            }
        }
        if (reason == Err::NONE) {
            refreshGw(p);
        }
        return reason;
    }

    Err grid(Plot* p, std::vector<std::string> parts) {
        p->redraw = true;
        if (parts.size() < 2) return Err::PARSE_INPUT;
        try {
            const Utils::Dims d = Utils::parseDimensions(parts[1]);
            if (d.x < 1 || d.y < 1 || (long long)d.x * d.y > 10000) return Err::PARSE_INPUT;
            p->opts.number = d;
        } catch (...) {
            return Err::PARSE_INPUT;
        }
        if (p->frameId >= 0) {
            p->processed = false;
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        return Err::NONE;
    }

    Err add_region(Plot* p, std::string& command, std::vector<std::string> parts, std::ostream& out) {
        p->redraw = true;
        if (parts.size() <= 1) {  // a second view of the active region
            const Utils::Region* view = activeRegion(p);
            if (!view) return Err::EMPTY_REGIONS;
            parts.push_back(view->chrom + ":" + std::to_string(view->start) + "-" + std::to_string(view->end));
        }
        if (parts.size() == 3 || parts.size() == 4) {  // 'add chr1 100 200' is one region
            std::string chrom = parts[1];
            toGenomeName(p, chrom);
            if (chromKnown(p, chrom) && std::isdigit((unsigned char)parts[2][0]) && parts[2].find(':') == std::string::npos) parts = {parts[0], argumentText(parts)};
        }
        std::vector<Utils::Region> new_regions;
        for (size_t i=1; i < parts.size(); ++i) {
            if (parts[i] == "mate") {
                out << "Did you mean to use the 'mate add' function instead?\n";
                break;
            }
            try {
                Place place = readPlace(p, parts[i]);
                widenToView(p, place);
                Utils::Region dummy_region = place.region;
                if (!chromKnown(p, dummy_region.chrom)) {
                    return unknownChrom(p);
                } else {
                    if (p->fai) dummy_region.chromLen = faidx_seq_len(p->fai, dummy_region.chrom.c_str());
                    new_regions.push_back(dummy_region);
                    p->fetchRefSeq(new_regions.back());
                }
                parts[i] = place.text();
            } catch (...) {
                return problem(out, "'" + parts[i] + "' is not a region, such as chr1:1-20000");
            }
        }
        command = "add " + argumentText(parts);
        // Append new region to tiled view
        if (p->mode == Manager::Show::TILED) {
            p->regions.clear();
            if (p->currentVarTrack->blockStart < (int)p->currentVarTrack->multiRegions.size()) {
                assert (!p->currentVarTrack->multiRegions[p->currentVarTrack->blockStart].empty());
                if (!p->currentVarTrack->multiRegions[p->currentVarTrack->blockStart][0].chrom.empty()) {
                    p->regions = p->currentVarTrack->multiRegions[p->currentVarTrack->blockStart];
                    p->fetchRefSeqs();
                }
            }
        }
        p->regions.insert(p->regions.end(), new_regions.begin(), new_regions.end());
        if (p->frameId >= 0) {
            p->processed = false;
            for (auto &cl: p->collections) {
                cl.resetDrawState();
            }
            p->imageCache.clear();
            p->imageCacheQueue.clear();
        }
        if (p->mode != Manager::Show::SINGLE) {
            p->mode = Manager::Show::SINGLE;
            refreshGw(p);
        }
        return Err::NONE;
    }

    Err snapshot(Plot* p, std::vector<std::string> parts, std::ostream& out) {
        p->redraw = false;
        if (parts.size() > 2) {
            return Err::TOO_MANY_OPTIONS;
        }
        std::string fname;
        const bool anyVariants = p->variantFileSelection >= 0 && p->variantFileSelection < (int)p->variantTracks.size();
        p->currentVarTrack = anyVariants ? &p->variantTracks[p->variantFileSelection] : nullptr;
        if (parts.size() == 1) {  // Choose filename automatically based on region
            if (p->mode == Manager::Show::SINGLE) {
                std::filesystem::path fname_path = Utils::makeFilenameFromRegions(p->regions);
#if defined(_WIN32) || defined(_WIN64)
                std::wstring ws = fname_path.filename().wstring();  // keep the path temporary's buffer alive
                std::string p(ws.begin(), ws.end());
                fname = p;
#else
                fname = fname_path.filename();
#endif
            } else if (p->currentVarTrack != nullptr) {
                fname = "index_" + std::to_string(p->currentVarTrack->blockStart) + "_" +
                        std::to_string(p->opts.number.x * p->opts.number.y) + ".png";
            }
        } else {
            std::string nameFormat = parts[1];
            // try and parse information from vcf record e.g. {pos}.png
            if (nameFormat.find('{') != std::string::npos && p->currentVarTrack != nullptr && p->currentVarTrack->type == HGW::TrackType::VCF && p->mode == Manager::Show::SINGLE) {
                // The variant open in the alignment view, else the tile under the mouse
                const int row = p->liveVariantIndex >= 0 ? p->liveVariantIndex
                              : p->mouseOverTileIndex >= 0 ? p->currentVarTrack->blockStart + p->mouseOverTileIndex : -1;
                if (row < 0 || row >= (int) p->currentVarTrack->multiLabels.size()) {
                    out << termcolor::red << "Error:" << termcolor::reset << " no variant is open to name the file from\n";
                    return Err::SILENT;
                }
                Utils::Label &lbl = p->currentVarTrack->multiLabels[row];
                p->currentVarTrack->vcf.variantString.clear();
                p->currentVarTrack->vcf.get_samples();
                std::vector<std::string> sample_names_copy = p->currentVarTrack->vcf.sample_names;
                p->currentVarTrack->vcf.printTargetRecord(lbl);
                std::string variantStringCopy = p->currentVarTrack->vcf.variantString;
                if (!variantStringCopy.empty() && variantStringCopy.back() == '\n') {
                    variantStringCopy.erase(variantStringCopy.length()-1);
                }
                std::vector<std::string> vcfCols = Utils::split(variantStringCopy, '\t');
                try {
                    Parse::parse_output_name_format(nameFormat, vcfCols, sample_names_copy, p->bam_paths, lbl.current(), out);
                } catch (...) {
                    return Err::PARSE_INPUT;
                }
            }
            fname = nameFormat;
            Utils::trim(fname);
        }
        std::filesystem::path outdir = p->opts.outdir;
        std::filesystem::path fname_path(fname);
        std::filesystem::path out_path = outdir / fname_path;
        if (!std::filesystem::exists(out_path.parent_path()) && !out_path.parent_path().empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " path not found " << out_path.parent_path() << std::endl;
            return Err::INVALID_PATH;
        } else {
            if (out_path.extension() == ".png") {
                if (!p->imageCacheQueue.empty()) {
                    sk_sp<SkImage> img = p->imageCacheQueue.back().second;
                    if (!p->insGaps.empty() || p->opts.centre_line) {  // as on screen: gaps opened, centre line
#if !defined(OLD_SKIA) || OLD_SKIA == 0
                        auto surface = SkSurfaces::Raster(SkImageInfo::MakeN32Premul(img->width(), img->height()));
#else
                        auto surface = SkSurface::MakeRasterN32Premul(img->width(), img->height());
#endif
                        if (surface) {
                            p->drawFrameWithGaps(surface->getCanvas(), img);
                            img = surface->makeImageSnapshot();
                        }
                    }
                    if (!Manager::imagePngToFile(img, out_path.string())) {
                        return problem(out, "could not write " + out_path.string());
                    }
                    Term::clearLine(out);
                    out << "\rSaved to " << out_path << std::endl;
                } else {
                    out << termcolor::red << "Error:" << termcolor::reset << " no image in image queue " << std::endl;
                }
#ifndef __EMSCRIPTEN__
            } else if (out_path.extension() == ".pdf" || out_path.extension() == ".svg") {
                std::string format_str = (out_path.extension() == ".pdf") ? "pdf" : "svg";

#if defined(_WIN32) || defined(_WIN64)
                const wchar_t* outp = out_path.c_str();
                std::wstring pw(outp);
                std::string outp_str(pw.begin(), pw.end());
                SkFILEWStream out_stream(outp_str.c_str());
#else
                SkFILEWStream out_stream(out_path.c_str());
#endif
                if (p->mode == Manager::TILED) {
                    out << termcolor::red << "Error:" << termcolor::reset << " file type not supported for tiled images, only .png is\n";
                    return Err::OPTION_NOT_SUPPORTED;
                }
                if (!out_stream.isValid()) return problem(out, "could not write " + out_path.string());
                for (auto &cl: p->collections) {
                    cl.resetDrawState();
                }
                // Drawn once, then again with any opened insertions and the centre line, as on screen
                SkPictureRecorder recorder;
                p->runDrawOnCanvas(recorder.beginRecording(SkRect::MakeWH(p->fb_width, p->fb_height)));
                sk_sp<SkPicture> picture = recorder.finishRecordingAsPicture();
                if (format_str == "pdf") {
                    SkDynamicMemoryWStream buffer;
                    auto pdfDocument = PdfExport::makeDocument(&buffer);
                    p->drawPictureWithGaps(pdfDocument->beginPage(p->fb_width, p->fb_height), picture);
                    pdfDocument->close();
                    if (!buffer.writeToStream(&out_stream)) return problem(out, "could not write " + out_path.string());
                } else {
                    std::unique_ptr<SkCanvas> svgCanvas = SkSVGCanvas::Make(SkRect::MakeWH(p->fb_width, p->fb_height), &out_stream);
                    if (svgCanvas) p->drawPictureWithGaps(svgCanvas.get(), picture);
                }
                for (auto &cl: p->collections) {
                    cl.resetDrawState();
                }
                out << "\rSaved to " << out_path << std::endl;
#endif
            } else {
                out << termcolor::red << "Error:" << termcolor::reset << " file type not supported (Need one of .png|.pdf|.svg) " << out_path.extension() << std::endl;
                return Err::OPTION_NOT_SUPPORTED;
            }
        }
        return Err::NONE;
    }

    Err online(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (p->regions.empty()) {
            return Err::EMPTY_REGIONS;
        }
        std::string genome_tag;
        if (p->opts.genome_tag.empty() && parts.size() >= 2) {
            genome_tag = parts[1];
        } else {
            genome_tag = p->opts.genome_tag;
        }
        Term::printOnlineLinks(p->tracks, p->regions[p->regionSelection], genome_tag, out);
        return Err::NONE;
    }

    Err write_bam(Plot* p, std::string& o_str, const std::vector< std::vector<size_t>>& targets, std::ostream& out) {
        if (p->headers.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " no alignment file is open\n";
            return Err::SILENT;
        }
        // headers holds one entry per BAM; use the first BAM that contributes reads
        size_t hdrIdx = 0;
        if (!targets.empty()) {
            for (size_t j = 0; j < targets.size() && j < p->headers.size(); ++j) {
                if (std::any_of(targets[j].begin(), targets[j].end(), [](size_t t) { return t != 0; })) {
                    hdrIdx = j;
                    break;
                }
            }
        }
        sam_hdr_t* hdr = p->headers[hdrIdx];
        std::string full_path = Parse::tilde_to_home(o_str);
        // Writing over a file that is being read would destroy it before its reads are copied
        for (const auto &open : p->bam_paths) {
            if (Utils::samePath(open, full_path)) {
                out << termcolor::red << "Error:" << termcolor::reset << " " << full_path << " is open here, save to another file name\n";
                return Err::SILENT;
            }
        }
        // Reads carry the number of their chromosome, so files can only be joined when they number them alike
        for (size_t j = 0; j < p->headers.size(); ++j) {
            const bool used = targets.empty() || std::any_of(targets[j].begin(), targets[j].end(), [](size_t t) { return t != 0; });
            if (!used || j == hdrIdx) continue;
            sam_hdr_t* other = p->headers[j];
            bool same = sam_hdr_nref(other) == sam_hdr_nref(hdr);
            for (int tid = 0; same && tid < sam_hdr_nref(hdr); ++tid) {
                same = std::strcmp(sam_hdr_tid2name(hdr, tid), sam_hdr_tid2name(other, tid)) == 0;
            }
            if (!same) {
                out << termcolor::red << "Error:" << termcolor::reset << " " << p->bam_paths[hdrIdx] << " and " << p->bam_paths[j]
                    << " list different chromosomes and can not be saved to one file. Save one at a time, e.g. 'save [0] out.bam'\n";
                return Err::SILENT;
            }
        }
        cram_fd* fc = nullptr;
        htsFile *h_out = nullptr;
        int res = 0;
        const char* outf = full_path.c_str();
        std::string idx_path;
        int min_shift = 0;
        out << "Creating new file: " << outf << "\n";
        h_out = hts_open(outf, Utils::endsWith(o_str, ".sam") ? "w" : Utils::endsWith(o_str, ".bam") ? "wb" : "wc");
        if (h_out == nullptr) {
            out << termcolor::red << "Error:" << termcolor::reset << " Could not open " << outf << " for writing\n";
            return Err::SILENT;
        }
        if (Utils::endsWith(o_str, ".sam")) {
            res = sam_hdr_write(h_out, hdr);
            if (res < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Failed to copy header\n";
                sam_close(h_out);
                return Err::SILENT;
            }
        } else if (Utils::endsWith(o_str, ".bam")) {
            res = hts_set_threads(h_out, p->opts.threads);
            res = sam_hdr_write(h_out, hdr);
            if (res < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Failed to copy header\n";
                sam_close(h_out);
                return Err::SILENT;
            }
            idx_path = full_path + ".bai";
        } else {
            fc = h_out->fp.cram;
            if (p->reference.empty() || hts_set_fai_filename(h_out, p->reference.c_str()) < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " writing CRAM needs a reference genome; choose a genome or open a FASTA file first\n";
                sam_close(h_out);
                return Err::SILENT;
            }
            cram_set_option(fc, CRAM_OPT_NTHREADS, p->opts.threads);
            res = sam_hdr_write(h_out, hdr);
            if (res < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Failed to copy header\n";
                sam_close(h_out);
                return Err::SILENT;
            }
            idx_path = full_path + ".crai";
            min_shift = 14;
        }
        // start index
        if (!idx_path.empty()) {
            res = sam_idx_init(h_out, hdr, min_shift, idx_path.c_str());
            if (res < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Failed to make index\n";
                idx_path.clear();
            }
        }

        // use region array from htlib
        std::vector<hts_itr_t *> region_iters;
        std::vector<htsFile *> file_ptrs;
        std::vector<int> bam_of;                          // the file each iterator reads
        std::vector<std::vector<int>> regions_of(p->bams.size());  // regions saved from each file
        for (size_t j=0; j < p->bams.size(); ++j) {
            sam_hdr_t* hdr_ptr = p->headers[j];
            hts_idx_t* index = p->indexes[j];
            std::vector<std::string> region_names;
            for (size_t i=0; i < p->regions.size(); ++i) {
                const auto &r = p->regions[i];
                if (!targets.empty() && !targets[j][i]) continue;
                const int tid = HGW::bamContigId(hdr_ptr, r.chrom);  // chr1 may be 1 in this file
                if (tid < 0) continue;
                region_names.push_back(std::string(sam_hdr_tid2name(hdr_ptr, tid)) + ":" + std::to_string(r.start) + "-" + std::to_string(r.end));
                regions_of[j].push_back((int)i);
            }
            if (region_names.empty()) {
                continue;
            }
            std::vector<char*> c_regions(region_names.size());
            for (size_t i=0; i < region_names.size(); ++i) {
                c_regions[i] = const_cast<char*>(region_names[i].c_str());
            }
            hts_itr_t *iter = sam_itr_regarray(index, hdr_ptr, &c_regions[0], c_regions.size());
            if (!iter) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not read the regions from " << p->bam_paths[j] << "\n";
                continue;
            }
            region_iters.push_back(iter);
            file_ptrs.push_back(p->bams[j]);
            bam_of.push_back((int)j);
        }

        struct qItem {
            Segs::Align align;
            htsFile* file_ptr;
            hts_itr_t* bam_iter;
            size_t from;
        };
        auto compare = [](qItem& a, qItem& b) -> bool {
            if (a.align.delegate->core.tid > b.align.delegate->core.tid) {
                return true;
            } else if (a.align.delegate->core.tid == b.align.delegate->core.tid) {
                return a.align.delegate->core.pos > b.align.delegate->core.pos;
            }
            return false;
        };
        // sort using a min-heap on (tid, pos); a plain vector heap so items can be moved out
        std::vector<qItem> pq;
        auto pushItem = [&pq, &compare](qItem &&item) {
            pq.push_back(std::move(item));
            std::push_heap(pq.begin(), pq.end(), compare);
        };
        for (size_t i=0; i < region_iters.size(); ++i) {
            bam1_t* a = bam_init1();
            if (sam_itr_next(file_ptrs[i], region_iters[i], a) >= 0) {
                Segs::Align alignment = Segs::Align(a);
                Segs::align_init(&alignment, 0, p->opts.soft_clip_threshold > 0);  // no need to parse mods/tags here
                pushItem({std::move(alignment), file_ptrs[i], region_iters[i], i});
            } else {
                bam_destroy1(a);
            }
        }
        // process queue and write to bam
        int count = 0;
        bool filter_reads = !p->filters.empty();
        bool family_filters = false;
        for (const auto& f : p->filters) {
            if (f.keepsReadFamily()) {
                family_filters = true;
                break;
            }
        }
        // Align copies duplicate the bam1_t and Align never frees it, so items are only ever moved
        // and each record is destroyed explicitly once written.
        auto popTop = [&pq, &compare]() -> qItem {
            std::pop_heap(pq.begin(), pq.end(), compare);
            qItem item = std::move(pq.back());
            pq.pop_back();
            return item;
        };
        // Read the next record of item's iterator into a fresh Align; re-queue it or free it.
        auto advance = [&pushItem](qItem &item, bam1_t *record) {
            if (sam_itr_next(item.file_ptr, item.bam_iter, record) >= 0) {
                item.align = Segs::Align(record);
                Segs::align_init(&item.align, 0, 1);
                pushItem(std::move(item));
            } else {
                bam_destroy1(record);
            }
        };
        bool failed = false;
        // A filter may apply to some files and regions only (e.g. 'filter mapq > 10 [0,1]'). A read is
        // written when it passes the filters of any saved region it overlaps, as it is then shown there
        const size_t nFilters = p->filters.size();
        // reads kept with their whole family, per filter, file and region
        std::vector<ankerl::unordered_dense::set<std::string>> families(family_filters ? nFilters * p->bams.size() * p->regions.size() : 0);
        auto familyAt = [&](size_t f, int bam, int rgn) -> ankerl::unordered_dense::set<std::string>& {
            return families[(f * p->bams.size() + (size_t)bam) * p->regions.size() + (size_t)rgn];
        };
        auto overlaps = [&](const Segs::Align &align, int bam, int rgn) {
            const auto &r = p->regions[(size_t)rgn];
            const bam1_t *b = align.delegate;
            return b->core.tid == HGW::bamContigId(p->headers[(size_t)bam], r.chrom) && b->core.pos < r.end && bam_endpos(b) >= r.start - 1;
        };
        auto passes = [&](const Segs::Align &align, int bam) {
            if (!filter_reads) return true;
            for (int rgn : regions_of[(size_t)bam]) {
                if (!overlaps(align, bam, rgn)) continue;
                bool good = true;
                for (size_t i = 0; good && i < nFilters; ++i) {
                    good = p->filters[i].keepsReadFamily() ? familyAt(i, bam, rgn).contains(bam_get_qname(align.delegate))
                                                           : p->filters[i].eval(align, hdr, bam, rgn);
                }
                if (good) return true;
            }
            return false;
        };
        auto write = [&](const Segs::Align &align) {
            if (sam_write1(h_out, hdr, align.delegate) < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Write alignment failed" << std::endl;
                failed = true;
                return;
            }
            count += 1;
        };
        if (filter_reads && family_filters) {
            std::vector<std::pair<Segs::Align, int>> buffered;  // with the file each came from
            while (!pq.empty()) {
                qItem item = popTop();
                buffered.emplace_back(std::move(item.align), bam_of[item.from]);
                advance(item, bam_init1());
            }
            for (size_t i = 0; i < nFilters; ++i) {
                if (!p->filters[i].keepsReadFamily()) continue;
                for (const auto& [align, bam] : buffered) {
                    for (int rgn : regions_of[(size_t)bam]) {
                        if (overlaps(align, bam, rgn) && p->filters[i].eval(align, hdr, bam, rgn)) {
                            familyAt(i, bam, rgn).emplace(bam_get_qname(align.delegate));
                        }
                    }
                }
            }
            for (const auto& [align, bam] : buffered) {
                if (passes(align, bam)) write(align);
                if (failed) break;
            }
            for (auto& item : buffered) {
                bam_destroy1(item.first.delegate);
                item.first.delegate = nullptr;
            }
        } else {
            while (!pq.empty()) {
                qItem item = popTop();
                if (passes(item.align, bam_of[item.from])) write(item.align);
                bam1_t *record = item.align.delegate;
                item.align.delegate = nullptr;
                if (failed) {
                    bam_destroy1(record);
                    break;
                }
                advance(item, record);
            }
        }
        // clean up
        for (size_t i=0; i < region_iters.size(); ++i) {
            bam_itr_destroy(region_iters[i]);
        }
        for (auto &item : pq) {
            bam_destroy1(item.align.delegate);
        }
        pq.clear();
        if (failed) {
            hts_close(h_out);
            return Err::UNKNOWN;
        }
        if (!idx_path.empty()) {
            res = sam_idx_save(h_out);
            if (res < 0) {
                out << termcolor::red << "Error:" << termcolor::reset << " Write index failed" << std::endl;
            }
        }
        if (hts_close(h_out) < 0) {
            out << termcolor::red << "Error:" << termcolor::reset << " Could not finish writing " << full_path << "\n";
            return Err::SILENT;
        }
        out << count << " alignments written\n";
        return Err::NONE;
    }

    Err save_command(Plot* p, std::string& command, std::vector<std::string> parts, std::ostream& out) {
        if (parts.size() == 1) {
            return Err::OPTION_NOT_UNDERSTOOD;
        }
        auto as_alignments = [](std::string &s) -> bool { return (Utils::endsWith(s, ".sam") || Utils::endsWith(s, ".bam") || Utils::endsWith(s, ".cram")); };
        std::vector< std::vector<size_t>> targets;
        int res = Parse::parse_indexing(command, p->bams.size(), p->regions.size(), targets, out);
        if (res < 0) {
            return Err::SILENT;
        }
        if (res) {
            Utils::trim(command);
            parts = Utils::split(command, ' ');
        }
        if (as_alignments(parts.back())) {
            if (parts.size() == 2) {
                const Err saved = write_bam(p, parts.back(), targets, out);
                if (saved != Err::NONE) return saved;
                out << "Saved alignments: " << parts.back() << std::endl;
            } else if (parts.size() == 3) {
                if (parts[1] == ">") {
                    const Err saved = write_bam(p, parts.back(), targets, out);
                    if (saved != Err::NONE) return saved;
                } else if (parts[1] == ">>") {
                    return Err::OPTION_NOT_SUPPORTED;
                } else {
                    return Err::OPTION_NOT_UNDERSTOOD;
                }
            } else {
                return Err::OPTION_NOT_UNDERSTOOD;
            }
        } else if (Utils::endsWith(command, ".png") || Utils::endsWith(command, ".pdf") || Utils::endsWith(command, ".svg")) {
            return snapshot(p, parts, out);
        } else if (Bundle::isBundle(parts.back())) {
            return export_bundle(p, command, parts, out);
        } else if (Utils::endsWith(parts.back(), ".ini")) {
            const std::string path = Parse::tilde_to_home(parts.back());
            p->saveSession(path);
            out << "Saved session: " << path << std::endl;
        } else if (Utils::endsWith(parts.back(), ".tsv") || (Utils::endsWith(parts.back(), ".txt"))) {
            const std::string previous = p->outLabelFile;
            p->setOutLabelFile(Parse::tilde_to_home(parts.back()));
            if (!p->saveLabels()) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not write " << parts.back() << "\n";
                p->setOutLabelFile(previous);
                return Err::SILENT;
            }
            out << "Output label file set as: " << parts.back() << std::endl;
        } else {
            if (parts.back() == "labels") {
                if (p->outLabelFile.empty()) {
                    out << termcolor::red << "Error:" << termcolor::reset << " no label file is set, use e.g. 'save labels.tsv'\n";
                    return Err::SILENT;
                }
                out << "Current label path is: " << p->outLabelFile << std::endl;
                return p->saveLabels() ? Err::NONE : Err::SILENT;
            }
            return Err::INVALID_PATH;
        }
        return Err::NONE;
    }

    Err load_file(Plot* p, std::vector<std::string> parts, std::ostream& out) {
        std::string filename;
        p->redraw = true;
        if (parts.size() < 2) {
            if (!p->showUIOverlay) return problem(out, "say what to open: a file or address");
            p->openDialogOpen = true;  // choose one
            return Err::SILENT;
        }
        filename = Parse::tilde_to_home(parts.back());
        bool maybe_online = Utils::isRemote(filename);
        if (Utils::startsWith(filename, "gs://")) {
            std::string err;
            if (!Utils::ensureGcsToken(err)) out << termcolor::yellow << "Warning:" << termcolor::reset << " " << err << "\n";
        }
        if (parts.size() == 3) {
            std::string ext = std::filesystem::path(filename).extension().string();
            if (!maybe_online && std::filesystem::is_directory(filename)) {
                out << termcolor::red << "Error:" << termcolor::reset << " This is a folder path, not a file\n";
                return Err::SILENT;
            }
            if (parts[1] == "ideogram") {
                if (!maybe_online && !std::filesystem::exists(filename)) {
                    std::string g = p->opts.genome_tag;
                    p->opts.genome_tag = parts.back();
                    bool success = p->loadIdeogramTag();
                    p->opts.genome_tag = g;
                    if (success) {
                        refreshGw(p);
                        return Err::NONE;
                    } else {
                        return Err::INVALID_PATH;
                    }
                }
                // UCSC/IGV cytoband files: .bed, .txt, optionally gzipped
                std::string stem = (ext == ".gz") ? std::filesystem::path(filename).stem().extension().string() : ext;
                if (stem != ".bed" && stem != ".txt") {
                    out << termcolor::red << "Error:" << termcolor::reset << " Ideograms must be .bed or .txt (optionally .gz)\n";
                    return Err::SILENT;
                }
                try {
                    p->addIdeogram(filename);
                } catch (...) {
                    p->ideogram.clear();
                    p->ideogram_path.clear();
                    out << termcolor::red << "Error:" << termcolor::reset << " could not read ideogram " << filename << "\n";
                    return Err::SILENT;
                }
                refreshGw(p);
                return Err::NONE;
            } else if (parts[1] == "track") {
                if (!maybe_online && !std::filesystem::exists(filename)) {
                    return Err::INVALID_PATH;
                }
                if (ext == ".bam" || ext == ".cram") {
                    out << termcolor::red << "Error:" << termcolor::reset << " Bam/cram can not be loaded as a track\n";
                    return Err::SILENT;
                } else {
                    if (!p->addTrack(filename, true, true, true)) {
                        out << termcolor::red << "Error:" << termcolor::reset << " could not open " << parts.back() << "\n";
                        return Err::SILENT;
                    }
                    refreshGw(p);
                    return Err::NONE;
                }

            } else if (parts[1] == "tiled") {
                if (!maybe_online && !std::filesystem::exists(filename)) {
                    return Err::INVALID_PATH;
                }
                if (ext == ".vcf" || ext == ".gz" || ext == ".bcf" || ext == ".bed") {
                    if (!p->addTrack(filename, true, false, false)) {
                        out << termcolor::red << "Error:" << termcolor::reset << " could not open " << parts.back() << " as tiles\n";
                        return Err::SILENT;
                    }
                    refreshGw(p);
                    return Err::NONE;
                } else {
                    out << termcolor::red << "Error:" << termcolor::reset << " Image tiling only supported for .vcf|.vcf.gz|.bcf|.bed|.bed.gz file extensions\n";
                    return Err::SILENT;
                }
            } else if (parts[1] == "bam" || parts[1] == "cram") {
                if (!maybe_online && !std::filesystem::exists(filename)) {
                    return Err::INVALID_PATH;
                }
                if (!p->addTrack(filename, true, p->opts.vcf_as_tracks, p->opts.bed_as_tracks)) {
                    out << termcolor::red << "Error:" << termcolor::reset << " could not open " << parts.back() << "\n";
                    return Err::SILENT;
                }
                refreshGw(p);
                return Err::NONE;
            } else if (parts[1] == "genome") {
                p->loadGenome(filename, out);
                refreshGw(p);
                return Err::NONE;
            } else if (parts[1] == "labels") {
                if (!maybe_online && !std::filesystem::exists(filename)) {
                    return Err::INVALID_PATH;
                }
                try {
                    p->loadLabels(filename);
                } catch (const std::exception &e) {
                    out << termcolor::red << "Error:" << termcolor::reset << " " << e.what() << "\n";
                    return Err::SILENT;
                }
                refreshGw(p);
                return Err::NONE;
            } else if (parts[1] == "session") {
                if (maybe_online || std::filesystem::exists(filename)) {
                    try {
                        p->openSession(filename);
                    } catch (const std::exception &e) {
                        out << termcolor::red << "Error:" << termcolor::reset << " " << e.what() << "\n";
                        return Err::SILENT;
                    }
                    refreshGw(p);
                    return Err::NONE;
                } else {
                    return Err::INVALID_PATH;
                }
            } else {
                return Err::OPTION_NOT_UNDERSTOOD;
            }
        } else if (parts.size() != 2) {
            return Err::OPTION_NOT_UNDERSTOOD;
        }
        if (!maybe_online && !std::filesystem::exists(parts.back())) {
            if (parts.back() == "labels") {
                out << "Current label path is: " << p->outLabelFile << std::endl;
                refreshGw(p);
                return Err::NONE;
            } else if (parts.back() == "genome") {
                out << "Current genome path is: " << p->reference << std::endl;
                refreshGw(p);
                return Err::NONE;
            } else if (parts.back() == "ideogram") {
                out << "Current ideogram path is: " << p->ideogram_path << std::endl;
                refreshGw(p);
                return Err::NONE;
            } else if (parts.back() == "session") {
                out << "Current session path is: " << p->opts.session_file << std::endl;
                refreshGw(p);
                return Err::NONE;
            } else {
                p->redraw = true;
                return Err::INVALID_PATH;
            }
        }
        // Auto-detect FASTA reference genomes by extension and route to loadGenome().
        if (Utils::isReferencePath(filename)) {
            p->loadGenome(filename, out);
        } else if (!p->addTrack(filename, true, p->opts.vcf_as_tracks, p->opts.bed_as_tracks)) {
            out << termcolor::red << "Error:" << termcolor::reset << " could not open " << parts.back() << "\n";
            return Err::SILENT;
        } else {
            p->rememberRecent("recent-files", filename);
        }
        refreshGw(p);
        return Err::NONE;
    }

    Err build_index(Plot* p, std::vector<std::string> parts, std::ostream& out) {
#ifdef __EMSCRIPTEN__
        return problem(out, "the web version of GW cannot make an index");
#else
        if (parts.size() != 2) return problem(out, "say which file to index: build-index reads.bam");
        const std::string path = Parse::tilde_to_home(parts[1]);
        std::error_code ec;
        if (Utils::isRemote(path)) return problem(out, Index::whyNone(path));
        if (!std::filesystem::is_regular_file(path, ec)) return problem(out, path + " was not found");
        if (!Index::missing(path)) {
            return problem(out, path + (Index::outOfDate(path).empty() ? " already has an index, or needs none"
                                                                       : " already has an index. Delete the old one first to make a new one"));
        }
        const std::string why = Index::obstacle(path);
        if (!why.empty()) return problem(out, why);
        if (!p->indexing.canAsk) {  // no window to show the progress in
            const std::string error = Index::build(path, p->opts.threads, [](float) { return true; });
            return error.empty() ? Err::SILENT : problem(out, error);
        }
        auto& files = p->indexing.files;
        if (std::none_of(files.begin(), files.end(), [&](const auto& f) { return f.path == path; })) files.push_back({path, true, true});
        p->indexing.agreed = true;
        return Err::SILENT;
#endif
    }

    Err search_for_feature(Plot* p, std::string& command, Utils::Region& rgn, std::ostream& out) {
        p->redraw = true;
        if (!p->findNamedPlace(command, rgn, out)) {
            return Err::FEATURE_NOT_IN_TRACKS;
        }
        toGenomeName(p, rgn.chrom);
        if (p->mode != Manager::Show::SINGLE) { p->mode = Manager::Show::SINGLE; }
        if (p->regions.empty()) {
            p->regions.push_back(rgn);
            p->fetchRefSeq(p->regions.back());
        } else if (p->regionSelection < (int)p->regions.size()) {
            {  // a new locus in the same column keeps the column's width
                const float keepWidth = p->regions[p->regionSelection].widthWeight;
                p->regions[p->regionSelection] = rgn;
                p->regions[p->regionSelection].widthWeight = keepWidth;
            }
            p->fetchRefSeq(p->regions[p->regionSelection]);
        }
        return Err::NONE;
    }

    // Letters to add, drop, change or swap to make one word from another
    static int editDistance(const std::string& a, const std::string& b) {
        std::vector<std::vector<int>> d(a.size() + 1, std::vector<int>(b.size() + 1));
        for (size_t i = 0; i <= a.size(); ++i) {
            for (size_t j = 0; j <= b.size(); ++j) {
                if (i == 0 || j == 0) { d[i][j] = (int)(i + j); continue; }
                d[i][j] = std::min({d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] != b[j - 1])});
                if (i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1]) d[i][j] = std::min(d[i][j], d[i - 2][j - 2] + 1);
            }
        }
        return d[a.size()][b.size()];
    }

    static std::string similarCommand(const std::string& typed) {
        const std::string word = lowerCase(typed.substr(0, typed.find(' ')));
        if (word.size() < 3) return "";
        std::string best;
        int least = word.size() < 5 ? 2 : 3;
        for (const std::string& name : commandNames()) {
            if (name.size() < 3) continue;
            const int d = editDistance(word, name);
            if (d < least || (d == least && !best.empty() && name < best)) { least = d; best = name; }
        }
        return best;
    }

    static Err notFound(Plot* p, const std::string& text, std::ostream& out, bool command) {
        const bool place = text.find(':') != std::string::npos || Utils::startsWith(text, "chr") || std::isdigit((unsigned char)text[0]);
        const std::string similar = place || !command ? "" : similarCommand(text);
        if (!similar.empty()) return problem(out, "'" + text.substr(0, text.find(' ')) + "' is not a command or feature. Did you mean '" + similar + "'?");
        if (!p->fai && place) return unknownChrom(p);
        if (!place) {
            problem(out, "'" + text + (command ? "' is not a command, place or feature; 'help' lists the commands" : "' is not a place or feature here"));
            if (p->fai && text.find(' ') == std::string::npos && p->geneAssembly().empty()) out << Manager::noGeneNames << "\n";
            return Err::SILENT;
        }
        problem(out, "'" + text + "' is not a place in this genome, or a feature");
        const int n = faidx_nseq(p->fai);
        out << "Chromosomes: ";
        for (int i = 0; i < std::min(n, 26); ++i) out << (i ? ", " : "") << faidx_iseq(p->fai, i);
        out << (n > 26 ? " ...\n" : "\n");
        return Err::SILENT;
    }

    Err infer_region_or_feature(Plot* p, std::string& command, const std::vector<std::string>& parts, std::ostream& out) {
        Utils::Region rgn;
        Err reason = Err::NONE;
        try {
            Place place = readPlace(p, command);
            widenToView(p, place);
            rgn = place.region;
            if (place.relative) command = place.text();
        } catch (...) {
            p->redraw = true;
            reason = Err::BAD_REGION;
        }
        if (reason == Err::NONE) {
            if (!chromKnown(p, rgn.chrom)) {
                reason = search_for_feature(p, command, rgn, out);
                if (reason == Err::FEATURE_NOT_IN_TRACKS) {
                    p->redraw = true;
                    return notFound(p, command, out, true);
                }
            }
            if (p->mode != Manager::Show::SINGLE) { p->mode = Manager::Show::SINGLE; }
            if (p->regions.empty()) {
                p->regions.push_back(rgn);
                p->fetchRefSeq(p->regions.back());
                if (p->fai != nullptr) {
                    p->regions.back().chromLen = faidx_seq_len(p->fai, p->regions.back().chrom.c_str());
                }
            } else {
                Utils::Region &old = p->regions[p->regionSelection];
                if (old.chrom == rgn.chrom) {
                    rgn.markers = old.markers;
                    rgn.sortOption = old.sortOption;
                    rgn.sortPos = old.sortPos;
                    rgn.refBaseAtPos = old.refBaseAtPos;
                }
                {  // a new locus in the same column keeps the column's width
                    const float keepWidth = p->regions[p->regionSelection].widthWeight;
                    p->regions[p->regionSelection] = rgn;
                    p->regions[p->regionSelection].widthWeight = keepWidth;
                }
                p->fetchRefSeq(p->regions[p->regionSelection]);
                if (p->fai != nullptr) {
                    p->regions[p->regionSelection].chromLen = faidx_seq_len(p->fai, p->regions[p->regionSelection].chrom.c_str());
                }
            }
        } else {  // search all tracks for matching name, slow but ok for small tracks
            reason = search_for_feature(p, command, rgn, out);
            if (reason == Err::FEATURE_NOT_IN_TRACKS) reason = notFound(p, command, out, true);
        }
        if (reason == Err::NONE && p->frameId >= 0) {
            p->processed = false;
            p->imageCache.clear();
            p->redraw = true;
            p->imageCacheQueue.clear();
        }
        return reason;
    }

    int colourFromName(const std::string& name) {
#define P(paint) {#paint, Themes::GwPaint::paint}
        static const std::unordered_map<std::string, int> paints = {
            P(bgPaint), P(bgMenu), P(fcNormal), P(fcDel), P(fcDup), P(fcInvF), P(fcInvR), P(fcTra),
            P(fcIns), P(fcSoftClip), P(fcA), P(fcT), P(fcC), P(fcG), P(fcN), P(fcCoverage), P(fcTrack),
            P(fcNormal0), P(fcDel0), P(fcDup0), P(fcInvF0), P(fcInvR0), P(fcTra0), P(fcSoftClip0),
            P(fcBigWig), P(mate_fc), P(mate_fc0), P(ecMateUnmapped), P(ecSplit), P(ecSelected), P(lcJoins),
            P(lcCoverage), P(lcLightJoins), P(lcGTFJoins), P(lcLabel), P(lcBright), P(lcGap), P(tcDel),
            P(tcIns), P(tcLabels), P(tcBackground), P(fcMarkers), P(fcRoi), P(fcSelectedBase),
            P(fcSelectedCodon), P(lcSelectedBase), P(lcCodonTick), P(fc5mc), P(fc5hmc), P(fcOther),
            P(fcUnmod), P(fcDelDot), P(fcAccent),
        };
#undef P
        auto it = paints.find(name);
        return it == paints.end() ? -1 : it->second;
    }

    // A colour as typed: a common name, #RRGGBB, #RRGGBBAA, or 'R G B' or 'A R G B'. Alpha is left alone if not given
    static bool parseColour(const std::vector<std::string>& words, int& alpha, int& red, int& green, int& blue) {
        static const std::unordered_map<std::string, uint32_t> names = {
            {"black", 0x000000}, {"white", 0xffffff}, {"grey", 0x808080}, {"gray", 0x808080}, {"silver", 0xc0c0c0},
            {"red", 0xff0000}, {"green", 0x008000}, {"lime", 0x00ff00}, {"blue", 0x0000ff}, {"yellow", 0xffff00},
            {"orange", 0xffa500}, {"gold", 0xffd700}, {"brown", 0xa52a2a}, {"pink", 0xffc0cb}, {"magenta", 0xff00ff},
            {"purple", 0x800080}, {"violet", 0xee82ee}, {"cyan", 0x00ffff}, {"teal", 0x008080}, {"navy", 0x000080}};
        auto setRGB = [&](uint32_t rgb) { red = (int)(rgb >> 16 & 0xff); green = (int)(rgb >> 8 & 0xff); blue = (int)(rgb & 0xff); };
        if (words.size() == 1) {
            const auto named = names.find(lowerCase(words[0]));
            if (named != names.end()) {
                setRGB(named->second);
                return true;
            }
            const std::string hex = words[0].substr(1);
            if (words[0][0] != '#' || (hex.size() != 6 && hex.size() != 8) || hex.find_first_not_of("0123456789abcdefABCDEF") != std::string::npos) return false;
            const uint32_t v = (uint32_t)std::stoul(hex, nullptr, 16);
            setRGB(hex.size() == 8 ? v >> 8 : v);
            if (hex.size() == 8) alpha = (int)(v & 0xff);
            return true;
        }
        if (words.size() != 3 && words.size() != 4) return false;
        std::vector<int> v;
        for (const auto& w : words) {
            int n = 0;
            if (!wholeNumber(w, 0, n) || n > 255) return false;
            v.push_back(n);
        }
        if (v.size() == 4) alpha = v[0];
        red = v[v.size() - 3];
        green = v[v.size() - 2];
        blue = v[v.size() - 1];
        return true;
    }

    Err update_colour(Plot* p, std::string& command, std::vector<std::string> parts, std::ostream& out) {
        p->redraw = true;
        int alpha = 255, red = 0, green = 0, blue = 0;
        const int known = parts.size() > 1 ? colourFromName(parts[1]) : -1;
        if (known >= 0) p->opts.theme.getPaintARGB(known, alpha, red, green, blue);  // keeps its alpha if none is given
        if (parts.size() < 2 || !parseColour(std::vector<std::string>(parts.begin() + 2, parts.end()), alpha, red, green, blue)) {
            return problem(out, "usage 'colour NAME red', 'colour NAME #ff0000' or 'colour NAME 255 0 0', from 0 to 255, with alpha first if there are four");
        }
        refreshKeepingOrder(p);
        Themes::GwPaint e{};
        std::string &c = parts[1];
        const int named = colourFromName(c);
        if (named >= 0) e = (Themes::GwPaint)named;
        // Modifications have a paint for each level of certainty
        if (c == "fc5mc") {
            e = Themes::GwPaint::fc5mc;
            alpha = 63;
            for (size_t i=0; i < 4; ++i) {
                p->opts.theme.ModPaints[0][i].setARGB(alpha, red, green, blue);
                alpha += 64;
            }
        }
        else if (c == "fc5hmc") {
            e = Themes::GwPaint::fc5hmc;
            alpha = 63;
            for (size_t i=0; i < 4; ++i) {
                p->opts.theme.ModPaints[1][i].setARGB(alpha, red, green, blue);
                alpha += 64;
            }
        }
        else if (c == "fcOther") {
            e = Themes::GwPaint::fcOther;
            alpha = 63;
            for (size_t i=0; i < 4; ++i) {
                p->opts.theme.ModPaints[2][i].setARGB(alpha, red, green, blue);
                alpha += 64;
            }
        }
        else if (c == "fcUnmod") {
            e = Themes::GwPaint::fcUnmod;
            alpha = 63;
            for (size_t i=0; i < 4; ++i) {
                p->opts.theme.ModPaints[3][i].setARGB(alpha, red, green, blue);
                alpha += 64;
            }
        }
        else if (Utils::startsWith(c, "track") && c != "track") {
            c.erase(0, 5);
            int ind = 0;
            try {
                ind = std::stoi(c);
            } catch (...) {
                out << termcolor::red << "Error:" << termcolor::reset << " track index not understood\n";
                return Err::SILENT;
            }
            if (ind < 0 || ind >= (int)p->tracks.size()) {
                out << termcolor::red << "Error:" << termcolor::reset << " track index out of range\n";
                return Err::SILENT;
            }
            SkPaint new_paint;
            new_paint.setARGB(alpha, red, green, blue);
            p->tracks[ind].setPaint(new_paint);
            refreshKeepingOrder(p);
            return Err::NONE;
        }
        else if (named < 0) {
            return problem(out, "there is no colour called '" + c + "'; 'help colour' lists them");
        }
        p->opts.theme.setPaintARGB(e, alpha, red, green, blue);
        Themes::applyImGuiTheme(p->opts.theme);  // the menus take their colours from the theme

        return Err::NONE;
    }

    Err add_roi(Plot* p, std::string& command, std::vector<std::string> parts, std::ostream& out) {
        p->redraw = true;
        if (p->regions.empty()) {
            return Err::SILENT;
        }
        std::string com = command;
        Utils::TrackBlock b;
        b.line = command;
        b.strand = 0;
        Utils::Region& rgn = p->regions[p->regionSelection];
        if (command == "roi") { // use active region as roi
            b.chrom = rgn.chrom;
            b.start = rgn.start;
            b.end = rgn.end;
            b.name = rgn.toString();
        } else {
            bool good = false;
            int s_idx = 4;
            try {
                const Place place = readPlace(p, parts[1]);
                const Utils::Region& r = place.region;
                // A number alone is taken for a position only in the region in view: it may start a name
                const bool here = !place.single || (r.start >= rgn.start && r.start <= rgn.end);
                if (here && (r.chrom == rgn.chrom || (parts[1].find(':') != std::string::npos && chromKnown(p, r.chrom)))) {
                    b.chrom = r.chrom;
                    b.start = r.start;
                    b.end = r.end;
                    good = true;
                    s_idx += (int)parts[1].size();
                }
            } catch (...) {
            }
            if (!good) {
                b.chrom = rgn.chrom;
                b.start = rgn.start;
                b.end = rgn.end;
            }
            com.erase(0, s_idx);
            // An optional colour last: #RRGGBB or #RRGGBBAA
            Utils::trim(com);
            const size_t hash = com.rfind('#');
            if (hash != std::string::npos && (hash == 0 || com[hash - 1] == ' ')) {
                const std::string hex = com.substr(hash + 1);
                const bool isHex = (hex.size() == 6 || hex.size() == 8) &&
                                   std::all_of(hex.begin(), hex.end(), [](unsigned char c) { return std::isxdigit(c); });
                if (isHex) {
                    const uint32_t v = (uint32_t)std::stoul(hex, nullptr, 16);
                    const uint32_t a = hex.size() == 8 ? (v & 0xFF) : SkColorGetA(p->opts.theme.fcRoi.getColor());
                    const uint32_t rgb = hex.size() == 8 ? (v >> 8) : v;
                    b.colour = (a << 24) | rgb;
                    if (b.colour == 0) b.colour = 1u;  // fully clear black still counts as set
                    com.erase(hash);
                    Utils::trim(com);
                }
            }
            b.name = com;
        }
        bool added = false;
        for (auto& t : p->tracks) {
            if (t.kind == HGW::FType::ROI) {
                t.allBlocks[b.chrom].add(b.start, b.end, b);
                t.allBlocks[b.chrom].index();
                added = true;
                break;
            }
        }
        if (!added) {
            p->tracks.emplace_back() = HGW::GwTrack();
            p->tracks.back().kind = HGW::FType::ROI;
            p->tracks.back().name = "ROI";  // no file name to fall back on; keeps the data label clickable
            p->tracks.back().add_to_dict = true;
            p->tracks.back().allBlocks[b.chrom].add(b.start, b.end, b);
            p->tracks.back().allBlocks[b.chrom].index();
            p->tracks.back().faceColour = p->opts.theme.fcRoi;
        }
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    // remove-roi <chrom:start-end>  → remove a region of interest added with the roi command
    // 'remove-roi' alone removes the one nearest the centre line
    Err remove_roi(Plot* p, std::string& command, std::vector<std::string> parts, std::ostream& out) {
        Utils::Region r;
        if (parts.size() < 2) {
            const Utils::Region* view = activeRegion(p);
            if (!view) return Err::EMPTY_REGIONS;
            bool any = false;
            std::pair<int, int> best, d;
            for (const auto& t : p->tracks) {
                if (t.kind != HGW::FType::ROI) continue;
                for (const auto& chrom : t.allBlocks) {
                    for (const auto& b : chrom.second.data) {
                        if (!distanceFromCentre(*view, b.chrom, b.start, b.end, d) || (any && !(d < best))) continue;
                        any = true;
                        best = d;
                        r.chrom = b.chrom;
                        r.start = b.start;
                        r.end = b.end;
                    }
                }
            }
            if (!any) return problem(out, "there is no region of interest in view");
        } else {
            try {
                r = readPlace(p, argumentText(parts)).region;
            } catch (...) {
                return problem(out, "'" + argumentText(parts) + "' is not a region, such as chr1:15000-20000");
            }
        }
        const std::string where = r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end);
        command = "remove-roi " + where;
        bool removed = false;
        for (auto& t : p->tracks) {
            if (t.kind != HGW::FType::ROI || t.allBlocks.find(r.chrom) == t.allBlocks.end()) {
                continue;
            }
            auto& si = t.allBlocks[r.chrom];
            std::vector<Utils::TrackBlock> keep;
            for (size_t i = 0; i < si.data.size(); ++i) {
                if (si.starts[i] == r.start && si.ends[i] == r.end) {
                    removed = true;
                } else {
                    keep.push_back(si.data[i]);
                }
            }
            si.clear();
            for (auto& b : keep) {
                si.add(b.start, b.end, b);
            }
            si.index();
        }
        if (!removed) return problem(out, "there is no region of interest at " + where);
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        return Err::NONE;
    }

    Err clear_roi(Plot* p) {
        p->tracks.erase(std::remove_if(p->tracks.begin(), p->tracks.end(),
                                       [](const HGW::GwTrack& t) { return t.kind == HGW::FType::ROI; }),
                        p->tracks.end());
        p->tracksLayoutDirty = true;
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    // remove-filter <expression>  → drop one active filter, leaving the others and the view in place
    // 'remove-filter' alone drops the last one added
    Err remove_filter(Plot* p, std::string& command, std::ostream& out) {
        std::string str = command;
        str.erase(0, 14);
        Utils::trim(str);
        if (p->filters.empty()) return problem(out, "there are no filters");
        if (str.empty()) {
            command = "remove-filter " + p->filters.back().filter_str;
            p->filters.pop_back();
        } else {
            str = Parse::Parser(out).spaced(str);
            const size_t before = p->filters.size();
            p->filters.erase(std::remove_if(p->filters.begin(), p->filters.end(),
                                            [&](const Parse::Parser& f) { return f.filter_str == str; }),
                             p->filters.end());
            if (p->filters.size() == before) return problem(out, "there is no filter '" + str + "'");
        }
        p->redraw = true;
        if (p->frameId >= 0) {
            p->imageCache.clear();
            p->imageCacheQueue.clear();
            p->processed = false;
            for (auto& cl : p->collections) {
                cl.resetDrawState();
            }
        }
        return Err::NONE;
    }

    // move-track <from> <to>  → reorder the tabix tracks
    Err move_track(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() != 3) return problem(out, "usage 'move-track FROM TO', each a name or a number; 'name' lists them");
        DataRef first, second;
        if (!findData(p, parts[1], "t", true, first, out) || !findData(p, parts[2], "t", true, second, out)) return Err::SILENT;
        const int from = first.index, to = second.index;
        if (from == to) {
            return Err::NONE;
        }
        HGW::GwTrack moving = std::move(p->tracks[from]);
        p->tracks.erase(p->tracks.begin() + from);
        p->tracks.insert(p->tracks.begin() + to, std::move(moving));
        p->tracksLayoutDirty = true;
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        return Err::NONE;
    }

    // move-bam <from> <to>  → reorder the alignment files
    Err move_bam(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (p->bam_paths.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " no BAM loaded\n";
            return Err::NONE;
        }
        if (parts.size() != 3) return problem(out, "usage 'move-bam FROM TO', each a name or a number; 'name' lists them");
        DataRef first, second;
        if (!findData(p, parts[1], "b", true, first, out) || !findData(p, parts[2], "b", true, second, out)) return Err::SILENT;
        const int from = first.index, to = second.index;
        if (from == to) {
            return Err::NONE;
        }
        auto moveAt = [from, to](auto& v) {
            auto moving = std::move(*(v.begin() + from));
            v.erase(v.begin() + from);
            v.insert(v.begin() + to, std::move(moving));
        };
        moveAt(p->bams);
        moveAt(p->headers);
        moveAt(p->indexes);
        moveAt(p->bam_paths);
        // Intron tracks point at a bam by index; shift the pointer along with its bam
        for (auto& trk : p->tracks) {
            if (trk.kind != HGW::FType::INTRON || trk.bamIndex < 0) continue;
            int& k = trk.bamIndex;
            if (k == from) k = to;
            else if (from < k && k <= to) --k;
            else if (to <= k && k < from) ++k;
        }
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        return Err::NONE;
    }
    // :introns <bamIdx>  → toggle intron track for the given bam
    // :introns sashimi|bars <bamIdx>  → draw that bam's intron track as Sashimi arcs, or as bars
    Err add_introns(Plot* p, std::string& /*command*/, const std::vector<std::string>& parts, std::ostream& out) {
        if (p->bam_paths.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " no BAM loaded\n";
            return Err::NONE;
        }
        int bamIdx = 0;
        int style = -1;  // -1 toggle the track, 0 bars, 1 sashimi
        size_t idxArg = 1;
        if (parts.size() >= 2 && (parts[1] == "sashimi" || parts[1] == "bars")) {
            style = parts[1] == "sashimi" ? 1 : 0;
            idxArg = 2;
        }
        if (parts.size() > idxArg) {
            try {
                bamIdx = std::stoi(parts[idxArg]);
            } catch (...) {
                return Err::PARSE_INPUT;
            }
        }
        if (bamIdx < 0 || bamIdx >= (int)p->bam_paths.size()) {
            out << termcolor::red << "Error:" << termcolor::reset
                << " bam index " << bamIdx << " out of range (0.."
                << p->bam_paths.size() - 1 << ")\n";
            return Err::NONE;
        }
        // A style change keeps (or makes) the track; otherwise an existing track is removed
        for (auto it = p->tracks.begin(); it != p->tracks.end(); ++it) {
            if (it->kind == HGW::FType::INTRON && it->bamIndex == bamIdx) {
                if (style >= 0) {
                    it->sashimi = style == 1;
                    refreshKeepingOrder(p);
                    return Err::NONE;
                }
                if (p->undo) p->undo->keepTrack(*it);
                p->tracks.erase(it);
                refreshKeepingOrder(p);
                return Err::NONE;
            }
        }
        p->tracks.emplace_back() = HGW::GwTrack();
        auto& trk = p->tracks.back();
        trk.kind = HGW::FType::INTRON;
        trk.add_to_dict = false;
        trk.bamIndex = bamIdx;
        trk.name = std::string("introns:") + std::filesystem::path(p->bam_paths[bamIdx]).filename().string();
        trk.path = trk.name;  // non-empty so the track isn't confused with a file-less ROI
        trk.faceColour = p->opts.theme.fcRoi;
        trk.sashimi = style == 1;
        p->redraw = true;
        refreshKeepingOrder(p);
        return Err::NONE;
    }

    // Return the fraction of the plot taken up by a track
    static double trackFractionOf(Plot* p, const HGW::GwTrack& trk, double drawingArea) {
        if (trk.height_fraction > 0.0) {
            return trk.height_fraction;
        }
        if (drawingArea > 0 && trk.px_height > 0) {
            return trk.px_height / drawingArea;
        }
        return p->tracks.empty() ? 0.0 : (p->opts.tab_track_height / (double)p->tracks.size());
    }

    // GwTrack::name is only populated for introns tracks; file-backed tracks carry
    // just a path. Fall back to the filename if no name.
    static std::string trackLabel(const HGW::GwTrack& trk) {
        if (!trk.name.empty()) {
            return trk.name;
        }
        if (!trk.path.empty()) {
            return std::filesystem::path(trk.path).filename().string();
        }
        return std::string();
    }

    static void redrawLabels(Plot* p) {
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        for (auto &cl : p->collections) {
            cl.resetDrawState();
        }
    }

    // 'name' lists the data labels; 'name bam1 Father (NA12891)' or 'name track0 Genes'
    // sets one. The name is the rest of the line, spaces included; no name restores the
    // file name. Alignment names belong to the file, so they survive adding panes.
    Err name_data(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1) {
            for (int i = 0; i < (int) p->bam_paths.size(); ++i) {
                out << "bam" << i << "    " << p->bamLabel(i) << "\n";
            }
            for (int i = 0; i < (int) p->tracks.size(); ++i) {
                out << "track" << i << "  " << trackLabel(p->tracks[i]) << "\n";
            }
            if (p->bam_paths.empty() && p->tracks.empty()) {
                out << "No alignments or tracks are open\n";
            }
            return Err::NONE;
        }
        const std::string& target = parts[1];
        DataRef data;
        if (!findData(p, target, "bt", true, data, out)) return Err::SILENT;
        const bool isBam = data.kind == 'b';
        const int index = data.index;
        // Everything after the target, as typed
        size_t pos = command.find(target, command.find(parts[0]) + parts[0].size()) + target.size();
        std::string label = pos < command.size() ? command.substr(pos) : "";
        const auto first = label.find_first_not_of(" \t");
        label = first == std::string::npos ? "" : label.substr(first, label.find_last_not_of(" \t") - first + 1);
        if (label.size() > 200) {
            out << termcolor::red << "Error:" << termcolor::reset << " names are limited to 200 characters\n";
            return Err::SILENT;
        }
        if (isBam) {
            if (label.empty()) p->bam_labels.erase(p->bam_paths[index]);
            else p->bam_labels[p->bam_paths[index]] = label;
        } else {
            p->tracks[index].name = label;  // empty falls back to the file name
        }
        if (!label.empty()) p->opts.data_labels = true;  // a name is only useful if it is shown
        redrawLabels(p);
        return Err::NONE;
    }

    // 'hide' lists what is hidden; 'hide bam0 track1' hides them, and 'unhide bam0' shows one
    // again. 'unhide' alone (or 'unhide all') shows everything.
    Err hide_data(Plot* p, const std::vector<std::string>& parts, std::ostream& out, bool hide) {
        const std::string verb = hide ? "hide" : "unhide";
        if (!hide && (parts.size() == 1 || (parts.size() == 2 && parts[1] == "all"))) {
            bool any = false;
            for (int i = 0; i < (int) p->bam_paths.size(); ++i) {
                if (p->bamHidden(i)) { p->setBamHidden(i, false); any = true; }
            }
            for (int i = 0; i < (int) p->tracks.size(); ++i) {
                if (p->tracks[i].hidden) { p->setTrackHidden(i, false); any = true; }
            }
            if (!any) {
                out << "Nothing is hidden\n";
                return Err::SILENT;
            }
            return Err::NONE;
        }
        if (parts.size() == 1) {
            bool any = false;
            for (int i = 0; i < (int) p->bam_paths.size(); ++i) {
                if (!p->bamHidden(i)) continue;
                out << "bam" << i << "    " << p->bamLabel(i) << "\n";
                any = true;
            }
            for (int i = 0; i < (int) p->tracks.size(); ++i) {
                if (!p->tracks[i].hidden) continue;
                out << "track" << i << "  " << trackLabel(p->tracks[i]) << "\n";
                any = true;
            }
            if (!any) out << "Nothing is hidden\n";
            return Err::SILENT;
        }
        std::vector<std::pair<bool, int>> targets;  // is a bam, index. All are checked before any changes
        DataRef data;
        std::ostringstream quiet;
        if (parts.size() > 2 && findData(p, argumentText(parts), "bt", false, data, quiet)) {  // one name with spaces
            targets.emplace_back(data.kind == 'b', data.index);
        } else {
            for (size_t k = 1; k < parts.size(); ++k) {
                if (!findData(p, parts[k], "bt", true, data, out)) return Err::SILENT;
                targets.emplace_back(data.kind == 'b', data.index);
            }
        }
        for (const auto& t : targets) {
            if (t.first) p->setBamHidden(t.second, hide);
            else p->setTrackHidden(t.second, hide);
        }
        return Err::NONE;
    }

    // 'font-size 20' enlarges labels, the ruler and feature names, e.g. for a projector
    Err font_size(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1) {
            out << "Font size is " << p->opts.font_size << (p->opts.system_font_size ? " (from the system)" : "") << "\n";
            return Err::NONE;
        }
        int size = 0;
        try {
            size_t used = 0;
            size = std::stoi(parts[1], &used);
            if (used != parts[1].size()) size = 0;
        } catch (...) {}
        const bool automatic = parts.size() == 2 && parts[1] == "auto";
        if (automatic) size = p->systemFontSize();
        if (parts.size() != 2 || size < 6 || size > 48) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'font-size <6-48>' or 'font-size auto'\n";
            return Err::SILENT;
        }
        p->opts.system_font_size = automatic;
        p->opts.font_size = size;
        p->fonts.setTypeface(p->opts.font_str, p->opts.font_size);
        p->fonts.setOverlayHeight(p->monitorScale);
        p->setScaling();
        p->tracksLayoutDirty = true;
        redrawLabels(p);
        return Err::NONE;
    }

    // 'tiles' switches between the tiled variant view and the normal view;
    // 'tiles on' / 'tiles off' choose one. Tiles come from 'load tiled FILE'.
    Err tiles(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() > 2 || (parts.size() == 2 && parts[1] != "on" && parts[1] != "off")) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'tiles', 'tiles on' or 'tiles off'\n";
            return Err::SILENT;
        }
        if (p->variantTracks.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " no tiled file is open (use 'load tiled FILE')\n";
            return Err::SILENT;
        }
        const bool tiled = p->mode == Manager::Show::TILED;
        if (parts.size() == 2 && (parts[1] == "on") == tiled) return Err::NONE;
        // Asked for by name, as with the Variants window's tile view button: tiles are shown at
        // any grid size, including 1x1
        p->tileViewPinned = !tiled;
        if (!p->toggleCurrentVariantTiledView()) {
            p->tileViewPinned = false;
            out << termcolor::red << "Error:" << termcolor::reset << " the tiled file has no variants to show\n";
            return Err::SILENT;
        }
        return Err::NONE;
    }

    // 'ideogram' lists ideograms; 'ideogram hg38' (an assembly), 'ideogram FILE|URL' (cytoband
    // .bed/.txt), 'ideogram auto' (match the reference's chromosome lengths) or 'ideogram off'
    Err ideogram_command(Plot* p, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1) {
            out << "Current ideogram: " << (p->ideogram.empty() ? "none" : (p->ideogram_path.empty() ? "embedded" : p->ideogram_path)) << "\n";
            out << "Built in:";
            for (const auto& s : Ideo::embeddedIdeograms()) out << " " << s.assembly;
#ifndef __EMSCRIPTEN__
            out << "\nOnline:  ";
            for (const auto& s : Ideo::onlineIdeograms()) out << " " << s.assembly;
#endif
            out << "\nUsage: ideogram <assembly|file|auto|off>\n";
            return Err::NONE;
        }
        if (parts.size() != 2) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'ideogram <assembly|file|auto|off>'\n";
            return Err::SILENT;
        }
        const std::string arg = parts[1];
        const std::string source = Ideo::ideogramForAssembly(arg);
        if (arg == "off") {
            p->ideogram.clear();
            p->ideogram_path.clear();
        } else if (arg == "auto") {
            const std::string assembly = p->matchIdeogramToReference();
            if (assembly.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " no built-in ideogram matches the reference's chromosome lengths\n";
                return Err::SILENT;
            }
            p->loadIdeogramForAssembly(assembly);
        } else if (!source.empty()) {
#ifdef __EMSCRIPTEN__
            if (Utils::startsWith(source, "http")) {
                out << termcolor::red << "Error:" << termcolor::reset << " the browser version has only the built-in ideograms (use 'ideogram' to list them)\n";
                return Err::SILENT;
            }
#endif
            p->loadIdeogramForAssembly(arg);
            if (p->ideogram.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not load the " << arg << " ideogram\n";
                return Err::SILENT;
            }
        } else {
            std::vector<std::string> loadParts = {"load", "ideogram", arg};
            return load_file(p, loadParts, out);
        }
        p->redraw = true;
        p->processed = false;
        return Err::NONE;
    }

    // track-labels                      list the label fields of each track
    // track-labels <index|name>         list the fields the track offers
    // track-labels <index|name> <fields|auto>   e.g. track-labels 0 INFO:SVTYPE,INFO:SVLEN
    // The track named by a command argument. -1, with the error written to out, when it is not clear
    static int findTrackArg(Plot* p, const std::string& target, std::ostream& out) {
        DataRef data;
        return findData(p, target, "t", true, data, out) ? data.index : -1;
    }

    // track-scroll                          list whether each track fits or scrolls
    // track-scroll <index|name>             switch between fit and scroll
    // track-scroll <index|name> fit|scroll
    Err set_track_scroll(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            if (p->tracks.empty()) out << "No tracks loaded\n";
            for (size_t i = 0; i < p->tracks.size(); ++i)
                out << "track" << i << "  " << trackLabel(p->tracks[i]) << "  " << (p->tracks[i].scrollRows ? "scroll" : "fit") << "\n";
            return Err::NONE;
        }
        const int idx = findTrackArg(p, parts[1], out);
        if (idx < 0) return Err::NONE;
        HGW::GwTrack& trk = p->tracks[idx];
        bool scroll = !trk.scrollRows;
        if (parts.size() > 2) {
            if (parts[2] == "scroll" || parts[2] == "on") scroll = true;
            else if (parts[2] == "fit" || parts[2] == "off") scroll = false;
            else {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'fit' or 'scroll'\n";
                return Err::NONE;
            }
        }
        trk.scrollRows = scroll;
        trk.scrollPx = 0;
        p->redraw = true;
        return Err::NONE;
    }

    // track-scale                              list the scale of each signal track
    // track-scale <index|name|all>             show one
    // track-scale <index|name|all> auto|regions|shared|MAX|MIN MAX
    Err set_track_scale(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        std::vector<int> wanted;
        const bool all = parts.size() < 2 || parts[1] == "all";
        if (all) {
            for (int i = 0; i < (int)p->tracks.size(); ++i) if (p->tracks[i].isSignal()) wanted.push_back(i);
            if (wanted.empty()) return problem(out, "no signal tracks (bigWig or bedGraph) are open");
        } else {
            const int idx = findTrackArg(p, parts[1], out);
            if (idx < 0) return Err::SILENT;
            if (!p->tracks[idx].isSignal()) return problem(out, "only bigWig and bedGraph tracks have a scale");
            wanted.push_back(idx);
        }
        if (parts.size() < 3) {
            for (const int i : wanted) out << "track" << i << "  " << trackLabel(p->tracks[i]) << "  " << p->tracks[i].scaleText() << "\n";
            return Err::SILENT;
        }
        std::string text;
        for (size_t i = 2; i < parts.size(); ++i) text += (i > 2 ? " " : "") + parts[i];
        for (const int i : wanted) {
            if (!p->tracks[i].setScale(text)) {
                return problem(out, "expected 'auto', 'regions', 'shared', the top of the scale, or the bottom then the top, such as '-5 5'");
            }
        }
        p->imageCache.clear();  // tiles are drawn with the tracks
        p->redraw = true;
        return Err::NONE;
    }

    Err set_track_labels(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            if (p->tracks.empty()) out << "No tracks loaded\n";
            for (size_t i = 0; i < p->tracks.size(); ++i) {
                HGW::GwTrack& trk = p->tracks[i];
                out << "track" << i << "  " << trackLabel(trk) << "  ";
                if (!trk.supportsLabelFields()) out << "-\n";
                else out << (trk.resolveLabelFields() ? trk.labelFields : std::string("auto")) << "\n";
            }
            return Err::NONE;
        }
        const int idx = findTrackArg(p, parts[1], out);
        if (idx < 0) return Err::NONE;
        HGW::GwTrack& trk = p->tracks[idx];
        if (!trk.supportsLabelFields()) {
            out << termcolor::red << "Error:" << termcolor::reset << " label fields can be set for VCF/BCF, GFF3, GTF and bigBed tracks\n";
            return Err::NONE;
        }
        if (parts.size() == 2) {
            out << trackLabel(trk) << "  " << (trk.resolveLabelFields() ? trk.labelFields : std::string("auto")) << "\n";
            for (auto& f : trk.availableLabelFields()) {
                out << "    " << f.first;
                if (!f.second.empty()) out << "  " << f.second;
                out << "\n";
            }
            return Err::NONE;
        }
        std::string spec;  // fields may be separated by spaces as well as commas
        for (size_t i = 2; i < parts.size(); ++i) {
            if (!spec.empty()) spec += ',';
            spec += parts[i];
        }
        trk.setLabelFields(spec);
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        return Err::NONE;
    }

    static void regionWidthUsage(std::ostream& out) {
        out << "Usage:\n"
            << "    region-width                     list region widths\n"
            << "    region-width <index> <frac>      give one region a fraction of the width (0.05-0.95)\n"
            << "    region-width <w0>,<w1>,...       relative widths, one per region e.g. 2,1,1\n"
            << "    region-width equal               make all regions the same width\n";
    }

    Err set_region_width(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        const size_t n = p->regions.size();
        if (n == 0) {
            out << "No regions open\n";
            return Err::NONE;
        }
        double total = 0;
        for (const auto& rgn : p->regions) total += Plot::regionWeight(rgn);
        if (parts.size() < 2) {
            out << "Index  Fraction  Width(px)  Region\n";
            for (size_t i = 0; i < n; ++i) {
                out << std::setw(5) << std::left << i << "  "
                    << std::setw(8) << std::fixed << std::setprecision(3)
                    << Plot::regionWeight(p->regions[i]) / total << "  "
                    << std::setw(9) << (int)p->regionW((int)i) << "  "
                    << p->regions[i].toString() << "\n";
            }
            out << std::defaultfloat;
            return Err::NONE;
        }
        if (n < 2) {
            out << "Only one region is open; it uses the full width\n";
            return Err::NONE;
        }
        std::string arg = parts[1];
        std::transform(arg.begin(), arg.end(), arg.begin(), [](unsigned char c){ return std::tolower(c); });
        if (arg == "equal" || arg == "reset") {
            p->setRegionWidths({});
            return Err::NONE;
        }
        if (parts.size() == 2) {  // a comma-separated list of relative widths
            std::vector<float> weights;
            for (const auto& item : Utils::split(parts[1], ',')) {
                try {
                    size_t used = 0;
                    const float w = std::stof(item, &used);
                    if (used != item.size() || !std::isfinite(w) || w <= 0) throw std::invalid_argument(item);
                    weights.push_back(w);
                } catch (...) {
                    out << termcolor::red << "Error:" << termcolor::reset << " '" << item
                        << "' is not a positive number\n";
                    regionWidthUsage(out);
                    return Err::SILENT;
                }
            }
            if (weights.size() != n) {
                out << termcolor::red << "Error:" << termcolor::reset << " " << weights.size()
                    << " widths given for " << n << " regions\n";
                regionWidthUsage(out);
                return Err::SILENT;
            }
            p->setRegionWidths(weights);
            return Err::NONE;
        }
        int index;
        double frac;
        try {
            size_t used = 0;
            index = std::stoi(parts[1], &used);
            if (used != parts[1].size()) throw std::invalid_argument(parts[1]);
            frac = std::stod(parts[2], &used);
            if (used != parts[2].size() || !std::isfinite(frac)) throw std::invalid_argument(parts[2]);
        } catch (...) {
            regionWidthUsage(out);
            return Err::SILENT;
        }
        if (index < 0 || index >= (int)n) {
            out << termcolor::red << "Error:" << termcolor::reset << " region index must be 0-" << n - 1 << "\n";
            return Err::SILENT;
        }
        const double clamped = std::clamp(frac, 0.05, 0.95);
        if (clamped != frac) out << "Clamped region fraction to " << clamped << "\n";
        // The others share the rest of the width in their current proportions
        const double others = total - Plot::regionWeight(p->regions[index]);
        std::vector<float> weights(n);
        for (size_t i = 0; i < n; ++i) {
            weights[i] = (int)i == index ? (float)clamped
                                         : (float)((1.0 - clamped) * Plot::regionWeight(p->regions[i]) / others);
        }
        p->setRegionWidths(weights);
        return Err::NONE;
    }

    static void bamHeightUsage(std::ostream& out) {
        out << "Usage:\n"
            << "    bam-height                       list alignment pane heights\n"
            << "    bam-height <index> <frac>        give one file a fraction of the alignment area (0.05-0.95)\n"
            << "    bam-height <w0>,<w1>,...         relative heights, one per file e.g. 2,1\n"
            << "    bam-height equal                 make all panes the same height\n";
    }

    // 'bam-fit' lists files; 'bam-fit 0' switches bam0 between fit and scroll; 'bam-fit 0 fit'
    // or 'bam-fit all scroll' set it. Index or 'bamN' both work.
    Err set_bam_fit(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        const int n = (int)p->bams.size();
        if (n == 0) {
            out << "No alignment files open\n";
            return Err::NONE;
        }
        if (parts.size() < 2) {
            for (int i = 0; i < n; ++i)
                out << "bam" << i << "  " << p->bamLabel(i) << "  " << (p->bamFit(i) ? "fit" : "scroll") << "\n";
            return Err::NONE;
        }
        std::string target = parts[1];
        std::transform(target.begin(), target.end(), target.begin(), [](unsigned char c){ return std::tolower(c); });
        int first = 0, last = n - 1;
        if (target != "all") {
            if (target.rfind("bam", 0) == 0) target = target.substr(3);
            try {
                size_t used = 0;
                first = last = std::stoi(target, &used);
                if (used != target.size()) throw std::invalid_argument(target);
            } catch (...) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a file index, bamN or 'all'\n";
                return Err::SILENT;
            }
            if (first < 0 || first >= n) {
                out << termcolor::red << "Error:" << termcolor::reset << " file index must be 0-" << n - 1 << "\n";
                return Err::SILENT;
            }
        }
        int mode = -1;  // -1 switches each file
        if (parts.size() > 2) {
            if (parts[2] == "fit" || parts[2] == "on") mode = 1;
            else if (parts[2] == "scroll" || parts[2] == "off") mode = 0;
            else {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'fit' or 'scroll'\n";
                return Err::SILENT;
            }
        }
        for (int i = first; i <= last; ++i) p->setBamFit(i, mode < 0 ? !p->bamFit(i) : mode == 1);
        if (p->opts.tlen_yscale)
            out << "Note: fit applies once the insert-size layout (tlen-y) is off\n";
        return Err::NONE;
    }

    // expand-ins [chrom:pos | pos | clear]: open an insertion as a gap in the view, or close it
    Err expand_insertion(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            if (p->expandedIns.empty()) out << "No insertions expanded\n";
            for (const auto &e : p->expandedIns) out << e.chrom << ":" << e.pos << "\n";
            return Err::NONE;
        }
        std::string arg = parts[1];
        if (arg == "clear" || arg == "off" || arg == "none") {
            p->expandedIns.clear();
            for (auto &cl : p->collections) cl.resetDrawState();
            p->imageCacheQueue.clear();
            p->redraw = true;
            return Err::NONE;
        }
        arg.erase(std::remove(arg.begin(), arg.end(), ','), arg.end());
        std::string chrom;
        const size_t colon = arg.rfind(':');
        if (colon != std::string::npos) {
            chrom = arg.substr(0, colon);
            arg = arg.substr(colon + 1);
        } else if (!p->regions.empty()) {
            const int r = (p->regionSelection >= 0 && p->regionSelection < (int)p->regions.size()) ? p->regionSelection : 0;
            chrom = p->regions[r].chrom;
        }
        int pos;
        try {
            size_t used = 0;
            pos = std::stoi(arg, &used);
            if (used != arg.size() || chrom.empty()) throw std::invalid_argument(arg);
        } catch (...) {
            out << termcolor::red << "Error:" << termcolor::reset << " expected chrom:pos, pos or 'clear'\n";
            return Err::SILENT;
        }
        p->toggleExpandedInsertion(chrom, pos);  // the view shows it; no message, as clicks run this too
        return Err::NONE;
    }

    Err set_centre_line(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        bool on = !p->opts.centre_line;
        if (parts.size() > 1) {
            if (parts[1] == "on" || parts[1] == "true" || parts[1] == "1") on = true;
            else if (parts[1] == "off" || parts[1] == "false" || parts[1] == "0") on = false;
            else {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'on' or 'off'\n";
                return Err::SILENT;
            }
        }
        // For this session only: startup commands (e.g. the web demo's) must not change the saved
        // setting. The display menu's tick box saves it as well
        p->opts.centre_line = on;
        p->redraw = true;
        return Err::NONE;
    }

    // max-view [size | off]: beyond this region length, show sampled coverage and no reads
    // pangenome [on|off]; pangenome <vcf.gz | url> | default; pangenome hap <name> | none;
    // pangenome support [on|off]: count the loaded reads on each bubble's alleles;
    // pangenome graph on|off|only: the graph under the haplotype rows, or without them;
    // pangenome variants on|off: the haplotype rows; without them, the graph;
    // pangenome colour differences|type: what stands out in the rows and the graph;
    // pangenome paths all|haplotypes: in a phased BAM, every path or each haplotype's;
    // pangenome alleles <n>; pangenome haplotypes <n>: rows for up to so many, without HP tags
    Err pangenome_command(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        auto& s = Menu::PangenomeView::state();
        Menu::PangenomeView::loadOptions(p);  // a command goes over what was kept, for this run
        const std::string sub = parts.size() > 1 ? parts[1] : "";
        if (sub.empty() || sub == "on" || sub == "off") {
            p->pangenomeOpen = sub.empty() ? !p->pangenomeOpen : sub == "on";
        } else if (sub == "hap") {
            if (parts.size() < 3) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a haplotype e.g. 'pangenome hap HG00438#1', or 'pangenome hap none'\n";
                return Err::SILENT;
            }
            s.hap = -1;
            s.hapWanted.clear();
            if (parts[2] != "none") {
                s.hapWanted = parts[2];
                if (s.source && !s.job) {
                    for (size_t h = 0; h < s.source->haplotypes.size(); ++h)
                        if (s.source->haplotypes[h] == parts[2] || s.source->haplotypes[h] == parts[2] + "#1") { s.hap = (int)h; s.hapWanted.clear(); break; }
                }
            }
            p->pangenomeOpen = true;
        } else if (sub == "haplotypes") {
            int n = 0;
            try { n = std::stoi(parts.at(2)); } catch (...) {}
            if (n < 2 || n > SampleHaplotypes::mostHaps) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a number from 2 to " << SampleHaplotypes::mostHaps << " e.g. 'pangenome haplotypes 4'\n";
                return Err::SILENT;
            }
            s.maxHaps = n;
            p->pangenomeOpen = true;
        } else if (sub == "support") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (!v.empty() && v != "on" && v != "off") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome support on' or 'off'\n";
                return Err::SILENT;
            }
            s.showSupport = v.empty() ? !s.showSupport : v == "on";
            p->pangenomeOpen = true;
        } else if (sub == "paths") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (v != "all" && v != "haplotypes") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome paths all' or 'haplotypes'\n";
                return Err::SILENT;
            }
            s.allPaths = v == "all";
            p->pangenomeOpen = true;
        } else if (sub == "min-support") {
            try {
                s.minSupport = parts.at(2) == "auto" ? 0 : std::clamp(std::stoi(parts.at(2)), 1, 20);
            } catch (...) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a number or 'auto' e.g. 'pangenome min-support 2'\n";
                return Err::SILENT;
            }
            p->pangenomeOpen = true;
        } else if (sub == "graph") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (!v.empty() && v != "on" && v != "off" && v != "only") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome graph on', 'off' or 'only'\n";
                return Err::SILENT;
            }
            s.showGraph = v.empty() ? !s.showGraph : v != "off";
            s.showRows = v != "only";
            p->pangenomeOpen = true;
        } else if (sub == "variants") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (!v.empty() && v != "on" && v != "off") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome variants on' or 'off'\n";
                return Err::SILENT;
            }
            s.showRows = v.empty() ? !s.showRows : v == "on";
            if (!s.showRows) s.showGraph = true;
            p->pangenomeOpen = true;
        } else if (sub == "colour" || sub == "color") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (v != "differences" && v != "type" && v != "shared") {  // 'shared': what 'type' was called
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome colour differences' or 'type'\n";
                return Err::SILENT;
            }
            s.colourDiffs = v == "differences";
            p->pangenomeOpen = true;
        } else if (sub == "align") {
            s.alignWanted = s.showGraph = true;
            p->pangenomeOpen = true;
        } else if (sub == "next" || sub == "prev") {
            s.stepWanted = sub == "next" ? 1 : -1;
            p->pangenomeOpen = true;
        } else if (sub == "options") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (!v.empty() && v != "on" && v != "off") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome options on' or 'off'\n";
                return Err::SILENT;
            }
            s.showOptions = v.empty() ? !s.showOptions : v == "on";
            p->pangenomeOpen = true;
        } else if (sub == "dock") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (!v.empty() && v != "on" && v != "off") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome dock on' or 'off'\n";
                return Err::SILENT;
            }
            p->pangenomeDocked = v.empty() ? !(p->pangenomeOpen && p->pangenomeDocked) : v == "on";
            p->pangenomePathsDocked = p->pangenomeDocked;
            p->pangenomeOpen = true;
        } else if (sub == "ends") {
            const std::string v = parts.size() > 2 ? parts[2] : "";
            if (v != "one" && v != "both") {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'pangenome ends one' or 'both'\n";
                return Err::SILENT;
            }
            s.bothEnds = v == "both";
            p->pangenomeOpen = true;
        } else if (sub == "alleles") {
            try {
                s.maxAlleles = std::clamp(std::stoi(parts.at(2)), 1, 12);
            } catch (...) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a number e.g. 'pangenome alleles 4'\n";
                return Err::SILENT;
            }
            p->pangenomeOpen = true;
        } else {
            s.requested = sub == "default" ? "" : sub;
            Menu::PangenomeView::reset();
            p->pangenomeOpen = true;
        }
        p->redraw = true;
        return Err::NONE;
    }

    // circos [on|off]; circos chroms chr1,chr2 | all | main | autosomes | variants | default;
    // dock [on|off]: docks or floats Tools, Variants, Circos and the info popups, as the
    // 'dock_windows' setting does, for this session only
    Err dock_command(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        bool on = !p->labelTableDocked;
        if (parts.size() > 1) {
            std::string v = parts[1];
            std::transform(v.begin(), v.end(), v.begin(), [](unsigned char c) { return std::tolower(c); });
            if (v == "on" || v == "true" || v == "1") on = true;
            else if (v == "off" || v == "false" || v == "0") on = false;
            else {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'on' or 'off'\n";
                return Err::SILENT;
            }
        }
        p->setAllDocked(on);
        p->redraw = true;
        return Err::NONE;
    }

    // circos clusters on | off | size (kb unless given, e.g. 500kb, 2mb); circos coverage on|off
    Err circos_command(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        auto& s = Menu::Circos::state();
        auto lower = [](std::string v) {
            std::transform(v.begin(), v.end(), v.begin(), [](unsigned char c) { return std::tolower(c); });
            return v;
        };
        auto onOff = [&](const std::string& v, bool& flag) {
            const std::string l = lower(v);
            if (l == "on" || l == "true" || l == "1") { flag = true; return true; }
            if (l == "off" || l == "false" || l == "0") { flag = false; return true; }
            return false;
        };
        auto open = [&]() {
            if (p->variantTracks.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " the Circos plot needs a variant file; open one with 'load'\n";
                return false;
            }
            p->labelTableDialogOpen = true;  // the plot docks under the Variants table
            p->circosOpen = true;
            return true;
        };
        const std::string sub = parts.size() > 1 ? lower(parts[1]) : "";
        if (sub.empty() || sub == "on" || sub == "off") {
            const bool want = sub.empty() ? !p->circosOpen : sub == "on";
            if (want) { if (!open()) return Err::SILENT; }
            else p->circosOpen = false;
        } else if (sub == "chroms" || sub == "chromosomes") {
            if (parts.size() < 3) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected chromosomes e.g. 'circos chroms chr1,chr2' or 'circos chroms all'\n";
                return Err::SILENT;
            }
            std::vector<std::string> choice;
            for (size_t i = 2; i < parts.size(); ++i)
                for (const auto& n : Utils::split(parts[i], ','))
                    if (!n.empty()) choice.push_back(n);
            if (choice.size() == 1) {
                const std::string l = lower(choice[0]);
                if (l == "default") choice.clear();
                else if (l == "all" || l == "main" || l == "autosomes" || l == "variants") choice[0] = l;
            }
            Menu::Circos::chooseChromosomes(choice);
            if (!p->circosOpen && !open()) return Err::SILENT;
        } else if (sub == "clusters" || sub == "cluster") {
            if (parts.size() < 3) {
                s.clusters = !s.clusters;
            } else if (!onOff(parts[2], s.clusters)) {
                // A size: kb unless a unit is given
                std::string v = lower(parts[2]);
                v.erase(std::remove(v.begin(), v.end(), ','), v.end());
                double mult = 1e3;
                auto ends = [&](const std::string& u) { return v.size() > u.size() && v.compare(v.size() - u.size(), u.size(), u) == 0; };
                if (ends("kb")) { v.resize(v.size() - 2); }
                else if (ends("mb")) { mult = 1e6; v.resize(v.size() - 2); }
                else if (ends("bp")) { mult = 1; v.resize(v.size() - 2); }
                else if (ends("k")) { v.pop_back(); }
                else if (ends("m")) { mult = 1e6; v.pop_back(); }
                double d = -1;
                try { size_t used = 0; d = std::stod(v, &used); if (used != v.size()) d = -1; } catch (...) {}
                if (d <= 0) {
                    out << termcolor::red << "Error:" << termcolor::reset << " expected on, off or a size such as 500kb or 2mb\n";
                    return Err::SILENT;
                }
                s.clusterKb = (int)std::clamp(d * mult / 1e3 + 0.5, 1.0, 1000000.0);
                s.clusters = true;
            }
            if (!p->circosOpen && !open()) return Err::SILENT;
        } else if (sub == "coverage") {
            if (parts.size() < 3) s.showCoverage = !s.showCoverage;
            else if (!onOff(parts[2], s.showCoverage)) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected 'circos coverage on' or 'off'\n";
                return Err::SILENT;
            }
            if (!p->circosOpen && !open()) return Err::SILENT;
        } else {
            out << termcolor::red << "Error:" << termcolor::reset << " expected on, off, chroms, clusters or coverage. See 'man circos'\n";
            return Err::SILENT;
        }
        p->redraw = true;
        return Err::NONE;
    }

    Err set_max_view(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() < 2) {
            if (p->opts.max_view <= 0) out << "max-view is off\n";
            else out << "max-view " << p->opts.max_view << " bp\n";
            return Err::NONE;
        }
        std::string v = parts[1];
        std::transform(v.begin(), v.end(), v.begin(), [](unsigned char c){ return std::tolower(c); });
        v.erase(std::remove(v.begin(), v.end(), ','), v.end());
        long long bp = 0;
        if (v != "off" && v != "none") {
            double mult = 1;
            if (v.size() > 2 && (v.substr(v.size() - 2) == "mb" || v.substr(v.size() - 2) == "kb" || v.substr(v.size() - 2) == "gb")) {
                mult = v[v.size() - 2] == 'k' ? 1e3 : v[v.size() - 2] == 'm' ? 1e6 : 1e9;
                v.resize(v.size() - 2);
            } else if (v.size() > 1 && (v.back() == 'k' || v.back() == 'm' || v.back() == 'g')) {
                mult = v.back() == 'k' ? 1e3 : v.back() == 'm' ? 1e6 : 1e9;
                v.pop_back();
            } else if (v.size() > 2 && v.substr(v.size() - 2) == "bp") {
                v.resize(v.size() - 2);
            }
            try {
                size_t used = 0;
                const double d = std::stod(v, &used);
                if (used != v.size() || d < 0) throw std::invalid_argument(v);
                bp = (long long)(d * mult);
            } catch (...) {
                out << termcolor::red << "Error:" << termcolor::reset << " expected a size such as 10mb, or 'off'\n";
                return Err::SILENT;
            }
        }
        p->opts.max_view = (int)std::min<long long>(bp, 2000000000LL);
        p->opts.myIni["view_thresholds"]["max_view"] = std::to_string(p->opts.max_view);
        p->processed = false;
        p->imageCacheQueue.clear();
        p->redraw = true;
        return Err::NONE;
    }

    Err set_bam_height(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        const int n = (int)p->bams.size();
        if (n == 0) {
            out << "No alignment files open\n";
            return Err::NONE;
        }
        double total = 0;
        for (int i = 0; i < n; ++i) if (!p->bamHidden(i)) total += p->bamHeightWeight(i);
        if (parts.size() < 2) {
            out << "Index  Fraction  Height(px)  File\n";
            for (int i = 0, slot = -1; i < n; ++i) {
                out << std::setw(5) << std::left << i << "  ";
                if (p->bamHidden(i)) {
                    out << std::setw(8) << "hidden" << "  " << std::setw(10) << "-" << "  ";
                } else {
                    ++slot;
                    out << std::setw(8) << std::fixed << std::setprecision(3) << p->bamHeightWeight(i) / total << "  " << std::setw(10);
                    if ((size_t)slot < p->panes.size()) out << (int)(p->panes[slot].covH + p->panes[slot].readH) << "  ";
                    else out << "-" << "  ";  // not drawn yet
                }
                out << p->bamLabel(i) << "\n";
            }
            out << std::defaultfloat;
            return Err::NONE;
        }
        std::string arg = parts[1];
        std::transform(arg.begin(), arg.end(), arg.begin(), [](unsigned char c){ return std::tolower(c); });
        if (arg == "equal" || arg == "reset") {
            p->setBamHeights({});
            return Err::NONE;
        }
        if (parts.size() == 2) {  // a comma-separated list of relative heights
            std::vector<float> weights;
            for (const auto& item : Utils::split(parts[1], ',')) {
                try {
                    size_t used = 0;
                    const float w = std::stof(item, &used);
                    if (used != item.size() || !std::isfinite(w) || w <= 0) throw std::invalid_argument(item);
                    weights.push_back(w);
                } catch (...) {
                    out << termcolor::red << "Error:" << termcolor::reset << " '" << item
                        << "' is not a positive number\n";
                    bamHeightUsage(out);
                    return Err::SILENT;
                }
            }
            if ((int)weights.size() != n) {
                out << termcolor::red << "Error:" << termcolor::reset << " " << weights.size()
                    << " heights given for " << n << " alignment files\n";
                bamHeightUsage(out);
                return Err::SILENT;
            }
            p->setBamHeights(weights);
            return Err::NONE;
        }
        int index;
        double frac;
        try {
            size_t used = 0;
            index = std::stoi(parts[1], &used);
            if (used != parts[1].size()) throw std::invalid_argument(parts[1]);
            frac = std::stod(parts[2], &used);
            if (used != parts[2].size() || !std::isfinite(frac)) throw std::invalid_argument(parts[2]);
        } catch (...) {
            bamHeightUsage(out);
            return Err::SILENT;
        }
        if (index < 0 || index >= n) {
            out << termcolor::red << "Error:" << termcolor::reset << " file index must be 0-" << n - 1 << "\n";
            return Err::SILENT;
        }
        if (p->bamHidden(index)) {
            out << termcolor::red << "Error:" << termcolor::reset << " bam" << index << " is hidden\n";
            return Err::SILENT;
        }
        if (p->visibleBams() < 2) {
            out << "Only one alignment file is shown; it uses the full height\n";
            return Err::NONE;
        }
        const double clamped = std::clamp(frac, 0.05, 0.95);
        if (clamped != frac) out << "Clamped height fraction to " << clamped << "\n";
        // The other shown files share the rest in their current proportions; hidden ones keep theirs
        const double others = total - p->bamHeightWeight(index);
        std::vector<float> weights((size_t)n);
        for (int i = 0; i < n; ++i) {
            if (i == index) weights[i] = (float)clamped;
            else if (p->bamHidden(i)) weights[i] = p->bamHeightWeight(i);
            else weights[i] = (float)((1.0 - clamped) * p->bamHeightWeight(i) / others);
        }
        p->setBamHeights(weights);
        return Err::NONE;
    }

    static void trackHeightUsage(std::ostream& out) {
        out << "Usage:\n"
            << "    track-height                     list current heights\n"
            << "    track-height alignments <frac>   size the alignment panel (0.1-0.9)\n"
            << "    track-height <index> <frac>      size a tabix track by index (0.02-0.9)\n"
            << "    track-height <name> <frac>       size a tabix track by name\n";
    }

    Err set_track_height(Plot* p, std::string& /*command*/, const std::vector<std::string>& parts, std::ostream& out) {
        const double drawingArea = (double)p->fb_height - p->refSpace - p->sliderSpace;

        if (parts.size() < 2) {
            if (p->tracks.empty()) {
                out << "No tabix tracks loaded\n";
                trackHeightUsage(out);
                return Err::NONE;
            }
            double used = 0;
            for (auto& trk : p->tracks) {
                used += trackFractionOf(p, trk, drawingArea);
            }
            out << "Index  Fraction  Height(px)  Name\n";
            for (size_t i = 0; i < p->tracks.size(); ++i) {
                out << std::setw(5) << std::left << i << "  "
                    << std::setw(8) << std::fixed << std::setprecision(3)
                    << trackFractionOf(p, p->tracks[i], drawingArea) << "  "
                    << std::setw(10) << (int)p->tracks[i].px_height << "  "
                    << trackLabel(p->tracks[i]) << "\n";
            }
            out << "alignments: " << std::fixed << std::setprecision(3)
                << std::fmax(0.0, 1.0 - used) << " of the drawing area\n";
            if (used > 1.0 && !p->bams.empty()) {
                out << termcolor::yellow << "Note:" << termcolor::reset
                    << " track fractions total " << used
                    << "; they are scaled down at draw time to keep the alignment panel visible\n";
            }
            return Err::NONE;
        }
        if (parts.size() < 3) {
            trackHeightUsage(out);
            return Err::NONE;
        }

        double frac;
        try {
            frac = std::stod(parts[2]);
        } catch (...) {
            out << termcolor::red << "Error:" << termcolor::reset
                << " '" << parts[2] << "' is not a number\n";
            trackHeightUsage(out);
            return Err::NONE;
        }

        std::string target = parts[1];
        std::string lower = target;
        std::transform(lower.begin(), lower.end(), lower.begin(),
                       [](unsigned char c){ return std::tolower(c); });

        if (lower == "alignments" || lower == "alignment" || lower == "bam" || lower == "bams") {
            if (p->bams.empty()) {
                out << termcolor::red << "Error:" << termcolor::reset << " no alignment files loaded\n";
                return Err::NONE;
            }
            if (p->tracks.empty()) {
                out << "No tabix tracks loaded - the alignment panel already uses the full area\n";
                return Err::NONE;
            }
            double clamped = std::clamp(frac, 0.1, 0.9);
            if (clamped != frac) {
                out << "Clamped alignment fraction to " << clamped << "\n";
            }
            // Give the tracks the remainder, preserving their relative shares. The alignment area is 
            // whatever is left over, so there is nothing to keep in sync.
            double used = 0;
            for (auto& trk : p->tracks) {
                used += trackFractionOf(p, trk, drawingArea);
            }
            double targetPanel = 1.0 - clamped;
            if (used <= 0) {
                for (auto& trk : p->tracks) {
                    trk.height_fraction = targetPanel / (double)p->tracks.size();
                }
            } else {
                double scale = targetPanel / used;
                for (auto& trk : p->tracks) {
                    trk.height_fraction = std::fmax(trackFractionOf(p, trk, drawingArea) * scale, 0.005);
                }
            }
        } else {
            int idx = -1;
            bool numeric = !target.empty()
                           && target.find_first_not_of("0123456789") == std::string::npos;
            if (numeric) {
                try {
                    idx = std::stoi(target);
                } catch (...) {
                    idx = -1;
                }
                if (idx < 0 || idx >= (int)p->tracks.size()) {
                    out << termcolor::red << "Error:" << termcolor::reset
                        << " track index " << target << " out of range (0.."
                        << (p->tracks.empty() ? 0 : (int)p->tracks.size() - 1) << ")\n";
                    return Err::NONE;
                }
            } else {
                // Exact name first, then a unique case-insensitive substring.
                std::vector<int> hits;
                for (size_t i = 0; i < p->tracks.size(); ++i) {
                    std::string label = trackLabel(p->tracks[i]);
                    if (label == target) {
                        hits.assign(1, (int)i);
                        break;
                    }
                    std::transform(label.begin(), label.end(), label.begin(),
                                   [](unsigned char c){ return std::tolower(c); });
                    if (!lower.empty() && label.find(lower) != std::string::npos) {
                        hits.push_back((int)i);
                    }
                }
                if (hits.empty()) {
                    out << termcolor::red << "Error:" << termcolor::reset
                        << " no track matching '" << target << "'\n";
                    return Err::NONE;
                }
                if (hits.size() > 1) {
                    out << termcolor::red << "Error:" << termcolor::reset
                        << " '" << target << "' matches " << hits.size() << " tracks:";
                    for (int h : hits) {
                        out << " " << trackLabel(p->tracks[h]);
                    }
                    out << "\n";
                    return Err::NONE;
                }
                idx = hits.front();
            }
            // Clamp to the same range the UI slider exposes, but say so.
            double clamped = std::clamp(frac, 0.02, 0.9);
            if (clamped != frac) {
                out << "Clamped track fraction to " << clamped << "\n";
            }
            p->tracks[idx].height_fraction = clamped;
        }

        // redraw the tracks
        p->redraw = true;
        p->tracksLayoutDirty = true;  // height_fraction changed; nothing else detects it
        for (auto& cl : p->collections) {
            cl.resetDrawState();
        }
        // Drop the frame cache; prevent ghost images
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        return Err::NONE;
    }

    Err sort_command(Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) {
        if (parts.size() == 1 || (parts.size() == 2 && parts[1] == "none")) {
            refreshView(p);
            return Err::NONE;
        }
        // By a tag: 'tag RG', or 'RG' alone, as no other word here has two characters
        std::string tag;
        if (parts[1] == "tag") {
            if (parts.size() < 3 || !Utils::isTagName(parts[2])) {
                return problem(out, "usage 'sort tag XX', where XX is the two characters of a SAM tag, such as RG");
            }
            parts.erase(parts.begin() + 1);
        }
        if (Utils::isTagName(parts[1])) tag = parts[1];
        if (parts.size() > 3) {
            return Err::TOO_MANY_OPTIONS;
        }
        if (parts.back() == "pos") {  // the base at the centre line, as the S key does for the pointer
            const Utils::Region* view = p->mode == Manager::Show::SINGLE ? activeRegion(p) : nullptr;
            if (!view) return Err::EMPTY_REGIONS;
            parts.back() = std::to_string(centreOf(*view) + 1);
            command = "sort " + std::string(tag.empty() ? "" : "tag ") + argumentText(parts);
        }
        int pos;
        try {
            std::string n = parts.back();
            n.erase(std::remove(n.begin(), n.end(), ','), n.end());
            pos = std::stoi(n);
        } catch (...) {
            pos = -1;
        }
        // A grouping key (strand, hap, orientation ...), optionally followed by a position
        Utils::SortType group = Utils::SortType::NONE;
        for (const auto& g : Utils::sortGroups()) {
            if (parts[1] == g.command) {
                group = g.type;
                break;
            }
        }
        if (!tag.empty()) {
            if (parts.size() == 3 && pos == -1) return Err::OPTION_NOT_UNDERSTOOD;
            group = tag == "HP" ? Utils::SortType::HP : Utils::sortByTag(tag);
            // Worth saying: a tag in the wrong case, say, gives a single group of reads without it
            bool reads = false, any = false;
            for (const auto& cl : p->collections) {
                for (const auto& a : cl.readQueue) {
                    reads = true;
                    any = any || (a.delegate && bam_aux_get(a.delegate, tag.c_str()));
                    if (any) break;
                }
                if (any) break;
            }
            if (reads && !any) out << "No reads in view have the tag " << tag << "\n";
        }
        if (group == Utils::SortType::NONE && (pos == -1 || parts.size() == 3)) {
            return Err::OPTION_NOT_SUPPORTED;
        }
        if (group == Utils::SortType::PANGENOME &&
            (p->mode == Manager::Show::TILED || !Menu::PangenomeView::computePaths(p))) {
            out << termcolor::red << "Error:" << termcolor::reset << " " << Menu::PangenomeView::state().sortNote << "\n";
            return Err::SILENT;
        }
        if (p->mode == Manager::Show::TILED) {
            // Tiles take their regions from the variant file, so the sort is kept on the
            // plot and applied to each tile as it is drawn (the tile cache is cleared below)
            if (pos != -1) {
                p->tileSortPos = pos;
            }
            if (group == Utils::SortType::NONE) {
                p->tileSortOption = Utils::sortWithPos(p->tileSortOption);
            } else {
                p->tileSortOption = (pos == -1) ? group : Utils::sortWithPos(group);
            }
        } else {
            if (p->regions.empty() || p->regionSelection < 0 || p->regionSelection >= (int)p->regions.size()) {
                return Err::SILENT;
            }
            // A grouping applies to every region shown. A position applies to the regions
            // that hold it, on the selected region's chromosome; if none holds it, to the
            // selected region, which keeps it for when the view moves over the position.
            const std::string chrom = p->regions[p->regionSelection].chrom;
            std::vector<bool> atPos(p->regions.size(), false);
            if (pos != -1) {
                bool any = false;
                for (size_t i = 0; i < p->regions.size(); ++i) {
                    const Utils::Region& r = p->regions[i];
                    atPos[i] = r.chrom == chrom && pos >= r.start && pos <= r.end;
                    any = any || atPos[i];
                }
                if (!any) {
                    atPos[p->regionSelection] = true;
                }
            }
            for (size_t i = 0; i < p->regions.size(); ++i) {
                Utils::Region& rgn = p->regions[i];
                if (atPos[i]) {
                    rgn.sortPos = pos;
                    rgn.refBaseAtPos = '\0';
                    rgn.setRefBaseAtPos();
                    // Position only keeps the region's current grouping
                    rgn.sortOption = Utils::sortWithPos(group == Utils::SortType::NONE ? Utils::sortGroup(rgn.sortOption) : group);
                } else if (group != Utils::SortType::NONE) {
                    rgn.sortOption = group;
                }
            }
        }
        p->redraw = true;
        p->processed = false;
        p->imageCache.clear();
        p->imageCacheQueue.clear();
        p->target_qname = "";
        for (auto &cl: p->collections) { cl.vScroll = 0; cl.resetDrawState(); }
        return Err::NONE;
    }

    Err header_command(Plot* p, std::string& command, const std::vector<std::string>& parts, std::ostream& out) {
        p->redraw = true;
        if (p->headers.empty()) {
            return Err::SILENT;
        }
        // headers is indexed by BAM; prefer the file of the selected read
        int bamIdx = p->selectedAlignBamIdx;
        if (bamIdx < 0 || bamIdx >= (int)p->headers.size()) {
            bamIdx = 0;
        }
        sam_hdr_t *hdr = p->headers[bamIdx];
        const char* header_text = sam_hdr_str(hdr);
        if (header_text == nullptr) {
            return Err::SILENT;
        }
        std::string header_string(header_text);
        if (parts.size() == 1) {
            out << header_string << std::endl;
        } else if (parts.size() > 3) {
            return Err::OPTION_NOT_UNDERSTOOD;
        } else if (parts.back() != "names") {
            return Err::OPTION_NOT_SUPPORTED;
        }
        std::istringstream header_stream(header_string);
        std::string line;
        while (std::getline(header_stream, line)) {
            if (line.rfind("@SQ", 0) == 0) {
                std::vector<std::string> sq_lines = Utils::split(line, '\t');
                int i = 0;
                for (auto & t: sq_lines) {
                    out << t << "\t";
                    if (i == 2) {
                        break;
                    } ++i;
                } out << "\n";
            }
        }
        return Err::NONE;
    }

    void cache_command_or_handle_err(Plot* p, Err result, std::ostream& out,
                                    std::vector<std::string>* applied, std::string& command) {
        if (result != NONE) {
            p->redraw = false;
        }
        switch (result) {
            case NONE:
                applied->push_back(command);
                return;
            case UNKNOWN:
                out << termcolor::red << "Error:" << termcolor::reset << " Unknown error\n";
                return;
            case SILENT:
                return;
            case TOO_MANY_OPTIONS:
                out << termcolor::red << "Error:" << termcolor::reset << " Too many options supplied\n";
                return;
            case CHROM_NOT_IN_REFERENCE:
                out << termcolor::red << "Error:" << termcolor::reset << " chromosome not in reference\n";
                return;
            case NO_REFERENCE:
                out << termcolor::red << "Error:" << termcolor::reset << " no reference genome loaded; choose a genome or open a FASTA file first\n";
                return;
            case FEATURE_NOT_IN_TRACKS:
                out << termcolor::red << "Error:" << termcolor::reset << " Feature not in tracks\n";
                return;
            case BAD_REGION:
                out << termcolor::red << "Error:" << termcolor::reset << " Region not understood\n";
                return;
            case OPTION_NOT_SUPPORTED:
                out << termcolor::red << "Error:" << termcolor::reset << " Option not supported\n";
                return;
            case OPTION_NOT_UNDERSTOOD:
                out << termcolor::red << "Error:" << termcolor::reset << " Option not understood\n";
                return;
            case INVALID_PATH:
                out << termcolor::red << "Error:" << termcolor::reset << " Path was invalid\n";
                return;
            case EMPTY_TRACKS:
                out << termcolor::red << "Error:" << termcolor::reset << " tracks are empty (add a track first)\n";
                return;
            case EMPTY_BAMS:
                out << termcolor::red << "Error:" << termcolor::reset << " Bams are empty (add a bam first)\n";
                return;
            case EMPTY_REGIONS:
                out << termcolor::red << "Error:" << termcolor::reset << " Regions are empty (add a region first)\n";
                return;
            case EMPTY_VARIANTS:
                out << termcolor::red << "Error:" << termcolor::reset << " No variant file (add a variant file first)\n";
                return;
            case PARSE_VCF:
                out << termcolor::red << "Error:" << termcolor::reset << " Vcf parsing error\n";
                return;
            case PARSE_INPUT:
                out << termcolor::red << "Error:" << termcolor::reset << " Input could not be parsed\n";
                return;
        }
    }

    // 'back' and 'forward' go through the places visited
    Err visit_place(Plot* p, int step, std::ostream& out) {
        if (!p->visited.go(*p, step)) {
            out << (step < 0 ? "Nowhere to go back to\n" : "Nowhere to go forward to\n");
            return Err::SILENT;
        }
        return refreshGw(p);
    }

    // 'next-feature' and 'prev-feature' [track index or name]
    Err step_feature(Plot* p, int step, const std::vector<std::string>& parts, std::ostream& out) {
        std::string which;
        for (size_t i = 1; i < parts.size(); ++i) which += (i > 1 ? " " : "") + parts[i];
        if (!Navigate::stepFeature(*p, step, which, out)) return Err::SILENT;
        return refreshGw(p);
    }

    // 'next-variant' and 'prev-variant', and 'next-unlabelled', in the order of the Variants table
    Err step_variant(Plot* p, int step, std::ostream& out) {
        if (p->variantTracks.empty()) return Err::EMPTY_VARIANTS;
        const bool ordered = p->mode != Manager::Show::TILED && Menu::variantOrderSet(p);
        if (p->stepVariant(step)) return Err::NONE;
        if (ordered) out << Menu::variantQueueMessage() << "\n";
        else out << (step > 0 ? "No more variants\n" : "No variants before this one\n");
        return Err::SILENT;
    }

    Err next_unlabelled(Plot* p, std::ostream& out) {
        if (p->variantTracks.empty()) return Err::EMPTY_VARIANTS;
        const bool moved = Menu::goToNextUnlabelled(p);
        if (!Menu::variantQueueMessage().empty()) out << Menu::variantQueueMessage() << "\n";
        return moved ? Err::NONE : Err::SILENT;
    }

    // motif SEQ: marks matches of a sequence in the reference as a track, and goes to the nearest one
    // when none is in view; motif [next|prev]: moves to another match; motif off: removes the tracks
    Err motif_command(Plot* p, const std::vector<std::string>& parts, std::ostream& out) {
        auto isMotif = [](const HGW::GwTrack& t) { return t.kind == HGW::FType::MOTIF; };
        const bool stay = parts.size() == 3 && parts[2] == "stay";  // for saved sessions: the view is left alone
        if (parts.size() > 2 && !stay) {
            out << termcolor::red << "Error:" << termcolor::reset << " usage 'motif GAATTC', 'motif next', 'motif prev' or 'motif off'\n";
            return Err::SILENT;
        }
        const std::string arg = parts.size() >= 2 ? parts[1] : "next";
        if (arg == "off" || arg == "clear") {
            for (size_t i = p->tracks.size(); i-- > 0;) {
                if (isMotif(p->tracks[i])) p->removeTrack((int)i);
            }
            return refreshGw(p);
        }
        if (!p->fai) return Err::NO_REFERENCE;
        if (arg == "next" || arg == "prev") {
            for (size_t i = p->tracks.size(); i-- > 0;) {
                if (!isMotif(p->tracks[i])) continue;
                if (!Navigate::stepFeature(*p, arg == "next" ? 1 : -1, "track" + std::to_string(i), out)) return Err::SILENT;
                return refreshGw(p);
            }
            out << "Give a sequence to look for, e.g. 'motif GAATTC'\n";
            return Err::SILENT;
        }
        if (!Navigate::validMotif(arg)) {
            out << termcolor::red << "Error:" << termcolor::reset << " '" << arg
                << "' is not a sequence; use bases and IUPAC codes, e.g. GAATTC or CCWGG\n";
            return Err::SILENT;
        }
        std::string motif = arg;
        std::transform(motif.begin(), motif.end(), motif.begin(), [](unsigned char c) { return std::toupper(c); });
        size_t index = 0;
        while (index < p->tracks.size() && !(isMotif(p->tracks[index]) && p->tracks[index].motif == motif)) ++index;
        if (index == p->tracks.size()) {
            p->tracks.emplace_back();
            HGW::GwTrack& t = p->tracks.back();
            t.kind = HGW::FType::MOTIF;
            t.motif = motif;
            t.name = "motif:" + motif;
            t.path = t.name;  // not empty, so that it is not taken for a region of interest
            t.setPaint(p->opts.theme.fcTrack);
            p->tracksLayoutDirty = true;
        }
        if (!p->regions.empty() && !stay) {
            Navigate::updateMotifTracks(*p);
            const Utils::Region& r = p->regions[std::clamp(p->regionSelection, 0, (int)p->regions.size() - 1)];
            if (r.end - r.start > Navigate::motifViewLimit) {
                out << "Matches are shown in regions of up to " << Navigate::motifViewLimit / 1000000 << " Mb\n";
            } else {
                size_t inView = 0;
                auto held = p->tracks[index].allBlocks.find(r.chrom);
                if (held != p->tracks[index].allBlocks.end()) {
                    for (const auto& b : held->second.data) inView += b.end > r.start && b.start < r.end;
                }
                if (inView > 0) out << inView << " match" << (inView == 1 ? "" : "es") << " in view\n";
                else Navigate::stepFeature(*p, 1, "track" + std::to_string(index), out);
            }
        }
        return refreshGw(p);
    }

    // The words of a command. File names may hold spaces: in quotes, or as the rest of the line
    // for the commands that take one file
    static std::vector<std::string> splitCommand(const std::string& command) {
        std::vector<std::string> parts = Utils::split(command, ' ');
        if (parts.empty()) return parts;
        const std::string& name = parts[0];
        if (name != "load" && name != "build-index" && name != "save" && name != "snapshot" && name != "s" && name != "ideogram") return parts;
        if (command.find_first_of("\"'") != std::string::npos) {
            std::vector<std::string> quoted;
            std::string word;
            char in = 0;
            bool open = false;
            for (const char c : command) {
                if (in) {
                    if (c == in) in = 0;
                    else word += c;
                } else if ((c == '"' || c == '\'') && word.empty()) {
                    in = c;
                    open = true;
                } else if (c == ' ') {
                    if (!word.empty() || open) quoted.push_back(word);
                    word.clear();
                    open = false;
                } else {
                    word += c;
                }
            }
            if (!word.empty() || open) quoted.push_back(word);
            if (!in) return quoted;  // else a lone quote, as in O'Neil.bam
        }
        if (name != "load" && name != "ideogram") return parts;
        size_t first = 1;
        if (name == "load" && parts.size() > 2) {
            for (const char* type : {"bam", "cram", "track", "tiled", "genome", "labels", "ideogram", "session"}) {
                if (parts[1] == type) first = 2;
            }
        }
        if (parts.size() <= first + 1) return parts;
        size_t at = 0;
        for (size_t i = 0; i < first; ++i) at = command.find(parts[i], at) + parts[i].size();
        std::string rest = command.substr(at);
        Utils::trim(rest);
        const std::string full = Parse::tilde_to_home(rest);
        if (std::filesystem::exists(full)) {
            parts.resize(first);
            parts.push_back(rest);
        }
        return parts;
    }

    // Command functions capture these parameters only
    #define PARAMS [](Commands::Plot* p, std::string& command, std::vector<std::string>& parts, std::ostream& out) -> Err

    // 'set' lists the settings, 'set NAME' shows one, and 'set NAME VALUE' changes and saves it, as the
    // Settings window does
    static void set_command(Plot* p, const std::string& command, std::ostream& out) {
        std::istringstream words(command);
        std::string name, value;
        words >> name >> name;
        std::getline(words, value);  // the rest, as names of files and tracks may have spaces
        Utils::trim(value);
        if (command == "set" || name == "set") name.clear();
        auto show = [&](const Help::Setting& s) {
            out << termcolor::green << s.key << termcolor::reset << " = " << Menu::settingValue(p->opts, s.key) << "\n";
        };
        if (name.empty()) {
            for (const auto& s : Help::settings()) show(s);
            return;
        }
        const Help::Setting* setting = Help::findSetting(name);
        if (!setting) {
            out << termcolor::red << "Error:" << termcolor::reset << " no setting called '" << name << "'; 'set' lists them\n";
            return;
        }
        if (value.empty()) {
            show(*setting);
            out << setting->summary << "\n";
            return;
        }
        if (!p->window) {  // a script or a server should not change what is saved
            out << termcolor::red << "Error:" << termcolor::reset << " settings can only be changed in the GW window\n";
            return;
        }
        if (p->undo) p->undo->absorb();
        const std::string problem = Menu::changeSetting(p, setting->key, value);
        if (!problem.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset << " " << problem << "\n";
            return;
        }
        refreshKeepingOrder(p);
        if (p->undo) p->undo->absorb();  // the file keeps the change, so undo does not take back half of it
        // Nothing is printed when it works, as that would open the Output window: the command bar shows the value
        if (!p->opts.saveSettings()) {
            out << termcolor::red << "Error:" << termcolor::reset << " not saved: " << p->opts.settings_save_error << "\n";
        }
    }

    using CommandMap = std::unordered_map<std::string,
                                          std::function<Err(Plot*, std::string&, std::vector<std::string>&, std::ostream& out)>>;

    // Every command, made on the first call. The parts of a command are passed each time it runs
    static const CommandMap& commandMap() {
        static const CommandMap functionMap = {

                {":",        PARAMS { return noOp(p); }},
                {"/",        PARAMS { return noOp(p); }},
                {"q",        PARAMS { return triggerClose(p); }},
                {"quit",     PARAMS { return triggerClose(p); }},
                {"r",        PARAMS { return refreshClearingFilters(p); }},
                {"refresh",  PARAMS { return refreshClearingFilters(p); }},
                {"line",     PARAMS { return line(p); }},
                {"settings", PARAMS { return settings(p, "settings"); }},
                {"general", PARAMS { return settings(p, "general"); }},
                {"genomes", PARAMS { return settings(p, "genomes"); }},
                {"interaction", PARAMS { return settings(p, "interaction"); }},
                {"labelling", PARAMS { return settings(p, "labelling"); }},
                {"navigation", PARAMS { return settings(p, "navigation"); }},
                {"tracks", PARAMS { return settings(p, "tracks"); }},
                {"thresholds", PARAMS { return settings(p, "thresholds"); }},
                {"keymap", PARAMS { return settings(p, "keymap"); }},
                {"ins",      PARAMS { return insertions(p); }},
                {"insertions",  PARAMS { return insertions(p); }},
                {"indels",   PARAMS { return insertions(p); }},
                {"mm",       PARAMS { return mismatches(p); }},
                {"mismatches",  PARAMS { return mismatches(p); }},
                {"mods",     PARAMS { return mods(p, parts, out); }},
                {"edges",    PARAMS { return edges(p); }},
                {"soft-clips",  PARAMS { return soft_clips(p); }},
                {"sc",          PARAMS { return soft_clips(p); }},
                {"log2-cov",  PARAMS { return log2_cov(p); }},
                {"expand-tracks", PARAMS { return expand_tracks(p); }},
                {"colour-by", PARAMS { return colour_by(p, parts, out); }},
                {"export-bundle", PARAMS { return export_bundle(p, command, parts, out); }},
                {"share", PARAMS { return share(p, parts, out); }},
                {"view-command", PARAMS { return view_command(p, out); }},
                {"web-link", PARAMS { return web_link(p, out); }},
                {"sync-regions", PARAMS { return sync_regions(p, parts, out); }},
                {"color-by",  PARAMS { return colour_by(p, parts, out); }},
                {"tlen-y",   PARAMS { return tlen_y(p); }},
                {"alignments",   PARAMS { return alignments(p); }},
                {"labels",   PARAMS { return labels(p); }},
                {"marker",        PARAMS { return add_marker_command(p, command, parts, out); }},
                {"remove-marker", PARAMS { return remove_marker_command(p, command, parts, out); }},
                {"clear-markers", PARAMS { return clear_markers_command(p); }},
                {"sam",      PARAMS { return sam(p, command, parts, out); }},
                {"h",        PARAMS { return getHelp(p, command, parts, out); }},
                {"help",     PARAMS { return getHelp(p, command, parts, out); }},
                {"man",      PARAMS { return getHelp(p, command, parts, out); }},
                {"link",     PARAMS { return link(p, command, parts, out); }},
                {"v",        PARAMS { return var_info(p, command, parts, out); }},
                {"var",      PARAMS { return var_info(p, command, parts, out); }},
                {"save",     PARAMS { return save_command(p, command, parts, out); }},
                {"colour",   PARAMS { return update_colour(p, command, parts, out); }},
                {"color",    PARAMS { return update_colour(p, command, parts, out); }},
                {"roi",      PARAMS { return add_roi(p, command, parts, out); }},
                {"remove-roi", PARAMS { return remove_roi(p, command, parts, out); }},
                {"clear-roi", PARAMS { return clear_roi(p); }},
                {"remove-filter", PARAMS { return remove_filter(p, command, out); }},
                {"move-bam", PARAMS { return move_bam(p, parts, out); }},
                {"move-track", PARAMS { return move_track(p, parts, out); }},
                {"introns",  PARAMS { return add_introns(p, command, parts, out); }},
                {"track-height", PARAMS { return set_track_height(p, command, parts, out); }},
                {"region-width", PARAMS { return set_region_width(p, parts, out); }},
                {"bam-height", PARAMS { return set_bam_height(p, parts, out); }},
                {"bam-fit", PARAMS { return set_bam_fit(p, parts, out); }},
                {"expand-ins", PARAMS { return expand_insertion(p, parts, out); }},
                {"centre-line", PARAMS { return set_centre_line(p, parts, out); }},
                {"center-line", PARAMS { return set_centre_line(p, parts, out); }},
                {"max-view", PARAMS { return set_max_view(p, parts, out); }},
                {"circos",   PARAMS { return circos_command(p, parts, out); }},
                {"pangenome", PARAMS { return pangenome_command(p, parts, out); }},
                {"dock",     PARAMS { return dock_command(p, parts, out); }},
                {"track-labels", PARAMS { return set_track_labels(p, parts, out); }},
                {"track-scroll", PARAMS { return set_track_scroll(p, parts, out); }},
                {"track-scale", PARAMS { return set_track_scale(p, parts, out); }},
                {"sort",     PARAMS { return sort_command(p, command, parts, out); }},
                {"header",   PARAMS { return header_command(p, command, parts, out); }},

                {"count",    PARAMS { return count(p, command, out); }},
                {"filter",   PARAMS { return addFilter(p, command, out); }},
                {"tags",     PARAMS { return tags(p, command, out); }},
                {"mate",     PARAMS { return mate(p, command, out); }},

                {"translate",        PARAMS { return translate_command(p, command, parts, out); }},
                {"strand",           PARAMS { return strand_command(p, parts, out); }},
                {"translate_frame",  PARAMS { return translate_frame_command(p, command, parts, out); }},
                {"translate_strand", PARAMS { return translate_strand_command(p, command, parts, out); }},
                {"translate_code",   PARAMS { return translate_code_command(p, command, parts, out); }},

                {"f",        PARAMS { return findRead(p, parts, out); }},
                {"find",     PARAMS { return findRead(p, parts, out); }},
                {"ylim",     PARAMS { return setYlim(p, parts, out); }},
                {"tab-track-height",  PARAMS { return setTabTrackHeight(p, parts, out); }},
                {"indel-length", PARAMS { return indelLength(p, parts, out); }},
                {"min-junction-reads", PARAMS { return minJunctionReads(p, parts, out); }},
                {"rm",       PARAMS { return remove(p, parts, out); }},
                {"remove",   PARAMS { return remove(p, parts, out); }},
                {"cov",      PARAMS { return cov(p, parts, out); }},
                {"theme",    PARAMS { return theme(p, command, out); }},
                {"goto",     PARAMS { return goto_command(p, parts, out); }},
                {"add",      PARAMS { return add_region(p, command, parts, out); }},
                {"back",     PARAMS { return visit_place(p, -1, out); }},
                {"forward",  PARAMS { return visit_place(p, 1, out); }},
                {"next-feature", PARAMS { return step_feature(p, 1, parts, out); }},
                {"prev-feature", PARAMS { return step_feature(p, -1, parts, out); }},
                {"next-variant", PARAMS { return step_variant(p, 1, out); }},
                {"prev-variant", PARAMS { return step_variant(p, -1, out); }},
                {"next-unlabelled", PARAMS { return next_unlabelled(p, out); }},
                {"next-unlabeled", PARAMS { return next_unlabelled(p, out); }},
                {"motif",    PARAMS { return motif_command(p, parts, out); }},
                {"s",        PARAMS { return snapshot(p, parts, out); }},
                {"snapshot", PARAMS { return snapshot(p, parts, out); }},
                {"online",   PARAMS { return online(p, parts, out); }},
                {"load",     PARAMS { return load_file(p, parts, out); }},
                {"build-index", PARAMS { return build_index(p, parts, out); }},
                {"grid",     PARAMS { return grid(p, parts); }},
                {"name",     PARAMS { return name_data(p, command, parts, out); }},
                {"hide",     PARAMS { return hide_data(p, parts, out, true); }},
                {"unhide",   PARAMS { return hide_data(p, parts, out, false); }},
                {"font-size", PARAMS { return font_size(p, parts, out); }},
                {"tiles",    PARAMS { return tiles(p, parts, out); }},
                {"ideogram", PARAMS { return ideogram_command(p, parts, out); }},

        };
        return functionMap;
    }

    std::vector<std::string> commandNames() {
        std::vector<std::string> names = {"undo", "redo", "set"};  // handled before the map
        for (const auto& c : commandMap()) names.push_back(c.first);
        return names;
    }

    // MODS is 'mods', unless it is the name of a feature or chromosome
    static void useCommandCase(Plot* p, std::string& command) {
        const std::string word = command.substr(0, command.find(' ')), lower = lowerCase(word);
        if (lower == word || word.size() < 2) return;
        static const std::vector<std::string> names = commandNames();
        if (std::find(names.begin(), names.end(), lower) == names.end() || chromKnown(p, word)) return;
        if (word.size() == command.size() && !p->tracks.empty()) {
            p->waitForFeatureNames();
            if (p->findFeatureName(word)) return;
        }
        if (word.size() == command.size()) {  // SET is a gene
            const auto genes = p->builtInGenes(word);
            if (!genes.empty() && genes[0].name == word) return;
        }
        command.replace(0, word.size(), lower);
    }

    // The switches that only have two states take 'on' and 'off', and are toggled without. False when
    // there is nothing left to do
    static bool switchWanted(Plot* p, std::vector<std::string>& parts, Err& result, std::ostream& out) {
        static const std::unordered_set<std::string> switches = {
            "alignments", "cov", "edges", "expand-tracks", "indels", "labels", "line", "log2-cov", "mismatches", "soft-clips", "tlen-y"};
        const Help::Command* c = parts.size() > 1 ? Help::findCommand(parts[0]) : nullptr;
        if (!c || !switches.count(c->name)) return true;
        std::string name = c->name;
        bool on = false;
        const bool coverage = name == "cov";
        if (parts.size() > 2 || (coverage && parts[1] == "1") || !parseOnOff(parts[1], on)) {
            if (coverage) return true;  // it also takes a number
            result = problem(out, "usage '" + parts[0] + "', '" + parts[0] + " on' or '" + parts[0] + " off'");
            return false;
        }
        parts.resize(1);
        result = Err::SILENT;
        return (Menu::getCommandSwitchValue(p->opts, name, p->drawLine) == 1) != on;
    }

    void run_command_map(Plot* p, std::string& command, std::ostream& out) {
        useCommandCase(p, command);
        if (command == "undo" || command == "redo") {  // neither is a step itself, or saved with a session
            const bool undoing = command == "undo";
            if (!p->undo) {
                out << termcolor::red << "Error:" << termcolor::reset << " " << command << " is only available in the GW window\n";
            } else {
                const std::string step = undoing ? p->undo->undo() : p->undo->redo();
                if (step.empty()) out << "Nothing to " << command << "\n";
                else out << (undoing ? "Undid: " : "Redid: ") << step << "\n";
            }
            p->redraw = true;
            p->inputText = "";
            return;
        }
        if (command == "set" || Utils::startsWith(command, "set ")) {  // saved, so not a step, nor part of a session
            set_command(p, command, out);
            p->redraw = true;
            p->inputText = "";
            return;
        }
        // Going from variant to variant, as with the step arrows, is not a step or part of a session either
        static const std::unordered_set<std::string> browsing = {"next-variant", "prev-variant", "next-unlabelled", "next-unlabeled"};
        std::vector<std::string> words = splitCommand(command);
        if (!words.empty() && browsing.count(words[0])) {
            const Navigate::Place before = Navigate::currentPlace(*p);
            std::vector<std::string> notKept;
            const Err res = commandMap().at(words[0])(p, command, words, out);
            cache_command_or_handle_err(p, res, out, &notKept, command);
            p->relinkCollections();
            p->visited.jumped(before, *p);
            p->inputText = "";
            return;
        }
        Undo::CommandScope undoScope(p->undo, command);
        if (Utils::startsWith(command, "'") || Utils::startsWith(command, "\"")) {
            command.erase(command.begin(), command.begin() + 1);
            // The comment goes on the variant in the alignment view, or the tile under the pointer.
            // Nothing is printed: the comment shows in the Variants panel
            if (!p->variantTracks.empty() && p->currentVarTrack != nullptr) {
                int i = (p->mode == Manager::Show::SINGLE && p->liveVariantIndex >= 0)
                        ? p->liveVariantIndex : p->mouseOverTileIndex + p->currentVarTrack->blockStart;
                if (i >= 0 && i < (int)p->currentVarTrack->multiLabels.size()) {
                    p->currentVarTrack->multiLabels[i].comment = command;
                    ++Utils::labelEdits;
                    p->redraw = true;
                    p->processed = false;
                    for (auto &cl : p->collections) {
                        cl.resetDrawState();
                    };
                }
            }
            command = "";
            return;
        }
        std::vector<std::string> parts = splitCommand(command);
        if (parts.empty()) {
            command = "";
            return;
        }
        const Navigate::Place before = Navigate::currentPlace(*p);
        auto it = commandMap().find(parts[0]);
        Err res = Err::NONE;
        if (it != commandMap().end()) {
            if (switchWanted(p, parts, res, out)) res = it->second(p, command, parts, out);  // Execute the mapped function
            if (res == Err::NONE && parts.size() == 2) {
                if (parts[0] == "goto") p->rememberRecent("recent-regions", parts[1]);
            }
        } else {
            res = infer_region_or_feature(p, command, parts, out);
            if (res == Err::NONE) {
                std::string typed = command;
                Utils::trim(typed);
                p->rememberRecent("recent-regions", typed);
            }
        }
        cache_command_or_handle_err(p, res, out, &p->commandsApplied, command);
        p->relinkCollections();
        if (parts[0] != "back" && parts[0] != "forward") p->visited.jumped(before, *p);
        p->inputText = "";

    }
}
