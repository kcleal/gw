// Grouping reads by the value of a SAM tag

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "segments.h"
#include "tag_groups.h"
#include "themes.h"

namespace Segs {

    // Bytes one value of an aux type takes, or 0 for types without a fixed size
    static size_t auxSize(uint8_t type) {
        switch (type) {
            case 'A': case 'c': case 'C': return 1;
            case 's': case 'S': return 2;
            case 'i': case 'I': case 'f': return 4;
            case 'd': return 8;
            default: return 0;
        }
    }

    static bool isNumberType(uint8_t type) { return type != 'A' && auxSize(type) > 0; }

    // Two significant figures, so that close values share a group
    static std::string roundedText(double v) {
        char text[32];
        std::snprintf(text, sizeof(text), "%.1e", v);
        std::snprintf(text, sizeof(text), "%g", std::strtod(text, nullptr));
        return text;
    }

    std::string tagText(const uint8_t *aux) {
        if (!aux) return "";
        switch (*aux) {
            case 'A': return std::string(1, bam_aux2A(aux));
            case 'Z': case 'H': return reinterpret_cast<const char*>(aux + 1);
            case 'f': case 'd': return roundedText(bam_aux2f(aux));
            case 'B': {
                std::string text;
                const uint32_t n = bam_auxB_len(aux);
                for (uint32_t i = 0; i < std::min(n, 8u); ++i) {
                    if (i) text += ',';
                    text += aux[1] == 'f' ? roundedText(bam_auxB2f(aux, i)) : std::to_string(bam_auxB2i(aux, i));
                }
                return n > 8 ? text + ",.." : text;
            }
            default: return isNumberType(*aux) ? std::to_string(bam_aux2i(aux)) : "";
        }
    }

    // "chr2" before "chr10": runs of digits compare as numbers
    static bool naturalLess(const std::string &a, const std::string &b) {
        auto digit = [](char c) { return c >= '0' && c <= '9'; };
        size_t i = 0, j = 0;
        while (i < a.size() && j < b.size()) {
            if (digit(a[i]) && digit(b[j])) {
                size_t si = i, sj = j;
                while (si < a.size() && a[si] == '0') ++si;
                while (sj < b.size() && b[sj] == '0') ++sj;
                size_t ei = si, ej = sj;
                while (ei < a.size() && digit(a[ei])) ++ei;
                while (ej < b.size() && digit(b[ej])) ++ej;
                if (ei - si != ej - sj) return ei - si < ej - sj;
                const int c = a.compare(si, ei - si, b, sj, ej - sj);
                if (c != 0) return c < 0;
                i = ei;
                j = ej;
            } else {
                if (a[i] != b[j]) return (unsigned char)a[i] < (unsigned char)b[j];
                ++i;
                ++j;
            }
        }
        if ((i < a.size()) != (j < b.size())) return j < b.size();
        return a < b;  // equal but for leading zeros
    }

    int TagGroups::rank(int code) const {
        if (code == 0) return OTHER + 1;
        return code <= (int)ranks.size() ? ranks[code - 1] : OTHER;
    }

    std::string TagGroups::label(int code) const {
        const std::string tag = Utils::sortTag(static_cast<Utils::SortType>(sort));
        if (code == 0) return "No " + tag;
        if (code <= (int)labels.size()) return labels[code - 1];
        return std::to_string(others) + " other " + tag + (others == 1 ? " value" : " values");
    }

    // Names of the read groups: the sample, with the ID where a sample has several
    static void nameReadGroups(TagGroups &g, sam_hdr_t *hdr) {
        if (!hdr) return;
        std::vector<std::pair<std::string, std::string>> found;  // ID, sample
        std::unordered_map<std::string, int> uses;
        kstring_t ks{0, 0, nullptr};
        const int n = sam_hdr_count_lines(hdr, "RG");
        for (int i = 0; i < n; ++i) {
            if (sam_hdr_find_tag_pos(hdr, "RG", i, "ID", &ks) != 0) continue;
            const std::string id = ks.s;
            if (sam_hdr_find_tag_pos(hdr, "RG", i, "SM", &ks) != 0 || ks.l == 0) continue;
            found.emplace_back(id, ks.s);
            ++uses[found.back().second];
        }
        ks_free(&ks);
        for (const auto &f : found) {
            const bool same = f.first == f.second;
            g.readGroups[f.first] = uses[f.second] > 1 && !same ? f.second + " (" + f.first + ")" : f.second;
        }
    }

    static std::string shortened(const std::string &s) {
        constexpr size_t most = 32;
        return s.size() <= most ? s : s.substr(0, most - 2) + "..";
    }

    static void setTagCodes(ReadCollection &cl, sam_hdr_t *hdr, Utils::SortType sort, int rows) {
        TagGroups &g = cl.tagGroups;
        const std::string tag = Utils::sortTag(sort);
        // Each group needs a couple of rows. Two are kept for the other values, and no tag
        const int most = std::clamp(rows / 2, 3, TagGroups::MOST) - 2;
        const int used = (int)std::count_if(g.values.begin(), g.values.end(), [](const std::string &v) { return !v.empty(); });
        const bool fresh = g.sort != (int)Utils::sortGroup(sort) || cl.sortLevels.empty() || used > most;
        if (fresh) {
            g = TagGroups();
            g.sort = (int)Utils::sortGroup(sort);
            if (tag == "RG") nameReadGroups(g, hdr);
        }

        struct Value { std::string text; int reads; bool number; int code; };
        std::vector<Value> values;
        std::unordered_map<std::string, int> seen;
        std::vector<int> valueOf(cl.readQueue.size(), -1);
        for (size_t i = 0; i < cl.readQueue.size(); ++i) {
            const Align &a = cl.readQueue[i];
            const uint8_t *aux = a.delegate ? bam_aux_get(a.delegate, tag.c_str()) : nullptr;
            std::string text = tagText(aux);
            if (text.empty()) continue;
            const auto at = seen.emplace(text, (int)values.size());
            if (at.second) values.push_back({std::move(text), 0, isNumberType(*aux), TagGroups::OTHER});
            valueOf[i] = at.first->second;
            ++values[at.first->second].reads;
        }

        // Values that have a group keep it
        std::vector<int> unused;
        for (int c = 0; c < (int)g.values.size(); ++c) {
            const auto it = g.values[c].empty() ? seen.end() : seen.find(g.values[c]);
            if (it != seen.end()) values[it->second].code = c + 1;
            else unused.push_back(c);
        }
        std::vector<Value*> waiting;
        for (auto &v : values) if (v.code == TagGroups::OTHER) waiting.push_back(&v);
        // Groups whose reads have all left the view make room only once they are half of them, so
        // that a tag with many values does not regroup at every step
        bool changed = fresh;
        if (!waiting.empty() && (int)g.values.size() + (int)waiting.size() > most && (int)unused.size() * 2 >= most) {
            for (int c : unused) g.values[c].clear();
            changed = true;
        }
        std::sort(waiting.begin(), waiting.end(), [](const Value *a, const Value *b) {
            return a->reads != b->reads ? a->reads > b->reads : naturalLess(a->text, b->text);
        });
        size_t next = 0;
        for (int c = 0; c < most && next < waiting.size(); ++c) {
            if (c == (int)g.values.size()) {
                g.values.emplace_back();
                g.labels.emplace_back();
            } else if (!g.values[c].empty()) {
                continue;
            }
            Value &v = *waiting[next++];
            v.code = c + 1;
            g.values[c] = v.text;
            const auto named = g.readGroups.find(v.text);
            g.labels[c] = shortened(named != g.readGroups.end() ? named->second : tag + ":" + v.text);
            changed = true;
        }
        g.others = (int)(waiting.size() - next);

        // Numbers by size, then text; read groups by the name shown
        std::vector<int> order;
        for (int c = 0; c < (int)g.values.size(); ++c) order.push_back(c);
        auto number = [&](int c) {
            const auto it = seen.find(g.values[c]);
            if (it != seen.end()) return values[it->second].number;
            char *end = nullptr;  // its reads have left the view
            std::strtod(g.values[c].c_str(), &end);
            return end && *end == '\0' && end != g.values[c].c_str();
        };
        std::vector<char> numbers;
        for (int c : order) numbers.push_back(number(c));
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            if (numbers[a] != numbers[b]) return numbers[a] > numbers[b];
            if (numbers[a]) {
                const double x = std::strtod(g.values[a].c_str(), nullptr), y = std::strtod(g.values[b].c_str(), nullptr);
                if (x != y) return x < y;
            }
            if (!g.readGroups.empty() && g.labels[a] != g.labels[b]) return naturalLess(g.labels[a], g.labels[b]);
            return naturalLess(g.values[a], g.values[b]);
        });
        g.ranks.assign(g.values.size(), 0);
        for (int i = 0; i < (int)order.size(); ++i) g.ranks[order[i]] = i;

        for (size_t i = 0; i < cl.readQueue.size(); ++i) {
            const int code = valueOf[i] < 0 ? 0 : values[valueOf[i]].code;
            cl.readQueue[i].sort_tag |= code;
            // The first of the other values, or the first read with no tag, also adds a group
            if (!changed && std::find(cl.sortLevels.begin(), cl.sortLevels.end(), code) == cl.sortLevels.end()) changed = true;
        }
        if (changed && !cl.sortLevels.empty()) {
            // The rows are shared out again. Reads left where they were would be under another label
            cl.sortLevels.clear();
            cl.levelsStart.clear();
            cl.levelsEnd.clear();
            for (auto &a : cl.readQueue) if (a.y >= 0) a.y = -1;
        }
    }

    int getSortCodes(ReadCollection &cl, sam_hdr_t *hdr, Themes::IniOptions &opts, BS::thread_pool &pool, Utils::Region *region) {
        const int state = getSortCodes(cl.readQueue, opts.threads, pool, region);
        const auto sort = static_cast<Utils::SortType>(state);
        // A fitted pane has fewer rows than it could: fitCap is what it has room for
        if (Utils::isTagSort(sort)) setTagCodes(cl, hdr, sort, std::max(cl.rowLimit(opts.ylim), cl.fitCap));
        return state;
    }

    void collectTags(const ReadCollection &cl, std::set<std::string> &tags) {
        static const std::set<std::string> leftOut = {
            "HP", "MD", "SA", "XA", "MC", "OA", "OC", "CG", "MM", "Mm", "ML", "Ml", "MN", "BQ", "OQ", "E2", "U2", "R2", "Q2",
            "CS", "CQ", "FZ", "QT", "QX", "BZ", "CY", "UY", "CO", "cs"};
        const size_t n = cl.readQueue.size(), step = std::max<size_t>(1, n / 200);
        for (size_t i = 0; i < n; i += step) {
            const bam1_t *b = cl.readQueue[i].delegate;
            if (!b) continue;
            // bam_aux_first and bam_aux_next are missing from older HTSlib
            const uint8_t *p = bam_get_aux(b), *end = b->data + b->l_data;
            while (p + 3 < end) {
                const std::string tag(reinterpret_cast<const char*>(p), 2);
                const uint8_t type = p[2];
                p += 3;
                if (type == 'Z' || type == 'H') {
                    const void *stop = std::memchr(p, 0, (size_t)(end - p));
                    if (!stop) break;
                    p = static_cast<const uint8_t*>(stop) + 1;
                } else if (type == 'B') {
                    const size_t each = auxSize(*p);
                    if (each == 0 || p + 5 > end) break;
                    p += 5 + each * bam_auxB_len(p - 1);
                } else {
                    const size_t size = auxSize(type);
                    if (size == 0) break;
                    p += size;
                }
                if (type != 'B' && type != 'H' && leftOut.count(tag) == 0) tags.insert(tag);
            }
        }
    }

    const char *tagDescription(const std::string &tag) {
        static const std::unordered_map<std::string, const char*> names = {
            {"RG", "Read group"}, {"LB", "Library"}, {"PU", "Platform unit"}, {"PG", "Program"},
            {"BC", "Sample barcode"}, {"BX", "Linked-read barcode"}, {"CB", "Cell barcode"}, {"CR", "Cell barcode, raw"},
            {"RX", "UMI"}, {"UB", "UMI, corrected"}, {"UR", "UMI, raw"}, {"MI", "Molecule"}, {"PS", "Phase set"},
            {"NM", "Edit distance"}, {"NH", "Number of hits"}, {"AS", "Alignment score"}, {"MQ", "Mate mapping quality"}};
        const auto it = names.find(tag);
        return it == names.end() ? "" : it->second;
    }
}
