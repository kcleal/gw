//
// Created by Kez Cleal on 25/07/2022.
//
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <memory>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <sstream>
#include <string>
#include <regex>

#include "ankerl_unordered_dense.h"
#include "utils.h"

#include "htslib/faidx.h"
#include "htslib/hfile.h"

#if defined(_WIN32) || defined(_WIN64)
    #include <windows.h>
    //#include <Shlwapi.h>
    #include <pathcch.h>
    #include <io.h>

    #define access _access_s
#endif

#ifdef __APPLE__
    #include <libgen.h>
    #include <limits.h>
    #include <mach-o/dyld.h>
    #include <unistd.h>
    #include <termios.h>
    #include <sys/ioctl.h>
//    #include <poll.h>
#endif

#ifdef __linux__
#include <limits.h>
    #include <libgen.h>
    #include <unistd.h>

    #if defined(__sun)
        #define PROC_SELF_EXE "/proc/self/path/a.out"
    #else
        #define PROC_SELF_EXE "/proc/self/exe"
    #endif

#endif

#if !defined(__EMSCRIPTEN__)
    #include <curl/curl.h>
    #include <curl/easy.h>
#endif

namespace Utils {

#if defined(_WIN32) || defined(_WIN64)
    std::string getExecutablePath() {
        char rawPathName[MAX_PATH];
        GetModuleFileNameA(NULL, rawPathName, MAX_PATH);
        return std::string(rawPathName);
    }

    std::string getExecutableDir() {
        std::string executablePath = getExecutablePath();
        std::string directory = std::filesystem::path(executablePath).parent_path().u8string();
        return directory;
    }
#endif

#ifdef __linux__

    std::string getExecutableDir() {
        auto pth = std::filesystem::canonical("/proc/self/exe").parent_path().string();
        return pth;
    }

#endif

#ifdef __EMSCRIPTEN__
    std::string getExecutableDir() {
        return "";  // No executable path in the browser sandbox
    }
#endif

#ifdef __APPLE__
    std::string getExecutablePath() {
        char rawPathName[PATH_MAX];
        char realPathName[PATH_MAX];
        uint32_t rawPathSize = (uint32_t) sizeof(rawPathName);
        if (!_NSGetExecutablePath(rawPathName, &rawPathSize)) {
            realpath(rawPathName, realPathName);
        }
        return std::string(realPathName);
    }

    std::string getExecutableDir() {
        std::string executablePath = getExecutablePath();
        char *executablePathStr = new char[executablePath.length() + 1];
        strcpy(executablePathStr, executablePath.c_str());
        char *executableDir = dirname(executablePathStr);
        delete[] executablePathStr;
        return std::string(executableDir);
    }
#endif

    bool is_file_exist(const std::string &FileName) {
        const std::filesystem::path p = FileName;
        return (std::filesystem::exists(p));
    }

    bool endsWith(const std::string &mainStr, const std::string &toMatch) {
        if (mainStr.size() >= toMatch.size() &&
            mainStr.compare(mainStr.size() - toMatch.size(), toMatch.size(), toMatch) == 0)
            return true;
        else
            return false;
    }

    bool sameChrom(const std::string &a, const std::string &b) {
        if (a == b) return true;
        const std::string &longer = a.size() > b.size() ? a : b, &shorter = a.size() > b.size() ? b : a;
        return longer.size() == shorter.size() + 3 && longer.compare(0, 3, "chr") == 0 && longer.compare(3, std::string::npos, shorter) == 0;
    }

    bool startsWith(const std::string &mainStr, const std::string &toMatch) {
        if (mainStr.size() >= toMatch.size() && mainStr.find(toMatch) == 0)
            return true;
        else
            return false;
    }

    template<typename Out>
    void split(const std::string &s, char delim, Out result) {
        size_t start = 0;
        size_t end = s.find(delim);
        while (end != std::string::npos) {
            if (start != end) {  // Skip empty strings inline
                *result++ = s.substr(start, end - start);
            }
            start = end + 1;
            end = s.find(delim, start);
        }
        if (start < s.length()) {  // Add the last segment
            *result++ = s.substr(start);
        }
    }

    std::vector<std::string> split(const std::string &s, char delim) {
        std::vector<std::string> elems;
        elems.reserve(std::count(s.begin(), s.end(), delim) + 1);  // Pre-allocate for expected size
        split(s, delim, std::back_inserter(elems));
        return elems;
    }

    void split(const std::string &s, char delim, std::vector<std::string> &elems) {
        // The template already skips empty fields; elems is filled in place (no copy returned)
        split(s, delim, std::back_inserter(elems));
    }

    std::unique_ptr<std::vector<std::string>> split_keep_empty(const std::string &s, const char delim) {
        // Empty fields are kept: a label file row has an empty labelled_date for a variant that
        // was not labelled by hand, and dropping it shifts the columns after it
        std::unique_ptr<std::vector<std::string>> elems = std::make_unique<std::vector<std::string>>();
        size_t start = 0;
        while (true) {
            const size_t end = s.find(delim, start);
            if (end == std::string::npos) {
                elems->push_back(s.substr(start));
                break;
            }
            elems->push_back(s.substr(start, end - start));
            start = end + 1;
        }
        // a trailing '\r' from a Windows line ending is not part of the last field
        if (!elems->empty() && !elems->back().empty() && elems->back().back() == '\r') elems->back().pop_back();
        return elems;
    }

    std::vector<std::string> split_keep_empty_str(const std::string &s, const char delim) {
        std::vector<std::string> elems;
        split(s, delim, std::back_inserter(elems));
        return elems;
    }

    int atoi_wo_comma(std::string s) {
        long long n = 0;
        for (char &c : s) {
            if (c != ',') {
                n = std::min(10 * n + (c - '0'), 2000000000LL);  // past any chromosome, and still an int
            }
        }
        return (int)n;
    }

    EXPORT Region parseRegion(std::string &s) {
        Region reg;
        static const std::regex pattern1("(.*)[: \t-]([0-9][0-9,]*)[: \t-]([0-9][0-9,]*)");  // chr1:1-20000
        static const std::regex pattern2("(.*),([0-9]+),([0-9]+)");                          // chr1,1,20000
        static const std::regex pattern3("(.*)[: \t]([0-9][0-9,]*)");                        // chr1:10000
        static const std::regex pattern4("(.*)[, \t]([0-9][0-9,]*)");                        // chr1,10000
        // chr1:1000-2000:1500:1501, as written by Region::toString when the region has a marker
        // (e.g. the variant open in a saved session). Without this the greedy chrom group below
        // would read "chr1:1000-2000" as the chromosome name.
        static const std::regex patternMarker("(.+):([0-9][0-9,]*)-([0-9][0-9,]*):([0-9]+)[:-]([0-9]+)");
        std::smatch match;
        if (std::regex_match(s, match, patternMarker)) {
            reg.chrom = match[1].str();
            reg.start = atoi_wo_comma(match[2].str());
            reg.end = atoi_wo_comma(match[3].str());
            reg.markers.emplace_back(std::stoi(match[4].str()), std::stoi(match[5].str()));
        } else if (std::regex_match(s, match, pattern1) || std::regex_match(s, match, pattern2)) {
            reg.chrom = match[1].str();
            reg.start = atoi_wo_comma(match[2].str());
            reg.end = atoi_wo_comma(match[3].str());
        } else if (std::regex_match(s, match, pattern3) || std::regex_match(s, match, pattern4)) {
            reg.chrom = match[1].str();
            reg.start = atoi_wo_comma(match[2].str());
            reg.end = reg.start + 1;  // End = start + 1 for single position
        } else {
            reg.chrom = s;
            reg.start = 1;
            reg.end = 20000;
        }
        if (reg.chrom.length() == 0 || reg.start > reg.end) {
            throw std::runtime_error("Error: unable to parse region");
        }
        return reg;
    }

    void Region::setRefBaseAtPos() {
        if (refBaseAtPos != '\0' || sortPos < start || sortPos > end || !refSeq || sortPos - start < 1 || sortPos - start > refSeqLen) {
            return;
        }
        refBaseAtPos = (char)toupper(refSeq[sortPos - start - 1]);
    }

    SortType Region::getSortOption() {
        if ((sortOption & POS) == 0) {
            return sortOption;
        }
        if (sortPos >= start && sortPos < end) {
            setRefBaseAtPos();
            if (refBaseAtPos != '\0') {
                return sortOption;
            }
        }
        return sortGroup(sortOption);  // position out of view, keep the grouping only
    }

    const std::vector<SortGroupInfo>& sortGroups() {
        static const std::vector<SortGroupInfo> groups = {
            {STRAND, "strand", "Strand"},
            {HP, "hap", "Haplotype"},
            {ORIENTATION, "orientation", "Pair orientation"},
            {FIRST_STRAND, "first-strand", "First-in-pair strand"},
            {READ_ORDER, "read-order", "Read order"},
            {SUPPLEMENTARY, "supplementary", "Supplementary"},
            {DUP_FLAG, "duplicate", "Duplicate"},
            {SPLIT, "split", "Split read"},
            {PANGENOME, "pangenome", "Pangenome path"},
        };
        return groups;
    }

    bool isTagName(const std::string& s) {
        auto letter = [](char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'); };
        return s.size() == 2 && letter(s[0]) && (letter(s[1]) || (s[1] >= '0' && s[1] <= '9'));
    }

    std::string sortTag(SortType s) {
        if (!isTagSort(s)) return "";
        return {(char)(s >> 8 & 127), (char)(s >> 15 & 127)};
    }

    std::string sortWords(SortType s) {
        if (isTagSort(s)) return "tag " + sortTag(s);
        for (const auto& g : sortGroups()) if (g.type == sortGroup(s)) return g.command;
        return "";
    }

    std::string sortForLink(SortType s, int pos) {
        const std::string words = sortGroup(s) == PANGENOME ? "" : sortWords(s);
        std::string command = words.empty() ? "sort" : "sort " + words;
        if (s & POS) command += " " + std::to_string(pos);
        return command == "sort" ? "" : command;
    }

    std::string sortGroupLabel(SortType group, int category) {
        switch (sortGroup(group)) {
            case STRAND: return category == 0 ? "Forward" : "Reverse";
            case HP: return category == 0 ? "Unassigned" : "HP:" + std::to_string(category);
            case ORIENTATION: {
                static const char* names[] = {"Normal", "Deletion", "Inversion-F", "Inversion-R",
                                              "Duplication", "Translocation"};
                return (category >= 0 && category < 6) ? names[category] : "Other";
            }
            case FIRST_STRAND: return category == 0 ? "First forward" : "First reverse";
            case READ_ORDER: return category == 0 ? "First" : category == 1 ? "Second" : "Unpaired";
            case SUPPLEMENTARY: return category == 0 ? "Not supplementary" : "Supplementary";
            case DUP_FLAG: return category == 0 ? "Not duplicate" : "Duplicate";
            case SPLIT: return category == 0 ? "Not split" : "Split";
            case PANGENOME:
                if (category >= PATH_HAP_A) return category >= PATH_HAP_NONE ? "Unassigned" : std::string("Hap ") + (char)('A' + category - PATH_HAP_A);
                return category == 0 ? "No path" : "Path " + std::to_string(category);
            default: return "";
        }
    }

    std::string Region::toString() {
        return chrom + ":" + std::to_string(start) + "-" + std::to_string(end)
           + (!markers.empty() ? ":" + std::to_string(markers[0].first) + ":" + std::to_string(markers[0].second) : "");
    }

    std::filesystem::path makeFilenameFromRegions(std::vector<Utils::Region> &regions) {
        std::filesystem::path fname = "GW~";
        for (auto &rgn: regions) {
            fname += rgn.chrom + "~" + std::to_string(rgn.start) + "~" + std::to_string(rgn.end) + "~";
        }
        fname += ".png";
        return fname;
    }

    bool parseFilenameToRegions(std::filesystem::path &path, std::vector<Region> &regions, faidx_t* fai, int pad=500, int split_size=20000) {

#if defined(_WIN32) || defined(_WIN64)
        std::wstring ws = path.filename().wstring();  // keep the path temporary's buffer alive
        std::string fn(ws.begin(), ws.end());
#else
        std::string fn = path.filename();
#endif
        size_t l = fn.find_last_of('.');
        fn = fn.substr(0, l);
        if (fn.empty()) {
            return false;
        }
        if (fn.back() != '~') {  // variant image
            size_t p = fn.find('~');
            if (p == 0 || p == std::string::npos) {
                return false;
            }
            p += 1;
            std::vector<std::string> parts = split(fn.substr(p, fn.size()), '~');
            if (parts.size() < 4) {
                return false;
            }
            if (parts.size() == 5) {
                int start, end;
                try {
                    start = std::stoi(parts[1]);
                } catch (...) {
                    return false;
                }
                try {
                    end = std::stoi(parts[3]);
                } catch (...) {
                    return false;
                }
                if (parts[0] != parts[2] || std::abs(end - start) > split_size) {
                    regions.resize(2);
                    regions[0].chrom = parts[0];
                    regions[0].start = (start - pad > 0) ? start - pad : 1;
                    regions[0].end = start + pad;
                    regions[0].markers = {{start, end}};
                    regions[1].chrom = parts[2];
                    regions[1].start = (end - pad > 0) ? end - pad : 1;
                    regions[1].end = end + pad;
                    regions[1].markers = {{end, start}};
                } else {
                    regions.resize(1);
                    regions[0].chrom = parts[0];
                    regions[0].start = (start - pad > 0) ? start - pad : 1;
                    regions[0].end = end + pad;
                    regions[0].markers = {{start, end}};
                }
            }
        } else {
            size_t p = fn.find("GW~");  // single image
            if (p != std::string::npos) {
                p += 3;
                std::vector<std::string> parts = split(fn.substr(p, fn.size()), '~');
                if (parts.size() % 3 != 0) {
                    return false;
                }
                int i = 0;
                while (i < (int)parts.size()) {
                    Utils::Region N;
                    int start, end;
                    try {
                        start = std::stoi(parts[i+1]);
                    } catch (...) {
                        return false;
                    }
                    try {
                        end = std::stoi(parts[i+2]);
                    } catch (...) {
                        return false;
                    }
                    N.chrom = parts[i];
                    N.start = start;
                    N.end = end;
                    regions.push_back(N);
                    i += 3;
                }
            }
        }
        if (regions.empty()) {
            return false;
        }
        for (auto &rgn: regions) {
            if (rgn.chrom.empty()) {
                return false;
            }
            if (fai != nullptr && faidx_has_seq(fai, rgn.chrom.c_str()) <= 0) {
                std::cerr << "Error: could not find " << rgn.chrom << " in fasta index\n";
                return false;
            }
        }
        return true;
    }

    // These are the name formats supported. If the filename has multiple regions encoded, then the first region is
    // returned in the results
    // 1. fname = varType + "~" + chrom + "~" + start + "~" + chrom2 + "~" + stop + "~" + rid + ".png";
    // 2. fname = "GW~" + chrom + "~" + start + "~" + end + "~.png";
    FileNameInfo parseFilenameInfo(std::filesystem::path &path) {
        FileNameInfo r;
        r.valid = false;
        r.pos = -1;
        r.pos2 = -1;
#if defined(_WIN32) || defined(_WIN64)
        std::wstring ws = path.filename().wstring();  // keep the path temporary's buffer alive
        std::string fn(ws.begin(), ws.end());
#else
        std::string fn = path.filename();
#endif
        r.fileName = fn;
        fn = fn.substr(0, fn.find_last_of('.'));
        std::vector<std::string> parts = split(fn, '~');
        if (parts.size() < 4) {
            return r;
        }
        int start, end;
        if (fn.back() == '~') {  // variant image, case 2.
            try {
                start = std::stoi(parts[2]);
                end = std::stoi(parts[3]);
            } catch (...) {
                return r;
            }
            r.valid = true;
            r.chrom = parts[1];
            r.pos = start;
            r.chrom2 = parts[1];
            r.pos2 = end;
        } else {
            if (parts.size() < 6) {
                return r;
            }
            try {
                start = std::stoi(parts[2]);
                end = std::stoi(parts[4]);
            } catch (...) {
                return r;
            }
            r.valid = true;
            r.chrom = parts[1];
            r.pos = start;
            r.chrom2 = parts[3];
            r.pos2 = end;
            r.varType = parts[0];
            r.rid = parts[5];
        }
        return r;
    }


    EXPORT Dims parseDimensions(std::string &s) {
        Dims d = {0, 0};
        size_t end = s.find('x');
        if (end == std::string::npos) {
            end = s.find(',');
        }
        if (end == std::string::npos) {  // a single number means a square, e.g. "4" -> 4x4
            d.x = std::stoi(s);
            d.y = d.x;
            return d;
        }
        d.x = std::stoi(s.substr(0, end));
        d.y = std::stoi(s.substr(end + 1));
//        if (d.x == 0) {
//            throw std::runtime_error("Error: dimension x was 0");
//        }
        return d;
    }

    int intervalOverlap(int start1, int end1, int start2, int end2) {
        return std::max(0, std::min(end1, end2) - std::max(start1, start2));
    }

    bool isOverlapping(uint32_t start1, uint32_t end1, uint32_t start2, uint32_t end2) {
        return start1 <= end2 && start2 <= end1;
    }

    std::vector<BoundingBox>
    imageBoundingBoxes(Dims &dims, float windowWidth, float windowHeight, float padX, float padY, float ySpace) {
        float w = windowWidth / dims.x;
        float h = (windowHeight - ySpace) / dims.y;
        std::vector<BoundingBox> bboxes;
        bboxes.resize(dims.x * dims.y);
        int i = 0;
        for (int x = 0; x < dims.x; ++x) {
            for (int y = 0; y < dims.y; ++y) {
                BoundingBox &b = bboxes[i];
                b.xStart = (w * (float) x) + padX + (padX * 0.5);
                b.yStart = (h * (float) y) + padY + ySpace;
                b.xEnd = b.xStart + w - padX;
                b.yEnd = b.yStart + h - padY;
                b.width = w;
                b.height = h - padY;
                ++i;
            }
        }
        return bboxes;
    }

    Label makeLabel(std::string &chrom, int pos, std::string &parsed, std::vector<std::string> &inputLabels, std::string &variantId, std::string &vartype,
                    std::string savedDate, bool clicked, bool add_empty_label, std::string& comment) {
        Label l;
        l.chrom = chrom;
        l.pos = pos;
        l.variantId = variantId;
        l.vartype = vartype;
        l.savedDate = savedDate;
        l.comment = comment;
        l.i = 0;
        l.ori_i = 0;
        l.clicked = clicked;
        l.mouseOver = false;
        l.contains_parsed_label = false;
        l.labels.reserve(inputLabels.size() + (int)add_empty_label);
        if (add_empty_label) {
            l.labels.emplace_back("");
        }
        bool add_parsed = true;
        int i = 0;
        for (auto &v : inputLabels) {
            l.labels.push_back(v);
            if (v == parsed) {
                add_parsed = false;
                l.i = i;
                l.ori_i = i;
                l.contains_parsed_label = true;
            }
            i += 1;
        }
        if (add_parsed) {
            l.labels.push_back(parsed);
            l.i = (int)l.labels.size() - 1;
            l.ori_i = (int)l.labels.size() - 1;
            l.contains_parsed_label = true;
        }
        return l;
    }

    unsigned long labelEdits = 0;

    void Label::next() {
        ++labelEdits;
        savedDate = "";
        if (i == (int)labels.size() - 1) {
            i = 0;
        } else {
            i += 1;
        }
    }

    std::string & Label::current() {
        if (labels.empty() || i >= (int)labels.size()) {
            throw std::runtime_error("Label::current tried to use an invalid label list");
        }
        return labels[i];
    }

    std::string dateTime() {
        auto t = std::time(nullptr);
        auto tm = *std::localtime(&t);
        std::ostringstream oss;
        oss << std::put_time(&tm, "%d-%m-%Y_%H-%M-%S");
        auto str = oss.str();
        return str;
    }

    const std::string & Label::current() const {
        return const_cast<Label*>(this)->current();
    }

    std::string alleleKey(const std::string &ref, const std::string &alt) {
        std::string k = ref + ">" + alt;
        if (k.size() <= 60) return k;
        uint64_t h = 14695981039346656037ull;  // FNV-1a
        for (unsigned char c : k) h = (h ^ c) * 1099511628211ull;
        char buf[24];
        std::snprintf(buf, sizeof(buf), "#%016llx", (unsigned long long)h);
        return buf;
    }

    std::string LabelMap::key(const std::string &chrom, long pos, const std::string &id, const std::string &alleles) {
        return chrom + '\t' + std::to_string(pos) + '\t' + id + '\t' + alleles;
    }

    void LabelMap::put(const Label &l) {
        const std::string k = key(l);
        items[k] = l;
        if (l.alleles.empty() && !l.variantId.empty() && l.variantId != ".") {
            auto res = oldIds.try_emplace(l.chrom + '\t' + l.variantId, k);
            if (!res.second && res.first->second != k) res.first->second.clear();
        }
    }

    Label* LabelMap::find(const std::string &chrom, long pos, const std::string &id, const std::string &alleles) {
        auto it = items.find(key(chrom, pos, id, alleles));
        if (it == items.end() && !alleles.empty()) it = items.find(key(chrom, pos, id, ""));
        if (it != items.end()) return &it->second;
        auto old = oldIds.find(chrom + '\t' + id);
        if (old == oldIds.end() || old->second.empty()) return nullptr;
        it = items.find(old->second);
        if (it == items.end()) return nullptr;
        // File it under the record's own position from now on
        Label l = it->second;
        items.erase(it);
        oldIds.erase(old);
        l.pos = (int)pos;
        l.alleles = alleles;
        const std::string k = key(l);
        items[k] = l;
        return &items[k];
    }

    bool samePath(const std::string &a, const std::string &b) {
        std::error_code ec;
        const bool same = std::filesystem::equivalent(a, b, ec);
        return !ec && same;
    }

    bool writeFileAtomic(const std::string &path, const std::string &content) {
        std::error_code ec;
        std::filesystem::path target(path);
        if (std::filesystem::is_symlink(target, ec)) {  // keep the link, replace what it points at
            auto real = std::filesystem::canonical(target, ec);
            if (!ec) target = real;
        }
        const std::filesystem::path tmp = target.string() + ".gw_tmp";
        const bool exists = std::filesystem::exists(target, ec);
        {
            std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
            if (f) {
                f << content;
                f.close();
                if (!f.fail()) {
                    if (exists) std::filesystem::permissions(tmp, std::filesystem::status(target, ec).permissions(), ec);
                    std::filesystem::rename(tmp, target, ec);
                    if (!ec) return true;
                }
                std::filesystem::remove(tmp, ec);
                if (f.fail()) return false;  // e.g. the disk is full: leave the old file alone
            }
        }
        // The folder does not take new files, but the file itself may still be writable
        std::ofstream f(target, std::ios::binary | std::ios::trunc);
        if (!f) return false;
        f << content;
        f.close();
        return !f.fail();
    }

    const char* const LABEL_FILE_HEADER = "#chrom\tpos\tvariant_ID\tlabel\tvar_type\tlabelled_date\tvariant_filename\tcomment\talleles\tcoordinates\n";

    static const char* const ONE_BASED = "1-based";

    int labelFilePos(const std::vector<std::string> &cols, long pos) {
        return (int)(cols.size() > 9 && cols[9] == ONE_BASED ? pos - 1 : pos);
    }

    void labelToFile(std::ofstream &f, Utils::Label &l, std::string &dateStr, std::string &variantFileName) {
        saveLabels(l, f, dateStr, variantFileName);
    }

    void saveLabels(Utils::Label &l, std::ostream &fileOut, std::string &dateStr, std::string &variantFileName) {
        const bool unchanged = (l.contains_parsed_label && l.i == l.ori_i) || (!l.contains_parsed_label && l.i > 0);
        // The date of labelling, not of each later save. A label set by hand to what it was already has one
        // too: it is how the next session knows that the variant was looked at
        if ((!unchanged || l.clicked) && l.savedDate.empty()) l.savedDate = dateStr;
        fileOut << l.chrom << "\t" << l.pos + 1 << "\t" << l.variantId << "\t" << l.current() << "\t" << l.vartype << "\t" <<
        l.savedDate << "\t" << variantFileName << "\t" << l.comment << "\t" << (l.alleles.empty() ? "." : l.alleles) <<
        "\t" << ONE_BASED << '\n';  // no per-line flush; the stream is flushed when closed
    }

    int openLabels(std::string path, std::string &image_glob_path,
                    LabelFiles &label_dict,
                    std::vector<std::string> &inputLabels,
                    ankerl::unordered_dense::map< std::string, ankerl::unordered_dense::set<std::string>> &seenLabels
                    ) {
        std::ifstream f;
        std::string s;
        std::string savedDate, variantFilename;
        f.open(path);
        int read = 0;
        for (int line = 0; std::getline(f, s); ++line) {
            if (!s.empty() && s.back() == '\r') s.pop_back();
            if (line == 0 && (s.empty() || s[0] == '#' || startsWith(s, "chrom"))) continue;
            std::unique_ptr<std::vector<std::string>> v = split_keep_empty(s, '\t');
            if (v->size() < 5) continue;
            char *end = nullptr;
            const int pos = labelFilePos(*v, std::strtol(v->at(1).c_str(), &end, 10));
            if (v->at(1).empty() || *end != '\0') {
                std::cerr << "Warning: line " << line + 1 << " of " << path << " has no position, skipped\n";
                continue;
            }
            const bool clicked = (v->size() > 5 && !v->at(5).empty());
            savedDate = v->size() == 5 ? "" : v->at(5);
            const std::string source = (v->size() > 6) ? v->at(6) : "";
            variantFilename = image_glob_path.empty() ? source : image_glob_path;
            seenLabels[variantFilename].insert(v->at(3));
            std::string comment;
            if (v->size() >= 8) {
                comment = v->at(7);
            }
            Label l = makeLabel(v->at(0), pos, v->at(3), inputLabels, v->at(2), v->at(4), savedDate, clicked, false, comment);
            l.visited = true;  // it was saved by an earlier session, so keep it
            l.sourceFile = source;
            if (v->size() >= 9 && v->at(8) != ".") l.alleles = v->at(8);
            label_dict[variantFilename].put(l);
            read += 1;
        }
        return read;
    }

    std::string removeZeros(float value) {  // https://stackoverflow.com/questions/57882748/remove-trailing-zero-in-c
        std::stringstream ss;
        ss << std::fixed << std::setprecision(2) << value;
        std::string str = ss.str();
        if(str.find('.') != std::string::npos) {
            str = str.substr(0, str.find_last_not_of('0')+1);
            if(str.find('.') == str.size()-1) {
                str = str.substr(0, str.size()-1);
            }
        }
        return str;
    }

    std::string getSize(long num) {
        int chars_needed = std::ceil(std::log10(num));
        double d;
        std::string a;
        std::string b = " bp";
        if (chars_needed > 3) {
            if (chars_needed > 6) {
                d = (double)num / 1e6;
                d = std::ceil(d * 10) / 10;
                a = removeZeros((float)d);
                b = " mb";
            } else {
                d = (double)num / 1e3;
                d = std::ceil(d * 10) / 10;
                a = removeZeros((float)d);
                b = " kb";
            }
        } else {
            a = std::to_string(num);
        }
        return a + b;
    }

    std::string formatNum(int num) {
        std::string s = std::to_string(num);
        int n = (int)s.size();
        for (int i = n - 3; i > 0; i -= 3) {
            s.insert(i, ",");
        }
        return s;
    }

    void parseMateLocation(std::string &selectedAlign, std::string &mate, std::string &target_qname) {
        if (selectedAlign.empty()) {
            return;
        }
        std::vector<std::string> s = Utils::split(selectedAlign, '\t');
        if (!s[6].empty() && s[6] != "*") {
            int p;
            try {
                p = std::stoi(s[7]);
            } catch (...) {
                return;
            }
            int b = (p - 500 > 0) ? p - 500 : 0;
            int e = p + 500;
            mate = (s[6] == "=") ? (s[2] + ":" + std::to_string(b) + "-" + std::to_string(e)) : (s[6] + ":" + std::to_string(b) + "-" + std::to_string(e));
            target_qname = s[0];
        }
    }

    int get_terminal_width() {
        // https://stackoverflow.com/questions/23369503/get-size-of-terminal-window-rows-columns
#if defined(_WIN32) || defined(_WIN64)
        CONSOLE_SCREEN_BUFFER_INFO csbi;
        GetConsoleScreenBufferInfo(GetStdHandle(STD_OUTPUT_HANDLE), &csbi);
        int width = (int)(csbi.srWindow.Right-csbi.srWindow.Left+1);

#elif defined(__linux__)
        struct winsize w;
        ioctl(fileno(stdout), TIOCGWINSZ, &w);
        int width = (int)(w.ws_col);
#elif !defined(__EMSCRIPTEN__)
        struct winsize termDim;
        ioctl(0, TIOCGWINSZ, &termDim); // Grab terminal dimensions
        int width = termDim.ws_col;
#else
        int width = 80;
#endif
        width = (width > 1000 || width <= 0) ? 80 : width;
        return width;  // when reading from stdin width ends up being >1000 or 0? not sure about this fix
    }


	void ltrim(std::string &s) {
		s.erase(s.begin(), std::find_if(s.begin(), s.end(), [](unsigned char ch) {
			return !std::isspace(ch);
    	}));
	}


 	void rtrim(std::string &s) {
    	s.erase(std::find_if(s.rbegin(), s.rend(), [](unsigned char ch) {
        	return !std::isspace(ch);
    	}).base(), s.end());
	}

	void trim(std::string &s) {
    	rtrim(s);
    	ltrim(s);
	}

    bool isRemote(const std::string& path) {
        const size_t sep = path.find("://");
        if (sep == std::string::npos || sep == 0 || sep > 16) return false;
        for (size_t i = 0; i < sep; ++i) {
            const char c = path[i];
            if (!(std::isalnum((unsigned char)c) || c == '+' || c == '-' || c == '.')) return false;
        }
        std::string scheme = path.substr(0, sep);
        std::transform(scheme.begin(), scheme.end(), scheme.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        return scheme != "file";
    }

    bool isReferencePath(const std::string& path) {
        for (const char* ext : {".fa", ".fasta", ".fa.gz", ".fasta.gz", ".fa.bgz", ".fasta.bgz", ".2bit"}) {
            if (endsWith(path, ext)) return true;
        }
        return false;
    }

    std::string httpUrlFor(const std::string& path) {
        auto split = [&](size_t skip, std::string& bucket, std::string& key) {
            const std::string rest = path.substr(skip);
            const size_t slash = rest.find('/');
            bucket = rest.substr(0, slash);
            key = slash == std::string::npos ? "" : rest.substr(slash + 1);
        };
        std::string bucket, key;
        if (startsWith(path, "gs://")) {
            split(5, bucket, key);
            return "https://storage.googleapis.com/" + bucket + "/" + key;
        }
        if (startsWith(path, "s3://")) {
            split(5, bucket, key);
            const char* region = std::getenv("AWS_DEFAULT_REGION");
            const std::string host = (region && *region) ? std::string(".s3.") + region + ".amazonaws.com" : ".s3.amazonaws.com";
            return "https://" + bucket + host + "/" + key;
        }
        return path;
    }

    static RemoteSettings g_remote;
#if !defined(__EMSCRIPTEN__)
    static std::chrono::steady_clock::time_point g_gcsTokenTime;
    static bool g_gcsTokenFromCommand = false;
#endif

    static void setEnv(const char* key, const std::string& value, bool overwrite) {
        if (value.empty()) return;
        if (!overwrite && std::getenv(key)) return;
#if defined(_WIN32) || defined(_WIN64)
        _putenv_s(key, value.c_str());
#else
        setenv(key, value.c_str(), 1);
#endif
    }

    const RemoteSettings& remoteSettings() { return g_remote; }

    void applyRemoteSettings(const RemoteSettings& s, bool overwrite) {
        g_remote = s;
        setEnv("GW_SSH_KEY", s.ssh_key, overwrite);
        setEnv("GW_SSH_KNOWN_HOSTS", s.ssh_known_hosts, overwrite);
        setEnv("AWS_PROFILE", s.aws_profile, overwrite);
        setEnv("AWS_DEFAULT_REGION", s.aws_region, overwrite);
        setEnv("GCS_REQUESTER_PAYS_PROJECT", s.gcs_project, overwrite);
    }

    bool ensureGcsToken(std::string& err) {
#if defined(__EMSCRIPTEN__)
        (void) err;
        return true;
#else
        const std::string& cmd = g_remote.gcs_token_command;
        const char* have = std::getenv("GCS_OAUTH_TOKEN");
        const bool fresh = g_gcsTokenFromCommand
                         ? std::chrono::steady_clock::now() - g_gcsTokenTime < std::chrono::minutes(50)
                         : (have && *have);  // a token the user exported is theirs to renew
        if (cmd.empty() || fresh) return true;
#if defined(_WIN32) || defined(_WIN64)
        FILE* pipe = _popen(cmd.c_str(), "r");
#else
        FILE* pipe = popen(cmd.c_str(), "r");
#endif
        if (!pipe) {
            err = "could not run '" + cmd + "'";
            return false;
        }
        std::string token;
        char buf[512];
        while (std::fgets(buf, sizeof(buf), pipe)) token += buf;
#if defined(_WIN32) || defined(_WIN64)
        const int status = _pclose(pipe);
#else
        const int status = pclose(pipe);
#endif
        trim(token);
        if (status != 0 || token.empty() || token.find_first_of(" \t\n") != std::string::npos) {
            err = "'" + cmd + "' did not print a token";
            return false;
        }
        setEnv("GCS_OAUTH_TOKEN", token, true);
        g_gcsTokenTime = std::chrono::steady_clock::now();
        g_gcsTokenFromCommand = true;
        return true;
#endif
    }

#if !defined(__EMSCRIPTEN__)
    // The first of the usual ssh key files that exists
    static std::string defaultSshKey() {
        const char* home = std::getenv("HOME");
        if (!home) return "";
        for (const char* name : {"id_ed25519", "id_ecdsa", "id_rsa"}) {
            const std::string p = std::string(home) + "/.ssh/" + name;
            if (std::filesystem::exists(p)) return p;
        }
        return "";
    }

    void applyRemoteCredentials(CURL* curl, const std::string& url) {
        if (!curl) return;
        if (startsWith(url, "https://storage.googleapis.com/")) {
            const char* token = std::getenv("GCS_OAUTH_TOKEN");
            if (token && *token) {
                // libcurl keeps the list until the handle is cleaned up; one per process is enough
                static thread_local struct curl_slist* headers = nullptr;
                static thread_local std::string lastToken;
                if (lastToken != token) {
                    if (headers) curl_slist_free_all(headers);
                    lastToken = token;
                    headers = curl_slist_append(nullptr, ("Authorization: Bearer " + lastToken).c_str());
                }
                curl_easy_setopt(curl, CURLOPT_HTTPHEADER, headers);
            }
        }
        if (startsWith(url, "sftp://") || startsWith(url, "scp://")) {
            // libcurl keeps pointers to these strings, so they live as long as the thread
            static thread_local std::string key, pub, known;
            const char* k = std::getenv("GW_SSH_KEY");
            key = (k && *k) ? k : defaultSshKey();
            if (!key.empty()) curl_easy_setopt(curl, CURLOPT_SSH_PRIVATE_KEYFILE, key.c_str());
            const char* p = std::getenv("GW_SSH_PUBKEY");
            pub = (p && *p) ? p : "";
            if (!pub.empty()) curl_easy_setopt(curl, CURLOPT_SSH_PUBLIC_KEYFILE, pub.c_str());
            // Host keys are checked against known_hosts, as ssh does
            const char* kh = std::getenv("GW_SSH_KNOWN_HOSTS");
            const char* home = std::getenv("HOME");
            known = (kh && *kh) ? kh : (home ? std::string(home) + "/.ssh/known_hosts" : "");
            if (!known.empty() && std::filesystem::exists(known)) curl_easy_setopt(curl, CURLOPT_SSH_KNOWNHOSTS, known.c_str());
            curl_easy_setopt(curl, CURLOPT_SSH_AUTH_TYPES, (long)CURLSSH_AUTH_ANY);
        }
    }

    size_t WriteCallback(void* contents, size_t size, size_t nmemb, void* userp) {
        ((std::stringstream*)userp)->write((char*)contents, size * nmemb);
        return size * nmemb;
    }

    std::string fetchOnlineFileContent(const std::string& url) {
        const bool viaCurl = startsWith(url, "http://") || startsWith(url, "https://") || startsWith(url, "ftp://")
                          || startsWith(url, "ftps://") || startsWith(url, "sftp://") || startsWith(url, "scp://");
        if (!viaCurl) {
            // s3://, gs:// and anything else htslib knows: it handles their sign-in
            hFILE* fp = hopen(url.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << url << std::endl;
                throw std::runtime_error("Error fetching URL");
            }
            std::string content;
            char buf[65536];
            ssize_t n;
            while ((n = hread(fp, buf, sizeof(buf))) > 0) content.append(buf, (size_t)n);
            const bool failed = n < 0;
            if (hclose(fp) != 0 || failed) {
                std::cerr << "Error: reading " << url << " failed" << std::endl;
                throw std::runtime_error("Error fetching URL");
            }
            return content;
        }
        CURL* curl;
        CURLcode res;
        std::stringstream ss;

        curl = curl_easy_init();
        if(curl) {
            curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
            curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
            curl_easy_setopt(curl, CURLOPT_FAILONERROR, 1L);
            applyRemoteCredentials(curl, url);
            curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, WriteCallback);
            curl_easy_setopt(curl, CURLOPT_WRITEDATA, &ss);
            res = curl_easy_perform(curl);
            curl_easy_cleanup(curl);

            if(res != CURLE_OK) {
                std::cerr << "Error: fetching URL " << url << " failed with error: " << curl_easy_strerror(res) << std::endl;
                throw std::runtime_error("Error fetching URL");
            }
        } else {
            throw std::runtime_error("Error initializing curl");
        }

        return ss.str();
    }
#endif

}
