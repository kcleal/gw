//
// See bundle.h
//
#include "bundle.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cinttypes>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <unordered_set>

#include <zlib.h>
#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif

#include "htslib/bgzf.h"
#include "htslib/faidx.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "bigWig.h"
#include "ini.h"
#include "online/online_files.h"
#include "plot_manager.h"
#include "utils.h"

namespace fs = std::filesystem;

namespace Bundle {

    constexpr long MAX_BASES = 50000000;        // in all the places of a bundle
    constexpr int MAX_VARIANTS = 20000;
    constexpr long long MAX_READ_BYTES = 1LL << 30;  // held in memory
    constexpr long long MAX_WHOLE_FILE = 20LL << 20;  // types that can not be cut are copied up to this size
    constexpr long REFERENCE_PAD = 5000;        // reads reach past the places they are taken from
#ifdef __EMSCRIPTEN__
    constexpr long long MAX_UNPACKED = 1LL << 30;
#else
    constexpr long long MAX_UNPACKED = 8LL << 30;
#endif
    constexpr const char* SESSION = "session.ini";
    constexpr const char* LABELS = "labels.tsv";
    constexpr const char* README = "README.txt";

    struct Source {
        enum Kind { Bam, Bed, Bedpe, Gff, Vcf, Seg, Bcf, BigWig, BigBed, Whole };
        Kind kind;
        std::string path;  // where it is now
        std::string as;    // its name in the bundle
        std::string key;   // its key in the session: bam0, track1, var0
        bool indexed{false};  // written with an index, which its reader wants
    };

    Job::Job() = default;
    Job::~Job() = default;

    using Error = std::runtime_error;
    struct Stopped {};

    // Inside a catch (...). std::exception itself can not be relied on: see the end of main.cpp
    static std::string whatHappened() {
        try { throw; }
        catch (const Stopped&) { return "stopped"; }
        catch (const std::runtime_error& e) { return e.what(); }
        catch (const std::logic_error& e) { return e.what(); }
        catch (const std::bad_alloc&) { return "there is not enough memory"; }
        catch (...) { return "something unexpected went wrong"; }
    }

    std::string sizeText(long long bytes) {
        char text[32];
        if (bytes < 1000000) std::snprintf(text, sizeof(text), "%lld KB", std::max(1LL, (bytes + 500) / 1000));
        else if (bytes < 1000000000) std::snprintf(text, sizeof(text), "%.1f MB", bytes / 1e6);
        else std::snprintf(text, sizeof(text), "%.1f GB", bytes / 1e9);
        return text;
    }

    static std::string lower(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        return s;
    }

    bool isBundle(const std::string& path) { return Utils::endsWith(lower(Online::typedName(path)), ".zip"); }

    static std::string withEnding(std::string path) {
        for (const char* e : {".zip", ".gw"}) if (Utils::endsWith(lower(path), e)) path.resize(path.size() - std::strlen(e));
        return path + ".gw.zip";
    }

    static std::string randomName() {
        std::random_device device;
        std::string s;
        for (int i = 0; i < 16; ++i) s += "abcdefghijklmnopqrstuvwxyz234567"[device() & 31];
        return s;
    }

    // A folder of its own in the system's temporary folder, that only this user can read
    static fs::path makeFolder() {
        const fs::path folder = fs::temp_directory_path() / ("gw-bundle-" + randomName());
        fs::create_directories(folder);
        std::error_code ec;
        fs::permissions(folder, fs::perms::owner_all, ec);
        return folder;
    }

    // The folder of the bundle that is open, removed when another is opened and when GW closes
    struct Unpacked {
        std::vector<fs::path> folders;
        void keepOnly(const fs::path& folder) {
            for (const auto& f : folders) if (f != folder) { std::error_code ec; fs::remove_all(f, ec); }
            folders.assign(folder.empty() ? 0 : 1, folder);
        }
        ~Unpacked() { keepOnly({}); }
    };
    static Unpacked unpacked;

    // ------------------------------------------------------------------ places

    // One file may call a chromosome chr1 and another 1
    static std::string bare(const std::string& chrom) {
        std::string s = Utils::startsWith(chrom, "chr") ? chrom.substr(3) : chrom;
        return s == "M" ? "MT" : s;
    }

    static void tidy(Places& places) {
        for (auto& p : places) {
            auto& v = p.second;
            std::sort(v.begin(), v.end());
            std::vector<std::pair<long, long>> joined;
            for (const auto& i : v) {
                if (!joined.empty() && i.first <= joined.back().second) joined.back().second = std::max(joined.back().second, i.second);
                else joined.push_back(i);
            }
            v = std::move(joined);
        }
    }

    static bool within(const std::vector<std::pair<long, long>>* spans, long start, long end) {
        if (!spans) return false;
        end = std::max(end, start + 1);
        auto it = std::upper_bound(spans->begin(), spans->end(), start, [](long v, const auto& i) { return v < i.second; });
        return it != spans->end() && it->first < end;
    }

    static const std::vector<std::pair<long, long>>* spansOf(const Places& places, const std::string& chrom) {
        auto it = places.find(chrom);
        return it == places.end() ? nullptr : &it->second;
    }

    // ------------------------------------------------------------------ choosing what goes in

    static std::string fileNameOf(const std::string& path) {
        std::string name = Utils::isRemote(path) ? path.substr(0, path.find_first_of("?#")) : path;
        name = name.substr(name.find_last_of("/\\") + 1);
        for (char& c : name) if ((unsigned char)c < 32 || std::strchr("<>:\"|?*\\/", c)) c = '_';
        if (name.empty() || name[0] == '.') name = "file" + name;
        return name.size() > 150 ? name.substr(name.size() - 150) : name;
    }

    static std::string withExtension(const std::string& name, std::initializer_list<const char*> known) {
        const std::string l = lower(name);
        for (const char* e : known) if (Utils::endsWith(l, e)) return name;
        return name + *known.begin();
    }

    static bool isCompressed(const std::string& name) {
        const std::string l = lower(name);
        return Utils::endsWith(l, ".gz") || Utils::endsWith(l, ".bgz");
    }

    static bool describe(Source& s, HGW::FType type, const std::string& name) {
        switch (type) {
            case HGW::BIGWIG: s.kind = Source::BigWig; s.as = withExtension(name, {".bw", ".bigwig"}); return true;
            case HGW::BIGBED: s.kind = Source::BigBed; s.as = withExtension(name, {".bb", ".bigbed"}); return true;
            case HGW::GFF3_IDX: s.kind = Source::Gff; s.as = withExtension(name, {".gff3.gz", ".gff.gz", ".gff3.bgz", ".gff.bgz"}); break;
            case HGW::GTF_IDX: s.kind = Source::Gff; s.as = withExtension(name, {".gtf.gz", ".gtf.bgz"}); break;
            case HGW::GFF3_NOI: s.kind = Source::Gff; s.as = withExtension(name, {".gff3", ".gff"}); break;
            case HGW::GTF_NOI: s.kind = Source::Gff; s.as = withExtension(name, {".gtf"}); break;
            case HGW::BED_IDX: s.kind = Source::Bed; s.as = withExtension(name, {".bed.gz", ".bed.bgz", "peak.gz", "peak.bgz"}); break;
            case HGW::BED_NOI: s.kind = Source::Bed; s.as = withExtension(name, {".bed", "peak"}); break;
            case HGW::BEDGRAPH: s.kind = Source::Bed; s.as = withExtension(name, {".bedgraph", ".bdg", ".bedgraph.gz", ".bdg.gz", ".bedgraph.bgz", ".bdg.bgz"}); break;
            case HGW::BEDPE: s.kind = Source::Bedpe; s.as = withExtension(name, {".bedpe", ".bedpe.gz", ".bedpe.bgz"}); return true;
            case HGW::SEG: s.kind = Source::Seg; s.as = withExtension(name, {".seg", ".seg.gz", ".seg.bgz", ".seg.txt"}); return true;
            case HGW::VCF_IDX: s.kind = Source::Vcf; s.as = withExtension(name, {".vcf.gz", ".vcf.bgz"}); break;
            case HGW::VCF_NOI: s.kind = Source::Vcf; s.as = withExtension(name, {".vcf"}); break;
            case HGW::BCF_IDX: s.kind = Source::Bcf; s.as = withExtension(name, {".bcf"}); break;
            case HGW::PAF_NOI:
            case HGW::GW_LABEL: s.kind = Source::Whole; s.as = name; return true;
            default: return false;
        }
        s.indexed = isCompressed(s.as) || s.kind == Source::Bcf;
        return true;
    }

    // The rows of a label file for variants in these places
    static std::string labelsWithin(const std::string& text, const Places& bareNames) {
        std::istringstream in(text);
        std::string line, out;
        bool any = false;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') { out += line + "\n"; continue; }
            const auto cols = Utils::split(line, '\t');
            if (cols.size() < 2) continue;
            const long pos = std::strtol(cols[1].c_str(), nullptr, 10);
            if (!within(spansOf(bareNames, bare(cols[0])), pos - 1, pos + 1)) continue;
            out += line + "\n";
            any = true;
        }
        return any ? out : "";
    }

    static Places byBareName(const Places& places) {
        Places out;
        for (const auto& p : places) {
            auto& v = out[bare(p.first)];
            v.insert(v.end(), p.second.begin(), p.second.end());
        }
        tidy(out);
        return out;
    }

    std::shared_ptr<Job> prepare(Manager::GwPlot& plot, const std::string& target, const Options& options) {
        auto job = std::make_shared<Job>();
        auto stop = [&](const std::string& why) { job->error = why; return job; };
        job->options = options;
        job->target = withEnding(target);
        job->threads = std::max(1, plot.opts.threads);
        const long pad = std::max(0, options.pad);
        auto add = [&](const Utils::Region& r, long extra) {
            if (r.chrom.empty()) return;
            job->places[r.chrom].emplace_back(std::max(0L, (long)r.start - 1 - extra), (long)r.end + extra);
        };
        const bool tiles = plot.mode == Manager::Show::TILED ||
                           (plot.mode == Manager::Show::SETTINGS && plot.last_mode == Manager::Show::TILED);
        auto usable = [&](const HGW::GwVariantTrack& v) { return v.type != HGW::TrackType::IMAGES && !options.leave.count(v.path); };
        if (options.allVariants) {
            int n = 0;
            for (auto& v : plot.variantTracks) {
                if (!usable(v)) continue;
                v.iterateToIndex(MAX_VARIANTS - n + 1);  // read as they are needed otherwise
                n += (int)v.multiRegions.size();
                if (n > MAX_VARIANTS) return stop("there are more than " + std::to_string(MAX_VARIANTS) + " variants. Open a file with fewer of them");
                for (const auto& sites : v.multiRegions) for (const auto& r : sites) add(r, std::max(0L, pad - plot.opts.pad));
            }
            if (n == 0) return stop("no variant file with variants in it is open");
        } else if (tiles && plot.currentVarTrack) {
            if (!usable(*plot.currentVarTrack)) return stop("this view is of images. Open a region first");
            const auto& v = *plot.currentVarTrack;
            const size_t from = (size_t)std::max(0, v.blockStart), to = from + (size_t)(plot.opts.number.x * plot.opts.number.y);
            for (size_t i = from; i < std::min(to, v.multiRegions.size()); ++i) for (const auto& r : v.multiRegions[i]) add(r, pad);
        }
        if (!tiles) for (const auto& r : plot.regions) add(r, pad);
        tidy(job->places);
        for (const auto& p : job->places) for (const auto& i : p.second) job->bases += i.second - i.first;
        if (job->bases == 0) return stop("nothing is in view. Go to a region first");
        if (job->bases > MAX_BASES) {
            return stop("the view covers " + std::to_string(job->bases / 1000000) + " Mb, and a bundle can hold " + std::to_string(MAX_BASES / 1000000) + " Mb. Zoom in first");
        }

        // The session as it would be saved, which has every setting of the view
        mINI::INIStructure ini;
        const fs::path temporary = fs::temp_directory_path() / ("gw-bundle-" + randomName() + ".ini");
        plot.saveSession(temporary.string());
        mINI::INIFile(temporary.string()).read(ini);
        std::error_code ec;
        fs::remove(temporary, ec);
        if (!ini.has("data") || !ini.has("show")) return stop("could not write to " + temporary.parent_path().string());
        for (const auto& section : ini) for (const auto& kv : section.second) job->session[section.first][kv.first] = kv.second;
        auto& data = job->session["data"];
        auto& show = job->session["show"];
        auto& general = job->session["general"];
        for (const char* own : {"dimensions", "window_position", "font", "font_size", "system_font_size", "custom_theme_name"}) general.erase(own);
        general["custom_theme"] = "false";  // it is a file of this computer
        show.erase("bundle");
        show.erase("bundle_folder");

        auto newSource = [&](const std::string& path, const std::string& key) {
            Source s;
            s.kind = Source::Whole;
            s.path = path;
            s.key = key;
            return s;
        };
        auto keep = [&](Source s) {
            s.as = std::to_string(job->sources.size() + 1) + "/" + s.as;
            data[s.key] = s.as;
            job->sources.push_back(std::move(s));
        };
        auto drop = [&](const std::string& key) {
            data.erase(key);
            size_t digit = key.find_first_of("0123456789");
            const std::string what = key.substr(0, digit), n = key.substr(digit);
            for (const char* setting : {"_hidden", "_height", "_fit", "_scroll", "_scale"}) show.erase(what + setting + n);
            if (what == "var") show.erase(key);
        };
        bool everyBam = true;
        int bams = 0;
        std::vector<std::string> names;
        for (size_t i = 0; i < plot.bam_paths.size(); ++i) {
            const std::string key = "bam" + std::to_string(i);
            if (options.leave.count(plot.bam_paths[i])) { drop(key); everyBam = false; continue; }
            Source s = newSource(plot.bam_paths[i], key);
            s.kind = Source::Bam;
            s.as = fileNameOf(Online::typedName(s.path));
            if (Utils::endsWith(lower(s.as), ".cram")) s.as = s.as.substr(0, s.as.size() - 5);
            s.as = withExtension(s.as, {".bam"});
            keep(s);
            const auto name = plot.bam_labels.find(plot.bam_paths[i]);  // a given name is shown even when labels are off
            if (name != plot.bam_labels.end() && !name->second.empty()) names.push_back("name bam" + std::to_string(bams) + " " + name->second);
            else if (Utils::endsWith(lower(plot.bam_paths[i]), ".cram") && plot.opts.data_labels) names.push_back("name bam" + std::to_string(bams) + " " + plot.bamLabel((int)i));
            ++bams;
        }
        size_t t = 0;
        for (const auto& track : plot.tracks) {
            if (track.kind == HGW::ROI || track.kind == HGW::INTRON || track.kind == HGW::MOTIF) continue;  // commands bring these back
            const std::string key = "track" + std::to_string(t++);
            Source s = newSource(track.path, key);
            if (options.leave.count(track.path) || !describe(s, track.kind, fileNameOf(track.path))) { drop(key); continue; }
            keep(s);
        }
        bool everyVariant = true;
        for (size_t i = 0; i < plot.variantTracks.size(); ++i) {
            const auto& v = plot.variantTracks[i];
            const std::string key = "var" + std::to_string(i);
            Source s = newSource(v.path, key);
            const std::string name = fileNameOf(v.path), l = lower(Online::typedName(v.path));
            const bool bed = Utils::endsWith(l, ".bed") || Utils::endsWith(l, ".bed.gz");
            const HGW::FType type = Utils::endsWith(l, ".bcf") ? HGW::BCF_IDX : bed ? (isCompressed(l) ? HGW::BED_IDX : HGW::BED_NOI)
                                                                                     : isCompressed(l) ? HGW::VCF_IDX : HGW::VCF_NOI;
            if (!usable(v) || !describe(s, type, name)) { drop(key); everyVariant = false; continue; }
            keep(s);
            if (!options.allVariants) show[key] = "0";
        }
        if (!everyVariant) { show.erase("selected_file"); show.erase("open_variant"); }
        else if (plot.currentVarTrack && plot.liveVariantIndex >= 0 && plot.liveVariantIndex < (int)plot.currentVarTrack->multiLabels.size()) {
            const auto& live = plot.currentVarTrack->multiLabels[plot.liveVariantIndex];
            job->variantChrom = live.chrom;
            job->variantPos = live.pos;
            job->variantId = live.variantId;
        }
        if (!options.leave.count(plot.reference)) job->reference = plot.reference;
        if (job->reference.empty()) data.erase("genome_path");
        else {
            std::string name = fileNameOf(Online::typedName(job->reference));
            for (const char* e : {".gz", ".bgz", ".fasta", ".fa", ".fna", ".2bit"}) {
                if (Utils::endsWith(lower(name), e)) name = name.substr(0, name.size() - std::strlen(e));
            }
            data["genome_path"] = "reference/" + name + ".fa.gz";
        }
        if (data.count("ideogram_path")) {
            Source s = newSource(data["ideogram_path"], "ideogram_path");
            s.as = fileNameOf(s.path);
            const auto size = Utils::isRemote(s.path) ? 0 : fs::file_size(s.path, ec);
            if (ec || size == 0 || (long long)size > MAX_WHOLE_FILE) data.erase("ideogram_path");
            else keep(s);
        }

        auto& commands = job->session["commands"];
        std::vector<std::string> kept;
        for (size_t i = 0; commands.count(std::to_string(i)); ++i) {
            const std::string& c = commands[std::to_string(i)];
            if (everyBam || !Utils::startsWith(c, "introns")) kept.push_back(c);  // these name an alignment file by its number
        }
        commands.clear();
        names.insert(names.end(), kept.begin(), kept.end());
        for (size_t i = 0; i < names.size(); ++i) commands[std::to_string(i)] = names[i];

        if (!plot.variantTracks.empty()) {
            const std::string text = plot.labelText();
            job->labels = labelsWithin(text, byBareName(job->places));
        }
        return job;
    }

    // ------------------------------------------------------------------ cutting files down

    struct Closer {
        void operator()(htsFile* f) const { hts_close(f); }
        void operator()(sam_hdr_t* h) const { sam_hdr_destroy(h); }
        void operator()(hts_idx_t* i) const { hts_idx_destroy(i); }
        void operator()(hts_itr_t* i) const { hts_itr_destroy(i); }
        void operator()(bam1_t* b) const { bam_destroy1(b); }
        void operator()(bcf1_t* b) const { bcf_destroy(b); }
        void operator()(bcf_hdr_t* h) const { bcf_hdr_destroy(h); }
        void operator()(tbx_t* t) const { tbx_destroy(t); }
        void operator()(faidx_t* f) const { fai_destroy(f); }
        void operator()(BGZF* f) const { bgzf_close(f); }
        void operator()(bigWigFile_t* f) const { bwClose(f); }
        void operator()(bwOverlappingIntervals_t* i) const { bwDestroyOverlappingIntervals(i); }
        void operator()(bbOverlappingEntries_t* i) const { bbDestroyOverlappingEntries(i); }
        void operator()(hFILE* f) const { hclose_abruptly(f); }
        void operator()(char* s) const { std::free(s); }
    };
    template<class T> using Own = std::unique_ptr<T, Closer>;

    struct Text {
        kstring_t s{0, 0, nullptr};
        Text() = default;
        Text(const Text&) = delete;
        Text& operator=(const Text&) = delete;
        ~Text() { std::free(s.s); }
    };

    // A chromosome by the name a file has for it
    template<class Find> static int findChrom(const std::string& chrom, Find find) {
        const std::string b = bare(chrom);
        for (const std::string& name : {chrom, b, "chr" + b, std::string(b == "MT" ? "chrM" : b), std::string(b == "MT" ? "M" : b)}) {
            const int tid = find(name.c_str());
            if (tid >= 0) return tid;
        }
        return -1;
    }

    using Tick = std::function<void(float)>;  // throws Stopped

    // Leaves out what says how and where the file was made
    static void cleanHeader(Own<sam_hdr_t>& header) {
        sam_hdr_t* h = header.get();
        for (const char* type : {"PG", "SQ"}) {
            const int n = sam_hdr_count_lines(h, type);
            const char *id = type[0] == 'P' ? "ID" : "SN";
            for (int i = 0; i < n; ++i) {
                Text name;
                if (sam_hdr_find_tag_pos(h, type, i, id, &name.s) != 0) continue;
                for (const char* tag : {"CL", "DS", "UR"}) {
                    Text value;
                    if (sam_hdr_find_tag_id(h, type, id, name.s.s, tag, &value.s) == 0) sam_hdr_remove_tag_id(h, type, id, name.s.s, tag);
                }
            }
        }
        if (sam_hdr_count_lines(h, "CO") <= 0) return;
        // Older versions of htslib do not remove comments when asked to
        std::istringstream all(std::string(sam_hdr_str(h), sam_hdr_length(h)));
        std::string line, text;
        while (std::getline(all, line)) if (line.compare(0, 3, "@CO") != 0) text += line + "\n";
        Own<sam_hdr_t> without(sam_hdr_parse(text.size(), text.c_str()));
        if (!without || sam_hdr_nref(without.get()) != sam_hdr_nref(h)) throw Error("could not take the comments out of a BAM header");
        header = std::move(without);
    }

    static long cutBam(const Source& src, const std::string& to, const Job& job, Places& extra, std::vector<std::string>& notes, const Tick& tick) {
        const std::string name = fileNameOf(src.path);
        Own<htsFile> in(sam_open(src.path.c_str(), "r"));
        if (!in) throw Error("could not open " + src.path);
        if (!job.reference.empty()) hts_set_fai_filename(in.get(), job.reference.c_str());
        Own<sam_hdr_t> hdr(sam_hdr_read(in.get()));
        if (!hdr) throw Error(src.path + " has no readable SAM header");
        Own<hts_idx_t> index(sam_index_load2(in.get(), src.path.c_str(), Online::indexPath(src.path)));
        if (!index) throw Error("could not read the index of " + src.path);

        std::vector<Own<bam1_t>> reads;
        long long bytes = 0;
        Own<bam1_t> b(bam_init1());
        auto take = [&]() {
            bytes += b->l_data + (long long)sizeof(bam1_t);
            if (bytes > MAX_READ_BYTES) throw Error("there are too many reads in " + name + ". Choose a smaller region or less padding");
            reads.push_back(std::move(b));
            b.reset(bam_init1());
        };
        std::map<int, std::vector<std::pair<long, long>>> taken;  // by the file's own numbering
        for (const auto& p : job.places) {
            const int tid = findChrom(p.first, [&](const char* n) { return sam_hdr_name2tid(hdr.get(), n); });
            if (tid >= 0) taken[tid] = p.second;
        }
        std::unordered_set<std::string> wanted;
        std::map<int, std::vector<std::pair<long, long>>> elsewhere;
        auto want = [&](int tid, long pos) {
            if (tid < 0 || pos < 0) return false;
            const auto it = taken.find(tid);
            if (it != taken.end() && within(&it->second, pos, pos + 1)) return false;
            auto& v = elsewhere[tid];
            if (v.empty() || v.back().first != pos) v.emplace_back(pos, pos + 1);
            return true;
        };
        long n = 0;
        for (const auto& p : taken) {
            long before = -1;  // the end of the previous place
            for (const auto& span : p.second) {
                Own<hts_itr_t> it(sam_itr_queryi(index.get(), p.first, span.first, span.second));
                int r = -1;
                while (it && (r = sam_itr_next(in.get(), it.get(), b.get())) >= 0) {
                    if ((++n & 1023) == 0) tick(0.5f);
                    if (b->core.pos < before) continue;  // it was in that place as well
                    if (job.options.mates) {
                        bool out = (b->core.flag & BAM_FPAIRED) && !(b->core.flag & BAM_FMUNMAP) && want(b->core.mtid, (long)b->core.mpos);
                        if (const uint8_t* sa = bam_aux_get(b.get(), "SA")) {  // chrom,pos,strand,cigar,mapq,edits;...
                            const char* text = bam_aux2Z(sa);
                            for (const auto& part : Utils::split(text ? std::string(text) : std::string(), ';')) {
                                const auto cols = Utils::split(part, ',');
                                if (cols.size() < 2) continue;
                                out = want(sam_hdr_name2tid(hdr.get(), cols[0].c_str()), std::strtol(cols[1].c_str(), nullptr, 10) - 1) || out;
                            }
                        }
                        if (out) wanted.insert(bam_get_qname(b.get()));
                    }
                    take();
                }
                if (r < -1) throw Error("could not read all of " + src.path);
                before = span.second;
            }
        }
        // The other halves, a few at a time from each place
        size_t looked = 0, places = 0;
        for (auto& p : elsewhere) {
            std::sort(p.second.begin(), p.second.end());
            std::vector<std::pair<long, long>> joined;
            for (const auto& i : p.second) {
                if (!joined.empty() && i.first - joined.back().second < 1000) joined.back().second = i.second;
                else joined.push_back(i);
            }
            p.second = std::move(joined);
            places += p.second.size();
        }
        constexpr size_t MOST = 500;
        for (const auto& p : elsewhere) {
            const auto mine = taken.find(p.first);
            for (const auto& span : p.second) {
                if (++looked > MOST) break;
                tick(0.5f + 0.4f * (float)looked / (float)std::min(places, MOST));
                Own<hts_itr_t> it(sam_itr_queryi(index.get(), p.first, span.first, span.second));
                bool any = false;
                long lastEnd = span.second;
                while (it && sam_itr_next(in.get(), it.get(), b.get()) >= 0) {
                    if (b->core.pos < span.first || !wanted.count(bam_get_qname(b.get()))) continue;
                    if (mine != taken.end() && within(&mine->second, (long)b->core.pos, (long)bam_endpos(b.get()))) continue;
                    lastEnd = std::max(lastEnd, (long)bam_endpos(b.get()));
                    any = true;
                    take();
                }
                if (any) extra[sam_hdr_tid2name(hdr.get(), p.first)].emplace_back(span.first, lastEnd);
            }
        }
        if (looked > MOST) {
            notes.push_back("Reads of " + name + " have mates or split parts in " + std::to_string(places) + " other places. Those of the first " + std::to_string(MOST) + " are in the bundle");
        }

        std::stable_sort(reads.begin(), reads.end(), [](const Own<bam1_t>& x, const Own<bam1_t>& y) {
            return x->core.tid != y->core.tid ? (uint32_t)x->core.tid < (uint32_t)y->core.tid : x->core.pos < y->core.pos;
        });
        hts_pos_t longest = 0;
        for (int i = 0; i < sam_hdr_nref(hdr.get()); ++i) longest = std::max(longest, sam_hdr_tid2len(hdr.get(), i));
        cleanHeader(hdr);
        {
            Own<htsFile> out(sam_open(to.c_str(), "wb"));
            if (!out || sam_hdr_write(out.get(), hdr.get()) < 0) throw Error("could not write " + to);
#ifndef __EMSCRIPTEN__
            hts_set_threads(out.get(), job.threads);
#endif
            for (size_t i = 0; i < reads.size(); ++i) {
                if ((i & 4095) == 0) tick(0.9f);
                if (sam_write1(out.get(), hdr.get(), reads[i].get()) < 0) throw Error("could not write " + to);
            }
            if (hts_close(out.release()) < 0) throw Error("could not write " + to);
        }
        if (sam_index_build(to.c_str(), longest > (1LL << 29) - 1 ? 14 : 0) < 0) throw Error("could not index the reads of " + name);
        return (long)reads.size();
    }

    // Where a line of text says it is. False for headers, comments and lines that are not understood
    struct Spot { std::string chrom, chrom2; long start{0}, end{0}, start2{0}, end2{0}; };

    static bool spotOf(Source::Kind kind, const char* line, size_t length, Spot& s) {
        if (length == 0 || line[0] == '#') return false;
        const char* col[10];
        size_t len[10];
        int n = 0;
        for (size_t i = 0, from = 0; i <= length && n < 10; ++i) {
            if (i != length && line[i] != '\t') continue;
            col[n] = line + from;
            len[n++] = i - from;
            from = i + 1;
        }
        auto number = [&](int c, long& out) {
            char* end = nullptr;
            out = std::strtol(col[c], &end, 10);
            return end > col[c];
        };
        s.chrom2.clear();
        auto name = [&](int c) { return std::string(col[c], len[c]); };
        switch (kind) {
            case Source::Bed:
            case Source::Bedpe:
                if (n < 3 || !number(1, s.start) || !number(2, s.end)) return false;
                s.chrom = name(0);
                if (kind == Source::Bedpe && n >= 6 && number(4, s.start2) && number(5, s.end2)) s.chrom2 = name(3);
                return true;
            case Source::Gff:
                if (n < 5 || !number(3, s.start) || !number(4, s.end)) return false;
                s.chrom = name(0);
                --s.start;
                return true;
            case Source::Seg:
                if (n < 4 || !number(2, s.start) || !number(3, s.end)) return false;
                s.chrom = name(1);
                return true;
            case Source::Vcf: {
                if (n < 5 || !number(1, s.start)) return false;
                s.chrom = name(0);
                --s.start;
                s.end = s.start + (long)len[3];
                if (n > 7) {
                    const std::string info(col[7], len[7]);
                    const size_t at = info.compare(0, 4, "END=") == 0 ? 0 : info.find(";END=");
                    if (at != std::string::npos) s.end = std::max(s.end, std::strtol(info.c_str() + at + (at ? 5 : 4), nullptr, 10));
                }
                return true;
            }
            default:
                return false;
        }
    }

    // A variant is in a place when one of its ends is: a large one can go past on both sides
    static bool shown(Source::Kind kind, const Spot& s, const Places& where) {
        const auto* spans = spansOf(where, bare(s.chrom));
        if (within(spans, s.start, s.end)) return true;
        return kind == Source::Bedpe && !s.chrom2.empty() && within(spansOf(where, bare(s.chrom2)), s.start2, s.end2);
    }

    // Goes through the lines of a text file that may be in these places, and all of its header
    static void eachLine(const Source& src, const Places& where, bool everything, const Tick& tick, const std::function<void(const char*, size_t, bool)>& use) {
        Own<BGZF> in(bgzf_open(src.path.c_str(), "r"));
        if (!in) throw Error("could not open " + src.path);
        std::error_code ec;
        const double size = Utils::isRemote(src.path) ? 0 : (double)fs::file_size(src.path, ec);
        Own<tbx_t> index;
        if (src.indexed && !everything && isCompressed(Online::typedName(src.path))) index.reset(tbx_index_load3(src.path.c_str(), Online::indexPath(src.path), HTS_IDX_SILENT_FAIL));
        Text line;
        long n = 0;
        int r;
        Spot spot;
        while ((r = bgzf_getline(in.get(), '\n', &line.s)) >= 0) {
            if ((++n & 4095) == 0) tick(size > 0 && !ec ? (float)std::min(1.0, htell(in->fp) / size) : 0.5f);
            size_t length = line.s.l;
            if (length && line.s.s[length - 1] == '\r') line.s.s[--length] = 0;
            const bool feature = spotOf(src.kind, line.s.s, length, spot);
            if (feature && index) break;  // the rest is looked up
            use(line.s.s, length, feature);
        }
        if (r < -1) throw Error("could not read all of " + src.path);
        if (!index) return;
        Own<htsFile> file(hts_open(src.path.c_str(), "r"));
        if (!file) throw Error("could not open " + src.path);
        for (const auto& p : where) {
            const int tid = findChrom(p.first, [&](const char* c) { return tbx_name2id(index.get(), c); });
            if (tid < 0) continue;
            long before = -1;
            for (const auto& span : p.second) {
                Own<hts_itr_t> it(tbx_itr_queryi(index.get(), tid, span.first, span.second));
                while (it && tbx_itr_next(file.get(), index.get(), it.get(), &line.s) >= 0) {
                    if ((++n & 1023) == 0) tick(0.5f);
                    if (!spotOf(src.kind, line.s.s, line.s.l, spot) || spot.start < before) continue;
                    use(line.s.s, line.s.l, true);
                }
                before = span.second;
            }
        }
    }

    // Records of whole sequences, which say nothing about where the genes in view end
    static bool wholeSequence(const char* line) {
        const char* a = std::strchr(line, '\t');
        a = a ? std::strchr(a + 1, '\t') : nullptr;
        if (!a) return false;
        const char* e = std::strchr(++a, '\t');
        const std::string type(a, e ? (size_t)(e - a) : std::strlen(a));
        return type == "region" || type == "chromosome" || type == "contig" || type == "scaffold" || type == "supercontig";
    }

    static void cutText(const Source& src, const std::string& to, const Job& job, const Tick& tick) {
        Places where = byBareName(job.places);
        const bool everything = job.options.allVariants && src.key.compare(0, 3, "var") == 0;
        Spot spot;
        if (src.kind == Source::Gff) {
            // Genes are kept whole, so that their exons can still be counted
            Places wider = where;
            eachLine(src, where, false, [&](float f) { tick(f * 0.5f); }, [&](const char* line, size_t length, bool feature) {
                if (!feature || wholeSequence(line) || !spotOf(src.kind, line, length, spot) || !shown(src.kind, spot, where)) return;
                if (spot.end - spot.start < 5000000) wider[bare(spot.chrom)].emplace_back(spot.start, spot.end);
            });
            tidy(wider);
            where = std::move(wider);
        }
        const bool compress = isCompressed(src.as);
        Own<BGZF> out(bgzf_open(to.c_str(), compress ? "w" : "wu"));
        if (!out) throw Error("could not write " + to);
        eachLine(src, where, everything, tick, [&](const char* line, size_t length, bool feature) {
            if (feature && !everything && (!spotOf(src.kind, line, length, spot) || !shown(src.kind, spot, where))) return;
            if (bgzf_write(out.get(), line, length) < 0 || bgzf_write(out.get(), "\n", 1) < 0) throw Error("could not write " + to);
        });
        if (bgzf_close(out.release()) < 0) throw Error("could not write " + to);
        if (!src.indexed) return;
        const tbx_conf_t& conf = src.kind == Source::Vcf ? tbx_conf_vcf : src.kind == Source::Gff ? tbx_conf_gff : tbx_conf_bed;
        if (tbx_index_build(to.c_str(), 0, &conf) < 0 && tbx_index_build(to.c_str(), 14, &conf) < 0 && src.kind == Source::Vcf) {
            throw Error("could not index " + src.as + ": it is not sorted");  // the others can be read without
        }
    }

    static void cutBcf(const Source& src, const std::string& to, const Job& job, const Tick& tick) {
        const Places where = byBareName(job.places);
        const bool everything = job.options.allVariants && src.key.compare(0, 3, "var") == 0;
        Own<htsFile> in(bcf_open(src.path.c_str(), "r"));
        Own<bcf_hdr_t> hdr(in ? bcf_hdr_read(in.get()) : nullptr);
        if (!hdr) throw Error("could not open " + src.path);
        Own<htsFile> out(bcf_open(to.c_str(), "wb"));
        if (!out || bcf_hdr_write(out.get(), hdr.get()) < 0) throw Error("could not write " + to);
        Own<bcf1_t> v(bcf_init());
        Own<hts_idx_t> index(everything ? nullptr : bcf_index_load3(src.path.c_str(), Online::indexPath(src.path), HTS_IDX_SILENT_FAIL));
        long n = 0;
        auto put = [&]() { if (bcf_write(out.get(), hdr.get(), v.get()) < 0) throw Error("could not write " + to); };
        if (index) {
            std::map<int, std::vector<std::pair<long, long>>> order;  // the index of the copy wants the file's own order
            for (const auto& p : where) {
                const int tid = findChrom(p.first, [&](const char* c) { return bcf_hdr_name2id(hdr.get(), c); });
                if (tid >= 0) order[tid] = p.second;
            }
            for (const auto& p : order) {
                long before = -1;
                for (const auto& span : p.second) {
                    Own<hts_itr_t> it(bcf_itr_queryi(index.get(), p.first, span.first, span.second));
                    while (it && bcf_itr_next(in.get(), it.get(), v.get()) >= 0) {
                        if ((++n & 1023) == 0) tick(0.5f);
                        if (v->pos >= before) put();
                    }
                    before = span.second;
                }
            }
        } else {
            while (bcf_read(in.get(), hdr.get(), v.get()) >= 0) {
                if ((++n & 1023) == 0) tick(0.5f);
                if (everything || within(spansOf(where, bare(bcf_hdr_id2name(hdr.get(), v->rid))), (long)v->pos, (long)(v->pos + v->rlen))) put();
            }
        }
        if (hts_close(out.release()) < 0) throw Error("could not write " + to);
        if (bcf_index_build(to.c_str(), 14) < 0) throw Error("could not index " + src.as);
    }

    static void cutBigWig(const Source& src, const std::string& to, const Job& job, const Tick& tick) {
        Own<bigWigFile_t> in(bwOpen(src.path.c_str(), nullptr, "r"));
        if (!in || !in->cl) throw Error("could not open " + src.path);
        std::map<int, std::vector<std::pair<long, long>>> order;
        for (const auto& p : job.places) {
            const int tid = findChrom(p.first, [&](const char* c) { const uint32_t id = bwGetTid(in.get(), c); return id == UINT32_MAX ? -1 : (int)id; });
            if (tid >= 0) order[tid] = p.second;
        }
        Own<bigWigFile_t> out(bwOpen(to.c_str(), nullptr, "w"));
        if (!out || bwCreateHdr(out.get(), 10)) throw Error("could not write " + to);
        out->cl = bwCreateChromList(in->cl->chrom, in->cl->len, in->cl->nKeys);
        if (!out->cl || bwWriteHdr(out.get())) throw Error("could not write " + to);
        bool any = false;
        for (const auto& p : order) {
            const char* chrom = in->cl->chrom[p.first];
            const long length = in->cl->len[p.first];
            long before = 0;
            for (const auto& span : p.second) {
                if (span.first >= length) continue;
                tick(0.5f);
                Own<bwOverlappingIntervals_t> got(bwGetOverlappingIntervals(in.get(), chrom, (uint32_t)span.first, (uint32_t)std::min(length, span.second)));
                if (!got) throw Error("could not read " + src.path);
                uint32_t first = 0;
                while (first < got->l && (long)got->start[first] < before) ++first;  // it was in the previous place as well
                if (first < got->l) {
                    const uint32_t n = got->l - first;
                    const std::vector<const char*> names(n, chrom);
                    if (bwAddIntervals(out.get(), names.data(), got->start + first, got->end + first, got->value + first, n)) throw Error("could not write " + to);
                    before = got->end[got->l - 1];
                    any = true;
                }
            }
        }
        if (!any && in->cl->nKeys > 0) {  // libBigWig writes no readable index for a file with nothing in it
            const char* chrom = in->cl->chrom[0];
            const uint32_t start = 0, end = 1;
            const float value = 0;
            if (bwAddIntervals(out.get(), &chrom, &start, &end, &value, 1)) throw Error("could not write " + to);
        }
    }

    // libBigWig can not write this type, so it becomes a BED
    static void bigBedToBed(const Source& src, const std::string& to, const Job& job, const Tick& tick) {
        Own<bigWigFile_t> in(bbOpen(src.path.c_str(), nullptr));
        if (!in || !in->cl) throw Error("could not open " + src.path);
        std::ofstream out(to, std::ios::binary);
        for (const auto& p : job.places) {
            const int tid = findChrom(p.first, [&](const char* c) { const uint32_t id = bwGetTid(in.get(), c); return id == UINT32_MAX ? -1 : (int)id; });
            if (tid < 0) continue;
            long before = -1;
            for (const auto& span : p.second) {
                if (span.first >= (long)in->cl->len[tid]) continue;
                tick(0.5f);
                Own<bbOverlappingEntries_t> got(bbGetOverlappingEntries(in.get(), in->cl->chrom[tid], (uint32_t)span.first,
                                                                        (uint32_t)std::min((long)in->cl->len[tid], span.second), 1));
                for (uint32_t i = 0; got && i < got->l; ++i) {
                    if ((long)got->start[i] < before) continue;
                    out << in->cl->chrom[tid] << '\t' << got->start[i] << '\t' << got->end[i];
                    if (got->str && got->str[i] && *got->str[i]) out << '\t' << got->str[i];
                    out << '\n';
                }
                before = span.second;
            }
        }
        if (!out.flush()) throw Error("could not write " + to);
    }

    // Each chromosome with something in it at its full length, with N for all but these places. The N make
    // blocks of a compressed file that are all the same, so a long chromosome costs little time or space
    static void cutReference(const Job& job, const Places& extra, const std::string& to, const Tick& tick) {
        Own<faidx_t> fai(fai_load(job.reference.c_str()));
        if (!fai) throw Error("could not open the reference " + job.reference);
        std::map<int, std::vector<std::pair<long, long>>> order;
        const int count = faidx_nseq(fai.get());
        std::map<std::string, int> ids;
        for (int i = 0; i < count; ++i) ids.emplace(faidx_iseq(fai.get(), i), i);
        for (const auto* places : {&job.places, &extra}) {
            for (const auto& p : *places) {
                const int tid = findChrom(p.first, [&](const char* c) { const auto it = ids.find(c); return it == ids.end() ? -1 : it->second; });
                if (tid < 0) continue;
                for (const auto& i : p.second) order[tid].emplace_back(std::max(0L, i.first - REFERENCE_PAD), i.second + REFERENCE_PAD);
            }
        }
        if (order.empty()) throw Error("the reference has none of the chromosomes in view");

        constexpr long LINE = 65279;  // with its line break, exactly what one block holds
        std::ofstream out(to, std::ios::binary), index(to + ".gzi", std::ios::binary), names(to + ".fai", std::ios::binary);
        uint64_t written = 0, uncompressed = 0;
        std::vector<uint64_t> blocks;
        auto block = [&](const std::string& text, std::string* keep) {
            std::string packed(BGZF_MAX_BLOCK_SIZE, '\0');
            size_t n = packed.size();
            if (bgzf_compress(&packed[0], &n, text.data(), text.size(), 6) != 0) throw Error("could not compress the reference");
            packed.resize(n);
            if (keep) *keep = packed;
            return packed;
        };
        auto put = [&](const std::string& packed, size_t length) {
            if (written) { blocks.push_back(written); blocks.push_back(uncompressed); }
            out.write(packed.data(), (std::streamsize)packed.size());
            written += packed.size();
            uncompressed += length;
        };
        std::string blank;
        block(std::string(LINE, 'N') + "\n", &blank);
        for (auto& p : order) {
            Places one;
            one[""] = p.second;
            tidy(one);
            const auto& spans = one[""];
            const std::string chrom = faidx_iseq(fai.get(), p.first);
            const long length = (long)faidx_seq_len(fai.get(), chrom.c_str());
            const std::string head = ">" + chrom + "\n";
            put(block(head, nullptr), head.size());
            names << chrom << '\t' << length << '\t' << uncompressed << '\t' << LINE << '\t' << LINE + 1 << '\n';
            for (long at = 0; at < length; at += LINE) {
                const long end = std::min(length, at + LINE);
                if (end - at == LINE && !within(&spans, at, end)) { put(blank, LINE + 1); continue; }
                tick((float)at / (float)length);
                std::string line((size_t)(end - at), 'N');
                for (const auto& s : spans) {
                    const long from = std::max(at, s.first), until = std::min(end, s.second);
                    if (from >= until) continue;
                    int got = 0;
                    Own<char> bases(faidx_fetch_seq(fai.get(), chrom.c_str(), (int)from, (int)until - 1, &got));
                    if (!bases || got != until - from) throw Error("could not read " + chrom + " of the reference");
                    std::memcpy(&line[(size_t)(from - at)], bases.get(), (size_t)got);
                }
                line += '\n';
                put(block(line, nullptr), line.size());
            }
        }
        static const unsigned char LAST[28] = {0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        out.write((const char*)LAST, sizeof(LAST));
        auto number = [&](uint64_t v) { for (int i = 0; i < 8; ++i) index.put((char)(v >> (8 * i))); };
        number(blocks.size() / 2);
        for (const uint64_t b : blocks) number(b);
        if (!out.flush() || !index.flush() || !names.flush()) throw Error("could not write " + to);
    }

    // The place of the open variant among those that were kept, -1 when it is not there
    static int variantIndex(const Job& job, const Source& src, const std::string& file) {
        int n = 0;
        if (src.kind == Source::Bcf) {
            Own<htsFile> in(bcf_open(file.c_str(), "r"));
            Own<bcf_hdr_t> hdr(in ? bcf_hdr_read(in.get()) : nullptr);
            Own<bcf1_t> v(bcf_init());
            for (; hdr && bcf_read(in.get(), hdr.get(), v.get()) >= 0; ++n) {
                bcf_unpack(v.get(), BCF_UN_STR);
                if ((long)v->pos == job.variantPos && job.variantChrom == bcf_hdr_id2name(hdr.get(), v->rid) && job.variantId == v->d.id) return n;
            }
            return -1;
        }
        Own<BGZF> in(bgzf_open(file.c_str(), "r"));
        Text line;
        Spot spot;
        while (in && bgzf_getline(in.get(), '\n', &line.s) >= 0) {
            if (!spotOf(src.kind, line.s.s, line.s.l, spot)) continue;
            if (spot.start == job.variantPos && spot.chrom == job.variantChrom) {
                if (src.kind != Source::Vcf) return n;
                const auto cols = Utils::split(line.s.s, '\t');
                if (cols.size() > 2 && cols[2] == job.variantId) return n;
            }
            ++n;
        }
        return -1;
    }

    // ------------------------------------------------------------------ the zip

    static void put16(std::string& s, uint32_t v) { s += (char)v; s += (char)(v >> 8); }
    static void put32(std::string& s, uint32_t v) { put16(s, v & 0xffff); put16(s, v >> 16); }
    static uint32_t get16(const unsigned char* p) { return p[0] | (uint32_t)p[1] << 8; }
    static uint32_t get32(const unsigned char* p) { return get16(p) | get16(p + 2) << 16; }

    class ZipWriter {
    public:
        explicit ZipWriter(const std::string& path) : path(path), out(path, std::ios::binary) {
            if (!out) throw Error("could not write " + path);
        }
        // Alignments are compressed already. The reference gains from being compressed twice, as its blocks repeat
        void add(const std::string& name, const std::string& file, bool deflated, const Tick& tick) {
            std::ifstream in(file, std::ios::binary);
            std::error_code ec;
            const uint64_t size = fs::file_size(file, ec);
            if (!in || ec) throw Error("could not read " + file);
            const uint64_t at = total;
            if (at + size > 0xfff00000ULL) throw Error("the bundle would be larger than 4 GB. Choose a smaller region or less padding");
            std::string head;
            header(head, name, deflated, 0, 0, 0);
            write(head);
            uint32_t crc = (uint32_t)crc32(0, nullptr, 0);
            uint64_t packed = 0, read = 0;
            z_stream z{};
            if (deflated && deflateInit2(&z, 6, Z_DEFLATED, -MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) throw Error("could not compress " + name);
            struct End { z_stream* z; ~End() { if (z) deflateEnd(z); } } end{deflated ? &z : nullptr};
            std::vector<char> from(1 << 17), to(1 << 17);
            while (true) {
                in.read(from.data(), (std::streamsize)from.size());
                const auto n = (size_t)in.gcount();
                read += n;
                crc = (uint32_t)crc32(crc, (const Bytef*)from.data(), (uInt)n);
                tick(size ? (float)read / (float)size : 1.0f);
                if (!deflated) { write(from.data(), n); packed += n; }
                else {
                    z.next_in = (Bytef*)from.data();
                    z.avail_in = (uInt)n;
                    do {
                        z.next_out = (Bytef*)to.data();
                        z.avail_out = (uInt)to.size();
                        deflate(&z, n ? Z_NO_FLUSH : Z_FINISH);
                        const size_t got = to.size() - z.avail_out;
                        write(to.data(), got);
                        packed += got;
                    } while (z.avail_out == 0);
                }
                if (!n) break;
            }
            if (read != size) throw Error("could not read " + file);
            head.clear();
            header(head, name, deflated, crc, (uint32_t)packed, (uint32_t)size);
            out.seekp((std::streamoff)at);
            out.write(head.data(), (std::streamsize)head.size());
            out.seekp(0, std::ios::end);
            std::string entry = "PK\x01\x02";
            put16(entry, 20);
            entry += head.substr(4, 26);
            put16(entry, 0); put16(entry, 0); put16(entry, 0); put32(entry, 0); put32(entry, (uint32_t)at);
            directory += entry + name;
            ++count;
        }
        uint64_t finish() {
            const uint64_t at = total, size = directory.size();
            write(directory);
            std::string end = "PK\x05\x06";
            put32(end, 0); put16(end, count); put16(end, count); put32(end, (uint32_t)size); put32(end, (uint32_t)at); put16(end, 0);
            write(end);
            if (!out.flush()) throw Error("could not write " + path);
            return total;
        }
    private:
        static void header(std::string& s, const std::string& name, bool deflated, uint32_t crc, uint32_t packed, uint32_t size) {
            s = "PK\x03\x04";
            put16(s, 20); put16(s, 0x800); put16(s, deflated ? 8 : 0);  // names are UTF-8
            put16(s, 0); put16(s, 0x21);  // 1 January 1980, rather than when it was made
            put32(s, crc); put32(s, packed); put32(s, size); put16(s, (uint32_t)name.size()); put16(s, 0);
            s += name;
        }
        void write(const std::string& s) { write(s.data(), s.size()); }
        void write(const char* data, size_t n) {
            if (n && !out.write(data, (std::streamsize)n)) throw Error("could not write " + path + ". The disk may be full");
            total += n;
        }
        std::string path, directory;
        std::ofstream out;
        uint64_t total{0};
        uint32_t count{0};
    };

    struct Entry { std::string name; uint32_t method, crc, packed, size, at; };

    static void readAt(hFILE* f, uint64_t at, void* to, size_t n) {
        if (hseek(f, (off_t)at, SEEK_SET) < 0 || hread(f, to, n) != (ssize_t)n) throw Error("the file is damaged or incomplete");
    }

    static std::vector<Entry> entriesOf(hFILE* f) {
        const off_t size = hseek(f, 0, SEEK_END);
        if (size < 22) throw Error("it is not a GW bundle");
        std::vector<unsigned char> tail((size_t)std::min<off_t>(size, 65557));
        readAt(f, (uint64_t)size - tail.size(), tail.data(), tail.size());
        size_t end = tail.size() - 22;
        while (std::memcmp(&tail[end], "PK\x05\x06", 4) != 0) if (end-- == 0) throw Error("it is not a GW bundle");
        const uint32_t count = get16(&tail[end + 10]), length = get32(&tail[end + 12]), at = get32(&tail[end + 16]);
        if (count > 5000 || length > (16u << 20) || (uint64_t)at + length > (uint64_t)size) throw Error("the file is damaged or incomplete");
        std::vector<unsigned char> d(length + 1);
        if (length) readAt(f, at, d.data(), length);
        std::vector<Entry> out;
        size_t p = 0;
        for (uint32_t i = 0; i < count; ++i) {
            if (p + 46 > length || std::memcmp(&d[p], "PK\x01\x02", 4) != 0) throw Error("the file is damaged or incomplete");
            const uint32_t flags = get16(&d[p + 8]), name = get16(&d[p + 28]), more = get16(&d[p + 30]) + get16(&d[p + 32]);
            if (p + 46 + name > length) throw Error("the file is damaged or incomplete");
            if (flags & 1) throw Error("it has a password");
            out.push_back({std::string((const char*)&d[p + 46], name), get16(&d[p + 10]), get32(&d[p + 16]), get32(&d[p + 20]), get32(&d[p + 24]), get32(&d[p + 42])});
            p += 46 + name + more;
        }
        return out;
    }

    // Only a file name, or one in a folder, so nothing can be written anywhere else
    static bool safeName(const std::string& name) {
        if (name.empty() || name.size() > 220) return false;
        std::vector<std::string> parts(1);  // empty ones as well: "/tmp/x" has one before its first slash
        for (const char c : name) if (c == '/') parts.emplace_back(); else parts.back() += c;
        if (parts.size() > 2) return false;
        for (const auto& part : parts) {
            if (part.empty() || part[0] == '.' || part.back() == '.' || part.back() == ' ') return false;
            for (const char c : part) if ((unsigned char)c < 32 || std::strchr("<>:\"|?*\\", c)) return false;
        }
        return true;
    }

    static void unpackEntry(hFILE* f, const Entry& e, const fs::path& to) {
        unsigned char head[30];
        readAt(f, e.at, head, sizeof(head));
        if (std::memcmp(head, "PK\x03\x04", 4) != 0 || (e.method != 0 && e.method != 8) || (e.method == 0 && e.packed != e.size)) throw Error("the file is damaged or incomplete");
        if (hseek(f, (off_t)((uint64_t)e.at + 30 + get16(head + 26) + get16(head + 28)), SEEK_SET) < 0) throw Error("the file is damaged or incomplete");
        std::ofstream out(to, std::ios::binary);
        if (!out) throw Error("could not write to " + to.parent_path().string());
        z_stream z{};
        if (e.method == 8 && inflateInit2(&z, -MAX_WBITS) != Z_OK) throw Error("could not unpack " + e.name);
        struct End { z_stream* z; ~End() { if (z) inflateEnd(z); } } end{e.method == 8 ? &z : nullptr};
        std::vector<char> from(1 << 17), into(1 << 17);
        uint64_t left = e.packed, made = 0;
        uint32_t crc = (uint32_t)crc32(0, nullptr, 0);
        auto write = [&](const char* data, size_t n) {
            made += n;
            if (made > e.size) throw Error("the file is damaged or incomplete");
            crc = (uint32_t)crc32(crc, (const Bytef*)data, (uInt)n);
            if (n && !out.write(data, (std::streamsize)n)) throw Error("could not unpack " + e.name + ". The disk may be full");
        };
        int state = Z_OK;
        while (left && state != Z_STREAM_END) {
            const auto n = (size_t)std::min<uint64_t>(left, from.size());
            if (hread(f, from.data(), n) != (ssize_t)n) throw Error("the file is damaged or incomplete");
            left -= n;
            if (e.method == 0) { write(from.data(), n); continue; }
            z.next_in = (Bytef*)from.data();
            z.avail_in = (uInt)n;
            do {
                z.next_out = (Bytef*)into.data();
                z.avail_out = (uInt)into.size();
                state = inflate(&z, Z_NO_FLUSH);
                if (state != Z_OK && state != Z_STREAM_END && state != Z_BUF_ERROR) throw Error("the file is damaged or incomplete");
                write(into.data(), into.size() - z.avail_out);
            } while (z.avail_out == 0 && state != Z_STREAM_END);
        }
        if (made != e.size || crc != e.crc || !out.flush()) throw Error("the file is damaged or incomplete");
    }

    // Unpacks into 'folder', and returns the names of the files there
    static std::set<std::string> unpack(const std::string& path, const fs::path& folder) {
        Own<hFILE> f(hopen(path.c_str(), "r"));
        if (!f) throw Error("it could not be read");
        const auto entries = entriesOf(f.get());
        // Someone may have unpacked it and zipped the folder again
        std::string prefix;
        bool found = false;
        for (const auto& e : entries) {
            const size_t slash = e.name.find_last_of('/');
            if (e.name.substr(slash == std::string::npos ? 0 : slash + 1) != SESSION) continue;
            const std::string p = slash == std::string::npos ? "" : e.name.substr(0, slash + 1);
            if (!found || p.size() < prefix.size()) prefix = p;
            found = true;
        }
        if (!found) throw Error("it is not a GW bundle");
        uint64_t total = 0;
        std::set<std::string> names;
        for (const auto& e : entries) {
            if (!Utils::startsWith(e.name, prefix) || e.name.back() == '/') continue;
            const std::string name = e.name.substr(prefix.size());
            if (Utils::startsWith(name, "__MACOSX/") || name.find(".DS_Store") != std::string::npos) continue;
            if (!safeName(name) || names.count(name)) throw Error("it has a file with a name that is not allowed: " + name.substr(0, 100));
            total += e.size;
            if (total > (uint64_t)MAX_UNPACKED) throw Error("it is too large to open here: over " + sizeText(MAX_UNPACKED));
            const fs::path to = folder / fs::u8path(name);
            fs::create_directories(to.parent_path());
            unpackEntry(f.get(), e, to);
            names.insert(name);
        }
        return names;
    }

    // ------------------------------------------------------------------ writing

    static void writeSession(const std::map<std::string, std::map<std::string, std::string>>& session, const std::string& path) {
        mINI::INIStructure ini;
        // Files are opened, and commands run, in the order they have here: 10 sorts before 2 as text
        for (const auto& section : session) {
            std::vector<std::pair<std::string, std::string>> rows(section.second.begin(), section.second.end());
            auto place = [](const std::string& key) {
                const size_t digit = key.find_first_of("0123456789");
                return std::make_pair(key.substr(0, digit), digit == std::string::npos ? 0L : std::strtol(key.c_str() + digit, nullptr, 10));
            };
            std::stable_sort(rows.begin(), rows.end(), [&](const auto& a, const auto& b) { return place(a.first) < place(b.first); });
            for (const auto& kv : rows) ini[section.first][kv.first] = kv.second;
        }
        if (!mINI::INIFile(path).generate(ini)) throw Error("could not write " + path);
    }

    static std::string readme(const Job& job) {
        std::string s = "A view saved from GW, a genome browser: https://kcleal.github.io/gw\n\n"
                        "To see it, open the .gw.zip file in GW, or drop it on https://kcleal.github.io/gw/app/ in a web browser.\n"
                        "There it stays on your computer and is not uploaded.\n\n"
                        "It is a zip file. These are standard files, which other programs can read, with the data of these places only:\n\n";
        int n = 0;
        for (const auto& p : job.places) for (const auto& i : p.second) {
            if (++n <= 100) s += p.first + ":" + std::to_string(i.first + 1) + "-" + std::to_string(i.second) + "\n";
        }
        if (n > 100) s += "and " + std::to_string(n - 100) + " more\n";
        if (!job.reference.empty()) s += "\nThe reference has N wherever sequence was left out.\n";
        return s;
    }

    Result write(const Job& job, const Progress& progress) {
        Result result;
        result.error = job.error;
        if (!result.error.empty()) return result;
        fs::path folder;
        std::error_code ec;
        const fs::path target(job.target), part(job.target + ".part");
        try {
            folder = makeFolder();
            auto session = job.session;
            Places extra;
            const float steps = (float)job.sources.size() + 2;
            float done = 0;
            const Tick tick = [&](float f) { if (!progress((done + std::clamp(f, 0.0f, 1.0f)) / steps)) throw Stopped(); };
            std::vector<std::pair<std::string, bool>> files;  // and whether to compress them
            int bigBeds = 0;
            for (const auto& src : job.sources) {
                tick(0);
                std::string as = src.as;
                fs::create_directories((folder / fs::u8path(as)).parent_path());
                std::string to = (folder / fs::u8path(as)).string();
                const bool small = !Utils::isRemote(src.path) && (long long)fs::file_size(src.path, ec) <= MAX_WHOLE_FILE && !ec;
                switch (src.kind) {
                    case Source::Bam: result.reads += cutBam(src, to, job, extra, result.notes, tick); break;
                    case Source::Bcf: cutBcf(src, to, job, tick); break;
                    case Source::BigWig: cutBigWig(src, to, job, tick); break;
                    case Source::BigBed:
                        if (small) { fs::copy_file(src.path, to, fs::copy_options::overwrite_existing); break; }
                        as += ".bed";
                        to += ".bed";
                        session["data"][src.key] = as;
                        bigBedToBed(src, to, job, tick);
                        ++bigBeds;
                        break;
                    case Source::Whole:
                        if (small) { fs::copy_file(src.path, to, fs::copy_options::overwrite_existing); break; }
                        result.notes.push_back(fileNameOf(src.path) + " was left out, as this type can not be cut and it is over " + sizeText(MAX_WHOLE_FILE));
                        session["data"].erase(src.key);
                        ++done;
                        continue;
                    default: cutText(src, to, job, tick);
                }
                const bool packed = src.kind == Source::Bam || src.kind == Source::Bcf || src.kind == Source::BigWig || (src.kind == Source::BigBed && small) || isCompressed(as);
                files.emplace_back(as, !packed);
                for (const char* e : {".bai", ".csi", ".tbi"}) if (fs::exists(to + e, ec)) files.emplace_back(as + e, false);
                auto& show = session["show"];
                const auto selected = show.find("selected_file");
                if (src.key == "var" + (selected == show.end() ? std::string("0") : selected->second) && show.count("open_variant") && !job.options.allVariants) {
                    const int at = job.variantPos < 0 ? -1 : variantIndex(job, src, to);
                    if (at < 0) show.erase("open_variant");
                    else show["open_variant"] = std::to_string(at);
                }
                ++done;
            }
            if (bigBeds) result.notes.push_back(std::string(bigBeds == 1 ? "A large bigBed track is" : "Large bigBed tracks are") + " in the bundle as BED, without the names of the columns");
            if (!job.reference.empty()) {
                const std::string as = session["data"]["genome_path"], to = (folder / fs::u8path(as)).string();
                fs::create_directories(fs::path(to).parent_path());
                tidy(extra);
                cutReference(job, extra, to, tick);
                for (const char* e : {"", ".fai", ".gzi"}) files.emplace_back(as + e, true);
            }
            ++done;
            if (!job.labels.empty()) {
                std::ofstream(folder / LABELS, std::ios::binary) << job.labels;
                files.emplace_back(LABELS, true);
            }
            std::ofstream(folder / README, std::ios::binary) << readme(job);
            writeSession(session, (folder / SESSION).string());
            files.insert(files.begin(), {{README, true}, {SESSION, true}});

            if (target.has_parent_path() && !fs::is_directory(target.parent_path(), ec)) throw Error("there is no folder " + target.parent_path().string());
            {
                ZipWriter zip(part.string());
                for (size_t i = 0; i < files.size(); ++i) {
                    zip.add(files[i].first, (folder / fs::u8path(files[i].first)).string(), files[i].second,
                            [&](float f) { tick(((float)i + f) / (float)files.size()); });
                }
                result.bytes = (long long)zip.finish();
            }
            fs::rename(part, target);
        } catch (...) {
            result.error = whatHappened();
        }
        if (!result.error.empty()) fs::remove(part, ec);
        if (!folder.empty()) fs::remove_all(folder, ec);
        return result;
    }

    Export& current() { static Export e; return e; }

    Export::~Export() {
        stopping = true;
        if (work.valid()) work.wait();
    }

    std::string Export::start(std::shared_ptr<Job> job) {
        if (active()) return "another bundle is being written";
        if (!job->error.empty()) return job->error;
        done = 0;
        stopping = shown = false;
        finished.reset();
        path = job->target;
        auto run = [this, job]() { return write(*job, [this](float f) { done = f; return !stopping; }); };
#ifdef __EMSCRIPTEN__
        finished = std::make_unique<Result>(run());
        if (finished->error.empty()) {
            EM_ASM({
                var path = UTF8ToString($0);
                var blob = new Blob([FS.readFile(path)], {type: 'application/zip'});
                FS.unlink(path);
                var a = document.createElement('a');
                a.href = URL.createObjectURL(blob);
                a.download = path.split('/').pop();
                document.body.appendChild(a);
                a.click();
                a.remove();
                setTimeout(function() { URL.revokeObjectURL(a.href); }, 60000);
            }, path.c_str());
        }
#else
        work = std::async(std::launch::async, run);
#endif
        return "";
    }

    bool Export::active() {
        if (work.valid() && work.wait_for(std::chrono::seconds(0)) == std::future_status::ready) finished = std::make_unique<Result>(work.get());
        return work.valid();
    }

    const Result* Export::result() {
        active();
        shown = shown || finished;
        return finished.get();
    }

    // ------------------------------------------------------------------ opening

    // Keeps only what sets up a view, with the files that came in the bundle. A session can otherwise open any
    // file and run any command
    static void tame(mINI::INIStructure& ini, const std::set<std::string>& files, const fs::path& folder) {
        static const std::set<std::string> verbs = {"name", "filter", "introns", "motif", "roi", "marker", "colour-by", "sync-regions", "find"};
        static const std::set<std::string> options = {"theme", "custom_theme", "ylim", "coverage", "log2_cov", "expand_tracks", "scale_bar",
            "centre_line", "alignments", "data_labels", "mods", "link", "split_view_size", "pad", "read_y_gap", "tabix_track_height",
            "track_label_parser_rules", "mods_qual_threshold", "mods_unmodified", "indel_length"};
        mINI::INIStructure out;
        for (auto section : {"data", "show", "general", "view_thresholds", "labelling", "commands"}) {
            if (!ini.has(section)) continue;
            for (const auto& kv : ini[section]) {
                const std::string s = section, &key = kv.first, &value = kv.second;
                if (s == "data" && key != "genome_tag") {
                    if (!files.count(value)) continue;
                    out[s][key] = (folder / fs::u8path(value)).string();
                    continue;
                }
                if (s == "general" && !options.count(key)) continue;
                if (s == "general" && key == "custom_theme" && value != "false") continue;
                if (s == "show" && Utils::startsWith(key, "bundle")) continue;
                if (s == "commands" && !verbs.count(value.substr(0, value.find(' ')))) continue;
                out[s][key] = value;
            }
        }
        out["general"]["custom_theme"] = "false";
        ini = out;
    }

    std::string open(Manager::GwPlot& plot, const std::string& path) {
        fs::path folder;
        std::error_code ec;
        try {
            folder = makeFolder();
            const auto files = unpack(path, folder);
            const std::string session = (folder / SESSION).string();
            mINI::INIStructure ini;
            if (!mINI::INIFile(session).read(ini) || !ini.has("data") || !ini.has("show")) throw Error("it is not a GW bundle");
            tame(ini, files, folder);
            if (!mINI::INIFile(session).generate(ini)) throw Error("could not write to " + folder.string());
            const std::string before = plot.opts.session_file;
            plot.openSession(session);
            plot.opts.session_file = before;
            unpacked.folders.push_back(folder);
            unpacked.keepOnly(folder);
            plot.bundlePath = Utils::isRemote(path) ? path : fs::absolute(path, ec).string();
            plot.bundleFolder = folder.string();
            if (files.count(LABELS)) {
                try { plot.loadLabels((folder / LABELS).string()); }
                catch (...) { plot.notify("The labels in " + path + " could not be read", path); }
            }
        } catch (...) {
            const std::string why = whatHappened();
            if (!folder.empty() && plot.bundleFolder != folder.string()) fs::remove_all(folder, ec);
            return why;
        }
        return "";
    }

    void restore(std::map<std::string, std::string>& data, const std::string& path, std::string& folder) {
        static std::map<std::string, std::string> again;  // the folder it is in now
        if (folder.empty() || fs::exists(folder)) return;
        auto now = again.find(folder);
        if (now == again.end() || !fs::exists(now->second)) {
            const fs::path made = makeFolder();
            try { unpack(path, made); }
            catch (...) {
                std::error_code ec;
                fs::remove_all(made, ec);
                return;  // the session says which files are missing
            }
            unpacked.folders.push_back(made);
            now = again.insert_or_assign(folder, made.string()).first;
        }
        for (auto& kv : data) if (Utils::startsWith(kv.second, folder)) kv.second = now->second + kv.second.substr(folder.size());
        folder = now->second;
    }
}
