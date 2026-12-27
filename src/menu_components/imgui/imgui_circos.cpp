// imgui_circos.cpp
// Circos plot of the current variant file (see imgui_circos.h). Included by menu.cpp, after the
// Variants table, so it shares the right-hand dock helpers (dockSlot, drawDockTitleButton).
//
// Rings, outside in: chromosome names and ticks, the ideogram (cytobands when loaded), optional
// coverage sampled from the alignment files, then a ring per group of variants at one place
// (insertions, small indels, SNVs), each a block. SVs with two breakpoints are translucent Bezier
// chords inside the rings.
//
// The variant file is read again by the plot itself, a slice per frame, so the window stays
// responsive and the Variants table keeps its own lazy loading. Coverage is sampled the same way.

#include <algorithm>
#include <thread>
#include <memory>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <unordered_map>
#include <unordered_set>

#include "imgui_circos.h"
#include "menu.h"
#include "plot_manager.h"
#include "hts_funcs.h"
#include "ui_style.h"

#include "htslib/faidx.h"
#include "htslib/sam.h"
#include "htslib/vcf.h"

#include "imgui.h"
#include "imgui_internal.h"

namespace Menu {
namespace Circos {

static constexpr double kPi = 3.14159265358979323846;
static constexpr double kTau = 2.0 * kPi;

const char* kindName(int kind) {
    static const char* names[KindCount] = {"DEL", "DUP", "INV", "INS", "BND", "Indel", "SNV", "Other"};
    return kind >= 0 && kind < KindCount ? names[kind] : "Other";
}

int classify(const std::string& vartype, bool otherChrom) {
    if (otherChrom) return Bnd;
    std::string t = vartype;
    for (auto& c : t) c = (char)std::toupper((unsigned char)c);
    auto has = [&](const char* s) { return t.find(s) != std::string::npos; };
    if (t == "SNP" || t == "SNV" || t == "MNP" || t == "MNV") return Snv;
    if (t == "INDEL" || t == "OVERLAP") return Indel;
    if (has("BND") || has("TRA") || has("CTX") || has("TRANSLOC")) return Bnd;
    if (has("DEL") || has("LOSS")) return Del;
    if (has("DUP") || has("GAIN") || has("CNV")) return Dup;
    if (has("INV")) return Inv;
    if (has("INS") || has("MEI") || has("ALU") || has("LINE") || has("SVA")) return Ins;
    return Other;
}

bool parseBreakend(const std::string& alt, std::string& chrom, int64_t& pos) {
    size_t a = alt.find_first_of("[]");
    if (a == std::string::npos) return false;
    size_t b = alt.find_first_of("[]", a + 1);
    if (b == std::string::npos || b <= a + 1) return false;
    std::string locus = alt.substr(a + 1, b - a - 1);
    size_t colon = locus.rfind(':');
    if (colon == std::string::npos || colon == 0) return false;
    try {
        long long p = std::stoll(locus.substr(colon + 1));
        chrom = locus.substr(0, colon);
        pos = std::max(0LL, p - 1);
        return true;
    } catch (...) {
        return false;
    }
}

State& state() {
    static State s;
    return s;
}

// -----------------------------------------------------------------------------
// Reading the variant file
// -----------------------------------------------------------------------------

static std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> openBreakends;  // by chromosomes and position, waiting for their mate
static bool autoSelectChecked = false;

// chr1..chr22, X, Y (and W, Z): the chromosomes shown at first
static bool isMainChrom(const std::string& name, bool autosomeOnly = false) {
    std::string n = name;
    if (n.size() > 3 && (n.compare(0, 3, "chr") == 0 || n.compare(0, 3, "Chr") == 0 || n.compare(0, 3, "CHR") == 0))
        n = n.substr(3);
    if (n.empty() || n.size() > 3) return false;
    if (std::all_of(n.begin(), n.end(), [](char c) { return std::isdigit((unsigned char)c); }))
        return n[0] != '0';
    if (autosomeOnly) return false;
    return n == "X" || n == "Y" || n == "W" || n == "Z";
}

// Whether chromosome c is in the 'circos chroms' choice (which must not be empty)
static bool inChoice(const Chrom& c) {
    const auto& choice = state().chromChoice;
    if (choice.size() == 1) {
        const std::string& k = choice[0];
        if (k == "all") return true;
        if (k == "main") return isMainChrom(c.name);
        if (k == "autosomes") return isMainChrom(c.name, true);
        if (k == "variants") return c.variants > 0;
    }
    auto bare = [](const std::string& n) {
        return n.size() > 3 && (n.compare(0, 3, "chr") == 0 || n.compare(0, 3, "Chr") == 0) ? n.substr(3) : n;
    };
    for (const auto& n : choice)
        if (n == c.name || bare(n) == bare(c.name)) return true;
    return false;
}

void chooseChromosomes(const std::vector<std::string>& choice) {
    State& s = state();
    s.chromChoice = choice;
    for (auto& c : s.chroms) c.shown = choice.empty() ? isMainChrom(c.name) : inChoice(c);
}

static int addChrom(const std::string& name, int64_t length, bool fromData) {
    State& s = state();
    auto it = s.chromIndex.find(name);
    if (it != s.chromIndex.end()) {
        Chrom& c = s.chroms[it->second];
        if (c.length <= 0) c.length = length;
        return it->second;
    }
    Chrom c;
    c.name = name;
    c.length = length;
    c.fromData = fromData;
    c.shown = s.chromChoice.empty() ? isMainChrom(name) : inChoice(c);
    s.chroms.push_back(c);
    s.chromIndex[name] = (int)s.chroms.size() - 1;
    return (int)s.chroms.size() - 1;
}

// Index of a chromosome, or -1; "1" and "chr1" are taken as the same
static int findChrom(const std::string& name) {
    const State& s = state();
    auto it = s.chromIndex.find(name);
    if (it != s.chromIndex.end()) return it->second;
    it = s.chromIndex.find(name.size() > 3 && name.compare(0, 3, "chr") == 0 ? name.substr(3) : "chr" + name);
    return it != s.chromIndex.end() ? it->second : -1;
}

// Index of a chromosome named in the variant file, added when it is new
static int resolveChrom(const std::string& name) {
    State& s = state();
    const int known = findChrom(name);
    if (known >= 0) return known;
    const int i = addChrom(name, 0, true);
    if (!std::any_of(s.chroms.begin(), s.chroms.end(), [](const Chrom& c) { return c.shown; }))
        s.chroms[i].shown = true;
    return i;
}

static std::string locusKey(const std::string& chrom, int64_t pos, const std::string& id) {
    return chrom + ":" + std::to_string(pos) + ":" + id;
}

static void addVariant(const std::string& chromName, int64_t pos, std::string chrom2Name, int64_t end,
                       const std::string& id, const std::string& vartype, int ordinal) {
    State& s = state();
    if (chrom2Name.empty()) chrom2Name = chromName;
    Variant v;
    v.chrom = resolveChrom(chromName);
    v.chrom2 = chrom2Name == chromName ? v.chrom : resolveChrom(chrom2Name);
    v.pos = std::max<int64_t>(0, pos);
    v.end = std::max<int64_t>(0, end);
    v.kind = (uint8_t)classify(vartype, v.chrom2 != v.chrom);
    v.ordinal = ordinal;
    v.id = id;
    v.vartype = vartype;
    if (v.kind == Bnd && v.chrom2 >= 0) {
        // The two records of a breakend pair describe one junction from either end: draw it once
        auto key = [](int c1, int c2, int64_t bin) {
            return std::to_string(c1) + ":" + std::to_string(c2) + ":" + std::to_string(bin);
        };
        for (int64_t bin = v.end / 16 - 1; bin <= v.end / 16 + 1; ++bin) {
            auto it = openBreakends.find(key(v.chrom2, v.chrom, bin));
            if (it == openBreakends.end()) continue;
            for (auto mate = it->second.begin(); mate != it->second.end(); ++mate) {
                if (std::llabs(mate->first - v.end) > 10 || std::llabs(mate->second - v.pos) > 10) continue;
                it->second.erase(mate);
                return;
            }
        }
        openBreakends[key(v.chrom, v.chrom2, v.pos / 16)].emplace_back(v.pos, v.end);
    }
    for (int c : {v.chrom, v.chrom2}) {
        Chrom& ch = s.chroms[c];
        const int64_t p = c == v.chrom ? std::max(v.pos, v.chrom2 == v.chrom ? v.end : v.pos) : v.end;  // furthest locus
        if (ch.fromData && p + 1 > ch.length) ch.length = p + 1;
        ++ch.variants;
        if (!s.chromChoice.empty() && !ch.shown) ch.shown = inChoice(ch);  // 'variants' chosen
        if (v.chrom == v.chrom2) break;
    }
    ++s.kindCounts[v.kind];
    s.byLocus.emplace(locusKey(chromName, pos, id), (int)s.variants.size());
    s.variants.push_back(std::move(v));
}

void reset() {
    State& s = state();
    s.source.clear();
    s.chroms.clear();
    s.chromIndex.clear();
    s.variants.clear();
    s.byLocus.clear();
    std::fill(std::begin(s.kindCounts), std::end(s.kindCounts), 0);
    s.scanning = s.scanDone = s.guardPending = s.guardAccepted = s.truncated = false;
    s.vcf.reset();
    s.track.reset();
    s.zoom = 1;
    s.pan = ImVec2(0, 0);
    s.zoomSteps = 0;
    s.zoomToView = false;
    s.hovered = s.selected = -1;
    s.filtered = false;
    s.pass.clear();
    s.filterVariants = 0;
    ++s.filterStamp;
    openBreakends.clear();
    autoSelectChecked = false;
}

static int scanOrdinal = 0;

// Drawn, as far as the Variants table's filters go
static bool passes(int vi) {
    const State& s = state();
    return !s.filtered || (vi >= 0 && vi < (int)s.pass.size() && s.pass[(size_t)vi]);
}

// Counts for the legend: of the variants that pass the table's filters
static int legendCount(int kind) {
    const State& s = state();
    return s.filtered ? s.passKindCounts[kind] : s.kindCounts[kind];
}

// Follows the Variants table's filters: the rows that pass them, matched to the variants read here
static void updateFilter(const HGW::GwVariantTrack& vt) {
    State& s = state();
    const VariantTableFilter& f = variantTableFilter(vt.path);
    if (!f.active) {
        if (s.filtered) {
            s.filtered = false;
            s.pass.clear();
            ++s.filterStamp;
        }
        return;
    }
    if (s.filtered && f.version == s.filterVersion && s.variants.size() == s.filterVariants) return;
    s.filtered = true;
    s.filterVersion = f.version;
    s.filterVariants = s.variants.size();
    s.filterComplete = f.complete;
    ++s.filterStamp;
    s.pass.assign(s.variants.size(), 0);
    for (int r : f.rows) {
        if (r < 0 || r >= (int)vt.multiLabels.size()) continue;
        const auto& l = vt.multiLabels[(size_t)r];
        auto it = s.byLocus.find(locusKey(l.chrom, l.pos, l.variantId));
        if (it != s.byLocus.end() && it->second < (int)s.pass.size()) s.pass[(size_t)it->second] = 1;
    }
    s.passCount = 0;
    std::fill(std::begin(s.passKindCounts), std::end(s.passKindCounts), 0);
    for (size_t i = 0; i < s.pass.size(); ++i) {
        if (!s.pass[i]) continue;
        ++s.passCount;
        ++s.passKindCounts[s.variants[i].kind];
    }
}

// What the plot is drawn from: the variant file, with the reference giving the chromosomes
static std::string sourceKey(Manager::GwPlot* plot, const HGW::GwVariantTrack& vt) {
    return vt.path + "\n" + plot->reference;
}

static void startScan(Manager::GwPlot* plot, HGW::GwVariantTrack& vt) {
    reset();
    State& s = state();
    s.source = sourceKey(plot, vt);
    scanOrdinal = 0;
    // Chromosomes in the order of the first alignment file, then the reference's others, then
    // those the variant file adds. "1" and "chr1" are the same chromosome
    auto known = [&](const std::string& n) {
        if (s.chromIndex.count(n)) return true;
        return n.size() > 3 && n.compare(0, 3, "chr") == 0 ? s.chromIndex.count(n.substr(3)) > 0
                                                           : s.chromIndex.count("chr" + n) > 0;
    };
    // The length is the reference's where it has the chromosome: that is what GW draws
    auto referenceLength = [&](const std::string& n) -> int64_t {
        if (!plot->fai) return -1;
        for (const std::string& alt : {n, n.size() > 3 && n.compare(0, 3, "chr") == 0 ? n.substr(3) : "chr" + n})
            if (faidx_has_seq(plot->fai, alt.c_str())) return faidx_seq_len(plot->fai, alt.c_str());
        return -1;
    };
    if (!plot->headers.empty() && plot->headers[0]) {
        sam_hdr_t* hdr = plot->headers[0];
        for (int tid = 0; tid < sam_hdr_nref(hdr); ++tid) {
            const std::string name = sam_hdr_tid2name(hdr, tid);
            if (known(name)) continue;
            const int64_t refLen = referenceLength(name);
            addChrom(name, refLen > 0 ? refLen : (int64_t)sam_hdr_tid2len(hdr, tid), false);
        }
    }
    if (plot->fai) {
        for (int i = 0; i < faidx_nseq(plot->fai); ++i) {
            const char* name = faidx_iseq(plot->fai, i);
            if (!known(name)) addChrom(name, faidx_seq_len(plot->fai, name), false);
        }
    }
    const bool fromStdin = vt.path == "-" || vt.path.empty();
    try {
        if (vt.type == HGW::TrackType::VCF && !fromStdin) {
            auto reader = std::make_shared<HGW::VCFfile>();
            reader->cacheStdin = false;
            reader->label_to_parse = plot->opts.parse_label.c_str();
            reader->filters = plot->opts.vcf_filters;
            reader->open(vt.path);
            if (reader->hdr) {
                for (int i = 0; i < reader->hdr->n[BCF_DT_CTG]; ++i) {
                    const char* name = reader->hdr->id[BCF_DT_CTG][i].key;
                    const int64_t len = reader->hdr->id[BCF_DT_CTG][i].val ? (int64_t)reader->hdr->id[BCF_DT_CTG][i].val->info[0] : 0;
                    if (s.chromIndex.count(name)) continue;
                    // A contig the reference spells with or without "chr" is the same one
                    std::string n(name);
                    const bool alias = n.size() > 3 && n.compare(0, 3, "chr") == 0 ? s.chromIndex.count(n.substr(3)) > 0
                                                                                   : s.chromIndex.count("chr" + n) > 0;
                    if (!alias) addChrom(n, len, len <= 0);
                }
            }
            s.vcf = reader;
        } else if (vt.type == HGW::TrackType::GW_TRACK && !fromStdin) {
            auto reader = std::make_shared<HGW::GwTrack>();
            reader->track_label_parser_rules = vt.variantTrack.track_label_parser_rules;
            reader->open(vt.path, false);
            reader->fetch(nullptr);
            s.track = reader;
        }
    } catch (...) {
        s.vcf.reset();
        s.track.reset();
    }
    if (!s.vcf && !s.track && vt.type != HGW::TrackType::IMAGES) {
        // Read from stdin (or could not reopen): draw what the Variants table has loaded
        for (size_t i = 0; i < vt.multiLabels.size(); ++i) {
            const auto& lbl = vt.multiLabels[i];
            std::string chrom2 = lbl.chrom;
            int64_t end = lbl.pos;
            if (i < vt.multiRegions.size() && !vt.multiRegions[i].empty()) {
                const auto& regs = vt.multiRegions[i];
                const auto& last = regs.back();
                chrom2 = last.chrom;
                if (!last.markers.empty()) end = regs.size() > 1 ? last.markers[0].first : last.markers[0].second;
            }
            addVariant(lbl.chrom, lbl.pos, chrom2, end, lbl.variantId, lbl.vartype, (int)i);
        }
        s.scanDone = true;
    } else {
        s.scanning = vt.type != HGW::TrackType::IMAGES;
        s.scanDone = !s.scanning;
    }
    // Nothing matches the main chromosomes (another organism, scaffolds): show the largest
    if (s.chromChoice.empty() && !std::any_of(s.chroms.begin(), s.chroms.end(), [](const Chrom& c) { return c.shown; })) {
        std::vector<int> order(s.chroms.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = (int)i;
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return s.chroms[a].length > s.chroms[b].length; });
        for (size_t i = 0; i < order.size() && i < 40; ++i) s.chroms[order[i]].shown = true;
    }
}

// Reads records for up to `budgetMs`; stops at guardLimit until the user agrees to go on
static void scanSlice(double budgetMs) {
    State& s = state();
    if (!s.scanning || s.guardPending) return;
    const auto t0 = std::chrono::steady_clock::now();
    int n = 0;
    while (true) {
        if ((++n & 127) == 0) {
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (ms > budgetMs) break;
        }
        if (s.vcf) {
            HGW::VCFfile& r = *s.vcf;
            r.next();
            if (r.done) { s.scanning = false; s.scanDone = true; break; }
            std::string chrom2 = r.chrom2;
            int64_t end = r.stop;
            std::string vartype = r.vartype;
            const bool breakend = vartype == "BND" || (bcf_get_variant_types(r.v) & VCF_BND);
            if (breakend) {
                bcf_unpack(r.v, BCF_UN_STR);
                std::string partner;
                int64_t ppos = 0;
                if (r.v->n_allele > 1 && parseBreakend(r.v->d.allele[1], partner, ppos)) {
                    chrom2 = partner;
                    end = ppos;
                } else {
                    chrom2 = r.chrom;
                    end = r.start;
                }
                if (vartype != "BND" && classify(vartype, false) == Other) vartype = "BND";
            }
            addVariant(r.chrom, r.start, chrom2, end, r.rid, vartype, scanOrdinal++);
        } else if (s.track) {
            HGW::GwTrack& r = *s.track;
            r.next();
            if (r.done) { s.scanning = false; s.scanDone = true; break; }
            addVariant(r.chrom, r.start, r.chrom2.empty() ? r.chrom : r.chrom2, r.stop, r.rid, r.vartype, scanOrdinal++);
        } else {
            s.scanning = false;
            s.scanDone = true;
            break;
        }
        if (!s.guardAccepted && (int)s.variants.size() > guardLimit) {
            s.guardPending = true;
            break;
        }
    }
    if (s.scanDone) {
        s.vcf.reset();
        s.track.reset();
    }
}

// Keeps the first `count` variants (the guard's "First 100,000")
static void truncateVariants(size_t count) {
    State& s = state();
    while (s.variants.size() > count) {
        const Variant& v = s.variants.back();
        --s.kindCounts[v.kind];
        --s.chroms[v.chrom].variants;
        if (v.chrom2 != v.chrom) --s.chroms[v.chrom2].variants;
        s.variants.pop_back();
    }
    s.byLocus.clear();
    for (size_t i = 0; i < s.variants.size(); ++i) {
        const Variant& v = s.variants[i];
        // byLocus keys use the file's spelling; the chromosome list may spell it otherwise
        s.byLocus.emplace(locusKey(s.chroms[v.chrom].name, v.pos, v.id), (int)i);
    }
}

// -----------------------------------------------------------------------------
// Segments: the stretches of chromosomes drawn. Whole chromosomes, or with clusters on, the
// variant clusters with padding, the rest of each chromosome left out (elided)
// -----------------------------------------------------------------------------

static std::vector<Segment> segmentList;
static std::string segmentKey;
static double segmentTime = -1;

const std::vector<Segment>& segments() {
    State& s = state();
    std::string key = s.source + "|" + std::to_string(s.clusters) + "|" + std::to_string(s.clusterKb) + "|" +
                      std::to_string(s.variants.size()) + "|" + std::to_string(s.scanDone) + "|" +
                      std::to_string(s.filtered ? (long long)s.filterStamp : -1LL) + "|";
    for (const auto& c : s.chroms) {
        key += c.shown ? '1' : '0';
        if (c.fromData) key += std::to_string(c.length);
    }
    if (key == segmentKey) return segmentList;
    // While the file is read, clusters are worked out again a few times a second, not every frame
    const double now = ImGui::GetCurrentContext() ? ImGui::GetTime() : 0.0;
    if (s.clusters && s.scanning && !segmentList.empty() && segmentTime >= 0 && now - segmentTime < 0.3)
        return segmentList;
    segmentKey = key;
    segmentTime = now;
    segmentList.clear();

    const int64_t clusterBp = (int64_t)std::max(1, s.clusterKb) * 1000;
    const int64_t pad = std::max<int64_t>(1, clusterBp / 4);  // clusters stay at least clusterBp / 2 apart
    std::vector<std::vector<int64_t>> points;
    if (s.clusters) {
        points.resize(s.chroms.size());
        auto add = [&](int chrom, int64_t p) {
            if (chrom >= 0 && s.chroms[chrom].shown && p >= 0 && p <= s.chroms[chrom].length) points[chrom].push_back(p);
        };
        for (size_t i = 0; i < s.variants.size(); ++i) {
            if (!passes((int)i)) continue;
            const Variant& v = s.variants[i];
            add(v.chrom, v.pos);
            add(v.chrom2, v.end);
        }
    }
    for (size_t i = 0; i < s.chroms.size(); ++i) {
        const Chrom& c = s.chroms[i];
        if (!c.shown || c.length <= 0) continue;
        if (!s.clusters) {
            segmentList.push_back({(int)i, 0, c.length});
            continue;
        }
        auto& pts = points[i];
        if (pts.empty()) continue;
        std::sort(pts.begin(), pts.end());
        int64_t lo = pts[0], hi = pts[0];
        auto flush = [&]() {
            segmentList.push_back({(int)i, std::max<int64_t>(0, lo - pad), std::min(c.length, hi + 1 + pad)});
        };
        for (size_t k = 1; k < pts.size(); ++k) {
            if (pts[k] - hi > clusterBp) {
                flush();
                lo = pts[k];
            }
            hi = pts[k];
        }
        flush();
    }
    return segmentList;
}

// -----------------------------------------------------------------------------
// Coverage ring: depth sampled from the alignment files at the middle of each bin
// -----------------------------------------------------------------------------

struct CoverageFile { htsFile* fp{nullptr}; sam_hdr_t* hdr{nullptr}; hts_idx_t* idx{nullptr}; };

struct Coverage {
    std::string key;
    int64_t binSize{0};
    std::vector<std::vector<float>> depth;  // per chromosome; NAN = not sampled yet
    std::vector<CoverageFile> files;
    size_t chrom{0}, bin{0};
    bool done{false};
    int sampled{0}, sampledAtScale{-1};
    float scaleMax{1};
    // Zoomed in: finer bins for what is on screen (FineLayer below), read away from the frames
    // and drawn only once complete
    std::shared_ptr<struct FineLayer> shown;   // the layer drawn
    std::shared_ptr<struct FineLayer> job;     // the layer being read, if any
    std::string viewSpec;                      // what was on screen last frame, to see it settle
    double viewChangedAt{0};
    // A change of what is drawn (a layer read, or dropped when zoomed out) fades the bars from
    // the old depths to the new over kCoverageFade, rather than all changing in one frame
    std::shared_ptr<struct FineLayer> drawn;   // drawn last frame; null: the coarse bins
    bool drawnSet{false};
    std::shared_ptr<struct FineLayer> fadeFrom;
    double fadeStart{-1};                      // < 0: not fading
    float scaleShown{0};                       // eased toward coverageScale(); 0: not yet set

    void close() {
        for (auto& f : files) {
            if (f.idx) hts_idx_destroy(f.idx);
            if (f.hdr) sam_hdr_destroy(f.hdr);
            if (f.fp) hts_close(f.fp);
        }
        files.clear();
    }
    ~Coverage() { close(); }
};

static Coverage coverage;

static void dropFineLayers();  // after FineLayer

static void prepareCoverage(Manager::GwPlot* plot) {
    State& s = state();
    int64_t total = 0;
    std::string key;
    for (const auto& p : plot->bam_paths) key += p + "\n";
    const auto& segs = segments();
    for (const auto& g : segs) {
        total += g.end - g.start;
        key += std::to_string(g.chrom) + ":" + std::to_string(g.start) + "-" + std::to_string(g.end) + ",";
    }
    const int64_t binSize = std::max<int64_t>(1000, total / 720);
    key += "|" + std::to_string(binSize) + "|" + s.source;
    if (key == coverage.key) return;
    coverage.close();
    coverage.key = key;
    coverage.binSize = binSize;
    // Bins to sample are NAN; bins outside the segments drawn stay 0 and are not read
    coverage.depth.assign(s.chroms.size(), {});
    for (const auto& g : segs) {
        auto& bins = coverage.depth[g.chrom];
        if (bins.empty()) bins.assign((size_t)((s.chroms[g.chrom].length + binSize - 1) / binSize), 0.0f);
        for (int64_t k = g.start / binSize; k <= (g.end - 1) / binSize && k < (int64_t)bins.size(); ++k) bins[k] = NAN;
    }
    coverage.chrom = coverage.bin = 0;
    coverage.done = false;
    coverage.sampled = 0;
    coverage.sampledAtScale = -1;
    coverage.scaleShown = 0;
    dropFineLayers();
    for (const auto& path : plot->bam_paths) {
        CoverageFile f;
        f.fp = sam_open(path.c_str(), "r");
        if (!f.fp) continue;
        if (!plot->reference.empty()) hts_set_fai_filename(f.fp, plot->reference.c_str());
        f.hdr = sam_hdr_read(f.fp);
        f.idx = f.hdr ? sam_index_load(f.fp, path.c_str()) : nullptr;
        if (!f.hdr || !f.idx) {
            if (f.hdr) sam_hdr_destroy(f.hdr);
            hts_close(f.fp);
            continue;
        }
        coverage.files.push_back(f);
    }
    if (coverage.files.empty()) coverage.done = true;
}

static float sampleDepthIn(std::vector<CoverageFile>& files, const std::string& chrom, int64_t start, int64_t end) {
    float total = 0;
    bam1_t* b = bam_init1();
    for (auto& f : files) {
        int tid = sam_hdr_name2tid(f.hdr, chrom.c_str());
        if (tid < 0) {
            const std::string alt = chrom.size() > 3 && chrom.compare(0, 3, "chr") == 0 ? chrom.substr(3) : "chr" + chrom;
            tid = sam_hdr_name2tid(f.hdr, alt.c_str());
        }
        if (tid < 0) continue;
        hts_itr_t* itr = sam_itr_queryi(f.idx, tid, start, end);
        if (!itr) continue;
        int64_t bases = 0;
        int reads = 0;
        while (sam_itr_next(f.fp, itr, b) >= 0 && reads < 4000) {
            if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FDUP | BAM_FQCFAIL)) continue;
            const int64_t a0 = std::max<int64_t>(b->core.pos, start);
            const int64_t a1 = std::min<int64_t>(bam_endpos(b), end);
            if (a1 > a0) bases += a1 - a0;
            ++reads;
        }
        hts_itr_destroy(itr);
        total += (float)bases / (float)std::max<int64_t>(1, end - start);
    }
    bam_destroy1(b);
    return total;
}

static float sampleDepth(const std::string& chrom, int64_t start, int64_t end) {
    return sampleDepthIn(coverage.files, chrom, start, end);
}

static void coverageSlice(double budgetMs) {
    State& s = state();
    if (coverage.done) return;
    const auto t0 = std::chrono::steady_clock::now();
    while (coverage.chrom < coverage.depth.size()) {
        auto& bins = coverage.depth[coverage.chrom];
        if (coverage.bin >= bins.size()) { ++coverage.chrom; coverage.bin = 0; continue; }
        if (!std::isnan(bins[coverage.bin])) { ++coverage.bin; continue; }
        const int64_t mid = (int64_t)coverage.bin * coverage.binSize + coverage.binSize / 2;
        const int64_t half = std::min<int64_t>(coverage.binSize, 1000) / 2;
        const int64_t start = std::max<int64_t>(0, mid - half);
        const int64_t end = std::min<int64_t>(s.chroms[coverage.chrom].length, mid + half);
        bins[coverage.bin] = end > start ? sampleDepth(s.chroms[coverage.chrom].name, start, end) : 0.0f;
        ++coverage.bin;
        ++coverage.sampled;
        if (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() > budgetMs) return;
    }
    coverage.done = true;
}

// A layer of finer coverage bins: depth for each bin of `binSize` in `ranges`. It is read with
// its own file handles, on a worker thread (in slices per frame in the WASM build, which has no
// threads), and only drawn once `done`, so the ring never shows a half-read mix while zooming
struct FineLayer {
    struct Range { int chrom; int64_t first, last; };  // bins, inclusive
    int64_t binSize{0};
    std::vector<Range> ranges;
    std::vector<std::string> names;    // per chromosome index
    std::vector<int64_t> lengths;
    std::vector<std::string> paths;
    std::string reference;
    std::unordered_map<uint64_t, float> depth;  // binKey(chrom, bin) -> depth
    std::vector<CoverageFile> files;
    bool opened{false};
    size_t r{0};
    int64_t k{-1};
    std::atomic<bool> cancel{false}, done{false};

    static uint64_t binKey(int chrom, int64_t bin) { return ((uint64_t)chrom << 44) ^ (uint64_t)bin; }
    // Whether the layer has every bin of `want` at this bin size
    bool covers(int64_t size, const std::vector<Range>& want) const {
        if (size != binSize) return false;
        for (const auto& w : want) {
            bool in = false;
            for (const auto& h : ranges) in |= h.chrom == w.chrom && h.first <= w.first && h.last >= w.last;
            if (!in) return false;
        }
        return true;
    }
    void closeFiles() {
        for (auto& f : files) {
            if (f.idx) hts_idx_destroy(f.idx);
            if (f.hdr) sam_hdr_destroy(f.hdr);
            if (f.fp) hts_close(f.fp);
        }
        files.clear();
    }
    ~FineLayer() { closeFiles(); }

    // Reads bins for up to budgetMs (forever when negative). Returns true when the layer is complete
    bool run(double budgetMs) {
        const auto t0 = std::chrono::steady_clock::now();
        if (!opened) {
            opened = true;
            for (const auto& path : paths) {
                CoverageFile f;
                f.fp = sam_open(path.c_str(), "r");
                if (!f.fp) continue;
                if (!reference.empty()) hts_set_fai_filename(f.fp, reference.c_str());
                f.hdr = sam_hdr_read(f.fp);
                f.idx = f.hdr ? sam_index_load(f.fp, path.c_str()) : nullptr;
                if (!f.hdr || !f.idx) {
                    if (f.hdr) sam_hdr_destroy(f.hdr);
                    hts_close(f.fp);
                    continue;
                }
                files.push_back(f);
            }
        }
        for (; r < ranges.size(); ++r, k = -1) {
            const Range& w = ranges[r];
            if (k < 0) k = w.first;
            for (; k <= w.last; ++k) {
                if (cancel) return false;
                // The whole bin, or 1 kb at its middle, as for the coarse bins
                const int64_t mid = k * binSize + binSize / 2;
                const int64_t half = std::min<int64_t>(binSize, 1000) / 2;
                const int64_t start = std::max<int64_t>(0, mid - half);
                const int64_t end = std::min<int64_t>(lengths[(size_t)w.chrom], mid + half);
                depth[binKey(w.chrom, k)] = end > start ? sampleDepthIn(files, names[(size_t)w.chrom], start, end) : 0.0f;
                if (budgetMs >= 0 &&
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() > budgetMs) {
                    ++k;
                    return false;
                }
            }
        }
        closeFiles();
        return true;
    }
};

static void dropFineLayers() {
    if (coverage.job) coverage.job->cancel = true;
    coverage.job.reset();
    coverage.shown.reset();
    coverage.viewSpec.clear();
    coverage.drawn.reset();
    coverage.drawnSet = false;
    coverage.fadeFrom.reset();
    coverage.fadeStart = -1;
}

// Starts reading a layer: on a worker thread where there are threads
static void startFineLayer(std::shared_ptr<FineLayer> layer) {
    if (coverage.job) coverage.job->cancel = true;  // a worker still reading it stops soon
    coverage.job = layer;
#ifndef __EMSCRIPTEN__
    std::thread([layer]() {
        if (layer->run(-1)) layer->done = true;
    }).detach();
#endif
}

static constexpr double kCoverageFade = 0.3;  // seconds

// Once a layer is read, it is the one drawn: after any fade still running, so one fade never
// cuts into another. Returns true while one is still being read or waits to be swapped in
static bool updateFineLayer() {
    if (!coverage.job) return false;
#ifdef __EMSCRIPTEN__
    if (!coverage.job->done && coverage.job->run(6.0)) coverage.job->done = true;
#endif
    if (coverage.job->done && coverage.fadeStart < 0) {
        coverage.shown = coverage.job;
        coverage.job.reset();
        return false;
    }
    return true;
}

static float coverageScale() {
    if (coverage.sampledAtScale == coverage.sampled) return coverage.scaleMax;
    std::vector<float> values;
    for (const auto& bins : coverage.depth)
        for (float d : bins) if (!std::isnan(d) && d > 0) values.push_back(d);
    float m = 1;
    if (!values.empty()) {
        size_t k = (size_t)(values.size() * 0.95);
        if (k >= values.size()) k = values.size() - 1;
        std::nth_element(values.begin(), values.begin() + k, values.end());
        m = std::max(1.0f, values[k] * 1.15f);
    }
    coverage.scaleMax = m;
    coverage.sampledAtScale = coverage.sampled;
    return m;
}

// -----------------------------------------------------------------------------
// Layout
// -----------------------------------------------------------------------------

enum Lane { LaneSv = 0, LaneIndel, LaneSnv, LaneCount };

static int laneOf(int kind) {
    return kind == Snv ? LaneSnv : kind == Indel ? LaneIndel : LaneSv;
}

struct Layout {
    ImVec2 c;
    float R{0};          // outer edge of the ideogram, zoomed
    float R0{0};         // unzoomed
    float ideoIn{0}, ideoOut{0}, covIn{0}, covOut{0}, chordR{0};
    float band{1};       // how much thicker than unzoomed the rings are drawn
    float laneIn[LaneCount]{}, laneOut[LaneCount]{};
    bool lane[LaneCount]{};
    std::vector<double> a0;  // start angle of each chromosome; NAN when not drawn
    struct Seg { int chrom; int64_t start, end; double a0; };
    std::vector<Seg> segs;   // in ring order, grouped by chromosome
    std::vector<int> firstSeg, segCount;  // each chromosome's segments
    double radPerBp{0};
    double elideGap{0};      // angle left between two segments of a chromosome
    bool valid{false};
};

static Layout lastLayout;

static ImVec2 polar(const Layout& L, double a, float r) {
    return ImVec2(L.c.x + (float)std::cos(a) * r, L.c.y + (float)std::sin(a) * r);
}

static double segEnd(const Layout& L, const Layout::Seg& g) {
    return g.a0 + (double)(g.end - g.start) * L.radPerBp;
}

// Angle of a position: within its segment, or across the gap in proportion when it falls in a
// stretch left out; clamped to the chromosome's first and last segments
static double angleOf(const Layout& L, int chrom, int64_t pos) {
    const int f = L.firstSeg[chrom], n = L.segCount[chrom];
    if (n <= 0) return NAN;
    int a = 0, b = n - 1;
    while (a < b) {
        const int m = (a + b + 1) / 2;
        if (L.segs[f + m].start <= pos) a = m;
        else b = m - 1;
    }
    const Layout::Seg& g = L.segs[f + a];
    if (pos <= g.start) return g.a0;
    if (pos <= g.end || a == n - 1) return g.a0 + (double)(std::min(pos, g.end) - g.start) * L.radPerBp;
    const Layout::Seg& next = L.segs[f + a + 1];
    const double e = segEnd(L, g);
    return e + (next.a0 - e) * (double)(pos - g.end) / (double)std::max<int64_t>(1, next.start - g.end);
}

static Layout makeLayout(ImVec2 canvasMin, ImVec2 canvasMax, bool showCoverage) {
    State& s = state();
    Layout L;
    const ImVec2 size(canvasMax.x - canvasMin.x, canvasMax.y - canvasMin.y);
    const float outer = ImGui::GetFontSize() * 1.25f + 16.0f;  // names and ticks outside the ring
    L.R0 = std::max(24.0f, std::min(size.x, size.y) * 0.5f - outer);
    L.R = L.R0 * s.zoom;
    L.c = ImVec2(canvasMin.x + size.x * 0.5f + s.pan.x, canvasMin.y + size.y * 0.5f + s.pan.y);
    L.lane[LaneSv] = s.kindCounts[Ins] + s.kindCounts[Other] > 0;  // the other SVs are arcs
    L.lane[LaneIndel] = s.kindCounts[Indel] > 0;
    L.lane[LaneSnv] = s.kindCounts[Snv] > 0;
    float ideoT = std::clamp(L.R0 * 0.055f, 5.0f, 14.0f);
    float covT = std::clamp(L.R0 * 0.11f, 8.0f, 30.0f);
    float laneT = std::clamp(L.R0 * 0.05f, 5.0f, 13.0f);
    // Zoomed in, only a strip of the ring is on screen: the rings thicken with the square root of
    // the zoom, until together they take half the plot, so the strip is not squashed into a thin
    // band with the rest of the plot empty
    float rings = ideoT + 3.0f + (showCoverage ? covT + 3.0f : 0.0f);
    for (int l = 0; l < LaneCount; ++l) if (L.lane[l]) rings += laneT + 2.0f;
    L.band = std::clamp(std::sqrt(s.zoom), 1.0f, std::max(1.0f, 0.5f * std::min(size.x, size.y) / rings));
    ideoT *= L.band;
    covT *= L.band;
    laneT *= L.band;
    L.ideoOut = L.R;
    L.ideoIn = L.R - ideoT;
    float r = L.ideoIn - 3.0f * L.band;
    if (showCoverage) {
        L.covOut = r;
        L.covIn = r - covT;
        r = L.covIn - 3.0f * L.band;
    }
    for (int l = 0; l < LaneCount; ++l) {
        if (!L.lane[l]) continue;
        L.laneOut[l] = r;
        L.laneIn[l] = r - laneT;
        r = L.laneIn[l] - 2.0f * L.band;
    }
    L.chordR = std::max(4.0f, r - 2.0f);

    L.a0.assign(s.chroms.size(), NAN);
    L.firstSeg.assign(s.chroms.size(), 0);
    L.segCount.assign(s.chroms.size(), 0);
    const auto& segs = segments();
    int64_t total = 0;
    int shown = 0, elided = 0, prev = -1;
    for (const auto& g : segs) {
        total += g.end - g.start;
        if (g.chrom != prev) ++shown;
        else ++elided;
        prev = g.chrom;
    }
    if (shown == 0 || total <= 0) return L;
    // Thin gaps between chromosomes, as in Circos and circlize, smaller when there are many; wider
    // gaps where a chromosome is cut, wide enough to show the break
    L.elideGap = elided > 0 ? std::min(std::max(18.0 / L.R0, 1.5 * kPi / 180.0), 0.25 * kTau / elided) : 0.0;
    double gap = 0.0;
    if (shown > 1 || elided > 0)
        gap = std::min(s.clusters ? std::max(3.0 * kPi / 180.0, L.elideGap * 1.3) : 0.6 * kPi / 180.0, 0.2 * kTau / shown);
    L.radPerBp = (kTau - gap * shown - L.elideGap * elided) / (double)total;
    double a = -kPi / 2 + gap / 2;
    prev = -1;
    for (const auto& g : segs) {
        if (g.chrom != prev) {
            if (prev >= 0) a += gap;
            L.a0[g.chrom] = a;
            L.firstSeg[g.chrom] = (int)L.segs.size();
        } else {
            a += L.elideGap;
        }
        L.segs.push_back({g.chrom, g.start, g.end, a});
        ++L.segCount[g.chrom];
        a += (double)(g.end - g.start) * L.radPerBp;
        prev = g.chrom;
    }
    L.valid = true;
    return L;
}

// Angles of the ring that can be on screen: everything when the centre is in view
struct VisibleArc { double lo{0}, hi{0}; bool all{true}; };

static VisibleArc visibleArc(const Layout& L, ImVec2 mn, ImVec2 mx) {
    VisibleArc v;
    if (L.c.x >= mn.x && L.c.x <= mx.x && L.c.y >= mn.y && L.c.y <= mx.y) return v;
    v.all = false;
    const double ref = std::atan2((mn.y + mx.y) * 0.5 - L.c.y, (mn.x + mx.x) * 0.5 - L.c.x);
    double lo = 0, hi = 0;
    const ImVec2 corners[4] = {mn, ImVec2(mx.x, mn.y), mx, ImVec2(mn.x, mx.y)};
    for (const auto& p : corners) {
        double d = std::atan2(p.y - L.c.y, p.x - L.c.x) - ref;
        while (d > kPi) d -= kTau;
        while (d <= -kPi) d += kTau;
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }
    v.lo = ref + lo;
    v.hi = ref + hi;
    return v;
}

template <typename F>
static void forVisible(const VisibleArc& v, double s, double e, F f) {
    if (v.all) { f(s, e); return; }
    for (int k = -1; k <= 1; ++k) {
        const double lo = std::max(s, v.lo + k * kTau), hi = std::min(e, v.hi + k * kTau);
        if (lo < hi) f(lo, hi);
    }
}

static bool angleVisible(const VisibleArc& v, double a) {
    if (v.all) return true;
    for (int k = -1; k <= 1; ++k)
        if (a >= v.lo + k * kTau && a <= v.hi + k * kTau) return true;
    return false;
}

// -----------------------------------------------------------------------------
// Drawing
// -----------------------------------------------------------------------------

static ImU32 skColor(const SkPaint& p, float alpha = 1.0f) {
    const SkColor c = p.getColor();
    return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), (int)(SkColorGetA(c) * alpha));
}

// Light themes draw the plot on white, where the palette's hairlines and panel shades, made for
// controls, are lost: there these are shades of the text instead
static ImU32 inkColor(const ImVec4& darkThemes, float darkAlpha, float lightAlpha) {
    const auto& pal = Themes::UI::palette();
    return pal.light ? Themes::UI::u32(pal.text, lightAlpha) : Themes::UI::u32(darkThemes, darkAlpha);
}

// Greys of the cytobands (and the coverage) are darkened on light themes, most of all the white
// bands, which could not be told from the plot's background; colours are kept
static ImU32 bandColor(const SkPaint& p, float darken) {
    const SkColor c = p.getColor();
    const int r = SkColorGetR(c), g = SkColorGetG(c), b = SkColorGetB(c);
    if (!Themes::UI::palette().light || std::max({r, g, b}) - std::min({r, g, b}) > 40) return skColor(p);
    return IM_COL32((int)(r * darken), (int)(g * darken), (int)(b * darken), SkColorGetA(c));
}

static ImU32 kindColor(const Themes::BaseTheme& t, int kind, float alpha = 1.0f) {
    switch (kind) {
        case Del: return skColor(t.fcDel, alpha);
        case Dup: return skColor(t.fcDup, alpha);
        case Inv: return skColor(t.fcInvF, alpha);
        case Ins: return skColor(t.fcIns, alpha);
        // Breakends in dark grey on white and gold on black, rather than the themes' pale
        // translocation pink, which is lost against the plot's background
        case Bnd: return Themes::UI::palette().light ? IM_COL32(72, 72, 78, (int)(255 * alpha))
                                                     : IM_COL32(232, 178, 40, (int)(255 * alpha));
        case Indel: return skColor(t.fcSoftClip, alpha);
        case Snv: return Themes::UI::u32(Themes::UI::palette().text, 0.75f * alpha);
        default: return Themes::UI::u32(Themes::UI::palette().textMuted, alpha);
    }
}

// Vertices a window's draw list can take: 16-bit indices without the renderer's vertex offset
// (WebGL) wrap past 65535
static int vertexLimit(const ImDrawList* dl) {
    return (dl->Flags & ImDrawListFlags_AllowVtxOffset) ? 4000000 : 60000;
}

// Filled annular sector from angle a0 to a1, as a strip of quads (an annulus is not convex)
static void ringSector(ImDrawList* dl, ImVec2 c, float r0, float r1, double a0, double a1, ImU32 col, int segs) {
    segs = std::max(1, segs);
    dl->PrimReserve(segs * 6, (segs + 1) * 2);
    const ImVec2 uv = dl->_Data->TexUvWhitePixel;
    const unsigned int base = dl->_VtxCurrentIdx;
    for (int i = 0; i <= segs; ++i) {
        const double a = a0 + (a1 - a0) * i / segs;
        const float cs = (float)std::cos(a), sn = (float)std::sin(a);
        dl->PrimWriteVtx(ImVec2(c.x + cs * r1, c.y + sn * r1), uv, col);
        dl->PrimWriteVtx(ImVec2(c.x + cs * r0, c.y + sn * r0), uv, col);
    }
    for (int i = 0; i < segs; ++i) {
        const unsigned int k = base + i * 2;
        dl->PrimWriteIdx((ImDrawIdx)k); dl->PrimWriteIdx((ImDrawIdx)(k + 1)); dl->PrimWriteIdx((ImDrawIdx)(k + 2));
        dl->PrimWriteIdx((ImDrawIdx)(k + 1)); dl->PrimWriteIdx((ImDrawIdx)(k + 3)); dl->PrimWriteIdx((ImDrawIdx)(k + 2));
    }
}

// A variant mark: a sector of its ring, drawn with anti-aliased edges (the plain sector has none,
// so thin marks at an angle came out jagged). Marks under 4 px wide are a smooth line instead.
static void markSector(ImDrawList* dl, ImVec2 c, float r0, float r1, double a0, double a1, ImU32 col, int segs) {
    const ImDrawListFlags saved = dl->Flags;
    dl->Flags |= ImDrawListFlags_AntiAliasedLines;
    const float width = (float)(a1 - a0) * r1;
    if (width < 4.0f) {
        const double am = (a0 + a1) * 0.5;
        const ImVec2 dir((float)std::cos(am), (float)std::sin(am));
        dl->AddLine(ImVec2(c.x + dir.x * r0, c.y + dir.y * r0), ImVec2(c.x + dir.x * r1, c.y + dir.y * r1),
                    col, std::max(1.0f, width));
    } else {
        ringSector(dl, c, r0, r1, a0, a1, col, segs);
        dl->PathArcTo(c, r1, (float)a0, (float)a1, segs);
        dl->PathArcTo(c, r0, (float)a1, (float)a0, segs);
        dl->PathStroke(col, ImDrawFlags_Closed, 1.0f);
    }
    dl->Flags = saved;
}

static int arcSegments(double a0, double a1, float r) {
    return std::clamp((int)((a1 - a0) * r / 5.0) + 1, 1, 160);
}

// Where a variant's block is drawn: the angles it covers, widened to be seen
static void markAngles(const Layout& L, const Variant& v, double& a0, double& a1) {
    const int64_t start = v.chrom2 == v.chrom ? std::min(v.pos, v.end) : v.pos;
    const int64_t end = v.chrom2 == v.chrom ? std::max(v.end, v.pos + 1) : v.pos + 1;
    a0 = angleOf(L, v.chrom, start);
    a1 = angleOf(L, v.chrom, end);
    const float r = L.laneOut[laneOf(v.kind)];
    const double minA = 1.6 / std::max(1.0f, r);
    if (a1 - a0 < minA) {
        const double m = (a0 + a1) * 0.5;
        a0 = m - minA * 0.5;
        a1 = m + minA * 0.5;
    }
}

// Drawn as an arc: SVs with two breakpoints. Arcs that overlap or nest can all be seen, where
// blocks would hide each other. By what the variant is, never by its size on screen, so it does
// not change shape with the zoom
static bool drawnAsChord(const Variant& v) {
    return v.chrom2 != v.chrom || v.kind == Del || v.kind == Dup || v.kind == Inv || v.kind == Bnd;
}

// On chromosomes shown, and within them: a reference shorter than the variant file's contigs
// (another assembly) would otherwise put variants on the next chromosome
static bool drawable(const Layout& L, const Variant& v) {
    const State& s = state();
    if (std::isnan(L.a0[v.chrom]) || std::isnan(L.a0[v.chrom2])) return false;
    return v.pos <= s.chroms[v.chrom].length && v.end <= s.chroms[v.chrom2].length;
}

struct Chord { ImVec2 p1, c1, c2, p2; };

static Chord chordOf(const Layout& L, const Variant& v) {
    const double a1 = angleOf(L, v.chrom, v.pos), a2 = angleOf(L, v.chrom2, v.end);
    double d = std::fabs(a2 - a1);
    if (d > kPi) d = kTau - d;
    double mid = (a1 + a2) * 0.5;
    if (std::fabs(a2 - a1) > kPi) mid += kPi;  // the short way round
    const float rc = L.chordR;
    const float len = 2.0f * rc * (float)std::sin(d * 0.5);
    // 8 pixels deep and more with length, so that two places close together are still an arc that
    // can be seen, and one inside another is shallower than it
    const float ctrlR = std::max(0.0f, std::min(rc * (float)std::cos(d * 0.5) - 0.35f * len - 16.0f, rc * (float)(1.0 - d / kPi)));
    Chord c{polar(L, a1, rc), {}, {}, polar(L, a2, rc)};
    // One control point, as a cubic; for ends close together, two level with the ends instead, so
    // that a short arc is a rounded loop and not a spike
    const ImVec2 q = polar(L, mid, ctrlR);
    const float loop = std::clamp(1.0f - len / 40.0f, 0.0f, 1.0f);
    const ImVec2 in((q.x - polar(L, mid, rc).x) * 0.67f, (q.y - polar(L, mid, rc).y) * 0.67f);
    auto control = [&](ImVec2 p) {
        return ImVec2((p.x + (q.x - p.x) * 2.0f / 3.0f) * (1 - loop) + (p.x + in.x) * loop,
                      (p.y + (q.y - p.y) * 2.0f / 3.0f) * (1 - loop) + (p.y + in.y) * loop);
    };
    c.c1 = control(c.p1);
    c.c2 = control(c.p2);
    return c;
}

// Enough lines for a smooth curve: more for one drawn large, when few are on screen
static int chordSegments(const Chord& c) {
    const float bend = std::hypot(c.p1.x - c.c1.x - c.c2.x + c.p2.x, c.p1.y - c.c1.y - c.c2.y + c.p2.y);
    return std::clamp((int)std::sqrt(bend * 1.5f), 12, 96);
}

static ImVec2 bezierAt(const Chord& c, float t) {
    const float u = 1 - t;
    const float a = u * u * u, b = 3 * u * u * t, d = 3 * u * t * t, e = t * t * t;
    return ImVec2(a * c.p1.x + b * c.c1.x + d * c.c2.x + e * c.p2.x, a * c.p1.y + b * c.c1.y + d * c.c2.y + e * c.p2.y);
}

static void drawChord(ImDrawList* dl, const Chord& c, ImU32 col, float thickness) {
    const float apart = std::hypot(c.p2.x - c.p1.x, c.p2.y - c.p1.y);
    if (apart < 3.0f) {  // no room between the two sides: a tick as wide as the loop would be
        const ImVec2 from((c.p1.x + c.p2.x) * 0.5f, (c.p1.y + c.p2.y) * 0.5f);
        dl->AddLine(from, bezierAt(c, 0.5f), col, thickness + apart * 0.5f);
    } else {
        dl->AddBezierCubic(c.p1, c.c1, c.c2, c.p2, col, thickness, chordSegments(c));
    }
}

static bool chordInView(const Chord& c, ImVec2 mn, ImVec2 mx) {
    const float x0 = std::min({c.p1.x, c.c1.x, c.c2.x, c.p2.x}), x1 = std::max({c.p1.x, c.c1.x, c.c2.x, c.p2.x});
    const float y0 = std::min({c.p1.y, c.c1.y, c.c2.y, c.p2.y}), y1 = std::max({c.p1.y, c.c1.y, c.c2.y, c.p2.y});
    return x1 >= mn.x && x0 <= mx.x && y1 >= mn.y && y0 <= mx.y;
}

static float distToChord(const Chord& c, ImVec2 p) {
    float best = FLT_MAX;
    ImVec2 prev = c.p1;
    for (int i = 1; i <= 20; ++i) {
        const ImVec2 q = bezierAt(c, i / 20.0f);
        const ImVec2 cp = ImLineClosestPoint(prev, q, p);
        best = std::min(best, ImLengthSqr(ImVec2(cp.x - p.x, cp.y - p.y)));
        prev = q;
    }
    return std::sqrt(best);
}

bool variantPoint(int i, ImVec2& out) {
    const State& s = state();
    const Layout& L = lastLayout;
    if (!L.valid || i < 0 || i >= (int)s.variants.size()) return false;
    const Variant& v = s.variants[i];
    if (!passes(i) || !drawable(L, v)) return false;
    if (drawnAsChord(v)) {
        out = bezierAt(chordOf(L, v), 0.5f);
    } else {
        double a0, a1;
        markAngles(L, v, a0, a1);
        const int l = laneOf(v.kind);
        out = polar(L, (a0 + a1) * 0.5, (L.laneIn[l] + L.laneOut[l]) * 0.5f);
    }
    return out.x >= s.canvasMin.x && out.x <= s.canvasMax.x && out.y >= s.canvasMin.y && out.y <= s.canvasMax.y;
}

static double niceStep(double x) {
    const double p = std::pow(10.0, std::floor(std::log10(std::max(1.0, x))));
    const double m = x / p;
    return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10) * p;
}

static std::string formatBp(int64_t v, double step) {
    char buf[32];
    if (step >= 1e6) std::snprintf(buf, sizeof(buf), std::fmod(step, 1e6) == 0 ? "%.0fM" : "%.1fM", v / 1e6);
    else if (step >= 1e3) std::snprintf(buf, sizeof(buf), std::fmod(step, 1e3) == 0 ? "%.0fk" : "%.1fk", v / 1e3);
    else std::snprintf(buf, sizeof(buf), "%lld", (long long)v);
    return buf;
}

// Start of a cut segment, to a precision that tells clusters of the size chosen apart
static std::string formatStart(int64_t v, int64_t clusterBp) {
    char buf[32];
    if (v >= 1000000) std::snprintf(buf, sizeof(buf), "%.*fM", clusterBp >= 1000000 ? 1 : clusterBp >= 100000 ? 2 : 3, v / 1e6);
    else if (v >= 1000) std::snprintf(buf, sizeof(buf), "%.*fk", clusterBp >= 10000 ? 0 : 1, v / 1e3);
    else std::snprintf(buf, sizeof(buf), "%lld", (long long)v);
    return buf;
}

// Text placed outside the ring at angle a, its nearest edge at radius r
static ImVec2 outsideText(const Layout& L, double a, float r, ImVec2 size) {
    const float cs = (float)std::cos(a), sn = (float)std::sin(a);
    const float push = std::fabs(cs) * size.x * 0.5f + std::fabs(sn) * size.y * 0.5f;
    const ImVec2 p = polar(L, a, r + push);
    return ImVec2(p.x - size.x * 0.5f, p.y - size.y * 0.5f);
}

static std::string variantTooltip(const Variant& v) {
    const State& s = state();
    const std::string& c1 = s.chroms[v.chrom].name;
    const std::string& c2 = s.chroms[v.chrom2].name;
    std::string text = "ID: " + (v.id.empty() || v.id == "." ? std::string("-") : v.id) + "\n";
    text += "Type: " + (v.vartype.empty() ? std::string(kindName(v.kind)) : v.vartype) + "\n";
    if (v.chrom2 != v.chrom) {
        text += "Position: " + c1 + ":" + Utils::formatNum((int)(v.pos + 1)) + " - " + c2 + ":" + Utils::formatNum((int)(v.end + 1));
        text += "\nLength: -";
    } else {
        text += "Position: " + c1 + ":" + Utils::formatNum((int)(v.pos + 1));
        if (v.end > v.pos + 1) text += "-" + Utils::formatNum((int)v.end);
        text += "\nLength: " + Utils::formatNum((int)std::max<int64_t>(1, v.end - v.pos)) + " bp";
    }
    return text;
}

// The table row (index into the variant file's labels) of variant v, reading on as far as needed
static int labelIndexOf(HGW::GwVariantTrack& vt, const Variant& v) {
    const State& s = state();
    const std::string& chrom = s.chroms[v.chrom].name;
    auto matches = [&](const Utils::Label& l) {
        return l.pos == (int)v.pos && l.variantId == v.id &&
               (l.chrom == chrom || "chr" + l.chrom == chrom || l.chrom == "chr" + chrom);
    };
    // The record number is the row, unless the table has added search matches out of order
    auto& labels = vt.multiLabels;
    if (v.ordinal >= (int)labels.size()) vt.iterateToIndex(v.ordinal + 1);
    if (v.ordinal < (int)labels.size() && matches(labels[v.ordinal])) return v.ordinal;
    for (int i = 0; i < (int)labels.size(); ++i)
        if (matches(labels[i])) return i;
    return -1;
}

static void visit(Manager::GwPlot* plot, int variant) {
    State& s = state();
    if (plot->variantTracks.empty()) return;
    auto& vt = plot->variantTracks[plot->variantFileSelection];
    const int row = labelIndexOf(vt, s.variants[variant]);
    s.selected = variant;
    if (row >= 0) visitVariantRow(plot, row);
}

// Legend: a column of swatches with counts in the bottom-left corner when the circle leaves the
// corner free, else names only, flowing in rows along the bottom with the circle above them
struct Legend {
    bool corner{true};
    float band{0};   // height kept free at the bottom for the rows
};

static float legendFontSize() { return ImGui::GetFontSize() * 0.85f; }

static Legend planLegend(ImVec2 mn, ImVec2 mx) {
    const State& s = state();
    Legend lg;
    const float fs = legendFontSize(), sw = fs * 0.75f, rowH = fs + 3.0f;
    ImFont* font = ImGui::GetFont();
    int rows = 0;
    float colW = 0, rowW = 0;
    for (int k = 0; k < KindCount; ++k) {
        if (!legendCount(k)) continue;
        ++rows;
        char buf[48];
        std::snprintf(buf, sizeof(buf), "%s  %s", kindName(k), Utils::formatNum(legendCount(k)).c_str());
        colW = std::max(colW, sw + 5.0f + font->CalcTextSizeA(fs, FLT_MAX, 0, buf).x);
    }
    if (rows == 0) return lg;
    // The circle with its names, at zoom 1, reaches min(w, h) / 2 from the centre
    const ImVec2 c((mn.x + mx.x) * 0.5f, (mn.y + mx.y) * 0.5f);
    const float reach = std::min(mx.x - mn.x, mx.y - mn.y) * 0.5f;
    const ImVec2 inner(mn.x + 8.0f + colW, mx.y - 6.0f - rows * rowH);
    if (ImLengthSqr(ImVec2(inner.x - c.x, inner.y - c.y)) >= reach * reach) return lg;
    lg.corner = false;
    int lines = 1;
    for (int k = 0; k < KindCount; ++k) {
        if (!legendCount(k)) continue;
        const float w = sw + 4.0f + font->CalcTextSizeA(fs, FLT_MAX, 0, kindName(k)).x + 10.0f;
        if (rowW > 0 && rowW + w > mx.x - mn.x - 12.0f) { ++lines; rowW = 0; }
        rowW += w;
    }
    lg.band = lines * rowH + 6.0f;
    return lg;
}

static void drawLegend(ImDrawList* dl, const Themes::BaseTheme& theme, ImVec2 mn, ImVec2 mx, const Legend& lg) {
    const State& s = state();
    const float fs = legendFontSize();
    ImFont* font = ImGui::GetFont();
    const float sw = fs * 0.75f, rowH = fs + 3.0f;
    const ImU32 textCol = inkColor(Themes::UI::palette().textMuted, 1.0f, 0.85f);
    int rows = 0;
    for (int k = 0; k < KindCount; ++k) rows += legendCount(k) > 0;
    if (rows == 0) return;
    if (lg.corner) {
        float y = mx.y - rows * rowH - 6.0f;
        const float x = mn.x + 8.0f;
        for (int k = 0; k < KindCount; ++k) {
            if (!legendCount(k)) continue;
            const ImVec2 q(x, y + (rowH - sw) * 0.5f);
            dl->AddRectFilled(q, ImVec2(q.x + sw, q.y + sw), kindColor(theme, k), 2.0f);
            char buf[48];
            std::snprintf(buf, sizeof(buf), "%s  %s", kindName(k), Utils::formatNum(legendCount(k)).c_str());
            dl->AddText(font, fs, ImVec2(x + sw + 5.0f, y + (rowH - fs) * 0.5f), textCol, buf);
            y += rowH;
        }
        return;
    }
    float x = mn.x + 6.0f, y = mx.y - lg.band + 3.0f;
    for (int k = 0; k < KindCount; ++k) {
        if (!legendCount(k)) continue;
        const float w = sw + 4.0f + font->CalcTextSizeA(fs, FLT_MAX, 0, kindName(k)).x + 10.0f;
        if (x > mn.x + 6.0f && x + w > mx.x - 6.0f) { x = mn.x + 6.0f; y += rowH; }
        dl->AddRectFilled(ImVec2(x, y + (rowH - sw) * 0.5f), ImVec2(x + sw, y + (rowH + sw) * 0.5f), kindColor(theme, k), 2.0f);
        dl->AddText(font, fs, ImVec2(x + sw + 4.0f, y + (rowH - fs) * 0.5f), textCol, kindName(k));
        x += w;
    }
}

static int currentTableVariant(Manager::GwPlot* plot) {
    if (plot->variantTracks.empty()) return -1;
    auto& vt = plot->variantTracks[plot->variantFileSelection];
    int row = plot->mode == Manager::Show::SINGLE ? plot->liveVariantIndex : vt.blockStart + std::max(0, plot->mouseOverTileIndex);
    if (row < 0 || row >= (int)vt.multiLabels.size()) return -1;
    const auto& l = vt.multiLabels[row];
    auto it = state().byLocus.find(locusKey(l.chrom, l.pos, l.variantId));
    return it == state().byLocus.end() ? -1 : it->second;
}

// -----------------------------------------------------------------------------
// Zoom
// -----------------------------------------------------------------------------

static constexpr float kMaxZoom = 20000.0f;

// The region of the alignment view that is active, when there is one to zoom to; else null, with
// the reason in `why`
static const Utils::Region* regionInView(const Manager::GwPlot* plot, const char*& why) {
    why = "Zoom to the region in the alignment view";
    if (plot->mode != Manager::Show::SINGLE || plot->regions.empty()) {
        why = "Open the alignment view to zoom to its region";
        return nullptr;
    }
    const Utils::Region& r = plot->regions[std::clamp(plot->regionSelection, 0, (int)plot->regions.size() - 1)];
    const int chrom = r.chrom.empty() ? -1 : findChrom(r.chrom);
    if (chrom < 0 || !std::any_of(segments().begin(), segments().end(), [&](const Segment& g) { return g.chrom == chrom; })) {
        why = "The chromosome in the alignment view is not drawn in this plot";
        return nullptr;
    }
    if (!std::any_of(segments().begin(), segments().end(), [&](const Segment& g) {
            return g.chrom == chrom && r.start < g.end && r.end >= g.start; })) {
        why = "The region in the alignment view is outside the clusters drawn";
        return nullptr;
    }
    return &r;
}

// Middle of the rings, from the ring's centre
static float ringMiddle(const Layout& L) { return (L.R + L.chordR) * 0.5f; }

// Zooms by a factor, keeping what is at a screen point where it is: the same angle, and the same
// place across the rings, which thicken as the zoom grows
static void zoomAbout(ImVec2 at, float factor, ImVec2 mn, ImVec2 plotMax) {
    State& s = state();
    const Layout before = makeLayout(mn, plotMax, s.showCoverage);
    s.zoom = std::clamp(s.zoom * factor, 1.0f, kMaxZoom);
    if (s.zoom == 1.0f) {
        s.pan = ImVec2(0, 0);
        return;
    }
    const Layout after = makeLayout(mn, plotMax, s.showCoverage);  // same pan, same centre
    const ImVec2 v(at.x - before.c.x, at.y - before.c.y);
    const float r = std::sqrt(v.x * v.x + v.y * v.y);
    if (r <= 1e-3f) return;
    // Outside the ring: the same distance outside (names and ticks keep their size); in the
    // rings: the same place across them; inside: in proportion to the space
    float to;
    if (r >= before.R) to = after.R + (r - before.R);
    else if (r >= before.chordR) to = after.R - (before.R - r) * after.band / before.band;
    else to = r * after.chordR / std::max(1.0f, before.chordR);
    const ImVec2 c(at.x - v.x / r * to, at.y - v.y / r * to);
    s.pan = ImVec2(s.pan.x + c.x - before.c.x, s.pan.y + c.y - before.c.y);
}

// What the zoom buttons zoom about: the middle of the plot. But while that is among the chords and
// the ring beside it is on screen, the ring, which would otherwise be off screen after a press or
// two with nothing left to see. From the whole circle, the ring at the region in view
static ImVec2 buttonZoomPoint(const Manager::GwPlot* plot, ImVec2 mn, ImVec2 plotMax) {
    const State& s = state();
    const Layout L = makeLayout(mn, plotMax, s.showCoverage);
    const ImVec2 mid((mn.x + plotMax.x) * 0.5f, (mn.y + plotMax.y) * 0.5f);
    if (!L.valid) return mid;
    const ImVec2 v(mid.x - L.c.x, mid.y - L.c.y);
    if (v.x * v.x + v.y * v.y >= L.chordR * L.chordR) return mid;
    double a = std::atan2(v.y, v.x);
    if (std::fabs(v.x) < 1.0f && std::fabs(v.y) < 1.0f) {
        const char* why;
        const Utils::Region* r = regionInView(plot, why);
        a = r ? angleOf(L, findChrom(r->chrom), ((int64_t)r->start + r->end) / 2) : -kPi / 2;
    }
    const ImVec2 p = polar(L, a, ringMiddle(L));
    return p.x >= mn.x && p.x <= plotMax.x && p.y >= mn.y && p.y <= plotMax.y ? p : mid;
}

// Puts a region's part of the rings in the middle of the plot, across half its width when the
// zoom goes that far
static void zoomToRegion(const Utils::Region& region, ImVec2 mn, ImVec2 plotMax) {
    State& s = state();
    const int chrom = findChrom(region.chrom);
    const Layout whole = makeLayout(mn, plotMax, s.showCoverage);
    if (!whole.valid || chrom < 0 || whole.segCount[chrom] <= 0) return;
    const double a0 = angleOf(whole, chrom, region.start), a1 = angleOf(whole, chrom, std::max(region.start + 1, region.end));
    const double across = 2.0 * whole.R0 * std::sin(std::min(a1 - a0, kPi) * 0.5);  // unzoomed
    const double want = 0.5 * std::min(plotMax.x - mn.x, plotMax.y - mn.y);
    s.zoom = (float)std::clamp(want / std::max(across, 1e-9), 1.0, (double)kMaxZoom);
    s.pan = ImVec2(0, 0);
    if (s.zoom == 1.0f) return;
    const Layout L = makeLayout(mn, plotMax, s.showCoverage);
    const double a = (a0 + a1) * 0.5, r = ringMiddle(L);
    s.pan = ImVec2((float)(-std::cos(a) * r), (float)(-std::sin(a) * r));
}

bool ringPoint(const std::string& chrom, int64_t pos, ImVec2& out) {
    const int i = findChrom(chrom);
    if (i < 0 || !lastLayout.valid || i >= (int)lastLayout.segCount.size() || lastLayout.segCount[i] <= 0) return false;
    out = polar(lastLayout, angleOf(lastLayout, i, pos), ringMiddle(lastLayout));
    return true;
}

// Zoom out, zoom in and zoom to the region in view, with the icons of the region boxes
static void drawZoomButtons(Manager::GwPlot* plot) {
    State& s = state();
    const float side = ImGui::GetFrameHeight();
    const float stroke = iconStrokeThickness(plot->monitorScale);
    const char* why;
    const bool viewable = regionInView(plot, why) != nullptr;
    auto button = [&](const char* id, ZoomIcon icon, bool enabled, bool repeat, const char* tip, ImVec2& at) {
        ImGui::BeginDisabled(!enabled);
        ImGui::PushItemFlag(ImGuiItemFlags_ButtonRepeat, repeat);  // held down, keeps zooming
        const bool pressed = ImGui::Button(id, ImVec2(side, side));
        ImGui::PopItemFlag();
        if (repeat && ImGui::IsItemActive()) plot->requestUiWake(ImGui::GetTime() + 0.02);
        ImGui::EndDisabled();
        const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax();
        at = ImVec2((a.x + b.x) * 0.5f, (a.y + b.y) * 0.5f);
        const bool lit = enabled && (ImGui::IsItemHovered() || ImGui::IsItemActive());
        const auto& pal = Themes::UI::palette();
        drawZoomIcon(ImGui::GetWindowDrawList(), a, b,
                     Themes::UI::u32(lit ? pal.text : pal.textMuted, enabled ? 1.0f : ImGui::GetStyle().DisabledAlpha), stroke, icon);
        if (!ImGui::IsItemActive() && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("%s", tip);
        return pressed;
    };
    Themes::UI::pushIconButtonStyle();
    if (button("##circos_zoom_out", ZoomIcon::Out, s.zoom > 1.0f, true, "Zoom out", s.zoomOutAt)) --s.zoomSteps;
    ImGui::SameLine(0, 0);
    if (button("##circos_zoom_in", ZoomIcon::In, s.zoom < kMaxZoom, true, "Zoom in", s.zoomInAt)) ++s.zoomSteps;
    ImGui::SameLine(0, 0);
    if (button("##circos_zoom_view", ZoomIcon::Target, viewable, false, why, s.zoomViewAt)) s.zoomToView = true;
    Themes::UI::popIconButtonStyle();
}

// The plot: rings, marks, chords, labels, legend; hit tests and zoom / pan
static void drawCanvas(Manager::GwPlot* plot) {
    State& s = state();
    const Themes::BaseTheme& theme = plot->opts.theme;
    const auto& pal = Themes::UI::palette();
    ImGuiIO& io = ImGui::GetIO();

    ImVec2 size = ImGui::GetContentRegionAvail();
    size.x = std::max(size.x, 40.0f);
    size.y = std::max(size.y, 40.0f);
    const ImVec2 mn = ImGui::GetCursorScreenPos();
    const ImVec2 mx(mn.x + size.x, mn.y + size.y);
    s.canvasMin = mn;
    s.canvasMax = mx;

    ImGui::InvisibleButton("##circos_canvas", size, ImGuiButtonFlags_MouseButtonLeft);
    const bool hoveredCanvas = ImGui::IsItemHovered();
    const bool active = ImGui::IsItemActive();
    const bool released = ImGui::IsItemDeactivated();
    static bool dragged = false;
    static ImVec2 panFrom;
    if (ImGui::IsItemActivated()) {
        dragged = false;
        panFrom = s.pan;
    }
    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelY);

    // Zoom about the pointer with the wheel, or with the toolbar's buttons; drag to pan
    const Legend legend = planLegend(mn, mx);
    const ImVec2 plotMax(mx.x, mx.y - legend.band);
    if (hoveredCanvas && io.MouseWheel != 0.0f) zoomAbout(io.MousePos, std::pow(1.18f, io.MouseWheel), mn, plotMax);
    if (s.zoomSteps != 0) zoomAbout(buttonZoomPoint(plot, mn, plotMax), std::pow(1.5f, (float)s.zoomSteps), mn, plotMax);
    s.zoomSteps = 0;
    if (s.zoomToView) {
        const char* why;
        if (const Utils::Region* r = regionInView(plot, why)) zoomToRegion(*r, mn, plotMax);
        s.zoomToView = false;
    }
    // Measured from where the button was pressed, not summed per frame, so the plot stays under
    // the pointer; also on the release frame, for a move that arrives with the release
    if (active || released) {
        const ImVec2 d(io.MousePos.x - io.MouseClickedPos[0].x, io.MousePos.y - io.MouseClickedPos[0].y);
        if (dragged || d.x * d.x + d.y * d.y > 9.0f) {
            dragged = true;
            s.pan = ImVec2(panFrom.x + d.x, panFrom.y + d.y);
        }
    }
    if (dragged && active) ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeAll);

    Layout L = makeLayout(mn, plotMax, s.showCoverage);
    // The ring's unzoomed radius changed (the window resized, docked or undocked): scale the pan
    // with it, so a zoomed view keeps what is at the middle of the plot instead of flying off
    static float panR0 = 0;
    if (panR0 > 0 && L.R0 != panR0 && (s.pan.x != 0 || s.pan.y != 0)) {
        s.pan = ImVec2(s.pan.x * L.R0 / panR0, s.pan.y * L.R0 / panR0);
        L = makeLayout(mn, plotMax, s.showCoverage);
    }
    panR0 = L.R0;
    lastLayout = L;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    dl->PushClipRect(mn, mx, true);
    s.drawnVariants = s.hiddenVariants = 0;
    if (!L.valid) {
        const char* msg = s.chroms.empty() ? "No chromosomes" : "No chromosomes chosen";
        const ImVec2 ts = ImGui::CalcTextSize(msg);
        dl->AddText(ImVec2((mn.x + mx.x - ts.x) * 0.5f, (mn.y + mx.y - ts.y) * 0.5f), Themes::UI::u32(pal.textMuted), msg);
        dl->PopClipRect();
        return;
    }
    const VisibleArc vis = visibleArc(L, mn, mx);
    const int vtxLimit = vertexLimit(dl);
    const int reserve = 12000;  // labels and ticks drawn after the variants

    // Ideogram: cytobands when loaded, else a plain segment; faint rings behind the tracks
    const ImDrawListFlags savedFlags = dl->Flags;
    for (const Layout::Seg& g : L.segs) {
        const Chrom& ch = s.chroms[g.chrom];
        const double a0 = g.a0, a1 = segEnd(L, g);
        forVisible(vis, a0, a1, [&](double lo, double hi) {
            for (int l = 0; l < LaneCount; ++l)
                if (L.lane[l]) ringSector(dl, L.c, L.laneIn[l], L.laneOut[l], lo, hi, inkColor(pal.hover, 0.45f, 0.09f), arcSegments(lo, hi, L.laneOut[l]));
            if (s.showCoverage)
                ringSector(dl, L.c, L.covIn, L.covOut, lo, hi, inkColor(pal.hover, 0.3f, 0.06f), arcSegments(lo, hi, L.covOut));
        });
        auto bands = plot->ideogram.find(ch.name);
        if (bands == plot->ideogram.end()) {
            const std::string alt = ch.name.size() > 3 && ch.name.compare(0, 3, "chr") == 0 ? ch.name.substr(3) : "chr" + ch.name;
            bands = plot->ideogram.find(alt);
        }
        forVisible(vis, a0, a1, [&](double lo, double hi) {
            ringSector(dl, L.c, L.ideoIn, L.ideoOut, lo, hi, inkColor(pal.card, 1.0f, 0.13f), arcSegments(lo, hi, L.R));
        });
        if (bands != plot->ideogram.end()) {
            for (const auto& b : bands->second) {
                if (b.end <= g.start || b.start >= g.end) continue;
                const double b0 = a0 + (double)(std::max<int64_t>(g.start, b.start) - g.start) * L.radPerBp;
                const double b1 = a0 + (double)(std::min<int64_t>(g.end, b.end) - g.start) * L.radPerBp;
                if (b1 <= b0) continue;
                const SkColor c = b.paint.getColor();
                if (SkColorGetA(c) == 0) continue;
                forVisible(vis, b0, b1, [&](double lo, double hi) {
                    ringSector(dl, L.c, L.ideoIn, L.ideoOut, lo, hi, bandColor(b.paint, 0.85f), arcSegments(lo, hi, L.R));
                });
            }
        }
        // Thin outline of the segment
        forVisible(vis, a0, a1, [&](double lo, double hi) {
            const ImU32 edge = inkColor(pal.border, 1.0f, 0.6f);
            dl->PathArcTo(L.c, L.ideoOut, (float)lo, (float)hi, arcSegments(lo, hi, L.R));
            dl->PathStroke(edge, 0, 1.0f);
            dl->PathArcTo(L.c, L.ideoIn, (float)lo, (float)hi, arcSegments(lo, hi, L.ideoIn));
            dl->PathStroke(edge, 0, 1.0f);
        });
    }

    // Where a chromosome is cut (clusters): a broken axis, a pair of slanted strokes across the
    // ideogram in the middle of the gap, with dashes from the cut ends to the strokes
    {
        const ImU32 breakCol = Themes::UI::u32(pal.text, 0.7f);
        const float rMid = (L.ideoIn + L.ideoOut) * 0.5f;
        const double px = 1.0 / std::max(1.0f, rMid);
        dl->Flags |= ImDrawListFlags_AntiAliasedLines;
        for (size_t k = 1; k < L.segs.size(); ++k) {
            const Layout::Seg& before = L.segs[k - 1];
            const Layout::Seg& after = L.segs[k];
            if (before.chrom != after.chrom) continue;
            const double e = segEnd(L, before), b = after.a0, mid = (e + b) * 0.5;
            const double gapPx = (b - e) / px;
            const double off = std::min(2.0, gapPx * 0.2) * px, slant = std::min(3.0, gapPx * 0.25) * px;
            for (double a : {mid - off, mid + off}) {
                if (!angleVisible(vis, a)) continue;
                dl->AddLine(polar(L, a - slant, L.ideoIn - 3.0f), polar(L, a + slant, L.ideoOut + 3.0f), breakCol, 1.4f);
            }
            auto dashes = [&](double from, double to) {
                if (to - from < 3.0 * px) return;
                forVisible(vis, from, to, [&](double lo, double hi) {
                    const double dash = 2.0 * px, step = 4.0 * px;
                    int n = 0;
                    for (double a = from + step * std::ceil((lo - from) / step); a + dash <= hi + 1e-12 && n < 400; a += step, ++n)
                        dl->AddLine(polar(L, a, rMid), polar(L, a + dash, rMid), breakCol, 1.4f);
                });
            };
            dashes(e + 2.0 * px, mid - off - slant - 3.0 * px);
            dashes(mid + off + slant + 3.0 * px, b - 2.0 * px);
        }
        dl->Flags = savedFlags;
    }

    // Coverage bars, outward from the inner edge of their ring
    if (s.showCoverage) {
        // The height scale eases to the one the bins sampled so far give, so the ring does not
        // change height in steps while the coarse bins are read
        const float target = coverageScale();
        if (coverage.scaleShown <= 0) coverage.scaleShown = target;
        else if (coverage.scaleShown != target) {
            coverage.scaleShown += (target - coverage.scaleShown) * (1.0f - std::exp(-io.DeltaTime / 0.15f));
            if (std::fabs(target - coverage.scaleShown) < target * 0.002f) coverage.scaleShown = target;
            else plot->requestUiWake(ImGui::GetTime() + 0.016);
        }
        const float scale = coverage.scaleShown;
        const ImU32 col = bandColor(theme.fcCoverage, 0.7f);
        const int64_t bs = std::max<int64_t>(1, coverage.binSize);
        // Zoomed in far enough that the coarse bins are wider than a few pixels: finer bins, about
        // 2 px wide, read in the background once the view has settled. Until a layer of them is
        // read the last one is drawn (the coarse bins where it has none), so zooming stays smooth
        int64_t fine = 16;
        const double bpPerPx = 1.0 / std::max(1e-12, L.radPerBp * (double)std::max(1.0f, L.covOut));
        while ((double)fine < 2.0 * bpPerPx) fine *= 2;
        std::vector<FineLayer::Range> onScreen;
        double onScreenBp = 0;
        for (const Layout::Seg& g : L.segs) {
            forVisible(vis, g.a0, segEnd(L, g), [&](double lo, double hi) {
                const int64_t from = std::max(g.start, g.start + (int64_t)std::floor((lo - g.a0) / L.radPerBp));
                const int64_t to = std::min(g.end, g.start + (int64_t)std::ceil((hi - g.a0) / L.radPerBp));
                if (to > from) { onScreen.push_back({g.chrom, from, to}); onScreenBp += (double)(to - from); }
            });
        }
        while (fine < bs && onScreenBp / (double)fine > 8000) fine *= 2;  // at most about 8,000 bins
        const bool wantFine = fine < bs && !coverage.files.empty();
        if (wantFine && coverage.done) {
            std::vector<FineLayer::Range> want;
            for (const auto& o : onScreen) want.push_back({o.chrom, o.first / fine, (o.last - 1) / fine});
            std::string spec = std::to_string(fine);
            for (const auto& w : want) spec += "," + std::to_string(w.chrom) + ":" + std::to_string(w.first) + "-" + std::to_string(w.last);
            const double now = ImGui::GetTime();
            if (spec != coverage.viewSpec) { coverage.viewSpec = spec; coverage.viewChangedAt = now; }
            const bool have = (coverage.shown && coverage.shown->covers(fine, want)) ||
                              (coverage.job && coverage.job->covers(fine, want));
            if (!have) {
                if (now - coverage.viewChangedAt >= 0.15) {
                    // Half as much again each side, so small pans need nothing new
                    auto layer = std::make_shared<FineLayer>();
                    layer->binSize = fine;
                    for (const auto& w : want) {
                        const int64_t pad = (w.last - w.first + 1) / 2;
                        const int64_t lastBin = (s.chroms[w.chrom].length - 1) / fine;
                        layer->ranges.push_back({w.chrom, std::max<int64_t>(0, w.first - pad), std::min(lastBin, w.last + pad)});
                    }
                    for (const auto& c : s.chroms) { layer->names.push_back(c.name); layer->lengths.push_back(c.length); }
                    layer->paths = plot->bam_paths;
                    layer->reference = plot->reference;
                    startFineLayer(layer);
                } else {
                    plot->requestUiWake(coverage.viewChangedAt + 0.16);
                }
            }
        }
        // The layer drawn, unless it would be far more bins than the screen has room for
        std::shared_ptr<FineLayer> layer = coverage.shown;
        if (layer && (layer->binSize >= bs || onScreenBp / (double)layer->binSize > 20000)) layer.reset();
        const double now = ImGui::GetTime();
        if (coverage.drawnSet && layer != coverage.drawn) {
            coverage.fadeFrom = coverage.drawn;
            coverage.fadeStart = now;
        }
        coverage.drawn = layer;
        coverage.drawnSet = true;
        float fadeT = 1.0f;
        if (coverage.fadeStart >= 0) {
            const double t = (now - coverage.fadeStart) / kCoverageFade;
            if (t >= 1.0) {
                coverage.fadeStart = -1;
                coverage.fadeFrom.reset();
            } else {
                fadeT = (float)(t * t * (3.0 - 2.0 * t));
                plot->requestUiWake(now + 0.016);
            }
        }
        const FineLayer* fadeLayer = coverage.fadeStart >= 0 ? coverage.fadeFrom.get() : nullptr;
        const bool fading = coverage.fadeStart >= 0;
        // Depth at a position: from a layer's bin there, else the coarse bin there
        auto depthAt = [&](const FineLayer* ly, int chrom, int64_t pos) -> float {
            if (ly) {
                auto it = ly->depth.find(FineLayer::binKey(chrom, pos / ly->binSize));
                if (it != ly->depth.end()) return it->second;
            }
            const auto& bins = coverage.depth[chrom];
            const int64_t cb = pos / bs;
            return cb < (int64_t)bins.size() ? bins[cb] : NAN;
        };
        // A bar from binStart; its depth looked up there in each source, as it was drawn before
        auto bar = [&](int chrom, int64_t binStart, float d, double b0, double b1) {
            if (fading) {
                const float d0 = depthAt(fadeLayer, chrom, binStart);
                d = (std::isnan(d0) ? 0.0f : d0) + ((std::isnan(d) ? 0.0f : d) - (std::isnan(d0) ? 0.0f : d0)) * fadeT;
            }
            if (std::isnan(d) || d <= 0) return;
            const float h = (L.covOut - L.covIn) * std::min(1.0f, d / scale);
            ringSector(dl, L.c, L.covIn, L.covIn + h, b0, b1, col, arcSegments(b0, b1, L.covOut));
        };
        // Bins of the layer drawn, or of the one faded from when that is finer, so the fade starts
        // from the picture last drawn; the coarse bins when neither is a layer
        int64_t grid = layer ? layer->binSize : bs;
        if (fadeLayer && fadeLayer->binSize < grid && onScreenBp / (double)fadeLayer->binSize <= 30000)
            grid = fadeLayer->binSize;
        if (grid < bs) {
            for (const Layout::Seg& g : L.segs) {
                if (g.chrom >= (int)coverage.depth.size()) continue;
                forVisible(vis, g.a0, segEnd(L, g), [&](double lo, double hi) {
                    const int64_t from = std::max(g.start, g.start + (int64_t)std::floor((lo - g.a0) / L.radPerBp));
                    const int64_t to = std::min(g.end, g.start + (int64_t)std::ceil((hi - g.a0) / L.radPerBp));
                    // Each bin is split where a coarse bin ends, so the coarse depths drawn where
                    // a layer has none end where the coarse bins do, whatever the grid
                    for (int64_t k = from / grid; k * grid < to; ++k) {
                        for (int64_t p0 = k * grid, p1; p0 < (k + 1) * grid; p0 = p1) {
                            p1 = std::min((k + 1) * grid, (p0 / bs + 1) * bs);
                            const double b0 = std::max(lo, g.a0 + (double)(std::max(g.start, p0) - g.start) * L.radPerBp);
                            const double b1 = std::min(hi, g.a0 + (double)(std::min(g.end, p1) - g.start) * L.radPerBp);
                            if (b1 > b0) bar(g.chrom, p0, depthAt(layer.get(), g.chrom, p0), b0, b1);
                        }
                    }
                });
            }
        } else {
            for (const Layout::Seg& g : L.segs) {
                if (g.chrom >= (int)coverage.depth.size()) continue;
                const auto& bins = coverage.depth[g.chrom];
                for (int64_t k = g.start / bs; k < (int64_t)bins.size() && k * bs < g.end; ++k) {
                    const double b0 = g.a0 + (double)(std::max(g.start, k * bs) - g.start) * L.radPerBp;
                    const double b1 = g.a0 + (double)(std::min(g.end, (k + 1) * bs) - g.start) * L.radPerBp;
                    forVisible(vis, b0, b1, [&](double lo, double hi) {
                        bar(g.chrom, k * bs, bins[k], lo, hi);
                    });
                }
            }
        }
    }

    // Variants, while the guard is not waiting: blocks binned to the pixel so a dense file draws
    // one block per pixel and kind, chords binned by their two ends. Blocks are drawn widest first,
    // so a small variant inside a large one stays in sight
    struct Block { double a0, a1; int kind; };
    static std::vector<Block> blocks;
    blocks.clear();
    const int tableVariant = currentTableVariant(plot);
    if (tableVariant >= 0) s.selected = tableVariant;
    static std::vector<uint8_t> occupied;
    const double occA0 = vis.all ? -kPi : vis.lo;
    const double occSpan = vis.all ? kTau : std::max(1e-9, vis.hi - vis.lo);
    // Bins of 1.5 px on the outer ring, coarser when the ring is far bigger than the canvas
    const double occScale = std::min((double)L.R / 1.5, 2.0e5 / occSpan);
    occupied.assign((size_t)(occSpan * occScale + 1) * LaneCount, 0);
    std::unordered_set<uint64_t> chordBins;
    const double chordBin = 2.0 / std::max(1.0f, L.chordR);
    int hoverBest = -1;
    float hoverDist = 6.0f;
    double hoverWidth = 0;
    const ImVec2 mouse = io.MousePos;
    const bool probe = hoveredCanvas && !dragged;
    const double mouseA = std::atan2(mouse.y - L.c.y, mouse.x - L.c.x);
    const float mouseR = std::sqrt(ImLengthSqr(ImVec2(mouse.x - L.c.x, mouse.y - L.c.y)));
    if (!s.guardPending) {
        dl->Flags &= ~ImDrawListFlags_AntiAliasedFill;
        for (int vi = 0; vi < (int)s.variants.size(); ++vi) {
            if (!passes(vi)) continue;
            const Variant& v = s.variants[vi];
            if (!drawable(L, v)) { ++s.hiddenVariants; continue; }
            if (drawnAsChord(v)) {
                const Chord c = chordOf(L, v);
                if (!chordInView(c, mn, mx)) continue;
                if (probe && mouseR <= L.chordR + 4.0f) {
                    const float d = distToChord(c, mouse);
                    if (d < hoverDist) { hoverDist = d; hoverBest = vi; hoverWidth = 0; }
                }
                const double a1 = angleOf(L, v.chrom, v.pos), a2 = angleOf(L, v.chrom2, v.end);
                const uint64_t key = ((uint64_t)(int64_t)std::floor(a1 / chordBin + 1e6) << 34) ^
                                     ((uint64_t)(int64_t)std::floor(a2 / chordBin + 1e6) << 4) ^ v.kind;
                if (!chordBins.insert(key).second) { ++s.drawnVariants; continue; }
                if (dl->VtxBuffer.Size > vtxLimit - reserve) { ++s.hiddenVariants; continue; }
                dl->Flags = savedFlags;
                drawChord(dl, c, kindColor(theme, v.kind, 0.85f), 1.7f);
                dl->Flags &= ~ImDrawListFlags_AntiAliasedFill;
                ++s.drawnVariants;
            } else {
                double a0, a1;
                markAngles(L, v, a0, a1);
                const double am = (a0 + a1) * 0.5;
                const int l = laneOf(v.kind);
                const double width = (a1 - a0) * L.laneOut[l];
                bool onScreen = false;
                forVisible(vis, a0, a1, [&](double, double) { onScreen = true; });
                if (!onScreen) continue;
                const ImVec2 p = polar(L, am, L.laneOut[l]);
                if (width < 3.0 && (p.x < mn.x - 4 || p.x > mx.x + 4 || p.y < mn.y - 4 || p.y > mx.y + 4)) {
                    const ImVec2 q = polar(L, am, L.laneIn[l]);
                    if (q.x < mn.x - 4 || q.x > mx.x + 4 || q.y < mn.y - 4 || q.y > mx.y + 4) continue;
                }
                if (probe && mouseR >= L.laneIn[l] - 3 && mouseR <= L.laneOut[l] + 3) {
                    double da = mouseA - am;
                    while (da > kPi) da -= kTau;
                    while (da < -kPi) da += kTau;
                    // Anywhere in a wide block counts as 3 pixels away, and the narrower of two wins,
                    // so a small variant inside a large one can be pointed at
                    const float d = std::max(width > 12.0 ? 3.0f : 0.0f, (float)(std::fabs(da) - (a1 - a0) * 0.5) * mouseR);
                    if (d < hoverDist || (d == hoverDist && hoverBest >= 0 && width < hoverWidth)) {
                        hoverDist = d;
                        hoverBest = vi;
                        hoverWidth = width;
                    }
                }
                // One mark per 1.5 px of ring and kind; wide marks always drawn
                if (width < 3.0) {
                    double d = std::fmod(am - occA0, kTau);
                    if (d < 0) d += kTau;
                    const size_t bin = (size_t)(d * occScale) * LaneCount + l;
                    if (bin < occupied.size()) {
                        const uint8_t bit = (uint8_t)(1u << v.kind);
                        if (occupied[bin] & bit) { ++s.drawnVariants; continue; }
                        occupied[bin] |= bit;
                    }
                }
                blocks.push_back({a0, a1, v.kind});
            }
        }
        std::stable_sort(blocks.begin(), blocks.end(), [](const Block& a, const Block& b) { return a.a1 - a.a0 > b.a1 - b.a0; });
        for (const Block& b : blocks) {
            if (dl->VtxBuffer.Size > vtxLimit - reserve) { ++s.hiddenVariants; continue; }
            const int l = laneOf(b.kind);
            forVisible(vis, b.a0, b.a1, [&](double lo, double hi) {
                markSector(dl, L.c, L.laneIn[l], L.laneOut[l], lo, hi, kindColor(theme, b.kind, 0.9f), arcSegments(lo, hi, L.laneOut[l]));
            });
            // A hairline at each end, so that blocks of one kind that meet or overlap are told apart
            if ((b.a1 - b.a0) * L.laneOut[l] >= 8.0) {
                dl->Flags |= ImDrawListFlags_AntiAliasedLines;
                for (double a : {b.a0, b.a1})
                    if (angleVisible(vis, a)) dl->AddLine(polar(L, a, L.laneIn[l]), polar(L, a, L.laneOut[l]), pal.light ? IM_COL32_WHITE : IM_COL32_BLACK, 1.0f);
            }
            ++s.drawnVariants;
        }
        dl->Flags = savedFlags;
    }
    s.hovered = hoverBest;

    // Ticks and names outside the ring
    {
        const double bpPerPx = 1.0 / (L.radPerBp * L.R);
        const double major = niceStep(bpPerPx * 110.0);
        const double minor = major / 5.0;
        const bool minorTicks = minor / bpPerPx >= 7.0;
        const bool tickLabels = L.R >= 150.0f;
        const float fsSmall = ImGui::GetFontSize() * 0.72f;
        ImFont* font = ImGui::GetFont();
        const ImU32 tickCol = inkColor(pal.textMuted, 0.8f, 0.8f);
        const ImU32 nameCol = Themes::UI::u32(pal.text);
        int shownCount = 0;
        for (size_t i = 0; i < s.chroms.size(); ++i) shownCount += !std::isnan(L.a0[i]);
        const bool shortNames = L.R * kTau / std::max(1, shownCount) < ImGui::CalcTextSize("chr22").x * 1.3f;
        struct Name { std::string text; ImVec2 pos, size; double weight; };
        std::vector<Name> names;
        // Tick labels, placed after so that they do not overlap: a cut segment's start first, so
        // each segment shows where it is on the chromosome
        struct TickLabel { std::string text; ImVec2 pos, size; bool first; };
        std::vector<TickLabel> tickLabelList;
        int ticks = 0;
        for (const Layout::Seg& g : L.segs) {
            const double a0 = g.a0, a1 = segEnd(L, g);
            const bool cut = L.segCount[g.chrom] > 1 || g.start > 0 || g.end < s.chroms[g.chrom].length;
            forVisible(vis, a0, a1, [&](double lo, double hi) {
                const double step = minorTicks ? minor : major;
                const int64_t from = (int64_t)std::ceil((g.start + (lo - a0) / L.radPerBp) / step);
                const int64_t to = (int64_t)std::floor((g.start + (hi - a0) / L.radPerBp) / step);
                for (int64_t k = std::max<int64_t>(0, from); k <= to && ticks < 600; ++k, ++ticks) {
                    const int64_t bp = (int64_t)(k * step);
                    const bool isMajor = std::fmod((double)bp, major) == 0;
                    const double a = a0 + (double)(bp - g.start) * L.radPerBp;
                    const float len = isMajor ? 6.0f : 3.0f;
                    dl->AddLine(polar(L, a, L.R + 1.0f), polar(L, a, L.R + 1.0f + len), tickCol, 1.0f);
                    if (isMajor && tickLabels && bp > 0) {
                        std::string t = formatBp(bp, major);
                        const ImVec2 ts = font->CalcTextSizeA(fsSmall, FLT_MAX, 0, t.c_str());
                        if (major / bpPerPx < ts.x + 10) continue;
                        tickLabelList.push_back({std::move(t), outsideText(L, a, L.R + 8.0f, ts), ts, false});
                    }
                }
            });
            if (cut && tickLabels && angleVisible(vis, a0)) {
                dl->AddLine(polar(L, a0, L.R + 1.0f), polar(L, a0, L.R + 7.0f), tickCol, 1.0f);
                std::string t = formatStart(g.start, (int64_t)s.clusterKb * 1000);
                const ImVec2 ts = font->CalcTextSizeA(fsSmall, FLT_MAX, 0, t.c_str());
                // Small segments get theirs when zoomed in enough to have room
                if ((a1 - a0) * L.R >= ts.x * 0.6)
                    tickLabelList.push_back({std::move(t), outsideText(L, a0, L.R + 8.0f, ts), ts, true});
            }
        }
        std::stable_sort(tickLabelList.begin(), tickLabelList.end(), [](const TickLabel& a, const TickLabel& b) { return a.first > b.first; });
        std::vector<ImRect> placedTicks;
        for (const auto& t : tickLabelList) {
            const ImRect r(ImVec2(t.pos.x - 3, t.pos.y), ImVec2(t.pos.x + t.size.x + 3, t.pos.y + t.size.y));
            if (placedTicks.size() > 400 || std::any_of(placedTicks.begin(), placedTicks.end(), [&](const ImRect& p) { return p.Overlaps(r); }))
                continue;
            placedTicks.push_back(r);
            dl->AddText(font, fsSmall, t.pos, tickCol, t.text.c_str());
        }
        for (size_t i = 0; i < s.chroms.size(); ++i) {
            if (L.segCount[i] <= 0) continue;
            const Chrom& ch = s.chroms[i];
            const double a0 = L.a0[i], a1 = segEnd(L, L.segs[L.firstSeg[i] + L.segCount[i] - 1]);
            forVisible(vis, a0, a1, [&](double lo, double hi) {
                // Name at the middle of the part on screen
                const double mid = (lo + hi) * 0.5;
                const float arcPx = (float)((hi - lo) * L.R);
                std::string name = ch.name;
                ImVec2 ts = ImGui::CalcTextSize(name.c_str());
                if ((shortNames || ts.x > arcPx * 1.6f) && name.size() > 3 && name.compare(0, 3, "chr") == 0) {
                    name = name.substr(3);
                    ts = ImGui::CalcTextSize(name.c_str());
                }
                if (ts.x > arcPx * 3.0f && ts.x > 14.0f && !s.clusters) return;
                const float rName = L.R + 9.0f + (tickLabels ? fsSmall + 2.0f : 0.0f);
                names.push_back({name, outsideText(L, mid, rName, ts), ts, a1 - a0});
            });
        }
        // Chromosomes drawn larger keep their names when names would overlap
        std::stable_sort(names.begin(), names.end(), [](const Name& a, const Name& b) { return a.weight > b.weight; });
        std::vector<ImRect> placed;
        for (const auto& n : names) {
            const ImRect r(ImVec2(n.pos.x - 2, n.pos.y - 1), ImVec2(n.pos.x + n.size.x + 2, n.pos.y + n.size.y + 1));
            if (placed.size() > 300 || std::any_of(placed.begin(), placed.end(), [&](const ImRect& p) { return p.Overlaps(r); }))
                continue;
            placed.push_back(r);
            dl->AddText(n.pos, nameCol, n.text.c_str());
        }
    }

    // Selected (the variant shown in the table) and hovered, drawn on top
    auto emphasise = [&](int vi, bool hover) {
        if (vi < 0 || vi >= (int)s.variants.size() || !passes(vi)) return;
        const Variant& v = s.variants[vi];
        if (!drawable(L, v)) return;
        const ImU32 accent = Themes::UI::u32(pal.accent);
        if (drawnAsChord(v)) {
            const Chord c = chordOf(L, v);
            drawChord(dl, c, kindColor(theme, v.kind), hover ? 3.0f : 2.4f);
            if (!hover) {
                dl->AddCircle(c.p1, 4.0f, accent, 0, 1.6f);
                dl->AddCircle(c.p2, 4.0f, accent, 0, 1.6f);
            }
        } else {
            double a0, a1;
            markAngles(L, v, a0, a1);
            const int l = laneOf(v.kind);
            const double pad = 2.0 / std::max(1.0f, L.laneOut[l]);
            const bool wide = (a1 - a0) * L.laneOut[l] > 12.0;
            forVisible(vis, a0 - pad, a1 + pad, [&](double lo, double hi) {
                const int n = arcSegments(lo, hi, L.laneOut[l]);
                if (wide) {  // outlined, to leave the variants inside it in sight
                    dl->PathArcTo(L.c, L.laneOut[l] + 1, (float)lo, (float)hi, n);
                    dl->PathArcTo(L.c, L.laneIn[l] - 1, (float)hi, (float)lo, n);
                    dl->PathStroke(hover ? Themes::UI::u32(pal.text) : accent, ImDrawFlags_Closed, 1.8f);
                } else {
                    markSector(dl, L.c, L.laneIn[l] - 1, L.laneOut[l] + 1, lo, hi, kindColor(theme, v.kind), n);
                }
                // The dot goes in the middle of the part on screen
                if (!hover) dl->AddCircleFilled(polar(L, (lo + hi) * 0.5, L.laneOut[l] + 6.0f), 3.0f, accent);
            });
        }
    };
    if (!s.guardPending) {
        emphasise(s.selected, false);
        if (s.hovered != s.selected) emphasise(s.hovered, true);
    }

    drawLegend(dl, theme, mn, mx, legend);
    dl->PopClipRect();

    if (s.hovered >= 0) {
        ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
        ImGui::SetTooltip("%s", variantTooltip(s.variants[s.hovered]).c_str());
    }
    // A click (not a drag) visits the variant under the pointer
    if (released && !dragged && s.hovered >= 0) visit(plot, s.hovered);
}

// Chromosome chooser: presets and a checkbox per chromosome
static void drawChromosomePopup() {
    State& s = state();
    static char filter[64] = {};
    auto setAll = [&](auto pred) { s.chromChoice.clear(); for (auto& c : s.chroms) c.shown = pred(c); };
    if (ImGui::Button("All")) setAll([](const Chrom&) { return true; });
    ImGui::SameLine();
    if (ImGui::Button("Main")) setAll([](const Chrom& c) { return isMainChrom(c.name); });
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("1-22, X and Y");
    ImGui::SameLine();
    if (ImGui::Button("Autosomes")) setAll([](const Chrom& c) { return isMainChrom(c.name, true); });
    ImGui::SameLine();
    if (ImGui::Button("With variants")) setAll([](const Chrom& c) { return c.variants > 0; });
    ImGui::SameLine();
    if (ImGui::Button("None")) setAll([](const Chrom&) { return false; });
    ImGui::SetNextItemWidth(-FLT_MIN);
    ImGui::InputTextWithHint("##circos_chrom_filter", "Filter", filter, sizeof(filter));
    std::string f = filter;
    for (auto& c : f) c = (char)std::tolower((unsigned char)c);
    const float rowH = ImGui::GetFrameHeightWithSpacing();
    const float h = std::min(rowH * 14.0f, rowH * (float)std::max<size_t>(1, s.chroms.size()) + 4.0f);
    if (ImGui::BeginChild("##circos_chrom_list", ImVec2(std::max(260.0f, ImGui::GetContentRegionAvail().x), h))) {
        for (size_t i = 0; i < s.chroms.size(); ++i) {
            Chrom& c = s.chroms[i];
            if (!f.empty()) {
                std::string n = c.name;
                for (auto& ch : n) ch = (char)std::tolower((unsigned char)ch);
                if (n.find(f) == std::string::npos) continue;
            }
            ImGui::PushID((int)i);
            if (ImGui::Checkbox(c.name.c_str(), &c.shown)) s.chromChoice.clear();
            if (c.variants > 0) {
                ImGui::SameLine();
                ImGui::TextDisabled("%s", Utils::formatNum(c.variants).c_str());
            }
            ImGui::PopID();
        }
    }
    ImGui::EndChild();
}

}  // namespace Circos

void drawImGuiCircos(Manager::GwPlot* plot, bool& redraw) {
    using namespace Circos;
    State& s = state();
    if (!plot->circosOpen) return;
    if (plot->variantTracks.empty()) {
        plot->circosOpen = false;
        reset();
        return;
    }
    if (plot->variantFileSelection < 0 || plot->variantFileSelection >= (int)plot->variantTracks.size())
        plot->variantFileSelection = 0;
    auto& vt = plot->variantTracks[plot->variantFileSelection];
    if (s.source != sourceKey(plot, vt) || (s.chroms.empty() && !s.scanning && !s.scanDone)) startScan(plot, vt);

    // Read on a slice per frame, and keep frames coming while there is more to read
    scanSlice(8.0);
    if (s.scanDone && !autoSelectChecked) {
        autoSelectChecked = true;
        // None of the variants is on a chromosome shown: show the ones that have them. Not when
        // the 'circos' command chose the chromosomes
        bool any = false;
        for (const auto& c : s.chroms) any |= c.shown && c.variants > 0;
        if (!any && !s.variants.empty() && s.chromChoice.empty())
            for (auto& c : s.chroms) c.shown = c.variants > 0;
    }
    updateFilter(vt);
    if (s.showCoverage) {
        prepareCoverage(plot);
        coverageSlice(6.0);
        if (updateFineLayer()) plot->requestUiWake(ImGui::GetTime() + 0.05);  // to swap it in when read
        s.coverageSampled = coverage.sampled;
        s.coverageDone = coverage.done;
        s.coverageMax = 0;
        for (const auto& bins : coverage.depth)
            for (float d : bins) if (!std::isnan(d)) s.coverageMax = std::max(s.coverageMax, d);
    }
    if (!s.showCoverage && coverage.job) {  // coverage switched off: stop reading for it
        coverage.job->cancel = true;
        coverage.job.reset();
    }
    if ((s.scanning && !s.guardPending) || (s.showCoverage && !coverage.done))
        plot->requestUiWake(ImGui::GetTime() + 0.01);

    ImGuiIO& io = ImGui::GetIO();
    static bool wasDocked = false;
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse;
    const float dockW = (float)plot->dockWidth() / plot->monitorScale;
    const bool docked = plot->circosDocked && dockW > 0;
    if (docked) {
        const DockSlotRect slot = dockSlot(plot, DockCircos);
        ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x - dockW, slot.y), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(dockW, slot.h), ImGuiCond_Always);
        flags |= ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize;
    } else {
        // Undocked it opens large, in the middle of the window
        const float side = std::max(240.0f, std::min(io.DisplaySize.x, io.DisplaySize.y) * 0.75f);
        const ImGuiCond cond = wasDocked ? ImGuiCond_Always : ImGuiCond_Appearing;
        ImGui::SetNextWindowPos(ImVec2((io.DisplaySize.x - side) * 0.5f, (io.DisplaySize.y - side) * 0.5f), cond);
        ImGui::SetNextWindowSize(ImVec2(side, side), cond);
        ImGui::SetNextWindowSizeConstraints(ImVec2(200, 200), ImVec2(io.DisplaySize.x, io.DisplaySize.y));
    }
    wasDocked = docked;
    if (docked) {
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
    }
    pushDockTitleColors();
    const bool visible = Themes::UI::begin("Circos", &plot->circosOpen, flags);
    ImGui::PopStyleColor(3);
    if (docked) ImGui::PopStyleVar(2);
    plot->circosCollapsed = ImGui::IsWindowCollapsed();
    if (closeOnEscape(&plot->circosOpen)) redraw = true;
    drawDockTitleButton(plot->circosDocked, 0);
    if (visible) {
        if (docked) drawDockResizeHandle(plot, dockW);
        // Toolbar: chromosomes, coverage, reset, status; wraps onto a new line in a narrow dock
        const ImGuiStyle& style = ImGui::GetStyle();
        auto nextFits = [&](float w) {
            ImGui::SameLine();
            if (ImGui::GetContentRegionAvail().x < w) ImGui::NewLine();
        };
        auto buttonW = [&](const char* t) { return ImGui::CalcTextSize(t).x + style.FramePadding.x * 2; };
        if (ImGui::Button("Chromosomes")) ImGui::OpenPopup("##circos_chroms");
        if (ImGui::BeginPopup("##circos_chroms")) {
            drawChromosomePopup();
            ImGui::EndPopup();
        }
        nextFits(ImGui::GetFrameHeight() + style.ItemInnerSpacing.x + ImGui::CalcTextSize("Coverage").x);
        ImGui::BeginDisabled(plot->bam_paths.empty());
        ImGui::Checkbox("Coverage", &s.showCoverage);
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip(plot->bam_paths.empty() ? "Open an alignment file to show coverage"
                                                      : "Read depth sampled from the alignment files");
        // Clusters, with their size: variants closer than it are one cluster
        const float kbW = ImGui::CalcTextSize("100000 kb").x + style.FramePadding.x * 2;
        nextFits(ImGui::GetFrameHeight() + style.ItemInnerSpacing.x * 2 + ImGui::CalcTextSize("Clusters").x + kbW);
        ImGui::Checkbox("Clusters", &s.clusters);
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("Draw only the parts of chromosomes with variants: variants closer\n"
                              "than the cluster size are one cluster, and the rest is left out");
        ImGui::SameLine(0, style.ItemInnerSpacing.x);
        ImGui::BeginDisabled(!s.clusters);
        ImGui::SetNextItemWidth(kbW);
        int kb = s.clusterKb;
        if (ImGui::InputScalar("##circos_cluster_kb", ImGuiDataType_S32, &kb, nullptr, nullptr, "%d kb"))
            s.clusterKb = std::clamp(kb, 1, 1000000);
        s.clusterFieldMin = ImGui::GetItemRectMin();
        s.clusterFieldMax = ImGui::GetItemRectMax();
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("Cluster size in kb");
        nextFits(ImGui::GetFrameHeight() * 3 + style.ItemSpacing.x + buttonW("Reset view"));
        drawZoomButtons(plot);
        ImGui::SameLine();
        if (ImGui::Button("Reset view")) {
            s.zoom = 1;
            s.pan = ImVec2(0, 0);
        }
        std::string status;
        if (s.scanning) status = "Reading " + Utils::formatNum((int)s.variants.size());
        else if (s.filtered)
            status = Utils::formatNum(s.passCount) + " of " + Utils::formatNum((int)s.variants.size()) + " variants" +
                     (s.filterComplete ? ", filtered" : ", filtering");
        else status = Utils::formatNum((int)s.variants.size()) + (s.truncated ? " (first)" : "") + " variants";
        // Room for ", sampling coverage" is kept whenever coverage is on, so the toolbar wraps the
        // same whether or not it is sampling: a wrap that came and went with each layer read
        // changed the plot's height, and with it the ring's radius, so a zoomed view jumped
        const char* sampling = ", sampling coverage";
        const bool maySample = s.showCoverage && !coverage.files.empty();
        const bool suffixShown = maySample && (!coverage.done || coverage.job);
        if (suffixShown) status += sampling;
        const float tw = ImGui::CalcTextSize(status.c_str()).x;
        nextFits(tw + (maySample && !suffixShown ? ImGui::CalcTextSize(sampling).x : 0.0f));
        const float x = ImGui::GetWindowContentRegionMax().x - tw;
        if (x > ImGui::GetCursorPosX()) ImGui::SetCursorPosX(x);
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("%s", status.c_str());
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("%s\nWheel or the magnifiers to zoom, drag to pan, click a variant to visit it", vt.path.c_str());

        // Docked, ask for a square plot below the toolbar (see dockSlot)
        s.dockWant = ImGui::GetCursorPosY() + ImGui::GetContentRegionAvail().x + style.WindowPadding.y;
        if (vt.type == HGW::TrackType::IMAGES) {
            ImGui::TextDisabled("Circos needs a VCF or BED variant file");
        } else {
            // The plot on white for light themes and on black for dark ones
            ImGui::PushStyleColor(ImGuiCol_ChildBg, Themes::UI::palette().light ? ImVec4(1, 1, 1, 1) : ImVec4(0, 0, 0, 1));
            const bool open = ImGui::BeginChild("##circos_plot", ImVec2(0, 0), ImGuiChildFlags_None,
                                                ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoMove);
            ImGui::PopStyleColor();
            if (open) drawCanvas(plot);
        }
        if (vt.type != HGW::TrackType::IMAGES) ImGui::EndChild();
    }
    ImGui::End();
    if (!plot->circosOpen) return;

    // Past guardLimit variants: ask before drawing them all
    if (s.guardPending && !ImGui::IsPopupOpen("Draw all variants?##circos_guard"))
        ImGui::OpenPopup("Draw all variants?##circos_guard");
    ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f), ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (Themes::UI::beginPopupModal("Draw all variants?##circos_guard", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::Text("This file has more than %s variants.", Utils::formatNum(guardLimit).c_str());
        ImGui::TextDisabled("Drawing them all can make GW slow. Are you sure?");
        ImGui::Spacing();
        if (ImGui::Button("Draw all")) {
            s.guardPending = false;
            s.guardAccepted = true;
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button(("First " + Utils::formatNum(guardLimit)).c_str())) {
            s.guardPending = false;
            s.scanning = false;
            s.scanDone = true;
            s.truncated = true;
            truncateVariants(guardLimit);
            s.vcf.reset();
            s.track.reset();
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) {
            plot->circosOpen = false;
            reset();
            ImGui::CloseCurrentPopup();
        }
        ImGui::EndPopup();
    }
}

}  // namespace Menu
