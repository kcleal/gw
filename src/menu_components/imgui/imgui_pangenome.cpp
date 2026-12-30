// imgui_pangenome.cpp
// Pangenome window (see imgui_pangenome.h). Included by menu.cpp.
//
// The linear reference is the graph's backbone, drawn as one line across the window over the
// region in view. Each bubble of the graph wide enough to see is drawn off it: its alternative
// alleles are nodes in lanes above the backbone, as long as their sequence, joined to the
// backbone where the bubble starts and ends; an allele with no sequence (a deletion) is an arc.
// Line weight and shade follow the share of haplotypes taking the allele. Bubbles too small to
// see at this zoom are a strip of bars under the backbone, as tall as their non-reference share.
// A bubble that fills much of the window is opened, so the bubbles nested in it are drawn too.
//
// The layout does not depend on the view: x is the reference position, lanes are packed once per
// window read, in base pairs (packLanes), and heights are fixed, so a locus is drawn the same way
// at any zoom and nothing moves but sideways as the view pans. Bubbles are read on a worker thread for the
// region and half as much again each side, and read again once the view leaves that window.

#include <algorithm>
#include <climits>
#include <cmath>
#include <memory>
#include <functional>
#include <mutex>
#include <thread>
#include <tuple>
#include <unordered_set>

#include "imgui_pangenome.h"
#include "menu.h"
#include "plot_manager.h"
#include "ui_style.h"

#include "ankerl_unordered_dense.h"
#include "edlib.h"
#include "htslib/faidx.h"
#include "online/online_files.h"
#include <filesystem>

#include "imgui.h"
#include "imgui_internal.h"

namespace Menu {
namespace PangenomeView {

State& state() {
    static State s;
    return s;
}

void reset() {
    State& s = state();
    if (s.job) s.job->cancel = true;
    s.job.reset();
    s.source.reset();
    s.window.reset();
    s.path.clear();
    s.name.clear();
    s.error.clear();
    s.haplotypes.clear();
    if (s.hap >= 0) s.hap = -1;
    s.items.clear();
    s.support.clear();
    s.supportKey.clear();
    s.supportWindow.reset();
    s.phased = false;
    if (s.rows.job) s.rows.job->cancel = true;
    s.rows.job.reset();
    s.rows.gather.reset();
    s.rows.result.reset();
    for (auto& n : s.rows.nearest) n.of = nullptr;
    s.rows.key.clear();
}

static void startJob(State& s, const std::string& chrom, int start, int end) {
    auto job = std::make_shared<Job>();
    if (!s.source) {
        s.source = std::make_shared<Pangenome::Source>();
        job->open = true;
    }
    job->source = s.source;
    job->chrom = chrom;
    job->start = std::max(0, start);
    job->end = end;
    s.job = job;
    auto run = [job, path = s.path, cacheDir = s.cacheDir]() {
        if (job->open && !job->source->open(path, cacheDir)) {
            auto w = std::make_shared<Pangenome::Window>();
            w->error = job->source->error;
            job->result = w;
        } else {
            job->result = job->source->read(job->chrom, job->start, job->end, &job->cancel);
        }
        job->done = true;
    };
#ifndef __EMSCRIPTEN__
    std::thread(run).detach();
#else
    run();
#endif
}

static std::string bases(int n) {
    if (n >= 10000) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%.1f kb", n / 1000.0);
        return buf;
    }
    return Utils::formatNum(n) + " bp";
}

// What the pointer is on: the allele (or the reference node), where it is, how many haplotypes
// take it and how many of the loaded reads fit it

// What allele a of bubble b is, against the reference
static std::string alleleTitle(const Pangenome::Bubble& b, int a) {
    const Pangenome::Allele& al = b.alleles[a];
    if (a == 0) return b.refLen > 0 ? "Reference, " + bases(b.refLen) : "Reference, nothing inserted";
    if (al.len == 1 && b.refLen == 1 && al.base && b.alleles[0].base) return std::string("SNV ") + b.alleles[0].base + ">" + al.base;
    if (al.len == b.refLen) return "Substitution, " + bases(al.len);
    if (b.refLen == 0) return "Insertion, " + bases(al.len);
    if (al.len == 0) return "Deletion, " + bases(b.refLen);
    return bases(al.len) + " in place of " + bases(b.refLen);
}

// The same for a row of the paths dialog, under the reference's: its length, and how much longer
// or shorter than that it is
static std::string pathTitle(const Pangenome::Bubble& b, int a) {
    const int len = b.alleles[a].len;
    if (a == 0 || b.refLen == 0 || len == 0 || len == b.refLen) return alleleTitle(b, a);
    return bases(len) + (len > b.refLen ? " (+" : " (-") + Utils::formatNum(std::abs(len - b.refLen)) + ")";
}

// What a popup says under its title: a name and a figure to a line, the figures lined up
struct Facts {
    struct Fact { std::string name, value; ImVec4 col; };
    std::vector<Fact> list;
    void add(const char* name, const std::string& value) { add(name, value, ImGui::GetStyleColorVec4(ImGuiCol_Text)); }
    void add(const std::string& name, const std::string& value, const ImVec4& col) { list.push_back({name, value, col}); }
    void draw() const {
        float w = 0;
        for (const Fact& f : list) w = std::max(w, ImGui::CalcTextSize(f.name.c_str()).x);
        const float x = ImGui::GetCursorPosX() + w + 14.0f;
        for (const Fact& f : list) {
            ImGui::TextDisabled("%s", f.name.c_str());
            ImGui::SameLine(x);
            ImGui::TextColored(f.col, "%s", f.value.c_str());
        }
    }
};

static void popupTitle(const std::string& title, const std::string& rest) {
    ImGui::TextUnformatted(title.c_str());
    ImGui::SameLine(0, 12.0f);
    ImGui::TextDisabled("%s", rest.c_str());
}

static std::string outOf(int n, int of) { return Utils::formatNum(n) + " of " + Utils::formatNum(of); }

static std::string shareOf(int n, int of) {  // "22 of 89 (25%)"
    if (n == 0) return "none of " + Utils::formatNum(of);
    const double pc = 100.0 * n / std::max(1, of);
    char buf[24];
    snprintf(buf, sizeof(buf), pc < 10 && pc >= 0.05 ? " (%.1f%%)" : pc < 0.05 ? " (<0.1%%)" : " (%.0f%%)", pc);
    return outOf(n, of) + buf;
}

// The haplotypes for which is(h), where they are few enough to name
template <typename F>
static void namesOf(Facts& f, const State& s, size_t n, F is) {
    std::string names;
    int k = 0;
    if (s.source)
        for (size_t h = 0; h < std::min(n, s.source->haplotypes.size()); ++h)
            if (is(h)) { names += (k ? ", " : "") + s.source->haplotypes[h]; ++k; }
    if (k > 0 && k <= 4) f.add("Found in", names);
}

// Whether assemblies have another base at a site of one, and whether others have more or fewer
// bases there as well
static bool isSnv(const Pangenome::Bubble& b) {
    if (b.refLen != 1) return false;
    for (size_t a = 1; a < b.alleles.size(); ++a)
        if (b.alleles[a].count > 0 && b.alleles[a].base != 0) return true;
    return false;
}
static bool isMixed(const Pangenome::Bubble& b) {
    return isSnv(b) && std::any_of(b.alleles.begin() + 1, b.alleles.end(), [](const Pangenome::Allele& a) { return a.count > 0 && a.len != 1; });
}

// The bases assemblies have there but for the reference's and allele a: "A 5, G 2"
static std::string otherBases(const Pangenome::Bubble& b, int a) {
    std::vector<int> of;
    for (int i = 1; i < (int)b.alleles.size(); ++i) if (i != a && b.alleles[(size_t)i].count > 0 && b.alleles[(size_t)i].base) of.push_back(i);
    std::stable_sort(of.begin(), of.end(), [&](int x, int y) { return b.alleles[(size_t)x].count > b.alleles[(size_t)y].count; });
    int rest = 0;
    for (size_t i = 1; i < b.alleles.size(); ++i) if ((int)i != a && b.alleles[i].base == 0) rest += b.alleles[i].count;
    std::string text;
    for (int i : of) text += (text.empty() ? "" : ", ") + std::string(1, b.alleles[(size_t)i].base) + " in " + Utils::formatNum(b.alleles[(size_t)i].count);
    if (rest > 0) text += (text.empty() ? "" : ", ") + std::string("indel in ") + Utils::formatNum(rest);
    return text;
}

// What is known of allele a of bubble b
static void alleleInfo(const State& s, const std::string& chrom, const Pangenome::Bubble& b, int a, const Support* sp) {
    const Pangenome::Allele& al = b.alleles[a];
    popupTitle(alleleTitle(b, a), chrom + ":" + Utils::formatNum(b.pos + 1));
    Facts f;
    if (sp && sp->counted) {
        const int n = a < (int)sp->raw.size() ? sp->raw[a] : sp->reads[a];
        if (sp->phased) {
            for (int h = 0; h < 2; ++h)
                if (sp->hap[h].of > 0) f.add(h ? "HP 2" : "HP 1", outOf((h == 0 ? sp->hp1 : sp->hp2)[a], sp->hap[h].of) + " reads");
            const int loose = n - sp->hp1[a] - sp->hp2[a];
            if (loose > 0) f.add("Unassigned", outOf(loose, sp->spanning - sp->hap[0].of - sp->hap[1].of) + " reads");
        } else {
            f.add("Reads", outOf(n, sp->spanning));
        }
        if (n > 0 && a < (int)sp->identN.size() && sp->identN[a] > 0) {
            char buf[16];
            snprintf(buf, sizeof(buf), "%.1f%%", 100.0f * sp->identSum[a] / (float)sp->identN[a]);
            f.add("Identity", buf);
        }
        if (sp->unexplained > 0) f.add("Not in pangenome", Utils::formatNum(sp->unexplained) + (sp->unexplained == 1 ? " read" : " reads"));
    }
    f.add("Pangenome", shareOf(al.count, b.called));
    if (isSnv(b)) {
        const std::string more = otherBases(b, a);
        if (!more.empty()) f.add(a > 0 ? "Also here" : "Others", more);
    }
    if (a > 0) namesOf(f, s, b.gt.size(), [&](size_t h) { return b.gt[h] == a; });
    if (!al.reversed.empty()) {
        float r = 0.0f;
        for (const auto& x : al.reversed) r += x.second - x.first;
        f.add("Reversed", std::to_string(std::max(1, (int)std::lround(r * 100.0f))) + "%");
    }
    if (b.nested > 0) f.add("Nested sites", Utils::formatNum(b.nested));
    f.draw();
}

static int shownBubble();

// The haplotype rows (imgui_pangenome_rows.cpp)
static bool rowsShown(const Manager::GwPlot* plot);
struct NearAssembly { int h; std::string text; };
// An assembly that is as a row of the sample is in view, or the nearest to it where none is
struct MatchMark { std::string who; bool whole = false; };
static std::vector<NearAssembly> closestAssemblies(Manager::GwPlot* plot, std::vector<MatchMark>& marks);
static std::vector<std::pair<std::string, ImVec4>> rowColourLabels(const Manager::GwPlot* plot);
static void updateRows(Manager::GwPlot* plot, bool& redraw);
static void drawRows(Manager::GwPlot* plot, float height, bool& redraw);
static void drawVariantWindow(Manager::GwPlot* plot, bool& redraw);
static void remarkVariant(Manager::GwPlot* plot);
static void rowsKey(Manager::GwPlot* plot);
static float rowsHeight(Manager::GwPlot* plot);
constexpr float windowPadY = 4.0f;  // under the title, which has room of its own
constexpr float viewGap = 10.0f;    // above, between and below the rows and the graph; the reads are as far in from the side

static bool graphShown(const Manager::GwPlot* plot) { return state().showGraph || !rowsShown(plot); }

static void tooltip(const State& s, const Pangenome::Window& w, int bi, int ai, const Support* sp) {
    ImGui::BeginTooltip();
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(ImGui::GetStyle().ItemSpacing.x, 0));  // as over the rows
    if (ai < 0) {
        popupTitle("Not in the pangenome", w.chrom + ":" + Utils::formatNum(w.bubbles[bi].pos + 1));
        Facts f;
        if (sp) f.add("Reads", outOf(sp->unexplained, sp->spanning));
        f.draw();
    } else {
        alleleInfo(s, w.chrom, w.bubbles[bi], ai, sp);
    }
    const AlignView& v = s.align;
    ImGui::TextDisabled(bi == shownBubble() && ai == v.allele ? "Click to let go" : "Click for the reads");
    ImGui::PopStyleVar();
    ImGui::EndTooltip();
}

static void centredText(ImDrawList* dl, ImVec2 p0, ImVec2 p1, const std::string& text) {
    const ImVec2 sz = ImGui::CalcTextSize(text.c_str());
    dl->AddText(ImVec2((p0.x + p1.x - sz.x) * 0.5f, (p0.y + p1.y - sz.y) * 0.5f),
                Themes::UI::u32(Themes::UI::palette().textMuted), text.c_str());
}

// The reference span a read is compared with a bubble over: the bubble and a little either side
static void spanOf(const Pangenome::Bubble& b, int& lo, int& hi) {
    const int pad = std::clamp(std::max(b.refLen, b.maxAltLen) / 10, 10, 50);
    lo = std::max(0, b.pos - pad);
    hi = b.end() + pad;
}

// Reads are given to alleles by alignment (edlib). Each allele is put between the reference
// bases either side of its bubble, the read's bases over the same span are aligned to each end
// to end, and the allele with the fewest differences is the read's

// The reference around a bubble: [lo, pos), the bubble's own bases, and [end, hi)
struct Context {
    int lo{0}, hi{0};
    std::string left, ref, right;
};

// What a read says about a bubble. a: the allele closest to it, -1 none, -2 the read does not
// reach across. near: the closest, but not close enough to be on it (closeEnough). clipped: the read stops
// inside the bubble with the rest soft-clipped, and the clipped bases are those of allele a.
// identity: the share of bases that agree, where the read was aligned
// alts: the other alleles that fit about as well, by no more than the read's own errors could make
// up (errorSlack); over: how many more differences each has. settle() chooses among them by where
// the other reads are, and keeps the closest in closest
struct Alt { int a, over; float identity; };
struct Fit {
    int a{-2};
    bool closeBy{false}, clipped{false}, aligned{false};
    float identity{-1.0f};
    int closest{-1}, over{0};
    std::shared_ptr<const std::vector<Alt>> alts;
};

// How many more differences than its best allele's a read may have to another and still have come
// from it: one, and the spread to be expected in the count of those it has
static int errorSlack(int best) { return 1 + (int)std::sqrt((float)best); }

static std::mutex fitMutex;  // reads are sorted by path off the main thread
static std::string contextChrom;
static std::unordered_map<uint64_t, std::shared_ptr<const Context>> contexts;
static ankerl::unordered_dense::map<uint64_t, Fit> fits;

static inline uint64_t mix(uint64_t h, uint64_t v) {
    h ^= v + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
    return h;
}

static uint64_t bubbleKey(const Pangenome::Bubble& b) {
    return mix(mix(mix((uint64_t)b.pos, (uint64_t)b.refLen), (uint64_t)b.maxAltLen), b.alleles.size());
}

// The reference around bubble b. Read from fai the first time; with no fai, only what is kept
// already is given (the reference file is read on the main thread alone)
static std::shared_ptr<const Context> contextOf(const Pangenome::Bubble& b, faidx_t* fai, const std::string& chrom) {
    std::lock_guard<std::mutex> lock(fitMutex);
    if (fai && chrom != contextChrom) {
        contexts.clear();
        fits.clear();
        contextChrom = chrom;
    }
    const uint64_t key = bubbleKey(b);
    auto it = contexts.find(key);
    if (it != contexts.end()) return it->second;
    if (!fai) return nullptr;
    auto c = std::make_shared<Context>();
    spanOf(b, c->lo, c->hi);
    int len = 0;
    char* q = faidx_fetch_seq(fai, chrom.c_str(), c->lo, c->hi - 1, &len);
    if (!q || len != c->hi - c->lo) {
        free(q);
        contexts[key] = nullptr;  // off the end of the contig, or not in the reference file
        return nullptr;
    }
    for (int i = 0; i < len; ++i) q[i] = (char)std::toupper((unsigned char)q[i]);
    c->left.assign(q, (size_t)(b.pos - c->lo));
    c->ref.assign(q + (b.pos - c->lo), (size_t)b.refLen);
    c->right.assign(q + (b.end() - c->lo), (size_t)(c->hi - b.end()));
    free(q);
    if (contexts.size() > 200000) contexts.clear();
    contexts[key] = c;
    return c;
}

// Whether the bases of every allele of b that a haplotype takes were kept
static bool hasBases(const Pangenome::Bubble& b) {
    for (size_t a = 1; a < b.alleles.size(); ++a)
        if (b.alleles[a].count > 0 && b.alleles[a].len > 0 && b.alleles[a].seq.empty()) return false;
    return true;
}

static const std::string& basesOf(const Pangenome::Bubble& b, int a, const Context& c) { return a == 0 ? c.ref : b.alleles[a].seq; }

// Differences between q and t aligned end to end (prefix: t may run on past the end of q),
// -1 when they are more than limit
static int differences(const std::string& q, const std::string& t, int limit, bool prefix = false) {
    if (q.empty() || t.empty()) {
        const int d = prefix ? (int)q.size() : (int)std::max(q.size(), t.size());
        return limit >= 0 && d > limit ? -1 : d;
    }
    EdlibAlignResult res = edlibAlign(q.data(), (int)q.size(), t.data(), (int)t.size(),
                                      edlibNewAlignConfig(limit, prefix ? EDLIB_MODE_SHW : EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0));
    const int d = res.status == EDLIB_STATUS_OK ? res.editDistance : -1;
    edlibFreeAlignResult(res);
    return d;
}

// The bases of read r between reference positions lo and hi, those it inserts there included
static std::string readSegment(const Segs::Align& r, int lo, int hi) {
    const bam1_t* rec = r.delegate;
    if (!rec || rec->core.l_qseq == 0) return {};
    const uint32_t* cigar = bam_get_cigar(rec);
    int rpos = (int)rec->core.pos, qpos = 0, q0 = -1, q1 = -1;
    for (uint32_t k = 0; k < rec->core.n_cigar && rpos <= hi; ++k) {
        const int op = bam_cigar_op(cigar[k]), len = (int)bam_cigar_oplen(cigar[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            const int a = std::max(rpos, lo), e = std::min(rpos + len, hi);
            if (a < e) {
                if (q0 < 0) q0 = qpos + (a - rpos);
                q1 = qpos + (e - rpos);
            }
            rpos += len;
            qpos += len;
        } else if (op == BAM_CINS) {
            if (rpos >= lo && rpos <= hi) {
                if (q0 < 0) q0 = qpos;
                q1 = qpos + len;
            }
            qpos += len;
        } else if (op == BAM_CSOFT_CLIP) {
            qpos += len;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            rpos += len;
        }
    }
    if (q0 < 0) return {};
    static const char code[16] = {'N', 'A', 'C', 'N', 'G', 'N', 'N', 'N', 'T', 'N', 'N', 'N', 'N', 'N', 'N', 'N'};
    std::string bases((size_t)(q1 - q0), 'N');
    const uint8_t* seq = bam_get_seq(rec);
    for (int q = q0; q < q1; ++q) bases[(size_t)(q - q0)] = code[bam_seqi(seq, q)];
    return bases;
}

// A read that stops inside the bubble with the rest soft-clipped, which is where aligners give
// up on an allele much longer than the reference: what it has from the far flank to its clipped
// end is aligned to the start of each such allele
static Fit fitClipped(const Segs::Align& r, const Pangenome::Bubble& b, const Context& c) {
    Fit f;
    const bam1_t* rec = r.delegate;
    if (!rec || rec->core.n_cigar == 0 || rec->core.l_qseq == 0) return f;
    const uint32_t* cigar = bam_get_cigar(rec);
    const uint32_t first = cigar[0], last = cigar[rec->core.n_cigar - 1];
    const int clipL = bam_cigar_op(first) == BAM_CSOFT_CLIP ? (int)bam_cigar_oplen(first) : 0;
    const int clipR = bam_cigar_op(last) == BAM_CSOFT_CLIP ? (int)bam_cigar_oplen(last) : 0;
    static const char code[16] = {'N', 'A', 'C', 'N', 'G', 'N', 'N', 'N', 'T', 'N', 'N', 'N', 'N', 'N', 'N', 'N'};
    const uint8_t* seq = bam_get_seq(rec);
    int bestScore = 0;
    for (int side = 0; side < 2; ++side) {
        // side 1: aligned from the left of the bubble, clipped on its right
        const int clip = side == 0 ? clipL : clipR, at = side == 0 ? (int)r.pos : (int)r.reference_end;
        if (clip < 20 || at < c.lo || at > c.hi) continue;
        if (side == 1 ? (int)r.pos > c.lo : (int)r.reference_end < c.hi) continue;
        const int q0 = side == 0 ? 0 : rec->core.l_qseq - clip;
        std::string clipped((size_t)clip, 'N');
        for (int q = 0; q < clip; ++q) clipped[(size_t)q] = code[bam_seqi(seq, q0 + q)];
        std::string q = side == 1 ? readSegment(r, c.lo, at) + clipped : clipped + readSegment(r, at, c.hi);
        if (side == 0) std::reverse(q.begin(), q.end());
        const size_t anchor = side == 1 ? c.left.size() : c.right.size();
        for (int a = 1; a < (int)b.alleles.size(); ++a) {
            const Pangenome::Allele& al = b.alleles[a];
            if (al.count == 0 || al.len < b.refLen + 20 || al.seq.empty()) continue;
            std::string t = c.left + al.seq + c.right;
            if (side == 0) std::reverse(t.begin(), t.end());
            const size_t used = std::min(q.size(), anchor + (size_t)al.len);  // no further than the allele's end
            if (used < anchor + 20) continue;
            const int d = differences(q.substr(0, used), t, (int)(used / 10), true);
            if (d < 0) continue;
            const int score = (int)used - d;
            if (score > bestScore) {
                bestScore = score;
                f.a = a;
                f.identity = 1.0f - (float)d / (float)used;
            }
        }
    }
    f.clipped = f.aligned = f.a >= 0;
    return f;
}

// Whether a read of qlen bases across a bubble, flanks of them either side of it, and d differences
// from a path of tlen is on that path: one in ten may differ or, where they come to the same size, one
// in five, as repeats change base by base. The haplotype rows go by the same for a structural variant
static bool closeEnough(int d, int qlen, int tlen, int flanks) {
    const int longest = std::max(qlen, tlen);
    if (d <= std::max(2, longest / 10)) return true;
    return longest - flanks >= 20 && d * 5 <= longest && std::abs(qlen - tlen) <= std::max(2, longest * 4 / 100);
}

// Whether r has a base aligned to reference position pos
static bool alignedAt(const Segs::Align& r, int pos) {
    const bam1_t* rec = r.delegate;
    if (!rec) return false;
    const uint32_t* cigar = bam_get_cigar(rec);
    int rpos = (int)rec->core.pos;
    for (uint32_t k = 0; k < rec->core.n_cigar && rpos <= pos; ++k) {
        const int op = bam_cigar_op(cigar[k]), len = (int)bam_cigar_oplen(cigar[k]);
        if (!(bam_cigar_type(op) & 2)) continue;  // takes no reference
        if (pos < rpos + len) return op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF;
        rpos += len;
    }
    return false;
}

static Fit fitAligned(const Segs::Align& r, const Pangenome::Bubble& b, const Context& c) {
    if ((int)r.pos > c.lo || (int)r.reference_end < c.hi) return fitClipped(r, b, c);
    Fit f;
    const std::string q = readSegment(r, c.lo, c.hi);
    if (q.empty()) return f;  // within a larger deletion, which is another site's: it says nothing of this one
    f.a = -1;
    const int flanks = (int)(c.left.size() + c.right.size());
    // Alleles nearest the read's length first: the difference in length is the least they can
    // differ by, so once one is aligned most of the others need not be
    struct Cand { int a, gap; };
    std::vector<Cand> cands;
    for (int a = 0; a < (int)b.alleles.size(); ++a)
        if (a == 0 || b.alleles[a].count > 0) cands.push_back({a, std::abs((int)q.size() - flanks - b.alleles[a].len)});
    std::stable_sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) { return x.gap < y.gap; });
    int best = INT_MAX, longest = 1;
    struct Seen { int a, d, len; };
    std::vector<Seen> seen;
    for (const Cand& cd : cands) {
        const int tlen = flanks + b.alleles[cd.a].len;
        // Over three bases in ten apart is no match at all
        const int limit = best != INT_MAX ? best + errorSlack(best) : std::max((int)q.size(), tlen) * 3 / 10;
        if (cd.gap > limit) continue;
        const int d = differences(q, c.left + basesOf(b, cd.a, c) + c.right, limit);
        if (d < 0) continue;
        seen.push_back({cd.a, d, std::max((int)q.size(), tlen)});
        if (d < best || (d == best && b.alleles[cd.a].count > b.alleles[f.a].count)) {
            best = d;
            f.a = cd.a;
            longest = std::max((int)q.size(), tlen);
        }
    }
    // What differs may be a variant beside the bubble, in the bases either side: by its own alone
    auto byOwn = [&]() {
        if (!alignedAt(r, b.pos - 1) || !alignedAt(r, b.end())) return false;
        const std::string own = readSegment(r, b.pos, b.end());
        int least = INT_MAX, at = -1;
        for (const Cand& cd : cands) {
            const int len = std::max((int)own.size(), b.alleles[cd.a].len);
            const int d = differences(own, basesOf(b, cd.a, c), at < 0 ? len / 5 : least);
            if (d >= 0 && (at < 0 || d < least || (d == least && b.alleles[cd.a].count > b.alleles[at].count))) { least = d; at = cd.a; }
        }
        if (at < 0) return false;
        const int len = std::max((int)own.size(), b.alleles[at].len);
        if (len < 20 ? least > 0 : !closeEnough(least, (int)own.size(), b.alleles[at].len, 0)) return false;
        f.a = at;
        f.closeBy = false;
        f.aligned = true;
        f.identity = 1.0f - (float)least / (float)std::max(1, len);
        return true;
    };
    if (f.a < 0) {
        byOwn();
        return f;
    }
    f.aligned = true;
    f.identity = 1.0f - (float)best / (float)longest;
    f.closeBy = !closeEnough(best, (int)q.size(), flanks + b.alleles[f.a].len, flanks);
    if (f.closeBy) {
        // The next closest may be of the read's size where that one is not
        const Seen* to = nullptr;
        for (const Seen& x : seen)
            if (closeEnough(x.d, (int)q.size(), flanks + b.alleles[x.a].len, flanks) && (!to || x.d < to->d)) to = &x;
        if (to) {
            f.closeBy = false;
            f.a = to->a;
            best = to->d;
            f.identity = 1.0f - (float)to->d / (float)to->len;
        }
    }
    if (f.closeBy && byOwn()) return f;
    if (!f.closeBy) {
        std::vector<Alt> alts;
        for (const Seen& x : seen)
            if (x.a != f.a && x.d <= best + errorSlack(best) && closeEnough(x.d, (int)q.size(), flanks + b.alleles[x.a].len, flanks))
                alts.push_back({x.a, x.d - best, 1.0f - (float)x.d / (float)x.len});
        if (!alts.empty()) f.alts = std::make_shared<const std::vector<Alt>>(std::move(alts));
    }
    return f;
}

// Where the alleles' bases were not kept (the longest ones): by length alone. The read's
// insertions less its deletions across the bubble against each allele's length less the
// reference's; the nearest, then the commonest
static Fit fitByLength(const Segs::Align& r, const Pangenome::Bubble& b) {
    Fit f;
    int lo, hi;
    spanOf(b, lo, hi);
    if ((int)r.pos > lo || (int)r.reference_end < hi) return f;
    f.a = -1;
    int net = 0;
    for (const auto& ins : r.any_ins)
        if ((int)ins.pos >= lo && (int)ins.pos <= hi) net += (int)ins.length;
    for (size_t k = 1; k < r.blocks.size(); ++k) {
        const int del = std::min((int)r.blocks[k].start, hi) - std::max((int)r.blocks[k - 1].end, lo);
        if (del > 0) net -= del;
    }
    int bestOff = INT_MAX;
    std::vector<Alt> seen;
    for (int a = 0; a < (int)b.alleles.size(); ++a) {
        if (a > 0 && b.alleles[a].count == 0) continue;
        const int diff = b.alleles[a].len - b.refLen, off = std::abs(net - diff);
        if (off > std::max(3, (int)(std::max(std::abs(net), std::abs(diff)) * 0.15))) continue;
        seen.push_back({a, off, -1.0f});
        if (off < bestOff || (off == bestOff && b.alleles[a].count > b.alleles[f.a].count)) { bestOff = off; f.a = a; }
    }
    std::vector<Alt> alts;
    for (const Alt& x : seen)
        if (x.a != f.a && x.over <= bestOff + errorSlack(bestOff)) alts.push_back({x.a, x.over - bestOff, -1.0f});
    if (!alts.empty()) f.alts = std::make_shared<const std::vector<Alt>>(std::move(alts));
    return f;
}

static bool lengthsDiffer(const Pangenome::Bubble& b) {
    for (const auto& a : b.alleles)
        if (a.count > 0 && a.len != b.refLen) return true;
    return false;
}

constexpr size_t maxFits = 3000000;  // kept at once: some 100 MB, a deep region's worth

static uint64_t readKey(const Segs::Align& r) {
    uint64_t key = 0;
    if (!r.delegate) return key;
    for (const char* p = bam_get_qname(r.delegate); *p; ++p) key = mix(key, (uint64_t)(unsigned char)*p);
    return mix(mix(key, (uint64_t)r.delegate->core.pos), r.delegate->core.flag);
}

// The allele of bubble b that read r carries. Kept per read and bubble, since the same ones are
// asked for again every time the view moves
static Fit fitRead(const Segs::Align& r, const Pangenome::Bubble& b, faidx_t* fai = nullptr, const std::string& chrom = std::string()) {
    const std::shared_ptr<const Context> c = hasBases(b) ? contextOf(b, fai, chrom) : nullptr;
    if (!c) return lengthsDiffer(b) ? fitByLength(r, b) : Fit();
    const uint64_t key = mix(bubbleKey(b), readKey(r));
    {
        std::lock_guard<std::mutex> lock(fitMutex);
        auto it = fits.find(key);
        if (it != fits.end()) return it->second;
    }
    const Fit f = fitAligned(r, b, *c);
    std::lock_guard<std::mutex> lock(fitMutex);
    if (fits.size() > maxFits) fits.clear();
    fits[key] = f;
    return f;
}

static int haplotypeTag(const Segs::Align& r) {
    const uint8_t* hp = r.delegate ? bam_aux_get(r.delegate, "HP") : nullptr;
    const int v = hp ? (int)bam_aux2i(hp) : 0;
    return v == 1 || v == 2 ? v : 0;
}

// A read of the region in view, with what is asked of it at every bubble worked out once
struct LoadedRead { const Segs::Align* r; uint64_t key; int hp; };

static std::vector<LoadedRead> loadedReads(const Manager::GwPlot* plot, int sel) {
    std::vector<LoadedRead> out;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        for (const auto& r : cl.readQueue) {
            if (!r.delegate) continue;
            out.push_back({&r, readKey(r), haplotypeTag(r)});
        }
    }
    return out;
}

// fitRead for all of reads at once, those not known yet shared out over the threads. With a time
// to stop at (ImGui::GetTime's clock is per frame, so steady_clock's), gives up once past it and
// returns false: what was aligned is kept, and the next call goes on from there
using Clock = std::chrono::steady_clock;
static bool fitReads(Manager::GwPlot* plot, const std::vector<LoadedRead>& reads, const Pangenome::Bubble& b,
                     const std::string& chrom, std::vector<Fit>& out, const Clock::time_point* until = nullptr) {
    out.assign(reads.size(), Fit());
    const std::shared_ptr<const Context> c = hasBases(b) ? contextOf(b, plot->fai, chrom) : nullptr;
    if (!c) {
        if (lengthsDiffer(b))
            for (size_t i = 0; i < reads.size(); ++i) out[i] = fitByLength(*reads[i].r, b);
        return true;
    }
    const uint64_t bk = bubbleKey(b);
    std::vector<int> todo;
    {
        std::lock_guard<std::mutex> lock(fitMutex);
        for (size_t i = 0; i < reads.size(); ++i) {
            auto it = fits.find(mix(bk, reads[i].key));
            if (it != fits.end()) out[i] = it->second;
            else todo.push_back((int)i);
        }
    }
    const size_t threads = std::max<size_t>(1, plot->threadPool().get_thread_count()), step = threads * 4;
    for (size_t at = 0; at < todo.size(); at += step) {
        if (until && at > 0 && Clock::now() > *until) return false;
        const size_t end = std::min(todo.size(), at + step);
        auto work = [&](size_t from, size_t to) {
            for (size_t k = from; k < to; ++k) out[(size_t)todo[k]] = fitAligned(*reads[(size_t)todo[k]].r, b, *c);
        };
        if (end - at < 4 || threads == 1) work(at, end);
        else plot->threadPool().parallelize_loop(at, end, work).wait();
        std::lock_guard<std::mutex> lock(fitMutex);
        if (fits.size() > maxFits) fits.clear();
        for (size_t k = at; k < end; ++k) fits[mix(bk, reads[(size_t)todo[k]].key)] = out[(size_t)todo[k]];
    }
    return true;
}

// Where the reads across one bubble are, for choosing between alleles a read fits about as well.
// Reads tagged HP 1 are set against each other alone, and so are those tagged HP 2, so that one
// haplotype does not take in the other's; an untagged read is set against all of them ([0])
struct Weights {
    std::vector<int> own[3];   // per allele: reads closest to it and to no other
    std::vector<int> best[3];  // per allele: reads that fit no other better
    std::vector<int> fits[3];  // per allele: reads that fit it at all
    int reads[3]{0, 0, 0};
    // Reads that make an allele one the sample has, however close another is: an error seldom
    // happens twice at one base
    int enough(int g) const { return std::max(2, (reads[g] + 99) / 100); }
};

static Weights weigh(const std::vector<LoadedRead>& reads, const std::vector<Fit>& fit, size_t alleles) {
    Weights w;
    for (int g = 0; g < 3; ++g) {
        w.own[g].assign(alleles, 0);
        w.best[g].assign(alleles, 0);
        w.fits[g].assign(alleles, 0);
    }
    for (size_t i = 0; i < reads.size(); ++i) {
        const Fit& f = fit[i];
        if (f.a < 0 || f.closeBy) continue;
        bool alone = true;
        if (f.alts)
            for (const Alt& x : *f.alts) alone &= x.over > 0;
        for (int g : {0, reads[i].hp}) {
            ++w.reads[g];
            w.own[g][(size_t)f.a] += alone;
            ++w.best[g][(size_t)f.a];
            ++w.fits[g][(size_t)f.a];
            if (f.alts)
                for (const Alt& x : *f.alts) {
                    ++w.fits[g][(size_t)x.a];
                    w.best[g][(size_t)x.a] += x.over == 0;
                }
            if (reads[i].hp == 0) break;
        }
    }
    return w;
}

// Puts a read that fits several alleles about as well on the one with the most reads, so that a
// base or two in error does not make a path of its own. One whose closest allele has reads enough
// stays there; one between several that do, goes to one of those. The alleles themselves are left as the graph has them
static void settle(Fit& f, int hp, const Weights& w, const Pangenome::Bubble& b) {
    if (!f.alts || f.closeBy || f.clipped || f.a < 0 || w.own[hp].size() != b.alleles.size()) return;
    bool alone = true;
    int alike = w.best[hp][(size_t)f.a];
    for (const Alt& x : *f.alts)
        if (x.over == 0) {
            alone = false;
            alike = std::max(alike, w.best[hp][(size_t)x.a]);
        }
    const bool stays = (alone ? w.own[hp][(size_t)f.a] : alike) >= w.enough(hp);
    auto rank = [&](int a, int over) {
        return std::make_tuple(w.own[hp][(size_t)a], w.fits[hp][(size_t)a], -over, b.alleles[(size_t)a].count);
    };
    const int closest = f.a;
    auto top = rank(f.a, 0);
    for (const Alt& x : *f.alts) {
        if (stays && x.over > 0) continue;
        const auto r = rank(x.a, x.over);
        if (r <= top) continue;
        top = r;
        f.a = x.a;
        f.identity = x.identity;
        f.over = x.over;
        f.closest = closest;
    }
}

static Weights dialogWeights, sortWeights;  // of the dialog's bubble, and of the one reads are sorted by

int leastReads(int across) {
    const int least = state().minSupport;
    return least > 0 ? least : std::max(1, (across + 19) / 20);
}

// Whether the reads are shown as the paths of the sample's two haplotypes, not path by path
static bool byHaplotype(const Support& sp) { return sp.phased && !state().allPaths; }
static bool byHaplotype(const AlignView& v) { return v.phased && !state().allPaths; }

// The path of the haplotype with counts reads on each allele of b and off on none of them
static Haplotype haplotypePath(const Pangenome::Bubble& b, const std::vector<int>& counts, int off) {
    Haplotype h;
    h.of = off;
    for (int n : counts) h.of += n;
    auto take = [&](int but, int& allele, int& on) {
        for (int a = 0; a < (int)counts.size(); ++a)
            if (a != but && counts[(size_t)a] > 0 && (counts[(size_t)a] > on || (counts[(size_t)a] == on && b.alleles[(size_t)a].count > b.alleles[(size_t)allele].count))) {
                on = counts[(size_t)a];
                allele = a;
            }
        if (but != -1 && off > on) { on = off; allele = -1; }
    };
    take(-2, h.allele, h.on);
    take(h.allele, h.second, h.secondOn);
    if (h.secondOn < 3 || h.secondOn * 10 < h.of * 3) {  // the odd ones out: slips and errors
        h.second = -2;
        h.secondOn = 0;
    }
    return h;
}

// Reads across the bubble are on no path, enough of them to be shown
static bool offGraph(const Support& sp) {
    if (!byHaplotype(sp)) return sp.unexplained >= leastReads(sp.spanning);
    for (const Haplotype& h : sp.hap)
        if (h.allele == -1 && h.on >= std::max(1, state().minSupport)) return true;
    return false;
}

// What is written on allele a (-1: beside the backbone, for what is not in the graph) where it is
// a haplotype's path: whose, and how many of its reads are on it
static std::string haplotypeLabel(const Support& sp, int a) {
    const bool one = sp.hap[0].allele == a, two = sp.hap[1].allele == a;
    if (!one && !two) return "";
    return std::string(one && two ? "HP1+2: " : one ? "HP1: " : "HP2: ") + (a < 0 ? "?" : "") + std::to_string((one ? sp.hap[0].on : 0) + (two ? sp.hap[1].on : 0));
}

// The path a read is on: an allele, -1 where it is on none (not even the closest is close
// enough), -2 where it does not cross the bubble
static int onPath(const Fit& f) { return f.closeBy ? -1 : f.a; }

// For paths: the allele a read is on outright, -1 otherwise
static int fitAllele(const Segs::Align& r, const Pangenome::Bubble& b) {
    const Fit f = fitRead(r, b);
    return f.a >= 0 && !f.closeBy && !f.clipped ? f.a : -1;
}

// Lays v.read against allele v.allele of the dialog's bubble between its flanks, end to end (Gotoh: a gap
// costs more to open than to lengthen, so a missing repeat unit stays one gap)
static void alignRead(AlignView& v) {
    v.rowAllele.clear(); v.rowRead.clear(); v.inAllele.clear(); v.note.clear();
    v.matches = v.mismatches = v.insertions = v.insertedBases = v.deletions = v.deletedBases = 0;
    if (v.qname.empty() || !v.win) return;
    const Pangenome::Allele& al = v.win->bubbles[v.bi].alleles[v.against];
    const std::string& own = v.against == 0 && al.seq.empty() ? v.refSeq : al.seq;
    if (al.len > 0 && own.empty()) { v.note = "This path's bases were not kept: it is too long"; return; }
    if (v.read.empty()) { v.note = "This read does not cross the site"; return; }
    const std::string T = v.flankL + own + v.flankR;
    const std::string& Q = v.read;
    const size_t n = T.size(), m = Q.size();
    if (n == 0 || m == 0) { v.note = "No bases to align"; return; }
    if ((n + 1) * (m + 1) > (size_t)120000000) { v.note = "Too long to align here: " + bases((int)n) + " against " + bases((int)m); return; }
    const int match = 2, mismatch = -4, open = 4, extend = 1, NEG = INT_MIN / 2;
    const size_t W = m + 1;
    // Per cell. Bits 0-1: the best came by the diagonal (0), a gap in the allele (1) or a gap
    // in the read (2); 4: the gap in the allele was lengthened; 8: the gap in the read was
    std::vector<uint8_t> tb((n + 1) * W, 0);
    std::vector<int> H(W), Hp(W), F(W, NEG);
    H[0] = 0;
    for (size_t j = 1; j <= m; ++j) { H[j] = -open - extend * (int)j; tb[j] = 1 | 4; }
    for (size_t i = 1; i <= n; ++i) {
        Hp.swap(H);
        H[0] = -open - extend * (int)i;
        uint8_t* row = &tb[i * W];
        row[0] = 2 | 8;
        int e = NEG;
        const char tc = T[i - 1];
        for (size_t j = 1; j <= m; ++j) {
            uint8_t bits = 0;
            const int fOpen = Hp[j] - open - extend, fExt = F[j] - extend;
            int f = fOpen;
            if (fExt > fOpen) { f = fExt; bits |= 8; }
            const int eOpen = H[j - 1] - open - extend, eExt = e - extend;
            e = eOpen;
            if (eExt > eOpen) { e = eExt; bits |= 4; }
            int h = Hp[j - 1] + (tc == Q[j - 1] && tc != 'N' ? match : mismatch);
            if (e > h) { h = e; bits |= 1; }
            if (f > h) { h = f; bits = (uint8_t)((bits & 12) | 2); }
            F[j] = f;
            H[j] = h;
            row[j] = bits;
        }
    }
    size_t i = n, j = m;
    int st = 0;  // 0: at a cell's best; 1: in a gap in the allele; 2: in a gap in the read
    std::vector<size_t> tAt;  // allele bases used before each column, for inAllele
    while (i > 0 || j > 0) {
        const uint8_t bits = tb[i * W + j];
        if (st == 0) {
            const int src = i == 0 ? 1 : j == 0 ? 2 : (bits & 3);
            if (src == 0) {
                v.rowAllele += T[i - 1]; v.rowRead += Q[j - 1];
                --i; --j;
                tAt.push_back(i);
            } else {
                st = src;
            }
        } else if (st == 1) {
            v.rowAllele += '-'; v.rowRead += Q[j - 1];
            --j;
            tAt.push_back(i);
            if (!(bits & 4) || j == 0) st = 0;
        } else {
            v.rowAllele += T[i - 1]; v.rowRead += '-';
            --i;
            tAt.push_back(i);
            if (!(bits & 8) || i == 0) st = 0;
        }
    }
    std::reverse(v.rowAllele.begin(), v.rowAllele.end());
    std::reverse(v.rowRead.begin(), v.rowRead.end());
    std::reverse(tAt.begin(), tAt.end());
    const size_t a0 = v.flankL.size(), a1 = a0 + (size_t)al.len;
    v.inAllele.resize(tAt.size());
    for (size_t c = 0; c < tAt.size(); ++c)
        v.inAllele[c] = v.rowAllele[c] == '-' ? (tAt[c] >= a0 && tAt[c] <= a1) : (tAt[c] >= a0 && tAt[c] < a1);
    for (size_t c = 0; c < v.rowAllele.size(); ++c) {
        const char x = v.rowAllele[c], y = v.rowRead[c];
        if (x == '-') { ++v.insertedBases; if (c == 0 || v.rowAllele[c - 1] != '-') ++v.insertions; }
        else if (y == '-') { ++v.deletedBases; if (c == 0 || v.rowRead[c - 1] != '-') ++v.deletions; }
        else if (x == y) ++v.matches;
        else ++v.mismatches;
    }
}

static int selectedRegion(const Manager::GwPlot* plot) {
    return plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size() ? plot->regionSelection : 0;
}

// The read last clicked in the alignment view
static std::string clickedRead(const Manager::GwPlot* plot) { return plot->selectedAlign.substr(0, plot->selectedAlign.find('\t')); }


// The read of the region in view by that name which crosses the dialog's bubble, or null
static const Segs::Align* findRead(const Manager::GwPlot* plot, const std::string& qname) {
    const AlignView& v = state().align;
    if (!v.win || qname.empty()) return nullptr;
    int lo, hi;
    spanOf(v.win->bubbles[v.bi], lo, hi);
    const int sel = selectedRegion(plot);
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        for (const auto& r : cl.readQueue)
            if (r.delegate && qname == bam_get_qname(r.delegate) && (int)r.pos <= lo && (int)r.reference_end >= hi) return &r;
    }
    return nullptr;
}

// Takes read qname as the dialog's read, laid against the path it is on. False where it does not
// cross the bubble
static bool setAlignRead(Manager::GwPlot* plot, const std::string& qname) {
    AlignView& v = state().align;
    const Segs::Align* r = findRead(plot, qname);
    if (!r) return false;
    const Pangenome::Bubble& b = v.win->bubbles[v.bi];
    int lo, hi;
    spanOf(b, lo, hi);
    Fit f = fitRead(*r, b, plot->fai, v.chrom);
    settle(f, haplotypeTag(*r), dialogWeights, b);
    v.allele = std::max(-1, onPath(f));
    v.against = std::max(0, f.a);
    if (byHaplotype(v)) {  // against the path of its haplotype, which is where it may differ
        int h = haplotypeTag(*r);
        v.allele = h > 0 ? v.hap[h - 1].allele : untagged;
        if (h == 0)
            for (const PathRead& pr : v.hapReads[0])
                if (pr.qname == qname) h = std::max(0, pr.fits);
        if (h > 0 && v.hap[h - 1].allele >= 0) v.against = v.hap[h - 1].allele;
    }
    v.qname = qname;
    v.read = readSegment(*r, lo, hi);
    alignRead(v);
    return true;
}

// The path of each haplotype through the dialog's bubble
static void findHaplotypes(AlignView& v, const Pangenome::Bubble& b, const std::vector<LoadedRead>& reads, const std::vector<Fit>& fit) {
    std::vector<int> counts[3];
    int off[3]{0, 0, 0};
    for (auto& n : counts) n.assign(b.alleles.size(), 0);
    for (size_t i = 0; i < reads.size(); ++i) {
        const int a = onPath(fit[i]);
        if (a == -2) continue;
        if (a < 0) ++off[reads[i].hp];
        else ++counts[reads[i].hp][(size_t)a];
        v.phased |= reads[i].hp > 0;
    }
    for (int h = 0; h < 2; ++h) v.hap[h] = haplotypePath(b, counts[h + 1], off[h + 1]);
}

// The haplotype whose path an untagged read differs from least, 0 where the two are as close, -1
// where there are not two paths to choose from. The same for errors whichever it came from, so
// a read halfway between is not put on either
static int closerHaplotype(const AlignView& v, const Pangenome::Bubble& b, const LoadedRead& l, const Fit& f, const std::shared_ptr<const Context>& c) {
    const int one = v.hap[0].allele, two = v.hap[1].allele;
    if (one < 0 || two < 0 || one == two || f.a < 0) return -1;
    // How many more differences than the closest allele, where that is known already
    auto over = [&](int a) {
        if (a == (f.closest >= 0 ? f.closest : f.a)) return 0;
        if (f.alts)
            for (const Alt& x : *f.alts)
                if (x.a == a) return x.over;
        return INT_MAX;
    };
    int d1 = over(one), d2 = over(two);
    if (d1 == INT_MAX && d2 == INT_MAX) {
        if (!c || f.clipped) return -1;
        const std::string q = readSegment(*l.r, c->lo, c->hi);
        d1 = differences(q, c->left + basesOf(b, one, *c) + c->right, -1);
        d2 = differences(q, c->left + basesOf(b, two, *c) + c->right, -1);
    }
    return d1 < d2 ? 1 : d2 < d1 ? 2 : 0;
}

// Whether a read with this fit and HP tag is one of those the dialog has chosen
static bool isChosen(const AlignView& v, const Fit& f, int hp) {
    const int a = onPath(f);
    if (a == -2) return false;
    if (!byHaplotype(v)) return a == v.allele;
    if (v.allele == untagged) return hp == 0;
    if (a != v.allele) return false;
    // A haplotype's path: its own reads there, the number its row gives
    if (v.hap[0].allele == a || v.hap[1].allele == a) return hp > 0 && v.hap[hp - 1].allele == a;
    if (v.hap[0].second == a || v.hap[1].second == a) return hp > 0 && v.hap[hp - 1].second == a;
    return true;
}

// The paths through the dialog's bubble, each with the loaded reads on it: those with the most
// reads first, numbered, then the reference and the rest, the commonest among the haplotypes
// first. Listed again for the same bubble, paths keep the numbers and order they had
static void listPaths(Manager::GwPlot* plot) {
    AlignView& v = state().align;
    std::vector<int> number;  // by allele, as listed before
    for (const auto& row : v.paths) {
        if ((int)number.size() <= row.allele) number.resize((size_t)row.allele + 1, 0);
        number[(size_t)row.allele] = row.number;
    }
    v.paths.clear();
    v.unlike.clear();
    v.phased = false;
    for (auto& reads : v.hapReads) reads.clear();
    v.hap[0] = v.hap[1] = Haplotype();
    if (!v.win) return;
    const Pangenome::Bubble& b = v.win->bubbles[v.bi];
    number.resize(b.alleles.size(), 0);
    std::vector<PathRow> rows(b.alleles.size());
    for (size_t a = 0; a < rows.size(); ++a) {
        rows[a].allele = (int)a;
        rows[a].number = number[a];
    }
    const int sel = selectedRegion(plot);
    int lo, hi;
    spanOf(b, lo, hi);
    const int flanks = (int)(v.flankL.size() + v.flankR.size());
    const std::vector<LoadedRead> loaded = loadedReads(plot, sel);
    std::vector<Fit> fit;
    fitReads(plot, loaded, b, v.chrom, fit);
    const std::shared_ptr<const Context> around = hasBases(b) ? contextOf(b, plot->fai, v.chrom) : nullptr;
    dialogWeights = weigh(loaded, fit, b.alleles.size());
    for (size_t i = 0; i < loaded.size(); ++i) settle(fit[i], loaded[i].hp, dialogWeights, b);
    findHaplotypes(v, b, loaded, fit);
    for (size_t i = 0; i < loaded.size(); ++i) {
        const Segs::Align& r = *loaded[i].r;
        const Fit& f = fit[i];
        if (f.a == -2) continue;
        PathRead pr;
        pr.qname = bam_get_qname(r.delegate);
        pr.identity = f.aligned ? f.identity : -1.0f;
        pr.clipped = f.clipped;
        pr.closest = f.closest;
        pr.over = f.over;
        pr.hp = loaded[i].hp;
        pr.allele = onPath(f);
        if (pr.allele < 0) pr.length = std::max(0, (int)readSegment(r, lo, hi).size() - flanks);
        pr.fits = pr.hp == 0 && v.phased ? closerHaplotype(v, b, loaded[i], f, around) : -1;
        v.hapReads[pr.hp].push_back(pr);
        if (pr.allele < 0) {
            v.unlike.push_back(std::move(pr));
            continue;
        }
        PathRow& row = rows[(size_t)f.a];
        row.hp1 += pr.hp == 1;
        row.hp2 += pr.hp == 2;
        row.moved += pr.closest >= 0;
        row.reads.push_back(std::move(pr));
    }
    // A haplotype's reads: those on its path first, then the others path by path; the untagged by
    // the haplotype they fit
    for (int h = 0; h < 3; ++h)
        std::stable_sort(v.hapReads[h].begin(), v.hapReads[h].end(), [&](const PathRead& x, const PathRead& y) {
            auto rank = [&](const PathRead& r) {
                if (h > 0) return r.allele == v.hap[h - 1].allele ? INT_MIN : r.allele < 0 ? INT_MAX : r.allele;
                return r.fits > 0 ? r.fits : r.fits == 0 ? 3 : 4;
            };
            const int rx = rank(x), ry = rank(y);
            return rx != ry ? rx < ry : x.identity > y.identity; });
    std::stable_sort(v.unlike.begin(), v.unlike.end(), [](const PathRead& x, const PathRead& y) { return x.length < y.length; });
    for (auto& row : rows) {
        std::stable_sort(row.reads.begin(), row.reads.end(), [](const PathRead& x, const PathRead& y) { return x.identity > y.identity; });
        float sum = 0.0f;
        int n = 0;
        for (const auto& pr : row.reads)
            if (pr.identity >= 0.0f) { sum += pr.identity; ++n; }
        row.identity = n > 0 ? sum / (float)n : -1.0f;
    }
    rows.erase(std::remove_if(rows.begin(), rows.end(), [&](const PathRow& r) {
        return r.allele > 0 && r.number == 0 && b.alleles[r.allele].count == 0 && r.reads.empty(); }), rows.end());
    auto rank = [](const PathRow& r) { return r.number > 0 ? 0 : !r.reads.empty() ? 1 : r.allele == 0 ? 2 : 3; };
    std::stable_sort(rows.begin(), rows.end(), [&](const PathRow& x, const PathRow& y) {
        const int rx = rank(x), ry = rank(y);
        if (rx != ry) return rx < ry;
        if (rx == 0) return x.number < y.number;
        return x.reads.size() != y.reads.size() ? x.reads.size() > y.reads.size() : b.alleles[x.allele].count > b.alleles[y.allele].count;
    });
    int n = 0;
    for (auto& row : rows)
        if (row.number > 0 || !row.reads.empty()) row.number = ++n;
    v.paths = std::move(rows);
}

// Opens the paths dialog on allele ai of bubble bi of the window drawn. The read last clicked in
// the alignment view is the one chosen in it where it crosses the bubble
static void openAllele(Manager::GwPlot* plot, int bi, int ai) {
    State& s = state();
    if (!s.window || bi < 0 || bi >= (int)s.window->bubbles.size()) return;
    AlignView& v = s.align;
    const Pangenome::Bubble& b = s.window->bubbles[bi];
    if (!v.open || !v.win || v.chrom != s.window->chrom || bubbleKey(v.win->bubbles[v.bi]) != bubbleKey(b)) {
        v.paths.clear();  // another bubble: its paths are numbered afresh
        v.showEmpty = false;
        v.listMax = 50;
    }
    v.place |= !v.open;
    v.win = s.window;
    v.bi = bi;
    v.allele = ai == noAllele ? noAllele : std::clamp(ai, -1, (int)b.alleles.size() - 1);
    v.chrom = s.window->chrom;
    int lo, hi;
    spanOf(b, lo, hi);
    v.lo = lo;
    auto ref = [&](int from, int to) {  // [from, to) of the reference, upper case
        std::string out;
        if (to <= from || !plot->fai) return out;
        int len = 0;
        char* q = faidx_fetch_seq(plot->fai, v.chrom.c_str(), from, to - 1, &len);
        if (q) { out.assign(q, (size_t)std::max(0, len)); free(q); }
        for (char& c : out) c = (char)std::toupper((unsigned char)c);
        return out;
    };
    v.flankL = ref(lo, b.pos);
    v.flankR = ref(b.end(), hi);
    v.refSeq = ref(b.pos, b.end());
    v.lastClicked = clickedRead(plot);
    v.markedKey.clear();
    v.pathsKey.clear();
    v.qname.clear(); v.read.clear(); v.rowAllele.clear(); v.rowRead.clear(); v.note.clear();
    // The read last clicked in the alignment view, where it is on the path asked for
    listPaths(plot);
    v.pathsKey = s.supportKey;
    if (const Segs::Align* r = findRead(plot, v.lastClicked)) {
        Fit f = fitRead(*r, b, plot->fai, v.chrom);
        settle(f, haplotypeTag(*r), dialogWeights, b);
        const bool known = !byHaplotype(v) || v.hap[0].allele == v.allele || v.hap[1].allele == v.allele;
        if (known && isChosen(v, f, haplotypeTag(*r))) setAlignRead(plot, v.lastClicked);
    }
    v.open = plot->pangenomePathsOpen = true;
    s.rows.open = false;  // one or the other
}

// Lets go of the path chosen, and of the read laid against it: nothing is marked in the reads
static void letGo(AlignView& v) {
    v.allele = noAllele;
    v.qname.clear(); v.read.clear(); v.rowAllele.clear(); v.rowRead.clear(); v.note.clear();
}

// The bubble of the window drawn that is the dialog's, or -1
static int shownBubble() {
    const State& s = state();
    const AlignView& v = s.align;
    if (!v.open || !v.win || !s.window || v.chrom != s.window->chrom) return -1;
    if (v.win == s.window) return v.bi;
    const uint64_t key = bubbleKey(v.win->bubbles[v.bi]);
    for (size_t i = 0; i < s.window->bubbles.size(); ++i)
        if (bubbleKey(s.window->bubbles[i]) == key) return (int)i;
    return -1;
}

// The next bubble along (dir 1), or the one before (-1), of those in view where some read is not
// on the reference. From the dialog's bubble, or from the edge of the view. -1: none
static int stepBubble(int dir) {
    const State& s = state();
    if (!s.window) return -1;
    const auto& B = s.window->bubbles;
    const int at = shownBubble();
    int from = at >= 0 ? at : dir > 0 ? -1 : (int)B.size();
    if (at < 0 && s.align.open && s.align.win && s.align.chrom == s.window->chrom) {  // its bubble is no longer read
        const int pos = s.align.win->bubbles[s.align.bi].pos;
        const auto it = std::partition_point(B.begin(), B.end(), [&](const Pangenome::Bubble& b) { return b.pos < pos; });
        from = (int)(it - B.begin()) - (dir > 0 ? 1 : 0);
    }
    int best = -1;
    for (const auto& kv : s.support) {
        const int i = kv.first;
        const Support& sp = kv.second;
        if (!sp.counted || i >= (int)B.size()) continue;
        bool alt = offGraph(sp);
        for (size_t a = 1; a < sp.reads.size() && !alt; ++a) alt = sp.reads[a] > 0;
        if (!alt || (dir > 0 ? i <= from : i >= from)) continue;
        if (best < 0 || (dir > 0 ? i < best : i > best)) best = i;
    }
    return best;
}

// Opens the dialog on bubble bi, on the path other than the reference that most reads are on. With
// no path chosen where it is now, none is chosen there either
static void openBubble(Manager::GwPlot* plot, int bi) {
    const State& s = state();
    if (s.align.open && s.align.allele == noAllele) {
        openAllele(plot, bi, noAllele);
        return;
    }
    int a = 0, most = 0;
    auto it = s.support.find(bi);
    if (it != s.support.end())
        for (int k = 1; k < (int)it->second.reads.size(); ++k)
            if (it->second.reads[k] > most) { most = it->second.reads[k]; a = k; }
    openAllele(plot, bi, a);
}

// The reads across bubble b, by the allele they carry. False where time ran out before all of
// them were aligned
static bool countSupport(Manager::GwPlot* plot, const std::vector<LoadedRead>& reads, const std::string& chrom,
                         const Pangenome::Bubble& b, const Clock::time_point& until, Support& sp) {
    sp = Support();
    sp.reads.assign(b.alleles.size(), 0);
    sp.closeBy.assign(b.alleles.size(), 0);
    sp.identSum.assign(b.alleles.size(), 0.0f);
    sp.identN.assign(b.alleles.size(), 0);
    sp.hp1.assign(b.alleles.size(), 0);
    sp.hp2.assign(b.alleles.size(), 0);
    sp.raw = sp.reads;
    // Alleles all of one length whose bases were not kept cannot be told apart
    if (!lengthsDiffer(b) && !(hasBases(b) && contextOf(b, plot->fai, chrom))) return true;
    std::vector<Fit> fit;
    if (!fitReads(plot, reads, b, chrom, fit, &until)) return false;
    const Weights w = weigh(reads, fit, b.alleles.size());
    for (size_t i = 0; i < reads.size(); ++i) {
        settle(fit[i], reads[i].hp, w, b);
        const Fit& f = fit[i];
        if (f.a == -2) continue;
        ++sp.spanning;  // a read clipped inside it is counted among them
        if (reads[i].hp > 0) sp.phased = true;
        if (f.a < 0 || f.closeBy) {
            if (f.a >= 0) ++sp.closeBy[f.a];
            ++sp.unexplained;
            ++sp.off[reads[i].hp];
            continue;
        }
        if (f.aligned && !f.clipped) { sp.identSum[f.a] += f.identity; ++sp.identN[f.a]; }
        ++sp.raw[f.a];
        if (f.clipped) ++sp.clipped;
        if (reads[i].hp == 1) ++sp.hp1[f.a];
        else if (reads[i].hp == 2) ++sp.hp2[f.a];
    }
    sp.hap[0] = haplotypePath(b, sp.hp1, sp.off[1]);
    sp.hap[1] = haplotypePath(b, sp.hp2, sp.off[2]);
    sp.counted = sp.spanning > 0;
    return true;
}

// The counts drawn: those with fewer reads than are asked for are none, and in a phased BAM all
// but the path of each haplotype
static void trimSupport(Support& sp) {
    if (byHaplotype(sp)) {
        sp.reads.assign(sp.raw.size(), 0);
        for (const Haplotype& h : sp.hap)
            if (h.allele >= 0 && h.on >= std::max(1, state().minSupport)) sp.reads[(size_t)h.allele] = sp.raw[(size_t)h.allele];
        return;
    }
    const int least = leastReads(sp.spanning);
    sp.reads = sp.raw;
    for (int& n : sp.reads)
        if (n < least) n = 0;
}

// Counts the reads on the alleles of the bubbles drawn, a few milliseconds of it a frame so the
// view never waits. Until a bubble's turn comes the count it had is shown
static void updateSupport(Manager::GwPlot* plot, int sel, const std::vector<int>& drawn) {
    State& s = state();
    const auto& B = s.window->bubbles;
    // The reads loaded, whatever order they are in
    uint64_t sum = 0;
    size_t n = 0;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        n += cl.readQueue.size();
        for (const auto& r : cl.readQueue) sum += mix(mix(r.pos, r.reference_end), r.delegate ? (uint64_t)r.delegate->core.l_qname : 0);
    }
    const std::string key = s.window->chrom + ":" + std::to_string(sel) + ":" + std::to_string(n) + ":" + std::to_string(sum);
    if (key != s.supportKey) {
        const bool elsewhere = s.supportKey.compare(0, s.window->chrom.size() + 1, s.window->chrom + ":") != 0;
        s.supportKey = key;
        if (elsewhere || n == 0) s.support.clear();
        for (auto& kv : s.support) kv.second.stale = true;
    }
    if (s.supportWindow != s.window) {  // more of the graph read: the same bubbles, at other indices
        std::unordered_map<int, Support> moved;
        if (s.supportWindow && !s.support.empty()) {
            std::unordered_map<uint64_t, int> at;
            for (size_t i = 0; i < B.size(); ++i) at[bubbleKey(B[i])] = (int)i;
            for (auto& kv : s.support) {
                auto it = at.find(bubbleKey(s.supportWindow->bubbles[(size_t)kv.first]));
                if (it != at.end()) moved[it->second] = std::move(kv.second);
            }
        }
        s.support = std::move(moved);
        s.supportWindow = s.window;
    }
    const std::unordered_set<int> keep(drawn.begin(), drawn.end());
    for (auto it = s.support.begin(); it != s.support.end();) it = keep.count(it->first) ? std::next(it) : s.support.erase(it);
    if (s.supportLeast != s.minSupport || s.supportAll != s.allPaths) {
        s.supportLeast = s.minSupport;
        s.supportAll = s.allPaths;
        for (auto& kv : s.support) trimSupport(kv.second);
    }
    std::vector<int> todo;
    if (n > 0) {
        for (int i : drawn) if (!s.support.count(i)) todo.push_back(i);
        for (int i : drawn) if (s.support.count(i) && s.support[i].stale) todo.push_back(i);
    }
    if (!todo.empty()) {
        if (s.supportPending == 0) s.supportSince = ImGui::GetTime();
        const Clock::time_point until = Clock::now() + std::chrono::milliseconds(8);
        const std::vector<LoadedRead> reads = loadedReads(plot, sel);
        size_t done = 0;
        for (; done < todo.size() && (done == 0 || Clock::now() < until); ++done) {
            Support sp;
            if (!countSupport(plot, reads, s.window->chrom, B[(size_t)todo[done]], until, sp)) break;
            trimSupport(sp);
            s.phased |= sp.phased;
            s.support[todo[done]] = std::move(sp);
        }
        s.supportPending = (int)(todo.size() - done);
        if (s.supportPending > 0) plot->requestUiWake(ImGui::GetTime() + 0.001);
    } else {
        s.supportPending = 0;
    }
}

// Alleles of nearly one length cannot be told apart by a read's length, so for paths they are
// one: each allele maps to the first allele within a tenth of its length (5 bases at least)
static std::vector<int> alleleClasses(const Pangenome::Bubble& b) {
    std::vector<int> cls(b.alleles.size());
    for (int a = 0; a < (int)b.alleles.size(); ++a) {
        cls[a] = a;
        for (int c = 0; c < a; ++c) {
            if (cls[c] != c || (c > 0 && b.alleles[c].count == 0)) continue;
            const int tol = std::max(5, std::max(b.alleles[a].len, b.alleles[c].len) / 10);
            if (std::abs(b.alleles[a].len - b.alleles[c].len) <= tol) { cls[a] = c; break; }
        }
    }
    return cls;
}

// Agreements less conflicts of a read's alleles (fit, per path bubble; below 0: none) with a path
static int pathScore(const std::vector<int>& fit, const std::vector<int>& path, int* conflicts = nullptr) {
    int agree = 0, differ = 0;
    for (size_t k = 0; k < fit.size(); ++k) {
        if (fit[k] < 0 || path[k] < 0) continue;
        if (fit[k] == path[k]) ++agree;
        else ++differ;
    }
    if (conflicts) *conflicts = differ;
    return agree - differ;
}

// Group of a read for 'sort pangenome': the path it agrees with most, 0 when none
static int pathOf(const Segs::Align& r) {
    const State& s = state();
    if (s.sortSides) {  // by haplotype
        const auto it = r.delegate ? s.sortSides->sideOf.find(bam_get_qname(r.delegate)) : s.sortSides->sideOf.end();
        return it == s.sortSides->sideOf.end() ? Utils::PATH_HAP_NONE : Utils::PATH_HAP_A + it->second - 1;
    }
    if (s.paths.empty()) return 0;
    std::vector<int> fit(s.pathBubbles.size());
    bool any = false;
    for (size_t k = 0; k < fit.size(); ++k) {
        if (s.sortSite) {  // at one bubble, as the dialog lists them
            Fit f = fitRead(r, s.pathBubbles[k]);
            settle(f, haplotypeTag(r), sortWeights, s.pathBubbles[k]);
            fit[k] = std::max(-1, onPath(f));
        } else {
            fit[k] = fitAllele(r, s.pathBubbles[k]);
        }
        if (fit[k] >= 0) fit[k] = s.pathClasses[k][fit[k]];
        any |= fit[k] >= 0;
    }
    if (!any) return 0;
    int best = 0, bestScore = 0;
    for (size_t p = 0; p < s.paths.size(); ++p) {
        const int score = pathScore(fit, s.paths[p]);
        if (score > bestScore) { bestScore = score; best = (int)p + 1; }
    }
    return best;
}

bool computePaths(Manager::GwPlot* plot) {
    State& s = state();
    s.paths.clear();
    s.pathBubbles.clear();
    s.sortNote.clear();
    Segs::pangenomePathOf = &pathOf;
    if (!s.window || plot->regions.empty()) {
        s.sortNote = "Open the Pangenome window on a region first";
        return false;
    }
    const int sel = (plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size()) ? plot->regionSelection : 0;
    // Where the rows tell the sample's two haplotypes apart, by those
    s.sortSides.reset();
    if (!s.sortSiteNext && rowsShown(plot) && s.rows.result && s.rows.result->split && !s.rows.result->tagged && s.rows.result->chrom == plot->regions[sel].chrom &&
        s.rows.result->lo < plot->regions[sel].end && s.rows.result->hi > plot->regions[sel].start) {
        s.sortSides = s.rows.result;
        s.sortSite = false;
        return true;
    }
    const std::vector<LoadedRead> reads = loadedReads(plot, sel);
    int lo = INT_MAX, hi = 0;
    for (const auto& l : reads) {
        lo = std::min(lo, (int)l.r->pos);
        hi = std::max(hi, (int)l.r->reference_end);
    }
    if (reads.empty() || s.window->chrom != plot->regions[sel].chrom) {
        s.sortNote = "No reads loaded over the sites read";
        return false;
    }
    // Asked for from the paths dialog: the paths of its bubble alone, in the order it lists them
    s.sortSite = false;
    if (s.sortSiteNext) {
        s.sortSiteNext = false;
        const AlignView& v = s.align;
        if (v.win && v.chrom == plot->regions[sel].chrom && !v.paths.empty()) {
            const Pangenome::Bubble& b = v.win->bubbles[v.bi];
            contextOf(b, plot->fai, v.chrom);
            s.pathBubbles.push_back(b);
            sortWeights = dialogWeights;
            std::vector<int> same(b.alleles.size());
            for (size_t a = 0; a < same.size(); ++a) same[a] = (int)a;
            s.pathClasses.assign(1, same);
            for (const auto& row : v.paths)
                if (row.number > 0) s.paths.push_back({row.allele});  // in the order of their numbers
            if (s.paths.empty()) {
                s.pathBubbles.clear();
                s.sortNote = "No loaded read crosses this site";
                return false;
            }
            s.sortSite = true;
            s.sortBubble = bubbleKey(b);
            s.pathsChrom = v.chrom;
            s.pathsStart = lo;
            s.pathsEnd = hi;
            return true;
        }
    }
    // Bubbles where the reads split: two alleles or more with two reads or more each, and at high
    // coverage enough of them not to be errors
    struct Site { const Pangenome::Bubble* b; std::vector<int> fit; int spanning; };
    std::vector<Site> sites;
    std::vector<Fit> fit;
    for (const auto& b : s.window->bubbles) {
        if (b.end() <= lo || b.pos >= hi || std::max(b.refLen, b.maxAltLen) < 20 || !lengthsDiffer(b)) continue;
        Site site{&b, std::vector<int>(reads.size()), 0};
        std::vector<int> n(b.alleles.size(), 0);
        const std::vector<int> cls = alleleClasses(b);
        fitReads(plot, reads, b, s.window->chrom, fit);  // kept, for pathOf later
        for (size_t i = 0; i < reads.size(); ++i) {
            site.fit[i] = fit[i].a >= 0 && !fit[i].closeBy && !fit[i].clipped ? cls[(size_t)fit[i].a] : -1;
            if (site.fit[i] >= 0) { ++n[site.fit[i]]; ++site.spanning; }
        }
        if (std::count_if(n.begin(), n.end(), [&](int c) { return c >= std::max(2, leastReads(site.spanning)); }) >= 2) sites.push_back(std::move(site));
    }
    if (sites.empty()) {
        s.sortNote = "The reads take one path here: they do not split at any site";
        return false;
    }
    std::stable_sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.spanning > b.spanning; });
    if (sites.size() > 64) sites.resize(64);
    // Reads with the most bubbles first; each joins the path it agrees with, or starts one
    const size_t K = sites.size();
    std::vector<std::vector<int>> fits(reads.size(), std::vector<int>(K));
    std::vector<int> known(reads.size(), 0), order(reads.size());
    for (size_t i = 0; i < reads.size(); ++i) {
        order[i] = (int)i;
        for (size_t k = 0; k < K; ++k) {
            fits[i][k] = sites[k].fit[i];
            known[i] += fits[i][k] >= 0;
        }
    }
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return known[a] > known[b]; });
    struct Cluster { std::vector<int> allele; int reads; };
    std::vector<Cluster> clusters;
    for (int i : order) {
        if (known[i] == 0) break;
        int best = -1, bestScore = 0;
        for (size_t c = 0; c < clusters.size(); ++c) {
            int conflicts = 0;
            const int score = pathScore(fits[i], clusters[c].allele, &conflicts);
            if (conflicts * 3 <= score + conflicts && score > bestScore) { bestScore = score; best = (int)c; }
        }
        if (best < 0) {
            clusters.push_back({fits[i], 1});
            for (int& a : clusters.back().allele) a = std::max(a, -1);
        } else {
            ++clusters[best].reads;
            for (size_t k = 0; k < K; ++k)
                if (clusters[best].allele[k] < 0 && fits[i][k] >= 0) clusters[best].allele[k] = fits[i][k];
        }
    }
    std::stable_sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) { return a.reads > b.reads; });
    for (const auto& c : clusters)
        if (c.reads >= std::max(2, leastReads((int)reads.size())) && s.paths.size() < 8) s.paths.push_back(c.allele);
    if (s.paths.size() < 2) {
        s.paths.clear();
        s.sortNote = "The reads take one path here: they do not split at any site";
        return false;
    }
    s.pathClasses.clear();
    for (const auto& site : sites) {
        s.pathBubbles.push_back(*site.b);
        s.pathClasses.push_back(alleleClasses(*site.b));
    }
    s.pathsChrom = s.window->chrom;
    s.pathsStart = lo;
    s.pathsEnd = hi;
    return true;
}

// A path's number in a ring, filled for the one chosen: the same mark in the paths dialog, on the
// path's node in the graph, and as 'Path n' beside the sorted reads
static void pathBadge(ImDrawList* dl, ImVec2 c, int number, bool chosen, ImU32 ink, ImU32 back) {
    const float r = 6.5f, fs = number > 9 ? 9.0f : 10.5f;
    char label[8];
    snprintf(label, sizeof(label), "%d", number);
    ImFont* font = ImGui::GetFont();
    const ImVec2 ts = font->CalcTextSizeA(fs, FLT_MAX, 0.0f, label);
    dl->AddCircleFilled(c, r, chosen ? ink : back);
    dl->AddCircle(c, r, ink, 0, 1.2f);
    dl->AddText(font, fs, ImVec2(c.x - ts.x * 0.5f, c.y - ts.y * 0.5f), chosen ? back : ink, label);
}

static ImU32 skToU32(const SkPaint& paint, int alpha) {
    const SkColor c = paint.getColor();
    return IM_COL32(SkColorGetR(c), SkColorGetG(c), SkColorGetB(c), alpha);
}

static void drawCanvas(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    const auto& pal = Themes::UI::palette();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 p0 = ImGui::GetCursorScreenPos();
    ImVec2 avail = ImGui::GetContentRegionAvail();
    avail.x = std::max(avail.x, 20.0f);
    avail.y = std::max(avail.y, 20.0f);
    const ImVec2 p1(p0.x + avail.x, p0.y + avail.y);
    s.canvasMin = p0;
    s.canvasMax = p1;
    dl->AddRectFilled(p0, p1, skToU32(plot->opts.theme.bgPaint, 255));  // under the messages too
    s.items.clear();
    s.drawnBubbles = s.smallBubbles = s.lanes = s.lanesDown = 0;
    ImGui::InvisibleButton("##pangenome_canvas", avail);
    const bool hovered = ImGui::IsItemHovered();
    const bool active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) {
        s.dragged = false;
        s.panCarry = 0;
    }
    // A click is a press let go without a drag: a drag pans
    const bool clicked = ImGui::IsItemDeactivated() && !s.dragged && hovered;

    if (s.path.empty()) {
        centredText(dl, p0, p1, "No published pangenome for this genome: give a file with 'pangenome <vcf.gz>'");
        return;
    }
    if (!s.error.empty()) {
        centredText(dl, p0, p1, s.error + ". Click to try again");
        if (clicked) {
            reset();  // opened again on the next frame
            redraw = true;
        }
        return;
    }
    if (plot->regions.empty()) {
        centredText(dl, p0, p1, "Open a region to see its pangenome");
        return;
    }
    const int sel = (plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size()) ? plot->regionSelection : 0;
    const Utils::Region& rgn = plot->regions[sel];
    const int rs = rgn.start, re = rgn.end;
    if (re - rs > maxSpan) {
        centredText(dl, p0, p1, "Zoom in below " + Utils::formatNum(maxSpan / 1000) + " kb to see the pangenome");
        return;
    }
    if (re <= rs) return;
    const bool usable = s.window && s.window->chrom == rgn.chrom && s.window->start < re && s.window->end > rs;
    if (!usable) {
        centredText(dl, p0, p1, s.source && !s.window ? "Opening " + s.name + " ..." : "Reading ...");
        return;
    }
    const Pangenome::Window& w = *s.window;
    const auto& B = w.bubbles;

    // x is the region's own in the alignment view, gaps and closed bases included, so a bubble
    // sits over the reads it explains wherever the window is; the window shows the part it covers
    const float ms = plot->monitorScale > 0 ? plot->monitorScale : 1.0f;
    float regionX0 = plot->regionLeft(sel) + plot->gap, regionWpx = plot->regionW(sel) - 2 * plot->gap;
    if (regionWpx <= 0) {  // no layout yet: span the window
        regionX0 = p0.x * ms;
        regionWpx = avail.x * ms;
    }
    const float W = regionWpx / ms;
    const double ppb = (double)W / (double)(re - rs);
    auto X = [&](double pos) {
        return plot->gapLinearToScreen(regionX0 + (float)((pos - rs) * ppb * ms), sel) / ms;
    };

    // Dragging, or a sideways scroll, pans the region as it does over the reads
    ImGuiIO& io = ImGui::GetIO();
    {
        float panPx = 0;
        if (active && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 4.0f)) {
            s.dragged = true;
            panPx = io.MouseDelta.x;
        }
        if (hovered && io.MouseWheelH != 0.0f) panPx += io.MouseWheelH * 30.0f;
        if (panPx != 0.0f && sel == plot->regionSelection) {
            s.panCarry -= panPx / ppb;
            const int n = (int)s.panCarry;
            if (n != 0) {
                s.panCarry -= n;
                plot->panRegionBy(sel, n);
                redraw = true;
            }
        }
    }

    // Heights are fixed, so nothing moves vertically as bubbles come into view. Above the
    // backbone: alleles with bases of their own, and ticks for the small ones. Below it:
    // deletions, then single-base differences as stacked bars
    const float fontH = ImGui::GetFontSize();
    const float laneH = 12.0f, boxH = 8.0f, supH = 11.0f, labelSize = 11.5f;
    const float stripH = 20.0f;
    // Stacks taller than the window are reached with the mouse wheel
    if (hovered && io.MouseWheel != 0.0f) s.scrollY += io.MouseWheel * laneH * 2.0f;
    const float stripTop = p0.y + 3.0f;  // single-base differences, along the top, nearest the reads
    const float textTop = stripTop + stripH + 9.0f;
    const float top = textTop + fontH + 4.0f;
    // The backbone runs across the middle, with as much room below it as above; the wheel
    // moves it either way where the alleles on one side do not fit
    const float midY = (top + p1.y) * 0.5f;
    s.scrollY = std::clamp(s.scrollY, -s.scrollMin, s.scrollMax);
    const float yb = midY + s.scrollY;
    auto laneY = [&](int lane) { return yb - (lane + 1) * laneH; };
    auto downY = [&](int lane) { return yb + (lane + 1) * laneH; };
    dl->PushClipRect(p0, p1, true);

    // The plot takes the genome view's theme: its background, its label colour for the backbone
    // and text, and a tone between the two for what is not picked out
    const SkColor bgSk = plot->opts.theme.bgPaint.getColor(), inkSk = plot->opts.theme.tcLabels.getColor();
    const ImVec4 gwBg(SkColorGetR(bgSk) / 255.0f, SkColorGetG(bgSk) / 255.0f, SkColorGetB(bgSk) / 255.0f, 1.0f);
    const ImVec4 gwInk(SkColorGetR(inkSk) / 255.0f, SkColorGetG(inkSk) / 255.0f, SkColorGetB(inkSk) / 255.0f, 1.0f);
    const ImVec4 gwMuted(gwInk.x * 0.6f + gwBg.x * 0.4f, gwInk.y * 0.6f + gwBg.y * 0.4f, gwInk.z * 0.6f + gwBg.z * 0.4f, 1.0f);

    const ImU32 textCol = Themes::UI::u32(gwMuted);
    const ImU32 accentCol = Themes::UI::u32(pal.accent);
    // Nothing at full strength: each colour is taken part of the way to the background
    auto toBg = [&](const ImVec4& c, float f) {
        return ImVec4(c.x + (gwBg.x - c.x) * f, c.y + (gwBg.y - c.y) * f, c.z + (gwBg.z - c.z) * f, 1.0f);
    };
    // With a haplotype selected the rest steps back, and its path is the one line at full strength
    const bool hapOn = s.hap >= 0;
    const ImU32 backboneCol = Themes::UI::u32(toBg(gwInk, hapOn ? 0.55f : 0.3f));
    // What the reads fit is in the theme's own ink, strong against the faint alleles they do not;
    // the selected haplotype, brighter still
    const ImU32 hapCol = Themes::UI::u32(gwInk);
    const ImU32 sampleCol = Themes::UI::u32(toBg(gwInk, hapOn ? 0.5f : 0.25f));
    const ImU32 sampleFill = sampleCol;  // behind the read counts
    const ImU32 countCol = Themes::UI::u32(gwBg), insTextCol = skToU32(plot->opts.theme.tcIns, 255);  // on an insertion, as on the reads'
    // With 'Colour by differences' off what the reads have is coloured as it is in them, and as in
    // the rows; otherwise the graph is all in greys
    const bool byType = !s.colourDiffs;
    const ImU32 insCol = skToU32(plot->opts.theme.fcIns, 255);
    auto typeCol = [&](const Pangenome::Bubble& b, int a) {
        const int len = b.alleles[(size_t)a].len;
        return !byType || len == b.refLen ? sampleCol : len > b.refLen ? insCol : hapCol;
    };

    // Where the read window stops short of the view (still reading the rest)
    const ImU32 unreadCol = Themes::UI::u32(gwMuted, 0.08f);
    if (w.start > rs) dl->AddRectFilled(p0, ImVec2(X(w.start), p1.y), unreadCol);
    if (w.end < re) dl->AddRectFilled(ImVec2(X(w.end), p0.y), p1, unreadCol);

    // Insertions opened as gaps in the alignment view ('expand-ins'), as a band at the same x
    {
        const ImU32 insBand = skToU32(plot->opts.theme.fcIns, 46);
        for (const auto& g : plot->insGaps) {
            if (g.regionIdx != sel || g.w <= 0) continue;
            dl->AddRectFilled(ImVec2((g.x + g.shift) / ms, p0.y), ImVec2((g.x + g.shift + g.w) / ms, p1.y), insBand);
        }
    }

    // Bubbles drawn: top-level ones, and those inside a bubble that fills much of the window.
    // Such a bubble is opened: its own alleles give way to the bubbles nested in it
    std::vector<uint8_t> eligible(B.size(), 0), big(B.size(), 0), openedHere(B.size(), 0);
    // A single-base difference is a bar below the backbone at any zoom
    // Every other bubble keeps its alleles until the view is as wide as the one where soft clips
    // stop being drawn, so what is shown does not thin out as the view widens; past that, only
    // those wide enough to see
    const bool detail = re - rs <= plot->opts.soft_clip_threshold;
    {
        std::unordered_set<std::string> opened;
        int maxLevel = 0;
        for (const auto& b : B) maxLevel = std::max(maxLevel, b.level);
        for (int lvl = 0; lvl <= maxLevel; ++lvl) {
            for (size_t i = 0; i < B.size(); ++i) {
                const auto& b = B[i];
                if (b.level != lvl || b.end() < rs || b.pos > re) continue;
                if (lvl > 0 && !opened.count(b.parent)) continue;
                eligible[i] = 1;
                big[i] = (!isSnv(b) || isMixed(b)) && (detail || std::max(b.refLen, b.maxAltLen) * ppb >= 5.0);
                // One with an allele walked in reverse stays whole: opened, the inversion would
                // give way to the small differences inside it and not be seen at all
                bool reversed = false;
                for (const auto& al : b.alleles) reversed |= al.count > 0 && !al.reversed.empty();
                if (b.nested > 0 && b.refLen * ppb > 0.35 * W && !reversed) {
                    opened.insert(b.id);
                    openedHere[i] = 1;
                }
            }
        }
    }

    // Read support for the bubbles drawn
    size_t nReads = 0;
    if (s.showSupport) {
        for (const auto& cl : plot->collections)
            if (cl.regionIdx == sel) nReads += cl.readQueue.size();
        std::vector<int> drawn;
        for (size_t i = 0; i < B.size(); ++i)
            if (big[i] && !openedHere[i]) drawn.push_back((int)i);
        updateSupport(plot, sel, drawn);
    }
    auto supportOf = [&](int bi) -> const Support* {
        if (!s.showSupport || nReads == 0) return nullptr;
        auto it = s.support.find(bi);
        return it == s.support.end() ? nullptr : &it->second;
    };

    // Alleles of the big bubbles. Those with bases, each in its bubble's block of lanes above
    // the backbone: those the reads fit first, then the commonest. A deletion, below it
    struct Draw {
        int bi, ai;
        float x0, x1;         // the bubble on the backbone
        float boxL, boxR;     // the allele's node; unused for a deletion
        bool arc;             // a deletion: no bases of its own
        bool down{false};     // shorter than the reference: below the backbone
        bool same{false};     // as long as the reference: drawn hollow
        float share;
        int lane{0};
        int more{0};          // alleles of the bubble left out, written beside this one
        std::string label;    // a haplotype's path: whose, and its reads
        float labelW{0};
    };
    std::vector<Draw> draws;
    struct Pending { int bi, ai; bool supported; bool arc{false}; int more{0}; };  // more: alleles of the bubble not drawn
    std::vector<Pending> pending;
    std::vector<std::vector<std::pair<float, float>>> lanes, lanesDown;  // the spans taken in each lane, above and below
    for (size_t i = 0; i < B.size(); ++i) {
        if (!big[i] || openedHere[i]) continue;
        const auto& b = B[i];
        const int mine = (s.hap >= 0 && s.hap < (int)b.gt.size()) ? b.gt[s.hap] : -1;
        std::vector<int> order;
        int del = -1;
        for (int a = 1; a < (int)b.alleles.size(); ++a) {
            if (b.alleles[a].count == 0) continue;
            if (b.alleles[a].len == 0) del = a;
            else order.push_back(a);
        }
        const Support* bsp = supportOf((int)i);
        std::stable_sort(order.begin(), order.end(), [&](int l, int r) {
            const int rl = bsp && bsp->counted ? bsp->reads[l] : 0, rr = bsp && bsp->counted ? bsp->reads[r] : 0;
            return rl != rr ? rl > rr : b.alleles[l].count > b.alleles[r].count; });
        const bool haps = bsp && bsp->counted && byHaplotype(*bsp);
        size_t keep = (size_t)s.maxAlleles;  // the haplotypes' paths come first, and both are drawn
        while (haps && keep < order.size() && bsp->reads[order[keep]] > 0) ++keep;
        const bool mineCut = mine > 0 && mine != del && std::find(order.begin(), order.end(), mine) - order.begin() >= (long)keep;
        const int left = std::max(0, (int)order.size() - (int)keep);
        if (order.size() > keep) order.resize(keep);
        if (mineCut && haps && !order.empty() && bsp->reads[order.back()] > 0) order.push_back(mine);
        else if (mineCut) order.back() = mine;
        // Those kept: the ones the reads fit nearest the backbone, then the longest
        std::stable_sort(order.begin(), order.end(), [&](int l, int r) {
            const bool sl = bsp && bsp->counted && bsp->reads[l] > 0, sr = bsp && bsp->counted && bsp->reads[r] > 0;
            return sl != sr ? sl : b.alleles[l].len > b.alleles[r].len; });
        for (int a : order) pending.push_back({(int)i, a, bsp && bsp->counted && bsp->reads[a] > 0});
        if (left > 0 && !order.empty()) pending.back().more = left;
        if (del > 0) pending.push_back({(int)i, del, bsp && bsp->counted && bsp->reads[del] > 0, true});
    }
    // Lanes as reads are packed, the first one free where the allele starts: the alleles the
    // reads fit across all bubbles first, so they sit nearest the backbone, then the rest
    auto add = [&](const Pending& pd) {
        const auto& b = B[pd.bi];
        const float x0 = X(b.pos), x1 = X(b.end());
        const bool arc = pd.arc;
        Draw d;
        d.bi = pd.bi;
        d.ai = pd.ai;
        d.x0 = x0;
        d.x1 = x1;
        d.share = b.called > 0 ? (float)b.alleles[pd.ai].count / (float)b.called : 0.0f;
        d.arc = arc;
        const float mid = (d.x0 + d.x1) * 0.5f;
        const float bw = arc ? std::max(2.0f, x1 - x0) : std::max(5.0f, (float)(b.alleles[pd.ai].len * ppb));
        d.down = b.alleles[pd.ai].len < b.refLen;
        d.same = !arc && b.alleles[pd.ai].len == b.refLen;
        if (arc || s.bothEnds) {
            d.boxL = mid - bw * 0.5f;
            d.boxR = mid + bw * 0.5f;
        } else {  // from where the bubble starts, with room for the curve to turn
            d.boxL = x0 + 5.0f;
            d.boxR = d.boxL + bw;
        }
        // Room for the label where the node is narrower, so that no other is drawn over it
        const Support* psp = pd.supported ? supportOf(pd.bi) : nullptr;
        if (psp && byHaplotype(*psp)) {
            d.label = haplotypeLabel(*psp, pd.ai);
            d.labelW = ImGui::GetFont()->CalcTextSizeA(labelSize, FLT_MAX, 0.0f, d.label.c_str()).x + 6.0f;
        }
        {
            const float spare = d.labelW > d.boxR - d.boxL && (arc || s.bothEnds) ? (d.labelW - (d.boxR - d.boxL)) * 0.5f : 0.0f;
            const float lo = std::min(x0, d.boxL - spare) - 4.0f;
            d.more = pd.more;
            const float hi = std::max({d.boxL - spare + d.labelW, arc || s.bothEnds ? x1 : x0, d.boxR, d.boxL + 16.0f}) + 5.0f + (d.more > 0 ? 30.0f : 0.0f);
            auto& L = d.down ? lanesDown : lanes;
            size_t l = 0;
            while (l < L.size() && std::any_of(L[l].begin(), L[l].end(), [&](const std::pair<float, float>& o) { return o.first < hi && lo < o.second; })) ++l;
            if (l == L.size()) L.emplace_back();
            L[l].emplace_back(lo, hi);
            d.lane = (int)l;
            int& n = d.down ? s.lanesDown : s.lanes;
            n = std::max(n, d.lane + 1);
        }
        if (std::max(d.x1, d.boxR) < p0.x || std::min(d.x0, d.boxL) > p1.x) return;
        draws.push_back(d);
    };
    for (int pass = 0; pass < 2; ++pass)
        for (const Pending& pd : pending)
            if (pd.supported == (pass == 0)) add(pd);

    // Small bubbles, by bin of the genome: bins are a power of two bases wide and start at fixed
    // positions, so the marks pan with the view. Single-base differences are bars below, the
    // site with the largest non-reference share in each bin; the rest are ticks above
    struct Bar { float x; int bubble; float share; bool mine; std::vector<int> others; };
    std::vector<Bar> bars, ticks;
    long binBp = 1;
    while (binBp * ppb < 3.0) binBp <<= 1;
    {
        long lastBar = -1, lastTick = -1;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!eligible[i] || (big[i] && !isSnv(B[i]))) continue;
            const auto& b = B[i];
            const long bin = (long)(b.pos + b.refLen / 2) / binBp;
            if ((bin + 1) * binBp < rs || bin * binBp > re) continue;
            if (!big[i]) ++s.smallBubbles;
            const float share = b.called > 0 ? (float)(b.called - b.alleles[0].count) / (float)b.called : 0.0f;
            const bool mine = s.hap >= 0 && s.hap < (int)b.gt.size() && b.gt[s.hap] > 0;
            for (const bool snv : {true, false}) {  // one with both is in both
            if (snv ? !isSnv(b) : big[i] || (isSnv(b) && !isMixed(b))) continue;
            std::vector<Bar>& v = snv ? bars : ticks;
            long& last = snv ? lastBar : lastTick;
            if (bin != last) {
                v.push_back({X(binBp == 1 ? b.pos + b.refLen * 0.5 : (bin + 0.5) * (double)binBp), (int)i, share, mine, {}});
                last = bin;
            } else {
                Bar& bar = v.back();
                const int was = bar.bubble;
                if (share > bar.share) { bar.share = share; bar.bubble = (int)i; }
                if (snv) bar.others.push_back(bar.bubble == was ? (int)i : was);
                bar.mine |= mine;
            }
            }
        }
    }
    auto baseCol = [&](char c) {
        const auto& t = plot->opts.theme;
        return skToU32(c == 'A' ? t.fcA : c == 'C' ? t.fcC : c == 'G' ? t.fcG : c == 'T' ? t.fcT : t.fcN, 255);
    };
    const float barW = binBp == 1 ? std::max(2.0f, (float)ppb - 1.0f) : 2.0f;  // slim where bins stand for several bases
    // Whether the reads show base c at pos, from the mismatch counts behind the coverage profile:
    // 1 yes, 0 no, -1 when there are none to go by
    auto readsShow = [&](int pos, char c) {
        int known = -1;
        for (const auto& cl : plot->collections) {
            if (cl.regionIdx != sel || cl.mmVector.empty() || !cl.region) continue;
            const long k = (long)pos - cl.region->start;
            if (k < 0 || k >= (long)cl.mmVector.size()) continue;
            known = std::max(known, 0);
            const auto& mm = cl.mmVector[k];
            const uint32_t v = c == 'A' ? mm.A : c == 'C' ? mm.C : c == 'G' ? mm.G : c == 'T' ? mm.T : 0;
            if (v <= 2) continue;  // as drawn on the coverage profile
            // Once the profile is drawn the counts are held as a percentage of the depth there
            long n = v;
            int depth = (int)cl.readQueue.size();
            if (cl.collection_processed && k < (long)cl.coverageScratch.size()) {
                depth = (int)cl.coverageScratch[k];
                n = std::lround(v * 0.01 * depth);
            }
            if (n >= leastReads(depth)) return 1;
        }
        return known;
    };
    auto inReads = [&](const Pangenome::Bubble& b) {
        for (size_t a = 1; a < b.alleles.size(); ++a)
            if (b.alleles[a].count > 0 && b.alleles[a].base && readsShow(b.pos, b.alleles[a].base) == 1) return true;
        return false;
    };
    if (s.showSupport)
        for (Bar& bar : bars) {
            if (bar.others.empty() || inReads(B[(size_t)bar.bubble])) continue;
            for (int i : bar.others) if (inReads(B[(size_t)i])) { bar.bubble = i; break; }
        }
    // The bases of a site, one on top of the other from the foot of the strip: those in the reads
    // first, then the commonest. A line of the background parts them, and those that the reads do
    // not have are of two greys by turns
    struct Part { int a; float top, foot; bool seen; };
    auto partsOf = [&](const Pangenome::Bubble& b) {
        std::vector<Part> parts;
        if (b.called == 0) return parts;
        for (int a = 1; a < (int)b.alleles.size(); ++a)
            if (b.alleles[(size_t)a].count > 0 && b.alleles[(size_t)a].base) parts.push_back({a, 0, 0, s.showSupport && readsShow(b.pos, b.alleles[(size_t)a].base) != 0});
        std::stable_sort(parts.begin(), parts.end(), [&](const Part& l, const Part& r) {
            return l.seen != r.seen ? l.seen : b.alleles[(size_t)l.a].count > b.alleles[(size_t)r.a].count; });
        const float gap = 1.0f, least = parts.size() > 1 ? 3.0f : 2.0f, room = stripH - (float)(parts.size() - 1) * gap;
        float y = stripTop + stripH, over = 0;
        std::vector<float> h;
        for (const Part& p : parts) { h.push_back(std::max(least, (float)b.alleles[(size_t)p.a].count / (float)b.called * room)); over += h.back(); }
        for (size_t i = 0; i < parts.size(); ++i) {
            if (over > room) h[i] = std::max(1.0f, h[i] * room / over);
            parts[i].foot = y;
            parts[i].top = y - h[i];
            y = parts[i].top - gap;
        }
        return parts;
    };
    const ImU32 unseenCol[2] = {Themes::UI::u32(gwMuted, 0.4f), Themes::UI::u32(gwMuted, 0.65f)};
    // Drawn last, over any allele scrolled up behind it
    auto drawStrip = [&]() {
    dl->AddRectFilled(p0, ImVec2(p1.x, stripTop + stripH + 7.0f), Themes::UI::u32(gwBg));
    dl->AddLine(ImVec2(p0.x, stripTop + stripH + 7.0f), ImVec2(p1.x, stripTop + stripH + 7.0f), Themes::UI::u32(gwMuted, 0.18f), 1.0f);
    for (const Bar& bar : bars) {
        if (bar.x < p0.x - barW || bar.x > p1.x + barW) continue;
        const auto& b = B[bar.bubble];
        const float xl = std::floor(bar.x - barW * 0.5f), xr = xl + barW;
        // The selected haplotype's base is marked
        const int mine = bar.mine && s.hap < (int)b.gt.size() ? b.gt[s.hap] : -1;
        int greys = 0;
        for (const Part& p : partsOf(b)) {
            dl->AddRectFilled(ImVec2(xl, p.top), ImVec2(xr, p.foot), !p.seen ? unseenCol[greys++ % 2] : byType ? baseCol(b.alleles[(size_t)p.a].base) : sampleCol);
            if (p.a == mine)  // at its sides, clear of the bases above and below it
                for (const float x : {xl - 2.0f, xr + 1.0f}) dl->AddRectFilled(ImVec2(x, p.top), ImVec2(x + 1.0f, p.foot), Themes::UI::u32(gwInk));
        }
    }
    };
    for (const Bar& bar : ticks) {
        if (bar.x < p0.x - 1 || bar.x > p1.x + 1) continue;
        const auto& b = B[bar.bubble];
        // A short mark in the tone of the alleles, up for a site with a longer allele and down
        // for one with only shorter ones, as the alleles themselves are laid out
        const ImU32 col = bar.mine ? hapCol : Themes::UI::u32(gwMuted, 0.75f);
        const float xl = std::floor(bar.x - barW * 0.5f), h = 4.0f + bar.share * 5.0f;
        if (b.maxAltLen > b.refLen) dl->AddRectFilled(ImVec2(xl, yb - 2.0f - h), ImVec2(xl + barW, yb - 2.0f), col);
        else dl->AddRectFilled(ImVec2(xl, yb + 2.0f), ImVec2(xl + barW, yb + 2.0f + h), col);
    }

    const float lineL = std::max(p0.x, X(rs)), lineR = std::min(p1.x, X(re));  // as far as the reads, like the rows' lines
    dl->AddLine(ImVec2(lineL, yb), ImVec2(lineR, yb), backboneCol, 1.0f);

    // Reference nodes of the big bubbles, then the alleles
    for (size_t i = 0; i < B.size(); ++i) {
        if (!big[i]) continue;
        const auto& b = B[i];
        const float x0 = X(b.pos), x1 = X(b.end());
        if (x1 < p0.x || x0 > p1.x) continue;
        ++s.drawnBubbles;
        if (openedHere[i]) continue;  // opened: the bubbles nested in it are drawn in its place
        if (b.refLen > 0 && x1 - x0 >= 1.0f) {
            const float h = 2.0f + (b.level > 0 ? 0.0f : 1.0f);
            dl->AddRectFilled(ImVec2(x0, yb - h), ImVec2(std::max(x1, x0 + 2.0f), yb + h), backboneCol, 2.0f);
            s.items.push_back({(int)i, 0, ImVec2(x0, yb - h - 2), ImVec2(std::max(x1, x0 + 2.0f), yb + h + 2)});
        }
    }
    auto yOf = [&](const Draw& d) { return d.down ? downY(d.lane) : laneY(d.lane); };
    // h: the node's height; no fill, an outline
    auto drawAllele = [&](const Draw& d, ImU32 edgeCol, float thick, ImU32 fillCol, float h) {
        const float y = yOf(d);
        if (d.arc) {  // under the bases it removes
            const float r = std::min(6.0f, (d.boxR - d.boxL) * 0.5f);
            if (d.boxR - d.boxL < 6.0f) thick = std::min(thick, 1.0f);  // its two sides stay apart
            dl->PathLineTo(ImVec2(d.boxL, yb));
            dl->PathBezierCubicCurveTo(ImVec2(d.boxL, y), ImVec2(d.boxL, y), ImVec2(d.boxL + r, y));
            dl->PathLineTo(ImVec2(d.boxR - r, y));
            dl->PathBezierCubicCurveTo(ImVec2(d.boxR, y), ImVec2(d.boxR, y), ImVec2(d.boxR, yb));
            dl->PathStroke(edgeCol, 0, thick);
            return;
        }
        dl->AddBezierCubic(ImVec2(d.x0, yb), ImVec2(d.x0, y), ImVec2(d.x0, y), ImVec2(d.boxL, y), edgeCol, thick);
        if (s.bothEnds) dl->AddBezierCubic(ImVec2(d.boxR, y), ImVec2(d.x1, y), ImVec2(d.x1, y), ImVec2(d.x1, yb), edgeCol, thick);
        if (fillCol) dl->AddRectFilled(ImVec2(d.boxL, y - h * 0.5f), ImVec2(d.boxR, y + h * 0.5f), fillCol);
        else dl->AddRect(ImVec2(d.boxL, y - h * 0.5f), ImVec2(d.boxR, y + h * 0.5f), edgeCol);
        // Chevrons pointing back along the stretches the allele walks in reverse
        const ImU32 chevCol = fillCol ? Themes::UI::u32(gwBg) : edgeCol;
        const float ch = h * 0.3f;
        // Evenly spaced from the node's own left edge, so those of one stretch line up with the
        // next and none shift as the view pans
        const auto& rv = B[d.bi].alleles[d.ai].reversed;
        const float bw = d.boxR - d.boxL, gap = 16.0f;
        for (const auto& r : rv) {
            const float xa = d.boxL + bw * r.first, xb = d.boxL + bw * r.second;
            if (xb - xa < 7.0f) continue;
            if (xb - xa < gap) {  // room for one
                const float cx = (xa + xb) * 0.5f;
                dl->AddLine(ImVec2(cx + ch * 0.6f, y - ch), ImVec2(cx - ch * 0.6f, y), chevCol, 1.2f);
                dl->AddLine(ImVec2(cx - ch * 0.6f, y), ImVec2(cx + ch * 0.6f, y + ch), chevCol, 1.2f);
                continue;
            }
            const float lo = std::max(xa + 3.0f, p0.x - gap), hi = std::min(xb - 3.0f, p1.x + gap);
            for (float cx = d.boxL + gap * 0.5f + gap * std::ceil((lo - d.boxL - gap * 0.5f) / gap); cx <= hi; cx += gap) {
                dl->AddLine(ImVec2(cx + ch * 0.6f, y - ch), ImVec2(cx - ch * 0.6f, y), chevCol, 1.2f);
                dl->AddLine(ImVec2(cx - ch * 0.6f, y), ImVec2(cx + ch * 0.6f, y + ch), chevCol, 1.2f);
            }
        }
    };
    auto isHap = [&](const Draw& d) { return s.hap >= 0 && s.hap < (int)B[d.bi].gt.size() && B[d.bi].gt[s.hap] == d.ai; };
    for (const auto& d : draws) {
        const float y = yOf(d);
        if (d.arc) {
            drawAllele(d, Themes::UI::u32(gwMuted, 0.5f + 0.5f * d.share), 1.5f + 1.5f * d.share, 0, 0);
            s.items.push_back({d.bi, d.ai, ImVec2(d.boxL - 3, yb + 2), ImVec2(d.boxR + 3, y + 4)});
        } else {
            const float alpha = s.showSupport && nReads > 0 ? 0.3f + 0.3f * d.share : 0.35f + 0.65f * d.share;
            drawAllele(d, Themes::UI::u32(gwMuted, alpha), 1.0f + 2.0f * d.share, d.same ? 0 : Themes::UI::u32(gwMuted, alpha), boxH);
            s.items.push_back({d.bi, d.ai, ImVec2(d.boxL - 2, y - boxH * 0.5f - 2), ImVec2(d.boxR + 2, y + boxH * 0.5f + 2)});
            if (d.more > 0) {  // the bubble has more alleles than are drawn
                char label[16];
                snprintf(label, sizeof(label), "+%d", d.more);
                dl->AddText(ImGui::GetFont(), 10.5f, ImVec2(d.boxR + 4.0f, y - 6.0f), textCol, label);
            }
        }
    }

    // The selected haplotype: along the backbone where it takes the reference, through its
    // allele where it does not, and left out where it has no allele
    if (s.hap >= 0) {
        std::vector<std::pair<float, float>> off;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!big[i] || openedHere[i] || B[i].level != 0 || s.hap >= (int)B[i].gt.size() || B[i].gt[s.hap] == 0) continue;
            off.emplace_back(X(B[i].pos), std::max(X(B[i].end()), X(B[i].pos)));
        }
        std::sort(off.begin(), off.end());
        float x = lineL;
        for (const auto& o : off) {
            if (o.first > x) dl->AddLine(ImVec2(x, yb), ImVec2(o.first, yb), hapCol, 2.0f);
            x = std::max(x, o.second);
        }
        if (x < lineR) dl->AddLine(ImVec2(x, yb), ImVec2(lineR, yb), hapCol, 2.0f);
        for (const auto& d : draws)
            if (isHap(d)) drawAllele(d, hapCol, 2.5f, hapCol, boxH + 2.0f);
    }

    // The bubble the paths dialog is on
    const int shown = shownBubble();

    // The middle of the label on an allele, half as wide as hw: that of its node, kept in view.
    // Where the node is narrower, from where that starts for a haplotype's, the space kept for it
    auto labelX = [&](const Draw& d, float hw) {
        const float lo = std::max(d.boxL, p0.x) + hw, hi = std::min(d.boxR, p1.x) - hw, mid = (d.boxL + d.boxR) * 0.5f;
        if (lo <= hi) return std::clamp(mid, lo, hi);
        return d.label.empty() || d.arc || s.bothEnds ? mid : d.boxL + hw;
    };

    // What the reads support: their alleles in a strong tone, with the read count at the middle
    // of each, and the count for the reference on the backbone
    if (s.showSupport && nReads > 0) {
        ImFont* font = ImGui::GetFont();
        // In a phased BAM, whose path it is: "HP1: 11". With every path shown, the reads of each
        // haplotype, "3|2"; a third figure is the untagged
        auto countLabel = [](char* out, size_t n, const Support& sp, int a) {
            const int tagged = sp.hp1[a] + sp.hp2[a];
            if (!sp.phased || tagged == 0) snprintf(out, n, "%d", sp.reads[a]);
            else if (tagged >= sp.reads[a]) snprintf(out, n, "%d|%d", sp.hp1[a], sp.hp2[a]);
            else snprintf(out, n, "%d|%d+%d", sp.hp1[a], sp.hp2[a], sp.reads[a] - tagged);
        };
        for (int pass = 0; pass < 2; ++pass)  // the counts over all the curves
        for (const auto& d : draws) {
            const Support* sp = supportOf(d.bi);
            if (!sp || !sp->counted || sp->reads[d.ai] == 0) continue;
            const bool hap = isHap(d);
            const float cy = yOf(d);
            const float frac = (float)sp->reads[d.ai] / (float)sp->spanning;
            // The edge of one that the selected haplotype takes as well is in its colour
            const ImU32 fill = byType ? typeCol(B[d.bi], d.ai) : hap ? hapCol : sampleFill;
            if (pass == 0) {
                drawAllele(d, hap ? hapCol : fill, 1.5f + 1.5f * frac, fill, supH);
                continue;
            }
            // The count on a pill of its own where the node is too narrow, and kept in view
            char label[32];
            if (d.label.empty()) countLabel(label, sizeof(label), *sp, d.ai);
            else snprintf(label, sizeof(label), "%s", d.label.c_str());
            const ImVec2 ts = font->CalcTextSizeA(labelSize, FLT_MAX, 0.0f, label);
            const float hw = ts.x * 0.5f + 3.0f;
            const float cx = labelX(d, hw);
            // The whole of the label is the allele's, to point at and to click
            if (hw * 2.0f > d.boxR - d.boxL) s.items.push_back({d.bi, d.ai, ImVec2(cx - hw, cy - supH * 0.5f), ImVec2(cx + hw, cy + supH * 0.5f)});
            dl->AddRectFilled(ImVec2(cx - hw, cy - supH * 0.5f), ImVec2(cx + hw, cy + supH * 0.5f), fill, d.arc ? 3.0f : 0.0f);
            dl->AddText(font, labelSize, ImVec2(cx - ts.x * 0.5f, cy - ts.y * 0.5f), byType && fill == insCol ? insTextCol : countCol, label);
        }
        // The reads that fit the reference, on the backbone: at the middle of the bubble's
        // reference bases, or just before it where they are too few to hold the count. Where
        // bubbles crowd, those the reads split at are written first and the rest give way
        struct Pill { int bi; float x0, x1; bool split; };
        std::vector<Pill> pills;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!big[i] || openedHere[i]) continue;
            const Support* sp = supportOf((int)i);
            if (!sp || !sp->counted || (sp->reads[0] == 0 && !offGraph(*sp))) continue;
            const float x0 = X(B[i].pos), x1 = X(B[i].end());
            if (x1 < p0.x || x0 > p1.x) continue;
            bool split = offGraph(*sp);
            for (size_t k = 1; k < sp->reads.size() && !split; ++k) split = sp->reads[k] > 0;
            pills.push_back({(int)i, x0, x1, split || (int)i == shown});
        }
        std::stable_sort(pills.begin(), pills.end(), [](const Pill& l, const Pill& r) { return l.split != r.split ? l.split : l.x1 - l.x0 > r.x1 - r.x0; });
        std::vector<std::pair<float, float>> taken;
        auto claim = [&](float lo, float hi) {
            for (const auto& t : taken)
                if (lo < t.second + 2.0f && hi > t.first - 2.0f) return false;
            taken.emplace_back(lo, hi);
            return true;
        };
        for (const Pill& pl : pills) {
            const Support* sp = supportOf(pl.bi);
            const float x0 = pl.x0, x1 = pl.x1;
            float right = 0.0f;  // where the reference's pill ends
            if (sp->reads[0] > 0) {
                // A plain total: the backbone is one path, and a split here reads as if the
                // reference had two haplotypes. The split by HP is in the hover
                char label[32];
                snprintf(label, sizeof(label), "%d", sp->reads[0]);
                // Where the haplotypes part here, whose path the reference is
                if (byHaplotype(*sp) && (sp->hap[0].of > 0 && sp->hap[1].of > 0) && sp->hap[0].allele != sp->hap[1].allele)
                    snprintf(label, sizeof(label), "%s", haplotypeLabel(*sp, 0).c_str());
                const ImVec2 ts = font->CalcTextSizeA(labelSize, FLT_MAX, 0.0f, label);
                const float hw = ts.x * 0.5f + 3.0f;
                const float lo = std::max(x0, p0.x) + hw, hi = std::min(x1, p1.x) - hw;
                const float cx = lo <= hi ? std::clamp((x0 + x1) * 0.5f, lo, hi) : x0 - hw - 2.0f;
                if (claim(cx - hw, cx + hw)) {
                    dl->AddRectFilled(ImVec2(cx - hw, yb - supH * 0.5f), ImVec2(cx + hw, yb + supH * 0.5f), backboneCol, 3.0f);
                    dl->AddText(font, labelSize, ImVec2(cx - ts.x * 0.5f, yb - ts.y * 0.5f), Themes::UI::u32(gwBg), label);
                    s.items.push_back({pl.bi, 0, ImVec2(cx - hw, yb - supH * 0.5f), ImVec2(cx + hw, yb + supH * 0.5f)});
                    right = cx + hw;
                }
            }
            if (offGraph(*sp)) {
                // Reads across the bubble that fit none of its alleles: what the sample has and
                // the graph does not. In outline, beside the reference's count
                char label[32];
                snprintf(label, sizeof(label), "?%d", sp->unexplained);
                if (byHaplotype(*sp)) snprintf(label, sizeof(label), "%s", haplotypeLabel(*sp, -1).c_str());
                const ImVec2 ts = font->CalcTextSizeA(labelSize, FLT_MAX, 0.0f, label);
                const float hw = ts.x * 0.5f + 3.0f;
                const float cx = right > 0.0f ? right + 3.0f + hw : std::clamp((x0 + x1) * 0.5f, std::max(x0, p0.x) + hw, std::max(std::max(x0, p0.x) + hw, std::min(x1, p1.x) - hw));
                if (claim(cx - hw, cx + hw)) {
                    dl->AddRectFilled(ImVec2(cx - hw, yb - supH * 0.5f), ImVec2(cx + hw, yb + supH * 0.5f), Themes::UI::u32(gwBg), 3.0f);
                    dl->AddRect(ImVec2(cx - hw, yb - supH * 0.5f), ImVec2(cx + hw, yb + supH * 0.5f), backboneCol, 3.0f);
                    dl->AddText(font, labelSize, ImVec2(cx - ts.x * 0.5f, yb - ts.y * 0.5f), Themes::UI::u32(gwInk, 0.8f), label);
                    s.items.push_back({pl.bi, -1, ImVec2(cx - hw, yb - supH * 0.5f), ImVec2(cx + hw, yb + supH * 0.5f)});
                }
            }
        }
    }

    // The paths of the bubble the dialog is on, by the numbers it lists them under, and the one
    // chosen in outline: what ties a row there to a node here
    if (shown >= 0) {
        const float bx0 = X(B[shown].pos), bx1 = std::max(X(B[shown].end()), bx0 + 2.0f);
        ImGui::GetBackgroundDrawList()->AddRectFilled(ImVec2(bx0, plot->refSpace / ms),
                                                      ImVec2(bx1, (plot->fb_height - plot->sliderSpace) / ms),
                                                      Themes::UI::u32(pal.accent, 0.08f));
        const ImU32 chosenCol = Themes::UI::u32(toBg(pal.accent, 0.25f));
        auto numberOf = [&](int a) {
            for (const auto& row : s.align.paths)
                if (row.allele == a) return row.number;
            return 0;
        };
        auto badge = [&](int a, float cx, float cy) {
            const int n = byHaplotype(s.align) ? 0 : numberOf(a);
            if (n > 0) pathBadge(dl, ImVec2(cx, cy), n, a == s.align.allele, Themes::UI::u32(gwInk), Themes::UI::u32(gwBg));
        };
        for (const auto& d : draws) {
            if (d.bi != shown) continue;
            const float y = yOf(d);
            if (d.ai == s.align.allele) {
                if (d.arc) drawAllele(d, chosenCol, 2.0f, 0, 0);
                else {
                    const float l = d.label.empty() ? d.boxL : std::min(d.boxL, labelX(d, d.labelW * 0.5f) - d.labelW * 0.5f);
                    const float r = d.label.empty() ? d.boxR : std::max(d.boxR, labelX(d, d.labelW * 0.5f) + d.labelW * 0.5f);
                    dl->AddRect(ImVec2(l - 2, y - supH * 0.5f - 1), ImVec2(r + 2, y + supH * 0.5f + 1), chosenCol, 2.0f, 0, 1.5f);
                }
            }
            badge(d.ai, d.arc ? std::max(d.boxL, p0.x + 7.0f) : std::max(d.boxL - 7.0f, p0.x + 7.0f), y);
        }
        if (bx1 >= p0.x && bx0 <= p1.x) {
            if (s.align.allele == 0)
                dl->AddRect(ImVec2(bx0 - 2, yb - supH * 0.5f - 1), ImVec2(bx1 + 2, yb + supH * 0.5f + 1), chosenCol, 2.0f, 0, 1.5f);
            badge(0, std::max(bx0 - 1.0f, p0.x + 7.0f), yb);
        }
    }

    // The alignment view's line tools, carried through this window at the same x
    {
        const ImU32 lineCol = skToU32(plot->opts.theme.lcJoins, 255);
        if (plot->opts.centre_line && plot->mode == Manager::SINGLE) {
            const float cx = X((rs + re) * 0.5);
            dl->AddLine(ImVec2(cx, p0.y), ImVec2(cx, p1.y), lineCol, 1.0f);
        }
        if (plot->selectedBasePos >= rs && plot->selectedBasePos < re && plot->selectedBaseChrom == rgn.chrom) {
            const ImU32 col = skToU32(plot->opts.theme.lcSelectedBase, 140);
            if (ppb < 4.0) {
                const float cx = X(plot->selectedBasePos + 0.5);
                dl->AddLine(ImVec2(cx, p0.y), ImVec2(cx, p1.y), col, 1.0f);
            } else {
                for (int k = 0; k < 2; ++k) {
                    const float cx = X(plot->selectedBasePos + k);
                    dl->AddLine(ImVec2(cx, p0.y), ImVec2(cx, p1.y), col, 1.0f);
                }
            }
        }
        // The line at the pointer ('line'): over the reads it is drawn down to here, and over
        // this window, up through the reads as well
        if (plot->drawLine && ImGui::IsMousePosValid(&io.MousePos) && (hovered || !io.WantCaptureMouse) &&
            io.MousePos.x >= p0.x && io.MousePos.x <= p1.x) {
            const float lw = std::max(1.0f, plot->opts.theme.lcJoins.getStrokeWidth() / ms);
            dl->AddLine(ImVec2(io.MousePos.x, p0.y), ImVec2(io.MousePos.x, p1.y), lineCol, lw);
            if (hovered)
                ImGui::GetBackgroundDrawList()->AddLine(ImVec2(io.MousePos.x, plot->refSpace / ms),
                                                        ImVec2(io.MousePos.x, (plot->fb_height - plot->sliderSpace) / ms), lineCol, lw);
        }
    }

    s.scrollMax = std::max(0.0f, (s.lanes + 1) * laneH - (midY - top));
    s.scrollMin = std::max(0.0f, (s.lanesDown + 1) * laneH - (p1.y - midY));
    drawStrip();
    if (s.job || (s.showSupport && s.supportPending > 0 && ImGui::GetTime() - s.supportSince > 0.4)) {
        const char* t = s.job ? "Reading ..." : "Counting reads ...";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 4.0f, p1.y - fontH - 2.0f), textCol, t);
    }
    dl->PopClipRect();

    // 'pangenome align': the largest allele in view that reads are on, and the first of them
    if (s.alignWanted && nReads > 0 && !s.support.empty() && s.supportPending == 0) {
        s.alignWanted = false;
        int bestB = -1, bestA = 0, bestDiff = 0;
        for (const auto& kv : s.support) {
            if (!kv.second.counted || kv.first >= (int)B.size()) continue;
            for (int a = 1; a < (int)kv.second.reads.size(); ++a) {
                const int diff = std::abs(B[kv.first].alleles[a].len - B[kv.first].refLen);
                if (kv.second.reads[a] > 0 && kv.second.identN[a] > 0 && diff > bestDiff) { bestDiff = diff; bestB = kv.first; bestA = a; }
            }
        }
        if (bestB >= 0) openAllele(plot, bestB, bestA);
    }
    if (s.stepWanted != 0 && nReads > 0 && !s.support.empty() && s.supportPending == 0) {  // 'pangenome next' and 'prev'
        const int to = stepBubble(s.stepWanted);
        s.stepWanted = 0;
        if (to >= 0) openBubble(plot, to);
    }

    // Hover and clicks: an allele or reference node, else a bar or tick of the small ones
    if (!hovered) return;
    const ImVec2 m = io.MousePos;
    int hb = -1, ha = 0;
    for (auto it = s.items.rbegin(); it != s.items.rend(); ++it) {
        if (m.x >= it->min.x && m.x <= it->max.x && m.y >= it->min.y && m.y <= it->max.y) {
            hb = it->bubble;
            ha = it->allele;
            break;
        }
    }
    if (hb < 0) {  // none under it: the nearest within a fingertip's slack
        float best = 7.0f;
        for (const Item& it : s.items) {
            const float dx = std::max({it.min.x - m.x, 0.0f, m.x - it.max.x}), dy = std::max({it.min.y - m.y, 0.0f, m.y - it.max.y});
            const float dist = std::sqrt(dx * dx + dy * dy);
            if (dist < best && m.y > stripTop + stripH + 7.0f) { best = dist; hb = it.bubble; ha = it.allele; }
        }
    }
    if (hb >= 0) {
        // Outline what the pointer is on
        for (auto it = s.items.rbegin(); it != s.items.rend(); ++it)
            if (it->bubble == hb && it->allele == ha) { dl->AddRect(it->min, it->max, accentCol, 3.0f); break; }
    }
    if (hb < 0) {
        const std::vector<Bar>* closeBy = nullptr;
        if (m.y >= stripTop - 2 && m.y <= stripTop + stripH + 2) closeBy = &bars;
        else if (m.y >= yb - 12 && m.y <= yb + 12) closeBy = &ticks;
        if (closeBy) {
            float best = std::max(3.0f, barW * 0.5f);
            for (const Bar& bar : *closeBy)
                if (std::fabs(bar.x - m.x) <= best) { best = std::fabs(bar.x - m.x); hb = bar.bubble; }
            if (hb >= 0 && closeBy == &bars) {  // the base pointed at, or the one nearest
                float off = FLT_MAX;
                for (const Part& p : partsOf(B[hb])) {
                    const float d = std::max({p.top - m.y, 0.0f, m.y - p.foot});
                    if (d < off) { off = d; ha = p.a; }
                }
            } else if (hb >= 0 && B[hb].alleles.size() == 2) ha = 1;
        }
    }
    if (hb < 0) {
        if (clicked) {  // a click off the alleles lets go of the assembly and the path chosen
            s.hap = -1;
            letGo(s.align);
        }
        return;
    }
    // The reads of those drawn as bars are counted only where one is pointed at
    const Support* there = supportOf(hb);
    if (!there && s.showSupport && nReads > 0) {
        static Support one;
        static std::string of;
        const std::string key = s.supportKey + ":" + std::to_string(bubbleKey(B[hb]));
        if (of != key) {
            of.clear();
            if (countSupport(plot, loadedReads(plot, sel), w.chrom, B[hb], Clock::now() + std::chrono::milliseconds(20), one)) of = key;
            else plot->requestUiWake(ImGui::GetTime() + 0.001);
        }
        if (of == key) there = &one;
    }
    tooltip(s, w, hb, ha, there);  // ha -1: the reads on no path
    const auto& b = B[hb];
    {   // where the bubble lies in the alignment view: a band over the reads at the same x,
        // stopping above the ideogram and the command box
        const float bx0 = X(b.pos), bx1 = std::max(X(b.end()), bx0 + 2.0f);
        ImGui::GetBackgroundDrawList()->AddRectFilled(ImVec2(bx0, plot->refSpace / ms),
                                                      ImVec2(bx1, (plot->fb_height - plot->sliderSpace) / ms),
                                                      Themes::UI::u32(pal.accent, 0.16f));
    }
    if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) {
        s.dragged = true;  // its release is not a click
        if (hb == shown && s.align.allele == noAllele) openAllele(plot, hb, ha);  // let go of by the first of the two
        const int pad = std::max(50, std::max(b.refLen, b.maxAltLen));
        execCommand(plot, "goto " + w.chrom + ":" + std::to_string(std::max(1, b.pos - pad)) + "-" + std::to_string(b.end() + pad), redraw);
    } else if (clicked) {
        if (io.KeyShift && ha > 0 && b.alleles[ha].len > b.refLen) {
            plot->toggleExpandedInsertion(rgn.chrom, b.pos);
            redraw = true;
        } else {
            // The path already chosen: let go of it
            if (hb == shown && ha == s.align.allele) letGo(s.align);
            else openAllele(plot, hb, ha);
        }
    }
}

// Sets the mark on the reads on the dialog's path and takes it off the rest (on false: off all).
// True where any changed
static bool applyMarks(Manager::GwPlot* plot, bool on) {
    AlignView& v = state().align;
    v.markedCount = 0;
    const int sel = selectedRegion(plot);
    bool any = false;
    if (on) {  // aligned together where they are not yet; looked up one at a time below
        std::vector<Fit> fit;
        fitReads(plot, loadedReads(plot, sel), v.win->bubbles[v.bi], v.chrom, fit);
    }
    for (auto& cl : plot->collections) {
        bool changed = false;
        for (auto& r : cl.readQueue) {
            bool want = false;
            if (on && r.delegate && cl.regionIdx == sel) {
                Fit f = fitRead(r, v.win->bubbles[v.bi], plot->fai, v.chrom);
                settle(f, haplotypeTag(r), dialogWeights, v.win->bubbles[v.bi]);
                want = isChosen(v, f, haplotypeTag(r));
            }
            v.markedCount += want;
            if (want != ((r.edge_type & Segs::EDGE_PATH) != 0)) {
                r.edge_type ^= Segs::EDGE_PATH;
                changed = true;
            }
        }
        if (changed) cl.resetDrawState();
        any |= changed;
    }
    return any;
}

// Reads loaded again come without their marks: called once they are in, before they are drawn
void remarkReads(Manager::GwPlot* plot) {
    const AlignView& v = state().align;
    if (v.open && v.win && !v.markedKey.empty()) applyMarks(plot, true);
    remarkVariant(plot);
}

// Marks in the alignment view the reads on the dialog's path (on false: takes the marks off)
static void markReads(Manager::GwPlot* plot, bool on, bool& redraw) {
    State& s = state();
    AlignView& v = s.align;
    const std::string key = on ? s.supportKey + ":" + std::to_string(v.bi) + ":" + std::to_string(v.allele) +
        (byHaplotype(v) ? ":" + std::to_string(v.hap[0].allele) + ":" + std::to_string(v.hap[1].allele) : "") : std::string();
    // Reads sorted or added since may have none: those marked are counted
    int there = 0;
    for (const auto& cl : plot->collections)
        for (const auto& r : cl.readQueue) there += (r.edge_type & Segs::EDGE_PATH) != 0;
    if (key == v.markedKey && there == v.markedCount) return;
    v.markedKey = key;
    if (applyMarks(plot, on)) {
        plot->imageCache.clear();
        plot->imageCacheQueue.clear();
        redraw = true;
    }
}

// The paths dialog: the paths through one bubble, each with the loaded reads on it and how much
// of each read agrees with it. A read chosen is laid against its path underneath
// The whole alignment as one bar: the path's own bases thicker than the reference either side, and
// a mark where the read differs, in its base's colour, or the insertion colour, or a gap. A click
// brings that part into the rows below
static void alignOverview(Manager::GwPlot* plot, AlignView& v) {
    const int L = (int)v.rowAllele.size();
    if (L == 0) return;
    const Themes::UI::Palette& pl = Themes::UI::palette();
    const auto& th = plot->opts.theme;
    const float w = std::max(40.0f, ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ScrollbarSize), h = 16.0f;
    const ImVec2 p = ImGui::GetCursorScreenPos();
    ImGui::InvisibleButton("##align_overview", ImVec2(w, h));
    if (ImGui::IsItemActive()) v.scrollTo = std::clamp((int)((ImGui::GetIO().MousePos.x - p.x) / w * L), 0, L - 1);
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
        ImGui::SetTooltip("Where the read differs from the path. The thick part is the path's own\nbases, with the reference either side. Click to see the bases there");
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const float cy = p.y + h * 0.5f, s = w / (float)L;
    int own0 = -1, own1 = -1;
    for (int c = 0; c < L; ++c)
        if (v.inAllele[c]) { if (own0 < 0) own0 = c; own1 = c + 1; }
    const ImU32 bar = Themes::UI::u32(pl.textMuted, 0.35f);
    dl->AddRectFilled(ImVec2(p.x, cy - 1.0f), ImVec2(p.x + w, cy + 1.0f), bar);
    if (own0 >= 0) dl->AddRectFilled(ImVec2(p.x + own0 * s, cy - 5.0f), ImVec2(p.x + own1 * s, cy + 5.0f), bar, 1.0f);
    for (int c = 0; c < L;) {
        const char x = v.rowAllele[c], y = v.rowRead[c];
        if (x == y) { ++c; continue; }
        int e = c + 1;  // a gap is one mark, as long as it is
        if (x == '-') while (e < L && v.rowAllele[e] == '-') ++e;
        else if (y == '-') while (e < L && v.rowRead[e] == '-') ++e;
        const ImU32 col = x == '-' ? skToU32(th.fcIns, 255) : y == '-' ? Themes::UI::u32(pl.text)
                        : skToU32(y == 'A' ? th.fcA : y == 'C' ? th.fcC : y == 'G' ? th.fcG : y == 'T' ? th.fcT : th.fcN, 255);
        const float x0 = p.x + c * s, x1 = std::max(p.x + e * s, x0 + 1.5f);
        if (y == '-') dl->AddRectFilled(ImVec2(x0, cy - 1.0f), ImVec2(x1, cy + 1.0f), col);
        else dl->AddRectFilled(ImVec2(x0, cy - 7.0f), ImVec2(x1, cy + 7.0f), col);
        c = e;
    }
}

// Begins the window that goes with this one, in the right-hand dock with Tools and the rest, or
// floating. Put (place) beside position at of the region in view, not over it: on the other half
// of the view, above the plot. sideWindowEnd goes with it, whatever this returns
static bool sideWindow(Manager::GwPlot* plot, const char* name, bool* open, bool& place, double at) {
    static bool wasDocked = false;
    const State& s = state();
    const float dockW = (plot->fb_width - plot->drawingWidth()) / plot->monitorScale;
    const bool docked = plot->pangenomePathsDocked && dockW > 0;
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing;
    if (docked) {
        static bool widened = false;  // the dock as Tools has it is too narrow for the list; once, then it is the user's
        if (!wasDocked && !widened) {
            widened = true;
            plot->labelTableWidth = std::max(plot->labelTableWidth, std::min(470.0f, ImGui::GetIO().DisplaySize.x * 0.4f));
        }
        const DockSlotRect slot = dockSlot(plot, DockPangenome);
        ImGui::SetNextWindowPos(ImVec2(ImGui::GetIO().DisplaySize.x - dockW, slot.y), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(dockW, slot.h), ImGuiCond_Always);
        flags |= ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize;
        place = false;
    } else if (wasDocked) {
        place = true;
    }
    wasDocked = docked;
    if (place) {
        place = false;
        const int sel = selectedRegion(plot);
        const ImVec2 disp = ImGui::GetIO().DisplaySize;
        const float ms = plot->monitorScale > 0 ? plot->monitorScale : 1.0f;
        const float top = plot->refSpace / ms + 8.0f, w = std::min(620.0f, disp.x - 16.0f);
        const float graphTop = (rowsShown(plot) ? s.rows.min.y : s.canvasMin.y) - ImGui::GetFrameHeight() * 2.5f;
        const float h = std::clamp(graphTop - top - 8.0f, 240.0f, std::max(240.0f, disp.y - top - 40.0f));
        float mid = disp.x * 0.5f;
        if (plot->mode == Manager::SINGLE && sel < (int)plot->regions.size()) {
            const Utils::Region& r = plot->regions[sel];
            if (r.end > r.start) mid = (plot->regionLeft(sel) + plot->regionW(sel) * (float)((at - r.start) / (double)(r.end - r.start))) / ms;
        }
        ImGui::SetNextWindowPos(ImVec2(mid < disp.x * 0.5f ? disp.x - w - 12.0f : 12.0f, top));
        ImGui::SetNextWindowSize(ImVec2(w, std::min(h, 460.0f)));
    }
    if (docked) {
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
    } else {
        ImGui::SetNextWindowSizeConstraints(ImVec2(std::min(420.0f, ImGui::GetIO().DisplaySize.x), 220), ImGui::GetIO().DisplaySize);
    }
    pushDockTitleColors();
    const bool visible = Themes::UI::begin(name, open, flags);
    ImGui::PopStyleColor(3);
    if (docked) ImGui::PopStyleVar(2);
    plot->pangenomePathsCollapsed = ImGui::IsWindowCollapsed();
    drawDockTitleButton(plot->pangenomePathsDocked, 0);
    if (visible && docked) drawDockResizeHandle(plot, dockW);
    return visible;
}

static void drawAlignWindow(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    AlignView& v = s.align;
    if (!v.open || !v.win) {
        if (v.win) markReads(plot, false, redraw);
        v.win.reset();
        return;
    }
    const Pangenome::Bubble& b = v.win->bubbles[v.bi];
    const Themes::UI::Palette& pl = Themes::UI::palette();
    if (v.pathsKey != s.supportKey) {
        // While its reads are being counted the list there is stays, so nothing waits for them
        const auto it = s.showSupport && !v.paths.empty() ? s.support.find(shownBubble()) : s.support.end();
        if (it == s.support.end() || !it->second.stale) {
            v.pathsKey = s.supportKey;
            listPaths(plot);
        }
    }
    const bool haps = byHaplotype(v);
    if (!haps && v.allele == untagged) letGo(v);  // every path shown: there is no such row
    if (!plot->regions.empty() && plot->regions[selectedRegion(plot)].chrom != v.chrom) {
        v.open = false;  // the view has gone to another chromosome
        markReads(plot, false, redraw);
        return;
    }
    // A read clicked in the alignment view while the dialog is open becomes the one chosen
    const std::string clicked = clickedRead(plot);
    bool scrollToRead = false;
    if (clicked != v.lastClicked) {
        v.lastClicked = clicked;
        scrollToRead = setAlignRead(plot, clicked);
    }
    const int sel = selectedRegion(plot);
    const bool canSort = plot->mode == Manager::SINGLE && sel < (int)plot->regions.size();
    const bool bySite = canSort && s.sortSite && Utils::sortGroup(plot->regions[sel].sortOption) == Utils::SortType::PANGENOME;
    // Reads sorted by the paths of the bubble before: by those of this one instead
    if (bySite && s.sortBubble != bubbleKey(b) && !v.paths.empty() && v.paths[0].number > 0) {
        s.sortBubble = bubbleKey(b);
        s.sortSiteNext = true;
        execCommand(plot, "sort pangenome", redraw);
    }
    if (sideWindow(plot, "Pangenome paths###pangenome_paths", &v.open, v.place, b.pos + b.refLen * 0.5)) {
        const float fh = ImGui::GetFrameHeight();
        // Along the bubbles in view where some read leaves the reference
        const int prev = stepBubble(-1), next = stepBubble(1);
        int go = -1;
        Themes::UI::pushIconButtonStyle();
        ImGui::BeginDisabled(prev < 0);
        if (ImGui::ArrowButton("##prev_bubble", ImGuiDir_Left)) go = prev;
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip(prev < 0 ? "No site before this one in view has reads off the reference" : "The site before, of those in view with reads off the reference");
        ImGui::SameLine(0, 2.0f);
        ImGui::BeginDisabled(next < 0);
        if (ImGui::ArrowButton("##next_bubble", ImGuiDir_Right)) go = next;
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip(next < 0 ? "No site after this one in view has reads off the reference" : "The next site in view with reads off the reference");
        Themes::UI::popIconButtonStyle();
        ImGui::SameLine();
        ImGui::AlignTextToFramePadding();
        ImGui::Text("%s:%s", v.chrom.c_str(), Utils::formatNum(b.pos + 1).c_str());
        ImGui::SameLine();
        const int zoomPad = std::max(50, std::max(b.refLen, b.maxAltLen));
        if (ImGui::Button("Zoom to it"))
            execCommand(plot, "goto " + v.chrom + ":" + std::to_string(std::max(1, b.pos - zoomPad)) + "-" + std::to_string(b.end() + zoomPad), redraw);
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Bring this site to fill the view ('undo' goes back)");
        if (canSort) {
            // The reads in the alignment view in the groups listed here, in this order
            bool sorted = haps ? Utils::sortGroup(plot->regions[sel].sortOption) == Utils::SortType::HP : bySite && s.sortBubble == bubbleKey(b);
            const char* label = haps ? "Sort reads by haplotype" : "Sort reads by these paths";
            const float x = ImGui::GetContentRegionMax().x - ImGui::CalcTextSize(label).x - fh - ImGui::GetStyle().ItemInnerSpacing.x;
            ImGui::SameLine();
            if (x > ImGui::GetCursorPosX()) ImGui::SetCursorPosX(x);
            else ImGui::NewLine();
            if (ImGui::Checkbox(label, &sorted)) {
                s.sortSiteNext = sorted && !haps;
                execCommand(plot, !sorted ? "sort none" : haps ? "sort hap" : "sort pangenome", redraw);
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort) && haps)
                ImGui::SetTooltip("Group the reads in the alignment view by their HP tag, as in this\nlist ('sort hap')");
            else if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("Group the reads in the alignment view by the path they are on here,\nas numbered in this list. 'Sort reads' in the Pangenome window groups\nthem by all the bubbles in view instead");
        }
        const bool showRead = !v.qname.empty();
        const float listH = showRead ? std::max(120.0f, ImGui::GetContentRegionAvail().y * 0.55f) : 0.0f;
        int hiddenEmpty = 0, total = (int)v.unlike.size();
        for (const PathRow& row : v.paths) total += (int)row.reads.size();
        const bool manyReads = total > 24;  // listed only under the paths opened
        int choosePath = INT_MIN;
        std::string chooseRead;
        const bool hpCols = v.phased && !haps;  // by haplotype, those are the rows
        const int cols = hpCols ? 6 : 4, idCol = cols - 1;
        const bool narrow = ImGui::GetContentRegionAvail().x < 400.0f;  // as in a slim dock
        ImGui::PushID((int)(bubbleKey(b) & 0x7fffffff));  // which paths are open is kept per bubble
        if (ImGui::BeginTable(haps ? "##haplotype_paths" : "##paths", cols, ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_BordersInnerH | ImGuiTableFlags_ScrollY, ImVec2(0, listH))) {
            ImGui::TableSetupScrollFreeze(0, 2);
            ImGui::TableSetupColumn("Path", 0, 3.6f);
            ImGui::TableSetupColumn(narrow ? "Asm." : "Assemblies", 0, narrow ? 0.8f : 1.35f);
            ImGui::TableSetupColumn("Reads", 0, haps ? (narrow ? 1.1f : 1.3f) : manyReads && !narrow ? 1.1f : 0.8f);
            if (hpCols) {
                ImGui::TableSetupColumn("HP 1", 0, 0.7f);
                ImGui::TableSetupColumn("HP 2", 0, 0.7f);
            }
            ImGui::TableSetupColumn("Identity", 0, 1.3f);
            // Over the columns, whose numbers they are: the graph's assemblies come in twos as the
            // sample's HP 1 and HP 2 do, and the one says nothing of the other
            ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
            auto across = [&](ImVec2 at, const char* text) {  // text that runs on over the columns after its own
                const ImRect in = ImGui::GetCurrentWindow()->ClipRect;
                ImGui::PushClipRect(ImVec2(at.x, in.Min.y), ImVec2(at.x + ImGui::CalcTextSize(text).x + 1.0f, in.Max.y), false);
                ImGui::GetWindowDrawList()->AddText(at, Themes::UI::u32(pl.textMuted), text);
                ImGui::PopClipRect();
            };
            auto group = [&](int col, const char* text) {
                ImGui::TableSetColumnIndex(col);
                const ImVec2 at = ImGui::GetCursorScreenPos();
                ImGui::Dummy(ImVec2(1.0f, ImGui::GetTextLineHeight()));
                across(at, text);
            };
            group(1, "Pangenome");
            group(2, "Your reads");
            ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
            auto header = [&](int col, const char* tip) {
                ImGui::TableSetColumnIndex(col);
                ImGui::TableHeader(ImGui::TableGetColumnName(col));
                if (tip && ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", tip);
            };
            header(0, nullptr);
            header(1, "How many of the assemblies in the pangenome take this path. Each person\nin it gave two, one for each copy of their chromosomes");
            header(2, haps ? "Of the loaded reads with this HP tag, those that are on this path"
                           : "The loaded reads that are on this path. One that fits several about as well\nis put on the one with the most reads, and says so beside its name");
            if (hpCols) {
                header(3, "Of those reads, the ones your BAM tags HP:1: one copy of the sample's own\nchromosome. Not to do with the assemblies");
                header(4, "Of those reads, the ones your BAM tags HP:2: the sample's other copy");
            }
            header(idCol, "The share of bases the reads and the path agree at");
            auto count = [](int n) {
                if (n > 0) ImGui::Text("%d", n);
                else ImGui::TextDisabled("-");
            };
            auto readCount = [&](int n) {  // at high coverage, the share as well
                count(n);
                if (n > 0 && manyReads && !narrow) {
                    ImGui::SameLine(0, 5.0f);
                    ImGui::TextDisabled(n * 200 < total ? "<1%%" : "%d%%", (int)std::lround(100.0 * n / total));
                }
            };
            // The first column of a path's row: an arrow for its reads, its number, what it is
            // tag: the haplotype whose path it is, where they are listed so
            auto pathCell = [&](int a, int number, const std::string& title, bool hasReads, const char* tag = nullptr, const char* tip = nullptr) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                if (hasReads && tag) {
                    ImGui::SetNextItemOpen(a == v.allele, ImGuiCond_Once);
                } else if (hasReads) {
                    if (manyReads && a == v.allele) ImGui::SetNextItemOpen(true, ImGuiCond_Appearing);
                    ImGui::SetNextItemOpen(!manyReads || a == v.allele, ImGuiCond_Once);
                }
                const bool open = ImGui::TreeNodeEx(("##path" + std::to_string(a)).c_str(),
                    ImGuiTreeNodeFlags_SpanAllColumns | ImGuiTreeNodeFlags_AllowOverlap | ImGuiTreeNodeFlags_OpenOnArrow | ImGuiTreeNodeFlags_NoTreePushOnOpen |
                    (hasReads ? 0 : ImGuiTreeNodeFlags_Leaf) | (a == v.allele && v.qname.empty() ? ImGuiTreeNodeFlags_Selected : 0));
                if (ImGui::IsItemClicked() && !ImGui::IsItemToggledOpen()) choosePath = a;
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal) && ImGui::TableGetHoveredColumn() == 0)
                    ImGui::SetTooltip("%s%s%s", tip ? tip : "", tip ? "\n" : "", a == v.allele && v.qname.empty() ? "Click again to let go of this path" : "Click to outline its reads in the alignment view");
                ImGui::SameLine(0, 0);
                const ImVec2 at = ImGui::GetCursorScreenPos();
                if (number > 0) pathBadge(ImGui::GetWindowDrawList(), ImVec2(at.x + 7.0f, at.y + ImGui::GetTextLineHeight() * 0.5f), number, a == v.allele, Themes::UI::u32(pl.text), Themes::UI::u32(pl.panel));
                if (!haps) ImGui::SetCursorPosX(ImGui::GetCursorPosX() + 20.0f);
                if (tag) {
                    const float x = ImGui::GetCursorPosX();
                    ImGui::TextUnformatted(tag);
                    if (title.empty()) return open && hasReads;
                    ImGui::SameLine(0, 0);
                    ImGui::SetCursorPosX(std::max(x + ImGui::CalcTextSize("HP 2").x, ImGui::GetCursorPosX()) + 12.0f);
                }
                if (hasReads || a == 0) ImGui::TextUnformatted(title.c_str());
                else ImGui::TextDisabled("%s", title.c_str());
                return open && hasReads;
            };
            // Reads under a haplotype say so where they are not on its path (note)
            auto readRow = [&](const PathRead& pr, bool unlike, const std::string& note = std::string()) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::Indent(38.0f);
                // The end of the name tells reads apart, so it is the start that gives way
                std::string shortName = pr.qname;
                const float room = ImGui::GetContentRegionAvail().x;
                if (ImGui::CalcTextSize(shortName.c_str()).x > room) {
                    size_t from = 1;
                    while (from + 4 < pr.qname.size() && ImGui::CalcTextSize(("…" + pr.qname.substr(from)).c_str()).x > room) ++from;
                    shortName = "…" + pr.qname.substr(from);
                }
                const bool chosen = pr.qname == v.qname;
                ImGui::PushStyleColor(ImGuiCol_Text, pl.textMuted);
                if (ImGui::Selectable((shortName + "##read" + pr.qname).c_str(), chosen, ImGuiSelectableFlags_SpanAllColumns | ImGuiSelectableFlags_AllowOverlap) && !pr.clipped)
                    chooseRead = pr.qname;
                ImGui::PopStyleColor();
                if (chosen && scrollToRead) ImGui::SetScrollHereY(0.5f);
                ImGui::Unindent(38.0f);
                if (!note.empty()) {
                    ImGui::TableSetColumnIndex(1);
                    across(ImGui::GetCursorScreenPos(), note.c_str());
                } else if (pr.closest >= 0 && !haps) {  // put here by where the other reads are: the path it is closest to
                    const bool hovered = ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort);
                    int number = 0;
                    for (const auto& o : v.paths)
                        if (o.allele == pr.closest) number = o.number;
                    const std::string other = number > 0 ? "path " + std::to_string(number) : pr.closest == 0 ? "the reference" : "another";
                    if (hovered) {
                        const std::string full = (number > 0 || pr.closest == 0 ? other : "another path") + " (" + alleleTitle(b, pr.closest) + ")";
                        if (pr.over > 0) ImGui::SetTooltip("%s closer to %s, no more than errors in the\nread could account for. More reads are on this path, so it is put here", bases(pr.over).c_str(), full.c_str());
                        else ImGui::SetTooltip("Fits %s just as well.\nMore reads are on this path, so it is put here", full.c_str());
                    }
                    ImGui::TableSetColumnIndex(1);
                    across(ImGui::GetCursorScreenPos(), ((narrow ? "or " : "also fits ") + other).c_str());
                }
                if (hpCols && (pr.hp == 1 || pr.hp == 2)) {
                    ImGui::TableSetColumnIndex(2 + pr.hp);
                    const ImVec2 at = ImGui::GetCursorScreenPos();
                    ImGui::GetWindowDrawList()->AddCircleFilled(ImVec2(at.x + 4.0f, at.y + ImGui::GetTextLineHeight() * 0.5f), 2.5f, Themes::UI::u32(pl.textMuted));
                }
                ImGui::TableSetColumnIndex(idCol);
                if (unlike) ImGui::TextDisabled("%s", bases(pr.length).c_str());
                else if (pr.clipped) ImGui::TextDisabled("clipped");
                else if (pr.identity < 0.0f) ImGui::TextDisabled("by length");
                else ImGui::TextDisabled("%.1f%%", 100.0f * pr.identity);
            };
            // Under a path, no more reads than can be looked through, until more are asked for; the
            // one chosen is always among them
            auto readRows = [&](const std::vector<PathRead>& reads, bool unlike, const std::function<std::string(const PathRead&)>& note = nullptr) {
                const int n = std::min((int)reads.size(), v.listMax);
                for (int k = 0; k < (int)reads.size(); ++k)
                    if (k < n || reads[(size_t)k].qname == v.qname)
                        readRow(reads[(size_t)k], unlike || (haps && reads[(size_t)k].allele < 0), note ? note(reads[(size_t)k]) : std::string());
                if (n == (int)reads.size()) return;
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::Indent(38.0f);
                ImGui::PushID(&reads);
                const ImVec2 at = ImGui::GetCursorScreenPos();
                if (ImGui::Selectable("##more", false, ImGuiSelectableFlags_SpanAllColumns)) v.listMax *= 4;
                across(at, ("Show more, " + std::to_string(reads.size() - (size_t)n) + " are not listed").c_str());
                ImGui::PopID();
                ImGui::Unindent(38.0f);
            };
            bool unlikeListed = v.unlike.empty();
            auto unlikeRows = [&]() {  // what the reads have here and the graph does not
                if (unlikeListed) return;
                unlikeListed = true;
                int h1 = 0, h2 = 0;
                for (const auto& pr : v.unlike) { h1 += pr.hp == 1; h2 += pr.hp == 2; }
                const bool open = pathCell(-1, 0, "Not in the pangenome", true);
                ImGui::TableSetColumnIndex(2);
                readCount((int)v.unlike.size());
                if (hpCols) {
                    ImGui::TableNextColumn(); count(h1);
                    ImGui::TableNextColumn(); count(h2);
                }
                ImGui::TableSetColumnIndex(idCol);
                const int least = v.unlike.front().length, most = v.unlike.back().length;
                ImGui::TextUnformatted(((most > least ? std::to_string(least) + "-" : "") + bases(most)).c_str());
                if (open) readRows(v.unlike, true);
            };
            auto assembliesCell = [&](int a) {
                ImGui::TableNextColumn();
                // The assemblies that take it: listed on a click, and one chosen is drawn in the graph
                ImGui::PushID(a);
                if (b.alleles[a].count > 0 && s.source) {
                    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(4.0f, 0.0f));
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);
                    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
                    ImGui::SetCursorPosX(ImGui::GetCursorPosX() - 4.0f);
                    if (ImGui::Button((std::to_string(b.alleles[a].count) + (narrow ? "" : " of " + std::to_string(b.called)) + "##haps").c_str())) ImGui::OpenPopup("##haplotypes");
                    ImGui::PopStyleColor();
                    ImGui::PopStyleVar(2);
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Click for the assemblies on this path");
                } else {
                    if (narrow) ImGui::TextDisabled("%d", b.alleles[a].count);
                    else ImGui::TextDisabled("%d of %d", b.alleles[a].count, b.called);
                }
                if (ImGui::BeginPopup("##haplotypes")) {
                    ImGui::TextDisabled("Draw one through the graph");
                    if (s.hap >= 0 && ImGui::Selectable("None")) s.hap = -1;
                    ImGui::BeginChild("##hap_list", ImVec2(180.0f, std::min(10, b.alleles[a].count) * ImGui::GetTextLineHeightWithSpacing() + 4.0f));
                    for (size_t h = 0; h < b.gt.size() && h < s.source->haplotypes.size(); ++h)
                        if (b.gt[h] == a && ImGui::Selectable(s.source->haplotypes[h].c_str(), s.hap == (int)h)) {
                            s.hap = s.hap == (int)h ? -1 : (int)h;
                            ImGui::CloseCurrentPopup();
                        }
                    ImGui::EndChild();
                    ImGui::EndPopup();
                }
                ImGui::PopID();
            };
            const auto titleOf = [&](int a) { return a < 0 ? std::string("Not in the pangenome") : narrow && a == 0 && b.refLen > 0 ? "Ref, " + bases(b.refLen) : pathTitle(b, a); };
            // One row for each haplotype, or for both where they take the same path, then the
            // reads with no tag. A row's reads are all of its haplotype's, those off the path last
            auto share = [&](int on, int of) {
                if (narrow) ImGui::Text("%d/%d", on, of);
                else ImGui::Text("%d of %d", on, of);
            };
            auto lengthsOf = [&](const std::vector<PathRead>& reads) {
                int least = INT_MAX, most = 0;
                for (const PathRead& pr : reads)
                    if (pr.allele < 0) { least = std::min(least, pr.length); most = std::max(most, pr.length); }
                return (most > least ? std::to_string(least) + "-" : "") + bases(most);
            };
            auto haplotypeRow = [&](bool one, bool two) {
                const Haplotype& h = v.hap[one ? 0 : 1];
                const char* tag = one && two ? "HP 1 + 2" : one ? "HP 1" : "HP 2";
                ImGui::PushID(tag);
                if (h.of == 0) {
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::SetCursorPosX(ImGui::GetCursorPosX() + ImGui::GetTreeNodeToLabelSpacing());
                    ImGui::TextDisabled("%s   no reads across it", tag);
                    ImGui::PopID();
                    return;
                }
                std::vector<PathRead> both;
                if (one && two) {
                    both = v.hapReads[1];
                    both.insert(both.end(), v.hapReads[2].begin(), v.hapReads[2].end());
                    std::stable_sort(both.begin(), both.end(), [&](const PathRead& x, const PathRead& y) { return (x.allele == h.allele) > (y.allele == h.allele); });
                }
                const std::vector<PathRead>& reads = one && two ? both : v.hapReads[one ? 1 : 2];
                const int on = (one ? v.hap[0].on : 0) + (two ? v.hap[1].on : 0);
                const bool open = pathCell(h.allele, 0, titleOf(h.allele), true, tag, one && two ? "Most reads of both haplotypes are on this path" : "The path most reads of this haplotype are on");
                if (h.allele >= 0) assembliesCell(h.allele);
                ImGui::TableSetColumnIndex(2);
                share(on, (int)reads.size());
                ImGui::TableSetColumnIndex(idCol);
                float sum = 0.0f;
                int n = 0;
                for (const PathRead& pr : reads)
                    if (pr.allele == h.allele && pr.identity >= 0.0f) { sum += pr.identity; ++n; }
                if (h.allele < 0) ImGui::TextUnformatted(lengthsOf(reads).c_str());
                else if (n > 0) ImGui::Text("%.1f%%", 100.0f * sum / (float)n);
                // A good share of the reads are on another path as well
                for (int k = one ? 0 : 1; k < (two ? 2 : 1); ++k) {
                    const Haplotype& x = v.hap[k];
                    if (x.second == -2) continue;
                    ImGui::PushID(k);
                    const Haplotype& other = v.hap[1 - k];
                    const std::string title = "Also " + (x.second == other.allele && !(one && two) ? std::string(k == 0 ? "HP 2" : "HP 1") + "'s path" : titleOf(x.second));
                    ImGui::Indent(30.0f);
                    pathCell(x.second, 0, title, false, nullptr, (std::string("A good share of the HP ") + (k == 0 ? "1" : "2") + " reads are on this path: slips in a repeat, reads\nput on the wrong haplotype, or a variant in some of the cells").c_str());
                    ImGui::Unindent(30.0f);
                    if (x.second >= 0) assembliesCell(x.second);
                    ImGui::TableSetColumnIndex(2);
                    share(x.secondOn, x.of);
                    ImGui::PopID();
                }
                if (open)
                    readRows(reads, false, [&](const PathRead& pr) {
                        if (pr.allele == v.hap[pr.hp - 1].allele) return std::string();
                        if (pr.allele < 0) return std::string("not in the pangenome");
                        if (pr.allele == v.hap[2 - pr.hp].allele) return std::string(pr.hp == 1 ? "on HP 2's path" : "on HP 1's path");
                        return "on " + pathTitle(b, pr.allele); });
                ImGui::PopID();
            };
            if (haps) {
                const bool same = v.hap[0].allele == v.hap[1].allele;
                haplotypeRow(true, same);
                if (!same) haplotypeRow(false, true);
                // Another path, chosen in the graph
                const int a = v.allele;
                if (a >= -1 && a != v.hap[0].allele && a != v.hap[1].allele && a != v.hap[0].second && a != v.hap[1].second) {
                    int n = 0;
                    for (const auto& reads : v.hapReads)
                        for (const PathRead& pr : reads) n += pr.allele == a;
                    ImGui::PushID("other");
                    pathCell(a, 0, titleOf(a), false);
                    if (a >= 0) assembliesCell(a);
                    ImGui::TableSetColumnIndex(2);
                    count(n);
                    ImGui::PopID();
                }
                if (!v.hapReads[0].empty()) {
                    const bool open = pathCell(untagged, 0, "", true, "Unassigned", "Reads with no HP tag, by the haplotype whose path they fit best");
                    ImGui::TableSetColumnIndex(2);
                    ImGui::Text("%d", (int)v.hapReads[0].size());
                    if (open)
                        readRows(v.hapReads[0], false, [&](const PathRead& pr) {
                            if (pr.fits > 0) return std::string(pr.fits == 1 ? "fits HP 1" : "fits HP 2");
                            if (pr.fits == 0) return std::string("fits either");
                            if (pr.allele < 0) return std::string("not in the pangenome");
                            if (same && pr.allele == v.hap[0].allele) return std::string("fits both");
                            return "on " + pathTitle(b, pr.allele); });
                }
            } else {
            for (const PathRow& row : v.paths) {
                const int a = row.allele;
                if (row.number == 0) unlikeRows();
                if (row.number == 0 && a != 0 && a != v.allele && !v.showEmpty) { ++hiddenEmpty; continue; }
                const bool open = pathCell(a, row.number, titleOf(a), !row.reads.empty());
                assembliesCell(a);
                ImGui::TableNextColumn();
                readCount((int)row.reads.size());
                if (hpCols) {
                    ImGui::TableNextColumn(); count(row.hp1);
                    ImGui::TableNextColumn(); count(row.hp2);
                }
                ImGui::TableNextColumn();
                if (row.identity >= 0.0f) ImGui::Text("%.1f%%", 100.0f * row.identity);
                if (open) readRows(row.reads, false);
            }
            unlikeRows();
            }
            if (!haps && (hiddenEmpty > 0 || v.showEmpty)) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                const std::string label = v.showEmpty ? std::string("Hide the paths without reads") : "Show " + std::to_string(hiddenEmpty) + (hiddenEmpty == 1 ? " path" : " paths") + " without reads";
                const ImVec2 at = ImGui::GetCursorScreenPos();
                if (ImGui::Selectable("##empty", false, ImGuiSelectableFlags_SpanAllColumns)) v.showEmpty = !v.showEmpty;
                across(at, label.c_str());
            }
            if (v.phased) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                const ImVec2 at = ImGui::GetCursorScreenPos();
                if (ImGui::Selectable("##all_paths", false, ImGuiSelectableFlags_SpanAllColumns)) s.allPaths = !s.allPaths;
                across(at, haps ? "Show all paths" : "Show one path for each haplotype");
            }
            ImGui::EndTable();
        }
        ImGui::PopID();
        if (choosePath != INT_MIN) {
            const bool again = choosePath == v.allele && v.qname.empty();
            letGo(v);
            if (!again) v.allele = choosePath;
        }
        if (!chooseRead.empty()) {
            if (chooseRead == v.qname) choosePath = v.allele, letGo(v), v.allele = choosePath;  // back to its path
            else setAlignRead(plot, chooseRead);
        }
        if (go >= 0) {
            openBubble(plot, go);  // drawn from the next frame on
        } else if (v.qname.empty()) {
        } else if (!v.note.empty()) {
            ImGui::TextDisabled("%s", v.note.c_str());
        } else {
            int number = 0;
            for (const auto& row : v.paths)
                if (row.allele == v.against) number = row.number;
            const bool h1 = haps && v.against == v.hap[0].allele, h2 = haps && v.against == v.hap[1].allele;
            const std::string against = h1 || h2 ? std::string(h1 && h2 ? "the path of HP 1 and HP 2" : h1 ? "the path of HP 1" : "the path of HP 2")
                                      : (v.allele < 0 ? "the closest, " : "") + (number > 0 && !haps ? "path " + std::to_string(number) : alleleTitle(b, v.against));
            ImGui::Text("Read against %s", against.c_str());
            ImGui::SameLine();
            ImGui::TextDisabled("%d mismatched, %d inserted, %d deleted", v.mismatches, v.insertedBases, v.deletedBases);
            alignOverview(plot, v);
            ImGui::BeginChild("##align_rows", ImVec2(0, 0));
            ImDrawList* dl = ImGui::GetWindowDrawList();
            ImFont* font = ImGui::GetFont();
            const float fs = ImGui::GetFontSize(), cw = std::ceil(ImGui::CalcTextSize("M").x) + 1.0f, lh = fs + 2.0f;
            const float gutter = ImGui::CalcTextSize("path 000000 ").x;
            const int perRow = std::max(20, (int)((ImGui::GetContentRegionAvail().x - gutter - 4.0f) / cw) / 10 * 10);
            const int L = (int)v.rowAllele.size(), rows = (L + perRow - 1) / perRow;
            const float blockH = lh * 3.0f + 10.0f;
            std::vector<int> usedA((size_t)rows + 1, 0), usedR((size_t)rows + 1, 0);  // bases before each row
            for (int c = 0; c < L; ++c) {
                const int row = c / perRow + 1;
                usedA[row] += v.rowAllele[c] != '-';
                usedR[row] += v.rowRead[c] != '-';
            }
            for (int r = 1; r <= rows; ++r) { usedA[r] += usedA[r - 1]; usedR[r] += usedR[r - 1]; }
            auto baseCol = [&](char c) -> ImU32 {
                const auto& th = plot->opts.theme;
                return c == 'A' ? skToU32(th.fcA, 255) : c == 'C' ? skToU32(th.fcC, 255) : c == 'G' ? skToU32(th.fcG, 255)
                     : c == 'T' ? skToU32(th.fcT, 255) : Themes::UI::u32(pl.text);
            };
            const ImU32 quiet = Themes::UI::u32(pl.textMuted), ink = Themes::UI::u32(pl.text);
            if (v.scrollTo >= 0) {
                ImGui::SetScrollY(std::max(0.0f, (float)(v.scrollTo / perRow) * (blockH + ImGui::GetStyle().ItemSpacing.y) - blockH));
                v.scrollTo = -1;
            }
            ImGuiListClipper clip;
            clip.Begin(rows, blockH + ImGui::GetStyle().ItemSpacing.y);
            while (clip.Step())
                for (int row = clip.DisplayStart; row < clip.DisplayEnd; ++row) {
                    const ImVec2 p = ImGui::GetCursorScreenPos();
                    ImGui::Dummy(ImVec2(gutter + perRow * cw, blockH));
                    char label[32];
                    snprintf(label, sizeof(label), "path %d", usedA[row] + 1);
                    dl->AddText(ImVec2(p.x, p.y + 4.0f), quiet, label);
                    snprintf(label, sizeof(label), "read %d", usedR[row] + 1);
                    dl->AddText(ImVec2(p.x, p.y + 4.0f + lh * 2.0f), quiet, label);
                    for (int k = 0; k < perRow && row * perRow + k < L; ++k) {
                        const int c = row * perRow + k;
                        const char x = v.rowAllele[c], y = v.rowRead[c];
                        const float cx = p.x + gutter + k * cw;
                        const bool same = x == y;
                        if (v.inAllele[c]) dl->AddLine(ImVec2(cx, p.y + 1.5f), ImVec2(cx + cw, p.y + 1.5f), ink, 2.0f);
                        if (!same) dl->AddRectFilled(ImVec2(cx, p.y + 4.0f), ImVec2(cx + cw, p.y + 4.0f + lh * 3.0f), Themes::UI::u32(pl.text, 0.08f));
                        const char sx[2] = {x, 0}, sy[2] = {y, 0};
                        const float ox = (cw - font->CalcTextSizeA(fs, FLT_MAX, 0.0f, sx).x) * 0.5f, oy = (cw - font->CalcTextSizeA(fs, FLT_MAX, 0.0f, sy).x) * 0.5f;
                        dl->AddText(ImVec2(cx + ox, p.y + 4.0f), same ? quiet : x == '-' ? ink : baseCol(x), sx);
                        if (same) dl->AddLine(ImVec2(cx + cw * 0.5f, p.y + 4.0f + lh + 3.0f), ImVec2(cx + cw * 0.5f, p.y + 4.0f + lh * 2.0f - 3.0f), quiet, 1.0f);
                        dl->AddText(ImVec2(cx + oy, p.y + 4.0f + lh * 2.0f), same ? quiet : y == '-' ? ink : baseCol(y), sy);
                    }
                }
            ImGui::EndChild();
        }
    }
    ImGui::End();
    markReads(plot, v.open && v.allele != noAllele, redraw);
}

}  // namespace PangenomeView

namespace PangenomeView {

// What the haplotypes are compared with, and how to compare them with something else
static void pangenomeInfo() {
    State& s = state();
    const float wrap = ImGui::GetCursorPosX() + 470.0f;
    ImGui::TextDisabled("Pangenome");
    if (s.path.empty()) {
        ImGui::TextUnformatted("None is published for this genome");
    } else {
        ImGui::TextUnformatted(s.name.c_str());
        // A long address is broken anywhere: it has no spaces
        ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
        for (size_t at = 0; at < s.path.size();) {
            size_t n = 1;
            while (at + n < s.path.size() && ImGui::CalcTextSize(s.path.c_str() + at, s.path.c_str() + at + n + 1).x < 470.0f) ++n;
            ImGui::TextUnformatted(s.path.c_str() + at, s.path.c_str() + at + n);
            at += n;
        }
        if (s.source && !s.source->haplotypes.empty()) {
            const int n = s.haplotypes.empty() ? (int)s.source->haplotypes.size() : (int)s.haplotypes.size();  // those with data here
            ImGui::Text("%s %s, of %s samples%s", Utils::formatNum(n).c_str(), s.source->graph ? "assemblies" : "haplotypes", Utils::formatNum(s.source->samples).c_str(),
                        s.source->graph ? "" : ". A list of variants, not a graph");
            if (s.window && !s.window->phased) {
                ImGui::PushTextWrapPos(wrap);
                ImGui::TextUnformatted("Its genotypes are not phased, so your haplotypes can be looked up in it a variant at a time, but not compared with a whole haplotype of it");
                ImGui::PopTextWrapPos();
            }
        }
        ImGui::PopStyleColor();
        if (!s.error.empty()) ImGui::TextUnformatted(s.error.c_str());
        if (ImGui::SmallButton("Copy the address")) ImGui::SetClipboardText(s.path.c_str());
    }
    ImGui::Dummy(ImVec2(0, 4));
    ImGui::TextDisabled("Use another");
    if (ImGui::RadioButton("The one for the genome open", s.requested.empty())) s.requested.clear();
    bool listed = s.requested.empty();
    for (const auto& pub : Pangenome::publishedAll()) {
        listed |= s.requested == pub.url;
        if (ImGui::RadioButton(pub.name.c_str(), s.requested == pub.url)) s.requested = pub.url;
    }
    if (!listed) ImGui::RadioButton(s.name.c_str(), true);
    ImGui::TextDisabled("Or type 'pangenome <file or URL>': any VCF with genotypes, with bgzip and tabix");
    ImGui::Dummy(ImVec2(0, 8));
}

// The options kept from one run to the next, in the settings file: those changed by hand in the
// window. A command's change is for this run alone
static std::vector<std::pair<const char*, int*>> optionNumbers(State& s) {
    return {{"alleles", &s.maxAlleles}, {"min_support", &s.minSupport}, {"haplotypes", &s.maxHaps}};
}
static std::vector<std::pair<const char*, bool*>> optionSwitches(State& s) {
    return {{"variants", &s.showRows}, {"graph", &s.showGraph}, {"colour_differences", &s.colourDiffs}, {"support", &s.showSupport},
            {"all_paths", &s.allPaths}, {"both_ends", &s.bothEnds}, {"options", &s.showOptions}};
}

void loadOptions(Manager::GwPlot* plot) {
    State& s = state();
    if (s.optionsLoaded) return;
    s.optionsLoaded = true;
    if (!plot->opts.myIni.has("pangenome")) return;
    auto& kept = plot->opts.myIni["pangenome"];
    for (const auto& o : optionSwitches(s))
        if (kept.has(o.first)) *o.second = kept[o.first] == "true";
    for (const auto& o : optionNumbers(s))
        if (kept.has(o.first)) { try { *o.second = std::stoi(kept[o.first]); } catch (...) {} }
    s.maxAlleles = std::clamp(s.maxAlleles, 1, 12);
    s.minSupport = std::clamp(s.minSupport, 0, 20);
    s.maxHaps = std::clamp(s.maxHaps, 2, SampleHaplotypes::mostHaps);
    if (!s.showRows) s.showGraph = true;
}

// Writes down what was changed, once the mouse is let go of a slider. Only that: an option set by a
// command stays out of the file
static void keepOptions(Manager::GwPlot* plot) {
    State& s = state();
    if (s.optionsChanged.empty() || ImGui::IsMouseDown(ImGuiMouseButton_Left)) return;
    const auto changed = std::move(s.optionsChanged);
    s.optionsChanged.clear();
    if (plot->opts.ini_path.empty()) return;
    auto& kept = plot->opts.myIni["pangenome"];
    for (const auto& o : optionSwitches(s))
        if (changed.count(o.second)) kept[o.first] = *o.second ? "true" : "false";
    for (const auto& o : optionNumbers(s))
        if (changed.count(o.second)) kept[o.first] = std::to_string(*o.second);
    plot->opts.saveIniChanges();
}

// The assembly the sample is compared with: the closest first, for each haplotype where the rows
// are shown and else of those that go the way the reads do through the graph
static void drawCompare(Manager::GwPlot* plot, float width) {
    State& s = state();
    const std::string current = s.hap >= 0 && s.source && s.hap < (int)s.source->haplotypes.size() ? s.source->haplotypes[(size_t)s.hap] : "none";
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Compare with");
    ImGui::SameLine(0, ImGui::GetStyle().ItemInnerSpacing.x);
    ImGui::SetNextItemWidth(width);
    if (ImGui::BeginCombo("##pangenome_hap", current.c_str(), ImGuiComboFlags_HeightLarge)) {
        std::vector<MatchMark> marks;  // by assembly
        // A dot beside one that matches, a ring beside the closest where none does, as in the rows
        const float in = ImGui::GetFontSize();
        auto entry = [&](int h, const std::string& id, const std::string& text, bool noted) {
            const ImVec2 at = ImGui::GetCursorScreenPos();
            if (ImGui::Selectable(("##" + id).c_str(), s.hap == h)) s.hap = h;
            const MatchMark* m = h >= 0 && h < (int)marks.size() && !marks[(size_t)h].who.empty() ? &marks[(size_t)h] : nullptr;
            if (m) {
                const ImVec2 c(at.x + in * 0.35f, at.y + ImGui::GetTextLineHeight() * 0.5f);
                const ImU32 col = ImGui::GetColorU32(ImGuiCol_Text);
                if (m->whole) ImGui::GetWindowDrawList()->AddCircleFilled(c, 3.2f, col);
                else ImGui::GetWindowDrawList()->AddCircle(c, 2.8f, col, 0, 1.2f);
            }
            ImGui::SameLine(ImGui::GetStyle().WindowPadding.x + in);
            ImGui::TextUnformatted(text.c_str());
            if (m && noted) {
                ImGui::SameLine();
                ImGui::TextDisabled("%s", m->who.c_str());
            }
        };
        entry(-1, "none", "none", false);
        if (s.source) {
            std::vector<NearAssembly> closeBy;
            if (rowsShown(plot)) {
                closeBy = closestAssemblies(plot, marks);
            } else if (s.showSupport && s.window && !s.support.empty()) {
                struct Agree { int h, agree, total; };
                std::vector<Agree> all;
                for (int h : s.haplotypes) {
                    Agree n{h, 0, 0};
                    for (const auto& kv : s.support) {
                        const Support& sp = kv.second;
                        if (!sp.counted || kv.first >= (int)s.window->bubbles.size()) continue;
                        const Pangenome::Bubble& b = s.window->bubbles[(size_t)kv.first];
                        const int g = h < (int)b.gt.size() ? b.gt[(size_t)h] : -1;
                        if (g < 0 || g >= (int)sp.reads.size()) continue;
                        bool alt = g > 0;
                        for (size_t a = 1; a < sp.reads.size() && !alt; ++a) alt = sp.reads[a] > 0;
                        if (!alt) continue;
                        ++n.total;
                        if (sp.reads[(size_t)g] > 0) ++n.agree;
                    }
                    if (n.total >= 3) all.push_back(n);
                }
                std::sort(all.begin(), all.end(), [](const Agree& a, const Agree& b) {
                    const long l = (long)a.agree * b.total, r = (long)b.agree * a.total;
                    return l != r ? l > r : a.total != b.total ? a.total > b.total : a.h < b.h;
                });
                for (size_t k = 0; k < all.size() && k < 5; ++k)
                    closeBy.push_back({all[k].h, s.source->haplotypes[(size_t)all[k].h] + "   " + std::to_string(all[k].agree) + " of " + std::to_string(all[k].total)});
            }
            if (!closeBy.empty()) {
                ImGui::SeparatorText("Closest to your reads");
                for (size_t k = 0; k < closeBy.size(); ++k)
                    entry(closeBy[k].h, "near" + std::to_string(k), closeBy[k].text, false);
                ImGui::SeparatorText("All");
            }
            ImGuiListClipper clip;  // a large panel has thousands
            clip.Begin((int)s.haplotypes.size());
            while (clip.Step())
                for (int i = clip.DisplayStart; i < clip.DisplayEnd; ++i) {
                    const int h = s.haplotypes[(size_t)i];
                    entry(h, "all" + std::to_string(h), s.source->haplotypes[(size_t)h], true);
                }
        }
        ImGui::EndCombo();
    }
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
        ImGui::SetTooltip("Show how your haplotypes differ from one assembly of the pangenome, and its\n"
                          "path in the graph. HG00673#2 is the second of the two copies of sample HG00673.\n"
                          "A dot marks those the same as one of yours in view; a ring, the closest if none is");
}

// The row of options under the title bar. Those that only change how the graph is drawn are in a
// menu of its own
static void drawOptions(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    const ImGuiStyle& style = ImGui::GetStyle();
    bool first = true;
    // On the same line where there is room for w more, else on the next
    auto flow = [&](float w) {
        if (first) { first = false; return; }
        ImGui::SameLine();
        if (ImGui::GetCursorPosX() + w > ImGui::GetWindowContentRegionMax().x) ImGui::NewLine();
    };
    auto comboW = [&](const char* t) { return ImGui::CalcTextSize(t).x + ImGui::GetFrameHeight() + style.FramePadding.x * 2; };
    auto check = [&](const char* label, bool* on, const char* tip) {
        flow(ImGui::GetFrameHeight() + style.ItemInnerSpacing.x + ImGui::CalcTextSize(label).x);
        const bool changed = ImGui::Checkbox(label, on);
        if (changed) { s.optionsChanged.insert(on); redraw = true; }
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", tip);
        return changed;
    };
    if (!plot->bams.empty()) {
        // One of the two is always there: the last to go brings back the other
        if (check("Show variants", &s.showRows, "Draw the variants your reads have, a row for each haplotype\n('pangenome variants off')") && !s.showRows && !s.showGraph) {
            s.showGraph = true;
            s.optionsChanged.insert(&s.showGraph);
        }
        if (check("Show graph", &s.showGraph, "Draw every path the assemblies take here\n('pangenome graph on')") && !s.showGraph && !s.showRows) {
            s.showRows = true;
            s.optionsChanged.insert(&s.showRows);
        }
        check("Colour by differences", &s.colourDiffs,
              "Colour what your haplotypes do not share with the pangenome or, with one\n"
              "chosen in 'Compare with', that assembly. Untick to colour what your reads\n"
              "have by its type, as in the reads ('pangenome colour type')");
    }
    const float hapW = comboW("HG00000#2 (0000)");
    flow(ImGui::CalcTextSize("Compare with").x + style.ItemInnerSpacing.x + hapW);
    drawCompare(plot, hapW);
    if (rowsShown(plot)) {
        // With several files open, whose haplotypes these are
        if (plot->bam_paths.size() > 1) {
            auto nameOf = [&](int i) {
                const std::string& p = plot->bam_paths[(size_t)i];
                const size_t slash = p.find_last_of("/\\");
                return slash == std::string::npos ? p : p.substr(slash + 1);
            };
            const std::string now = nameOf(std::clamp(s.rows.bam, 0, (int)plot->bam_paths.size() - 1));
            const float w = std::min(260.0f, comboW(now.c_str()));
            flow(w);
            ImGui::SetNextItemWidth(w);
            if (ImGui::BeginCombo("##pangenome_bam", now.c_str())) {
                for (int i = 0; i < (int)plot->bam_paths.size(); ++i)
                    if (ImGui::Selectable((nameOf(i) + "##" + std::to_string(i)).c_str(), i == s.rows.bam)) s.rows.bam = i;
                ImGui::EndCombo();
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("The file whose reads the haplotypes are worked out from");
        }
        // How many there may be, where no HP tags say so
        const auto& res = s.rows.result;
        if (res && !res->tagged) {
            const float w = comboW("Up to 2");
            flow(ImGui::CalcTextSize("Haplotypes").x + style.ItemInnerSpacing.x + w);
            ImGui::AlignTextToFramePadding();
            ImGui::TextUnformatted("Haplotypes");
            ImGui::SameLine(0, style.ItemInnerSpacing.x);
            ImGui::SetNextItemWidth(w);
            if (ImGui::BeginCombo("##pangenome_haps", ("Up to " + std::to_string(s.maxHaps)).c_str())) {
                for (int n = 2; n <= SampleHaplotypes::mostHaps; ++n)
                    if (ImGui::Selectable(("Up to " + std::to_string(n)).c_str(), n == s.maxHaps)) {
                        s.maxHaps = n;
                        s.optionsChanged.insert(&s.maxHaps);
                    }
                ImGui::EndCombo();
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("%s", res->twoAtMost ? "Short reads cannot tell more than two apart, so two are drawn"
                                                       : "The most rows to draw, for a species with more than two copies of each\n"
                                                         "chromosome. A row is drawn only where long reads show the haplotype\n"
                                                         "('pangenome haplotypes 4')");
        }
    }
    const bool graph = graphShown(plot);
    if (graph) {
        const float w = comboW("Graph");
        flow(w);
        ImGui::SetNextItemWidth(w);
        if (ImGui::BeginCombo("##pangenome_graph_menu", "Graph", ImGuiComboFlags_HeightLargest)) {
            auto tick = [&](const char* label, bool* on, const char* tip) {
                if (ImGui::Checkbox(label, on)) { s.optionsChanged.insert(on); redraw = true; }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip("%s", tip);
            };
            const float sliderW = ImGui::CalcTextSize("Every path with reads").x + ImGui::GetFrameHeight() + style.ItemInnerSpacing.x;
            ImGui::SetNextItemWidth(sliderW);
            if (ImGui::SliderInt("##pangenome_alleles", &s.maxAlleles, 1, 12, s.maxAlleles == 1 ? "%d path a site" : "%d paths a site")) s.optionsChanged.insert(&s.maxAlleles);
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
                ImGui::SetTooltip("Paths off the reference drawn at each site, commonest first\n('pangenome alleles 4')");
            tick("Both ends", &s.bothEnds, "Join each path to the reference where its site ends as well as where it\n"
                                           "starts ('pangenome ends both'). Paths are then centred on their site");
            tick("Read support", &s.showSupport, "Count your reads on the paths at each site: each read is aligned to every\n"
                                                 "path and given to the one it differs from least or, where others fit about\n"
                                                 "as well, to the one with the most reads. The paths they take are drawn stronger");
            ImGui::BeginDisabled(!s.showSupport);
            if (s.phased)
                tick("Every path with reads", &s.allPaths, "Show every path a read is on. Otherwise, as these reads have HP tags, one\n"
                                                           "path for each haplotype: the one most of its reads are on\n"
                                                           "('pangenome paths all' or 'haplotypes')");
            ImGui::SetNextItemWidth(sliderW);
            if (ImGui::SliderInt("##pangenome_minsupport", &s.minSupport, 0, 20, s.minSupport == 0 ? "min reads: auto" : "min reads: %d")) s.optionsChanged.insert(&s.minSupport);
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Reads a path, or a base of a single-base difference, needs before\n"
                                  "it is drawn as supported ('pangenome min-support 2'). Auto is 1 in 20 of\n"
                                  "those across it, so errors in a few reads are not shown at high coverage");
            ImGui::EndCombo();
        }
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("How the graph is drawn");
    }
    {
        const bool can = !plot->regions.empty() && plot->mode == Manager::SINGLE;
        const int sel = can && plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size() ? plot->regionSelection : 0;
        // By haplotype where the rows have two, else by path through the graph
        const auto& res = s.rows.result;
        const bool sides = rowsShown(plot) && res && res->split;
        const Utils::SortType group = can ? Utils::sortGroup(plot->regions[sel].sortOption) : Utils::SortType::NONE;
        bool sorted = !s.sortSite && (group == Utils::SortType::PANGENOME || (sides && res->tagged && group == Utils::SortType::HP));
        const bool useful = can && (sorted || sides || graph);
        flow(ImGui::GetFrameHeight() + style.ItemInnerSpacing.x + ImGui::CalcTextSize("Sort reads").x);
        ImGui::BeginDisabled(!useful);
        if (ImGui::Checkbox("Sort reads", &sorted)) execCommand(plot, !sorted ? "sort none" : sides && res->tagged ? "sort hap" : "sort pangenome", redraw);
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("%s", !useful ? "Nothing tells the haplotypes apart here"
                                  : sides ? "Group the reads by haplotype, as in the rows here. Unticking resets the\n"
                                            "view, including filters"
                                          : "Group the reads by the path they take through the sites where they split\n"
                                            "('sort pangenome'). Unticking resets the view, including filters");
    }
}

// What the colours of the rows mean, in the title bar between its name and its buttons, where
// there is room: only those in use
static void drawColourLabels(const Manager::GwPlot* plot, float right) {
    const State& s = state();
    if (!rowsShown(plot) || !s.colourDiffs || !s.rows.result) return;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const float fh = ImGui::GetFrameHeight(), th = ImGui::GetTextLineHeight();
    const ImVec2 wp = ImGui::GetWindowPos();
    const auto labels = rowColourLabels(plot);
    float w = 0;
    for (const auto& l : labels) w += ImGui::CalcTextSize(l.first.c_str()).x + 26.0f;
    float x = right - w;
    if (x < wp.x + fh + ImGui::CalcTextSize("Pangenome").x + 40.0f) return;
    dl->PushClipRect(wp, ImVec2(right, wp.y + fh), false);
    for (const auto& l : labels) {
        dl->AddCircleFilled(ImVec2(x + 4.0f, wp.y + fh * 0.5f), 3.5f, Themes::UI::u32(l.second));
        dl->AddText(ImVec2(x + 12.0f, wp.y + (fh - th) * 0.5f), Themes::UI::u32(Themes::UI::palette().textMuted), l.first.c_str());
        x += ImGui::CalcTextSize(l.first.c_str()).x + 26.0f;
    }
    dl->PopClipRect();
}

// The key to the drawing: each mark as it is drawn, beside what it says
static void drawKey(Manager::GwPlot* plot) {
    if (!ImGui::BeginPopup("##pangenome_key")) return;
    const auto& pl = Themes::UI::palette();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    ImFont* font = ImGui::GetFont();
    const ImU32 ink = Themes::UI::u32(pl.text), quiet = Themes::UI::u32(pl.textMuted, 0.7f), back = Themes::UI::u32(pl.popup);
    const float lh = std::max(24.0f, ImGui::GetTextLineHeightWithSpacing() + 4.0f), gw = 64.0f;
    auto row = [&](const char* text, auto draw) {
        const ImVec2 p = ImGui::GetCursorScreenPos();
        draw(ImVec2(p.x + gw * 0.5f, p.y + lh * 0.5f));
        dl->AddText(ImVec2(p.x + gw + 14.0f, p.y + (lh - ImGui::GetTextLineHeight()) * 0.5f), ink, text);
        ImGui::Dummy(ImVec2(gw + 14.0f + ImGui::CalcTextSize(text).x, lh));
    };
    auto pill = [&](ImVec2 c, const char* t, bool solid, float hw = 0.0f) {
        const ImVec2 ts = font->CalcTextSizeA(11.5f, FLT_MAX, 0.0f, t);
        hw = std::max(hw, ts.x * 0.5f + 4.0f);
        if (solid) dl->AddRectFilled(ImVec2(c.x - hw, c.y - 6.0f), ImVec2(c.x + hw, c.y + 6.0f), ink, 2.0f);
        else dl->AddRect(ImVec2(c.x - hw, c.y - 6.0f), ImVec2(c.x + hw, c.y + 6.0f), ink, 2.0f);
        dl->AddText(font, 11.5f, ImVec2(c.x - ts.x * 0.5f, c.y - ts.y * 0.5f), solid ? back : ink, t);
    };
    const float hw = gw * 0.5f;
    pangenomeInfo();
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(ImGui::GetStyle().ItemSpacing.x, 0.0f));
    if (rowsShown(plot)) rowsKey(plot);
    if (!graphShown(plot)) {
        ImGui::PopStyleVar();
        ImGui::EndPopup();
        return;
    }
    if (rowsShown(plot)) ImGui::Dummy(ImVec2(0, 6));
    ImGui::TextDisabled("Paths in the graph");
    row("The reference, thicker where a path replaces its bases", [&](ImVec2 c) {
        dl->AddLine(ImVec2(c.x - hw, c.y), ImVec2(c.x + hw, c.y), quiet, 1.0f);
        dl->AddRectFilled(ImVec2(c.x - 14, c.y - 3), ImVec2(c.x + 14, c.y + 3), quiet, 2.0f); });
    row("Above it: longer than the reference, drawn to scale", [&](ImVec2 c) {
        dl->AddLine(ImVec2(c.x - hw, c.y + 8), ImVec2(c.x + hw, c.y + 8), quiet, 1.0f);
        dl->AddBezierCubic(ImVec2(c.x - 20, c.y + 8), ImVec2(c.x - 20, c.y - 4), ImVec2(c.x - 20, c.y - 4), ImVec2(c.x - 14, c.y - 4), quiet, 1.5f);
        dl->AddRectFilled(ImVec2(c.x - 14, c.y - 8), ImVec2(c.x + 24, c.y), quiet); });
    row("Below it: shorter, or a loop where the bases are deleted", [&](ImVec2 c) {
        dl->AddLine(ImVec2(c.x - hw, c.y - 7), ImVec2(c.x + hw, c.y - 7), quiet, 1.0f);
        dl->AddBezierCubic(ImVec2(c.x - 16, c.y - 7), ImVec2(c.x - 14, c.y + 10), ImVec2(c.x + 14, c.y + 10), ImVec2(c.x + 16, c.y - 7), quiet, 1.8f); });
    row("Hollow: other bases, the same length", [&](ImVec2 c) { dl->AddRect(ImVec2(c.x - 18, c.y - 4), ImVec2(c.x + 18, c.y + 4), quiet); });
    row("Chevrons: bases taken in reverse", [&](ImVec2 c) {
        dl->AddRectFilled(ImVec2(c.x - 20, c.y - 5), ImVec2(c.x + 20, c.y + 5), quiet);
        for (int k = -1; k <= 1; ++k) {
            dl->AddLine(ImVec2(c.x + k * 12 + 2, c.y - 3), ImVec2(c.x + k * 12 - 2, c.y), back, 1.2f);
            dl->AddLine(ImVec2(c.x + k * 12 - 2, c.y), ImVec2(c.x + k * 12 + 2, c.y + 3), back, 1.2f);
        } });
    row("More paths here than are drawn", [&](ImVec2 c) { dl->AddText(font, 11.5f, ImVec2(c.x - 10, c.y - 6), quiet, "+12"); });
    const bool byType = !state().colourDiffs;
    auto bases3 = [&](ImVec2 c, bool seen) {
        const auto& t = plot->opts.theme;
        const ImU32 grey = Themes::UI::u32(pl.textMuted, 0.4f);
        auto of = [&](const SkPaint& base) { return !seen ? grey : byType ? skToU32(base, 255) : ink; };
        dl->AddRectFilled(ImVec2(c.x - 12, c.y - 2), ImVec2(c.x - 9, c.y + 8), of(t.fcA));
        dl->AddRectFilled(ImVec2(c.x - 1, c.y - 8), ImVec2(c.x + 2, c.y + 8), of(t.fcC));
        dl->AddRectFilled(ImVec2(c.x + 9, c.y + 3), ImVec2(c.x + 12, c.y + 8), of(t.fcT));
    };
    row("SNVs your reads have, as tall as the share of assemblies", [&](ImVec2 c) { bases3(c, true); });
    row("SNVs of other assemblies, which your reads do not have", [&](ImVec2 c) { bases3(c, false); });
    row("Stacked: different bases at one position", [&](ImVec2 c) {
        dl->AddRectFilled(ImVec2(c.x - 2, c.y + 1), ImVec2(c.x + 1, c.y + 8), byType ? skToU32(plot->opts.theme.fcC, 255) : ink);
        dl->AddRectFilled(ImVec2(c.x - 2, c.y - 4), ImVec2(c.x + 1, c.y), Themes::UI::u32(pl.textMuted, 0.4f));
        dl->AddRectFilled(ImVec2(c.x - 2, c.y - 8), ImVec2(c.x + 1, c.y - 5), Themes::UI::u32(pl.textMuted, 0.65f)); });
    ImGui::Dummy(ImVec2(0, 6));
    ImGui::TextDisabled("Your reads");
    if (byType) row("An insertion they have, and a deletion", [&](ImVec2 c) {
        dl->AddRectFilled(ImVec2(c.x - 26, c.y - 5), ImVec2(c.x - 4, c.y + 5), skToU32(plot->opts.theme.fcIns, 255));
        dl->AddBezierCubic(ImVec2(c.x + 6, c.y - 7), ImVec2(c.x + 8, c.y + 9), ImVec2(c.x + 24, c.y + 9), ImVec2(c.x + 26, c.y - 7), ink, 2.0f); });
    if (state().phased && !state().allPaths) {
        row("The path of HP 1: 11 of the reads with that tag are on it", [&](ImVec2 c) { pill(c, "HP1: 11", true); });
        row("Both haplotypes take this path", [&](ImVec2 c) { pill(c, "HP1+2: 24", true); });
        row("Reads on the reference, where neither haplotype leaves it", [&](ImVec2 c) { pill(c, "24", true, 20.0f); });
        row("What most of the HP 2 reads have is not in the pangenome", [&](ImVec2 c) { pill(c, "HP2: ?9", false); });
        ImGui::TextDisabled("'Every path with reads', in the Graph menu, counts them all instead");
    } else {
    row("5 reads are on this path", [&](ImVec2 c) { pill(c, "5", true, 20.0f); });
    row("5 reads, 3 tagged HP 1 in your BAM and 2 HP 2", [&](ImVec2 c) { pill(c, "3|2", true, 20.0f); });
    row("2 are on no path: what they have is not in the pangenome", [&](ImVec2 c) { pill(c, "?2", false); });
    }
    ImGui::Dummy(ImVec2(0, 6));
    ImGui::TextDisabled("Click a path to list its reads, and again to let go of it. Double-click to");
    ImGui::TextDisabled("zoom to it. Drag to pan");
    ImGui::TextDisabled("Shift-click an insertion to open it in the reads");
    ImGui::PopStyleVar();
    ImGui::EndPopup();
}

}  // namespace PangenomeView

// Drag the docked window's top edge to give it more of the height, or less
static void drawBottomDockHandle(Manager::GwPlot* plot, float height) {
    ImGuiWindow* window = ImGui::GetCurrentWindow();
    const ImVec2 content = ImGui::GetCursorScreenPos(), contentMax = window->DC.CursorMaxPos;
    const ImVec2 pos = ImGui::GetWindowPos();
    ImGui::PushClipRect(pos, ImVec2(pos.x + window->Size.x, pos.y + window->Size.y), false);
    ImGui::SetCursorScreenPos(pos);
    ImGui::InvisibleButton("##pangenome_resize", ImVec2(std::max(1.0f, window->Size.x), 6.0f));
    if (ImGui::IsItemHovered() || ImGui::IsItemActive()) {
        ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeNS);
        window->DrawList->AddLine(pos, ImVec2(pos.x + window->Size.x, pos.y), Themes::UI::u32(Themes::UI::palette().accent), 2.0f);
    }
    if (ImGui::IsItemHovered() && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) {
        PangenomeView::state().autoHeight = true;  // back to what it needs
    } else if (ImGui::IsItemActive() && ImGui::GetIO().MouseDelta.y != 0.0f) {
        PangenomeView::state().autoHeight = false;
        plot->pangenomeDockHeight = std::clamp(height - ImGui::GetIO().MouseDelta.y, 80.0f, std::max(80.0f, ImGui::GetIO().DisplaySize.y * 0.6f));
    }
    ImGui::PopClipRect();
    ImGui::SetCursorScreenPos(content);
    window->DC.CursorMaxPos = contentMax;
}

void drawImGuiPangenome(Manager::GwPlot* plot, bool& redraw) {
    using namespace PangenomeView;
    State& s = state();
    loadOptions(plot);
    if (!plot->pangenomeOpen) {
        if (s.align.win) {  // the paths dialog goes with it, and its marks on the reads
            s.align.open = plot->pangenomePathsOpen = false;
            drawAlignWindow(plot, redraw);
        }
        if (s.rows.of) {
            s.rows.open = plot->pangenomePathsOpen = false;
            drawVariantWindow(plot, redraw);
        }
        return;
    }
    // Settings takes the whole window, and tiles have no strip to dock in: back with the reads
    if (plot->mode == Manager::Show::SETTINGS || (plot->mode != Manager::Show::SINGLE && plot->pangenomeDocked)) {
        plot->pangenomePathsOpen = false;
        return;
    }

    // The file: the one given, else the published graph on the open genome
    std::string want = s.requested, name;
    if (want.empty()) {
        long long chr1 = 0;
        if (plot->fai) {
            chr1 = faidx_seq_len(plot->fai, "chr1");
            if (chr1 <= 0) chr1 = faidx_seq_len(plot->fai, "1");
        }
        const Pangenome::Published pub = Pangenome::publishedFor(plot->opts.genome_tag, chr1);
        want = pub.url;
        name = pub.name;
    } else {
        const size_t slash = want.find_last_of("/\\");
        name = slash == std::string::npos ? want : want.substr(slash + 1);
        for (const auto& pub : Pangenome::publishedAll())
            if (pub.url == want) name = pub.name;  // a published one chosen by hand
    }
    if (want != s.path) {
        reset();
        s.path = want;
        s.name = name;
    }

    // A file built on another assembly would put its bubbles at the wrong places: where the
    // chromosome in view is not the length the file's header gives for it, say so once in Output
    if (s.source && s.window && plot->fai && !plot->regions.empty()) {
        const int sel = (plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size()) ? plot->regionSelection : 0;
        const std::string& chrom = plot->regions[sel].chrom;
        const std::string key = s.path + "\t" + chrom;
        if (s.window->chrom == chrom && key != s.lengthChecked) {
            s.lengthChecked = key;
            const long long inFile = s.source->contigLength(chrom), inRef = faidx_seq_len(plot->fai, chrom.c_str());
            if (inFile > 0 && inRef > 0 && inFile != inRef) {
                std::ostream& out = plot->terminalOutput ? std::cerr : plot->outStr;
                out << "\n" << termcolor::yellow << "Warning:" << termcolor::reset << " pangenome: " << chrom << " is " << Utils::formatNum((int)inRef)
                    << " bp in the reference but " << Utils::formatNum((int)inFile) << " bp in " << s.name
                    << ", so its variants may be drawn at the wrong positions\n";
                redraw = true;
            }
        }
    }

    // A finished read becomes the window drawn
    if (s.job && s.job->done) {
        const auto r = s.job->result;
        if (r && r->error.empty()) {
            s.window = r;
            s.haplotypes.clear();
            for (size_t h = 0; h < s.source->hasData.size(); ++h) if (s.source->hasData[h]) s.haplotypes.push_back((int)h);
            if (!s.hapWanted.empty()) {
                for (size_t h = 0; h < s.source->haplotypes.size(); ++h)
                    if (s.source->haplotypes[h] == s.hapWanted || s.source->haplotypes[h] == s.hapWanted + "#1") { s.hap = (int)h; break; }
                s.hapWanted.clear();
            }
        } else if (r && r->error != "cancelled") {
            s.error = r->error;
        }
        s.job.reset();
    }
    // Read for the region in view, with half as much again each side, once it leaves the window read
    if (!s.path.empty() && s.error.empty() && !plot->regions.empty()) {
        const int sel = (plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size()) ? plot->regionSelection : 0;
        const Utils::Region& r = plot->regions[sel];
        const int span = r.end - r.start;
        // Some way past either end: a repeat that the edge is in is compared whole
        const int past = rowsPast, pad = std::max(span / 2, rowsPast + 5000);
        auto covers = [&](const std::string& chrom, int start, int end) {
            return chrom == r.chrom && start <= std::max(0, r.start - past) && end >= r.end + past;
        };
        if (span > 0 && span <= maxSpan && !(s.window && covers(s.window->chrom, s.window->start, s.window->end))) {
            if (s.cacheDir.empty())
                s.cacheDir = plot->opts.ini_path.empty() ? (std::filesystem::temp_directory_path() / "gw_downloads").string()
                                                         : Online::downloadDirectory(plot->opts.ini_path);
            if (!s.job) startJob(s, r.chrom, r.start - pad, r.end + pad);
            else if (!covers(s.job->chrom, s.job->start, s.job->end)) s.job->cancel = true;
        }
    }
    if (s.job) plot->requestUiWake(ImGui::GetTime() + 0.05);
    updateRows(plot, redraw);
    if (!graphShown(plot)) s.align.open = false;  // it is of the graph
    if (!rowsShown(plot)) s.rows.open = false;
    // As high as what is shown needs, until dragged to a height of its own; then the graph under the
    // rows still takes room of its own, given back when it goes
    static int wereShown = -1;
    static float tookUp = 0.0f;
    const int areShown = (rowsShown(plot) ? 1 : 0) + (graphShown(plot) ? 2 : 0);
    const float takesUp = (rowsShown(plot) ? rowsHeight(plot) : 0.0f) + (areShown == 3 ? 200.0f + viewGap : graphShown(plot) ? 230.0f : 0.0f);
    const float grow = wereShown < 0 || wereShown == areShown ? 0.0f : takesUp - tookUp;
    wereShown = areShown;
    tookUp = takesUp;
    const float lineH = ImGui::GetFrameHeight(), most = std::max(80.0f, ImGui::GetIO().DisplaySize.y * 0.6f);
    const float needs = std::min(most, lineH + windowPadY + (s.showOptions ? lineH + viewGap : 0.0f) + takesUp + viewGap);
    if (plot->pangenomeDockSpace() > 0) {
        const float to = s.autoHeight ? needs : std::clamp(plot->pangenomeDockHeight + grow, 80.0f, most);
        if (std::fabs(to - plot->pangenomeDockHeight) > 0.5f) {
            plot->pangenomeDockHeight = to;
            redraw = true;
        }
    }

    ImGuiIO& io = ImGui::GetIO();
    // Opens across the bottom of the alignment view; x inside it is the view's own (drawCanvas).
    // Docked, it has a strip of its own between the tracks and the chromosome bar
    const float dw = plot->drawingWidth() / plot->monitorScale;
    const float dockH = plot->pangenomeDockSpace() / plot->monitorScale;
    static bool wasDocked = false;
    const bool docked = dockH > 0;
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse;
    if (docked) {
        ImGui::SetNextWindowPos(ImVec2(0, (plot->sliderTop() + plot->sliderLift() - plot->sliderLabelRoom()) / plot->monitorScale - dockH), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(dw, plot->pangenomeCollapsed ? plot->pangenomeDockHeight : dockH), ImGuiCond_Always);
        flags |= ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoBringToFrontOnFocus;
    } else {
        const ImGuiWindow* win = ImGui::FindWindowByName("Pangenome");
        const bool there = win && win->WasActive && !wasDocked;
        if (there && !win->Collapsed && s.setHeight > 0 && std::fabs(win->Size.y - s.setHeight) > 1.0f) s.autoHeight = false;  // dragged
        if (!there) {
            s.setHeight = s.autoHeight || win == nullptr ? needs : std::max(80.0f, win->SizeFull.y);
            const ImGuiCond cond = wasDocked ? ImGuiCond_Always : ImGuiCond_Appearing;
            ImGui::SetNextWindowPos(ImVec2(0, io.DisplaySize.y - s.setHeight - 70.0f), cond);
            ImGui::SetNextWindowSize(ImVec2(dw, s.setHeight), cond);
        } else if (!win->Collapsed) {  // its lower edge stays where it is
            const float to = s.autoHeight ? needs : std::clamp(win->Size.y + grow, 80.0f, io.DisplaySize.y);
            if (std::fabs(to - win->Size.y) > 0.5f) {
                ImGui::SetNextWindowPos(ImVec2(win->Pos.x, std::max(0.0f, win->Pos.y + win->Size.y - to)), ImGuiCond_Always);
                ImGui::SetNextWindowSize(ImVec2(win->Size.x, to), ImGuiCond_Always);
            }
            s.setHeight = to;
        }
        ImGui::SetNextWindowSizeConstraints(ImVec2(260, 80), ImVec2(io.DisplaySize.x, io.DisplaySize.y));
    }
    const bool dockedNow = docked && !wasDocked;
    wasDocked = docked;
    // Reads sorted by path: the paths are made from the reads loaded, so they are made again once
    // the view has left those, the bubbles there are read and its reads are in. Here, not with
    // the checkbox, so it happens with the window collapsed too
    if (!plot->regions.empty() && plot->mode == Manager::SINGLE && s.window && !s.job) {
        const int sel = plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size() ? plot->regionSelection : 0;
        const Utils::Region& r = plot->regions[sel];
        if (Utils::sortGroup(r.sortOption) == Utils::SortType::PANGENOME && !s.sortSides && s.window->chrom == r.chrom &&
            s.window->start <= std::max(0, r.start) && s.window->end >= r.end &&
            (s.pathsChrom != r.chrom || r.start >= s.pathsEnd || r.end <= s.pathsStart)) {
            size_t n = 0;
            for (const auto& cl : plot->collections)
                if (cl.regionIdx == sel) n += cl.readQueue.size();
            const std::string key = r.chrom + ":" + std::to_string(r.start) + ":" + std::to_string(n);
            if (n > 0 && key != s.pathsTried) {
                s.pathsTried = key;
                s.sortSiteNext = s.sortSite && s.align.open;
                execCommand(plot, "sort pangenome", redraw);
            }
        }
    }
    // The rows and the graph are panels of the genome view's own background, on a surround of the
    // colour of GW's menu bar, or near it: far enough from the view to be told from it, and no further
    {
        const SkColor c = plot->opts.theme.bgPaint.getColor();
        const ImVec4 bg(SkColorGetR(c) / 255.0f, SkColorGetG(c) / 255.0f, SkColorGetB(c) / 255.0f, 1.0f);
        const auto& pl = Themes::UI::palette();
        const SkColor m = plot->opts.theme.bgMenu.getColor();
        const float d[3] = {SkColorGetR(m) / 255.0f - bg.x, SkColorGetG(m) / 255.0f - bg.y, SkColorGetB(m) / 255.0f - bg.z};
        const float apart = (std::fabs(d[0]) + std::fabs(d[1]) + std::fabs(d[2])) / 3.0f, least = pl.light ? 0.045f : 0.05f, most = 0.09f;
        const float by = apart < 0.008f ? 0.0f : std::clamp(apart, least, most) / apart;
        auto between = [](const ImVec4& a, const ImVec4& b, float f) { return ImVec4(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f, a.z + (b.z - a.z) * f, 1.0f); };
        auto part = [&](float v) { return std::clamp(v, 0.0f, 1.0f); };
        const ImVec4 surround = by == 0.0f ? between(bg, pl.text, 0.06f) : ImVec4(part(bg.x + d[0] * by), part(bg.y + d[1] * by), part(bg.z + d[2] * by), 1.0f);
        auto mix = [&](const ImVec4& o, float f) { return between(surround, o, f); };
        ImGui::PushStyleColor(ImGuiCol_WindowBg, surround);
        ImGui::PushStyleColor(ImGuiCol_TitleBg, surround);
        ImGui::PushStyleColor(ImGuiCol_TitleBgActive, surround);
        ImGui::PushStyleColor(ImGuiCol_TitleBgCollapsed, surround);
        ImGui::PushStyleColor(ImGuiCol_FrameBg, mix(pl.text, pl.light ? 0.07f : 0.12f));  // still told from the window
        ImGui::PushStyleColor(ImGuiCol_FrameBgHovered, mix(pl.text, pl.light ? 0.11f : 0.17f));
        ImGui::PushStyleColor(ImGuiCol_FrameBgActive, mix(pl.text, pl.light ? 0.13f : 0.20f));
        ImGui::PushStyleColor(ImGuiCol_Button, mix(pl.text, pl.light ? 0.07f : 0.12f));  // the arrow of a drop-down, too
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, mix(pl.text, pl.light ? 0.11f : 0.17f));
        // Controls in the tones of the plot, not the accent: a slim grab and a plain tick
        ImGui::PushStyleColor(ImGuiCol_SliderGrab, mix(pl.text, 0.45f));
        ImGui::PushStyleColor(ImGuiCol_SliderGrabActive, mix(pl.text, 0.7f));
        ImGui::PushStyleColor(ImGuiCol_CheckMark, mix(pl.text, 0.75f));
        ImGui::PushStyleVar(ImGuiStyleVar_GrabMinSize, 7.0f);
    }
    if (docked) {
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
    }
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(viewGap, windowPadY));
    ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 0.0f);  // no line under the title: it is of the same colour
    const bool visible = Themes::UI::begin("Pangenome", &plot->pangenomeOpen, flags);
    ImGui::PopStyleVar(2);
    if (docked) ImGui::PopStyleVar(2);
    if (dockedNow) ImGui::BringWindowToDisplayBack(ImGui::GetCurrentWindow());  // part of the view: floating windows go over it
    plot->pangenomeCollapsed = ImGui::IsWindowCollapsed();
    plot->pangenomeTitleHeight = ImGui::GetFrameHeight();
    if (closeOnEscape(&plot->pangenomeOpen)) redraw = true;
    drawDockTitleButton(plot->pangenomeDocked, 0);
    if (docked && !plot->pangenomeCollapsed) drawBottomDockHandle(plot, dockH);
    if (visible) {
        // In the title bar, beside the close button: a burger that shows or hides the row of
        // options, and the key to the drawing
        {
            const float fh = ImGui::GetFrameHeight();
            const ImVec2 wp = ImGui::GetWindowPos();
            const auto& pl = Themes::UI::palette();
            ImDrawList* tdl = ImGui::GetWindowDrawList();
            auto titleButton = [&](int slot, const char* tip, auto draw) {
                const ImVec2 b0(wp.x + ImGui::GetWindowWidth() - fh * (float)(slot + 1) - 4.0f, wp.y), b1(b0.x + fh, b0.y + fh);
                const bool over = ImGui::IsMouseHoveringRect(b0, b1, false) && ImGui::IsWindowHovered(ImGuiHoveredFlags_ChildWindows);
                tdl->PushClipRect(b0, b1, false);
                if (over) tdl->AddRectFilled(ImVec2(b0.x + 2, b0.y + 2), ImVec2(b1.x - 2, b1.y - 2), Themes::UI::u32(pl.hover), 4.0f);
                draw(ImVec2((b0.x + b1.x) * 0.5f, (b0.y + b1.y) * 0.5f), Themes::UI::u32(over ? pl.text : pl.textMuted));
                tdl->PopClipRect();
                if (over && !ImGui::IsPopupOpen("##pangenome_key")) ImGui::SetTooltip("%s", tip);
                return over && ImGui::IsMouseReleased(ImGuiMouseButton_Left) && !ImGui::IsMouseDragPastThreshold(ImGuiMouseButton_Left);
            };
            if (titleButton(2, s.showOptions ? "Hide the options" : "Show the options", [&](ImVec2 c, ImU32 col) {
                    const float hw = fh * 0.24f;
                    for (int k = -1; k <= 1; ++k) tdl->AddLine(ImVec2(c.x - hw, c.y + k * fh * 0.17f), ImVec2(c.x + hw, c.y + k * fh * 0.17f), col, 1.5f);
                })) {
                s.showOptions = !s.showOptions;
                s.optionsChanged.insert(&s.showOptions);
                redraw = true;
            }
            if (titleButton(3, "The pangenome in use, and what the drawing means", [&](ImVec2 c, ImU32 col) {
                    const ImVec2 ts = ImGui::CalcTextSize("?");
                    tdl->AddCircle(c, fh * 0.29f, col, 0, 1.3f);
                    tdl->AddText(ImVec2(c.x - ts.x * 0.5f, c.y - ts.y * 0.5f), col, "?");
                })) ImGui::OpenPopup("##pangenome_key");
            drawColourLabels(plot, wp.x + ImGui::GetWindowWidth() - fh * 4.0f - 8.0f);
            drawKey(plot);
        }
        if (s.showOptions) {
            drawOptions(plot, redraw);
            ImGui::SetCursorPosY(ImGui::GetCursorPosY() + viewGap - ImGui::GetStyle().ItemSpacing.y);
        }
        keepOptions(plot);
        // Its panels fill themselves, from one side of the window to the other, and between them the
        // window shows
        const ImVec2 wp = ImGui::GetWindowPos(), ws = ImGui::GetWindowSize();
        const float in = ImGui::GetCurrentWindow()->WindowBorderSize;
        ImGui::SetCursorPosX(in);
        ImGui::PushClipRect(ImVec2(wp.x + in, wp.y), ImVec2(wp.x + ws.x - in, wp.y + ws.y), false);  // past the padding
        const bool open = ImGui::BeginChild("##pangenome_plot", ImVec2(ws.x - in * 2.0f, windowPadY - viewGap), ImGuiChildFlags_None,
                                            ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoMove);
        if (open) {
            const bool rows = rowsShown(plot), graph = graphShown(plot);
            const ImVec2 p0 = ImGui::GetCursorScreenPos(), room = ImGui::GetContentRegionAvail();
            const float rowsH = rowsHeight(plot);
            const float at = !graph ? room.y : room.y - rowsH - viewGap >= 110.0f ? rowsH : (room.y - viewGap) * 0.5f;
            if (rows) {
                ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(0, 0));
                drawRows(plot, at, redraw);
                if (graph) ImGui::Dummy(ImVec2(0, viewGap));
                ImGui::PopStyleVar();
            }
            if (graph) drawCanvas(plot, redraw);
        }
        ImGui::EndChild();
        ImGui::PopClipRect();
    }
    ImGui::End();
    ImGui::PopStyleColor(12);
    ImGui::PopStyleVar();
    // One is open at most. That being closed goes first, to take its marks off the reads
    if (s.align.open) PangenomeView::drawVariantWindow(plot, redraw);
    PangenomeView::drawAlignWindow(plot, redraw);
    if (!s.align.open) PangenomeView::drawVariantWindow(plot, redraw);
    plot->pangenomePathsOpen = s.align.open || s.rows.open;
}

}  // namespace Menu
