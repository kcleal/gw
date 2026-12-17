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
#include <thread>
#include <unordered_set>

#include "imgui_pangenome.h"
#include "menu.h"
#include "plot_manager.h"
#include "ui_style.h"

#include "htslib/faidx.h"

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
    auto run = [job, path = s.path]() {
        if (job->open && !job->source->open(path)) {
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

static const char* kindOf(const Pangenome::Bubble& b, int allele) {
    const int len = b.alleles[allele].len;
    if (allele == 0) return "reference";
    if (len == b.refLen) return len == 1 ? "SNV" : "substitution";
    if (b.refLen == 0) return "insertion";
    if (len == 0) return "deletion";
    return len > b.refLen ? "longer allele" : "shorter allele";
}

static std::string bases(int n) {
    if (n >= 10000) {
        char buf[32];
        snprintf(buf, sizeof(buf), "%.1f kb", n / 1000.0);
        return buf;
    }
    return Utils::formatNum(n) + " bp";
}

static void tooltip(const State& s, const Pangenome::Window& w, int bi, int ai, const Support* sp) {
    const Pangenome::Bubble& b = w.bubbles[bi];
    ImGui::BeginTooltip();
    ImGui::Text("%s:%s  %s", w.chrom.c_str(), Utils::formatNum(b.pos + 1).c_str(), b.id.c_str());
    if (ai > 0 || b.alleles.size() == 2) {
        const int a = ai > 0 ? ai : 1;
        ImGui::Text("%s, %s (reference %s)", kindOf(b, a), bases(b.alleles[a].len).c_str(), bases(b.refLen).c_str());
        ImGui::Text("%d of %d haplotypes", b.alleles[a].count, b.called);
        std::string names;
        int shown = 0;
        for (size_t h = 0; h < b.gt.size() && shown < 6; ++h)
            if (b.gt[h] == a) { names += (shown ? ", " : "") + s.source->haplotypes[h]; ++shown; }
        if (b.alleles[a].count > shown) names += " ...";
        if (!names.empty()) ImGui::TextDisabled("%s", names.c_str());
    } else {
        ImGui::Text("reference %s, %d of %d haplotypes", bases(b.refLen).c_str(), b.alleles[0].count, b.called);
    }
    if (sp && sp->counted) {
        const int a = (ai > 0 || b.alleles.size() == 2) ? (ai > 0 ? ai : 1) : 0;
        ImGui::Text("Reads: %d of %d across it fit this allele", sp->reads[a], sp->spanning);
        if (a != 0) ImGui::TextDisabled("%d fit the reference, %d fit no allele", sp->reads[0], sp->unmatched);
        else ImGui::TextDisabled("%d fit no allele", sp->unmatched);
    } else if (sp) {
        ImGui::TextDisabled("Reads not counted: alleles of one length, or no read across it");
    }
    if (b.alleles.size() > 2) ImGui::TextDisabled("%d alleles", (int)b.alleles.size());
    if (b.nested > 0) ImGui::TextDisabled("%d sites nested inside", b.nested);
    if (b.level > 0) ImGui::TextDisabled("level %d, inside %s", b.level, b.parent.c_str());
    ImGui::TextDisabled(ai > 0 ? "Click: follow a haplotype with this allele. Double-click: go to it" : "Double-click: go to it");
    if (ai > 0 && b.alleles[ai].len > b.refLen)
        ImGui::TextDisabled("Shift-click: open the insertion in the reads");
    ImGui::EndTooltip();
}

static void centredText(ImDrawList* dl, ImVec2 p0, ImVec2 p1, const std::string& text) {
    const ImVec2 sz = ImGui::CalcTextSize(text.c_str());
    dl->AddText(ImVec2((p0.x + p1.x - sz.x) * 0.5f, (p0.y + p1.y - sz.y) * 0.5f),
                Themes::UI::u32(Themes::UI::palette().textMuted), text.c_str());
}

// Lanes of every bubble, worked out once per window in base pairs, so they do not change as the
// view pans or zooms. Each bubble takes a block of lanes, one per allele drawn; blocks are
// packed left to right among the bubbles of the same level, by the reference span or the longest
// allele, whichever is wider. Bubbles under minPack bases start at the first lane
static void packLanes(State& s) {
    static constexpr int minPack = 20;
    const auto& B = s.window->bubbles;
    s.baseLane.assign(B.size(), 0);
    s.lanesWindow = s.window.get();
    s.lanesAlleles = s.maxAlleles;
    int maxLevel = 0;
    for (const auto& b : B) maxLevel = std::max(maxLevel, b.level);
    struct Active { double end; int base, k; };
    for (int lvl = 0; lvl <= maxLevel; ++lvl) {
        std::vector<Active> active;
        for (size_t i = 0; i < B.size(); ++i) {
            const auto& b = B[i];
            if (b.level != lvl) continue;
            const int size = std::max(b.refLen, b.maxAltLen);
            if (size < minPack) continue;
            int k = 0;  // a deletion is drawn below the backbone and takes no lane here
            for (size_t a = 1; a < b.alleles.size(); ++a) k += b.alleles[a].count > 0 && b.alleles[a].len > 0;
            k = std::min(k, s.maxAlleles);
            if (k == 0) continue;
            const double mid = b.pos + b.refLen * 0.5, pad = std::max(2.0, size / 20.0);
            const double lo = std::min((double)b.pos, mid - b.maxAltLen * 0.5) - pad;
            const double hi = std::max((double)b.end(), mid + b.maxAltLen * 0.5) + pad;
            active.erase(std::remove_if(active.begin(), active.end(), [&](const Active& a) { return a.end <= lo; }), active.end());
            int base = 0;
            for (bool moved = true; moved;) {
                moved = false;
                for (const auto& a : active)
                    if (base < a.base + a.k && a.base < base + k) { base = a.base + a.k; moved = true; }
            }
            s.baseLane[i] = base;
            active.push_back({hi, base, k});
        }
    }
    // Deletions, below the backbone: first lane free over the bases they remove
    s.delLane.assign(B.size(), 0);
    s.delLanes = 0;
    std::vector<double> laneEnd;
    for (size_t i = 0; i < B.size(); ++i) {
        const auto& b = B[i];
        bool del = false;
        for (size_t a = 1; a < b.alleles.size(); ++a) del |= b.alleles[a].count > 0 && b.alleles[a].len == 0;
        if (!del || b.refLen < minPack) continue;
        size_t lane = 0;
        while (lane < laneEnd.size() && laneEnd[lane] > b.pos) ++lane;
        if (lane == laneEnd.size()) laneEnd.push_back(0);
        laneEnd[lane] = b.end() + std::max(2.0, b.refLen / 20.0);
        s.delLane[i] = (int)lane;
        s.delLanes = std::max(s.delLanes, (int)lane + 1);
    }
}

// The allele of bubble b whose length read r fits: its insertions less its deletions across
// the bubble against each allele's length less the reference's. -2 when the read does not span
// the bubble, -1 when no allele fits
static int fitAllele(const Segs::Align& r, const Pangenome::Bubble& b) {
    const int size = std::max(b.refLen, b.maxAltLen);
    const int pad = std::clamp(size / 10, 10, 50);
    const int lo = b.pos - pad, hi = b.end() + pad;
    if ((int)r.pos > lo || (int)r.reference_end < hi) return -2;
    int net = 0;
    for (const auto& ins : r.any_ins)
        if ((int)ins.pos >= lo && (int)ins.pos <= hi) net += (int)ins.length;
    for (size_t k = 1; k < r.blocks.size(); ++k) {
        const int del = std::min((int)r.blocks[k].start, hi) - std::max((int)r.blocks[k - 1].end, lo);
        if (del > 0) net -= del;
    }
    int best = -1, bestOff = INT_MAX;
    for (int a = 0; a < (int)b.alleles.size(); ++a) {
        if (a > 0 && b.alleles[a].count == 0) continue;
        const int off = std::abs(net - (b.alleles[a].len - b.refLen));
        if (off < bestOff || (off == bestOff && best >= 0 && b.alleles[a].count > b.alleles[best].count)) { bestOff = off; best = a; }
    }
    if (best < 0) return -1;
    const int fit = std::max(std::abs(net), std::abs(b.alleles[best].len - b.refLen));
    return bestOff <= std::max(3, (int)(fit * 0.15)) ? best : -1;
}

static bool lengthsDiffer(const Pangenome::Bubble& b) {
    for (const auto& a : b.alleles)
        if (a.count > 0 && a.len != b.refLen) return true;
    return false;
}

// Reads of region sel across bubble b, by the allele whose length they fit (see Support)
static Support countSupport(const Manager::GwPlot* plot, int sel, const Pangenome::Bubble& b) {
    Support sp;
    sp.reads.assign(b.alleles.size(), 0);
    if (!lengthsDiffer(b)) return sp;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        for (const auto& r : cl.readQueue) {
            const int a = fitAllele(r, b);
            if (a == -2) continue;
            ++sp.spanning;
            if (a >= 0) ++sp.reads[a];
            else ++sp.unmatched;
        }
    }
    sp.counted = sp.spanning > 0;
    return sp;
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
    if (s.paths.empty()) return 0;
    std::vector<int> fit(s.pathBubbles.size());
    bool any = false;
    for (size_t k = 0; k < fit.size(); ++k) {
        fit[k] = fitAllele(r, s.pathBubbles[k]);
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
    std::vector<const Segs::Align*> reads;
    int lo = INT_MAX, hi = 0;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        for (const auto& r : cl.readQueue) {
            reads.push_back(&r);
            lo = std::min(lo, (int)r.pos);
            hi = std::max(hi, (int)r.reference_end);
        }
    }
    if (reads.empty() || s.window->chrom != plot->regions[sel].chrom) {
        s.sortNote = "No reads loaded over the bubbles read";
        return false;
    }
    // Bubbles where the reads split: two alleles or more with two reads or more each
    struct Site { const Pangenome::Bubble* b; std::vector<int> fit; int spanning; };
    std::vector<Site> sites;
    for (const auto& b : s.window->bubbles) {
        if (b.end() <= lo || b.pos >= hi || std::max(b.refLen, b.maxAltLen) < 20 || !lengthsDiffer(b)) continue;
        Site site{&b, std::vector<int>(reads.size()), 0};
        std::vector<int> n(b.alleles.size(), 0);
        const std::vector<int> cls = alleleClasses(b);
        for (size_t i = 0; i < reads.size(); ++i) {
            site.fit[i] = fitAllele(*reads[i], b);
            if (site.fit[i] >= 0) site.fit[i] = cls[site.fit[i]];
            if (site.fit[i] >= 0) { ++n[site.fit[i]]; ++site.spanning; }
        }
        if (std::count_if(n.begin(), n.end(), [](int c) { return c >= 2; }) >= 2) sites.push_back(std::move(site));
    }
    if (sites.empty()) {
        s.sortNote = "The reads take one path here: they do not split at any bubble";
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
        if (c.reads >= 2 && s.paths.size() < 8) s.paths.push_back(c.allele);
    if (s.paths.size() < 2) {
        s.paths.clear();
        s.sortNote = "The reads take one path here: they do not split at any bubble";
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
    s.items.clear();
    s.drawnBubbles = s.smallBubbles = s.lanes = 0;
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
        centredText(dl, p0, p1, s.error);
        return;
    }
    if (plot->regions.empty()) {
        centredText(dl, p0, p1, "Open a region to see its pangenome bubbles");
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
    if (s.lanesWindow != s.window.get() || s.lanesAlleles != s.maxAlleles || s.baseLane.size() != B.size()) packLanes(s);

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
    const float laneH = 12.0f, boxH = 7.0f, supH = 11.0f, labelSize = 11.5f;
    const float delLaneH = 8.0f, stripH = 20.0f;
    const int delShown = std::min(s.delLanes, 3);
    const float delZone = delShown > 0 ? delShown * delLaneH + 5.0f : 0.0f;
    const float below = delZone + stripH + 12.0f;
    // Stacks taller than the window are reached with the mouse wheel
    if (hovered && io.MouseWheel != 0.0f) s.scrollY += io.MouseWheel * laneH * 2.0f;
    s.scrollY = std::clamp(s.scrollY, 0.0f, s.scrollMax);
    const float yb = p1.y - below + s.scrollY;   // backbone
    const float top = p0.y + fontH + 6.0f;
    const float stripTop = yb + delZone + 5.0f;
    auto laneY = [&](int lane) { return yb - (lane + 1) * laneH; };
    auto delY = [&](int lane) { return yb + 3.0f + (std::min(lane, 2) + 1) * delLaneH; };
    dl->PushClipRect(p0, p1, true);

    const ImU32 textCol = Themes::UI::u32(pal.textMuted);
    const ImU32 backboneCol = Themes::UI::u32(pal.text, 0.9f);
    const ImU32 accentCol = Themes::UI::u32(pal.accent);
    // The selected haplotype's alleles: the accent, lightened so they stand out without a border
    const ImU32 hapCol = Themes::UI::u32(ImVec4(pal.accent.x + (1 - pal.accent.x) * 0.35f, pal.accent.y + (1 - pal.accent.y) * 0.35f,
                                                pal.accent.z + (1 - pal.accent.z) * 0.35f, 1.0f));
    const ImU32 sampleCol = IM_COL32(40, 175, 108, 255);   // what the reads fit
    const ImU32 sampleFill = IM_COL32(26, 132, 80, 255);   // behind the bright read counts
    const ImU32 countCol = IM_COL32(255, 255, 255, 255);

    // Where the read window stops short of the view (still reading the rest)
    const ImU32 unreadCol = Themes::UI::u32(pal.textMuted, 0.08f);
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
                big[i] = std::max(b.refLen, b.maxAltLen) * ppb >= 5.0;
                if (b.nested > 0 && b.refLen * ppb > 0.35 * W) {
                    opened.insert(b.id);
                    openedHere[i] = 1;
                }
            }
        }
    }

    // Read support for the bubbles drawn, kept until the reads or the view change
    size_t nReads = 0;
    if (s.showSupport) {
        long firstPos = 0;
        for (const auto& cl : plot->collections) {
            if (cl.regionIdx != sel) continue;
            nReads += cl.readQueue.size();
            if (!cl.readQueue.empty()) firstPos += (long)cl.readQueue.front().pos + (long)cl.readQueue.back().reference_end;
        }
        const std::string key = std::to_string((uintptr_t)s.window.get()) + ":" + std::to_string(rs) + "-" + std::to_string(re) +
                                ":" + std::to_string(nReads) + ":" + std::to_string(firstPos);
        if (key != s.supportKey) {
            s.supportKey = key;
            s.support.clear();
        }
        if (nReads > 0)
            for (size_t i = 0; i < B.size(); ++i)
                if (big[i] && !openedHere[i] && !s.support.count((int)i)) s.support[(int)i] = countSupport(plot, sel, B[i]);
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
        float share;
        int lane{0};
    };
    std::vector<Draw> draws;
    for (size_t i = 0; i < B.size(); ++i) {
        if (!big[i] || openedHere[i]) continue;
        const auto& b = B[i];
        const float x0 = X(b.pos), x1 = X(b.end());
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
        const bool mineCut = mine > 0 && mine != del && std::find(order.begin(), order.end(), mine) - order.begin() >= s.maxAlleles;
        if ((int)order.size() > s.maxAlleles) order.resize(s.maxAlleles);
        if (mineCut) order.back() = mine;
        auto add = [&](int a, int lane, bool arc) {
            Draw d;
            d.bi = (int)i;
            d.ai = a;
            d.x0 = x0;
            d.x1 = x1;
            d.share = b.called > 0 ? (float)b.alleles[a].count / (float)b.called : 0.0f;
            d.arc = arc;
            const float mid = (d.x0 + d.x1) * 0.5f;
            const float bw = arc ? std::max(6.0f, x1 - x0) : std::max(5.0f, (float)(b.alleles[a].len * ppb));
            d.boxL = mid - bw * 0.5f;
            d.boxR = mid + bw * 0.5f;
            d.lane = lane;
            if (!arc) s.lanes = std::max(s.lanes, lane + 1);
            if (std::max(d.x1, d.boxR) < p0.x || std::min(d.x0, d.boxL) > p1.x) return;
            draws.push_back(d);
        };
        int rank = 0;
        for (int a : order) add(a, s.baseLane[i] + rank++, false);
        if (del > 0) add(del, s.delLane[i], true);
    }

    // Small bubbles, by bin of the genome: bins are a power of two bases wide and start at fixed
    // positions, so the marks pan with the view. Single-base differences are bars below, the
    // site with the largest non-reference share in each bin; the rest are ticks above
    struct Bar { float x; int bubble; float share; bool mine; };
    std::vector<Bar> bars, ticks;
    long binBp = 1;
    while (binBp * ppb < 1.0) binBp <<= 1;
    {
        long lastBar = -1, lastTick = -1;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!eligible[i] || big[i]) continue;
            const auto& b = B[i];
            const long bin = (long)(b.pos + b.refLen / 2) / binBp;
            if ((bin + 1) * binBp < rs || bin * binBp > re) continue;
            ++s.smallBubbles;
            bool snv = false;
            if (b.refLen == 1)
                for (size_t a = 1; a < b.alleles.size(); ++a) snv |= b.alleles[a].count > 0 && b.alleles[a].base != 0;
            const float share = b.called > 0 ? (float)(b.called - b.alleles[0].count) / (float)b.called : 0.0f;
            const bool mine = s.hap >= 0 && s.hap < (int)b.gt.size() && b.gt[s.hap] > 0;
            std::vector<Bar>& v = snv ? bars : ticks;
            long& last = snv ? lastBar : lastTick;
            if (bin != last) {
                v.push_back({X(binBp == 1 ? b.pos + b.refLen * 0.5 : (bin + 0.5) * (double)binBp), (int)i, share, mine});
                last = bin;
            } else {
                Bar& bar = v.back();
                if (share > bar.share) { bar.share = share; bar.bubble = (int)i; }
                bar.mine |= mine;
            }
        }
    }
    auto baseCol = [&](char c) {
        const auto& t = plot->opts.theme;
        return skToU32(c == 'A' ? t.fcA : c == 'C' ? t.fcC : c == 'G' ? t.fcG : c == 'T' ? t.fcT : t.fcN, 255);
    };
    const float barW = binBp == 1 ? std::max(1.0f, (float)ppb - (ppb > 3.0 ? 1.0f : 0.0f)) : 1.0f;
    dl->AddLine(ImVec2(p0.x, stripTop - 1.0f), ImVec2(p1.x, stripTop - 1.0f), Themes::UI::u32(pal.textMuted, 0.18f), 1.0f);
    for (const Bar& bar : bars) {
        if (bar.x < p0.x - barW || bar.x > p1.x + barW) continue;
        const auto& b = B[bar.bubble];
        const float xl = std::floor(bar.x - barW * 0.5f), xr = xl + barW;
        float y = stripTop;
        for (size_t a = 1; a < b.alleles.size(); ++a) {
            if (b.alleles[a].count == 0 || b.alleles[a].base == 0 || b.called == 0) continue;
            const float h = std::max(2.0f, (float)b.alleles[a].count / (float)b.called * stripH);
            dl->AddRectFilled(ImVec2(xl, y), ImVec2(xr, std::min(y + h, stripTop + stripH)), baseCol(b.alleles[a].base));
            y += h;
        }
        if (bar.mine) dl->AddRectFilled(ImVec2(xl - 1.0f, stripTop + stripH + 2.0f), ImVec2(xr + 1.0f, stripTop + stripH + 5.0f), hapCol);
    }
    const float tickBase = yb - 2.0f;
    for (const Bar& bar : ticks) {
        if (bar.x < p0.x - 1 || bar.x > p1.x + 1) continue;
        const auto& b = B[bar.bubble];
        ImU32 col = Themes::UI::u32(pal.textMuted, 0.85f);
        if (bar.mine) col = hapCol;
        else if (b.maxAltLen > b.refLen) col = skToU32(plot->opts.theme.fcIns, 230);  // longer: insertion
        else if (b.maxAltLen < b.refLen) col = skToU32(plot->opts.theme.fcDel, 230);  // shorter: deletion
        dl->AddLine(ImVec2(bar.x, tickBase), ImVec2(bar.x, tickBase - 3.0f - bar.share * 7.0f), col, 1.0f);
    }

    dl->AddLine(ImVec2(p0.x, yb), ImVec2(p1.x, yb), backboneCol, 2.0f);

    // Reference nodes of the big bubbles, then the alleles
    for (size_t i = 0; i < B.size(); ++i) {
        if (!big[i]) continue;
        const auto& b = B[i];
        const float x0 = X(b.pos), x1 = X(b.end());
        if (x1 < p0.x || x0 > p1.x) continue;
        ++s.drawnBubbles;
        if (openedHere[i]) {  // a bracket over the bubbles nested in it
            const float y = top + 3.0f;
            const ImU32 col = Themes::UI::u32(pal.textMuted, 0.6f);
            dl->AddLine(ImVec2(x0, y), ImVec2(x1, y), col, 1.0f);
            dl->AddLine(ImVec2(x0, y), ImVec2(x0, y + 5.0f), col, 1.0f);
            dl->AddLine(ImVec2(x1, y), ImVec2(x1, y + 5.0f), col, 1.0f);
            s.items.push_back({(int)i, 0, ImVec2(x0, y - 3), ImVec2(x1, y + 6)});
            continue;
        }
        if (b.refLen > 0 && x1 - x0 >= 1.0f) {
            const float h = 3.0f + (b.level > 0 ? 0.0f : 1.0f);
            dl->AddRectFilled(ImVec2(x0, yb - h), ImVec2(std::max(x1, x0 + 2.0f), yb + h), backboneCol, 2.0f);
            s.items.push_back({(int)i, 0, ImVec2(x0, yb - h - 2), ImVec2(std::max(x1, x0 + 2.0f), yb + h + 2)});
        }
    }
    // h: the node's height
    auto drawAllele = [&](const Draw& d, ImU32 edgeCol, float thick, ImU32 fillCol, float h) {
        if (d.arc) {  // under the bases it removes
            const float y = delY(d.lane);
            const float r = std::min(6.0f, (d.boxR - d.boxL) * 0.5f);
            dl->PathLineTo(ImVec2(d.boxL, yb));
            dl->PathBezierCubicCurveTo(ImVec2(d.boxL, y), ImVec2(d.boxL, y), ImVec2(d.boxL + r, y));
            dl->PathLineTo(ImVec2(d.boxR - r, y));
            dl->PathBezierCubicCurveTo(ImVec2(d.boxR, y), ImVec2(d.boxR, y), ImVec2(d.boxR, yb));
            dl->PathStroke(edgeCol, 0, thick);
            return;
        }
        const float y = laneY(d.lane);
        dl->AddBezierCubic(ImVec2(d.x0, yb), ImVec2(d.x0, y), ImVec2(d.x0, y), ImVec2(d.boxL, y), edgeCol, thick);
        dl->AddBezierCubic(ImVec2(d.boxR, y), ImVec2(d.x1, y), ImVec2(d.x1, y), ImVec2(d.x1, yb), edgeCol, thick);
        dl->AddRectFilled(ImVec2(d.boxL, y - h * 0.5f), ImVec2(d.boxR, y + h * 0.5f), fillCol, 3.0f);
    };
    auto isHap = [&](const Draw& d) { return s.hap >= 0 && s.hap < (int)B[d.bi].gt.size() && B[d.bi].gt[s.hap] == d.ai; };
    for (const auto& d : draws) {
        if (d.arc) {
            const float y = delY(d.lane);
            drawAllele(d, Themes::UI::u32(pal.text, 0.45f + 0.5f * d.share), 1.5f + 1.5f * d.share, 0, 0);
            s.items.push_back({d.bi, d.ai, ImVec2(d.boxL - 3, yb + 2), ImVec2(d.boxR + 3, y + 4)});
        } else {
            const float y = laneY(d.lane);
            const float alpha = 0.35f + 0.65f * d.share;
            drawAllele(d, Themes::UI::u32(pal.textMuted, alpha), 1.0f + 2.0f * d.share, Themes::UI::u32(pal.textMuted, alpha), boxH);
            s.items.push_back({d.bi, d.ai, ImVec2(d.boxL - 2, y - boxH * 0.5f - 2), ImVec2(d.boxR + 2, y + boxH * 0.5f + 2)});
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
        float x = p0.x;
        for (const auto& o : off) {
            if (o.first > x) dl->AddLine(ImVec2(x, yb), ImVec2(o.first, yb), hapCol, 3.0f);
            x = std::max(x, o.second);
        }
        if (x < p1.x) dl->AddLine(ImVec2(x, yb), ImVec2(p1.x, yb), hapCol, 3.0f);
        for (const auto& d : draws)
            if (isHap(d)) drawAllele(d, hapCol, 2.5f, hapCol, boxH + 2.0f);
    }

    // What the reads support: their alleles in the sample's colour, the read count in bright
    // text at the middle of each, and a line just above the backbone that leaves it where no
    // read fits the reference
    if (s.showSupport && nReads > 0) {
        std::vector<std::pair<float, float>> off;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!big[i] || openedHere[i] || B[i].level != 0) continue;
            const Support* sp = supportOf((int)i);
            if (!sp || !sp->counted || sp->reads[0] > 0 || sp->spanning - sp->unmatched == 0) continue;
            off.emplace_back(X(B[i].pos), std::max(X(B[i].end()), X(B[i].pos)));
        }
        std::sort(off.begin(), off.end());
        const float y = yb - 3.5f;
        float x = p0.x;
        for (const auto& o : off) {
            if (o.first > x) dl->AddLine(ImVec2(x, y), ImVec2(o.first, y), sampleCol, 2.0f);
            x = std::max(x, o.second);
        }
        if (x < p1.x) dl->AddLine(ImVec2(x, y), ImVec2(p1.x, y), sampleCol, 2.0f);
        ImFont* font = ImGui::GetFont();
        for (const auto& d : draws) {
            const Support* sp = supportOf(d.bi);
            if (!sp || !sp->counted || sp->reads[d.ai] == 0) continue;
            const float frac = (float)sp->reads[d.ai] / (float)sp->spanning;
            const bool hap = isHap(d);
            const float cy = d.arc ? delY(d.lane) : laneY(d.lane);
            drawAllele(d, hap ? hapCol : sampleCol, 1.5f + 1.5f * frac, sampleFill, supH);
            if (hap && !d.arc)  // both: the haplotype's colour along the foot of the node
                dl->AddRectFilled(ImVec2(d.boxL, cy + supH * 0.5f - 2.0f), ImVec2(d.boxR, cy + supH * 0.5f), hapCol, 2.0f);
            // The count on a pill of its own where the node is too narrow, and kept in view
            char label[16];
            snprintf(label, sizeof(label), "%d", sp->reads[d.ai]);
            const ImVec2 ts = font->CalcTextSizeA(labelSize, FLT_MAX, 0.0f, label);
            const float hw = ts.x * 0.5f + 3.0f;
            const float lo = std::max(d.boxL, p0.x) + hw, hi = std::min(d.boxR, p1.x) - hw;
            const float cx = lo <= hi ? std::clamp((d.boxL + d.boxR) * 0.5f, lo, hi) : (d.boxL + d.boxR) * 0.5f;
            dl->AddRectFilled(ImVec2(cx - hw, cy - supH * 0.5f), ImVec2(cx + hw, cy + supH * 0.5f), sampleFill, 3.0f);
            dl->AddText(font, labelSize, ImVec2(cx - ts.x * 0.5f, cy - ts.y * 0.5f), countCol, label);
        }
        // Legend
        const float lx = p0.x + 6.0f, lyy = p0.y + 4.0f, sq = fontH * 0.6f;
        dl->AddRectFilled(ImVec2(lx, lyy + 2), ImVec2(lx + sq, lyy + 2 + sq), sampleCol, 2.0f);
        dl->AddText(ImVec2(lx + sq + 5.0f, lyy), textCol, "alleles the reads fit, with read counts");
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

    s.scrollMax = std::max(0.0f, (s.lanes + 1) * laneH - (p1.y - below - top));
    if (s.scrollY < s.scrollMax) {  // more above
        const char* t = "more above: scroll";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 6.0f, p0.y + 4.0f), textCol, t);
    }
    if (s.job) {
        const char* t = "Reading ...";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 4.0f, p1.y - fontH - 2.0f), textCol, t);
    }
    dl->PopClipRect();

    // Hover and clicks: an allele or reference node, else a bar or tick of the small ones
    if (!hovered) return;
    const ImVec2 m = io.MousePos;
    int hb = -1, ha = 0;
    for (auto it = s.items.rbegin(); it != s.items.rend(); ++it) {
        if (m.x >= it->min.x && m.x <= it->max.x && m.y >= it->min.y && m.y <= it->max.y) {
            hb = it->bubble;
            ha = it->allele;
            dl->AddRect(it->min, it->max, accentCol, 3.0f);
            break;
        }
    }
    if (hb < 0) {
        const std::vector<Bar>* near = nullptr;
        if (m.y >= stripTop - 2 && m.y <= stripTop + stripH + 2) near = &bars;
        else if (m.y >= tickBase - 12 && m.y <= tickBase + 1) near = &ticks;
        if (near) {
            float best = std::max(3.0f, barW * 0.5f);
            for (const Bar& bar : *near)
                if (std::fabs(bar.x - m.x) <= best) { best = std::fabs(bar.x - m.x); hb = bar.bubble; }
            if (hb >= 0 && B[hb].alleles.size() == 2) ha = 1;
        }
    }
    if (hb < 0) {
        if (clicked) s.hap = -1;  // a click off the alleles lets go of the haplotype
        return;
    }
    tooltip(s, w, hb, ha, supportOf(hb));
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
        const int pad = std::max(50, std::max(b.refLen, b.maxAltLen));
        execCommand(plot, "goto " + w.chrom + ":" + std::to_string(std::max(1, b.pos - pad)) + "-" + std::to_string(b.end() + pad), redraw);
    } else if (clicked && ha > 0) {
        if (io.KeyShift && b.alleles[ha].len > b.refLen) {
            plot->toggleExpandedInsertion(rgn.chrom, b.pos);
            redraw = true;
        } else {
            // The next haplotype with this allele after the one selected
            const int n = (int)b.gt.size();
            for (int k = 1; k <= n; ++k) {
                const int h = ((s.hap < 0 ? -1 : s.hap) + k) % n;
                if (b.gt[h] == ha) { s.hap = h; break; }
            }
        }
    }
}

}  // namespace PangenomeView

void drawImGuiPangenome(Manager::GwPlot* plot, bool& redraw) {
    using namespace PangenomeView;
    if (!plot->pangenomeOpen) return;
    State& s = state();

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
    }
    if (want != s.path) {
        reset();
        s.path = want;
        s.name = name;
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
        auto covers = [&](const std::string& chrom, int start, int end) {
            return chrom == r.chrom && start <= std::max(0, r.start) && end >= r.end;
        };
        if (span > 0 && span <= maxSpan && !(s.window && covers(s.window->chrom, s.window->start, s.window->end))) {
            if (!s.job) startJob(s, r.chrom, r.start - span / 2, r.end + span / 2);
            else if (!covers(s.job->chrom, s.job->start, s.job->end)) s.job->cancel = true;
        }
    }
    if (s.job) plot->requestUiWake(ImGui::GetTime() + 0.05);

    ImGuiIO& io = ImGui::GetIO();
    // Opens across the bottom of the alignment view; x inside it is the view's own (drawCanvas)
    const float dw = plot->drawingWidth() / plot->monitorScale;
    const float h = std::min(260.0f, io.DisplaySize.y * 0.4f);
    ImGui::SetNextWindowPos(ImVec2(0, io.DisplaySize.y - h - 70.0f), ImGuiCond_Appearing);
    ImGui::SetNextWindowSize(ImVec2(dw, h), ImGuiCond_Appearing);
    ImGui::SetNextWindowSizeConstraints(ImVec2(260, 140), ImVec2(io.DisplaySize.x, io.DisplaySize.y));
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse;
    const bool visible = Themes::UI::begin("Pangenome", &plot->pangenomeOpen, flags);
    if (closeOnEscape(&plot->pangenomeOpen)) redraw = true;
    if (visible) {
        const ImGuiStyle& style = ImGui::GetStyle();
        const std::string current = s.hap >= 0 && s.source && s.hap < (int)s.source->haplotypes.size() ? s.source->haplotypes[s.hap] : "No haplotype";
        ImGui::SetNextItemWidth(ImGui::CalcTextSize("HG00000#2 (0000)").x + ImGui::GetFrameHeight() + style.FramePadding.x * 2);
        if (ImGui::BeginCombo("##pangenome_hap", current.c_str())) {
            if (ImGui::Selectable("No haplotype", s.hap < 0)) s.hap = -1;
            for (int h : s.haplotypes)
                if (ImGui::Selectable(s.source->haplotypes[h].c_str(), s.hap == h)) s.hap = h;
            ImGui::EndCombo();
        }
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("Haplotype whose path through the bubbles is drawn in the accent colour.\nClick an allele to pick one that takes it; click off the alleles for none");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::CalcTextSize("00 alleles").x + style.FramePadding.x * 2 + 110.0f);
        ImGui::SliderInt("##pangenome_alleles", &s.maxAlleles, 1, 12, s.maxAlleles == 1 ? "%d allele" : "%d alleles");
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("Alternative alleles drawn per bubble, commonest first");
        ImGui::SameLine();
        ImGui::Checkbox("Read support", &s.showSupport);
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort))
            ImGui::SetTooltip("Count the loaded reads on the alleles of each bubble, by the length of\n"
                              "their insertions and deletions across it, and draw the alleles they support");
        ImGui::SameLine();
        {
            const bool can = !plot->regions.empty() && plot->mode == Manager::SINGLE;
            const int sel = can && plot->regionSelection >= 0 && plot->regionSelection < (int)plot->regions.size() ? plot->regionSelection : 0;
            bool sorted = can && Utils::sortGroup(plot->regions[sel].sortOption) == Utils::SortType::PANGENOME;
            ImGui::BeginDisabled(!can);
            if (ImGui::Checkbox("Sort reads", &sorted)) execCommand(plot, sorted ? "sort pangenome" : "sort none", redraw);
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Group the reads by the path they take through the bubbles where they split\n"
                                  "('sort pangenome'). Unticking resets the view, including filters");
            // Paths are made from the reads loaded: make them again once the view has left those
            if (sorted && s.window && !s.job && s.window->chrom == plot->regions[sel].chrom &&
                (s.pathsChrom != plot->regions[sel].chrom || plot->regions[sel].start >= s.pathsEnd || plot->regions[sel].end <= s.pathsStart)) {
                const std::string key = plot->regions[sel].chrom + ":" + std::to_string(plot->regions[sel].start);
                if (key != s.pathsTried) {
                    s.pathsTried = key;
                    execCommand(plot, "sort pangenome", redraw);
                }
            }
        }
        std::string status;
        if (s.window) status = Utils::formatNum(s.drawnBubbles) + " bubbles, " + Utils::formatNum(s.smallBubbles) + " small sites  |  ";
        status += s.name;
        const float tw = ImGui::CalcTextSize(status.c_str()).x;
        ImGui::SameLine();
        const float x = ImGui::GetWindowContentRegionMax().x - tw;
        if (x > ImGui::GetCursorPosX()) {
            ImGui::SetCursorPosX(x);
            ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("%s", status.c_str());
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", s.path.c_str());
        } else {
            ImGui::NewLine();
        }
        ImGui::PushStyleColor(ImGuiCol_ChildBg,
                              Themes::UI::palette().light ? ImVec4(1, 1, 1, 1) : ImVec4(0, 0, 0, 1));
        const bool open = ImGui::BeginChild("##pangenome_plot", ImVec2(0, 0), ImGuiChildFlags_None,
                                            ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse | ImGuiWindowFlags_NoMove);
        ImGui::PopStyleColor();
        if (open) drawCanvas(plot, redraw);
        ImGui::EndChild();
    }
    ImGui::End();
}

}  // namespace Menu
