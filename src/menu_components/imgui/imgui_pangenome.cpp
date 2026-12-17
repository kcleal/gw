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
            int k = 0;
            for (size_t a = 1; a < b.alleles.size(); ++a) k += b.alleles[a].count > 0;
            k = std::clamp(k, 1, s.maxAlleles);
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
}

// Reads of region sel across bubble b, by the allele whose length they fit (see Support)
static Support countSupport(const Manager::GwPlot* plot, int sel, const Pangenome::Bubble& b) {
    Support sp;
    sp.reads.assign(b.alleles.size(), 0);
    bool differ = false;
    for (const auto& a : b.alleles) differ |= a.count > 0 && a.len != b.refLen;
    if (!differ) return sp;
    const int size = std::max(b.refLen, b.maxAltLen);
    const int pad = std::clamp(size / 10, 10, 50);
    const int lo = b.pos - pad, hi = b.end() + pad;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel) continue;
        for (const auto& r : cl.readQueue) {
            if ((int)r.pos > lo || (int)r.reference_end < hi) continue;
            int net = 0;
            for (const auto& ins : r.any_ins)
                if ((int)ins.pos >= lo && (int)ins.pos <= hi) net += (int)ins.length;
            for (size_t k = 1; k < r.blocks.size(); ++k) {
                const int del = std::min((int)r.blocks[k].start, hi) - std::max((int)r.blocks[k - 1].end, lo);
                if (del > 0) net -= del;
            }
            ++sp.spanning;
            int best = -1, bestOff = INT_MAX;
            for (int a = 0; a < (int)b.alleles.size(); ++a) {
                if (a > 0 && b.alleles[a].count == 0) continue;
                const int off = std::abs(net - (b.alleles[a].len - b.refLen));
                if (off < bestOff || (off == bestOff && best >= 0 && b.alleles[a].count > b.alleles[best].count)) { bestOff = off; best = a; }
            }
            const int fit = best < 0 ? 0 : std::max(std::abs(net), std::abs(b.alleles[best].len - b.refLen));
            if (best >= 0 && bestOff <= std::max(3, (int)(fit * 0.15))) ++sp.reads[best];
            else ++sp.unmatched;
        }
    }
    sp.counted = sp.spanning > 0;
    return sp;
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
    const bool clicked = ImGui::IsItemClicked(ImGuiMouseButton_Left);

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

    // Heights are fixed, so nothing moves vertically as bubbles come into view
    const float fontH = ImGui::GetFontSize();
    const float stripH = 26.0f;
    const float laneH = 15.0f, boxH = 9.0f;
    // Stacks taller than the window are reached with the mouse wheel
    if (hovered && ImGui::GetIO().MouseWheel != 0.0f) s.scrollY += ImGui::GetIO().MouseWheel * laneH * 2.0f;
    s.scrollY = std::clamp(s.scrollY, 0.0f, s.scrollMax);
    const float yb = p1.y - stripH - 12.0f + s.scrollY;   // backbone
    const float top = p0.y + fontH + 6.0f;
    auto laneY = [&](int lane) { return yb - (lane + 1) * laneH; };
    dl->PushClipRect(p0, p1, true);

    const ImU32 textCol = Themes::UI::u32(pal.textMuted);
    const ImU32 backboneCol = Themes::UI::u32(pal.text, 0.9f);
    const ImU32 accentCol = Themes::UI::u32(pal.accent);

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
    const ImU32 sampleCol = IM_COL32(40, 175, 108, 255);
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

    // Alleles of the big bubbles, each in its bubble's block of lanes: those the reads fit
    // first, then the commonest
    struct Draw {
        int bi, ai;
        float x0, x1;         // the bubble on the backbone
        float boxL, boxR;     // the allele's node; unused for an arc
        bool arc;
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
        for (int a = 1; a < (int)b.alleles.size(); ++a) if (b.alleles[a].count > 0) order.push_back(a);
        const Support* bsp = supportOf((int)i);
        std::stable_sort(order.begin(), order.end(), [&](int l, int r) {
            const int rl = bsp && bsp->counted ? bsp->reads[l] : 0, rr = bsp && bsp->counted ? bsp->reads[r] : 0;
            return rl != rr ? rl > rr : b.alleles[l].count > b.alleles[r].count; });
        const bool mineCut = mine > 0 && std::find(order.begin(), order.end(), mine) - order.begin() >= s.maxAlleles;
        if ((int)order.size() > s.maxAlleles) order.resize(s.maxAlleles);
        if (mineCut) order.back() = mine;
        int rank = 0;
        for (int a : order) {
            Draw d;
            d.bi = (int)i;
            d.ai = a;
            d.x0 = x0;
            d.x1 = x1;
            d.share = b.called > 0 ? (float)b.alleles[a].count / (float)b.called : 0.0f;
            d.arc = b.alleles[a].len == 0;
            const float mid = (d.x0 + d.x1) * 0.5f;
            const float bw = std::max(5.0f, (float)(b.alleles[a].len * ppb));
            d.boxL = mid - bw * 0.5f;
            d.boxR = mid + bw * 0.5f;
            d.lane = s.baseLane[i] + rank++;
            s.lanes = std::max(s.lanes, d.lane + 1);
            if (std::max(d.x1, d.boxR) < p0.x || std::min(d.x0, d.boxL) > p1.x) continue;
            draws.push_back(d);
        }
    }

    dl->AddLine(ImVec2(p0.x, yb), ImVec2(p1.x, yb), backboneCol, 2.0f);

    // Small bubbles: the largest non-reference share in each bin of the genome. Bins are a
    // power of two bases wide and start at fixed positions, so the bars pan with the view
    struct Bar { float x; int bubble; float share; bool mine; };
    std::vector<Bar> bars;
    {
        long binBp = 1;
        while (binBp * ppb < 1.0) binBp <<= 1;
        long lastBin = -1;
        for (size_t i = 0; i < B.size(); ++i) {
            if (!eligible[i] || big[i]) continue;
            const auto& b = B[i];
            const long bin = (long)(b.pos + b.refLen / 2) / binBp;
            if ((bin + 1) * binBp < rs || bin * binBp > re) continue;
            ++s.smallBubbles;
            const float share = b.called > 0 ? (float)(b.called - b.alleles[0].count) / (float)b.called : 0.0f;
            const bool mine = s.hap >= 0 && s.hap < (int)b.gt.size() && b.gt[s.hap] > 0;
            if (bin != lastBin) {
                bars.push_back({X((bin + 0.5) * (double)binBp), (int)i, share, mine});
                lastBin = bin;
            } else {
                Bar& bar = bars.back();
                if (share > bar.share) { bar.share = share; bar.bubble = (int)i; }
                bar.mine |= mine;
            }
        }
    }
    const float stripTop = yb + 5.0f;
    for (const Bar& bar : bars) {
        if (bar.x < p0.x - 1 || bar.x > p1.x + 1) continue;
        const auto& b = B[bar.bubble];
        ImU32 col = Themes::UI::u32(pal.textMuted, 0.85f);
        if (bar.mine) col = accentCol;
        else if (b.maxAltLen > b.refLen) col = skToU32(plot->opts.theme.fcIns, 215);  // longer: insertion
        else if (b.maxAltLen < b.refLen) col = skToU32(plot->opts.theme.fcDel, 215);  // shorter: deletion
        dl->AddLine(ImVec2(bar.x, stripTop), ImVec2(bar.x, stripTop + std::max(2.0f, bar.share * stripH)), col, 1.0f);
    }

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
            const float h = 3.5f + (b.level > 0 ? 0.0f : 1.0f);
            dl->AddRectFilled(ImVec2(x0, yb - h), ImVec2(std::max(x1, x0 + 2.0f), yb + h), backboneCol, 2.0f);
            s.items.push_back({(int)i, 0, ImVec2(x0, yb - h - 2), ImVec2(std::max(x1, x0 + 2.0f), yb + h + 2)});
        }
    }
    auto drawAllele = [&](const Draw& d, ImU32 edgeCol, float thick, ImU32 fillCol, bool fill) {
        const float y = laneY(d.lane);
        if (d.arc) {
            const float cy = yb - (yb - y) * 4.0f / 3.0f;
            dl->AddBezierCubic(ImVec2(d.x0, yb), ImVec2(d.x0, cy), ImVec2(d.x1, cy), ImVec2(d.x1, yb), edgeCol, thick);
            return;
        }
        dl->AddBezierCubic(ImVec2(d.x0, yb), ImVec2(d.x0, y), ImVec2(d.x0, y), ImVec2(d.boxL, y), edgeCol, thick);
        dl->AddBezierCubic(ImVec2(d.boxR, y), ImVec2(d.x1, y), ImVec2(d.x1, y), ImVec2(d.x1, yb), edgeCol, thick);
        const ImVec2 a(d.boxL, y - boxH * 0.5f), b(d.boxR, y + boxH * 0.5f);
        if (fill) dl->AddRectFilled(a, b, fillCol, 3.0f);
        else dl->AddRect(a, b, edgeCol, 3.0f, 0, thick);
    };
    for (const auto& d : draws) {
        const float y = laneY(d.lane);
        const float alpha = 0.35f + 0.65f * d.share;
        drawAllele(d, Themes::UI::u32(pal.textMuted, alpha), 1.0f + 2.0f * d.share, Themes::UI::u32(pal.textMuted, alpha), true);
        if (d.arc) s.items.push_back({d.bi, d.ai, ImVec2(d.x0 - 3, y - 4), ImVec2(std::max(d.x1, d.x0 + 6.0f) + 3, y + 4)});
        else s.items.push_back({d.bi, d.ai, ImVec2(d.boxL - 2, y - boxH * 0.5f - 2), ImVec2(d.boxR + 2, y + boxH * 0.5f + 2)});
    }

    // What the reads support: their alleles filled and outlined in the sample's colour with the
    // read count beside them, and a line just above the backbone that leaves it where no read
    // fits the reference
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
        for (const auto& d : draws) {
            const Support* sp = supportOf(d.bi);
            if (!sp || !sp->counted || sp->reads[d.ai] == 0) continue;
            const float frac = (float)sp->reads[d.ai] / (float)sp->spanning;
            const ImU32 fill = (sampleCol & 0x00FFFFFF) | ((ImU32)(255 * (0.35f + 0.6f * frac)) << 24);
            drawAllele(d, sampleCol, 1.5f + 2.0f * frac, fill, true);
            char label[16];
            snprintf(label, sizeof(label), "%d", sp->reads[d.ai]);
            const float ly = laneY(d.lane) - fontH * 0.5f;
            if (d.arc) dl->AddText(ImVec2((d.x0 + d.x1) * 0.5f + 4.0f, ly - 2.0f), sampleCol, label);
            else dl->AddText(ImVec2(d.boxR + 4.0f, ly), sampleCol, label);
        }
        // Legend
        const float lx = p0.x + 6.0f, lyy = p0.y + 4.0f, sq = fontH * 0.6f;
        dl->AddRectFilled(ImVec2(lx, lyy + 2), ImVec2(lx + sq, lyy + 2 + sq), sampleCol, 2.0f);
        dl->AddText(ImVec2(lx + sq + 5.0f, lyy), textCol, "alleles the reads fit, with read counts");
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
            if (o.first > x) dl->AddLine(ImVec2(x, yb), ImVec2(o.first, yb), accentCol, 3.0f);
            x = std::max(x, o.second);
        }
        if (x < p1.x) dl->AddLine(ImVec2(x, yb), ImVec2(p1.x, yb), accentCol, 3.0f);
        for (const auto& d : draws)
            if (s.hap < (int)B[d.bi].gt.size() && B[d.bi].gt[s.hap] == d.ai) drawAllele(d, accentCol, 2.5f, 0, false);
    }

    s.scrollMax = std::max(0.0f, (s.lanes + 1) * laneH - (p1.y - stripH - 12.0f - top));
    if (s.scrollY < s.scrollMax) {  // more above
        const char* t = "more above: scroll";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 6.0f, p0.y + 4.0f), textCol, t);
    }
    if (s.job) {
        const char* t = "Reading ...";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 4.0f, p1.y - fontH - 2.0f), textCol, t);
    }
    dl->PopClipRect();

    // Hover and clicks: an allele or reference node, else the small-variant strip
    if (!hovered) return;
    const ImVec2 m = ImGui::GetIO().MousePos;
    int hb = -1, ha = 0;
    for (auto it = s.items.rbegin(); it != s.items.rend(); ++it) {
        if (m.x >= it->min.x && m.x <= it->max.x && m.y >= it->min.y && m.y <= it->max.y) {
            hb = it->bubble;
            ha = it->allele;
            dl->AddRect(it->min, it->max, accentCol, 3.0f);
            break;
        }
    }
    if (hb < 0 && m.y >= stripTop - 2 && m.y <= stripTop + stripH + 2) {
        float best = 3.0f;
        for (const Bar& bar : bars)
            if (std::fabs(bar.x - m.x) <= best) { best = std::fabs(bar.x - m.x); hb = bar.bubble; }
        if (hb >= 0 && B[hb].alleles.size() == 2) ha = 1;
    }
    if (hb < 0) return;
    tooltip(s, w, hb, ha, supportOf(hb));
    const auto& b = B[hb];
    {   // where the bubble lies in the alignment view: a band over the reads at the same x
        const float bx0 = X(b.pos), bx1 = std::max(X(b.end()), bx0 + 2.0f);
        ImGui::GetBackgroundDrawList()->AddRectFilled(ImVec2(bx0, plot->refSpace / ms), ImVec2(bx1, ImGui::GetIO().DisplaySize.y),
                                                      Themes::UI::u32(pal.accent, 0.16f));
    }
    if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) {
        const int pad = std::max(50, std::max(b.refLen, b.maxAltLen));
        execCommand(plot, "goto " + w.chrom + ":" + std::to_string(std::max(1, b.pos - pad)) + "-" + std::to_string(b.end() + pad), redraw);
    } else if (clicked && ha > 0) {
        if (ImGui::GetIO().KeyShift && b.alleles[ha].len > b.refLen) {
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
    const float h = std::min(300.0f, io.DisplaySize.y * 0.45f);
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
            ImGui::SetTooltip("Haplotype whose path through the bubbles is drawn in the accent colour");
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
