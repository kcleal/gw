// imgui_pangenome_rows.cpp
// The rows of the Pangenome window: the sample's haplotypes over the region in view, one above
// the other, each with its variants and how many assemblies of the pangenome have them; and the
// dialog a click on a variant opens. The haplotypes are worked out off the main thread
// (sample_haplotypes.cpp) from the reads loaded.
//
// Included by menu.cpp after imgui_pangenome.cpp, whose helpers it uses.

namespace Menu {
namespace PangenomeView {

namespace SH = SampleHaplotypes;

static bool rowsShown(const Manager::GwPlot* plot) { return state().showRows && !plot->bams.empty(); }

// What the pangenome has to say of a variant
enum class Seen { Common, Rare, Like, Missing, Unknown };
static Seen seenOf(const SH::Variant& v) {
    if (v.called == 0 || v.doubt != SH::Doubt::None || (v.kind == 'B' && !v.inversion() && v.same == 0)) return Seen::Unknown;
    if (v.same == 0) return v.like > 0 ? Seen::Like : Seen::Missing;
    return v.rare() ? Seen::Rare : Seen::Common;
}

static bool inView(const SH::Variant& v, int rs, int re) {
    if (v.inversion()) return v.spanLo < re && v.spanHi > rs;
    return v.pos < re && v.pos + (v.kind == 'D' ? std::max(1, v.len) : 1) > rs;
}

static std::string rowName(const SH::Result& r, int row) {
    if (!r.split) return "Reads";
    return r.tagged ? "HP " + std::to_string(row + 1) : std::string("Hap ") + (char)('A' + row);
}

// What the sample is compared with, in the words that fit the file: a graph is of assemblies
static const char* panelWord(int n) {
    const State& s = state();
    const bool graph = !s.source || s.source->graph;
    return graph ? n == 1 ? "assembly" : "assemblies" : n == 1 ? "haplotype" : "haplotypes";
}

// Height of a row and of all of them, as they are drawn where the window is as high as it needs
// rowBar: of the marks above the line, and again of those below it
constexpr float rowSmall = 11.5f, rowTop = 5.0f, rowUnder = 5.0f, rowBar = 28.0f;
static float rowsHeight(Manager::GwPlot* plot) {
    RowsView& v = state().rows;
    if (v.roomBam != v.bam || v.roomHaps != state().maxHaps) {
        v.roomBam = v.bam;
        v.roomHaps = state().maxHaps;
        v.rowsRoom = 2;
    }
    // Kept as more rows come into view and go again, so that the reads do not move with them
    if (v.result && v.resultBam == v.bam && v.result->split) v.rowsRoom = std::max(v.rowsRoom, v.result->haps);
    return (float)v.rowsRoom * (rowTop + rowBar * 2 + rowUnder);
}

static std::string sizeLabel(const SH::Variant& v) {  // "+92 bp"; of an indel
    if (v.kind == 'D') return "-" + bases(v.len);
    if (v.duplication()) return "dup " + bases(v.len);
    if (v.inversion()) return "inv " + bases(v.spanHi - v.spanLo);
    if (v.len > 0) return "+" + bases(v.len);
    return v.graphLen > 0 ? "+" + bases(v.graphLen) : "+? bp";
}

static std::string variantTitle(const SH::Variant& v) {
    switch (v.kind) {
        case 'S': return "SNV to " + v.seq;
        case 'D': return "Deletion, " + bases(v.len);
        case 'I': return v.duplication() ? "Duplication, " + bases(v.len) : v.len > 0 ? "Insertion, " + bases(v.len) : "Insertion, size not shown by the reads";
        default: return v.inversion() ? "Inversion, " + bases(v.spanHi - v.spanLo) : "Breakpoint";
    }
}

static std::string variantPlace(const SH::Result& r, const SH::Variant& v) {
    if (v.spanLo >= 0) return r.chrom + ":" + Utils::formatNum(v.spanLo + 1) + "-" + Utils::formatNum(v.spanHi);
    std::string s = r.chrom + ":" + Utils::formatNum(v.kind == 'I' ? v.pos : v.pos + 1);
    if (v.kind == 'D' && v.len > 1) s += "-" + Utils::formatNum(v.pos + v.len);
    return s;
}

struct RowColours { ImVec4 bg, ink, muted, missing, rare, ins, base[5]; };  // as in the reads: insertions, and A, C, G, T and N
static RowColours rowColours(const Manager::GwPlot* plot) {
    auto vec = [](SkColor c) { return ImVec4(SkColorGetR(c) / 255.0f, SkColorGetG(c) / 255.0f, SkColorGetB(c) / 255.0f, 1.0f); };
    RowColours c;
    c.bg = vec(plot->opts.theme.bgPaint.getColor());
    c.ink = vec(plot->opts.theme.tcLabels.getColor());
    c.muted = ImVec4(c.ink.x * 0.6f + c.bg.x * 0.4f, c.ink.y * 0.6f + c.bg.y * 0.4f, c.ink.z * 0.6f + c.bg.z * 0.4f, 1.0f);
    const bool light = c.bg.x + c.bg.y + c.bg.z > 1.5f;
    c.missing = light ? ImVec4(0.76f, 0.45f, 0.08f, 1.0f) : ImVec4(0.89f, 0.64f, 0.32f, 1.0f);
    c.rare = light ? ImVec4(0.24f, 0.48f, 0.63f, 1.0f) : ImVec4(0.43f, 0.65f, 0.78f, 1.0f);
    const auto& t = plot->opts.theme;
    c.ins = vec(t.fcIns.getColor());
    const SkPaint* of[5] = {&t.fcA, &t.fcC, &t.fcG, &t.fcT, &t.fcN};
    for (int i = 0; i < 5; ++i) c.base[i] = vec(of[i]->getColor());
    return c;
}
static ImVec4 colourOf(const RowColours& c, Seen s) {
    return s == Seen::Missing || s == Seen::Like ? c.missing : s == Seen::Rare ? c.rare : c.muted;
}

// "In 22 of 89 assemblies", and what else is known of it there
static void seenText(const RowColours& c, const SH::Variant& v) {
    const Seen s = seenOf(v);
    if (v.doubt != SH::Doubt::None) {
        ImGui::Text("Not certain to be real");
        ImGui::TextDisabled("None of %d %s %s", v.called, panelWord(v.called), v.called == 1 ? "has it" : "have it");
        ImGui::TextDisabled("%s", v.doubt == SH::Doubt::Repeat ? "Short reads are often misplaced in a repeat like this" :
                                  v.doubt == SH::Doubt::Few ? "Few reads show it" : "Only some of the reads show it, as errors do");
        return;
    }
    if (s == Seen::Unknown) {
        ImGui::TextDisabled(v.called == 0 ? "Nothing in the pangenome can be compared here" : "The reads do not show enough of it to compare");
        return;
    }
    if (v.same > 0)
        ImGui::TextColored(s == Seen::Rare ? c.rare : c.ink, "In %d of %d %s%s", v.same, v.called, panelWord(v.called), s == Seen::Rare ? ", so rare among them" : "");
    else
        ImGui::TextColored(c.missing, "Not in the pangenome: none of %d %s %s", v.called, panelWord(v.called), v.called == 1 ? "has it" : "have it");
    if (v.len == 0 && v.kind == 'I' && v.graphLen > 0) ImGui::TextDisabled("It is %s in those", bases(v.graphLen).c_str());
    if (v.like > 0) {
        const std::string size = v.kind == 'S' || v.likeLen <= 0 ? "" : (v.same > 0 ? ", " : ", the closest ") + bases(v.likeLen);
        ImGui::TextDisabled(v.same > 0 ? "%d more %s a similar one%s" : "%d %s a similar one%s", v.like, v.like == 1 ? "has" : "have", size.c_str());
    }
}

// The reads with it, a line for each haplotype that has some across it
static void readsText(const SH::Result& r, const SH::Variant& v, int row) {
    const SH::Site& site = r.sites[(size_t)v.site];
    if (r.split) {
        int with[SH::mostHaps + 1] = {0}, of[SH::mostHaps + 1] = {0};
        for (const auto& o : site.obs) {
            const int h = r.side[(size_t)o.first];
            ++of[h];
            with[h] += o.second;
        }
        for (int h = 1; h <= r.haps; ++h)
            if (of[h] > 0) ImGui::Text("%s: %d of %d reads", rowName(r, h - 1).c_str(), with[h], of[h]);
        if (of[0] > 0) ImGui::TextDisabled("Unassigned: %d of %d reads", with[0], of[0]);
    } else {
        ImGui::Text("%d of %d reads", site.n, site.of);
    }
    if (site.copies > 0) ImGui::TextDisabled("Told by how often its bases are read, as no\nshort read crosses it whole");
    if (v.loose && r.haps == 2) ImGui::TextDisabled("Could as well be on %s: no read links it\nto the variants beside it", rowName(r, 1 - row).c_str());
}

// The base change or, of a short indel, its bases: "SNV A>G", "Insertion, 2 bp (AT)"
static std::string variantChange(const SH::Result& r, const SH::Variant& v) {
    const RowsView& w = state().rows;
    auto ref = [&](int pos, int n) {
        const int at = pos - w.refLo;
        return w.refChrom == r.chrom && at >= 0 && at + n <= (int)w.ref.size() ? w.ref.substr((size_t)at, (size_t)n) : std::string();
    };
    if (v.kind == 'S') {
        const std::string was = ref(v.pos, 1);
        return was.empty() ? variantTitle(v) : "SNV " + was + ">" + v.seq;
    }
    const std::string seq = v.len < 1 || v.len > 10 ? "" : v.kind == 'I' ? v.seq : v.kind == 'D' ? ref(v.pos, v.len) : "";
    return variantTitle(v) + (seq.empty() ? "" : " (" + seq + ")");
}

// The site of the pangenome an SNV is at, where that is of single bases; null otherwise
static const Pangenome::Bubble* siteOf(const SH::Variant& v) {
    const State& s = state();
    if (v.kind != 'S' || !s.window) return nullptr;
    const auto& B = s.window->bubbles;
    for (auto it = std::partition_point(B.begin(), B.end(), [&](const Pangenome::Bubble& b) { return b.pos < v.pos; }); it != B.end() && it->pos == v.pos; ++it)
        if (isSnv(*it)) return &*it;
    return nullptr;
}

static int alleleOf(const Pangenome::Bubble& b, const std::string& base) {
    for (int a = 1; a < (int)b.alleles.size(); ++a) if (base.size() == 1 && b.alleles[(size_t)a].base == base[0]) return a;
    return -1;
}

// Where the assembly compared has another base than either the reference or v: which allele, or 0
static int insteadOf(const SH::Variant& v, const Pangenome::Bubble* b) {
    const State& s = state();
    if (!b || s.hap < 0 || s.hap >= (int)b->gt.size()) return 0;
    const int a = b->gt[(size_t)s.hap];
    return a > 0 && a != alleleOf(*b, v.seq) && b->alleles[(size_t)a].base ? a : 0;
}

// What is pointed at, in the popup by the pointer. The dialog a click opens has the rest
static void variantTooltip(const RowColours& c, const SH::Result& r, const SH::Variant& v, int row, bool marked, bool compared) {
    const State& s = state();
    const SH::Site& site = r.sites[(size_t)v.site];
    const Seen seen = seenOf(v);
    ImGui::BeginTooltip();
    popupTitle(variantChange(r, v), variantPlace(r, v));
    if (!v.note.empty() && !v.inversion()) ImGui::TextDisabled("%s", v.note.c_str());
    Facts f;
    if (r.split) {
        int with[SH::mostHaps + 1] = {0}, of[SH::mostHaps + 1] = {0};
        for (const auto& o : site.obs) {
            const int h = r.side[(size_t)o.first];
            ++of[h];
            with[h] += o.second;
        }
        for (int h = 1; h <= r.haps; ++h)
            if (of[h] > 0) f.add(rowName(r, h - 1).c_str(), outOf(with[h], of[h]) + " reads");
        if (with[0] > 0) f.add("Unassigned", outOf(with[0], of[0]) + " reads");
    } else {
        f.add("Reads", outOf(site.n, site.of));
    }
    const Pangenome::Bubble* at1 = siteOf(v);  // what else assemblies have there
    if (compared) {
        const int instead = insteadOf(v, at1);
        const int is = s.hap < (int)v.has.size() ? v.has[(size_t)s.hap] : (int)SH::NoData;
        f.add(s.source->haplotypes[(size_t)s.hap], is == SH::Same ? "has it" : is == SH::Like ? "a similar one" : instead > 0 ? "has " + std::string(1, at1->alleles[(size_t)instead].base) + " instead" : is == SH::No ? "does not have it" : "no data here",
              is == SH::Same ? ImGui::GetStyleColorVec4(ImGuiCol_Text) : is == SH::NoData ? c.muted : c.missing);
    }
    if (v.called == 0) f.add("Pangenome", "no data here", c.muted);
    else if (v.doubt == SH::Doubt::None && seen == Seen::Unknown) f.add("Pangenome", "cannot be compared", c.muted);
    else {
        f.add("Pangenome", shareOf(v.same, v.called) + (seen == Seen::Rare ? ", rare" : "") + (v.len == 0 && v.kind == 'I' && v.graphLen > 0 ? ", " + bases(v.graphLen) : ""),
              v.same > 0 ? seen == Seen::Rare ? c.rare : ImGui::GetStyleColorVec4(ImGuiCol_Text) : seen == Seen::Unknown ? c.muted : c.missing);
        if (v.same > 0) namesOf(f, s, v.has.size(), [&](size_t h) { return v.has[h] == SH::Same; });
        const std::string more = at1 ? otherBases(*at1, alleleOf(*at1, v.seq)) : "";
        if (!more.empty()) f.add("Also here", more);
        if (v.like > 0) f.add("Similar", outOf(v.like, v.called) + (v.kind == 'S' || v.likeLen <= 0 ? "" : ", closest " + bases(v.likeLen)));
    }
    if (v.doubt != SH::Doubt::None)
        f.add("Uncertain", v.doubt == SH::Doubt::Repeat ? "short reads in a repeat" : v.doubt == SH::Doubt::Few ? "few reads" : "only some of the reads", c.muted);
    else if (v.loose && r.haps == 2)
        f.add("Uncertain", "could be on " + rowName(r, 1 - row), c.muted);
    if (site.copies > 0) f.add("Counted by", "read depth", c.muted);
    f.draw();
    ImGui::TextDisabled(marked ? "Click to let go" : "Click for the reads");
    ImGui::EndTooltip();
}

// Of a bar under the line: what the assembly compared has there and the haplotype does not
static void underTooltip(const RowColours& c, const SH::Result& r, const SH::Extra& e, int row) {
    const State& s = state();
    const SH::Extra::Change& x = e.changes[e.which[(size_t)s.hap]];
    const bool snv = x.refLen == 1 && x.len == 1 && !x.ref.empty() && !x.alt.empty();
    const bool ins = x.refLen == 0;
    std::string title = snv ? "SNV " + x.ref + ">" + x.alt : ins ? "Insertion, " + bases(x.len) : x.len == 0 ? "Deletion, " + bases(x.refLen) :
                        x.len == x.refLen ? "Substitution, " + bases(x.len) : bases(x.len) + " in place of " + bases(x.refLen);
    if (!snv && x.len == x.refLen && !x.ref.empty() && !x.alt.empty()) title += " (" + x.ref + ">" + x.alt + ")";
    ImGui::BeginTooltip();
    if (!x.named) {
        const std::string closeBy = "near " + r.chrom + ":" + Utils::formatNum(x.pos + 1);
        popupTitle(x.more == 0 ? "1 base differs" : Utils::formatNum(x.more + 1) + " bases differ", closeBy);
        ImGui::TextDisabled("%s and %s, aligned\nThe file has no one variant for it", rowName(r, row).c_str(), s.source->haplotypes[(size_t)s.hap].c_str());
        ImGui::EndTooltip();
        return;
    }
    popupTitle(title, r.chrom + ":" + Utils::formatNum(ins ? x.pos : x.pos + 1));
    Facts f;
    // The reads that have it, where some do: it may be on another of the sample's haplotypes
    const SH::Site* site = nullptr;
    for (const SH::Site& o : r.sites)
        if (snv && o.kind == 'S' && o.pos == x.pos && o.seq == x.alt) { site = &o; break; }
    if (site && r.split) {
        int with[SH::mostHaps + 1] = {0}, of[SH::mostHaps + 1] = {0};
        for (const auto& o : site->obs) {
            const int h = r.side[(size_t)o.first];
            ++of[h];
            with[h] += o.second;
        }
        for (int h = 1; h <= r.haps; ++h)
            if (of[h] > 0) f.add(rowName(r, h - 1), outOf(with[h], of[h]) + " reads", ImGui::GetStyleColorVec4(ImGuiCol_Text));
    } else if (site) {
        f.add("Reads", outOf(site->n, site->of));
    } else if (x.reads > 0) {
        f.add(rowName(r, row), "does not have it (" + Utils::formatNum(x.reads) + (x.reads == 1 ? " read)" : " reads)"), c.missing);
    } else {
        f.add(rowName(r, row), "no reads here", c.muted);
    }
    f.add(s.source->haplotypes[(size_t)s.hap].c_str(), "has it");
    f.add("Pangenome", shareOf(x.have, x.called) + (x.have * 20 < x.called ? ", rare" : ""));
    if (x.more > 0) f.add("Beside it", Utils::formatNum(x.more) + (x.more == 1 ? " more base differs" : " more bases differ"));
    f.draw();
    ImGui::EndTooltip();
}

// Variants in a few words: the largest by size, the rest by number. "+360 bp, +73 bp, 4 SNVs"
static std::string listOf(std::vector<const SH::Variant*> vs) {
    std::stable_sort(vs.begin(), vs.end(), [](const SH::Variant* a, const SH::Variant* b) { return std::max(a->len, a->graphLen) > std::max(b->len, b->graphLen); });
    std::string s;
    int snvs = 0, ends = 0, sized = 0, more = 0;
    auto add = [&](const std::string& t) { s += (s.empty() ? "" : ", ") + t; };
    for (const SH::Variant* v : vs) {
        if (v->kind == 'S') ++snvs;
        else if (v->kind != 'I' && v->kind != 'D') ++ends;
        else if (sized < 3) { add(sizeLabel(*v)); ++sized; }
        else ++more;
    }
    auto count = [&](int n, const char* what) { if (n > 0) add(Utils::formatNum(n) + " " + what + (n == 1 ? "" : "s")); };
    count(more, "more indel");
    count(snvs, "SNV");
    count(ends, "breakpoint");
    return s;
}

// ---- Working them out ----

static uint64_t readMark(const Segs::Align& r) {
    const bam1_t* b = r.delegate;
    return mix(mix(mix((uint64_t)b->core.pos, (uint64_t)b->core.flag), (uint64_t)b->core.l_qseq), (uint64_t)(b->l_data > 8 ? *(const uint32_t*)b->data : 0));
}

// The variant of the dialog in a new result, where it is there too
static void followVariant(RowsView& v) {
    if (!v.of || !v.result || v.variant < 0 || v.of == v.result) return;
    const SH::Variant was = v.of->rows[v.row].variants[(size_t)v.variant];
    if (v.result->chrom != v.of->chrom || v.result->split != v.of->split) return;
    const int n = (int)v.result->rows.size();
    for (int k = 0; k < n; ++k) {
        const int row = (std::min(v.row, n - 1) + k) % n;
        for (size_t i = 0; i < v.result->rows[row].variants.size(); ++i) {
            const SH::Variant& o = v.result->rows[row].variants[i];
            if (o.pos != was.pos || o.kind != was.kind || o.len != was.len || o.seq != was.seq) continue;
            v.of = v.result;
            v.row = row;
            v.variant = (int)i;
            return;
        }
    }
}

// Reads sorted by the haplotypes of the result before: again, where any has changed sides
static void sortAgain(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    const int sel = selectedRegion(plot);
    if (!s.sortSides || plot->mode != Manager::SINGLE || plot->regions.empty() ||
        Utils::sortGroup(plot->regions[sel].sortOption) != Utils::SortType::PANGENOME) return;
    const auto& r = s.rows.result;
    if (!r->split) return;
    if (r->chrom == s.sortSides->chrom) {
        bool same = true;
        for (const auto& cl : plot->collections) {
            if (cl.regionIdx != sel || cl.bamIdx != s.rows.bam) continue;
            for (const auto& a : cl.readQueue) {
                if (!a.delegate) continue;
                const auto x = r->sideOf.find(bam_get_qname(a.delegate)), y = s.sortSides->sideOf.find(bam_get_qname(a.delegate));
                const int now = x == r->sideOf.end() ? 0 : x->second, was = y == s.sortSides->sideOf.end() ? 0 : y->second;
                if (now != was) { same = false; break; }
            }
            if (!same) break;
        }
        if (same) return;
    }
    execCommand(plot, "sort pangenome", redraw);
}

static void updateRows(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    RowsView& v = s.rows;
    if (v.job && v.job->done) {
        const std::shared_ptr<RowsJob> job = v.job;
        v.job.reset();
        if (job->result && !job->cancel) {
            v.result = job->result;
            for (auto& n : v.nearest) n.of = nullptr;  // one at the same address may be another
            v.resultReads.clear();
            v.resultSpans.clear();
            for (const auto& r : job->in->reads) {
                v.resultReads.push_back(r.mark);
                v.resultSpans.emplace_back(r.start, r.end);
            }
            v.resultWindow = job->in->window.get();
            v.resultBam = job->in->bam;
            v.resultHaps = job->in->maxHaps;
            followVariant(v);
            sortAgain(plot, redraw);
        }
    }
    if (!rowsShown(plot) || plot->regions.empty() || !s.window || s.job || plot->mode != Manager::SINGLE) return;
    const int sel = selectedRegion(plot);
    const Utils::Region& rgn = plot->regions[sel];
    if (s.window->chrom != rgn.chrom || s.window->start > std::max(0, rgn.start) || s.window->end < rgn.end || rgn.end <= rgn.start) return;
    if (rgn.end - rgn.start > maxRowsSpan) {
        v.gather.reset();
        return;
    }
    if (v.bam >= (int)plot->bams.size()) v.bam = 0;
    for (int i = 0; i < (int)plot->bams.size() && plot->bamHidden(v.bam); ++i) v.bam = (v.bam + 1) % (int)plot->bams.size();

    // The reads loaded, in whatever order
    uint64_t sum = 0;
    size_t n = 0;
    double depth = 0, aligned = 0;
    for (const auto& cl : plot->collections) {
        if (cl.regionIdx != sel || cl.bamIdx != v.bam) continue;
        for (const auto& r : cl.readQueue) {
            if (!r.delegate) continue;
            sum += readMark(r);
            ++n;
            aligned += (double)r.reference_end - (double)r.pos;
            depth += std::max(0, std::min((int)r.reference_end, rgn.end) - std::max((int)r.pos, rgn.start));
        }
    }
    const std::string key = rgn.chrom + ":" + std::to_string(rgn.start) + "-" + std::to_string(rgn.end) + ":" + std::to_string(v.bam) + ":" +
                            std::to_string(n) + ":" + std::to_string(sum) + ":" + std::to_string(s.window->start) + "-" + std::to_string(s.window->end) + ":" + std::to_string(s.maxHaps);
    if (key == v.key) {
        if (v.job) plot->requestUiWake(ImGui::GetTime() + 0.03);
        return;
    }
    if (v.job) {  // shown when it is done, though the view has moved on, unless to somewhere else
        if (v.job->in->chrom != rgn.chrom || v.job->in->hi <= rgn.start || v.job->in->lo >= rgn.end || v.job->in->bam != v.bam) v.job->cancel = true;
        plot->requestUiWake(ImGui::GetTime() + 0.02);
        return;
    }
    if (n == 0) {
        v.key = key;
        v.result.reset();
        return;
    }
    // Zoomed in within what there is a result for, and of the same reads: that has more to go by
    if (v.result && v.resultBam == v.bam && v.resultHaps == s.maxHaps && v.result->chrom == rgn.chrom && v.result->lo <= rgn.start && v.result->hi >= rgn.end) {
        uint64_t had = 0, has = 0;
        for (size_t i = 0; i < v.resultReads.size(); ++i)
            if (v.resultSpans[i].first < rgn.end && v.resultSpans[i].second > rgn.start) had += v.resultReads[i];
        for (const auto& cl : plot->collections) {
            if (cl.regionIdx != sel || cl.bamIdx != v.bam) continue;
            for (const auto& r : cl.readQueue)
                if (r.delegate && (int)r.pos < rgn.end && (int)r.reference_end > rgn.start && SH::used(r.delegate)) has += readMark(r);
        }
        if (had == has && v.keepOneIn == 1) {
            v.key = key;
            return;
        }
    }
    // Taken in a few at a time, so that no frame waits for them
    if (!v.gather || v.gatherKey != key) {
        v.gatherKey = key;
        v.atCollection = v.atRead = 0;
        v.keepOneIn = std::max(1, (int)(depth / (rgn.end - rgn.start) / 400.0));
        auto in = std::make_shared<SH::Input>();
        in->chrom = rgn.chrom;
        in->lo = rgn.start;
        in->hi = rgn.end;
        if (aligned >= 1000.0 * (double)n) {  // short reads in view do not reach past it
            in->from = std::max(0, std::max(s.window->start, rgn.start - rowsPast));
            in->to = std::min(s.window->end, rgn.end + rowsPast);
        }
        in->bam = v.bam;
        in->maxHaps = s.maxHaps;
        in->window = s.window;
        in->before = v.result && v.resultBam == v.bam ? v.result : nullptr;
        const int flank = 20000 + rowsPast;
        if (v.refChrom != rgn.chrom || v.refLo > std::max(0, rgn.start - flank) || v.refLo + (int)v.ref.size() < rgn.end + flank) {
            const int len = plot->fai ? faidx_seq_len(plot->fai, rgn.chrom.c_str()) : 0;
            const int from = std::max(0, rgn.start - flank * 2), to = std::min(len, rgn.end + flank * 2);
            if (v.refChrom != rgn.chrom || v.refLo != from || (int)v.ref.size() != to - from) {
                int got = 0;
                char* q = to > from ? faidx_fetch_seq(plot->fai, rgn.chrom.c_str(), from, to - 1, &got) : nullptr;
                v.ref.assign(q ? q : "", q ? (size_t)std::max(0, got) : 0);
                free(q);
                for (char& c : v.ref) c = (char)std::toupper((unsigned char)c);
                v.refLo = from;
                v.refChrom = rgn.chrom;
            }
        }
        if (v.ref.empty()) {
            v.key = key;
            return;
        }
        in->ref = v.ref;
        in->refLo = v.refLo;
        v.gather = in;
    }
    const Clock::time_point until = Clock::now() + std::chrono::milliseconds(6);
    int since = 0;
    for (; v.atCollection < plot->collections.size(); ++v.atCollection, v.atRead = 0) {
        const auto& cl = plot->collections[v.atCollection];
        if (cl.regionIdx != sel || cl.bamIdx != v.bam) continue;
        for (; v.atRead < cl.readQueue.size(); ++v.atRead) {
            const Segs::Align& r = cl.readQueue[v.atRead];
            if (!r.delegate) continue;
            if (v.keepOneIn > 1 && std::hash<std::string>()(bam_get_qname(r.delegate)) % (size_t)v.keepOneIn != 0) continue;
            if (++since % 4 == 0 && Clock::now() > until) {
                plot->requestUiWake(ImGui::GetTime() + 0.001);
                return;
            }
            SH::Read out;
            if (!SH::readOf(r.delegate, v.gather->ref, v.gather->refLo, v.gather->begin(), v.gather->end(), rgn.chrom.c_str(), out)) continue;
            out.mark = readMark(r);
            v.gather->reads.push_back(std::move(out));
        }
    }
    auto job = std::make_shared<RowsJob>();
    job->in = v.gather;
    v.gather.reset();
    v.key = key;
    v.job = job;
    auto run = [job]() {
        job->result = SH::compute(*job->in, &job->cancel);
        job->done = true;
    };
#ifndef __EMSCRIPTEN__
    std::thread(run).detach();
    plot->requestUiWake(ImGui::GetTime() + 0.02);
#else
    run();
    plot->requestUiWake(ImGui::GetTime() + 0.001);
#endif
}

// ---- The dialog of a variant ----

// Outlines the reads with the variant (on false: lets them go). True where any changed
static bool applyVariantMarks(Manager::GwPlot* plot, bool on) {
    RowsView& v = state().rows;
    v.markedCount = 0;
    std::unordered_set<std::string> want;
    if (on && !v.only.empty()) {
        want.insert(v.only);
    } else if (on) {
        for (const auto& o : v.of->sites[(size_t)v.of->rows[v.row].variants[(size_t)v.variant].site].obs)
            if (o.second) want.insert(v.of->fragments[(size_t)o.first]);
    }
    const int sel = selectedRegion(plot);
    bool any = false;
    for (auto& cl : plot->collections) {
        bool changed = false;
        for (auto& r : cl.readQueue) {
            const bool w = !want.empty() && r.delegate && cl.regionIdx == sel && cl.bamIdx == v.bam && want.count(bam_get_qname(r.delegate)) > 0;
            v.markedCount += w;
            if (w != ((r.edge_type & Segs::EDGE_PATH) != 0)) {
                r.edge_type ^= Segs::EDGE_PATH;
                changed = true;
            }
        }
        if (changed) cl.resetDrawState();
        any |= changed;
    }
    return any;
}

static void remarkVariant(Manager::GwPlot* plot) {
    const RowsView& v = state().rows;
    if (v.open && v.of && v.marked) applyVariantMarks(plot, true);
}

static void markVariant(Manager::GwPlot* plot, bool on, bool& redraw) {
    RowsView& v = state().rows;
    std::string key;
    if (on) {
        const SH::Variant& x = v.of->rows[v.row].variants[(size_t)v.variant];
        key = std::to_string((uintptr_t)v.of.get()) + ":" + std::to_string(x.site) + ":" + v.only;
    }
    int there = 0;
    for (const auto& cl : plot->collections)
        for (const auto& r : cl.readQueue) there += (r.edge_type & Segs::EDGE_PATH) != 0;
    if (key == v.markedKey && there == v.markedCount) return;
    v.markedKey = key;
    if (applyVariantMarks(plot, on)) {
        plot->imageCache.clear();
        plot->imageCacheQueue.clear();
        redraw = true;
    }
}

static void openVariant(Manager::GwPlot* plot, int row, int variant) {
    State& s = state();
    RowsView& v = s.rows;
    v.place |= !v.open;
    v.of = v.result;
    v.row = row;
    v.variant = variant;
    v.only.clear();
    v.marked = true;
    v.open = plot->pangenomePathsOpen = true;
    s.align.open = false;  // one or the other
}

// The variant of the row shown that is the dialog's, or -1
static int shownVariant(int row) {
    const RowsView& v = state().rows;
    return v.open && v.of && v.of == v.result && v.row == row ? v.variant : -1;
}

// The next variant along the dialog's haplotype (dir 1), or the one before (-1), of the result
// drawn. -1: none
static int stepVariant(const Manager::GwPlot* plot, int dir) {
    const RowsView& v = state().rows;
    if (!v.result || plot->regions.empty()) return -1;
    if (v.row >= (int)v.result->rows.size()) return -1;
    const auto& vs = v.result->rows[v.row].variants;
    const Utils::Region& rgn = plot->regions[selectedRegion(plot)];
    if (v.of == v.result && v.open) {
        const int to = v.variant + dir;
        return to >= 0 && to < (int)vs.size() ? to : -1;
    }
    const bool from = v.open && v.of && v.of->chrom == v.result->chrom;
    const int pos = from ? v.of->rows[v.row].variants[(size_t)v.variant].pos : dir > 0 ? rgn.start - 1 : rgn.end;
    if (dir > 0) {
        for (size_t i = 0; i < vs.size(); ++i) if (vs[i].pos > pos) return (int)i;
    } else {
        for (size_t i = vs.size(); i-- > 0;) if (vs[i].pos < pos) return (int)i;
    }
    return -1;
}

static void goToVariant(Manager::GwPlot* plot, const SH::Result& r, const SH::Variant& v, bool& redraw) {
    const int from = v.spanLo >= 0 ? v.spanLo : v.pos, len = v.spanLo >= 0 ? v.spanHi - v.spanLo : v.kind == 'D' ? v.len : 1;
    const int pad = std::max(50, v.kind == 'S' ? 50 : std::max(v.len, 50));
    execCommand(plot, "goto " + r.chrom + ":" + std::to_string(std::max(1, from - pad)) + "-" + std::to_string(from + len + pad), redraw);
}

// Opens the dialog on a variant, and brings it into view where it is not
static void showVariant(Manager::GwPlot* plot, int row, int variant, bool& redraw) {
    openVariant(plot, row, variant);
    const SH::Variant& to = state().rows.of->rows[row].variants[(size_t)variant];
    const Utils::Region& rgn = plot->regions[selectedRegion(plot)];
    if (inView(to, rgn.start, rgn.end)) return;
    const int half = (rgn.end - rgn.start) / 2;
    execCommand(plot, "goto " + rgn.chrom + ":" + std::to_string(std::max(1, to.pos - half)) + "-" + std::to_string(to.pos + half), redraw);
}

static void drawVariantWindow(Manager::GwPlot* plot, bool& redraw) {
    State& s = state();
    RowsView& v = s.rows;
    if (!plot->regions.empty() && v.of && plot->regions[selectedRegion(plot)].chrom != v.of->chrom) v.open = false;
    if (!v.open || !v.of || v.variant < 0) {
        if (v.of) markVariant(plot, false, redraw);
        v.of.reset();
        v.open = v.marked = false;
        return;
    }
    const RowColours col = rowColours(plot);
    const std::shared_ptr<SH::Result> of = v.of;
    const SH::Variant& x = of->rows[v.row].variants[(size_t)v.variant];
    if (sideWindow(plot, "Variant###pangenome_variant", &v.open, v.place, x.pos)) {
        const int prev = stepVariant(plot, -1), next = stepVariant(plot, 1);
        int go = -1;
        Themes::UI::pushIconButtonStyle();
        for (int k = 0; k < 2; ++k) {
            const int to = k ? next : prev;
            if (k) ImGui::SameLine(0, 2.0f);
            ImGui::BeginDisabled(to < 0);
            if (ImGui::ArrowButton(k ? "##next_variant" : "##prev_variant", k ? ImGuiDir_Right : ImGuiDir_Left)) go = to;
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort | ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("%s", k ? "The next variant of this haplotype" : "The variant before, of this haplotype");
        }
        Themes::UI::popIconButtonStyle();
        ImGui::SameLine();
        ImGui::AlignTextToFramePadding();
        ImGui::TextUnformatted(variantTitle(x).c_str());
        ImGui::SameLine();
        ImGui::TextDisabled("%s", variantPlace(*of, x).c_str());
        ImGui::SameLine();
        const char* zoom = "Zoom to it";
        ImGui::SetCursorPosX(std::max(ImGui::GetCursorPosX(), ImGui::GetWindowContentRegionMax().x - ImGui::CalcTextSize(zoom).x - ImGui::GetStyle().FramePadding.x * 2));
        if (ImGui::Button(zoom)) goToVariant(plot, *of, x, redraw);
        if (!x.note.empty()) ImGui::TextDisabled("%s", x.note.c_str());

        std::vector<std::string> names[2];
        if (s.source)
            for (size_t h = 0; h < x.has.size() && h < s.source->haplotypes.size(); ++h)
                if (x.has[h] == SH::Same || x.has[h] == SH::Like) names[x.has[h] == SH::Like].push_back(s.source->haplotypes[h]);

        ImGui::SeparatorText("In the pangenome");
        seenText(col, x);
        auto assemblies = [&](const std::vector<std::string>& list, const char* title, bool open) {
            if (list.empty()) return;
            const std::string head = std::string(title) + " (" + std::to_string(list.size()) + ")###" + title;
            if (!ImGui::TreeNodeEx(head.c_str(), open ? ImGuiTreeNodeFlags_DefaultOpen : 0)) return;
            const float right = ImGui::GetWindowPos().x + ImGui::GetWindowContentRegionMax().x;
            for (size_t i = 0; i < std::min<size_t>(list.size(), 300); ++i) {
                const float w = ImGui::CalcTextSize(list[i].c_str()).x;
                if (i > 0 && ImGui::GetItemRectMax().x + ImGui::GetStyle().ItemSpacing.x * 2 + w < right) ImGui::SameLine(0, ImGui::GetStyle().ItemSpacing.x * 2);
                const bool on = s.hap >= 0 && s.source->haplotypes[(size_t)s.hap] == list[i];
                if (ImGui::Selectable((list[i] + "##" + title).c_str(), on, 0, ImVec2(w, 0))) {
                    s.hap = -1;
                    if (!on)
                        for (size_t h = 0; h < s.source->haplotypes.size(); ++h) if (s.source->haplotypes[h] == list[i]) s.hap = (int)h;
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("Click to compare: variants it lacks are outlined");
            }
            if (list.size() > 300) ImGui::TextDisabled("and %s more", Utils::formatNum((int)list.size() - 300).c_str());
            ImGui::TreePop();
        };
        assemblies(names[0], !s.source || s.source->graph ? "Assemblies with it" : "Haplotypes with it", names[0].size() <= 30);
        assemblies(names[1], "With a similar one", names[0].empty() && names[1].size() <= 30);

        ImGui::SeparatorText("In your reads");
        readsText(*of, x, v.row);
        ImGui::Checkbox("Outline them in the view", &v.marked);
        struct Line { int side; const std::string* name; };
        std::vector<Line> with[2];
        for (const auto& o : of->sites[(size_t)x.site].obs)
            with[o.second ? 0 : 1].push_back({of->split ? (int)of->side[(size_t)o.first] : 0, &of->fragments[(size_t)o.first]});
        for (int k = 0; k < 2; ++k) {
            auto& list = with[k];
            if (list.empty()) continue;
            std::stable_sort(list.begin(), list.end(), [](const Line& a, const Line& b) { return (uint8_t)(a.side - 1) < (uint8_t)(b.side - 1); });  // those on none last
            const std::string head = std::string(k ? "Reads without it" : "Reads with it") + " (" + std::to_string(list.size()) + ")###reads" + std::to_string(k);
            if (!ImGui::TreeNodeEx(head.c_str(), k == 0 ? ImGuiTreeNodeFlags_DefaultOpen : 0)) continue;
            ImGuiListClipper clip;
            clip.Begin((int)list.size());
            while (clip.Step())
                for (int i = clip.DisplayStart; i < clip.DisplayEnd; ++i) {
                    const Line& l = list[(size_t)i];
                    ImGui::PushID(i);
                    const float x0 = ImGui::GetCursorPosX();
                    if (ImGui::Selectable("##read", v.marked && v.only == *l.name)) {  // this one alone, or all again
                        v.only = v.only == *l.name ? std::string() : *l.name;
                        v.marked = true;
                    }
                    ImGui::SameLine(x0);
                    ImGui::TextDisabled("%s", of->split ? l.side ? rowName(*of, l.side - 1).c_str() : "-" : "");
                    if (of->split) ImGui::SameLine(x0 + ImGui::CalcTextSize("Hap A").x + 10.0f);
                    ImGui::TextUnformatted(l.name->c_str());
                    ImGui::PopID();
                }
            ImGui::TreePop();
        }
        if (go >= 0) {
            const int row = v.row;
            showVariant(plot, row, go, redraw);
        }
    }
    ImGui::End();
    markVariant(plot, v.open && v.marked, redraw);
}

// ---- The rows ----

// Whether a variant is a difference: the pangenome lacks it or, where one assembly is compared
// (is: what that has there, a SH::Has; -1 none compared), that does. These hang below the line
static bool apart(const SH::Variant& v, int is) {
    if (v.doubt != SH::Doubt::None) return false;
    const Seen seen = seenOf(v);
    return is < 0 ? seen == Seen::Missing || seen == Seen::Like : is == SH::No || is == SH::Like;
}

// A mark on the line, or hanging below it, as far from it as the share of assemblies that have
// it. A base is a bar, an insertion a stalk with a round head, a breakpoint one with a diamond,
// and what has two ends on the reference, a deletion, duplication or inversion, an arc from the
// one to the other, which hides nothing of what lies between them. Below the line one is shaded
// where nothing like it is known, as the other heads there are filled
enum class Fill { Solid, Outline, Dashed };
struct Mark {
    char kind{'S'};
    bool arc{false};
    float x{0}, x0{0}, x1{0};  // the middle, and the ends of an arc
    float share{0};            // 0 to 1
    bool none{false};          // or no assembly has it, and there is no share to show
    bool below{false};
    float lift{0};             // of a base: how far from the line it starts, where it is on top of another
    float head{4.0f};          // half its width
    Fill fill{Fill::Solid};
    ImVec2 min, max;           // where it was drawn
};

// How high the arc from x0 to x1 is at x, of 1
static float arcAt(float x0, float x1, float x) {
    const float u = (x * 2.0f - x0 - x1) / std::max(1.0f, x1 - x0);
    return std::pow(std::max(0.0f, 1.0f - u * u), 0.62f);
}

// The part of it from l to r, on the line at y and with its top at top
static void drawArc(ImDrawList* dl, float x0, float x1, float l, float r, float y, float top, ImU32 col, float thick, bool dashed, ImU32 fill = 0) {
    const float mid = (x0 + x1) * 0.5f, half = std::max(0.5f, (x1 - x0) * 0.5f);
    l = std::max(l, x0);
    r = std::min(r, x1);
    if (r <= l) return;
    // Evenly round it and not along the line, for its steep ends
    const float a = std::asin(std::clamp((l - mid) / half, -1.0f, 1.0f)), b = std::asin(std::clamp((r - mid) / half, -1.0f, 1.0f));
    const int n = std::clamp((int)((r - l) / 5.0f), 20, 160);
    ImVec2 p[161];
    for (int i = 0; i <= n; ++i) {
        const float x = mid + half * std::sin(a + (b - a) * (float)i / (float)n);
        p[i] = ImVec2(x, y + (top - y) * arcAt(x0, x1, x));
    }
    if (fill) {
        for (int i = 0; i <= n; ++i) dl->PathLineTo(p[i]);
        if (r < x1) dl->PathLineTo(ImVec2(r, y));
        if (l > x0) dl->PathLineTo(ImVec2(l, y));
        dl->PathFillConvex(fill);
    }
    if (!dashed) { dl->AddPolyline(p, n + 1, col, 0, thick); return; }
    float gone = 0;
    for (int i = 0; i < n; ++i) {
        const float dx = p[i + 1].x - p[i].x, dy = p[i + 1].y - p[i].y, len = std::sqrt(dx * dx + dy * dy);
        for (float d = 0; d < len;) {
            const float at = std::fmod(gone + d, 5.5f), step = std::min(len - d, (at < 3.0f ? 3.0f : 5.5f) - at + 0.01f);
            if (at < 3.0f) dl->AddLine(ImVec2(p[i].x + dx * d / len, p[i].y + dy * d / len), ImVec2(p[i].x + dx * (d + step) / len, p[i].y + dy * (d + step) / len), col, thick);
            d += step;
        }
        gone += len;
    }
}

static ImU32 fainter(ImU32 c, float by) {
    const float a = (float)(c >> IM_COL32_A_SHIFT & 0xff) * by;
    return (c & ~IM_COL32_A_MASK) | (ImU32)a << IM_COL32_A_SHIFT;
}

// barW: of a base. l, r: the view
static void drawMark(ImDrawList* dl, Mark& k, float yb, float barH, float barW, float l, float r, ImU32 col, ImU32 bg) {
    // On whole pixels of the screen, and a head by the middle of its stalk and not by k.x
    const float px = std::max(1.0f, ImGui::GetIO().DisplayFramebufferScale.x), from = (k.below ? 1.0f : 0.0f) + k.lift;
    const bool base = k.kind == 'S', open = k.fill != Fill::Solid;
    // Seen through a little, so that those close together can be told apart
    if (!state().colourDiffs) { if (base || k.kind == 'I') col = fainter(col, 0.75f); }
    else if (base && !open) col = fainter(col, k.below ? 0.8f : 0.6f);
    const float w = base ? barW : px > 1.5f ? 1.5f : 1.0f;
    const float xl = std::floor((k.x - w * 0.5f) * px) / px, xr = xl + w, mid = xl + w * 0.5f;
    auto Y = [&](float d) { return k.below ? yb + d : yb - d; };
    const float least = from + (k.arc ? 9.0f : !base ? k.head * 2.0f + 5.0f : k.fill == Fill::Outline ? 6.0f : 3.0f);
    // On top of another one, still by the share of the whole height
    float h = k.lift > 0 ? std::max(least, std::min(barH, std::floor(from + barH * std::clamp(k.share, 0.0f, 1.0f)))) :
                           std::floor(least + std::max(0.0f, barH - least) * std::clamp(k.share, 0.0f, 1.0f));
    if (k.arc && k.none) h = std::min(h, std::floor(least + 3.0f + (k.x1 - k.x0) * 0.35f));  // no deep loop of a short one
    if (k.arc) {
        // To scale, but for the least that still shows as an arc: its two sides, a pixel apart
        const float wide = std::max(1.0f, (k.x1 - k.x0) * 0.5f), c = (k.x0 + k.x1) * 0.5f;
        k.x0 = c - wide;
        k.x1 = c + wide;
        drawArc(dl, k.x0, k.x1, l - 5.0f, r + 5.0f, Y(from), Y(h), col, wide < 3.0f ? 1.0f : open ? 1.2f : 1.6f, k.fill == Fill::Dashed, k.below && !open ? fainter(col, 0.16f) : 0);
        k.min = ImVec2(std::max(l, k.x0), std::min(Y(0), Y(h)));
        k.max = ImVec2(std::min(r, k.x1), std::max(Y(0), Y(h)));
        return;
    }
    float left = xl, right = xr;
    const float stick = base ? h : h - k.head * 2.0f;
    auto box = [&](float a, float b, ImU32 c) { dl->AddRectFilled(ImVec2(xl, std::min(Y(a), Y(b))), ImVec2(xr, std::max(Y(a), Y(b))), c); };
    if (k.fill == Fill::Dashed) {
        for (float d = from + 1.0f; d < stick; d += 5.0f) box(d, std::min(d + 2.5f, stick), col);
    } else if (base && open) {
        left = xl - 0.5f;
        right = std::max(xr, xl + 2.0f) + 0.5f;
        dl->AddRect(ImVec2(left, std::min(Y(from), Y(h))), ImVec2(right, std::max(Y(from), Y(h))), col, 0.0f, 0, px > 1.5f ? 0.75f : 1.0f);
    } else {
        box(from, stick, col);
    }
    if (!base) {
        const ImVec2 c(mid, Y(h - k.head));
        if (k.kind == 'I') {
            dl->AddCircleFilled(c, k.head, open ? bg : col, 24);
            if (open) dl->AddCircle(c, k.head - 0.6f, col, 24, 1.2f);
        } else {
            const ImVec2 q[4] = {ImVec2(c.x, c.y - k.head), ImVec2(c.x + k.head, c.y), ImVec2(c.x, c.y + k.head), ImVec2(c.x - k.head, c.y)};
            dl->AddQuadFilled(q[0], q[1], q[2], q[3], open ? bg : col);
            if (open) dl->AddQuad(q[0], q[1], q[2], q[3], col, 1.2f);
        }
        left = std::min(left, mid - k.head);
        right = std::max(right, mid + k.head);
    }
    k.x0 = k.x1 = k.x = mid;
    k.min = ImVec2(left, std::min(Y(k.lift), Y(h)));
    k.max = ImVec2(right, std::max(Y(k.lift), Y(h)));
}

// Round what is chosen or pointed at: an arc again, bolder, and a box about the rest
static void drawRing(ImDrawList* dl, float x0, float x1, const ImVec2& min, const ImVec2& max, bool below, ImU32 col) {
    if (x1 > x0) drawArc(dl, x0, x1, min.x - 5.0f, max.x + 5.0f, below ? min.y + 1.0f : max.y, below ? max.y : min.y, col, x1 - x0 < 6.0f ? 1.8f : 2.6f, false);
    else dl->AddRect(ImVec2(min.x - 3.0f, min.y - 3.0f), ImVec2(max.x + 3.0f, max.y + 3.0f), col, 2.0f, 0, 1.3f);
}

// That of a variant: full length where none has it, and filled where the assembly compared has
static Mark markOf(const SH::Variant& v, int is, float x, float x0, float x1, float head) {
    Mark k;
    k.kind = v.kind;
    k.arc = v.kind == 'D' || v.spanLo >= 0;
    k.x = x;
    k.x0 = x0;
    k.x1 = x1;
    k.head = head;
    k.share = v.same > 0 ? (float)v.same / (float)std::max(1, v.called) : 1.0f;
    k.none = v.same == 0;
    k.below = apart(v, is);
    const Seen seen = seenOf(v);
    if (is < 0 ? seen == Seen::Unknown : is == SH::NoData || v.doubt != SH::Doubt::None) k.fill = Fill::Dashed;
    else if (is < 0 ? seen == Seen::Like : is != SH::Same) k.fill = Fill::Outline;
    return k;
}

// As the reads have it
static ImVec4 baseColour(const RowColours& c, char base) { return c.base[base == 'A' ? 0 : base == 'C' ? 1 : base == 'G' ? 2 : base == 'T' ? 3 : 4]; }

// The colour of a variant's mark. What is not shared stands out: with the pangenome or, where
// one is compared, with that assembly. With 'Colour by differences' off, each has the colour of its
// type: SNVs and insertions as in the reads, deletions the brightest; the rest where shared
static ImVec4 markColour(const RowColours& c, const SH::Variant& v, int is) {
    const Seen seen = seenOf(v);
    if (is < 0 ? seen == Seen::Unknown : is == SH::NoData || v.doubt != SH::Doubt::None) return c.muted;
    const bool shared = is < 0 ? v.same > 0 : is == SH::Same;
    if (!state().colourDiffs) return v.kind == 'I' ? c.ins : v.kind == 'D' ? c.ink : v.kind == 'S' && !v.seq.empty() ? baseColour(c, v.seq[0]) : shared ? c.rare : c.muted;
    return is < 0 ? colourOf(c, seen) : shared ? c.muted : c.missing;
}

// SH::closestTo, kept from one frame to the next: a large panel has thousands of haplotypes
static const SH::Closest& nearestOf(const SH::Result& r, int row, int lo, int hi, size_t nHap, int only) {
    RowsView::Nearest& n = state().rows.nearest[row];
    if (n.of != &r || n.lo != lo || n.hi != hi || n.only != only) {
        n.of = &r;
        n.lo = lo;
        n.hi = hi;
        n.only = only;
        n.c = SH::closestTo(r.rows[(size_t)row], lo, hi, nHap, only);
    }
    return n.c;
}

// What a row's label comes from: which variants the pangenome lacks, and what the percentage is of
static void labelTooltip(const RowColours& col, const SH::Result& r, int row, int rs, int re, size_t nHap, bool compared, bool onName) {
    const State& s = state();
    const SH::Row& R = r.rows[(size_t)row];
    int count = 0;
    std::vector<const SH::Variant*> of[5];  // by Seen
    for (const SH::Variant& x : R.variants) {
        if (!inView(x, rs, re)) continue;
        ++count;
        of[(int)seenOf(x)].push_back(&x);
    }
    ImGui::BeginTooltip();
    popupTitle(rowName(r, row), Utils::formatNum(R.reads) + (R.reads == 1 ? " read" : " reads"));
    Facts f;
    f.add("Variants", count == 0 ? "none in view" : Utils::formatNum(count) + " in view");
    auto add = [&](const char* name, Seen q, const ImVec4& c) { if (!of[(int)q].empty()) f.add(name, listOf(of[(int)q]), c); };
    add("Not in pangenome", Seen::Missing, col.missing);
    add("Only similar", Seen::Like, col.missing);
    add("Rare", Seen::Rare, col.rare);
    add("Uncertain", Seen::Unknown, col.muted);
    const RowsView::Label& l = s.rows.labels[row];
    if (l.hap >= 0) {
        const SH::Closest& c = nearestOf(r, row, std::max(rs, r.lo), std::min(re, r.hi), nHap, compared ? s.hap : -1);
        const int all = c.of + c.extra;  // the percentage is of these
        f.add(compared ? "Compared with" : "Closest", s.source->haplotypes[(size_t)l.hap] +
              (!compared && c.exact > 1 ? " and " + Utils::formatNum(c.exact - 1) + (c.exact == 2 ? " other" : " others") : ""));
        if (all > 0) f.add("Shared", outOf(c.shared, all) + " SNVs and SVs");
    }
    f.draw();
    if (onName) ImGui::TextDisabled(compared ? "Click to stop comparing" : "Click to compare");
    ImGui::EndTooltip();
}

// The assembly most like each row in view, for the 'Compare with' menu: "HG01071#2   HP 1, 80%",
// and a mark for every one that is as like it
static std::vector<NearAssembly> closestAssemblies(Manager::GwPlot* plot, std::vector<MatchMark>& marks) {
    std::vector<NearAssembly> out;
    const State& s = state();
    const auto& res = s.rows.result;
    if (!res || !s.source || plot->regions.empty() || (s.window && !s.window->phased)) return out;
    const Utils::Region& rgn = plot->regions[selectedRegion(plot)];
    if (res->chrom != rgn.chrom) return out;
    const int nRows = res->split ? std::min(res->haps, SH::mostHaps) : 1;
    std::vector<int> differ;
    for (int row = 0; row < nRows; ++row) {
        const SH::Closest c = SH::closestTo(res->rows[(size_t)row], std::max(rgn.start, res->lo), std::min(rgn.end, res->hi), s.source->haplotypes.size(), -1, &differ);
        if (c.best < 0) continue;
        const int least = differ[(size_t)c.best];
        marks.resize(differ.size());
        for (size_t h = 0; h < differ.size(); ++h) {
            if (differ[h] != least) continue;
            marks[h].whole |= least == 0;
            marks[h].who += (marks[h].who.empty() ? "" : ", ") + rowName(*res, row);
        }
        const std::string what = rowName(*res, row) + ", " + std::to_string(c.percent()) + "%";
        bool known = false;
        for (NearAssembly& n : out)
            if (n.h == c.best) { n.text += "; " + what; known = true; }
        if (!known) out.push_back({c.best, s.source->haplotypes[(size_t)c.best] + "   " + what});
    }
    return out;
}

// The colours that differences have in the rows, and what each stands for
static std::vector<std::pair<std::string, ImVec4>> rowColourLabels(const Manager::GwPlot* plot) {
    const State& s = state();
    const RowColours col = rowColours(plot);
    if (s.hap >= 0 && s.source && s.hap < (int)s.source->haplotypes.size()) return {{"not shared with " + s.source->haplotypes[(size_t)s.hap], col.missing}};
    return {{"rare", col.rare}, {"not in pangenome", col.missing}};
}

// ---- For the popups of the reads and of variant tracks ----

std::string frequencyOf(const std::string& chrom, int pos, char kind, int len, const std::string& seq) {
    const State& s = state();
    if (!s.window || s.window->chrom != chrom || pos < s.window->start || pos >= s.window->end || (kind != 'S' && len < 1)) return "";
    const int slack = std::max(kind == 'S' || len < 20 ? 0 : 2, len < 20 ? 0 : len * 4 / 100);  // in size
    const int reach = kind == 'S' ? 0 : len < 20 ? 10 : std::clamp(len, 50, 500);              // in place
    // As the rows have it, where it is one of the sample's: looked for there by its sequence
    if (const auto& res = s.rows.result; res && res->chrom == chrom) {
        const SH::Variant* best = nullptr;
        int least = INT_MAX;
        for (const SH::Row& row : res->rows)
            for (const SH::Variant& v : row.variants) {
                if (v.kind != kind || v.called == 0 || std::abs(v.pos - pos) > reach || (kind == 'S' ? v.seq != seq : std::abs(v.len - len) > slack)) continue;
                const int off = std::abs(v.pos - pos) + std::abs(v.len - len) * 4;
                if (off < least) { least = off; best = &v; }
            }
        if (best) return shareOf(best->same, best->called) + (best->same == 0 && best->like > 0 ? ", " + Utils::formatNum(best->like) + " similar" : "");
    }
    // Else by what the sites of the file near it have, of its base or size
    std::vector<uint8_t> has;
    int called = 0;
    for (const Pangenome::Bubble& b : s.window->bubbles) {
        if (b.pos > pos + reach) break;
        if (b.end() + (kind == 'D' ? 0 : 1) <= pos - reach) continue;
        called = std::max(called, b.called);
        std::vector<uint8_t> fits(b.alleles.size(), 0);
        bool any = false;
        for (size_t a = 1; a < b.alleles.size(); ++a) {
            const Pangenome::Allele& al = b.alleles[a];
            if (al.count == 0) continue;
            if (kind == 'S') fits[a] = b.pos == pos && b.refLen == 1 && al.len == 1 && seq.size() == 1 && al.base == seq[0];
            else fits[a] = std::abs((kind == 'I' ? al.len - b.refLen : b.refLen - al.len) - len) <= slack;
            any |= fits[a] != 0;
        }
        if (!any) continue;
        has.resize(std::max(has.size(), b.gt.size()), 0);
        for (size_t h = 0; h < b.gt.size(); ++h)
            if (b.gt[h] > 0 && fits[(size_t)b.gt[h]]) has[h] = 1;
    }
    const int n = (int)std::count(has.begin(), has.end(), (uint8_t)1);
    if (n == 0) return "not found";
    return shareOf(n, std::max(n, called)) + (kind == 'S' ? "" : ", by size");
}

std::string frequencyOfVcf(const std::string& line) {
    const std::vector<std::string> f = Utils::split(line, '\t');
    if (f.size() < 8) return "";
    int pos = 0;
    try { pos = std::stoi(f[1]) - 1; } catch (...) { return ""; }
    auto info = [&](const char* key) {
        const std::string want = std::string(key) + "=";
        for (std::string x : Utils::split(f[7], ';')) {
            if (x.compare(0, want.size(), want) == 0) { try { return std::abs(std::stoi(x.substr(want.size()))); } catch (...) { return 0; } }
        }
        return 0;
    };
    std::string out;
    const std::vector<std::string> alts = Utils::split(f[4], ',');
    for (size_t i = 0; i < alts.size() && i < 4; ++i) {
        std::string ref = f[3], alt = alts[i], is;
        for (char& c : ref) c = (char)std::toupper((unsigned char)c);
        for (char& c : alt) c = (char)std::toupper((unsigned char)c);
        if (alt.empty()) continue;
        if (alt[0] == '<') {
            int len = info("SVLEN");
            if (len == 0 && info("END") > pos + 1) len = info("END") - pos - 1;
            const char kind = alt.compare(0, 4, "<DEL") == 0 ? 'D' : alt.compare(0, 4, "<INS") == 0 || alt.compare(0, 4, "<DUP") == 0 ? 'I' : 0;
            if (kind) is = frequencyOf(f[0], pos + 1, kind, len, "");
        } else if (alt.find_first_not_of("ACGTN") == std::string::npos) {
            int at = pos;  // without the bases the two share at either end
            while (ref.size() > 1 && alt.size() > 1 && ref.back() == alt.back()) { ref.pop_back(); alt.pop_back(); }
            while (!ref.empty() && !alt.empty() && ref[0] == alt[0]) { ref.erase(0, 1); alt.erase(0, 1); ++at; }
            if (ref.size() == 1 && alt.size() == 1) is = frequencyOf(f[0], at, 'S', 1, alt);
            else if (ref.size() != alt.size()) is = frequencyOf(f[0], at, alt.size() > ref.size() ? 'I' : 'D', std::abs((int)alt.size() - (int)ref.size()), "");
        }
        if (is.empty()) continue;
        out += (out.empty() ? "" : "; ") + (alts.size() > 1 ? (alts[i].size() > 12 ? alts[i].substr(0, 12) + "..." : alts[i]) + ": " : std::string()) + is;
    }
    return out;
}

static void drawRows(Manager::GwPlot* plot, float height, bool& redraw) {
    State& s = state();
    RowsView& v = s.rows;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 p0 = ImGui::GetCursorScreenPos();
    const float width = std::max(20.0f, ImGui::GetContentRegionAvail().x);
    height = std::max(20.0f, height);
    const ImVec2 p1(p0.x + width, p0.y + height);
    v.min = p0;
    v.max = p1;
    v.items.clear();
    v.under.clear();
    for (auto& l : v.labels) l = RowsView::Label();
    ImGui::InvisibleButton("##pangenome_rows", ImVec2(width, height));
    const bool hovered = ImGui::IsItemHovered(), active = ImGui::IsItemActive();
    if (ImGui::IsItemActivated()) {
        s.dragged = false;
        s.panCarry = 0;
    }
    const bool clicked = ImGui::IsItemDeactivated() && !s.dragged && hovered;
    const RowColours col = rowColours(plot);
    dl->AddRectFilled(p0, p1, Themes::UI::u32(col.bg));
    const ImU32 ink = Themes::UI::u32(col.ink), quiet = Themes::UI::u32(col.muted);

    // What stands in the way of drawing them. The graph under them says what is wrong with the file
    if (s.path.empty() || !s.error.empty()) {
        centredText(dl, p0, p1, s.path.empty() ? "No published pangenome for this genome: give a file with 'pangenome <vcf.gz>'" : s.error + ". Click to try again");
        if (clicked && !s.error.empty()) {
            reset();
            redraw = true;
        }
        return;
    }
    if (plot->regions.empty()) {
        centredText(dl, p0, p1, "Open a region to see your haplotypes against the pangenome");
        return;
    }
    const int sel = selectedRegion(plot);
    const Utils::Region& rgn = plot->regions[sel];
    const int rs = rgn.start, re = rgn.end;
    if (re <= rs) return;
    if (re - rs > maxRowsSpan) {
        centredText(dl, p0, p1, "Zoom in below " + Utils::formatNum(maxRowsSpan / 1000) + " kb to see your haplotypes against the pangenome");
        return;
    }
    const bool usable = v.result && v.result->chrom == rgn.chrom && v.result->lo < re && v.result->hi > rs && v.resultBam == v.bam;
    if (!usable) {
        const bool reads = std::any_of(plot->collections.begin(), plot->collections.end(), [&](const Segs::ReadCollection& cl) {
            return cl.regionIdx == sel && cl.bamIdx == v.bam && !cl.readQueue.empty(); });
        centredText(dl, p0, p1, s.source && !s.window ? "Opening " + s.name + " ..." : s.job || !s.window ? "Reading ..." : reads ? "Working out the haplotypes ..." : "No reads here");
        return;
    }
    const SH::Result& r = *v.result;

    // x is the region's own in the alignment view, as in the graph
    const float ms = plot->monitorScale > 0 ? plot->monitorScale : 1.0f;
    float regionX0 = plot->regionLeft(sel) + plot->gap, regionWpx = plot->regionW(sel) - 2 * plot->gap;
    if (regionWpx <= 0) {
        regionX0 = p0.x * ms;
        regionWpx = width * ms;
    }
    const double ppb = (double)(regionWpx / ms) / (double)(re - rs);
    auto X = [&](double pos) { return plot->gapLinearToScreen(regionX0 + (float)((pos - rs) * ppb * ms), sel) / ms; };
    ImGuiIO& io = ImGui::GetIO();
    {
        float panPx = 0;
        if (active && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 4.0f)) {
            s.dragged = true;
            panPx = io.MouseDelta.x;
        }
        // The wheel does here what it does over the reads: up and down zooms, sideways moves along
        const float up = hovered ? io.MouseWheel : 0.0f, along = hovered ? io.MouseWheelH : 0.0f;
        if (std::fabs(up) > std::fabs(along)) {
            if (std::fabs(up) > 0.1f && sel == plot->regionSelection) {
                plot->wheelZoom(up > 0, io.KeyCtrl || io.KeySuper);
                redraw = true;
            }
        } else if (along != 0.0f) {
            panPx += along * 30.0f;
        }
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
    dl->PushClipRect(p0, p1, true);
    ImFont* font = ImGui::GetFont();
    const float fontH = ImGui::GetFontSize(), small = rowSmall, pad = 6.0f;

    // Beyond what has been worked out yet
    if (r.lo > rs) dl->AddRectFilled(p0, ImVec2(X(r.lo), p1.y), Themes::UI::u32(col.muted, 0.08f));
    if (r.hi < re) dl->AddRectFilled(ImVec2(X(r.hi), p0.y), p1, Themes::UI::u32(col.muted, 0.08f));

    if (s.stepWanted != 0 && !graphShown(plot) && !v.job && !v.gather) {  // 'pangenome next' and 'prev'
        const int to = stepVariant(plot, s.stepWanted);
        s.stepWanted = 0;
        if (to >= 0) showVariant(plot, v.row, to, redraw);
    }

    const int nRows = r.split ? std::min(r.haps, SH::mostHaps) : 1;
    const float per = height / (float)nRows;
    const float barH = std::clamp((per - rowTop - rowUnder) * 0.5f, 10.0f, 50.0f);
    const float px = std::max(1.0f, ImGui::GetIO().DisplayFramebufferScale.x);
    const float barW = std::max(1.0f, std::floor(std::clamp((float)ppb - 1.0f, 2.0f, 8.0f) * 0.75f * px) / px);
    const bool fine = re - rs <= 5000;  // small indels are given their size
    auto headOf = [&](bool large) { return large ? 4.0f : re - rs <= 30000 ? 3.0f : 2.5f; };
    const bool compared = s.hap >= 0 && s.source && s.hap < (int)s.source->haplotypes.size();
    const size_t nHap = s.source ? s.source->haplotypes.size() : 0;
    float baseline[SH::mostHaps] = {0};
    for (int row = 0; row < nRows; ++row) {
        const SH::Row& R = r.rows[(size_t)row];
        const float yb = std::floor(p0.y + per * (float)row + (per - barH * 2 - rowTop - rowUnder) * 0.5f + rowTop + barH);
        baseline[row] = yb;

        // The line, broken where no read joins one side of it to the other
        const ImU32 line = Themes::UI::u32(col.muted, 0.7f), faint = Themes::UI::u32(col.muted, 0.3f);
        float from = X(rs);
        for (const SH::Join& j : r.joins) {
            if (j.to <= rs || j.from >= re || (j.rows && !(j.rows >> row & 1))) continue;
            const float a = std::max(X(std::max(j.from, rs)), from), b = X(std::min(j.to, re));
            if (b - a < 3.0f) continue;
            dl->AddLine(ImVec2(from, yb), ImVec2(a, yb), line, 1.0f);
            for (float x = a; x < b; x += 7.0f) dl->AddLine(ImVec2(x, yb), ImVec2(std::min(x + 3.0f, b), yb), j.known ? line : faint, 1.0f);
            if (!j.known) {
                const float mid = (a + b) * 0.5f, tw = font->CalcTextSizeA(small, FLT_MAX, 0.0f, "?").x;
                dl->AddRectFilled(ImVec2(mid - tw, yb - 7.0f), ImVec2(mid + tw, yb + 7.0f), Themes::UI::u32(col.bg));
                dl->AddText(font, small, ImVec2(mid - tw * 0.5f, yb - small * 0.5f), quiet, "?");
            }
            from = b;
        }
        dl->AddLine(ImVec2(from, yb), ImVec2(X(re), yb), line, 1.0f);

        // Its variants, the differences last, over the rest, and indels over single bases
        int missing = 0, alike = 0;
        std::vector<int> order;
        for (size_t i = 0; i < R.variants.size(); ++i) {
            const SH::Variant& x = R.variants[i];
            if (!inView(x, rs, re)) continue;
            missing += seenOf(x) == Seen::Missing;
            alike += seenOf(x) == Seen::Like;
            order.push_back((int)i);
        }
        auto hasIt = [&](const SH::Variant& x) { return !compared ? -1 : s.hap < (int)x.has.size() ? (int)x.has[(size_t)s.hap] : (int)SH::NoData; };
        auto large = [](const SH::Variant& x) { return x.kind != 'S' && (x.len >= 20 || x.len == 0); };
        auto rank = [&](int i) {
            const SH::Variant& x = R.variants[(size_t)i];
            return (apart(x, hasIt(x)) ? 6 : 0) + (large(x) ? 4 : x.kind != 'S' ? 2 : 0) + (seenOf(x) == Seen::Rare ? 1 : 0);
        };
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return rank(a) < rank(b); });
        // The indels whose size is written beside their head, and what is in the way of that
        struct Sized { std::string text; ImU32 col; int len; bool apart; Mark k; };
        std::vector<Sized> sized;
        std::vector<ImVec4> taken;
        auto inTheWay = [&](const Mark& k) {
            if (!k.arc || k.max.x - k.min.x < 24.0f) { taken.emplace_back(k.min.x, k.min.y, k.max.x, k.max.y); return; }
            const float high = k.max.y - k.min.y;
            for (float x = k.min.x; x < k.max.x; x += 6.0f) {
                const float to = std::min(x + 6.0f, k.max.x), a = arcAt(k.x0, k.x1, x) * high, b = arcAt(k.x0, k.x1, to) * high;
                const float lo = std::min(a, b) - 1.0f, hi = std::max(a, b) + 1.0f;
                taken.emplace_back(x, k.below ? k.min.y + lo : k.max.y - hi, to, k.below ? k.min.y + hi : k.max.y - lo);
            }
        };
        // Single bases at one position are stacked: how far up, or down, each position is taken
        std::map<std::pair<int, bool>, float> high;
        auto stackOn = [&](Mark& k, int pos) { const auto it = high.find({pos, k.below}); k.lift = it == high.end() ? 0.0f : it->second + 1.0f; };
        auto stacked = [&](const Mark& k, int pos) { high[{pos, k.below}] = k.below ? k.max.y - yb : yb - k.min.y; };
        const int chosen = shownVariant(row);
        for (int i : order) {
            const SH::Variant& x = R.variants[(size_t)i];
            const float x0 = X(x.spanLo >= 0 ? x.spanLo : x.pos), x1 = x.spanLo >= 0 ? X(x.spanHi) : x.kind == 'D' ? X(x.pos + std::max(1, x.len)) : x0;
            const float at = x.kind == 'S' ? X(x.pos + 0.5) : (x0 + x1) * 0.5f;
            const int is = hasIt(x);
            const ImU32 c = Themes::UI::u32(markColour(col, x, is));
            Mark k = markOf(x, is, at, x0, x1, headOf(large(x)));
            const Pangenome::Bubble* site = compared ? siteOf(x) : nullptr;
            const int instead = is == SH::No ? insteadOf(x, site) : 0;
            if (x.kind == 'S') stackOn(k, x.pos);
            // With what the assembly compared has in its place on the end of it, there is to be room for both
            if (instead && k.none) k.share = std::max(0.3f, 0.9f - (float)site->alleles[(size_t)instead].count / (float)std::max(1, site->called));
            drawMark(dl, k, yb, barH, barW, p0.x, p1.x, c, Themes::UI::u32(col.bg));
            if (x.kind == 'S') stacked(k, x.pos);
            if (instead) {
                Mark o;
                o.x = at;
                o.below = true;
                o.share = (float)site->alleles[(size_t)instead].count / (float)std::max(1, site->called);
                stackOn(o, x.pos);
                const ImU32 its = s.colourDiffs ? c : Themes::UI::u32(baseColour(col, site->alleles[(size_t)instead].base));
                drawMark(dl, o, yb, barH, barW, p0.x, p1.x, its, Themes::UI::u32(col.bg));
                stacked(o, x.pos);
                k.max.y = std::max(k.max.y, o.max.y);  // pointed at as one
            }
            v.items.push_back(RowItem{row, i, std::clamp(k.x, p0.x, p1.x), k.min, k.max, k.x0, k.x1});
            inTheWay(k);
            if (x.inversion() || ((x.kind == 'I' || x.kind == 'D') && (x.len >= (fine ? 2 : 20) || x.len == 0))) sized.push_back({sizeLabel(x), c, x.inversion() ? x.spanHi - x.spanLo : std::max(x.len, x.graphLen), k.below, k});
            if (i == chosen) drawRing(dl, k.x0, k.x1, k.min, k.max, k.below, ink);
        }
        // What the assembly compared has and this haplotype does not
        if (compared)
            for (size_t i = 0; i < R.extras.size(); ++i) {
                const SH::Extra& e = R.extras[i];
                if (s.hap >= (int)e.who.size() || !e.who[(size_t)s.hap]) continue;
                const SH::Extra::Change& c = e.changes[e.which[(size_t)s.hap]];
                if (c.pos >= re || c.pos + std::max(1, c.refLen) <= rs) continue;
                Mark k;
                const int more = c.len - c.refLen;
                k.kind = more > 0 ? 'I' : more < 0 ? 'D' : 'S';
                k.arc = k.kind == 'D';
                k.x0 = X(c.pos);
                k.x1 = k.arc ? X(c.pos + c.refLen) : k.x0;
                k.x = k.kind == 'I' ? k.x0 : k.kind == 'D' ? (k.x0 + k.x1) * 0.5f : X(c.pos + 0.5);
                k.head = headOf(std::abs(more) >= 20);
                k.below = true;
                k.share = c.named ? (float)c.have / (float)std::max(1, c.called) : 0.5f;
                if (!c.named) k.fill = Fill::Dashed;
                const ImU32 tint = s.colourDiffs ? Themes::UI::u32(col.missing) : k.kind == 'I' ? Themes::UI::u32(col.ins) : k.kind == 'D' ? ink : k.kind == 'S' && c.named && c.alt.size() == 1 ? Themes::UI::u32(baseColour(col, c.alt[0])) : quiet;
                drawMark(dl, k, yb, barH, barW, p0.x, p1.x, tint, Themes::UI::u32(col.bg));
                v.under.push_back(RowItem{row, (int)i, std::clamp(k.x, p0.x, p1.x), k.min, k.max, k.x0, k.x1});
                inTheWay(k);
                if (std::abs(more) >= (fine ? 2 : 20)) sized.push_back({(more > 0 ? "+" : "-") + bases(std::abs(more)), tint, std::abs(more), true, k});
            }
        // Sizes, for as many as there is room: large ones first, and of those the differences
        std::stable_sort(sized.begin(), sized.end(), [](const Sized& a, const Sized& b) {
            const bool la = a.len >= 20 || a.len == 0, lb = b.len >= 20 || b.len == 0;
            return la != lb ? la : a.apart != b.apart ? a.apart : a.len > b.len;
        });
        for (const Sized& z : sized) {
            const float w = font->CalcTextSizeA(small, FLT_MAX, 0.0f, z.text.c_str()).x;
            const float end = z.k.below ? z.k.max.y - 4.0f : z.k.min.y + 4.0f, mid = std::floor((z.k.min.x + z.k.max.x - w) * 0.5f);
            const float beside = std::clamp(end - small * 0.5f, yb - barH, yb + barH - small + 2.0f), past = z.k.below ? z.k.max.y : z.k.min.y - small - 1.0f;
            auto room = [&](float l, float y) {
                if (l < p0.x + 2.0f || l + w > p1.x - 2.0f || y < yb - barH - 3.0f || y + small > yb + barH + rowUnder + 1.0f) return false;
                for (size_t i = 0; i < taken.size(); ++i)
                    if (l < taken[i].z + 2.0f && l + w > taken[i].x - 2.0f && y + 1.0f < taken[i].w && y + small - 1.0f > taken[i].y) return false;
                return true;
            };
            // Under an arc that is wide and high enough, past the end of it, or to the right or left of
            // its head; one there is no room for is told where it is pointed at
            const float high = (z.k.max.y - z.k.min.y) * std::min(arcAt(z.k.x0, z.k.x1, mid - 2.0f), arcAt(z.k.x0, z.k.x1, mid + w + 2.0f));
            const ImVec2 right(z.k.max.x + 3.0f, beside), over(mid, past);
            const ImVec2 under = z.k.arc && high > small + 3.0f ? ImVec2(mid, z.k.below ? yb + 3.0f : yb - small - 2.5f) : z.k.arc ? over : right;
            const ImVec2 spots[] = {under, z.k.arc ? over : right, right, ImVec2(z.k.min.x - 3.0f - w, beside), over};
            const ImVec2* at = nullptr;
            for (const ImVec2& p : spots) if (!at && room(p.x, p.y)) at = &p;
            if (!at) continue;
            const float l = at->x, y = at->y;
            taken.emplace_back(l, y, l + w, y + small);
            dl->AddText(font, small, ImVec2(l, y), z.col, z.text.c_str());
        }

        // What it comes to, over the left end: its name, the assembly most like it and how like, and
        // how many of its variants none has. The rest is told where it is pointed at
        RowsView::Label& label = v.labels[row];
        const bool phased = !s.window || s.window->phased;
        const SH::Closest c = nearestOf(r, row, std::max(rs, r.lo), std::min(re, r.hi), nHap, compared ? s.hap : -1);
        std::string name, like;
        if (r.split && R.reads < 2) like = "no reads";
        else if (!compared && order.empty()) like = "as the reference";
        else if (phased && c.best >= 0) {
            label.hap = c.best;
            name = s.source->haplotypes[(size_t)c.best];
            if (!compared && c.exact > 1) name += " +" + Utils::formatNum(c.exact - 1);
            like = std::to_string(c.percent()) + "%";
        }
        // Those with nothing like them there, and those of which only a similar one is
        const std::string lost = (missing > 0 ? Utils::formatNum(missing) + " not in pangenome" : "") + (missing > 0 && alike > 0 ? ", " : "") +
                                 (alike > 0 ? Utils::formatNum(alike) + " only similar" : "");
        struct Part { const std::string text; ImU32 col; bool link; };
        const Part parts[] = {{rowName(r, row), ink, false}, {name, compared ? ink : quiet, true}, {like, ink, false}, {lost, Themes::UI::u32(col.missing), false}};
        float w = 0;
        for (const Part& t : parts) if (!t.text.empty()) w += ImGui::CalcTextSize(t.text.c_str()).x + 9.0f;
        const float top = std::floor(yb - barH - 2.0f);
        label.min = ImVec2(p0.x + viewGap - pad, top);  // in line with the options and the reads
        label.max = ImVec2(std::min(p1.x, p0.x + viewGap + w), top + fontH + 3.0f);
        dl->AddRectFilled(label.min, label.max, Themes::UI::u32(col.bg, 0.94f), 3.0f);
        float x = label.min.x + pad;
        for (const Part& t : parts) {
            if (t.text.empty()) continue;
            const float tw = ImGui::CalcTextSize(t.text.c_str()).x;
            if (t.link) {
                label.nameL = x - 4.0f;
                label.nameR = x + tw + 4.0f;
                const bool over = hovered && ImGui::IsMouseHoveringRect(ImVec2(label.nameL, label.min.y), ImVec2(label.nameR, label.max.y));
                if (over || compared) dl->AddLine(ImVec2(x, top + 1.0f + fontH), ImVec2(x + tw, top + 1.0f + fontH), quiet);
            }
            dl->AddText(ImVec2(x, top + 1.0f), t.col, t.text.c_str());
            x += tw + 9.0f;
        }
    }
    if (r.twoAtMost) {
        const char* t = "Short reads: two haplotypes at most";
        dl->AddText(font, small, ImVec2(p1.x - font->CalcTextSizeA(small, FLT_MAX, 0.0f, t).x - 6.0f, p0.y + 3.0f), quiet, t);
    }
    if ((s.job || v.job || v.gather) && (r.lo > rs || r.hi < re)) {
        const char* t = s.job ? "Reading ..." : "Working out the haplotypes ...";
        dl->AddText(ImVec2(p1.x - ImGui::CalcTextSize(t).x - 6.0f, p1.y - fontH - 3.0f), quiet, t);
    }
    if (plot->opts.centre_line && plot->mode == Manager::SINGLE)
        dl->AddLine(ImVec2(X((rs + re) * 0.5), p0.y), ImVec2(X((rs + re) * 0.5), p1.y), skToU32(plot->opts.theme.lcJoins, 255));
    if (plot->selectedBasePos >= rs && plot->selectedBasePos < re && plot->selectedBaseChrom == rgn.chrom)
        dl->AddLine(ImVec2(X(plot->selectedBasePos + 0.5), p0.y), ImVec2(X(plot->selectedBasePos + 0.5), p1.y), skToU32(plot->opts.theme.lcSelectedBase, 140));
    if (plot->drawLine && ImGui::IsMousePosValid(&io.MousePos) && (hovered || !io.WantCaptureMouse) && io.MousePos.x >= p0.x && io.MousePos.x <= p1.x) {
        const ImU32 lineCol = skToU32(plot->opts.theme.lcJoins, 255);
        dl->AddLine(ImVec2(io.MousePos.x, p0.y), ImVec2(io.MousePos.x, p1.y), lineCol);
        if (hovered)
            ImGui::GetBackgroundDrawList()->AddLine(ImVec2(io.MousePos.x, plot->refSpace / ms), ImVec2(io.MousePos.x, (plot->fb_height - plot->sliderSpace) / ms), lineCol);
    }
    dl->PopClipRect();
    if (!hovered) return;

    const ImVec2 m = io.MousePos;
    for (int row = 0; row < nRows; ++row) {
        const RowsView::Label& l = v.labels[row];
        if (!ImGui::IsMouseHoveringRect(l.min, l.max)) continue;
        const bool onName = l.hap >= 0 && m.x >= l.nameL && m.x <= l.nameR;
        labelTooltip(col, r, row, rs, re, nHap, compared, onName);
        // The assembly named: compared with, or let go. Elsewhere on the label, as off the variants
        if (clicked && onName) s.hap = compared ? -1 : l.hap;
        else if (clicked) { s.hap = -1; v.marked = false; }
        return;
    }
    // The nearest of the row pointed at, on the side of the line pointed at if there are any. Of
    // those as good as on top of one another, a difference or a large one before the rest
    const RowItem *best = nullptr, *low = nullptr;  // a variant, or something only the assembly compared has
    for (int pass = 0; pass < 2 && !best && !low; ++pass) {
        float bestDist = FLT_MAX;
        auto look = [&](const RowItem& it, bool under) {
            const float yb = baseline[it.row];
            const bool below = it.max.y > yb + 1.0f;
            if (m.y < yb - barH - 5.0f || m.y > yb + barH + rowUnder || (pass == 0 && below != (m.y > yb))) return;
            const float inside = m.x >= it.min.x && m.x <= it.max.x ? 0.0f : std::min(std::fabs(m.x - it.min.x), std::fabs(m.x - it.max.x));
            const bool wide = it.max.x - it.min.x > 24.0f && it.x1 > it.x0;
            const float reach = wide ? inside + 1.0f : std::min(std::fabs(m.x - it.x), inside + 2.0f);
            if (reach > std::max(7.0f, barW)) return;
            float ease = below ? 3.0f : 0.0f;
            if (m.y >= it.min.y && m.y <= it.max.y) ease += 0.5f;  // of those stacked, the one pointed at
            if (wide) {  // at its line, or where there is nothing else within it
                const float high = arcAt(it.x0, it.x1, m.x) * (it.max.y - it.min.y);
                if (std::fabs(m.y - (below ? it.min.y + high : it.max.y - high)) > 4.0f) ease -= 12.0f;
            }
            if (!under) {
                const SH::Variant& x = r.rows[(size_t)it.row].variants[(size_t)it.variant];
                if (x.kind != 'S' && (x.len >= 20 || x.len == 0)) ease += 2.0f;
            }
            if (reach - ease > bestDist) return;  // later ones are drawn over it
            bestDist = reach - ease;
            best = under ? nullptr : &it;
            low = under ? &it : nullptr;
        };
        for (const RowItem& it : v.items) look(it, false);
        for (const RowItem& it : v.under) look(it, true);
    }
    if (low) {
        drawRing(dl, low->x0, low->x1, low->min, low->max, true, quiet);
        underTooltip(col, r, r.rows[(size_t)low->row].extras[(size_t)low->variant], low->row);
        ImGui::GetBackgroundDrawList()->AddRectFilled(ImVec2(low->min.x, plot->refSpace / ms), ImVec2(low->max.x, (plot->fb_height - plot->sliderSpace) / ms),
                                                      Themes::UI::u32(Themes::UI::palette().accent, 0.16f));
        return;  // a click, which is how a touch screen points, changes nothing
    }
    if (!best) {
        for (const SH::Join& j : r.joins) {  // or a gap in what joins one side to the other
            const float a = X(std::max(j.from, rs)), b = X(std::min(j.to, re));
            if (j.to <= rs || j.from >= re || m.x < a || m.x > b) continue;
            for (int row = 0; row < nRows; ++row)
                if (std::fabs(m.y - baseline[row]) < 9.0f && (!j.rows || (j.rows >> row & 1)))
                    ImGui::SetTooltip("%s", j.known ? "No read spans this gap\nPhased by the pangenome" : "No read spans this gap\nPhase unknown: haplotypes may swap here");
        }
        if (clicked) {  // lets go of the reads and the assembly chosen
            s.hap = -1;
            v.marked = false;
        }
        return;
    }
    const SH::Variant& x = r.rows[best->row].variants[(size_t)best->variant];
    const bool same = shownVariant(best->row) == best->variant;
    drawRing(dl, best->x0, best->x1, best->min, best->max, best->max.y > baseline[best->row] + 1.0f, ink);
    variantTooltip(col, r, x, best->row, same && v.marked, compared);
    // A band over the reads at the same x
    ImGui::GetBackgroundDrawList()->AddRectFilled(ImVec2(best->min.x, plot->refSpace / ms), ImVec2(best->max.x, (plot->fb_height - plot->sliderSpace) / ms),
                                                  Themes::UI::u32(Themes::UI::palette().accent, 0.16f));
    if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) {
        s.dragged = true;  // its release is not a click
        const SH::Variant to = x;
        if (!same) openVariant(plot, best->row, best->variant);
        v.marked = true;
        goToVariant(plot, r, to, redraw);
    } else if (clicked) {
        if (same && v.marked) v.marked = false;
        else openVariant(plot, best->row, best->variant);
    }
}

// The key to the rows
static void rowsKey(Manager::GwPlot* plot) {
    const RowColours col = rowColours(plot);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const float lh = std::max(26.0f, ImGui::GetTextLineHeightWithSpacing() + 6.0f), gw = 64.0f;
    auto row = [&](const char* text, auto draw, float drop = 7.0f) {  // drop: how far up from the foot its line is
        const ImVec2 p = ImGui::GetCursorScreenPos();
        dl->AddRectFilled(p, ImVec2(p.x + gw, p.y + lh), Themes::UI::u32(col.bg));
        const float yb = p.y + lh - drop;
        dl->AddLine(ImVec2(p.x, yb), ImVec2(p.x + gw, yb), Themes::UI::u32(col.muted, 0.7f), 1.0f);
        draw(p.x + gw * 0.5f, yb);
        dl->AddText(ImVec2(p.x + gw + 14.0f, p.y + (lh - ImGui::GetTextLineHeight()) * 0.5f), ImGui::GetColorU32(ImGuiCol_Text), text);
        ImGui::Dummy(ImVec2(gw + 14.0f + ImGui::CalcTextSize(text).x, lh));
    };
    auto variant = [](char kind, int same, int like = 0) {
        SH::Variant v;
        v.kind = kind;
        if (kind == 'S') v.seq = same > 60 ? "A" : same > 20 ? "C" : "T";  // for their colours, where shown by base
        v.len = 30;
        v.called = same < 0 ? 0 : 89;
        v.same = std::max(0, same);
        v.like = like;
        return v;
    };
    const float h = lh - 10.0f;
    auto mark = [&](const SH::Variant& v, float x, float yb, float half = 0.0f) {
        Mark k = markOf(v, -1, x, x - half, x + half, 4.0f);
        drawMark(dl, k, yb, h, 1.5f, x - gw, x + gw, Themes::UI::u32(markColour(col, v, -1)), Themes::UI::u32(col.bg)); };
    const float hang = lh - 5.0f;
    ImGui::TextDisabled("Your haplotypes");
    row("SNVs, as tall as the share of the pangenome that has them", [&](float x, float yb) { mark(variant('S', 80), x - 14, yb); mark(variant('S', 40), x, yb); mark(variant('S', 14), x + 14, yb); });
    row("An insertion", [&](float x, float yb) { mark(variant('I', 60), x, yb); });
    row("A deletion, from end to end; duplications (dup) and inversions (inv) too", [&](float x, float yb) { mark(variant('D', 60), x, yb, 20.0f); });
    if (state().colourDiffs) row("Rare: in under 5% of the pangenome", [&](float x, float yb) { mark(variant('S', 3), x, yb); });
    row("Not in the pangenome: below the line", [&](float x, float yb) { mark(variant('S', 0), x - 20, yb); mark(variant('I', 0), x - 8, yb); mark(variant('D', 0), x + 14, yb, 10.0f); }, hang);
    row("Not in it, though a similar one is", [&](float x, float yb) { mark(variant('I', 0, 5), x - 8, yb); mark(variant('D', 0, 5), x + 14, yb, 10.0f); }, hang);
    row("Uncertain: the reads or the pangenome cannot tell", [&](float x, float yb) { mark(variant('S', -1), x, yb); });
    row("Compared with one assembly: in both; only in yours, only in it", [&](float x, float yb) {
        const SH::Variant v = variant('S', 60);
        const float d = lh * 0.5f - 3.0f;
        for (int i = 0; i < 3; ++i) {
            const int is = i == 1 ? SH::No : SH::Same;
            Mark k = markOf(v, is, x + (float)(i - 1) * 14.0f, 0, 0, 4.0f);
            k.below = i > 0;
            drawMark(dl, k, yb, d, 1.5f, x - gw, x + gw, Themes::UI::u32(i > 0 && state().colourDiffs ? col.missing : markColour(col, v, is)), Themes::UI::u32(col.bg));
        } }, lh * 0.5f);
    row("No read links the two sides: joined as the pangenome is", [&](float x, float yb) {
        dl->AddRectFilled(ImVec2(x - 16, yb - 2), ImVec2(x + 16, yb + 2), Themes::UI::u32(col.bg));
        for (float a = x - 15; a < x + 14; a += 7) dl->AddLine(ImVec2(a, yb), ImVec2(a + 3, yb), Themes::UI::u32(col.muted), 1.5f); });
    row("The same, and which side goes with which is not known", [&](float x, float yb) {
        dl->AddRectFilled(ImVec2(x - 6, yb - 2), ImVec2(x + 6, yb + 2), Themes::UI::u32(col.bg));
        dl->AddText(ImGui::GetFont(), 11.5f, ImVec2(x - 3, yb - 6), Themes::UI::u32(col.muted), "?"); });
    ImGui::Dummy(ImVec2(0, 4));
    ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + 470.0f);
    ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
    ImGui::TextUnformatted("Haplotypes come from the HP tags, or are worked out from the reads and the pangenome. On each row is the name of the one in the "
                           "pangenome most like it, and the share of SNVs and SVs the two have in common.");
    ImGui::TextUnformatted("Click a variant for its reads, and again to let go of them. Double-click to zoom to it. Drag to pan.");
    ImGui::PopStyleColor();
    ImGui::PopTextWrapPos();
}

}  // namespace PangenomeView
}  // namespace Menu
