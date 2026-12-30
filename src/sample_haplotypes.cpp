// sample_haplotypes.cpp (see sample_haplotypes.h)

#include "sample_haplotypes.h"

#include <tuple>
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <unordered_set>

#include "ankerl_unordered_dense.h"
#include "edlib.h"

namespace SampleHaplotypes {

    namespace {

        constexpr int maxClip = 500;       // clipped bases kept of a read's end
        constexpr int svLen = 20;          // indels from here on are matched by size and likeness, not exactly
        constexpr int maxBlock = 12000;    // longest stretch compared base by base
        constexpr int clipSearch = 20000;  // how far from a breakpoint its other side is looked for

        // The reference held, by position; 'N' past its ends
        struct Ref {
            const std::string& s;
            int lo;
            char at(int p) const { return p >= lo && p < lo + (int)s.size() ? s[(size_t)(p - lo)] : 'N'; }
            int end() const { return lo + (int)s.size(); }
            std::string get(int a, int b) const {
                a = std::max(a, lo);
                b = std::min(b, end());
                return a < b ? s.substr((size_t)(a - lo), (size_t)(b - a)) : std::string();
            }
        };

        struct Hit { int dist{-1}, start{0}, end{0}; };  // end: past the last base

        // Differences of q from the best stretch of t (whole: end to end), and where that is
        Hit align(const std::string& q, const std::string& t, int limit, EdlibAlignMode mode = EDLIB_MODE_HW) {
            Hit h;
            if (q.empty() || t.empty()) return h;
            EdlibAlignResult r = edlibAlign(q.data(), (int)q.size(), t.data(), (int)t.size(),
                                            edlibNewAlignConfig(limit, mode, EDLIB_TASK_LOC, nullptr, 0));
            if (r.status == EDLIB_STATUS_OK && r.editDistance >= 0 && r.numLocations > 0) {
                h.dist = r.editDistance;
                h.start = r.startLocations ? r.startLocations[0] : 0;
                h.end = r.endLocations[0] + 1;
            }
            edlibFreeAlignResult(r);
            return h;
        }

        // An indel written as far left as it goes, and how far right it could go: [lo, hi]
        void leftAlign(const Ref& ref, char kind, int& pos, int len, std::string& seq, int& lo, int& hi) {
            if (kind == 'I' && !seq.empty()) {
                const int n = (int)seq.size();
                int k = 0;
                while (k < 2000 && pos - k > ref.lo && ref.at(pos - 1 - k) == seq[(size_t)(((n - 1 - k) % n + n) % n)]) ++k;
                std::rotate(seq.begin(), seq.begin() + ((n - k % n) % n), seq.end());
                pos -= k;
                int j = 0;
                while (j < 2000 && ref.at(pos + j) == seq[(size_t)(j % n)]) ++j;
                lo = pos;
                hi = pos + j;
            } else if (kind == 'D' && len > 0) {
                int k = 0;
                while (k < 2000 && pos - k > ref.lo && ref.at(pos - 1 - k) == ref.at(pos + len - 1 - k)) ++k;
                pos -= k;
                int j = 0;
                while (j < 2000 && pos + len + j < ref.end() && ref.at(pos + j) == ref.at(pos + len + j)) ++j;
                lo = pos;
                hi = pos + j;
            } else {
                lo = pos;
                hi = pos;
            }
        }

        int tolerance(int len) { return len < svLen ? 0 : std::max(2, len * 7 / 100); }

        struct Event { int pos, len, read; const std::string* seq; };

        // Reads soft-clipped at one place whose clipped bases agree
        struct Break {
            int pos{0};
            bool right{true};       // the reads go on to the right of pos, clipped
            std::vector<int> reads;
            std::string seq;        // what they go on with; for a left one, ending at pos
            bool used{false};
        };

        struct Builder {
            const Input& in;
            const std::atomic<bool>* cancel;
            Ref ref;
            Result& res;
            std::vector<int> frag;                       // per read
            std::vector<std::vector<std::pair<int, int>>> dels;  // per read: its deletions, start and end
            std::vector<std::vector<int>> clipReads;     // per site: reads clipped at it that have it

            Builder(const Input& i, const std::atomic<bool>* c, Result& r) : in(i), cancel(c), ref{i.ref, i.refLo}, res(r) {}
            bool stop() const { return cancel && cancel->load(); }

            void fragments() {
                ankerl::unordered_dense::map<std::string, int> id;
                frag.resize(in.reads.size());
                dels.resize(in.reads.size());
                for (size_t i = 0; i < in.reads.size(); ++i) {
                    const Read& r = in.reads[i];
                    auto it = id.try_emplace(r.qname, (int)res.fragments.size());
                    if (it.second) res.fragments.push_back(r.qname);
                    frag[i] = it.first->second;
                    for (const Diff& d : r.diffs)
                        if (d.kind == 'D') dels[i].emplace_back(d.pos, d.pos + d.len);
                }
            }

            int addSite(int pos, int len, char kind, std::string seq) {
                Site s;
                s.pos = pos;
                s.len = len;
                s.kind = kind;
                s.seq = std::move(seq);
                if (kind == 'I' || kind == 'D') leftAlign(ref, kind, s.pos, len, s.seq, s.lo, s.hi);
                else s.lo = s.hi = pos;
                res.sites.push_back(std::move(s));
                clipReads.emplace_back();
                return (int)res.sites.size() - 1;
            }

            // Differences that several reads share
            void gather() {
                const int from = in.begin(), to = in.end(), span = to - from;
                std::vector<int> depth((size_t)span + 1, 0);
                for (const Read& r : in.reads) {
                    if (r.poor) continue;
                    const int a = std::clamp(r.start, from, to) - from, b = std::clamp(r.end, from, to) - from;
                    if (a < b) { ++depth[(size_t)a]; --depth[(size_t)b]; }
                }
                for (int i = 1; i <= span; ++i) depth[(size_t)i] += depth[(size_t)i - 1];
                auto enough = [&](int pos, int n) {
                    const int d = depth[(size_t)std::clamp(pos - from, 0, span - 1)];
                    return n >= 2 && n * 12 >= d;
                };
                ankerl::unordered_dense::map<uint64_t, int> snv;
                std::map<std::tuple<int, char, int>, std::vector<const std::string*>> small;
                std::vector<Event> large[2];
                std::vector<std::string> keep;  // left-aligned bases of the small insertions
                size_t nSmall = 0;
                for (const Read& r : in.reads)
                    for (const Diff& d : r.diffs) nSmall += d.kind == 'I' && d.len < svLen;
                keep.reserve(nSmall);
                for (size_t i = 0; i < in.reads.size(); ++i) {
                    if (in.reads[i].poor) continue;
                    for (const Diff& d : in.reads[i].diffs) {
                        if (d.low) continue;
                        if (d.kind == 'S') ++snv[(uint64_t)d.pos << 8 | (uint8_t)d.seq[0]];
                        else if (d.len >= svLen) large[d.kind == 'D'].push_back({d.pos, d.len, (int)i, &d.seq});
                        else {
                            static const std::string none;
                            const std::string* s = &none;
                            if (d.kind == 'I') { keep.push_back(d.seq); s = &keep.back(); }
                            small[{d.pos, d.kind, d.len}].push_back(s);
                        }
                    }
                }
                for (const auto& kv : snv)
                    if (enough((int)(kv.first >> 8), kv.second)) addSite((int)(kv.first >> 8), 1, 'S', std::string(1, (char)(kv.first & 255)));
                for (const auto& kv : small) {
                    if (!enough(std::get<0>(kv.first), (int)kv.second.size())) continue;
                    std::map<std::string, int> n;
                    for (const std::string* s : kv.second) ++n[*s];
                    const auto best = std::max_element(n.begin(), n.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
                    addSite(std::get<0>(kv.first), std::get<2>(kv.first), std::get<1>(kv.first), best->first);
                }
                for (int k = 0; k < 2; ++k) groupLarge(large[k], k ? 'D' : 'I', enough);
            }

            // Large indels near each other and of nearly one size are one: aligners put them at
            // different places of a repeat
            template <typename F> void groupLarge(std::vector<Event>& ev, char kind, F enough) {
                std::sort(ev.begin(), ev.end(), [](const Event& a, const Event& b) { return a.pos != b.pos ? a.pos < b.pos : a.len < b.len; });
                for (size_t i = 0; i < ev.size();) {
                    size_t j = i + 1;
                    while (j < ev.size() && ev[j].pos - ev[j - 1].pos <= 200) ++j;
                    std::vector<Event> here(ev.begin() + (long)i, ev.begin() + (long)j);
                    i = j;
                    while (here.size() >= 2) {  // the size most of them have, first
                        std::sort(here.begin(), here.end(), [](const Event& a, const Event& b) { return a.len < b.len; });
                        size_t bestA = 0, bestN = 0;
                        for (size_t a = 0, b = 0; a < here.size(); ++a) {
                            while (b < here.size() && here[b].len - here[a].len <= tolerance(here[a].len) * 2) ++b;
                            if (b - a > bestN) { bestN = b - a; bestA = a; }
                        }
                        if (bestN < 2) break;
                        std::vector<Event> g(here.begin() + (long)bestA, here.begin() + (long)(bestA + bestN));
                        here.erase(here.begin() + (long)bestA, here.begin() + (long)(bestA + bestN));
                        std::sort(g.begin(), g.end(), [](const Event& a, const Event& b) { return a.pos < b.pos; });
                        for (size_t a = 0; a < g.size();) {
                            size_t b = a + 1;
                            while (b < g.size() && g[b].pos - g[b - 1].pos <= std::clamp(g[a].len, 30, 200)) ++b;
                            std::unordered_set<int> who;
                            std::map<std::pair<int, int>, int> n;
                            for (size_t c = a; c < b; ++c) { who.insert(g[c].read); ++n[{g[c].len, g[c].pos}]; }
                            if (enough(g[a].pos, (int)who.size())) {
                                const auto best = std::max_element(n.begin(), n.end(), [](const auto& x, const auto& y) { return x.second < y.second; });
                                std::pair<int, int> pick = best->first;
                                if (best->second < 2) {  // no two alike: the middle one by size
                                    std::sort(g.begin() + (long)a, g.begin() + (long)b, [](const Event& x, const Event& y) { return x.len < y.len; });
                                    pick = {g[(a + b) / 2].len, g[(a + b) / 2].pos};
                                }
                                for (size_t c = a; c < b; ++c)
                                    if (g[c].len == pick.first && g[c].pos == pick.second) { addSite(pick.second, pick.first, kind, *g[c].seq); break; }
                            }
                            std::sort(g.begin() + (long)a, g.begin() + (long)b, [](const Event& x, const Event& y) { return x.pos < y.pos; });
                            a = b;
                        }
                    }
                }
            }

            // The breakpoints reads are clipped at on one side, with the bases they go on with.
            // Clipped bases are handled outwards from the breakpoint, so a left clip is reversed
            std::vector<Break> breaks(bool right) {
                struct C { int pos, read; };
                std::vector<C> cs;
                for (size_t i = 0; i < in.reads.size(); ++i) {
                    const Read& r = in.reads[i];
                    const int p = right ? r.end : r.start;
                    if (!r.poor && (right ? r.clipR : r.clipL).size() >= 8 && p >= in.begin() && p <= in.end()) cs.push_back({p, (int)i});
                }
                std::sort(cs.begin(), cs.end(), [](const C& a, const C& b) { return a.pos < b.pos; });
                std::vector<Break> out;
                std::vector<uint8_t> taken(cs.size(), 0);
                for (size_t i = 0; i < cs.size();) {
                    size_t j = i + 1;
                    while (j < cs.size() && cs[j].pos - cs[j - 1].pos <= 10 && cs[j].pos - cs[i].pos <= 40) ++j;
                    for (int round = 0; round < 3; ++round) {
                        std::map<int, int> at;
                        for (size_t k = i; k < j; ++k) if (!taken[k]) ++at[cs[k].pos];
                        if (at.empty()) break;
                        const int pos = std::max_element(at.begin(), at.end(), [](const auto& a, const auto& b) { return a.second < b.second; })->first;
                        if (at[pos] < 2) break;
                        // Each clip as it runs on from pos: those that start a little further on or
                        // back are brought to it with the reference bases between
                        std::vector<std::pair<size_t, std::string>> tails;
                        for (size_t k = i; k < j; ++k) {
                            if (taken[k] || std::abs(cs[k].pos - pos) > 10) continue;
                            const Read& r = in.reads[(size_t)cs[k].read];
                            std::string t = right ? r.clipR : std::string(r.clipL.rbegin(), r.clipL.rend());
                            const int past = right ? cs[k].pos - pos : pos - cs[k].pos;  // aligned bases beyond pos
                            if (past > 0) {
                                std::string b = right ? ref.get(pos, cs[k].pos) : ref.get(cs[k].pos, pos);
                                if (!right) std::reverse(b.begin(), b.end());
                                t = b + t;
                            } else if (past < 0) {
                                if ((int)t.size() <= -past) continue;
                                t.erase(0, (size_t)-past);
                            }
                            tails.emplace_back(k, std::move(t));
                        }
                        auto consensus = [&](const std::vector<uint8_t>& use) {
                            std::string c;
                            for (size_t x = 0; x < (size_t)maxClip; ++x) {
                                int n[5] = {0, 0, 0, 0, 0}, all = 0;
                                for (size_t t = 0; t < tails.size(); ++t) {
                                    if (!use[t] || x >= tails[t].second.size()) continue;
                                    const char b = tails[t].second[x];
                                    ++n[b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : b == 'T' ? 3 : 4];
                                    ++all;
                                }
                                const int m = (int)(std::max_element(n, n + 4) - n);
                                if (all < 2 || n[m] * 5 < all * 3) break;
                                c += "ACGT"[m];
                            }
                            return c;
                        };
                        std::vector<uint8_t> use(tails.size(), 0);
                        for (size_t t = 0; t < tails.size(); ++t) use[t] = cs[tails[t].first].pos == pos;
                        std::string c = consensus(use);
                        for (size_t t = 0; t < tails.size(); ++t) {
                            const std::string& s = tails[t].second;
                            const size_t n = std::min(s.size(), c.size());
                            size_t same = 0;
                            for (size_t x = 0; x < n; ++x) same += s[x] == c[x];
                            use[t] = n >= 8 && same * 100 >= n * 85;
                        }
                        c = consensus(use);
                        Break b;
                        b.pos = pos;
                        b.right = right;
                        for (size_t t = 0; t < tails.size(); ++t) {
                            if (use[t]) b.reads.push_back(cs[tails[t].first].read);
                            if (use[t] || cs[tails[t].first].pos == pos) taken[tails[t].first] = 1;
                        }
                        if (c.size() < 15 || b.reads.size() < 2) continue;
                        if (!right) std::reverse(c.begin(), c.end());
                        b.seq = std::move(c);
                        out.push_back(std::move(b));
                    }
                    i = j;
                }
                return out;
            }

            // Reads clipped at a site made from breakpoints, or at one the CIGARs of others show
            void clipSite(int pos, int len, char kind, std::string seq, const Break* a, const Break* b,
                          const std::string& left = "", const std::string& right = "", const std::string& note = "") {
                std::vector<int> who;
                for (const Break* x : {a, b})
                    if (x) who.insert(who.end(), x->reads.begin(), x->reads.end());
                int si = -1;
                Site probe;
                probe.pos = pos;
                probe.lo = probe.hi = pos;
                if (kind != 'B' && (kind != 'I' || !seq.empty())) {
                    std::string t = seq;
                    leftAlign(ref, kind, probe.pos, len, t, probe.lo, probe.hi);
                }
                for (size_t i = 0; i < res.sites.size() && si < 0; ++i) {
                    const Site& s = res.sites[i];
                    if (s.kind != kind || std::abs(s.pos - probe.pos) > std::clamp(std::max(len, s.len), 10, 60)) continue;
                    if (kind == 'B' || (len == 0 && s.len >= svLen) || std::abs(s.len - len) <= std::max(1, tolerance(len))) si = (int)i;
                }
                if (si < 0) {
                    si = addSite(pos, len, kind, std::move(seq));
                    res.sites[(size_t)si].left = left;
                    res.sites[(size_t)si].right = right;
                    res.sites[(size_t)si].note = note;
                    if (kind == 'I' && len == 0 && b) res.sites[(size_t)si].lo = std::min(pos, b->pos);
                }
                auto& cr = clipReads[(size_t)si];
                cr.insert(cr.end(), who.begin(), who.end());
            }

            // Where the bases a breakpoint goes on with are on the reference near it, -1 nowhere.
            // For a right one the position of their first base, for a left one past their last
            int placed(const Break& b, int& dist) const {
                const size_t n = std::min<size_t>(b.seq.size(), 80);
                if (n < 20) return -1;
                const std::string q = b.right ? b.seq.substr(0, n) : b.seq.substr(b.seq.size() - n);
                const int from = std::max(ref.lo, b.pos - clipSearch);
                const Hit h = align(q, ref.get(from, b.pos + clipSearch), (int)n * 6 / 100);
                if (h.dist < 0) return -1;
                dist = h.dist;
                return from + (b.right ? h.start : h.end);
            }

            const Break* closeBy(const std::vector<Break>& of, int pos, int within) const {
                const Break* best = nullptr;
                for (const Break& b : of)
                    if (!b.used && std::abs(b.pos - pos) <= within && (!best || std::abs(b.pos - pos) < std::abs(best->pos - pos))) best = &b;
                return best;
            }

            // Structural variants seen as reads clipped at their two ends, as short reads show them
            void clipped() {
                std::vector<Break> R = breaks(true), L = breaks(false);
                auto jump = [&](const Break& b) {  // where split reads say it goes on, when two agree
                    std::vector<int> to;
                    for (int r : b.reads) {
                        const int t = b.right ? in.reads[(size_t)r].toR : in.reads[(size_t)r].fromL;
                        if (t >= 0) to.push_back(t);
                    }
                    std::sort(to.begin(), to.end());
                    return to.size() >= 2 && to[to.size() / 2] - to.front() <= 20 ? to[to.size() / 2] : -1;
                };
                // Joined: the reads go from a to b on the reference. Bases are missing where b is
                // further on, and there twice where it is back
                auto joined = [&](int a, int b, const Break* x, const Break* y) {
                    if (b - a >= 5) clipSite(a, b - a, 'D', "", x, y);
                    else if (a - b >= 5 && a - b <= clipSearch) clipSite(a, a - b, 'I', ref.get(b, a), x, y);
                    else return false;
                    return true;
                };
                // Inverted: the reads go on the other way round elsewhere on this chromosome. Each of
                // its two ends says so, and there from either side: they are the one variant
                auto turned = [&](const Break& b) {
                    std::vector<int> to;
                    for (int r : b.reads) {
                        const std::string& e = b.right ? in.reads[(size_t)r].elseR : in.reads[(size_t)r].elseL;
                        const size_t n = in.chrom.size();
                        if (e.size() > n && e[n] == ':' && e.compare(0, n, in.chrom) == 0 && e.find("reversed", n) != std::string::npos) to.push_back(std::atoi(e.c_str() + n + 1) - 1);
                    }
                    std::sort(to.begin(), to.end());
                    return to.size() >= 3 && to.size() * 2 >= b.reads.size() && to[to.size() / 2] - to.front() <= 30 ? to[to.size() / 2] : -1;
                };
                std::vector<std::pair<int, int>> inverted;
                for (std::vector<Break>* side : {&R, &L}) {
                    for (Break& b : *side) {
                        const int q = b.seq.size() >= 25 ? turned(b) : -1;
                        if (q < 0 || std::abs(q - b.pos) < 50) continue;
                        b.used = true;
                        const int lo = std::min(q, b.pos), hi = std::max(q, b.pos);
                        if (std::any_of(inverted.begin(), inverted.end(), [&](const std::pair<int, int>& i) { return std::abs(i.first - lo) <= 60 && std::abs(i.second - hi) <= 60; })) continue;
                        inverted.emplace_back(lo, hi);
                        clipSite(b.pos, 0, 'B', "", &b, nullptr, b.right ? b.seq : "", b.right ? "" : b.seq, in.chrom + ":" + std::to_string(q + 1) + ", reversed");
                    }
                }
                for (Break& r : R) {
                    if (r.used) continue;
                    int dist = 0;
                    const int q = placed(r, dist);
                    Break* l = const_cast<Break*>(q >= 0 ? closeBy(L, q, 12) : nullptr);
                    const Break* beside = nullptr;  // the other end of an insertion: its bases are
                    for (const Break& b : L)        // there twice, so the reads overlap a little
                        if (!b.used && r.pos - b.pos >= -5 && r.pos - b.pos <= 60 && (!beside || std::abs(r.pos - b.pos) < std::abs(r.pos - beside->pos))) beside = &b;
                    if (q >= 0 && (l || (!beside && dist * 33 <= (int)std::min<size_t>(r.seq.size(), 80) && r.seq.size() >= 30)) && joined(r.pos, q, &r, l)) {
                        r.used = true;
                        if (l) l->used = true;
                        continue;
                    }
                    if (beside) {
                        Break* b = const_cast<Break*>(beside);
                        const std::string twice = b->pos < r.pos ? ref.get(b->pos, r.pos) : std::string();
                        // Read right through where the two ends overlap
                        std::string whole;
                        const int most = (int)std::min(r.seq.size(), b->seq.size());
                        for (int o = most; o >= 15; --o) {
                            int bad = 0;
                            for (int k = 0; k < o && bad * 20 <= o; ++k) bad += r.seq[r.seq.size() - (size_t)o + (size_t)k] != b->seq[(size_t)k];
                            if (bad * 20 <= o) { whole = r.seq + b->seq.substr((size_t)o); break; }
                        }
                        // One clip may run on past the insertion into the reference after it
                        if (whole.empty()) {
                            const std::string after = ref.get(b->pos, b->pos + 25);
                            const Hit h = align(after, r.seq, 1);
                            if (after.size() == 25 && h.dist >= 0 && h.start >= 5) whole = r.seq.substr(0, (size_t)h.start);
                        }
                        // whole ends where the reads right of it start, at b->pos: the bases there
                        // twice belong to it
                        if (!whole.empty()) { const int n = (int)(whole + twice).size(); clipSite(r.pos, n, 'I', whole + twice, &r, b); }
                        else clipSite(r.pos, 0, 'I', "", &r, b, r.seq, b->seq + twice);
                        r.used = b->used = true;
                        continue;
                    }
                    const int t = jump(r);
                    if (t >= 0 && joined(r.pos, t, &r, closeBy(L, t, 12))) {
                        if (Break* o = const_cast<Break*>(closeBy(L, t, 12))) o->used = true;
                        r.used = true;
                    }
                }
                for (Break& l : L) {
                    if (l.used) continue;
                    int dist = 0;
                    const int q = placed(l, dist), t = jump(l);
                    if (q >= 0 && l.seq.size() >= 30 && dist * 33 <= (int)std::min<size_t>(l.seq.size(), 80) && joined(q, l.pos, &l, nullptr)) l.used = true;
                    else if (t >= 0 && joined(t, l.pos, &l, nullptr)) l.used = true;
                }
                // What is left: reads go on from here into something that is not nearby
                for (std::vector<Break>* side : {&R, &L}) {
                    for (const Break& b : *side) {
                        if (b.used || b.reads.size() < 3 || b.seq.size() < 25) continue;
                        std::map<std::string, int> to;
                        for (int r : b.reads) {
                            const std::string& e = b.right ? in.reads[(size_t)r].elseR : in.reads[(size_t)r].elseL;
                            if (!e.empty()) ++to[e.substr(0, e.find(':') == std::string::npos ? e.size() : e.size() - std::min<size_t>(2, e.size()))];
                        }
                        std::string note;
                        for (int r : b.reads) {
                            const std::string& e = b.right ? in.reads[(size_t)r].elseR : in.reads[(size_t)r].elseL;
                            if (!e.empty()) { note = e; break; }
                        }
                        clipSite(b.pos, 0, 'B', "", &b, nullptr, b.right ? b.seq : "", b.right ? "" : b.seq, note);
                    }
                }
            }

            // Which reads have each site
            void observe() {
                std::vector<int> order(in.reads.size());
                std::iota(order.begin(), order.end(), 0);
                std::sort(order.begin(), order.end(), [&](int a, int b) { return in.reads[(size_t)a].start < in.reads[(size_t)b].start; });
                std::vector<int> starts(order.size());
                int longest = 0;
                for (size_t i = 0; i < order.size(); ++i) {
                    const Read& r = in.reads[(size_t)order[i]];
                    starts[i] = r.start;
                    longest = std::max(longest, r.end - r.start);
                }
                std::vector<Site> kept;
                std::vector<std::pair<int, int8_t>> obs;
                for (size_t si = 0; si < res.sites.size(); ++si) {
                    Site& s = res.sites[si];
                    obs.clear();
                    const std::unordered_set<int> clip(clipReads[si].begin(), clipReads[si].end());
                    const int reach = s.kind == 'D' ? s.len : 0;
                    size_t i = (size_t)(std::lower_bound(starts.begin(), starts.end(), s.lo - longest - 80) - starts.begin());
                    for (; i < order.size() && starts[i] <= s.hi + reach + 80; ++i) {
                        const int ri = order[i];
                        if (in.reads[(size_t)ri].poor) continue;
                        const int8_t st = clip.count(ri) ? 1 : state(in.reads[(size_t)ri], dels[(size_t)ri], s);
                        if (st >= 0) obs.emplace_back(frag[(size_t)ri], st);
                    }
                    std::sort(obs.begin(), obs.end());
                    s.obs.clear();
                    for (size_t a = 0; a < obs.size();) {
                        size_t b = a + 1;
                        while (b < obs.size() && obs[b].first == obs[a].first) ++b;
                        // Mates that disagree say nothing of a base; of a large variant one has
                        // reached it and the other, clipped or not, stopped short
                        if (obs[a].second == obs[b - 1].second || s.kind != 'S') s.obs.emplace_back(obs[a].first, obs[b - 1].second);
                        a = b;
                    }
                    s.n = 0;
                    s.of = (int)s.obs.size();
                    for (const auto& o : s.obs) s.n += o.second;
                    if (keepSite(s)) kept.push_back(std::move(s));
                }
                res.sites = std::move(kept);
                std::sort(res.sites.begin(), res.sites.end(), [](const Site& a, const Site& b) { return a.pos != b.pos ? a.pos < b.pos : a.len < b.len; });
            }

            // 1: read r has s, 0: it does not, -1: it cannot say
            static int8_t state(const Read& r, const std::vector<std::pair<int, int>>& del, const Site& s) {
                if (s.kind == 'S') {
                    if (r.weak || r.start > s.pos || r.end <= s.pos) return -1;
                    for (const auto& d : del) if (d.first <= s.pos && s.pos < d.second) return -1;
                    auto it = std::lower_bound(r.diffs.begin(), r.diffs.end(), s.pos, [](const Diff& d, int p) { return d.pos < p; });
                    for (; it != r.diffs.end() && it->pos == s.pos; ++it) {
                        if (it->kind != 'S') continue;
                        if (it->low) return -1;
                        return it->seq[0] == s.seq[0];
                    }
                    return 0;
                }
                if (s.kind != 'B') {
                    const int slack = s.len < svLen && s.len > 0 ? 0 : std::clamp(s.len, 30, 200);
                    auto it = std::lower_bound(r.diffs.begin(), r.diffs.end(), s.pos - slack, [](const Diff& d, int p) { return d.pos < p; });
                    for (; it != r.diffs.end() && it->pos <= s.pos + slack; ++it) {
                        if (it->kind != s.kind) continue;
                        if (s.len > 0 ? std::abs(it->len - s.len) <= tolerance(s.len) : it->len >= svLen) return 1;
                    }
                }
                // Without it: aligned across a place where one with it would not be. Close to its
                // end a read is aligned through an indel with a mismatch or two, or clipped at it
                const int m = s.kind != 'B' && s.len > 0 && s.len < 10 ? 3 : 12;
                auto across = [&](int a, int b) {
                    if (r.start > a - m || r.end < b + m) return false;
                    return true;
                };
                if (across(s.lo, s.hi) || (s.kind == 'D' && s.len >= svLen && across(s.lo + s.len, s.hi + s.len))) return 0;
                return -1;
            }

            bool keepSite(const Site& s) const {
                const int least = s.of >= 12 ? 3 : 2;
                if (s.n >= least && s.n * 5 >= s.of) return true;
                return s.n >= 2 && s.n * 12 >= s.of && tagged;  // on one haplotype it may be all of its reads
            }

            bool tagged{false};
        };

        // The assemblies' own bases over the reference, from the graph's bubbles: the outermost
        // ones, and the ones inside them where those are too long to compare
        struct Panel {
            const Pangenome::Window& w;
            Ref ref;
            size_t n;
            std::vector<int> use;      // bubbles, in order; those of a graph do not overlap
            std::vector<int> reach;    // how far those up to each go
            std::vector<int> wide;     // not of a graph: too long to lay out with what else is there
            std::vector<uint8_t> known;

            Panel(const Pangenome::Window& win, Ref r) : w(win), ref(r), n(win.bubbles.empty() ? 0 : win.bubbles[0].gt.size()) {
                std::unordered_map<std::string, std::vector<int>> inside;
                std::unordered_set<std::string> ids;
                for (const auto& b : w.bubbles) ids.insert(b.id);
                std::vector<int> open;
                for (int i = 0; i < (int)w.bubbles.size(); ++i) {
                    const auto& b = w.bubbles[(size_t)i];
                    if (b.level > 0 && !b.parent.empty() && ids.count(b.parent)) inside[b.parent].push_back(i);
                    else open.push_back(i);
                }
                while (!open.empty()) {
                    std::vector<int> next;
                    for (int i : open) {
                        const auto& b = w.bubbles[(size_t)i];
                        if (comparable(b)) { use.push_back(i); continue; }
                        const auto it = inside.find(b.id);
                        if (it != inside.end()) next.insert(next.end(), it->second.begin(), it->second.end());
                    }
                    open = std::move(next);
                }
                std::sort(use.begin(), use.end(), [&](int a, int b) { return w.bubbles[(size_t)a].pos < w.bubbles[(size_t)b].pos; });
                std::vector<int> apart;
                for (int i : use) {
                    const auto& b = w.bubbles[(size_t)i];
                    if (!w.graph && std::max(b.refLen, b.maxAltLen) > 2000) { wide.push_back(i); continue; }
                    if (!w.graph || apart.empty() || b.pos >= w.bubbles[(size_t)apart.back()].end()) apart.push_back(i);
                }
                if (!w.graph) for (int i = 0; i < (int)w.bubbles.size(); ++i) if (!comparable(w.bubbles[(size_t)i])) wide.push_back(i);
                use = std::move(apart);
                for (int i : use) reach.push_back(std::max(reach.empty() ? 0 : reach.back(), w.bubbles[(size_t)i].end()));
                known.assign(n, 0);
                for (const auto& b : w.bubbles)
                    for (size_t h = 0; h < n && h < b.gt.size(); ++h) known[h] |= b.gt[h] >= 0;
            }

            static bool comparable(const Pangenome::Bubble& b) {
                if (std::max(b.refLen, b.maxAltLen) > maxBlock) return false;
                for (size_t a = 1; a < b.alleles.size(); ++a)
                    if (b.alleles[a].count > 0 && b.alleles[a].len > 0 && b.alleles[a].seq.empty()) return false;
                return true;
            }
            const Pangenome::Bubble& at(size_t k) const { return w.bubbles[(size_t)use[k]]; }

            // [lo, hi) widened over the bubbles it touches; those, as [from, to)
            void widen(int& lo, int& hi, size_t& from, size_t& to) const {
                from = (size_t)(std::partition_point(reach.begin(), reach.end(), [&](int e) { return e < lo; }) - reach.begin());
                to = from;
                while (to < use.size() && at(to).pos <= hi) {
                    lo = std::min(lo, at(to).pos);
                    hi = std::max(hi, at(to).end());
                    ++to;
                }
                while (from > 0 && reach[from - 1] >= lo) lo = std::min(lo, at(--from).pos);
            }

            // Assemblies that go one way through the bubbles [from, to), and their bases over [lo, hi)
            struct Path { std::vector<int> who; std::string seq; bool isRef{true}; };
            void paths(int lo, int hi, size_t from, size_t to, std::vector<Path>& out, std::vector<uint8_t>& unknown) const {
                out.clear();
                unknown.assign(n, 0);
                std::map<std::vector<int16_t>, size_t> seen;
                std::vector<int16_t> key(to - from);
                for (size_t h = 0; h < n; ++h) {
                    bool ok = known[h];
                    for (size_t k = from; k < to && ok; ++k) {
                        key[k - from] = at(k).gt[h];
                        ok = key[k - from] >= 0;
                    }
                    // Off the graph's bubbles, an assembly in neither of those either side is not here
                    if (ok && from == to) {
                        const bool l = from > 0 && at(from - 1).gt[h] < 0, r = from < use.size() && at(from).gt[h] < 0;
                        ok = !(l && (r || from == use.size())) && !(r && from == 0);
                    }
                    if (!ok) { unknown[h] = 1; continue; }
                    auto it = seen.try_emplace(key, out.size());
                    if (it.second) {
                        Path p;
                        int pos = lo;
                        for (size_t k = from; k < to; ++k) {
                            const auto& b = at(k);
                            const int a = key[k - from];
                            if (a == 0 || b.pos < pos) continue;  // as the reference, or inside a change it has already
                            p.seq += ref.get(pos, b.pos);
                            p.seq += b.alleles[(size_t)a].seq;
                            p.isRef = false;
                            pos = b.end();
                        }
                        p.seq += ref.get(pos, hi);
                        out.push_back(std::move(p));
                    }
                    out[it.first->second].who.push_back((int)h);
                }
            }
        };

        // q against t end to end, one letter per step: '=' 'X', 'I' a base only q has, 'D' only t
        std::string trace(const std::string& q, const std::string& t) {
            std::string out;
            if (q == t) return std::string(q.size(), '=');
            if (q.empty() || t.empty()) return std::string(q.size(), 'I') + std::string(t.size(), 'D');
            EdlibAlignResult r = edlibAlign(q.data(), (int)q.size(), t.data(), (int)t.size(),
                                            edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0));
            if (r.status == EDLIB_STATUS_OK && r.alignment) {
                out.reserve((size_t)r.alignmentLength);
                for (int i = 0; i < r.alignmentLength; ++i) out += "=IDX"[r.alignment[i]];
            }
            edlibFreeAlignResult(r);
            return out;
        }

        // trace, but where the two differ a good deal in length and one gap, with bases that differ
        // either side of it, does about as well as the several an edit distance comes to in a
        // repeat, that one
        std::string traceOneGap(const std::string& q, const std::string& t) {
            std::string tr = trace(q, t);
            const int nq = (int)q.size(), nt = (int)t.size(), d = std::abs(nq - nt), n = std::min(nq, nt);
            if (d < svLen) return tr;
            const int edits = (int)(tr.size() - (size_t)std::count(tr.begin(), tr.end(), '='));
            int bad = 0;  // with the gap at 0: all of the shorter against the end of the longer
            for (int i = 0; i < n; ++i) bad += q[(size_t)(nq - n + i)] != t[(size_t)(nt - n + i)];
            int best = bad, at = 0;
            for (int i = 0; i < n; ++i) {
                bad += (q[(size_t)i] != t[(size_t)i]) - (q[(size_t)(nq - n + i)] != t[(size_t)(nt - n + i)]);
                if (bad < best) { best = bad; at = i + 1; }
            }
            if (best > (edits - d) * 2 + 4 + d / 20) return tr;
            tr.clear();
            for (int i = 0; i < at; ++i) tr += q[(size_t)i] == t[(size_t)i] ? '=' : 'X';
            tr.append((size_t)d, nq > nt ? 'I' : 'D');
            for (int i = at; i < n; ++i) tr += q[(size_t)(nq - n + i)] == t[(size_t)(nt - n + i)] ? '=' : 'X';
            return tr;
        }

        // An assembly's differences from the reference over one stretch
        std::vector<Diff> diffsOf(const Ref& ref, int lo, const std::string& r, const std::string& h) {
            std::vector<Diff> out;
            const std::string tr = traceOneGap(h, r);
            int p = lo;
            size_t q = 0;
            for (size_t i = 0; i < tr.size();) {
                const char c = tr[i];
                size_t j = i + 1;
                while (c != '=' && c != 'X' && j < tr.size() && tr[j] == c) ++j;
                const int len = (int)(j - i);
                Diff d;
                d.pos = p;
                d.len = len;
                if (c == 'X') { d.kind = 'S'; d.seq = h.substr(q, 1); out.push_back(d); }
                else if (c == 'I') { d.kind = 'I'; d.seq = h.substr(q, (size_t)len); }
                else if (c == 'D') d.kind = 'D';
                if (c == 'I' || c == 'D') {
                    int a = 0, b = 0;
                    leftAlign(ref, d.kind, d.pos, len, d.seq, a, b);
                    out.push_back(d);
                }
                if (c != 'I') p += len;
                if (c != 'D') q += (size_t)len;
                i = j;
            }
            return out;
        }

        bool alike(const std::string& a, const std::string& b) {
            if (a.empty() || b.empty()) return true;
            const int most = (int)std::max(a.size(), b.size());
            return align(a, b, most / 4, EDLIB_MODE_NW).dist >= 0;
        }

        // Does a list of differences hold this one: Same, or Like for a large one of another size
        Has holds(const std::vector<Diff>& ds, const Site& s, int* size = nullptr) {
            Has got = No;
            for (const Diff& d : ds) {
                if (d.kind != s.kind) continue;
                if (s.kind == 'S') {
                    if (d.pos == s.pos && d.seq == s.seq) return Same;
                } else if (s.len < svLen) {
                    if (d.pos == s.pos && d.len == s.len && (s.kind == 'D' || d.seq == s.seq)) return Same;
                } else if (d.pos >= s.lo - std::clamp(s.len, 30, 200) && d.pos <= s.hi + std::clamp(s.len, 30, 200)) {
                    const int off = std::abs(d.len - s.len);
                    if (off <= std::max(2, s.len * 3 / 100) && (s.kind == 'D' || alike(d.seq, s.seq))) return Same;
                    if (off * 2 <= std::max(d.len, s.len)) {
                        if (size && (got == No || off < std::abs(*size - s.len))) *size = d.len;
                        got = Like;
                    }
                }
            }
            return got;
        }

        int slackOf(const Site& s) { return s.len >= svLen && s.kind != 'S' ? std::clamp(s.len / 2, 20, 60) : 2; }

        // An insertion known by its ends only, or a breakpoint: whether an assembly's bases h (over
        // the site and pad each side) hold the join at each end that is known
        Has holdsEnds(const Ref& ref, const Site& s, const std::string& h, const std::string& r) {
            int ends = 0, found = 0;
            auto end = [&](const std::string& q) {
                if (q.empty()) return;
                ++ends;
                const int limit = std::max(2, (int)q.size() * 8 / 100);
                const Hit there = align(q, h, limit);
                if (there.dist < 0) return;
                const Hit here = align(q, r, there.dist + 5);
                found += here.dist < 0 || here.dist >= there.dist + 6;  // not just the reference's own bases
            };
            if (!s.left.empty()) end(ref.get(s.pos - 20, s.pos) + s.left.substr(0, 100));
            if (!s.right.empty()) end((s.right.size() > 100 ? s.right.substr(s.right.size() - 100) : s.right) + ref.get(s.pos, s.pos + 20));
            return found == 0 ? No : found == ends ? Same : Like;
        }

        // Which assemblies have each site, taken alone: what blocks no read joins are put together by
        void siteInPanel(const Panel& panel, const std::vector<Site>& sites, std::vector<std::vector<uint8_t>>& has, const std::atomic<bool>* cancel) {
            has.assign(sites.size(), std::vector<uint8_t>(panel.n, NoData));
            // Sites in the same stretch share its alignments
            std::map<std::pair<int, int>, std::vector<int>> by;
            std::map<std::pair<int, int>, std::pair<size_t, size_t>> range;
            for (size_t i = 0; i < sites.size(); ++i) {
                const Site& s = sites[i];
                int lo = s.lo - slackOf(s), hi = s.hi + (s.kind == 'D' ? s.len : 1) + slackOf(s);
                size_t from, to;
                panel.widen(lo, hi, from, to);
                if (hi - lo > maxBlock * 2) continue;
                by[{lo, hi}].push_back((int)i);
                range[{lo, hi}] = {from, to};
            }
            std::vector<Panel::Path> paths;
            std::vector<uint8_t> unknown;
            for (const auto& kv : by) {
                if (cancel && cancel->load()) return;
                const int lo = kv.first.first, hi = kv.first.second;
                const auto rg = range[kv.first];
                panel.paths(lo, hi, rg.first, rg.second, paths, unknown);
                const std::string r = panel.ref.get(lo, hi);
                for (const auto& p : paths) {
                    std::vector<Diff> ds;
                    if (!p.isRef) ds = diffsOf(panel.ref, lo, r, p.seq);
                    for (int i : kv.second) {
                        const Site& s = sites[(size_t)i];
                        uint8_t v = No;
                        if (!p.isRef) {
                            if (s.kind == 'B' || s.len == 0)
                                v = holdsEnds(panel.ref, s, panel.ref.get(lo - 40, lo) + p.seq + panel.ref.get(hi, hi + 40), panel.ref.get(lo - 40, hi + 40));
                            else v = holds(ds, s);
                        }
                        for (int h : p.who) has[(size_t)i][(size_t)h] = v;
                    }
                }
            }
        }

        // Structural variants of the graph in short reads. Few such reads show one in their CIGAR,
        // and in a repeat they align straight through it: a copy lost there leaves the same bases,
        // only fewer of them. So the ways the assemblies go through a bubble are tried in twos, as
        // the sample's two haplotypes, by how often the reads would then have each k-mer. Adds what
        // the likeliest two have, 20 bp or more, that the reads show in no other way
        void shortSites(const Panel& panel, const Input& in, const std::vector<int>& frag, std::vector<Site>& sites, const std::atomic<bool>* cancel) {
            constexpr int K = 27, reach = 90;  // reach: into bases the reference lacks, reads aligned beside them go no further
            using Map = ankerl::unordered_dense::map<uint64_t, int>;
            auto each = [](const std::string& s, auto f) {  // every k-mer of s, and where it starts
                uint64_t v = 0;
                int have = 0;
                for (size_t i = 0; i < s.size(); ++i) {
                    const int c = s[i] == 'A' ? 0 : s[i] == 'C' ? 1 : s[i] == 'G' ? 2 : s[i] == 'T' ? 3 : -1;
                    if (c < 0) { have = 0; continue; }
                    v = (v << 2 | (uint64_t)c) & ((1ull << (2 * K)) - 1);
                    if (++have >= K) f(v, (int)i + 1 - K);
                }
            };
            struct Locus {
                int lo, hi;
                std::vector<Panel::Path> paths;
                std::vector<std::vector<std::pair<int, int>>> kmers;  // per path: ids, and how many times each
                std::vector<int> beside;                              // of the reference either side, there once
                int refPath{-1};
            };
            std::vector<Locus> loci;
            Map inRef, id;
            std::vector<float> part;  // per k-mer: of the reads with it, the share aligned here for all that
            double readLen = 0;
            size_t nReads = 0;
            for (const Read& r : in.reads) if (!r.bases.empty()) { readLen += (double)r.bases.size(); ++nReads; }
            readLen /= (double)std::max<size_t>(1, nReads);
            each(in.ref, [&](uint64_t v, int) { ++inRef[v]; });
            std::vector<uint8_t> unknown;
            size_t bases = 0;
            for (size_t k = 0; k < panel.use.size(); ++k) {
                const auto& b = panel.at(k);
                bool large = false;
                for (const auto& a : b.alleles) large |= a.count > 0 && std::abs(a.len - b.refLen) >= svLen;
                for (const auto& a : b.alleles) if (a.len >= svLen && !a.seq.empty() && a.seq[0] == 'N') large = false;  // its bases are not known
                if (!large || b.pos < in.lo || b.end() > in.hi) continue;
                if (cancel && cancel->load()) return;
                Locus l;
                l.lo = b.pos - 10;
                l.hi = b.end() + 10;
                size_t from, to;
                panel.widen(l.lo, l.hi, from, to);
                if ((!loci.empty() && loci.back().lo == l.lo) || l.hi - l.lo > maxBlock) continue;
                panel.paths(l.lo, l.hi, from, to, l.paths, unknown);
                for (size_t p = 0; p < l.paths.size(); ++p) if (l.paths[p].isRef) l.refPath = (int)p;
                if (l.refPath < 0) {
                    l.refPath = (int)l.paths.size();
                    l.paths.push_back({{}, panel.ref.get(l.lo, l.hi), true});
                }
                Map here;  // of the reference: k-mers that are elsewhere too say nothing
                each(panel.ref.get(l.lo - K + 1, l.hi + K - 1), [&](uint64_t v, int) { ++here[v]; });
                for (const auto& p : l.paths) {
                    const std::string s = panel.ref.get(l.lo - K + 1, l.lo) + p.seq + panel.ref.get(l.hi, l.hi + K - 1);
                    std::map<int, int> n;
                    each(s, [&](uint64_t v, int at) {
                        const auto r = inRef.find(v);
                        const auto h = r == inRef.end() ? here.end() : here.find(v);
                        if (r != inRef.end() && (h == here.end() || h->second < r->second)) return;
                        if (r == inRef.end() && at > reach && at < (int)s.size() - K - reach) return;
                        const int k2 = id.try_emplace(v, (int)id.size()).first->second;
                        ++n[k2];
                        part.resize(id.size(), 0.0f);
                        // Into bases the reference lacks, only as far as a read still has some 20 beside them
                        const float in2 = r == inRef.end() ? (float)std::max(0, std::min(at, (int)s.size() - K - at) - 5) : 0.0f;
                        part[(size_t)k2] = std::max(part[(size_t)k2], std::clamp(1.0f - in2 / (float)std::max(40.0, readLen - K - 15), 0.1f, 1.0f));
                    });
                    l.kmers.emplace_back(n.begin(), n.end());
                    bases += s.size();
                }
                for (const auto& side : {panel.ref.get(l.lo - 300, l.lo), panel.ref.get(l.hi, l.hi + 300)})
                    each(side, [&](uint64_t v, int) { if (inRef[v] == 1) l.beside.push_back(id.try_emplace(v, (int)id.size()).first->second); });
                loci.push_back(std::move(l));
                if (bases > 20000000) break;
            }
            if (loci.empty()) return;
            // The reads that have each of them, one for every time they do
            part.resize(id.size(), 1.0f);
            std::vector<std::vector<int>> who(id.size());
            for (size_t i = 0; i < in.reads.size(); ++i) {
                if (in.reads[i].bases.empty()) continue;
                each(in.reads[i].bases, [&](uint64_t v, int) {
                    const auto it = id.find(v);
                    if (it != id.end()) who[(size_t)it->second].push_back((int)i);
                });
            }
            for (Locus& l : loci) {
                if (cancel && cancel->load()) return;
                if (l.beside.size() < 60) continue;
                std::vector<int> d;
                for (int k : l.beside) d.push_back((int)who[(size_t)k].size());
                std::nth_element(d.begin(), d.begin() + (long)d.size() / 2, d.end());
                const float each1 = (float)d[d.size() / 2] / 2.0f;  // times a k-mer is read for each time a haplotype has it
                if (each1 < 2.5f) continue;
                // The k-mers the paths do not all have alike
                const size_t n = l.paths.size();
                std::map<int, std::vector<uint8_t>> times;
                for (size_t p = 0; p < n; ++p)
                    for (const auto& k : l.kmers[p]) {
                        auto& v = times.try_emplace(k.first, std::vector<uint8_t>(n, 0)).first->second;
                        v[p] = (uint8_t)std::min(k.second, 15);
                    }
                std::vector<int> some;
                for (const auto& kv : times)
                    if (std::any_of(kv.second.begin(), kv.second.end(), [&](uint8_t v) { return v != kv.second[0]; })) some.push_back(kv.first);
                if (some.empty()) continue;
                const size_t every = some.size() / 1500 + 1;  // enough of them, evenly
                std::vector<int> used;
                for (size_t x = 0; x < some.size(); x += every) used.push_back(some[x]);
                std::vector<float> like(used.size() * 31);  // by the times the two haplotypes have it
                std::vector<uint8_t> has(n * used.size());
                for (size_t x = 0; x < used.size(); ++x) {
                    const float c = (float)who[(size_t)used[x]].size();
                    float best = -1e30f;
                    for (int m = 0; m <= 30; ++m) {
                        const float mu = each1 * ((float)m * part[(size_t)used[x]] + 0.04f), var = mu * 1.6f + 1.0f + 0.04f * mu * mu;  // wider than chance: coverage is uneven
                        const float v = -0.5f * ((c - mu) * (c - mu) / var + std::log(var));
                        like[x * 31 + (size_t)m] = v;
                        best = std::max(best, v);
                    }
                    for (int m = 0; m <= 30; ++m) like[x * 31 + (size_t)m] = std::max(like[x * 31 + (size_t)m] - best, -8.0f);  // no one k-mer decides
                    const auto& v = times[used[x]];
                    for (size_t p = 0; p < n; ++p) has[p * used.size() + x] = v[p];
                }
                auto score = [&](size_t a, size_t b) {
                    float s = 0;
                    const uint8_t *x = &has[a * used.size()], *y = &has[b * used.size()];
                    for (size_t k = 0; k < used.size(); ++k) s += like[k * 31 + x[k] + y[k]];
                    return s * (float)every / 20.0f;  // one read has some twenty of them together
                };
                size_t A = 0, B = 0;
                float best = -1e30f;
                std::vector<float> sc(n * n, 0);
                for (size_t a = 0; a < n; ++a)
                    for (size_t b = a; b < n; ++b) {
                        const float share = std::log((float)std::max<size_t>(1, l.paths[a].who.size()) * (float)std::max<size_t>(1, l.paths[b].who.size()));
                        sc[a * n + b] = score(a, b) + 0.3f * share;
                        if (sc[a * n + b] > best) { best = sc[a * n + b]; A = a; B = b; }
                    }
                // A path is there for sure where no two do nearly as well that are both of other sizes
                auto without = [&](size_t p) {
                    const int size = (int)l.paths[p].seq.size();
                    auto other = [&](size_t x) { return std::abs((int)l.paths[x].seq.size() - size) >= svLen; };
                    float m = -1e30f;
                    for (size_t a = 0; a < n; ++a)
                        for (size_t b = a; b < n; ++b) if (other(a) && other(b)) m = std::max(m, sc[a * n + b]);
                    return m;
                };
                const float fit = best * 20.0f / (float)(used.size() * every);  // a k-mer, on average: the graph has nothing like it where low
                if (fit < -1.5f) continue;
                const std::string r = panel.ref.get(l.lo, l.hi);
                auto only = [&](size_t p, size_t not1) {  // reads with two or more k-mers that p has and the other has not
                    std::map<int, int> c;
                    for (int x : some) {
                        const auto& v = times[x];
                        if (v[p] > 0 && v[not1] == 0) for (int i : who[(size_t)x]) ++c[frag[(size_t)i]];
                    }
                    std::vector<int> f;
                    for (const auto& kv : c) if (kv.second >= 2) f.push_back(kv.first);
                    return f;
                };
                for (int turn = 0; turn < (A == B ? 1 : 2); ++turn) {
                    const size_t p = turn ? B : A, q = turn ? A : B;
                    if (l.paths[p].isRef || best - without(p) < 6.0f) continue;
                    const std::vector<Diff> mine = diffsOf(panel.ref, l.lo, r, l.paths[p].seq);
                    const std::vector<Diff> theirs = A == B ? std::vector<Diff>() : diffsOf(panel.ref, l.lo, r, l.paths[q].seq);
                    for (const Diff& d : mine) {
                        if (d.kind == 'S' || d.len < svLen) continue;
                        Site s;
                        s.pos = d.pos;
                        s.len = d.len;
                        s.kind = d.kind;
                        s.seq = d.seq;
                        leftAlign(panel.ref, s.kind, s.pos, s.len, s.seq, s.lo, s.hi);
                        const bool both = A == B || holds(theirs, s) == Same;
                        if (both && turn) continue;  // came with the other
                        bool known = false;
                        for (const Site& o : sites) {
                            if (o.kind != s.kind && o.kind != 'B') continue;
                            if (std::abs(o.pos - s.pos) > std::clamp(s.len, 30, 200) + (o.hi - o.lo) + (s.hi - s.lo)) continue;
                            if (o.len >= svLen && std::abs(o.len - s.len) > std::max(5, tolerance(s.len) * 2)) continue;
                            if (o.kind != 'B' && o.len > 0 && o.len < svLen) continue;
                            known = true;
                        }
                        if (known) continue;
                        const std::vector<int> yes = only(p, both ? (size_t)l.refPath : q), no = only(both ? (size_t)l.refPath : q, p);
                        for (int f : yes) if (!std::binary_search(no.begin(), no.end(), f)) s.obs.emplace_back(f, (int8_t)1);
                        if (!both) for (int f : no) if (!std::binary_search(yes.begin(), yes.end(), f)) s.obs.emplace_back(f, (int8_t)0);
                        std::sort(s.obs.begin(), s.obs.end());
                        s.of = (int)s.obs.size();
                        for (const auto& o : s.obs) s.n += o.second;
                        s.copies = both ? 2 : 1;
                        sites.push_back(std::move(s));
                    }
                }
            }
            std::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.pos != b.pos ? a.pos < b.pos : a.len < b.len; });
        }

        // Single bases where assemblies leave the reference and the reads, there being enough, do not
        std::vector<Extra> asReference(const Panel& panel, const Input& in, const std::vector<Site>& sites) {
            std::vector<int> depth((size_t)(in.hi - in.lo) + 1, 0);
            for (const Read& r : in.reads) {
                if (r.poor) continue;
                const int a = std::clamp(r.start, in.lo, in.hi) - in.lo, b = std::clamp(r.end, in.lo, in.hi) - in.lo;
                if (a < b) { ++depth[(size_t)a]; --depth[(size_t)b]; }
            }
            for (size_t i = 1; i < depth.size(); ++i) depth[i] += depth[i - 1];
            std::vector<Extra> out;
            for (size_t k = 0; k < panel.use.size(); ++k) {
                const auto& b = panel.at(k);
                if (b.refLen != 1 || b.pos < in.lo || b.pos >= in.hi || depth[(size_t)(b.pos - in.lo)] < 8) continue;
                auto it = std::lower_bound(sites.begin(), sites.end(), b.pos - 3, [](const Site& s, int p) { return s.pos < p; });
                if (it != sites.end() && it->pos <= b.pos + 3) continue;
                Extra e;
                e.pos = b.pos;
                e.who.assign(panel.n, No);
                int n = 0;
                for (size_t h = 0; h < panel.n; ++h) {
                    if (b.gt[h] < 0) e.who[h] = NoData;
                    else if (b.alleles[(size_t)b.gt[h]].len == 1 && b.gt[h] > 0) { e.who[h] = Same; ++n; }
                }
                if (n > 0) out.push_back(std::move(e));
            }
            return out;
        }

        // The haplotypes of reads without HP tags
        struct Phaser {
            Result& res;
            const std::vector<std::vector<uint8_t>>& has;  // per site and assembly
            std::vector<int> node;       // site of each
            std::vector<int8_t> orient;  // 1: the variant is on side 1
            std::vector<int> block;
            std::vector<std::vector<std::pair<int, int8_t>>> seen;  // per fragment: node, and 1 has it, -1 not

            // Sites some reads have and some do not
            void nodes() {
                seen.assign(res.fragments.size(), {});
                node.clear();
                for (size_t i = 0; i < res.sites.size(); ++i) {
                    const Site& s = res.sites[i];
                    if (s.copies ? s.copies == 2 : s.n * 5 > s.of * 4 || s.of - s.n < 2) continue;
                    const int k = (int)node.size();
                    node.push_back((int)i);
                    for (const auto& o : s.obs) seen[(size_t)o.first].emplace_back(k, o.second ? 1 : -1);
                }
                orient.assign(node.size(), 1);
                block.resize(node.size());
                std::iota(block.begin(), block.end(), 0);
            }

            void byReads() {
                ankerl::unordered_dense::map<uint64_t, std::pair<int, int>> link;  // agreements less disagreements, and all
                for (const auto& f : seen)
                    for (size_t a = 0; a < f.size(); ++a)
                        for (size_t b = a + 1; b < f.size() && b <= a + 24; ++b) {
                            auto& l = link[(uint64_t)f[a].first << 32 | (uint32_t)f[b].first];
                            l.first += f[a].second * f[b].second;
                            ++l.second;
                        }
                struct E { int a, b, net, all; };
                std::vector<E> es;
                for (const auto& kv : link)
                    if (std::abs(kv.second.first) >= 2 && std::abs(kv.second.first) * 2 > kv.second.second)
                        es.push_back({(int)(kv.first >> 32), (int)(uint32_t)kv.first, kv.second.first, kv.second.second});
                std::sort(es.begin(), es.end(), [](const E& x, const E& y) {
                    return std::abs(x.net) != std::abs(y.net) ? std::abs(x.net) > std::abs(y.net) : std::tie(x.a, x.b) < std::tie(y.a, y.b); });
                std::vector<std::vector<int>> in(node.size());
                for (size_t k = 0; k < in.size(); ++k) in[k] = {(int)k};
                for (const E& e : es) join(in, e.a, e.b, e.net > 0 ? 1 : -1);
                refine();
            }

            void join(std::vector<std::vector<int>>& in, int a, int b, int same) {
                int ba = block[(size_t)a], bb = block[(size_t)b];
                if (ba == bb) return;
                const bool flip = orient[(size_t)a] * orient[(size_t)b] != same;
                if (in[(size_t)ba].size() < in[(size_t)bb].size()) std::swap(ba, bb);
                for (int k : in[(size_t)bb]) {
                    block[(size_t)k] = ba;
                    if (flip) orient[(size_t)k] = (int8_t)-orient[(size_t)k];
                    in[(size_t)ba].push_back(k);
                }
                in[(size_t)bb].clear();
            }

            // Each site by the side its reads are on by their other sites, until none changes.
            // One whose reads do not keep to a side is noise and is dropped
            void refine() {
                std::vector<int> agree(node.size()), differ(node.size());
                for (int round = 0; round < 8; ++round) {
                    std::fill(agree.begin(), agree.end(), 0);
                    std::fill(differ.begin(), differ.end(), 0);
                    std::unordered_map<int, int> vote;
                    for (const auto& f : seen) {
                        vote.clear();
                        for (const auto& x : f) if (block[(size_t)x.first] >= 0) vote[block[(size_t)x.first]] += x.second * orient[(size_t)x.first];
                        for (const auto& x : f) {
                            const size_t k = (size_t)x.first;
                            if (block[k] < 0) continue;
                            const int mine = x.second * orient[k], rest = vote[block[k]] - mine;
                            if (rest == 0) continue;
                            if ((rest > 0) == (mine > 0)) ++agree[k]; else ++differ[k];
                        }
                    }
                    bool changed = false;
                    for (size_t k = 0; k < node.size(); ++k)
                        if (block[k] >= 0 && differ[k] > agree[k]) { orient[k] = (int8_t)-orient[k]; changed = true; }
                    if (!changed) break;
                }
                for (size_t k = 0; k < node.size(); ++k) {
                    const int all = agree[k] + differ[k];
                    if (block[k] >= 0 && all >= 4 && std::max(agree[k], differ[k]) * 4 < all * 3) block[k] = -1;
                }
            }

            struct Block { std::vector<int> k; int from, to, id; };
            std::vector<Block> blocks() const {
                std::map<int, Block> by;
                for (size_t k = 0; k < node.size(); ++k) {
                    if (block[k] < 0) continue;
                    const int p = res.sites[(size_t)node[k]].pos;
                    auto it = by.try_emplace(block[k], Block{{}, p, p, block[k]});
                    it.first->second.k.push_back((int)k);
                    it.first->second.from = std::min(it.first->second.from, p);
                    it.first->second.to = std::max(it.first->second.to, p);
                }
                std::vector<Block> out;
                for (auto& kv : by) out.push_back(std::move(kv.second));
                std::sort(out.begin(), out.end(), [](const Block& a, const Block& b) { return a.from < b.from; });
                return out;
            }

            // The sample taken as a mosaic of the assemblies, two at a time: each side follows one of
            // them, now and then changing to another, and has what it has bar the odd difference
            // (Li and Stephens). Sites on both sides, and bases only the assemblies change, say
            // which assemblies are like the sample here; at the sites on one side it tells which
            // side of one block goes with which of the next. Returns, for each two blocks that
            // follow each other, how much likelier the same way round is than the other, as a log
            struct Seen { int pos; int8_t kind; int seg; const std::vector<uint8_t>* has; bool flip; };  // kind 0: neither side has it, 1: side 1, 2: both
            std::vector<Seen> track;
            struct Seg { int block, from, to; };
            std::vector<Seg> segs;
            std::vector<float> mosaic(const std::atomic<bool>* cancel) const {
                const size_t H = has.empty() ? 0 : has[0].size();
                std::vector<float> lod(segs.empty() ? 0 : segs.size() - 1, 0.0f);
                if (H < 2 || lod.empty()) return lod;
                const size_t H2 = H * H;
                const float e = 0.02f;
                std::vector<float> row(H), col(H);
                auto move = [&](std::vector<float>& f, int bp) {  // some way along: either side may have changed assembly
                    const float r = 1.0f - std::exp(-(float)bp * 5e-6f), stay = 1.0f - r, to = r / (float)H;
                    float all = 0;
                    std::fill(row.begin(), row.end(), 0.0f);
                    std::fill(col.begin(), col.end(), 0.0f);
                    for (size_t a = 0; a < H; ++a)
                        for (size_t b = 0; b < H; ++b) { const float v = f[a * H + b]; row[a] += v; col[b] += v; }
                    for (size_t a = 0; a < H; ++a) all += row[a];
                    if (all <= 0) return;
                    const float k = 1.0f / all;
                    for (size_t a = 0; a < H; ++a)
                        for (size_t b = 0; b < H; ++b) f[a * H + b] = k * (stay * stay * f[a * H + b] + stay * to * (row[a] + col[b]) + to * to * all);
                };
                std::vector<float> one(H), two(H);
                auto emit = [&](std::vector<float>& f, const Seen& s) {
                    for (size_t h = 0; h < H; ++h) {
                        const uint8_t v = (*s.has)[h];
                        const float yes = v == NoData ? 0.5f : v == Same ? 1.0f - e : e;
                        const bool w1 = s.kind == 2 || (s.kind == 1 && !s.flip), w2 = s.kind == 2 || (s.kind == 1 && s.flip);
                        one[h] = w1 ? yes : 1.0f - yes;
                        two[h] = w2 ? yes : 1.0f - yes;
                    }
                    for (size_t a = 0; a < H; ++a)
                        for (size_t b = 0; b < H; ++b) f[a * H + b] *= one[a] * two[b];
                };
                auto either = [&](std::vector<float>& f) {  // a new block: which way round is open again
                    for (size_t a = 0; a < H; ++a)
                        for (size_t b = 0; b <= a; ++b) { const float v = f[a * H + b] + f[b * H + a]; f[a * H + b] = f[b * H + a] = v; }
                };
                // Forwards up to each change of block, then backwards to it
                std::vector<std::vector<float>> at(lod.size());
                std::vector<float> f(H2, 1.0f / (float)H2);
                int seg = -1;
                for (size_t i = 0; i < track.size(); ++i) {
                    if (cancel && cancel->load()) return lod;
                    if (track[i].kind == 1 && track[i].seg != seg) {
                        if (seg >= 0 && seg < (int)at.size()) at[(size_t)seg] = f;  // as of the site before, moved below
                        if (seg >= 0) either(f);
                        seg = track[i].seg;
                    }
                    if (i > 0) move(f, track[i].pos - track[i - 1].pos);
                    emit(f, track[i]);
                }
                std::fill(f.begin(), f.end(), 1.0f / (float)H2);
                seg = -1;
                for (size_t i = track.size(); i-- > 0;) {
                    if (cancel && cancel->load()) return lod;
                    if (track[i].kind == 1 && track[i].seg != seg) {
                        if (seg >= 0) either(f);
                        seg = track[i].seg;
                    }
                    emit(f, track[i]);
                    if (i > 0) move(f, track[i].pos - track[i - 1].pos);
                    // The first site of a block: f is now the rest of the reads as seen from the site before
                    if (track[i].kind == 1 && track[i].seg > 0 && (firstOf[(size_t)track[i].seg] == (int)i)) {
                        const auto& g = at[(size_t)track[i].seg - 1];
                        double same = 0, other = 0;
                        for (size_t a = 0; a < H; ++a)
                            for (size_t b = 0; b < H; ++b) { same += (double)g[a * H + b] * f[a * H + b]; other += (double)g[a * H + b] * f[b * H + a]; }
                        if (same > 0 && other > 0) lod[(size_t)track[i].seg - 1] = (float)std::log(same / other);
                    }
                }
                return lod;
            }
            std::vector<int> firstOf;

            // The assemblies to follow: all with data, or of more than most, those with the fewest
            // differences from either side in each quarter of the region
            std::vector<int> nearest(const std::vector<Seen>& others, const std::vector<std::vector<uint8_t>>& all, const std::vector<uint8_t>& known, size_t most) const {
                std::vector<int> pick;
                const size_t H = known.size();
                if (H <= most) {
                    for (size_t h = 0; h < H; ++h) pick.push_back((int)h);
                    return pick;
                }
                std::vector<uint8_t> in(H, 0);
                const int span = std::max(1, (res.hi - res.lo) / 4);
                for (int part = 0; part < 4; ++part) {
                    const int lo = res.lo + part * span, hi = part == 3 ? INT_MAX : lo + span;
                    std::vector<int> off(H, 0);
                    for (const Seen& s : others) {
                        if (s.pos < lo || s.pos >= hi) continue;
                        for (size_t h = 0; h < H; ++h) off[h] += (*s.has)[h] != NoData && ((*s.has)[h] == Same) != (s.kind == 2);
                    }
                    std::map<int, std::pair<std::vector<int>, std::vector<int>>> by;  // per block: from side 1 and from 2
                    for (size_t k = 0; k < node.size(); ++k) {
                        const int pos = res.sites[(size_t)node[k]].pos;
                        if (block[k] < 0 || pos < lo || pos >= hi) continue;
                        auto& b = by[block[k]];
                        if (b.first.empty()) { b.first.assign(H, 0); b.second.assign(H, 0); }
                        const auto& v = all[(size_t)node[k]];
                        for (size_t h = 0; h < H; ++h) {
                            if (v[h] == NoData) continue;
                            ++((v[h] == Same) == (orient[k] > 0) ? b.second : b.first)[h];
                        }
                    }
                    for (const auto& b : by) for (size_t h = 0; h < H; ++h) off[h] += std::min(b.second.first[h], b.second.second[h]);
                    std::vector<int> order;
                    for (size_t h = 0; h < H; ++h) if (known[h]) order.push_back((int)h);
                    const size_t n = std::min(order.size(), most / 4);
                    std::partial_sort(order.begin(), order.begin() + (long)n, order.end(), [&](int a, int b) { return off[(size_t)a] != off[(size_t)b] ? off[(size_t)a] < off[(size_t)b] : a < b; });
                    for (size_t i = 0; i < n; ++i) in[(size_t)order[i]] = 1;
                }
                for (size_t h = 0; h < H; ++h) if (in[h]) pick.push_back((int)h);
                return pick;
            }

            // Blocks that no two reads join, put together by the assemblies. A small one that they
            // say nothing of, as with a variant none of them has, is left out, so that those either
            // side of it can still be joined
            void byPanel(const std::vector<Seen>& others, const std::atomic<bool>* cancel) {
                std::vector<int> order;
                std::map<int, int> size;
                for (size_t k = 0; k < node.size(); ++k) if (block[k] >= 0) { order.push_back((int)k); ++size[block[k]]; }
                auto posOf = [&](int k) { return res.sites[(size_t)node[(size_t)k]].pos; };
                std::sort(order.begin(), order.end(), [&](int a, int b) { return posOf(a) < posOf(b); });
                loose.assign(node.size(), 0);
                std::unordered_set<int> out;
                std::vector<float> lod;
                for (int round = 0;; ++round) {
                    track = others;
                    segs.clear();
                    std::map<int, int> segOf;
                    for (int k : order) {
                        const int b = block[(size_t)k];
                        if (out.count(b)) continue;
                        if (!segOf.count(b)) {
                            segOf[b] = (int)segs.size();
                            segs.push_back({b, posOf(k), 0});
                        }
                        segs[(size_t)segOf[b]].to = posOf(k);
                        if (segOf[b] != (int)segs.size() - 1) continue;  // it began before the block it is inside: enough is known of it
                        track.push_back({posOf(k), 1, segOf[b], &has[(size_t)node[(size_t)k]], orient[(size_t)k] < 0});
                    }
                    std::stable_sort(track.begin(), track.end(), [](const Seen& a, const Seen& b) { return a.pos < b.pos; });
                    firstOf.assign(segs.size(), -1);
                    for (size_t i = 0; i < track.size(); ++i)
                        if (track[i].kind == 1 && firstOf[(size_t)track[i].seg] < 0) firstOf[(size_t)track[i].seg] = (int)i;
                    lod = mosaic(cancel);
                    if (cancel && cancel->load()) return;
                    // A single read, or a pair, across the gap says something too
                    std::vector<int> net(lod.size(), 0);
                    for (const auto& f : seen) {
                        std::map<int, int> v;
                        for (const auto& o : f)
                            if (block[(size_t)o.first] >= 0 && !out.count(block[(size_t)o.first])) v[segOf[block[(size_t)o.first]]] += o.second * orient[(size_t)o.first];
                        for (auto it = v.begin(); it != v.end(); ++it) {
                            const auto nx = std::next(it);
                            if (nx != v.end() && nx->first == it->first + 1 && it->second && nx->second) net[(size_t)it->first] += (it->second > 0) == (nx->second > 0) ? 1 : -1;
                        }
                    }
                    for (size_t i = 0; i < lod.size(); ++i) lod[i] += 2.5f * (float)net[i];
                    if (round >= 5 || segs.size() < 3) break;
                    bool left = false, last = false;
                    for (size_t i = 0; i < segs.size(); ++i) {
                        const bool weakL = i == 0 || std::fabs(lod[i - 1]) < minOdds, weakR = i + 1 == segs.size() || std::fabs(lod[i]) < minOdds;
                        last = !last && weakL && weakR && size[segs[i].block] <= 2 && segs.size() - out.size() > 2;
                        if (last) { out.insert(segs[i].block); left = true; }
                    }
                    if (!left) break;
                }
                // Each the way round that goes with the one before; those joined are one block from here on
                int now = 1, id = segs.empty() ? -1 : segs[0].block;
                std::map<int, std::pair<int, int>> to;
                for (size_t i = 0; i < segs.size(); ++i) {
                    if (i > 0) {
                        const bool known = std::fabs(lod[i - 1]) >= minOdds;
                        if (lod[i - 1] < 0) now = -now;
                        if (!known) id = segs[i].block;
                        if (segs[i].from > segs[i - 1].to) res.joins.push_back({segs[i - 1].to, segs[i].from, known, lod[i - 1]});
                    }
                    to[segs[i].block] = {now, id};
                }
                for (size_t k = 0; k < node.size(); ++k) {
                    if (block[k] < 0) continue;
                    if (out.count(block[k])) { loose[k] = 1; continue; }
                    const auto& x = to[block[k]];
                    orient[k] = (int8_t)(orient[k] * x.first);
                    block[k] = x.second;
                }
            }
            std::vector<uint8_t> loose;  // per node: nothing says which side it is on
            static constexpr float minOdds = 1.6f;

            // The same way round as before the view moved; the first time, side 1 is the one
            // nearer the reference
            void settle(const Result* before) {
                std::vector<Block> bs = blocks();
                std::map<std::tuple<int, char, int>, int> was;
                if (before && before->split && before->haps == 2)
                    for (size_t h = 0; h < 2; ++h)
                        for (const Variant& v : before->rows[h].variants)
                            if (!v.both) was[{v.pos, v.kind, v.len}] = h == 0 ? 1 : -1;
                bool known = false;
                std::vector<int> turn(bs.size(), 0);
                for (size_t i = 0; i < bs.size(); ++i) {
                    for (int k : bs[i].k) {
                        const Site& s = res.sites[(size_t)node[(size_t)k]];
                        auto it = was.find({s.pos, s.kind, s.len});
                        if (it != was.end()) turn[i] += it->second * orient[(size_t)k];
                    }
                    known |= turn[i] != 0;
                }
                for (size_t i = 0; i < bs.size(); ++i) {
                    if (turn[i] == 0) {
                        if (known) continue;
                        for (int k : bs[i].k) turn[i] -= orient[(size_t)k];
                    }
                    if (turn[i] < 0) for (int k : bs[i].k) orient[(size_t)k] = (int8_t)-orient[(size_t)k];
                }
            }

            void sides() {
                res.side.assign(res.fragments.size(), 0);
                for (size_t f = 0; f < seen.size(); ++f) {
                    int v = 0;
                    for (const auto& x : seen[f]) if (block[(size_t)x.first] >= 0) v += (loose[(size_t)x.first] ? 1 : 100) * x.second * orient[(size_t)x.first];
                    res.side[f] = (int8_t)(v > 0 ? 1 : v < 0 ? 2 : 0);
                }
            }
        };

        // The haplotypes of a sample that may have more than two, from reads without HP tags. Up to K
        // of them are built a site at a time: of the ways they could go on, those are kept that
        // make whole reads likeliest, each read coming from any of the K alike (as in HapTree). So
        // one that is there twice is found twice, and is one row in the end
        struct Poly {
            static constexpr float err = 0.04f;
            Result& res;
            const Panel& panel;
            const std::vector<std::vector<uint8_t>>& has;  // per site and assembly
            const std::atomic<bool>* cancel;
            int K;
            using Calls = std::vector<uint8_t>;            // per node, a bit for each haplotype with it
            std::vector<int> node;                         // site of each, by position
            std::vector<std::vector<std::pair<int, int8_t>>> seen;  // per fragment: node, and whether it has it
            Calls call;
            std::vector<int8_t> side;
            int rows{0};

            int posOf(int k) const { return res.sites[(size_t)node[(size_t)k]].pos; }
            bool stop() const { return cancel && cancel->load(); }

            void nodes() {
                seen.assign(res.fragments.size(), {});
                // Many differences in a short stretch are reads laid askew in a repeat
                auto crowded = [&](size_t i) {
                    int n = 0;
                    for (size_t j = i; j-- > 0 && res.sites[i].pos - res.sites[j].pos <= 100;) n += res.sites[j].kind == 'S';
                    for (size_t j = i + 1; j < res.sites.size() && res.sites[j].pos - res.sites[i].pos <= 100; ++j) n += res.sites[j].kind == 'S';
                    return n >= 6;
                };
                for (size_t i = 0; i < res.sites.size(); ++i) {
                    const Site& s = res.sites[i];
                    if (s.of - s.n < 2 || (float)s.n > (float)s.of * (1.0f - 0.5f / (float)K)) continue;  // in all of them
                    if (s.kind != 'S' && s.len < 5 && s.len > 0) continue;  // as errors are: these go by the reads of each, once known
                    if (crowded(i)) continue;
                    const int k = (int)node.size();
                    node.push_back((int)i);
                    for (const auto& o : s.obs) seen[(size_t)o.first].emplace_back(k, o.second ? 1 : 0);
                }
            }

            void build() {
                const int N = (int)node.size();
                const size_t beam = K <= 4 ? 40 : 24;
                std::vector<std::vector<std::pair<int, int8_t>>> at((size_t)N);  // per node: fragments of use for phasing
                std::vector<int> last(seen.size(), -1), load((size_t)N + 1, 0);
                for (size_t f = 0; f < seen.size(); ++f) {
                    if (seen[f].size() < 2) continue;
                    int most = 0;  // enough reads are enough
                    for (const auto& o : seen[f]) most = std::max(most, load[(size_t)o.first]);
                    if (most >= 20 * K) continue;
                    for (const auto& o : seen[f]) { ++load[(size_t)o.first]; at[(size_t)o.first].emplace_back((int)f, o.second); }
                    last[f] = seen[f].back().first;
                }
                struct State { double score{0}; std::vector<float> p; int back{-1}; };
                std::vector<std::pair<int, uint8_t>> past;  // what each state came from, and the call that made it
                std::vector<State> now(1), next;
                std::vector<int> active, slot(seen.size(), -1);
                const int M = 1 << K;
                std::vector<double> sum((size_t)M), like((size_t)M);
                std::vector<int> low((size_t)M, 0);
                for (int m = 1; m < M; ++m) low[(size_t)m] = (m & 1) ? 0 : low[(size_t)(m >> 1)] + 1;
                struct Go { double score; int from; int mask; };
                std::vector<Go> go;
                for (int n = 0; n < N; ++n) {
                    if (stop()) return;
                    for (const auto& o : at[(size_t)n])
                        if (slot[(size_t)o.first] < 0) {
                            slot[(size_t)o.first] = (int)active.size();
                            active.push_back(o.first);
                            for (State& s : now) s.p.insert(s.p.end(), (size_t)K, 1.0f / (float)K);
                        }
                    const Site& site = res.sites[(size_t)node[(size_t)n]];
                    const float dose = (float)site.n / (float)std::max(1, site.of) * (float)K;
                    go.clear();
                    for (size_t si = 0; si < now.size(); ++si) {
                        const State& s = now[si];
                        // Those no read at hand tells apart: either may as well be the one with it
                        int twin[mostHaps];
                        for (int y = 0; y < K; ++y) {
                            twin[y] = -1;
                            for (int x = y - 1; x >= 0 && twin[y] < 0; --x) {
                                bool same = true;
                                for (size_t a = 0; a < active.size() && same; ++a) same = std::fabs(s.p[a * (size_t)K + (size_t)x] - s.p[a * (size_t)K + (size_t)y]) < 1e-3f;
                                if (same) twin[y] = x;
                            }
                        }
                        std::fill(like.begin(), like.end(), 1.0);
                        std::vector<double> logs((size_t)M, 0.0);
                        int since = 0;
                        for (const auto& o : at[(size_t)n]) {
                            const float* p = &s.p[(size_t)slot[(size_t)o.first] * (size_t)K];
                            const float w = o.second ? 1.0f - 2.0f * err : 2.0f * err - 1.0f;
                            sum[0] = o.second ? err : 1.0f - err;
                            like[0] *= sum[0];
                            for (int m = 1; m < M; ++m) {
                                sum[(size_t)m] = sum[(size_t)(m & (m - 1))] + p[low[(size_t)m]] * w;
                                like[(size_t)m] *= sum[(size_t)m];
                            }
                            if (++since == 40) {
                                for (int m = 0; m < M; ++m) { logs[(size_t)m] += std::log(like[(size_t)m]); like[(size_t)m] = 1.0; }
                                since = 0;
                            }
                        }
                        for (int m = 0; m < M; ++m) {
                            const int d = __builtin_popcount((unsigned)m);
                            if (m && std::fabs((float)d - dose) > 1.6f) continue;
                            bool twice = false;
                            for (int y = 1; y < K && !twice; ++y) twice = twin[y] >= 0 && (m >> y & 1) && !(m >> twin[y] & 1);
                            if (twice) continue;
                            go.push_back({s.score + logs[(size_t)m] + std::log(like[(size_t)m]) - (m ? 1.0 : 0.0), (int)si, m});
                        }
                    }
                    const size_t want = std::min(go.size(), beam * 4);
                    std::partial_sort(go.begin(), go.begin() + (long)want, go.end(), [](const Go& a, const Go& b) { return a.score > b.score; });
                    go.resize(want);
                    // The next states, without the fragments that end here. Of those alike for every
                    // read still to come, the likeliest
                    std::vector<int> stay;
                    for (size_t a = 0; a < active.size(); ++a) if (last[(size_t)active[a]] > n) stay.push_back((int)a);
                    std::vector<int8_t> obs(active.size(), -1);
                    for (const auto& o : at[(size_t)n]) obs[(size_t)slot[(size_t)o.first]] = o.second;
                    next.clear();
                    std::unordered_set<uint64_t> been;
                    for (const Go& g : go) {
                        if (next.size() >= beam || g.score < go[0].score - 30.0) break;
                        const State& s = now[(size_t)g.from];
                        State t;
                        t.score = g.score;
                        t.p.resize(stay.size() * (size_t)K);
                        for (size_t a = 0; a < stay.size(); ++a) {
                            const float* p = &s.p[(size_t)stay[a] * (size_t)K];
                            const int8_t o = obs[(size_t)stay[a]];
                            float all = 0;
                            for (int h = 0; h < K; ++h) {
                                const float v = o < 0 ? p[h] : p[h] * ((g.mask >> h & 1) == o ? 1.0f - err : err);
                                t.p[a * (size_t)K + (size_t)h] = v;
                                all += v;
                            }
                            for (int h = 0; h < K; ++h) t.p[a * (size_t)K + (size_t)h] /= all;
                        }
                        uint64_t col[mostHaps], key = 1469598103934665603ull;
                        for (int h = 0; h < K; ++h) {
                            col[h] = 1469598103934665603ull;
                            for (size_t a = 0; a < stay.size(); ++a) col[h] = (col[h] ^ (uint64_t)(t.p[a * (size_t)K + (size_t)h] * 200.0f + 0.5f)) * 1099511628211ull;
                        }
                        std::sort(col, col + K);
                        for (int h = 0; h < K; ++h) key = (key ^ col[h]) * 1099511628211ull;
                        if (!been.insert(key).second) continue;
                        t.back = (int)past.size();
                        past.emplace_back(s.back, (uint8_t)g.mask);
                        next.push_back(std::move(t));
                    }
                    std::vector<int> kept;
                    for (int a : stay) kept.push_back(active[(size_t)a]);
                    for (int f : active) slot[(size_t)f] = -1;
                    active = std::move(kept);
                    for (size_t a = 0; a < active.size(); ++a) slot[(size_t)active[a]] = (int)a;
                    now.swap(next);
                }
                call.assign((size_t)N, 0);
                int b = now[0].back;
                for (int n = N; n-- > 0; b = past[(size_t)b].first) call[(size_t)n] = past[(size_t)b].second;
            }

            // How likely the reads are, as a log, with these haplotypes
            double likelihood(const Calls& c) const {
                static const float yes = std::log(1.0f - err), no = std::log(err);
                double all = 0;
                for (const auto& f : seen) {
                    if (f.empty()) continue;
                    double l[mostHaps] = {0}, best = -1e30, s = 0;
                    for (const auto& o : f) for (int h = 0; h < K; ++h) l[h] += (c[(size_t)o.first] >> h & 1) == o.second ? yes : no;
                    for (int h = 0; h < K; ++h) best = std::max(best, l[h]);
                    for (int h = 0; h < K; ++h) s += std::exp(l[h] - best);
                    all += best + std::log(s / K);
                }
                return all;
            }

            // Two that the reads hardly tell apart are one. Leaves the rest in the low bits
            void merge() {
                const int N = (int)node.size();
                double base = likelihood(call);
                std::vector<int> stands((size_t)K);  // which haplotype each is now the same as
                std::iota(stands.begin(), stands.end(), 0);
                for (;;) {
                    // Whole reads of each: one of a read or two is a read gone wrong
                    std::vector<int> reads((size_t)K, 0);
                    for (const auto& f : seen) {
                        int l[mostHaps] = {0}, top = -1;
                        bool tie = false;
                        for (const auto& o : f) for (int h = 0; h < K; ++h) l[h] += (call[(size_t)o.first] >> h & 1) == o.second;
                        for (int h = 0; h < K; ++h) {
                            if (stands[(size_t)h] != h) continue;
                            if (top < 0 || l[h] > l[top]) { top = h; tie = false; }
                            else if (l[h] == l[top]) tie = true;
                        }
                        if (!f.empty() && !tie) ++reads[(size_t)top];
                    }
                    double best = 0;
                    Calls pick;
                    int px = -1, py = -1;
                    for (int x = 0; x < K; ++x)
                        for (int y = 0; y < K; ++y) {
                            if (x == y || stands[(size_t)x] != x || stands[(size_t)y] != y || stop()) continue;
                            Calls c = call;
                            int apart = 0;
                            for (int n = 0; n < N; ++n) {
                                const int v = c[(size_t)n] >> x & 1;
                                apart += v != (c[(size_t)n] >> y & 1);
                                for (int h = 0; h < K; ++h)
                                    if (stands[(size_t)h] == y) c[(size_t)n] = (uint8_t)((c[(size_t)n] & ~(1 << h)) | v << h);
                            }
                            const double worth = 60.0 - (apart ? base - likelihood(c) : 0.0) + (reads[(size_t)y] < 3 ? 1000.0 : 0.0);
                            if (worth > best) { best = worth; pick = std::move(c); px = x; py = y; }
                        }
                    if (px < 0) break;
                    call = std::move(pick);
                    for (int& s : stands) if (s == py) s = px;
                    base = likelihood(call);
                }
                std::vector<int> keep;
                for (int h = 0; h < K; ++h) if (stands[(size_t)h] == h) keep.push_back(h);
                for (uint8_t& c : call) {
                    uint8_t v = 0;
                    for (size_t r = 0; r < keep.size(); ++r) v |= (uint8_t)((c >> keep[r] & 1) << r);
                    c = v;
                }
                rows = (int)keep.size();
            }

            // For every two: from each site that tells them apart to the next, how much likelier
            // the reads are this way than with the two changed over from there on. Where the reads
            // say little, the assemblies are asked, and where those say little too it is left open
            struct Gap { int x, y, a, b; double odds; };
            void link(bool usePanel) {
                const float c = std::log((1.0f - err) / err);
                std::vector<Gap> gaps;
                std::vector<std::array<float, mostHaps>> mine(seen.size());  // per fragment: how likely from each
                for (size_t f = 0; f < seen.size(); ++f) {
                    float l[mostHaps] = {0}, best = -1e30f, s = 0;
                    for (const auto& o : seen[f]) for (int h = 0; h < rows; ++h) l[h] += (call[(size_t)o.first] >> h & 1) == o.second ? c : 0.0f;
                    for (int h = 0; h < rows; ++h) best = std::max(best, l[h]);
                    for (int h = 0; h < rows; ++h) s += std::exp(l[h] - best);
                    for (int h = 0; h < rows; ++h) mine[f][(size_t)h] = std::exp(l[h] - best) / s;
                }
                auto lcosh = [](double v) { v = std::fabs(v); return v + std::log1p(std::exp(-2.0 * v)) - 0.6931472; };
                for (int x = 0; x < rows; ++x)
                    for (int y = x + 1; y < rows; ++y) {
                        std::vector<int> at(node.size(), -1), ds;
                        for (size_t n = 0; n < node.size(); ++n)
                            if ((call[n] >> x & 1) != (call[n] >> y & 1)) { at[n] = (int)ds.size(); ds.push_back((int)n); }
                        if (ds.size() < 2) continue;
                        std::vector<double> odds(ds.size() - 1, 0.0);
                        std::vector<std::pair<int, float>> v;
                        for (size_t f = 0; f < seen.size(); ++f) {
                            v.clear();
                            float total = 0;
                            for (const auto& o : seen[f]) {
                                const int d = at[(size_t)o.first];
                                if (d < 0) continue;
                                const float e = (call[(size_t)o.first] >> x & 1) == o.second ? c : -c;
                                v.emplace_back(d, e);
                                total += e;
                            }
                            const double w = mine[f][(size_t)x] + mine[f][(size_t)y];
                            float l = 0;
                            for (size_t i = 0; i + 1 < v.size(); ++i) {
                                l += v[i].second;
                                const double e = w * (lcosh(total * 0.5) - lcosh((2.0f * l - total) * 0.5));
                                for (int g = v[i].first; g < v[i + 1].first; ++g) odds[(size_t)g] += e;
                            }
                        }
                        for (size_t g = 0; g < odds.size(); ++g) if (odds[g] < 5.0) gaps.push_back({x, y, ds[g], ds[g + 1], odds[g]});
                    }
                std::sort(gaps.begin(), gaps.end(), [](const Gap& a, const Gap& b) { return std::tie(a.b, a.a, a.x, a.y) < std::tie(b.b, b.a, b.x, b.y); });
                int now[mostHaps];  // the row each is in from here on
                std::iota(now, now + mostHaps, 0);
                Calls out = call;
                size_t done = 0;
                auto fill = [&](size_t to) {
                    for (; done < to; ++done) {
                        uint8_t v = 0;
                        for (int h = 0; h < rows; ++h) v |= (uint8_t)((call[done] >> h & 1) << now[h]);
                        out[done] = v;
                    }
                };
                for (const Gap& g : gaps) {
                    if (stop()) return;
                    fill((size_t)g.b);
                    const double all = g.odds + (usePanel ? byPanel(out, g, now[g.x], now[g.y]) : 0.0);
                    if (all < 0) std::swap(now[g.x], now[g.y]);
                    res.joins.push_back({posOf(g.a), posOf(g.b), std::fabs(all) >= 1.6, (float)all, 1u << now[g.x] | 1u << now[g.y]});
                }
                fill(call.size());
                call = std::move(out);
            }

            // How much likelier it is that the two each go on being like the assemblies they were
            // like than that they change over
            double byPanel(const Calls& out, const Gap& g, int rx, int ry) const {
                if (has.empty() || has[0].size() < 2) return 0.0;
                const size_t H = has[0].size();
                std::vector<double> l[2], r[2];
                for (int i = 0; i < 2; ++i) { l[i].assign(H, 1.0); r[i].assign(H, 1.0); }
                auto take = [&](std::vector<double>& p, int n, int v) {
                    const auto& w = has[(size_t)node[(size_t)n]];
                    double most = 0;
                    for (size_t h = 0; h < H; ++h) {
                        p[h] *= w[h] == NoData ? 0.5 : ((w[h] == Same) == (v != 0)) ? 0.98 : 0.02;
                        most = std::max(most, p[h]);
                    }
                    if (most < 1e-100) for (double& q : p) q *= 1e100;
                };
                int used = 0;
                for (int n = g.a; n >= 0 && used < 40 && posOf(g.a) - posOf(n) < 50000; --n, ++used) { take(l[0], n, out[(size_t)n] >> rx & 1); take(l[1], n, out[(size_t)n] >> ry & 1); }
                used = 0;
                for (int n = g.b; n < (int)node.size() && used < 40 && posOf(n) - posOf(g.b) < 50000; ++n, ++used) { take(r[0], n, call[(size_t)n] >> g.x & 1); take(r[1], n, call[(size_t)n] >> g.y & 1); }
                const double change = 1.0 - std::exp(-(double)(posOf(g.b) - posOf(g.a) + 2000) * 5e-6);
                auto both = [&](const std::vector<double>& a, const std::vector<double>& b) {
                    double s = 0, sa = 0, sb = 0;
                    for (size_t h = 0; h < H; ++h) { s += a[h] * b[h]; sa += a[h]; sb += b[h]; }
                    return std::log((1.0 - change) * s / (double)H + change * sa * sb / (double)(H * H) + 1e-300);
                };
                return both(l[0], r[0]) + both(l[1], r[1]) - both(l[0], r[1]) - both(l[1], r[0]);
            }

            // The rows in the order they had before the view moved; the first time, the one
            // nearest the reference first
            void settle(const Result* before) {
                std::vector<int> order((size_t)rows);
                std::iota(order.begin(), order.end(), 0);
                std::vector<int> n((size_t)rows, 0);
                for (uint8_t c : call) for (int h = 0; h < rows; ++h) n[(size_t)h] += c >> h & 1;
                std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return n[(size_t)a] < n[(size_t)b]; });
                if (before && before->split && !before->tagged) {
                    std::map<std::tuple<int, char, int>, uint32_t> was;
                    for (int h = 0; h < before->haps; ++h)
                        for (const Variant& v : before->rows[(size_t)h].variants) was[{v.pos, v.kind, v.kind == 'S' ? (int)v.seq[0] : v.len}] |= 1u << h;
                    std::vector<std::tuple<int, int, int>> fit;  // less the agreement, then old row and new
                    for (int o = 0; o < before->haps; ++o)
                        for (int h = 0; h < rows; ++h) {
                            int agree = 0;
                            for (size_t k = 0; k < node.size(); ++k) {
                                const Site& s = res.sites[(size_t)node[k]];
                                const auto it = was.find({s.pos, s.kind, s.kind == 'S' ? (int)s.seq[0] : s.len});
                                if (it != was.end()) agree += (it->second >> o & 1) == (uint32_t)(call[k] >> h & 1) ? 1 : -1;
                            }
                            fit.emplace_back(-agree, o, h);
                        }
                    std::sort(fit.begin(), fit.end());
                    std::vector<int> to((size_t)std::max(rows, before->haps), -1);
                    std::vector<uint8_t> used((size_t)rows, 0);
                    for (const auto& f : fit) {
                        const int o = std::get<1>(f), h = std::get<2>(f);
                        if (std::get<0>(f) >= 0 || used[(size_t)h] || to[(size_t)o] >= 0) continue;
                        to[(size_t)o] = h;
                        used[(size_t)h] = 1;
                    }
                    std::vector<int> next;
                    size_t spare = 0;
                    for (size_t o = 0; o < to.size() && next.size() < (size_t)rows; ++o) {
                        if (to[o] >= 0) { next.push_back(to[o]); continue; }
                        while (spare < order.size() && used[(size_t)order[spare]]) ++spare;
                        if (spare < order.size()) { next.push_back(order[spare]); used[(size_t)order[spare]] = 1; }
                    }
                    if (next.size() == (size_t)rows) order = next;
                }
                auto turn = [&](uint32_t v) {
                    uint32_t w = 0;
                    for (int r = 0; r < rows; ++r) w |= (v >> order[(size_t)r] & 1) << r;
                    return w;
                };
                for (uint8_t& c : call) c = (uint8_t)turn(c);
                for (Join& j : res.joins) j.rows = turn(j.rows);
            }

            void sides() {
                static const float c = std::log((1.0f - err) / err);
                side.assign(seen.size(), 0);
                for (size_t f = 0; f < seen.size(); ++f) {
                    if (seen[f].empty()) continue;
                    float l[mostHaps] = {0}, s = 0;
                    int best = 0;
                    for (const auto& o : seen[f]) for (int h = 0; h < rows; ++h) l[h] += (call[(size_t)o.first] >> h & 1) == o.second ? c : 0.0f;
                    for (int h = 1; h < rows; ++h) if (l[h] > l[best]) best = h;
                    for (int h = 0; h < rows; ++h) s += std::exp(l[h] - l[best]);
                    if (s < 1.25f) side[f] = (int8_t)(best + 1);
                }
            }

            // False: no more than two, which are better told by the rest of this file
            bool run(const Result* before, bool usePanel) {
                nodes();
                if (node.size() < 2) return false;
                build();
                if (stop()) return false;
                merge();
                if (rows < 3 || stop()) return false;
                link(usePanel);
                if (stop()) return false;
                settle(before);
                sides();
                return true;
            }
        };

        // A row's variants in each assembly: its bases and the haplotype's over the same stretch,
        // laid against each other
        void compare(const Panel& panel, const Ref& ref, const std::vector<Site>& sites, const std::vector<std::vector<uint8_t>>& alone,
                     Row& row, int lo0, int hi0, const std::atomic<bool>* cancel) {
            struct Stretch { int lo, hi; size_t from, to; std::vector<int> v; };
            std::vector<Stretch> st;
            for (size_t i = 0; i < row.variants.size(); ++i) {
                const Site& s = sites[(size_t)row.variants[i].site];
                Stretch x;
                // Of a large indel, far enough either side to see what else its repeat has
                const int slack = s.kind != 'S' && s.len >= svLen ? std::clamp(s.len * 2, 100, 300) : slackOf(s);
                x.lo = s.lo - slack;
                x.hi = s.hi + (s.kind == 'D' ? s.len : 1) + slack;
                panel.widen(x.lo, x.hi, x.from, x.to);
                x.v = {(int)i};
                st.push_back(std::move(x));
            }
            std::sort(st.begin(), st.end(), [](const Stretch& a, const Stretch& b) { return a.lo < b.lo; });
            std::vector<Stretch> m;
            for (auto& x : st) {
                if (!m.empty() && x.lo <= m.back().hi) {
                    m.back().hi = std::max(m.back().hi, x.hi);
                    m.back().to = std::max(m.back().to, x.to);
                    m.back().v.insert(m.back().v.end(), x.v.begin(), x.v.end());
                } else m.push_back(std::move(x));
            }
            std::vector<Panel::Path> paths;
            std::vector<uint8_t> unknown;
            for (auto& x : m) {
                if (cancel && cancel->load()) return;
                std::sort(x.v.begin(), x.v.end(), [&](int a, int b) { return row.variants[(size_t)a].pos < row.variants[(size_t)b].pos; });
                for (int i : x.v) row.variants[(size_t)i].has.assign(panel.n, NoData);
                if (x.hi - x.lo > maxBlock * 2) {
                    // Too long to lay out: by the size of the graph's alleles
                    for (int i : x.v) {
                        Variant& v = row.variants[(size_t)i];
                        const auto& a = alone[(size_t)v.site];
                        if (std::any_of(a.begin(), a.end(), [](uint8_t h) { return h != NoData; })) { v.has = a; continue; }
                        if (v.kind != 'D' && v.kind != 'I') continue;
                        for (const auto& b : panel.w.bubbles) {
                            if (b.end() < v.pos - 300 || b.pos > v.pos + (v.kind == 'D' ? v.len : 0) + 300) continue;
                            for (size_t h = 0; h < panel.n; ++h) {
                                if (b.gt[h] < 0) continue;
                                const int d = b.alleles[(size_t)b.gt[h]].len - b.refLen, want = v.kind == 'D' ? -v.len : v.len;
                                const uint8_t is = std::abs(d - want) * 20 <= std::abs(want) ? Same : No;
                                if (v.has[h] == NoData || is == Same) v.has[h] = is;
                            }
                        }
                    }
                    continue;
                }
                panel.paths(x.lo, x.hi, x.from, x.to, paths, unknown);
                // The haplotype's own bases, and where each variant is in them
                std::string mine;
                std::vector<std::pair<int, int>> in(x.v.size(), {-1, -1});
                std::vector<int> mineAt;  // on the reference, per base of mine
                auto addRef = [&](int a, int b) {
                    const size_t had = mine.size();
                    mine += ref.get(a, b);
                    for (size_t i = had; i < mine.size(); ++i) mineAt.push_back(std::max(a, ref.lo) + (int)(i - had));
                };
                int pos = x.lo;
                for (size_t k = 0; k < x.v.size(); ++k) {
                    const Site& s = sites[(size_t)row.variants[(size_t)x.v[k]].site];
                    if (s.pos < pos || s.kind == 'B' || s.len == 0) continue;  // inside one before it, or not known in full
                    addRef(pos, s.pos);
                    const int at = (int)mine.size();
                    if (s.kind == 'D') { in[k] = {at - 1, at + (s.hi - s.pos) + 1}; pos = s.pos + s.len; }
                    else {
                        mine += s.seq;
                        mineAt.resize(mine.size(), s.pos);
                        in[k] = s.kind == 'S' ? std::make_pair(at, at + 1) : std::make_pair(at - 1, at + s.len + (s.hi - s.pos) + 1);
                        pos = s.kind == 'S' ? s.pos + 1 : s.pos;
                    }
                }
                addRef(pos, x.hi);
                const std::string here = ref.get(x.lo - 40, x.hi + 40);
                Extra ex;
                ex.pos = std::clamp((x.lo + x.hi) / 2, lo0, std::max(lo0, hi0 - 1));
                ex.who.assign(panel.n, 0);
                ex.which.assign(panel.n, 0);
                std::vector<int> sizes;
                for (const auto& p : paths) {
                    const std::string tr = traceOneGap(mine, p.seq);
                    // Along my bases: how many of them differ, and how many are gaps on either side
                    std::vector<int> bad(mine.size() + 2, 0), gap(mine.size() + 2, 0), net(mine.size() + 2, 0);
                    size_t q = 0;
                    int others = 0;
                    // Longer gaps, by where in mine, with the bases one of the two has there
                    struct Gap { int at, end, net; std::string seq; };
                    std::vector<Gap> gaps;
                    size_t t = 0;
                    for (size_t i = 0, qi = 0; i < tr.size();) {
                        size_t j = i + 1;
                        while (j < tr.size() && tr[j] == tr[i]) ++j;
                        const int n = (int)(j - i);
                        if (tr[i] == 'D') {
                            if (n >= 5) gaps.push_back({(int)qi, (int)qi, n, p.seq.substr(t, (size_t)n)});
                            t += (size_t)n;
                        } else if (tr[i] == 'I') {
                            if (n >= 5) gaps.push_back({(int)qi, (int)qi + n, -n, mine.substr(qi, (size_t)n)});
                            qi += (size_t)n;
                        } else {
                            qi += (size_t)n;
                            t += (size_t)n;
                        }
                        i = j;
                    }
                    // Whether a gap is of the repeat over [a, b) of mine: half of its 8-mers are there as well
                    auto ofRepeat = [&](const Gap& g, int a, int b) {
                        const std::string around = mine.substr((size_t)std::max(0, a), (size_t)std::max(0, std::min(g.at, b) - std::max(0, a))) + "-" +
                                                   (g.end < b ? mine.substr((size_t)std::max(g.end, a), (size_t)(b - std::max(g.end, a))) : std::string());
                        int in8 = 0, of8 = 0;
                        const int step = std::max(1, (int)g.seq.size() / 40);
                        for (int i = 0; i + 8 <= (int)g.seq.size(); i += step) {
                            ++of8;
                            in8 += around.find(g.seq.substr((size_t)i, 8)) != std::string::npos;
                        }
                        return of8 == 0 || in8 * 2 >= of8;
                    };
                    for (char c : tr) {
                        if (c == 'D') { ++gap[q]; ++net[q]; continue; }  // before my base q
                        if (c == 'X') { ++bad[q + 1]; ++others; }
                        if (c == 'I') { ++gap[q + 1]; --net[q + 1]; }
                        ++q;
                    }
                    for (size_t i = 1; i < bad.size(); ++i) { bad[i] += bad[i - 1]; gap[i] += gap[i - 1]; net[i] += net[i - 1]; }
                    for (size_t k = 0; k < x.v.size(); ++k) {
                        Variant& v = row.variants[(size_t)x.v[k]];
                        const Site& s = sites[(size_t)v.site];
                        uint8_t is = No;
                        int size = 0;
                        bool wider = false;
                        if (s.kind == 'B' || s.len == 0) {
                            const std::string whole = ref.get(x.lo - 40, x.lo) + p.seq + ref.get(x.hi, x.hi + 40);
                            if (!p.isRef) is = holdsEnds(ref, s, whole, here);
                            if (is != No) size = (int)whole.size() - (int)here.size();
                            if (is == Same && size > 0) sizes.insert(sizes.end(), p.who.size(), size);
                        } else if (in[k].first >= 0) {
                            const int a = std::max(0, in[k].first), b = std::min((int)mine.size(), in[k].second);
                            const int nb = bad[(size_t)b] - bad[(size_t)a], ng = gap[(size_t)b] - gap[(size_t)a];
                            if (s.kind == 'S' || s.len < svLen) is = nb + ng == 0 ? Same : No;
                            else {
                                // The size it has here, by the bases it has more or fewer than mine
                                // about the change: in a repeat the gap may be put to either side
                                const int pad = std::clamp(s.len / 2, 20, 100);
                                const int a2 = std::max(0, a - pad), b2 = std::min((int)mine.size(), b + pad);
                                int more = net[(size_t)b2] - net[(size_t)a2];
                                // Its repeat may be longer or shorter further along as well, or the
                                // alignment have put the gap there: another allele of the repeat
                                const int least = std::max(2, s.len * 4 / 100);
                                for (const Gap& g : gaps) {
                                    const bool inside = g.at >= a2 && g.end <= b2;
                                    if ((inside && std::abs(more) <= least) || !ofRepeat(g, a - 100, std::min((int)mine.size(), b + 100))) continue;
                                    // what of it is outside is not in yet
                                    if (!inside) more += g.net > 0 ? (g.at > a2 && g.at <= b2 ? 0 : g.net)
                                                                   : -std::max(0, (g.end - g.at) - std::max(0, std::min(g.end, b2) - std::max(g.at, a2)));
                                    wider = true;
                                }
                                size = s.kind == 'D' ? s.len - more : s.len + more;
                                if (std::abs(more) <= std::max(2, s.len * 4 / 100) && (nb + ng) * 5 <= std::max(20, b - a)) is = Same;
                                else if (size * 2 >= s.len && size <= s.len * 2) is = Like;
                            }
                        }
                        // Written down as the same change by itself, whatever is beside it
                        if (is != Same && !wider && !p.who.empty() && alone[(size_t)v.site][(size_t)p.who[0]] == Same) { is = Same; size = 0; }
                        if (is == Like && size > 0 && (v.likeLen == 0 || std::abs(size - s.len) < std::abs(v.likeLen - s.len))) v.likeLen = size;
                        for (int h : p.who) v.has[(size_t)h] = is;
                    }
                    int inMine = 0;
                    for (const auto& r : in)
                        if (r.first >= 0) inMine += bad[(size_t)std::min((int)mine.size(), r.second)] - bad[(size_t)std::max(0, r.first)];
                    if (others > inMine && !p.who.empty()) {
                        // The first base that differs away from my variants, of those the file has as
                        // a variant of these assemblies if there are any, and how many more do
                        Extra::Change c;
                        c.named = false;
                        c.pos = ex.pos;
                        int found = 0;
                        size_t q = 0, t = 0;
                        for (char o : tr) {
                            const bool seen = o == 'X' && mineAt[q] >= lo0 && mineAt[q] < hi0;  // in the region asked for
                            if (seen && !c.named && std::none_of(in.begin(), in.end(), [&](const std::pair<int, int>& r) { return r.first >= 0 && (int)q >= r.first && (int)q < r.second; })) {
                                if (found == 0) c.pos = mineAt[q];
                                for (size_t k = x.from; k < x.to && !c.named; ++k) {
                                    const auto& b = panel.at(k);
                                    if (b.pos != mineAt[q] || b.refLen != 1 || b.gt[(size_t)p.who[0]] <= 0) continue;
                                    const auto& a = b.alleles[(size_t)b.gt[(size_t)p.who[0]]];
                                    if (a.len != 1 || a.base != p.seq[t]) continue;
                                    c.named = true;
                                    c.pos = b.pos;
                                    c.refLen = c.len = 1;
                                    c.ref = mine.substr(q, 1);
                                    c.alt = std::string(1, a.base);
                                    for (const int g : b.gt) { c.called += g >= 0; c.have += g == b.gt[(size_t)p.who[0]]; }
                                }
                            }
                            found += seen && std::none_of(in.begin(), in.end(), [&](const std::pair<int, int>& r) { return r.first >= 0 && (int)q >= r.first && (int)q < r.second; });
                            q += o != 'D';
                            t += o != 'I';
                        }
                        if (found == 0) continue;
                        c.more = std::max(0, found - 1);
                        size_t at = 0;
                        while (at < ex.changes.size() && (ex.changes[at].pos != c.pos || ex.changes[at].alt != c.alt || ex.changes[at].more != c.more)) ++at;
                        if (at == ex.changes.size() && at < UINT16_MAX) ex.changes.push_back(c);
                        at = std::min(at, ex.changes.size() - 1);
                        for (int h : p.who) { ex.who[(size_t)h] = 1; ex.which[(size_t)h] = (uint16_t)at; }
                    }
                }
                if (!sizes.empty()) {
                    std::nth_element(sizes.begin(), sizes.begin() + (long)sizes.size() / 2, sizes.end());
                    for (int i : x.v) if (row.variants[(size_t)i].len == 0) row.variants[(size_t)i].graphLen = sizes[sizes.size() / 2];
                }
                if (std::any_of(ex.who.begin(), ex.who.end(), [](uint8_t u) { return u != 0; })) row.extras.push_back(std::move(ex));
            }
            // Of a size with a large one that is known by its size
            for (int w : panel.wide) {
                const auto& b = panel.w.bubbles[(size_t)w];
                for (Variant& v : row.variants) {
                    if ((v.kind != 'D' && v.kind != 'I') || v.len < svLen) continue;
                    const int closeBy = std::clamp(v.len / 10, 50, 500), want = v.kind == 'D' ? -v.len : v.len;
                    if (std::abs(b.pos - v.pos) > closeBy) continue;
                    for (size_t h = 0; h < panel.n && h < v.has.size(); ++h) {
                        if (b.gt[h] < 0) continue;
                        const auto& a = b.alleles[(size_t)b.gt[h]];
                        if (std::abs(a.len - b.refLen - want) * 20 <= v.len) v.has[h] = !a.seq.empty() && a.seq[0] == 'N' ? Like : Same;
                        else if (v.has[h] == NoData) v.has[h] = No;
                    }
                }
            }
            for (Variant& v : row.variants) {
                v.same = v.like = v.called = 0;
                for (uint8_t h : v.has) { v.same += h == Same; v.like += h == Like; v.called += h != NoData; }
            }
            // Where the assemblies leave the reference and this haplotype does not
            for (size_t k = 0; k < panel.use.size(); ++k) {
                const auto& b = panel.at(k);
                if (b.end() < lo0 || b.pos >= hi0) continue;
                if (std::any_of(m.begin(), m.end(), [&](const Stretch& x) { return b.pos <= x.hi && b.end() >= x.lo; })) continue;
                Extra ex;
                ex.pos = b.pos;
                ex.who.assign(panel.n, 0);
                ex.which.assign(panel.n, 0);
                std::vector<int> at(b.alleles.size(), -1);  // in changes
                int called = 0;
                for (size_t h = 0; h < panel.n; ++h) {
                    called += b.gt[h] >= 0;
                    if (b.gt[h] <= 0) continue;
                    const auto& a = b.alleles[(size_t)b.gt[h]];
                    const int d = std::abs(a.len - b.refLen);
                    if (d != 0 && d < svLen) continue;
                    int& i = at[(size_t)b.gt[h]];
                    if (i < 0) {
                        i = (int)ex.changes.size();
                        Extra::Change c;
                        c.pos = b.pos;
                        c.refLen = b.refLen;
                        c.len = a.len;
                        if (b.refLen <= 10) c.ref = ref.get(b.pos, b.pos + b.refLen);
                        if (a.len == 1 && a.base) c.alt = std::string(1, a.base);
                        else if (a.len <= 10) c.alt = a.seq;
                        ex.changes.push_back(std::move(c));
                    }
                    ++ex.changes[(size_t)i].have;
                    ex.who[h] = 1;
                    ex.which[h] = (uint16_t)i;
                }
                // A large one is written with a base or two different in one assembly and the next:
                // each is counted with those as good as the same, by the rule variants go by
                std::vector<std::pair<int, int>> kinds;  // allele and how many have one like it
                std::vector<int> kindOf(ex.changes.size(), -1);
                for (size_t g = 0; g < at.size(); ++g) {
                    if (at[g] < 0) continue;
                    const auto& a = b.alleles[g];
                    size_t k = kinds.size();
                    for (size_t i = 0; a.len >= svLen && i < kinds.size() && k == kinds.size(); ++i) {
                        const auto& o = b.alleles[(size_t)kinds[i].first];
                        if (std::abs(o.len - a.len) > std::max(2, a.len * 4 / 100)) continue;
                        const bool tell = !a.seq.empty() && !o.seq.empty() && a.len <= 2000;  // longer: by length
                        if (!tell || align(a.seq, o.seq, std::max(4, a.len / 5), EDLIB_MODE_NW).dist >= 0) k = i;
                    }
                    if (k == kinds.size()) kinds.emplace_back((int)g, 0);
                    kinds[k].second += ex.changes[(size_t)at[g]].have;
                    kindOf[(size_t)at[g]] = (int)k;
                }
                for (size_t i = 0; i < ex.changes.size(); ++i) {
                    ex.changes[i].have = kinds[(size_t)kindOf[i]].second;
                    ex.changes[i].called = called;
                }
                if (!ex.changes.empty()) row.extras.push_back(std::move(ex));
            }
        }

        // Whether one that no assembly has is as likely the reads' doing. A read from one copy of a
        // repeat put on another shows the difference between the two, and that looks like a rare
        // variant: it is where the assemblies differ in length that short reads are put wrongly
        Doubt doubtOf(const Panel& panel, const Variant& v, bool shortReads) {
            if (v.called == 0 || v.same > 0 || v.kind == 'B') return Doubt::None;
            if (shortReads) {
                const int end = v.pos + (v.kind == 'D' ? v.len : 0);
                for (const auto& b : panel.w.bubbles) {
                    if (b.pos > end + 50 || b.end() < v.pos - 50) continue;
                    int least = INT_MAX, most = 0;
                    for (const int g : b.gt) {
                        if (g < 0 || g >= (int)b.alleles.size()) continue;
                        least = std::min(least, b.alleles[(size_t)g].len);
                        most = std::max(most, b.alleles[(size_t)g].len);
                    }
                    if (most - least >= 20 && least != INT_MAX) return Doubt::Repeat;
                }
                if (v.n < 4) return Doubt::Few;
            }
            return v.kind != 'S' && v.len > 0 && v.len < 20 && v.n * 4 < v.of * 3 ? Doubt::Uneven : Doubt::None;
        }

    }  // namespace

    bool used(const bam1_t* rec) {
        return rec && !(rec->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP)) && rec->core.l_qseq > 0;
    }

    bool readOf(const bam1_t* rec, const std::string& refSeq, int refLo, int lo, int hi, const char* chrom, Read& out) {
        if (!used(rec)) return false;
        const Ref ref{refSeq, refLo};
        out = Read();
        out.qname = bam_get_qname(rec);
        out.start = (int)rec->core.pos;
        out.reverse = (rec->core.flag & BAM_FREVERSE) != 0;
        out.poor = rec->core.qual < 5;
        out.weak = rec->core.l_qseq < 1000 && rec->core.qual < 20;
        if (const uint8_t* hp = bam_aux_get(rec, "HP")) {
            const int v = (int)bam_aux2i(hp);
            out.hp = v >= 1 && v <= mostHaps ? v : 0;
        }
        const uint32_t* cigar = bam_get_cigar(rec);
        const uint8_t* seq = bam_get_seq(rec);
        const uint8_t* qual = bam_get_qual(rec);
        const bool quals = rec->core.l_qseq > 0 && qual[0] != 0xff;
        const int least = rec->core.l_qseq < 1000 ? 13 : 6;
        auto bases = [&](int from, int n) {
            std::string s((size_t)n, 'N');
            for (int i = 0; i < n; ++i) s[(size_t)i] = seq_nt16_str[bam_seqi(seq, from + i)];
            return s;
        };
        if (rec->core.l_qseq < 1000) out.bases = bases(0, rec->core.l_qseq);
        int p = out.start, q = 0;
        const uint32_t nc = rec->core.n_cigar;
        for (uint32_t k = 0; k < nc; ++k) {
            const int op = bam_cigar_op(cigar[k]), n = (int)bam_cigar_oplen(cigar[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (op != BAM_CEQUAL) {
                    const int a = std::max(lo, p) - p, b = std::min(hi, p + n) - p;
                    for (int i = a; i < b; ++i) {
                        const char c = seq_nt16_str[bam_seqi(seq, q + i)], r = ref.at(p + i);
                        if (c == r || r == 'N') continue;
                        Diff d;
                        d.pos = p + i;
                        d.len = 1;
                        d.seq.assign(1, c);
                        d.low = out.weak || c == 'N' || (quals && qual[q + i] < least);
                        out.diffs.push_back(std::move(d));
                    }
                }
                p += n;
                q += n;
            } else if (op == BAM_CINS) {
                if (p >= lo && p < hi) {
                    Diff d;
                    d.pos = p;
                    d.len = n;
                    d.kind = 'I';
                    d.seq = bases(q, n);
                    int a = 0, b = 0;
                    leftAlign(ref, 'I', d.pos, n, d.seq, a, b);
                    out.diffs.push_back(std::move(d));
                }
                q += n;
            } else if (op == BAM_CDEL) {
                if (p + n > lo && p < hi) {
                    Diff d;
                    d.pos = p;
                    d.len = n;
                    d.kind = 'D';
                    int a = 0, b = 0;
                    leftAlign(ref, 'D', d.pos, n, d.seq, a, b);
                    out.diffs.push_back(std::move(d));
                }
                p += n;
            } else if (op == BAM_CREF_SKIP) {
                p += n;
            } else if (op == BAM_CSOFT_CLIP) {
                if (q == 0) out.clipL = bases(std::max(0, n - maxClip), std::min(n, maxClip));
                else out.clipR = bases(q, std::min(n, maxClip));
                q += n;
            }
        }
        out.end = p;
        std::sort(out.diffs.begin(), out.diffs.end(), [](const Diff& a, const Diff& b) { return a.pos < b.pos; });

        // Its other alignments, for where it goes on past a clipped end
        const uint8_t* sa = bam_aux_get(rec, "SA");
        if (!sa || *sa != 'Z') return true;
        auto clips = [](const char* c, int& left, int& right, int& span) {
            left = right = span = 0;
            bool body = false;
            while (*c && *c != ',') {
                char* e = nullptr;
                const int n = (int)std::strtol(c, &e, 10);
                if (e == c || !*e) break;
                const char op = *e;
                if (op == 'S' || op == 'H') (body ? right : left) += n;
                else { body = true; if (op == 'M' || op == 'D' || op == '=' || op == 'X' || op == 'N') span += n; }
                c = e + 1;
            }
        };
        int left = 0, right = 0;
        if (nc > 0) {
            for (uint32_t k = 0; k < nc && (bam_cigar_op(cigar[k]) == BAM_CSOFT_CLIP || bam_cigar_op(cigar[k]) == BAM_CHARD_CLIP); ++k) left += (int)bam_cigar_oplen(cigar[k]);
            for (uint32_t k = nc; k-- > 0 && (bam_cigar_op(cigar[k]) == BAM_CSOFT_CLIP || bam_cigar_op(cigar[k]) == BAM_CHARD_CLIP);) right += (int)bam_cigar_oplen(cigar[k]);
        }
        int nearL = INT_MAX, nearR = INT_MAX;  // the alignment next to this one along the read
        for (const char* c = bam_aux2Z(sa); *c;) {
            const char* comma[5];
            const char* s = c;
            int got = 0;
            for (; *s && *s != ';'; ++s) if (*s == ',' && got < 5) comma[got++] = s;
            if (got < 4) break;
            const std::string name(c, comma[0]);
            const int at = std::atoi(comma[0] + 1) - 1;
            const bool rev = comma[1][1] == '-';
            int l, r, span;
            clips(comma[2] + 1, l, r, span);
            const bool sameWay = rev == out.reverse;
            if (!sameWay) std::swap(l, r);
            const bool here = sameWay && name == chrom;
            const std::string where = name + ":" + std::to_string((sameWay ? at : at + span) + 1) + (sameWay ? "" : ", reversed");
            if (right >= 15 && l > left && right - r < nearR) {  // further along the read
                nearR = right - r;
                out.toR = here ? at : -1;
                out.elseR = here ? std::string() : where;
            } else if (left >= 15 && r > right && left - l < nearL) {
                nearL = left - l;
                out.fromL = here ? at + span : -1;
                out.elseL = here ? std::string() : name + ":" + std::to_string((sameWay ? at + span : at) + 1) + (sameWay ? "" : ", reversed");
            }
            c = *s ? s + 1 : s;
        }
        return true;
    }

    // Variant::spanLo and spanHi of a site
    static std::pair<int, int> spanOf(const Ref& ref, const Site& s, const std::string& chrom) {
        if (s.kind == 'I' && s.len >= 50 && s.len <= maxBlock && (int)s.seq.size() == s.len) {
            for (const int at : {s.pos, s.pos - s.len}) {
                const std::string copy = ref.get(at, at + s.len);
                if ((int)copy.size() == s.len && align(s.seq, copy, s.len / 20, EDLIB_MODE_NW).dist >= 0) return {at, at + s.len};
            }
        } else if (s.kind == 'B') {
            const size_t colon = s.note.rfind(':');
            if (colon == std::string::npos || s.note.compare(0, colon, chrom) != 0 || s.note.find("reversed", colon) == std::string::npos) return {-1, -1};
            const int to = std::atoi(s.note.c_str() + colon + 1) - 1;
            if (to >= 0 && std::abs(to - s.pos) >= 5) return {std::min(to, s.pos), std::max(to, s.pos)};
        }
        return {-1, -1};
    }

    std::shared_ptr<Result> compute(const Input& in, const std::atomic<bool>* cancel) {
        auto out = std::make_shared<Result>();
        Result& res = *out;
        res.chrom = in.chrom;
        res.lo = in.lo;
        res.hi = in.hi;
        if (in.reads.empty() || in.hi <= in.lo) return out;
        Builder b(in, cancel, res);
        b.fragments();
        size_t tags[mostHaps + 1] = {0}, tagged = 0;
        for (const Read& r : in.reads) ++tags[r.hp];
        int last = 2;  // the highest tag in use: a third and on are of a polyploid's reads
        for (int h = 1; h <= mostHaps; ++h) {
            tagged += tags[h];
            if (tags[h] >= 2) last = std::max(last, h);
        }
        res.tagged = b.tagged = !in.ignoreTags && tagged >= 3 && tagged * 10 >= in.reads.size() * 3;
        b.gather();
        b.clipped();
        b.observe();
        if (b.stop()) return nullptr;

        static const Pangenome::Window none;
        const Pangenome::Window& w = in.window ? *in.window : none;
        const Panel panel(w, b.ref);
        res.assemblies = (int)std::count(panel.known.begin(), panel.known.end(), 1);
        const bool haveShort = std::any_of(in.reads.begin(), in.reads.end(), [](const Read& r) { return !r.bases.empty(); });
        // A few short ones are found among long reads too: it goes by which cover more
        double cover[2] = {0, 0};
        for (const Read& r : in.reads) cover[r.bases.empty()] += std::max(0, r.end - r.start);
        const bool mostlyShort = cover[0] > cover[1];
        res.twoAtMost = mostlyShort && in.maxHaps > 2 && !res.tagged;
        std::vector<std::vector<uint8_t>> alone;
        // More than two, where that is allowed and the reads show them
        std::unique_ptr<Poly> many;
        if (!res.tagged && in.maxHaps > 2 && !mostlyShort) {  // short reads link too few sites for that
            siteInPanel(panel, res.sites, alone, cancel);
            if (b.stop()) return nullptr;
            many = std::make_unique<Poly>(Poly{res, panel, alone, cancel, std::min(in.maxHaps, mostHaps)});
            if (!many->run(in.before.get(), w.phased)) many.reset();
            if (b.stop()) return nullptr;
        }
        if (!many && haveShort) shortSites(panel, in, b.frag, res.sites, cancel);
        if (alone.size() != res.sites.size() || !many) siteInPanel(panel, res.sites, alone, cancel);
        if (b.stop()) return nullptr;

        std::vector<std::vector<uint8_t>> link;  // of alone, the assemblies used to join blocks
        Phaser ph{res, link, {}, {}, {}, {}, {}, {}, {}, {}};
        std::vector<uint8_t> loose(res.sites.size(), 0);
        std::vector<int16_t> isNode(res.sites.size(), 0);  // the rows it is in, a bit each; -1 in none, 0 not looked at
        if (res.tagged) {
            res.split = true;
            res.haps = last;
            res.side.assign(res.fragments.size(), 0);
            for (size_t i = 0; i < in.reads.size(); ++i)
                if (in.reads[i].hp > 0) res.side[(size_t)b.frag[i]] = (int8_t)in.reads[i].hp;
        } else if (many) {
            res.split = true;
            res.haps = many->rows;
            res.side = std::move(many->side);
            for (size_t k = 0; k < many->node.size(); ++k) isNode[(size_t)many->node[k]] = many->call[k] ? many->call[k] : -1;
        } else {
            ph.nodes();
            ph.byReads();
            // Sites on both sides, and places where only assemblies leave the reference
            std::vector<Phaser::Seen> others;
            std::vector<uint8_t> isHet(res.sites.size(), 0);
            for (int i : ph.node) isHet[(size_t)i] = 1;
            for (size_t i = 0; i < res.sites.size(); ++i)
                if (!isHet[i] && (res.sites[i].copies ? res.sites[i].copies == 2 : res.sites[i].n * 5 >= res.sites[i].of * 4)) others.push_back({res.sites[i].pos, 2, -1, &alone[i], false});
            const auto reference = asReference(panel, in, res.sites);
            for (const auto& r : reference) others.push_back({r.pos, 0, -1, &r.who, false});
            // The cost goes by the square of their number: of a large panel, those most like the
            // sample in some part of the region. Where the panel is not phased, none
            std::vector<int> pick;
            if (!w.phased) others.clear();
            else pick = ph.nearest(others, alone, panel.known, 160);
            link.resize(alone.size());
            for (size_t i = 0; i < alone.size(); ++i) for (int h : pick) link[i].push_back(alone[i][(size_t)h]);
            std::vector<std::vector<uint8_t>> of(others.size());
            for (size_t i = 0; i < others.size(); ++i) {
                for (int h : pick) of[i].push_back((*others[i].has)[(size_t)h]);
                others[i].has = &of[i];
            }
            ph.byPanel(others, cancel);
            if (b.stop()) return nullptr;
            ph.settle(in.before.get());
            ph.sides();
            for (size_t k = 0; k < ph.node.size(); ++k) {
                loose[(size_t)ph.node[k]] = ph.loose[k];
                isNode[(size_t)ph.node[k]] = ph.block[k] < 0 ? -1 : ph.orient[k] > 0 ? 1 : 2;
                res.split |= ph.block[k] >= 0;
            }
            res.haps = res.split ? 2 : 1;
        }
        res.rows.resize((size_t)std::max(2, res.haps));
        for (int h = 1; h <= res.haps; ++h) {
            Row& row = res.rows[(size_t)h - 1];
            row.reads = res.split ? (int)std::count(res.side.begin(), res.side.end(), (int8_t)h) : (int)res.fragments.size();
            for (size_t i = 0; i < res.sites.size(); ++i) {
                const Site& s = res.sites[i];
                Variant v;
                for (const auto& o : s.obs)
                    if (res.split && res.side[(size_t)o.first] == h) { ++v.of; v.n += o.second; }
                bool has;
                if (res.tagged) {
                    has = s.copies == 2 || (v.n >= 2 && (s.kind != 'S' && s.len < svLen ? v.n * 2 > v.of : v.n * 2 >= v.of));
                } else if (isNode[i] != 0) {
                    has = isNode[i] > 0 && (isNode[i] >> (h - 1) & 1) && (many || s.copies || (v.n >= 2 && v.n * 2 >= v.of));
                } else if (many && v.of >= 3) {
                    has = v.n >= 2 && v.n * 2 > v.of;
                } else {
                    if (v.of < 3) { v.n = s.n; v.of = s.of; }  // on both: short reads there may be on neither side
                    has = s.copies == 2 || v.n * 2 >= v.of;
                }
                if (!has) continue;
                v.pos = s.pos;
                v.len = s.kind == 'S' ? 1 : s.len;
                v.kind = s.kind;
                v.seq = s.seq;
                v.note = s.note;
                std::tie(v.spanLo, v.spanHi) = spanOf(b.ref, s, in.chrom);
                v.site = (int)i;
                v.loose = loose[i] != 0;
                row.variants.push_back(std::move(v));
            }
        }
        // Bases read inside a deletion are the other haplotype's
        if (res.split) {
            for (size_t h = 0; h < (size_t)res.haps; ++h) {
                std::vector<std::pair<int, int>> gone;
                for (const Variant& v : res.rows[h].variants)
                    if (v.kind == 'D' && v.len >= svLen && !(v.pos < 0)) gone.emplace_back(v.pos, v.pos + v.len);
                auto& vs = res.rows[h].variants;
                vs.erase(std::remove_if(vs.begin(), vs.end(), [&](const Variant& v) {
                    return std::any_of(gone.begin(), gone.end(), [&](const std::pair<int, int>& g) { return v.pos > g.first && v.pos < g.second; }); }), vs.end());
            }
            std::vector<int> n(res.sites.size(), 0);
            for (const Row& row : res.rows) for (const Variant& v : row.variants) ++n[(size_t)v.site];
            for (Row& row : res.rows) for (Variant& v : row.variants) v.both = n[(size_t)v.site] == res.haps;
        }
        size_t ofShort = 0;
        for (const Read& r : in.reads) ofShort += !r.bases.empty();
        const bool shortReads = ofShort * 2 > in.reads.size();
        for (size_t h = 0; h < (size_t)res.haps; ++h) {
            compare(panel, b.ref, res.sites, alone, res.rows[h], in.lo, in.hi, cancel);
            for (Variant& v : res.rows[h].variants) v.doubt = doubtOf(panel, v, shortReads);
        }
        if (b.stop()) return nullptr;
        // Those beyond the region asked for were there to compare the rest by
        for (Row& row : res.rows) {
            row.variants.erase(std::remove_if(row.variants.begin(), row.variants.end(), [&](const Variant& v) {
                const int a = v.inversion() ? v.spanLo : v.pos, e = v.inversion() ? v.spanHi : v.pos + (v.kind == 'D' ? std::max(1, v.len) : 1);
                return a >= in.hi || e <= in.lo; }), row.variants.end());
        }
        for (size_t f = 0; f < res.fragments.size() && f < res.side.size(); ++f)
            if (res.side[f]) res.sideOf[res.fragments[f]] = res.side[f];
        // Whether the haplotype's reads are there to show that it lacks what assemblies have. A
        // pair counts once
        std::vector<std::pair<const Read*, int>> by;  // and its row
        for (const Read& r : in.reads) {
            if (r.poor) continue;
            const auto it = res.split ? res.sideOf.find(r.qname) : res.sideOf.end();
            const int side = !res.split ? 1 : it == res.sideOf.end() ? 0 : it->second;
            if (side > 0) by.emplace_back(&r, side - 1);
        }
        std::sort(by.begin(), by.end(), [](const auto& a, const auto& b) { return a.first->qname < b.first->qname; });
        for (size_t h = 0; h < (size_t)res.haps; ++h)
            for (Extra& e : res.rows[h].extras)
                for (Extra::Change& c : e.changes) {
                    const Read* last = nullptr;
                    for (const auto& r : by) {
                        if (r.second != (int)h || c.pos < r.first->start || c.pos >= r.first->end) continue;
                        if (last && last->qname == r.first->qname) continue;
                        last = r.first;
                        ++c.reads;
                    }
                }
        return out;
    }

    Closest closestTo(const Row& row, int lo, int hi, size_t assemblies, int only, std::vector<int>* differences) {
        Closest c;
        std::vector<int> shared(assemblies, 0), differs(assemblies, 0), extra(assemblies, 0);
        std::vector<uint8_t> known(assemblies, 1);
        for (const Variant& v : row.variants) {
            if (v.doubt != Doubt::None) continue;  // it may not be in the sample
            if (v.pos + (v.kind == 'D' ? std::max(1, v.len) : 1) <= lo || v.pos >= hi || v.kind == 'B' || (v.kind != 'S' && v.len < svLen && v.len > 0 && !v.missing())) continue;
            ++c.of;
            for (size_t h = 0; h < assemblies && h < v.has.size(); ++h) {
                if (v.has[h] == Same) ++shared[h];
                else ++differs[h];
                if (v.has[h] == NoData) known[h] = 0;
            }
        }
        for (const Extra& e : row.extras) {
            if (e.pos < lo || e.pos >= hi) continue;
            for (size_t h = 0; h < assemblies && h < e.who.size(); ++h) extra[h] += e.who[h];
        }
        if (differences) differences->assign(assemblies, -1);
        for (size_t h = 0; h < assemblies; ++h) {
            if (!known[h]) continue;
            const int d = differs[h] + extra[h];
            if (differences) (*differences)[h] = d;
            c.exact += d == 0;
            if (only < 0 && (c.best < 0 || d < differs[(size_t)c.best] + extra[(size_t)c.best])) c.best = (int)h;
        }
        if (only >= 0 && only < (int)assemblies) c.best = only;
        if (c.best >= 0) { c.shared = shared[(size_t)c.best]; c.extra = extra[(size_t)c.best]; }
        return c;
    }

}  // namespace SampleHaplotypes
