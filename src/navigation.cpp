#include "navigation.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <climits>
#include <cstdlib>
#include <map>
#include <memory>
#include <ostream>

#include "htslib/faidx.h"
#include "plot_manager.h"
#include "termcolor.h"
#include <filesystem>

namespace Navigate {

    // ---- Places visited ----

    Place currentPlace(const Manager::GwPlot& p) {
        Place place;
        for (const auto& r : p.regions) place.loci.push_back({r.chrom, r.start, r.end});
        place.selection = p.regionSelection;
        place.variant = p.liveVariantIndex;
        place.variantFile = p.liveVariantIndex >= 0 ? p.variantFileSelection : -1;
        return place;
    }

    static bool sharesAnything(const Place& a, const Place& b) {
        if (a.loci.size() != b.loci.size()) return false;
        for (size_t i = 0; i < a.loci.size(); ++i) {
            const auto &x = a.loci[i], &y = b.loci[i];
            if (x.chrom != y.chrom || x.start > y.end || y.start > x.end) return false;
        }
        return true;
    }

    void History::add(Place place) {
        places.resize((size_t)(at + 1));
        places.push_back(std::move(place));
        constexpr size_t most = 200;
        if (places.size() > most) places.erase(places.begin());
        at = (int)places.size() - 1;
    }

    void History::follow(const Manager::GwPlot& p) {
        if (p.mode != Manager::Show::SINGLE || p.regions.empty()) return;
        Place now = currentPlace(p);
        if (at < 0) {
            add(std::move(now));
        } else if (places[at].loci == now.loci) {
            places[at] = std::move(now);
        } else if (sharesAnything(places[at], now)) {
            places[at] = std::move(now);  // panned or zoomed
        } else {
            add(std::move(now));
        }
    }

    void History::jumped(const Place& before, const Manager::GwPlot& p) {
        if (p.regions.empty()) return;
        Place now = currentPlace(p);
        if (now.loci == before.loci) return;
        if (!before.loci.empty()) {
            if (at < 0) add(before);
            else places[at] = before;
        }
        add(std::move(now));
    }

    bool History::go(Manager::GwPlot& p, int step) {
        if (!canGo(step)) return false;
        if (p.mode == Manager::Show::SINGLE && !p.regions.empty()) places[at] = currentPlace(p);
        at += step;
        const Place& to = places[at];
        std::vector<Utils::Region> regions;
        for (size_t i = 0; i < to.loci.size(); ++i) {
            Utils::Region r;
            r.chrom = to.loci[i].chrom;
            r.start = to.loci[i].start;
            r.end = to.loci[i].end;
            if (to.loci.size() == p.regions.size()) {  // the columns stay as they are
                r.widthWeight = p.regions[i].widthWeight;
                r.sortOption = Utils::sortGroup(p.regions[i].sortOption);
                if (r.chrom == p.regions[i].chrom) r.markers = p.regions[i].markers;
            }
            regions.push_back(std::move(r));
        }
        p.showRegions(regions);
        p.regionSelection = std::clamp(to.selection, 0, std::max(0, (int)regions.size() - 1));
        p.mode = Manager::Show::SINGLE;
        const bool variantOpen = to.variant >= 0 && to.variantFile >= 0 && to.variantFile < (int)p.variantTracks.size() &&
                                 to.variant < (int)p.variantTracks[to.variantFile].multiLabels.size();
        if (variantOpen) p.variantFileSelection = to.variantFile;
        p.liveVariantIndex = variantOpen ? to.variant : -1;
        p.fetchRefSeqs();
        return true;
    }

    // ---- Sequence search ----

    static uint8_t baseMask(char c) {
        switch (std::toupper((unsigned char)c)) {
            case 'A': return 1;
            case 'C': return 2;
            case 'G': return 4;
            case 'T': case 'U': return 8;
            case 'R': return 1 | 4;
            case 'Y': return 2 | 8;
            case 'S': return 2 | 4;
            case 'W': return 1 | 8;
            case 'K': return 4 | 8;
            case 'M': return 1 | 2;
            case 'B': return 2 | 4 | 8;
            case 'D': return 1 | 4 | 8;
            case 'H': return 1 | 2 | 8;
            case 'V': return 1 | 2 | 4;
            case 'N': return 1 | 2 | 4 | 8;
            default: return 0;
        }
    }

    bool validMotif(const std::string& motif) {
        if (motif.size() < 2 || motif.size() > 1000) return false;
        bool any = false;
        for (char c : motif) {
            const uint8_t m = baseMask(c);
            if (m == 0) return false;
            any = any || m != 15;
        }
        return any;  // all N matches everywhere
    }

    void findMotif(const std::string& motif, const char* seq, int length, const std::string& chrom, int offset,
                   std::vector<Utils::TrackBlock>& out) {
        const int n = (int)motif.size();
        if (length < n || seq == nullptr) return;
        std::vector<uint8_t> fwd((size_t)n), rev((size_t)n);
        for (int i = 0; i < n; ++i) {
            fwd[i] = baseMask(motif[i]);
            const uint8_t m = fwd[i];  // A <-> T, C <-> G reverses the four bits
            rev[n - 1 - i] = (uint8_t)(((m & 1) << 3) | ((m & 2) << 1) | ((m & 4) >> 1) | ((m & 8) >> 3));
        }
        const bool palindrome = fwd == rev;
        // A reference base matches only as itself: an N in the reference is unknown
        std::array<uint8_t, 256> base{};
        for (char c : {'A', 'C', 'G', 'T', 'a', 'c', 'g', 't'}) base[(unsigned char)c] = baseMask(c);
        auto matches = [&](const std::vector<uint8_t>& pattern, const char* s) {
            for (int i = 0; i < n; ++i) if (!(base[(unsigned char)s[i]] & pattern[i])) return false;
            return true;
        };
        auto add = [&](int at, int strand) {
            Utils::TrackBlock b;
            b.chrom = chrom;
            b.start = offset + at;
            b.end = b.start + n;
            b.strand = strand;
            b.name.assign(seq + at, (size_t)n);
            std::transform(b.name.begin(), b.name.end(), b.name.begin(), [](unsigned char c) { return std::toupper(c); });
            b.line = chrom + "\t" + std::to_string(b.start) + "\t" + std::to_string(b.end) + "\t" + b.name + "\t0\t" +
                     (strand == 1 ? "+" : strand == 2 ? "-" : ".");
            out.push_back(std::move(b));
        };
        for (int i = 0; i + n <= length; ++i) {
            if (matches(fwd, seq + i)) add(i, palindrome ? 0 : 1);
            if (!palindrome && matches(rev, seq + i)) add(i, 2);
        }
    }

    // The bases start-end of a chromosome, which the reference may name with or without 'chr'
    static std::string referenceName(faidx_t* fai, const std::string& chrom) {
        if (faidx_has_seq(fai, chrom.c_str())) return chrom;
        return Utils::startsWith(chrom, "chr") ? chrom.substr(3) : "chr" + chrom;
    }

    static void matchesIn(faidx_t* fai, const std::string& motif, const std::string& chrom, int start, int end,
                          std::vector<Utils::TrackBlock>& out) {
        const std::string name = referenceName(fai, chrom);
        const int length = faidx_seq_len(fai, name.c_str());
        start = std::max(0, start);
        end = std::min(end, length);
        if (length <= 0 || start >= end) return;
        int got = 0;
        std::unique_ptr<char, decltype(&std::free)> seq(faidx_fetch_seq(fai, name.c_str(), start, end - 1, &got), &std::free);
        if (seq && got > 0) findMotif(motif, seq.get(), got, chrom, start, out);
    }

    void updateMotifTracks(Manager::GwPlot& p) {
        for (auto& t : p.tracks) {
            if (t.kind != HGW::FType::MOTIF) continue;
            bool covered = t.motifReference == p.reference;
            for (const auto& r : p.regions) {
                if (!covered) break;
                if (r.end - r.start > motifViewLimit) continue;
                covered = std::any_of(t.motifWindows.begin(), t.motifWindows.end(), [&](const auto& w) {
                    return w.chrom == r.chrom && w.start <= r.start && w.end >= r.end;
                });
            }
            if (covered) continue;
            t.motifReference = p.reference;
            t.motifWindows.clear();
            t.allBlocks.clear();
            if (!p.fai) continue;
            for (const auto& r : p.regions) {
                const int span = r.end - r.start;
                if (span > motifViewLimit) continue;
                const int margin = std::max(span, 20000);  // room to pan
                Utils::Region w;
                w.chrom = r.chrom;
                w.start = std::max(0, r.start - margin);
                w.end = r.end + margin;
                t.motifWindows.push_back(w);
            }
            // Regions side by side may overlap: each match is added once
            std::map<std::string, std::vector<std::pair<int, int>>> spans;
            for (const auto& w : t.motifWindows) spans[w.chrom].emplace_back(w.start, w.end);
            for (auto& [chrom, list] : spans) {
                std::sort(list.begin(), list.end());
                std::vector<Utils::TrackBlock> found;
                for (size_t i = 0; i < list.size();) {
                    int start = list[i].first, end = list[i].second;
                    for (++i; i < list.size() && list[i].first <= end; ++i) end = std::max(end, list[i].second);
                    matchesIn(p.fai, t.motif, chrom, start, end, found);
                }
                if (found.empty()) continue;
                auto& held = t.allBlocks[chrom];
                for (const auto& b : found) held.add(b.start, b.end, b);
                held.index();
            }
        }
    }

    // ---- Feature to feature ----

    namespace {

        struct Found {
            std::string chrom, name;
            int start{0}, end{0};
            long long middle() const { return (long long)start + end; }  // twice the midpoint
        };

        bool isGff(const HGW::GwTrack& t) {
            return t.kind == HGW::GFF3_NOI || t.kind == HGW::GFF3_IDX || t.kind == HGW::GTF_NOI || t.kind == HGW::GTF_IDX;
        }

        bool hasFeatures(const HGW::GwTrack& t) {
            return !t.isSignal() && t.kind != HGW::SEG && t.kind != HGW::BEDPE && t.kind != HGW::INTRON;
        }

        // Features overlapping start-end. The transcripts of a gene count as one
        std::vector<Found> featuresIn(Manager::GwPlot& p, HGW::GwTrack& t, const std::string& chrom, int start, int end) {
            std::vector<Utils::TrackBlock> blocks;
            if (t.kind == HGW::MOTIF) {
                if (p.fai) matchesIn(p.fai, t.motif, chrom, start - (int)t.motif.size(), end + (int)t.motif.size(), blocks);
            } else {
                Utils::Region r;
                r.chrom = chrom;
                r.start = std::max(0, start);
                r.end = std::max(r.start + 1, end);
                t.fetch(&r);
                if (isGff(t)) HGW::collectGFFTrackData(t, blocks);
                else HGW::collectTrackData(t, blocks);
            }
            std::vector<Found> found;
            found.reserve(blocks.size());
            for (const auto& b : blocks) found.push_back({chrom, b.name, b.start, std::max(b.end, b.start + 1)});
            if (isGff(t)) {
                std::sort(found.begin(), found.end(), [](const Found& a, const Found& b) {
                    return a.name != b.name ? a.name < b.name : a.start < b.start;
                });
                size_t kept = 0;
                for (size_t i = 0; i < found.size(); ++i) {
                    if (kept > 0 && found[kept - 1].name == found[i].name && found[i].start <= found[kept - 1].end) {
                        found[kept - 1].end = std::max(found[kept - 1].end, found[i].end);
                    } else {
                        found[kept++] = found[i];
                    }
                }
                found.resize(kept);
            }
            return found;
        }

        // The feature whose middle is nearest to 'from' (twice a position), after it or before it
        bool nearest(Manager::GwPlot& p, HGW::GwTrack& t, const std::string& chrom, int length, long long from, int step, Found& best) {
            if (hasFeatures(t) && t.kind > HGW::BCF_IDX && t.kind != HGW::MOTIF && !t.blocksFor(chrom)) return false;
            const int start = (int)std::clamp<long long>(from / 2, 0, length);
            for (long long window = 200000;; window *= 4) {
                const int lo = step > 0 ? start : (int)std::max<long long>(0, start - window);
                const int hi = step > 0 ? (int)std::min<long long>(length, start + window) : start;
                bool any = false;
                for (const auto& f : featuresIn(p, t, chrom, lo - 1, hi + 1)) {
                    // Centring a feature can be out by half a base
                    if (step > 0 ? f.middle() <= from + 1 : f.middle() >= from - 1) continue;
                    if (!any || (step > 0 ? f.middle() < best.middle() : f.middle() > best.middle())) best = f;
                    any = true;
                }
                const bool all = step > 0 ? hi >= length : lo <= 0;
                // One whose middle is past the window may not be the nearest
                if (any && (all || (step > 0 ? best.middle() <= 2LL * hi : best.middle() >= 2LL * lo))) return true;
                if (all) return any;
            }
        }
    }

    bool stepFeature(Manager::GwPlot& p, int step, const std::string& which, std::ostream& out) {
        auto fail = [&](const std::string& why) {
            out << termcolor::red << "Error:" << termcolor::reset << " " << why << "\n";
            return false;
        };
        if (p.regions.empty()) return fail("no region is open");
        if (p.regionSelection < 0 || p.regionSelection >= (int)p.regions.size()) p.regionSelection = 0;
        HGW::GwTrack* track = nullptr;
        if (which.empty()) {
            for (auto& t : p.tracks) {
                if (!hasFeatures(t) || t.hidden) continue;
                track = &t;
                break;
            }
            if (!track) return fail("no track with features is open");
        } else {
            std::string index = Utils::startsWith(which, "track") ? which.substr(5) : which;
            if (!index.empty() && index.size() < 9 && std::all_of(index.begin(), index.end(), [](unsigned char c) { return std::isdigit(c); })) {
                const size_t i = (size_t)std::stoi(index);
                if (i < p.tracks.size()) track = &p.tracks[i];
            }
            for (size_t i = 0; !track && i < p.tracks.size(); ++i) {
                const std::string label = p.tracks[i].name.empty() ? std::filesystem::path(p.tracks[i].path).filename().string() : p.tracks[i].name;
                if (label.find(which) != std::string::npos) track = &p.tracks[i];
            }
            if (!track) return fail("no track '" + which + "'");
            if (!hasFeatures(*track)) return fail("that track has no features to step through");
        }

        // Chromosomes, in the order of the reference or of an alignment file
        std::vector<std::pair<std::string, int>> chroms;
        if (p.fai) {
            for (int i = 0; i < faidx_nseq(p.fai); ++i) {
                const char* name = faidx_iseq(p.fai, i);
                chroms.emplace_back(name, faidx_seq_len(p.fai, name));
            }
        } else if (!p.headers.empty()) {
            const sam_hdr_t* h = p.headers[0];
            for (int i = 0; i < sam_hdr_nref(h); ++i) chroms.emplace_back(sam_hdr_tid2name(h, i), (int)sam_hdr_tid2len(h, i));
        }
        const Utils::Region here = p.regions[p.regionSelection];
        auto at = std::find_if(chroms.begin(), chroms.end(), [&](const auto& c) { return Utils::sameChrom(c.first, here.chrom); });
        if (at == chroms.end()) return fail("the length of " + here.chrom + " is not known");

        Found found;
        bool ok = nearest(p, *track, here.chrom, at->second, (long long)here.start + here.end, step, found);
        for (long i = (long)(at - chroms.begin()) + step; !ok && i >= 0 && i < (long)chroms.size(); i += step) {
            ok = nearest(p, *track, chroms[i].first, chroms[i].second, step > 0 ? -2 : 2LL * chroms[i].second + 2, step, found);
        }
        if (!ok) {
            out << "No more features this way\n";
            return false;
        }

        // Centred in a view of the same size, or one that holds all of it
        const long long feature = found.end - found.start;
        const long long span = std::max<long long>(here.end - here.start, feature + feature / 5);
        const long long start = (found.middle() - span) / 2;
        Utils::Region r;
        r.chrom = found.chrom;
        r.start = (int)std::max<long long>(0, start);
        r.end = (int)std::min<long long>(INT_MAX, start + span);
        r.widthWeight = here.widthWeight;
        r.sortOption = Utils::sortGroup(here.sortOption);
        p.mode = Manager::Show::SINGLE;
        p.liveVariantIndex = -1;
        p.regions[p.regionSelection] = r;
        p.fetchRefSeq(p.regions[p.regionSelection]);
        for (auto& rgn : p.regions) rgn.featuresInView.clear();
        out << (found.name.empty() ? "" : found.name + "  ") << found.chrom << ":" << found.start + 1 << "-" << found.end << "\n";
        return true;
    }
}
