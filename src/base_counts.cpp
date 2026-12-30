// Bases, insertions and deletions of the reads at a position

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <sstream>

#include "base_counts.h"
#include "segments.h"

namespace Segs {

    static constexpr const char *TEXT_KEY = "base-counts-1 ";

    static void keepCommonest(const std::map<std::string, int> &all, BaseCounts::Common &common, int &more) {
        common.assign(all.begin(), all.end());
        std::stable_sort(common.begin(), common.end(), [](const auto &a, const auto &b) { return a.second > b.second; });
        constexpr size_t shown = 3;
        more = common.size() > shown ? (int)(common.size() - shown) : 0;
        if (more) common.resize(shown);
    }

    BaseCounts countBases(int pos, const ReadCollection &cl, bool details) {
        BaseCounts r;
        r.pos = pos;
        const Utils::Region *region = cl.region;
        const int offset = region ? pos - region->start : -1;
        if (region && region->refSeq && offset >= 0 && offset < region->refSeqLen) {
            r.ref = (char)std::toupper((unsigned char)region->refSeq[offset]);
        }
        if (cl.readQueue.empty() && details && offset >= 0) {
            if (!cl.sampledCov.empty()) {
                const double bins = (double)cl.sampledCov.size() / std::max(1, region->end - region->start);
                const size_t bin = std::min(cl.sampledCov.size() - 1, (size_t)(offset * bins));
                r.source = BaseCounts::Estimate;
                r.depth = (int)std::lround(cl.sampledCov[bin]);
            } else if (offset < (int)cl.covArr.size()) {
                for (int i = 0; i <= offset; ++i) r.depth += cl.covArr[i];
                if (r.depth > 0) r.source = BaseCounts::DepthOnly;
            }
            return r;
        }

        std::map<int, std::array<int, BaseCounts::Kinds>> haplotypes;
        std::map<std::string, int> insertions, deletions;
        // The queue is start-sorted. Include every read starting at or before the
        // clicked position, even when the click is beyond the last read's start.
        auto end = std::upper_bound(cl.readQueue.begin(), cl.readQueue.end(), pos,
            [](int position, const Align& a) { return position < (int)a.pos; });
        for (auto it = cl.readQueue.begin(); it != end; ++it) {
            const Align& align = *it;
            if (!align.delegate || align.y == -2 || pos < (int)align.pos || pos >= (int)align.reference_end) continue;
            const bam1_t* record = align.delegate;
            const auto* cigar = bam_get_cigar(record);
            const auto* sequence = bam_get_seq(record);
            int referencePos = align.pos;
            int queryPos = 0;
            int kind = -1;
            bool inserted = false;
            // Only the CIGAR operation containing this position needs a base
            // lookup; neither a reference fetch nor a whole-read scan is needed.
            for (uint32_t k = 0; k < record->core.n_cigar; ++k) {
                const int op = bam_cigar_op(cigar[k]);
                const int length = bam_cigar_oplen(cigar[k]);
                const int consumes = bam_cigar_type(op);
                if (op == BAM_CINS && referencePos == pos) {
                    inserted = true;
                    if (details) {
                        std::string what;
                        if (length <= 10 && queryPos + length <= record->core.l_qseq) {
                            for (int i = 0; i < length; ++i) what += seq_nt16_str[bam_seqi(sequence, queryPos + i)];
                        } else {
                            what = std::to_string(length);
                        }
                        ++insertions[what];
                    }
                }
                if ((consumes & 2) && pos < referencePos + length) {
                    if (consumes & 1) {
                        const int index = queryPos + pos - referencePos;
                        kind = BaseCounts::N;  // also for a read stored without its sequence, which is drawn as coverage
                        if (index >= 0 && index < record->core.l_qseq) {
                            switch (bam_seqi(sequence, index)) {
                                case 1: kind = BaseCounts::A; break;
                                case 2: kind = BaseCounts::C; break;
                                case 4: kind = BaseCounts::G; break;
                                case 8: kind = BaseCounts::T; break;
                                default: break;
                            }
                        }
                        ++r.depth;
                    } else if (op == BAM_CDEL) {
                        kind = BaseCounts::Deleted;
                        if (details) ++deletions[std::to_string(length)];
                    } else {
                        ++r.spliced;
                    }
                    break;
                }
                if (consumes & 1) queryPos += length;
                if (consumes & 2) referencePos += length;
            }
            const int forward = (record->core.flag & BAM_FREVERSE) ? 0 : 1;
            auto add = [&](int k) {
                ++r.reads[k];
                r.forward[k] += forward;
            };
            if (kind >= 0) add(kind);
            if (inserted) add(BaseCounts::Inserted);
            if (details && (kind >= 0 || inserted)) {
                const uint8_t *tag = bam_aux_get(record, "HP");
                auto &h = haplotypes[tag ? std::max(0, (int)bam_aux2i(tag)) : 0];
                if (kind >= 0) ++h[kind];
                if (inserted) ++h[BaseCounts::Inserted];
            }
        }
        if (!haplotypes.empty() && haplotypes.rbegin()->first > 0) {
            constexpr size_t shown = 4;
            BaseCounts::Haplotype rest{-1, {}}, none{0, {}};
            for (const auto &h : haplotypes) {
                if (h.first == 0) none.reads = h.second;
                else if (r.haplotypes.size() < shown) r.haplotypes.push_back({h.first, h.second});
                else for (int k = 0; k < BaseCounts::Kinds; ++k) rest.reads[k] += h.second[k];
            }
            if (haplotypes.size() - haplotypes.count(0) > shown) r.haplotypes.push_back(rest);
            r.haplotypes.push_back(none);
        }
        keepCommonest(insertions, r.insertions, r.moreInsertions);
        keepCommonest(deletions, r.deletions, r.moreDeletions);
        return r;
    }

    std::string BaseCounts::toText() const {
        std::ostringstream out;
        out << TEXT_KEY << (int)source << ' ' << pos << ' ' << ref << ' ' << depth << ' ' << spliced;
        for (int n : reads) out << ' ' << n;
        for (int n : forward) out << ' ' << n;
        out << ' ' << haplotypes.size();
        for (const auto &h : haplotypes) {
            out << ' ' << h.hp;
            for (int n : h.reads) out << ' ' << n;
        }
        for (const Common *common : {&insertions, &deletions}) {
            out << ' ' << common->size();
            for (const auto &c : *common) out << ' ' << c.first << ' ' << c.second;
        }
        out << ' ' << moreInsertions << ' ' << moreDeletions;
        return out.str();
    }

    bool BaseCounts::fromText(const std::string &text) {
        const size_t at = text.find(TEXT_KEY);
        if (at == std::string::npos) return false;
        std::istringstream in(text.substr(at + std::char_traits<char>::length(TEXT_KEY)));
        *this = BaseCounts();
        int from = 0;
        size_t n = 0;
        in >> from >> pos >> ref >> depth >> spliced;
        source = from == Estimate ? Estimate : from == DepthOnly ? DepthOnly : Reads;
        for (int &v : reads) in >> v;
        for (int &v : forward) in >> v;
        if (!(in >> n) || n > 16) return false;
        haplotypes.resize(n);
        for (auto &h : haplotypes) {
            in >> h.hp;
            for (int &v : h.reads) in >> v;
        }
        for (Common *common : {&insertions, &deletions}) {
            if (!(in >> n) || n > 16) return false;
            common->resize(n);
            for (auto &c : *common) in >> c.first >> c.second;
        }
        in >> moreInsertions >> moreDeletions;
        return !in.fail();
    }
}
