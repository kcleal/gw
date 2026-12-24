#include <array>
//
// Created by Kez Cleal on 07/12/2022.
// Collection of terminal printing functions
//
#include <climits>
#include <cassert>
#include <filesystem>
#include <htslib/sam.h>
#include <string>
#include <iterator>
#include <limits>
#include <regex>
#include <vector>
#include <unordered_set>

#if !defined(__EMSCRIPTEN__)
    #include <curl/curl.h>
    #include <curl/easy.h>
#endif

#include "htslib/hts.h"
#include "drawing.h"
#include "help.h"
#include "hts_funcs.h"
#include "plot_manager.h"
#include "segments.h"
#include "ankerl_unordered_dense.h"
#include "termcolor.h"
#include "term_out.h"
#include "themes.h"
#include "gw_version.h"


namespace Term {

    // The text is in help.cpp, shared with the Help window and the command box
    void help(Themes::IniOptions &opts, std::ostream& out) { Help::printOverview(opts, out); }

    void manuals(std::string &s, std::ostream& out) { Help::printManual(s, out); }

    constexpr char basemap[] = {'.', 'A', 'C', '.', 'G', '.', '.', '.', 'T', '.', '.', '.', '.', '.', 'N', 'N', 'N'};


    void clearLine(std::ostream& out) {
        std::string s(Utils::get_terminal_width(), ' ');
        out << "\r" << s << std::flush;
    }

    void editInputText(std::string &inputText, const char *letter, int &charIndex) {
        if (charIndex != (int)inputText.size()) {
            inputText.insert(charIndex, letter);
            charIndex += 1;
        } else {
            inputText.append(letter);
            charIndex = inputText.size();
        }
    }

    void printCigar(std::vector<Segs::Align>::iterator r, std::ostream& out) {
        uint32_t l, cigar_l, op, k;
        uint32_t *cigar_p;
        cigar_l = r->delegate->core.n_cigar;
        cigar_p = bam_get_cigar(r->delegate);
        bool print_dots = true;
        for (k = 0; k < cigar_l; k++) {
            op = cigar_p[k] & BAM_CIGAR_MASK;
            l = cigar_p[k] >> BAM_CIGAR_SHIFT;

            if (cigar_l > 30 && !(k == 0 || k == cigar_l - 1)) {
                if (print_dots) {
                    out << " ... ";
                    print_dots = false;

                }
                continue;
            }
            switch (op) {
                case 0:
                    out << l << "M";
                    break;
                case 1:
                    out << termcolor::magenta << l << "I" << termcolor::reset;
                    break;
                case 2:
                    out << termcolor::red << l << "D" << termcolor::reset;
                    break;
                case 3:
                    out << termcolor::bright_magenta << l << "N" << termcolor::reset;
                    break;
                case 4:
                    out << termcolor::bright_blue << l << "S" << termcolor::reset;
                    break;
                case 5:
                    out << termcolor::blue << l << "H" << termcolor::reset;
                    break;
                case 6:
                    out << termcolor::blue << l << "P" << termcolor::reset;
                    break;
                case 7:
                    out << termcolor::blue << l << "=" << termcolor::reset;
                    break;
                case 8:
                    out << l << "X";
                    break;
                default:
                    out << termcolor::blue << l << "?" << termcolor::reset;
                    break;
            }
        }
    }

    void printSeq(std::vector<Segs::Align>::iterator r, const char *refSeq, int refStart, int refEnd, int max, std::ostream& out, int pos, int indel_length, bool show_mod, const char* target_mod) {
        auto l_seq = (int)r->delegate->core.l_qseq;
        if (l_seq == 0) {
            out << "*";
            return;
        }
        auto mod_it = r->any_mods.begin();
        auto mod_end = r->any_mods.end();

        uint32_t cigar_l, op, k;
        int l;
        uint32_t *cigar_p;
        cigar_l = r->delegate->core.n_cigar;
        cigar_p = bam_get_cigar(r->delegate);
        uint8_t *ptr_seq = bam_get_seq(r->delegate);
        int i = 0;
        int p = r->pos;
        bool started = false;
        bool done_final_op = false;
        int printed = 0;
        for (k = 0; k < cigar_l; k++) {
            op = cigar_p[k] & BAM_CIGAR_MASK;
            l = (int)(cigar_p[k] >> BAM_CIGAR_SHIFT);

            int block_end = p + l;
            bool overlaps = (pos >= p && pos <= block_end);

            if (show_mod) {
                while (mod_it != mod_end && mod_it->index < i) {
                    ++mod_it;
                }
            }

            if (op == BAM_CHARD_CLIP) {
                continue;
            } else if (op == BAM_CDEL) {
                if (started || std::abs(pos - p) < max / 2 || std::abs(pos - block_end) < max / 2 || overlaps) {
                    started = true;
                } else {
                    p += l;
                    continue;
                }
                printed += l;
                std::string str = std::to_string(l);
                if (l > max) {
                    for (int n = 0; n < 100; ++n) {
                        out << "-";
                    }
                    out << str;
                    for (int n = 0; n < 100; ++n) {
                        out << "-";
                    }
                } else if (l < (int)str.size() + 6) {
                    for (int n = 0; n < l; ++n) {
                        out << "-";
                    }
                } else {
                    int n_dash = ((l - (int)str.size()) / 2);
                    for (int n = 0; n < n_dash; ++n) {
                        out << "-";
                    }
                    out << str;
                    for (int n = 0; n < n_dash; ++n) {
                        out << "-";
                    }
                }
                p += l;
                if (printed > max) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CMATCH) {
                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2  || overlaps) {
                    started = true;
                } else {
                    p += l;
                    i += l;
                    continue;
                }

                printed += l;
                for (int n = 0; n < l; ++n) {
                    uint8_t base = bam_seqi(ptr_seq, i);
                    bool mm = false;
                    if (p >= refStart && p < refEnd && refSeq != nullptr && std::toupper(refSeq[p - refStart]) != basemap[base]) {
                        mm = true;
                    }
                    if (p == pos) {
                        out << termcolor::bold;
                    }
                    if (!show_mod) {
                        if (mm) {
                            out << termcolor::underline;
                            switch (basemap[base]) {
                                case 65 :
                                    out << termcolor::green << "A" << termcolor::reset;
                                    break;
                                case 67 :
                                    out << termcolor::blue << "C" << termcolor::reset;
                                    break;
                                case 71 :
                                    out << termcolor::yellow << "G" << termcolor::reset;
                                    break;
                                case 78 :
                                    out << termcolor::grey << "N" << termcolor::reset;
                                    break;
                                case 84 :
                                    out << termcolor::red << "T" << termcolor::reset;
                                    break;
                            }
                        } else {
                            switch (basemap[base]) {
                                case 65 :
                                    out << "A";
                                    break;
                                case 67 :
                                    out << "C";
                                    break;
                                case 71 :
                                    out << "G";
                                    break;
                                case 78 :
                                    out << "N";
                                    break;
                                case 84 :
                                    out << "T";
                                    break;
                            }
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "M" << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }

                    i += 1;
                    if (p == pos) {
                        out << termcolor::reset ;
                    }
                    p += 1;

                }
                if (printed > max*2) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CEQUAL) {
                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2  || overlaps) {
                    started = true;
                } else {
                    p += l;
                    i += l;
                    continue;
                }
                printed += l;
                for (int n = 0; n < (int)l; ++n) {
                    uint8_t base = bam_seqi(ptr_seq, i);
                    if (p == pos) {
                        out << termcolor::bold;
                    }
                    if (!show_mod) {
                        switch (basemap[base]) {
                            case 65 :
                                out << "A";
                                break;
                            case 67 :
                                out << "C";
                                break;
                            case 71 :
                                out << "G";
                                break;
                            case 78 :
                                out << "N";
                                break;
                            case 84 :
                                out << "T";
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {

                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "=" << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                    p += 1;
                    out << termcolor::reset;
                }
//                p += l;
                if (printed > max / 2) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else if (op == BAM_CDIFF || op == BAM_CINS) {

                if (started || std::abs(pos - p)  < max / 2 || std::abs(pos - block_end) < max / 2 || overlaps) {
                    started = true;
                } else {
                    if (op == BAM_CDIFF) {
                        p += l;
                    }
                    i += l;
                    continue;
                }

                if (op == BAM_CINS && l > indel_length) {
                    out << termcolor::magenta << "[" << std::to_string(l) << "]" << termcolor::reset;
                }
                for (int n = 0; n < l; ++n) {

                    if (!show_mod) {
                        uint8_t base = bam_seqi(ptr_seq, i);
                        switch (basemap[base]) {
                            case 65 :
                                out << termcolor::green << "A" << termcolor::reset;
                                break;
                            case 67 :
                                out << termcolor::blue << "C" << termcolor::reset;
                                break;
                            case 71 :
                                out << termcolor::yellow << "G" << termcolor::reset;
                                break;
                            case 78 :
                                out << termcolor::grey << "N" << termcolor::reset;
                                break;
                            case 84 :
                                out << termcolor::red << "T" << termcolor::reset;
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            char o = (op == BAM_CINS) ? 'I' : 'X';

                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << o << termcolor::reset;
                                }
                            }

                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                }
                if (op == BAM_CDIFF) {
                    p += l;
                    printed += l;
                }
                if (printed > max) {
                    if (done_final_op) {
                        out << "...";
                        break;
                    } else {
                        done_final_op = true;
                    }
                }

            } else {  // soft-clips
                if (k == 0) {
                    if (pos - p > max) {
                        i = l;
                        continue;
                    } else {
                        started = true;
                    }
                }
                int n = 0;
                int stop = l;
                if (l > max) {
                    if (k == 0) {
                        n = (int)l - max;
                        out << "...";
                    } else {
                        stop = max;
                    }
                }
                i += n;
                for (; n < stop; ++n) {  // soft-clips
                    if (!show_mod) {
                        uint8_t base = bam_seqi(ptr_seq, i);
                        switch (basemap[base]) {
                            case 65 :
                                out << termcolor::green << "A" << termcolor::reset;
                                break;
                            case 67 :
                                out << termcolor::blue << "C" << termcolor::reset;
                                break;
                            case 71 :
                                out << termcolor::yellow << "G" << termcolor::reset;
                                break;
                            case 78 :
                                out << termcolor::grey << "N" << termcolor::reset;
                                break;
                            case 84 :
                                out << termcolor::red << "T" << termcolor::reset;
                                break;
                        }
                    } else {
                        if (mod_it != mod_end && i == mod_it->index) {
                            for (int j=0; j < mod_it->n_mods; ++j) {
                                if (mod_it->mods[j] == *target_mod) {
                                    if (*target_mod == 'm') {
                                        out << termcolor::on_yellow << termcolor::grey;
                                    } else if (*target_mod == 'h') {
                                        out << termcolor::on_green << termcolor::grey;
                                    }
                                    out << "S" << termcolor::reset;
                                }
                            }
                            ++mod_it;
                        } else {
                            out << "_";
                        }
                    }
                    i += 1;
                }
                if (l > max && k > 0) {
                    out << "...";
                }
            }
        }
    }

    // Writes styled text, changing the terminal colour only when the style changes
    struct SeqWriter {
        enum Style { PLAIN, BASE_A, BASE_C, BASE_G, BASE_T, BASE_N, INSERTION, DELETION };
        std::ostream& out;
        int style = PLAIN;
        bool highlight = false;
        bool dim = false;  // low base quality

        static Style baseStyle(char base) {
            switch (base) {
                case 'A': return BASE_A;
                case 'C': return BASE_C;
                case 'G': return BASE_G;
                case 'T': return BASE_T;
                default: return BASE_N;
            }
        }
        void set(int newStyle, bool newHighlight = false, bool newDim = false) {
            if (newStyle == style && newHighlight == highlight && newDim == dim) return;
            out << termcolor::reset;
            if (newDim) out << termcolor::dark;
            if (newHighlight) out << termcolor::reverse;
            switch (newStyle) {
                case BASE_A: out << termcolor::green; break;
                case BASE_C: out << termcolor::blue; break;
                case BASE_G: out << termcolor::yellow; break;
                case BASE_T: out << termcolor::red; break;
                case BASE_N: out << termcolor::grey; break;
                case INSERTION: out << termcolor::magenta; break;
                case DELETION: out << termcolor::red; break;
                default: break;
            }
            style = newStyle;
            highlight = newHighlight;
            dim = newDim;
        }
        void finish() { set(PLAIN); }
    };

    // Longest insertion near the clicked position, for showing in full
    struct SeqWindowInsertion {
        int length = 0;
        int queryStart = 0;
    };

    /* The read's sequence around the clicked reference position 'pos': leftFlank reference
     * columns before it and rightFlank after, with the clicked base highlighted.
     *   matches       plain
     *   mismatches    coloured
     *   insertions    [5:ACGTA], or [1200:ACGTACGTAC...ACGTACGTAC] when longer than maxInsertion
     *   deletions     dashes, or ---1200bp--- when long
     *   soft-clips    coloured by base
     *   low quality   bases under Q10 are dimmed
     * Soft-clips are laid out past the ends of the alignment, as they are drawn in the plot.
     * Returns the insertion closest to pos that was shortened, if any. */
    static SeqWindowInsertion printSeqWindow(std::vector<Segs::Align>::iterator r, const char *refSeq, int refStart, int refEnd,
                                             std::ostream& out, int pos, int leftFlank, int rightFlank, int maxInsertion,
                                             std::vector<int> *insPositions = nullptr) {
        SeqWindowInsertion nearest;
        const bam1_t *b = r->delegate;
        const int l_seq = (int)b->core.l_qseq;
        if (l_seq == 0) {
            out << "*";
            return nearest;
        }
        const uint32_t n_cigar = b->core.n_cigar;
        const uint32_t *cigar = bam_get_cigar(b);
        const uint8_t *seq = bam_get_seq(b);
        auto baseAt = [&](int i) -> char { return (i >= 0 && i < l_seq) ? basemap[bam_seqi(seq, i)] : 'N'; };
        const uint8_t *qual = bam_get_qual(b);
        const bool hasQual = qual[0] != 0xff;
        auto lowQual = [&](int i) -> bool { return hasQual && i >= 0 && i < l_seq && qual[i] < 10; };

        // Where the read starts and ends on the reference once its soft-clips are laid out
        int layoutStart = (int)b->core.pos, layoutEnd = (int)b->core.pos;
        for (uint32_t k = 0; k < n_cigar; ++k) {
            const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
            if (op == BAM_CSOFT_CLIP) {
                if (layoutEnd == (int)b->core.pos && layoutStart == (int)b->core.pos) layoutStart -= l;
                else layoutEnd += l;
            } else if (bam_cigar_type(op) & 2) {
                layoutEnd += l;
            }
        }
        // Keep the window on the read when the click is at or beyond one end
        pos = std::clamp(pos, layoutStart, std::max(layoutStart, layoutEnd - 1));
        // A long deletion or skip is written as one short token, so it does not use up the
        // flanks: the window is widened by its length and sequence shows on both sides of it.
        const int longGap = 12;
        std::vector<std::pair<int, int>> gaps;  // reference start and end of each long gap
        {
            int g = (int)b->core.pos;
            for (uint32_t k = 0; k < n_cigar; ++k) {
                const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
                if ((op == BAM_CDEL || op == BAM_CREF_SKIP) && l > longGap) gaps.emplace_back(g, g + l);
                if (bam_cigar_type(op) & 2) g += l;
            }
        }
        int leftEdge = pos, rightEdge = pos + 1;
        for (const auto &gap : gaps) {  // clicked inside a gap: flank the whole gap
            if (pos >= gap.first && pos < gap.second) { leftEdge = gap.first; rightEdge = gap.second; }
        }
        int winStart = leftEdge - leftFlank, winEnd = rightEdge + rightFlank;  // half open
        for (const auto &gap : gaps) {
            if (gap.first >= rightEdge && gap.first < winEnd) winEnd += gap.second - gap.first;
        }
        for (auto gap = gaps.rbegin(); gap != gaps.rend(); ++gap) {
            if (gap->second <= leftEdge && gap->second > winStart) winStart -= gap->second - gap->first;
        }

        SeqWriter w{out};
        if (winStart > layoutStart) out << "...";
        int p = layoutStart;  // reference column, including soft-clip columns
        int i = 0;            // query index
        int nearestDistance = INT_MAX;
        for (uint32_t k = 0; k < n_cigar; ++k) {
            const int op = (int)(cigar[k] & BAM_CIGAR_MASK), l = (int)(cigar[k] >> BAM_CIGAR_SHIFT);
            if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
            if (p >= winEnd) break;
            if (op == BAM_CINS) {
                if (p >= winStart && p <= winEnd) {
                    if (insPositions) insPositions->push_back(p);  // reference position of each [n:...] token
                    w.set(SeqWriter::INSERTION);
                    out << "[" << l << ":";
                    const bool shortened = l > maxInsertion;
                    const int edge = shortened ? std::max(1, maxInsertion / 3) : l;
                    for (int n = 0; n < l; ++n) {
                        if (shortened && n == edge) {
                            w.set(SeqWriter::INSERTION);
                            out << "...";
                            n = l - edge;
                        }
                        const char base = baseAt(i + n);
                        w.set(SeqWriter::baseStyle(base), false, lowQual(i + n));
                        out << base;
                    }
                    w.set(SeqWriter::INSERTION);
                    out << "]";
                    if (shortened && std::abs(p - pos) < nearestDistance) {
                        nearestDistance = std::abs(p - pos);
                        nearest.length = l;
                        nearest.queryStart = i;
                    }
                }
                i += l;
                continue;
            }
            const int from = std::max(p, winStart), to = std::min(p + l, winEnd);
            if (from < to) {
                if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                    const char gap = op == BAM_CDEL ? '-' : '~';
                    const bool clicked = pos >= p && pos < p + l;
                    if (l <= longGap) {
                        for (int c = from; c < to; ++c) {
                            w.set(SeqWriter::DELETION, c == pos);
                            out << gap;
                        }
                    } else {  // one token, whatever part of it falls in the window
                        w.set(SeqWriter::DELETION, clicked);
                        out << gap << gap << gap << l << "bp" << gap << gap << gap;
                    }
                } else if (op == BAM_CSOFT_CLIP) {
                    for (int c = from; c < to; ++c) {
                        const char base = baseAt(i + (c - p));
                        w.set(SeqWriter::baseStyle(base), c == pos, lowQual(i + (c - p)));
                        out << base;
                    }
                } else {  // M, =, X
                    for (int c = from; c < to; ++c) {
                        const char base = baseAt(i + (c - p));
                        bool mismatch = op == BAM_CDIFF;
                        if (op == BAM_CMATCH && refSeq != nullptr && c >= refStart && c < refEnd) {
                            mismatch = std::toupper((unsigned char)refSeq[c - refStart]) != base;
                        }
                        w.set(mismatch ? SeqWriter::baseStyle(base) : SeqWriter::PLAIN, c == pos, lowQual(i + (c - p)));
                        out << base;
                    }
                }
            }
            p += l;
            if (bam_cigar_type(op) & 1) i += l;
        }
        w.finish();
        if (winEnd < layoutEnd) out << "...";
        return nearest;
    }

    void read2sam(std::vector<Segs::Align>::iterator r, const sam_hdr_t* hdr, std::string &sam, bool low_mem, std::ostream& out) {
        kstring_t kstr = {0, 0, nullptr};
        int res = sam_format1(hdr, r->delegate, &kstr);
        if (res < 0) {
            out << termcolor::red << "Error:" << termcolor::reset << " failed to parse alignment record\n";
        }
        sam = kstr.s;
        ks_free(&kstr);
        return;
    }

    void printRead(std::vector<Segs::Align>::iterator r, const sam_hdr_t* hdr, std::string &sam, const char *refSeq, int refStart, int refEnd, bool low_mem, std::ostream& out, int pos, int indel_length, bool show_mod, std::vector<int> *seqInsPositions) {
        const char *rname = sam_hdr_tid2name(hdr, r->delegate->core.tid);
        const char *rnext = sam_hdr_tid2name(hdr, r->delegate->core.mtid);

        int term_width = std::max(Utils::get_terminal_width() - 9, 50);

        out << std::endl << std::endl;
        out << termcolor::bold << "qname    " << termcolor::reset << bam_get_qname(r->delegate) << std::endl;
        out << termcolor::bold << "span     " << termcolor::reset << (rname ? rname : "*") << ":" << r->pos << "-" << r->reference_end << std::endl;
        if (rnext) {
            out << termcolor::bold << "mate     " << termcolor::reset << rnext << ":" << r->delegate->core.mpos << std::endl;
        }
        out << termcolor::bold << "flag     " << termcolor::reset << r->delegate->core.flag << std::endl;
        out << termcolor::bold << "mapq     " << termcolor::reset << (int)r->delegate->core.qual << std::endl;
        out << termcolor::bold << "len      " << termcolor::reset << (int)r->delegate->core.l_qseq << std::endl;
        out << termcolor::bold << "cigar    " << termcolor::reset; printCigar(r, out); out << std::endl;
        // The sequence around the clicked position; the read popup wraps it over several lines
        out << termcolor::bold << "seq      " << termcolor::reset;
        const SeqWindowInsertion insertion = printSeqWindow(r, refSeq, refStart, refEnd, out, pos, 100, 200, 30, seqInsPositions);
        out << std::endl;
        if (insertion.length > 0) {  // a long insertion by the click, in full
            const int maxShown = 20000;
            out << termcolor::bold << "ins      " << termcolor::reset << insertion.length << " bp  ";
            SeqWriter w{out};
            const uint8_t *seq = bam_get_seq(r->delegate);
            const uint8_t *qual = bam_get_qual(r->delegate);
            const bool hasQual = qual[0] != 0xff;
            const int shown = std::min(insertion.length, maxShown);
            for (int n = 0; n < shown; ++n) {
                const char base = basemap[bam_seqi(seq, insertion.queryStart + n)];
                w.set(SeqWriter::baseStyle(base), false, hasQual && qual[insertion.queryStart + n] < 10);
                out << base;
            }
            w.finish();
            if (shown < insertion.length) out << "...";
            out << std::endl;
        }
        out << std::endl;

        if (show_mod) {
            std::unordered_set<char> mods;  // make a list of mods in this read
            for (const auto& m : r->any_mods) {
                for (int n=0; n < m.n_mods; ++n) {
                    mods.insert(m.mods[n]);
                }
            }
            for (const auto& mod_type : mods) {

                out << termcolor::bold << "mod '" << mod_type << "'  " << termcolor::reset; printSeq(r, refSeq, refStart, refEnd, term_width, out, pos, indel_length, true, &mod_type); out << std::endl << std::endl;
            }
//
        }
        read2sam(r, hdr, sam, low_mem, out);
    }

    void printSelectedSam(std::string &sam, std::ostream& out) {
        out << std::endl << sam << std::endl << std::endl;
    }

    void printKeyFromValue(int v, std::ostream& out) {
        std::unordered_map<std::string, int> key_table;
        Keys::getKeyTable(key_table);
        for (auto &p: key_table) {
            if (p.second == v) {
                out << p.first;
                break;
            }
        }
    }

    void printRefSeq(Utils::Region *region, float x, float xOffset, float xScaling, std::ostream& out) {
        if (region == nullptr) {
            return;
        }
        float min_x = xOffset;
        float max_x = xScaling * ((float)(region->end - region->start)) + min_x;
        int size = region->end - region->start;

        if (region->end - region->start > region->refSeqLen) {
            if (region->end < region->chromLen) {
                return;  // refseq not fully loaded from region. user needs to zoom in to fetch refseq
            }
        }
        if (x > min_x && x < max_x && size <= 20000) {
            const char *s = region->refSeq;
            if (s == nullptr) {
                return;
            }
            out << "\n\n>" << region->chrom << ":" << region->start << "-" << region->end << "\n";
            const char* end = s + region->refSeqLen;
            while (s < end) {
                switch ((unsigned int)*s) {
                    case 65: out << termcolor::green << "a"; break;
                    case 67: out << termcolor::blue << "c"; break;
                    case 71: out << termcolor::yellow << "g"; break;
                    case 78: out << termcolor::bright_grey << "n"; break;
                    case 84: out << termcolor::red << "t"; break;
                    case 97: out << termcolor::green << "A"; break;
                    case 99: out << termcolor::blue << "C"; break;
                    case 103: out << termcolor::yellow << "G"; break;
                    case 110: out << termcolor::bright_grey << "N"; break;
                    case 116: out << termcolor::red << "T"; break;
                    default: out << "?"; break;
                }
                ++s;
            }
            out << termcolor::reset << std::endl << std::endl;
            return;
        }
    }

    std::string intToStringCommas(int pos) {
        auto s = std::to_string(pos + 1);
        int n = (int)s.length() - 3;
        int end = (pos + 1 >= 0) ? 0 : 1;
        while (n > end) {
            s.insert(n, ",");
            n -= 3;
        }
        return s;
    }

	void printCoverage(int pos, Segs::ReadCollection &cl, std::ostream& out, std::string* summary) {
        int mA = 0, mT = 0, mC = 0, mG = 0, mN = 0;
        // The queue is start-sorted. Include every read starting at or before the
        // clicked position, even when the click is beyond the last read's start.
        auto end = std::upper_bound(cl.readQueue.begin(), cl.readQueue.end(), pos,
            [](int position, const Segs::Align& a) { return position < (int)a.pos; });
        for (auto it = cl.readQueue.begin(); it != end; ++it) {
            const auto& align = *it;
            if (!align.delegate || align.y == -2 || pos < (int)align.pos ||
                pos >= (int)align.reference_end) continue;
            const bam1_t* record = align.delegate;
            const auto* cigar = bam_get_cigar(record);
            const auto* sequence = bam_get_seq(record);
            int referencePos = align.pos;
            int queryPos = 0;
            // Only the CIGAR operation containing this position needs a base
            // lookup; neither a reference fetch nor a whole-read scan is needed.
            for (uint32_t k = 0; k < record->core.n_cigar; ++k) {
                const int op = bam_cigar_op(cigar[k]);
                const int length = bam_cigar_oplen(cigar[k]);
                const int consumes = bam_cigar_type(op);
                if ((consumes & 2) && pos < referencePos + length) {
                    if (consumes & 1) {
                        const int index = queryPos + pos - referencePos;
                        if (index >= 0 && index < record->core.l_qseq) {
                            switch (bam_seqi(sequence, index)) {
                                case 1: ++mA; break;
                                case 2: ++mC; break;
                                case 4: ++mG; break;
                                case 8: ++mT; break;
                                default: ++mN; break;
                            }
                        }
                    }
                    break;
                }
                if (consumes & 1) queryPos += length;
                if (consumes & 2) referencePos += length;
            }
        }
		int totCov = mA + mT + mC + mG + mN;

        // These are total base counts, independent of the drawing mismatch cache.
        if (summary != nullptr) {
            *summary = "Coverage\tPosition\t" + cl.region->chrom + ":" + intToStringCommas(pos)
                     + "\tDepth\t" + std::to_string(totCov)
                     + "\tA\t" + std::to_string(mA)
                     + "\tC\t" + std::to_string(mC)
                     + "\tG\t" + std::to_string(mG)
                     + "\tT\t" + std::to_string(mT);
        }

        // Popup capture must be complete regardless of terminal width.
        int term_space = summary ? std::numeric_limits<int>::max() : Utils::get_terminal_width();
        std::string line = "Coverage    " + std::to_string(totCov);
        if (term_space < (int)line.size()) return;
        out << termcolor::bold << "\rCoverage    " << termcolor::reset << totCov << "    ";
        term_space -= (int)line.size();
        line = "  A:" + std::to_string(mA) + "  T:" + std::to_string(mT) +
               "  C:" + std::to_string(mC) + "  G:" + std::to_string(mG);
        if (term_space < (int)line.size()) {
            out << std::flush;
            return;
        }
        term_space -= (int)line.size();

		if (mA > 0 || mT > 0 || mC > 0 || mG > 0) {
			if (mA) {
				out << termcolor::green << "  A" << termcolor::reset << ":" << mA;
			}
			if (mT) {
				out << termcolor::red << "  T" << termcolor::reset << ":"<< mT;
			}
			if (mC) {
				out << termcolor::blue << "  C" << termcolor::reset << ":" << mC;
			}
			if (mG) {
				out << termcolor::yellow << "  G" << termcolor::reset << ":" << mG;
			}
		}
        line.clear();
        std::string s = intToStringCommas(pos);
        line = "    Pos  " + s;
        if (term_space < (int)line.size()) {
            out << std::flush;
            return;
        }
        out << termcolor::bold << "    Pos  " << termcolor::reset << s;
		out << std::flush;
	}

	void printTrack(float x, HGW::GwTrack &track, Utils::Region *rgn, bool mouseOver, int targetLevel, int trackIdx, std::string &target_name, int *target_pos, std::ostream& out) {
        if (rgn == nullptr) {
            return;
        }
		int target = (int)((float)(rgn->end - rgn->start) * x) + rgn->start;
        int jitter = (rgn->end - rgn->start) * 0.025;
		std::filesystem::path p = track.path;
        bool isGFF = (track.kind == HGW::FType::GFF3_NOI || track.kind == HGW::FType::GFF3_IDX || track.kind == HGW::FType::GTF_NOI || track.kind == HGW::FType::GTF_IDX );
        if (trackIdx >= (int)rgn->featuresInView.size()) {
            return;
        }
        bool same_pos, same_name = false;
        for (auto &b : rgn->featuresInView.at(trackIdx)) {
            if (b.start - jitter <= target && b.end + jitter >= target && b.level == targetLevel) {
                clearLine(out);
                if (target_name == b.name) {
                    same_name = true;
                } else {
                    target_name = b.start;
                }
                if (*target_pos == b.start) {
                    same_pos = true;
                } else {
                    *target_pos = b.start;
                }

                out << "\r" << termcolor::bold << p.filename().string() << termcolor::reset << "    " << \
                    termcolor::cyan << b.chrom << ":" << b.start << "-" << b.end << termcolor::reset;

                if (!b.parent.empty()) {
                    out << termcolor::bold << "    Parent  " << termcolor::reset << b.parent;
                } else if (!b.name.empty()) {
                    out << termcolor::bold << "    ID  " << termcolor::reset << b.name;
                    target_name = b.name;
                }
                if (!b.vartype.empty()) {
                    out << termcolor::bold << "    Type  " << termcolor::reset << b.vartype;
                }
                out << std::flush;

                if (same_name && same_pos && !mouseOver && !b.line.empty()) {
                    out << "\n" << b.line << std::endl;
                    return;
                }

                if (!mouseOver) {
                    out << std::endl;
                    std::vector<std::string> &parts = b.parts;
                    if (isGFF) {
                        int i = 0; int j = 0;
                        while (i < (int)parts.size()) {
                            for (j = i; j < (int)parts.size(); ++j ) {
                                if (parts[j] == "\n") {
                                    int start = std::stoi(parts[i + 3]);
                                    int end = std::stoi(parts[i + 4]);
                                    if (start <= target && end >= target) {
                                        bool first = true;
                                        assert (j >=9);
                                        for (int k=j-9; k <= j; ++k) {
                                            if (first) { out << parts[k]; first = false;}
                                            else { out << "\t" << parts[k]; }
                                        }
                                    }
                                    break;
                                }
                            }
                            i = j + 1;
                        }

                    } else if (track.kind == HGW::FType::BIGBED && !b.line.empty()) {
                        out << b.line;  // full BED record (parts lacks chrom/start/end)
                    } else {
                        bool first = true;
                        for (auto &p: parts) {
                            if (first) { out << p; first = false; }
                            else { out << "\t" << p; }
                        }
                    }
                    out << std::endl;
                } else {
                    break;
                }
            }
        }

        if (!mouseOver) {
            out << std::endl;
        }
	}

    void printVariantFileInfo(Utils::Label *label, int index, std::ostream& out) {
        if (label->pos < 0) {
            return;
        }
        Term::clearLine(out);
        std::string v = "\rPos     ";

        int term_space = Utils::get_terminal_width();
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        if (label->pos != -1) {
            v = label->chrom + ":" + std::to_string(label->pos);
            if (term_space < (int)v.size()) {
                out << std::flush; return;
            }
            out << v;
            term_space -= (int)v.size();
        }
        v = "    ID  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        v = label->variantId;
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << v;
        term_space -= (int)v.size();

        v = "    Type  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        if (!label->vartype.empty()) {
            v = label->vartype;
            if (term_space < (int)v.size()) {
                out << std::flush; return;
            }
            out << v;
            term_space -= (int)v.size();
        }

        v = "    Index  ";
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << termcolor::bold << v << termcolor::reset;
        term_space -= (int)v.size();

        v = std::to_string(index);
        if (term_space < (int)v.size()) {
            out << std::flush; return;
        }
        out << v;
        term_space -= (int)v.size();
        out << std::flush;
        // The label's comment is not printed: it can be long and overruns the line
    }

    int check_url(const char *url) {
# if !defined(__EMSCRIPTEN__)
        CURL *curl;
        CURLcode response;
        curl = curl_easy_init();
        if (!curl) {
            return 0;
        }
        curl_easy_setopt(curl, CURLOPT_URL, url);
        curl_easy_setopt(curl, CURLOPT_NOBODY, 1);
        response = curl_easy_perform(curl);
        curl_easy_cleanup(curl);
        return (response == CURLE_OK) ? 1 : 0;
#else
        return 1;
#endif
    }

    void replaceRegionInLink(std::regex &chrom_pattern, std::regex &start_pattern, std::regex &end_pattern, std::string &link, std::string &chrom, int start, int end) {
        link = std::regex_replace(link, chrom_pattern, chrom);
        link = std::regex_replace(link, start_pattern, std::to_string(start));
        link = std::regex_replace(link, end_pattern, std::to_string(end));
    }

    int checkAndPrintRegionLink(std::string &link, const char *info, std::ostream& out) {
        if (check_url(link.c_str())) {
            out << termcolor::green << "\n" << info << "\n" << termcolor::reset;
            out << link << std::endl;
            return 1;
        }
        return 0;
    }

    void printOnlineLinks(std::vector<HGW::GwTrack> &tracks, Utils::Region &rgn, std::string &genome_tag, std::ostream& out) {
        if (genome_tag.empty()) {
            out << termcolor::red << "Error:" << termcolor::reset
                      << " a 'genome_tag' must be provided for the current reference genome e.g. hg19 or hs1"
                      << std::endl;
            return;
        }
        out << "\nFetching online resources for genome: " << termcolor::bold << genome_tag << termcolor::reset
                  << std::endl;

        std::string chrom = rgn.chrom;
        std::string chrom_no_chr = chrom;
        if (Utils::startsWith(chrom_no_chr, "chr")) {
            chrom_no_chr.erase(0, 3);
        }
        std::string link;

        std::regex genome_pattern("GENOME");
        std::regex chrom_pattern("CHROM");
        std::regex start_pattern("START");
        std::regex end_pattern("END");

        bool is_hg19 = (genome_tag == "grch37" || Utils::startsWith(genome_tag, "GRCh37") || genome_tag == "hg19");
        bool is_hg38 = (genome_tag == "grch38" || Utils::startsWith(genome_tag, "GRCh38") || genome_tag == "hg38");
        bool is_t2t = (Utils::startsWith(genome_tag, "t2t") || Utils::startsWith(genome_tag, "T2T") ||
                       Utils::startsWith(genome_tag, "chm13v2") || genome_tag == "hs1");
        int p = 0;
        // Ucsc, Decipher, Gnomad, ensemble, ncbi
        if (is_hg19) {
            link = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg19&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791027784_UAbj7DxAIuZZsoF0z5BQmYQgoS6j";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser GRCh37", out);

            link = "https://www.deciphergenomics.org/browser#q/grch37:CHROM:START-END/location/CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "DECIPHER Genome Browser GRCh37", out);

            link = "https://gnomad.broadinstitute.org/region/CHROM-START-END?dataset=gnomad_r2_1";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Gnomad Genome Browser v2.1", out);

            link = "http://grch37.ensembl.org/Homo_sapiens/Location/View?r=CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser GRCh37", out);

            link = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_000001405.40";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser GRCh37", out);

        } else if (is_hg38) {
            link  = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791027784_UAbj7DxAIuZZsoF0z5BQmYQgoS6j";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser GRCh38", out);

            link = "https://www.deciphergenomics.org/browser#q/CHROM:START-END/location/CHROM:START-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "DECIPHER Genome Browser GRCh38", out);

            link = "https://gnomad.broadinstitute.org/region/CHROM-START-END?dataset=gnomad_sv_r4";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Gnomad Genome Browser v4", out);

            link = "http://www.ensembl.org/Homo_sapiens/Location/View?r=CHROM%3ASTART-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser GRCh38", out);

            link = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_000001405.40";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser GRCh38", out);

        } else if (is_t2t) {
            link  = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hub_3267197_GCA_009914755.4&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=1791153048_ztJI6SNAA8eGqv01Z11jfkDfa76v";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "UCSC Genome Browser T2T v2.0", out);

            link = "https://rapid.ensembl.org/Homo_sapiens_GCA_009914755.4/Location/View?r=CHROM%3ASTART-END";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom_no_chr, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "Ensemble Genome Browser T2T v2.0", out);

            link  = "https://www.ncbi.nlm.nih.gov/genome/gdv/browser/genome/?chr=CHROM&from=START&to=END&id=GCF_009914755.1";
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, "NCBI Genome Browser T2T v2.0", out);
        } else {
            link  = "https://genome-euro.ucsc.edu/cgi-bin/hgTracks?db=GENOME&lastVirtModeType=default&lastVirtModeExtraState=&virtModeType=default&virtMode=0&nonVirtPosition=&position=CHROM%3ASTART%2DEND&hgsid=308573407_B0yK8LZQyOQXcYLjPy7a3u2IW7an";
            link = std::regex_replace(link, genome_pattern, genome_tag);
            replaceRegionInLink(chrom_pattern, start_pattern, end_pattern, link, chrom, rgn.start, rgn.end);
            p += checkAndPrintRegionLink(link, genome_tag.c_str(), out);
        }
        if (!p) {
            out << "Could not find find any valid links, invalid genome_tag? Should be e.g. hg19 or mm39 etc\n";
        } else {
            out << std::endl;
        }
    }

    void updateRefGenomeSeq(Utils::Region *region, float xW, float xOffset, float xScaling, std::ostream& out) {
        if (region->refSeqLen == 0) {
            return;
        }

        if ((region->end - region->start) < region->refSeqLen) {
            if (region->end < region->chromLen) {
                return;  // refseq not fully loaded from region. user needs to zoom in to fetch refseq
            }
        }

        float min_x = xOffset;
        float max_x = xScaling * ((float)(region->end - region->start)) + min_x;
        if (xW > min_x && xW < max_x) {
            int pos = (int) (((xW - (float)xOffset) / xScaling) + (float)region->start);
            int chars =  Utils::get_terminal_width() - 11;
            if (chars <= 0) {
                return;
            }
            int i = chars / 2;
            int startIdx = pos - region->start - i;
            if (startIdx < 0) {
                i += startIdx;
                startIdx = 0;
            }
            if (startIdx > region->end - region->start) {
                return;  // something went wrong
            }
            if (region->refSeq == nullptr || startIdx >= region->refSeqLen) {
                return;
            }
            const char * s = &region->refSeq[startIdx];
            Term::clearLine(out);
            out << termcolor::bold << "\rRef       " << termcolor::reset ;
            int l = 0;
            const char* end = region->refSeq + region->refSeqLen;
            while (s < end && l < chars) {
                switch ((unsigned int)*s) { // this is a bit of mess, but gets the job done
                    case 65: ((l == i) ? (out << termcolor::underline << termcolor::green << "a" << termcolor::reset) : (out << termcolor::green << "a") ); break;
                    case 67: ((l == i) ? (out << termcolor::underline << termcolor::blue << "c" << termcolor::reset) : (out << termcolor::blue << "c") ); break;
                    case 71: ((l == i) ? (out << termcolor::underline << termcolor::yellow << "g" << termcolor::reset) : (out << termcolor::yellow << "g") ); break;
                    case 78: ((l == i) ? (out << termcolor::underline << termcolor::bright_grey << "n" << termcolor::reset) : (out << termcolor::bright_grey << "n") ); break;
                    case 84: ((l == i) ? (out << termcolor::underline << termcolor::red << "t" << termcolor::reset) : (out << termcolor::red << "t") ); break;
                    case 97: ((l == i) ? (out << termcolor::underline << termcolor::green << "A" << termcolor::reset) : (out << termcolor::green << "A") ); break;
                    case 99: ((l == i) ? (out << termcolor::underline << termcolor::blue << "C" << termcolor::reset) : (out << termcolor::blue << "C") ); break;
                    case 103: ((l == i) ? (out << termcolor::underline << termcolor::yellow << "G" << termcolor::reset) : (out << termcolor::yellow << "G") ); break;
                    case 110: ((l == i) ? (out << termcolor::underline << termcolor::bright_grey << "N" << termcolor::reset) : (out << termcolor::bright_grey << "N") ); break;
                    case 116: ((l == i) ? (out << termcolor::underline << termcolor::red << "T" << termcolor::reset) : (out << termcolor::red << "T") ); break;
                    default: out << "?"; break;
                }
                ++s;
                l += 1;
            }
            out << termcolor::reset << std::flush;
            return;
        }
    }

#if !defined(__EMSCRIPTEN__)

    size_t WriteCallback(void* contents, size_t size, size_t nmemb, void* userp) {
        ((std::string*)userp)->append((char*)contents, size * nmemb);
        return size * nmemb;
    }

    std::string getLatestVersion() {
        CURL* curl;
        CURLcode res;
        std::string readBuffer;

        curl = curl_easy_init();
        if (curl) {
            struct curl_slist* headers = nullptr;
            headers = curl_slist_append(headers, "User-Agent: gw-app");

            curl_easy_setopt(curl, CURLOPT_URL, "https://api.github.com/repos/kcleal/gw/tags");
            curl_easy_setopt(curl, CURLOPT_HTTPHEADER, headers);
            curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, WriteCallback);
            curl_easy_setopt(curl, CURLOPT_WRITEDATA, &readBuffer);
            res = curl_easy_perform(curl);
            curl_easy_cleanup(curl);
            curl_slist_free_all(headers);

            if (res == CURLE_OK) {
                // Simple JSON parsing to find the latest version
                size_t pos = readBuffer.find("\"name\"");
                if (pos != std::string::npos) {
                    size_t start = readBuffer.find("\"", pos + 7);
                    if (start == std::string::npos) {
                        return "";
                    }
                    start += 1;
                    size_t end = readBuffer.find("\"", start);
                    if (end == std::string::npos || end <= start) {
                        return "";
                    }
                    return readBuffer.substr(start, end - start);
                }
            }
        }
        return "";
    }

    void checkVersion() {
        std::string latestVersion = getLatestVersion();
        if (!latestVersion.empty()) {
            // "v1.2.6" or "2.0.0" -> {major, minor, patch}; trailing text such as "beta" is ignored
            auto parse = [](std::string v, std::array<int, 3>& out) {
                if (!v.empty() && (v[0] == 'v' || v[0] == 'V')) v.erase(0, 1);
                std::vector<std::string> parts = Utils::split(v, '.');
                if (parts.size() < 3) return false;
                for (int i = 0; i < 3; ++i) {
                    if (parts[i].empty() || !std::isdigit((unsigned char)parts[i][0])) return false;
                    out[i] = std::atoi(parts[i].c_str());
                }
                return true;
            };
            std::array<int, 3> latest{}, current{};
            if (parse(latestVersion, latest) && parse(GW_VERSION, current) && latest > current) {
                std::cout << "\nA new update is available: https://github.com/kcleal/gw/releases/tag/" << latestVersion << std::endl;
            }
        }
    }

    void startVersionCheck() {
        std::thread versionCheckThread(checkVersion);
        versionCheckThread.detach(); // Detach the thread to run independently
    }
#endif

}
