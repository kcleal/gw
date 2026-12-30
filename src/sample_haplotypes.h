// sample_haplotypes.h
// The two haplotypes of a sample over a region, from its reads, and which of their variants the
// assemblies of a pangenome have.
//
//   reads -> what each differs in from the reference (readOf)
//         -> sites: differences several reads share, soft-clipped breakpoints among them
//         -> two haplotypes: by HP tag where the reads have one; else by which differences come
//            together on a read or its mate and, where no read links two, on the assemblies
//         -> each variant looked for in each assembly by sequence: the assembly's own bases there
//            are aligned to the haplotype's, so it does not matter how either was written down
//
// No UI and no globals: made to run on a worker thread. The Pangenome window draws the result.
#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "htslib/sam.h"
#include "pangenome.h"

namespace SampleHaplotypes {

    constexpr int mostHaps = 8;  // haplotypes a sample can be taken to have

    // A difference from the reference. kind: 'S' a base, 'I' inserted bases before pos, 'D' len
    // bases from pos missing
    struct Diff {
        int pos{0}, len{0};
        char kind{'S'};
        bool low{false};      // of too low a base quality to count for or against
        std::string seq;
    };

    struct Read {
        std::string qname;
        int start{0}, end{0};  // aligned, on the reference
        int hp{0};             // HP tag, 1 to mostHaps, 0 none
        bool reverse{false};
        bool poor{false};      // could as well be from elsewhere: only its bases are used
        bool weak{false};      // a short read placed with some doubt: not asked about single bases
        std::vector<Diff> diffs;       // in order of position
        std::string bases;             // all of it, of a short read
        std::string clipL, clipR;      // soft-clipped bases, those nearest the aligned part
        int fromL{-1}, toR{-1};        // where on this chromosome the read goes on past each end (SA), -1 unknown
        std::string elseL, elseR;      // the same on another chromosome or strand, as text
        uint64_t mark{0};              // for the caller
    };

    // ref holds the reference from refLo. Differences in [lo, hi) are taken. False: a read that
    // is not used (secondary, duplicate, failed)
    bool used(const bam1_t* rec);  // whether it is one of those that are
    bool readOf(const bam1_t* rec, const std::string& ref, int refLo, int lo, int hi, const char* chrom, Read& out);

    enum Has : uint8_t { No = 0, Same = 1, Like = 2, NoData = 3 };

    // Why one that no assembly has may not be in the sample either: short reads in a repeat whose
    // length differs between assemblies, few short reads, or a small indel only some reads have
    enum class Doubt : uint8_t { None, Repeat, Few, Uneven };

    struct Variant {
        int pos{0}, len{0};    // len 0 for an insertion whose size the reads do not show
        char kind{'S'};        // as Diff, and 'B': a breakpoint that could not be worked out
        std::string seq;
        std::string note;      // of a breakpoint: where the reads go on to
        // Of an insertion of the bases beside it, the copy on the reference; of a breakpoint whose
        // reads go on reversed on this chromosome, from the one end to the other. Else both -1
        int spanLo{-1}, spanHi{-1};
        bool duplication() const { return kind == 'I' && spanLo >= 0; }
        bool inversion() const { return kind == 'B' && spanLo >= 0; }
        int n{0}, of{0};       // of the haplotype's reads across it, those that have it
        int site{0};           // into Result::sites
        bool both{false};      // every other haplotype has it too
        bool loose{false};     // neither reads nor assemblies say which haplotype it is on
        std::vector<uint8_t> has;  // per assembly, a Has
        int same{0}, like{0}, called{0};
        int likeLen{0};        // the size of the most alike of those like it
        int graphLen{0};       // where len is 0: its size in the assemblies that have it
        Doubt doubt{Doubt::None};  // only of one that no assembly has
        bool rare() const { return same > 0 && same * 20 < called; }
        bool missing() const { return called > 0 && same == 0 && doubt == Doubt::None; }
    };

    // The reads across a site: which have the variant
    struct Site {
        int pos{0}, len{0};
        char kind{'S'};
        std::string seq, note;
        int lo{0}, hi{0};                   // where the same change could as well be written
        std::string left, right;            // an insertion read from its two ends only
        std::vector<std::pair<int, int8_t>> obs;  // fragment, and 1 has it, 0 does not
        int n{0}, of{0};
        int copies{0};                      // where told by how often its bases are read, and not by
                                            // single reads: on one haplotype or on both
    };

    // A gap that no reads cross, so that which side goes with which is by the assemblies: known,
    // where they make one way round likelier by enough (odds, a log ratio)
    // rows: those it is in, a bit each, where there are more than two; 0 all
    struct Join { int from{0}, to{0}; bool known{false}; float odds{0}; uint32_t rows{0}; };

    // Something an assembly has and neither the variant list of a haplotype nor its reads do
    struct Extra {
        // What it is there: refLen bases of the reference (ref) for len others (alt), the bases kept
        // where they are few. have: the assemblies with it, of those called. more: further bases
        // beside it that differ. reads: the haplotype's, across it. Not named: only bases that
        // differ once the two are aligned, which in a repeat need not be variants of the file
        struct Change { int pos{0}, refLen{0}, len{0}; std::string ref, alt; int have{0}, called{0}, more{0}, reads{0}; bool named{true}; };
        int pos{0};
        std::vector<uint8_t> who;     // per assembly, 1 has something
        std::vector<uint16_t> which;  // and what, into changes
        std::vector<Change> changes;
    };

    struct Row {
        std::vector<Variant> variants;
        std::vector<Extra> extras;
        int reads{0};
    };

    struct Result {
        std::string chrom;
        int lo{0}, hi{0};
        bool tagged{false};     // by HP tag; else worked out
        bool split{false};      // two haplotypes or more; else there is nothing to tell them by, and rows[0] is all
        int haps{1};            // rows in use: how many haplotypes the reads show
        std::vector<Row> rows{2};
        std::vector<Site> sites;
        std::vector<std::string> fragments;
        std::vector<int8_t> side;           // per fragment: its row from 1, or 0 not known
        std::unordered_map<std::string, int8_t> sideOf;  // the same by read name
        std::vector<Join> joins;
        int assemblies{0};                  // with data here
        bool twoAtMost{false};              // more were asked for, but short reads cannot tell them apart
        std::string error;
    };

    struct Input {
        std::string chrom;
        int lo{0}, hi{0};             // variants are told in here
        // They are looked for out to these, where given: what an assembly has is compared over
        // whole repeats, which takes the sample's other variants in those too
        int from{0}, to{0};
        int begin() const { return from < to ? std::min(from, lo) : lo; }
        int end() const { return from < to ? std::max(to, hi) : hi; }
        std::string ref;              // from refLo, some way past either end
        int refLo{0};
        std::vector<Read> reads;
        std::shared_ptr<const Pangenome::Window> window;
        std::shared_ptr<const Result> before;  // to keep the two haplotypes the same way round
        bool ignoreTags{false};
        int maxHaps{2};               // without tags: as many haplotypes as this, if the reads show them
        int bam{0};                            // for the caller
    };

    std::shared_ptr<Result> compute(const Input& in, const std::atomic<bool>* cancel = nullptr);

    // The assemblies that are, over [lo, hi), just as a row is, not counting indels under 20 bp
    // but for those none of them has;
    // and the one with the fewest differences, or how one given (only) compares
    struct Closest {
        int exact{0}, best{-1}, shared{0}, of{0}, extra{0};
        // Of all that either has, the share both do, in percent. 100 only where nothing differs
        int percent() const { return best < 0 ? 0 : of + extra == 0 || shared == of + extra ? 100 : shared * 100 / (of + extra); }
    };
    // differences: of each assembly from the row, or -1 where it has no data
    Closest closestTo(const Row& row, int lo, int hi, size_t assemblies, int only = -1, std::vector<int>* differences = nullptr);

}  // namespace SampleHaplotypes
