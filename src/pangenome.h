// pangenome.h
// Bubbles of a pangenome graph read from a "deconstructed" VCF (vg deconstruct, as published by
// the HPRC for its minigraph-cactus graphs): each record is one snarl of the graph laid on the
// reference path, with its allele walks, its level in the snarl tree (INFO/LV, INFO/PS) and the
// allele each assembled haplotype takes (phased GT). The file is bgzipped and tabix indexed, so a
// region is read with one range query, from disk or streamed over https.
//
// No UI here: the Pangenome window (menu_components/imgui/imgui_pangenome.cpp) draws these.
#pragma once

#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace Pangenome {

    struct Allele {
        int len{0};     // bases, after the anchor base shared by all alleles is removed
        int count{0};   // haplotypes taking this allele
        char base{0};   // the base, for an allele one base long
    };

    struct Bubble {
        int pos{0};          // 0-based start of the reference allele
        int refLen{0};       // reference bases spanned; 0 for a pure insertion
        int level{0};        // INFO/LV: 0 is a top-level snarl
        int called{0};       // haplotypes with an allele here
        int nested{0};       // sites inside this one (records naming it in INFO/PS, at any depth)
        int maxAltLen{0};
        std::string id;      // snarl, e.g. ">40703>40706"
        std::string parent;  // INFO/PS
        std::vector<Allele> alleles;   // [0] is the reference path
        std::vector<int16_t> gt;       // allele per haplotype, -1 where it has none
        int end() const { return pos + refLen; }
    };

    // The bubbles overlapping one window of a chromosome, ordered by position
    struct Window {
        std::string chrom;
        int start{0}, end{0};
        std::vector<Bubble> bubbles;
        std::string error;
    };

    // An open file. Opening and reading block (network for a URL), so both are meant for a worker
    // thread; one read runs at a time
    class Source {
    public:
        ~Source();
        std::string path;
        std::string error;                     // why open() failed
        std::vector<std::string> haplotypes;   // "HG00438#1" ...; index matches Bubble::gt
        std::vector<uint8_t> hasData;          // per haplotype: an allele seen in some window read
        bool hasLevels{false};                 // the header declares INFO/LV

        bool open(const std::string& path);
        // Reads [start, end) of chrom ("chr1" and "1" both find either spelling). cancel is polled
        // between records
        std::shared_ptr<Window> read(const std::string& chrom, int start, int end, const std::atomic<bool>* cancel = nullptr);

    private:
        struct Handles;
        Handles* h{nullptr};
        std::mutex mutex;
        int ploidy{2};
    };

    // The published graph whose backbone is the given reference: by genome tag ("hg38", "hs1" ...)
    // or else by the length of chromosome 1. Empty when there is none
    struct Published { std::string name, url; };
    Published publishedFor(const std::string& genomeTag, long long chr1Length);

}  // namespace Pangenome
