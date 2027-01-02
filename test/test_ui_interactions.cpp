// Headless interaction regressions. Run with make test-ui.
// Synthesizes mouse input through ImGui without opening a native window.
#include <thread>
#include <cassert>
#include <cstring>
#include "htslib/bgzf.h"
#include "htslib/faidx.h"
#include "htslib/tbx.h"
#include <random>
#include <thread>
#include <fstream>
#include <filesystem>
#include <functional>
#include <chrono>
#include <iostream>
#include <sstream>
#include <map>
#include <set>
#include "plot_manager.h"
#include "menu.h"
#include "menu_components/imgui/imgui_pangenome.h"
#include "plot_commands.h"
#include "term_out.h"
#include "base_counts.h"
#include "tag_groups.h"
#include "undo.h"
#include "introns.h"
#include "share.h"
#include "bundle.h"
#include "gene_names.h"
#include "undo.h"
#include "web_link.h"
#include "find_mismatches.hpp"
#include "online/online_catalogue.h"
#include "online/online_files.h"
#include "imgui.h"
#include "imgui_internal.h"
#include "imfilebrowser.h"
#include "include/core/SkBitmap.h"

static std::string clipboard;
// Compare fetched records with a fresh query while anchoring visible rows, including equal-start records,
// long reads blocking shorter reads, exhausted rows, zoom and empty intervals.
static void testBufferedScrolling(bool equalStarts, Utils::SortType sort = Utils::SortType::NONE) {
    std::string path = (std::filesystem::temp_directory_path() /
        ("gw-scroll-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".bam")).string();
    auto* output = sam_open(path.c_str(), "wb");
    std::string headerText = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    assert(output && header && sam_hdr_write(output, header) >= 0);
    for (int i = 0; i < 400; ++i) {
        int start = 100 + (equalStarts ? (i / 3) * 80 : i * 25);
        int length = i == 0 ? 30000 : (i % 7 == 0 ? 6000 : 60);
        std::string cigar = i % 11 == 0 ? "100S" + std::to_string(length) + "M" : std::to_string(length) + "M";
        if (i % 13 == 0) cigar += "250S";
        int seqLen = length + (i % 11 == 0 ? 100 : 0) + (i % 13 == 0 ? 250 : 0);
        std::string text = "read" + std::to_string(i) + "\t" + (i % 2 ? "16" : "0") + "\tchr1\t" + std::to_string(start + 1) +
            "\t60\t" + cigar + "\t*\t0\t0\t" + std::string(seqLen, 'A') + "\t" + std::string(seqLen, 'I');
        if (sort == Utils::SortType::HP || sort == Utils::SortType::HP_AND_POS) {
            if (i % 3) text += "\tHP:i:" + std::to_string(i % 3 == 1 ? 1 : 2);
        }
        if (Utils::isTagSort(sort) && i % 6) text += "\tRG:Z:lane" + std::to_string(i % 6 + 7);  // more than 8 rows have room for
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1();
        assert(sam_parse1(&line, header, record) >= 0 && sam_write1(output, header, record) >= 0);
        bam_destroy1(record); free(line.s);
    }
    assert(sam_close(output) == 0 && sam_index_build(path.c_str(), 0) == 0);
    auto* input = sam_open(path.c_str(), "rb");
    auto* index = sam_index_load(input, path.c_str());
    auto* inputHeader = sam_hdr_read(input);
    assert(input && index && inputHeader);
    BS::thread_pool pool(2);
    std::vector<Parse::Parser> filters;
    Themes::IniOptions options;
    options.ylim = 8; options.threads = 2; options.link_op = 0;
    options.parse_mods = false; options.tlen_yscale = false;
    for (bool clips : {false, true}) {
        options.soft_clip_threshold = clips ? 1 : 0;
        for (int scroll : {0, 3}) {
            Utils::Region region; region.chrom = "chr1"; region.start = 100; region.end = 900; region.sortOption = sort;
            Segs::ReadCollection incremental; incremental.region = &region; incremental.vScroll = scroll;
            int maxY = 0;
            std::map<std::string, std::pair<int, int>> retainedClips;
            auto captureClips = [&](int start, int end) {
                retainedClips.clear();
                for (const auto& a : incremental.readQueue)
                    if (a.cov_end > start && a.cov_start < end &&
                        !(a.reference_end > (uint32_t)start && a.pos < (uint32_t)end))
                        retainedClips.emplace(bam_get_qname(a.delegate), std::make_pair(a.cov_start, a.cov_end));
            };
            auto verify = [&]() {
                Segs::ReadCollection fresh; fresh.region = &region; fresh.vScroll = scroll;
                fresh.covArr.resize(region.end - region.start + 1);
                HGW::collectReadsAndCoverage(fresh, input, inputHeader, index, 2, &region, true, filters, pool, 0, clips);
                int sortState = Segs::getSortCodes(fresh, inputHeader, options, pool, &region);
                Segs::findY(fresh, fresh.readQueue, 0, options, false, sortState);
                assert(incremental.readQueue.size() == fresh.readQueue.size() + retainedClips.size());
                auto remainingClips = retainedClips;
                std::map<std::string, const Segs::Align*> expected;
                for (const auto& a : fresh.readQueue) expected.emplace(bam_get_qname(a.delegate), &a);
                assert(expected.size() == fresh.readQueue.size());
                for (size_t n = 0; n < incremental.readQueue.size(); ++n) {
                    const auto& actual = incremental.readQueue[n];
                    auto it = expected.find(bam_get_qname(actual.delegate));
                    if (it == expected.end()) {
                        auto clipped = remainingClips.find(bam_get_qname(actual.delegate));
                        assert(clipped != remainingClips.end());
                        assert(actual.cov_start == clipped->second.first && actual.cov_end == clipped->second.second);
                        remainingClips.erase(clipped);
                    } else {
                        assert(actual.cov_start == it->second->cov_start && actual.cov_end == it->second->cov_end);
                        expected.erase(it);
                    }
                    // Layout is intentionally stable rather than freshly packed.
                    // Every record must occur exactly once and rows cannot collide.
                    if (n) assert(incremental.readQueue[n-1].pos <= actual.pos);
                    if (actual.y >= 0) {
                        assert(actual.y < options.ylim);
                        for (size_t m = 0; m < n; ++m) {
                            const auto& other = incremental.readQueue[m];
                            if (other.y == actual.y)
                                assert(actual.cov_start > other.cov_end || other.cov_start > actual.cov_end);
                        }
                    } else if (sort == Utils::SortType::NONE && scroll == 0 && actual.y == -1) {
                        // No read may remain hidden if it fits in an available row.
                        for (int row = 0; row < options.ylim; ++row) {
                            bool occupied = false;
                            for (const auto& other : incremental.readQueue)
                                if (other.y == row && actual.cov_start <= other.cov_end && other.cov_start <= actual.cov_end)
                                    occupied = true;
                            if (!occupied) std::cerr << "Hidden read " << bam_get_qname(actual.delegate) << " at " << region.start << "-" << region.end
                                << " free row " << row << " clips " << clips << " equal " << equalStarts << std::endl;
                            assert(occupied);
                        }
                    }
                }
                assert(expected.empty() && remainingClips.empty());
                assert(incremental.covArr == fresh.covArr);
                fresh.clear();
            };
            auto pan = [&](int start, int end) {
                captureClips(start, end);
                std::map<std::string, int> anchors;
                for (const auto& a : incremental.readQueue)
                    if (a.y >= 0 && a.cov_end > start && a.cov_start < end)
                        anchors.emplace(bam_get_qname(a.delegate), a.y);
                bool left = start < region.start;
                const auto levels = incremental.sortLevels;
                region.start = start; region.end = end;
                HGW::appendReadsAndCoverage(incremental, input, inputHeader, index, options, true, left, &maxY, filters, pool, region);
                verify();

                if (Utils::isTagSort(sort)) {
                    // Rows always lie under the label of their group, and groups keep their order
                    const auto& now = incremental.sortLevels;
                    const int n = (int)now.size();
                    assert(n <= 4);
                    for (size_t g = 1; g < now.size(); ++g)
                        assert(incremental.tagGroups.rank(now[g - 1]) < incremental.tagGroups.rank(now[g]));
                    for (const auto& a : incremental.readQueue) {
                        const int g = (int)(std::find(now.begin(), now.end(), a.sort_tag & 63) - now.begin());
                        assert(g < n);
                        if (a.y >= 0) assert(a.y >= g * options.ylim / n && a.y < (g + 1) * options.ylim / n);
                        const auto* rg = bam_aux_get(a.delegate, "RG");
                        const std::string label = incremental.tagGroups.label(a.sort_tag & 63);
                        if (!rg) assert(label == "No RG");
                        else if ((a.sort_tag & 63) != Segs::TagGroups::OTHER) assert(label == std::string("RG:") + bam_aux2Z(rg));
                    }
                    if (levels != now) return;  // a new group shares the rows out again
                }
                for (const auto& a : incremental.readQueue) {
                    auto old = anchors.find(bam_get_qname(a.delegate));
                    if (old != anchors.end()) {
                        assert(a.y == old->second);
                        anchors.erase(old);
                    }
                }
                assert(anchors.empty());
            };
            pan(100, 900);
            // Keep right- and left-clip-only survivors, then bring their aligned
            // spans back into view. Neither return may duplicate the record.
            pan(500, 600); pan(600, 650); pan(735, 800); pan(400, 600);
            pan(250, 350); pan(200, 275); pan(300, 450); pan(100, 900);
            for (int start = 500; start < 20000; start += 400) pan(start, start + 800);
            for (int start = 19300; start >= 100; start -= 400) pan(start, start + 800);
            pan(6000, 9000); pan(5000, 10000); // Both sides extend together.
            pan(40000, 41000); pan(50000, 51000); pan(100, 900); // Empty queues and large jumps.
            captureClips(300, 600);
            region.start = 300; region.end = 600;
            HGW::trimToRegion(incremental, true, 0);
            Segs::placeUnassignedReads(incremental, options, sort);
            verify();
            pan(100, 900);
            incremental.clear();
        }
    }
    if (sort == Utils::SortType::HP) {
        Themes::IniOptions opts; opts.ylim = 30; opts.threads = 1;
        opts.low_memory = 1000; opts.scroll_speed = 0.25f;
        opts.link_op = 0; opts.tlen_yscale = false;
        std::vector<std::string> paths{path}, tracks;
        Utils::Region region; region.chrom = "chr1"; region.start = 1000; region.end = 1800;
        region.sortOption = Utils::SortType::HP;
        std::vector<Utils::Region> regions{region};
        Manager::GwPlot plot("", paths, opts, regions, tracks);
        plot.terminalOutput = false;
        plot.setImageSize(800, 400); plot.makeRasterSurface();
        plot.drawScreen();
        auto verifyGroups = [&]() {
            auto& cl = plot.collections[0];
            assert((cl.sortLevels == std::vector<int>{1, 2, 0}));
            for (const auto& a : cl.readQueue) {
                auto* hp = bam_aux_get(a.delegate, "HP");
                assert(a.sort_tag == (hp ? bam_aux2i(hp) : 0));
            }
        };
        verifyGroups();
        for (int repeat = 0; repeat < 3; ++repeat) {
            do {
                plot.keyPress(plot.opts.zoom_out, 0, GLFW_PRESS, 0);
                plot.drawScreen();
            } while (plot.regions[0].end - plot.regions[0].start < opts.low_memory);
            assert(plot.collections[0].sortLevels.empty());
            plot.keyPress(plot.opts.zoom_in, 0, GLFW_PRESS, 0);
            plot.drawScreen();
            assert(plot.regions[0].end - plot.regions[0].start < opts.low_memory);
            verifyGroups();
        }
        // A full fetch must also discard categories from the previous layout.
        plot.collections[0].sortLevels = {1, 2, 3, 4, 5, 6, 7, 0};
        plot.processed = false; plot.drawScreen(); verifyGroups();
    }
    sam_hdr_destroy(header); sam_hdr_destroy(inputHeader); hts_idx_destroy(index); sam_close(input);
    std::filesystem::remove(path); std::filesystem::remove(path + ".bai");
    std::cout << "Buffered scrolling preserves visible rows and matches fresh fetches\n";
}

// Pair-pattern filters built by the Tools Filter section: kept patterns are or'd,
// removed patterns are and'd.
static void testPatternFilters() {
    std::string headerText = "@SQ\tSN:chr1\tLN:1000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    std::string text = "pair\t1\tchr1\t101\t60\t20M\tchr1\t500\t420\t" + std::string(20, 'A') + "\t" + std::string(20, 'I');
    kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
    auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
    Segs::Align aln(record);
    Segs::align_init(&aln, 0, true);
    auto keeps = [&](std::string expr, Segs::Pattern pattern) {
        aln.orient_pattern = pattern;
        Parse::Parser parser(std::cerr);
        assert(parser.set_filter(expr, 1, 1) > 0);
        return parser.eval(aln, header, 0, 0);
    };
    const std::string keep = "pattern == del or pattern == dup", drop = "pattern != del and pattern != dup";
    assert(keeps(keep, Segs::DEL) && keeps(keep, Segs::DUP) && !keeps(keep, Segs::TRA) && !keeps(keep, Segs::NORMAL));
    assert(!keeps(drop, Segs::DEL) && !keeps(drop, Segs::DUP) && keeps(drop, Segs::TRA) && keeps(drop, Segs::NORMAL));
    assert(keeps("pattern == inv_f", Segs::INV_F) && !keeps("pattern == inv_f", Segs::INV_R));
    sam_hdr_destroy(header);
}

static void testCoverageBaseCounts() {
    std::string headerText = "@SQ\tSN:chr1\tLN:1000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    Utils::Region region; region.chrom = "chr1"; region.start = 90; region.end = 200;
    Segs::ReadCollection collection; collection.region = &region;
    auto add = [&](const std::string& name, const std::string& cigar, const std::string& sequence) {
        std::string text = name + "\t0\tchr1\t101\t60\t" + cigar + "\t*\t0\t0\t" +
            sequence + "\t" + std::string(sequence.size(), 'I');
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
        collection.readQueue.emplace_back(record);
        Segs::align_init(&collection.readQueue.back(), 0, true);
    };
    for (char base : std::string("ACGTN")) add(std::string(1, base), "20M", std::string(20, base));
    add("mixed", "2S3M1I2=2X2D2N3M1H", "NNACGTACGTNAC");
    auto check = [&](int pos, int depth, int a, int c, int g, int t) {
        std::ostringstream out; std::string summary;
        Term::printCoverage(pos, collection, out, &summary);
        const std::string expected = "Coverage\tPosition\tchr1:" + std::to_string(pos + 1) +
            "\tDepth\t" + std::to_string(depth) + "\tA\t" + std::to_string(a) +
            "\tC\t" + std::to_string(c) + "\tG\t" + std::to_string(g) + "\tT\t" + std::to_string(t);
        if (summary != expected) std::cerr << "Coverage at " << pos << ": " << summary << " expected " << expected << '\n';
        assert(summary == expected);
        assert(out.str().find("Coverage") != std::string::npos);
    };
    // No reference sequence or mismatch cache is needed to count read bases.
    check(99, 0, 0, 0, 0, 0);
    check(100, 6, 2, 1, 1, 1);
    check(103, 6, 2, 1, 1, 1); // = consumes query and reference.
    check(105, 6, 1, 1, 2, 1); // X after = and insertion.
    check(107, 5, 1, 1, 1, 1); // Deletion.
    check(109, 5, 1, 1, 1, 1); // Reference skip.
    check(111, 6, 1, 1, 1, 1); // N contributes to depth.
    check(112, 6, 2, 1, 1, 1);
    check(114, 5, 1, 1, 1, 1);
    check(120, 0, 0, 0, 0, 0); // Alignment end is exclusive.
    collection.clear(); check(100, 0, 0, 0, 0, 0);
    add("spliced", "3S10M28576310N10M", "NNNAAAAAAAAAACGTACGTACG");
    region.start = 28576419; region.end = 28576465;
    for (int i = 0; i < 10; ++i) {
        std::ostringstream out; std::string summary;
        const int pos = 28576420 + i;
        Term::printCoverage(pos, collection, out, &summary);
        const char base = "CGTACGTACG"[i];
        assert(out.str().find(std::string(1, base) + ":1") != std::string::npos);
        assert(summary.find("Depth\t1") != std::string::npos);
    }
    collection.clear();
    sam_hdr_destroy(header);

}

// What the coverage popup shows beside the bases, and that its depth is the coverage drawn
static void testCoverageDetails() {
    std::string headerText = "@SQ\tSN:chr1\tLN:1000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    Utils::Region region; region.chrom = "chr1"; region.start = 90; region.end = 200;
    Segs::ReadCollection cl; cl.region = &region;
    auto add = [&](int flag, const std::string& cigar, const std::string& sequence, const std::string& tags = "") {
        std::string text = "r\t" + std::to_string(flag) + "\tchr1\t101\t60\t" + cigar + "\t*\t0\t0\t" +
            sequence + "\t*" + tags;
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
        cl.readQueue.emplace_back(record);
        Segs::align_init(&cl.readQueue.back(), 0, true);
    };
    typedef Segs::BaseCounts C;
    add(0, "10M", "AAAAAAAAAA", "\tHP:i:1");
    add(16, "10M", "AAAAACAAAA", "\tHP:i:2");
    add(16, "3S5M2I5M", "GGGAAAAAGTTAAAA", "\tHP:i:2");   // GT before 105, then T
    add(0, "5M2D3M", "AAAAAAAA");                        // 105 and 106 deleted
    add(0, "4M20D3M", "AAAAAAA");
    add(0, "3M10N3M", "AAAAAA");                          // spliced
    add(256, "10M", "*");                                 // a secondary alignment without its sequence
    add(0, "5M40I5M", std::string(50, 'A'));
    add(16, "2M5S", "AATTTTT");                           // clipped before 105
    cl.covArr.assign(region.end - region.start + 1, 0);
    for (const auto& a : cl.readQueue) Segs::addToCovArray(cl.covArr, a, region.start, region.end);
    for (int pos = region.start, depth = 0; pos < region.end; ++pos) {
        depth += cl.covArr[pos - region.start];
        const C at = Segs::countBases(pos, cl, true);
        assert(at.depth == depth && at.source == C::Reads);
        assert(at.reads[C::A] + at.reads[C::C] + at.reads[C::G] + at.reads[C::T] + at.reads[C::N] == depth);
    }
    C c;
    assert(c.fromText("Coverage 5  A:2\n" + Segs::countBases(105, cl, true).toText()));
    assert(c.pos == 105 && c.depth == 5 && c.spliced == 1);
    assert((c.reads == std::array<int, C::Kinds>{2, 1, 0, 1, 1, 2, 2}));
    assert((c.forward == std::array<int, C::Kinds>{2, 0, 0, 0, 1, 2, 1}));
    assert(c.haplotypes.size() == 3 && c.haplotypes[0].hp == 1 && c.haplotypes[1].hp == 2 && c.haplotypes[2].hp == 0);
    assert(c.haplotypes[1].reads[C::C] == 1 && c.haplotypes[1].reads[C::Inserted] == 1 && c.haplotypes[2].reads[C::Deleted] == 2);
    assert((c.insertions == C::Common{{"40", 1}, {"GT", 1}}) && (c.deletions == C::Common{{"2", 1}, {"20", 1}}));
    assert(!c.fromText("Coverage 5"));
    // Without reads, the depth drawn; or an estimate, beyond max-view
    auto covArr = cl.covArr;
    cl.clear(); cl.covArr = covArr;
    c = Segs::countBases(105, cl, true);
    assert(c.source == C::DepthOnly && c.depth == 5);
    cl.sampledCov.assign(10, 34.4f);
    c = Segs::countBases(105, cl, true);
    assert(c.source == C::Estimate && c.depth == 34);
    sam_hdr_destroy(header);
    std::cout << "CoverageDetails: ok\n";
}

static void testTagSort() {
    const std::string path = (std::filesystem::temp_directory_path() /
        ("gw-tags-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".bam")).string();
    std::string headerText = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:120000\n@RG\tID:a\tSM:tumour\n@RG\tID:b\tSM:normal\n"
                             "@RG\tID:c\tSM:tumour\n@RG\tID:d\n";
    auto* output = sam_open(path.c_str(), "wb");
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    assert(output && header && sam_hdr_write(output, header) >= 0);
    for (int i = 0; i < 600; ++i) {
        std::string text = "r" + std::to_string(i) + "\t0\tchr1\t" + std::to_string(5001 + i) + "\t60\t50M\t*\t0\t0\t" +
            std::string(50, 'A') + "\t*";
        if (i % 5 < 4) text += std::string("\tRG:Z:") + "abcd"[i % 5];
        text += "\tRX:Z:u" + std::to_string(i % 200) + "\tNM:i:" + std::to_string(i % 3 * 5) + "\tMD:Z:50";
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1();
        assert(sam_parse1(&line, header, record) >= 0 && sam_write1(output, header, record) >= 0);
        bam_destroy1(record); free(line.s);
    }
    sam_hdr_destroy(header);
    assert(sam_close(output) == 0 && sam_index_build(path.c_str(), 0) == 0);
    {
        Themes::IniOptions options; options.threads = 1; options.ylim = 60;
        std::vector<std::string> paths{path, path}, tracks;
        std::vector<Utils::Region> regions{Utils::Region("chr1", 5050, 5400), Utils::Region("chr1", 5200, 5500)};
        Manager::GwPlot plot("test/test.fa", paths, options, regions, tracks);
        plot.terminalOutput = false; plot.setImageSize(1200, 900); plot.makeRasterSurface(); plot.drawScreen();
        auto run = [&](const std::string& c) { plot.inputText = c; plot.commandProcessed(); plot.drawScreen(); };
        auto labels = [&](const Segs::ReadCollection& cl) {
            std::string text;
            for (int level : cl.sortLevels) text += (text.empty() ? "" : "|") + cl.tagGroups.label(level);
            return text;
        };
        // Every read in a row is under the label of its own group
        auto grouped = [&](bool moved = false) {
            for (const auto& cl : plot.collections) {
                const int n = (int)cl.sortLevels.size(), rows = cl.rowLimit(plot.opts.ylim);
                std::vector<int> shown(n);
                for (const auto& a : cl.readQueue) {
                    const int g = (int)(std::find(cl.sortLevels.begin(), cl.sortLevels.end(), a.sort_tag & 63) - cl.sortLevels.begin());
                    assert(g < n);
                    if (a.y < 0) continue;
                    assert(a.y >= g * rows / n && a.y < (g + 1) * rows / n);
                    ++shown[g];
                }
                // Once the view has moved, a group may have lost its reads
                for (int count : shown) assert(moved || count > 0);
            }
        };
        run("sort tag RG");
        assert(plot.collections.size() == 4);
        for (const auto& r : plot.regions) assert(r.sortOption == Utils::sortByTag("RG") && Utils::sortWords(r.sortOption) == "tag RG");
        for (const auto& cl : plot.collections) assert(labels(cl) == "RG:d|normal|tumour (a)|tumour (c)|No RG");
        grouped();
        for (int key : {plot.opts.scroll_right, plot.opts.scroll_left, plot.opts.zoom_out, plot.opts.zoom_in, plot.opts.scroll_down}) {
            plot.keyPress(key, 0, GLFW_PRESS, 0); plot.drawScreen();
            for (const auto& cl : plot.collections) assert(labels(cl) == "RG:d|normal|tumour (a)|tumour (c)|No RG");
            grouped();
        }
        run("sort RG 5300");
        for (const auto& r : plot.regions) assert(r.sortOption == Utils::sortWithPos(Utils::sortByTag("RG")) && r.sortPos == 5300);
        grouped();
        // Kept by a session
        const std::string session = path + ".ini";
        plot.saveSession(session);
        std::ifstream in(session);
        const std::string saved((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        assert(saved.find(std::to_string((int)plot.regions[0].sortOption) + ":5300") != std::string::npos);
        run("sort strand");
        plot.opts.session_file = session; plot.loadSession(); plot.drawScreen();
        assert(plot.regions[0].sortOption == Utils::sortWithPos(Utils::sortByTag("RG")) && plot.regions[0].sortPos == 5300);
        std::filesystem::remove(session);
        run("sort hap"); run("sort tag HP");
        assert(plot.regions[0].sortOption == Utils::SortType::HP);
        // Numbers by size
        run("sort tag NM");
        assert(labels(plot.collections[0]) == "NM:0|NM:5|NM:10");
        plot.undo = std::make_shared<Undo::History>(&plot);
        run("sort RG"); run("undo");
        assert(plot.regions[0].sortOption == Utils::sortByTag("NM"));
        // A tag with many values: the commonest have groups, the rest share one, and nothing is lost
        run("sort tag RX");
        for (const auto& cl : plot.collections) {
            assert(cl.sortLevels.size() > 5 && cl.sortLevels.size() <= (size_t)Segs::TagGroups::MOST);
            assert(cl.tagGroups.label(cl.sortLevels.back()).find(" other RX values") != std::string::npos);
        }
        grouped();
        for (int i = 0; i < 12; ++i) { plot.keyPress(plot.opts.scroll_right, 0, GLFW_PRESS, 0); plot.drawScreen(); }
        plot.setYlimValue(12); plot.drawScreen(); grouped(true);
        plot.setYlimValue(60); plot.drawScreen(); grouped(true);
        // Wrong or missing tags change nothing
        for (const char* bad : {"sort tag", "sort tag R", "sort tag RGB", "sort tag 1A", "sort tag RG x"}) {
            run(bad);
            assert(plot.regions[0].sortOption == Utils::sortByTag("RX"));
        }
        std::set<std::string> tags;
        run("chr1:5050-5400");
        for (const auto& cl : plot.collections) Segs::collectTags(cl, tags);
        assert((tags == std::set<std::string>{"NM", "RG", "RX"}));
        // Tiles take the sort when they are drawn
        plot.mode = Manager::Show::TILED;
        plot.inputText = "sort tag RG"; plot.commandProcessed();
        assert(plot.tileSortOption == Utils::sortByTag("RG"));
        plot.mode = Manager::Show::SINGLE;
    }
    std::filesystem::remove(path); std::filesystem::remove(path + ".bai");
    std::cout << "TagSort: ok\n";
}

static void testHaplotypeRows() {
    for (auto sort : {Utils::SortType::HP, Utils::SortType::HP_AND_POS}) {
        for (int scroll : {0, 2}) {
            Themes::IniOptions options; options.ylim = 17; options.tlen_yscale = false;
            Utils::Region region; region.sortOption = sort;
            Segs::ReadCollection collection; collection.region = &region; collection.vScroll = scroll;
            for (int hp : {0, 5, 2}) {
                for (int i = 0; i < 8; ++i) {
                    collection.readQueue.emplace_back(nullptr);
                    auto& a = collection.readQueue.back();
                    a.pos = 100; a.cov_start = 100; a.cov_end = 200; a.y = -1; a.sort_tag = hp;
                }
            }
            Segs::findY(collection, collection.readQueue, 0, options, false, sort);
            assert((collection.sortLevels == std::vector<int>{2, 5, 0}));
            std::vector<int> before;
            for (const auto& a : collection.readQueue) {
                before.push_back(a.y);
                if (a.y < 0) continue;
                int group = a.sort_tag == 2 ? 0 : a.sort_tag == 5 ? 1 : 2;
                int begin = group * options.ylim / 3;
                int end = (group + 1) * options.ylim / 3 - (group < 2 ? 1 : 0);
                assert(a.y >= begin && a.y < end);
            }
            Segs::placeUnassignedReads(collection, options, sort);
            for (size_t i = 0; i < before.size(); ++i) assert(collection.readQueue[i].y == before[i]);
        }
    }
}

static void testStableRowGaps() {
    Themes::IniOptions options; options.ylim = 3;
    Segs::ReadCollection collection;
    auto add = [&](int start, int end, int row) {
        collection.readQueue.emplace_back(nullptr);
        auto& a = collection.readQueue.back();
        a.cov_start = start; a.cov_end = end; a.y = row;
    };
    add(100, 200, 0); add(400, 500, 0); add(100, 500, 2);
    add(250, 300, -1); add(150, 450, -1); add(600, 700, -1);
    Segs::placeUnassignedReads(collection, options, Utils::SortType::NONE);
    const int expected[] = {0, 0, 2, 0, 1, 0};
    for (size_t i = 0; i < collection.readQueue.size(); ++i) assert(collection.readQueue[i].y == expected[i]);
}

static void testLeftPanPacksAgainstPile() {
    // 150 bp reads every 5 bp: depth 30, so a tight layout needs 31 rows.
    Themes::IniOptions options; options.ylim = 60;
    auto layout = [&](int64_t leftBefore) {
        Segs::ReadCollection collection;
        auto add = [&](int start) {
            collection.readQueue.emplace_back(nullptr);
            auto& a = collection.readQueue.back();
            a.pos = a.cov_start = start; a.reference_end = a.cov_end = start + 150; a.y = -1;
        };
        for (int start = 1000; start < 3000; start += 5) add(start);
        for (auto& a : collection.readQueue) if (a.reference_end <= 2000) a.y = -2;  // not loaded yet
        Segs::placeUnassignedReads(collection, options, Utils::SortType::NONE);
        for (auto& a : collection.readQueue) if (a.y == -2) a.y = -1;  // pan left exposes them
        Segs::placeUnassignedReads(collection, options, Utils::SortType::NONE, leftBefore);
        int rows = 0, unplaced = 0;
        for (const auto& a : collection.readQueue) { rows = std::max(rows, a.y + 1); unplaced += a.y < 0; }
        return std::make_pair(rows, unplaced);
    };
    auto packed = layout(2000);
    assert(packed.first == 31 && packed.second == 0);
    assert(layout(-1).first > 40);  // left-to-right leaves a band and a gap
}

static void testLeftClipDrawingPastRightEdge() {
    Themes::IniOptions options;
    options.theme = Themes::IgvTheme(); options.theme.setAlphas();
    options.soft_clip_threshold = 1; options.snp_threshold = 0; options.parse_mods = false; options.data_labels = false;
    Themes::Fonts fonts;
    fonts.overlayHeight = 12; fonts.overlayCharWidth = 8;
    std::string headerText = "@SQ\tSN:chr1\tLN:1000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    for (int flag : {0, 16}) {
        std::string text = "clipped\t" + std::to_string(flag) + "\tchr1\t201\t60\t100S20M\t*\t0\t0\t" +
            std::string(120, 'A') + "\t" + std::string(120, 'I');
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
        Utils::Region region; region.chrom = "chr1";
        Segs::ReadCollection collection; collection.region = &region;
        collection.xScaling = 1; collection.xOffset = 0; collection.yOffset = 5; collection.regionPixels = 200;
        collection.plotSoftClipAsBlock = true; collection.plotPointedPolygons = false; collection.drawEdges = false;
        collection.yScaling = 10; collection.pH = 10;  // drawCollection reads the pane's pitch from the collection
        collection.readQueue.emplace_back(record);
        auto& read = collection.readQueue.back(); Segs::align_init(&read, 0, true); read.y = 0;
        Drawing::drawContext context{};
        context.yScaling = 10; context.pH = 10; context.monitorScale = 1;
        SkBitmap bitmap; bitmap.allocN32Pixels(200, 40);
        SkCanvas canvas(bitmap);
        std::vector<std::string> paths;
        // BAM POS moves from inside the viewport to exactly its right edge and
        // then beyond it; the same visible portion of the clip must remain.
        for (int end : {220, 200, 199, 150}) {
            region.start = 100; region.end = end;
            canvas.clear(SK_ColorWHITE);
            canvas.save(); canvas.clipRect(SkRect::MakeWH(end - region.start, 40));
            Drawing::drawCollection(options, collection, &canvas, fonts, paths, context);
            canvas.restore();
            assert(bitmap.getColor(25, 10) != SK_ColorWHITE);
            assert(read.y == 0);
        }
        region.start = 20; region.end = 100; // Clip starts at the right edge: fully out of view.
        canvas.clear(SK_ColorWHITE);
        canvas.save(); canvas.clipRect(SkRect::MakeWH(80, 40));
        Drawing::drawCollection(options, collection, &canvas, fonts, paths, context);
        canvas.restore();
        assert(bitmap.getColor(25, 10) == SK_ColorWHITE);
        collection.clear();
    }
    sam_hdr_destroy(header);
}

static void testReferenceWindowOwnership() {
    std::string path = (std::filesystem::temp_directory_path() /
        ("gw-ref-window-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".fa")).string();
    std::string bases;
    for (int i = 0; i < 10000; ++i) bases += "ACGT";
    std::ofstream(path) << ">chr1\n" << bases << "\n";
    assert(fai_build(path.c_str()) == 0);
    std::weak_ptr<char> released;
    {
        Themes::IniOptions options; options.snp_threshold = 1000;
        std::vector<std::string> empty;
        std::vector<Utils::Region> regions{Utils::Region("chr1", 100, 180)};
        Manager::GwPlot plot(path, empty, options, regions, empty);
        auto& region = plot.regions[0];
        plot.fetchRefSeq(region);
        auto owner = region.refSeqBuffer;
        released = owner;
        assert(owner && region.refBufferLen <= 20000);
        const auto* packed = &FindMismatches::prepareReference(region);
        assert(packed->base(region.start - region.refBufferStart) == 1);
        auto snapshot = region;
        std::ostringstream printed;
        Term::printRefSeq(&region, 20, 0, 1, printed);
        std::string expected;
        for (int i = 100; i < 180; ++i) expected += (char)std::tolower(bases[i]);
        assert(printed.str().find("\n" + expected + "\n") != std::string::npos);
        assert(printed.str().size() < 200);
        for (int start = 110; start < 500; start += 10) {
            region.start = start; region.end = start + 80; plot.fetchRefSeq(region);
            assert(region.refSeqBuffer == owner && region.refSeqLen == 80);
            assert(&FindMismatches::prepareReference(region) == packed);
            assert(std::string(region.refSeq, region.refSeqLen) == bases.substr(start, 80));
        }
        region.start = 30000; region.end = 30080; plot.fetchRefSeq(region);
        assert(region.refSeqBuffer != owner && region.refBufferLen <= 20000);
        assert(!region.packedReference && snapshot.packedReference.get() == packed);
        assert(std::string(region.refSeq, region.refSeqLen) == bases.substr(30000, 80));
        assert(std::string(snapshot.refSeq, snapshot.refSeqLen) == bases.substr(100, 80));
        region.start = 0; region.end = 30000; plot.fetchRefSeq(region);
        assert(!region.refSeq && region.refSeqLen == 0);
        region.start = 39980; region.end = 40080; plot.fetchRefSeq(region);
        assert(region.refSeqLen == 20 && std::string(region.refSeq, 20) == bases.substr(39980));
    }
    assert(released.expired());
    std::filesystem::remove(path); std::filesystem::remove(path + ".fai");
}

// A BAM may cover a whole chromosome while the loaded FASTA is only a slice.
static void testPanBeyondShortReference() {
    Themes::IniOptions options;options.threads=1;options.show_translation=true;options.scroll_speed=0.25f;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    // The FASTA's chr1 ends well before the BAM header's chr1 does
    faidx_t* fai=fai_load("test/test.fa");assert(fai);
    const int refEnd=(int)faidx_seq_len(fai,"chr1");fai_destroy(fai);
    std::vector<Utils::Region> regions{Utils::Region("chr1",refEnd-20,refEnd+60)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(800,400);plot.makeRasterSurface();
    auto verify=[&]() {
        auto& region=plot.regions[0];plot.fetchRefSeq(region);
        assert(region.chromLen==sam_hdr_tid2len(plot.headers[0],sam_hdr_name2tid(plot.headers[0],"chr1")));
        assert(region.refSeqLen==std::max(0,std::min(region.end,refEnd)-region.start));
        if(region.start>=refEnd)assert(!region.refSeq);
        plot.processed=false;plot.drawScreen();
    };
    verify();
    for(int i=0;i<8;++i){plot.keyPress(GLFW_KEY_RIGHT,0,GLFW_PRESS,0);verify();}
    assert(plot.regions[0].start>=refEnd);
    for(int i=0;i<8;++i){plot.keyPress(GLFW_KEY_LEFT,0,GLFW_PRESS,0);verify();}
    assert(plot.regions[0].start<refEnd && plot.regions[0].refSeqLen>0);
}

// Fit (autoscale) packs a pane's reads to their depth and shrinks the row pitch, down to a pixel
static void testBamFit() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",9900,10300)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
    auto draw=[&](){plot.processed=false;plot.drawScreen();plot.drawScreen();};
    auto maxRow=[&](const Segs::ReadCollection& cl){int m=-1;for(const auto& a:cl.readQueue)m=std::max(m,a.y);return m;};
    draw();
    auto* cl=&plot.collections[0];
    // Normal mode keeps the pane's own rows and pitch
    const double normalPitch=cl->yScaling;const int normalRows=cl->rowLimit(plot.opts.ylim);
    assert(!cl->fitted && cl->yScaling==plot.panes[0].yScaling && maxRow(*cl)<normalRows);

    plot.setBamFit(0,true);draw();cl=&plot.collections[0];
    const int cap=plot.fitCapacity(plot.panes[0].readH);
    assert(cl->rows==cap && cl->fitted);
    // This pileup is deeper than the pane, so every row is used at the one-pixel minimum
    assert(maxRow(*cl)==cap-1 && cl->yScaling==1.0 && cl->yScaling<normalPitch);
    // Hit tests map a row's pixels back to that row
    for(int row:{0,cap/2,cap-1}){
        const float y=cl->yOffset+(float)(row*cl->yScaling)+0.5f;
        assert((int)((y-cl->yOffset)/cl->yScaling)==row);
    }
    // Grouped rows compact to the deepest group's band when the pileup is shallower than the pane
    plot.regions[0]=Utils::Region("chr1",11000,41000);plot.inputText="sort strand";plot.commandProcessed();draw();
    cl=&plot.collections[0];
    assert(cl->sortLevels.size()==2 && cl->rows<cap && cl->fitted);
    int unplaced=0;for(const auto& a:cl->readQueue)if(a.y==-1)++unplaced;
    assert(unplaced==0);  // compacting loses no reads
    assert(cl->yScaling*cl->rows<=plot.panes[0].readH-plot.gap+1e-3);
    // Back to scrolling restores the normal layout
    plot.setBamFit(0,false);draw();cl=&plot.collections[0];
    assert(!cl->fitted && cl->yScaling==plot.panes[0].yScaling);
}

static void testExpandedInsertions() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",10080,10200)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
    auto draw=[&](){plot.processed=false;plot.drawScreen();plot.drawScreen();};
    draw();
    assert(plot.insGaps.empty());
    // Opening an insertion opens a gap as wide as its longest insertion
    assert(plot.toggleExpandedInsertion("chr1",10108));draw();
    assert(plot.insGaps.size()==1);
    const auto g=plot.insGaps[0];
    assert(g.pos==10108 && g.bases>=3 && g.reads>0 && g.w>0 && g.shift==0);
    const float y=plot.collections[0].yOffset+5;
    // The view left of the gap is unmoved, the view right of it is shifted by its width
    int in=-1;
    assert(plot.gapScreenToLinear(g.x-10,y,&in)==g.x-10 && in<0);
    assert(std::abs(plot.gapScreenToLinear(g.x+g.w+10,y,&in)-(g.x+10))<1e-3 && in<0);
    assert(plot.gapScreenToLinear(g.x+g.w*0.5f,y,&in)==g.x && in==0);  // inside: the insertion site
    assert(std::abs(plot.gapLinearToScreen(g.x+10,0)-(g.x+g.w+10))<1e-3);
    // The pileup leaves out the insertion now drawn in the gap
    assert(plot.collections[0].expandedInsPos==std::vector<int>{10108});
    // Several at once, ordered by position, each shifting the next
    plot.inputText="expand-ins chr1:10,177";plot.commandProcessed();draw();
    assert(plot.expandedIns.size()==2 && plot.insGaps.size()==2);
    assert(plot.insGaps[0].pos==10108 && plot.insGaps[1].pos==10177);
    assert(std::abs(plot.insGaps[1].shift-plot.insGaps[0].w)<1e-3);
    // A drag pans by the pointer's travel in screen pixels, the same while dragging and after release,
    // also when the pointer first hovered (which maps it across the gaps for lookups)
    {
        const auto g0=plot.insGaps[0];
        const double x=g0.x+g0.shift+g0.w+200,yd=plot.collections[0].yOffset+20;
        const double base=plot.collections[0].xScaling;
        const int start0=plot.regions[0].start;
        plot.mousePos(x,yd);  // hover
        plot.xPos_fb=x;plot.yPos_fb=yd;  // press where the pointer is (screen pixels)
        plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_PRESS,0);
        plot.mousePos(x+base*1.5,yd);plot.mousePos(x+base*3.2,yd);
        const int during=plot.regions[0].start;
        plot.xPos_fb=x+base*3.2;
        plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_RELEASE,0);
        assert(during==start0-3 && plot.regions[0].start==during);
        plot.regions[0]=Utils::Region("chr1",10080,10200);draw();
    }
    // Out of view: kept, but opens no gap
    plot.regions[0]=Utils::Region("chr1",10150,10250);draw();
    assert(plot.expandedIns.size()==2 && plot.insGaps.size()==1 && plot.insGaps[0].pos==10177);
    // Toggling closes; clear closes all
    assert(!plot.toggleExpandedInsertion("chr1",10177));draw();
    assert(plot.insGaps.empty() && plot.collections[0].expandedInsPos.empty());
    plot.inputText="expand-ins clear";plot.commandProcessed();
    assert(plot.expandedIns.empty());
}

static void testMaxView() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",10000,110000)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
    auto draw=[&](){plot.processed=false;plot.drawScreen();plot.drawScreen();};
    plot.inputText="max-view 50kb";plot.commandProcessed();
    assert(plot.opts.max_view==50000);
    draw();
    // Beyond max-view: sampled coverage only, no reads
    auto* cl=&plot.collections[0];
    assert(cl->readQueue.empty() && cl->covArr.empty() && !cl->sampledCov.empty());
    float peak=0;for(float v:cl->sampledCov)peak=std::max(peak,v);
    assert(peak>0);
    // Within it: reads as usual
    plot.regions[0]=Utils::Region("chr1",20000,60000);draw();cl=&plot.collections[0];
    assert(cl->sampledCov.empty() && !cl->readQueue.empty());
    // Zooming with the keys across max-view and while beyond it keeps coverage in step with the view
    auto sameAsFresh=[&](){
        Manager::GwPlot fresh("test/test.fa",paths,options,plot.regions,tracks);
        fresh.terminalOutput=false;fresh.setImageSize(1000,700);fresh.makeRasterSurface();
        fresh.opts.max_view=plot.opts.max_view;fresh.processed=false;fresh.drawScreen();
        const auto& a=plot.collections[0];const auto& b=fresh.collections[0];
        return a.covArr==b.covArr && a.sampledCov==b.sampledCov && a.readQueue.size()==b.readQueue.size();
    };
    plot.regionSelection=0;
    plot.regions[0]=Utils::Region("chr1",10000,110000);draw();  // 100 kb: beyond
    assert(!plot.collections[0].sampledCov.empty() && plot.collections[0].readQueue.empty());
    plot.keyPress(plot.opts.zoom_in,0,GLFW_PRESS,0);plot.drawScreen();plot.drawScreen();  // still beyond
    assert(plot.regions[0].end-plot.regions[0].start>50000 && plot.collections[0].sampledStart==plot.regions[0].start);
    assert(sameAsFresh());
    while(plot.regions[0].end-plot.regions[0].start>50000){plot.keyPress(plot.opts.zoom_in,0,GLFW_PRESS,0);plot.drawScreen();plot.drawScreen();}
    assert(plot.collections[0].sampledCov.empty() && !plot.collections[0].readQueue.empty() && !plot.collections[0].covArr.empty());
    assert(sameAsFresh());
    while(plot.regions[0].end-plot.regions[0].start<=50000){plot.keyPress(plot.opts.zoom_out,0,GLFW_PRESS,0);plot.drawScreen();plot.drawScreen();}
    assert(!plot.collections[0].sampledCov.empty() && plot.collections[0].readQueue.empty() && plot.collections[0].covArr.empty());
    assert(sameAsFresh());
    plot.inputText="max-view off";plot.commandProcessed();
    assert(plot.opts.max_view==0);
}

static void testLinkedPanKeepsRows() {
    // Panning with linked reads keeps every shown pair in its row: only pairs that gain a read
    // may move. Linked reads share a row and no row has overlapping groups
    for (int link : {2, 1}) {
        Themes::IniOptions options;options.threads=1;options.link_op=link;
        std::vector<std::string> paths{"test/test.bam"},tracks;
        std::vector<Utils::Region> regions{Utils::Region("chr1",20000,21000)};
        Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
        plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
        plot.regionSelection=0;plot.processed=false;plot.drawScreen();
        using Key=std::pair<std::string,int>;
        auto snap=[&](){std::map<Key,int> m;for(auto&a:plot.collections[0].readQueue)m[{bam_get_qname(a.delegate),(int)a.pos}]=a.y;return m;};
        auto check=[&](const std::map<Key,int>& before){
            const auto after=snap();
            std::set<std::string> grew;
            for(const auto&kv:after) if(!before.count(kv.first)) grew.insert(kv.first.first);
            int shown=0;
            for(const auto&kv:after){
                auto it=before.find(kv.first);
                if(it==before.end()||it->second<0) continue;
                ++shown;
                assert(it->second==kv.second || grew.count(kv.first.first));
            }
            assert(shown>50);
            for(const auto&g:plot.collections[0].linked){
                int row=-1;
                for(const auto*a:g.second){
                    if(a->y<0) continue;
                    assert(row<0||row==a->y);
                    row=a->y;
                }
            }
            std::map<int,std::vector<std::pair<int,int>>> spans;
            for(auto&a:plot.collections[0].readQueue) if(a.y>=0) spans[a.y].push_back({a.cov_start,a.cov_end});
            for(auto&kv:spans){
                auto&v=kv.second;std::sort(v.begin(),v.end());
                for(size_t i=1;i<v.size();++i) assert(v[i]==v[i-1] || v[i].first>v[i-1].second);
            }
        };
        for(int key:{plot.opts.scroll_right,plot.opts.scroll_right,plot.opts.scroll_left,plot.opts.zoom_in,plot.opts.zoom_out}){
            const auto before=snap();
            plot.keyPress(key,0,GLFW_PRESS,0);plot.drawScreen();
            check(before);
        }
        // A mouse drag pans the same way, while dragging and on release
        const double x=500,y=plot.collections[0].yOffset+20;
        auto before=snap();
        plot.mousePos(x,y);plot.xPos_fb=x;plot.yPos_fb=y;
        plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_PRESS,0);
        for(int k=1;k<=6;++k){plot.mousePos(x-k*25,y);plot.drawScreen();check(before);before=snap();}
        plot.xPos_fb=x-150;plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_RELEASE,0);plot.drawScreen();
        check(before);
    }
}

static void testInversionPairLabels() {
    std::string headerText = "@SQ\tSN:chr1\tLN:2000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    // Both reads of a ++ pair are Inversion-F and both of a -- pair Inversion-R, whichever is leftmost
    auto pattern = [&](int flag, int pos, int mpos) {
        std::string seq(50, 'A');
        std::string text = "r\t" + std::to_string(flag) + "\tchr1\t" + std::to_string(pos) + "\t60\t50M\t=\t" +
                           std::to_string(mpos) + "\t0\t" + seq + "\t" + std::string(50, 'I');
        kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
        auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
        Segs::Align a(record); Segs::align_init(&a, 0, false);
        const int p = a.orient_pattern; bam_destroy1(record);
        return p;
    };
    assert(pattern(1 | 64, 100, 900) == Segs::INV_F && pattern(1 | 128, 900, 100) == Segs::INV_F);
    assert(pattern(1 | 16 | 32 | 64, 100, 900) == Segs::INV_R && pattern(1 | 16 | 32 | 128, 900, 100) == Segs::INV_R);
    assert(pattern(1 | 32, 100, 900) == Segs::DEL && pattern(1 | 16, 900, 100) == Segs::DEL);
    assert(pattern(1 | 16, 100, 900) == Segs::DUP && pattern(1 | 32, 900, 100) == Segs::DUP);
    sam_hdr_destroy(header);
}

static void testAlignmentJump() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",21500,22300)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
    auto highlighted=[&](){int h=0;for(auto&cl:plot.collections)for(auto&a:cl.readQueue)if(a.edge_type&Segs::EDGE_HIGHLIGHT)h++;return h;};
    plot.regions[0].sortOption=Utils::SortType::STRAND;plot.processed=false;plot.drawScreen();
    plot.collections[0].vScroll=4;plot.processed=false;plot.drawScreen();
    plot.filters.clear();
    // sim_7915 has a supplementary part at chr1:23501. The jump keeps the grouping, starts at the top
    // and marks the read, also once the next redraw has loaded the reads again
    plot.jumpToAlignment(0,"chr1",23501,23,"sim_7915");plot.drawScreen();plot.processed=false;plot.drawScreen();
    assert(plot.regions[0].start<23501 && plot.regions[0].end>23523);
    assert(plot.regions[0].sortOption==Utils::SortType::STRAND && plot.collections[0].vScroll==0 && highlighted()>0);
    plot.collections[0].vScroll=1;
    // Back to the first part: the view comes back as it was left, scroll included
    plot.jumpToAlignment(0,"chr1",21875,127,"sim_7915");plot.drawScreen();
    assert(plot.regions[0].start==21500 && plot.regions[0].end==22300);
    assert(plot.regions[0].sortOption==Utils::SortType::STRAND && plot.collections[0].vScroll==4 && highlighted()>0);
    plot.jumpToAlignment(0,"chr1",23501,23,"sim_7915");plot.drawScreen();
    assert(plot.collections[0].vScroll==1);
}

static void testAlignmentJumpScrolls() {
    // A part of a split read, or a mate, that is stacked below the rows shown is scrolled to
    for (auto sort:{Utils::SortType::NONE,Utils::SortType::STRAND}) {
        Themes::IniOptions options;options.threads=1;options.ylim=4;
        std::vector<std::string> paths{"test/test.bam"},tracks;
        std::vector<Utils::Region> regions{Utils::Region("chr1",21500,22300),Utils::Region("chr1",21000,21300)};
        Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
        plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
        for(auto&r:plot.regions)r.sortOption=sort;
        plot.processed=false;plot.drawScreen();
        struct Hidden{std::string qname,mate;int pos,mpos,len;};
        std::vector<Hidden> hidden;
        for(auto&a:plot.collections[0].readQueue)if(a.y==-1)
            hidden.push_back({bam_get_qname(a.delegate),"",(int)a.delegate->core.pos,(int)a.delegate->core.mpos,(int)(a.reference_end-a.pos)});
        assert(hidden.size()>10);
        auto row=[&](int pos,const std::string&qname){for(auto&a:plot.collections[0].readQueue)
            if(a.delegate->core.pos==pos&&qname==bam_get_qname(a.delegate))return a.y;return -3;};
        int scrolled=0;
        for(size_t i=0;i<hidden.size();i+=hidden.size()/8+1){
            const auto&h=hidden[i];
            plot.alignmentJumpViews.clear();
            plot.jumpToAlignment(0,"chr1",h.pos+1,h.len,h.qname);plot.drawScreen();
            const int y=row(h.pos,h.qname);
            assert(y>=0&&y<plot.collections[0].rowLimit(plot.opts.ylim));
            assert(plot.collections[0].rowLimit(plot.opts.ylim)<=4&&plot.collections[1].vScroll==0);
            scrolled+=plot.collections[0].vScroll>0;
        }
        assert(scrolled>0);
    }
}

static void testSortAllRegions() {
    // A sort reaches every region shown side by side and every BAM pane, not only the
    // selected region; re-stacking rows keeps each region's own sort
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam","test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",21000,23000),Utils::Region("chr1",57000,59000)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1200,700);plot.makeRasterSurface();
    plot.regionSelection=0;plot.processed=false;plot.drawScreen();
    // Grouped by strand: no row holds reads of both strands
    auto byStrand=[&](const Segs::ReadCollection& cl){
        std::map<int,int> rows;int shown=0;
        for(const auto&a:cl.readQueue){
            if(a.y<0) continue;
            ++shown;
            const int s=(a.delegate->core.flag&BAM_FREVERSE)?2:1;
            rows[a.y]|=s;
            if(rows[a.y]==3) return false;
        }
        return shown>50;
    };
    auto run=[&](const std::string& c){plot.inputText=c;plot.commandProcessed();plot.processed=false;plot.drawScreen();};
    assert(plot.collections.size()==4);
    for(const auto&cl:plot.collections) assert(!byStrand(cl));
    run("sort strand");
    for(const auto&r:plot.regions) assert(r.sortOption==Utils::SortType::STRAND);
    for(const auto&cl:plot.collections) assert(byStrand(cl));
    // A position sorts only the regions holding it, keeping their grouping
    run("sort 58000");
    assert(plot.regions[0].sortOption==Utils::SortType::STRAND);
    assert(plot.regions[1].sortOption==Utils::SortType::STRAND_AND_POS && plot.regions[1].sortPos==58000);
    for(const auto&cl:plot.collections) assert(byStrand(cl));
    run("sort hap");
    for(const auto&r:plot.regions) assert(r.sortOption==Utils::SortType::HP);
    // Re-stacking rows uses each collection's own region sort, whichever region is selected
    plot.regions[0].sortOption=Utils::SortType::NONE;plot.regions[1].sortOption=Utils::SortType::STRAND;
    plot.processed=false;plot.drawScreen();
    for(int sel:{0,1}){
        plot.regionSelection=sel;
        plot.setVScroll(1);plot.drawScreen();
        plot.restackAlignments();plot.drawScreen();
        for(const auto&cl:plot.collections) assert(byStrand(cl)==(cl.regionIdx==1));
        plot.setVScroll(0);plot.drawScreen();
    }
    run("sort");
    for(const auto&r:plot.regions) assert(r.sortOption==Utils::SortType::NONE);
}

static void testPageScroll() {
    // In the interactive single view, panes that need more height than the window has make a
    // page that scrolls between the reference rows and the slider; headless drawing never does
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths(6,"test/test.bam"),tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",21000,23000)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,700);plot.makeRasterSurface();
    plot.processed=false;plot.drawScreen();
    assert(plot.pageExtra==0 && plot.pageScroll==0 && plot.drawingWidth()==plot.fb_width);
    plot.showUIOverlay=true;plot.layoutChanged();plot.processed=false;plot.drawScreen();
    const float ms=std::max(1.f,plot.monitorScale);
    assert(plot.drawingWidth()==plot.fb_width-(int)(Manager::GwPlot::PAGE_SCROLLBAR_PX*ms));
    plot.mode=Manager::TILED;assert(plot.drawingWidth()==plot.fb_width && !plot.pageScrollEnabled());  // tiles never scroll
    plot.mode=Manager::SINGLE;
    assert(plot.pageExtra>0 && plot.panes.size()==6);
    for(const auto&p:plot.panes) assert(p.covH+p.readH>=Manager::GwPlot::MIN_PANE_PX*ms-1);
    // The page ends pageExtra below the window
    assert(std::abs(plot.panes.back().readTop+plot.panes.back().readH-(plot.pageViewBottom()+plot.pageExtra))<1.f);
    // Pixels of the fixed rows above and below the page, unscrolled
    const size_t rowBytes=(size_t)plot.fb_width*4;
    auto band=[&](float y0,float y1){
        return std::vector<char>(plot.pixelMemory.begin()+(size_t)std::ceil(y0)*rowBytes,
                                 plot.pixelMemory.begin()+(size_t)std::floor(y1)*rowBytes);};
    const auto head=band(0,plot.pageViewTop()),foot=band(plot.pageViewBottom()+1,plot.fb_height);
    // Scrolling moves the panes and their collections, clamped to the page
    const float top2=plot.panes[2].top;
    plot.setPageScroll(100);plot.drawScreen();
    assert(plot.pageScroll==100 && std::abs(plot.panes[2].top-(top2-100))<1e-3);
    for(const auto&cl:plot.collections) assert(std::abs(cl.paneTop-plot.panes[cl.slot].top)<1e-3);
    plot.setPageScroll(1e9f);assert(plot.pageScroll==plot.pageExtra);
    plot.setPageScroll(-5);assert(plot.pageScroll==0);
    // At the foot of the page: the last pane shows; nothing hit under the fixed rows
    plot.setPageScroll(plot.pageExtra);plot.drawScreen();
    assert(plot.paneAt(plot.pageViewBottom()-5)==5 && plot.paneAt(plot.pageViewTop()-1)==-1);
    // Reads scrolled under the reference rows and the slider are not drawn over them
    assert(band(0,plot.pageViewTop())==head && band(plot.pageViewBottom()+1,plot.fb_height)==foot);
    // The reads are kept on the page raster: scrolling in steps shows the same pixels as a fresh draw
    assert(plot.pageSurface && plot.pageSurfaceValid);
    plot.setPageScroll(0);plot.drawScreen();
    for(int y=0;y<=(int)plot.pageExtra;y+=37){plot.setPageScroll((float)y);plot.drawScreen();}
    plot.setPageScroll(plot.pageExtra-50);plot.drawScreen();
    const std::vector<char> stepped=plot.pixelMemory;
    plot.layoutChanged();plot.drawScreen();
    assert(plot.pixelMemory==stepped);
    // Shift + Page Down / Up scroll the page
    plot.setPageScroll(0);plot.regionSelection=0;
    plot.keyPress(GLFW_KEY_PAGE_DOWN,0,GLFW_PRESS,GLFW_MOD_SHIFT);assert(plot.pageScroll>0);
    plot.keyPress(GLFW_KEY_PAGE_UP,0,GLFW_PRESS,GLFW_MOD_SHIFT);assert(plot.pageScroll==0);
    // A taller window holds every pane: no page, and nothing scrolled
    plot.setPageScroll(plot.pageExtra);
    plot.setImageSize(1000,2200);plot.makeRasterSurface();plot.layoutChanged();plot.drawScreen();
    assert(plot.pageExtra==0 && plot.pageScroll==0);
    assert(plot.drawingWidth()==plot.fb_width && plot.pageScrollBarWidth()==0);  // and no scroll bar
    {
        // The line between the alignments and the tracks trades height between the lowest pane
        // and the first track only; the grip at the page's foot sizes the last track and the page
        std::vector<std::string> one{"test/test.bam"},trk{"test/a.bed","test/test.bed"};
        Manager::GwPlot g("test/test.fa",one,options,regions,trk);
        g.terminalOutput=false;g.resizeCanvas(1000,800);g.showUIOverlay=true;g.processed=false;g.drawScreen();
        auto drag=[&](float y0,float y1){
            g.pointerEvent("move",400,y0,0,0,0,0);g.pointerEvent("press",400,y0,GLFW_MOUSE_BUTTON_LEFT,0,0,0);
            const int n=(int)std::fabs(y1-y0);
            for(int k=1;k<=n;++k)g.pointerEvent("move",400,y0+(y1-y0)*k/n,0,0,0,0);
            g.pointerEvent("release",400,y1,GLFW_MOUSE_BUTTON_LEFT,0,0,0);g.processed=true;g.drawScreen();};
        auto paneH=[&]{return g.panes[0].covH+g.panes[0].readH;};
        assert(g.pageExtra==0 && g.pageScrollBarWidth()==0 && g.pageFootGripShown());
        const float t0=g.tracks[0].px_height,t1=g.tracks[1].px_height,p0=paneH();
        float y=g.tracksTop();drag(y,y-100);
        assert(std::abs(paneH()-(p0-100))<1 && std::abs(g.tracks[0].px_height-(t0+100))<1);
        assert(std::abs(g.tracks[1].px_height-t1)<1 && g.pageExtra==0);
        y=g.tracksTop();drag(y,y+100);
        assert(std::abs(paneH()-p0)<1 && std::abs(g.tracks[0].px_height-t0)<1);
        // The grip up: the last track shrinks and the pane takes the room, as the page fills the window
        float foot=g.pageFootY();
        assert(std::abs(foot-g.pageViewBottom())<1);
        g.beginPageFootDrag(foot);g.dragPageFoot(foot-40);g.drawScreen();
        assert(std::abs(g.tracks[1].px_height-(t1-40))<1 && std::abs(paneH()-(p0+40))<1 && g.pageExtra==0);
        // The grip down: the last track grows and the page runs on below the window
        const float p1=paneH(),h1=g.tracks[1].px_height;
        foot=g.pageFootY();g.beginPageFootDrag(foot);
        for(int k=0;k<20;++k){g.dragPageFoot(foot+3);g.drawScreen();}
        assert(g.pageGrow>0 && g.pageExtra==g.pageGrow && g.pageScrollBarWidth()>0);
        assert(std::abs(g.tracks[1].px_height-(h1+g.pageGrow))<1 && std::abs(paneH()-p1)<1);
        assert(g.pageFootY()<=g.pageViewBottom() && g.pageFootGripShown());  // kept in view
        // And back up past where it started: the page fits the window again
        foot=g.pageFootY();g.beginPageFootDrag(foot);g.dragPageFoot(foot-g.pageGrow-20);g.drawScreen();
        assert(g.pageGrow==0 && g.pageExtra==0 && g.pageScrollBarWidth()==0);
    }
    std::cout<<"Page scroll: ok\n";
}

// The tab at the foot of the page, driven through ImGui as a pointer would: it stays up while the
// pointer is over it (it used to hide itself there, so it flickered and could not be grabbed),
// and dragging it down grows the last track and runs the page on below the window
static void testPageFootTab() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> one{"test/test.bam"},trk{"test/a.bed","test/test.bed"};
    std::string reg="chr1:21000-23000";std::vector<Utils::Region> regions{Utils::parseRegion(reg)};
    Manager::GwPlot g("test/test.fa",one,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1000,800);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    ImGui::CreateContext();
    auto& io=ImGui::GetIO();
    io.IniFilename=nullptr;io.DisplaySize={1000,800};io.DeltaTime=1.0f/60;
    unsigned char* pixels;int w,h;io.Fonts->GetTexDataAsRGBA32(&pixels,&w,&h);
    const float ms=std::max(1.0f,g.monitorScale);
    auto frame=[&]{ImGui::NewFrame();Menu::drawImGuiPageFootGrip(&g);ImGui::Render();};
    auto shown=[&]{ImGuiWindow* tab=ImGui::FindWindowByName("##page_foot_tab");return tab&&tab->Active;};
    // Away from the foot: a small arrow by default (narrower than the tab), and nothing with hide_icons
    auto drawnWidth=[&]{float lo=1e9f,hi=-1e9f;
        for(auto& v:ImGui::FindWindowByName("##page_foot_tab")->DrawList->VtxBuffer){lo=std::min(lo,v.pos.x);hi=std::max(hi,v.pos.x);}
        return hi-lo;};
    io.AddMousePosEvent(500,100);frame();frame();
    assert(shown() && drawnWidth()>4 && drawnWidth()<24);
    io.AddMousePosEvent(500,g.pageFootY()/ms-6);frame();frame();
    assert(shown() && drawnWidth()>50);
    io.AddMousePosEvent(500,100);for(int k=0;k<12;++k)frame();
    assert(drawnWidth()>50);  // stays a little after the pointer leaves
    for(int k=0;k<40;++k)frame();
    assert(drawnWidth()<24);
    g.opts.hide_icons=true;frame();
    assert(!shown());
    // Near the foot, anywhere across: the tab shows, centred, and stays up over itself
    const float foot=g.pageFootY()/ms;
    io.AddMousePosEvent(150,foot-20);frame();assert(shown());
    io.AddMousePosEvent(500,foot-6);
    for(int k=0;k<4;++k){frame();assert(shown());}
    ImGuiWindow* tab=ImGui::FindWindowByName("##page_foot_tab");
    assert(std::abs(tab->Pos.x+tab->Size.x*0.5f-g.drawingWidth()/ms*0.5f)<1);
    // Drag it down: the last track grows by what the page grows
    const float h1=g.tracks[1].px_height,pane=g.panes[0].covH+g.panes[0].readH;
    io.AddMouseButtonEvent(0,true);frame();
    for(int k=1;k<=30;++k){io.AddMousePosEvent(500,foot-6+k);frame();}
    io.AddMouseButtonEvent(0,false);frame();
    assert(g.pageGrow>0 && g.pageExtra==g.pageGrow && g.pageScrollBarWidth()>0);
    assert(std::abs(g.tracks[1].px_height-(h1+g.pageGrow))<1 && std::abs(g.panes[0].covH+g.panes[0].readH-pane)<1);
    // And up again: back to a page that fits the window
    const float foot2=g.pageFootY()/ms;
    io.AddMousePosEvent(500,foot2-6);frame();frame();assert(shown());
    io.AddMouseButtonEvent(0,true);frame();
    for(int k=1;k<=60;++k){io.AddMousePosEvent(500,foot2-6-k);frame();}
    io.AddMouseButtonEvent(0,false);frame();
    assert(g.pageGrow==0 && g.pageExtra==0);
    ImGui::DestroyContext();
    std::cout<<"Page foot tab: ok\n";
}

// Buttons that open near the pointer are marked by a small arrow while they are not shown, unless
// hide_icons is on; and a short or partly scrolled track at the bottom keeps its buttons
static void testIconHints() {
    Themes::IniOptions options;options.threads=1;options.data_labels=true;
    assert(!options.hide_icons);
    std::vector<std::string> one{"test/test.bam"},trk{"test/a.bed","test/test.bed"};
    std::string reg="chr1:21000-23000";std::vector<Utils::Region> regions{Utils::parseRegion(reg)};
    Manager::GwPlot g("test/test.fa",one,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1000,800);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    ImGui::CreateContext();
    auto& io=ImGui::GetIO();
    io.IniFilename=nullptr;io.DisplaySize={1000,800};io.DeltaTime=1.0f/60;
    unsigned char* pixels;int w,h;io.Fonts->GetTexDataAsRGBA32(&pixels,&w,&h);
    const float ms=std::max(1.0f,g.monitorScale);
    auto frame=[&]{ImGui::NewFrame();bool redraw=false;
        Menu::drawImGuiDataLabels(&g,g.gap,g.fonts.overlayHeight,redraw);
        Menu::drawImGuiAlignmentScrollbars(&g);Menu::drawImGuiYlimBox(&g);ImGui::Render();};
    auto win=[&](const std::string& name)->ImGuiWindow*{auto* x=ImGui::FindWindowByName(name.c_str());return x&&x->Active?x:nullptr;};
    auto point=[&](ImVec2 p){io.AddMousePosEvent(p.x,p.y);for(int k=0;k<3;++k)frame();};
    auto centre=[&](const char* name){assert(win(name));return win(name)->Rect().GetCenter();};
    const ImVec2 away(500,300);
    auto leave=[&]{point(away);for(int k=0;k<60;++k)frame();};
    leave();
    for(const char* n:{"##datalabel_more_bam0","##datalabel_more_trk0","##datalabel_more_trk1","##ylim_box_more_0"}) assert(win(n));
    for(const char* n:{"##datalabel_close_bam0","##datalabel_close_trk0","##datalabel_close_trk1","##ylim_box","##alignment_scroll_0"}) assert(!win(n));
    // The buttons take the arrow's place, and ignore the tap that opened them but not the next one
    const ImVec2 mark=centre("##datalabel_more_trk0");
    point(mark);
    assert(win("##datalabel_close_trk0") && win("##datalabel_hide_trk0") && !win("##datalabel_close_trk1"));
    assert(!win("##datalabel_more_trk0") && win("##datalabel_close_trk0")->Rect().Contains(mark));
    auto tap=[&]{io.AddMouseButtonEvent(0,true);frame();io.AddMouseButtonEvent(0,false);frame();frame();};
    tap();assert(g.tracks.size()==2 && !win("Close track?"));
    for(int k=0;k<30;++k)frame();
    tap();assert(win("Close track?"));
    io.AddKeyEvent(ImGuiKey_Escape,true);frame();io.AddKeyEvent(ImGuiKey_Escape,false);frame();frame();
    assert(!win("Close track?") && g.tracks.size()==2);
    point(mark);
    point(centre("##datalabel_hide_trk0"));assert(win("##datalabel_hide_trk0"));  // still open over the buttons
    // They stay a little after the pointer leaves, unless it goes to another name
    for(int k=0;k<3;++k)point(away);
    assert(win("##datalabel_close_trk0") && !win("##datalabel_more_trk0"));
    leave();assert(!win("##datalabel_close_trk0") && win("##datalabel_more_trk0"));
    point(mark);point(centre("##datalabel_more_trk1"));
    assert(win("##datalabel_close_trk1") && !win("##datalabel_close_trk0"));
    leave();
    // The one by the reads opens the row limit box and the scroll bar
    const ImVec2 paneMark=centre("##ylim_box_more_0");
    const int ylim=g.opts.ylim;
    point(paneMark);
    assert(win("##ylim_box") && win("##alignment_scroll_0") && !win("##ylim_box_more_0"));
    assert(win("##ylim_box")->Rect().Contains(paneMark));
    tap();assert(g.opts.ylim==ylim);
    leave();assert(!win("##ylim_box") && !win("##alignment_scroll_0"));

    // A bottom track too short for its name, or with only its top in view, keeps its buttons, in view
    const float foot=g.pageViewBottom()/ms;
    auto reachable=[&]{
        leave();
        assert(win("##datalabel_more_trk1") && win("##datalabel_more_trk1")->Rect().Max.y<=foot+1);
        point(centre("##datalabel_more_trk1"));
        assert(win("##datalabel_close_trk1") && !win("##datalabel_close_trk0"));
        const ImRect c=win("##datalabel_close_trk1")->Rect();
        assert(c.Max.y<=foot+1 && c.GetHeight()>=14);
        point(centre("##datalabel_hide_trk1"));assert(win("##datalabel_hide_trk1"));
    };
    const float savedTabix=g.totalTabixY;
    const auto h0=g.tracks[0].px_height,h1=g.tracks[1].px_height;
    g.tracks[0].px_height=60*ms;g.tracks[1].px_height=20*ms;g.totalTabixY=80*ms;reachable();
    g.tracks[1].px_height=100*ms;g.totalTabixY=75*ms;reachable();  // 15 of its 100 in view
    g.opts.data_labels=false;reachable();g.opts.data_labels=true;
    g.totalTabixY=60*ms;leave();assert(!win("##datalabel_more_trk1"));  // all below the view
    g.tracks[0].px_height=h0;g.tracks[1].px_height=h1;g.totalTabixY=savedTabix;

    // A pane whose name has scrolled off the top keeps them too, at the top of the view
    {
        std::vector<std::string> three{"test/test.bam","test/test.bam","test/test.bam"},none;
        std::vector<Utils::Region> rs{Utils::parseRegion(reg)};
        Manager::GwPlot p("test/test.fa",three,options,rs,none);
        p.terminalOutput=false;p.resizeCanvas(1000,500);p.showUIOverlay=true;p.processed=false;p.drawScreen();
        assert(p.pageExtra>100*ms);
        p.setPageScroll(100*ms);p.drawScreen();
        for(int k=0;k<3;++k){ImGui::NewFrame();bool redraw=false;
            Menu::drawImGuiDataLabels(&p,p.gap,p.fonts.overlayHeight,redraw);ImGui::Render();}
        ImGuiWindow* top=win("##datalabel_more_bam0");
        assert(top && top->Pos.y>=p.pageViewTop()/ms-1 && top->Pos.y<p.pageViewTop()/ms+20);
        assert(!win("##datalabel_bam0"));
        frame();frame();
    }

    // hide_icons: nothing at rest, and the buttons right beside the name near the pointer
    g.opts.hide_icons=true;leave();
    for(const char* n:{"##datalabel_more_bam0","##datalabel_more_trk0","##ylim_box_more_0","##datalabel_close_trk0","##ylim_box"}) assert(!win(n));
    point(centre("##datalabel_trk0"));
    assert(win("##datalabel_close_trk0") && std::abs(win("##datalabel_close_trk0")->Pos.x-win("##datalabel_trk0")->Rect().Max.x-2)<=1);
    ImGui::DestroyContext();
    std::cout<<"Icon hints: ok\n";
}

// mouse_wheel = scroll: the wheel scrolls the reads of the pane under the pointer, then the page
// once they can go no further; zoom (the default) and ctrl + wheel zoom
static void testWheelScroll() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> bams{"test/test.bam","test/test.bam","test/test.bam"},trk;
    std::string reg="chr1:21000-23000";std::vector<Utils::Region> regions{Utils::parseRegion(reg)};
    Manager::GwPlot g("test/test.fa",bams,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1000,500);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    ImGui::CreateContext();
    auto& io=ImGui::GetIO();
    io.IniFilename=nullptr;io.DisplaySize={1000,500};io.DeltaTime=1.0f/60;
    unsigned char* pixels;int w,h;io.Fonts->GetTexDataAsRGBA32(&pixels,&w,&h);
    const float ms=std::max(1.0f,g.monitorScale);
    auto pointAt=[&](float x,float y){io.AddMousePosEvent(x/ms,y/ms);ImGui::NewFrame();ImGui::Render();};
    assert(g.pageExtra>0);  // three panes of 160 do not fit: the page scrolls
    const auto &p1=g.panes[1];
    pointAt(400,p1.readTop+p1.readH*0.5f);
    int idx=-1;
    for(size_t i=0;i<g.collections.size();++i) if(g.collections[i].slot==1) idx=(int)i;
    assert(idx>=0);
    // Zoom by default: the wheel changes the region, not the rows
    const int span=g.regions[0].end-g.regions[0].start;
    g.scrollGesture(0,-1);g.drawScreen();
    assert(g.regions[0].end-g.regions[0].start!=span && g.collections[idx].vScroll==0);
    g.regions[0]=Utils::parseRegion(reg);g.processed=false;g.drawScreen();
    // Scroll: three rows a notch, in the pane under the pointer only
    g.opts.wheel_scrolls=true;
    pointAt(400,g.panes[1].readTop+g.panes[1].readH*0.5f);
    g.scrollGesture(0,-1);
    assert(g.collections[idx].vScroll==3 && g.regions[0].end-g.regions[0].start==span);
    for(size_t i=0;i<g.collections.size();++i) if((int)i!=idx) assert(g.collections[i].vScroll==0);
    g.scrollGesture(0,-0.2);assert(g.collections[idx].vScroll==3);  // part of a row waits
    g.scrollGesture(0,-0.2);assert(g.collections[idx].vScroll==4);
    g.scrollGesture(0,2);g.drawScreen();assert(g.collections[idx].vScroll==0);
    // At the top of the reads, the page scrolls instead
    g.setPageScroll(g.pageExtra);g.drawScreen();
    pointAt(400,g.panes[1].readTop+g.panes[1].readH*0.5f);
    const float before=g.pageScroll;
    g.scrollGesture(0,1);
    assert(g.collections[idx].vScroll==0 && g.pageScroll<before);
    // Ctrl + wheel zooms
    const float wy=g.panes[1].readTop+g.panes[1].readH*0.5f;
    g.pointerEvent("wheel",400,wy,0,GLFW_MOD_CONTROL,0,-1);g.drawScreen();
    assert(g.regions[0].end-g.regions[0].start!=span);
    ImGui::DestroyContext();
    std::cout<<"Wheel scroll: ok\n";
}

// The selector in Tools > Markers & ROI: armed, a drag across the plot marks a region of
// interest and a click places a marker, without moving the view; Esc puts it down
static void testPlotPick() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> bams{"test/test.bam"},trk;
    std::string reg="chr1:21000-23000";std::vector<Utils::Region> regions{Utils::parseRegion(reg)};
    Manager::GwPlot g("test/test.fa",bams,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1000,600);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    using Pick=Manager::GwPlot::PlotPick;
    const float y=g.panes[0].readTop+g.panes[0].readH*0.5f;
    auto drag=[&](float x0,float x1){
        g.pointerEvent("move",x0,y,0,0,0,0);g.pointerEvent("press",x0,y,GLFW_MOUSE_BUTTON_LEFT,0,0,0);
        const int n=(int)std::fabs(x1-x0);
        for(int k=1;k<=n;++k)g.pointerEvent("move",x0+(x1-x0)*k/(float)std::max(n,1),y,0,0,0,0);
        g.pointerEvent("release",x1,y,GLFW_MOUSE_BUTTON_LEFT,0,0,0);g.drawScreen();};
    auto rois=[&]{std::vector<std::pair<int,int>> out;
        for(auto&t:g.tracks) if(t.kind==HGW::FType::ROI) for(auto&kv:t.allBlocks)
            for(size_t i=0;i<kv.second.starts.size();++i) out.emplace_back(kv.second.starts[i],kv.second.ends[i]);
        return out;};
    // Armed for a region: the drag marks it and the view stays where it was
    g.plotPick=Pick::ROI;g.plotPickName="picked";
    const int a=g.basePosAt(0,300),b=g.basePosAt(0,500);
    drag(300,500);
    assert(g.regions[0].start==21000 && g.regions[0].end==23000);
    auto r=rois();
    assert(r.size()==1 && std::abs(r[0].first-a)<=1 && std::abs(r[0].second-b)<=1);
    assert(g.plotPick==Pick::NONE && !g.plotPickDragging);  // one pick per arming
    // Not armed: the same drag pans as usual, and marks nothing
    drag(300,500);
    assert(g.regions[0].start!=21000 && rois().size()==1);
    g.regions[0]=Utils::parseRegion(reg);g.processed=false;g.drawScreen();
    // Armed for a marker: a click places it under the pointer
    g.plotPick=Pick::MARKER;
    const int m=g.basePosAt(0,420);
    drag(420,420);
    assert(g.markers.size()==1 && g.markers[0].chrom=="chr1" && std::abs(g.markers[0].start-m)<=1);
    // A click with the region selector marks nothing; Esc puts the selector down
    g.plotPick=Pick::ROI;drag(600,600);
    assert(rois().size()==1 && g.plotPick==Pick::NONE);
    g.plotPick=Pick::ROI;g.keyPress(GLFW_KEY_ESCAPE,0,GLFW_PRESS,0);
    assert(g.plotPick==Pick::NONE);
    // A region of interest in its own colour: from the selector, and from the command
    auto colours=[&]{std::vector<std::pair<std::string,uint32_t>> out;
        for(auto&t:g.tracks) if(t.kind==HGW::FType::ROI) for(auto&kv:t.allBlocks)
            for(auto&b:kv.second.data) out.emplace_back(b.name,b.colour);
        return out;};
    g.plotPick=Pick::ROI;g.plotPickName="";g.plotPickColour=0xFF00FF00u;
    drag(650,800);
    bool green=false;for(auto&c:colours()) if(c.second==0xFF00FF00u) green=true;
    assert(green && colours().size()==2);
    std::string cmd="roi chr1:22000-22100 named #FF000080";
    std::ostringstream sink;Commands::run_command_map(&g,cmd,sink);
    bool red=false;for(auto&c:colours()) if(c.first=="named" && c.second==0x80FF0000u) red=true;
    assert(red);
    // The block is drawn in it: pure green pixels in the ROI track
    g.processed=false;g.drawScreen();
    const size_t rowBytes=(size_t)g.fb_width*4;bool seen=false;
    for(size_t i=0;i+3<g.pixelMemory.size()&&!seen;i+=4){
        const auto*px=(const unsigned char*)&g.pixelMemory[i];
        if(px[1]==255 && px[0]==0 && px[2]==0) seen=true;}
    (void)rowBytes;assert(seen);
    std::cout<<"Plot pick: ok\n";
}

// The number at the top of a coverage track sets that file's coverage scale: click it, type, Enter.
// A higher top draws the same coverage lower; empty goes back to following the data
static void testCoverageMaxLabel() {
    Themes::IniOptions options;options.threads=1;options.theme=Themes::IgvTheme();options.theme.setAlphas();
    std::vector<std::string> bams{"test/test.bam"},trk;
    std::string reg="chr1:21000-23000";std::vector<Utils::Region> regions{Utils::parseRegion(reg)};
    Manager::GwPlot g("test/test.fa",bams,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1000,600);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    ImGui::CreateContext();
    auto& io=ImGui::GetIO();
    io.IniFilename=nullptr;io.DisplaySize={1000,600};io.DeltaTime=1.0f/60;
    unsigned char* pixels;int w,h;io.Fonts->GetTexDataAsRGBA32(&pixels,&w,&h);
    const float ms=std::max(1.0f,g.monitorScale);
    auto frame=[&]{ImGui::NewFrame();bool redraw=false;Menu::drawImGuiDataLabels(&g,g.gap,g.fonts.overlayHeight,redraw);ImGui::Render();};
    // How much of the coverage band is filled with the coverage colour: less when the scale is higher
    const auto& cl0=g.collections[0];
    auto covArea=[&]{
        g.processed=false;g.drawScreen();
        const SkColor cc=g.opts.theme.fcCoverage.getColor();
        int n=0;
        for(int y=(int)cl0.paneTop;y<(int)(cl0.paneTop+cl0.covH);++y)
            for(int x=(int)cl0.xOffset;x<(int)(cl0.xOffset+cl0.regionPixels);++x){
                const auto*px=(const unsigned char*)&g.pixelMemory[((size_t)y*g.fb_width+x)*4];
                if(px[0]==SkColorGetB(cc)&&px[1]==SkColorGetG(cc)&&px[2]==SkColorGetR(cc)) ++n;}
        return n;};
    const int autoArea=covArea();
    assert(autoArea>0 && g.bamCovMax(0)==0);
    // Click the number, type 200, Enter
    const float baseline=cl0.paneTop+cl0.covH*0.95f*0.3f+g.fonts.overlayHeight;
    const ImVec2 at((cl0.xOffset+10*ms)/ms,(baseline-g.fonts.overlayHeight*0.5f)/ms);
    io.AddMousePosEvent(at.x,at.y);frame();frame();
    io.AddMouseButtonEvent(0,true);frame();io.AddMouseButtonEvent(0,false);frame();frame();frame();
    io.AddInputCharactersUTF8("200");frame();
    io.AddKeyEvent(ImGuiKey_Enter,true);frame();io.AddKeyEvent(ImGuiKey_Enter,false);frame();
    assert(g.bamCovMax(0)==200);
    const int fixedArea=covArea();
    assert(fixedArea>0 && fixedArea*2<autoArea);  // a scale of 200 over a peak of 38: much lower
    // Empty goes back to the data's scale
    io.AddMousePosEvent(at.x,at.y);frame();frame();
    io.AddMouseButtonEvent(0,true);frame();io.AddMouseButtonEvent(0,false);frame();frame();frame();
    for(int k=0;k<4;++k){io.AddKeyEvent(ImGuiKey_Backspace,true);frame();io.AddKeyEvent(ImGuiKey_Backspace,false);frame();}
    io.AddKeyEvent(ImGuiKey_Enter,true);frame();io.AddKeyEvent(ImGuiKey_Enter,false);frame();
    assert(g.bamCovMax(0)==0 && covArea()==autoArea);
    ImGui::DestroyContext();
    std::cout<<"Coverage max label: ok\n";
}

// Zoom out / in buttons beside each region's location box: the keyboard's zoom, for that region
static void testRegionZoomButtons() {
    Themes::IniOptions options;options.threads=1;options.theme=Themes::IgvTheme();options.theme.setAlphas();
    std::vector<std::string> bams{"test/test.bam"},trk;
    std::string r1="chr1:21000-23000",r2="chr1:30000-34000";
    std::vector<Utils::Region> regions{Utils::parseRegion(r1),Utils::parseRegion(r2)};
    Manager::GwPlot g("test/test.fa",bams,options,regions,trk);
    g.terminalOutput=false;g.resizeCanvas(1400,600);g.showUIOverlay=true;g.processed=false;g.drawScreen();
    ImGui::CreateContext();
    auto& io=ImGui::GetIO();
    io.IniFilename=nullptr;io.DisplaySize={1400/std::max(1.f,g.monitorScale),600/std::max(1.f,g.monitorScale)};io.DeltaTime=1.0f/60;
    unsigned char* pixels;int w,h;io.Fonts->GetTexDataAsRGBA32(&pixels,&w,&h);
    auto frame=[&]{ImGui::NewFrame();bool redraw=false;Menu::drawImGuiTopMenu(&g,g.gap,g.fonts.overlayHeight,redraw);ImGui::Render();};
    frame();frame();
    ImGuiWindow* win=ImGui::FindWindowByName("##RegionBoxes");
    assert(win);
    // Find each button by hovering along the bar
    auto find=[&](const char* id){
        const ImGuiID want=win->GetID(id);
        for(float x=0;x<io.DisplaySize.x;x+=2){
            io.AddMousePosEvent(x,win->Pos.y+4);frame();
            if(ImGui::GetHoveredID()==want) return x;}
        return -1.f;};
    const float out0=find("##zoomout0"),in0=find("##zoomin0"),out1=find("##zoomout1"),in1=find("##zoomin1");
    assert(out0>=0 && in0>out0 && out1>in0 && in1>out1);
    // Side by side, zoom out then in, inside each region's column
    const float col1=g.regionLeft(1)/std::max(1.f,g.monitorScale);
    assert(in0<col1 && out1>col1 && in0-out0<4*g.fonts.overlayHeight && in1-out1<4*g.fonts.overlayHeight);
    // Every top-bar button explains itself after a short hover
    auto tooltipAt=[&](float x,float y){
        io.AddMousePosEvent(x,y);
        for(int k=0;k<40;++k) frame();
        ImGuiWindow* tip=ImGui::FindWindowByName("##Tooltip_00");
        return tip && tip->Active;};
    ImGuiWindow* menu=ImGui::FindWindowByName("##TopMenu");
    assert(menu);
    auto findIn=[&](ImGuiWindow* wnd,const char* id,float y){
        const ImGuiID want=wnd->GetID(id);
        for(float x=0;x<io.DisplaySize.x;x+=2){
            io.AddMousePosEvent(x,y);frame();
            if(ImGui::GetHoveredID()==want) return x;}
        return -1.f;};
    const float menuY=menu->Pos.y+4;
    for(const char* id:{"##hamburger","##viewbtn"}){const float x=findIn(menu,id,menuY);assert(x>=0 && tooltipAt(x,menuY));}
    for(const char* id:{"##close0","##dup0"}){const float x=findIn(win,id,win->Pos.y+4);assert(x>=0 && tooltipAt(x,win->Pos.y+4));}
    assert(tooltipAt(out0,win->Pos.y+4) && tooltipAt(in0,win->Pos.y+4));
    auto click=[&](float x){io.AddMousePosEvent(x,win->Pos.y+4);frame();
        io.AddMouseButtonEvent(0,true);frame();io.AddMouseButtonEvent(0,false);frame();};
    const int span0=g.regions[0].end-g.regions[0].start,span1=g.regions[1].end-g.regions[1].start;
    click(out0);
    assert(g.regions[0].end-g.regions[0].start>span0 && g.regions[1].end-g.regions[1].start==span1);
    click(in1);
    assert(g.regions[1].end-g.regions[1].start<span1 && g.regionSelection==1);
    // Zoom in on the first again: back near where it was
    click(in0);
    assert(g.regions[0].end-g.regions[0].start<span0+span0/2);
    ImGui::DestroyContext();
    std::cout<<"Region zoom buttons: ok\n";
}

// The interface keeps its size in a laptop sized window and grows in a large one, unless a scale is set
static void testInterfaceScale() {
    Themes::IniOptions options;options.threads=1;
    assert(options.expand_tracks && options.system_font_size && options.ui_scale==0);
    std::vector<std::string> paths,tracks;std::vector<Utils::Region> regions;
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;
    float room=0;
    for(auto size:{std::pair<int,int>{1366,768},{1600,950},{1920,950},{2560,700}}){
        plot.setImageSize(size.first,size.second);
        assert(plot.wantedUiScale(room)==1 && room==1);
    }
    plot.setImageSize(2560,1300);
    assert(std::abs(plot.wantedUiScale(room)-1.25f)<1e-3 && room>1.3f);
    plot.setImageSize(3840,2100);
    assert(plot.wantedUiScale(room)>1.5f && plot.wantedUiScale(room)<=1.75f);
    plot.opts.ui_scale=1;
    assert(plot.wantedUiScale(room)==1 && room>1.3f);
    plot.uiScale=2;  // --scale comes first
    assert(plot.wantedUiScale(room)==2);
    assert(Themes::uiScaleFrom("auto")==0 && Themes::uiScaleFrom("9")==0 && Themes::uiScaleFrom("1.5")==1.5f);
    // Choosing a size stops following the system's, and 'auto' follows it again
    plot.inputText="font-size 20";plot.commandProcessed();
    assert(plot.opts.font_size==20 && !plot.opts.system_font_size);
    plot.inputText="font-size auto";plot.commandProcessed();
    assert(plot.opts.font_size==Themes::defaultFontSize && plot.opts.system_font_size);
    std::cout<<"Interface scale: ok\n";
}

static void testTranslationFrames() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> paths{"test/test.bam"},tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1",10000,10060)};
    Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);
    plot.terminalOutput=false;plot.setImageSize(1000,600);plot.makeRasterSurface();
    plot.inputText="translate on";plot.commandProcessed();plot.processed=false;plot.drawScreen();
    const float one=plot.refSpace;
    auto height=[&](int frames){return Drawing::translationTrackHeight(plot.fonts,plot.gap,plot.monitorScale,frames);};
    // Picked frames: their lanes grow to hold the letters, and the row under the lanes goes
    plot.inputText="translate frame 1,3";plot.commandProcessed();plot.drawScreen();
    assert(plot.translationFrames==5 && plot.opts.translation_frame==0 && plot.translation_row_locked);
    assert(std::abs(plot.refSpace-one-(height(5)-height(0)))<1e-3);
    auto L=plot.translationLayout();
    assert(L.laneH[0]==Drawing::refRowHeight(plot.fonts));  // a picked lane matches the reference row
    assert(!L.letterRow && L.laneH[0]>plot.fonts.overlayHeight && L.laneH[1]<plot.fonts.overlayHeight && L.laneH[2]==L.laneH[0]);
    // The line tool's guide crosses the thin lane but not the picked lanes holding letters
    for (const auto& sp:plot.translationGuideSpans())
        for (int f:{0,2}) assert(sp.second<=L.laneTop[f]+1e-3 || sp.first>=L.laneTop[f]+L.laneH[f]-1e-3);
    // Picking one frame keeps the track's height, so the view below does not move
    assert(height(1)==height(0) && height(7)>height(0));
    plot.inputText="translate frame 1,2,3";plot.commandProcessed();plot.drawScreen();
    assert(plot.translationFrames==7 && std::abs(plot.refSpace-one-(height(7)-height(0)))<1e-3);
    // One frame while frames are picked picks just that one
    plot.inputText="translate frame 2";plot.commandProcessed();plot.drawScreen();
    assert(plot.translationFrames==2 && plot.opts.translation_frame==1 && std::abs(plot.refSpace-one-(height(2)-height(0)))<1e-3);
    // Clicking a lane unpicks or picks it
    auto clickLane=[&](int f){
        L=plot.translationLayout();
        const double x=400,y=L.laneTop[f]+L.laneH[f]*0.5;
        plot.mousePos(x,y);plot.xPos_fb=x;plot.yPos_fb=y;
        plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_PRESS,0);
        plot.mouseButton(GLFW_MOUSE_BUTTON_LEFT,GLFW_RELEASE,0);plot.drawScreen();
    };
    clickLane(1);
    assert(plot.translationFrames==0 && std::abs(plot.refSpace-one)<1e-3 && plot.translationLayout().letterRow);
    clickLane(2);
    assert(plot.translationFrames==4 && plot.opts.translation_frame==2);
}

static void testHiddenMismatchPrefix() {
    std::string headerText = "@SQ\tSN:chr1\tLN:2000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    std::string sequence = std::string(1000, 'A') + "GGAAATCCAAAC";
    std::string text = "prefix\t0\tchr1\t1\t60\t1000M2I3=2X5M\t*\t0\t0\t" + sequence + "\t" + std::string(sequence.size(), 'I');
    kstring_t line{0, 0, nullptr}; kputs(text.c_str(), &line);
    auto* record = bam_init1(); assert(sam_parse1(&line, header, record) >= 0); free(line.s);
    std::string reference(20, 'A');
    Utils::Region region("chr1", 995, 1015); region.refSeq = reference.c_str(); region.refSeqLen = 20;
    Segs::ReadCollection collection; collection.region = &region;
    collection.readQueue.emplace_back(record); Segs::align_init(&collection.readQueue.back(), 0, false);
    collection.mmVector.resize(20);
    Themes::IniOptions options; options.max_coverage = 100; options.snp_threshold = 1000;
    Segs::findMismatches(options, collection);
    for (int i = 0; i < 20; ++i) {
        const auto& mm = collection.mmVector[i];
        assert(mm.T == (i == 8 ? 1u : 0u));
        assert(mm.C == (i == 9 || i == 10 || i == 14 ? 1u : 0u));
        assert(mm.A == 0 && mm.G == 0);
    }
    collection.clear(); sam_hdr_destroy(header);
}

static void testCustomThemePersistence() {
    auto directory = std::filesystem::temp_directory_path() /
        ("gw-theme-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    auto empty = std::filesystem::path();
    auto iniName = std::filesystem::path(".gw.ini");
    Themes::IniOptions opts;
    opts.ini_path = Themes::IniOptions::writeDefaultIni(directory, empty, iniName).string();
    assert(mINI::INIFile(opts.ini_path).read(opts.myIni));
    opts.getOptionsFromIni();
    opts.theme_str = "igv";
    opts.custom_theme_enabled = true;
    auto jsonPath = opts.customThemePath();
    std::ofstream(jsonPath) << R"({"BACKGROUND_MENU":[255,12,34,56],
        "NORMAL_READ":[73,41,82,123],"NUCLEOTIDE_A":[255,7,8,9],
        "NORMAL_READ_MQ0":[22,11,33,55],"OTHER_MODIFICATION":[127,91,92,93]})";
    assert(opts.loadCustomTheme(jsonPath));
    opts.rebuildTheme();
    for (int i = 0; i < 3; ++i) {
        opts.theme.setAlphas(); // Startup and render paths call this repeatedly.
        assert(opts.theme.bgMenu.getColor() == SkColorSetARGB(255,12,34,56));
        assert(opts.theme.fcNormal.getColor() == SkColorSetARGB(73,41,82,123));
        assert(opts.theme.fcNormal0.getColor() == SkColorSetARGB(22,11,33,55));
        assert(opts.theme.fcOther.getColor() == SkColorSetARGB(127,91,92,93));
        assert(opts.theme.BasePaints[1][10].getColor() == SkColorSetARGB(255,7,8,9));
        assert(SkColorGetR(opts.theme.ModPaints[2][0].getColor()) == 91);
    }
    opts.custom_theme_colors[Themes::fcA] = SkColorSetARGB(128,7,8,9);
    opts.rebuildTheme();
    assert(opts.theme.BasePaints[1][10].getAlpha() == 128);
    assert(opts.theme.BasePaints[1][0].getAlpha() == 26);
    // Exercise every JSON color, including get/set support for menu and mates.
    const auto original = opts.custom_theme_colors;
    for (const auto& entry : Themes::themeColors())
        opts.custom_theme_colors[entry.paint] = SkColorSetARGB(19,27,37,47);
    assert(opts.saveSettings());
    Themes::IniOptions restored;
    restored.ini_path = opts.ini_path;
    assert(mINI::INIFile(restored.ini_path).read(restored.myIni));
    restored.getOptionsFromIni();
    assert(restored.custom_theme_enabled && restored.theme_str == "igv");
    assert(restored.custom_theme_colors == opts.custom_theme_colors);
    for (const auto& entry : Themes::themeColors()) {
        int a,r,g,b;
        restored.theme.getPaintARGB(entry.paint,a,r,g,b);
        assert(a == 19 && r == 27 && g == 37 && b == 47);
    }
    for (const auto& invalid : {R"({"UNKNOWN":[255,1,2,3]})",
            R"({"NUCLEOTIDE_A":[256,1,2,3]})", R"({"NUCLEOTIDE_A":[-1,1,2,3]})",
            R"({"NUCLEOTIDE_A":[0.5,1,2,3]})", R"({"NUCLEOTIDE_A":[00,1,2,3]})",
            R"({"NUCLEOTIDE_A":[255,1,2]})", R"({"NUCLEOTIDE_A":[255,1,2,3],})",
            R"({"NUCLEOTIDE_A":[255,1,2,3],"NUCLEOTIDE_A":[255,2,3,4]})",
            R"({"NUCLEOTIDE_A":[255,1,2,3]}garbage)", "{", ""}) {
        std::ofstream(jsonPath) << invalid;
        const auto colors = restored.custom_theme_colors;
        assert(!restored.loadCustomTheme(jsonPath) && !restored.custom_theme_error.empty());
        assert(restored.custom_theme_colors == colors);
    }
    opts.custom_theme_colors = original;
    opts.theme_str = "slate"; opts.rebuildTheme();
    assert(opts.theme.bgMenu.getColor() == SkColorSetARGB(255,12,34,56));
    opts.custom_theme_colors.erase(Themes::bgMenu); opts.rebuildTheme();
    Themes::SlateTheme slate;
    assert(opts.theme.bgMenu.getColor() == slate.bgMenu.getColor());
    std::string dark = "dark"; opts.setTheme(dark);
    assert(!opts.custom_theme_enabled && opts.theme.colorOverrides.empty());
    // Disabling does not discard the saved custom palette.
    opts.custom_theme_save_pending = true;
    assert(opts.saveSettings());
    opts.custom_theme_enabled = true; opts.custom_theme_colors.clear();
    assert(opts.loadCustomTheme(jsonPath) && !opts.custom_theme_colors.empty());
    opts.custom_theme_colors.clear(); opts.rebuildTheme();
    assert(opts.saveSettings()); // An enabled, empty palette is a valid base theme.
    assert(opts.loadCustomTheme(jsonPath) && opts.custom_theme_colors.empty());
    const std::string firstName = "Ocean \"blue\" \\ Night ☾";
    assert(opts.renameCustomTheme(firstName));
    opts.theme_str = "igv";
    opts.custom_theme_colors[Themes::bgPaint] = SkColorSetARGB(128,10,20,30);
    opts.rebuildTheme();
    assert(opts.saveSettings());
    assert(opts.createCustomTheme("Second", true));
    assert(opts.custom_theme_colors.at(Themes::bgPaint) == SkColorSetARGB(128,10,20,30));
    opts.theme_str = "slate";
    opts.custom_theme_colors[Themes::bgPaint] = SkColorSetARGB(100,40,50,60);
    assert(opts.createCustomTheme("Clean", false));
    assert(opts.custom_theme_colors.empty() && opts.theme_str == "slate");
    assert(opts.selectCustomTheme(firstName) && opts.theme_str == "igv");
    assert(opts.custom_theme_colors.at(Themes::bgPaint) == SkColorSetARGB(128,10,20,30));
    assert(opts.selectCustomTheme("Second") && opts.theme_str == "slate");
    assert(opts.custom_theme_colors.at(Themes::bgPaint) == SkColorSetARGB(100,40,50,60));
    assert(!opts.renameCustomTheme(firstName) && !opts.createCustomTheme("Second", false));
    assert(!opts.renameCustomTheme("  ") && !opts.createCustomTheme("bad\nname", false));
    assert(opts.custom_theme_name == "Second" && opts.custom_themes.size() == 3);
    assert(opts.selectCustomTheme(firstName) && opts.saveSettings());
    Themes::IniOptions collection;
    collection.ini_path = opts.ini_path;
    assert(mINI::INIFile(collection.ini_path).read(collection.myIni));
    collection.getOptionsFromIni();
    assert(collection.custom_themes.size() == 3 && collection.custom_theme_name == firstName);
    assert(collection.theme_str == "igv" && collection.custom_theme_enabled);
    assert(collection.selectCustomTheme("Second") && collection.theme_str == "slate");
    assert(collection.custom_theme_colors.at(Themes::bgPaint) == SkColorSetARGB(100,40,50,60));
    // A bad entry rejects the whole collection without losing any valid themes.
    for (const auto& invalid : {
            R"({"version":2,"themes":[]})", R"({"version":1,"themes":[]})",
            R"({"version":1,"themes":[{"name":"X","base":"bad","colors":{}}]})",
            R"({"version":1,"themes":[{"name":"X","base":"dark","colors":{}},{"name":"X","base":"igv","colors":{}}]})",
            R"({"version":1,"themes":[{"name":"X","base":"dark","colors":{}},{"name":"Y","base":"igv","colors":{"BACKGROUND":[-1,2,3,4]}}]})",
            R"({"name":"\ud800","base":"dark","colors":{}})",
            R"({"name":"\q","base":"dark","colors":{}})"}) {
        std::ofstream(jsonPath) << invalid;
        assert(!collection.loadCustomTheme(jsonPath));
        assert(collection.custom_themes.size() == 3 && collection.custom_theme_name == "Second");
        assert(collection.theme_str == "slate");
    }
    std::ofstream(jsonPath) << R"({"name":"Moon \u263e \ud83c\udf19","base":"dark","colors":{}})";
    assert(collection.loadCustomTheme(jsonPath));
    assert(collection.custom_theme_name == "Moon ☾ 🌙" && collection.custom_themes.size() == 1);
    assert(collection.saveSettings());
    assert(collection.loadCustomTheme(jsonPath) && collection.custom_theme_name == "Moon ☾ 🌙");
    opts.ini_path = (directory / "missing" / ".gw.ini").string();
    opts.settings_save_pending = true;
    assert(!opts.saveSettings() && !opts.settings_save_error.empty() && !opts.settings_save_pending);
    std::filesystem::remove_all(directory);
}

static void testThemeBackgroundReplacement() {
    Themes::IniOptions opts;
    opts.dimensions = {80,60}; opts.theme = Themes::DarkTheme();
    opts.theme.colorOverrides[Themes::bgPaint] = SkColorSetARGB(100,30,60,90);
    opts.theme.setAlphas();
    std::vector<std::string> files;
    std::vector<Utils::Region> regions;
    Manager::GwPlot plot("", files, opts, regions, files);
    plot.setImageSize(80,60); plot.makeRasterSurface();
    plot.showUIOverlay = false;
    plot.rasterCanvas->clear(SK_ColorRED);
    plot.drawBackground();
    SkPixmap pixels;
    auto first = plot.rasterSurface->makeImageSnapshot(); assert(first->peekPixels(&pixels));
    const auto expected = pixels.getColor(20,20);
    assert(SkColorGetA(expected) == 100);
    for (int i = 0; i < 5; ++i) plot.drawBackground();
    auto repeated = plot.rasterSurface->makeImageSnapshot(); assert(repeated->peekPixels(&pixels));
    assert(pixels.getColor(20,20) == expected); // No accumulating opacity or old colors.
    plot.imageCacheQueue.emplace_back(plot.frameId, repeated);
    SkBitmap target; target.allocN32Pixels(80,60); SkCanvas canvas(target);
    canvas.clear(SK_ColorGREEN);
    for (int i = 0; i < 5; ++i) {
        Drawing::drawFrameImage(&canvas, repeated);
        assert(target.getColor(20,20) == expected); // Cached frame copy must also replace.
    }
    for (auto paint : {plot.opts.theme.bgPaintTiled, plot.opts.theme.bgMenu}) {
        paint.setARGB(80,90,60,30);
        canvas.clear(SK_ColorBLUE); canvas.drawPaint(paint);
        const auto color = target.getColor(20,20);
        for (int i = 0; i < 5; ++i) canvas.drawPaint(paint);
        assert(target.getColor(20,20) == color && SkColorGetA(color) == 80);
    }
}

static void testThemePreviewRendering() {
    Themes::IniOptions opts;
    opts.theme = Themes::DarkTheme(); opts.theme.setAlphas();
    const auto originalColor = opts.theme.bgPaint.getColor();
    auto before = Menu::renderThemePreview(opts, 900, 560);
    assert(before && before->width() == 900 && before->height() == 560);
    SkPixmap first; assert(before->peekPixels(&first));
    assert(first.getColor(890,550) == originalColor);
    opts.theme.colorOverrides[Themes::bgPaint] = SkColorSetARGB(255,22,88,155);
    opts.theme.colorOverrides[Themes::fcNormal] = SkColorSetARGB(255,220,35,165);
    opts.theme.setAlphas();
    auto after = Menu::renderThemePreview(opts, 900, 560);
    SkPixmap second; assert(after && after->peekPixels(&second));
    assert(second.getColor(890,550) == SkColorSetARGB(255,22,88,155));
    assert(second.getColor(500,160) == SkColorSetARGB(255,220,35,165));
    assert(first.getColor(500,160) != second.getColor(500,160));
    auto resized = Menu::renderThemePreview(opts, 600, 373);
    assert(resized && resized->width() == 600 && resized->height() == 373);
    assert(!Menu::renderThemePreview(opts, 0, 560));
}

static void testThemeCommandSelection() {
    auto directory = std::filesystem::temp_directory_path() /
        ("gw-theme-command-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    auto empty = std::filesystem::path(), iniName = std::filesystem::path(".gw.ini");
    Themes::IniOptions options;
    options.ini_path = Themes::IniOptions::writeDefaultIni(directory, empty, iniName).string();
    assert(mINI::INIFile(options.ini_path).read(options.myIni)); options.getOptionsFromIni();
    std::ofstream(options.customThemePath()) << R"({"version":1,"themes":[
        {"name":"Ocean blue","base":"igv","colors":{"BACKGROUND":[255,12,34,56]}},
        {"name":"Paper","base":"slate","colors":{}},
        {"name":"dark","base":"igv","colors":{"BACKGROUND":[255,65,43,21]}}
    ]})";
    std::vector<std::string> files; std::vector<Utils::Region> regions;
    Manager::GwPlot plot("", files, options, regions, files);
    auto command = [&](std::string text) {
        std::ostringstream output;
        Commands::run_command_map(&plot, text, output);
        return output.str();
    };
    auto frame = Menu::renderThemePreview(options, 100, 60);
    plot.imageCache[0] = frame; plot.imageCacheQueue.emplace_back(plot.frameId, frame);
    command("theme Ocean blue"); // Loads names lazily before the settings tab is visited.
    assert(plot.opts.custom_theme_enabled && plot.opts.custom_theme_name == "Ocean blue");
    assert(plot.opts.theme_str == "igv" && plot.opts.theme.bgPaint.getColor() == SkColorSetARGB(255,12,34,56));
    assert(plot.imageCache.empty() && plot.imageCacheQueue.empty() && plot.redraw && !plot.processed);
    command("theme dark"); assert(!plot.opts.custom_theme_enabled && plot.opts.theme_str == "dark");
    command("theme \"Ocean blue\""); assert(plot.opts.custom_theme_enabled && plot.opts.custom_theme_name == "Ocean blue");
    command("theme 'Paper'"); assert(plot.opts.custom_theme_name == "Paper" && plot.opts.theme_str == "slate");
    command("theme custom:dark");
    assert(plot.opts.custom_theme_enabled && plot.opts.custom_theme_name == "dark" && plot.opts.theme_str == "igv");
    command("theme Missing"); assert(plot.opts.custom_theme_name == "dark" && plot.opts.custom_theme_enabled);
    const auto help = command("theme");
    assert(help.find("Ocean blue") != std::string::npos && help.find("Paper") != std::string::npos);
    assert(plot.opts.saveSettings());
    Themes::IniOptions restored; restored.ini_path = options.ini_path;
    assert(mINI::INIFile(restored.ini_path).read(restored.myIni)); restored.getOptionsFromIni();
    assert(restored.custom_theme_enabled && restored.custom_theme_name == "dark");
    std::filesystem::remove_all(directory);
}

static void testOnlineCatalogueAndValidation() {
    const auto entries=Online::bundledCatalogue();assert(entries.size()>=7);
    for(const auto& e:entries){auto copy=Online::parseCatalogue(Online::encodeEntry(e));assert(copy.size()==1&&copy[0].url==e.url&&copy[0].indexURL==e.indexURL);}
    auto roundtrip=Online::parseCatalogue(Online::encodeCatalogue(entries));assert(roundtrip.size()==entries.size());
    for(const auto& e:entries)if(!e.bundle.empty()){auto bundle=Online::resolveBundle(e,entries);assert(bundle.size()==4&&bundle.front().category=="reference");}
    auto igv=Online::parseCatalogue(R"([{"id":"test","name":"Escaped \"genome\"","fastaURL":"https:\/\/data.test\/ref.fa","indexURL":"https://data.test/custom.fai","tracks":[{"name":"nested"}]}])");
    assert(igv.size()==1&&igv[0].url=="https://data.test/ref.fa"&&igv[0].indexURL=="https://data.test/custom.fai");
    auto invalid=[](const std::string& json){try{Online::parseCatalogue(json);assert(false);}catch(const std::runtime_error&){};};
    invalid("{broken");invalid(R"({"version":2,"entries":[]})");
    invalid(R"({"version":1,"entries":[{"id":"x","name":"x","category":"reference","url":"file:///etc/passwd"}]})");
    Online::Entry bam; bam.id="fixture";bam.category="alignment";bam.url="test/test.bam";bam.indexURL="test/test.bam.bai";
    auto validated=Online::validate(bam,{{"1",249250621}},true);assert(validated.indexURL==bam.indexURL);
    try{Online::validate(bam,{{"1",248956422}},true);assert(false);}catch(const std::runtime_error&){}
    Online::Entry ref;ref.category="reference";ref.url="test/test.fa";ref.indexURL="test/test.fa.fai";
    auto reference=Online::validate(ref,{},true);assert(reference.indexURL==ref.indexURL);
    ref.indexURL="/tmp/gw-no-such-reference.fai";try{Online::validate(ref,{},false);assert(false);}catch(const std::runtime_error&){}
    Themes::IniOptions options;std::vector<std::string> empty;std::vector<Utils::Region> regions{Utils::Region("chr1",9900,10000)};
    Manager::GwPlot plot("test/test.fa",empty,options,regions,empty);plot.terminalOutput=false;
    auto originalReference=plot.reference;auto* originalIndex=plot.fai;
    try{Online::openGroup(&plot,{reference,ref},true,false);assert(false);}catch(const std::runtime_error&){}
    assert(plot.reference==originalReference&&plot.fai==originalIndex&&plot.bams.empty());
    plot.setImageSize(800,400);plot.makeRasterSurface();
    Online::Entry variants;variants.id="fixture-variants";variants.category="variant";variants.url="test/test.vcf";
    Online::openGroup(&plot,{variants},true,false,false,true);
    assert(plot.tracks.size()==1&&plot.variantTracks.size()==1&&plot.labelTableDialogOpen);
    std::cout<<"Online catalogue, explicit indexes, chr aliases and assembly validation passed\n";
}

static void testOnlineReferenceSwitch() {
    auto directory=std::filesystem::temp_directory_path()/
        ("gw-online-reference-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    auto reference=[&](const std::string& name,const std::string& chrom){
        Online::Entry entry;entry.category="reference";entry.url=(directory/name).string();entry.indexURL=entry.url+".fai";
        std::ofstream(entry.url)<<">"<<chrom<<"\n"<<std::string(1000,'A')<<"\n";
        assert(fai_build(entry.url.c_str())==0);return entry;
    };
    auto chr=reference("chr.fa","chr1"),bare=reference("bare.fa","1"),other=reference("other.fa","different");
    {
        Themes::IniOptions options;options.threads=1;
        std::vector<std::string> paths{"test/test.bam"},tracks;
        std::vector<Utils::Region> regions{Utils::Region("chr1",9900,10000)};
        Manager::GwPlot plot("test/test.fa",paths,options,regions,tracks);plot.terminalOutput=false;
        plot.tracks.emplace_back();plot.tracks.back().kind=HGW::FType::INTRON;plot.tracks.back().bamIndex=0;
        // Same spelling, different contig length: reference opens and the BAM stays.
        Online::openGroup(&plot,{chr},true,true);
        assert(plot.reference==chr.url&&plot.bams.size()==1);
        assert(plot.regions[0].chrom=="chr1"&&plot.regions[0].end<=1000);
        // The new reference uses "1", but this local BAM only has "chr1".
        Online::openGroup(&plot,{bare},true,true);
        assert(plot.reference==bare.url&&plot.bams.empty()&&plot.headers.empty()&&plot.indexes.empty());
        assert(plot.regions[0].chrom=="1"&&plot.tracks.empty());
        assert(plot.outStr.str().find("Closed local alignment")!=std::string::npos);
        // No alias at all: choose a valid chromosome in the new reference.
        Online::openGroup(&plot,{other},true,true);
        assert(plot.regions[0].chrom=="different"&&plot.regions[0].start>=0&&plot.regions[0].end<=1000);
        // Failed reference loads still retain the existing reference and viewport.
        auto before=plot.regions[0].toString();other.indexURL+=".missing";
        try{Online::openGroup(&plot,{other},true,true);assert(false);}catch(const std::runtime_error&){}
        assert(plot.reference==other.url&&plot.regions[0].toString()==before);
    }
    std::filesystem::remove_all(directory);
}

// Circos plot: the Variants table button opens it docked below the table, clicking a chord or a
// mark visits that variant as a row click does, and more than 100,000 variants ask first
static void testCircosPlot() {
    const auto stamp = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    const std::string path = (std::filesystem::temp_directory_path() / ("gw-circos-" + stamp + ".vcf")).string();
    const std::string bigPath = (std::filesystem::temp_directory_path() / ("gw-circos-big-" + stamp + ".vcf")).string();
    const std::string header = "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000000>\n##contig=<ID=chr2,length=800000>\n##contig=<ID=chrX,length=500000>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    std::ofstream(path) << header <<
        "chr1\t1000\tdel1\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=300000\n"
        "chr1\t400000\tbnd1\tN\tN]chr2:200000]\t60\tPASS\tSVTYPE=BND\n"
        "chr2\t200000\tbnd2\tN\tN]chr1:400000]\t60\tPASS\tSVTYPE=BND\n"
        "chr2\t500000\tsnp1\tA\tG\t60\tPASS\t.\n"
        "chr2\t600000\tins1\tA\tAT\t60\tPASS\t.\n"
        "chrX\t100000\tdup1\tN\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=200000\n";
    {
        std::ofstream big(bigPath);
        big << header;
        for (int i = 0; i < Menu::Circos::guardLimit + 1; ++i)
            big << "chr1\t" << (i % 900000) + 1 << "\tv" << i << "\tA\tG\t60\tPASS\t.\n";
    }
    // Breakend partners and kinds
    {
        std::string chrom; int64_t pos = 0;
        assert(Menu::Circos::parseBreakend("N]chr2:200000]", chrom, pos) && chrom == "chr2" && pos == 199999);
        assert(Menu::Circos::parseBreakend("[HLA-A*01:01:01:01:5[N", chrom, pos) && chrom == "HLA-A*01:01:01:01" && pos == 4);
        assert(!Menu::Circos::parseBreakend("<DEL>", chrom, pos) && !Menu::Circos::parseBreakend(".A", chrom, pos));
        using namespace Menu::Circos;
        assert(classify("DEL", false) == Del && classify("DUP:TANDEM", false) == Dup && classify("INV", false) == Inv);
        assert(classify("INS", false) == Ins && classify("BND", false) == Bnd && classify("DEL", true) == Bnd);
        assert(classify("INDEL", false) == Indel && classify("SNP", false) == Snv && classify("REF", false) == Other);
    }

    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme();
    opts.theme.setAlphas();
    opts.number = {2, 2};
    std::vector<std::string> bams, tracks;
    std::vector<Utils::Region> regions;
    std::string reg = "chr1:10-100";
    regions.push_back(Utils::parseRegion(reg));
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700);
    plot.showUIOverlay = true;
    plot.setScaling();
    std::string vcfPath = path;
    plot.addVariantTrack(vcfPath, 0, false, true);
    plot.variantTracks[0].nextN(2);
    plot.labelTableDialogOpen = true;
    plot.setAllDocked(true);

    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.DisplaySize = {1000, 700};
    io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    auto frame = [&]() {
        ImGui::NewFrame();
        bool redraw = false;
        Menu::drawImGuiLabelTableDialog(&plot, redraw);
        Menu::drawImGuiCircos(&plot, redraw);
        ImGui::Render();
    };
    auto click = [&](ImVec2 p) {
        io.AddMousePosEvent(p.x, p.y); frame();
        io.AddMouseButtonEvent(0, true); frame();
        io.AddMouseButtonEvent(0, false); frame();
    };
    auto& circos = Menu::Circos::state();
    auto readAll = [&]() {
        frame();  // starts reading a newly chosen file
        for (int i = 0; i < 2000 && !circos.scanDone && !circos.guardPending; ++i) frame();
    };
    frame(); frame();
    assert(!plot.circosOpen);
    // The button opens the plot, docked below the Variants table
    click(ImVec2((circos.buttonMin.x + circos.buttonMax.x) * 0.5f, (circos.buttonMin.y + circos.buttonMax.y) * 0.5f));
    assert(plot.circosOpen && plot.rightDockOpen());
    readAll();
    frame(); frame();
    assert(circos.scanDone && !circos.guardPending);
    assert(circos.variants.size() == 5);  // the breakend mate is drawn once
    assert(circos.kindCounts[Menu::Circos::Del] == 1 && circos.kindCounts[Menu::Circos::Bnd] == 1);
    assert(circos.kindCounts[Menu::Circos::Snv] == 1 && circos.kindCounts[Menu::Circos::Indel] == 1);
    assert(circos.kindCounts[Menu::Circos::Dup] == 1);
    auto* variants = ImGui::FindWindowByName("Variants");
    auto* window = ImGui::FindWindowByName("Circos");
    assert(window && window->Active && variants);
    assert(window->Pos.y >= variants->Pos.y + variants->Size.y - 1);
    assert(window->Pos.x == variants->Pos.x && window->Size.x == variants->Size.x);
    assert(circos.drawnVariants == 5 && circos.hiddenVariants == 0);

    // Hover and click the translocation chord: the variant's tile is shown and its row selected
    auto indexOf = [&](const char* id) {
        for (int i = 0; i < (int)circos.variants.size(); ++i) if (circos.variants[i].id == id) return i;
        return -1;
    };
    const int bnd = indexOf("bnd1");
    ImVec2 p;
    assert(bnd >= 0 && Menu::Circos::variantPoint(bnd, p));
    io.AddMousePosEvent(p.x, p.y); frame(); frame();
    assert(circos.hovered == bnd);
    click(p);
    frame();
    // A click opens the alignment view, even with a 2 x 2 tile grid; the tile page keeps in step
    assert(plot.mode == Manager::Show::SINGLE && plot.liveVariantIndex == 1);
    assert(plot.variantTracks[0].blockStart + plot.mouseOverTileIndex == 1);
    assert(circos.selected == bnd);
    // A mark on the SNV ring (record 3, on the second page of 2 x 2 tiles)
    const int snp = indexOf("snp1");
    assert(snp >= 0 && Menu::Circos::variantPoint(snp, p));
    click(p);
    frame();
    assert(plot.variantTracks[0].blockStart == 0 && plot.mouseOverTileIndex == 3);
    assert(plot.mode == Manager::Show::SINGLE && plot.liveVariantIndex == 3);
    assert(plot.variantTracks[0].multiLabels.size() >= 4 && plot.variantTracks[0].multiLabels[3].variantId == "snp1");
    // An arc inside one chromosome (the deletion), with the tile view asked for by name: still the
    // alignment view
    const int del = indexOf("del1");
    assert(del >= 0 && Menu::Circos::variantPoint(del, p));
    plot.tileViewPinned = true;
    click(p);
    frame();
    assert(plot.variantTracks[0].blockStart + plot.mouseOverTileIndex == 0 && circos.selected == del);
    assert(plot.mode == Manager::Show::SINGLE && plot.liveVariantIndex == 0 && !plot.tileViewPinned);

    // A deletion is an arc inside the rings however small it is on screen: here under a pixel, on
    // a chromosome made very long. The SNV beside it stays on the innermost ring
    {
        auto offRing = [&](int vi, const char* chrom, int64_t pos) {
            ImVec2 a, b;
            assert(Menu::Circos::ringPoint(chrom, pos, b) && Menu::Circos::variantPoint(vi, a));
            return std::hypot(a.x - b.x, a.y - b.y);
        };
        assert(offRing(del, "chr1", 150500) > offRing(snp, "chr2", 500000) + 4.0f);
        auto setLength = [&](int64_t length) {
            circos.chroms[0].shown = false; frame();
            circos.chroms[0].length = length;
            circos.chroms[0].shown = true; frame(); frame();
        };
        assert(circos.chroms[0].name == "chr1");
        const int64_t length = circos.chroms[0].length;
        setLength(3000000000);
        assert(offRing(del, "chr1", 150500) > offRing(snp, "chr2", 500000) + 4.0f);
        setLength(length);
    }

    // Wheel zooms about the pointer, dragging pans
    const ImVec2 mid((circos.canvasMin.x + circos.canvasMax.x) * 0.5f, (circos.canvasMin.y + circos.canvasMax.y) * 0.5f);
    io.AddMousePosEvent(mid.x, mid.y); frame();
    io.AddMouseWheelEvent(0, 3); frame(); frame();
    assert(circos.zoom > 1.5f);
    // The zoom keeps the point under the pointer, so it pans too when the pointer is not over the
    // ring's centre (which is above the legend, not at the middle of the canvas)
    const ImVec2 zoomedPan = circos.pan;
    io.AddMouseButtonEvent(0, true); frame();
    io.AddMousePosEvent(mid.x + 30, mid.y + 20); frame(); frame();
    io.AddMouseButtonEvent(0, false); frame();
    assert(std::fabs(circos.pan.x - zoomedPan.x - 30) < 1.0f && std::fabs(circos.pan.y - zoomedPan.y - 20) < 1.0f);
    // The toolbar's zoom buttons: in keeps the rings in view, and out goes back to the whole circle
    circos.zoom = 1; circos.pan = ImVec2(0, 0);
    frame();
    const auto regionsBefore = plot.regions;
    std::string viewReg = "chr2:400000-410000";
    plot.regions = {Utils::parseRegion(viewReg)};
    plot.regionSelection = 0;
    plot.mode = Manager::Show::SINGLE;
    auto inCanvas = [&](ImVec2 q) {
        return q.x >= circos.canvasMin.x && q.x <= circos.canvasMax.x && q.y >= circos.canvasMin.y && q.y <= circos.canvasMax.y;
    };
    click(circos.zoomOutAt); frame();
    assert(circos.zoom == 1.0f);  // nothing further out
    for (int i = 0; i < 6; ++i) {
        click(circos.zoomInAt); frame();
        assert(Menu::Circos::ringPoint("chr2", 405000, p) && inCanvas(p));
    }
    assert(circos.zoom > 11.0f && circos.zoom < 12.0f);
    for (int i = 0; i < 7; ++i) { click(circos.zoomOutAt); frame(); }
    assert(circos.zoom == 1.0f && circos.pan.x == 0 && circos.pan.y == 0);
    // Zoom to view: the region in the alignment view in the middle, across half the plot
    auto atMiddle = [&](const char* chrom, int64_t pos) {
        const float cx = (circos.canvasMin.x + circos.canvasMax.x) * 0.5f;
        // Up to the legend's rows are kept free at the bottom, so the middle may be higher
        return Menu::Circos::ringPoint(chrom, pos, p) && std::fabs(p.x - cx) < 2.0f && inCanvas(p) &&
               std::fabs(p.y - (circos.canvasMin.y + circos.canvasMax.y) * 0.5f) < 40.0f;
    };
    click(circos.zoomViewAt); frame();
    assert(circos.zoom > 10.0f && atMiddle("chr2", 405000));
    ImVec2 left, right;
    assert(Menu::Circos::ringPoint("2", 400000, left) && Menu::Circos::ringPoint("chr2", 410000, right));
    assert(inCanvas(left) && inCanvas(right));
    const float across = std::hypot(right.x - left.x, right.y - left.y);
    assert(across > 0.2f * (circos.canvasMax.x - circos.canvasMin.x));
    // Not when the region's chromosome is hidden, it is in a stretch the clusters leave out, or
    // the variant tiles are showing
    auto viewDoesNothing = [&]() {
        frame();
        const float z = circos.zoom; const ImVec2 pan = circos.pan;
        click(circos.zoomViewAt); frame();
        return circos.zoom == z && circos.pan.x == pan.x && circos.pan.y == pan.y;
    };
    circos.zoom = 1; circos.pan = ImVec2(0, 0);
    for (auto& c : circos.chroms) c.shown = c.name != "chr2";
    assert(viewDoesNothing());
    for (auto& c : circos.chroms) c.shown = true;
    circos.clusters = true; circos.clusterKb = 50;
    assert(viewDoesNothing());
    circos.clusters = false; circos.clusterKb = 1000;
    plot.mode = Manager::Show::TILED;
    assert(viewDoesNothing());
    plot.mode = Manager::Show::SINGLE;
    frame();
    click(circos.zoomViewAt); frame();
    assert(atMiddle("chr2", 405000));
    plot.regions = regionsBefore;
    // Hidden chromosomes drop their variants: only the deletion is on chr1 alone
    circos.zoom = 1; circos.pan = ImVec2(0, 0);
    for (auto& c : circos.chroms) c.shown = c.name == "chr1";
    frame(); frame();
    assert(circos.hiddenVariants == 4 && circos.drawnVariants == 1);
    for (auto& c : circos.chroms) c.shown = true;
    frame();
    const std::vector<Menu::Circos::Segment>& segs = Menu::Circos::segments();
    assert(segs.size() == 3 && segs[0].start == 0 && segs[0].end == 1000000);  // whole chromosomes
    // Clusters: only the parts of chromosomes with variants. At 1 Mb each chromosome has one
    // cluster, padded by a quarter of the cluster size
    circos.clusters = true;
    circos.clusterKb = 1000;
    frame(); frame();
    assert(segs.size() == 3 && segs[0].chrom == 0 && segs[0].start == 0 && segs[0].end == 400000 + 250000);
    assert(circos.drawnVariants == 5 && circos.hiddenVariants == 0);
    // At 50 kb the chromosomes are cut between variants: 3 clusters on chr1, 3 on chr2, 2 on chrX.
    // Typed into the toolbar's size field (a click selects its text)
    click(ImVec2((circos.clusterFieldMin.x + circos.clusterFieldMax.x) * 0.5f, (circos.clusterFieldMin.y + circos.clusterFieldMax.y) * 0.5f));
    io.AddInputCharactersUTF8("50"); frame();
    io.AddKeyEvent(ImGuiKey_Enter, true); frame();
    io.AddKeyEvent(ImGuiKey_Enter, false); frame(); frame();
    assert(circos.clusterKb == 50);
    assert(segs.size() == 8);
    for (size_t k = 1; k < segs.size(); ++k)
        assert(segs[k].chrom != segs[k - 1].chrom || segs[k].start >= segs[k - 1].end + 25000);
    assert(segs[0].start == 0 && segs[0].end == 999 + 1 + 12500 && segs[1].start == 300000 - 12500);
    assert(circos.drawnVariants == 5 && circos.hiddenVariants == 0);
    // The chords join clusters, and clicking them still visits their variants
    assert(Menu::Circos::variantPoint(bnd, p));
    click(p);
    frame();
    assert(circos.selected == bnd && plot.variantTracks[0].blockStart + plot.mouseOverTileIndex == 1);
    assert(Menu::Circos::variantPoint(del, p));
    io.AddMousePosEvent(p.x, p.y); frame(); frame();
    assert(circos.hovered == del);
    click(p);
    frame();
    assert(circos.selected == del && plot.variantTracks[0].blockStart + plot.mouseOverTileIndex == 0);
    // Coverage is sampled only inside the clusters
    plot.bam_paths = {"test/test.bam"};
    circos.showCoverage = true;
    for (int i = 0; i < 2000 && !circos.coverageDone; ++i) frame();
    const int clusteredBins = circos.coverageSampled;
    assert(circos.coverageDone && clusteredBins > 0);
    circos.showCoverage = false;
    plot.bam_paths.clear();
    // Hiding a chromosome drops its clusters
    for (auto& c : circos.chroms) c.shown = c.name != "chrX";
    frame(); frame();
    assert(segs.size() == 6 && circos.hiddenVariants == 1);
    for (auto& c : circos.chroms) c.shown = true;
    circos.clusters = false;
    frame();
    assert(segs.size() == 3);
    // Coverage ring: depth sampled from the alignment file a slice per frame
    plot.bam_paths = {"test/test.bam"};
    circos.showCoverage = true;
    frame();  // starts sampling again for the whole chromosomes
    for (int i = 0; i < 2000 && !circos.coverageDone; ++i) frame();
    assert(circos.coverageDone && circos.coverageSampled > 100 && circos.coverageMax > 1.0f);
    assert(circos.coverageSampled > clusteredBins);
    circos.showCoverage = false;
    plot.bam_paths.clear();
    // Undocked it floats, larger than the dock
    plot.circosDocked = false;
    frame(); frame();
    assert(!plot.rightDockOpen() || plot.labelTableDocked);
    assert(window->Size.x > variants->Size.x);

    // More than 100,000 variants: the plot asks before drawing them
    std::string bigVcf = bigPath;
    plot.addVariantTrack(bigVcf, 0, false, true);
    plot.variantFileSelection = (int)plot.variantTracks.size() - 1;
    readAll();
    frame(); frame();
    assert(circos.guardPending && !circos.scanDone && (int)circos.variants.size() == Menu::Circos::guardLimit + 1);
    assert(circos.drawnVariants == 0);
    auto* guard = ImGui::FindWindowByName("Draw all variants?##circos_guard");
    assert(guard && guard->Active);

    // Chromosomes in the alignment file's order, then the reference's others: a reference with
    // chrX before chr2, and an alignment header with chr2 before chrX and "1" spelt without chr
    {
        const std::string faPath = (std::filesystem::temp_directory_path() / ("gw-circos-order-" + stamp + ".fa")).string();
        std::ofstream(faPath) << ">chr1\nACGTACGTAC\n>chrX\nACGTACGTAC\n>chr2\nACGTACGTAC\n>chrM\nACGTACGTAC\n";
        assert(fai_build(faPath.c_str()) == 0);
        plot.fai = fai_load(faPath.c_str());
        assert(plot.fai);
        const std::string samHeader = "@SQ\tSN:1\tLN:1000000\n@SQ\tSN:chr2\tLN:800000\n@SQ\tSN:chrX\tLN:500000\n";
        plot.headers.push_back(sam_hdr_parse(samHeader.size(), samHeader.c_str()));
        plot.variantFileSelection = 0;
        Menu::Circos::reset();
        readAll();
        std::vector<std::string> order;
        for (const auto& c : circos.chroms) order.push_back(c.name);
        assert((order == std::vector<std::string>{"1", "chr2", "chrX", "chrM"}));
        assert(circos.chroms[0].length == 10 && circos.chroms[1].length == 10);  // the reference's lengths
        fai_destroy(plot.fai);
        plot.fai = nullptr;
        std::filesystem::remove(faPath);
        std::filesystem::remove(faPath + ".fai");
    }

    plot.circosOpen = false;
    frame();
    Menu::Circos::reset();
    ImGui::DestroyContext();
    std::filesystem::remove(path);
    std::filesystem::remove(bigPath);
    std::cout << "Circos plot: button, docking, chords, marks, zoom, chromosome choice and order, clusters and the 100,000 guard passed\n";
}

// A translocation chord (TRA with CHR2/CHR2_POS) visited from the Circos plot asks for the scene
// once and then the frames go idle, through the main loops' redraw bookkeeping (GwPlot::uiFrame);
// and the Circos plot draws only the variants that pass the Variants table's filters
static void testCircosTraVisitAndTableFilter() {
    const auto stamp = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    const std::string path = (std::filesystem::temp_directory_path() / ("gw-circos-tra-" + stamp + ".vcf")).string();
    {
        std::ofstream out(path);
        out << "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n##contig=<ID=chr2,length=1000000>\n"
               "##FILTER=<ID=LowQual,Description=\"low\">\n"
               "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
               "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Partner chromosome\">\n"
               "##INFO=<ID=CHR2_POS,Number=1,Type=Integer,Description=\"Partner position\">\n"
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        // 300 SNVs, every other one PASS, more than the table reads at first (128); the TRA is PASS
        for (int n = 1; n <= 300; ++n) {
            out << "chr1\t" << n * 1000 << "\ts" << n << "\tA\tG\t60\t" << (n % 2 ? "PASS" : "LowQual") << "\t.\n";
            if (n == 5) out << "chr1\t5500\ttra1\tN\t<TRA>\t60\tPASS\tSVTYPE=TRA;CHR2=chr2;CHR2_POS=400000\n";
        }
    }
    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme();
    opts.theme.setAlphas();
    opts.number = {2, 2};
    std::vector<std::string> bams, tracks;
    std::vector<Utils::Region> regions;
    std::string reg = "chr1:10-100";
    regions.push_back(Utils::parseRegion(reg));
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700);
    plot.showUIOverlay = true;
    plot.setScaling();
    std::string vcfPath = path;
    plot.addVariantTrack(vcfPath, 0, false, true);
    plot.labelTableDialogOpen = true;
    plot.circosOpen = true;
    plot.setAllDocked(true);

    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.DisplaySize = {1000, 700};
    io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    // One pass of the main loop: the ImGui frame through uiFrame, then the scene when asked for,
    // which leaves redraw as the UI asked
    int scenes = 0;
    auto frame = [&](ImGuiID activate = 0) {
        bool uiRedraw = false;
        const bool scene = plot.uiFrame([&]() {
            ImGui::NewFrame();
            if (activate) {
                auto& context = *ImGui::GetCurrentContext();
                context.NavActivateId = context.NavActivateDownId = activate;
                context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
                context.NavInputSource = ImGuiInputSource_Keyboard;
            }
            Menu::drawImGuiLabelTableDialog(&plot, plot.redraw);
            Menu::drawImGuiCircos(&plot, plot.redraw);
            ImGui::Render();
        }, uiRedraw);
        if (scene) {
            ++scenes;
            plot.redraw = false;  // as drawScreen and drawTiles leave it
        }
        plot.redraw = uiRedraw;
    };
    auto& circos = Menu::Circos::state();
    for (int i = 0; i < 2000 && !circos.scanDone; ++i) frame();
    for (int i = 0; i < 30; ++i) frame();
    assert(circos.scanDone && circos.variants.size() == 301);
    int tra = -1;
    for (int i = 0; i < (int)circos.variants.size(); ++i) if (circos.variants[i].id == "tra1") tra = i;
    assert(tra >= 0 && circos.variants[tra].vartype == "TRA");
    assert(circos.chroms[circos.variants[tra].chrom2].name == "chr2" && circos.variants[tra].end == 400000);
    // Idle before the click
    scenes = 0;
    for (int i = 0; i < 10; ++i) frame();
    assert(scenes == 0);
    ImVec2 p;
    assert(Menu::Circos::variantPoint(tra, p));
    io.AddMousePosEvent(p.x, p.y); frame(); frame();
    assert(circos.hovered == tra);
    io.AddMouseButtonEvent(0, true); frame();
    scenes = 0;
    io.AddMouseButtonEvent(0, false); frame();
    assert(circos.selected == tra && plot.variantTracks[0].blockStart + plot.mouseOverTileIndex == 5);
    for (int i = 0; i < 3; ++i) frame();
    const int settle = scenes;
    assert(settle >= 1 && settle <= 3);
    for (int i = 0; i < 30; ++i) frame();
    assert(scenes == settle);  // idle: no scene redrawn on every frame

    // The table's Expr filter: only the variants that pass are drawn, the rest of the file read
    // for the plot although the table had read only its first rows
    auto* window = ImGui::FindWindowByName("Variants");
    assert(window);
    frame(window->GetID("##vcf_expr"));
    io.AddInputCharactersUTF8("filter == PASS");
    frame();
    io.AddKeyEvent(ImGuiKey_Enter, true); frame();
    io.AddKeyEvent(ImGuiKey_Enter, false);
    for (int i = 0; i < 400 && !(circos.filtered && circos.filterComplete); ++i) frame();
    frame();
    assert(circos.filtered && circos.filterComplete);
    assert(plot.variantTracks[0].multiLabels.size() == 301);
    assert(circos.passCount == 151 && circos.drawnVariants == 151);
    assert(circos.passKindCounts[Menu::Circos::Snv] == 150 && circos.passKindCounts[Menu::Circos::Bnd] == 1);
    int lowQual = -1;
    for (int i = 0; i < (int)circos.variants.size(); ++i) if (circos.variants[i].id == "s2") lowQual = i;
    assert(lowQual >= 0 && !Menu::Circos::variantPoint(lowQual, p) && Menu::Circos::variantPoint(tra, p));
    // Clusters follow the filter: at 1 kb the PASS SNVs, 2 kb apart, are clusters of their own
    circos.clusters = true;
    circos.clusterKb = 1;
    frame(); frame();
    const size_t clustersFiltered = Menu::Circos::segments().size();
    assert(clustersFiltered == 151);  // 150 SNVs and the TRA's end on chr2 (its start joins s5's cluster)
    circos.clusters = false;
    // The text filter too: one variant
    frame(window->GetID("##vcf_expr"));
    io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(ImGuiKey_A, true); frame();
    io.AddKeyEvent(ImGuiKey_A, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
    io.AddKeyEvent(ImGuiKey_Backspace, true); frame();
    io.AddKeyEvent(ImGuiKey_Backspace, false);
    io.AddKeyEvent(ImGuiKey_Enter, true); frame();
    io.AddKeyEvent(ImGuiKey_Enter, false); frame(); frame();
    assert(!circos.filtered && circos.drawnVariants == 301);
    frame(window->GetID("##label_filter"));
    io.AddInputCharactersUTF8("tra1");
    frame();
    io.AddKeyEvent(ImGuiKey_Enter, true); frame();
    io.AddKeyEvent(ImGuiKey_Enter, false); frame(); frame();
    assert(circos.filtered && circos.passCount == 1 && circos.drawnVariants == 1);

    plot.circosOpen = false;
    frame();
    Menu::Circos::reset();
    ImGui::DestroyContext();
    std::filesystem::remove(path);
    std::cout << "Circos plot: translocation visit settles, table filters passed\n";
}

// The toolbar buttons are sized to fit the display scale, so the View button is found by pointing
template <typename Frame>
static ImVec2 viewButton(Manager::GwPlot& plot, Frame&& frame) {
    const ImGuiID id = ImHashStr("##viewbtn", 0, ImGui::FindWindowByName("##TopMenu")->ID);
    const float y = plot.gap * .25f + plot.fonts.overlayHeight * .5f;
    for (float x = 0; x < 200; x += 2) {
        ImGui::GetIO().AddMousePosEvent(x, y); frame();
        if (GImGui->HoveredId == id) return ImVec2(x, y);
    }
    assert(false && "View button not found");
    return ImVec2(-1, -1);
}

static bam1_t* recordFrom(const std::string& line, sam_hdr_t* header) {
    kstring_t text{0, 0, nullptr};
    kputs(line.c_str(), &text);
    bam1_t* record = bam_init1();
    const int parsed = sam_parse1(&text, header, record);
    assert(parsed >= 0);
    (void)parsed;
    free(text.s);
    return record;
}

// Numeric modification codes, the strand of a minimap2 splice junction, and linked long reads
static void testReadTags() {
    const std::string headerText = "@SQ\tSN:chr1\tLN:10000\n";
    sam_hdr_t* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    auto mods = [&](const std::string& code) {
        Segs::Align a(recordFrom("r\t0\tchr1\t101\t60\t6M\t*\t0\t0\tACGTCG\tIIIIII\tMM:Z:C+" + code + ",0;\tML:B:C,250", header));
        Segs::align_init(&a, 50, false);
        assert(a.any_mods.size() == 1 && a.any_mods[0].n_mods == 1);
        return a.any_mods[0].mods[0];
    };
    assert(mods("m") == 'm' && mods("27551") == 'm' && mods("76792") == 'h' && mods("12345") == '?');

    auto strand = [&](int flag, const std::string& tags) {
        Segs::Align a(recordFrom("r\t" + std::to_string(flag) + "\tchr1\t101\t60\t3M100N3M\t*\t0\t0\tACGTCG\tIIIIII" + tags, header));
        Segs::align_init(&a, 0, false);
        std::vector<Segs::RawIntron> found;
        Intron::addReadIntrons(a, 0, 10000, found);
        assert(found.size() == 1);
        return (int)found[0].strand;
    };
    assert(strand(0, "") == 1 && strand(16, "") == 2);
    assert(strand(0, "\tts:A:+") == 1 && strand(16, "\tts:A:-") == 1);  // one junction, reads both ways
    assert(strand(0, "\tts:A:-") == 2 && strand(16, "\tts:A:+") == 2);
    assert(strand(16, "\tts:i:43") == 2);  // another tool's ts
    sam_hdr_destroy(header);
    std::cout << "Modification codes and junction strand: ok\n";
}

// Label files hold the VCF's positions, older ones still load, and labels are not lost on closing
static void testLabelFilesAndQuit() {
    namespace fs = std::filesystem;
    const auto stamp = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    const fs::path dir = fs::temp_directory_path() / ("gw-labels-" + stamp);
    fs::create_directories(dir);
    const std::string vcf = (dir / "calls.vcf").string(), saved = (dir / "saved.tsv").string(), old = (dir / "old.tsv").string();
    std::ofstream(vcf) << "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
        "##INFO=<ID=SU,Number=1,Type=Integer,Description=\"Support\">\n##FORMAT=<ID=SU,Number=1,Type=Integer,Description=\"Support\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
        "chr1\t1000\ta\tA\tG\t60\tPASS\tSU=9\tSU\t2\nchr1\t2000\tb\tA\tG\t60\tPASS\tSU=2\tSU\t9\nchr1\t3000\tc\tA\tG\t60\tPASS\tSU=2\tSU\t9\n";
    std::ofstream(old) << "#chrom\tpos\tvariant_ID\tlabel\tvar_type\tlabelled_date\tvariant_filename\tcomment\talleles\n"
        "chr1\t1999\tb\tFAIL\tSNP\t01-01-2025_00-00-00\tcalls.vcf\tolder\tA>G\n";
    auto read = [](const std::string& path) { std::ifstream in(path); std::stringstream all; all << in.rdbuf(); return all.str(); };

    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme(); opts.theme.setAlphas();
    std::vector<std::string> bams, tracks;
    std::string locus = "chr1:900-1100";
    std::vector<Utils::Region> regions{Utils::parseRegion(locus)};
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700);
    plot.showUIOverlay = true;
    plot.setScaling();
    std::string path = vcf;
    std::vector<std::string> choices{"PASS", "FAIL"};
    plot.setLabelChoices(choices);
    plot.addVariantTrack(path, 0, false, true);
    plot.variantTracks[0].iterateToIndex(3);
    plot.labelEditsSaved = Utils::labelEdits;
    assert(!plot.labelsWouldBeLost());
    auto& first = plot.variantTracks[0].multiLabels[0];
    while (first.current() != "FAIL") first.next();
    first.clicked = true;
    assert(plot.labelsWouldBeLost());  // a label, and no file for it

    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr; io.DisplaySize = {1000, 700}; io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    auto frame = [&](ImGuiID activate = 0) {
        ImGui::NewFrame();
        if (activate) {
            auto& context = *ImGui::GetCurrentContext();
            context.NavActivateId = context.NavActivateDownId = activate;
            context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
            context.NavInputSource = ImGuiInputSource_Keyboard;
        }
        bool redraw = false;
        Menu::drawImGuiLabelTableDialog(&plot, redraw);
        Menu::drawImGuiCircos(&plot, redraw);
        Menu::drawImGuiQuitDialog(&plot, redraw);
        ImGui::Render();
    };
    auto press = [&](const char* button) {
        plot.quitPending = true;
        frame(); frame();
        auto* window = ImGui::FindWindowByName("Save labels?");
        assert(window && window->Active);
        const ImGuiID id = window->GetID(button);
        frame(id); frame(); frame();
    };
    press("Cancel");
    assert(!plot.quitPending && !plot.quitConfirmed && !plot.triggerClose);
    press("Quit without saving");
    assert(plot.quitConfirmed && plot.triggerClose && plot.outLabelFile.empty());
    plot.quitConfirmed = plot.triggerClose = false;
    press("Save and quit");
    assert(plot.quitConfirmed && plot.triggerClose && plot.outLabelFile == vcf + ".labels.tsv");
    assert(read(vcf + ".labels.tsv").find("chr1\t1000\ta\tFAIL\t") != std::string::npos);
    plot.quitConfirmed = plot.triggerClose = false;

    // The VCF's position, marked as such; an older file, one less, lands on the same variant
    plot.setOutLabelFile(saved);
    assert(!plot.labelsWouldBeLost());
    plot.loadLabels(old);
    assert(plot.saveLabels());
    std::string text = read(saved);
    assert(text.find("chr1\t1000\ta\tFAIL\t") != std::string::npos && text.find("\tA>G\t1-based\n") != std::string::npos);
    assert(text.find("chr1\t2000\tb\tFAIL\t") != std::string::npos && text.find("1999") == std::string::npos);
    plot.variantTracks[0].iterateToIndex(3);
    assert(plot.variantTracks[0].multiLabels[1].current() == "FAIL" && plot.variantTracks[0].multiLabels[1].comment == "older");
    // Read back and saved again it does not move
    plot.loadLabels(saved);
    plot.variantTracks[0].iterateToIndex(3);
    assert(plot.variantTracks[0].multiLabels[0].pos == 999 && plot.variantTracks[0].multiLabels[0].current() == "FAIL");
    assert(plot.saveLabels() && read(saved) == text);

    // FORMAT.SU and INFO.SU are different fields
    plot.labelTableDialogOpen = true; plot.circosOpen = true; plot.setAllDocked(true);
    auto& circos = Menu::Circos::state();
    for (int i = 0; i < 200 && !circos.scanDone; ++i) frame();
    auto passing = [&](const char* expr) {
        auto* window = ImGui::FindWindowByName("Variants");
        assert(window);
        frame(window->GetID("##vcf_expr"));
        io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(ImGuiKey_A, true); frame();
        io.AddKeyEvent(ImGuiKey_A, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
        io.AddInputCharactersUTF8(expr); frame();
        io.AddKeyEvent(ImGuiKey_Enter, true); frame();
        io.AddKeyEvent(ImGuiKey_Enter, false);
        for (int i = 0; i < 100; ++i) frame();
        assert(circos.filtered && circos.filterComplete);
        return (int)circos.passCount;
    };
    assert(passing("FORMAT.SU > 5") == 2);
    assert(passing("INFO.SU > 5") == 1);
    assert(passing("SU > 5") == 1);
    plot.circosOpen = false; frame();
    Menu::Circos::reset();
    ImGui::DestroyContext();

    // A dropped FASTA is the reference, not a track
    const std::string fasta = fs::absolute("test/test.fa").string();
    const char* dropped[] = {fasta.c_str()};
    plot.pathDrop(1, dropped);
    assert(plot.reference == fasta && plot.fai && plot.tracks.empty());

    // Sessions keep web addresses as they are and local files by their full path
    std::string genome = "test/test.fa", none, session = (dir / "session.ini").string();
    std::vector<std::string> bamPaths{"test/test.bam"}, trackPaths{"https://example.org/a.bigwig"}, commands;
    std::vector<std::pair<std::string, int>> variants{{"https://example.org/calls.vcf.gz", 0}, {"test/test.vcf", 0}};
    opts.saveCurrentSession(genome, none, bamPaths, trackPaths, regions, variants, commands, session, 0, 0, 0, 1, 1000, 700, 0, {});
    text = read(session);
    assert(text.find("https://example.org/calls.vcf.gz") != std::string::npos && text.find("/https:") == std::string::npos);
    for (const char* file : {"test/test.fa", "test/test.bam", "test/test.vcf"})
        assert(text.find(fs::absolute(file).string()) != std::string::npos);
    fs::remove_all(dir);
    std::cout << "Label files, closing with unsaved labels, FORMAT filters, dropped FASTA, session paths: ok\n";
}

// The Share window: tick files, start, stop, and the mark in the top bar
// Sharing with a certificate of the user's own, in Share > Advanced
static void testShareCertificate(Manager::GwPlot& plot, const std::function<void(const char*)>& press, const std::string& link) {
    if (!Share::canEncrypt() || std::system("openssl version > /dev/null 2>&1") != 0 || std::system("curl --version > /dev/null 2>&1") != 0) return;
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("gw_cert_" + std::to_string((long)getpid()));
    fs::create_directories(dir);
    const std::string make = "cd '" + dir.string() + R"(' && {
        new() { openssl req -newkey rsa:2048 -nodes -keyout $1.key -out $1.csr -subj "/CN=$1"; }
        sign() { printf "$3" > $1.ext; openssl x509 -req -in $1.csr -CA $2.pem -CAkey $2.key -CAcreateserial -days $4 -extfile $1.ext -out $1.pem; }
        openssl req -x509 -newkey rsa:2048 -nodes -keyout root.key -out root.pem -subj /CN=root -days 9
        new middle && sign middle root 'basicConstraints=critical,CA:TRUE' 9
        new host && sign host middle 'subjectAltName=DNS:localhost,DNS:gw.example.org' 9
        cat host.pem middle.pem > full.pem; cat full.pem host.key > all.pem
        openssl rsa -in host.key -aes128 -passout pass:abcd -out locked.key
        new nameless && sign nameless middle 'basicConstraints=CA:FALSE' 9
    } > log 2>&1)";
    assert(std::system(make.c_str()) == 0);
    auto at = [&](const char* name) { return (dir / name).string(); };
    auto with = [&](const std::string& file, const std::string& key) {
        Share::setCertificate(plot, file, key);
        return Share::certificate(plot);
    };
    auto problem = [&](const std::string& file, const std::string& key, const char* text) {
        const auto c = with(file, key);
        if (c.problem.find(text) == std::string::npos) std::cerr << "certificate: '" << c.problem << "', expected " << text << std::endl;
        assert(c.problem.find(text) != std::string::npos);
    };
    problem(at("none.pem"), "", "could not read the certificate");
    problem("test/test.fa", "", "there is no certificate in");
    problem(at("full.pem"), "", "not in the same file");
    problem(at("full.pem"), at("middle.key"), "not the one for this certificate");
    problem(at("full.pem"), at("locked.key"), "has a password");
    problem(at("nameless.pem"), at("nameless.key"), "does not have a name");
    // One that can not be used changes nothing
    std::string error;
    assert(!Share::change(plot, true, true, error) && !error.empty() && Share::link() == link && Share::browsersWarn());

    auto c = with(at("host.pem"), at("host.key"));
    assert(c.problem.empty() && c.name == "gw.example.org" && c.vouched && !c.chain && c.until.size() == 10);
    assert(!with(at("root.pem"), at("root.key")).vouched);
    c = with(at("all.pem"), "");  // the key is in it too
    assert(c.problem.empty() && c.chain);
    assert(with(at("full.pem"), at("host.key")).problem.empty());
    error.clear();
    assert(Share::change(plot, true, true, error) && !Share::browsersWarn() && Share::encrypted());
    assert(Share::link().find("https://gw.example.org:") == 0 && Share::link().substr(Share::link().find("/s/")) == link.substr(link.find("/s/")));
    // Someone who knows only the root can check it, so the one in the middle was sent as well
    const std::string curl = "curl -s -f -m 5 -o /dev/null --noproxy '*' --cacert '" + at("root.pem") + "' --resolve gw.example.org:"
                             + std::to_string(Share::port()) + ":127.0.0.1 '" + Share::link() + "view'";
    assert(std::system(curl.c_str()) == 0);

    const float step = ImGui::GetIO().DeltaTime;
    ImGui::GetIO().DeltaTime = 2;  // the window looks at the files once a second
    press("Advanced");
    ImGui::GetIO().DeltaTime = step;
    press("Use GW's own");
    assert(Share::certificate(plot).file.empty() && Share::link() == link && Share::browsersWarn());
    press("Encrypt links for the network");
    assert(Share::onNetwork() && !Share::encrypted() && Share::link().find("http://") == 0);
    press("Encrypt links for the network");
    // A password, which asks everyone again
    Share::setPassword("one two");
    press("Copy password");
    assert(std::string(ImGui::GetClipboardText()) == "one two");
    const std::string asks = "curl -s -k -m 5 -o /dev/null -w '%{http_code}' 'https://localhost:" + std::to_string(Share::port()) + link.substr(link.find("/s/")) + "view' | grep -q ";
    assert(std::system((asks + "401").c_str()) == 0);
    press("Remove password");
    assert(Share::password().empty() && std::system((asks + "200").c_str()) == 0);
    press("Share");
    assert(Share::link() == link);
    fs::remove_all(dir);
}

static void testShareWindow() {
    if (!Share::available()) {
        std::cout << "Share window: skipped, this build has no web version\n";
        return;
    }
    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme(); opts.theme.setAlphas();
    std::vector<std::string> bams{"test/test.bam"}, tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1", 19000, 21000)};
    Manager::GwPlot plot("test/test.fa", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700); plot.showUIOverlay = true; plot.setScaling();
    const auto files = Share::openFiles(plot);
    assert(files.size() == 2 && files[0].kind == Share::File::Genome && files[1].name == "test.bam" && files[1].problem.empty());
    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr; io.DisplaySize = {1000, 700}; io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    auto frame = [&](ImGuiID activate = 0) {
        ImGui::NewFrame();
        if (activate) {
            auto& context = *ImGui::GetCurrentContext();
            context.NavActivateId = context.NavActivateDownId = activate;
            context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
            context.NavInputSource = ImGuiInputSource_Keyboard;
        }
        bool redraw = false;
        Menu::drawImGuiTopMenu(&plot, plot.gap, plot.fonts.overlayHeight, redraw);
        Menu::drawImGuiShareDialog(&plot, &plot.shareDialogOpen);
        Share::update(plot);
        ImGui::Render();
    };
    auto press = [&](const char* button) {
        auto* window = ImGui::FindWindowByName("Share");
        assert(window && window->Active);
        frame(ImHashStr(button, 0, window->GetID("##share_tabs"))); frame(); frame();
    };
    plot.shareDialogOpen = true;
    frame(); frame();
    assert(!Share::running());
    press("Start sharing");
    assert(Share::running() && Share::onNetwork() && Share::viewers() == 0);
    assert(Share::encrypted() == Share::canEncrypt() && Share::link().find(Share::encrypted() ? "https://" : "http://") == 0);
    assert(Share::isShared("test/test.fa") && Share::isShared("test/test.bam"));
    assert(Share::browsersWarn() == Share::encrypted());
    Share::setShared("test/test.bam", false);
    frame();
    assert(!Share::isShared("test/test.bam") && Share::isShared("test/test.fa"));
    const std::string link = Share::link();
    // 'Local' changes the address and who can connect, and nothing else
    Share::setFollowing(true);
    press("Local (this computer only)");
    assert(Share::running() && !Share::onNetwork() && !Share::encrypted() && !Share::browsersWarn());
    assert(Share::link().find("http://localhost:") == 0 && Share::link().substr(Share::link().find("/s/")) == link.substr(link.find("/s/")));
    assert(Share::following() && !Share::isShared("test/test.bam") && Share::isShared("test/test.fa"));
    // Nothing waits for someone whose connection hangs
    FILE* hanging = popen(("nc 127.0.0.1 " + std::to_string(Share::port()) + " > /dev/null 2>&1").c_str(), "w");
    std::fputs("GET /", hanging); std::fflush(hanging);
    std::this_thread::sleep_for(std::chrono::milliseconds(300));
    const auto switching = std::chrono::steady_clock::now();
    press("Local (this computer only)");
    assert(std::chrono::steady_clock::now() - switching < std::chrono::seconds(1));
    pclose(hanging);
    assert(Share::link() == link && Share::following() && !Share::isShared("test/test.bam"));
    Share::setFollowing(false);
    testShareCertificate(plot, press, link);
    // The top bar's mark opens the window again
    plot.shareDialogOpen = false; frame();
    frame(ImHashStr("##sharebtn", 0, ImGui::FindWindowByName("##TopMenu")->ID)); frame(); frame();
    assert(plot.shareDialogOpen);
    press("Stop sharing");
    assert(!Share::running() && Share::link().empty());
    std::string error;
    assert(Share::start(plot, false, true, 0, error) && Share::link() != link);  // a new link each time
    assert(!Share::encrypted() && Share::link().find("http://localhost") == 0);
    // Following: rough pictures while the view moves and a sharp one after it, none when nobody is looking
    auto get = [&](const std::string& what) {
        std::string reply;
        FILE* curl = popen(("curl -s -m 5 -D - -o /dev/null '" + Share::link() + what + "'").c_str(), "r");
        char buffer[512];
        while (curl && fgets(buffer, sizeof(buffer), curl)) reply += buffer;
        if (curl) pclose(curl);
        return reply;
    };
    auto has = [](const std::string& reply, const char* text) { return reply.find(text) != std::string::npos; };
    double wake = 0;
    const double t = ImGui::GetTime() - 100;
    assert(!Share::following() && Share::pictureDue(true, t + 0, wake) == Share::Picture::None && wake == 0);
    if (std::system("curl --version > /dev/null 2>&1") == 0) {
        assert(has(get("picture?id=a&after=0"), "X-GW-Follow: off"));
        plot.shareDialogOpen = true;
        frame(); frame();
        press("Let people follow my view");
        assert(Share::following() && Share::followers() == 0);
        assert(Share::pictureDue(true, t + 1, wake) == Share::Picture::None);
        assert(has(get("picture?id=a&after=0"), " 204 ") && has(get("here?id=a"), " 200 "));
        assert(Share::followers() == 1);
        assert(Share::pictureDue(true, t + 10, wake) == Share::Picture::Changing && wake > t + 10.2 && wake < t + 10.3);
        assert(Share::pictureDue(true, t + 10.1, wake) == Share::Picture::None);   // too soon for another
        assert(Share::pictureDue(false, t + 10.2, wake) == Share::Picture::None);  // it may still be moving
        assert(Share::pictureDue(false, t + 10.4, wake) == Share::Picture::Final);
        assert(Share::pictureDue(false, t + 20, wake) == Share::Picture::None && wake == 0);  // nothing new
        // A sharp picture of the window, then only what changes on it, and rough ones while most of it does
        plot.mode = Manager::Show::SINGLE;
        const int w = 320, h = 160;
        std::vector<uint32_t> pixels(w * h);
        auto fill = [&](int y0, int y1, uint32_t seed) {
            for (int i = y0 * w; i < y1 * w; ++i) pixels[i] = (seed = seed * 1664525u + 1013904223u) | 0xff000000u;
        };
        int full = 0, after = 0;
        auto next = [&](Share::Picture kind) {  // sends the pixels, and gives what a follower gets for them
            Share::sendPicture(pixels, w, h, kind, plot);
            std::string reply;
            for (int i = 0; i < 60; ++i) {
                reply = get("picture?id=a&full=" + std::to_string(full) + "&after=" + std::to_string(after));
                if (has(reply, " 200 ")) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(25));
            }
            assert(has(reply, " 200 "));
            after = std::atoi(reply.c_str() + reply.find("X-GW-Picture: ") + 14);
            if (!has(reply, "X-GW-Over")) full = after;
            return reply;
        };
        fill(0, h, 1);
        std::string reply = next(Share::Picture::Final);
        assert(has(reply, "Content-Type: image/png") && !has(reply, "X-GW-Over") && has(reply, "X-GW-Place: chr1:19000-21000"));
        fill(0, 16, 2);  // a menu opens
        reply = next(Share::Picture::Changing);
        assert(has(reply, "Content-Type: image/png") && has(reply, "X-GW-Over: 1"));
        assert(has(get("picture?id=b&full=0&after=0"), "X-GW-Picture: 1"));  // someone new gets the whole one first
        assert(has(get("picture?id=a&full=1&after=2"), " 204 "));
        Share::sendPointer(0.5f, 0.25f);
        assert(has(get("picture?id=a&full=1&after=2"), "X-GW-Pointer: 5000 2500"));  // also when there is no new picture
        Share::sendPointer(-1, -1);
        assert(!has(get("picture?id=a&full=1&after=2"), "X-GW-Pointer"));
        fill(0, h, 3);   // the view moves
        assert(has(next(Share::Picture::Changing), "Content-Type: image/jpeg"));
        reply = next(Share::Picture::Final);
        assert(has(reply, "Content-Type: image/png") && !has(reply, "X-GW-Over"));
        press("Let people follow my view");
        assert(!Share::following() && has(get("picture?id=a&after=0"), "X-GW-Follow: off"));
    }
    Share::stop();
    ImGui::DestroyContext();
    std::cout << "Share window: ok\n";
}

// The Export bundle window, and the file it makes opened in place of something else
static void testBundleWindow() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("gw-bundle-ui-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(dir);
    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme(); opts.theme.setAlphas(); opts.theme_str = "igv";
    std::vector<std::string> bams{"test/test.bam"}, tracks{"test/server_demo.bed"};
    std::vector<Utils::Region> regions{Utils::Region("chr1", 10400, 10560), Utils::Region("chr1", 19000, 21000)};
    Manager::GwPlot plot("test/test.fa", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700); plot.showUIOverlay = true; plot.setScaling();
    plot.addVariantTrack(*std::make_unique<std::string>("test/demo_variants.vcf"), 0, false, false);
    plot.mode = Manager::Show::SINGLE;
    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr; io.DisplaySize = {1000, 700}; io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    auto frame = [&]() {
        ImGui::NewFrame();
        Menu::drawImGuiBundleDialog(&plot, &plot.bundleDialogOpen);
        ImGui::Render();
        for (auto* window : ImGui::GetCurrentContext()->Windows) if (std::string(window->Name) == "Export bundle" && window->Active) return true;
        return false;
    };
    assert(!frame());
    plot.bundleDialogOpen = true;
    assert(frame() && frame());

    auto& job = Bundle::current();
    Bundle::Options options;
    options.leave.insert("test/server_demo.bed");
    const std::string file = (dir / "view").string();
    assert(job.start(Bundle::prepare(plot, file, options)).empty() && job.target() == file + ".gw.zip");
    assert(!job.active() || !job.start(Bundle::prepare(plot, file, options)).empty());  // one at a time
    while (job.active()) { assert(frame()); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
    assert(job.result() && job.result()->error.empty() && job.result()->reads > 0 && frame());
    job.clear();
    // Stopping leaves nothing behind
    const auto stopped = Bundle::write(*Bundle::prepare(plot, (dir / "stopped").string(), options), [](float f) { return f < 0.3f; });
    assert(stopped.error == "stopped" && std::distance(fs::directory_iterator(dir), fs::directory_iterator()) == 1);

    // Refused: nothing changes
    { std::ofstream(dir / "bad.gw.zip") << "not a zip"; }
    std::string bad = (dir / "bad.gw.zip").string();
    assert(!plot.addTrack(bad, false, true, true) && plot.bam_paths[0] == "test/test.bam" && plot.tracks.size() == 1);
    // Dropped on another view
    std::vector<std::string> none;
    std::vector<Utils::Region> elsewhere{Utils::Region("chr1", 1000, 2000)};
    Themes::IniOptions other;
    other.theme = Themes::DarkTheme(); other.theme.setAlphas();
    fs::path folder;
    {
        Manager::GwPlot viewer("test/test.fa", none, other, elsewhere, none);
        viewer.terminalOutput = false;
        std::string path = file + ".gw.zip";
        assert(viewer.addTrack(path, false, true, true));
        folder = viewer.bundleFolder;
        assert(viewer.regions.size() == 2 && viewer.regions[0].start == 10400 && viewer.regions[1].end == 21000);
        assert(viewer.bam_paths.size() == 1 && viewer.bam_paths[0].find(folder.string()) == 0 && viewer.tracks.empty() && viewer.opts.theme_str == "igv");
        assert(viewer.variantTracks.size() == 1 && fs::exists(viewer.bam_paths[0]) && viewer.bamLabel(0) == "test.bam");
        // The next one replaces it, with its files
        assert(viewer.addTrack(path, false, true, true) && !fs::exists(folder) && fs::exists(viewer.bundleFolder));
    }
    ImGui::DestroyContext();
    fs::remove_all(dir);
    std::cout << "Export bundle window: ok\n";
}

static void testMissingIndex() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("gw-index-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(dir);
    const std::string bam = (dir / "a.bam").string(), other = (dir / "b.bam").string(), bad = (dir / "bad.bam").string();
    fs::copy_file("test/test.bam", bam);
    fs::copy_file("test/test.bam", other);
    auto filesIn = [&]() { return (int)std::distance(fs::directory_iterator(dir), fs::directory_iterator()); };

    // The index itself: progress, stopping, and never replacing one
    float seen = -1;
    assert(Index::missing(bam) && Index::canBuild(bam) && !Index::missing("test/test.bam") && !Index::missing("test/test.vcf"));
    assert(Index::build(bam, 1, [&](float part) { seen = part; return false; }).empty() && seen >= 0 && filesIn() == 2);
    assert(Index::build(bam, 1, [](float) { return true; }).empty() && fs::exists(bam + ".bai") && filesIn() == 3);
    assert(!Index::missing(bam) && Index::outOfDate(bam).empty());
    { std::ofstream(bam + ".bai") << "mine"; }
    assert(Index::build(bam, 1, [](float) { return true; }).empty() && fs::file_size(bam + ".bai") == 4);
    fs::remove(bam + ".bai");
    { std::ofstream(bad) << "not a bam"; }
    assert(!Index::canBuild(bad) && Index::whyNone(bad).find("not a BAM file") != std::string::npos);
    std::vector<std::string> paths{bam, "test/test.bam", other};
    assert(Index::takeMissing(paths).size() == 2 && paths == std::vector<std::string>{"test/test.bam"});

    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme(); opts.theme.setAlphas();
    std::vector<std::string> bams, tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1", 19000, 21000)};
    Manager::GwPlot plot("test/test.fa", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700); plot.showUIOverlay = true; plot.setScaling();
    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr; io.DisplaySize = {1000, 700}; io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    auto frame = [&](ImGuiID activate = 0) {
        ImGui::NewFrame();
        if (activate) {
            auto& context = *ImGui::GetCurrentContext();
            context.NavActivateId = context.NavActivateDownId = activate;
            context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
            context.NavInputSource = ImGuiInputSource_Keyboard;
        }
        bool redraw = false;
        Menu::drawImGuiIndexDialog(&plot, redraw);
        Menu::drawImGuiNotices(&plot, redraw);
        ImGui::Render();
    };
    auto press = [&](const std::string& in, const char* button) {
        auto* window = ImGui::FindWindowByName(in.c_str());
        assert(window && window->Active);
        frame(window->GetID(button)); frame();
    };
    auto finish = [&]() { for (int i = 0; i < 500 && !plot.indexing.files.empty(); ++i) { std::this_thread::sleep_for(std::chrono::milliseconds(10)); frame(); } };

    // With no window to ask in, it is an error with a reason
    std::string path = bam;
    assert(!plot.addTrack(path, true, true, true) && plot.bam_paths.empty());
    frame();
    assert(plot.notices.showing.size() == 1 && plot.notices.showing[0].text.find("has no index") != std::string::npos);
    plot.notices.showing.clear();

    plot.indexing.canAsk = true;
    for (std::string p : {bam, other, bam}) assert(plot.addTrack(p, true, true, true));
    assert(plot.indexing.files.size() == 2 && plot.bam_paths.empty());
    frame(); frame();
    press("Missing index", "Cancel");
    assert(plot.indexing.files.empty() && plot.bam_paths.empty() && filesIn() == 3);
    for (std::string p : {bam, other}) plot.addTrack(p, true, true, true);
    frame(); frame();
    press("Missing index", "Build index");
    finish();
    assert(plot.bam_paths == (std::vector<std::string>{bam, other}) && !Index::missing(bam) && !Index::missing(other));
    assert(filesIn() == 5 && plot.notices.showing.empty());

    // The notice's button makes one too. An index older than its file is only mentioned
    fs::last_write_time(bam + ".bai", fs::last_write_time(bam) - std::chrono::hours(1));
    plot.noteIndexState(bam);
    const std::string third = (dir / "c d.bam").string();
    fs::copy_file("test/test.bam", third);
    plot.notify(third + " has no index", third, "Build index", "build-index \"" + third + "\"");
    frame(); frame();
    assert(plot.notices.showing.size() == 2 && Notices::shortText(plot.notices.showing[1]) == "c d.bam has no index");
    press("##notice" + std::to_string(plot.notices.showing[1].id), "Build index");
    finish();
    assert(plot.bam_paths.size() == 3 && plot.notices.showing.size() == 1);

    // Errors of a button are shown, with the Output window left closed; a typed command has its answer there
    plot.notices.showing.clear();
    plot.showCommandStatus = false;
    plot.notify("Try", "", "Again", "load \"" + bad + "\"");
    frame(); frame();
    press("##notice" + std::to_string(plot.notices.showing[0].id), "Again");
    assert(plot.notices.showing.size() == 1 && plot.notices.showing[0].text.find("could not open") == std::string::npos && !plot.showCommandStatus);
    plot.notices.showing.clear();
    plot.inputText = "load nowhere.bam";
    plot.commandProcessed();
    frame();
    assert(plot.notices.showing.empty() && plot.showCommandStatus);

    // From another thread; the same text is not repeated, and there are never many
    std::thread([&]() { for (int i = 0; i < 50; ++i) plot.notices.push({"same"}); }).join();
    frame();
    assert(plot.notices.showing.size() == 1);
    for (const char* text : {"1", "2", "3", "4", "same"}) plot.notify(text);
    frame();
    assert(plot.notices.showing.size() == Notices::Queue::MOST);
    frame();
    // A click anywhere on one takes it away, and the others go with time
    {
        const auto* window = ImGui::FindWindowByName(("##notice" + std::to_string(plot.notices.showing.back().id)).c_str());
        const int id = plot.notices.showing.back().id;
        io.AddMousePosEvent(window->Pos.x + 20, window->Pos.y + window->Size.y * 0.5f); frame(); frame();
        io.AddMouseButtonEvent(0, true); frame(); io.AddMouseButtonEvent(0, false); frame();
        assert(plot.notices.showing.size() == 2 && plot.notices.showing.back().id != id);
        io.AddMousePosEvent(-100, -100); frame();
    }
    io.DeltaTime = 30; frame(); frame(); frame();
    assert(plot.notices.showing.empty());
    {
        Notices::Held held;
        plot.notify("kept");
        assert(held.text() == "kept" && held.text("it was Kept").empty());
    }
    frame();
    assert(plot.notices.showing.empty() && Notices::errorsIn("\033[31mError:\033[0m no\nfine\n") == "No");
    ImGui::DestroyContext();
    fs::remove_all(dir);
    std::cout << "Missing index: ok\n";
}

// Genes found by name with no track open, from the tables built into GW
static void testGeneNames() {
    const auto dir = std::filesystem::temp_directory_path() / "gw-gene-names";
    std::filesystem::create_directories(dir);
    // A reference with the chromosome lengths of an assembly. Only chrM has any bases
    auto genome = [&](const std::string& assembly, bool prefix, const std::string& mito) {
        const Genes::Table* t = Genes::table(assembly);
        assert(t && t->genes.size() > 25000);
        const std::string path = (dir / (assembly + (prefix ? "" : "-bare") + ".fa")).string();
        std::ofstream fasta(path), fai(path + ".fai");
        fasta << ">M\n" << mito << std::string(t->lengths[24] - mito.size(), 'N') << "\n";
        for (int i = 24; i >= 0; --i) {
            const std::string n = i == 22 ? "X" : i == 23 ? "Y" : i == 24 ? (prefix ? "M" : "MT") : std::to_string(i + 1);
            fai << (prefix ? "chr" : "") << n << "\t" << t->lengths[i] << "\t3\t" << t->lengths[i] << "\t" << t->lengths[i] + 1 << "\n";
        }
        return path;
    };
    for (const char* a : {"hg38", "hg19", "hs1"}) {
        const auto& genes = Genes::table(a)->genes;
        for (size_t i = 0; i < genes.size(); ++i) {
            const auto& g = genes[i];
            assert(!g.name.empty() && g.start >= 0 && g.start < g.end && (g.strand == '+' || g.strand == '-'));
            assert(g.chrom >= 0 && g.chrom <= 25 && g.end <= Genes::table(a)->lengths[std::min(g.chrom, 24)]);
            assert(i == 0 || strcasecmp(std::string(genes[i - 1].name).c_str(), std::string(g.name).c_str()) <= 0);
        }
    }
    assert(!Genes::table("mm39") && !Genes::table(""));
    assert(Genes::assemblyOfTag("GRCh38") == "hg38" && Genes::assemblyOfTag("T2T") == "hs1" && Genes::assemblyOfTag("mm10").empty());

    const std::string revised = "GATCACAGGTCTATCACCCT";
    std::vector<std::string> none;
    Themes::IniOptions o;
    o.threads = 1;
    auto at = [](Manager::GwPlot& p, const std::string& name, const std::string& chrom, int start, int end) {
        const auto g = p.builtInGenes(name);  // start as in the annotation, from 1
        return !g.empty() && g[0].chrom == chrom && g[0].start == start - 1 && g[0].end == end;
    };
    {
        std::vector<Utils::Region> asked{Utils::Region("tp53", 1, 20000), Utils::Region("chr2", 1, 20000)};
        Manager::GwPlot p(genome("hg38", true, revised), none, o, asked, none);
        assert(p.geneAssembly() == "hg38");
        // '-r tp53' at startup
        assert(p.regions[0].chrom == "chr17" && p.regions[0].start == 7661778 - 100 && p.regions[0].end == 7687546 + 100);
        assert(asked[0].chrom == "chr17" && p.regions[1].chrom == "chr2" && p.regions[1].end == 20000);
        assert(at(p, "BRCA1", "chr17", 43044295, 43170245) && at(p, "kras", "chr12", 25205246, 25250936));
        assert(at(p, "MT-CO1", "chrM", 5904, 7445) && p.builtInGenes("TP5").empty() && p.builtInGenes("").empty());
        const auto shared = p.builtInGenes("CRLF2");  // chrX before chrY
        assert(shared.size() == 2 && shared[0].chrom == "chrX" && shared[1].chrom == "chrY");
        const auto offered = p.builtInGenesStartingWith("brca", 20);
        assert(offered.size() >= 2 && offered[0] == "BRCA1" && offered[1].rfind("BRCA", 0) == 0);
        assert(p.builtInGenesStartingWith("MIR", 20).size() == 20 && p.builtInGenesStartingWith("qqq", 20).empty());

        p.terminalOutput = false;
        auto run = [&](std::string command) {
            std::ostringstream out;
            Commands::run_command_map(&p, command, out);
            return out.str();
        };
        assert(run("kras").empty() && p.regions[0].chrom == "chr12" && p.regions[0].markers[0].first == 25205245);
        assert(run("goto SRY").empty() && p.regions[0].chrom == "chrY");
        assert(run("find H19").empty() && p.regions[0].chrom == "chr11" && p.target_qname.empty());
        run("find some:read:1");
        assert(p.target_qname == "some:read:1" && p.regions[0].chrom == "chr11");
        assert(run("SET").empty() && p.regions[0].chrom == "chr9");  // a command only in small letters
        assert(run("CRLF2").find("also at chrY:") != std::string::npos && p.regions[0].chrom == "chrX");
        assert(run("NOTAGENE").find("not a command, place or feature") != std::string::npos);

        // A name in an open track comes first, and is not offered twice
        std::string bed = (dir / "names.bed").string();
        std::ofstream(bed) << "chr1\t1000\t2000\tTP53\nchr1\t3000\t4000\tKRASX\n";
        p.addTrack(bed, false, false, true);
        assert(run("tp53").empty() && p.regions[0].chrom == "chr1" && p.regions[0].start == 900);
        const auto rest = p.builtInGenesStartingWith("TP53", 20);
        assert(!rest.empty() && std::find(rest.begin(), rest.end(), "TP53") == rest.end());
        assert(run("KRAS").empty() && p.regions[0].chrom == "chr12");  // the gene, not a part of KRASX
    }
    {
        std::vector<Utils::Region> asked;
        Manager::GwPlot p(genome("hg38", false, revised), none, o, asked, none);  // 17, not chr17
        assert(at(p, "TP53", "17", 7661779, 7687546) && at(p, "MT-CO1", "MT", 5904, 7445));
        Manager::GwPlot q(genome("hg19", true, "GATCACAGGTCTATCACCCT"), none, o, asked, none);
        assert(q.geneAssembly() == "hg19" && at(q, "TP53", "chr17", 7571739, 7590808) && at(q, "MT-CO1", "chrM", 5905, 7446));
        Manager::GwPlot r(genome("hs1", true, "GTTTATGTAGCTTACCTCCT"), none, o, asked, none);
        assert(r.geneAssembly() == "hs1" && at(r, "MT-CO1", "chrM", 5327, 6868));
        Manager::GwPlot s(genome("hs1", true, revised), none, o, asked, none);  // CHM13 with the usual chrM
        assert(at(s, "MT-CO1", "chrM", 5904, 7445));
        // Not one of the three: nothing is guessed, whatever it is called
        Themes::IniOptions tagged = o;
        tagged.genome_tag = "hg38";
        Manager::GwPlot u("test/test.fa", none, tagged, asked, none), v("test/test.fa", none, o, asked, none);
        assert(u.builtInGenes("TP53").empty() && v.geneAssembly().empty());
        std::string command = "TP53";
        std::ostringstream out;
        v.terminalOutput = false;
        Commands::run_command_map(&v, command, out);
        assert(out.str().find("open a gene track") != std::string::npos);
    }
    std::filesystem::remove_all(dir);
    std::cout << "Gene names: ok\n";
}

// Scripts and '-c' tell a refused filter by its 'Error:' line. The filters that were understood still apply
static void testFilterErrors() {
    Themes::IniOptions options;options.threads=1;
    std::vector<std::string> bams{"test/test.bam"},trk;
    std::vector<Utils::Region> regions{Utils::Region("chr1",21000,23000)};
    Manager::GwPlot plot("test/test.fa",bams,options,regions,trk);
    auto run=[&](std::string command){std::ostringstream out;Commands::run_command_map(&plot,command,out);return out.str();};
    assert(run("filter mapq >= 20").empty() && plot.filters.size()==1);
    assert(run("filter wibble >> 3").find("\nError: the filter was not applied\n")!=std::string::npos && plot.filters.size()==1);
    assert(run("filter mapq >= 10; wibble").find("\nError: not every filter was applied\n")!=std::string::npos && plot.filters.size()==2);
    std::cout << "Filter errors: ok\n";
}

// Reviewing variants in the order of the Variants table: stepping with a filter and a sort, a variant the
// filter leaves out, the next variant without a label, and the count of those labelled
static void testVariantQueue() {
    namespace fs = std::filesystem;
    const auto stamp = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    const fs::path dir = fs::temp_directory_path() / ("gw-queue-" + stamp);
    fs::create_directories(dir);
    const std::string head = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n"
        "##FILTER=<ID=LowQual,Description=\"low\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    // Twelve variants: every third is an indel, and QUAL is the number of the variant
    std::string few = (dir / "few.vcf").string(), many = (dir / "many.vcf").string();
    {
        std::ofstream out(few);
        out << head;
        for (int n = 0; n < 12; ++n)
            out << "chr1\t" << (n + 1) * 1000 << "\tv" << n << "\tA\t" << (n % 3 ? "G" : "AGG") << "\t" << n << "\tPASS\t.\n";
        std::ofstream big(many);
        big << head;
        for (int n = 0; n < 60000; ++n)
            big << "chr1\t" << (n + 1) * 100 << "\tm" << n << "\tA\tG\t60\t" << (n == 50000 ? "LowQual" : "PASS") << "\t.\n";
    }
    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme(); opts.theme.setAlphas();
    opts.labels = "PASS,FAIL"; opts.parse_label = "filter"; opts.number = {1, 1};
    std::vector<std::string> bams, tracks;
    std::string locus = "chr1:900-1100";
    std::vector<Utils::Region> regions{Utils::parseRegion(locus)};
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1000, 700);
    plot.showUIOverlay = true;
    std::vector<std::string> choices{"PASS", "FAIL"};
    plot.setLabelChoices(choices);
    auto command = [&](std::string text) {
        std::ostringstream said;
        Commands::run_command_map(&plot, text, said);
        return said.str();
    };
    assert(command("next-variant").find("No variant file") != std::string::npos);
    assert(command("next-unlabelled").find("No variant file") != std::string::npos);
    plot.addVariantTrack(few, 0, false, true);
    plot.addVariantTrack(many, 0, false, true);

    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr; io.DisplaySize = {1000, 700}; io.DeltaTime = 1.0f / 60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    plot.setScaling();
    bool redraw = false;
    auto frame = [&](ImGuiID activate = 0) {
        ImGui::NewFrame();
        if (activate) {
            auto& context = *ImGui::GetCurrentContext();
            context.NavActivateId = context.NavActivateDownId = activate;
            context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
            context.NavInputSource = ImGuiInputSource_Keyboard;
        }
        Menu::drawImGuiLabelTableDialog(&plot, redraw);
        Menu::drawImGuiVariantNav(&plot, redraw);
        ImGui::Render();
    };
    auto apply = [&](const char* box, const std::string& text) {  // types a filter and presses Enter
        auto* window = ImGui::FindWindowByName("Variants");
        assert(window);
        frame(window->GetID(box));
        io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(ImGuiKey_A, true); frame();
        io.AddKeyEvent(ImGuiKey_A, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
        io.AddKeyEvent(ImGuiKey_Backspace, true); frame();
        io.AddKeyEvent(ImGuiKey_Backspace, false);
        io.AddInputCharactersUTF8(text.c_str()); frame();
        io.AddKeyEvent(ImGuiKey_Enter, true); frame();
        io.AddKeyEvent(ImGuiKey_Enter, false); frame(); frame();
    };
    auto sortByPosition = [&](ImGuiSortDirection direction) {
        ImGuiTable* list = nullptr;
        for (int i = 0; i < GImGui->Tables.GetMapSize(); ++i)
            if (auto* t = GImGui->Tables.TryGetMapData(i))
                if (t->LastFrameActive >= GImGui->FrameCount - 1 && t->Flags & ImGuiTableFlags_Sortable) list = t;
        assert(list);
        for (int c = 0; c < list->ColumnsCount; ++c) {
            const bool position = std::string(ImGui::TableGetColumnName(list, c)) == "Position" && direction != ImGuiSortDirection_None;
            list->Columns[c].SortOrder = position ? 0 : -1;
            list->Columns[c].SortDirection = position ? direction : ImGuiSortDirection_None;
        }
        list->IsSortSpecsDirty = true;
        frame(); frame();
    };
    auto next = [&]() { command("next-variant"); frame(); return plot.liveVariantIndex; };
    auto prev = [&]() { command("prev-variant"); frame(); return plot.liveVariantIndex; };
    auto unlabelled = [&]() { command("next-unlabelled"); frame(); return plot.liveVariantIndex; };
    auto progress = [&]() { const auto p = Menu::variantProgress(&plot); assert(p.complete); return std::make_pair(p.labelled, p.listed); };
    using Count = std::pair<size_t, size_t>;

    plot.selectVariantFile(0);
    auto& vt = plot.variantTracks[0];
    frame(); frame();
    assert(plot.openVariantInAlignmentView(0));
    frame();
    assert(progress() == Count(0, 12));
    // The order of the file, with nothing set. Going from one to the next is nothing to undo, and N is not
    // a command to repeat
    plot.undo = std::make_shared<Undo::History>(&plot);
    assert(!Menu::variantOrderSet(&plot) && next() == 1 && next() == 2 && prev() == 1 && prev() == 0);
    assert(command("prev-variant") == "No variants before this one\n" && plot.liveVariantIndex == 0);

    plot.keyPress(GLFW_KEY_N, 0, GLFW_PRESS, 0);
    assert(plot.liveVariantIndex == 1);
    assert(plot.undo->undoLabel() == "");
    assert(plot.commandHistory.empty() && plot.commandsApplied.empty());
    prev();
    plot.undo.reset();

    // Indels: 0, 3, 6 and 9. The view stays where it is when the filter is set, and steps go to its neighbours
    next();
    apply("##label_filter", "indel");
    assert(plot.liveVariantIndex == 1 && Menu::variantOrderSet(&plot) && progress() == Count(0, 4));
    assert(next() == 3 && next() == 6 && prev() == 3 && prev() == 0);
    plot.openVariantInAlignmentView(4);
    assert(prev() == 3);
    plot.openVariantInAlignmentView(11);
    assert(!Menu::variantNeighbours(&plot).next && Menu::variantNeighbours(&plot).previous);
    assert(command("next-variant") == "No more variants in the filtered list\n" && plot.liveVariantIndex == 11);
    // Last position first as well: 9, 6, 3, 0
    sortByPosition(ImGuiSortDirection_Descending);
    assert(plot.liveVariantIndex == 11 && next() == 9 && next() == 6 && prev() == 9);
    plot.openVariantInAlignmentView(4);
    assert(next() == 3);
    plot.openVariantInAlignmentView(4);
    assert(prev() == 6);
    // The same with the panel closed, and with the arrow keys
    plot.labelTableDialogOpen = false;
    frame();
    plot.keyPress(GLFW_KEY_LEFT_CONTROL, 0, GLFW_PRESS, GLFW_MOD_CONTROL);
    plot.keyPress(GLFW_KEY_RIGHT, 0, GLFW_PRESS, GLFW_MOD_CONTROL);
    plot.keyPress(GLFW_KEY_LEFT_CONTROL, 0, GLFW_RELEASE, 0);
    assert(plot.liveVariantIndex == 3);
    plot.labelTableDialogOpen = true;
    frame(); frame();

    // N goes to variants without a label, past the end of the list once, and says when there are none
    plot.openVariantInAlignmentView(6);
    assert(plot.setLiveVariantLabel(1));
    frame();
    assert(progress() == Count(1, 4));
    plot.keyPress(GLFW_KEY_N, 0, GLFW_PRESS, 0);
    frame();
    assert(plot.liveVariantIndex == 3 && plot.setLiveVariantLabel(0));  // the label it had: labelled all the same
    assert(unlabelled() == 0 && plot.setLiveVariantLabel(1));
    assert(command("next-unlabelled") == "Back at the top of the list\n" && plot.liveVariantIndex == 9);
    assert(command("next-unlabelled").rfind("Only this variant is left to label", 0) == 0 && plot.liveVariantIndex == 9);
    assert(plot.setLiveVariantLabel(1));
    frame();
    assert(progress() == Count(4, 4));
    assert(command("next-unlabelled") == "All done: 4 of 4 labelled in the filtered list\n" && plot.liveVariantIndex == 9);

    // The filter and the sort off: four of twelve. A label taken back is counted as well
    apply("##label_filter", "");
    sortByPosition(ImGuiSortDirection_None);
    assert(!Menu::variantOrderSet(&plot) && plot.liveVariantIndex == 9 && progress() == Count(4, 12));
    vt.multiLabels[9].clicked = false; vt.multiLabels[9].i = vt.multiLabels[9].ori_i; ++Utils::labelEdits;
    assert(progress() == Count(3, 12));
    // An expression on the label: labelling the variant takes it out of the list, and the next one follows
    apply("##vcf_expr", "Label == PASS and QUAL >= 4");
    plot.openVariantInAlignmentView(4);
    assert(plot.setLiveVariantLabel(1));
    frame();
    assert(next() == 5);
    apply("##vcf_expr", "nothing == here");
    assert(progress() == Count(0, 0) && command("next-unlabelled") == "No variants pass the filter\n" && plot.liveVariantIndex == 5);
    apply("##vcf_expr", "");

    // Saved and loaded again, labels made by hand still count, the unchanged one included
    const std::string saved = (dir / "saved.tsv").string();
    plot.setOutLabelFile(saved);
    assert(plot.saveLabels());
    plot.loadLabels(saved);
    plot.selectVariantFile(0);
    plot.variantTracks[0].iterateToIndex(12);
    frame(); frame();
    assert(plot.variantTracks[0].multiLabels.size() == 12 && progress() == Count(4, 12));

    // Tiles, four to a page: the page with the next one, and its tile
    plot.opts.number = {2, 2};
    plot.mode = Manager::Show::TILED;
    plot.variantTracks[0].blockStart = 0;
    plot.mouseOverTileIndex = 0;
    frame();
    command("next-unlabelled"); frame();
    assert(plot.mode == Manager::Show::TILED && plot.variantTracks[0].blockStart == 0 && plot.mouseOverTileIndex == 1);
    command("next-unlabelled"); frame();
    assert(plot.variantTracks[0].blockStart == 0 && plot.mouseOverTileIndex == 2);
    command("next-unlabelled"); frame();
    assert(plot.variantTracks[0].blockStart == 4 && plot.mouseOverTileIndex == 1);
    plot.mode = Manager::Show::SINGLE;
    plot.opts.number = {1, 1};

    // A folder of images: their labels are made as they are needed
    for (int n = 0; n < 6; ++n) std::ofstream(dir / ("img" + std::to_string(n) + ".png")) << "x";
    std::string images = (dir / "*.png").string();
    plot.addVariantTrack(images, 0, false, true);
    plot.selectVariantFile(2);
    plot.opts.number = {2, 2};
    plot.mode = Manager::Show::TILED;
    auto& pictures = plot.variantTracks[2];
    pictures.appendImageLabels(0, 4);
    for (auto& l : pictures.multiLabels) l.clicked = true;
    ++Utils::labelEdits;
    frame();
    command("next-unlabelled"); frame();
    assert(pictures.multiLabels.size() == 6 && pictures.blockStart == 4 && plot.mouseOverTileIndex == 0 && progress() == Count(4, 6));
    plot.mode = Manager::Show::SINGLE;
    plot.opts.number = {1, 1};

    // A long file, read a slice at a time: the count has no total until the end, and a step waits for
    // the one variant that passes the filter
    plot.selectVariantFile(1);
    frame(); frame();
    assert(plot.openVariantInAlignmentView(0));
    frame();
    auto& big = plot.variantTracks[1];
    assert(!Menu::variantProgress(&plot).complete && big.multiLabels.size() < 1000);
    apply("##vcf_expr", "FILTER == LowQual");
    assert(plot.liveVariantIndex == 0);
    command("next-variant");
    for (int i = 0; i < 5000 && plot.liveVariantIndex != 50000; ++i) frame();
    assert(plot.liveVariantIndex == 50000);
    for (int i = 0; i < 5000 && !Menu::variantProgress(&plot).complete; ++i) frame();
    assert(progress() == Count(0, 1));
    apply("##vcf_expr", "");
    assert(big.multiLabels.size() == 60000 && progress() == Count(0, 60000));
    for (auto& l : big.multiLabels) l.clicked = true;
    ++Utils::labelEdits;
    frame();
    assert(progress() == Count(60000, 60000));
    assert(command("next-unlabelled") == "All done: 60,000 of 60,000 labelled\n");

    ImGui::DestroyContext();
    fs::remove_all(dir);
    std::cout << "VariantQueue: ok\n";
}

// The scale of signal tracks: automatic, one for every region, shared between tracks, and fixed
static void testSignalScales() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "gw_signal_scales";
    fs::remove_all(dir); fs::create_directories(dir);
    auto signal = [&](const char* name, std::vector<std::array<int, 3>> values) {
        const std::string path = (dir / name).string();
        std::ofstream out(path);
        for (const auto& v : values) out << "chr1\t" << v[0] << "\t" << v[1] << "\t" << v[2] << "\n";
        return path;
    };
    // Regions 1000-2000 and 5000-6000: a peaks at 10 then 40, b goes from -5 to 20, c is all 0
    std::vector<std::string> none, tracks{
        signal("a.bedgraph", {{1000, 2000, 10}, {5000, 5500, 40}, {5500, 6000, 8}, {9000, 9100, 900}}),
        signal("b.bedgraph", {{1000, 1500, -5}, {1500, 2000, 20}, {5000, 6000, 3}}),
        signal("c.bedgraph", {{1000, 2000, 0}})};
    using Range = std::pair<float, float>;
    using Scale = HGW::GwTrack::Scale;
    for (const bool light : {true, false}) {
        Themes::IniOptions opts;
        opts.threads = 1;
        if (light) opts.theme = Themes::IgvTheme(); else opts.theme = Themes::DarkTheme();
        opts.theme.setAlphas();
        std::vector<Utils::Region> regions{Utils::Region("chr1", 1000, 2000), Utils::Region("chr1", 5000, 6000)};
        Manager::GwPlot plot("test/test.fa", none, opts, regions, tracks);
        plot.terminalOutput = false; plot.showUIOverlay = true; plot.resizeCanvas(1000, 700);
        auto& a = plot.tracks[0]; auto& b = plot.tracks[1]; auto& c = plot.tracks[2];
        auto draw = [&] { plot.processed = false; plot.redraw = true; plot.drawScreen(); };
        auto run = [&](std::string command) { std::ostringstream out; Commands::run_command_map(&plot, command, out); draw(); return out.str(); };
        // How tall the bar of the first track is in a region, from its foot up to where the colour changes
        auto filled = [&](int region) {
            const int left = (int)plot.regionLeft(region) + 240;  // clear of the name and number
            const float foot = plot.tracksTop() + (float)a.px_height - 1.5f * plot.gap;
            auto at = [&](int y) { return &plot.pixelMemory[((size_t)y * plot.fb_width + left) * 4]; };
            int y = (int)foot - 3;
            while (y > (int)plot.tracksTop() && std::memcmp(at(y), at((int)foot - 3), 4) == 0) --y;
            return (int)foot - y;
        };
        draw();
        assert(a.scaleShown[0] == Range(0, 10) && a.scaleShown[1] == Range(0, 40) && b.scaleShown[0] == Range(-20, 20));
        assert(c.scaleShown[0] == Range(0, 0) && c.scaleShown[1].second < c.scaleShown[1].first);  // no values there
        const int full = filled(0);
        assert(full > 50 && full < a.px_height && std::abs(filled(1) - full) < 3);
        run("track-scale 0 regions");  // values out of view (900) do not count
        assert(a.scaleShown[0] == Range(0, 40) && a.scaleShown[1] == Range(0, 40) && std::abs(filled(0) * 4 - full) < 8);
        run("track-scale all shared");
        for (const auto* t : {&a, &b, &c}) for (const auto& shown : t->scaleShown) assert(shown == Range(-5, 40));
        run("hide track0");  // only the tracks on show share
        assert(b.scaleShown[0] == Range(-5, 20) && b.scaleShown[1] == Range(-5, 20));
        run("unhide track0");
        run("track-scale 0 auto");
        assert(a.scaleShown[0] == Range(0, 10) && b.scaleShown[1] == Range(-5, 20));
        run("track-scale 0 20");
        assert(a.scale == Scale::Fixed && a.scaleShown[0] == Range(0, 20) && std::abs(filled(0) * 2 - full) < 6);
        assert(filled(1) > full * 0.85 && filled(1) < full);  // 40 fills it, less the mark at the top
        run("track-scale 0 -2.5 5e1");
        assert(a.scaleText() == "-2.5 50" && a.scaleShown[1] == Range(-2.5f, 50));
        for (const char* bad : {"5 1", "5 5", "nan", "inf", "1 2 3", "10x", "tall"}) {
            assert(run(std::string("track-scale 0 ") + bad).find("Error") != std::string::npos && a.scaleText() == "-2.5 50");
        }
        assert(run("track-scale").find("track0  a.bedgraph  -2.5 50") != std::string::npos);
        if (!light) continue;

        // Undone and redone
        plot.undo = std::make_shared<Undo::History>(&plot);
        run("track-scale 0 shared"); run("track-scale 0 1 2");
        run("undo"); assert(a.scale == Scale::Shared);
        run("undo"); assert(a.scaleText() == "-2.5 50");
        run("redo"); run("redo"); assert(a.scaleText() == "1 2");
        plot.undo.reset();

        // Click the number, type a top, Enter; then nothing, which is automatic again
        run("track-scale all auto");
        ImGui::CreateContext();
        auto& io = ImGui::GetIO();
        const float ms = std::max(1.0f, plot.monitorScale);
        io.IniFilename = nullptr; io.DisplaySize = {1000 / ms, 700 / ms}; io.DeltaTime = 1.0f / 60;
        unsigned char* pixels; int w, h;
        io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
        auto frame = [&] { ImGui::NewFrame(); bool redraw = false; Menu::drawImGuiDataLabels(&plot, plot.gap, plot.fonts.overlayHeight, redraw); ImGui::Render(); };
        auto click = [&](int region) {
            const std::string text = Drawing::signalScaleText(a, a.scaleShown[region].second);
            const float padX = plot.regionLeft(region) + plot.gap;
            const float x = Drawing::signalScaleLeft(a, plot.fonts, padX, padX + plot.regionW(region) - 2 * plot.gap,
                                                     plot.fonts.measureTextWidth(text), region == 0, plot.monitorScale) + 3;
            io.AddMousePosEvent(x / ms, (plot.tracksTop() + plot.gap * 0.5f + plot.fonts.overlayHeight * 0.5f) / ms); frame(); frame();
            io.AddMouseButtonEvent(0, true); frame(); io.AddMouseButtonEvent(0, false); frame(); frame(); frame();
        };
        auto key = [&](ImGuiKey k) { io.AddKeyEvent(k, true); frame(); io.AddKeyEvent(k, false); frame(); };
        for (const int region : {0, 1}) {
            click(region);
            assert(ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel));
            io.AddInputCharactersUTF8("25"); frame(); key(ImGuiKey_Enter); draw();
            assert(a.scaleText() == "0 25" && b.scale == Scale::Auto);
            assert(!ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel));
            click(region);
            key(ImGuiKey_Backspace); key(ImGuiKey_Enter); draw();
            assert(a.scale == Scale::Auto);
        }
        ImGui::DestroyContext();

        // Kept by a session
        std::string genome = "test/test.fa", blank, session = (dir / "session.ini").string();
        std::vector<std::string> commands;
        std::vector<std::pair<std::string, int>> variants;
        opts.saveCurrentSession(genome, blank, none, tracks, regions, variants, commands, session, 0, 0, 0, 1, 1000, 700, 0,
                                {{"track_scale0", "-1.5 12"}, {"track_scale2", "shared"}});
        plot.openSession(session);
        assert(plot.tracks.size() == 3 && plot.tracks[0].scaleText() == "-1.5 12");
        assert(plot.tracks[1].scale == Scale::Auto && plot.tracks[2].scale == Scale::Shared);
    }
    fs::remove_all(dir);
    std::cout << "Signal scales: ok\n";
}

// A link to the view in the online GW. The commands the page makes of these links are checked by
// test_web_link.mjs, from the file written here
static void testWebLink() {
    using WebLink::Problem;
    const std::pair<const char*, Problem> addresses[] = {
        {"https://example.org/a.bam", Problem::None}, {"HTTPS://example.org/a.bam?download=1", Problem::None},
        {"https://example.org/geo/?acc=GSM1&format=file&file=a%2Ebw", Problem::None}, {"https://b.s3.amazonaws.com/a.bam?versionId=3HL4kqtJlcpXroDTDmJrmSpXd3dIbrHY", Problem::None},
        {"/data/a.bam", Problem::Local}, {"C:\\data\\a.bam", Problem::Local}, {"file:///data/a.bam", Problem::Local}, {"a.bam", Problem::Local},
        {"http://example.org/a.bam", Problem::NotHttps}, {"s3://bucket/a.bam", Problem::NotHttps}, {"gs://bucket/a.bam", Problem::NotHttps},
        {"https://localhost:8080/a.bam", Problem::Private}, {"https://127.0.0.1/a.bam", Problem::Private}, {"https://[::1]:80/a.bam", Problem::Private},
        {"https://me:pw@example.org/a.bam", Problem::Secret}, {"ftp://me@example.org/a.bam", Problem::Secret},
        {"https://b.s3.amazonaws.com/a.bam?X-Amz-Algorithm=AWS4&X-Amz-Signature=abc", Problem::Secret},
        {"https://b.s3.amazonaws.com/a.bam?x%2Damz%2dsignature=abc", Problem::Secret}, {"https://e.org/a.bam?%74oken=abc", Problem::Secret},
        {"https://x.blob.core.windows.net/a.bam?sv=2022&sig=abc", Problem::Secret}, {"https://e.org/a.bam?a=1;access_token=x", Problem::Secret},
        {"https://e.org/a.bam?q=Zm9vYmFyMTIzNDU2Nzg5MGFiY2Q", Problem::Secret}, {"https://e.org/a.bam?eyJhbGciOi.J9.x", Problem::Secret},
        {"https://e.org/a.bam?u=https%3A%2F%2Fe.org%2Fb%3Ftoken%3Dx", Problem::Secret},
        {"http://192.168.0.4:8080/s/ABCDEFGHJKLMNPQRSTUVWX23/f/0/a.bam", Problem::Secret}, {"https://tunnel.example/s/ABCDEFGHJKLMNPQRSTUVWX23/f/0/a.bam", Problem::Secret},
        {"https://dl.dnanex.us/F/D/abc/a.bam", Problem::Secret}};
    for (const auto& a : addresses) assert(WebLink::problemWith(a.first) == a.second);

    Themes::IniOptions opts;
    opts.threads = 1; opts.theme = Themes::IgvTheme(); opts.theme_str = "igv"; opts.theme.setAlphas();
    std::vector<std::string> bams{"test/test.bam", "test/test.bam", "test/test.bam"}, tracks{"test/test.bed", "test/test_fixedStep.bigwig", "test/test.gff3"};
    std::vector<Utils::Region> regions{Utils::Region("chr1", 1000, 2000), Utils::Region("chr1", 5000, 6000)};
    Manager::GwPlot plot("test/test.fa", bams, opts, regions, tracks);
    plot.terminalOutput = false; plot.showUIOverlay = true; plot.setImageSize(1000, 700); plot.setScaling();
    auto run = [&](std::string command) { std::ostringstream out; Commands::run_command_map(&plot, command, out); return out.str(); };
    // Nothing is on the web, so no link, and Share is suggested
    WebLink::Link link = WebLink::make(plot);
    assert(link.url.empty() && link.localFiles && link.leftOut.size() == 7);
    std::string text = run("web-link");
    assert(text.find("https://") == std::string::npos && text.find("Share") != std::string::npos && text.find("Error") != std::string::npos);

    std::ofstream file(std::filesystem::temp_directory_path() / "gw_web_links.tsv");
    auto save = [&] { file << link.url; for (const auto& p : link.params) file << "\t" << p; file << "\n"; };
    auto has = [&](const std::string& p) { return std::find(link.params.begin(), link.params.end(), p) != link.params.end(); };
    // A genome and a place are enough
    plot.reference = "https://igv.org/genomes/data/hg38/hg38.fa";
    link = WebLink::make(plot);
    assert(link.url == std::string(WebLink::APP) + "?theme=igv&genome=hg38&region=chr1:1000-2000&cmd=add%20chr1:5000-6000");
    save();
    // Files are numbered as they are in the link, and what cannot be in it is named without its secrets
    plot.bam_paths = {"https://me:hunter2@example.org/one.bam", "https://example.org/a b/two.bam?download=1#x", "https://example.org/three+4.cram"};
    plot.bam_labels[plot.bam_paths[2]] = "Mother & \xc3\xa9 100% #1 \"x\"";
    plot.tracks[0].path = "https://example.org/x.bw?X-Amz-Signature=hunter2";
    plot.tracks[1].path = "https://example.org/signal.bigWig";
    plot.tracks[1].name = "H3K27ac = active";
    plot.tracks[1].setScale("-2 7.5");
    plot.reference = "https://example.org/ref.fa.gz";
    run("filter mapq >= 10 && flag & 1024");
    run("link sv");
    run("sort strand 1500");
    run("roi chr1:1100-1200 my & site #2E86DE");
    link = WebLink::make(plot);
    save();
    assert(link.leftOut.size() == 3 && link.leftOut[0].first == "one.bam" && link.leftOut[1].first == "x.bw" && link.leftOut[2].first == "test.gff3");
    assert(has("genome=https://example.org/ref.fa.gz") && has("bam=https://example.org/a%20b/two.bam?download=1") && has("bam=https://example.org/three+4.cram"));
    assert(has("name=") && has("name=Mother & \xc3\xa9 100% #1 \"x\"") && has("track=https://example.org/signal.bigWig"));
    assert(has("cmd=name track0 H3K27ac = active") && has("cmd=track-scale 0 -2 7.5") && has("cmd=filter mapq >= 10 && flag & 1024"));
    assert(has("cmd=sort strand 1500") && has("cmd=link sv"));
    run("sort tag RG 1500");
    link = WebLink::make(plot);
    assert(has("cmd=sort tag RG 1500"));
    // Pangenome paths need its window, so a link has the position alone. The two sorts are not taken for each other
    plot.regions[0].sortOption = Utils::sortWithPos(Utils::SortType::PANGENOME);
    assert(!Utils::isTagSort(plot.regions[0].sortOption) && Utils::sortWords(plot.regions[0].sortOption) == "pangenome");
    assert(Utils::sortGroup(Utils::sortByTag("RG")) != Utils::SortType::PANGENOME && Utils::sortWords(Utils::sortByTag("RG")) == "tag RG");
    link = WebLink::make(plot);
    assert(has("cmd=sort 1500"));
    run("sort tag RG 1500");
    link = WebLink::make(plot);
    text = run("web-link");
    assert(text.find(link.url) == 0 + text.find("https://") && text.find("hunter2") == std::string::npos && text.find("Signature") == std::string::npos);
    // A variant file moves the view when it opens, so the place follows it
    std::string vcf = "test/test.vcf";
    plot.addVariantTrack(vcf, 0, false, false);
    plot.variantTracks[0].path = "https://example.org/calls.vcf.gz";
    link = WebLink::make(plot);
    save();
    assert(has("tiled=https://example.org/calls.vcf.gz") && has("cmd=goto chr1:1000-2000") && !has("region=chr1:1000-2000"));
    // Only http, only a private Share link
    plot.variantTracks.clear(); plot.currentVarTrack = nullptr; plot.tracks.clear();
    plot.reference = "http://192.168.0.4:8080/s/ABCDEFGHJKLMNPQRSTUVWX23/f/0/ref.fa";
    plot.bam_paths = {"http://192.168.0.4:8080/s/ABCDEFGHJKLMNPQRSTUVWX23/f/1/a.bam", "http://example.org/a.bam", "https://github.com/a/b/raw/x.bam"};
    link = WebLink::make(plot);
    save();
    assert(link.url.find("ABCDEF") == std::string::npos && link.url.find("http:") == std::string::npos && link.leftOut.size() == 3 && link.notes.size() == 1);
    std::cout << "Web link: ok\n";
}

// The Pangenome window over a small graph: two bubbles, and reads on the reference, on an
// alternative path, and with a sequence the graph does not have
static void testPangenomePaths() {
    namespace PV = Menu::PangenomeView;
    const std::string base = (std::filesystem::temp_directory_path() /
        ("gw-pangenome-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    const std::string fa = base + ".fa", bam = base + ".bam", vcf = base + ".vcf.gz";
    std::mt19937 rng(7);
    auto random = [&](int n) { std::string s; for (int i = 0; i < n; ++i) s += "ACGT"[rng() % 4]; return s; };
    const std::string ref = random(4000), alt = random(200), alt2 = random(60), novel = random(300);
    // Alleles one base from those: one read has the first, as an error would give; two the second
    std::string altErr = alt, alt2Kept = alt2;
    altErr[100] = altErr[100] == 'A' ? 'C' : 'A';
    alt2Kept[30] = alt2Kept[30] == 'A' ? 'C' : 'A';
    // and two reads halfway between that and another allele, two bases from the commonest
    std::string alt2Third = alt2, alt2Both = alt2Kept;
    alt2Third[10] = alt2Both[10] = alt2[10] == 'A' ? 'C' : 'A';
    std::ofstream(fa) << ">chr1\n" << ref << "\n";
    assert(fai_build(fa.c_str()) == 0);
    {   // 100 bases at 1000 replaced by 200, or deleted; and 60 bases inserted at 1600
        BGZF* f = bgzf_open(vcf.c_str(), "w");
        std::string text = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4000>\n##INFO=<ID=AT,Number=R,Type=String,Description=\"Walks\">\n"
            "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";
        text += "chr1\t1000\t>1>4\t" + ref.substr(999, 101) + "\t" + ref[999] + alt + "," + ref[999] + "," + ref[999] + altErr + "\t60\t.\tAT=>1>2>4,>1>3>4,>1>4,>1>8>4;LV=0\tGT\t0|1\t0|0\t2|3\n";
        text += "chr1\t1600\t>5>7\t" + ref.substr(1599, 1) + "\t" + ref[1599] + alt2 + "," + ref[1599] + alt2Kept + "," + ref[1599] + alt2Third + "\t60\t.\tAT=>5>7,>5>6>7,>5>9>7,>5>10>7;LV=0\tGT\t0|1\t0|3\t0|2\n";
        assert(bgzf_write(f, text.data(), text.size()) == (ssize_t)text.size() && bgzf_close(f) == 0);
        assert(tbx_index_build(vcf.c_str(), 0, &tbx_conf_vcf) == 0);
    }
    {
        auto* out = sam_open(bam.c_str(), "wb");
        const std::string head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n";
        auto* hdr = sam_hdr_parse(head.size(), head.c_str());
        assert(out && hdr && sam_hdr_write(out, hdr) >= 0);
        for (int i = 0; i < 30; ++i) {  // enough that reads are listed only under the paths opened
            const int kind = i < 16 ? 0 : i < 26 ? 1 : 2;
            const std::string seq = kind == 0 ? ref.substr(500, 1500) : kind == 1 ? ref.substr(500, 500) + (i == 25 ? altErr : alt) + ref.substr(1100, 500) + (i < 18 ? alt2Kept : i < 20 ? alt2Both : alt2) + ref.substr(1600, 400)
                                                                                  : ref.substr(500, 600) + novel + ref.substr(1100, 900);
            const std::string cigar = kind == 0 ? "1500M" : kind == 1 ? "600M100I500M60I400M" : "600M300I900M";
            const std::string text = "r" + std::to_string(i) + "\t0\tchr1\t501\t60\t" + cigar + "\t*\t0\t0\t" + seq + "\t" + std::string(seq.size(), 'I') + "\tHP:i:" + (kind == 0 ? "1" : "2");
            kstring_t line{0, 0, nullptr};
            kputs(text.c_str(), &line);
            auto* rec = bam_init1();
            assert(sam_parse1(&line, hdr, rec) >= 0 && sam_write1(out, hdr, rec) >= 0);
            bam_destroy1(rec);
            free(line.s);
        }
        sam_hdr_destroy(hdr);
        assert(sam_close(out) == 0 && sam_index_build(bam.c_str(), 0) == 0);
    }
    Themes::IniOptions options;
    options.threads = 1;
    options.ylim = 40;
    std::vector<std::string> paths{bam}, tracks;
    std::vector<Utils::Region> regions{Utils::Region("chr1", 800, 1900)};
    std::string faPath = fa;
    Manager::GwPlot plot(faPath, paths, options, regions, tracks);
    plot.terminalOutput = false;
    plot.setImageSize(1200, 800);
    plot.makeRasterSurface();
    plot.monitorScale = 1;
    plot.processed = false;
    plot.drawScreen();
    PV::State& s = PV::state();
    s.requested = vcf;
    s.allPaths = true;  // path by path first, then by haplotype
    s.showRows = false;  // the graph by itself; the haplotype rows are further on
    // It starts docked, whatever dock_windows is, and its dialog does not
    assert(!options.dock_windows && plot.pangenomeDocked && !plot.pangenomePathsDocked && !plot.toolsDocked);
    plot.pangenomeDocked = false;  // floating first
    plot.pangenomeOpen = true;

    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.DisplaySize = {1200, 800};
    io.DeltaTime = 0.1f;
    unsigned char* px; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&px, &w, &h);
    auto frame = [&]() {
        bool redraw = false;
        ImGui::NewFrame();
        Menu::drawImGuiPangenome(&plot, redraw);
        ImGui::Render();
        if (redraw || plot.redraw) { plot.processed = false; plot.drawScreen(); plot.redraw = false; }
    };
    auto move = [&](float x, float y) { io.AddMousePosEvent(x, y); frame(); frame(); };
    auto click = [&](float x, float y) {
        move(x, y);
        for (int k = 0; k < 6; ++k) frame();  // apart from the click before, not a double-click
        io.AddMouseButtonEvent(0, true); frame();
        io.AddMouseButtonEvent(0, false); frame(); frame();
    };
    for (int i = 0; i < 500 && !(s.window && !s.support.empty()); ++i) { frame(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
    assert(s.error.empty() && s.window && s.window->bubbles.size() == 2);
    frame();
    const PV::Support& sp = s.support.at(0);
    assert(sp.counted && sp.spanning == 30 && sp.reads == (std::vector<int>{16, 10, 0, 0}) && sp.unexplained == 4);
    assert(!s.align.open);  // only on a click
    // A lone read a base closer to another allele goes where the rest are; reads alike keep theirs
    assert(s.support.at(1).reads == (std::vector<int>{20, 6, 4, 0}));

    auto item = [&](int bubble, int allele) {
        for (auto it = s.items.rbegin(); it != s.items.rend(); ++it)
            if (it->bubble == bubble && it->allele == allele) return ImVec2((it->min.x + it->max.x) * 0.5f, (it->min.y + it->max.y) * 0.5f);
        assert(false);
        return ImVec2();
    };
    auto marked = [&]() { int n = 0; for (auto& cl : plot.collections) for (auto& r : cl.readQueue) n += (r.edge_type & Segs::EDGE_PATH) != 0; return n; };
    // The control of the dialog with this label, found by pointing along its top row
    auto press = [&](const char* label) {
        ImGuiWindow* win = ImGui::FindWindowByName("Pangenome paths###pangenome_paths");
        assert(win);
        const ImGuiID id = win->GetID(label);
        const float y = win->InnerRect.Min.y + win->WindowPadding.y + ImGui::GetFrameHeight() * 0.5f;
        for (float x = win->Pos.x + 4; x < win->Pos.x + win->Size.x; x += 6) {
            move(x, y);
            if (ImGui::GetCurrentContext()->HoveredId == id) { click(x, y); return; }
        }
        assert(false && "control not found");
    };
    // A click on an allele opens the dialog on it: paths numbered by reads, HP counts, its reads marked
    ImVec2 p = item(0, 1);
    click(p.x, p.y);
    assert(s.align.open && s.align.bi == 0 && s.align.allele == 1 && s.align.paths.size() == 4);
    assert(s.align.paths[0].number == 1 && s.align.paths[0].allele == 0 && s.align.paths[0].reads.size() == 16 && s.align.paths[0].hp1 == 16);
    assert(s.align.paths[1].number == 2 && s.align.paths[1].allele == 1 && s.align.paths[1].reads.size() == 10 && s.align.paths[1].hp2 == 10);
    assert(s.align.paths[1].moved == 1 && s.align.paths[1].reads.back().qname == "r25" && s.align.paths[1].reads.back().closest == 3 && s.align.paths[1].reads.back().over == 1);
    assert(s.align.paths[2].number == 0 && s.align.unlike.size() == 4 && s.align.unlike[0].length == 400);
    assert(marked() == 10);
    plot.processed = false; plot.drawScreen();  // reads loaded again keep their marks
    assert(marked() == 10);
    // It opens clear of its bubble
    ImGuiWindow* dialog = ImGui::FindWindowByName("Pangenome paths###pangenome_paths");
    assert(p.x < dialog->Pos.x || p.x > dialog->Pos.x + dialog->Size.x);
    // A read listed is laid against its path, which it matches throughout
    for (float y = dialog->Pos.y + 80; y < dialog->Pos.y + dialog->Size.y && s.align.qname.empty(); y += 8) click(dialog->Pos.x + 120, y);
    assert(!s.align.qname.empty() && s.align.mismatches == 0 && s.align.insertedBases == 0 && s.align.deletedBases == 0);
    // The reads in the listed order, those not in the graph in no group
    press("Sort reads by these paths");
    assert(s.sortSite && plot.regions[0].sortOption == Utils::SortType::PANGENOME);
    for (auto& cl : plot.collections)
        for (auto& r : cl.readQueue) {
            const int i = std::stoi(bam_get_qname(r.delegate) + 1);
            assert(Segs::pangenomePathOf(r) == (i < 16 ? 1 : i < 26 ? 2 : 0));
        }
    // On to the next bubble, the sort with it, and back
    press("##next_bubble");
    frame(); frame();
    assert(s.align.bi == 1 && s.align.allele == 1 && s.sortSite && marked() == 6 && s.align.unlike.empty());
    for (auto& cl : plot.collections)
        for (auto& r : cl.readQueue) {
            const int i = std::stoi(bam_get_qname(r.delegate) + 1);
            assert(Segs::pangenomePathOf(r) == (i < 16 || i >= 26 ? 1 : i < 20 ? 3 : 2));
        }
    press("##prev_bubble");
    frame();
    assert(s.align.bi == 0);
    // The reads on no path are chosen from their count in the graph
    p = item(0, -1);
    click(p.x, p.y);
    assert(s.align.allele == -1 && marked() == 4);
    // Chosen again it is let go of: no marks, and none at the next bubble either
    p = item(0, -1);
    click(p.x, p.y);
    assert(s.align.open && s.align.allele == PV::noAllele && marked() == 0);
    press("##next_bubble");
    frame();
    assert(s.align.bi == 1 && s.align.allele == PV::noAllele && marked() == 0);
    p = item(0, 1);
    click(p.x, p.y);
    assert(s.align.allele == 1 && marked() == 10);
    // A click off the alleles lets go as well
    click(s.canvasMax.x - 5, s.canvasMax.y - 5);
    assert(s.align.open && s.align.allele == PV::noAllele && marked() == 0);
    // The reads an allele needs go up with the depth, unless a number is given
    assert(s.minSupport == 0 && PV::leastReads(10) == 1 && PV::leastReads(30) == 2 && PV::leastReads(300) == 15);
    s.minSupport = 12;
    frame();
    assert(s.support.at(0).reads == (std::vector<int>{16, 0, 0, 0}));
    s.minSupport = 0;
    frame();
    assert(s.support.at(0).reads == (std::vector<int>{16, 10, 0, 0}));
    // The reads have HP tags: one path for each haplotype, the one most of its reads are on
    {
        s.allPaths = false;
        frame(); frame();
        const PV::Support& a = s.support.at(0), & b = s.support.at(1);
        assert(s.phased && a.hap[0].allele == 0 && a.hap[0].on == 16 && a.hap[0].of == 16 && a.hap[0].second == -2);
        assert(a.hap[1].allele == 1 && a.hap[1].on == 10 && a.hap[1].of == 14 && a.hap[1].second == -2);  // 4 in 14 are too few
        assert(a.reads == (std::vector<int>{16, 10, 0, 0}));
        assert(b.hap[1].allele == 1 && b.hap[1].on == 6 && b.reads == (std::vector<int>{20, 6, 0, 0}));  // not the third path
        // Its label is clicked: the reads of HP 2 that are on it are marked, and no others
        p = item(0, 1);
        click(p.x, p.y);
        assert(s.align.open && s.align.allele == 1 && marked() == 10);
        assert(s.align.hap[1].allele == 1 && s.align.hapReads[0].empty() && s.align.hapReads[1].size() == 16 && s.align.hapReads[2].size() == 14);
        assert(s.align.hapReads[2][9].allele == 1 && s.align.hapReads[2][10].allele == -1);  // those off the path are last
        // One of those is laid against its haplotype's path, and it stays chosen
        plot.selectedAlign = "r27\t";
        frame(); frame();
        assert(s.align.qname == "r27" && s.align.allele == 1 && s.align.against == 1 && s.align.insertedBases > 0 && marked() == 10);
        // A path neither haplotype takes can still be looked at
        press("##next_bubble");
        frame();
        assert(s.align.bi == 1 && s.align.allele == 1 && marked() == 6);
        p = item(1, 2);
        click(p.x, p.y);
        assert(s.align.allele == 2 && marked() == 4);
        // Sorted by haplotype, as listed
        press("Sort reads by haplotype");
        frame();
        assert(Utils::sortGroup(plot.regions[0].sortOption) == Utils::SortType::HP);
        // Reads without a tag are given the haplotype whose path they are closest to. The tags come
        // off just before the dialog lists the reads, since they are back once those are loaded again
        press("##prev_bubble");
        click(s.canvasMax.x - 5, s.canvasMax.y - 5);
        assert(s.align.allele == PV::noAllele);
        p = item(0, 1);
        move(p.x, p.y);
        for (int k = 0; k < 6; ++k) frame();
        for (auto& cl : plot.collections)
            for (auto& r : cl.readQueue) {
                const std::string q = bam_get_qname(r.delegate);
                if (q == "r0" || q == "r20" || q == "r27") bam_aux_del(r.delegate, bam_aux_get(r.delegate, "HP"));
            }
        click(p.x, p.y);
        const auto& loose = s.align.hapReads[0];
        assert(s.align.allele == 1 && loose.size() == 3 && loose[0].qname == "r0" && loose[0].fits == 1 && loose[1].qname == "r20" && loose[1].fits == 2);
        assert(loose[2].qname == "r27" && loose[2].allele == -1 && loose[2].fits == -1);
        assert(s.align.hap[0].of == 15 && s.align.hap[1].on == 9 && s.align.hap[1].of == 12);
        click(s.canvasMax.x - 5, s.canvasMax.y - 5);
        s.supportKey.clear();
        s.support.clear();
        s.allPaths = true;
        frame(); frame();
        assert(s.support.at(1).reads == (std::vector<int>{20, 6, 4, 0}));
    }
    // Docked, the window is a strip between the reads and the chromosome bar, which stays; the
    // paths take the right-hand dock
    {
        plot.showUIOverlay = true;
        plot.drawToBackWindow = false;
        plot.setScaling();
        const float barTop = plot.sliderTop(), slider = plot.sliderSpace;
        const int width = plot.drawingWidth();
        assert(plot.pangenomeDockSpace() == 0);
        plot.setAllDocked(true);
        frame();
        plot.setScaling();
        frame();
        ImGuiWindow* win = ImGui::FindWindowByName("Pangenome");
        dialog = ImGui::FindWindowByName("Pangenome paths###pangenome_paths");
        assert(plot.pangenomeDockSpace() == plot.pangenomeDockHeight);
        // The chromosome bar is in the middle of what is left under it, and clicked where it is drawn
        assert(plot.sliderTop() == barTop - plot.sliderLift() && std::fabs(plot.sliderLift() * 2 - plot.sliderLabelRoom()) <= 2);
        assert(plot.sliderSpace == slider + plot.pangenomeDockHeight + plot.sliderLabelRoom() && plot.drawingWidth() < width);
        assert(win->Pos.x == 0 && win->Size.x == plot.drawingWidth() && win->Size.y == plot.pangenomeDockHeight);
        assert(win->Pos.y >= io.DisplaySize.y - plot.sliderSpace - 1 && win->Pos.y + win->Size.y <= barTop + 1);
        assert(dialog->Pos.x == plot.drawingWidth() && dialog->Pos.x + dialog->Size.x == io.DisplaySize.x);
        // It is as high as what it shows needs, until its top edge is dragged to resize it
        const float needed = plot.pangenomeDockHeight;
        assert(s.autoHeight && needed > 80);
        move(300, win->Pos.y + 2);
        io.AddMouseButtonEvent(0, true); frame();
        io.AddMousePosEvent(300, win->Pos.y + 2 - 40); frame(); frame();
        io.AddMouseButtonEvent(0, false); frame();
        assert(!s.autoHeight && std::abs(plot.pangenomeDockHeight - needed - 40) < 1.5f);
        // A double-click there goes back
        move(300, win->Pos.y + 2);
        for (int k = 0; k < 6; ++k) frame();
        for (int k = 0; k < 2; ++k) {
            io.AddMouseButtonEvent(0, true); frame();
            io.AddMouseButtonEvent(0, false); frame();
        }
        frame(); frame();
        assert(s.autoHeight && std::abs(plot.pangenomeDockHeight - needed) < 1.5f);
        plot.setAllDocked(false);
        frame(); frame();
        assert(plot.pangenomeDockSpace() == 0 && plot.drawingWidth() == width && std::abs(ImGui::FindWindowByName("Pangenome")->Size.y - needed) < 8);
        plot.showUIOverlay = false;
        plot.setScaling();
        frame(); frame();
    }
    // The sample's haplotypes: a row each, HP 1 as the reference and HP 2 with its insertions
    {
        namespace SH = SampleHaplotypes;
        PV::RowsView& v = s.rows;
        s.align.open = false;
        s.showRows = true;
        frame();
        for (int i = 0; i < 500 && !v.result; ++i) { frame(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
        frame(); frame();
        assert(v.result && v.result->tagged && v.result->split && v.result->rows[0].reads == 16 && v.result->rows[1].reads == 14);
        assert(v.result->rows[0].variants.empty() && v.result->assemblies == 6);
        auto insertion = [&](const SH::Row& row) {
            for (size_t i = 0; i < row.variants.size(); ++i) if (row.variants[i].kind == 'I' && row.variants[i].len == 60) return (int)i;
            return -1;
        };
        const int ins = insertion(v.result->rows[1]);
        assert(ins >= 0);
        const SH::Variant& x = v.result->rows[1].variants[(size_t)ins];
        assert(x.n == 10 && x.of == 14 && x.same == 3 && x.called == 6 && !x.both && !x.missing());
        assert(s.items.empty() || !s.showGraph);  // the graph is not drawn with them, until asked for
        auto mark = [&]() {
            for (const auto& it : v.items) if (it.row == 1 && it.variant == ins) return ImVec2(it.x, it.max.y - 3.0f);
            assert(false);
            return ImVec2();
        };
        // A click opens the dialog and outlines the reads with it; another lets go of them
        ImVec2 at = mark();
        click(at.x, at.y);
        assert(v.open && v.row == 1 && v.variant == ins && !s.align.open && plot.pangenomePathsOpen && marked() == 10);
        plot.processed = false; plot.drawScreen();
        assert(marked() == 10);
        at = mark();
        click(at.x, at.y);
        assert(v.open && !v.marked && marked() == 0);
        click(at.x, at.y);
        assert(marked() == 10);
        click(v.max.x - 5, v.min.y + 3);  // and one off the variants
        assert(v.open && marked() == 0);
        // Compared with an assembly that has it: HP 1 lacks it, which is a bar under its line. A
        // click on that keeps the comparison; one off everything ends it
        {
            for (size_t h = 0; h < x.has.size() && s.hap < 0; ++h) if (x.has[h] == SH::Same) s.hap = (int)h;
            assert(s.hap >= 0 && s.colourDiffs);
            frame(); frame();
            const PV::RowItem* low = nullptr;
            for (const auto& it : v.under) {
                assert(it.variant < (int)v.result->rows[(size_t)it.row].extras.size());
                const SH::Extra& e = v.result->rows[(size_t)it.row].extras[(size_t)it.variant];
                assert(e.who[(size_t)s.hap] && e.which[(size_t)s.hap] < e.changes.size());
                const SH::Extra::Change& c = e.changes[e.which[(size_t)s.hap]];
                if (it.row == 0 && c.refLen == 0 && c.len == 60) {
                    assert(c.named && c.have == 3 && c.called == 6 && c.reads > 0 && c.reads <= 16);
                    low = &it;
                }
            }
            assert(low);
            const int was = s.hap;
            const ImVec2 u(low->x, low->max.y - 2.0f);
            click(u.x, u.y);
            assert(s.hap == was);
            s.colourDiffs = false;
            frame(); frame();
            assert(!v.under.empty());
            s.colourDiffs = true;
            click(v.max.x - 5, v.min.y + 3);
            assert(s.hap < 0);
            frame();
            assert(v.under.empty());
        }
        // Zoomed in, the same reads: the result there is still serves
        const auto before = v.result;
        plot.regions[0].start = 1200; plot.regions[0].end = 1800;
        plot.fetchRefSeqs(); plot.processed = false; plot.drawScreen();
        for (int i = 0; i < 20; ++i) { frame(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
        assert(v.result == before && !v.job);
        plot.regions[0].start = 800; plot.regions[0].end = 1900;
        plot.fetchRefSeqs(); plot.processed = false; plot.drawScreen();
        frame(); frame();
        // The graph under them, and either one's dialog closes the other's
        s.showGraph = true;
        for (int k = 0; k < 4; ++k) frame();
        assert(!s.items.empty() && s.canvasMin.y >= v.max.y - 1 && !v.items.empty());
        at = mark();
        click(at.x, at.y);
        assert(v.open);
        p = item(0, 1);
        click(p.x, p.y);
        assert(s.align.open && !v.open && marked() == 10);
        s.showGraph = false;
        frame(); frame();
        assert(!s.align.open && marked() == 0);
        // How much of the pangenome has a variant: one of the sample's, one that is not, and none
        assert(PV::frequencyOf("chr1", 1600, 'I', 60, "") == "3 of 6 (50%)");
        assert(PV::frequencyOf("chr1", 1000, 'D', 100, "") == "1 of 6 (17%), by size");
        assert(PV::frequencyOf("chr1", 1300, 'S', 1, "A") == "not found" && PV::frequencyOf("chr2", 1300, 'S', 1, "A").empty());
        assert(PV::frequencyOfVcf("chr1\t1600\t.\t" + ref.substr(1599, 1) + "\t" + ref[1599] + alt2 + "\t.\t.\t.") == "3 of 6 (50%)");
        assert(PV::frequencyOfVcf("chr1\t1000\t.\tN\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-100") == "1 of 6 (17%), by size");
        assert(PV::frequencyOfVcf("chr1\t1000\t.\tN\tN[chr2:50[\t.\t.\t.").empty() && PV::frequencyOfVcf("chr1\tx").empty());
        // 'Show variants' unticked brings the graph, and both are kept for the next run; what was
        // not changed by hand is not
        {
            std::filesystem::path folder = std::filesystem::temp_directory_path(), none, ini = std::filesystem::path(base).filename().string() + ".ini";
            plot.opts.ini_path = Themes::IniOptions::writeDefaultIni(folder, none, ini).string();
            assert(mINI::INIFile(plot.opts.ini_path).read(plot.opts.myIni));
            s.showOptions = true;
            s.maxAlleles = 7;  // as by a command
            frame(); frame();
            const ImGuiWindow* win = ImGui::FindWindowByName("Pangenome");
            const ImVec2 box(win->DC.CursorStartPos.x + 8, win->DC.CursorStartPos.y + ImGui::GetFrameHeight() * 0.5f);
            click(box.x, box.y);
            assert(!s.showRows && s.showGraph && s.optionsChanged.empty());
            mINI::INIStructure kept;
            assert(mINI::INIFile(plot.opts.ini_path).read(kept));
            assert(kept["pangenome"]["variants"] == "false" && kept["pangenome"]["graph"] == "true" && !kept["pangenome"].has("alleles"));
            s.showRows = true; s.showGraph = false; s.optionsLoaded = false;
            PV::loadOptions(&plot);
            assert(!s.showRows && s.showGraph);
            std::filesystem::remove(plot.opts.ini_path);
            plot.opts.ini_path.clear();
            plot.opts.myIni.clear();
            s.showRows = true; s.showGraph = s.showOptions = false; s.maxAlleles = 4;
            frame(); frame();
        }
        // The wheel over the rows zooms the region, as it does over the reads
        {
            const int start = plot.regions[0].start, end = plot.regions[0].end;
            move((v.min.x + v.max.x) * 0.5f, (v.min.y + v.max.y) * 0.5f);
            io.AddMouseWheelEvent(0, 1); frame(); frame();
            const int in0 = plot.regions[0].start, in1 = plot.regions[0].end;
            assert(in0 > start && in1 < end);
            io.AddMouseWheelEvent(0, -1); frame(); frame();
            assert(plot.regions[0].start < in0 && plot.regions[0].end > in1);
            plot.regions[0].start = start; plot.regions[0].end = end;
            plot.processed = false;
            plot.drawScreen();
            move(1, 1);
        }
        // Without the tags the reads part the same way, and the rows are named otherwise
        SH::Input in;
        in.chrom = "chr1";
        in.lo = 800; in.hi = 1900;
        in.ref = ref;
        in.window = s.window;
        in.ignoreTags = true;
        for (const auto& cl : plot.collections)
            for (const auto& r : cl.readQueue) {
                SH::Read out;
                if (SH::readOf(r.delegate, in.ref, 0, in.lo, in.hi, "chr1", out)) in.reads.push_back(out);
            }
        const auto res = SH::compute(in);
        assert(res && !res->tagged && res->split && (insertion(res->rows[0]) >= 0) != (insertion(res->rows[1]) >= 0));
        const int with = insertion(res->rows[0]) >= 0 ? 1 : 2;
        // How far each assembly is from a row, which the 'Compare with' menu marks them by
        for (const auto& row : res->rows) {
            std::vector<int> differ;
            const SH::Closest c = SH::closestTo(row, 800, 1900, s.source->haplotypes.size(), -1, &differ);
            assert(c.best >= 0 && differ.size() == s.source->haplotypes.size());
            assert(std::count(differ.begin(), differ.end(), 0) == c.exact);
            for (const int d : differ) assert(d < 0 || d >= differ[(size_t)c.best]);
        }
        for (int i = 0; i < 26; ++i) {
            const auto it = res->sideOf.find("r" + std::to_string(i));
            assert(it != res->sideOf.end() && it->second == (i < 16 ? 3 - with : with));
        }
        assert(Utils::sortGroupLabel(Utils::SortType::PANGENOME, Utils::PATH_HAP_A + 1) == "Hap B");
        assert(Utils::sortGroupLabel(Utils::SortType::PANGENOME, Utils::PATH_HAP_NONE) == "Unassigned");
        // More than two allowed, there are still two
        in.maxHaps = 4;
        const auto four = SH::compute(in);
        assert(four && four->split && four->haps == 2 && !four->twoAtMost);
        // A short read among them does not make them short reads; all of them being so does
        in.reads[0].bases = ref.substr((size_t)in.reads[0].start, 500);
        assert(!SH::compute(in)->twoAtMost);
        for (auto& r : in.reads) r.bases = ref.substr((size_t)r.start, 500);
        assert(SH::compute(in)->twoAtMost);
        s.showRows = false;
        frame(); frame();
    }
    // The window closed, the dialog goes with it, and the marks
    p = item(0, 1);
    click(p.x, p.y);
    assert(s.align.open && marked() == 10);
    plot.pangenomeOpen = false;
    frame(); frame();
    assert(!s.align.open && !plot.pangenomePathsOpen && marked() == 0);
    PV::reset();
    s.requested.clear();
    s.align = PV::AlignView();
    s.sortSite = s.allPaths = false;
    s.showRows = true;
    ImGui::DestroyContext();
    for (const std::string& f : {fa, fa + ".fai", bam, bam + ".bai", vcf, vcf + ".tbi"}) std::filesystem::remove(f);
}

int main() {
    testMissingIndex();
    testGeneNames();
    testFilterErrors();
    testVariantQueue();
    testSignalScales();
    testWebLink();
    testCoverageDetails();
    testTagSort();
    testBufferedScrolling(false, Utils::sortByTag("RG"));
    testShareWindow();
    testBundleWindow();
    testReadTags();
    testLabelFilesAndQuit();
    testPangenomePaths();
    testCircosPlot();
    testCircosTraVisitAndTableFilter();
    testOnlineCatalogueAndValidation();
    testOnlineReferenceSwitch();
    testThemeCommandSelection();
    testThemePreviewRendering();
    testThemeBackgroundReplacement();
    testCustomThemePersistence();
    testReferenceWindowOwnership();
    testPanBeyondShortReference();
    testBamFit();
    testExpandedInsertions();
    testMaxView();
    testInversionPairLabels();
    testLinkedPanKeepsRows();
    testAlignmentJump();testAlignmentJumpScrolls();
    testSortAllRegions();
    testPageScroll();
    testPageFootTab();
    testIconHints();
    testWheelScroll();
    testPlotPick();
    testCoverageMaxLabel();
    testRegionZoomButtons();
    testInterfaceScale();
    testTranslationFrames();
    testHiddenMismatchPrefix();
    testLeftClipDrawingPastRightEdge();
    testStableRowGaps();
    testLeftPanPacksAgainstPile();
    testHaplotypeRows();
    testCoverageBaseCounts();
    testPatternFilters();
    testBufferedScrolling(false);
    testBufferedScrolling(true);
    testBufferedScrolling(false, Utils::SortType::STRAND);
    testBufferedScrolling(false, Utils::SortType::HP);
    Themes::IniOptions opts;
    opts.theme = Themes::IgvTheme();
    opts.theme.setAlphas();
    opts.labels = "PASS,FAIL,REVIEW";
    opts.number = {1, 1};
    std::vector<std::string> bams, tracks;
    std::vector<Utils::Region> regions;
    std::string reg = "chr1:10-100";
    regions.push_back(Utils::parseRegion(reg));
    Manager::GwPlot plot("", bams, opts, regions, tracks);
    plot.setImageSize(1000, 700);
    plot.showUIOverlay = true;
    plot.setScaling();
    std::string variantPath = (std::filesystem::temp_directory_path() /
        ("gw-ui-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".vcf")).string();
    std::ofstream(variantPath) << "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t20\tvariant\tA\t<DEL>\t60\tPASS\tEND=40\n";
    plot.addVariantTrack(variantPath, 0, false, true);
    plot.variantTracks[0].nextN(1);
    auto& label = plot.variantTracks[0].multiLabels.at(0);
    label.labels = {"PASS", "FAIL", "REVIEW"}; label.i = 0;
    plot.labelTableDialogOpen = true;
    ImGui::CreateContext();
    auto& io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.DisplaySize = {1000, 700};
    io.DeltaTime = 1.0f/60;
    unsigned char* pixels; int w, h;
    io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);
    // The real GW menu must route actions through the optional remote transport,
    // while preserving the local view (there are no local genomic data to fetch).
    {
        std::string sent;
        plot.remoteCommand = [&](const std::string& command) { sent = command; };
        plot.inputText = "chr1:20-50";
        plot.commandProcessed();
        assert(sent == "chr1:20-50" && plot.regions[0].start == 10);
        // The browser uses the native command editor, including caret edits,
        // history and Escape. No local data are touched on submission.
        assert(plot.commandKey(GLFW_KEY_SLASH, 0, GLFW_PRESS, 0));
        plot.commandChar('/'); // activation character is suppressed
        for (char c : std::string("helpX")) plot.commandChar(c);
        plot.commandKey(GLFW_KEY_BACKSPACE, 0, GLFW_PRESS, 0);
        assert(plot.inputText == "help");
        plot.commandKey(GLFW_KEY_ENTER, 0, GLFW_PRESS, 0);
        assert(sent == "help" && !plot.commandBoxOpen());
        plot.commandKey(GLFW_KEY_SLASH, 0, GLFW_PRESS, 0); plot.commandChar('/');
        plot.commandKey(GLFW_KEY_UP, 0, GLFW_PRESS, 0);
        assert(plot.inputText == "help");
        plot.commandKey(GLFW_KEY_ESCAPE, 0, GLFW_PRESS, 0);
        assert(!plot.commandBoxOpen());
        auto menuFrame = [&]() {
            ImGui::NewFrame(); bool redraw = false;
            Menu::drawImGuiTopMenu(&plot, plot.gap, plot.fonts.overlayHeight, redraw);
            ImGui::Render();
        };
        auto menuClick = [&](float x, float y) {
            io.AddMousePosEvent(x,y); menuFrame();
            io.AddMouseButtonEvent(0,true); menuFrame();
            io.AddMouseButtonEvent(0,false); menuFrame();
        };
        menuFrame(); menuFrame();
        const ImVec2 viewAt = viewButton(plot, menuFrame);
        menuClick(viewAt.x, viewAt.y);
        menuFrame();
        auto& popups = ImGui::GetCurrentContext()->OpenPopupStack;
        assert(!popups.empty() && popups.back().Window);
        auto* popup = popups.back().Window;
        // Refresh is the last item of the View popup
        const ImGuiID refreshId = ImHashStr("Refresh", 0, popup->ID);
        ImVec2 refreshAt(-1, -1);
        for (float y = popup->WorkRect.Max.y; y > popup->WorkRect.Min.y && refreshAt.x < 0; y -= 2) {
            io.AddMousePosEvent(popup->WorkRect.Min.x + 8, y); menuFrame();
            if (GImGui->HoveredId == refreshId) refreshAt = ImVec2(popup->WorkRect.Min.x + 8, y);
        }
        assert(refreshAt.x >= 0);
        menuClick(refreshAt.x, refreshAt.y);
        assert(sent == "refresh");
        io.AddKeyEvent(ImGuiKey_Escape,true); menuFrame();
        io.AddKeyEvent(ImGuiKey_Escape,false); menuFrame();
        plot.remoteCommand = {};
    }

    ImGui::GetPlatformIO().Platform_SetClipboardTextFn = [](ImGuiContext*, const char* text) { clipboard = text; };
    {
        ImGui::FileBrowser browser(ImGuiFileBrowserFlags_EnterNewFilename |
            ImGuiFileBrowserFlags_MultipleSelection | ImGuiFileBrowserFlags_ConfirmOnEnter);
        browser.SetTitle("Path entry regression");
        const auto directory = browser.GetDirectory();
        std::vector<std::pair<std::string, std::string>> paths{
            {"reads with spaces.bam", (directory / "reads with spaces.bam").string()},
            {variantPath, variantPath},
            {"https://example.org/data/reads.bam", "https://example.org/data/reads.bam"},
            {"ftp://example.org/variants.vcf.gz", "ftp://example.org/variants.vcf.gz"},
            {"~/reads.bam", (std::filesystem::path(std::getenv("HOME")) / "reads.bam").string()}
        };
        for (const auto& path : paths) {
            browser.SetInputName(path.first); browser.Open();
            auto browserFrame = [&]() { ImGui::NewFrame(); browser.Display(); ImGui::Render(); };
            browserFrame(); browserFrame();
            assert(browser.PeekSelected().at(0).string() == path.second);
            io.AddKeyEvent(ImGuiKey_Enter, true); browserFrame();
            assert(browser.HasSelected());
            assert(browser.GetSelected().string() == path.second);
            assert(browser.GetMultiSelected().at(0).string() == path.second);
            io.AddKeyEvent(ImGuiKey_Enter, false); browserFrame();
            browser.ClearSelected();
        }
    }
    {
        // Widths below the former 500px minimum made Settings alternate sizes
        // every frame. Keep the footer fixed while only the options scroll.
        const auto originalGeneral = plot.opts.myIni["general"];
        for (const char* key : {"coverage", "log2_cov", "expand_tracks", "scale_bar",
                               "data_labels", "sv_arcs", "mods", "vcf_as_tracks"})
            plot.opts.myIni["general"][key] = "true";
        bool open = true, redraw = false;
        for (const ImVec2 size : {ImVec2(300, 180), ImVec2(480, 300), ImVec2(1000, 700)}) {
            io.DisplaySize = size;
            bool scrollbar = false;
            for (int f = 0; f < 12; ++f) {
                ImGui::NewFrame();
                Menu::drawImGuiSettings(&plot, &open, redraw, nullptr);
                ImGui::Render();
                auto* settings = ImGui::FindWindowByName("Settings");
                assert(settings && settings->Size.x == size.x && settings->Size.y == size.y);
                assert(settings->Pos.x == 0 && settings->Pos.y == 0 && !settings->ScrollbarY);
                ImGuiWindow* content = nullptr;
                for (auto* child : settings->DC.ChildWindows)
                    if (std::strstr(child->Name, "##settings_content")) content = child;
                assert(content);
                assert(content->Pos.y + content->Size.y + ImGui::GetFrameHeight() <=
                       settings->InnerRect.Max.y);
                if (f == 3) scrollbar = content->ScrollbarY;
                if (f > 3) assert(content->ScrollbarY == scrollbar);
            }
            if (size.y == 180) assert(scrollbar);
        }
        plot.opts.myIni["general"] = originalGeneral;
        io.DisplaySize = ImVec2(1000, 700);
    }
    // The browser uses the same scale-bar preview state as native GW.
    {
        const bool savedScaleBar=plot.opts.scale_bar;
        plot.opts.scale_bar=true;
        assert(plot.beginScaleBarSelection(100,plot.topMenuSpace+1));
        assert(plot.scaleBarSelectionActive());
        plot.endScaleBarSelection(); assert(!plot.scaleBarSelectionActive());
        assert(!plot.beginScaleBarSelection(100,plot.fb_height));
        plot.opts.scale_bar=savedScaleBar;
    }
    // Cursor guides are immediate ImGui geometry, independent of read rendering.
    {
        const auto savedMode=plot.mode; const bool savedLine=plot.drawLine;
        const float savedScale=plot.monitorScale, savedRef=plot.refSpace, savedSlider=plot.sliderSpace;
        plot.mode=Manager::SINGLE; plot.drawLine=true; plot.monitorScale=1;
        plot.refSpace=100; plot.sliderSpace=30;
        auto guide=[&](float x,float y) {
            io.AddMousePosEvent(x,y); ImGui::NewFrame();
            io.WantCaptureMouse=false;
            Menu::drawImGuiCursorLine(&plot);
            auto* list=ImGui::GetBackgroundDrawList();
            std::pair<int,float> result{list->VtxBuffer.Size,list->VtxBuffer.empty()?0:list->VtxBuffer[0].pos.x};
            ImGui::Render(); return result;
        };
        const auto first=guide(100,200), second=guide(200,200);
        assert(first.first>0 && first.first==second.first);
        assert(std::abs(second.second-first.second-100.f)<.01f);
        plot.monitorScale=2;
        assert(guide(100,100).first>0);
        plot.drawLine=false; assert(guide(100,100).first==0);
        plot.drawLine=true; assert(guide(-100,-100).first==0);
        plot.mode=savedMode; plot.drawLine=savedLine; plot.monitorScale=savedScale;
        plot.refSpace=savedRef; plot.sliderSpace=savedSlider;
    }
    // Track separators preview locally and emit one command on release.
    {
        auto savedMode=plot.mode; const float savedScale=plot.monitorScale, savedRef=plot.refSpace, savedSlider=plot.sliderSpace;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.refSpace=50; plot.sliderSpace=30;
        plot.remoteTracks={{300,100,"first"},{400,100,"second"}};
        std::vector<std::string> sent;
        plot.remoteCommand=[&](const std::string& command){sent.push_back(command);};
        auto frame=[&](){ImGui::NewFrame(); Menu::drawImGuiTrackSeparators(&plot); ImGui::Render();};
        io.AddMousePosEvent(200,300); frame(); frame();
        io.AddMouseButtonEvent(0,true); frame();
        io.AddMousePosEvent(200,270); frame(); frame(); assert(sent.empty());
        io.AddMouseButtonEvent(0,false); frame();
        assert(sent.size()==1 && sent[0].rfind("track-resize 0 ",0)==0);
        sent.clear(); io.AddMousePosEvent(200,400); frame(); frame();
        io.AddMouseButtonEvent(0,true); frame(); io.AddMousePosEvent(200,380); frame();
        io.AddKeyEvent(ImGuiKey_Escape,true); frame();
        io.AddMouseButtonEvent(0,false); frame(); assert(sent.empty());
        io.AddKeyEvent(ImGuiKey_Escape,false); frame();
        plot.remoteCommand={}; plot.remoteTracks.clear(); plot.mode=savedMode;
        plot.monitorScale=savedScale; plot.refSpace=savedRef; plot.sliderSpace=savedSlider;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // Remote scrollbar movement stays local until release, even for small views.
    {
        const auto savedOptions=plot.opts;
        const float savedTrackY=plot.trackY, savedScale=plot.monitorScale;
        const auto savedMode=plot.mode;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.trackY=250;
        plot.opts.alignments=true; plot.opts.tlen_yscale=false;
        plot.remoteScrollbars={{0,100,500,100,0,true}};
        std::vector<std::string> sent;
        plot.remoteCommand=[&](const std::string& command) { sent.push_back(command); };
        auto frame=[&]() { ImGui::NewFrame(); Menu::drawImGuiAlignmentScrollbars(&plot); ImGui::Render(); };
        io.AddMousePosEvent(490,115); frame(); frame();
        io.AddMouseButtonEvent(0,true); frame();
        io.AddMousePosEvent(490,280); frame(); frame();
        assert(sent.empty());
        io.AddMouseButtonEvent(0,false); frame();
        assert(sent.size()==1 && sent[0].rfind("vscroll 0 ",0)==0);
        plot.remoteCommand={}; plot.remoteScrollbars.clear();
        plot.opts=savedOptions; plot.trackY=savedTrackY; plot.monitorScale=savedScale; plot.mode=savedMode;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // The View popup's Sort and Hide submenus route every item through an existing
    // command and stay open after a selection, so several can be toggled.
    {
        const auto savedOptions=plot.opts;
        plot.remoteScrollbars={{0,100,500,100,0,true}};
        std::vector<std::string> sent;
        plot.remoteCommand=[&](const std::string& command){sent.push_back(command);};
        auto menuFrame=[&]() {
            ImGui::NewFrame(); bool redraw=false;
            Menu::drawImGuiTopMenu(&plot, plot.gap, plot.fonts.overlayHeight, redraw);
            ImGui::Render();
            assert(GImGui->DebugDrawIdConflictsId==0);
        };
        auto click=[&](float x,float y) {
            io.AddMousePosEvent(x,y); menuFrame();
            io.AddMouseButtonEvent(0,true); menuFrame();
            io.AddMouseButtonEvent(0,false); menuFrame();
        };
        auto& stack=ImGui::GetCurrentContext()->OpenPopupStack;
        menuFrame(); menuFrame();
        const ImVec2 viewAt=viewButton(plot,menuFrame);
        const float bx=viewAt.x, by=viewAt.y;
        // Hover the named submenu entry of the View popup, then click down its rows
        auto runSubmenu=[&](const char* name) {
            sent.clear();
            menuFrame(); menuFrame();
            click(bx,by); menuFrame();
            assert(stack.Size==1);
            ImGuiWindow* view=stack.back().Window;
            const ImGuiID id=ImHashStr(name,0,view->ID);
            bool opened=false;
            for (float y=view->WorkRect.Min.y; y<view->WorkRect.Max.y && !opened; y+=2) {
                io.AddMousePosEvent(view->WorkRect.Min.x+8,y); menuFrame(); menuFrame();
                opened = GImGui->HoveredId==id && stack.Size==2;
            }
            assert(opened);
            const ImRect work=stack.back().Window->WorkRect;
            io.AddMousePosEvent(work.Min.x+8,work.Min.y+2); menuFrame(); menuFrame();
            for (float y=work.Min.y+2; y<work.Max.y; y+=ImGui::GetFrameHeight()*.25f) {
                size_t before=sent.size();
                click(work.Min.x+8,y);
                assert(stack.Size>=2);  // selections never close the menu; Sort has a submenu of tags
                if (sent.size()>before) y+=ImGui::GetFrameHeight()*.5f;
            }
            click(600,650);  // clicking outside dismisses it
            assert(stack.empty());
        };
        auto has=[&](const std::string& c){ return std::find(sent.begin(),sent.end(),c)!=sent.end(); };
        // Menu rows (Sort, Hide, Link) use the same pitch as the checkboxes above them
        {
            menuFrame(); click(bx,by); menuFrame();
            ImGuiWindow* view=stack.back().Window;
            auto firstY=[&](const char* name) {
                const ImGuiID id=ImHashStr(name,0,view->ID);
                for (float y=view->WorkRect.Min.y; y<view->WorkRect.Max.y; y+=0.5f) {
                    io.AddMousePosEvent(view->WorkRect.Min.x+4,y); menuFrame();
                    if (GImGui->HoveredId==id) return y;
                }
                return -1.f;
            };
            const float a=firstY("Alignments"), c=firstY("Coverage");
            const float sortY=firstY("Sort"), hideY=firstY("Hide"), linkY=firstY("Link");
            assert(a>=0 && c>a && sortY>c && hideY>sortY && linkY>hideY);
            // Sort's hit area starts below the separator, so compare the Hide -> Link pitch
            assert(std::abs((linkY-hideY)-(c-a))<1.0f);
            click(600,650);
        }
        runSubmenu("Sort");
        assert(has("sort strand") && has("sort hap") && !has("sort none"));  // None is current
        assert(has("sort tag RG"));
        plot.regions[0].sortOption=Utils::SortType::STRAND;
        runSubmenu("Sort");
        assert(has("sort none") && has("sort hap") && !has("sort strand"));
        plot.regions[0].sortOption=Utils::SortType::NONE;
        runSubmenu("Link");
        assert(has("link sv") && has("link all") && !has("link none"));  // None is current
        runSubmenu("Hide");
        assert(has("filter ~flag & 1024") && has("filter ~flag & 256") && has("filter ~flag & 2048") &&
               has("filter mapq > 0") && !has("filter ~flag & 512") && !has("refresh"));
        // An active quick filter is unticked with remove-filter, and Clear filters appears
        Parse::Parser dup(std::cerr); std::string expr="~flag & 1024";
        dup.set_filter(expr,1,1); plot.filters.push_back(dup);
        runSubmenu("Hide");
        assert(has("remove-filter ~flag & 1024") && !has("filter ~flag & 1024") && has("refresh"));
        plot.filters.clear();
        plot.remoteCommand={}; plot.remoteScrollbars.clear(); plot.opts=savedOptions;
        io.AddMousePosEvent(-100,-100); menuFrame();
    }
    // The ylim box appears only near the read scrollbar and sends ylim on +.
    {
        const auto savedOptions=plot.opts;
        const float savedTrackY=plot.trackY, savedScale=plot.monitorScale;
        const auto savedMode=plot.mode;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.trackY=250;
        plot.opts.alignments=true; plot.opts.tlen_yscale=false; plot.opts.ylim=50;
        plot.remoteScrollbars={{0,100,500,100,0,true}};
        std::vector<std::string> sent;
        plot.remoteCommand=[&](const std::string& command){sent.push_back(command);};
        auto frame=[&]() { ImGui::NewFrame(); Menu::drawImGuiAlignmentScrollbars(&plot); Menu::drawImGuiYlimBox(&plot); ImGui::Render(); };
        auto boxVisible=[&]() { auto* w=ImGui::FindWindowByName("##ylim_box"); return w && w->Active; };
        io.AddMousePosEvent(250,200); frame(); frame();
        assert(!boxVisible());
        io.AddMousePosEvent(490,200); frame(); frame();
        assert(boxVisible());
        auto* box=ImGui::FindWindowByName("##ylim_box");
        // Move onto the box itself, then press its + step button (the rightmost widget)
        ImVec2 plus(box->Pos.x+box->Size.x-box->Size.y*.5f, box->Pos.y+box->Size.y*.5f);
        io.AddMousePosEvent(plus.x,plus.y); frame(); frame();
        assert(boxVisible());
        io.AddMouseButtonEvent(0,true); frame();
        io.AddMouseButtonEvent(0,false); frame();
        assert(sent.size()==1 && sent[0]=="ylim 55");
        // Leaving the area hides the box after a short delay
        io.AddMousePosEvent(100,400);
        for (int f=0; f<60; ++f) frame();
        assert(!boxVisible());
        plot.remoteCommand={}; plot.remoteScrollbars.clear();
        plot.opts=savedOptions; plot.trackY=savedTrackY; plot.monitorScale=savedScale; plot.mode=savedMode;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // Tools sections and the track manager have no conflicting IDs, and Count
    // tabulates every region (two regions here, with one alignment file).
    {
        std::string hdrText="@SQ\tSN:chr1\tLN:1000\n";
        auto* hdr=sam_hdr_parse(hdrText.size(), hdrText.c_str());
        std::string r2="chr1:200-300";
        plot.regions.push_back(Utils::parseRegion(r2));
        plot.bam_paths={"reads.bam"}; plot.bams={nullptr}; plot.headers={hdr};
        plot.collections.clear();
        plot.collections.resize(2);
        for (int i=0;i<2;++i) {
            plot.collections[i].bamIdx=0; plot.collections[i].regionIdx=i;
            plot.collections[i].region=&plot.regions[i];
        }
        plot.markers.push_back({"chr1", 50, 51});
        plot.tracks.emplace_back();
        plot.tracks.back().kind=HGW::FType::ROI;
        Utils::TrackBlock roi; roi.chrom="chr1"; roi.start=20; roi.end=40; roi.name="roi";
        plot.tracks.back().allBlocks["chr1"].add(20,40,roi);
        plot.tracks.back().allBlocks["chr1"].index();
        plot.tracks.emplace_back(); plot.tracks.back().kind=HGW::FType::BED_NOI; plot.tracks.back().path="a.bed";
        plot.commandDialogOpen=true; plot.trackManagerOpen=true;
        const bool savedVariantsOpen=plot.labelTableDialogOpen;
        plot.labelTableDialogOpen=false;  // Tools takes the full dock height
        auto frame=[&]() {
            ImGui::NewFrame(); bool redraw=false;
            Menu::drawImGuiCommandDialog(&plot, &plot.commandDialogOpen, redraw);
            Menu::drawImGuiTrackManager(&plot, &plot.trackManagerOpen, redraw);
            ImGui::Render();
        };
        frame();
        auto* tools=ImGui::FindWindowByName("Tools"); assert(tools);
        auto* tracks=ImGui::FindWindowByName("Tracks"); assert(tracks);
        tracks->Pos=ImVec2(0,0); tracks->Size=ImVec2(480,690);  // Tools is docked on the right
        for (const char* h : {"Count", "Filter", "Find read", "Introns", "Markers & ROI", "Save", "Sort"})
            tools->StateStorage.SetInt(tools->GetID(h), 1);
        for (int f=0; f<4; ++f) frame();
        // Hover every widget; ImGui flags any two items sharing an ID
        auto sweepFor=[&](ImGuiWindow* w, ImGuiID target) {
            ImVec2 found(-1,-1);
            for (float y=w->Pos.y+2; y<w->Pos.y+w->Size.y; y+=4)
                for (float x=w->Pos.x+4; x<w->Pos.x+w->Size.x; x+=12) {
                    io.AddMousePosEvent(x,y); frame();
                    assert(GImGui->DebugDrawIdConflictsId==0);
                    if (target && GImGui->HoveredId==target && found.x<0) found=ImVec2(x,y);
                }
            return found;
        };
        ImVec2 countBtn=sweepFor(tools, ImHashStr("Count##run", 0, tools->ID));
        sweepFor(tracks, 0);
        assert(countBtn.x>=0);
        io.AddMousePosEvent(countBtn.x,countBtn.y); frame();
        io.AddMouseButtonEvent(0,true); frame();
        io.AddMouseButtonEvent(0,false); frame(); frame();
        sweepFor(tools, 0);  // the results table, with one column per region
        bool sawTable=false;
        for (int i=0; i<GImGui->Tables.GetMapSize(); ++i) {
            auto* t=GImGui->Tables.TryGetMapData(i);
            if (t && t->ID==ImHashStr("##counts", 0, tools->ID) && t->ColumnsCount==3) sawTable=true;
        }
        assert(sawTable);
        // Filter: ticking every Keep row adds the or'd pattern filter, every Remove row the and'd one
        auto findTable=[&](const char* name) -> ImGuiTable* {
            for (int i=0; i<GImGui->Tables.GetMapSize(); ++i) {
                auto* t=GImGui->Tables.TryGetMapData(i);
                if (t && t->OuterWindow && t->OuterWindow->RootWindow==tools && t->ID==ImHashStr(name,0,tools->ID)) return t;
            }
            return nullptr;
        };
        // Only Filter open so its table is fully in view
        for (const char* h : {"Count", "Find read", "Introns", "Markers & ROI", "Save", "Sort"})
            tools->StateStorage.SetInt(tools->GetID(h), 0);
        frame(); frame();
        ImVec2 applyBtn=sweepFor(tools, ImHashStr("Apply Filters", 0, tools->ID));
        assert(applyBtn.x>=0);
        auto* flagsTable=findTable("##samflags"); assert(flagsTable);
        auto toolClick=[&](float x,float y) {
            io.AddMousePosEvent(x,y); frame();
            io.AddMouseButtonEvent(0,true); frame();
            io.AddMouseButtonEvent(0,false); frame();
        };
        auto tickColumn=[&](int column) {
            const float x=flagsTable->Columns[column].WorkMinX+ImGui::GetFrameHeight()*0.5f;  // checkbox square
            const float rowH=ImGui::GetFrameHeight();
            for (float y=flagsTable->OuterRect.Min.y+rowH*1.5f; y<flagsTable->OuterRect.Max.y; y+=rowH*0.5f) {
                ImGuiID before=GImGui->HoveredId;
                io.AddMousePosEvent(x,y); frame();
                if (GImGui->HoveredId && GImGui->HoveredId!=before) { toolClick(x,y); y+=rowH*0.5f; }
            }
        };
        auto hasFilter=[&](const std::string& f) {
            return std::any_of(plot.filters.begin(), plot.filters.end(), [&](const Parse::Parser& p){ return p.filter_str==f; });
        };
        tickColumn(1);
        toolClick(applyBtn.x, applyBtn.y);
        assert(hasFilter("pattern == del or pattern == dup or pattern == inv_f or pattern == inv_r or pattern == tra"));
        tickColumn(2);
        toolClick(applyBtn.x, applyBtn.y);
        assert(hasFilter("pattern != del and pattern != dup and pattern != inv_f and pattern != inv_r and pattern != tra"));
        assert(!hasFilter("pattern == del or pattern == dup or pattern == inv_f or pattern == inv_r or pattern == tra"));
        plot.filters.clear();
        auto* cp=&plot; std::ostringstream out;
        std::string cmd="remove-roi chr1:20-40"; Commands::run_command_map(cp, cmd, out);
        assert(plot.tracks[0].allBlocks["chr1"].data.empty());
        cmd="remove-marker chr1:50"; Commands::run_command_map(cp, cmd, out);
        assert(plot.markers.empty());
        plot.tracks.clear(); plot.collections.clear(); plot.bam_paths.clear(); plot.bams.clear(); plot.headers.clear();
        plot.regions.pop_back();
        plot.commandDialogOpen=false; plot.trackManagerOpen=false;
        plot.labelTableDialogOpen=savedVariantsOpen;
        io.AddMousePosEvent(-100,-100); frame();
        sam_hdr_destroy(hdr);
    }
    // move-bam reorders bams, headers and indexes, and intron tracks follow their bam
    {
        std::string hdrText="@SQ\tSN:chr1\tLN:1000\n";
        auto* h1=sam_hdr_parse(hdrText.size(), hdrText.c_str());
        auto* h2=sam_hdr_parse(hdrText.size(), hdrText.c_str());
        auto* h3=sam_hdr_parse(hdrText.size(), hdrText.c_str());
        Themes::IniOptions options; options.threads=1;
        std::vector<std::string> none; std::vector<Utils::Region> rg{Utils::Region("chr1",1,100)};
        Manager::GwPlot plot("test/test.fa",none,options,rg,none); plot.terminalOutput=false;
        plot.bam_paths={"a.bam","b.bam","c.bam"};
        plot.bams={nullptr,nullptr,nullptr};
        plot.headers={h1,h2,h3};
        plot.indexes={nullptr,nullptr,nullptr};
        plot.tracks.emplace_back(); plot.tracks.back().kind=HGW::FType::INTRON; plot.tracks.back().bamIndex=2;
        std::ostringstream out;
        std::string cmd="move-bam 2 0"; Commands::run_command_map(&plot, cmd, out);
        assert((plot.bam_paths==std::vector<std::string>{"c.bam","a.bam","b.bam"}));
        assert(plot.headers[0]==h3 && plot.headers[1]==h1 && plot.headers[2]==h2);  // headers move with their bam
        assert(plot.tracks[0].bamIndex==0);                  // intron track follows its bam
        cmd="move-bam 0 2"; Commands::run_command_map(&plot, cmd, out);
        assert((plot.bam_paths==std::vector<std::string>{"a.bam","b.bam","c.bam"}));
        assert(plot.headers[0]==h1 && plot.headers[2]==h3);
        assert(plot.tracks[0].bamIndex==2);
        cmd="move-bam 0 5"; Commands::run_command_map(&plot, cmd, out);  // out of range: order unchanged
        assert(plot.bam_paths[0]=="a.bam");
        plot.headers.clear(); plot.tracks.clear();  // keep ownership of the parsed headers
        sam_hdr_destroy(h1); sam_hdr_destroy(h2); sam_hdr_destroy(h3);
    }
    // Output constraints must stay consistent on narrow remote viewports.
    {
        plot.remoteCommand = [](const std::string&) {};
        for (auto size : {ImVec2(539,582), ImVec2(300,180), ImVec2(1000,700)}) {
            io.DisplaySize=size;
            plot.showCommandStatus=true;
            plot.lastCommandOutputAnsi="Error: unknown command\n" + std::string(300,'x') + "\n";
            ++plot.lastCommandOutputFrame;
            ImVec2 stable;
            for (int f=0;f<24;++f) {
                ImGui::NewFrame(); Menu::drawImGuiCommandStatus(&plot); ImGui::Render();
                auto* win=ImGui::FindWindowByName("Output"); assert(win);
                assert(win->Size.x <= size.x && win->Size.y <= size.y);
                if (f==5) stable=win->Size;
                if (f>5) assert(win->Size.x==stable.x && win->Size.y==stable.y);
            }
            plot.showCommandStatus=false;
            ImGui::NewFrame(); ImGui::Render();
        }
        plot.remoteCommand={}; io.DisplaySize=ImVec2(1000,700);
    }
    // Hovering a read's flag value lists what its bits mean; other values have no tooltip
    {
        Manager::GwPlot::ReadPopup rp; rp.uid=4242; rp.x=200; rp.y=100;
        rp.ansi="\033[1mqname    \033[00mread1\n\033[1mflag     \033[00m99\n\033[1mmapq     \033[00m60\n";
        plot.readPopups={rp};
        auto pop=[&]{ ImGui::NewFrame(); Menu::drawImGuiInfoPopup(&plot); ImGui::Render(); };
        pop(); pop();
        auto* win=ImGui::FindWindowByName("Read info##readpopup4242"); assert(win);
        auto tooltipAt=[&](float y){
            io.AddMousePosEvent(win->Pos.x+win->Size.x*0.75f, y);
            for (int k=0;k<60;++k) pop();
            auto* t=ImGui::FindWindowByName("##Tooltip_00"); return t && t->Active;
        };
        std::vector<float> hits;
        for (float y=win->Pos.y+ImGui::GetFrameHeight(); y<win->Pos.y+win->Size.y; y+=ImGui::GetFrameHeight()*0.5f)
            if (tooltipAt(y)) hits.push_back(y);
        assert(!hits.empty());  // only the flag row explains itself
        const float rowH=ImGui::GetFrameHeight()*1.5f;
        for (float y : hits) assert(std::abs(y-hits.front())<=rowH);
        plot.readPopups.clear(); io.AddMousePosEvent(-100,-100); pop();
    }
    // Output text fills the window as one wrapped, mouse-selectable box with a single scrollbar
    {
        plot.showCommandStatus=true;
        plot.lastCommandOutputAnsi="Genome: could not open Human (GRCh37/hg19)\n"+std::string(400,'y')+"\n";
        ++plot.lastCommandOutputFrame;
        auto out=[&]{ ImGui::NewFrame(); Menu::drawImGuiCommandStatus(&plot); ImGui::Render(); };
        out(); out();
        auto* win=ImGui::FindWindowByName("Output"); assert(win && win->DC.ChildWindows.Size==1);
        auto* box=win->DC.ChildWindows[0];
        assert(box->Size.x>=win->ContentRegionRect.GetWidth()-1 && !box->ScrollbarX);  // wrapped, full width
        const ImVec2 a(box->Pos.x+8, box->Pos.y+8), b(box->Pos.x+80, box->Pos.y+8);
        io.AddMousePosEvent(a.x,a.y); out();
        io.AddMouseButtonEvent(0,true); out();
        io.AddMousePosEvent(b.x,b.y); out(); out();
        io.AddMouseButtonEvent(0,false); out();
        auto* state=ImGui::GetInputTextState(ImGui::GetActiveID()?ImGui::GetActiveID():GImGui->InputTextState.ID);
        assert(state && state->HasSelection());
        plot.showCommandStatus=false; io.AddMousePosEvent(-100,-100); out();
    }
    // Escape dismisses only the foremost dialog, including when a file
    // browser modal is layered over ordinary windows.
    {
        plot.helpDialogOpen = true;
        plot.commandDialogOpen = true;
        plot.showCommandStatus = true;
        plot.lastCommandOutputAnsi = "Error: command not understood\n";
        plot.lastCommandOutputFrame = 100;
        auto dialogFrame = [&]() {
            ImGui::NewFrame();
            bool redraw = false;
            Menu::drawImGuiHelpDialog(&plot, &plot.helpDialogOpen, redraw);
            Menu::drawImGuiCommandDialog(&plot, &plot.commandDialogOpen, redraw);
            Menu::drawImGuiCommandStatus(&plot);
            Menu::drawImGuiOpenDialog(&plot, &plot.openDialogOpen, redraw);
            ImGui::Render();
        };
        auto escape = [&]() {
            io.AddKeyEvent(ImGuiKey_Escape, true); dialogFrame();
            io.AddKeyEvent(ImGuiKey_Escape, false); dialogFrame();
        };
        dialogFrame(); dialogFrame();
        assert(Menu::hasImGuiEscapeTarget());
        ImGui::BringWindowToDisplayFront(ImGui::FindWindowByName("Output"));
        escape();
        assert(!plot.showCommandStatus && plot.helpDialogOpen && plot.commandDialogOpen);
        assert(!plot.lastCommandOutputAnsi.empty());
        plot.openDialogOpen = true;
        dialogFrame(); dialogFrame();
        escape();
        assert(!plot.openDialogOpen && plot.helpDialogOpen && plot.commandDialogOpen);
        ImGui::BringWindowToDisplayFront(ImGui::FindWindowByName("Tools"));
        escape();
        assert(!plot.commandDialogOpen && plot.helpDialogOpen);
        escape();
        assert(!plot.helpDialogOpen);
        dialogFrame();
        assert(!Menu::hasImGuiEscapeTarget());
    }
    bool scrollbars = false;
    auto frame = [&]() {
        ImGui::NewFrame();
        bool redraw = false;
        Menu::drawImGuiLabelTableDialog(&plot, redraw);
        if (scrollbars) Menu::drawImGuiAlignmentScrollbars(&plot);
        Menu::drawImGuiTrackPopup(&plot);
        ImGui::Render();
    };
    auto click = [&](float x, float y) {
        io.AddMousePosEvent(x, y); frame();
        io.AddMouseButtonEvent(0, true); frame();
        io.AddMouseButtonEvent(0, false); frame();
    };
    // Side panels float unless 'dock_windows' is set; main() docks the table itself when given -v
    assert(!plot.opts.dock_windows && !plot.labelTableDocked);
    plot.labelTableDocked = true;
    frame(); frame();
    auto* variantWindow = ImGui::FindWindowByName("Variants");
    assert(variantWindow->Pos.y == 0 && variantWindow->Size.y == io.DisplaySize.y);
    assert(variantWindow->WindowBorderSize == 0 && variantWindow->WindowRounding == 0);
    float titleH = ImGui::GetFrameHeight();
    float dockW = titleH - 4;
    float dockX = variantWindow->Pos.x + variantWindow->Size.x - titleH - dockW/2 - 4;
    float dockY = variantWindow->Pos.y + titleH/2;
    click(dockX, dockY);
    assert(!plot.labelTableDocked);
    frame();
    assert(variantWindow->Size.y < io.DisplaySize.y - 24);
    dockX = variantWindow->Pos.x + variantWindow->Size.x - titleH - dockW/2 - 4;
    dockY = variantWindow->Pos.y + titleH/2;
    click(dockX, dockY);
    assert(plot.labelTableDocked);
    frame();
    auto table = [&](int columns) -> ImGuiTable* {
        for (int i=0; i<GImGui->Tables.GetMapSize(); ++i) {
            auto* t = GImGui->Tables.TryGetMapData(i);
            // Other dialogs' tables stay in the pool; only look inside the Variants window
            if (t && t->ColumnsCount == columns && t->OuterWindow && t->OuterWindow->RootWindow == variantWindow) return t;
        }
        return nullptr;
    };
    auto* master = table(3);
    assert(master);
    // Columns: Position, Label, comment dots
    click(master->Columns[1].WorkMinX + 10, master->RowPosY1 + ImGui::GetTextLineHeight()/2);
    assert(label.i == 1);
    assert(label.clicked && !label.savedDate.empty());
    assert(plot.mode == Manager::Show::SINGLE);
    auto* details = table(2);
    assert(details);
    click(details->Columns[0].WorkMinX + 10, details->OuterRect.Min.y + ImGui::GetTextLineHeight()/2);
    assert(clipboard == "chr1:" + std::to_string(label.pos + 1));
    click(details->Columns[0].WorkMinX + 10, details->OuterRect.Min.y + ImGui::GetTextLineHeight()*1.5f + ImGui::GetStyle().CellPadding.y*2);
    assert(clipboard == "chr1:40");
    assert(ImGui::FindWindowByName("Variants")->ScrollMax.y == 0);
    auto* listWindow = master->OuterWindow;
    float headerX = listWindow->Pos.x + 20;
    float headerY = listWindow->Pos.y - ImGui::GetStyle().ItemSpacing.y - ImGui::GetFrameHeight()/2;
    click(headerX, headerY);
    assert(!listWindow->Active);
    click(headerX, headerY);
    assert(listWindow->Active);
    details = table(2);
    auto* detailWindow = details->OuterWindow;
    float detailHeaderY = detailWindow->Pos.y - ImGui::GetFrameHeightWithSpacing() - ImGui::GetStyle().ItemSpacing.y - ImGui::GetFrameHeight()/2;
    click(variantWindow->WorkRect.Max.x - ImGui::GetFrameHeight()/2, detailHeaderY);
    assert(clipboard == "chr1\t20\tvariant\tA\t<DEL>\t60\tPASS\tEND=40");
    assert(detailWindow->Active); // Copy must not collapse the details pane.
    plot.currentVarTrack->blockStart = 7;
    plot.mouseOverTileIndex = 3;
    plot.redraw = true;
    std::string varOutput;
    assert(Commands::var_record(&plot, 0, varOutput));
    assert(varOutput == clipboard);
    assert(plot.currentVarTrack->blockStart == 7 && plot.mouseOverTileIndex == 3 && plot.redraw);
    assert(!Commands::var_record(&plot, 999, varOutput));
    plot.currentVarTrack->blockStart = 0;
    plot.mouseOverTileIndex = 0;
    std::string varCommand = "var";
    std::ostringstream varTerminalOutput;
    Commands::run_command_map(&plot, varCommand, varTerminalOutput);
    assert(varTerminalOutput.str().find(clipboard) != std::string::npos);
    click(detailWindow->Pos.x + 20, detailHeaderY);
    assert(!detailWindow->Active);
    assert(plot.drawingWidth() == 740);
    io.AddMousePosEvent(743, 200); frame();
    io.AddMouseButtonEvent(0, true); frame();
    io.AddMousePosEvent(783, 200); frame();
    io.AddMouseButtonEvent(0, false); frame();
    assert(plot.labelTableWidth == 220);
    assert(plot.drawingWidth() == 780);
    plot.labelTableWidth = 260;
    plot.labelTableDocked = false;
    assert(plot.drawingWidth() == 1000);
    plot.labelTableDocked = true;
    plot.labelTableWidth = 400;
    assert(plot.drawingWidth() == 600);
    plot.regions.push_back(plot.regions[0]);
    plot.setScaling();
    assert(plot.regionWidth == 300);
    plot.regions.resize(1);
    plot.regionSelection = 0;
    plot.labelTableDialogOpen = false;
    assert(plot.drawingWidth() == 1000);
    assert(ImGui::FindWindowByName("Variants")->ScrollMax.y == 0);
    plot.collections.emplace_back();
    auto& cl = plot.collections.back();
    cl.region = &plot.regions[0]; cl.regionIdx = 0;
    cl.xOffset = 10; cl.regionPixels = 700; cl.yOffset = 100;
    cl.readH = 300; // The bar spans this pane's own read area, which setScaling() would fill in.
    cl.covArr.assign(100, 0);
    cl.covArr.front() = 100; cl.covArr.back() = -100; cl.maxCoverage = 100;
    plot.samMaxY = 10; plot.opts.ylim = 10; plot.opts.alignments = true;
    plot.opts.tlen_yscale = false; plot.trackY = 300;
    scrollbars = true;
    io.AddMousePosEvent(702, 200); frame(); frame();
    io.AddMouseButtonEvent(0, true); frame();
    assert(cl.vScroll > 0); // Small view updates during drag.
    io.AddMouseButtonEvent(0, false); frame();
    cl.vScroll = 0;
    plot.opts.low_memory = 1;
    io.AddMousePosEvent(702, 280); frame();
    io.AddMouseButtonEvent(0, true); frame();
    assert(cl.vScroll == 0); // Streamed view waits for release.
    io.AddMouseButtonEvent(0, false); frame();
    assert(cl.vScroll > 0);
    for (const auto& theme : {"igv", "dark", "slate", "tide", "frost", "okabe", "okabe-light"}) {
        Themes::applyImGuiTheme(theme);
        io.AddMousePosEvent(702, 200); frame(); frame();
        auto* sliderWindow = ImGui::FindWindowByName("##alignment_scroll_0");
        assert(sliderWindow);
        // The bar sits over busy data: a trough in the window colour, and a thumb in the text
        // colour (at full strength here, under the pointer) that stands out from it.
        ImVec4 trough = ImGui::GetStyleColorVec4(ImGuiCol_WindowBg), thumb = ImGui::GetStyleColorVec4(ImGuiCol_Text);
        trough.w = 0.85f;
        const ImU32 troughColour = ImGui::GetColorU32(trough), thumbColour = ImGui::GetColorU32(thumb);
        bool foundTrough = false, foundThumb = false;
        for (const auto& vertex : sliderWindow->DrawList->VtxBuffer) {
            foundTrough |= vertex.col == troughColour;
            foundThumb |= vertex.col == thumbColour;
        }
        assert(foundTrough && foundThumb);
        auto luma = [](const ImVec4& c) { return 0.299f * c.x + 0.587f * c.y + 0.114f * c.z; };
        assert(std::abs(luma(trough) - luma(thumb)) > 0.3f);
    }
    // Feature data starts closed, fits its column names and one row when open, and grows downward.
    scrollbars = false;
    Manager::GwPlot::TrackPopup popup;
    popup.uid = 12345;
    popup.ansi = "\r\033[1mfeatures.bed\033[0m    \033[36mchr1:20-40\033[0m\n";
    popup.details = "chr1\t20\t40\tfeature\t10\t+";
    popup.x = 100; popup.y = 100;
    plot.trackPopups.push_back(popup);
    frame(); frame();
    auto* popupWindow = ImGui::FindWindowByName("Track info##trackpopup12345");
    assert(popupWindow && !plot.trackPopups.back().detailsOpen);
    float collapsedHeight = popupWindow->Size.y;
    float popupTop = popupWindow->Pos.y;
    float featureHeaderX = popupWindow->Pos.x + 30;
    float featureHeaderY = popupWindow->Pos.y + collapsedHeight - ImGui::GetStyle().WindowPadding.y - ImGui::GetTextLineHeight()/2;
    click(featureHeaderX, featureHeaderY);
    assert(plot.trackPopups.back().detailsOpen);
    assert(popupWindow->Pos.y == popupTop);
    frame(); frame();
    assert(popupWindow->Size.y > collapsedHeight);
    {
        const auto& style = ImGui::GetStyle();
        const float rowH = ImGui::GetTextLineHeight() + (style.FramePadding.y + style.CellPadding.y) * 2;
        const float dataH = rowH * 2 + style.WindowPadding.y * 2 + style.ScrollbarSize + style.ItemSpacing.y;
        assert(std::abs(popupWindow->Size.y - collapsedHeight - dataH) <= 1);
    }
    click(featureHeaderX, featureHeaderY);
    assert(!plot.trackPopups.back().detailsOpen);
    frame(); frame();
    assert(popupWindow->Size.y == collapsedHeight);
    scrollbars = true;
    io.AddMousePosEvent(702, 200); frame(); frame();
    auto* sliderWindow = ImGui::FindWindowByName("##alignment_scroll_0"); assert(sliderWindow);
    // A previously focused scrollbar must return below existing dialogs.
    ImGui::BringWindowToDisplayFront(sliderWindow);
    frame();
    auto& windowOrder = ImGui::GetCurrentContext()->Windows;
    assert(std::find(windowOrder.begin(), windowOrder.end(), sliderWindow) <
           std::find(windowOrder.begin(), windowOrder.end(), popupWindow));
    scrollbars = false;

    // Non-square grids fill the dock-adjusted area, with consistent small gutters.
    plot.labelTableDialogOpen = true;
    plot.labelTableWidth = 260;
    plot.opts.number = {3, 2};
    auto boxes = plot.tileBoundingBoxes();
    assert(boxes.size() == 6);
    assert(std::abs(boxes.back().xEnd - (plot.drawingWidth() - 6 * plot.monitorScale)) < 0.01f);
    // The docked command bar keeps its strip along the bottom; without it the grid reaches the edge.
    assert(plot.commandBarVisible && plot.commandBarSpace > 0);
    assert(std::abs(boxes.back().yEnd - (plot.fb_height - plot.commandBarSpace - 6 * plot.monitorScale)) < 0.01f);
    plot.commandBarVisible = false; plot.setScaling();
    assert(std::abs(plot.tileBoundingBoxes().back().yEnd - (plot.fb_height - 6 * plot.monitorScale)) < 0.01f);
    plot.commandBarVisible = true; plot.setScaling();
    for (const auto& box : boxes) {
        assert(std::abs(box.width - (box.xEnd - box.xStart)) < 0.01f);
        assert(std::abs(box.height - (box.yEnd - box.yStart)) < 0.01f);
    }
    auto tile = plot.renderVariantTile(0, boxes[0]);
    assert(tile && tile->width() >= 200 && tile->height() >= 100);
    assert(std::abs((double)tile->width()/tile->height() - boxes[0].width/boxes[0].height) < 0.01);
    assert(plot.fb_width == 1000 && plot.fb_height == 700 && plot.showUIOverlay);
    // Exercise cell-sized rendering with a real indexed alignment and chr aliases.
    std::string referencePath = variantPath + ".fa";
    std::string bamPath = variantPath + ".bam";
    std::ofstream(referencePath) << ">1\n" << std::string(1000, 'A') << "\n";
    auto* output = sam_open(bamPath.c_str(), "wb");
    const std::string headerText = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";
    auto* header = sam_hdr_parse(headerText.size(), headerText.c_str());
    assert(output && header && sam_hdr_write(output, header) >= 0);
    kstring_t line{0, 0, nullptr};
    kputs("synthetic\t0\tchr1\t20\t60\t20M\t*\t0\t0\tAAAAAAAAAACGTAAAAAAA\tIIIIIIIIIIIIIIIIIIII", &line);
    auto* record = bam_init1();
    assert(sam_parse1(&line, header, record) >= 0);
    assert(sam_write1(output, header, record) >= 0);
    bam_destroy1(record);
    free(line.s);
    sam_hdr_destroy(header);
    assert(sam_close(output) == 0);
    assert(sam_index_build(bamPath.c_str(), 0) == 0);
    {
        std::vector<std::string> paths{bamPath};
        Manager::GwPlot tilePlot(referencePath, paths, opts, regions, tracks);
        tilePlot.setImageSize(1000, 700);
        tilePlot.showUIOverlay = true;
        tilePlot.labelTableDialogOpen = true;
        tilePlot.opts.number = {3, 2};
        tilePlot.samMaxY = opts.ylim;
        tilePlot.setScaling();
        // A reference/translation-lane drag must finish as a pan, not toggle
        // the reading frame and discard the buffered alignment layout on release.
        tilePlot.mode = Manager::Show::SINGLE;
        tilePlot.opts.show_translation = true;
        tilePlot.opts.scale_bar = false;
        tilePlot.setScaling();
        tilePlot.opts.dimensions = {1000, 700};
        tilePlot.makeRasterSurface(); tilePlot.drawScreen();
        assert(!tilePlot.collections[0].readQueue.empty());
        // Exercise rendered mismatches through mouse selection and popup copy,
        // including genomic coordinates where float addition loses single bases.
        auto& coverageCollection = tilePlot.collections[0];
        for (int shift : {0, 100000000}) {
            coverageCollection.region->start += shift;
            coverageCollection.region->end += shift;
            auto& read = coverageCollection.readQueue[0];
            read.pos += shift; read.reference_end += shift; read.delegate->core.pos += shift;
            for (int relativePos : {29, 30, 31}) {
                const int pos = relativePos + shift;
                tilePlot.xPos_fb = coverageCollection.xOffset + (pos - coverageCollection.region->start + 0.5f) * coverageCollection.xScaling;
                tilePlot.yPos_fb = coverageCollection.yOffset - tilePlot.covY * 0.5f;
                tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
                tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
                assert(!tilePlot.covPopups.empty());
                const std::string expected = std::string(1, "CGT"[relativePos - 29]) + ":1";
                assert(tilePlot.covPopups.back().ansi.find(expected) != std::string::npos);
                assert(tilePlot.covPopups.back().ansi.find("A:1") == std::string::npos);
                // Verify the popup's displayed counts via its clipboard action.
                auto coverageFrame = [&]() {
                    ImGui::NewFrame(); Menu::drawImGuiCovPopup(&tilePlot); ImGui::Render();
                };
                coverageFrame(); coverageFrame();
                const auto& popup = tilePlot.covPopups.back();
                const std::string windowName = popup.chromPos + "##covpopup" + std::to_string(popup.uid);
                auto* window = ImGui::FindWindowByName(windowName.c_str()); assert(window);
                const float title = ImGui::GetFrameHeight();
                io.AddMousePosEvent(window->Pos.x + window->Size.x - title * 1.5f, window->Pos.y + title * 0.5f);
                coverageFrame(); io.AddMouseButtonEvent(0, true); coverageFrame();
                io.AddMouseButtonEvent(0, false); coverageFrame();
                const std::string counts = relativePos == 29 ? "1\t0\t0\t1\t0\t" :
                                           relativePos == 30 ? "1\t0\t0\t0\t1\t" : "1\t0\t1\t0\t0\t";
                assert(clipboard == counts + popup.chromPos);
                tilePlot.covPopups.clear();
            }
            coverageCollection.region->start -= shift;
            coverageCollection.region->end -= shift;
            read.pos -= shift; read.reference_end -= shift; read.delegate->core.pos -= shift;
        }
        tilePlot.collections[0].readQueue[0].y = 5;
        // Dragging beyond the top scroll limit must preserve the existing rows,
        // including gaps left by horizontal panning. Consume blocked motion so
        // reversing direction can scroll immediately during the same gesture.
        auto& dragCollection = tilePlot.collections[0];
        auto levelsBefore = dragCollection.levelsStart;
        auto endsBefore = dragCollection.levelsEnd;
        tilePlot.setCollectionVScroll(0, 0);
        assert(dragCollection.readQueue[0].y == 5);
        double dragY = dragCollection.yOffset + 60;
        tilePlot.xPos_fb = 200; tilePlot.yPos_fb = dragY;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        tilePlot.mousePos(200, dragY + 20);
        assert(dragCollection.vScroll == 0 && dragCollection.readQueue[0].y == 5);
        tilePlot.mousePos(200, dragY + 40);
        assert(dragCollection.vScroll == 0 && dragCollection.readQueue[0].y == 5);
        assert(dragCollection.levelsStart == levelsBefore && dragCollection.levelsEnd == endsBefore);
        tilePlot.mousePos(200, dragY + 20);
        assert(dragCollection.vScroll > 0);
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        tilePlot.setCollectionVScroll(0, 0);
        dragCollection.readQueue[0].y = 5;
        float laneHeight = tilePlot.fonts.overlayHeight * 0.55f;
        float laneSpacing = tilePlot.gap * 0.35f;
        float laneY = tilePlot.refSpace - tilePlot.ctx.translationTrackHeight + tilePlot.gap * 1.5f +
                      laneHeight + laneSpacing + laneHeight * 0.5f;
        int oldFrame = tilePlot.opts.translation_frame;
        bool oldLock = tilePlot.translation_row_locked;
        tilePlot.xPos_fb = 200; tilePlot.yPos_fb = laneY;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        tilePlot.xPos_fb = 220;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        assert(tilePlot.processed && tilePlot.regions[0].start < regions[0].start);
        assert(tilePlot.opts.translation_frame == oldFrame && tilePlot.translation_row_locked == oldLock);
        assert(tilePlot.collections[0].readQueue[0].y == 5);
        // An ordinary lane click still selects its frame, without rebuilding BAMs.
        tilePlot.xPos_fb = 200; tilePlot.yPos_fb = laneY;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        assert(tilePlot.translation_row_locked && tilePlot.opts.translation_frame == 1);
        assert(tilePlot.processed && tilePlot.collections[0].readQueue[0].y == 5);
        tilePlot.opts.show_translation = false;
        tilePlot.setScaling();
        // The reference bases use the same buffered pan when translation is hidden.
        int referenceStart = tilePlot.regions[0].start;
        tilePlot.xPos_fb = 220; tilePlot.yPos_fb = tilePlot.refSpace - tilePlot.fonts.overlayHeight * 0.5f;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        tilePlot.xPos_fb = 200;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        assert(tilePlot.processed && tilePlot.regions[0].start > referenceStart);
        assert(tilePlot.collections[0].readQueue[0].y == 5);
        // Replay continuous, subpixel moves of the bottom genome box. The same
        // retained BAM record and its chosen row must survive every cursor event.
        auto& sliderRegion = tilePlot.regions[0];
        sliderRegion.chromLen = 1000;
        sliderRegion.ideogramStart = 50; sliderRegion.ideogramEnd = 650;
        auto sliderX = [&](float position) {
            return sliderRegion.ideogramStart + position / sliderRegion.chromLen *
                (sliderRegion.ideogramEnd - sliderRegion.ideogramStart);
        };
        auto* anchoredRecord = tilePlot.collections[0].readQueue[0].delegate;
        int sliderStart = sliderRegion.start;
        tilePlot.xPos_fb = sliderX(sliderStart + 0.25f);
        tilePlot.yPos_fb = tilePlot.fb_height - tilePlot.sliderSpace + tilePlot.gap;
        double sliderY = tilePlot.yPos_fb;
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        assert(tilePlot.processed);
        for (int n = 0; n < 30; ++n) {
            float position = sliderStart + 0.25f + (n < 15 ? n : 29 - n) * 0.2f;
            tilePlot.mousePos(sliderX(position), sliderY);
            assert(tilePlot.processed);
            assert(tilePlot.collections[0].readQueue[0].delegate == anchoredRecord);
            assert(tilePlot.collections[0].readQueue[0].y == 5);
            tilePlot.drawScreen();
            assert(tilePlot.collections[0].readQueue[0].delegate == anchoredRecord);
            assert(tilePlot.collections[0].readQueue[0].y == 5);
        }
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        // A distant jump still takes the full-fetch path.
        tilePlot.xPos_fb = sliderX(500);
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_PRESS, 0);
        assert(!tilePlot.processed && sliderRegion.start > sliderStart + 100);
        tilePlot.mouseButton(GLFW_MOUSE_BUTTON_LEFT, GLFW_RELEASE, 0);
        tilePlot.opts.translation_frame = oldFrame;
        tilePlot.regions[0].start = regions[0].start; tilePlot.regions[0].end = regions[0].end;
        tilePlot.fetchRefSeq(tilePlot.regions[0]); tilePlot.processed = false;
        tilePlot.setScaling();
        tilePlot.addVariantTrack(variantPath, 0, false, true);
        tilePlot.currentVarTrack = &tilePlot.variantTracks[0];
        tilePlot.currentVarTrack->nextN(1);
        for (const auto& box : tilePlot.tileBoundingBoxes()) {
            auto rendered = tilePlot.renderVariantTile(0, box);
            assert(rendered && rendered->width() >= 200 && rendered->height() >= 100);
            assert(std::abs((double)rendered->width()/rendered->height() - box.width/box.height) < 0.01);
            assert(!tilePlot.collections.empty() && !tilePlot.collections[0].readQueue.empty());
        }
        assert(tilePlot.fb_width == 1000 && tilePlot.fb_height == 700 && tilePlot.showUIOverlay);
        tilePlot.opts.data_labels = true;
        tilePlot.currentVarTrack->multiRegions.push_back(tilePlot.currentVarTrack->multiRegions[0]);
        tilePlot.currentVarTrack->multiLabels.push_back(tilePlot.currentVarTrack->multiLabels[0]);
        auto box = tilePlot.tileBoundingBoxes()[0];
        tilePlot.opts.number = {1, 1};
        assert(tilePlot.tileDataLabelsEnabled());
        auto single = tilePlot.renderVariantTile(0, box);
        tilePlot.opts.number = {2, 1};
        assert(!tilePlot.tileDataLabelsEnabled());
        auto multiple = tilePlot.renderVariantTile(0, box);
        assert(tilePlot.opts.data_labels); // Rendering must preserve the user's setting.
        SkPixmap singlePixels, multiplePixels;
        assert(single->peekPixels(&singlePixels) && multiple->peekPixels(&multiplePixels));
        assert(std::memcmp(singlePixels.addr(), multiplePixels.addr(), singlePixels.computeByteSize()) != 0);

        tilePlot.prepareTileCache();
        tilePlot.imageCache[0] = multiple;
        tilePlot.imageCacheQueue.emplace_back(tilePlot.frameId, multiple);
        tilePlot.prepareTileCache();
        assert(tilePlot.imageCache.size() == 1 && tilePlot.imageCacheQueue.size() == 1);
        tilePlot.opts.number = {1, 1};
        tilePlot.prepareTileCache();
        assert(tilePlot.imageCache.empty() && tilePlot.imageCacheQueue.empty());
        std::string trackPath = variantPath + ".bed";
        std::ofstream(trackPath) << "chr1\t20\t40\tfeature\n";
        assert(tilePlot.addTrack(trackPath, false, false, true));
        auto beforeResize = tilePlot.renderVariantTile(0, box);
        tilePlot.imageCache[0] = beforeResize;
        tilePlot.tracks[0].height_fraction = 0.4;
        tilePlot.tracksLayoutDirty = true;
        tilePlot.opts.dimensions = {1000, 700};
        tilePlot.makeRasterSurface();
        tilePlot.mode = Manager::Show::SINGLE;
        tilePlot.processed = false;
        tilePlot.drawScreen();
        assert(tilePlot.imageCache.empty()); // Alignment redraw invalidates generated variants.
        auto afterResize = tilePlot.renderVariantTile(0, box);
        SkPixmap beforePixels, afterPixels;
        assert(beforeResize->peekPixels(&beforePixels) && afterResize->peekPixels(&afterPixels));
        assert(std::memcmp(beforePixels.addr(), afterPixels.addr(), beforePixels.computeByteSize()) != 0);
        tilePlot.removeTrack(0);
        std::filesystem::remove(trackPath);
    }
    std::filesystem::remove(bamPath);
    std::filesystem::remove(bamPath + ".bai");
    std::filesystem::remove(referencePath);
    std::filesystem::remove(referencePath + ".fai");
    // Indexed files load ahead, then extend the list through wheel scrolling alone.
    std::string indexedPath = variantPath + ".gz";
    std::string vcfText = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4000>\n"
                          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    for (int n = 1; n <= 512; ++n)
        vcfText += "chr1\t" + std::to_string(n) + "\tv" + std::to_string(n) + "\tA\tC\t60\tPASS\t.\n";
    auto* compressed = bgzf_open(indexedPath.c_str(), "w");
    assert(compressed && bgzf_write(compressed, vcfText.data(), vcfText.size()) == (ssize_t)vcfText.size());
    assert(bgzf_close(compressed) == 0);
    assert(tbx_index_build(indexedPath.c_str(), 0, &tbx_conf_vcf) == 0);
    std::string bcfPath = variantPath + ".bcf";
    auto* source = bcf_open(indexedPath.c_str(), "r");
    auto* binary = bcf_open(bcfPath.c_str(), "wb");
    auto* binaryHeader = bcf_hdr_read(source);
    assert(binaryHeader && bcf_hdr_write(binary, binaryHeader) == 0);
    auto* variant = bcf_init();
    while (bcf_read(source, binaryHeader, variant) == 0)
        assert(bcf_write(binary, binaryHeader, variant) == 0);
    bcf_destroy(variant); bcf_hdr_destroy(binaryHeader);
    assert(bcf_close(binary) == 0); assert(bcf_close(source) == 0);
    assert(bcf_index_build(bcfPath.c_str(), 14) == 0);
    for (auto path : {indexedPath, bcfPath}) {
        std::vector<std::string> emptyPaths;
        Manager::GwPlot listPlot("", emptyPaths, opts, regions, emptyPaths);
        listPlot.setImageSize(1000, 700);
        listPlot.showUIOverlay = true;
        listPlot.setScaling();
        listPlot.addVariantTrack(path, 0, false, true);
        auto& listTrack = listPlot.variantTracks[0];
        listTrack.nextN(1);
        listPlot.labelTableDialogOpen = true;
        auto listFrame = [&]() {
            ImGui::NewFrame(); bool redraw = false;
            Menu::drawImGuiLabelTableDialog(&listPlot, redraw);
            ImGui::Render();
        };
        listFrame(); listFrame();
        size_t prefetched = listTrack.multiLabels.size();
        assert(prefetched >= 128 && prefetched < 512 && listTrack.blockStart == 0);
        auto firstLabel = listTrack.multiLabels[0];
        listTrack.vcf.printTargetRecord(firstLabel);
        assert(!listTrack.vcf.variantString.empty());
        auto* listTable = table(3);
        assert(listTable);
        auto* scrollWindow = listTable->InnerWindow;
        io.AddMousePosEvent(scrollWindow->InnerRect.GetCenter().x, scrollWindow->InnerRect.GetCenter().y);
        listFrame();
        io.AddMouseWheelEvent(0, -1000);
        listFrame(); listFrame(); listFrame(); listFrame();
        assert(listTrack.multiLabels.size() > prefetched && listTrack.blockStart == 0);
        listTrack.iterateToIndex(1000);
        assert(listTrack.multiLabels.size() == 512 && listTrack.vcf.done);
        for (size_t n = 0; n < listTrack.multiLabels.size(); ++n)
            assert(listTrack.multiLabels[n].variantId == "v" + std::to_string(n + 1));
        listPlot.mode = Manager::Show::TILED;
        listPlot.scrollGesture(0, -1);
        assert(listTrack.blockStart == 1);
        listPlot.scrollGesture(0, 1);
        assert(listTrack.blockStart == 0 && listTrack.vcf.done);
    }
    std::filesystem::remove(indexedPath);
    {
        // The expression filter on a large unindexed VCF reads the file once, a slice per frame,
        // instead of once per variant (which hung)
        std::string bigPath = variantPath + ".big.vcf";
        std::string text = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n"
                           "##FILTER=<ID=LowQual,Description=\"low\">\n"
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        const int total = 20000;
        for (int n = 1; n <= total; ++n)
            text += "chr1\t" + std::to_string(n * 50) + "\tb" + std::to_string(n) + "\tA\tC\t60\t"
                  + (n % 2 ? "PASS" : "LowQual") + "\t.\n";
        { std::ofstream out(bigPath); out << text; }
        std::vector<std::string> emptyPaths;
        Manager::GwPlot bigPlot("", emptyPaths, opts, regions, emptyPaths);
        bigPlot.setImageSize(1000, 700);
        bigPlot.showUIOverlay = true;
        bigPlot.setScaling();
        bigPlot.addVariantTrack(bigPath, 0, false, true);
        auto& bigTrack = bigPlot.variantTracks[0];
        bigPlot.labelTableDialogOpen = true;
        auto bigFrame = [&](ImGuiID activate = 0) {
            ImGui::NewFrame(); bool redraw = false;
            if (activate) {
                auto& context = *ImGui::GetCurrentContext();
                context.NavActivateId = context.NavActivateDownId = activate;
                context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
                context.NavInputSource = ImGuiInputSource_Keyboard;
            }
            Menu::drawImGuiLabelTableDialog(&bigPlot, redraw);
            ImGui::Render();
        };
        bigFrame(); bigFrame();
        auto* window = ImGui::FindWindowByName("Variants");
        assert(window);
        auto* bigTable = table(3);
        assert(bigTable);
        // Only the first variants are read until a filter is set: the filter covers the whole file
        const size_t firstRead = bigTrack.multiLabels.size();
        assert(firstRead > 0 && (int)firstRead < total && !bigTrack.vcf.done);
        // The rows that pass, as the table publishes them for the Circos plot
        const std::string bigKey = bigTrack.path;
        auto passing = [&]() { return (int)Menu::variantTableFilter(bigKey).rows.size(); };
        bigFrame(window->GetID("##vcf_expr"));
        io.AddInputCharactersUTF8("filter == PASS"  /* any case */);
        bigFrame();
        io.AddKeyEvent(ImGuiKey_Enter, true); bigFrame();
        io.AddKeyEvent(ImGuiKey_Enter, false);
        int frames = 0;
        double slowest = 0;
        while (frames < 2000 && !Menu::variantTableFilter(bigKey).complete) {
            const auto t0 = std::chrono::steady_clock::now();
            bigFrame();
            slowest = std::max(slowest, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
            ++frames;
        }
        assert((int)bigTrack.multiLabels.size() == total);  // the whole file was read
        assert(passing() == total / 2);                      // half the variants pass
        assert(slowest < 0.5);  // no frame waits on the whole file
        // Label clauses, in any case, follow the current labels without reading the file again
        auto& labelsList = bigTrack.multiLabels;
        const std::string other = "Checked";
        auto relabel = [&](Utils::Label& l, const std::string& to) {
            auto at = std::find(l.labels.begin(), l.labels.end(), to);
            if (at == l.labels.end()) { l.labels.push_back(to); at = l.labels.end() - 1; }
            l.i = (int)(at - l.labels.begin());
        };
        const std::string original = labelsList[0].current();
        for (int n = 0; n < 100; ++n) relabel(labelsList[(size_t)n], other);  // 50 of them PASS
        bigFrame(window->GetID("##vcf_expr"));
        io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(ImGuiKey_A, true); bigFrame();
        io.AddKeyEvent(ImGuiKey_A, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
        io.AddInputCharactersUTF8(("FILTER == PASS & LABEL == " + other).c_str());
        bigFrame();
        io.AddKeyEvent(ImGuiKey_Enter, true); bigFrame();
        io.AddKeyEvent(ImGuiKey_Enter, false);
        bigFrame(); bigFrame();
        assert(passing() == 50);
        for (int n = 0; n < 10; ++n) relabel(labelsList[(size_t)n], original);  // 5 PASS ones relabelled
        bigFrame(); bigFrame();
        assert(passing() == 45);
        // AND, OR, &&, ||, | and brackets, in any case, with AND binding tighter than OR
        auto applyExpr = [&](const std::string& expr) {
            bigFrame(window->GetID("##vcf_expr"));
            io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(ImGuiKey_A, true); bigFrame();
            io.AddKeyEvent(ImGuiKey_A, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
            io.AddKeyEvent(ImGuiKey_Backspace, true); bigFrame();
            io.AddKeyEvent(ImGuiKey_Backspace, false);
            io.AddInputCharactersUTF8(expr.c_str());
            bigFrame();
            io.AddKeyEvent(ImGuiKey_Enter, true); bigFrame();
            io.AddKeyEvent(ImGuiKey_Enter, false);
        };
        auto rowsAfterReading = [&]() {
            bigFrame();
            for (int f = 0; f < 2000 && !Menu::variantTableFilter(bigKey).complete; ++f) bigFrame();
            assert(Menu::variantTableFilter(bigKey).complete);
            return passing();
        };
        // 45 PASS and Checked, then b2 and b4 (LowQual, not Checked)
        applyExpr("(FILTER == PASS AND Label == Checked) OR ID == b2 || id == \"b4\"");
        assert(rowsAfterReading() == 47);
        // b1 is PASS and not Checked
        applyExpr("filter == PASS && (label == Checked | ID == b1)");
        assert(rowsAfterReading() == 46);
        // Without the brackets AND comes first: PASS and Checked, or b1
        applyExpr("ID == b1 or FILTER == PASS and Label == Checked");
        assert(rowsAfterReading() == 46);
        applyExpr("ID == b2 or (FILTER == PASS and Label == Checked) and ID == b3");
        assert(rowsAfterReading() == 1);
        // An expression that cannot be read filters nothing
        applyExpr("(FILTER == PASS");
        assert(rowsAfterReading() == total);
        // A column header orders the rows, for the filtered ones too
        applyExpr("FILTER == LowQual");
        assert(rowsAfterReading() == total / 2);
        auto sortBy = [&](int column, ImGuiSortDirection direction) {
            for (int c = 0; c < bigTable->ColumnsCount; ++c) {
                bigTable->Columns[c].SortOrder = c == column ? 0 : -1;
                bigTable->Columns[c].SortDirection = c == column ? direction : ImGuiSortDirection_None;
            }
            bigTable->IsSortSpecsDirty = true;
            bigFrame(); bigFrame(); bigFrame();
        };
        auto firstRow = [&]() { return Menu::variantTableFilter(bigKey).rows.front(); };
        int position = 0;
        while (position < bigTable->ColumnsCount && std::string(ImGui::TableGetColumnName(bigTable, position)) != "Position") ++position;
        assert(position < bigTable->ColumnsCount);
        assert(firstRow() == 1);
        sortBy(position, ImGuiSortDirection_Descending);
        assert(firstRow() == total - 1 && passing() == total / 2);
        sortBy(position, ImGuiSortDirection_None);
        assert(firstRow() == 1);
        // One label for every variant that passes the filter, leaving the labels already given
        bigPlot.labelChoices = {"GOOD", "BAD"};
        auto labelled = [&](const char* name) {
            int n = 0;
            for (const auto& l : labelsList) n += l.current() == name;
            return n;
        };
        labelsList[1].clicked = true;  // b2, labelled by hand
        const std::string byHand = labelsList[1].current();
        bigFrame(window->GetID("##bulk_label_btn")); bigFrame(); bigFrame();
        auto& bulkStack = ImGui::GetCurrentContext()->OpenPopupStack;
        assert(bulkStack.Size == 1 && bulkStack.back().Window);
        if (bulkStack.Size == 1 && bulkStack.back().Window) {
            const ImGuiID popupId = bulkStack.back().Window->ID;
            const int first = 0;
            bigFrame(ImHashStr("GOOD", 0, ImHashData(&first, sizeof first, popupId))); bigFrame(); bigFrame();
            assert(labelled("GOOD") == total / 2 - 1 && labelsList[1].current() == byHand);
            assert(labelsList[3].clicked && !labelsList[3].savedDate.empty() && !labelsList[2].clicked);
            ImGui::ClosePopupToLevel(0, false); bigFrame();
            bigFrame(window->GetID("##bulk_label_btn")); bigFrame(); bigFrame();
            assert(bulkStack.Size == 1);
            const std::string undo = "Undo the last " + Utils::formatNum(total / 2 - 1);
            bigFrame(ImHashStr(undo.c_str(), 0, popupId)); bigFrame(); bigFrame();
            assert(labelled("GOOD") == 0 && labelsList[1].clicked && !labelsList[3].clicked);
            if (bulkStack.Size) ImGui::ClosePopupToLevel(0, false);
            bigFrame();
        }
        std::filesystem::remove(bigPath);
    }
    std::filesystem::remove(indexedPath + ".tbi");
    std::filesystem::remove(bcfPath);
    std::filesystem::remove(bcfPath + ".csi");
    // INS reference endpoints must ignore insertion length, including inflated BCF rlen.
    std::string insertionVcf = variantPath + ".insertions.vcf";
    std::ofstream(insertionVcf) << "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=200000>\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\tins_anchor\tA\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=50000;END=100\n"
        "chr1\t200\tins_end\tA\t<INS:ME>\t60\tPASS\tSVTYPE=INS;END=205;SVLEN=100000\n"
        "chr1\t300\tins_no_end\tA\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=30000\n"
        "chr1\t500\tdel_control\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;SVLEN=-50;END=550\n";
    std::string insertionBcf = insertionVcf + ".bcf";
    source = bcf_open(insertionVcf.c_str(), "r");
    binary = bcf_open(insertionBcf.c_str(), "wb");
    binaryHeader = bcf_hdr_read(source);
    assert(binaryHeader && bcf_hdr_write(binary, binaryHeader) == 0);
    variant = bcf_init();
    int insertionIndex = 0;
    while (bcf_read(source, binaryHeader, variant) == 0) {
        if (insertionIndex++ < 3) variant->rlen = 100001;
        assert(bcf_write(binary, binaryHeader, variant) == 0);
    }
    bcf_destroy(variant); bcf_hdr_destroy(binaryHeader);
    assert(bcf_close(source) == 0 && bcf_close(binary) == 0);
    assert(bcf_index_build(insertionBcf.c_str(), 14) == 0);
    for (auto path : {insertionVcf, insertionBcf}) {
        std::vector<std::string> emptyPaths;
        Manager::GwPlot insertionPlot("", emptyPaths, opts, regions, emptyPaths);
        insertionPlot.addVariantTrack(path, 0, false, true);
        auto& insertionTrack = insertionPlot.variantTracks[0];
        insertionTrack.nextN(4);
        const int expectedEnds[] = {100, 205, 300, 550};
        assert(insertionTrack.multiRegions.size() == 4);
        for (int n = 0; n < 4; ++n) {
            assert(insertionTrack.multiRegions[n].size() == 1);
            assert(insertionTrack.multiRegions[n][0].markers[0].second == expectedEnds[n]);
        }
        HGW::GwTrack rawTrack;
        rawTrack.fp = bcf_open(path.c_str(), "r");
        rawTrack.hdr = bcf_hdr_read(rawTrack.fp);
        rawTrack.v = bcf_init();
        int n = 0;
        while (bcf_read(rawTrack.fp, rawTrack.hdr, rawTrack.v) == 0) {
            Utils::TrackBlock feature;
            rawTrack.parseVcfRecord(feature);
            assert(feature.end == expectedEnds[n]);
            rawTrack.parseVcfRecord();
            assert(rawTrack.stop == expectedEnds[n++]);
        }
        assert(n == 4);
        bcf_destroy(rawTrack.v);
        bcf_hdr_destroy(rawTrack.hdr);
        assert(bcf_close(rawTrack.fp) == 0);
    }
    std::filesystem::remove(insertionVcf);
    std::filesystem::remove(insertionBcf);
    std::filesystem::remove(insertionBcf + ".csi");
    {
        // Exercise the real Settings widgets through ImGui's keyboard activation.
        // Save only to a temporary config, including during color picker edits.
        const auto originalOptions = plot.opts;
        auto directory = std::filesystem::temp_directory_path() /
            ("gw-theme-ui-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(directory);
        auto empty = std::filesystem::path(), iniName = std::filesystem::path(".gw.ini");
        plot.opts = Themes::IniOptions();
        plot.opts.ini_path = Themes::IniOptions::writeDefaultIni(directory, empty, iniName).string();
        assert(mINI::INIFile(plot.opts.ini_path).read(plot.opts.myIni));
        plot.opts.getOptionsFromIni();
        bool open = true, redraw = false;
        auto settingsFrame = [&](ImGuiID activate = 0) {
            ImGui::NewFrame();
            if (activate) {
                auto& context = *ImGui::GetCurrentContext();
                context.NavActivateId = context.NavActivateDownId = activate;
                context.NavActivateFlags = ImGuiActivateFlags_PreferInput;
                context.NavInputSource = ImGuiInputSource_Keyboard;
            }
            Menu::drawImGuiSettings(&plot, &open, redraw, nullptr);
            ImGui::Render();
        };
        settingsFrame(); settingsFrame();
        auto* settings = ImGui::FindWindowByName("Settings");
        ImGuiWindow* content = nullptr;
        for (auto* child : settings->DC.ChildWindows)
            if (std::strstr(child->Name, "##settings_content")) content = child;
        assert(content);
        auto* bar = ImGui::GetCurrentContext()->TabBars.GetByKey(content->GetID("##settings_tabs"));
        assert(bar);
        ImGuiID customTab = 0;
        for (auto& tab : bar->Tabs)
            if (std::strcmp(ImGui::TabBarGetTabName(bar, &tab), "Custom theme") == 0) customTab = tab.ID;
        assert(customTab); bar->NextSelectedTabId = customTab;
        settingsFrame(); settingsFrame();
        ImGuiWindow* editor = nullptr;
        ImGuiWindow* preview = nullptr;
        for (auto* child : content->DC.ChildWindows) {
            if (std::strstr(child->Name, "##theme_editor")) editor = child;
            if (std::strstr(child->Name, "##theme_preview")) preview = child;
        }
        assert(editor && preview && preview->Pos.x >= editor->Pos.x + editor->Size.x);
        assert(preview->Size.x > 500 && preview->Size.y > 400);
        const ImGuiID editorID = editor->ID;
        settingsFrame(ImHashStr("Use custom colors", 0, editorID)); settingsFrame();
        assert(plot.opts.custom_theme_enabled);
        assert(std::filesystem::exists(plot.opts.customThemePath()));
        assert(!plot.opts.settings_save_pending && plot.opts.settings_save_error.empty());
        editor->StateStorage.SetInt(ImHashStr("Background and text", 0, editorID), 1);
        settingsFrame();
        const ImGuiID scope = ImHashStr("BACKGROUND", 0, editorID);
        const ImGuiID color = ImHashStr("Background", 0, scope);
        const ImGuiID redInput = ImHashStr("##X", 0, color);
        auto readJson = [&]() {
            std::ifstream in(plot.opts.customThemePath());
            return std::string(std::istreambuf_iterator<char>(in), {});
        };
        const auto beforeEdit = readJson();
        settingsFrame(redInput);
        io.AddInputCharactersUTF8("17"); settingsFrame();
        assert(plot.opts.custom_theme_colors.count(Themes::bgPaint));
        assert(SkColorGetR(plot.opts.theme.bgPaint.getColor()) == 17);
        assert(plot.opts.settings_save_pending && readJson() == beforeEdit);
        io.AddKeyEvent(ImGuiKey_Enter, true); settingsFrame();
        io.AddKeyEvent(ImGuiKey_Enter, false); settingsFrame();
        assert(!plot.opts.settings_save_pending && readJson() != beforeEdit);
        Themes::IniOptions fromDisk;
        assert(fromDisk.loadCustomTheme(plot.opts.customThemePath()));
        assert(SkColorGetR(fromDisk.custom_theme_colors.at(Themes::bgPaint)) == 17);
        settingsFrame(ImHashStr("Reset to base", 0, scope));
        settingsFrame(); settingsFrame();
        assert(!plot.opts.custom_theme_colors.count(Themes::bgPaint));
        assert(fromDisk.loadCustomTheme(plot.opts.customThemePath()) && fromDisk.custom_theme_colors.empty());
        // General options also persist without a Save button.
        ImGuiID generalTab = 0;
        for (auto& tab : bar->Tabs)
            if (std::strcmp(ImGui::TabBarGetTabName(bar, &tab), "General") == 0) generalTab = tab.ID;
        bar->NextSelectedTabId = generalTab; settingsFrame(); settingsFrame();
        const bool coverage = plot.opts.max_coverage > 0;
        // Each General setting is a table row: its name, then a field with the id "##value"
        const ImGuiID generalTable = ImHashStr("##general", 0, generalTab);
        auto generalField = [&](const char* key) { return ImHashStr("##value", 0, ImHashStr(key, 0, generalTable)); };
        settingsFrame(generalField("coverage")); settingsFrame();
        assert((plot.opts.max_coverage > 0) != coverage);
        mINI::INIStructure saved;
        assert(mINI::INIFile(plot.opts.ini_path).read(saved));
        assert(saved["general"]["coverage"] == (coverage ? "false" : "true"));
        bar->NextSelectedTabId = customTab; settingsFrame(); settingsFrame();
        const auto nameInput = ImHashStr("Name", 0, editorID);
        settingsFrame(nameInput);
        auto* nameState = ImGui::GetInputTextState(nameInput); assert(nameState);
        nameState->SelectAll();
        io.AddInputCharactersUTF8("Ocean"); settingsFrame();
        io.AddKeyEvent(ImGuiKey_Enter, true); settingsFrame();
        io.AddKeyEvent(ImGuiKey_Enter, false); settingsFrame(); settingsFrame();
        assert(plot.opts.custom_theme_name == "Ocean");
        assert(plot.opts.custom_themes.size() == 1);
        assert(plot.opts.createCustomTheme("Shared", true) && plot.opts.saveSettings());
        // Saved profiles are selectable from the General theme dropdown too.
        bar->NextSelectedTabId = generalTab; settingsFrame(); settingsFrame();
        const auto themeCombo = generalField("theme");
        settingsFrame(themeCombo); settingsFrame();
        auto& popups = ImGui::GetCurrentContext()->OpenPopupStack;
        assert(!popups.empty() && popups.back().Window);
        auto* comboPopup = popups.back().Window;
        int oceanIndex = 0;
        const auto oceanID = ImHashStr("Ocean", 0, ImHashData(&oceanIndex, sizeof(oceanIndex), comboPopup->ID));
        settingsFrame(oceanID); settingsFrame(); settingsFrame();
        assert(plot.opts.custom_theme_enabled && plot.opts.custom_theme_name == "Ocean");
        assert(mINI::INIFile(plot.opts.ini_path).read(saved));
        assert(saved["custom_theme"]["name"] == "Ocean");
        bar->NextSelectedTabId = customTab; settingsFrame(); settingsFrame();
        // Opening Custom theme with colors disabled must load the collection
        // before New writes it, while keeping the selected built-in base.
        plot.opts.custom_theme_enabled = false;
        plot.opts.custom_themes.clear(); plot.opts.custom_theme_colors.clear();
        plot.opts.custom_theme_file_checked = false;
        plot.opts.theme_str = "slate"; plot.opts.rebuildTheme();
        settingsFrame(); settingsFrame();
        assert(plot.opts.custom_themes.size() == 2 && plot.opts.theme_str == "slate");
        settingsFrame(nameInput);
        nameState = ImGui::GetInputTextState(nameInput); assert(nameState);
        nameState->SelectAll();
        io.AddInputCharactersUTF8("Fresh"); settingsFrame();
        settingsFrame(ImHashStr("New", 0, editorID)); settingsFrame(); settingsFrame();
        assert(plot.opts.custom_theme_name == "Fresh" && plot.opts.custom_themes.size() == 3);
        assert(fromDisk.loadCustomTheme(plot.opts.customThemePath()) && fromDisk.custom_themes.size() == 3);
        io.DisplaySize = ImVec2(700,700); settingsFrame(); settingsFrame();
        assert(preview->Pos.y >= editor->Pos.y + editor->Size.y);
        assert(preview->Pos.x == editor->Pos.x);
        const auto editorSize = editor->Size;
        for (int f = 0; f < 8; ++f) {
            settingsFrame();
            assert(editor->Size.x == editorSize.x && editor->Size.y == editorSize.y);
        }
        io.DisplaySize = ImVec2(1000,700);
        std::filesystem::remove_all(directory);
        plot.opts = originalOptions;
    }
    // Tools and Variants share the right-hand dock: Tools on top (half height, or
    // just its title bar when collapsed), Variants below; the tile picker sets the grid.
    {
        const auto savedNumber=plot.opts.number;
        plot.labelTableDialogOpen=true; plot.labelTableDocked=true;
        plot.commandDialogOpen=true; plot.toolsDocked=true;
        bool collapseTools=false;
        auto frame=[&]() {
            ImGui::NewFrame(); bool redraw=false;
            if (collapseTools) { ImGui::SetWindowCollapsed("Tools", true); collapseTools=false; }
            Menu::drawImGuiCommandDialog(&plot, &plot.commandDialogOpen, redraw);
            Menu::drawImGuiLabelTableDialog(&plot, redraw);
            ImGui::Render();
        };
        for (int f=0; f<4; ++f) frame();
        auto* tools=ImGui::FindWindowByName("Tools");
        auto* variants=ImGui::FindWindowByName("Variants");
        const float dockW=(plot.fb_width-plot.drawingWidth())/plot.monitorScale;
        assert(dockW>0 && tools->Pos.x==io.DisplaySize.x-dockW && variants->Pos.x==tools->Pos.x);
        assert(tools->Size.x==variants->Size.x);
        assert(tools->Pos.y==0 && tools->Size.y==io.DisplaySize.y*0.5f);
        assert(variants->Pos.y==io.DisplaySize.y*0.5f && variants->Pos.y+variants->Size.y==io.DisplaySize.y);
        collapseTools=true; frame(); frame();
        assert(plot.toolsCollapsed && variants->Pos.y==ImGui::GetFrameHeight());
        ImGui::SetWindowCollapsed("Tools", false);
        bool collapseVariants=true;
        auto collapsedFrame=[&]() {
            ImGui::NewFrame(); bool redraw=false;
            if (collapseVariants) { ImGui::SetWindowCollapsed("Variants", true); collapseVariants=false; }
            Menu::drawImGuiCommandDialog(&plot, &plot.commandDialogOpen, redraw);
            Menu::drawImGuiLabelTableDialog(&plot, redraw);
            ImGui::Render();
        };
        collapsedFrame(); collapsedFrame(); collapsedFrame();
        assert(plot.labelTableCollapsed && !plot.toolsCollapsed);
        assert(variants->Pos.y==io.DisplaySize.y-ImGui::GetFrameHeight());
        assert(tools->Size.y==io.DisplaySize.y-ImGui::GetFrameHeight());
        ImGui::SetWindowCollapsed("Variants", false); frame(); frame();
        assert(!plot.labelTableCollapsed);
        plot.toolsDocked=false; frame(); frame();
        assert(variants->Pos.y==0 && tools->Pos.x+tools->Size.x<=io.DisplaySize.x);
        plot.commandDialogOpen=false; plot.toolsDocked=true; frame(); frame();
        // Tile picker: the four-square button left of Dock opens an 8x8 grid
        const float titleH=ImGui::GetFrameHeight(), controlW=titleH-4;
        const float gx=variants->Pos.x+variants->Size.x-titleH-(controlW+4)*2+controlW/2, gy=variants->Pos.y+2+controlW/2;
        auto click=[&](float x,float y) {
            io.AddMousePosEvent(x,y); frame();
            io.AddMouseButtonEvent(0,true); frame();
            io.AddMouseButtonEvent(0,false); frame();
        };
        click(gx,gy); frame();
        auto& stack=ImGui::GetCurrentContext()->OpenPopupStack;
        assert(stack.Size==1);
        const ImVec2 origin=stack.back().Window->WorkRect.Min;
        const float cell=ImGui::GetFrameHeight()*0.75f+3.0f;
        click(origin.x+cell*2.5f, origin.y+cell*1.5f);
        assert(plot.opts.number.x==3 && plot.opts.number.y==2 && stack.empty());
        plot.opts.number=savedNumber;
        plot.labelTableDialogOpen=false; frame();
    }
    // A variant row's play button opens that variant in alignment view, and
    // clicking it again returns to the tiles.
    {
        const auto savedMode=plot.mode; const auto savedRegions=plot.regions;
        plot.mode=Manager::Show::TILED; plot.labelTableDialogOpen=true; plot.commandDialogOpen=false;
        auto frame=[&]() { ImGui::NewFrame(); bool redraw=false;
            Menu::drawImGuiLabelTableDialog(&plot, redraw); ImGui::Render(); };
        auto click=[&](float x,float y){ io.AddMousePosEvent(x,y); frame();
            io.AddMouseButtonEvent(0,true); frame(); io.AddMouseButtonEvent(0,false); frame(); };
        frame(); frame();
        auto& vt=plot.variantTracks[0];
        assert(!vt.multiRegions.empty());
        ImGuiTable* rows=nullptr;
        auto* variants=ImGui::FindWindowByName("Variants");
        for (int i=0; i<GImGui->Tables.GetMapSize(); ++i) {
            auto* t=GImGui->Tables.TryGetMapData(i);
            if (t && t->ColumnsCount==3 && t->OuterWindow && t->OuterWindow->RootWindow==variants) rows=t;
        }
        assert(rows);
        const float h=ImGui::GetTextLineHeight();
        // The button leads the Position column, the first one in a file without genotypes
        assert(std::string(ImGui::TableGetColumnName(rows, 0))=="Position");
        const ImVec2 play(rows->Columns[0].WorkMinX+h*0.5f, rows->RowPosY1+h*0.5f);
        click(play.x,play.y); frame();
        assert(plot.mode==Manager::Show::SINGLE);
        assert(plot.regions[0].chrom==vt.multiRegions[0][0].chrom && plot.regions[0].start==vt.multiRegions[0][0].start);
        click(play.x,play.y); frame();
        assert(plot.mode==Manager::Show::TILED);
        plot.mode=savedMode; plot.regions=savedRegions; plot.labelTableDialogOpen=false;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // The label close pill's x is centred, and the chromosome name opens the
    // header's chromosome list in index order.
    {
        const auto savedOptions=plot.opts; const auto savedMode=plot.mode;
        const float savedScale=plot.monitorScale, savedTabix=plot.totalTabixY, savedSlider=plot.sliderSpace;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.opts.data_labels=true;
        plot.sliderSpace=plot.gap*4; plot.totalTabixY=80;
        plot.tracks.emplace_back(); plot.tracks.back().name="a.bed"; plot.tracks.back().px_height=80;
        auto frame=[&]() { ImGui::NewFrame(); bool redraw=false;
            Menu::drawImGuiDataLabels(&plot, plot.gap, plot.fonts.overlayHeight, redraw);
            Menu::drawImGuiChromosomeList(&plot, redraw); ImGui::Render(); };
        const float trackTop=plot.fb_height-plot.totalTabixY-plot.sliderSpace;
        io.AddMousePosEvent(plot.gap+6, trackTop+plot.gap+4); frame(); frame();
        auto* close=ImGui::FindWindowByName("##datalabel_close_trk0");
        assert(close && close->Active);
        const SkColor gc=plot.opts.theme.tcDel.getColor();
        ImVec2 lo(1e9f,1e9f), hi(-1e9f,-1e9f);
        for (auto& v : close->DrawList->VtxBuffer) {
            if ((v.col & 0x00FFFFFF) != (IM_COL32(SkColorGetR(gc),SkColorGetG(gc),SkColorGetB(gc),0) & 0x00FFFFFF)) continue;
            lo=ImMin(lo,v.pos); hi=ImMax(hi,v.pos);
        }
        assert(hi.x>lo.x);
        const ImVec2 mid=close->Rect().GetCenter();
        assert(std::abs((lo.x+hi.x)*.5f-mid.x)<0.01f && std::abs((lo.y+hi.y)*.5f-mid.y)<0.01f);
        assert(close->Pos.x==std::round(close->Pos.x) && close->Pos.y==std::round(close->Pos.y));
        // With labels hidden the close pill still appears, in the label's place
        plot.opts.data_labels=false; plot.opts.hide_icons=true;
        io.AddMousePosEvent(-100,-100); frame();
        io.AddMousePosEvent(plot.gap+6, trackTop+plot.gap+4); frame(); frame();
        close=ImGui::FindWindowByName("##datalabel_close_trk0");
        assert(close && close->Active && std::abs(close->Pos.x-std::round(plot.gap+1))<1.0f);
        assert(!ImGui::FindWindowByName("##datalabel_trk0") || !ImGui::FindWindowByName("##datalabel_trk0")->Active);
        // The whole pill stays hoverable, even for an unnamed track whose label is narrower than it
        plot.tracks.back().name="";
        io.AddMousePosEvent(close->Pos.x+close->Size.x*0.9f, close->Pos.y+close->Size.y*0.5f); frame(); frame();
        close=ImGui::FindWindowByName("##datalabel_close_trk0");
        assert(close && close->Active);
        plot.tracks.back().name="a.bed";
        plot.opts.data_labels=true;
        plot.tracks.clear();

        std::string hdrText="@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:900\n@SQ\tSN:chr10\tLN:800\n";
        auto* hdr=sam_hdr_parse(hdrText.size(), hdrText.c_str());
        plot.headers={hdr};
        auto& rgn=plot.regions[0];
        const auto savedRegion=rgn;
        rgn.chromNameWidth=40; rgn.regionLen=90; rgn.chromLen=1000;
        std::vector<std::string> sent;
        plot.remoteCommand=[&](const std::string& c){ sent.push_back(c); };
        auto click=[&](float x,float y){ io.AddMousePosEvent(x,y); frame();
            io.AddMouseButtonEvent(0,true); frame(); io.AddMouseButtonEvent(0,false); frame(); };
        const float nameX=plot.gap+10, nameY=plot.sliderTop()+plot.gap*2;  // over the command bar
        auto& stack=ImGui::GetCurrentContext()->OpenPopupStack;
        click(nameX,nameY); frame();
        assert(stack.Size==1);
        const ImRect work=stack.back().Window->WorkRect;
        for (float y=work.Min.y; y<work.Max.y; y+=2) {
            if (stack.empty()) { click(nameX,nameY); frame(); }
            size_t before=sent.size();
            click(work.Min.x+10,y);
            if (sent.size()>before) y+=ImGui::GetTextLineHeight()*0.5f;
        }
        sent.erase(std::unique(sent.begin(), sent.end()), sent.end());  // a row may be hit twice by the sweep
        assert((sent==std::vector<std::string>{"goto chr1","goto chr2","goto chr10"}));
        // The Genome submenu below the list opens a catalogue reference with its ideogram;
        // a remote viewer lists only the bundled catalogue (alphabetical: hg19 first), so no network is touched
        if (stack.empty()) { click(nameX,nameY); frame(); }
        sent.clear();
        frame(); frame();  // let the auto-resized popup settle before reading its rect
        {
            const ImRect list=stack.back().Window->Rect();
            // The menu item is the first row; hovering opens it after a short delay
            const float menuY=list.Min.y+stack.back().Window->WindowPadding.y+ImGui::GetTextLineHeight()*0.5f;
            auto subOpen=[&]{ auto* m=ImGui::FindWindowByName("Genome###Menu_00"); return m && m->Active; };
            io.AddMousePosEvent(list.Min.x+20, menuY);
            for (int k=0; k<120 && !subOpen(); ++k) frame();
            assert(ImGui::FindWindowByName("Genome###Menu_00") && ImGui::FindWindowByName("Genome###Menu_00")->Active);
            assert(sent.empty());
            auto* sub=ImGui::FindWindowByName("Genome###Menu_00");
            const ImVec2 first(sub->WorkRect.Min.x+20, sub->WorkRect.Min.y+ImGui::GetTextLineHeight()*0.5f);
            io.AddMousePosEvent(first.x, menuY); frame();
            click(first.x, first.y); frame();
            assert((sent==std::vector<std::string>{"load genome https://igv.org/genomes/data/hg19/hg19.fasta","rm ideogram","load ideogram hg19"}));
            assert(stack.empty());
        }
        if (!stack.empty()) click(600,300);
        plot.remoteCommand={}; plot.headers.clear(); sam_hdr_destroy(hdr);
        rgn=savedRegion;
        plot.opts=savedOptions; plot.mode=savedMode; plot.monitorScale=savedScale;
        plot.totalTabixY=savedTabix; plot.sliderSpace=savedSlider;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // The X pill beside a track label asks before closing: Cancel keeps the track, Close removes it
    {
        const auto savedOptions=plot.opts; const auto savedMode=plot.mode;
        const float savedScale=plot.monitorScale, savedTabix=plot.totalTabixY, savedSlider=plot.sliderSpace;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.opts.data_labels=true;
        plot.sliderSpace=plot.gap*4; plot.totalTabixY=80;
        plot.tracks.emplace_back(); plot.tracks.back().name="a.bed"; plot.tracks.back().path="a.bed";
        plot.tracks.back().px_height=80;
        auto frame=[&]() { ImGui::NewFrame(); bool redraw=false;
            Menu::drawImGuiDataLabels(&plot, plot.gap, plot.fonts.overlayHeight, redraw);
            ImGui::Render(); };
        auto clickAt=[&](float x,float y) { io.AddMousePosEvent(x,y); frame();
            io.AddMouseButtonEvent(0,true); frame(); io.AddMouseButtonEvent(0,false); frame(); };
        const float trackTop=plot.fb_height-plot.totalTabixY-plot.sliderSpace;
        io.AddMousePosEvent(-100,-100); frame();
        io.AddMousePosEvent(plot.gap+6, trackTop+plot.gap+4); frame(); frame();
        auto pill=[&]() { return ImGui::FindWindowByName("##datalabel_close_trk0"); };
        auto modal=[&]() { auto* m=ImGui::FindWindowByName("Close track?"); return (m && m->Active) ? m : nullptr; };
        auto clickButton=[&](ImGuiWindow* m, const char* label) {
            for (float y=m->Rect().Min.y; y<m->Rect().Max.y; y+=2)
                for (float x=m->Rect().Min.x; x<m->Rect().Max.x; x+=2) {
                    io.AddMousePosEvent(x,y); frame();
                    if (GImGui->HoveredId==m->GetID(label)) { clickAt(x,y); return; }
                }
            assert(false);  // button not found
        };
        assert(pill() && pill()->Active);
        clickAt(pill()->Pos.x+pill()->Size.x*0.5f, pill()->Pos.y+pill()->Size.y*0.5f);
        assert(plot.tracks.size()==1);  // the click only opens the dialog
        auto* m=modal();
        assert(m);
        clickButton(m, "Cancel");
        frame();  // let the closed popup drop its Active flag
        assert(plot.tracks.size()==1 && !modal());
        io.AddMousePosEvent(plot.gap+6, trackTop+plot.gap+4); frame(); frame();
        assert(pill() && pill()->Active);
        clickAt(pill()->Pos.x+pill()->Size.x*0.5f, pill()->Pos.y+pill()->Size.y*0.5f);
        m=modal();
        assert(m);
        clickButton(m, "Close");
        assert(plot.tracks.empty());
        plot.tracks.clear();
        plot.opts=savedOptions; plot.mode=savedMode; plot.monitorScale=savedScale;
        plot.totalTabixY=savedTabix; plot.sliderSpace=savedSlider;
        io.AddMousePosEvent(-100,-100); frame();
    }
    // Opening a reference picks the ideogram for its assembly, embedded first, then IGV's online list
    {
        assert(Ideo::ideogramForAssembly("hs1")=="t2t" && Ideo::ideogramForAssembly("danRer11")=="danrer11");
        assert(Ideo::ideogramForAssembly("mm10").rfind("https://",0)==0 && Ideo::ideogramForAssembly("sacCer3").empty());
        const auto savedIdeo=plot.ideogram; const auto savedPath=plot.ideogram_path;
        plot.loadIdeogramForAssembly("hg19");
        assert(plot.ideogram.count("chr1") && !plot.ideogram["chr1"].empty());
        plot.loadIdeogramForAssembly("sacCer3");  // unknown: the old genome's ideogram goes
        assert(plot.ideogram.empty() && plot.ideogram_path.empty());
        plot.ideogram=savedIdeo; plot.ideogram_path=savedPath;
    }
    // Genome menu plumbing: an unrecognised reference is matched by its contigs, a no-chr
    // reference gets a no-chr ideogram, and a .gw.ini tag opens through loadGenome
    {
        auto dir=std::filesystem::temp_directory_path()/"gw-genome-menu"; std::filesystem::create_directories(dir);
        const auto copy=(dir/"same.fa").string(), other=(dir/"other.fa").string(), bare=(dir/"bare.fa").string();
        std::filesystem::copy_file("test/test.fa",copy,std::filesystem::copy_options::overwrite_existing);
        std::filesystem::copy_file("test/test.fa.fai",copy+".fai",std::filesystem::copy_options::overwrite_existing);
        { std::ofstream(other)<<">chr1\nACGTACGTAC\n"; std::ofstream(other+".fai")<<"chr1\t10\t6\t10\t11\n"; }
        { std::ofstream(bare)<<">1\nACGTACGTAC\n"; std::ofstream(bare+".fai")<<"1\t10\t3\t10\t11\n"; }
        Themes::IniOptions o; o.threads=1;
        std::vector<std::string> none; std::vector<Utils::Region> rg{Utils::Region("chr1",1,100)};
        Manager::GwPlot g("test/test.fa",none,o,rg,none); g.terminalOutput=false;
        Online::Entry e; e.category="reference"; e.url=copy;
        assert(Online::referenceMatches(&g,e));
        e.url=other; assert(!Online::referenceMatches(&g,e));  // chr1 length differs
        Manager::GwPlot b(bare,none,o,rg,none); b.terminalOutput=false;
        b.loadIdeogramForAssembly("hg19");
        assert(b.ideogram.count("1") && !b.ideogram.count("chr1"));
        g.opts.myIni["genomes"]["mine"]=copy;
        e.url=copy; e.assembly="mine";
        assert(Online::openReference(&g,e,true).empty());
        assert(g.reference==copy && g.opts.genome_tag=="mine");
        std::filesystem::remove_all(dir);
    }
    // UCSC cytoBandIdeo files load gzipped, with the extra mouse stains and empty columns
    {
        auto path=(std::filesystem::temp_directory_path()/"gw-cytoBandIdeo.txt.gz").string();
        const std::string text="chr1\t0\t100\tqA1\tgpos33\nchr1\t100\t200\tqA2\tn/a\nchrUn_x\t0\t50\t\t\nnot a band\n";
        BGZF* w=bgzf_open(path.c_str(),"wg");
        assert(w && bgzf_write(w,text.data(),text.size())==(ssize_t)text.size()); bgzf_close(w);
        std::unordered_map<std::string, std::vector<Ideo::Band>> ideo;
        Themes::readIdeogramFile(path, ideo, plot.opts.theme);
        assert(ideo["chr1"].size()==2 && ideo["chr1"][0].red==215 && ideo["chr1"][1].red==255);
        assert(ideo["chrUn_x"].size()==1 && ideo["chrUn_x"][0].end==50);
        std::filesystem::remove(path);
    }
    // Overlays stay hidden while another window is under the pointer
    {
        const auto savedOptions=plot.opts;
        const float savedTrackY=plot.trackY, savedScale=plot.monitorScale;
        const auto savedMode=plot.mode;
        plot.mode=Manager::SINGLE; plot.monitorScale=1; plot.trackY=250;
        plot.opts.alignments=true; plot.opts.tlen_yscale=false;
        plot.remoteScrollbars={{0,100,500,100,0,true}};
        plot.remoteCommand=[&](const std::string&){};
        bool cover=false;
        auto frame=[&]() {
            ImGui::NewFrame();
            if (cover) {
                ImGui::SetNextWindowPos(ImVec2(300,100)); ImGui::SetNextWindowSize(ImVec2(300,300));
                ImGui::Begin("Read info cover"); ImGui::End();
            }
            Menu::drawImGuiAlignmentScrollbars(&plot); Menu::drawImGuiYlimBox(&plot);
            ImGui::Render();
        };
        auto shown=[&](const char* name) { auto* w=ImGui::FindWindowByName(name); return w && w->Active; };
        io.AddMousePosEvent(490,200); frame(); frame();
        assert(shown("##ylim_box") && shown("##alignment_scroll_0"));
        cover=true; frame(); frame(); frame();
        assert(!shown("##ylim_box") && !shown("##alignment_scroll_0"));
        cover=false;
        plot.remoteCommand={}; plot.remoteScrollbars.clear();
        plot.opts=savedOptions; plot.trackY=savedTrackY; plot.monitorScale=savedScale; plot.mode=savedMode;
        io.AddMousePosEvent(-100,-100); frame();
    }
    Menu::clearThemePreview();
    ImGui::DestroyContext();
    std::filesystem::remove(variantPath);
    std::cout << "ImGui controls, indexed prefetch, paging, tile resolution, theme scrollbars and cache regressions passed\n";
}
