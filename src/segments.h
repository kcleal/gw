#pragma once

#include <cstdint>
#include <cstring>
#include <deque>
#include <future>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#include <deque>
#include <unordered_map>

#include "BS_thread_pool.h"
#include "ankerl_unordered_dense.h"
#include "htslib/sam.h"

#include "export_definitions.h"
#include "tag_groups.h"
#include "themes.h"
#include "utils.h"


namespace Segs {

    constexpr int EMPTY_LEVEL_START = std::numeric_limits<int>::max();
    constexpr int EMPTY_LEVEL_END = std::numeric_limits<int>::min();

    enum EXPORT Pattern {
        u = 0,
        NORMAL = 0,
        DEL = 1,
        INV_F = 2,
        INV_R = 3,
        DUP = 4,
        TRA = 5,
    };

//    typedef int64_t hts_pos_t;

    struct EXPORT ABlock {
        uint32_t start, end; // on reference
        uint32_t seq_index;
    };

    struct EXPORT InsItem {
        uint32_t pos, length;
    };

    struct EXPORT ModItem {  // up to 4 modifications
        int index;
        uint8_t n_mods;
        char mods[4];  // 0 is used to indicate no more mods
        uint8_t quals[4];
        bool strands[4];
        // A base called with no modification: the type of the first call here, or 0 if none.
        // Set when no call passes the threshold but the remaining probability does.
        char unmod;
        uint8_t unmod_qual;
        ModItem () {
            index = -1;
            unmod = 0;
            unmod_qual = 0;
            mods[0] = 0;
            mods[1] = 0;
            mods[2] = 0;
            mods[3] = 0;
        }
    };

//
//    struct QueueItem {
//        uint32_t c_s_idx, l;
//    };
//
//    struct MMbase {
//        uint32_t idx, pos;
//        uint8_t qual, base;
//    };
//
//    struct MdBlock {
//        uint32_t matches, md_idx, del_length;
//        bool is_mm;
//    };
//
//    void get_md_block(const char *md_tag, int md_idx, MdBlock *res);
//
//    void get_mismatched_bases(std::vector<MMbase> &result, const char *md_tag, uint32_t r_pos, uint32_t ct_l, uint32_t *cigar_p);

//    struct EXPORT Align {
//        bam1_t *delegate;
//        int cov_start, cov_end, orient_pattern, left_soft_clip, right_soft_clip, y, edge_type, sort_tag;
//        uint32_t pos, reference_end;
//        bool has_SA;
//        std::vector<ABlock> blocks;
//        std::vector<InsItem> any_ins;
//        std::vector<ModItem> any_mods;
//
//        Align(bam1_t *src) { delegate = src; }
//    };

    // Align::edge_type holds the read's edge (1 normal, 2 split, 3 mate unmapped) in its low bits,
    // and this bit when the read is highlighted: the highlight is drawn as well as the edge, outside it
    constexpr int EDGE_HIGHLIGHT = 8;
    constexpr int EDGE_PATH = 16;  // marked from the Pangenome window: a quieter outline
    constexpr int EDGE_KIND_MASK = 7;

    struct EXPORT Align {
        bam1_t *delegate;
        // Zero until align_init reads the record: reads are moved about before then
        int cov_start{0}, cov_end{0}, orient_pattern{0}, left_soft_clip{0}, right_soft_clip{0}, y{0}, edge_type{0}, sort_tag{0};
        uint32_t pos{0}, reference_end{0};
        bool has_SA{false};
        std::vector<ABlock> blocks;
        std::vector<InsItem> any_ins;
        std::vector<ModItem> any_mods;

        // Constructor
        Align(bam1_t *src) { delegate = src; }

        // Destructor
        ~Align() {}

        // Copy constructor
        Align(const Align& other) : cov_start(other.cov_start), cov_end(other.cov_end),
                                    orient_pattern(other.orient_pattern), left_soft_clip(other.left_soft_clip),
                                    right_soft_clip(other.right_soft_clip), y(other.y), edge_type(other.edge_type),
                                    sort_tag(other.sort_tag), pos(other.pos), reference_end(other.reference_end),
                                    has_SA(other.has_SA), blocks(other.blocks), any_ins(other.any_ins),
                                    any_mods(other.any_mods) {
            delegate = other.delegate ? bam_dup1(other.delegate) : nullptr;
        }

        // Move constructor
        Align(Align&& other) noexcept : delegate(other.delegate), cov_start(other.cov_start),
                                        cov_end(other.cov_end), orient_pattern(other.orient_pattern),
                                        left_soft_clip(other.left_soft_clip), right_soft_clip(other.right_soft_clip),
                                        y(other.y), edge_type(other.edge_type), sort_tag(other.sort_tag),
                                        pos(other.pos), reference_end(other.reference_end), has_SA(other.has_SA),
                                        blocks(std::move(other.blocks)), any_ins(std::move(other.any_ins)),
                                        any_mods(std::move(other.any_mods)) {
            other.delegate = nullptr;
        }

        // Copy assignment operator
        Align& operator=(const Align& other) {
            if (this != &other) {
                Align tmp(other);
                std::swap(*this, tmp);
            }
            return *this;
        }

        // Move assignment operator
        Align& operator=(Align&& other) noexcept {
            if (this != &other) {
                delegate = other.delegate;
                other.delegate = nullptr;
                cov_start = other.cov_start;
                cov_end = other.cov_end;
                orient_pattern = other.orient_pattern;
                left_soft_clip = other.left_soft_clip;
                right_soft_clip = other.right_soft_clip;
                y = other.y;
                edge_type = other.edge_type;
                sort_tag = other.sort_tag;
                pos = other.pos;
                reference_end = other.reference_end;
                has_SA = other.has_SA;
                blocks = std::move(other.blocks);
                any_ins = std::move(other.any_ins);
                any_mods = std::move(other.any_mods);
            }
            return *this;
        }
    };


    struct EXPORT Mismatches {
        uint32_t A, T, C, G;
    };

    // Transparent hash so qname lookups can use std::string_view (no temporary std::string per read)
    struct StringHash {
        using is_transparent = void;
        using is_avalanching = void;
        uint64_t operator()(std::string_view s) const noexcept {
            return ankerl::unordered_dense::hash<std::string_view>{}(s);
        }
    };

    typedef ankerl::unordered_dense::map< std::string, std::vector< Align* >, StringHash, std::equal_to<>> map_t;
    typedef ankerl::unordered_dense::map< std::string, int, StringHash, std::equal_to<>> qname_y_map_t;

    // One splice (an N in the CIGAR) of one read
    struct RawIntron {
        int donor;     // first intronic ref base (0-based)
        int acceptor;  // first exonic ref base after the intron
        int8_t strand;     // 1 fwd, 2 rev, 0 unknown
    };

    class EXPORT ReadCollection {
    public:
        ReadCollection() {};
        ~ReadCollection() = default;
        std::string name;
        int bamIdx{0}, regionIdx{0}, vScroll{0};
        int slot{0};  // row the file is drawn in: its bamIdx, less any hidden files above it
        int maxCoverage{0}, regionLen{0};
        // Half-open reference interval represented by the buffered queue, even if empty.
        int bufferedStart{-1}, bufferedEnd{-1}, bufferedTid{-1};
        Utils::Region *region;
        std::vector<int> covArr;
        std::vector<int> levelsStart, levelsEnd;
        std::vector<float> coverageScratch;
        std::vector<std::vector<std::pair<int, int>>> rowSpansScratch;
        std::vector<int> rowCategoryScratch;
        std::vector<Mismatches> mmVector;
        std::vector<Align> readQueue;
        map_t linked;
        std::vector<int> sortLevels;
        TagGroups tagGroups;  // of a 'sort tag'
        float xScaling, xOffset, yOffset, yPixels, xPixels;
        float regionPixels;
        // Geometry of this collection's alignment pane, copied from GwPlot::panes by setScaling().
        // Panes may differ in height, so drawing and hit tests must use these, not plot-wide values.
        float paneTop{0};    // top of the coverage area
        int rows{0};         // read rows this collection packs and shows; 0 means opts.ylim
        int rowLimit(int ylim) const { return rows > 0 ? rows : ylim; }
        // Fit (autoscale) state, used only when the pane is fitted: GwPlot::fitCollection
        std::vector<int> expandedInsPos;
        // Splices of the reads, kept when they are drawn without being held and a splice-junction
        // track needs them
        bool keepIntrons{false};
        std::vector<RawIntron> introns;
        std::vector<float> sampledCov;    // max-view: depth in evenly spaced bins; reads are not loaded
        std::string sampledChrom;         // the region sampledCov was made for
        int sampledStart{0}, sampledEnd{0};
        bool coverageOnlyView{false};     // loaded as coverage only (beyond max-view)  // insertions opened as gaps: their markers are not drawn
        int fitCap{0};       // capacity the rows were last packed against
        int fitUsed{0};      // rows the pitch is fitted to; grows at once, shrinks past a margin
        bool fitted{false};  // this frame's pitch is a fitted (smaller) one
        float covH{0};       // coverage height
        float readH{0};      // height of the read area
        double yScaling{0};  // row pitch (double, like GwPlot::yScaling, for hit tests)
        float pH{0};         // read height
        float pointSlop{0};  // length of the strand arrow
        float textDrop{0};

        bool collection_processed{false};
        bool skipDrawingReads{false};
        bool skipDrawingCoverage{false};
        bool plotSoftClipAsBlock;
        bool plotPointedPolygons;
        bool drawEdges;
        bool ownsBamPtrs{true};

        void makeEmptyMMArray();
        void clear();
        void resetDrawState();
        void modifySOftClipSpace(bool add_soft_clip_space);
    };

    void EXPORT align_init(Align *self, const int parse_mods_threshold, const bool add_clip_space);

    void EXPORT align_clear(Align *self);

    void init_parallel(std::vector<Align> &aligns, const int n, BS::thread_pool &pool,
        const int parse_mods_threshold, const bool add_clip_space);

    void resetCovStartEnd(ReadCollection &cl);

    void EXPORT addToCovArray(std::vector<int> &arr, const Align &align, const uint32_t begin, const uint32_t end) noexcept;

    // Used to get sorting codes before using findY functions
    int getSortCodes(std::vector<Align> &aligns, int n, BS::thread_pool &pool, Utils::Region *region);
    // As above, and makes the groups of a tag sort. When those change, reads already in rows are taken
    // out of them, to be placed again
    int getSortCodes(ReadCollection &cl, sam_hdr_t *hdr, Themes::IniOptions &opts, BS::thread_pool &pool, Utils::Region *region);

    // Finds the first row a read fits on in O(log rows). Read stacking is
    // first-fit, and a plain scan over the rows costs rows x reads, which stalls
    // when scrolled far down a very deep pileup. Results match the scan exactly.
    class LevelIndex {
    public:
        static constexpr int minRows = 256;  // below this a plain scan is faster
        // below=true finds values < x (row ends); false finds values > x (row starts)
        void build(const std::vector<int> &values, bool below);
        void set(int i, int value);
        int first(int lo, int hi, int x) const;  // first row in [lo, hi), or -1
        bool active() const { return !tree.empty(); }
    private:
        int find(int node, int nodeLo, int nodeHi, int lo, int hi, int x) const;
        std::vector<int> tree;
        int leaves{0};
        bool below{true};
    };

    // Find Y for single alignment. index, when active, must mirror le.
    void alignFindYForward(Align &a, std::vector<int> &ls, std::vector<int> &le, int vScroll,
                           LevelIndex *index = nullptr);

    // Group of a read for the PANGENOME sort: 0 for none, else a path worked out by the
    // Pangenome window, which sets this
    extern int (*pangenomePathOf)(const Align&);

    // Used for drawing in a stream only
    void findYNoSortForward(std::vector<Align> &rQ, std::vector<int> &ls, std::vector<int> &le, int vScroll);

    // Works with buffered reads or stream of reads, needed if reads are to be re-sorted
    // leftBefore: reads ending at or before this position were newly exposed by a
    // leftward pan and are placed right-to-left; -1 places everything left-to-right.
    int placeUnassignedReads(ReadCollection& rc, Themes::IniOptions& opts, int sortReadsBy, int64_t leftBefore = -1);
    void buildLinkMap(std::vector<Align> &rQ, map_t &lm, int linkType);
    int placeUnassignedLinked(ReadCollection& rc, Themes::IniOptions& opts, int sortReadsBy, int linkType, int64_t leftBefore = -1);

    int EXPORT findY(ReadCollection &rc, std::vector<Align> &rQ, int linkType, Themes::IniOptions &opts, bool joinLeft, int sortReadsBy);

    void findMismatches(const Themes::IniOptions &opts, ReadCollection &collection);

    int findTrackY(std::vector<Utils::TrackBlock> &features, bool expanded, const Utils::Region &rgn);

}