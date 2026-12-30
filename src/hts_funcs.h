//
// Created by Kez Cleal on 04/08/2022.
//

#pragma once

#include <string>
#include <vector>

#include "htslib/faidx.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/vcf.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"
#include "htslib/kstring.h"

namespace Drawing { struct drawContext; }

#include "parser.h"
//#include "IITree.h"
#include "superintervals.hpp"
#include "ankerl_unordered_dense.h"
#include "bigWig.h"

#include "glob_cpp.hpp"
#include "segments.h"
#include "themes.h"


namespace HGW {

    // Prefer exact contig names; tolerate the common UCSC chr prefix.
    int bamContigId(sam_hdr_t* header, const std::string& chrom);

     enum FType {
         BIGWIG,
         BIGBED,
         GFF3_IDX,
         GTF_IDX,
         BED_IDX,
         VCF_IDX,
         BCF_IDX,
         VCF_NOI,  // NOI for no index. All are > BCF_IDX
         BED_NOI,
         GFF3_NOI,
         GTF_NOI,
         PAF_NOI,
         GW_LABEL,
         STDIN,
         ROI,
         INTRON,   // synthetic track: splice introns extracted from a BAM ReadCollection
         BEDGRAPH, // bedGraph signal (.bedgraph/.bdg, optionally .gz with a tabix index), drawn like a bigWig
         SEG,      // copy-number segments (.seg): one heat-map row per sample
         BEDPE,    // paired regions (.bedpe): drawn as arcs, also between regions shown side by side
         MOTIF,    // synthetic track: matches of a sequence in the reference, found for the regions on show
    };

    // A UCSC .2bit genome (local or remote) as an indexed FASTA, written once to 'cacheDir' and
    // reused after that. Returns the FASTA path, or "" with the reason in 'err'
    std::string twoBitAsFasta(const std::string &path, const std::string &cacheDir, std::string &err);

    void guessRefGenomeFromBam(std::string &inputName, Themes::IniOptions &opts, std::vector<std::string> &bam_paths, std::vector<Utils::Region> &regions);

    // The text of one record, into variantString. 'alleles' (Utils::alleleKey) may be empty: not compared
    void print_BCF_IDX(hts_idx_t *idx_v, bcf_hdr_t *hdr, const Utils::Label &want, htsFile *fp, std::string &variantString);

    void print_VCF_NOI(std::string &path, const Utils::Label &want, std::string &variantString);

    void print_VCF_IDX(std::string &path, const Utils::Label &want, std::string &variantString);

	void print_cached(std::vector<Utils::TrackBlock> &vals, std::string &chrom, int pos, bool flat, std::string &varinatString);

    /*
    * VCF or BCF file reader only. Cache's lines from stdin or non-indexed file. Can parse labels from file
    */
    // One '--vcf-filter' condition, e.g. "BD=FP,FN", "QUAL>=30", "FILTER!=LowQual", "INFO.SVTYPE=DEL".
    // A field of several values, or a FORMAT field over several samples, matches if any value does
    struct VcfCondition {
        enum Field { CHROM, ID, QUAL, FILTER, TYPE, INFO, FORMAT } field{INFO};
        enum Op { EQ, NE, GT, GE, LT, LE } op{EQ};
        std::string key;                  // INFO/FORMAT tag
        std::vector<std::string> values;  // EQ/NE: any of these; GT..LE: the first, as a number
        double number{0};
        std::string text;                 // as given, for messages
    };

    // Parses 'expr' (several conditions may be joined with '&&' or ';') against the file's header.
    // Throws with a message when a condition is not understood or names a tag the header lacks
    std::vector<VcfCondition> parseVcfConditions(const std::string &expr, const bcf_hdr_t *hdr);
    bool vcfRecordPasses(const std::vector<VcfCondition> &conds, bcf_hdr_t *hdr, bcf1_t *v);

    class VCFfile {
    public:
        // Genotypes are only read, and shown in the variant table, for files with up to this many samples
        static constexpr int maxGenotypeSamples = 16;
        VCFfile (); // = default;
        ~VCFfile();
        htsFile *fp;
        bcf_hdr_t *hdr;
        hts_idx_t *idx_v;
        tbx_t *idx_t;
        std::vector<bcf1_t*> lines;
        bcf1_t *v;
        FType kind;
        std::string path;
        std::string chrom, chrom2, rid, vartype, label, tag;
        std::string alleles;  // Utils::alleleKey() of the current record
        std::shared_ptr<ankerl::unordered_dense::set<std::string>> seenLabels;
        int parse;
        int info_field_type;
        const char *label_to_parse;
        std::vector<std::string> filters;      // '--vcf-filter' expressions; next() skips records failing any
        std::vector<VcfCondition> conditions;  // 'filters', parsed by open()
        long start, stop;
        bool done;
        bool cacheStdin;
		bool samples_loaded;
		std::string variantString;
		std::vector<std::string> sample_names;

        void open(const std::string &f);
        void next();
        void printTargetRecord(const Utils::Label &want);
		void get_samples();
        // GT of every sample in the current record as "0/1,./.,1|1"; empty with no samples or more than maxSamples
        std::string genotypeString(int maxSamples);

    };

    void collectReadsAndCoverage(Segs::ReadCollection &col, htsFile *bam, sam_hdr_t *hdr_ptr,
                                 hts_idx_t *index, int threads, Utils::Region *region,
                                 bool coverage, std::vector<Parse::Parser> &filters, BS::thread_pool &pool,
                                 const int parse_mods, const bool add_soft_clip_space);

    void iterDrawParallel(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr, hts_idx_t *index, int threads,
                          Utils::Region *region, bool coverage, std::vector<Parse::Parser> &filters,
                          Themes::IniOptions &opts, SkCanvas *canvas,
                          Themes::Fonts &fonts, BS::thread_pool &pool,
                          std::vector<std::string> &bam_paths, const Drawing::drawContext& ctx);

    void iterDraw(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr,
                  hts_idx_t *index, Utils::Region *region,
                  bool coverage, std::vector<Parse::Parser> &filters, Themes::IniOptions &opts, SkCanvas *canvas,
                  Themes::Fonts &fonts,
                  std::vector<std::string> &bam_paths, const Drawing::drawContext& ctx);

    void refreshLinkedCollection(Segs::ReadCollection &cl, Themes::IniOptions &opts,
                                 int *samMaxY, int sortReadsBy);

    void trimToRegion(Segs::ReadCollection &col, bool coverage, int snp_threshold);

    void refreshLinked(std::vector<Segs::ReadCollection> &collections, std::vector<Utils::Region> &regions, Themes::IniOptions &opts, int *samMaxY);

    void appendReadsAndCoverage(Segs::ReadCollection &col, htsFile *bam, sam_hdr_t *hdr_ptr,
                                hts_idx_t *index, Themes::IniOptions &opts, bool coverage, bool left, int *samMaxY,
                                std::vector<Parse::Parser> &filters, BS::thread_pool &pool, Utils::Region &region);

    struct EndIdx {
        int end, size, index;
    };
    /*
    * VCF/BCF/BED/GFF3/LABEL file reader. No label parsing for vcf/bcf.
    * Non-indexed files are cached using TrackBlock items. Files with an index are fetched during drawing.
    * Can also have no file associated with it, just an array of TrackBlock (used for roi drawing)
    */
    // Scratch line buffer for htslib readers. Copies start empty so two tracks never share (and double-free) one buffer.
    struct LineBuffer {
        kstring_t s{0, 0, nullptr};
        LineBuffer() = default;
        LineBuffer(const LineBuffer&) {}
        LineBuffer& operator=(const LineBuffer&) { return *this; }
        LineBuffer(LineBuffer&& o) noexcept : s(o.s) { o.s = {0, 0, nullptr}; }
        LineBuffer& operator=(LineBuffer&& o) noexcept {
            if (this != &o) { free(s.s); s = o.s; o.s = {0, 0, nullptr}; }
            return *this;
        }
        ~LineBuffer() { free(s.s); }
    };

    struct TrackHandles;  // the open file of a track, see GwTrack::handles

    class GwTrack {
    public:
        GwTrack() = default;
        ~GwTrack();
        GwTrack(GwTrack&&) noexcept = default;
        GwTrack& operator=(GwTrack&&) noexcept = default;
        GwTrack(const GwTrack&) = default;
        GwTrack& operator=(const GwTrack&) = default;
        // The iterator state is cached here during iteration:
        std::string path, genome_tag;
        std::string chrom, chrom2, rid, vartype, parent, gene_name, unique_id;
        std::string track_label_parser_rules;
        // Label-rule keys resolved from track_label_parser_rules, cached so they are not re-parsed per line
        std::string labelRulesResolved, labelKeyGff3{"auto"}, labelKeyGtf{"auto"};
        bool labelKeysReady{false};
        LineBuffer lineBuf;  // reused by the indexed (tabix) readers in next()
        int start{0}, stop{0};  // genome coordinates
        int strand{0};
        int fetch_start{0}, fetch_end{0};
        std::string fetch_chrom;  // the region's name for the chromosome (chr1), where the file may call it 1
        int *variant_distance{nullptr};
        float value{0};  // for continuous data
        int fileIndex{0};
        int bamIndex{-1};  // INTRON track: index into Manager::GwPlot::collections (and bam_paths)
        bool sashimi{false};  // INTRON track drawn as Sashimi arcs rather than bars (the default)
        std::string motif, motifReference;         // MOTIF track: the sequence, and the reference searched
        std::vector<Utils::Region> motifWindows;  // MOTIF track: where allBlocks holds the matches
        bool add_to_dict{true}; // add to dict of interval tree in file has no index, or process in stream

        FType kind{BED_NOI};  // VCF_IDX,BED_NOI etc

        // Owned by 'handles', which copies of the track share: the last one to go closes them
        htsFile *fp{nullptr};
        tbx_t *idx_t{nullptr};
        hts_idx_t *idx_v{nullptr};
        bcf_hdr_t *hdr{nullptr};
        bcf1_t *v{nullptr};
        hts_itr_t *iter_q{nullptr};
        std::shared_ptr<TrackHandles> handles;

//        std::shared_ptr<std::ifstream> fpu;
        std::shared_ptr<std::istream> fpu;
        std::string tp;

        int current_iter_index{0};
        int num_intervals{0};
        bigWigFile_t *bigWig_fp{nullptr};
        bwOverlappingIntervals_t *bigWig_intervals{nullptr};  // BIGWIG and BEDGRAPH values in view
        bbOverlappingEntries_t *bigBed_entries{nullptr};
        bool signalIndexed{false};  // BEDGRAPH read through its tabix index (fp, idx_t) rather than held in allBlocks
        std::vector<std::string> segSamples;  // SEG: sample names, in the order rows are drawn

        // Numeric signal (bigWig, bedGraph): drawn as bars with a value axis
        bool isSignal() const { return kind == BIGWIG || kind == BEDGRAPH; }
        // Drawn as rows of features, so it can fit or scroll them (scrollRows)
        bool drawsRows() const { return !isSignal() && kind != SEG && kind != BEDPE && !(kind == INTRON && sashimi); }
        // bigBed column names and descriptions from the file's autoSql schema (full BED
        // columns, chrom first); empty when the file has none.
        std::vector<std::string> bbFieldNames, bbFieldDescs;
        int bbLabelIdx{0};  // index into the bigBed payload (after chromEnd) used as the feature label

        std::vector<std::string> parts;  // string split by delimiter

        std::vector<Utils::TrackBlock>::iterator vals_end;
        std::vector<Utils::TrackBlock>::iterator iter_blk;

        ankerl::unordered_dense::map< std::string, SuperIntervals<int, Utils::TrackBlock>> allBlocks;
        std::vector<Utils::TrackBlock> overlappingBlocks, allBlocks_flat;

        Utils::TrackBlock block;
        bool done{true};
		std::string variantString;

        // Display options
        std::string name;  // editable label, defaults to filename
        SkPaint faceColour, shadedFaceColour;
        double px_height{0};  // 0 when hidden
        uint64_t undoId{0};  // identity of the track while the undo history is kept
        bool hidden{false};  // still open but not drawn, see GwPlot::trackHidden()
        float genotypePx{0};  // part of px_height, at the bottom, showing per-sample genotypes (VCF/BCF); set when drawn
        std::vector<std::string> sampleNames;  // VCF/BCF samples whose genotypes are kept, empty if none or too many
        std::vector<std::string> genotypeLabels;  // label shown beside each sample's genotype row; empty = "GT: <sample>"
        std::string genotypeLabel(size_t sample) const {
            if (sample < genotypeLabels.size() && !genotypeLabels[sample].empty()) return genotypeLabels[sample];
            return sample < sampleNames.size() ? "GT: " + sampleNames[sample] : std::string();
        }
        std::string genotypes;  // genotypes of the current record, see Utils::TrackBlock
        uint32_t colour{0};     // the current record's own colour (a region of interest), see Utils::TrackBlock
        bool scrollRows{false};  // feature rows keep a readable height and scroll, rather than shrinking to fit
        float scrollPx{0};       // how far the feature rows are scrolled, in pixels
        float contentPx{0};      // height of the feature rows in the tallest region; set when drawn
        double height_fraction{0};  // 0 = use default share; >0 = this track's fraction of canvas height
        // The scale of a signal track. Auto: each region follows its own data; Regions: one scale for all
        // of this track's regions; Shared: one scale for every track set to Shared; Fixed: scaleMin-scaleMax
        enum class Scale { Auto, Regions, Shared, Fixed };
        Scale scale{Scale::Auto};
        float scaleMin{0}, scaleMax{0};
        std::vector<std::pair<float, float>> scaleShown;  // bottom and top in each region, 0 and -1 where there is none; set when drawn
        std::string scaleText() const;  // as typed after 'track-scale TRACK': auto, regions, shared or '0 10'
        bool setScale(const std::string &text);  // false, changing nothing, when it is not understood
        // Takes the values fetched for a region out of the track, and gives them back to be drawn
        bwOverlappingIntervals_t *releaseSignal();
        void holdSignal(bwOverlappingIntervals_t *values);

        void setPaint(SkPaint &faceColour);
        void open(const std::string &p, bool add_to_dict);  // throws when the file can not be read
        void close();
        void clear();
        // The features held for a chromosome, which the file may name with or without 'chr'; null if none
        SuperIntervals<int, Utils::TrackBlock>* blocksFor(const std::string &chrom);

        // BEDGRAPH, SEG and BEDPE files: read whole into allBlocks (a bedGraph.gz with an index is
        // queried per region instead)
        void openFile(const std::string &p, bool add_to_dict);
        void openTextTrack(const std::string &path_lower);
        void readTextBlocks();
        void fetchBigWig(const Utils::Region *rgn);
        void setIterator(hts_itr_t *it);
        bool spansView() const;
        void fetchBedGraph(const Utils::Region *rgn);
        void fetch(const Utils::Region *rgn);
        void next();
        bool findFeature(std::string &feature, Utils::Region &region);
        void parseVcfRecord(Utils::TrackBlock &b);
        void parseVcfRecord();
        void printTargetRecord(const Utils::Label &want);
        const std::string& labelKey(bool gtf);

        // Fields shown as the label of each feature, e.g. "INFO:SVTYPE,INFO:SVLEN" for a VCF,
        // "gene_name,gene_biotype" for GFF3/GTF, or column names for bigBed. Empty = default label.
        // Unless set per track, taken from track_label_parser_rules ("VCF:INFO:SVTYPE,INFO:SVLEN;GTF:gene_name").
        struct LabelField { int source; std::string key; };  // source: 0 fixed column, 1 INFO, 2 FORMAT, 3 attribute/column
        std::string labelFields;
        std::vector<LabelField> labelFieldList;
        bool labelFieldsUserSet{false}, labelFieldsReady{false};
        std::string labelFieldRulesResolved;
        std::vector<std::string> seenAttributeKeys;  // GFF3/GTF attribute keys met so far, offered in the Tracks menu
        bool supportsLabelFields() const;
        void setLabelFields(const std::string &spec);  // "" or "auto" restores the default label
        bool resolveLabelFields();  // true if any fields are set
        void featureLabel(const Utils::TrackBlock &b, std::string &out) const;
        void noteAttributeKeys(const Utils::TrackBlock &b);
        // token (as used in labelFields) and description of every field that can be shown
        std::vector<std::pair<std::string, std::string>> availableLabelFields() const;
    };

    bool searchTracks(std::vector<GwTrack> &tracks, std::string &feature, Utils::Region &region);

    void collectGFFTrackData(GwTrack &trk, std::vector<Utils::TrackBlock> &features);

    void collectTrackData(GwTrack &trk, std::vector<Utils::TrackBlock> &features);

//    void saveVcf(VCFfile &input_vcf, std::string path, std::vector<Utils::Label> multiLabels);
    // Writes the variants with the labels of labels_path as their FILTER. Throws with a message on failure
    void saveVcf(std::string &input_vcf_path, std::string &output_vcf_path, std::string &labels_path);


    /*
     * A union of VCFfile, GwTrack and image-glob, tiled images will be drawn from this class
    */
    enum TrackType {
        VCF,
        GW_TRACK,
        IMAGES,
    };
    class GwVariantTrack {
    public:
        static constexpr int maxGenotypeSamples = VCFfile::maxGenotypeSamples;
        GwVariantTrack(std::string &path, bool cacheStdin, Themes::IniOptions *t_opts, int endIndex,
                       std::vector<std::string> &t_labelChoices,
                       std::shared_ptr<Utils::LabelMap> t_inputLabels,
                       std::shared_ptr<ankerl::unordered_dense::set<std::string>> t_seenLabels);
        ~GwVariantTrack();
        bool init;
        TrackType type;
        bool& trackDone() { return type == GW_TRACK ? variantTrack.done : vcf.done; }

//        bool image_name_valid;  // the region and variant id can be parsed from filename
        int mouseOverTileIndex;
        int blockStart;
        // Different for every file opened, and again when its labels are replaced as a whole
        unsigned long serial{nextSerial()};
        static unsigned long nextSerial();
        std::string path, fileName;
        std::string labelName;  // names this file in label files: fileName, or path when another open file has that name

        HGW::VCFfile vcf;
        HGW::GwTrack variantTrack;
        std::vector<std::filesystem::path> image_glob;

        std::vector<std::vector<Utils::Region>> multiRegions;  // used for creating tiled regions (a single, or two regions side-by-side)
        std::vector<Utils::Label> multiLabels;  // used for labelling tiles, tracks mouse clicks etc
        std::vector<std::string> labelChoices;  // a defined set of labels to use
        std::shared_ptr<Utils::LabelMap> inputLabels;
        Themes::IniOptions *m_opts;

        void nextN(int number);
        void iterateToIndex(int index);
        void appendImageLabels(int startIdx, int number);  // adds labels for use with IMAGES only
        void appendSearchMatches(const std::string &query);

    private:
        void appendVariantSite(std::string &chrom, long start, std::string &chrom2, long stop, std::string &rid, std::string &label, std::string &vartype,
                               const std::string &alleles = "", const std::string &genotypes = "");
    };

}
