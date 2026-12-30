//
// Created by Kez Cleal on 25/07/2022.
//

#pragma once

#include <filesystem>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "ankerl_unordered_dense.h"
#include "export_definitions.h"

#include "htslib/faidx.h"

#if defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#define VC_EXTRALEAN
#include <Windows.h>
#elif defined(__linux__)
#include <sys/ioctl.h>
#endif // Windows/Linux

#if !defined(__EMSCRIPTEN__)
    #include <curl/curl.h>
    #include <curl/easy.h>
#endif

#ifdef __EMSCRIPTEN__
// Resolve a genome path: if it is an http/https URL, mount it as a virtual
// Emscripten FS node via fetch() Range requests (defined in wasm_stubs.cpp).
// Returns the local /remote/<name> path on success, or empty string on failure.
// For local paths the original string is returned unchanged.
std::string resolve_genome_path(const std::string& path);
#endif


namespace FindMismatches { class PackedReference; }

namespace Utils {


    bool endsWith(const std::string &mainStr, const std::string &toMatch);

    bool startsWith(const std::string &mainStr, const std::string &toMatch);

    // chr1 and 1 are the same chromosome
    bool sameChrom(const std::string &a, const std::string &b);

    std::vector<std::string> split(const std::string &s, char delim);

    void split(const std::string &s, char delim, std::vector<std::string> &elems);  // appends non-empty fields to elems

    std::vector<std::string> split_keep_empty_str(const std::string &s, const char delim);
    // Splits keeping empty fields, as needed for label file rows
    std::unique_ptr<std::vector<std::string>> split_keep_empty(const std::string &s, const char delim);

    // https://stackoverflow.com/questions/1528298/get-path-of-executable
    std::string getExecutableDir();

    bool is_file_exist(const std::string &FileName);

    class EXPORT TrackBlock {
    public:
        std::string chrom, name, line, vartype, parent, unique_id;
        int start{0}, end{0};
        int coding_start{-1}, coding_end{-1};
        int strand{0};  // 0 is none, 1 forward, 2 reverse
        int level{0};
        float value{0};
        bool anyToDraw{false};
        bool selected{false};  // clicked by the user; set from GwPlot's selection while drawing
        std::vector<std::string> parts;
        std::vector<int> s;  // block starts and block ends for bed12/GFF
        std::vector<int> e;
        std::vector<uint8_t> drawThickness;  // 0 no line, 1 is thin line, 2 fat line
        // Coding segments in file order (sorted when drawn), for drawing amino acids: GFF3/GTF CDS rows, or BED12 blocks
        // within thickStart-thickEnd. Phase is the bases before the first codon starts in that
        // segment (GFF column 8), or -1 when unknown (BED12: counted from the CDS start)
        std::vector<int> cdsS, cdsE;
        std::vector<int8_t> cdsPhase;
        std::string genotypes;  // per-sample GT of a VCF record, "0/1,./.,1|1"; empty when not kept
        std::string label;  // text drawn beside the feature when the track has label fields set; empty = use name
        uint32_t colour{0};  // ARGB of a region of interest given its own colour; 0 = the track's colour
        std::string &displayName() { return label.empty() ? name : label; }
    };

    // Genotype display shared by the variant list and VCF tracks: muted colours,
    // apart from GW's base and label palette. Indexed by genotypeKind().
    constexpr uint8_t GENOTYPE_RGBA[4][4] = {
        {128, 128, 128, 170},  // missing: outline only
        {122, 134, 152, 150},  // hom ref: slate
        {84, 170, 160, 255},   // het: teal
        {166, 228, 176, 255},  // hom alt: light green
    };
    constexpr uint8_t GENOTYPE_TRACK_ALPHA = 200;  // het / hom alt glyphs on a track

    // 0 missing, 1 hom ref, 2 het, 3 hom alt, for one sample's GT text such as "0/1"
    inline int genotypeKind(const char* gt, size_t length) {
        int first = -1;
        bool anyAlt = false, differ = false, anyMissing = false;
        for (size_t i = 0; i < length;) {
            if (gt[i] == '/' || gt[i] == '|') { ++i; continue; }
            if (gt[i] < '0' || gt[i] > '9') { anyMissing = true; ++i; continue; }
            int allele = 0;
            while (i < length && gt[i] >= '0' && gt[i] <= '9') allele = allele * 10 + (gt[i++] - '0');
            if (first < 0) first = allele;
            else if (allele != first) differ = true;
            if (allele > 0) anyAlt = true;
        }
        if (first < 0) return 0;
        if (!anyAlt) return 1;
        return (differ || anyMissing) ? 2 : 3;
    }

    class EXPORT GFFTrackBlock {
    public:
        std::string chrom, name, line, vartype;
        std::vector<std::string> parts;
        int start, end;
        int strand;  // 0 is none, 1 forward, 2 reverse
    };

    // One grouping key, optionally combined with POS (sort by the base at a position).
    // Grouping keys never share a bit with POS, so `key | POS` is always valid.
    enum EXPORT SortType : int {
        NONE = 0,
        STRAND = 2,
        HP = 4,
        POS = 8,
        STRAND_AND_POS = 10,
        HP_AND_POS = 12,
        ORIENTATION = 16,    // pair orientation (Segs::Pattern)
        FIRST_STRAND = 32,   // strand of the first read in the pair
        READ_ORDER = 48,     // first / second in pair
        SUPPLEMENTARY = 64,
        DUP_FLAG = 80,       // not DUPLICATE: that is a macro in the Windows headers (nb30.h)
        SPLIT = 96,          // has an SA tag or is supplementary
        PANGENOME = 112,     // path through the pangenome bubbles the read fits (Pangenome window)
        TAG = 128,           // the value of a SAM tag, whose two characters are in the bits above (sortByTag)
    };

    inline SortType sortGroup(SortType s) { return static_cast<SortType>(s & ~POS); }
    inline SortType sortWithPos(SortType s) { return static_cast<SortType>(s | POS); }
    // The name of the tag travels in the option, so it is kept wherever a sort is: sessions, undo, tiles
    EXPORT bool isTagName(const std::string& s);
    inline SortType sortByTag(const std::string& tag) { return static_cast<SortType>(TAG | tag[0] << 8 | tag[1] << 15); }
    inline bool isTagSort(SortType s) { return (s & TAG) != 0; }
    EXPORT std::string sortTag(SortType s);  // "RG", or "" for other sorts
    // What follows 'sort' for a grouping: "strand", "tag RG", or "" for none
    EXPORT std::string sortWords(SortType s);
    // The command that sorts so in someone else's GW, for links, or "". Pangenome paths are left out: they need its window
    EXPORT std::string sortForLink(SortType s, int pos);

    // Groups of the PANGENOME sort that are the sample's haplotypes, up to eight from PATH_HAP_A,
    // as the Pangenome window works them out, and not paths (which are numbered from 1). Groups go
    // up to 63
    constexpr int PATH_HAP_A = 55, PATH_HAP_NONE = 63;

    struct SortGroupInfo {
        SortType type;
        const char* command;  // word used by the sort command
        const char* label;    // menu label
    };
    // The grouping keys offered by the sort command and the Sort menus
    EXPORT const std::vector<SortGroupInfo>& sortGroups();
    // Display name of one group (category) of a grouping key
    EXPORT std::string sortGroupLabel(SortType group, int category);

    class EXPORT Region {
    public:
        std::string chrom{};
        int start{1}, end{20000};
        std::vector<std::pair<int,int>> markers;
        int chromLen{0};
        int refSeqLen{0};
        int regionLen{0};
        const char *refSeq{nullptr};
        // Copies retain the immutable fetched window; panning normally only moves refSeq.
        std::shared_ptr<char> refSeqBuffer;
        mutable std::shared_ptr<const FindMismatches::PackedReference> packedReference;
        int refBufferStart{0}, refBufferLen{0};
        std::string refBufferChrom, refBufferReference;
        const faidx_t* refBufferIndex{nullptr};
        SortType sortOption{NONE};
        int sortPos{-1};
        float widthWeight{1};  // share of the plot width relative to the other regions
        char refBaseAtPos{'\0'};
        float chromNameWidth{0};  // This is set at draw time
        float ideogramStart{0};  // In frameBuffer coordinates
        float ideogramEnd{0};
        std::vector<uint8_t> refSeq_nibbled;
        std::vector<std::vector<Utils::TrackBlock>> featuresInView;  // one vector for each Track
        std::vector<int> featureLevels;
        Region() {};
        Region(std::string chromosome, int startPos, int endPos) : chrom{std::move(chromosome)}, start{startPos}, end{endPos} {};
        ~Region() = default;
        std::string toString();
        void setRefBaseAtPos();
        SortType getSortOption();
    };

    EXPORT Region parseRegion(std::string &r);

    // A marker that persists across navigation, drawn in every region on the same chromosome
    struct EXPORT Marker {
        std::string chrom;
        int start, end;
    };

    bool parseFilenameToRegions(std::filesystem::path &path, std::vector<Region> &regions, faidx_t* fai, int pad, int split_size);

    struct FileNameInfo {
        std::string chrom, chrom2, rid, fileName, varType;
        int pos, pos2;
        bool valid;
    };

    std::filesystem::path makeFilenameFromRegions(std::vector<Utils::Region> &regions);

    FileNameInfo parseFilenameInfo(std::filesystem::path &path);

    struct EXPORT Dims {
        int x, y;
    };

    EXPORT_FUNCTION Dims parseDimensions(std::string &s);

    int intervalOverlap(int start1, int end1, int start2, int end2);

    bool isOverlapping(uint32_t start1, uint32_t end1, uint32_t start2, uint32_t end2);

    struct BoundingBox {
        float xStart, yStart, xEnd, yEnd, width, height;
    };

    std::vector<BoundingBox> imageBoundingBoxes(Dims &dims, float wndowWidth, float windowHeight, float padX=15, float padY=15, float ySpace=0);

    // Goes up whenever a label or comment changes
    EXPORT extern unsigned long labelEdits;

    class EXPORT Label {
    public:
        Label() = default;
        ~Label() = default;
        std::string chrom, variantId, savedDate, vartype, comment;
        std::string alleles;     // see alleleKey(): tells apart VCF records sharing a position and ID
        std::string sourceFile;  // variant_filename column of the label file this was read from
        std::string genotypes;  // per-sample GT of a VCF record, "0/1,./.,1|1"; empty when not kept
        std::vector<std::string> labels;
        int i, pos, ori_i;
        bool clicked;
        bool mouseOver;
        bool contains_parsed_label;
        // Shown to the user this session (as a tile on screen or in the alignment view), or read
        // from a label file. Only visited labels are written when labels are saved
        bool visited = false;

        void next();
        std::string& current();
        const std::string& current() const;
    };

    // "REF>ALT", shortened to a hash when long
    std::string alleleKey(const std::string &ref, const std::string &alt);

    // The labels of one variant file. IDs are often "." or repeated, so a label belongs to a
    // chromosome, position, ID and alleles
    class EXPORT LabelMap {
    public:
        ankerl::unordered_dense::map<std::string, Label> items;

        static std::string key(const std::string &chrom, long pos, const std::string &id, const std::string &alleles);
        static std::string key(const Label &l) { return key(l.chrom, l.pos, l.variantId, l.alleles); }
        void put(const Label &l);
        void erase(const Label &l) { items.erase(key(l)); }
        bool contains(const Label &l) const { return items.contains(key(l)); }
        // The label for a record. Label files from before the alleles column match on position and
        // ID, or on an ID that only one label of that chromosome has
        Label* find(const std::string &chrom, long pos, const std::string &id, const std::string &alleles);
    private:
        ankerl::unordered_dense::map<std::string, std::string> oldIds;  // chrom and ID -> key; empty when repeated
    };

    typedef ankerl::unordered_dense::map<std::string, LabelMap> LabelFiles;  // by variant file name

    // Replaces the file only once the new content is completely written. False when it could not be
    bool writeFileAtomic(const std::string &path, const std::string &content);

    // True when both paths name the same existing file
    bool samePath(const std::string &a, const std::string &b);

    std::string dateTime();

    Label makeLabel(std::string &chrom, int pos, std::string &parsed, std::vector<std::string> &inputLabels, std::string &variantId, std::string &vartype,
                    std::string savedDate, bool clicked, bool add_empty_label, std::string& comment);

    void labelToFile(std::ofstream &f, Utils::Label &l, std::string &dateStr, std::string &variantFileName);

    extern const char* const LABEL_FILE_HEADER;
    // The position in a row of a label file, 0-based as GW holds it. Files are written with the position
    // the VCF has, and say so in their last column; those without it are from before that, and 0-based
    int labelFilePos(const std::vector<std::string> &cols, long pos);

    void saveLabels(Utils::Label &l, std::ostream &fileOut, std::string &dateStr, std::string &variantFileName);

    // Returns the number of labels read
    int openLabels(std::string path, std::string &image_glob_path,
                    LabelFiles &label_dict,
                    std::vector<std::string> &inputLabels,
                    ankerl::unordered_dense::map< std::string, ankerl::unordered_dense::set<std::string>> &seenLabels
                    );

    std::string removeZeros(float value);
    std::string getSize(long num);
    std::string formatNum(int num);

    void parseMateLocation(std::string &selectedAlign, std::string &mate, std::string &target_qname);

    int get_terminal_width();	

	void ltrim(std::string &s);
	void rtrim(std::string &s);
	void trim(std::string &s);

    // True for a URL such as http://, https://, ftp://, sftp://, scp://, s3:// or gs:// (any
    // "scheme://" except file://). Paths like these are read remotely, not from disk
    bool isRemote(const std::string& path);
    // A FASTA or .2bit file, by its name
    bool isReferencePath(const std::string& path);

    // s3:// and gs:// paths as the https address of the same object (public bucket style), for
    // readers that only speak http; other paths are returned unchanged
    std::string httpUrlFor(const std::string& path);

    // Remote-access settings ([remote] in .gw.ini). None of them is a secret: keys and tokens
    // stay in their own files, ssh-agent, ~/.aws/credentials or the environment
    struct RemoteSettings {
        std::string ssh_key;            // private key for sftp/scp (GW_SSH_KEY); default ~/.ssh/id_ed25519, id_ecdsa or id_rsa
        std::string ssh_known_hosts;    // host keys checked for sftp/scp (GW_SSH_KNOWN_HOSTS); default ~/.ssh/known_hosts
        std::string aws_profile;        // AWS_PROFILE for s3://
        std::string aws_region;         // AWS_DEFAULT_REGION for s3://
        std::string gcs_project;        // GCS_REQUESTER_PAYS_PROJECT for gs://
        std::string gcs_token_command;  // prints a GCS access token, e.g. 'gcloud auth print-access-token'
    };

    // Puts the settings in the environment, where htslib and libcurl read them. With
    // 'overwrite' false, variables already set (by the user's shell) are kept
    void applyRemoteSettings(const RemoteSettings& s, bool overwrite);
    const RemoteSettings& remoteSettings();

    // Runs gcs_token_command when GCS_OAUTH_TOKEN is unset or the token it gave is near its hour
    // of life. Returns false with the reason in 'err' if the command failed
    bool ensureGcsToken(std::string& err);

#if !defined(__EMSCRIPTEN__)
    // Reads a whole remote file. http, https, ftp, ftps, sftp and scp go through libcurl; other
    // schemes (s3, gs, ...) through htslib, which applies the credentials set for them
    std::string fetchOnlineFileContent(const std::string& url);

    // Sets credentials on a libcurl handle for 'url': a bearer token for Google Cloud Storage
    // (GCS_OAUTH_TOKEN), and for sftp/scp the ssh key and known hosts
    void applyRemoteCredentials(CURL* curl, const std::string& url);
#endif

}
