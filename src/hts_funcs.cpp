#include "online/online_files.h"
//
// Created by Kez Cleal on 04/08/2022.
//

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "BS_thread_pool.h"
#include "termcolor.h"
#include "bigWig.h"
extern "C" {
#include "bwCommon.h"  // the index and block readers, which have no C++ guard
}
#include "glob_cpp.hpp"
#include "natsort.hpp"
#include "drawing.h"
#include "introns.h"
#include "segments.h"
#include "themes.h"
#include "hts_funcs.h"
#include "index_build.h"
#include "notices.h"


namespace {

    bool vcfIsInsertion(bcf_hdr_t* header, bcf1_t* record) {
        bcf_unpack(record, BCF_UN_STR | BCF_UN_INFO);
        char* type = nullptr;
        int capacity = 0;
        int count = bcf_get_info_string(header, record, "SVTYPE", &type, &capacity);
        bool insertion = count > 0 && (std::strcmp(type, "INS") == 0 || std::strncmp(type, "INS:", 4) == 0);
        free(type);
        for (int i = 1; !insertion && i < record->n_allele; ++i) {
            const char* alt = record->d.allele[i];
            insertion = std::strcmp(alt, "<INS>") == 0 || std::strncmp(alt, "<INS:", 5) == 0;
            if (!insertion && alt[0] != '<' && !std::strchr(alt, '[') && !std::strchr(alt, ']'))
                insertion = std::strlen(alt) > std::strlen(record->d.allele[0]);
        }
        return insertion;
    }

    // SNP, INDEL, ... of a record. A site mixing types (e.g. ALT=T,AC) takes the larger kind of change
    static const char* vcfTypeName(bcf1_t *v, const char *none) {
        const int t = bcf_get_variant_types(v);
        if (t == VCF_REF) return none;
        if (t & VCF_BND) return "BND";
        if (t & VCF_OTHER) return "OTHER";
        if (t & VCF_INDEL) return "INDEL";
        if (t & VCF_MNP) return "MNP";
        if (t & VCF_SNP) return "SNP";
        if (t & VCF_OVERLAP) return "OVERLAP";
        return "NA";
    }

    // The mate of a breakend ALT such as "N[chr2:1234[": its chromosome and 0-based position
    static bool vcfBreakendMate(const char *alt, std::string &chrom, long &pos) {
        const char *open = std::strpbrk(alt, "[]");
        if (!open) return false;
        const char *close = std::strchr(open + 1, *open);
        if (!close) return false;
        const std::string mate(open + 1, close);
        const size_t colon = mate.rfind(':');
        if (colon == std::string::npos || colon == 0) return false;
        char *end = nullptr;
        const long p = std::strtol(mate.c_str() + colon + 1, &end, 10);
        if (end == mate.c_str() + colon + 1 || *end != '\0') return false;
        chrom = mate.substr(0, colon);
        if (chrom.size() > 2 && chrom.front() == '<' && chrom.back() == '>') return false;  // an assembly contig, not in the reference
        pos = std::max(0L, p - 1);
        return true;
    }

    // Utils::alleleKey() of a record
    static std::string vcfAlleles(bcf1_t *v) {
        bcf_unpack(v, BCF_UN_STR);
        if (v->n_allele == 0) return "";
        std::string alt;
        for (int i = 1; i < v->n_allele; ++i) {
            if (i > 1) alt += ',';
            alt += v->d.allele[i];
        }
        return Utils::alleleKey(v->d.allele[0], alt);
    }

    // Whether this is the record a label was made from
    static bool vcfRecordIs(bcf_hdr_t *hdr, bcf1_t *v, const Utils::Label &want) {
        if (v->pos != want.pos) return false;
        bcf_unpack(v, BCF_UN_STR);
        return want.variantId == v->d.id && want.chrom == bcf_hdr_id2name(hdr, v->rid)
               && (want.alleles.empty() || want.alleles == vcfAlleles(v));
    }

    int vcfReferenceEnd(bcf_hdr_t* header, bcf1_t* record) {
        if (!vcfIsInsertion(header, record)) return record->pos + record->rlen;
        // Insertion length describes inserted sequence, not a reference span.
        // END is already the exclusive endpoint in our zero-based coordinates.
        int32_t* ends = nullptr;
        int capacity = 0;
        int count = bcf_get_info_int32(header, record, "END", &ends, &capacity);
        int end = count > 0 && ends[0] != bcf_int32_missing && ends[0] != bcf_int32_vector_end && ends[0] > record->pos
                ? ends[0] : record->pos + std::max(1, (int)std::strlen(record->d.allele[0]));
        free(ends);
        return end;
    }

    enum class AnnotationLabelFormat {
        GFF3,
        GTF,
    };

    std::unordered_map<std::string, std::string> parseTrackLabelRules(const std::string &rules) {
        std::unordered_map<std::string, std::string> parsed;
        for (auto &item : Utils::split(rules, ';')) {
            Utils::trim(item);
            if (item.empty()) {
                continue;
            }
            auto colon = item.find(':');
            if (colon == std::string::npos) {
                continue;
            }
            std::string format = item.substr(0, colon);
            std::string key = item.substr(colon + 1);
            Utils::trim(format);
            Utils::trim(key);
            std::transform(format.begin(), format.end(), format.begin(),
                           [](unsigned char c) { return (char)std::toupper(c); });
            if (!format.empty() && !key.empty()) {
                parsed[format] = key;
            }
        }
        return parsed;
    }

    std::string toLowerCopy(std::string value) {
        std::transform(value.begin(), value.end(), value.begin(),
                       [](unsigned char c) { return (char)std::tolower(c); });
        return value;
    }

    bool regionLooksSpecific(const Utils::Region &region, const std::string &query) {
        if (query.empty() || region.chrom.empty()) {
            return false;
        }
        return query == region.chrom
            || Utils::startsWith(query, region.chrom + ":")
            || Utils::startsWith(query, region.chrom + ",")
            || Utils::startsWith(query, region.chrom + " ")
            || Utils::startsWith(query, region.chrom + "\t");
    }

    bool regionOverlapsVariant(const Utils::Region &query, const std::string &chrom, long start, long stop,
                               const std::string &chrom2) {
        if (query.chrom.empty()) {
            return false;
        }
        long qStart = std::min<long>(query.start, query.end);
        long qEnd = std::max<long>(query.start, query.end);
        long left = std::min(start, stop);
        long right = std::max(start, stop);
        if (chrom == query.chrom &&
            Utils::isOverlapping((uint32_t)left, (uint32_t)right, (uint32_t)qStart, (uint32_t)qEnd)) {
            return true;
        }
        if (!chrom2.empty() && chrom2 == query.chrom &&
            Utils::isOverlapping((uint32_t)right, (uint32_t)right, (uint32_t)qStart, (uint32_t)qEnd)) {
            return true;
        }
        return false;
    }

    bool textMatchesQuery(const std::string &queryLower, const std::vector<std::string> &parts) {
        if (queryLower.empty()) {
            return true;
        }
        for (const auto &part : parts) {
            if (!part.empty() && toLowerCopy(part).find(queryLower) != std::string::npos) {
                return true;
            }
        }
        return false;
    }

    std::string makeVariantSearchKey(const std::string &chrom, long start, const std::string &rid, const std::string &alleles) {
        std::ostringstream ss;
        ss << chrom << '\t' << start << '\t' << rid << '\t' << alleles;
        return ss.str();
    }

    std::string getTrackLabelRuleForFormat(const std::string &rules, AnnotationLabelFormat format) {
        if (rules.empty()) {
            return "auto";
        }
        std::string trimmed = rules;
        Utils::trim(trimmed);
        if (trimmed.empty() || trimmed == "auto") {
            return "auto";
        }
        const auto parsed = parseTrackLabelRules(trimmed);
        const std::string key = (format == AnnotationLabelFormat::GTF) ? "GTF" : "GFF3";
        auto it = parsed.find(key);
        if (it == parsed.end() && format == AnnotationLabelFormat::GFF3) {
            it = parsed.find("GFF");
        }
        return (it == parsed.end() || it->second.empty()) ? "auto" : it->second;
    }

    // ---------- Fast-path helpers for the bulk GFF3/GTF non-indexed load ----------
    // The non-indexed load reads the entire file into `allBlocks` — for a 2.2M-line
    // GENCODE GFF3 the per-line cost dominates startup. The generic
    // parseGff/GtfAttributes paths allocate a full unordered_map<string,string>
    // and a vector<string> per line. The load only needs 3-4 specific keys, so
    // we walk the attribute column once and copy only the values that match.

    static inline const char* skipWs(const char* p, const char* e) {
        while (p < e && (*p == ' ' || *p == '\t')) ++p;
        return p;
    }
    static inline const char* rTrim(const char* p, const char* e) {
        while (e > p && (e[-1] == ' ' || e[-1] == '\t' || e[-1] == '\r' || e[-1] == '\n')) --e;
        return e;
    }
    static inline void stripQuotesView(const char*& p, const char*& e) {
        if (e - p >= 2 && *p == '"' && e[-1] == '"') { ++p; --e; }
    }

    // Single-pass extractor for GFF3 attributes. Each out-param can be nullptr
    // to skip. Stops scanning a key once it is filled.
    static void extractGff3Attrs(const std::string &raw,
                                 std::string *outId,
                                 std::string *outName,
                                 std::string *outParent,
                                 std::string *outGeneName) {
        const char* p = raw.data();
        const char* e = p + raw.size();
        while (p < e) {
            const char* fieldStart = p;
            while (p < e && *p != ';') ++p;
            const char* fieldEnd = p;
            if (p < e) ++p;
            const char* a = skipWs(fieldStart, fieldEnd);
            const char* b = rTrim(a, fieldEnd);
            if (a == b) continue;
            const char* eq = a;
            while (eq < b && *eq != '=') ++eq;
            if (eq == b) continue;
            const char* ke = rTrim(a, eq);
            const char* va = skipWs(eq + 1, b);
            const char* ve = b;
            stripQuotesView(va, ve);
            size_t klen = ke - a;
            auto matches = [&](const char* lit, size_t litN) -> bool {
                return klen == litN && std::memcmp(a, lit, klen) == 0;
            };
            if (outId && outId->empty() && matches("ID", 2)) {
                outId->assign(va, ve - va);
            } else if (outName && outName->empty() && matches("Name", 4)) {
                outName->assign(va, ve - va);
            } else if (outParent && outParent->empty() && matches("Parent", 6)) {
                outParent->assign(va, ve - va);
            } else if (outGeneName && outGeneName->empty() && matches("gene_name", 9)) {
                outGeneName->assign(va, ve - va);
            }
        }
    }

    // Single-pass extractor for GTF attributes (key "value" pairs).
    static void extractGtfAttrs(const std::string &raw,
                                std::string *outGeneId,
                                std::string *outGeneName,
                                std::string *outTranscriptId) {
        const char* p = raw.data();
        const char* e = p + raw.size();
        while (p < e) {
            const char* fieldStart = p;
            while (p < e && *p != ';') ++p;
            const char* fieldEnd = p;
            if (p < e) ++p;
            const char* a = skipWs(fieldStart, fieldEnd);
            const char* b = rTrim(a, fieldEnd);
            if (a == b) continue;
            const char* ws = a;
            while (ws < b && *ws != ' ' && *ws != '\t') ++ws;
            if (ws == b) continue;
            const char* va = skipWs(ws + 1, b);
            const char* ve = b;
            stripQuotesView(va, ve);
            size_t klen = ws - a;
            auto matches = [&](const char* lit, size_t litN) -> bool {
                return klen == litN && std::memcmp(a, lit, klen) == 0;
            };
            if (outGeneId && outGeneId->empty() && matches("gene_id", 7)) {
                outGeneId->assign(va, ve - va);
            } else if (outGeneName && outGeneName->empty() && matches("gene_name", 9)) {
                outGeneName->assign(va, ve - va);
            } else if (outTranscriptId && outTranscriptId->empty() && matches("transcript_id", 13)) {
                outTranscriptId->assign(va, ve - va);
            }
        }
    }

    // GFF3 label resolution (gene_name > Name > ID, or the configured key) without building a map.
    static std::string resolveGff3LabelFast(const std::string &attrsRaw,
                                            const std::string &chosen) {
        if (chosen != "auto") {
            const char* p = attrsRaw.data();
            const char* e = p + attrsRaw.size();
            const char* cd = chosen.data();
            size_t cn = chosen.size();
            while (p < e) {
                const char* fieldStart = p;
                while (p < e && *p != ';') ++p;
                const char* fieldEnd = p;
                if (p < e) ++p;
                const char* a = skipWs(fieldStart, fieldEnd);
                const char* b = rTrim(a, fieldEnd);
                if (a == b) continue;
                const char* eq = a;
                while (eq < b && *eq != '=') ++eq;
                if (eq == b) continue;
                size_t klen = rTrim(a, eq) - a;
                if (klen == cn && std::memcmp(a, cd, klen) == 0) {
                    const char* va = skipWs(eq + 1, b);
                    const char* ve = b;
                    stripQuotesView(va, ve);
                    if (va != ve) return std::string(va, ve - va);
                }
            }
        }
        std::string id, name, geneName;
        extractGff3Attrs(attrsRaw, &id, &name, /*parent=*/nullptr, &geneName);
        if (!geneName.empty()) return geneName;
        if (!name.empty())     return name;
        return id;
    }

    // GTF label resolution.
    static std::string resolveGtfLabelFast(const std::string &attrsRaw,
                                           const std::string &chosen) {
        if (chosen != "auto") {
            const char* p = attrsRaw.data();
            const char* e = p + attrsRaw.size();
            const char* cd = chosen.data();
            size_t cn = chosen.size();
            while (p < e) {
                const char* fieldStart = p;
                while (p < e && *p != ';') ++p;
                const char* fieldEnd = p;
                if (p < e) ++p;
                const char* a = skipWs(fieldStart, fieldEnd);
                const char* b = rTrim(a, fieldEnd);
                if (a == b) continue;
                const char* ws = a;
                while (ws < b && *ws != ' ' && *ws != '\t') ++ws;
                if (ws == b) continue;
                size_t klen = ws - a;
                if (klen == cn && std::memcmp(a, cd, klen) == 0) {
                    const char* va = skipWs(ws + 1, b);
                    const char* ve = b;
                    stripQuotesView(va, ve);
                    if (va != ve) return std::string(va, ve - va);
                }
            }
        }
        std::string geneId, geneName, transcriptId;
        extractGtfAttrs(attrsRaw, &geneId, &geneName, &transcriptId);
        if (!geneName.empty())   return geneName;
        if (!geneId.empty())     return geneId;
        return transcriptId;
    }

    // In-place tab split: writes column [start,end) offsets into `colStart` /
    // `colEnd` arrays. Returns the column count. No allocations.
    static int splitTabsInPlace(const std::string &line,
                                size_t *colStart, size_t *colEnd, int maxCols) {
        int n = 0;
        size_t i = 0, L = line.size();
        if (maxCols > 0) colStart[0] = 0;
        while (i <= L && n < maxCols) {
            if (i == L || line[i] == '\t') {
                colEnd[n] = i;
                ++n;
                if (i == L) break;
                if (n < maxCols) colStart[n] = i + 1;
                ++i;
            } else {
                ++i;
            }
        }
        return n;
    }

    // Split on delim, skipping empty fields like Utils::split, but reusing the string capacity already in parts
    static void splitInto(const char* s, size_t n, char delim, std::vector<std::string>& parts) {
        size_t count = 0;
        size_t start = 0;
        for (size_t i = 0; i <= n; ++i) {
            if (i == n || s[i] == delim) {
                if (i > start) {
                    if (count < parts.size()) {
                        parts[count].assign(s + start, i - start);
                    } else {
                        parts.emplace_back(s + start, i - start);
                    }
                    ++count;
                }
                start = i + 1;
            }
        }
        parts.resize(count);
    }

} // namespace

namespace HGW {

    const std::string& GwTrack::labelKey(bool gtf) {
        if (!labelKeysReady || labelRulesResolved != track_label_parser_rules) {
            labelKeyGff3 = getTrackLabelRuleForFormat(track_label_parser_rules, AnnotationLabelFormat::GFF3);
            labelKeyGtf = getTrackLabelRuleForFormat(track_label_parser_rules, AnnotationLabelFormat::GTF);
            labelRulesResolved = track_label_parser_rules;
            labelKeysReady = true;
        }
        return gtf ? labelKeyGtf : labelKeyGff3;
    }

    // ---------- Per-track label fields ----------

    static bool isVcfKind(FType k) { return k == VCF_NOI || k == VCF_IDX || k == BCF_IDX; }
    static bool isGffKind(FType k) { return k == GFF3_NOI || k == GFF3_IDX || k == GTF_NOI || k == GTF_IDX; }
    static bool isGtfKind(FType k) { return k == GTF_NOI || k == GTF_IDX; }

    bool GwTrack::supportsLabelFields() const {
        return isVcfKind(kind) || isGffKind(kind) || (kind == BIGBED && bbFieldNames.size() > 3);
    }

    void GwTrack::setLabelFields(const std::string &spec) {
        static const char *fixedCols[] = {"ID", "REF", "ALT", "QUAL", "FILTER", "TYPE"};
        labelFieldList.clear();
        labelFields.clear();
        labelFieldsUserSet = true;
        labelFieldsReady = true;
        std::string trimmed = spec;
        Utils::trim(trimmed);
        if (trimmed.empty() || trimmed == "auto" || trimmed == "default") {
            return;
        }
        const bool vcf = isVcfKind(kind);
        for (auto &item : Utils::split(trimmed, ',')) {
            Utils::trim(item);
            if (item.empty()) continue;
            LabelField f{3, item};
            // "INFO:SVLEN", "info.SVLEN", "FORMAT:GT", "ATTR:gene_name"
            size_t sep = item.find_first_of(":.");
            std::string prefix = sep == std::string::npos ? "" : item.substr(0, sep);
            std::transform(prefix.begin(), prefix.end(), prefix.begin(), [](unsigned char c) { return (char)std::toupper(c); });
            if (prefix == "INFO" || prefix == "FORMAT" || prefix == "FMT" || prefix == "ATTR") {
                f.key = item.substr(sep + 1);
                Utils::trim(f.key);
                if (f.key.empty()) continue;
                f.source = prefix == "INFO" ? 1 : (prefix == "ATTR" ? 3 : 2);
            } else if (vcf) {
                std::string upper = item;
                std::transform(upper.begin(), upper.end(), upper.begin(), [](unsigned char c) { return (char)std::toupper(c); });
                f.source = 1;  // a bare name is an INFO key unless it is one of the fixed columns
                for (const char *c : fixedCols) {
                    if (upper == c) { f.source = 0; f.key = upper; break; }
                }
            }
            if (!vcf && f.source != 3) f.source = 3;
            if (vcf && f.source == 3) f.source = 1;
            bool dup = false;
            for (const auto &have : labelFieldList) dup = dup || (have.source == f.source && have.key == f.key);
            if (dup) continue;
            if (!labelFields.empty()) labelFields += ',';
            if (f.source == 1) labelFields += "INFO:";
            else if (f.source == 2) labelFields += "FORMAT:";
            labelFields += f.key;
            labelFieldList.push_back(std::move(f));
        }
    }

    bool GwTrack::resolveLabelFields() {
        if (labelFieldsUserSet) return !labelFieldList.empty();
        if (!labelFieldsReady || labelFieldRulesResolved != track_label_parser_rules) {
            labelFieldRulesResolved = track_label_parser_rules;
            std::string spec;
            if (supportsLabelFields() && !track_label_parser_rules.empty() && track_label_parser_rules != "auto") {
                const auto parsed = parseTrackLabelRules(track_label_parser_rules);
                std::vector<const char *> names;
                if (isVcfKind(kind)) names = {"VCF", "BCF"};
                else if (isGtfKind(kind)) names = {"GTF"};
                else if (isGffKind(kind)) names = {"GFF3", "GFF"};
                else names = {"BIGBED", "BB"};
                for (const char *n : names) {
                    auto it = parsed.find(n);
                    if (it != parsed.end()) { spec = it->second; break; }
                }
                // A single GFF3/GTF key is already used as the feature name by the reader
                if (isGffKind(kind) && spec.find(',') == std::string::npos) spec.clear();
            }
            setLabelFields(spec);
            labelFieldsUserSet = false;
        }
        return !labelFieldList.empty();
    }

    // Value of `key` in a GFF3 ("key=value;") or GTF ("key "value";") attribute column
    static bool attributeValue(const std::string &attrs, const std::string &key, bool gtf, std::string &value) {
        const char *p = attrs.data();
        const char *e = p + attrs.size();
        while (p < e) {
            const char *fieldStart = p;
            while (p < e && *p != ';') ++p;
            const char *fieldEnd = p;
            if (p < e) ++p;
            const char *a = skipWs(fieldStart, fieldEnd);
            const char *b = rTrim(a, fieldEnd);
            const char *k = a;
            while (k < b && *k != '=' && *k != ' ' && *k != '\t') ++k;
            if (k == b || (size_t)(k - a) != key.size() || std::memcmp(a, key.data(), key.size()) != 0) continue;
            const char *va = skipWs(k + 1, b);
            if (!gtf && va < b && *va == '=') va = skipWs(va + 1, b);
            const char *ve = b;
            stripQuotesView(va, ve);
            if (va == ve) continue;
            value.assign(va, ve - va);
            return true;
        }
        return false;
    }

    void GwTrack::noteAttributeKeys(const Utils::TrackBlock &b) {
        if (!isGffKind(kind) || seenAttributeKeys.size() >= 80) return;
        for (size_t i = 0; i < b.parts.size(); ++i) {
            // the attribute column is the last one of each child record
            if (!(i + 1 == b.parts.size() || b.parts[i + 1] == "\n") || b.parts[i] == "\n") continue;
            const std::string &attrs = b.parts[i];
            const char *p = attrs.data();
            const char *e = p + attrs.size();
            while (p < e) {
                const char *fieldStart = p;
                while (p < e && *p != ';') ++p;
                const char *fieldEnd = p;
                if (p < e) ++p;
                const char *a = skipWs(fieldStart, fieldEnd);
                const char *k = a;
                while (k < fieldEnd && *k != '=' && *k != ' ' && *k != '\t') ++k;
                if (k == a || k == fieldEnd) continue;
                std::string key(a, k - a);
                if (std::find(seenAttributeKeys.begin(), seenAttributeKeys.end(), key) == seenAttributeKeys.end()) {
                    seenAttributeKeys.push_back(std::move(key));
                    if (seenAttributeKeys.size() >= 80) return;
                }
            }
        }
    }

    void GwTrack::featureLabel(const Utils::TrackBlock &b, std::string &out) const {
        out.clear();
        constexpr size_t maxValue = 28;
        const bool showKeys = labelFieldList.size() > 1;
        std::string value;
        auto add = [&](const LabelField &f, bool keyed) {
            if (value.empty() || value == ".") return;
            if (value.size() > maxValue) { value.resize(maxValue - 2); value += ".."; }
            if (!out.empty()) out += "  ";
            if (keyed && showKeys) { out += f.key; out += '='; }
            out += value;
        };
        if (isVcfKind(kind)) {
            constexpr int nCols = 10;
            size_t cs[nCols], ce[nCols];
            size_t lineEnd = b.line.size();
            while (lineEnd > 0 && (b.line[lineEnd - 1] == '\n' || b.line[lineEnd - 1] == '\r')) --lineEnd;
            int n = 0;
            size_t start = 0;
            for (size_t i = 0; i <= lineEnd && n < nCols; ++i) {
                if (i == lineEnd || b.line[i] == '\t') { cs[n] = start; ce[n] = i; ++n; start = i + 1; }
            }
            auto col = [&](int c) { return c < n ? b.line.substr(cs[c], ce[c] - cs[c]) : std::string(); };
            for (const auto &f : labelFieldList) {
                value.clear();
                if (f.source == 0) {
                    if (f.key == "ID") value = col(2);
                    else if (f.key == "REF") value = col(3);
                    else if (f.key == "ALT") value = col(4);
                    else if (f.key == "QUAL") value = col(5);
                    else if (f.key == "FILTER") value = col(6);
                    else if (f.key == "TYPE") value = b.vartype;
                    add(f, f.key == "QUAL");
                } else if (f.source == 1 && n > 7) {
                    size_t p = cs[7];
                    while (p < ce[7]) {
                        size_t q = b.line.find(';', p);
                        if (q == std::string::npos || q > ce[7]) q = ce[7];
                        size_t eq = b.line.find('=', p);
                        if (eq == std::string::npos || eq > q) eq = q;
                        if (eq - p == f.key.size() && b.line.compare(p, eq - p, f.key) == 0) {
                            if (eq == q) {  // a flag: show its name
                                value = f.key;
                                add(f, false);
                            } else {
                                value = b.line.substr(eq + 1, q - eq - 1);
                                add(f, true);
                            }
                            break;
                        }
                        p = q + 1;
                    }
                } else if (f.source == 2 && n > 9) {  // FORMAT value of the first sample
                    int idx = 0;
                    bool found = false;
                    size_t p = cs[8];
                    while (p <= ce[8]) {
                        size_t q = b.line.find(':', p);
                        if (q == std::string::npos || q > ce[8]) q = ce[8];
                        if (q - p == f.key.size() && b.line.compare(p, q - p, f.key) == 0) { found = true; break; }
                        ++idx;
                        p = q + 1;
                    }
                    if (!found) continue;
                    p = cs[9];
                    while (idx > 0 && p <= ce[9]) {
                        size_t q = b.line.find(':', p);
                        if (q == std::string::npos || q > ce[9]) { p = ce[9] + 1; break; }
                        p = q + 1;
                        --idx;
                    }
                    if (idx == 0 && p <= ce[9]) {
                        size_t q = b.line.find(':', p);
                        if (q == std::string::npos || q > ce[9]) q = ce[9];
                        value = b.line.substr(p, q - p);
                        add(f, true);
                    }
                }
            }
        } else if (isGffKind(kind)) {
            const bool gtf = isGtfKind(kind);
            for (const auto &f : labelFieldList) {
                value.clear();
                for (size_t i = 0; i < b.parts.size(); ++i) {
                    if (b.parts[i] == "\n" || !(i + 1 == b.parts.size() || b.parts[i + 1] == "\n")) continue;
                    if (attributeValue(b.parts[i], f.key, gtf, value)) break;
                }
                add(f, true);
            }
        } else if (kind == BIGBED) {
            for (const auto &f : labelFieldList) {
                value.clear();
                auto it = std::find(bbFieldNames.begin(), bbFieldNames.end(), f.key);
                const long idx = it == bbFieldNames.end() ? -1 : (long)(it - bbFieldNames.begin()) - 3;
                if (idx >= 0 && idx < (long)b.parts.size()) value = b.parts[idx];
                add(f, true);
            }
        }
    }

    std::vector<std::pair<std::string, std::string>> GwTrack::availableLabelFields() const {
        std::vector<std::pair<std::string, std::string>> fields;
        if (isVcfKind(kind)) {
            fields = {{"ID", "Variant ID"}, {"TYPE", "Variant type"}, {"REF", "Reference allele"}, {"ALT", "Alternate allele"},
                      {"QUAL", "Quality"}, {"FILTER", "Filter status"}};
            if (hdr != nullptr) {
                for (int type : {BCF_HL_INFO, BCF_HL_FMT}) {
                    for (int i = 0; i < hdr->nhrec; ++i) {
                        bcf_hrec_t *rec = hdr->hrec[i];
                        if (rec->type != type) continue;
                        int idKey = bcf_hrec_find_key(rec, "ID");
                        if (idKey < 0) continue;
                        int descKey = bcf_hrec_find_key(rec, "Description");
                        std::string desc = descKey >= 0 && rec->vals[descKey] ? rec->vals[descKey] : "";
                        if (desc.size() >= 2 && desc.front() == '"' && desc.back() == '"') desc = desc.substr(1, desc.size() - 2);
                        fields.emplace_back(std::string(type == BCF_HL_INFO ? "INFO:" : "FORMAT:") + rec->vals[idKey], desc);
                    }
                }
            }
        } else if (isGffKind(kind)) {
            for (const auto &k : seenAttributeKeys) fields.emplace_back(k, "");
        } else if (kind == BIGBED) {
            for (size_t i = 3; i < bbFieldNames.size(); ++i)
                fields.emplace_back(bbFieldNames[i], i < bbFieldDescs.size() ? bbFieldDescs[i] : "");
        }
        return fields;
    }

    int bamContigId(sam_hdr_t* header, const std::string& chrom) {
        if (!header || chrom.empty()) return -1;
        int tid = sam_hdr_name2tid(header, chrom.c_str());
        if (tid >= 0) return tid;
        std::string alias = Utils::startsWith(chrom, "chr") ? chrom.substr(3) : "chr" + chrom;
        return sam_hdr_name2tid(header, alias.c_str());
    }


    class GenomeJob {
    public:
        bool success;
        std::string refName, path, longestName;
        int longest;
        faidx_t *fai;
        GenomeJob(std::string qRefName, std::string qPath) {
            refName = std::move(qRefName);
            path = std::move(qPath);
            success = false;
            longest = 0;
        }
    };

    bool guessGenomeJob(GenomeJob *j, sam_hdr_t *hdr_ptr) {
        if (hdr_ptr == nullptr) {
            return false;
        }
        j->fai = fai_load(j->path.c_str());
        if (!j->fai) {
            return false;
        }
        for (int tid=0; tid < hdr_ptr->n_targets; tid++) {
            const char *chrom_name = sam_hdr_tid2name(hdr_ptr, tid);
            int bam_length = (int)sam_hdr_tid2len(hdr_ptr, tid);
            if (bam_length > j->longest) {
                j->longestName = chrom_name;
                j->longest = bam_length;
            }
            if (!faidx_has_seq(j->fai, chrom_name) || (bam_length != faidx_seq_len(j->fai, chrom_name))) {
                j->success = false;
                fai_destroy(j->fai);
                j->fai = nullptr;
                return false;
            }
            if (tid > 23) {
                break;
            }
            j->success = true;
        }
        fai_destroy(j->fai);
        j->fai = nullptr;
        return j->success;
    }

    // takes an input bam (inputName) and sets the genome_tag in opts, puts inputName in bam_paths if bam_paths is empty,
    // adds a region if one not provided
    void guessRefGenomeFromBam(std::string &inputName, Themes::IniOptions &opts, std::vector<std::string> &bam_paths, std::vector<Utils::Region> &regions) {

        std::string query_bam;
        if (inputName.empty()) {
            if (bam_paths.empty()) {
                std::cerr << "Error: either a genome tag/file or a bam path must be provided\n";
                return;
            }
            query_bam = bam_paths[0];
        } else {
            query_bam = inputName;
        }
        htsFile* f = sam_open(query_bam.c_str(), "r");
        if (f == nullptr) {
            std::cerr << "Error: could not open " << query_bam << std::endl;
            return;
        }
        sam_hdr_t *hdr_ptr = sam_hdr_read(f);
        if (hdr_ptr == nullptr) {
            std::cerr << "Error: could not read header from " << query_bam << std::endl;
            sam_close(f);
            return;
        }
        int online = 0;
        for (auto & refName : opts.myIni["genomes"]) {
            if (!Utils::isRemote(refName.second)) {
                GenomeJob j = GenomeJob(refName.first, refName.second);
                guessGenomeJob(&j, hdr_ptr);
                if (j.success) {
                    if (bam_paths.empty()) {
                        bam_paths.push_back(query_bam);
                    }
                    inputName = j.refName;
                    if (regions.empty() && j.longest) {
                        std::cerr << j.longestName << std::endl;
                        regions.push_back(Utils::parseRegion(j.longestName));
                    }
                    bam_hdr_destroy(hdr_ptr);
                    sam_close(f);
                    return;
                }
            } else {
                online += 1;
            }
        }
        BS::thread_pool pool;
        std::vector<GenomeJob> jobs;
        std::vector<std::future<bool>> genomeFutures;
        jobs.reserve(online);
        for (auto & refName : opts.myIni["genomes"]) {
            if (Utils::isRemote(refName.second)) {
                jobs.push_back(GenomeJob(refName.first, refName.second));
                genomeFutures.push_back(pool.submit(guessGenomeJob, &jobs.back(), hdr_ptr));
            }
        }
        pool.wait_for_tasks();
        for (auto & j : jobs) {
            if (j.success) {
                if (bam_paths.empty()) {
                    bam_paths.push_back(query_bam);
                }
                inputName = j.refName;
                if (regions.empty() && j.longest) {
                    regions.push_back(Utils::parseRegion(j.longestName));
                }
                bam_hdr_destroy(hdr_ptr);
                sam_close(f);
                return;
            }
        }
        bam_hdr_destroy(hdr_ptr);
        sam_close(f);
        std::cerr << "Error: could not find suitable reference genome in .gw.ini. Try a local file?\n";
    }

    // Removes reads that fail a filter and frees their records. Nothing else references a removed
    // read: changing or clearing the filter makes processBam refetch everything from the file.
    template <typename Keep>
    static void removeReadsAndFree(std::vector<Segs::Align>& readQueue, Keep keep) {
        size_t w = 0;
        for (size_t r = 0; r < readQueue.size(); ++r) {
            if (keep(readQueue[r])) {
                if (w != r) {
                    readQueue[w] = std::move(readQueue[r]);  // slot w holds a freed or moved-from read
                }
                ++w;
            } else {
                bam_destroy1(readQueue[r].delegate);
                readQueue[r].delegate = nullptr;
            }
        }
        readQueue.erase(readQueue.begin() + (std::ptrdiff_t)w, readQueue.end());
    }

    void applyFilters(std::vector<Parse::Parser> &filters, std::vector<Segs::Align>& readQueue, const sam_hdr_t* hdr,
                      int bamIdx, int regionIdx) {
        for (auto &f: filters) {
            if (f.keepsReadFamily()) {
                // Views into the bam records of reads that pass, which are all kept: no string copy per read
                ankerl::unordered_dense::set<std::string_view> keep_qnames;
                keep_qnames.reserve(readQueue.size());
                for (const auto &align : readQueue) {
                    if (f.eval(align, hdr, bamIdx, regionIdx)) {
                        keep_qnames.emplace(bam_get_qname(align.delegate));
                    }
                }
                removeReadsAndFree(readQueue, [&](const Segs::Align &align) {
                    return keep_qnames.find(std::string_view(bam_get_qname(align.delegate))) != keep_qnames.end();
                });
            } else {
                removeReadsAndFree(readQueue, [&](const Segs::Align &align) {
                    return f.eval(align, hdr, bamIdx, regionIdx);
                });
            }
        }
    }

    void applyFilters_noDelete(std::vector<Parse::Parser> &filters, std::vector<Segs::Align>& readQueue, const sam_hdr_t* hdr,
                      int bamIdx, int regionIdx) {
        for (auto &f: filters) {
            if (f.keepsReadFamily()) {
                // Views into the bam records, which outlive the set: no string copy per read
                ankerl::unordered_dense::set<std::string_view> keep_qnames;
                keep_qnames.reserve(readQueue.size());
                for (const auto &align : readQueue) {
                    if (f.eval(align, hdr, bamIdx, regionIdx)) {
                        keep_qnames.emplace(bam_get_qname(align.delegate));
                    }
                }
                for (auto &align : readQueue) {
                    if (keep_qnames.find(std::string_view(bam_get_qname(align.delegate))) == keep_qnames.end()) {
                        align.y = -2;
                    }
                }
            } else {
                for (auto &align: readQueue) {
                    if (!f.eval(align, hdr, bamIdx, regionIdx)) {
                        align.y = -2;
                    }
                }
            }
        }
    }

//    char getRefBaseAtPos(const int sortReadsBy, Utils::Region *region) {
//        if (sortReadsBy != 3) {
//            return '\0';
//        }
//        region->setRefBaseAtPos(); // set lazily
//        return region->refBaseAtPos;
//    }

    void collectReadsAndCoverage(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr,
                                 hts_idx_t *index, int threads, Utils::Region *region,
                                 bool coverage, std::vector<Parse::Parser> &filters, BS::thread_pool &pool,
                                 const int parse_mods_threshold, const bool add_soft_clip_space) {

        bam1_t *src;
        hts_itr_t *iter_q;
        if (!b || !hdr_ptr || !index || region == nullptr || region->end <= region->start) {
            return;
        }

        int tid = bamContigId(hdr_ptr, region->chrom);
        if (tid < 0) {
            std::cerr << "\nError: unknown sequence " << region->chrom << " in collectReadsAndCoverage" << std::endl;
            Notices::report((col.name.empty() ? std::string("An alignment file") : col.name) + " has no " + region->chrom);
            return;
        }
        std::vector<Segs::Align>& readQueue = col.readQueue;
        if (readQueue.capacity() < 4096) readQueue.reserve(4096);
        iter_q = sam_itr_queryi(index, tid, region->start, region->end);
        if (iter_q == nullptr) {
            std::cerr << "\nError: Null iterator when trying to fetch from HTS file in collectReadsAndCoverage " << region->chrom << " " << region->start << " " << region->end << std::endl;
            Notices::report("Could not read " + region->chrom + " of " + (col.name.empty() ? "an alignment file" : col.name));
            return;
//            throw std::runtime_error("");
        }
        col.bufferedStart = region->start;
        col.bufferedEnd = region->end;
        col.bufferedTid = tid;
        readQueue.emplace_back(bam_init1());
//        std::string target = "A00721:542:HWWLLDSX5:4:2150:18936:11584";
//        const char * qname;

        while (sam_itr_next(b, iter_q, readQueue.back().delegate) >= 0) {
            src = readQueue.back().delegate;
            if (src->core.flag & 4 || src->core.n_cigar == 0) continue;
            readQueue.emplace_back(bam_init1());
        }
        // The iterator can fill the scratch record with the first non-overlapping
        // alignment before reporting EOF. It was never accepted by the loop.
        bam_destroy1(readQueue.back().delegate);
        readQueue.pop_back();
        hts_itr_destroy(iter_q);

        Segs::init_parallel(readQueue, threads, pool, parse_mods_threshold, add_soft_clip_space);

        if (!filters.empty()) {
            applyFilters(filters, readQueue, hdr_ptr, col.bamIdx, col.regionIdx);
        }

        if (coverage) {
            for (auto &i : readQueue) {
                Segs::addToCovArray(col.covArr, i, region->start, region->end);
            }
        }
        col.collection_processed = false;
    }

    // Reads the region in batches, drawing each and then letting it go, so a view of any size or
    // depth uses little memory. 'pool' is null to work on this thread only
    static void streamReads(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr, hts_idx_t *index, int threads,
                            Utils::Region *region, bool coverage, std::vector<Parse::Parser> &filters,
                            Themes::IniOptions &opts, SkCanvas *canvas, Themes::Fonts &fonts, BS::thread_pool *pool,
                            std::vector<std::string> &bam_paths, const Drawing::drawContext& ctx) {
        if (!b || !hdr_ptr || !index || !region) return;
        assert (opts.link_op == 0);
        const int tid = bamContigId(hdr_ptr, region->chrom);
        if (tid < 0) {
            std::cerr << "\nError: unknown sequence " << region->chrom << " in " << (col.name.empty() ? "alignment file" : col.name) << std::endl;
            Notices::report((col.name.empty() ? std::string("An alignment file") : col.name) + " has no " + region->chrom);
            return;
        }
        hts_itr_t *iter_q = sam_itr_queryi(index, tid, region->start, region->end);
        if (iter_q == nullptr) {
            std::cerr << "\nError: Null iterator when trying to fetch from HTS file " << region->chrom << " " << region->start << " " << region->end << std::endl;
            Notices::report("Could not read " + region->chrom + " of " + (col.name.empty() ? "an alignment file" : col.name));
            return;
        }
        if (col.levelsStart.empty()) {
            col.levelsStart.resize(col.rowLimit(opts.ylim) + col.vScroll, Segs::EMPTY_LEVEL_START);
            col.levelsEnd.resize(col.rowLimit(opts.ylim) + col.vScroll, Segs::EMPTY_LEVEL_END);
        }
        std::vector<Segs::Align>& readQueue = col.readQueue;
        for (auto &item: readQueue) {
            bam_destroy1(item.delegate);
        }
        readQueue.clear();
        col.introns.clear();

        const size_t batch = pool ? 1500 : 256;
        const int parse_mods_threshold = (opts.parse_mods) ? opts.mods_qual_threshold : 0;
        const bool add_clip_space = opts.soft_clip_threshold > 0;
        const bool draw = col.readH > 0;  // no read rows: only the coverage is wanted
        const bool mismatches = coverage && !col.mmVector.empty();

        // Records are used again for the next batch
        std::vector<bam1_t*> records(batch);
        for (auto &r : records) r = bam_init1();
        readQueue.reserve(batch);
        bool more = true;
        while (more) {
            while (readQueue.size() < batch) {
                bam1_t *src = records[readQueue.size()];
                if (sam_itr_next(b, iter_q, src) < 0) {
                    more = false;
                    break;
                }
                if (src->core.flag & 4 || src->core.n_cigar == 0) continue;
                readQueue.emplace_back(src);
            }
            if (readQueue.empty()) break;
            if (pool) {
                Segs::init_parallel(readQueue, threads, *pool, parse_mods_threshold, add_clip_space);
            } else {
                for (auto &aln : readQueue) Segs::align_init(&aln, parse_mods_threshold, add_clip_space);
            }
            if (!filters.empty()) {
                applyFilters_noDelete(filters, readQueue, hdr_ptr, col.bamIdx, col.regionIdx);
            }
            for (const auto &aln : readQueue) {
                if (aln.y == -2) continue;
                if (coverage) Segs::addToCovArray(col.covArr, aln, region->start, region->end);
                if (col.keepIntrons) Intron::addReadIntrons(aln, region->start, region->end, col.introns);
            }
            if (draw) {
                Segs::findYNoSortForward(readQueue, col.levelsStart, col.levelsEnd, col.vScroll);
                Drawing::drawCollection(opts, col, canvas, fonts, bam_paths, ctx, false);
            }
            if (mismatches) Segs::findMismatches(opts, col);  // of the reads without a row on screen
            readQueue.clear();
        }
        if (draw) Drawing::drawCollectionName(opts, col, canvas, fonts, bam_paths, ctx);
        for (auto &r : records) bam_destroy1(r);
        hts_itr_destroy(iter_q);
    }

    void iterDrawParallel(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr, hts_idx_t *index, int threads,
                          Utils::Region *region, bool coverage, std::vector<Parse::Parser> &filters,
                          Themes::IniOptions &opts, SkCanvas *canvas, Themes::Fonts &fonts, BS::thread_pool &pool,
                          std::vector<std::string> &bam_paths, const Drawing::drawContext& ctx) {
        streamReads(col, b, hdr_ptr, index, threads, region, coverage, filters, opts, canvas, fonts, &pool, bam_paths, ctx);
    }

    void iterDraw(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr,
                  hts_idx_t *index, Utils::Region *region,
                  bool coverage,
                  std::vector<Parse::Parser> &filters, Themes::IniOptions &opts, SkCanvas *canvas,
                  Themes::Fonts &fonts,
                  std::vector<std::string> &bam_paths, const Drawing::drawContext& ctx) {
        streamReads(col, b, hdr_ptr, index, 1, region, coverage, filters, opts, canvas, fonts, nullptr, bam_paths, ctx);
    }


    // Start-sorted queues are not end-sorted: inspect every read, since a long
    // read at the front must not keep expired short reads behind it alive.
    static bool pruneBufferedReads(Segs::ReadCollection& col, int start, int end) {
        auto& reads = col.readQueue;
        size_t kept = 0;
        for (size_t i = 0; i < reads.size(); ++i) {
            auto& a = reads[i];
            // Coverage bounds include the soft clips when they are displayed.
            if (a.cov_end <= start || a.cov_start >= end) {
                bam_destroy1(a.delegate);
                a.delegate = nullptr;
            } else {
                if (kept != i) reads[kept] = std::move(a);
                ++kept;
            }
        }
        bool changed = kept != reads.size();
        reads.erase(reads.begin() + kept, reads.end());
        return changed;
    }

    void trimToRegion(Segs::ReadCollection &col, bool coverage, int snp_threshold) {
        Utils::Region *region = col.region;
        pruneBufferedReads(col, region->start, region->end);
        if (col.bufferedStart >= 0) {
            col.bufferedStart = std::max(col.bufferedStart, region->start);
            col.bufferedEnd = std::min(col.bufferedEnd, region->end);
        }
        if (coverage) {  // re process coverage for all reads
            col.covArr.resize(region->end - region->start + 1);
            std::fill(col.covArr.begin(), col.covArr.end(), 0);
            for (auto &i : col.readQueue) {
                Segs::addToCovArray(col.covArr, i, region->start, region->end);
            }
        }
        if (snp_threshold > region->end - region->start) {
            col.mmVector.resize(region->end - region->start + 1);
            Segs::Mismatches empty_mm{};
            std::fill(col.mmVector.begin(), col.mmVector.end(), empty_mm);
        }
    }

    void refreshLinkedCollection(Segs::ReadCollection &cl, Themes::IniOptions &opts, int *samMaxY, int sortReadsBy) {
        // Match initial alignment parsing, including the current soft-clip setting.
        for (auto& a : cl.readQueue) {
            a.cov_start = (int)a.pos - (opts.soft_clip_threshold > 0 ? a.left_soft_clip : 0);
            a.cov_end = (int)a.reference_end + (opts.soft_clip_threshold > 0 ? a.right_soft_clip : 0);
        }
        cl.levelsStart.clear();
        cl.levelsEnd.clear();
        cl.linked.clear();
        cl.sortLevels.clear();
        cl.resetDrawState();
        for (auto &itm: cl.readQueue) { if (itm.y != -2) itm.y = -1; }
        int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, sortReadsBy);
        *samMaxY = (maxY > *samMaxY || opts.tlen_yscale) ? maxY : *samMaxY;
    }

    void refreshLinked(std::vector<Segs::ReadCollection> &collections, std::vector<Utils::Region> &regions, Themes::IniOptions &opts, int *samMaxY) {
        for (auto &cl : collections) {
            assert (cl.regionIdx < regions.size());
            refreshLinkedCollection(cl, opts, samMaxY, regions[cl.regionIdx].getSortOption());
        }
    }

    void appendReadsAndCoverage(Segs::ReadCollection &col, htsFile *b, sam_hdr_t *hdr_ptr,
                                 hts_idx_t *index, Themes::IniOptions &opts, bool coverage, bool left, int *samMaxY,
                                std::vector<Parse::Parser> &filters, BS::thread_pool &pool, Utils::Region &reg) {
        hts_itr_t *iter_q = nullptr;
        std::vector<Segs::Align>& readQueue = col.readQueue;
        Utils::Region *region = col.region;
        if (!b || !hdr_ptr || !index || !region) return;
        int tid = bamContigId(hdr_ptr, region->chrom);
        if (tid < 0) {
            return;
        }
        // Fetch only newly exposed reference intervals. Queue endpoints cannot
        // serve as fetch cursors: pruning can leave holes between long reads.
        bool known = col.bufferedTid == tid && col.bufferedStart >= 0;
        int oldStart = col.bufferedStart, oldEnd = col.bufferedEnd;
        bool pruned = false;
        if (!known) {
            col.clear();
        } else {
            pruned = pruneBufferedReads(col, region->start, region->end);
        }
        // Clip-only survivors can lie outside the last HTS reference query.
        // Match just that small fringe when it re-enters the reference interval.
        // A multimap preserves distinct records and repeated identical records.
        std::unordered_multimap<hts_pos_t, const bam1_t*> clippedSurvivors;
        if (known) {
            for (const auto& a : readQueue)
                if (!(a.pos < (uint32_t)oldEnd && a.reference_end > (uint32_t)oldStart))
                    clippedSurvivors.emplace(a.delegate->core.pos, a.delegate);
        }
        auto retainedClip = [&](const bam1_t* record) {
            auto range = clippedSurvivors.equal_range(record->core.pos);
            for (auto it = range.first; it != range.second; ++it) {
                const auto* saved = it->second;
                const auto& a = saved->core;
                const auto& b = record->core;
                if (a.tid == b.tid && a.flag == b.flag && a.qual == b.qual &&
                    a.n_cigar == b.n_cigar && a.l_qseq == b.l_qseq && a.mtid == b.mtid &&
                    a.mpos == b.mpos && a.isize == b.isize && saved->l_data == record->l_data &&
                    std::memcmp(saved->data, record->data, record->l_data) == 0) {
                    clippedSurvivors.erase(it);
                    return true;
                }
            }
            return false;
        };
        std::vector<Segs::Align> newReads;
        auto fetch = [&](int begin, int end) {
            if (begin >= end) return true;
            iter_q = sam_itr_queryi(index, tid, begin, end);
            if (!iter_q) return false;
            bam1_t* record = bam_init1();
            int status;
            while ((status = sam_itr_next(b, iter_q, record)) >= 0) {
                if (record->core.flag & 4 || record->core.n_cigar == 0) continue;
                // Overlapping records were fetched in the previous interval and
                // retained by pruning. This also preserves distinct equal-start reads.
                if (known && record->core.pos < oldEnd && bam_endpos(record) > oldStart) continue;
                if (!clippedSurvivors.empty() && retainedClip(record)) continue;
                newReads.emplace_back(record);
                record = bam_init1();
            }
            bam_destroy1(record);
            hts_itr_destroy(iter_q);
            iter_q = nullptr;
            return status == -1;
        };
        bool fetched;
        if (!known) {
            fetched = fetch(region->start, region->end);
        } else {
            fetched = fetch(region->start, std::min(region->end, oldStart));
            fetched = fetch(std::max(region->start, oldEnd), region->end) && fetched;
        }
        if (fetched) {
            col.bufferedStart = region->start;
            col.bufferedEnd = region->end;
            col.bufferedTid = tid;
        } else {
            // A failed query must not make the next pan treat a missing interval as cached.
            col.bufferedStart = col.bufferedEnd = col.bufferedTid = -1;
        }
        bool added = !newReads.empty();
        bool prepend = known && added && (region->start < oldStart ||
            (!readQueue.empty() && newReads.front().delegate->core.pos <= readQueue.back().delegate->core.pos));
        if (added) {
            Segs::init_parallel(newReads, opts.threads, pool, opts.parse_mods ? opts.mods_qual_threshold : 0,
                                opts.soft_clip_threshold > 0);
            if (!filters.empty()) applyFilters(filters, newReads, hdr_ptr, col.bamIdx, col.regionIdx);
        }
        if (prepend) {
            // Left and right extensions can occur together on zoom-out. Merge by
            // start position without deep-copying BAM records or existing reads.
            auto middle = newReads.size();
            newReads.reserve(newReads.size() + readQueue.size());
            std::move(readQueue.begin(), readQueue.end(), std::back_inserter(newReads));
            std::inplace_merge(newReads.begin(), newReads.begin() + middle, newReads.end(),
                [](const Segs::Align& a, const Segs::Align& b) { return a.pos < b.pos; });
            readQueue.swap(newReads);
        } else {
            readQueue.reserve(readQueue.size() + newReads.size());
            std::move(newReads.begin(), newReads.end(), std::back_inserter(readQueue));
        }
        if (!known || opts.tlen_yscale) {
            int sortState = Segs::getSortCodes(col, hdr_ptr, opts, pool, region);
            refreshLinkedCollection(col, opts, samMaxY, sortState);
        } else if (opts.link_op != 0) {
            // Linked pairs keep their rows too; only groups that are new or grew are placed
            if (pruned || added) {
                int sortState = Segs::getSortCodes(col, hdr_ptr, opts, pool, region);
                const int64_t leftBefore = region->start < oldStart ? oldStart : -1;
                *samMaxY = std::max(*samMaxY, Segs::placeUnassignedLinked(col, opts, sortState, opts.link_op, leftBefore));
            }
        } else if (pruned || added) {
            int sortState = Segs::getSortCodes(col, hdr_ptr, opts, pool, region);
            const int64_t leftBefore = known && region->start < oldStart ? oldStart : -1;
            *samMaxY = std::max(*samMaxY, Segs::placeUnassignedReads(col, opts, sortState, leftBefore));
        }
        if (coverage) {  // re process coverage for all reads
            col.covArr.resize(region->end - region->start + 1);
            std::fill(col.covArr.begin(), col.covArr.end(), 0);
            for (auto &i : readQueue) {
                Segs::addToCovArray(col.covArr, i, region->start, region->end);
            }
        }
        if (opts.snp_threshold > region->end - region->start) {
            col.mmVector.resize(region->end - region->start + 1);
            Segs::Mismatches empty_mm{};
            std::fill(col.mmVector.begin(), col.mmVector.end(), empty_mm);
        } else {
            col.mmVector.clear();
        }
        col.collection_processed = false;
        hts_itr_destroy(iter_q);
    }

    VCFfile::VCFfile() {
        label_to_parse = nullptr;
        cacheStdin = false;
        fp = nullptr;
        hdr = nullptr;
        idx_v = nullptr;
        idx_t = nullptr;
        v = nullptr;
    }

    VCFfile::~VCFfile() {
        // Using these cause memory freeing issues?
//        if (fp && !path.empty()) {
//            vcf_close(fp);
//            bcf_destroy(v);
//        }
//        if (!lines.empty()) {
//            for (auto &v: lines) {
//                bcf_destroy1(v);
//            }
//        }
    }

    void VCFfile::open(const std::string &f) {
        done = false;
        path = f;
        kind = VCF_NOI;
        fp = nullptr;
        hdr = nullptr;
        idx_v = nullptr;
        idx_t = nullptr;
        v = nullptr;

        htsFile *fp_ = nullptr;
        bcf_hdr_t *hdr_ = nullptr;
        hts_idx_t *idx_v_ = nullptr;
        tbx_t *idx_t_ = nullptr;
        bcf1_t *v_ = nullptr;

        if (Utils::endsWith(Online::typedName(path), ".vcf")) {
            kind = VCF_NOI;
        } else if (cacheStdin) {
            kind = STDIN;
        } else if (Utils::endsWith(Online::typedName(path), ".bcf")) {
            kind = BCF_IDX;
            idx_v_ = bcf_index_load2(path.c_str(), Online::indexPath(path));
            if (!idx_v_) {
                throw std::runtime_error("Error: " + Index::whyNone(path));
            }
        } else {
            kind = VCF_IDX;
            idx_t_ = tbx_index_load2(path.c_str(), Online::indexPath(path));
            if (!idx_t_) {
                throw std::runtime_error("Error: " + Index::whyNone(path));
            }
        }

        fp_ = bcf_open(f.c_str(), "r");
        if (!fp_) {
            if (idx_v_) hts_idx_destroy(idx_v_);
            if (idx_t_) tbx_destroy(idx_t_);
            throw std::runtime_error("Error: could not open " + path);
        }
        hdr_ = bcf_hdr_read(fp_);
        if (!hdr_) {
            bcf_close(fp_);
            if (idx_v_) hts_idx_destroy(idx_v_);
            if (idx_t_) tbx_destroy(idx_t_);
            throw std::runtime_error("Error: could not open header of " + path);
        }
        v_ = bcf_init1();
        if (!v_) {
            bcf_hdr_destroy(hdr_);
            bcf_close(fp_);
            if (idx_v_) hts_idx_destroy(idx_v_);
            if (idx_t_) tbx_destroy(idx_t_);
            throw std::runtime_error("Error: could not allocate VCF record");
        }

        std::string l2p;
        if (label_to_parse != nullptr) {
            l2p = label_to_parse;
        }
        v_->max_unpack = BCF_UN_INFO;
        const int nSamples = bcf_hdr_nsamples(hdr_);
        if (cacheStdin || (nSamples > 0 && nSamples <= maxGenotypeSamples)) {
            v_->max_unpack = BCF_UN_ALL;  // FORMAT fields too, for genotypeString()
        }
        if (l2p.empty()) {
            parse = -1;
        } else if (l2p.rfind("info.", 0) == 0) {
            parse = 7;
            info_field_type = -1;
            tag = l2p.substr(5, l2p.size() - 5);
            bcf_idpair_t *id = hdr_->id[0];
            for (int i=0; i< hdr_->n[0]; ++i) {
                std::string key = id->key;
                if (key == tag) {
                    // this gives the info field type?! ouff
                    info_field_type = id->val->info[BCF_HL_INFO] >>4 & 0xf;
                    break;
                }
                ++id;
            }
            if (info_field_type == -1) {
                bcf_destroy1(v_);
                bcf_hdr_destroy(hdr_);
                bcf_close(fp_);
                if (idx_v_) hts_idx_destroy(idx_v_);
                if (idx_t_) tbx_destroy(idx_t_);
                throw std::runtime_error("Error: could not find --parse-label in info");
            }
        } else if (l2p == "bd" || l2p == "BD" || l2p == "format.BD" || l2p == "FORMAT.BD") {
            parse = 8;  // GA4GH benchmark decision (hap.py, Aardvark, vcfeval --output-mode ga4gh)
            v_->max_unpack = BCF_UN_ALL;
        } else if (l2p.find("filter") != std::string::npos) {
            parse = 6;
        } else if (l2p.find("qual") != std::string::npos) {
            parse = 5;
        } else if (l2p.find("id") != std::string::npos) {
            parse = 2;
        } else {
            bcf_destroy1(v_);
            bcf_hdr_destroy(hdr_);
            bcf_close(fp_);
            if (idx_v_) hts_idx_destroy(idx_v_);
            if (idx_t_) tbx_destroy(idx_t_);
            throw std::runtime_error("Error: --label-to-parse was not understood, accepted fields are 'id / qual / filter / info.$NAME / bd'");
        }

        conditions.clear();
        try {
            for (const auto &expr : filters) {
                auto c = parseVcfConditions(expr, hdr_);
                conditions.insert(conditions.end(), c.begin(), c.end());
            }
        } catch (...) {
            bcf_destroy1(v_);
            bcf_hdr_destroy(hdr_);
            bcf_close(fp_);
            if (idx_v_) hts_idx_destroy(idx_v_);
            if (idx_t_) tbx_destroy(idx_t_);
            throw;
        }
        for (const auto &c : conditions) {
            if (c.field == VcfCondition::FORMAT) v_->max_unpack = BCF_UN_ALL;
        }

        fp = fp_;
        hdr = hdr_;
        idx_v = idx_v_;
        idx_t = idx_t_;
        v = v_;
        samples_loaded = false;
    }

    std::vector<VcfCondition> parseVcfConditions(const std::string &expr, const bcf_hdr_t *hdr) {
        std::vector<VcfCondition> out;
        std::string all = expr;
        for (size_t p; (p = all.find("&&")) != std::string::npos;) all.replace(p, 2, ";");
        for (std::string part : Utils::split(all, ';')) {
            Utils::trim(part);
            if (part.empty()) continue;
            VcfCondition c;
            c.text = part;
            // the first operator, longest spelling first
            static const std::pair<const char*, VcfCondition::Op> ops[] = {
                {"!=", VcfCondition::NE}, {">=", VcfCondition::GE}, {"<=", VcfCondition::LE},
                {"==", VcfCondition::EQ}, {"=", VcfCondition::EQ}, {">", VcfCondition::GT}, {"<", VcfCondition::LT}};
            size_t at = std::string::npos, len = 0;
            for (const auto &o : ops) {
                const size_t p = part.find(o.first);
                if (p != std::string::npos && (p < at || (p == at && std::strlen(o.first) > len))) {
                    at = p; len = std::strlen(o.first); c.op = o.second;
                }
            }
            if (at == std::string::npos || at == 0) {
                throw std::runtime_error("--vcf-filter '" + part + "' needs FIELD, an operator (= != > >= < <=) and a value, e.g. 'BD=FP,FN'");
            }
            std::string key = part.substr(0, at), value = part.substr(at + len);
            Utils::trim(key);
            Utils::trim(value);
            if (value.empty()) throw std::runtime_error("--vcf-filter '" + part + "' has no value");
            for (auto &x : Utils::split(value, ',')) {
                Utils::trim(x);
                if (!x.empty()) c.values.push_back(x);
            }
            std::string upper = key;
            std::transform(upper.begin(), upper.end(), upper.begin(), [](unsigned char ch) { return (char) std::toupper(ch); });
            auto has = [&](int type, const std::string &tag) {
                return bcf_hdr_idinfo_exists(hdr, type, bcf_hdr_id2int(hdr, BCF_DT_ID, tag.c_str()));
            };
            if (upper == "CHROM") c.field = VcfCondition::CHROM;
            else if (upper == "ID") c.field = VcfCondition::ID;
            else if (upper == "QUAL") c.field = VcfCondition::QUAL;
            else if (upper == "FILTER") c.field = VcfCondition::FILTER;
            else if (upper == "TYPE") c.field = VcfCondition::TYPE;
            else if (upper.rfind("INFO.", 0) == 0 || upper.rfind("INFO/", 0) == 0) { c.field = VcfCondition::INFO; c.key = key.substr(5); }
            else if (upper.rfind("FORMAT.", 0) == 0 || upper.rfind("FORMAT/", 0) == 0) { c.field = VcfCondition::FORMAT; c.key = key.substr(7); }
            else if (has(BCF_HL_INFO, key)) { c.field = VcfCondition::INFO; c.key = key; }
            else if (has(BCF_HL_FMT, key)) { c.field = VcfCondition::FORMAT; c.key = key; }
            else throw std::runtime_error("--vcf-filter '" + part + "': " + key + " is not an INFO or FORMAT field of this file");
            if (c.field == VcfCondition::INFO && !has(BCF_HL_INFO, c.key))
                throw std::runtime_error("--vcf-filter '" + part + "': the file has no INFO field " + c.key);
            if (c.field == VcfCondition::FORMAT && !has(BCF_HL_FMT, c.key))
                throw std::runtime_error("--vcf-filter '" + part + "': the file has no FORMAT field " + c.key);
            if (c.op != VcfCondition::EQ && c.op != VcfCondition::NE) {
                try { c.number = std::stod(c.values.front()); }
                catch (...) { throw std::runtime_error("--vcf-filter '" + part + "': " + c.values.front() + " is not a number"); }
            }
            out.push_back(c);
        }
        return out;
    }

    // The record's values for one condition, as text; missing values are left out
    static void vcfConditionValues(const VcfCondition &c, bcf_hdr_t *hdr, bcf1_t *v, std::vector<std::string> &out) {
        out.clear();
        auto num = [&](double d) {
            char buf[48];
            std::snprintf(buf, sizeof(buf), "%.10g", d);
            out.emplace_back(buf);
        };
        switch (c.field) {
            case VcfCondition::CHROM: out.emplace_back(bcf_hdr_id2name(hdr, v->rid)); return;
            case VcfCondition::ID: out.emplace_back(v->d.id ? v->d.id : "."); return;
            case VcfCondition::QUAL: if (!bcf_float_is_missing(v->qual)) num(v->qual); return;
            case VcfCondition::TYPE: {
                const int t = bcf_get_variant_types(v);
                if (t == VCF_REF) out.emplace_back("REF");
                if (t & VCF_SNP) out.emplace_back("SNP");
                if (t & VCF_INDEL) out.emplace_back("INDEL");
                if (t & VCF_MNP) out.emplace_back("MNP");
                if (t & VCF_BND) out.emplace_back("BND");
                if (t & VCF_OVERLAP) out.emplace_back("OVERLAP");
                if (t & VCF_OTHER) out.emplace_back("OTHER");
                return;
            }
            case VcfCondition::FILTER: {
                if (v->d.n_flt == 0) { out.emplace_back("PASS"); return; }
                for (int i = 0; i < v->d.n_flt; ++i) out.emplace_back(bcf_hdr_int2id(hdr, BCF_DT_ID, v->d.flt[i]));
                return;
            }
            case VcfCondition::INFO: {
                const int id = bcf_hdr_id2int(hdr, BCF_DT_ID, c.key.c_str());
                const int type = bcf_hdr_id2type(hdr, BCF_HL_INFO, id);
                if (type == BCF_HT_FLAG) {
                    out.emplace_back(bcf_get_info_flag(hdr, v, c.key.c_str(), nullptr, nullptr) == 1 ? "1" : "0");
                } else if (type == BCF_HT_STR) {
                    char *s = nullptr; int n = 0;
                    if (bcf_get_info_string(hdr, v, c.key.c_str(), &s, &n) > 0) {
                        for (auto &x : Utils::split(std::string(s), ',')) out.push_back(x);
                    }
                    free(s);
                } else if (type == BCF_HT_INT) {
                    int32_t *a = nullptr; int n = 0;
                    const int k = bcf_get_info_int32(hdr, v, c.key.c_str(), &a, &n);
                    for (int i = 0; i < k; ++i) if (a[i] != bcf_int32_missing && a[i] != bcf_int32_vector_end) num(a[i]);
                    free(a);
                } else if (type == BCF_HT_REAL) {
                    float *a = nullptr; int n = 0;
                    const int k = bcf_get_info_float(hdr, v, c.key.c_str(), &a, &n);
                    for (int i = 0; i < k; ++i) if (!bcf_float_is_missing(a[i]) && !bcf_float_is_vector_end(a[i])) num(a[i]);
                    free(a);
                }
                return;
            }
            case VcfCondition::FORMAT: {
                const int id = bcf_hdr_id2int(hdr, BCF_DT_ID, c.key.c_str());
                const int type = bcf_hdr_id2type(hdr, BCF_HL_FMT, id);
                if (type == BCF_HT_STR) {
                    char **s = nullptr; int n = 0;
                    // returns a byte count; there is one string per sample
                    const int k = bcf_get_format_string(hdr, v, c.key.c_str(), &s, &n) > 0 ? bcf_hdr_nsamples(hdr) : 0;
                    for (int i = 0; i < k; ++i) {
                        if (s[i] && *s[i] && std::strcmp(s[i], ".") != 0) out.emplace_back(s[i]);
                    }
                    if (s) { free(s[0]); free(s); }
                } else if (type == BCF_HT_INT) {
                    int32_t *a = nullptr; int n = 0;
                    const int k = bcf_get_format_int32(hdr, v, c.key.c_str(), &a, &n);
                    for (int i = 0; i < k; ++i) if (a[i] != bcf_int32_missing && a[i] != bcf_int32_vector_end) num(a[i]);
                    free(a);
                } else if (type == BCF_HT_REAL) {
                    float *a = nullptr; int n = 0;
                    const int k = bcf_get_format_float(hdr, v, c.key.c_str(), &a, &n);
                    for (int i = 0; i < k; ++i) if (!bcf_float_is_missing(a[i]) && !bcf_float_is_vector_end(a[i])) num(a[i]);
                    free(a);
                }
                return;
            }
        }
    }

    bool vcfRecordPasses(const std::vector<VcfCondition> &conds, bcf_hdr_t *hdr, bcf1_t *v) {
        if (conds.empty()) return true;
        bcf_unpack(v, BCF_UN_INFO);  // ID, FILTER and INFO; FORMAT is unpacked when read
        std::vector<std::string> vals;
        for (const auto &c : conds) {
            vcfConditionValues(c, hdr, v, vals);
            bool ok = false;
            if (c.op == VcfCondition::EQ || c.op == VcfCondition::NE) {
                bool any = false;
                for (const auto &x : vals) {
                    for (const auto &want : c.values) {
                        if (x == want) { any = true; break; }
                        // 30 matches 30.0: compare as numbers when both are numbers
                        char *e1 = nullptr, *e2 = nullptr;
                        const double a = std::strtod(x.c_str(), &e1), b = std::strtod(want.c_str(), &e2);
                        if (e1 && *e1 == '\0' && e2 && *e2 == '\0' && !x.empty() && a == b) { any = true; break; }
                    }
                    if (any) break;
                }
                ok = c.op == VcfCondition::EQ ? any : !any;
            } else {
                for (const auto &x : vals) {
                    char *e = nullptr;
                    const double a = std::strtod(x.c_str(), &e);
                    if (!e || *e != '\0' || x.empty()) continue;
                    switch (c.op) {
                        case VcfCondition::GT: ok = a > c.number; break;
                        case VcfCondition::GE: ok = a >= c.number; break;
                        case VcfCondition::LT: ok = a < c.number; break;
                        case VcfCondition::LE: ok = a <= c.number; break;
                        default: break;
                    }
                    if (ok) break;
                }
            }
            if (!ok) return false;
        }
        return true;
    }

    void VCFfile::next() {

        int res;
        while (true) {  // records failing '--vcf-filter' are skipped
            res = bcf_read(fp, hdr, v);
            if (res < -1) {
                std::cerr << "Error: reading vcf resulted in error code " << res << std::endl;
                throw std::runtime_error("");
            }
            if (res == -1 || vcfRecordPasses(conditions, hdr, v)) break;
        }
        if (res == -1) {
            done = true;  // v holds no record: leave the fields as they were
            return;
        }
        if (cacheStdin) {
            lines.push_back(bcf_dup(v));
        }
        bcf_unpack(v, BCF_UN_INFO);

        start = v->pos;
        stop = vcfReferenceEnd(hdr, v);
        chrom = bcf_hdr_id2name(hdr, v->rid);
        rid = v->d.id;
        alleles = vcfAlleles(v);

        char *strmem = nullptr;
        int *intmem = nullptr;
        int mem = 0;
        int imem = 0;
        bcf_info_t *info_field;

        vartype = vcfTypeName(v, "REF");
        chrom2 = chrom;
        if (vartype == "BND") {
            for (int i = 1; i < v->n_allele; ++i) {
                if (vcfBreakendMate(v->d.allele[i], chrom2, stop)) break;
            }
        } else if (vartype == "REF" || vartype == "OTHER") {
            // Where the other side of the variant is, when the caller says so
            if (bcf_get_info_string(hdr, v, "CHR2", &strmem, &mem) > 0 && strmem && *strmem && std::strcmp(strmem, ".") != 0) {
                chrom2 = strmem;
            }
            if (!vcfIsInsertion(hdr, v) && bcf_get_info_int32(hdr, v, "CHR2_POS", &intmem, &imem) > 0 && *intmem >= 0) {
                stop = *intmem;
            }
        }

        info_field = bcf_get_info(hdr, v, "SVTYPE");  // try and find chrom2 in info
        char *svtmem = nullptr;
        if (info_field != nullptr) {
            mem = 0;
            int resc = bcf_get_info_string(hdr, v, "SVTYPE", &svtmem,&mem);
            if (resc < 0) {
            } else {
                vartype = svtmem;
            }
        }

        label = "";
        char *strmem2 = nullptr;
        int resw = -1;
        int mem2 = 0;
        int32_t *ires = nullptr;
        float *fres = nullptr;
        switch (parse) {
            case -1:
                label = ""; break;
            case 2:
                label = rid; break;
            case 5:
                label = std::to_string(v->qual); break;
            case 6:  // parse filter field
                if (v->d.n_flt == 0) {
                    label = "PASS";
                } else {
                    for (int i = 0; i < v->d.n_flt; ++i) {
                        if (i) label += ';';
                        label += bcf_hdr_int2id(hdr, BCF_DT_ID, v->d.flt[i]);
                    }
                }
                break;
            case 7:
                // A record without the tag keeps an empty label
                switch (info_field_type) {
                    case BCF_HT_INT:
                        resw = bcf_get_info_int32(hdr,v,tag.c_str(),&ires,&mem2);
                        if (resw > 0 && *ires != bcf_int32_missing) label = std::to_string(*ires);
                        break;
                    case BCF_HT_REAL:
                        resw = bcf_get_info_float(hdr,v,tag.c_str(),&fres,&mem2);
                        if (resw > 0 && !bcf_float_is_missing(*fres)) label = std::to_string(*fres);
                        break;
                    case BCF_HT_FLAG:
                        resw = bcf_get_info_flag(hdr,v,tag.c_str(),nullptr,nullptr);
                        if (resw == 1) label = tag;
                        break;
                    default:
                        resw = bcf_get_info_string(hdr,v,tag.c_str(),&strmem2,&mem2);
                        if (resw > 0 && strmem2) label = strmem2;
                        break;
                }
                if (resw == -1) {
                    throw std::runtime_error("could not parse tag " + tag + " from the INFO field: it is not in the header");
                }
                break;
            case 8: {  // the record's benchmark decision across the TRUTH and QUERY samples: FN or FP over TP
                bcf_unpack(v, BCF_UN_ALL);
                char **bd = nullptr;
                int nbd = 0;
                // returns a byte count; there is one string per sample
                const int n = bcf_get_format_string(hdr, v, "BD", &bd, &nbd) > 0 ? bcf_hdr_nsamples(hdr) : 0;
                bool fn = false, fp = false, tp = false;
                std::string other;
                for (int i = 0; i < n; ++i) {
                    const std::string d = bd[i] ? bd[i] : "";
                    if (d == "FN") fn = true;
                    else if (d == "FP") fp = true;
                    else if (d == "TP") tp = true;
                    else if (other.empty() && !d.empty() && d != ".") other = d;
                }
                label = fn && fp ? "FP" : fn ? "FN" : fp ? "FP" : tp ? "TP" : other;
                if (bd) {
                    free(bd[0]);
                    free(bd);
                }
                break;
            }
        }
        free(strmem);
        free(intmem);
        free(svtmem);
        free(strmem2);
        free(ires);
        free(fres);
        if (seenLabels != nullptr && !seenLabels->contains(label)) {
            seenLabels->insert(label);
        }
    }

	void VCFfile::printTargetRecord(const Utils::Label &want) {
        if (kind == BCF_IDX) {
            // A details lookup must not seek the sequential reader used by list prefetch.
            htsFile* detailFile = bcf_open(path.c_str(), "r");
            if (!detailFile) return;
            bcf_hdr_t* detailHeader = bcf_hdr_read(detailFile);
            if (detailHeader) {
                print_BCF_IDX(idx_v, detailHeader, want, detailFile, variantString);
                bcf_hdr_destroy(detailHeader);
            }
            bcf_close(detailFile);
        } else if (kind == VCF_NOI) {
            print_VCF_NOI(path, want, variantString);
        } else if (kind == VCF_IDX) {
            print_VCF_IDX(path, want, variantString);
        } else if (kind == STDIN || cacheStdin) {
            for (auto &it : lines) {
                if (!vcfRecordIs(hdr, it, want)) continue;
                kstring_t kstr = {0,0,0};
                bcf_unpack(it, BCF_UN_ALL);
                vcf_format(hdr, it, &kstr);
                variantString = kstr.s;
                free(kstr.s);
                break;
            }
        }
    }

    // Per-sample GT text, "0/1,./.,1|1"; empty when the file has no samples or more than maxSamples
    static std::string vcfGenotypeString(bcf_hdr_t *hdr, bcf1_t *v, int maxSamples) {
        std::string out;
        const int n = bcf_hdr_nsamples(hdr);
        if (n <= 0 || n > maxSamples) return out;
        int32_t *gt = nullptr;
        int allocated = 0;
        const int total = bcf_get_genotypes(hdr, v, &gt, &allocated);
        if (total >= n) {
            const int ploidy = total / n;
            for (int i = 0; i < n; ++i) {
                if (i) out += ',';
                const size_t before = out.size();
                for (int j = 0; j < ploidy; ++j) {
                    const int32_t a = gt[i * ploidy + j];
                    if (a == bcf_int32_vector_end) break;
                    if (j) out += bcf_gt_is_phased(a) ? '|' : '/';
                    if (bcf_gt_is_missing(a)) out += '.';
                    else out += std::to_string(bcf_gt_allele(a));
                }
                if (out.size() == before) out += '.';
            }
        }
        free(gt);
        return out;
    }

    std::string VCFfile::genotypeString(int maxSamples) {
        return vcfGenotypeString(hdr, v, maxSamples);
    }

    // Keep FORMAT fields for files with few enough samples to show their genotypes
    static void keepTrackGenotypes(GwTrack &trk) {
        trk.sampleNames.clear();
        const int n = bcf_hdr_nsamples(trk.hdr);
        if (n > 0 && n <= VCFfile::maxGenotypeSamples) {
            trk.sampleNames.assign(trk.hdr->samples, trk.hdr->samples + n);
            trk.v->max_unpack = BCF_UN_ALL;
        } else {
            trk.v->max_unpack = BCF_UN_INFO;
        }
    }

	void VCFfile::get_samples() {
		if (!samples_loaded) {
			char ** tmpArr = hdr->samples;
			std::vector<std::string> tmp_sample_names(tmpArr, tmpArr + bcf_hdr_nsamples(hdr));
			sample_names = tmp_sample_names;
			samples_loaded = true;
		}
	}

    void print_BCF_IDX(hts_idx_t *idx_v, bcf_hdr_t *hdr, const Utils::Label &want, htsFile *fp, std::string &variantString) {
        bcf1_t *tv = bcf_init1();
        hts_itr_t *iter_q = bcf_itr_queryi(idx_v, bcf_hdr_name2id(hdr, want.chrom.c_str()), want.pos, want.pos + 1);
        while (iter_q) {
            const int res = bcf_itr_next(fp, iter_q, tv);
            if (res < -1) std::cerr << "Error: iterating bcf file returned " << res << std::endl;
            if (res < 0) break;
            if (!vcfRecordIs(hdr, tv, want)) continue;
            kstring_t kstr = {0,0,0};
            vcf_format1(hdr, tv, &kstr);
            variantString = kstr.s;
            free(kstr.s);
            break;
        }
        if (iter_q) hts_itr_destroy(iter_q);
        bcf_destroy1(tv);
    }

    void print_VCF_NOI(std::string &path, const Utils::Label &want, std::string &variantString) {
        htsFile *_fp = bcf_open(path.c_str(), "r");
        bcf_hdr_t *_hdr = _fp ? bcf_hdr_read(_fp) : nullptr;
        if (!_hdr) {
            if (_fp) bcf_close(_fp);
            return;
        }
        bcf1_t *tv = bcf_init1();
        while (bcf_read(_fp, _hdr, tv) == 0) {
            if (!vcfRecordIs(_hdr, tv, want)) continue;
            kstring_t kstr = {0,0,0};
            vcf_format1(_hdr, tv, &kstr);
            variantString = kstr.s;
            free(kstr.s);
            break;
        }
        bcf_destroy1(tv);
        bcf_hdr_destroy(_hdr);
        bcf_close(_fp);
    }

    void print_VCF_IDX(std::string &path, const Utils::Label &want, std::string &variantString) {
        htsFile *_fp = bcf_open(path.c_str(), "r");
        bcf_hdr_t *_hdr = _fp ? bcf_hdr_read(_fp) : nullptr;
        tbx_t *_idx_t = _hdr ? tbx_index_load2(path.c_str(), Online::indexPath(path)) : nullptr;
        if (_idx_t) {
            kstring_t kstr = {0,0,0};
            bcf1_t *tv = bcf_init1();
            hts_itr_t *_iter_q = tbx_itr_queryi(_idx_t, tbx_name2id(_idx_t, want.chrom.c_str()), want.pos, want.pos + 1);
            while (_iter_q) {
                const int res = tbx_itr_next(_fp, _idx_t, _iter_q, &kstr);
                if (res < -1) std::cerr << "Error: iterating vcf file returned " << res << std::endl;
                if (res < 0) break;
                std::string l = kstr.s;  // vcf_parse writes into its buffer
                if (vcf_parse(&kstr, _hdr, tv) < 0) continue;
                if (vcfRecordIs(_hdr, tv, want)) {
                    variantString = l;
                    break;
                }
            }
            if (_iter_q) hts_itr_destroy(_iter_q);
            bcf_destroy1(tv);
            free(kstr.s);
            tbx_destroy(_idx_t);
        }
        if (_hdr) bcf_hdr_destroy(_hdr);
        if (_fp) bcf_close(_fp);
    }

	void print_BED_IDX(std::string &path, std::string &chrom, int pos, std::string &variantString) {
		kstring_t kstr = {0,0,0};
		htsFile *fp = hts_open(path.c_str(), "r");
		tbx_t * idx_t = fp ? tbx_index_load2(path.c_str(), Online::indexPath(path)) : nullptr;
		if (!idx_t) {
			std::cerr << "\nError: could not open " << path << " or its index" << std::endl;
			if (fp) hts_close(fp);
			return;
		}
		int tid = tbx_name2id(idx_t, chrom.c_str());
		hts_itr_t *iter_q = tbx_itr_queryi(idx_t, tid, pos, pos + 1);
		if (iter_q == nullptr) {
			std::cerr << "\nError: Null iterator when trying to fetch from indexed bed file in print "
			          << chrom
			          << " " << pos << std::endl;
			tbx_destroy(idx_t);
			hts_close(fp);
			return;
		}
		int res = tbx_itr_next(fp, idx_t, iter_q, &kstr);
        if (res >= 0) {
            variantString = kstr.s;
        } else if (res < -1) {
            std::cerr << "Error: iterating vcf file returned " << res << std::endl;
        }
        
        hts_itr_destroy(iter_q);
        tbx_destroy(idx_t);
        hts_close(fp);
        if (kstr.s) free(kstr.s);
	}

	void print_cached(std::vector<Utils::TrackBlock> &vals, std::string &chrom, int pos, bool flat, std::string &variantString) {
		auto vals_end = vals.end();
		std::vector<Utils::TrackBlock>::iterator iter_blk;
		if (flat) {
			iter_blk = vals.begin();
		} else {
			iter_blk = std::lower_bound(vals.begin(), vals.end(), pos,
			                            [](Utils::TrackBlock &a, int x)-> bool { return a.start < x;});
			if (iter_blk != vals.begin()) {
				--iter_blk;
			}
		}
		while (true) {
			if (iter_blk == vals_end) {
				break;
			}
			if (flat && iter_blk->chrom == chrom) {
				if (iter_blk->start <= pos && iter_blk->end > pos) {
					variantString = iter_blk->line;
				} else if (iter_blk->start > pos) {
					break;
				}
			} else {
				if (iter_blk->start <= pos && iter_blk->end > pos) {
					variantString = iter_blk->line;
				} else if (iter_blk->start > pos) {
					break;
				}
			}
			iter_blk++;
		}
	}


    struct TrackHandles {
        htsFile *fp{nullptr};
        tbx_t *idx_t{nullptr};
        hts_idx_t *idx_v{nullptr};
        bcf_hdr_t *hdr{nullptr};
        bcf1_t *v{nullptr};
        hts_itr_t *itr{nullptr};
        bigWigFile_t *bw{nullptr};
        std::string url;  // the address libBigWig reads (it keeps a pointer to it): gs:// and s3:// as https
        bwOverlappingIntervals_t *signal{nullptr};
        bbOverlappingEntries_t *entries{nullptr};

        TrackHandles() = default;
        TrackHandles(const TrackHandles&) = delete;
        TrackHandles& operator=(const TrackHandles&) = delete;
        ~TrackHandles() {
            if (itr) hts_itr_destroy(itr);
            if (signal) bwDestroyOverlappingIntervals(signal);
            if (entries) bbDestroyOverlappingEntries(entries);
            if (v) bcf_destroy1(v);
            if (idx_t) tbx_destroy(idx_t);
            if (idx_v) hts_idx_destroy(idx_v);
            if (hdr) bcf_hdr_destroy(hdr);
            if (fp) hts_close(fp);
            if (bw) bwClose(bw);
        }
    };

    GwTrack::~GwTrack() = default;

    void GwTrack::close() {
        handles.reset();
        fp = nullptr;
        idx_t = nullptr;
        idx_v = nullptr;
        hdr = nullptr;
        v = nullptr;
        iter_q = nullptr;
        bigWig_fp = nullptr;
        bigWig_intervals = nullptr;
        bigBed_entries = nullptr;
        signalIndexed = false;
        fpu.reset();
        done = true;
    }

    // Replaces the iterator over the previous region
    void GwTrack::setIterator(hts_itr_t *it) {
        if (handles) {
            if (handles->itr) hts_itr_destroy(handles->itr);
            handles->itr = it;
        }
        iter_q = it;
    }

    // Files name chromosomes with or without 'chr'. Gives the name for which has(name) is true, or
    // 'chrom' itself when there is none
    template<typename F>
    static std::string nameInFile(const std::string &chrom, F has) {
        if (chrom.empty() || has(chrom)) return chrom;
        const std::string alias = Utils::startsWith(chrom, "chr") ? chrom.substr(3) : "chr" + chrom;
        return !alias.empty() && has(alias) ? alias : chrom;
    }

    SuperIntervals<int, Utils::TrackBlock>* GwTrack::blocksFor(const std::string &chrom) {
        auto it = allBlocks.find(nameInFile(chrom, [&](const std::string &n) { return allBlocks.contains(n); }));
        return it == allBlocks.end() ? nullptr : &it->second;
    }

    static int tabixId(tbx_t *idx, const std::string &chrom) {
        return tbx_name2id(idx, nameInFile(chrom, [&](const std::string &n) { return tbx_name2id(idx, n.c_str()) >= 0; }).c_str());
    }

    void GwTrack::clear() {
        allBlocks_flat.clear();
        allBlocks.clear();
    }

    // The record's text. Samples are left out of files with more than are drawn: with thousands of them
    // the text would be most of the work of drawing the track. A click reads the whole record
    static void formatForTrack(bcf_hdr_t *hdr, bcf1_t *v, bool samples, kstring_t &out) {
        const uint32_t n = v->n_sample;
        if (!samples) v->n_sample = 0;
        vcf_format(hdr, v, &out);
        v->n_sample = n;
    }

    void GwTrack::parseVcfRecord(Utils::TrackBlock &b) {
        kstring_t kstr = {0,0,0};
        bcf_unpack(v, BCF_UN_INFO);
        formatForTrack(hdr, v, !sampleNames.empty(), kstr);
        b.line = kstr.s;
        b.chrom = bcf_hdr_id2name(hdr, v->rid);
        b.start = (int)v->pos;
        b.end = vcfReferenceEnd(hdr, v);
        b.name = v->d.id;
        if (!sampleNames.empty()) b.genotypes = vcfGenotypeString(hdr, v, VCFfile::maxGenotypeSamples);
        b.vartype = vcfTypeName(v, "REF");
        bcf_info_t * info_field = bcf_get_info(hdr, v, "SVTYPE");  // try and find chrom2 in info
        if (info_field != nullptr) {
            char *svtmem = nullptr;
            int mem = 0;
            int resc = bcf_get_info_string(hdr, v, "SVTYPE", &svtmem,&mem);
            if (resc < 0) {
            } else {
                b.vartype = svtmem;
            }
            free(svtmem);
        }
        free(kstr.s);
    }

    void GwTrack::parseVcfRecord() {
//        bcf_unpack(v, BCF_UN_INFO);
        kstring_t kstr = {0,0,0};
        bcf_unpack(v, BCF_UN_INFO);
        formatForTrack(hdr, v, !sampleNames.empty(), kstr);
        variantString = kstr.s;

        chrom = bcf_hdr_id2name(hdr, v->rid);
        start = (int)v->pos;
        stop = vcfReferenceEnd(hdr, v);
        rid = v->d.id;
        if (!sampleNames.empty()) genotypes = vcfGenotypeString(hdr, v, VCFfile::maxGenotypeSamples);
        else genotypes.clear();
        vartype = vcfTypeName(v, "REF");
        bcf_info_t * info_field = bcf_get_info(hdr, v, "SVTYPE");  // try and find chrom2 in info
        if (info_field != nullptr) {
            char *svtmem = nullptr;
            int mem = 0;
            int resc = bcf_get_info_string(hdr, v, "SVTYPE", &svtmem,&mem);
            if (resc < 0) {
            } else {
                vartype = svtmem;
            }
            free(svtmem);
        }
        free(kstr.s);
    }

    void GwTrack::setPaint(SkPaint &faceColour) {
        this->faceColour = faceColour;
        this->faceColour.setAntiAlias(true);
        this->shadedFaceColour.setAntiAlias(true);
        int c = faceColour.getColor();
        this->shadedFaceColour.setARGB(faceColour.getAlpha() * 0.5, SkColorGetR(c), SkColorGetG(c), SkColorGetB(c));
    }


    // Parse a bigBed autoSql schema, e.g.
    //   table bed6 "..." ( string chrom; "Chromosome" uint chromStart; "Start" ... )
    // into column names and their descriptions.
    static void parseAutoSql(const char *sql, std::vector<std::string> &names, std::vector<std::string> &descs) {
        std::string s(sql);
        size_t p = s.find('(');
        if (p == std::string::npos) return;
        size_t close = s.rfind(')');
        if (close == std::string::npos || close < p) close = s.size();
        ++p;
        while (p < close) {
            size_t semi = s.find(';', p);
            if (semi == std::string::npos || semi > close) break;
            // the field name is the identifier just before ';' (types may contain spaces or brackets)
            size_t e = semi;
            while (e > p && std::isspace((unsigned char)s[e - 1])) --e;
            size_t b = e;
            while (b > p && (std::isalnum((unsigned char)s[b - 1]) || s[b - 1] == '_')) --b;
            std::string desc;
            size_t q = semi + 1;
            while (q < close && std::isspace((unsigned char)s[q])) ++q;
            if (q < close && s[q] == '"') {
                size_t qe = s.find('"', q + 1);
                if (qe == std::string::npos) qe = close;
                desc = s.substr(q + 1, qe - q - 1);
                q = qe + 1;
            }
            if (e > b) {
                names.push_back(s.substr(b, e - b));
                descs.push_back(std::move(desc));
            }
            p = q;
        }
    }

#if !defined(__EMSCRIPTEN__)
    // libBigWig calls this on each libcurl handle it makes: adds the credentials set for the address
    static thread_local std::string g_bigWigOpening;
    static CURLcode bigWigCurlSetup(CURL* curl) {
        Utils::applyRemoteCredentials(curl, g_bigWigOpening);
        return CURLE_OK;
    }
#endif

    std::string twoBitAsFasta(const std::string &path, const std::string &cacheDir, std::string &err) {
        hFILE *fp = hopen(path.c_str(), "r");
        if (!fp) {
            err = "could not open " + path;
            return "";
        }
        auto fail = [&](const std::string &why) {
            hclose_abruptly(fp);
            err = why;
            return std::string();
        };
        // The cached copy is named from the source path and size, so a changed file is converted again
        const off_t size = hseek(fp, 0, SEEK_END);
        if (size < 16 || hseek(fp, 0, SEEK_SET) != 0) return fail("not a .2bit file: " + path);
        const std::string stem = std::filesystem::path(path).stem().string();
        const size_t key = std::hash<std::string>{}(path + ":" + std::to_string((long long) size));
        std::error_code ec;
        std::filesystem::create_directories(cacheDir, ec);
        const std::string faPath = (std::filesystem::path(cacheDir) / (stem + "." + std::to_string(key % 1000000007ULL) + ".fa")).string();
        if (std::filesystem::exists(faPath) && std::filesystem::exists(faPath + ".fai")) {
            hclose_abruptly(fp);
            return faPath;
        }

        bool swap = false;
        auto readExact = [&](void *buf, size_t n) { return hread(fp, buf, n) == (ssize_t) n; };
        auto u32 = [&](uint32_t &v) {
            if (!readExact(&v, 4)) return false;
            if (swap) v = __builtin_bswap32(v);
            return true;
        };
        uint32_t sig, version, count, reserved;
        if (!readExact(&sig, 4)) return fail("not a .2bit file: " + path);
        if (sig == 0x4327411A) swap = true;
        else if (sig != 0x1A412743) return fail("not a .2bit file: " + path);
        if (!u32(version) || !u32(count) || !u32(reserved) || version > 1) return fail("unsupported .2bit version in " + path);

        std::vector<std::pair<std::string, uint64_t>> index;
        index.reserve(count);
        for (uint32_t i = 0; i < count; ++i) {
            uint8_t nameLen;
            if (!readExact(&nameLen, 1)) return fail("truncated .2bit index in " + path);
            std::string name(nameLen, '\0');
            if (!readExact(name.data(), nameLen)) return fail("truncated .2bit index in " + path);
            uint64_t offset = 0;
            if (version == 1) {
                if (!readExact(&offset, 8)) return fail("truncated .2bit index in " + path);
                if (swap) offset = __builtin_bswap64(offset);
            } else {
                uint32_t o32;
                if (!u32(o32)) return fail("truncated .2bit index in " + path);
                offset = o32;
            }
            index.emplace_back(std::move(name), offset);
        }

        std::cerr << "Converting " << path << " to an indexed FASTA (once): " << faPath << std::endl;
        const std::string partPath = faPath + ".part";
        std::ofstream out(partPath, std::ios::binary);
        if (!out) return fail("could not write " + partPath);
        static const char bases[4] = {'T', 'C', 'A', 'G'};
        std::vector<uint32_t> nStarts, nSizes, mStarts, mSizes;
        std::vector<uint8_t> packed;
        std::string seq, line;
        for (const auto &[name, offset] : index) {
            if (hseek(fp, (off_t) offset, SEEK_SET) < 0) return fail("bad sequence offset in " + path);
            uint32_t dnaSize, nCount, mCount;
            auto readBlocks = [&](uint32_t n, std::vector<uint32_t> &starts, std::vector<uint32_t> &sizes) {
                starts.resize(n);
                sizes.resize(n);
                for (auto &v : starts) if (!u32(v)) return false;
                for (auto &v : sizes) if (!u32(v)) return false;
                return true;
            };
            if (!u32(dnaSize) || !u32(nCount) || !readBlocks(nCount, nStarts, nSizes) || !u32(mCount)
                || !readBlocks(mCount, mStarts, mSizes) || !u32(reserved)) {
                return fail("truncated sequence " + name + " in " + path);
            }
            packed.resize(((size_t) dnaSize + 3) / 4);
            if (!packed.empty() && !readExact(packed.data(), packed.size())) return fail("truncated sequence " + name + " in " + path);
            seq.resize(dnaSize);
            for (uint32_t i = 0; i < dnaSize; ++i) {
                seq[i] = bases[(packed[i >> 2] >> (6 - 2 * (i & 3))) & 3];
            }
            for (uint32_t b = 0; b < nCount; ++b) {
                for (uint32_t i = nStarts[b]; i < std::min(dnaSize, nStarts[b] + nSizes[b]); ++i) seq[i] = 'N';
            }
            for (uint32_t b = 0; b < mCount; ++b) {  // soft-masked (repeat) bases are lower case
                for (uint32_t i = mStarts[b]; i < std::min(dnaSize, mStarts[b] + mSizes[b]); ++i) {
                    seq[i] = (char) std::tolower((unsigned char) seq[i]);
                }
            }
            out << '>' << name << '\n';
            for (size_t i = 0; i < seq.size(); i += 60) {
                out.write(seq.data() + i, (std::streamsize) std::min<size_t>(60, seq.size() - i));
                out << '\n';
            }
        }
        hclose_abruptly(fp);
        out.close();
        if (!out) {
            std::filesystem::remove(partPath, ec);
            err = "could not write " + partPath;
            return "";
        }
        std::filesystem::rename(partPath, faPath, ec);
        if (ec || fai_build(faPath.c_str()) != 0) {
            err = "could not index " + faPath;
            return "";
        }
        return faPath;
    }

    // Every line of a text file, plain or gzipped, local or remote (htslib reads any scheme it knows)
    static void readTextLines(const std::string &path, const std::function<void(const std::string &)> &fn) {
        htsFile *f = hts_open(path.c_str(), "r");
        if (!f) {
            std::cerr << "Error: opening track file " << path << std::endl;
            throw std::runtime_error("Error opening file");
        }
        kstring_t s = {0, 0, nullptr};
        while (hts_getline(f, '\n', &s) >= 0) {
            fn(std::string(s.s, s.l));
        }
        free(s.s);
        hts_close(f);
    }

    // Columns split on tabs, or on runs of spaces for files written without tabs
    static void splitColumns(const std::string &line, std::vector<std::string> &out) {
        out.clear();
        if (line.find('\t') != std::string::npos) {
            Utils::split(line, '\t', out);
            return;
        }
        std::istringstream in(line);
        std::string col;
        while (in >> col) out.push_back(col);
    }

    static bool parseIntField(const std::string &s, int &v) {
        try {
            size_t used = 0;
            const double d = std::stod(s, &used);
            if (used == 0) return false;
            v = (int)d;
            return true;
        } catch (...) {
            return false;
        }
    }

    static bool parseFloatField(const std::string &s, float &v) {
        try {
            size_t used = 0;
            v = std::stof(s, &used);
            return used > 0;
        } catch (...) {
            return false;
        }
    }

    static bool skippableLine(const std::string &line) {
        auto word = [&](const char *w, size_t n) {
            return line.compare(0, n, w) == 0 && (line.size() == n || std::isspace((unsigned char)line[n]));
        };
        return line.empty() || line[0] == '#' || line == "\r" || word("track", 5) || word("browser", 7);
    }

    // A BED itemRgb column (r,g,b) as an opaque colour; 0 when there is none. 0,0,0 is what
    // many tools write for "no colour", so it is left to the theme
    static uint32_t itemRgb(const std::string &s) {
        int r = 0, g = 0, b = 0;
        char after = 0;
        const int n = std::sscanf(s.c_str(), "%d,%d,%d%c", &r, &g, &b, &after);
        if (n < 3 || (n == 4 && after != ',') || r < 0 || g < 0 || b < 0 || r > 255 || g > 255 || b > 255) return 0;
        if (r == 0 && g == 0 && b == 0) return 0;
        return 0xFF000000u | ((uint32_t)r << 16) | ((uint32_t)g << 8) | (uint32_t)b;
    }

    static int strandOf(const std::string &s) {
        return s == "+" ? 1 : s == "-" ? 2 : 0;
    }

    // Reads a BED, label or PAF file into allBlocks
    void GwTrack::readTextBlocks() {
        std::vector<std::string> cols;
        size_t nBad = 0, nRows = 0;
        readTextLines(path, [&](const std::string &raw) {
            std::string line = raw;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (skippableLine(line)) return;
            splitColumns(line, cols);
            Utils::TrackBlock b;
            bool ok;
            if (kind == PAF_NOI) {
                ok = cols.size() >= 9 && parseIntField(cols[7], b.start) && parseIntField(cols[8], b.end);
                if (ok) {
                    b.name = cols[0];
                    b.chrom = cols[5];
                    b.strand = cols[4] == "+" ? 1 : 2;
                }
            } else {
                ok = cols.size() >= (kind == BED_NOI ? 3u : 2u) && parseIntField(cols[1], b.start);
                if (ok && kind == BED_NOI) {
                    ok = parseIntField(cols[2], b.end);
                    b.name = cols.size() > 3 ? cols[3] : std::to_string(fileIndex++);
                    if (cols.size() > 5) b.strand = strandOf(cols[5]);
                    if (cols.size() > 8) b.colour = itemRgb(cols[8]);
                } else if (ok) {  // a GW label file
                    b.start = Utils::labelFilePos(cols, b.start);
                    b.end = b.start + 1;
                }
                if (ok) b.chrom = cols[0];
            }
            ++nRows;
            if (!ok) {
                if (nRows > 1) ++nBad;  // the first may be a header
                return;
            }
            b.line = std::move(line);
            allBlocks[b.chrom].add(b.start, b.end, b);
        });
        for (auto &item : allBlocks) {
            item.second.index();
        }
        if (nRows > 0 && allBlocks.empty()) throw std::runtime_error("no features could be read from " + path);
        if (nBad > 0) {
            std::cerr << "Warning: skipped " << nBad << " malformed line" << (nBad == 1 ? "" : "s") << " in " << path << std::endl;
        }
        done = true;
    }

    void GwTrack::openTextTrack(const std::string &path_lower) {
        if (kind == BEDGRAPH && Utils::endsWith(path_lower, ".gz")) {
            // A bgzipped bedGraph with a .tbi/.csi index is read region by region
            tbx_t *index = tbx_index_load(path.c_str());
            if (index) {
                fp = hts_open(path.c_str(), "r");
                if (fp) {
                    idx_t = index;
                    signalIndexed = true;
                    return;
                }
                tbx_destroy(index);
            }
        }
        std::vector<std::string> cols;
        size_t nBad = 0;
        bool first = true;
        readTextLines(path, [&](const std::string &line) {
            if (skippableLine(line)) return;
            splitColumns(line, cols);
            Utils::TrackBlock b;
            b.line = line;
            if (kind == BEDGRAPH) {
                if (cols.size() < 4 || !parseIntField(cols[1], b.start) || !parseIntField(cols[2], b.end)
                    || !parseFloatField(cols[3], b.value)) {
                    ++nBad;
                    return;
                }
                b.chrom = cols[0];
                allBlocks[b.chrom].add(b.start, b.end, b);
            } else if (kind == SEG) {
                // ID chrom loc.start loc.end [num.mark] seg.mean: the mean is the last column
                const bool header = first;
                first = false;
                if (cols.size() < 5 || !parseIntField(cols[2], b.start) || !parseIntField(cols[3], b.end)
                    || !parseFloatField(cols.back(), b.value)) {
                    if (!header) ++nBad;
                    return;
                }
                b.name = cols[0];
                b.chrom = cols[1];
                b.start = std::max(0, b.start - 1);  // SEG positions are 1-based
                if (std::find(segSamples.begin(), segSamples.end(), b.name) == segSamples.end()) {
                    segSamples.push_back(b.name);
                }
                b.level = (int)(std::find(segSamples.begin(), segSamples.end(), b.name) - segSamples.begin());
                allBlocks[b.chrom].add(b.start, b.end, b);
            } else {  // BEDPE: chrom1 start1 end1 chrom2 start2 end2 [name score strand1 strand2]
                int s1, e1, s2, e2;
                if (cols.size() < 6 || !parseIntField(cols[1], s1) || !parseIntField(cols[2], e1)
                    || !parseIntField(cols[4], s2) || !parseIntField(cols[5], e2) || cols[0] == "." || cols[3] == ".") {
                    ++nBad;
                    return;
                }
                const std::string name = cols.size() > 6 && cols[6] != "." ? cols[6] : "";
                float score = 0;
                if (cols.size() > 7) parseFloatField(cols[7], score);
                // One block per end. parts holds this end's partner: chrom, start, end
                for (int end = 0; end < 2; ++end) {
                    Utils::TrackBlock e;
                    e.line = line;
                    e.name = name;
                    e.value = score;
                    e.vartype = end == 0 ? "A" : "B";
                    e.chrom = end == 0 ? cols[0] : cols[3];
                    e.start = end == 0 ? s1 : s2;
                    e.end = std::max(e.start + 1, end == 0 ? e1 : e2);
                    e.parts = end == 0 ? std::vector<std::string>{cols[3], std::to_string(s2), std::to_string(e2)}
                                       : std::vector<std::string>{cols[0], std::to_string(s1), std::to_string(e1)};
                    if (cols.size() > 9) {
                        const std::string &st = end == 0 ? cols[8] : cols[9];
                        e.strand = st == "+" ? 1 : st == "-" ? 2 : 0;
                    }
                    allBlocks[e.chrom].add(e.start, e.end, e);
                }
            }
        });
        for (auto &item : allBlocks) {
            item.second.index();
        }
        if (nBad > 0 && allBlocks.empty()) throw std::runtime_error("no features could be read from " + path);
        if (nBad > 0) {
            std::cerr << "Warning: skipped " << nBad << " malformed line" << (nBad == 1 ? "" : "s") << " in " << path << std::endl;
        }
        done = true;
    }

    // BEDGRAPH: the intervals overlapping the region, as the bigWig drawer expects them
    void GwTrack::fetchBedGraph(const Utils::Region *rgn) {
        if (handles && handles->signal) {
            bwDestroyOverlappingIntervals(handles->signal);
            handles->signal = nullptr;
        }
        bigWig_intervals = nullptr;
        done = true;
        if (rgn == nullptr || !handles) return;
        struct Iv { uint32_t s, e; float v; };
        std::vector<Iv> ivs;
        if (signalIndexed) {
            const int tid = tabixId(idx_t, rgn->chrom);
            hts_itr_t *itr = tid >= 0 ? tbx_itr_queryi(idx_t, tid, std::max(0, rgn->start), rgn->end) : nullptr;
            if (itr) {
                kstring_t s = {0, 0, nullptr};
                std::vector<std::string> cols;
                while (tbx_itr_next(fp, idx_t, itr, &s) >= 0) {
                    splitColumns(std::string(s.s, s.l), cols);
                    int st, en;
                    float v;
                    if (cols.size() >= 4 && parseIntField(cols[1], st) && parseIntField(cols[2], en) && parseFloatField(cols[3], v)) {
                        ivs.push_back({(uint32_t)std::max(0, st), (uint32_t)std::max(0, en), v});
                    }
                }
                free(s.s);
                tbx_itr_destroy(itr);
            }
        } else if (auto *held = blocksFor(rgn->chrom)) {
            overlappingBlocks.clear();
            held->findOverlaps(rgn->start, rgn->end, overlappingBlocks);
            for (const auto &b : overlappingBlocks) {
                ivs.push_back({(uint32_t)std::max(0, b.start), (uint32_t)std::max(0, b.end), b.value});
            }
        }
        if (ivs.empty()) return;
        std::sort(ivs.begin(), ivs.end(), [](const Iv &a, const Iv &b) { return a.s < b.s; });
        auto *o = (bwOverlappingIntervals_t *) calloc(1, sizeof(bwOverlappingIntervals_t));
        if (!o) return;
        o->l = o->m = (uint32_t) ivs.size();
        o->start = (uint32_t *) malloc(sizeof(uint32_t) * ivs.size());
        o->end = (uint32_t *) malloc(sizeof(uint32_t) * ivs.size());
        o->value = (float *) malloc(sizeof(float) * ivs.size());
        if (!o->start || !o->end || !o->value) {
            bwDestroyOverlappingIntervals(o);
            return;
        }
        for (size_t i = 0; i < ivs.size(); ++i) {
            o->start[i] = ivs[i].s;
            o->end[i] = ivs[i].e;
            o->value[i] = ivs[i].v;
        }
        handles->signal = bigWig_intervals = o;
    }

    bwOverlappingIntervals_t *GwTrack::releaseSignal() {
        auto *values = handles ? handles->signal : nullptr;
        if (handles) handles->signal = nullptr;
        bigWig_intervals = nullptr;
        return values;
    }

    void GwTrack::holdSignal(bwOverlappingIntervals_t *values) {
        if (!handles) return;
        if (handles->signal) bwDestroyOverlappingIntervals(handles->signal);
        handles->signal = bigWig_intervals = values;
        done = true;
    }

    std::string GwTrack::scaleText() const {
        if (scale == Scale::Auto) return "auto";
        if (scale == Scale::Regions) return "regions";
        if (scale == Scale::Shared) return "shared";
        char text[64];
        std::snprintf(text, sizeof(text), "%.7g %.7g", scaleMin, scaleMax);
        return text;
    }

    bool GwTrack::setScale(const std::string &text) {
        std::vector<std::string> words = Utils::split(text, ' ');
        if (words.size() == 1) {
            const std::string &w = words[0];
            if (w == "auto" || w == "automatic") { scale = Scale::Auto; return true; }
            if (w == "regions" || w == "region") { scale = Scale::Regions; return true; }
            if (w == "shared") { scale = Scale::Shared; return true; }
            words.insert(words.begin(), "0");  // one number is the top
        }
        auto number = [](const std::string &word, float &v) {
            try {
                size_t used = 0;
                v = std::stof(word, &used);
                return used == word.size();
            } catch (...) {
                return false;
            }
        };
        float lo, hi;
        if (words.size() != 2 || !number(words[0], lo) || !number(words[1], hi)) return false;
        if (!std::isfinite(lo) || !std::isfinite(hi) || lo >= hi || !std::isfinite(hi - lo)) return false;
        scale = Scale::Fixed;
        scaleMin = lo;
        scaleMax = hi;
        return true;
    }

    // The lowest and highest value in each of n equal bins of s-e; lo > hi where there is no data.
    // Read from the coarsest summary in the file that is still finer than the bins, or from the values
    // themselves if there is none. False if the file could not be read.
    // (libBigWig's own bwStats is not part of the copy in lib/libBigWig)
    static bool bigWigExtremes(bigWigFile_t *fp, const char *chrom, uint32_t tid, uint32_t s, uint32_t e, uint32_t n,
                               std::vector<float> &lo, std::vector<float> &hi) {
        lo.assign(n, std::numeric_limits<float>::infinity());
        hi.assign(n, -std::numeric_limits<float>::infinity());
        const uint64_t span = e - s;
        auto add = [&](uint32_t start, uint32_t end, float low, float high) {
            start = std::max(start, s);
            end = std::min(end, e);
            if (start >= end || std::isnan(low) || std::isnan(high)) return;
            const uint64_t last = std::min<uint64_t>(n - 1, (uint64_t)(end - 1 - s) * n / span);
            for (uint64_t i = (uint64_t)(start - s) * n / span; i <= last; ++i) {
                lo[i] = std::min(lo[i], low);
                hi[i] = std::max(hi[i], high);
            }
        };
        const bwZoomHdr_t *zoom = fp->hdr->zoomHdrs;
        int level = -1;
        for (int i = 0; zoom && i < fp->hdr->nLevels; ++i) {
            if (zoom->indexOffset[i] && zoom->level[i] <= span / n && (level < 0 || zoom->level[i] > zoom->level[level])) level = i;
        }
        if (level < 0) {
            bwOverlappingIntervals_t *o = bwGetOverlappingIntervals(fp, chrom, s, e);
            if (!o) return false;
            for (uint32_t i = 0; i < o->l; ++i) add(o->start[i], o->end[i], o->value[i], o->value[i]);
            bwDestroyOverlappingIntervals(o);
            return true;
        }
        if (!zoom->idx[level]) zoom->idx[level] = bwReadIndex(fp, zoom->indexOffset[level]);  // freed with the file
        if (!zoom->idx[level] || !zoom->idx[level]->root) return false;
        bwOverlapBlock_t *blocks = walkRTreeNodes(fp, zoom->idx[level]->root, tid, s, e);
        if (!blocks) return false;
        // A summary is 32 bytes: chromosome, start, end, bases with data, then min, max, sum and sum of squares
        struct Summary { uint32_t tid, start, end, bases; float min, max, sum, sumSquares; };
        static_assert(sizeof(Summary) == 32, "as in the file");
        std::vector<unsigned char> raw, plain(fp->hdr->bufSize);
        bool ok = true;
        for (uint64_t b = 0; ok && b < blocks->n; ++b) {
            raw.resize(blocks->size[b]);
            if (raw.empty()) continue;
            ok = bwSetPos(fp, blocks->offset[b]) == 0 && bwRead(raw.data(), raw.size(), 1, fp) == 1;
            if (!ok) break;
            const unsigned char *data = raw.data();
            uLongf size = (uLongf)raw.size();
            if (fp->hdr->bufSize) {
                size = fp->hdr->bufSize;
                ok = uncompress(plain.data(), &size, raw.data(), (uLong)raw.size()) == Z_OK;
                data = plain.data();
            }
            for (size_t at = 0; ok && at + sizeof(Summary) <= size; at += sizeof(Summary)) {
                Summary r;
                std::memcpy(&r, data + at, sizeof(r));
                if (r.tid == tid && r.bases) add(r.start, r.end, r.min, r.max);
            }
        }
        destroyBWOverlapBlock(blocks);
        return ok;
    }

    // The values about the region as intervals. Wide views use the summaries bigWig files hold, so
    // a whole chromosome is as quick as a gene
    void GwTrack::fetchBigWig(const Utils::Region *rgn) {
        if (handles && handles->signal) {
            bwDestroyOverlappingIntervals(handles->signal);
            handles->signal = nullptr;
        }
        bigWig_intervals = nullptr;
        done = true;
        if (rgn == nullptr || !handles || !bigWig_fp || !bigWig_fp->cl) return;
        const std::string name = nameInFile(rgn->chrom, [&](const std::string &n) {
            return bwGetTid(bigWig_fp, n.c_str()) != (uint32_t)-1;
        });
        const uint32_t tid = bwGetTid(bigWig_fp, name.c_str());
        if (tid == (uint32_t)-1) return;
        const int64_t chromLen = bigWig_fp->cl->len[tid];
        const int64_t s = std::max<int64_t>(0, (int64_t)rgn->start - 100000);
        const int64_t e = std::min<int64_t>(chromLen, (int64_t)rgn->end + 100000);
        if (e <= s) return;
        if ((int64_t)rgn->end - rgn->start < 2000000) {
            handles->signal = bigWig_intervals = bwGetOverlappingIntervals(bigWig_fp, name.c_str(), (uint32_t)s, (uint32_t)e);
            return;
        }
        const uint32_t n = 4000;
        std::vector<float> lo, hi;
        if (!bigWigExtremes(bigWig_fp, name.c_str(), tid, (uint32_t)s, (uint32_t)e, n, lo, hi)) return;
        auto *o = (bwOverlappingIntervals_t *) calloc(1, sizeof(bwOverlappingIntervals_t));
        if (!o) return;
        o->start = (uint32_t *) malloc(sizeof(uint32_t) * n);
        o->end = (uint32_t *) malloc(sizeof(uint32_t) * n);
        o->value = (float *) malloc(sizeof(float) * n);
        if (!o->start || !o->end || !o->value) {
            bwDestroyOverlappingIntervals(o);
            return;
        }
        o->m = n;
        for (uint32_t i = 0; i < n; ++i) {
            if (lo[i] > hi[i]) continue;  // no data here
            o->start[o->l] = (uint32_t)(s + (e - s) * i / n);
            o->end[o->l] = (uint32_t)(s + (e - s) * (i + 1) / n);
            o->value[o->l] = std::fabs(lo[i]) > std::fabs(hi[i]) ? lo[i] : hi[i];  // the taller way
            ++o->l;
        }
        handles->signal = bigWig_intervals = o;
    }

    void GwTrack::open(const std::string &p, bool add_to_dict=true) {
        const std::string file = p;  // p may be this track's own path
        close();
        clear();
        handles = std::make_shared<TrackHandles>();
        auto own = [this]() {
            handles->fp = fp;
            handles->idx_t = idx_t;
            handles->idx_v = idx_v;
            handles->hdr = hdr;
            handles->v = v;
            handles->bw = bigWig_fp;
        };
        try {
            openFile(file, add_to_dict);
        } catch (...) {
            own();
            close();
            throw;
        }
        own();
        if (kind == VCF_NOI) done = true;
    }

    // The GTF rows that are drawn: genes and transcripts are the span of these
    static bool gtfRowUsed(const char *type, size_t n) {
        auto is = [&](const char *t) { return std::strlen(t) == n && std::memcmp(type, t, n) == 0; };
        return is("exon") || is("CDS") || is("start_codon") || is("stop_codon");
    }

    void GwTrack::openFile(const std::string &p, bool add_to_dict) {
        fileIndex = 0;
        path = p;
        done = false;
        this->add_to_dict = add_to_dict;
        std::string path_lower = Online::typedName(p);
        std::transform(path_lower.begin(), path_lower.end(), path_lower.begin(),
                       [](unsigned char c) { return (char)std::tolower(c); });
        if (Utils::endsWith(path_lower, ".bgz")) path_lower.replace(path_lower.size() - 4, 4, ".gz");  // blocked gzip
        for (const char *peaks : {".narrowpeak", ".broadpeak", ".gappedpeak"}) {  // BED with more columns
            for (const char *gz : {"", ".gz"}) {
                const std::string ext = std::string(peaks) + gz;
                if (Utils::endsWith(path_lower, ext)) {
                    path_lower.replace(path_lower.size() - ext.size(), ext.size(), std::string(".bed") + gz);
                }
            }
        }
        const auto explicitFormat=Online::formatFor(p);
        if(explicitFormat=="bigbed")kind=BIGBED;
        else if(explicitFormat=="bigwig")kind=BIGWIG;
        else if (Utils::endsWith(path_lower, ".bedgraph") || Utils::endsWith(path_lower, ".bdg")
                 || Utils::endsWith(path_lower, ".bedgraph.gz") || Utils::endsWith(path_lower, ".bdg.gz")) {
            kind = BEDGRAPH;
        } else if (Utils::endsWith(path_lower, ".seg") || Utils::endsWith(path_lower, ".seg.gz") || Utils::endsWith(path_lower, ".seg.txt")) {
            kind = SEG;
        } else if (Utils::endsWith(path_lower, ".bedpe") || Utils::endsWith(path_lower, ".bedpe.gz")) {
            kind = BEDPE;
        } else if (Utils::endsWith(path_lower, ".bed")) {
            kind = BED_NOI;
        } else if (Utils::endsWith(path_lower, ".bed.gz")) {
            kind = BED_IDX;
        } else if (Utils::endsWith(path_lower, ".vcf")) {
            kind = VCF_NOI;
        } else if (Utils::endsWith(path_lower, ".vcf.gz")) {
            kind = VCF_IDX;
        } else if (Utils::endsWith(path_lower, ".bcf")) {
            kind = BCF_IDX;
        } else if (Utils::endsWith(path_lower, ".gff3.gz") || Utils::endsWith(path_lower, ".gff.gz")) {
            kind = GFF3_IDX;
        } else if (Utils::endsWith(path_lower, ".gff3") || Utils::endsWith(path_lower, ".gff")) {
            kind = GFF3_NOI;
        } else if (Utils::endsWith(path_lower, ".gtf.gz")) {
            kind = GTF_IDX;
        } else if (Utils::endsWith(path_lower, ".gtf")) {
            kind = GTF_NOI;
        } else if (Utils::endsWith(path_lower, ".bigwig") || Utils::endsWith(path_lower, ".bw")) {
            kind = BIGWIG;
        } else if (Utils::endsWith(path_lower, ".bigbed") || Utils::endsWith(path_lower, ".bb")) {
            kind = BIGBED;
        } else if (Utils::endsWith(path_lower, ".paf")) {
            kind = PAF_NOI;
        } else {
            kind = GW_LABEL;
            if (add_to_dict && !Utils::endsWith(path_lower, ".tsv") && !Utils::endsWith(path_lower, ".txt") && !Utils::endsWith(path_lower, ".labels")) {
                std::cerr << "Warning: track type not recognised from its name, reading positions from the first two columns: " << path << std::endl;
            }
        }
        if (kind == BEDGRAPH || kind == SEG || kind == BEDPE) {
            openTextTrack(path_lower);
            return;
        }
        // if drawing image tiles, VCF/BCF files are opened with VCFfile class
        // only tracks are processed here:
        if (kind == VCF_NOI) {
            fp = bcf_open(path.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            hdr = bcf_hdr_read(fp);
            if (!hdr) {
                std::cerr << "Error: could not open header of " << path << std::endl;
                throw std::exception();
            }
            v = bcf_init1();
            keepTrackGenotypes(*this);
            while (true) {
                int res = bcf_read(fp, hdr, v);
                if (res < -1) {
                    std::cerr << "Error: reading vcf resulted in error code " << res << std::endl;
                    throw std::runtime_error("bcf_read error");
                } else if (res == -1) {
                    done = true;
                    break;
                }
                Utils::TrackBlock b;
                parseVcfRecord(b);
                allBlocks[b.chrom].add(b.start, b.end, b);
            }
            for (auto &item : allBlocks) {
                item.second.index();
            }
        } else if (kind == BED_NOI || kind == GW_LABEL || kind == PAF_NOI) {
            if (add_to_dict) {
                readTextBlocks();
                return;
            }
            // Read a line at a time by next()
#if !defined(__EMSCRIPTEN__)
            if (Utils::isRemote(path)) {
                fpu = std::make_shared<std::istringstream>(Utils::fetchOnlineFileContent(path));
                return;
            }
#endif
            auto file_stream = std::make_shared<std::ifstream>(path);
            if (!file_stream->is_open()) {
                std::cerr << "Error: opening track file " << path << std::endl;
                throw std::runtime_error("Error opening file");
            }
            fpu = file_stream;
        } else if (kind == GFF3_IDX || kind == GTF_IDX) {
            fp = hts_open(p.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            idx_t = tbx_index_load2(p.c_str(), Online::indexPath(p));
            if (!idx_t) {
                std::cerr << "Error: " << Index::whyNone(path) << std::endl;
                throw std::exception();
            }
        } else if (kind == GFF3_NOI || kind == GTF_NOI) {

#if !defined(__EMSCRIPTEN__)

            if (Utils::isRemote(path)) {
                std::string content = Utils::fetchOnlineFileContent(path);
                fpu = std::make_shared<std::istringstream>(content);
            } else {
                auto file_stream = std::make_shared<std::ifstream>(path);
                if (!file_stream->is_open()) {
                    std::cerr << "Error: opening track file " << path << std::endl;
                    throw std::runtime_error("Error opening file");
                }
                fpu = file_stream;
            }
#else
            {
                auto fs = std::make_shared<std::ifstream>(p);
                if (!fs->is_open()) {
                    std::cerr << "Error: opening track file " << path << std::endl;
                    throw std::exception();
                }
                fpu = fs;
            }
#endif

            if (!add_to_dict) {
                return;
            }
            // Resolve label-rule key once outside the loop.
            const std::string chosenLabelKey = getTrackLabelRuleForFormat(
                track_label_parser_rules,
                (kind == GTF_NOI) ? AnnotationLabelFormat::GTF
                                  : AnnotationLabelFormat::GFF3);
            constexpr int MAX_COLS = 9;
            size_t colStart[MAX_COLS], colEnd[MAX_COLS];
            int count = 0;
            ankerl::unordered_dense::map< std::string, std::vector<Utils::TrackBlock>> track_blocks;
            while (true) {
                auto got_line = (bool)getline(*fpu, tp);
                if (!got_line) {
                    done = true;
                    break;
                }
                count += 1;
                if (tp.empty() || tp[0] == '#') {
                    continue;
                }

                int nCols = splitTabsInPlace(tp, colStart, colEnd, MAX_COLS);
                if (nCols < 9) {
                    std::cerr << "Error: parsing file, not enough columns in line split by tab. n columns = "
                              << nCols << ", line was: " << tp << ", at file index " << count << std::endl;
                    continue;
                }

                // Only the rows drawn are kept. Check before any allocation.
                if (kind == GTF_NOI && !gtfRowUsed(tp.data() + colStart[2], colEnd[2] - colStart[2])) {
                    continue;
                }

                Utils::TrackBlock b;
                b.line = tp;
                // next() splits b.line into columns for the features in view
                b.chrom.assign(tp, colStart[0], colEnd[0] - colStart[0]);
                b.vartype.assign(tp, colStart[2], colEnd[2] - colStart[2]);
                // strtol on raw buffer beats std::stoi(temporary string).
                b.start = (int)std::strtol(tp.c_str() + colStart[3], nullptr, 10) - 1;
                b.end   = (int)std::strtol(tp.c_str() + colStart[4], nullptr, 10);

                char strandCh = (colEnd[6] > colStart[6]) ? tp[colStart[6]] : '.';
                b.strand = (strandCh == '+') ? 1 : (strandCh == '-' ? 2 : 0);

                std::string attrs_raw(tp, colStart[8], colEnd[8] - colStart[8]);
                if (kind == GFF3_NOI) {
                    std::string id, name, parent, geneName;
                    extractGff3Attrs(attrs_raw, &id, &name, &parent, &geneName);
                    if (!parent.empty()) b.parent = std::move(parent);
                    if (!id.empty())     b.unique_id = std::move(id);
                    if (chosenLabelKey != "auto") {
                        b.name = resolveGff3LabelFast(attrs_raw, chosenLabelKey);
                    } else {
                        if (!geneName.empty())          b.name = std::move(geneName);
                        else if (!name.empty())         b.name = std::move(name);
                        else if (!b.unique_id.empty())  b.name = b.unique_id;
                    }
                } else {  // GTF_NOI
                    std::string geneId, geneName, transcriptId;
                    extractGtfAttrs(attrs_raw, &geneId, &geneName, &transcriptId);
                    // Preserve old last-wins precedence: gene_id, then gene_name
                    // overwrites, then transcript_id overwrites.
                    if (!geneId.empty())       b.parent = geneId;
                    if (!geneName.empty())     b.parent = geneName;
                    if (!transcriptId.empty()) b.parent = transcriptId;
                    if (chosenLabelKey != "auto") {
                        b.name = resolveGtfLabelFast(attrs_raw, chosenLabelKey);
                    } else {
                        if (!geneName.empty())          b.name = std::move(geneName);
                        else if (!geneId.empty())       b.name = std::move(geneId);
                        else if (!transcriptId.empty()) b.name = std::move(transcriptId);
                    }
                }
                if (b.name.empty()) b.name = !b.parent.empty() ? b.parent : b.vartype;  // e.g. an exon with a Parent only
                allBlocks[b.chrom].add(b.start, b.end, b);
            }
            for (auto &item : allBlocks) {
                item.second.index();
            }
            return;

        } else if (kind == BED_IDX) {
            fp = hts_open(p.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            idx_t = tbx_index_load2(p.c_str(), Online::indexPath(p));
            if (!idx_t && add_to_dict) {  // no index: hold the whole file instead
                std::cerr << "No index for " << path << ", reading the whole file. 'tabix -p bed' makes one\n";
                hts_close(fp);
                fp = nullptr;
                kind = BED_NOI;
                readTextBlocks();
                return;
            }
        } else if (kind == BCF_IDX) {
            fp = bcf_open(p.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            hdr = bcf_hdr_read(fp);
            if (!hdr) {
                std::cerr << "Error: could not open header of " << path << std::endl;
                throw std::exception();
            }
            idx_v = bcf_index_load2(p.c_str(), Online::indexPath(p));
            if (!idx_v) {
                std::cerr << "Error: " << Index::whyNone(path) << std::endl;
                throw std::exception();
            }
            v = bcf_init1();
            keepTrackGenotypes(*this);
        } else if (kind == VCF_IDX) {
            fp = bcf_open(path.c_str(), "r");
            if (!fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            hdr = bcf_hdr_read(fp);
            if (!hdr) {
                std::cerr << "Error: could not open header of " << path << std::endl;
                throw std::exception();
            }
            idx_t = tbx_index_load2(path.c_str(), Online::indexPath(path));
            if (!idx_t) {
                std::cerr << "Error: " << Index::whyNone(path) << std::endl;
                throw std::exception();
            }
            v = bcf_init1();
            keepTrackGenotypes(*this);
        } else if (kind == BIGWIG) {
            if(bwInit(1<<17) != 0) {
                std::cerr << "Error: bw init error from file: " << path << std::endl;
                throw std::exception();
            }
            handles->url = Utils::httpUrlFor(path);
            const std::string &bigWigUrl = handles->url;
#if !defined(__EMSCRIPTEN__)
            g_bigWigOpening = bigWigUrl;
            bigWig_fp = bwOpen(bigWigUrl.c_str(), Utils::isRemote(bigWigUrl) ? bigWigCurlSetup : NULL, "r");
#else
            bigWig_fp = bwOpen(bigWigUrl.c_str(), NULL, "r");
#endif
            if (!bigWig_fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
        } else if (kind == BIGBED) {
            if(bwInit(1<<17) != 0) {
                std::cerr << "Error: bw init error from file: " << path << std::endl;
                throw std::exception();
            }
            handles->url = Utils::httpUrlFor(path);
            const std::string &bigWigUrl = handles->url;
#if !defined(__EMSCRIPTEN__)
            g_bigWigOpening = bigWigUrl;
            bigWig_fp = bbOpen(bigWigUrl.c_str(), Utils::isRemote(bigWigUrl) ? bigWigCurlSetup : NULL);
#else
            bigWig_fp = bbOpen(bigWigUrl.c_str(), NULL);
#endif
            if (!bigWig_fp) {
                std::cerr << "Error: could not open " << path << std::endl;
                throw std::exception();
            }
            bbFieldNames.clear();
            bbFieldDescs.clear();
            if (char *sql = bbGetSQL(bigWig_fp)) {
                parseAutoSql(sql, bbFieldNames, bbFieldDescs);
                free(sql);
            }
            // Label features by gene name when the schema has one (e.g. GENCODE/RefSeq
            // bigGenePred), otherwise by the BED name column.
            bbLabelIdx = 0;
            for (const char *want : {"geneName", "geneSymbol", "name2"}) {
                auto it = std::find(bbFieldNames.begin(), bbFieldNames.end(), want);
                if (it != bbFieldNames.end() && it - bbFieldNames.begin() >= 3) {
                    bbLabelIdx = (int)(it - bbFieldNames.begin()) - 3;
                    break;
                }
            }
        } else {
            std::cerr << "Error: file stype not supported for " << path << std::endl;
            throw std::exception();
        }
    }

    // A variant that starts and ends far outside the view, on both sides
    bool GwTrack::spansView() const {
        const int d = variant_distance ? *variant_distance : 100000;
        return start < fetch_start - d && stop > fetch_end + d;
    }

    void GwTrack::fetch(const Utils::Region *rgn) {
        if (kind == BEDGRAPH) {
            fetchBedGraph(rgn);
            return;
        }
        fetch_chrom = rgn ? rgn->chrom : "";
        if (kind > BCF_IDX) {  // non-indexed
            if (rgn == nullptr) return;
            overlappingBlocks.clear();
            auto *held = blocksFor(rgn->chrom);
            if (held) held->findOverlaps(rgn->start - 200000, rgn->end + 200000, overlappingBlocks);
            // Superintervals return items in reverse order
            std::reverse(overlappingBlocks.begin(), overlappingBlocks.end());
            fetch_start = rgn->start;
            fetch_end = rgn->end;
            iter_blk = overlappingBlocks.begin();
            vals_end = overlappingBlocks.end();
            done = overlappingBlocks.empty();
        } else {
            if (kind == BED_IDX || kind == VCF_IDX || kind == GFF3_IDX || kind == GTF_IDX) {
                if (rgn == nullptr) {
                    setIterator(nullptr);
                    done = false;
                } else {
                    int tid = tabixId(idx_t, rgn->chrom);
                    if (kind == GFF3_IDX || kind == GTF_IDX) {
                        setIterator(tid < 0 ? nullptr : tbx_itr_queryi(idx_t, tid, std::max(1, rgn->start - 100000), rgn->end + 100000));
                    } else {
                        setIterator(tid < 0 ? nullptr : tbx_itr_queryi(idx_t, tid, std::max(0, rgn->start), rgn->end));
                    }
                    if (iter_q == nullptr) {
                        done = true;
                    } else {
                        done = false;
                        fetch_start = rgn->start;
                        fetch_end = rgn->end;
                    }
                }
            } else if (kind == BCF_IDX) {
                if (rgn == nullptr) {
                    setIterator(nullptr);
                    done = true;
                    return;
                }
                const std::string name = nameInFile(rgn->chrom, [&](const std::string &n) { return bcf_hdr_name2id(hdr, n.c_str()) >= 0; });
                const int tid = bcf_hdr_name2id(hdr, name.c_str());
                setIterator(tid < 0 ? nullptr : bcf_itr_queryi(idx_v, tid, std::max(0, rgn->start), rgn->end));
                if (iter_q == nullptr) {
                    done = true;
                } else {
                    done = false;
                    fetch_start = rgn->start;
                    fetch_end = rgn->end;
                }
            } else if (kind == BIGWIG) {
                fetchBigWig(rgn);
            } else if (kind == BIGBED) {
                if (handles && handles->entries) bbDestroyOverlappingEntries(handles->entries);
                if (handles) handles->entries = nullptr;
                bigBed_entries = nullptr;
                done = true;
                if (rgn == nullptr || !handles || !bigWig_fp) return;
                const std::string name = nameInFile(rgn->chrom, [&](const std::string &n) {
                    return bwGetTid(bigWig_fp, n.c_str()) != (uint32_t)-1;
                });
                if (bwGetTid(bigWig_fp, name.c_str()) == (uint32_t)-1) return;
                handles->entries = bigBed_entries = bbGetOverlappingEntries(bigWig_fp, name.c_str(), (uint32_t)std::max(0, rgn->start), (uint32_t)rgn->end, 1);
                chrom = rgn->chrom;
                current_iter_index = 0;
                done = false;
                num_intervals = bigBed_entries ? (int)bigBed_entries->l : 0;
                if (current_iter_index == num_intervals) {
                    done = true;
                }
            }
        }
    }

    void GwTrack::next() {
        int res;
        if (done) {
            return;
        }
        strand = 0;
        colour = 0;

        if (kind > BCF_IDX) {  // non indexed cached VCF_NOI / BED_NOI / GFF3 (todo) / GW_LABEL / STDIN?
            // add_to_dict==false, only BED and GW_LABEL files supported (iterate whole file)
            if (!add_to_dict) {
                // nullptr is an indication to iterate over everything
                while (true) {
                    auto got_line = (bool)getline(*fpu, tp);
                    if (!got_line) {
                        done = true;
                        return;
                    }
                    if (!tp.empty() && tp.back() == '\r') tp.pop_back();
                    if (skippableLine(tp)) {
                        continue;
                    }
                    std::vector<std::string> parts = Utils::split_keep_empty_str(tp, '\t');
                    if (parts.size() < 3) splitColumns(tp, parts);
                    if (parts.size() < 3 || !parseIntField(parts[1], start) || (kind == BED_NOI && !parseIntField(parts[2], stop))) {
                        std::cerr << "Warning: skipping malformed line in " << path << ": " << tp << std::endl;
                        continue;
                    }
                    chrom = parts[0];
                    chrom2 = chrom;
                    if (kind == BED_NOI) {  // bed
                        if (parts.size() > 3) {
                            rid = parts[3];
                            if (parts.size() >= 6) {
                                if (parts[5] == "+") {
                                    strand = 1;
                                } else if (parts[5] == "-") {
                                    strand = 2;
                                }
                            }
                        } else {
                            rid = std::to_string(fileIndex);
                        }
                    } else { // assume gw_label file
                        if (kind != GW_LABEL) {
                            throw std::runtime_error("Only BED or GW_LABEL files supported");
                        }

                        start = Utils::labelFilePos(parts, start);
                        stop = start + 1;
                        rid = parts[2];
                    }
                    fileIndex += 1;
                    break;
                }
                return;
            }
            // Values fetched from interval tree
            else {
                while (true) {
                    if (iter_blk != vals_end) {
                        chrom = fetch_chrom.empty() ? iter_blk->chrom : fetch_chrom;
                        chrom2 = chrom;
                        start = iter_blk->start;
                        stop = iter_blk->end;
                        rid = iter_blk->name;
                        parent = iter_blk->parent;
                        unique_id = iter_blk->unique_id;
                        vartype = iter_blk->vartype;
                        strand = iter_blk->strand;
                        variantString = iter_blk->line;
                        parts = iter_blk->parts;
                        if (parts.empty() && (kind == GFF3_NOI || kind == GTF_NOI)) {
                            splitInto(variantString.data(), variantString.size(), '\t', parts);
                        }
                        genotypes = iter_blk->genotypes;
                        colour = iter_blk->colour;
                        ++iter_blk;
                        if (kind == VCF_NOI && spansView()) {
                            continue;
                        }
                        break;
                    } else {
                        done = true;
                        break;
                    }
                }
                return;
            }

        }
        // Indexed formats below:
        if (kind == BCF_IDX) {
            while (true) {
                res = bcf_itr_next(fp, iter_q, v);
                if (res < 0) {
                    if (res < -1) {
                        std::cerr << "Error: iterating bcf file returned " << res << std::endl;
                        Notices::report("Part of " + path + " could not be read", path);
                    }
                    done = true;
                    return;
                }
                parseVcfRecord();
                if (!fetch_chrom.empty()) chrom = fetch_chrom;
                if (spansView()) {
                    continue;
                }
                break;
            }
        } else if (kind == VCF_IDX) {
            if (iter_q == nullptr) {
                done = true;
                return;
            }
            kstring_t &str = lineBuf.s;
            while (true) {
                res = tbx_itr_next(fp, idx_t, iter_q, &str);
                if (res < 0) {
                    if (res < -1) {
                        std::cerr << "Error: iterating returned code: " << res << " from file: " << path  << std::endl;
                        Notices::report("Part of " + path + " could not be read", path);
                    }
                    done = true;
                    return;
                }
                res = vcf_parse(&str, hdr, v);
                if (res < 0) {
                    if (res < -1) {
                        std::cerr << "Error: iterating returned code: " << res << " from file: " << path  << std::endl;
                        Notices::report("Part of " + path + " could not be read", path);
                    }
                    done = true;
                    return;
                }
                parseVcfRecord();
                if (!fetch_chrom.empty()) chrom = fetch_chrom;
                if (spansView()) {
                    continue;
                }
                break;
            }

        } else if (kind == BED_IDX || kind == GFF3_IDX || kind == GTF_IDX) {
            kstring_t &str = lineBuf.s;
            while (true) {
                if (iter_q != nullptr) {
                    res = tbx_itr_next(fp, idx_t, iter_q, &str);
                    if (res < 0) {
                        if (res < -1) {
                            std::cerr << "Error: iterating returned code: " << res << " from file: " << path  << std::endl;
                            Notices::report("Part of " + path + " could not be read", path);
                        }
                        done = true;
                        return;
                    }
                } else {
                    res = hts_getline(fp, '\n', &str);
                    if (res < 0) {
                        if (res < -1) {
                            std::cerr << "Error: iterating returned code: " << res << " from file: " << path  << std::endl;
                            Notices::report("Part of " + path + " could not be read", path);
                        }
                        done = true;
                        return;
                    }
                }
                if (kind == BED_IDX) {
                    splitInto(str.s, str.l, '\t', parts);
                    if (parts.size() < 3) {
                        std::cerr << "Warning: skipping malformed BED line in " << path << ": " << str.s << std::endl;
                        continue;
                    }
                    chrom = parts[0];
                    chrom2 = chrom;
                    if (!parseIntField(parts[1], start) || !parseIntField(parts[2], stop)) {
                        continue;  // a header
                    }
                    if (!fetch_chrom.empty()) chrom = chrom2 = fetch_chrom;
                    if (parts.size() > 3) {
                        rid = parts[3];
                        if (parts.size() > 5) strand = strandOf(parts[5]);
                        if (parts.size() > 8) colour = itemRgb(parts[8]);
                    } else {
                        rid = std::to_string(fileIndex);
                        fileIndex += 1;
                    }
                    vartype = "";
                    break;
                }

                splitInto(str.s, str.l, '\t', parts);
                if (parts.size() < 9) {
                    std::cerr << "Warning: skipping malformed GFF/GTF line in " << path << ": " << str.s << std::endl;
                    continue;
                }
                chrom = parts[0];
                chrom2 = chrom;
                if (!parseIntField(parts[3], start) || !parseIntField(parts[4], stop)) {
                    continue;
                }
                start -= 1;
                if (!fetch_chrom.empty()) chrom = chrom2 = fetch_chrom;
                strand = strandOf(parts[6]);
                vartype = parts[2];
                rid.clear();
                parent.clear();
                unique_id.clear();
                if (kind == GTF_IDX && !gtfRowUsed(vartype.data(), vartype.size())) {
                    continue;
                }
                // Map-free attribute parsing; the label rule is resolved once per rules string, not per line
                if (kind == GFF3_IDX) {
                    rid = resolveGff3LabelFast(parts[8], labelKey(false));
                    extractGff3Attrs(parts[8], &unique_id, nullptr, &parent, nullptr);
                } else {  // GTF_IDX
                    std::string geneId, geneName, transcriptId;
                    extractGtfAttrs(parts[8], &geneId, &geneName, &transcriptId);
                    // Precedence matches the old map-based code: transcript_id > gene_name > gene_id
                    parent = !transcriptId.empty() ? transcriptId : (!geneName.empty() ? geneName : geneId);
                    const std::string &key = labelKey(true);
                    if (key == "auto") {
                        rid = !geneName.empty() ? geneName : (!geneId.empty() ? geneId : transcriptId);
                    } else {
                        rid = resolveGtfLabelFast(parts[8], key);
                    }
                }
                break;
            }
        } else if (kind == BIGBED) {
            if (current_iter_index == num_intervals) {
                done = true;
                return;
            }
            start = (int)bigBed_entries->start[current_iter_index];
            stop = (int)bigBed_entries->end[current_iter_index];
            if (bigBed_entries->str != nullptr) {
                const char *rest = bigBed_entries->str[current_iter_index];
                parts = Utils::split(rest, '\t');
                rid.clear();
                if (bbLabelIdx > 0 && bbLabelIdx < (int)parts.size()) {
                    const std::string &g = parts[bbLabelIdx];
                    if (!g.empty() && g != "none" && g != ".") rid = g;
                }
                if (rid.empty() && !parts.empty()) rid = parts[0];
                // libBigWig omits chrom/start/end from the payload; keep the full BED
                // record so popups and terminal output see standard column positions.
                variantString = chrom;
                variantString += '\t';
                variantString += std::to_string(start);
                variantString += '\t';
                variantString += std::to_string(stop);
                if (*rest) {
                    variantString += '\t';
                    variantString += rest;
                }
            } else {
                variantString = chrom + "\t" + std::to_string(start) + "\t" + std::to_string(stop);
            }
            if (parts.size() > 5) colour = itemRgb(parts[5]);  // BED column 9, less chrom, start and end
            current_iter_index += 1;
            chrom2 = chrom;
        }
    }

    bool GwTrack::findFeature(std::string &feature, Utils::Region &region) {
        if (kind == BED_IDX) {
            htsFile *fp_temp = hts_open(path.c_str(), "r");
            if (!fp_temp) {
                std::cerr << "Error: could not open " << path << std::endl;
                return false;
            }
            kstring_t str = {0,0, nullptr};
            int fileIndex_tmp = 0;
            bool found = false;
            while (hts_getline(fp_temp, '\n', &str) >= 0) {
                splitInto(str.s, str.l, '\t', parts);
                if (parts.size() < 3) {
                    continue;
                }
                if (parts.size() > 3) {
                    rid = parts[3];
                } else {
                    rid = std::to_string(fileIndex_tmp);
                    fileIndex_tmp += 1;
                }
                if (rid == feature) {
                    region.chrom = parts[0];
                    if (!parseIntField(parts[1], region.start) || !parseIntField(parts[2], region.end)) continue;
                    region.markers = {{region.start, region.end}};
                    found = true;
                    break;
                }
            }
            if (str.s) free(str.s);
            hts_close(fp_temp);
            return found;
        } else if (kind == BCF_IDX || kind == VCF_IDX) {
            htsFile *fp2 = bcf_open(path.c_str(), "r");
            if (!fp2) {
                std::cerr << "Error: could not open " << path << std::endl;
                return false;
            }
            bcf_hdr_t *hdr2 = bcf_hdr_read(fp2);
            if (!hdr2) {
                std::cerr << "Error: could not open header of " << path << std::endl;
                bcf_close(fp2);
                return false;
            }
            bcf1_t *v2 = bcf_init1();
            v2->max_unpack = BCF_UN_INFO;
            bool found = false;
            while (bcf_read(fp2, hdr2, v2) >= 0) {
                std::string id_temp;
                bcf_unpack(v2, BCF_UN_INFO);
                id_temp = v2->d.id;
                if (id_temp == feature) {
                    region.chrom = bcf_hdr_id2name(hdr2, v2->rid);
                    region.start = (int)v2->pos;
                    region.end = vcfReferenceEnd(hdr2, v2);
                    region.markers = {{region.start, region.end}};
                    found = true;
                    break;
                }
            }
            bcf_destroy1(v2);
            bcf_hdr_destroy(hdr2);
            bcf_close(fp2);
            return found;
        } else if (kind > BCF_IDX) {

            for (auto &chrom_blocks : allBlocks) {
                for (int i = (int)chrom_blocks.second.data.size() - 1; i >= 0; --i) {
                    auto& b = chrom_blocks.second.data[i];
                    if (b.name.find(feature) != std::string::npos) {
                        region.chrom = b.chrom;
                        region.start = b.start;
                        region.end = b.end;
                        region.markers = {{b.start, b.end}};
                        return true;
                    }
                }
            }
        }
        return false;
    }

    void GwTrack::printTargetRecord(const Utils::Label &want) {
        std::string chrm = want.chrom;
        if (kind == BCF_IDX) {
            print_BCF_IDX(idx_v, hdr, want, fp, variantString);
        } else if (kind == VCF_NOI) {
            print_VCF_NOI(path, want, variantString);
        } else if (kind == VCF_IDX) {
            print_VCF_IDX(path, want, variantString);
        } else if (kind == BED_IDX) {
            print_BED_IDX(path, chrm, want.pos, variantString);
        } else if (blocksFor(chrm)) {
            print_cached(overlappingBlocks, chrm, want.pos, false, variantString);
        }
    }

    bool searchTracks(std::vector<GwTrack> &tracks, std::string &feature, Utils::Region &region) {
        for (auto &track : tracks) {
            if (track.findFeature(feature, region)) {
                region.start = std::max(0, region.start - 100);
                region.end = region.end + 100;
                return true;
            }
        }
        return false;
    }

    void saveVcf(std::string &input_vcf_path, std::string &output_vcf_path, std::string &labels_path) {
        std::string variantFilename;
        std::filesystem::path fsp(input_vcf_path);
    #if defined(_WIN32) || defined(_WIN64)
        std::wstring ws = fsp.filename().wstring();  // keep the path temporary's buffer alive
            std::string p(ws.begin(), ws.end());
            variantFilename = p;
    #else
        variantFilename = fsp.filename();
    #endif

        if (Utils::samePath(input_vcf_path, output_vcf_path) || Utils::samePath(labels_path, output_vcf_path)) {
            throw std::runtime_error("--out-vcf is one of the input files, choose another path: " + output_vcf_path);
        }
        // A FILTER name can not hold spaces, commas, semicolons, quotes or angle brackets, or be "0" or "."
        auto filterName = [](std::string l) {
            for (char &c : l) {
                if (std::isspace((unsigned char)c) || c == ';' || c == ',' || c == '"' || c == '<' || c == '>' || c == '=') c = '_';
            }
            return (l == "0" || l == ".") ? "label_" + l : l;
        };

        Utils::LabelMap labels;
        ankerl::unordered_dense::set<std::string> filterNames;
        std::istringstream labelText;
        if (Utils::isRemote(labels_path)) {
#if !defined(__EMSCRIPTEN__)
            labelText.str(Utils::fetchOnlineFileContent(labels_path));
#endif
        } else {
            std::ifstream in(labels_path, std::ios::binary);
            if (!in) throw std::runtime_error("could not open the label file " + labels_path);
            std::stringstream all;
            all << in.rdbuf();
            labelText.str(all.str());
        }
        std::string s, none;
        std::vector<std::string> noChoices;
        while (std::getline(labelText, s)) {
            if (Utils::startsWith(s, "#")) continue;
            // empty fields are kept, so the columns line up when labelled_date is blank
            std::vector<std::string> cols = *Utils::split_keep_empty(s, '\t');
            if (cols.size() < 7 || (cols[6] != variantFilename && cols[6] != input_vcf_path)) continue;
            char *end = nullptr;
            const long pos = std::strtol(cols[1].c_str(), &end, 10);
            if (cols[1].empty() || *end != '\0' || cols[3].empty()) continue;  // no position, or not labelled
            Utils::Label l = Utils::makeLabel(cols[0], Utils::labelFilePos(cols, pos), cols[3], noChoices, cols[2], cols[4], cols[5], false, false, none);
            if (cols.size() > 8 && cols[8] != ".") l.alleles = cols[8];
            labels.put(l);
            filterNames.insert(filterName(cols[3]));
        }

        HGW::VCFfile input_vcf;
        input_vcf.open(input_vcf_path);
        bcf_hdr_t *new_hdr = bcf_hdr_dup(input_vcf.hdr);
        htsFile *fp_out = nullptr;
        auto cleanUp = [&]() {
            for (auto &rec : input_vcf.lines) bcf_destroy1(rec);
            input_vcf.lines.clear();
            bcf_destroy1(input_vcf.v);
            bcf_hdr_destroy(input_vcf.hdr);
            if (input_vcf.kind == BCF_IDX && input_vcf.idx_v) hts_idx_destroy(input_vcf.idx_v);
            else if (input_vcf.kind == VCF_IDX && input_vcf.idx_t) tbx_destroy(input_vcf.idx_t);
            input_vcf.idx_v = nullptr;
            input_vcf.idx_t = nullptr;
            bcf_close(input_vcf.fp);
            input_vcf.fp = nullptr;
            if (new_hdr) bcf_hdr_destroy(new_hdr);
        };
        auto fail = [&](const std::string &why) {
            if (fp_out) bcf_close(fp_out);
            cleanUp();
            throw std::runtime_error(why);
        };
        if (!new_hdr || bcf_hdr_append(new_hdr, "##source=GW") < 0) fail("could not prepare the VCF header");
        for (const auto &l: filterNames) {
            if (bcf_hdr_idinfo_exists(new_hdr, BCF_HL_FLT, bcf_hdr_id2int(new_hdr, BCF_DT_ID, l.c_str()))) continue;
            const std::string line = "##FILTER=<ID=" + l + ",Description=\"GW custom label\">";
            if (bcf_hdr_append(new_hdr, line.c_str()) < 0) fail("could not add the label " + l + " to the VCF header");
        }
        bcf_hdr_append(new_hdr, "##INFO=<ID=GW_DATE,Number=1,Type=String,Description=\"Date of GW label\">");
        bcf_hdr_append(new_hdr, "##INFO=<ID=GW_PREV,Number=1,Type=String,Description=\"FILTER before the GW label, several joined by |\">");
        if (bcf_hdr_sync(new_hdr) < 0) fail("could not prepare the VCF header");

        // The format follows the file name, as bcftools does
        const char *outMode = Utils::endsWith(output_vcf_path, ".bcf") ? "wb"
                            : Utils::endsWith(output_vcf_path, ".gz") || Utils::endsWith(output_vcf_path, ".bgz") ? "wz" : "w";
        fp_out = bcf_open(output_vcf_path.c_str(), outMode);
        if (!fp_out) fail("could not write " + output_vcf_path);
        if (bcf_hdr_write(fp_out, new_hdr) < 0) fail("could not write the VCF header to " + output_vcf_path);

        while (true) {
            input_vcf.next();
            if (input_vcf.done) break;
            bcf1_t *rec = input_vcf.v;
            const Utils::Label *l = labels.find(input_vcf.chrom, input_vcf.start, input_vcf.rid, input_vcf.alleles);
            if (l) {
                const std::string name = filterName(l->current());
                std::string previous;
                for (int i = 0; i < rec->d.n_flt; ++i) {
                    if (i) previous += '|';
                    previous += bcf_hdr_int2id(input_vcf.hdr, BCF_DT_ID, rec->d.flt[i]);
                }
                if (previous.empty()) previous = ".";
                if (previous != name) {
                    int filter_id = bcf_hdr_id2int(new_hdr, BCF_DT_ID, name.c_str());
                    if (bcf_update_filter(new_hdr, rec, &filter_id, 1) < 0) fail("could not set the FILTER of " + input_vcf.rid);
                }
                if (!l->savedDate.empty()
                    && (bcf_update_info_string(new_hdr, rec, "GW_PREV", previous.c_str()) < 0
                        || bcf_update_info_string(new_hdr, rec, "GW_DATE", l->savedDate.c_str()) < 0)) {
                    fail("could not add GW_PREV and GW_DATE to " + input_vcf.rid);
                }
            }
            if (bcf_write(fp_out, new_hdr, rec) < 0) fail("could not write a record to " + output_vcf_path);
        }
        const bool closed = bcf_close(fp_out) == 0;
        fp_out = nullptr;
        cleanUp();
        if (!closed) throw std::runtime_error("could not finish writing " + output_vcf_path);
    }

    GwVariantTrack::GwVariantTrack(std::string &path, bool cacheStdin, Themes::IniOptions *t_opts, int endIndex,
                                   std::vector<std::string> &t_labelChoices,
                                   std::shared_ptr<Utils::LabelMap> t_inputLabels,
                                   std::shared_ptr< ankerl::unordered_dense::set<std::string>> t_seenLabels) {

        labelChoices = t_labelChoices;
        inputLabels = t_inputLabels;
        mouseOverTileIndex = -1;
        blockStart = 0;
        m_opts = t_opts;

        std::filesystem::path fsp(path);
#if defined(_WIN32) || defined(_WIN64)
        std::wstring ws = fsp.filename().wstring();  // keep the path temporary's buffer alive
        std::string p(ws.begin(), ws.end());
        fileName = p;
#else
        fileName = fsp.filename();
#endif


        if (cacheStdin || Utils::endsWith(Online::typedName(path), ".vcf") ||
            Utils::endsWith(Online::typedName(path), ".vcf.gz") ||
            Utils::endsWith(Online::typedName(path), ".vcf.bgz") ||
            Utils::endsWith(Online::typedName(path), ".bcf")) {
            variantTrack.done = true;
            vcf.done = false;
            type = VCF;
            vcf.seenLabels = t_seenLabels;
            vcf.cacheStdin = cacheStdin;
            vcf.label_to_parse = m_opts->parse_label.c_str();
            vcf.filters = m_opts->vcf_filters;
            vcf.open(path);
            if (endIndex > 0) {
                nextN(endIndex);
            }
            blockStart = endIndex;
        } else if (Utils::endsWith(Online::typedName(path), ".png") || Utils::endsWith(Online::typedName(path), ".png'") || Utils::endsWith(Online::typedName(path), ".png\"")) {
            type = IMAGES;
            image_glob = glob_cpp::glob(path);
            if (image_glob.empty()) {
                std::cerr << "Warning: no images found with pattern: " << path << std::endl;
            }

        } else {  // bed file or labels file, or some other tsv
            type = GW_TRACK;
            vcf.done = true;
            variantTrack.done = false;
            variantTrack.track_label_parser_rules = m_opts->track_label_parser_rules;
            variantTrack.open(path, false);
            if (variantTrack.kind != BED_NOI && variantTrack.kind != BED_IDX && variantTrack.kind != GW_LABEL) {
                throw std::runtime_error("only VCF, BCF, BED, label and .png files can be opened as variants: " + path);
            }
            variantTrack.fetch(nullptr);  // initialize iterators
            if (endIndex > 0) {
                nextN(endIndex);
            }
            blockStart = endIndex;
        }
        this->path = path;
        init = true;
    }

    unsigned long GwVariantTrack::nextSerial() {
        static unsigned long last = 0;
        return ++last;
    }

    GwVariantTrack::~GwVariantTrack() {

    }

    void GwVariantTrack::nextN(int number) {
        if (number == 0 || type == IMAGES) {
            return;
        }
        while (!trackDone()) {
            for (int i=0; i < number; ++i) {
                if (type == VCF) {
                    vcf.next();
                    if (trackDone()) {
                        break;
                    }
                    this->appendVariantSite(vcf.chrom, vcf.start, vcf.chrom2, vcf.stop, vcf.rid, vcf.label, vcf.vartype,
                                            vcf.alleles, vcf.genotypeString(maxGenotypeSamples));
                } else {
                    variantTrack.next();
                    if (trackDone()) {
                        break;
                    }
                    std::string label;
                    this->appendVariantSite(variantTrack.chrom, variantTrack.start, variantTrack.chrom2,
                                      variantTrack.stop, variantTrack.rid, label, variantTrack.vartype);
                }
            }
            break;
        }
    }

    void GwVariantTrack::iterateToIndex(int targetIndex) {
        int currentIndex = multiRegions.size();
        if (targetIndex > currentIndex) {
            nextN(targetIndex - currentIndex);
        }
    }

    // gets called when new image tiles are loaded (pngs), labels are parsed from filenames if possible
    // variant id is either recorded in the filename, or else is the whole filename
    void GwVariantTrack::appendImageLabels(int startIdx, int number) {
        // rid is the file name for an image
        std::string empty_comment;
        for (int i=startIdx; i < startIdx + number; ++i) {
            if (i < (int)multiLabels.size()) {
                continue;
            }
            if (i >= (int)image_glob.size()) {
                break;
            }
            std::vector<Utils::Region> rt;
            Utils::FileNameInfo info = Utils::parseFilenameInfo(image_glob[i]);
            std::string key = (info.rid.empty()) ? info.fileName : info.rid;
            std::string label;
            if (const Utils::Label *saved = inputLabels->find(info.chrom, info.pos, key, "")) {
                multiLabels.push_back(*saved);
            } else {
                multiLabels.push_back(Utils::makeLabel(info.chrom, info.pos, label, labelChoices, key, info.varType, "", false, false, empty_comment));
            }
        }
    }

    void GwVariantTrack::appendSearchMatches(const std::string &query) {
        if (query.empty() || type == IMAGES) {
            return;
        }

        std::string trimmed = query;
        Utils::trim(trimmed);
        if (trimmed.empty()) {
            return;
        }

        std::unordered_set<std::string> seen;
        seen.reserve(multiLabels.size() + 32);
        for (size_t i = 0; i < multiLabels.size(); ++i) {
            const auto &lbl = multiLabels[i];
            seen.insert(makeVariantSearchKey(lbl.chrom, lbl.pos, lbl.variantId, lbl.alleles));
        }

        std::optional<Utils::Region> queryRegion;
        try {
            Utils::Region parsed = Utils::parseRegion(trimmed);
            if (regionLooksSpecific(parsed, trimmed)) {
                queryRegion = parsed;
            }
        } catch (...) {
        }
        std::string queryLower = toLowerCopy(trimmed);

        HGW::VCFfile *genotypeSource = nullptr;  // the reader positioned on the record being tested
        auto appendIfMatch = [&](std::string &chrom, long start, std::string &chrom2, long stop,
                                 std::string &rid, std::string &label, std::string &vartype) {
            bool keep = false;
            if (queryRegion.has_value()) {
                keep = regionOverlapsVariant(*queryRegion, chrom, start, stop, chrom2);
            }
            if (!keep) {
                keep = textMatchesQuery(queryLower, {
                    rid,
                    label,
                    vartype,
                    chrom,
                    chrom2,
                    chrom + ":" + std::to_string(start + 1),
                    chrom2.empty() ? "" : (chrom2 + ":" + std::to_string(stop))
                });
            }
            if (!keep) {
                return;
            }
            std::string key = makeVariantSearchKey(chrom, start, rid, genotypeSource ? genotypeSource->alleles : "");
            if (seen.find(key) != seen.end()) {
                return;
            }
            seen.insert(key);
            appendVariantSite(chrom, start, chrom2, stop, rid, label, vartype,
                              genotypeSource ? genotypeSource->alleles : "", genotypeSource ? genotypeSource->genotypeString(maxGenotypeSamples) : "");
        };

        if (type == VCF) {
            HGW::VCFfile reader;
            reader.cacheStdin = false;
            reader.label_to_parse = m_opts->parse_label.c_str();
            reader.filters = m_opts->vcf_filters;
            reader.open(path);
            genotypeSource = &reader;
            while (!reader.done) {
                reader.next();
                if (reader.done) {
                    break;
                }
                appendIfMatch(reader.chrom, reader.start, reader.chrom2, reader.stop,
                              reader.rid, reader.label, reader.vartype);
            }
            return;
        }

        HGW::GwTrack reader;
        reader.track_label_parser_rules = variantTrack.track_label_parser_rules;
        reader.open(path, false);
        reader.fetch(nullptr);
        while (!reader.done) {
            reader.next();
            if (reader.done) {
                break;
            }
            std::string label = reader.gene_name;
            appendIfMatch(reader.chrom, reader.start, reader.chrom2, reader.stop,
                          reader.rid, label, reader.vartype);
        }
    }

    void GwVariantTrack::appendVariantSite(std::string &chrom, long start, std::string &chrom2, long stop, std::string &rid, std::string &label, std::string &vartype,
                                           const std::string &alleles, const std::string &genotypes) {
        const long rlen = std::abs(stop - start);  // the mate of a breakend may come first
        std::vector<Utils::Region> v;
        bool isTrans = chrom != chrom2;
        Utils::Region* r1; Utils::Region* r2;
        std::string empty_comment;
        if (!isTrans && rlen <= m_opts->split_view_size) {
            v.resize(1);
            r1 = & v[0];
            r1->chrom = chrom;
            const long first = std::min(start, stop), last = std::max(start, stop);
            r1->start = (1 > first - m_opts->pad) ? 1 : first - m_opts->pad;
            r1->end = last + m_opts->pad;
            r1->markers = {{first, last}};
        } else {
            v.resize(2);
            r1 = &v[0];
            r1->chrom = chrom;
            r1->start = (1 > start - m_opts->pad) ? 1 : start - m_opts->pad;
            r1->end = start + m_opts->pad;
            r1->markers = {{start, start}};
            r2 = &v[1];
            r2->chrom = chrom2;
            r2->start = (1 > stop - m_opts->pad) ? 1 : stop - m_opts->pad;
            r2->end = stop + m_opts->pad;
            r2->markers = {{stop, stop}};
        }
        multiRegions.push_back(v);
        if (const Utils::Label *saved = inputLabels->find(chrom, start, rid, alleles)) {
            multiLabels.push_back(*saved);
        } else {
            multiLabels.push_back(Utils::makeLabel(chrom, start, label, labelChoices, rid, vartype, "", false, false, empty_comment));
        }
        multiLabels.back().alleles = alleles;
        multiLabels.back().genotypes = genotypes;
    }

    void collectGFFTrackData(HGW::GwTrack &trk, std::vector<Utils::TrackBlock> &features) {
        // For GFF convert all child features into TrackBlocks
        ankerl::unordered_dense::map< std::string, std::vector< std::shared_ptr<Utils::GFFTrackBlock> > > gffParentMap;
        std::vector< std::shared_ptr<Utils::GFFTrackBlock> > gffBlocks;
        std::vector<Utils::TrackBlock> alone;  // features with no parent
        while (true) {
            trk.next();
            if (trk.done) {
                break;
            }
            if (trk.parent.empty()) {
                // Drawn itself if nothing in view belongs to it. Records of whole sequences are not
                if (trk.vartype != "region" && trk.vartype != "chromosome" && trk.vartype != "contig" &&
                    trk.vartype != "scaffold" && trk.vartype != "supercontig") {
                    Utils::TrackBlock b;
                    b.chrom = trk.chrom;
                    b.start = trk.start;
                    b.end = trk.stop;
                    b.name = !trk.rid.empty() ? trk.rid : trk.vartype;
                    b.unique_id = trk.unique_id;
                    b.vartype = trk.vartype;
                    b.strand = trk.strand;
                    b.parts = trk.parts;
                    b.parts.push_back("\n");
                    b.s = {b.start};
                    b.e = {b.end};
                    b.drawThickness = {2};
                    b.anyToDraw = true;
                    alone.push_back(std::move(b));
                }
                continue;
            }
            gffBlocks.push_back(std::make_shared<Utils::GFFTrackBlock>());
            std::shared_ptr<Utils::GFFTrackBlock> g = gffBlocks.back();
            g->chrom = trk.chrom;
            g->start = trk.start;
            g->end = trk.stop;
            if (!trk.rid.empty()) {
               g->name = trk.rid;
            } else {
               g->name = trk.parent;
            }
            g->vartype = trk.vartype;
            g->strand = trk.strand;  // assume all on same strand
            g->parts = std::move(trk.parts);  // iterator scratch, refilled by next()
            trk.parts.clear();
            if (trk.parent.find(',') != std::string::npos) {  // shared by several, e.g. Parent=t1,t2
                for (const auto &one : Utils::split(trk.parent, ',')) {
                    auto copy = std::make_shared<Utils::GFFTrackBlock>(*g);
                    if (copy->name == trk.parent) copy->name = one;
                    gffParentMap[one].push_back(std::move(copy));
                }
            } else {
                gffParentMap[trk.parent].push_back(std::move(g));
            }
        }
        
        features.resize(gffParentMap.size());
        int i = 0;
        for (auto &pg : gffParentMap) {
            int j = 0;
            Utils::TrackBlock &track = features[i];
            // std::sort(pg.second.begin(), pg.second.end(),
            //           [](const std::shared_ptr<Utils::GFFTrackBlock> &a, const std::shared_ptr<Utils::GFFTrackBlock> &b)-> bool
            //           { return ( (a->start < b->start) || 
            //             (a->start == b->start && (a->end < b->end || a->vartype != "exon")
            //           ));
            //           });
            std::sort(pg.second.begin(), pg.second.end(),
          [](const std::shared_ptr<Utils::GFFTrackBlock> &a, const std::shared_ptr<Utils::GFFTrackBlock> &b)-> bool
          { 
              return ( (a->start < b->start) || 
                       (a->start == b->start && 
                        ((a->end < b->end) || 
                         (a->end == b->end && a->vartype != "exon" && b->vartype == "exon")
                        )
                       )
              );
          });

            track.anyToDraw = false;
            bool between_codons = false;
            for (auto &g: pg.second) {
                if (j == 0) {
                    track.chrom = g->chrom;
                    track.start = g->start;
                    track.name = g->name;

                    if (!track.name.empty() && track.name.front() == '"') {
                        track.name.erase(0, 1);
                    }
                    if (!track.name.empty() && track.name.back() == '"') {
                        track.name.erase(track.name.size() - 1, 1);
                    }
                    track.parent = pg.first;
                    if (!track.parent.empty() && track.parent.front() == '"') {
                        track.parent.erase(0, 1);
                    }
                    if (!track.parent.empty() && track.parent.back() == '"') {
                        track.parent.erase(track.parent.size() - 1, 1);
                    }
                    track.end = g->end;
                    track.strand = g->strand;

                } else if (g->end > track.end) {
                    track.end = g->end;
                }
                // GTF and GENCODE leave the stop codon out of the CDS rows; it is added so it is translated
                if (g->vartype == "CDS" || g->vartype == "stop_codon") {
                    // Phase is read before the child's columns are moved below
                    const char ph = g->parts.size() > 7 && !g->parts[7].empty() ? g->parts[7][0] : '.';
                    track.cdsS.push_back(g->start);
                    track.cdsE.push_back(g->end);
                    track.cdsPhase.push_back((int8_t)(ph >= '0' && ph <= '2' ? ph - '0' : -1));
                }
                // gffBlocks is local, so the child's fields can be moved rather than copied
                track.parts.insert(track.parts.end(), std::make_move_iterator(g->parts.begin()),
                                   std::make_move_iterator(g->parts.end()));
                track.parts.push_back("\n");
                track.s.push_back(g->start);
                track.e.push_back(g->end);

                if (g->vartype == "CDS") {
                    track.anyToDraw = true;
                    track.drawThickness.push_back(2);  // fat line
                } else if (g->vartype == "gene") {
                    track.drawThickness.push_back(3);  // border only
                } else if (g->vartype == "exon" || g->vartype == "mRNA" || g->vartype == "gene") {
                    track.drawThickness.push_back(2);  // no line
                    if (!track.anyToDraw) { track.anyToDraw = true; }
                } else if (g->vartype == "start_codon") {
                    between_codons = !between_codons;
                    track.coding_start = g->start;
                    track.drawThickness.push_back(0);
                } else if (g->vartype == "stop_codon") {
                    between_codons = !between_codons;
                    track.coding_end = g->end;
                    track.drawThickness.push_back(0);
                } else {
                    track.drawThickness.push_back(1);
                    if (!track.anyToDraw) { track.anyToDraw = true; }
                }
                j += 1;
            }
            i += 1;
        }
        for (auto &b : alone) {
            if (b.unique_id.empty() || !gffParentMap.contains(b.unique_id)) features.push_back(std::move(b));
        }
    }

    void collectTrackData(HGW::GwTrack &trk, std::vector<Utils::TrackBlock> &features) {
        bool isVCF = trk.kind == HGW::VCF_NOI || trk.kind == HGW::BCF_IDX || trk.kind == HGW::VCF_IDX;
        std::vector<std::string> lens, starts;  // reused across features
        while (true) {
            trk.next();
            if (trk.done) {
                break;
            }
            // check for big bed. BED_IDX will already be split, BED_NOI is split here
            if (trk.kind == HGW::BED_NOI) {
                trk.parts.clear();
                Utils::split(trk.variantString, '\t', trk.parts);
            }
            features.resize(features.size() + 1);
            Utils::TrackBlock *b = &features.back();
            b->chrom = trk.chrom;
            b->name = trk.rid;
            b->start = trk.start;
            b->end = trk.stop;
            // trk.variantString/trk.parts are per-feature iterator scratch, refilled by next(): move instead of copy
            b->line = std::move(trk.variantString);
            b->parts = std::move(trk.parts);
            trk.variantString.clear();
            trk.parts.clear();
            const std::vector<std::string> &parts = b->parts;
            b->anyToDraw = true;
            b->strand = trk.strand;
            b->colour = trk.colour;

            if (isVCF) {
                b->vartype = trk.vartype;
                b->genotypes = std::move(trk.genotypes);
                trk.genotypes.clear();
            }
            if (trk.kind == BIGBED) {
                if (parts.size() > 2) {
                if (parts[2] == "+") {
                    b->strand = 1;
                } else if (parts[2] == "-") {
                    b->strand = 2;
                } else {
                    b->strand = 0;
                }
                }
            }
            bool tryBed12 = false;
            size_t thickStartIdx = 6;
            size_t thickEndIdx = 7;
            size_t blockSizesIdx = 10;
            size_t blockStartsIdx = 11;
            if (trk.kind == BIGBED) {
                // libBigWig returns the payload after chrom/start/end, so BED12-style
                // columns are shifted left by 3 compared with plain BED records.
                tryBed12 = parts.size() >= 9;
                thickStartIdx = 3;
                thickEndIdx = 4;
                blockSizesIdx = 7;
                blockStartsIdx = 8;
            } else {
                tryBed12 = !parts.empty() && parts.size() >= 12;
            }
            if (tryBed12) {
                lens.clear();
                starts.clear();
                Utils::split(parts[blockSizesIdx], ',', lens);
                Utils::split(parts[blockStartsIdx], ',', starts);
                if (starts.size() != lens.size()) {
                    continue;
                }
                int target = (int)lens.size();
                int gene_start = trk.start;
                int thickStart, thickEnd;
                try {
                    thickStart = std::stoi(parts[thickStartIdx]);
                    thickEnd = (std::stoi(parts[thickEndIdx]));
                } catch (...) {
                    continue;
                }
                b->drawThickness.resize(target, 0);
                if (thickEnd > thickStart) {
                    // CDS bounds: exons holding the start/stop codon are split at them when drawn
                    b->coding_start = thickStart;
                    b->coding_end = thickEnd;
                }
                thickEnd = (thickEnd == thickStart) ? trk.stop : thickEnd;
                for (int i=0; i < target; ++i) {
                    int s, e;
                    try {
                        s = gene_start + std::stoi(starts[i]);
                        e = s + std::stoi(lens[i]);
                    } catch (...) {
                        break;
                    }
                    if (s >= thickStart && e <= thickEnd) {
                        b->drawThickness[i] = 2;
                    } else {
                        b->drawThickness[i] = 1;
                    }
                    if (b->coding_start >= 0 && std::max(s, b->coding_start) < std::min(e, b->coding_end)) {
                        b->cdsS.push_back(std::max(s, b->coding_start));
                        b->cdsE.push_back(std::min(e, b->coding_end));
                        b->cdsPhase.push_back(-1);
                    }
                    b->s.push_back(s);
                    b->e.push_back(e);

                }
            }
        }
    }

}
