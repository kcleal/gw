// pangenome.cpp
// Reads pangenome bubbles from a deconstructed VCF (see pangenome.h).

#include "pangenome.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <functional>
#include <unordered_set>
#include <unordered_map>

#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "online/online_files.h"
#include "utils.h"

namespace Pangenome {

    struct Source::Handles {
        htsFile* fp{nullptr};
        bcf_hdr_t* hdr{nullptr};
        tbx_t* tbx{nullptr};
    };

    Source::~Source() {
        if (!h) return;
        if (h->tbx) tbx_destroy(h->tbx);
        if (h->hdr) bcf_hdr_destroy(h->hdr);
        if (h->fp) hts_close(h->fp);
        delete h;
    }

    bool Source::open(const std::string& p, const std::string& cacheDir) {
        std::lock_guard<std::mutex> lock(mutex);
        path = p;
        h = new Handles();
        std::string file = p;  // what is read; the same as p, except in the browser
#ifdef __EMSCRIPTEN__
        // The browser's HTSlib cannot open web addresses: GW streams the file, and its index, itself
        file = resolve_genome_path(p);
        if (file.empty()) { error = "could not stream " + p; return false; }
#endif
        h->fp = hts_open(file.c_str(), "r");
        if (!h->fp) { error = "could not open " + p; return false; }
        h->hdr = bcf_hdr_read(h->fp);
        if (!h->hdr) { error = "not a VCF: " + p; return false; }
        if (file.find("://") != std::string::npos && !cacheDir.empty()) {
            // A remote file's index is fetched once and kept in the GW downloads folder, not
            // dropped into whichever folder GW was started from
            std::string base = p.substr(p.find_last_of('/') + 1);
            const std::string cached = (std::filesystem::path(cacheDir) / (base + "." + std::to_string(std::hash<std::string>{}(p) % 1000000007ULL) + ".tbi")).string();
            std::error_code ec;
            if (std::filesystem::exists(cached, ec)) h->tbx = tbx_index_load3(p.c_str(), cached.c_str(), 0);
            if (!h->tbx) {
                h->tbx = tbx_index_load3(p.c_str(), Online::indexPath(p), 0);
                if (h->tbx) {
                    std::filesystem::create_directories(cacheDir, ec);
                    if (hts_idx_save_as(h->tbx->idx, nullptr, cached.c_str(), HTS_FMT_TBI) < 0) std::filesystem::remove(cached, ec);
                }
            }
        } else {
            h->tbx = tbx_index_load2(file.c_str(), Online::indexPath(file));
        }
        if (!h->tbx) { error = "needs a VCF compressed with bgzip and indexed with 'tabix -p vcf'"; return false; }
        hasLevels = bcf_hdr_id2int(h->hdr, BCF_DT_ID, "LV") >= 0;
        graph = hasLevels || bcf_hdr_id2int(h->hdr, BCF_DT_ID, "AT") >= 0;
        const int n = samples = bcf_hdr_nsamples(h->hdr);
        if (n == 0) { error = "the VCF has no samples, so there are no haplotypes to compare with"; return false; }
        // How many haplotypes a sample has. The start of a file, or a sex chromosome, may have one
        // where the rest has two, so it is one only if that is so in several places
        bool published = false;
        for (const auto& pub : publishedAll()) published |= pub.url == p;
        if (!published) {
            bcf1_t* rec = bcf_init();
            kstring_t line = KS_INITIALIZE;
            int32_t* gts = nullptr;
            int ngts = 0, most = 0, nseq = 0;
            const char** seqs = tbx_seqnames(h->tbx, &nseq);
            for (int k = 0; k < std::min(nseq, 5) * 2 && most < 2; ++k) {
                const int id = bcf_hdr_name2id(h->hdr, seqs[k / 2]);
                const hts_pos_t len = id >= 0 && h->hdr->id[BCF_DT_CTG][id].val ? (hts_pos_t)h->hdr->id[BCF_DT_CTG][id].val->info[0] : 0;
                if (k % 2 == 0 && len == 0) continue;
                // A quarter of the way along, else whatever comes first
                hts_itr_t* itr = tbx_itr_queryi(h->tbx, tbx_name2id(h->tbx, seqs[k / 2]), k % 2 ? 0 : len / 4, k % 2 ? HTS_POS_MAX : len / 4 + 1000000);
                for (int i = 0; itr && i < 20 && tbx_itr_next(h->fp, h->tbx, itr, &line) >= 0; ++i) {
                    if (vcf_parse(&line, h->hdr, rec) < 0) continue;
                    const int got = bcf_get_genotypes(h->hdr, rec, &gts, &ngts), per = got / n;
                    for (int s = 0; s < n && got > 0; ++s)
                        for (int j = 0; j < per && gts[s * per + j] != bcf_int32_vector_end; ++j)
                            if (!bcf_gt_is_missing(gts[s * per + j])) most = std::max(most, j + 1);
                }
                if (itr) hts_itr_destroy(itr);
            }
            free(seqs);
            free(gts);
            ks_free(&line);
            bcf_destroy(rec);
            if (most > 0) ploidy = std::min(most, 8);
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < ploidy; ++j)
                haplotypes.push_back(ploidy == 1 ? std::string(h->hdr->samples[i]) : std::string(h->hdr->samples[i]) + "#" + std::to_string(j + 1));
        hasData.assign(haplotypes.size(), 0);
        return true;
    }

    std::shared_ptr<Window> Source::read(const std::string& chrom, int start, int end, const std::atomic<bool>* cancel) {
        auto w = std::make_shared<Window>();
        w->chrom = chrom;
        w->start = std::max(0, start);
        w->end = end;
        w->graph = graph;
        std::lock_guard<std::mutex> lock(mutex);
        if (!h || !h->tbx) { w->error = error.empty() ? "not open" : error; return w; }
        int tid = tbx_name2id(h->tbx, chrom.c_str());
        if (tid < 0) {
            const std::string other = chrom.compare(0, 3, "chr") == 0 ? chrom.substr(3) : "chr" + chrom;
            tid = tbx_name2id(h->tbx, other.c_str());
        }
        if (tid < 0) return w;  // nothing on this chromosome
        hts_itr_t* itr = tbx_itr_queryi(h->tbx, tid, w->start, w->end);
        if (!itr) return w;
        bcf1_t* rec = bcf_init();
        kstring_t line = KS_INITIALIZE;
        int32_t* gts = nullptr; int ngts = 0;
        int32_t* lv = nullptr; int nlv = 0;
        char* ps = nullptr; int nps = 0;
        char* at = nullptr; int nat = 0;
        size_t seqBytes = 0;
        const size_t seqBudget = 256u << 20;  // of allele sequence kept for one window
        const int nsmpl = bcf_hdr_nsamples(h->hdr);
        const int nhap = (int)haplotypes.size();
        int32_t* num = nullptr; int nnum = 0;
        long together = 0, apart = 0;  // genotypes of two alleles, phased and not
        while (tbx_itr_next(h->fp, h->tbx, itr, &line) >= 0) {
            if (cancel && cancel->load()) { w->error = "cancelled"; break; }
            if (vcf_parse(&line, h->hdr, rec) < 0) continue;
            bcf_unpack(rec, BCF_UN_ALL);
            if (rec->n_allele < 2) continue;
            Bubble b;
            b.id = rec->d.id ? rec->d.id : "";
            // An allele given by name: its size where that is told. Those that cannot be laid out
            // (<INV>, a breakend) say nothing of the haplotypes with them; '*' is told by another record
            bool named = false, any = false;
            std::vector<int8_t> skip(rec->n_allele, 0);
            std::vector<int> size(rec->n_allele, -1);
            for (int a = 1; a < rec->n_allele; ++a) {
                const char* s = rec->d.allele[a];
                if (*s == '*') { skip[a] = 2; continue; }
                if (*s != '<' && !std::strpbrk(s, "[].")) { any = true; continue; }
                named = true;
                skip[a] = 1;
                int len = -1;
                if (bcf_get_info_int32(h->hdr, rec, "SVLEN", &num, &nnum) >= 1) len = std::abs(num[0]);
                const bool del = std::strncmp(s, "<DEL", 4) == 0 || std::strcmp(s, "<CN0>") == 0;
                if (del && rec->rlen > 1) len = 0;
                else if (std::strncmp(s, "<DUP", 4) == 0 && len <= 0) len = (int)rec->rlen - 1;
                else if (del || (std::strncmp(s, "<INS", 4) != 0 && std::strncmp(s, "<DUP", 4) != 0)) len = -1;
                if (len == 0 && !del) len = -1;
                if (len >= 0) { size[a] = len; skip[a] = 0; any = true; }
            }
            if (!any) continue;
            // The base all alleles start with is the anchor before an indel: drop it
            size_t trim = 0;
            {
                size_t shortest = SIZE_MAX;
                for (int a = 0; a < rec->n_allele; ++a) shortest = std::min(shortest, std::strlen(rec->d.allele[a]));
                bool differ = false;
                for (int a = 1; a < rec->n_allele; ++a) differ |= std::strlen(rec->d.allele[a]) != std::strlen(rec->d.allele[0]);
                if (differ) {
                    while (trim < shortest) {
                        const char c = rec->d.allele[0][trim];
                        bool same = true;
                        for (int a = 1; a < rec->n_allele && same; ++a) same = rec->d.allele[a][trim] == c;
                        if (!same) break;
                        ++trim;
                    }
                }
            }
            // A named allele is of what follows its first base. A deletion's end is the record's;
            // the bases inserted are not known, and are N
            std::vector<std::string> bases;
            if (named || std::any_of(skip.begin(), skip.end(), [](int8_t v) { return v != 0; })) {
                if (named) trim = 1;
                const bool gone = std::any_of(rec->d.allele + 1, rec->d.allele + rec->n_allele, [](const char* s) { return *s == '<' && (std::strncmp(s, "<DEL", 4) == 0 || std::strcmp(s, "<CN0>") == 0); });
                bases.resize(rec->n_allele);
                for (int a = 0; a < rec->n_allele; ++a) {
                    if (a > 0 && size[a] >= 0) bases[a].assign((size_t)std::min(size[a], seqMax), 'N');
                    else if (!skip[a] && std::strlen(rec->d.allele[a]) >= trim) bases[a] = rec->d.allele[a] + trim;
                    if (a == 0) for (char& c : bases[a]) c = (char)std::toupper((unsigned char)c);
                }
                b.refLen = named && gone ? (int)rec->rlen - 1 : (int)bases[0].size();
            }
            b.pos = (int)rec->pos + (int)trim;
            b.alleles.resize(rec->n_allele);
            for (int a = 0; a < rec->n_allele; ++a) {
                b.alleles[a].len = bases.empty() ? (int)(std::strlen(rec->d.allele[a]) - trim) : a == 0 ? b.refLen : (int)bases[a].size();
                if (b.alleles[a].len == 1) b.alleles[a].base = (char)std::toupper((unsigned char)(bases.empty() ? rec->d.allele[a][trim] : bases[a].empty() ? 'N' : bases[a][0]));
                if (a > 0) b.maxAltLen = std::max(b.maxAltLen, b.alleles[a].len);
            }
            b.refLen = b.alleles[0].len;
            if (seqBytes < seqBudget) {
                for (int a = 0; a < rec->n_allele; ++a) {
                    Allele& al = b.alleles[a];
                    if (al.len == 0 || al.len > seqMax) continue;
                    if (bases.empty()) al.seq.assign(rec->d.allele[a] + trim, (size_t)al.len);
                    else if (bases[a].size() == (size_t)al.len) al.seq = bases[a];
                    for (char& c : al.seq) c = (char)std::toupper((unsigned char)c);
                    seqBytes += al.seq.size();
                }
            }
            if (bcf_get_info_int32(h->hdr, rec, "LV", &lv, &nlv) > 0) b.level = lv[0];
            if (bcf_get_info_string(h->hdr, rec, "PS", &ps, &nps) > 0) b.parent = ps;
            // Walks, one per allele: ">1>2>4,>1<3>4". Only looked at where some step goes backwards
            if (bcf_get_info_string(h->hdr, rec, "AT", &at, &nat) > 0 && std::strchr(at, '<')) {
                std::vector<std::vector<std::pair<char, long>>> walks(1);
                for (const char* c = at; *c;) {
                    if (*c == ',') { walks.emplace_back(); ++c; continue; }
                    if (*c != '<' && *c != '>') { ++c; continue; }
                    const char o = *c++;
                    char* e = nullptr;
                    const long id = std::strtol(c, &e, 10);
                    if (e == c) continue;
                    walks.back().emplace_back(o, id);
                    c = e;
                }
                std::unordered_set<long> forward;
                for (const auto& st : walks[0])
                    if (st.first == '>') forward.insert(st.second);
                for (size_t a = 1; a < walks.size() && a < b.alleles.size(); ++a) {
                    const auto& wk = walks[a];
                    if (wk.size() < 3) continue;
                    const int n = (int)wk.size() - 2;  // without the two ends, shared by every allele
                    // A stretch runs on through nodes of the allele's own, which have no direction
                    // against the reference, and ends where the walk next goes forwards along it
                    int from = -1, last = -1;
                    for (int k = 0; k <= n; ++k) {
                        const bool onRef = k < n && forward.count(wk[k + 1].second);
                        const bool rev = onRef && wk[k + 1].first == '<';
                        if (rev) {
                            if (from < 0) from = k;
                            last = k;
                        } else if (from >= 0 && (onRef || k == n)) {
                            b.alleles[a].reversed.emplace_back((float)from / n, (float)(last + 1) / n);
                            from = -1;
                        }
                    }
                }
            }
            b.gt.assign(nhap, -1);
            const int got = bcf_get_genotypes(h->hdr, rec, &gts, &ngts);
            if (got > 0 && nsmpl > 0) {
                const int per = got / nsmpl;
                for (int s = 0; s < nsmpl; ++s) {
                    for (int j = 0; j < per && j < ploidy; ++j) {
                        const int32_t v = gts[s * per + j];
                        if (v == bcf_int32_vector_end) break;
                        if (bcf_gt_is_missing(v)) continue;
                        int a = bcf_gt_allele(v);
                        if (a < 0 || a >= rec->n_allele) continue;
                        if (j > 0 && a != bcf_gt_allele(gts[s * per])) ++(bcf_gt_is_phased(v) ? together : apart);
                        if (skip[a] == 1) continue;
                        if (skip[a] == 2) a = 0;
                        b.gt[s * ploidy + j] = (int16_t)a;
                        b.alleles[a].count++;
                        b.called++;
                        hasData[s * ploidy + j] = 1;
                    }
                }
            }
            w->bubbles.push_back(std::move(b));
        }
        free(gts); free(lv); free(ps); free(at); free(num);
        w->phased = apart * 5 <= together + apart;
        ks_free(&line);
        bcf_destroy(rec);
        hts_itr_destroy(itr);

        // Sites inside each one: every record counts towards all its ancestors in the window
        std::unordered_map<std::string, int> byId;
        for (int i = 0; i < (int)w->bubbles.size(); ++i) byId[w->bubbles[i].id] = i;
        for (const auto& b : w->bubbles) {
            std::string p = b.parent;
            for (int depth = 0; depth < 32 && !p.empty(); ++depth) {
                auto it = byId.find(p);
                if (it == byId.end()) break;
                w->bubbles[it->second].nested++;
                p = w->bubbles[it->second].parent;
            }
        }
        std::stable_sort(w->bubbles.begin(), w->bubbles.end(), [&](const Bubble& a, const Bubble& b) { return a.pos != b.pos || graph ? a.pos < b.pos : a.end() < b.end(); });
        return w;
    }

    const std::vector<Published>& publishedAll() {
        static const std::string base = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/";
        static const std::vector<Published> all = {
            {"HPRC v1.1 minigraph-cactus, GRCh38", base + "hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.raw.vcf.gz"},
            {"HPRC v1.1 minigraph-cactus, CHM13", base + "hprc-v1.1-mc-chm13/hprc-v1.1-mc-chm13.raw.vcf.gz"},
        };
        return all;
    }

    Published publishedFor(const std::string& genomeTag, long long chr1Length) {
        std::string t = genomeTag;
        for (auto& c : t) c = (char)std::tolower((unsigned char)c);
        bool hg38 = t == "hg38" || t == "grch38";
        bool chm13 = t == "hs1" || t == "t2t" || t == "chm13" || t == "chm13v2" || t == "t2t-chm13";
        if (!hg38 && !chm13) {  // an unknown tag or none: go by the length of chromosome 1
            hg38 = chr1Length == 248956422;
            chm13 = chr1Length == 248387328;
        }
        if (hg38) return publishedAll()[0];
        if (chm13) return publishedAll()[1];
        return {};
    }

    long long Source::contigLength(const std::string& chrom) const {
        if (!h || !h->hdr) return 0;
        const std::string other = chrom.compare(0, 3, "chr") == 0 ? chrom.substr(3) : "chr" + chrom;
        for (const std::string& name : {chrom, other}) {
            const int id = bcf_hdr_name2id(h->hdr, name.c_str());
            if (id >= 0 && h->hdr->id[BCF_DT_CTG][id].val) return (long long)h->hdr->id[BCF_DT_CTG][id].val->info[0];
        }
        return 0;
    }

}  // namespace Pangenome
