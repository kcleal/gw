// pangenome.cpp
// Reads pangenome bubbles from a deconstructed VCF (see pangenome.h).

#include "pangenome.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <unordered_map>

#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "online/online_files.h"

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

    bool Source::open(const std::string& p) {
        std::lock_guard<std::mutex> lock(mutex);
        path = p;
        h = new Handles();
        h->fp = hts_open(p.c_str(), "r");
        if (!h->fp) { error = "could not open " + p; return false; }
        h->hdr = bcf_hdr_read(h->fp);
        if (!h->hdr) { error = "not a VCF: " + p; return false; }
        h->tbx = tbx_index_load2(p.c_str(), Online::indexPath(p));
        if (!h->tbx) { error = "needs a bgzipped VCF with a tabix index (.tbi)"; return false; }
        if (bcf_hdr_id2int(h->hdr, BCF_DT_ID, "AT") < 0 && bcf_hdr_id2int(h->hdr, BCF_DT_ID, "LV") < 0) {
            error = "no INFO/AT or INFO/LV: not a pangenome VCF from vg deconstruct";
            return false;
        }
        hasLevels = bcf_hdr_id2int(h->hdr, BCF_DT_ID, "LV") >= 0;
        const int n = bcf_hdr_nsamples(h->hdr);
        if (n == 0) { error = "the VCF has no samples, so no haplotypes"; return false; }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < ploidy; ++j)
                haplotypes.push_back(std::string(h->hdr->samples[i]) + "#" + std::to_string(j + 1));
        hasData.assign(haplotypes.size(), 0);
        return true;
    }

    std::shared_ptr<Window> Source::read(const std::string& chrom, int start, int end, const std::atomic<bool>* cancel) {
        auto w = std::make_shared<Window>();
        w->chrom = chrom;
        w->start = std::max(0, start);
        w->end = end;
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
        const int nsmpl = bcf_hdr_nsamples(h->hdr);
        const int nhap = (int)haplotypes.size();
        while (tbx_itr_next(h->fp, h->tbx, itr, &line) >= 0) {
            if (cancel && cancel->load()) { w->error = "cancelled"; break; }
            if (vcf_parse(&line, h->hdr, rec) < 0) continue;
            bcf_unpack(rec, BCF_UN_ALL);
            if (rec->n_allele < 2) continue;
            Bubble b;
            b.id = rec->d.id ? rec->d.id : "";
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
            b.pos = (int)rec->pos + (int)trim;
            b.alleles.resize(rec->n_allele);
            for (int a = 0; a < rec->n_allele; ++a) {
                b.alleles[a].len = (int)(std::strlen(rec->d.allele[a]) - trim);
                if (b.alleles[a].len == 1) b.alleles[a].base = (char)std::toupper((unsigned char)rec->d.allele[a][trim]);
                if (a > 0) b.maxAltLen = std::max(b.maxAltLen, b.alleles[a].len);
            }
            b.refLen = b.alleles[0].len;
            if (bcf_get_info_int32(h->hdr, rec, "LV", &lv, &nlv) > 0) b.level = lv[0];
            if (bcf_get_info_string(h->hdr, rec, "PS", &ps, &nps) > 0) b.parent = ps;
            b.gt.assign(nhap, -1);
            const int got = bcf_get_genotypes(h->hdr, rec, &gts, &ngts);
            if (got > 0 && nsmpl > 0) {
                const int per = got / nsmpl;
                for (int s = 0; s < nsmpl; ++s) {
                    for (int j = 0; j < per && j < ploidy; ++j) {
                        const int32_t v = gts[s * per + j];
                        if (v == bcf_int32_vector_end) break;
                        if (bcf_gt_is_missing(v)) continue;
                        const int a = bcf_gt_allele(v);
                        if (a < 0 || a >= rec->n_allele) continue;
                        b.gt[s * ploidy + j] = (int16_t)a;
                        b.alleles[a].count++;
                        b.called++;
                        hasData[s * ploidy + j] = 1;
                    }
                }
            }
            w->bubbles.push_back(std::move(b));
        }
        free(gts); free(lv); free(ps);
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
        std::stable_sort(w->bubbles.begin(), w->bubbles.end(), [](const Bubble& a, const Bubble& b) { return a.pos < b.pos; });
        return w;
    }

    Published publishedFor(const std::string& genomeTag, long long chr1Length) {
        static const char* base = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/";
        std::string t = genomeTag;
        for (auto& c : t) c = (char)std::tolower((unsigned char)c);
        bool hg38 = t == "hg38" || t == "grch38";
        bool chm13 = t == "hs1" || t == "t2t" || t == "chm13" || t == "chm13v2" || t == "t2t-chm13";
        if (!hg38 && !chm13) {  // an unknown tag or none: go by the length of chromosome 1
            hg38 = chr1Length == 248956422;
            chm13 = chr1Length == 248387328;
        }
        if (hg38) return {"HPRC v1.1 minigraph-cactus, GRCh38",
                          std::string(base) + "hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.raw.vcf.gz"};
        if (chm13) return {"HPRC v1.1 minigraph-cactus, CHM13",
                           std::string(base) + "hprc-v1.1-mc-chm13/hprc-v1.1-mc-chm13.raw.vcf.gz"};
        return {};
    }

}  // namespace Pangenome
