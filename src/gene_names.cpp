#include "gene_names.h"
#include "plot_commands.h"
#include "plot_manager.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <set>
#include <strings.h>
#include <zlib.h>

extern "C" {
#include "bwCommon.h"
}

// The packed tables, as they are in include/resources/genes
#define GW_STR2(x) #x
#define GW_STR(x) GW_STR2(x)
#define GW_SYM(x) GW_STR(__USER_LABEL_PREFIX__) x
#if defined(__APPLE__)
#define GW_GENES_SECTION ".section __DATA,__const\n"
#elif defined(_WIN32)
#define GW_GENES_SECTION ".section .rdata,\"dr\"\n"
#elif defined(__EMSCRIPTEN__)
#define GW_GENES_SECTION ".section .rodata.gw_genes,\"\",@\n"
#else
#define GW_GENES_SECTION ".section .rodata\n"
#endif
#ifdef __EMSCRIPTEN__  // wasm symbols need a type and a size
#define GW_GENES_SIZE(x) ".type " x ",@object\n.size " x ", .-" x "\n"
#else
#define GW_GENES_SIZE(x)
#endif
#define GW_GENES(x) \
    __asm__(GW_GENES_SECTION ".globl " GW_SYM("gw_genes_" #x) "\n.globl " GW_SYM("gw_genes_" #x "_end") "\n.balign 16\n" \
            GW_SYM("gw_genes_" #x) ":\n.incbin \"include/resources/genes/" #x ".genes.gz\"\n" GW_GENES_SIZE("gw_genes_" #x) \
            GW_SYM("gw_genes_" #x "_end") ":\n.byte 0\n" GW_GENES_SIZE("gw_genes_" #x "_end") ".text\n"); \
    extern "C" const unsigned char gw_genes_##x[]; \
    extern "C" const unsigned char gw_genes_##x##_end[];
GW_GENES(hg38)
GW_GENES(hg19)
GW_GENES(hs1)

namespace Genes {

    static std::string unpack(const unsigned char *data, size_t size) {
        std::string text;
        z_stream z{};
        if (size < 18 || inflateInit2(&z, 16 + MAX_WBITS) != Z_OK) return text;
        const unsigned char *n = data + size - 4;  // a gzip file ends with its unpacked size
        text.resize((size_t) n[0] | (size_t) n[1] << 8 | (size_t) n[2] << 16 | (size_t) n[3] << 24);
        z.next_in = const_cast<unsigned char*>(data);
        z.avail_in = (uInt) size;
        z.next_out = (unsigned char*) text.data();
        z.avail_out = (uInt) text.size();
        if (inflate(&z, Z_FINISH) != Z_STREAM_END) text.clear();
        inflateEnd(&z);
        return text;
    }

    static Table read(const unsigned char *data, const unsigned char *end) {
        Table t;
        t.text = unpack(data, (size_t) (end - data));
        const std::string_view all = t.text;
        size_t at = 0;
        auto nextLine = [&]() {
            const size_t stop = std::min(all.find('\n', at), all.size());
            const std::string_view line = all.substr(at, stop - at);
            at = std::min(stop + 1, all.size());
            return line;
        };
        nextLine();  // where it comes from
        for (size_t chrom = 0; at < all.size() && all[at] == '#';) {
            const std::string_view line = nextLine();
            const size_t tab = line.find('\t');
            if (tab != std::string_view::npos && chrom < t.lengths.size()) t.lengths[chrom++] = std::atoi(line.data() + tab + 1);
        }
        // The columns follow, a line each
        auto forEach = [](std::string_view line, auto set) {
            for (size_t i = 0, from = 0; from < line.size(); ++i) {
                const size_t tab = std::min(line.find('\t', from), line.size());
                set(i, line.substr(from, tab - from));
                from = tab + 1;
            }
        };
        forEach(nextLine(), [&](size_t, std::string_view s) { t.genes.push_back({s, 0, 0, 0, '.'}); });
        const size_t n = t.genes.size();
        forEach(nextLine(), [&](size_t i, std::string_view s) { if (i < n) t.genes[i].chrom = std::atoi(s.data()); });
        forEach(nextLine(), [&](size_t i, std::string_view s) { if (i < n) t.genes[i].start = std::atoi(s.data()) - 1; });
        forEach(nextLine(), [&](size_t i, std::string_view s) { if (i < n) t.genes[i].end = t.genes[i].start + std::atoi(s.data()); });
        forEach(nextLine(), [&](size_t i, std::string_view s) { if (i < n) t.genes[i].strand = s[0]; });
        return t;
    }

    const Table* table(const std::string &assembly) {
        // The names point into the text, so a table stays where it was made
#define GW_TABLE(x) if (assembly == #x) { static const Table t = read(gw_genes_##x, gw_genes_##x##_end); return &t; }
        GW_TABLE(hg38)
        GW_TABLE(hg19)
        GW_TABLE(hs1)
#undef GW_TABLE
        return nullptr;
    }

    std::string assemblyOfTag(const std::string &tag) {
        static const std::pair<const char*, const char*> names[] = {
            {"hg38", "hg38"}, {"grch38", "hg38"}, {"hg19", "hg19"}, {"grch37", "hg19"}, {"hs1", "hs1"}, {"t2t", "hs1"}, {"chm13v2", "hs1"}};
        for (const auto &n : names) {
            if (strncasecmp(tag.c_str(), n.first, std::strlen(n.first)) == 0) return n.second;
        }
        return "";
    }

    static int compare(std::string_view a, const std::string &b, size_t most) {
        // The names are not ended by a 0, but by a tab, which can not be in b
        const size_t n = std::min(a.size(), most);
        const int c = strncasecmp(a.data(), b.c_str(), std::min(n, b.size()));
        if (c != 0) return c;
        return n == std::min(b.size(), most) ? 0 : n < b.size() ? -1 : 1;
    }

    static std::vector<Gene>::const_iterator firstNotBefore(const Table &t, const std::string &name) {
        return std::lower_bound(t.genes.begin(), t.genes.end(), name, [](const Gene &g, const std::string &n) {
            return compare(g.name, n, std::string::npos) < 0;
        });
    }

    // ---- bigBed name indexes: a B+ tree of names, each with where in the file its records are

    namespace {
        struct NameIndex {
            bigWigFile_t *fp;
            uint32_t keySize{0}, valSize{0};
            std::string key;  // the name, filled up with zeros
            std::set<std::pair<uint64_t, uint64_t>> blocks;  // offset and size

            bool bytes(uint64_t offset, std::string &out, size_t n) const {
                out.resize(n);
                return bwSetPos(fp, offset) == 0 && bwRead(&out[0], n, 1, fp) == 1;
            }

            template<typename T> static T number(const std::string &from, size_t at) {
                T v;
                std::memcpy(&v, from.data() + at, sizeof(T));
                return v;
            }

            // Names may be there more than once, and on more than one leaf
            void find(uint64_t node, int depth) {
                std::string head, items;
                if (depth > 20 || blocks.size() > 1000 || !bytes(node, head, 4)) return;
                const bool leaf = head[0] != 0;
                const size_t count = number<uint16_t>(head, 2), size = keySize + (leaf ? valSize : 8);
                if (count == 0 || !bytes(node + 4, items, count * size)) return;
                for (size_t i = 0; i < count; ++i) {
                    const int c = std::memcmp(items.data() + i * size, key.data(), keySize);
                    if (c > 0) break;
                    const size_t value = i * size + keySize;
                    if (leaf) {
                        if (c == 0) blocks.insert({number<uint64_t>(items, value), number<uint64_t>(items, value + 8)});
                    } else if (i + 1 == count || std::memcmp(items.data() + (i + 1) * size, key.data(), keySize) >= 0) {
                        find(number<uint64_t>(items, value), depth + 1);
                    }
                }
            }
        };
    }

    static bool searchIndex(bigWigFile_t *fp, uint64_t offset, int column, const std::string &name, Utils::Region &region) {
        NameIndex index;
        index.fp = fp;
        std::string head;
        if (!index.bytes(offset, head, 32) || NameIndex::number<uint32_t>(head, 0) != 0x78CA8C91u) return false;
        index.keySize = NameIndex::number<uint32_t>(head, 8);
        index.valSize = NameIndex::number<uint32_t>(head, 12);
        if (name.size() > index.keySize || index.keySize > 4096 || index.valSize < 16 || index.valSize > 64) return false;
        index.key = name;
        index.key.resize(index.keySize, '\0');
        index.find(offset + 32, 0);
        bool found = false;
        for (const auto &block : index.blocks) {
            std::string data;
            if (block.second == 0 || block.second > (1u << 28) || !index.bytes(block.first, data, block.second)) continue;
            if (fp->hdr->bufSize > 0) {
                std::string packed;
                packed.swap(data);
                data.resize(fp->hdr->bufSize);
                uLongf size = (uLongf) data.size();
                if (uncompress((Bytef*) &data[0], &size, (const Bytef*) packed.data(), (uLong) packed.size()) != Z_OK) continue;
                data.resize(size);
            }
            // Each record: chromosome number, start, end, then the other columns as text ended by a 0
            for (size_t at = 0; at + 12 < data.size();) {
                const auto tid = NameIndex::number<uint32_t>(data, at);
                const int start = (int) NameIndex::number<uint32_t>(data, at + 4), end = (int) NameIndex::number<uint32_t>(data, at + 8);
                const std::string rest = data.c_str() + at + 12;
                at += 12 + rest.size() + 1;
                size_t from = 0;
                for (int c = 3; c < column && from != std::string::npos; ++c) {
                    from = rest.find('\t', from);
                    if (from != std::string::npos) ++from;
                }
                if (from == std::string::npos || rest.substr(from, rest.find('\t', from) - from) != name) continue;
                if (tid >= fp->cl->nKeys) continue;
                const std::string chrom = fp->cl->chrom[tid];
                if (!found) {
                    region = Utils::Region();
                    region.chrom = chrom;
                    region.start = start;
                    region.end = end;
                    found = true;
                } else if (chrom == region.chrom) {  // the transcripts of a gene
                    region.start = std::min(region.start, start);
                    region.end = std::max(region.end, end);
                }
            }
        }
        if (found) region.markers = {{region.start, region.end}};
        return found;
    }

    bool searchBigBedIndexes(const std::vector<HGW::GwTrack> &tracks, const std::string &name, Utils::Region &region, bool remote) {
        if (name.empty()) return false;
        std::string capitals = name;
        std::transform(capitals.begin(), capitals.end(), capitals.begin(), [](unsigned char c) { return (char) std::toupper(c); });
        for (const auto &t : tracks) {
            if (t.kind != HGW::BIGBED || !t.bigWig_fp || !t.bigWig_fp->hdr || !t.bigWig_fp->cl || t.bigWig_fp->hdr->extensionOffset == 0) continue;
            if (Utils::isRemote(t.path) != remote) continue;
            NameIndex file;
            file.fp = t.bigWig_fp;
            std::string head, list;
            if (!file.bytes(t.bigWig_fp->hdr->extensionOffset, head, 12)) continue;
            const size_t count = NameIndex::number<uint16_t>(head, 2);
            uint64_t at = NameIndex::number<uint64_t>(head, 4);
            for (size_t i = 0; i < count; ++i) {
                // Type (0), number of columns, place of the index, 4 spare bytes, then 4 for each column
                if (!file.bytes(at, list, 20)) break;
                const size_t columns = NameIndex::number<uint16_t>(list, 2);
                at += 16 + 4 * columns;
                const int column = NameIndex::number<uint16_t>(list, 16);
                if (NameIndex::number<uint16_t>(list, 0) != 0 || columns != 1 || column < 3) continue;
                const auto offset = NameIndex::number<uint64_t>(list, 4);
                if (searchIndex(t.bigWig_fp, offset, column, name, region)) return true;
                if (capitals != name && searchIndex(t.bigWig_fp, offset, column, capitals, region)) return true;
            }
        }
        return false;
    }

}

namespace Manager {

    std::string GwPlot::geneAssembly() {
        if (!fai) return "";
        const std::string key = reference + "\n" + opts.genome_tag;
        if (key != geneAssemblyKey) {
            geneAssemblyKey = key;
            geneAssemblyName = Genes::assemblyOfTag(opts.genome_tag);
            const std::string matched = matchIdeogramToReference();  // the chromosome lengths know better than a tag
            if (!matched.empty()) geneAssemblyName = Genes::assemblyOfTag(matched);
        }
        return geneAssemblyName;
    }

    // What the open reference calls a chromosome of the table; "" if it does not have it, or has another sequence
    static std::string chromInReference(const faidx_t *fai, const Genes::Table &table, int chrom) {
        if (chrom < 24) {
            const std::string name = chrom == 22 ? "X" : chrom == 23 ? "Y" : std::to_string(chrom + 1);
            for (const std::string &n : {"chr" + name, name}) {
                if (faidx_has_seq(fai, n.c_str()) && faidx_seq_len(fai, n.c_str()) == table.lengths[chrom]) return n;
            }
            return "";
        }
        // Genomes with the same chromosomes differ in chrM: most have the revised Cambridge sequence, but not
        // UCSC's hg19 or CHM13, which is as long but starts elsewhere
        for (const char *n : {"chrM", "MT", "chrMT", "M"}) {
            if (!faidx_has_seq(fai, n)) continue;
            const int length = faidx_seq_len(fai, n);
            bool revised = false;
            if (length == 16569) {
                int got = 0;
                char *bases = faidx_fetch_seq(fai, n, 0, 9, &got);
                revised = bases && got == 10 && strncasecmp(bases, "GATCACAGGT", 10) == 0;
                free(bases);
            }
            if (chrom == 24 ? revised : !revised && length == table.lengths[24]) return n;
        }
        return "";
    }

    std::vector<FeatureName> GwPlot::builtInGenes(const std::string &name) {
        std::vector<FeatureName> out;
        if (name.empty()) return out;
        const Genes::Table *t = Genes::table(geneAssembly());
        if (!t) return out;
        for (auto it = Genes::firstNotBefore(*t, name); it != t->genes.end() && Genes::compare(it->name, name, std::string::npos) == 0; ++it) {
            const std::string chrom = chromInReference(fai, *t, it->chrom);
            if (!chrom.empty()) out.push_back({std::string(it->name), chrom, it->start, it->end});
        }
        // Of several places the longest is the gene and the others copies; chrY's part shared with chrX comes last
        std::stable_sort(out.begin(), out.end(), [](const FeatureName &a, const FeatureName &b) {
            const bool aY = a.chrom.back() == 'Y', bY = b.chrom.back() == 'Y';
            return aY != bY ? bY : a.end - a.start > b.end - b.start;
        });
        return out;
    }

    std::vector<std::string> GwPlot::builtInGenesStartingWith(const std::string &prefix, size_t max) {
        std::vector<std::string> out;
        const Genes::Table *t = prefix.empty() ? nullptr : Genes::table(geneAssembly());
        if (!t) return out;
        for (auto it = Genes::firstNotBefore(*t, prefix); it != t->genes.end() && out.size() < max; ++it) {
            if (Genes::compare(it->name, prefix, prefix.size()) != 0) break;
            if (!out.empty() && out.back() == it->name) continue;
            std::string name(it->name);
            if (!findFeatureName(name)) out.push_back(std::move(name));  // the open tracks' own come before these
        }
        return out;
    }

    bool GwPlot::findNamedPlace(std::string name, Utils::Region &rgn, std::ostream &out, bool wholeName) {
        Utils::trim(name);
        if (name.empty()) return false;
        std::vector<FeatureName> found;
        if (!tracks.empty()) {
            waitForFeatureNames();
            if (const FeatureName *f = findFeatureName(name)) {
                found = {*f};
            } else if (Genes::searchBigBedIndexes(tracks, name, rgn, false)) {
                found = {{name, rgn.chrom, rgn.start, rgn.end}};
            }
        }
        if (found.empty()) found = builtInGenes(name);
        // After the genes, as each remote file takes a few requests
        if (found.empty() && Genes::searchBigBedIndexes(tracks, name, rgn, true)) found = {{name, rgn.chrom, rgn.start, rgn.end}};
        // Variant ids, and parts of names. Last, as this may read whole files
        if (found.empty()) return !wholeName && !tracks.empty() && HGW::searchTracks(tracks, name, rgn);
        rgn = Utils::Region();
        rgn.chrom = found[0].chrom;
        rgn.start = std::max(0, found[0].start - 100);
        rgn.end = found[0].end + 100;
        rgn.markers = {{found[0].start, found[0].end}};
        for (size_t i = 1; i < found.size(); ++i) {
            out << (i == 1 ? found[0].name + " is also at " : ", ") << found[i].chrom << ":" << found[i].start + 1 << "-" << found[i].end;
        }
        if (found.size() > 1) out << "\n";
        return true;
    }

    bool GwPlot::goToNamedRegions(std::vector<Utils::Region> &asked) {
        bool any = false;
        for (auto &r : asked) {
            // A name alone is read as the first 20 kb of a chromosome
            if (r.start != 1 || r.end != 20000 || !r.markers.empty()) continue;
            std::string chrom = r.chrom;
            Commands::toGenomeName(this, chrom);
            if (Commands::chromKnown(this, chrom)) continue;
            Utils::Region place;
            if (!findNamedPlace(r.chrom, place, std::cerr, true)) {
                if (!fai || std::any_of(headers.begin(), headers.end(), [&](sam_hdr_t *h) { return HGW::bamContigId(h, chrom) >= 0; })) continue;
                std::cerr << "Warning: '" << r.chrom << "' is not a chromosome, gene or feature here\n";
                if (geneAssembly().empty()) std::cerr << noGeneNames << "\n";
                continue;
            }
            Commands::toGenomeName(this, place.chrom);
            r = place;
            any = true;
        }
        return any;
    }

}
