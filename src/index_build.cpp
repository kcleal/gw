//
// See index_build.h
//
#include "index_build.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <climits>
#include <csignal>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <future>
#include <iostream>
#include <set>
#include <thread>

#include <fcntl.h>
#include <unistd.h>
#ifdef _WIN32
#include <io.h>
#else
#include <poll.h>
#endif

#include "htslib/bgzf.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "online/online_files.h"
#include "plot_manager.h"
#include "utils.h"

namespace fs = std::filesystem;

namespace Index {

    enum class Kind { Other, Bam, Cram, Vcf, Bcf, Gff, Bed };

    static Kind kindOf(const std::string& path) {
        std::string name = Online::typedName(path);
        std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        if (Utils::endsWith(name, ".bgz")) name.replace(name.size() - 4, 4, ".gz");
        auto ends = [&](const char* e) { return Utils::endsWith(name, e); };
        if (ends(".bam")) return Kind::Bam;
        if (ends(".cram")) return Kind::Cram;
        if (ends(".bcf")) return Kind::Bcf;
        if (ends(".vcf.gz")) return Kind::Vcf;
        if (ends(".gff.gz") || ends(".gff3.gz") || ends(".gtf.gz")) return Kind::Gff;
        if (ends(".bed.gz")) return Kind::Bed;
        return Kind::Other;
    }

    static std::string nameOf(const std::string& path) { return path.substr(path.find_last_of("/\\") + 1); }

    static std::string folderOf(const std::string& path) {
        const std::string folder = fs::path(path).parent_path().string();
        return folder.empty() ? "." : folder;
    }

    // The index beside a file, under any name HTSlib looks for, or empty
    static std::string existing(const std::string& path, Kind kind) {
        if (const char* given = Online::indexPath(path)) return given;
        std::vector<const char*> endings;
        if (kind == Kind::Bam) endings = {".csi", ".bai"};
        else if (kind == Kind::Cram) endings = {".crai"};
        else if (kind == Kind::Bcf) endings = {".csi"};
        else if (kind != Kind::Other) endings = {".csi", ".tbi"};
        std::error_code ec;
        for (const char* e : endings) {
            for (const std::string& name : {path + e, fs::path(path).replace_extension(e).string()}) {
                if (fs::exists(name, ec)) return name;
            }
        }
        return "";
    }

    bool missing(const std::string& path) {
        const Kind kind = kindOf(path);
        std::error_code ec;
        return kind != Kind::Other && !Utils::isRemote(path) && fs::is_regular_file(path, ec) && existing(path, kind).empty();
    }

    bool needed(const std::string& path) {
        const Kind kind = kindOf(path);
        return kind != Kind::Other && kind != Kind::Bed;
    }

    std::string obstacle(const std::string& path) {
        const Kind kind = kindOf(path);
        if (kind != Kind::Cram) {
            BGZF* f = bgzf_open(path.c_str(), "r");
            if (!f) return path + " could not be read";
            const int compression = bgzf_compression(f);
            bgzf_close(f);
            const std::string name = nameOf(path);
            if (compression != 2) {
                if (kind == Kind::Bam) return path + " is not a BAM file, or it is damaged";
                if (kind == Kind::Bcf) return path + " is not compressed, so it cannot be indexed. Compress it: bcftools view -Ob -o new.bcf " + name;
                return path + (compression == 1 ? " was compressed with gzip, which cannot be indexed. Use bgzip instead: gunzip -c " + name + " | bgzip > new." + name
                                                : " is not compressed, so it cannot be indexed. Compress it: bgzip < " + name + " > new." + name);
            }
        }
        const std::string folder = folderOf(path);
        if (access(folder.c_str(), W_OK) != 0) {
            return path + " has no index, and GW may not write one in its folder. Copy the file to a folder of your own and open that";
        }
        return "";
    }

    std::string whyNone(const std::string& path) {
        if (Utils::isRemote(path)) {
            return path + " has no index that could be read. GW cannot make one for an online file: put one beside it, or download the file and open the copy";
        }
#ifdef __EMSCRIPTEN__
        return path + " has no readable index. Choose the file and its index together";
#else
        const std::string index = existing(path, kindOf(path));
        if (!index.empty()) return "The index of " + path + " could not be read. Move " + nameOf(index) + " away, and GW can make a new one";
        const std::string problem = obstacle(path);
        if (!problem.empty()) return problem;
        return path + " has no index. Add --build-index to the gw command to make one";
#endif
    }

    bool canBuild(const std::string& path) {
#ifdef __EMSCRIPTEN__
        return false;
#else
        return needed(path) && missing(path) && obstacle(path).empty();
#endif
    }

    std::vector<std::string> takeMissing(std::vector<std::string>& paths) {
        std::vector<std::string> taken;
        for (size_t i = 0; i < paths.size();) {
            if (canBuild(paths[i])) {
                taken.push_back(paths[i]);
                paths.erase(paths.begin() + (long)i);
            } else {
                ++i;
            }
        }
        return taken;
    }

    std::string outOfDate(const std::string& path) {
        if (Utils::isRemote(path)) return "";
        const std::string index = existing(path, kindOf(path));
        if (index.empty() || Utils::isRemote(index)) return "";
        std::error_code a, b;
        const auto data = fs::last_write_time(path, a), made = fs::last_write_time(index, b);
        return !a && !b && data - made > std::chrono::seconds(1) ? index : "";
    }

#ifdef __EMSCRIPTEN__

    std::string build(const std::string&, int, const Progress&) { return "The web version of GW cannot make an index"; }
    bool buildAll(const std::vector<std::string>&, int) { return false; }
    struct Build::State {};
    Build::Build(const std::string&, int) {}
    Build::~Build() = default;
    bool Build::done() const { return true; }
    float Build::progress() const { return -1; }
    std::string Build::error() const { return build("", 1, nullptr); }

#else

    namespace {

        constexpr hts_pos_t BAI_LIMIT = 1LL << 29;  // .bai and .tbi hold positions up to 512 Mb
        constexpr int MIN_SHIFT = 14;

        // The depth of a .csi index that holds positions up to 'longest'
        int csiLevels(hts_pos_t longest) {
            int levels = 0;
            for (hts_pos_t size = 1LL << MIN_SHIFT; size < longest + 256; size <<= 3) ++levels;
            return levels;
        }

        float partOf(BGZF* f, double size) { return size > 0 ? (float)std::min(1.0, (double)(bgzf_tell(f) >> 16) / size) : -1.0f; }

        std::string sortAdvice(const std::string& path, Kind kind) {
            const std::string name = nameOf(path);
            switch (kind) {
                case Kind::Bam: return "samtools sort -o sorted.bam " + name;
                case Kind::Cram: return "samtools sort -o sorted.cram " + name;
                case Kind::Bcf: return "bcftools sort -Ob -o sorted.bcf " + name;
                case Kind::Vcf: return "bcftools sort -Oz -o sorted.vcf.gz " + name;
                default: return "gunzip -c " + name + " | sort -k1,1 -k" + (kind == Kind::Gff ? "4,4n" : "2,2n") + " | bgzip > sorted." + name;
            }
        }

        std::string unsorted(const std::string& path, Kind kind, const std::string& where) {
            return path + " is not sorted by position (see " + where + "), so it cannot be indexed. Sort it first: " + sortAdvice(path, kind);
        }

        std::string damaged(const std::string& path) { return path + " is damaged or was cut short, so it cannot be indexed. Copy or download it again"; }

        std::string notWritten(const std::string& path) {
            return "The index of " + path + " could not be written" + (errno ? std::string(": ") + std::strerror(errno) : "") + ". Is the disk full?";
        }

        struct Made { std::string error, ending; bool stopped{false}; };

        // As sam_index_build() and bcf_index_build(), which can not be stopped and do not say how far they are
        Made buildRecords(const std::string& path, const std::string& to, Kind kind, int threads, double size, const Progress& progress) {
            Made made;
            htsFile* f = hts_open(path.c_str(), "r");
            if (!f || f->format.compression != bgzf) {
                if (f) hts_close(f);
                made.error = path + " could not be read";
                return made;
            }
            // HTSlib's reading threads can wait for ever on a file that was cut short
            if (threads > 1 && hts_check_EOF(f) == 1) hts_set_threads(f, threads);
            BGZF* z = f->fp.bgzf;
            const bool bam = kind == Kind::Bam;
            sam_hdr_t* samHeader = bam ? sam_hdr_read(f) : nullptr;
            bcf_hdr_t* bcfHeader = bam ? nullptr : bcf_hdr_read(f);
            bam1_t* read = bam_init1();
            bcf1_t* variant = bcf_init();
            hts_idx_t* index = nullptr;
            if (!samHeader && !bcfHeader) {
                made.error = path + " has no readable header";
            } else {
                hts_pos_t longest = 0;
                int contigs = 0;
                if (bam) {
                    contigs = sam_hdr_nref(samHeader);
                    for (int i = 0; i < contigs; ++i) longest = std::max(longest, (hts_pos_t)sam_hdr_tid2len(samHeader, i));
                } else {
                    for (int i = 0; i < bcfHeader->n[BCF_DT_CTG]; ++i) {
                        const auto* contig = bcfHeader->id[BCF_DT_CTG][i].val;
                        if (!contig) continue;
                        longest = std::max(longest, (hts_pos_t)contig->info[0]);
                        ++contigs;
                    }
                    if (!longest) longest = INT_MAX;  // the header does not give lengths
                }
                const int format = bam && longest <= BAI_LIMIT ? HTS_FMT_BAI : HTS_FMT_CSI;
                made.ending = format == HTS_FMT_BAI ? ".bai" : ".csi";
                index = hts_idx_init(contigs, format, bgzf_tell(z), MIN_SHIFT, format == HTS_FMT_BAI ? 5 : csiLevels(longest));
                int result = 0;
                for (long n = 0; index; ++n) {
                    if (n % 4096 == 0 && !progress(partOf(z, size))) {
                        made.stopped = true;
                        break;
                    }
                    result = bam ? sam_read1(f, samHeader, read) : bcf_read(f, bcfHeader, variant);
                    if (result < 0) break;
                    const int tid = bam ? read->core.tid : variant->rid;
                    const hts_pos_t start = bam ? read->core.pos : variant->pos;
                    const hts_pos_t end = bam ? bam_endpos(read) : variant->pos + variant->rlen;
                    if (hts_idx_push(index, tid, start, end, bgzf_tell(z), !bam || !(read->core.flag & BAM_FUNMAP)) < 0) {
                        const char* chrom = bam ? sam_hdr_tid2name(samHeader, tid) : bcf_hdr_id2name(bcfHeader, tid);
                        made.error = unsorted(path, kind, std::string(chrom ? chrom : "the unmapped reads") + (chrom ? ":" + std::to_string(start + 1) : ""));
                        break;
                    }
                }
                if (!index) made.error = "There was not enough memory to index " + path;
                else if (result < -1 && made.error.empty()) made.error = damaged(path);
                if (made.error.empty() && !made.stopped) {
                    errno = 0;
                    if (hts_idx_finish(index, bgzf_tell(z)) < 0 || hts_idx_save_as(index, path.c_str(), to.c_str(), format) < 0) made.error = notWritten(path);
                }
            }
            if (index) hts_idx_destroy(index);
            bam_destroy1(read);
            bcf_destroy(variant);
            if (samHeader) sam_hdr_destroy(samHeader);
            if (bcfHeader) bcf_hdr_destroy(bcfHeader);
            hts_close(f);
            return made;
        }

        // Where a text file is out of order, or empty. Sets 'longest' to the largest position
        std::string firstUnsorted(const std::string& path, const tbx_conf_t& conf, hts_pos_t& longest, const Progress& progress) {
            BGZF* f = bgzf_open(path.c_str(), "r");
            if (!f) return "";
            kstring_t line = {0, 0, nullptr};
            std::set<std::string> seen;
            std::string chrom, where;
            hts_pos_t last = 0;
            for (long n = 1; where.empty() && bgzf_getline(f, '\n', &line) >= 0; ++n) {
                if (n % 65536 == 0 && !progress(-1)) break;
                if (line.l == 0 || line.s[0] == conf.meta_char) continue;
                const char* column = line.s;
                for (int c = 1; c < conf.bc && column; ++c) {
                    if (c == conf.sc) {
                        const char* tab = std::strchr(column, '\t');
                        const size_t length = tab ? (size_t)(tab - column) : std::strlen(column);
                        if (chrom.compare(0, std::string::npos, column, length) != 0) {
                            chrom.assign(column, length);
                            last = 0;
                            if (!seen.insert(chrom).second) where = "line " + std::to_string(n) + ", " + chrom + " again";
                        }
                    }
                    column = std::strchr(column, '\t');
                    if (column) ++column;
                }
                const hts_pos_t start = column ? std::strtoll(column, nullptr, 10) : 0;
                if (start < last && where.empty()) where = "line " + std::to_string(n) + ", " + chrom + ":" + std::to_string(start);
                last = start;
                longest = std::max(longest, start);
                if (conf.ec && conf.ec != conf.bc) {  // the end is the next column in BED and GFF
                    column = column ? std::strchr(column, '\t') : nullptr;
                    if (column) longest = std::max(longest, (hts_pos_t)std::strtoll(column + 1, nullptr, 10));
                }
            }
            free(line.s);
            bgzf_close(f);
            return where;
        }

        int64_t filePosition(int fd) {
#ifdef _WIN32
            return _lseeki64(fd, 0, SEEK_CUR);
#else
            return (int64_t)lseek(fd, 0, SEEK_CUR);
#endif
        }

        // Bgzipped text, by tbx_index(). It reads from a descriptor opened here, whose position says how
        // far it is, and which is swapped for an empty file to stop it
        Made buildText(const std::string& path, const std::string& to, Kind kind, double size, const Progress& progress) {
            Made made;
            const tbx_conf_t& conf = kind == Kind::Vcf ? tbx_conf_vcf : kind == Kind::Gff ? tbx_conf_gff : tbx_conf_bed;
            hts_pos_t longest = 0;
            if (kind == Kind::Vcf) {
                htsFile* f = bcf_open(path.c_str(), "r");
                bcf_hdr_t* header = f ? bcf_hdr_read(f) : nullptr;
                if (header) {
                    for (int i = 0; i < header->n[BCF_DT_CTG]; ++i) {
                        if (const auto* contig = header->id[BCF_DT_CTG][i].val) longest = std::max(longest, (hts_pos_t)contig->info[0]);
                    }
                    bcf_hdr_destroy(header);
                } else {
                    made.error = path + " has no readable VCF header";
                }
                if (f) bcf_close(f);
                if (!made.error.empty()) return made;
            }
            for (int attempt = 0; attempt < 2; ++attempt) {
                const bool csi = longest > BAI_LIMIT;
                made.ending = csi ? ".csi" : ".tbi";
#ifdef _WIN32
                const int fd = ::open(path.c_str(), O_RDONLY | O_BINARY);
                const char* nothing = "NUL";
#else
                const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
                const char* nothing = "/dev/null";
#endif
                hFILE* h = fd >= 0 ? hdopen(fd, "r") : nullptr;
                BGZF* z = h ? bgzf_hopen(h, "r") : nullptr;
                if (!z) {
                    if (h) hclose_abruptly(h);
                    else if (fd >= 0) ::close(fd);
                    made.error = path + " could not be read";
                    return made;
                }
                auto job = std::async(std::launch::async, [&]() { return tbx_index(z, csi ? MIN_SHIFT : 0, &conf); });
                while (job.wait_for(std::chrono::milliseconds(50)) != std::future_status::ready) {
                    if (!progress(size > 0 ? (float)std::min(1.0, (double)filePosition(fd) / size) : -1.0f)) {
                        made.stopped = true;
                        const int empty = ::open(nothing, O_RDONLY);
                        if (empty >= 0) {
                            dup2(empty, fd);
                            ::close(empty);
                        }
                        break;
                    }
                }
                tbx_t* index = job.get();
                const bool readError = z->errcode != 0;
                bgzf_close(z);
                if (made.stopped) {
                    if (index) tbx_destroy(index);
                    return made;
                }
                if (index) {
                    errno = 0;
                    if (hts_idx_save_as(index->idx, path.c_str(), to.c_str(), csi ? HTS_FMT_CSI : HTS_FMT_TBI) < 0) made.error = notWritten(path);
                    tbx_destroy(index);
                    return made;
                }
                if (readError) {
                    made.error = damaged(path);
                    return made;
                }
                longest = 0;
                bool goOn = true;
                const std::string where = firstUnsorted(path, conf, longest, [&](float part) { return goOn = progress(part); });
                if (!goOn) {
                    made.stopped = true;
                    return made;
                }
                if (!where.empty()) {
                    made.error = unsorted(path, kind, where);
                    return made;
                }
                if (csi || longest <= BAI_LIMIT) break;  // else again, as .csi
            }
            made.error = path + " has lines that could not be read, so it cannot be indexed";
            return made;
        }

        // The .crai lists the slices in file order. HTSlib makes one from an unsorted file as well, and
        // reads would then be missing from the view
        std::string cramUnsorted(const std::string& index) {
            BGZF* f = bgzf_open(index.c_str(), "r");
            if (!f) return "";
            kstring_t line = {0, 0, nullptr};
            std::set<long> seen;
            long chrom = LONG_MIN;
            long long last = 0;
            std::string where;
            while (where.empty() && bgzf_getline(f, '\n', &line) >= 0) {
                long c = 0;
                long long start = 0;
                if (std::sscanf(line.s, "%ld\t%lld", &c, &start) != 2) continue;
                if (c != chrom) {
                    if (!seen.insert(c).second) where = "chromosome " + std::to_string(c + 1) + " again";
                    chrom = c;
                } else if (start < last && c >= 0) {
                    where = "chromosome " + std::to_string(c + 1) + ", position " + std::to_string(start);
                }
                last = start;
            }
            free(line.s);
            bgzf_close(f);
            return where;
        }

#ifndef _WIN32
        // sam_index_build() only takes a file name, so it is given a pipe, fed from here: what has gone in
        // is the progress, and closing it stops it. Returns its result, or -2 if it could not open the pipe
        int buildCramThroughPipe(const std::string& path, const std::string& to, int threads, double size, const Progress& progress, bool& stopped) {
            int ends[2];
            const int in = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
            if (in < 0) return -2;
            if (pipe(ends) != 0) {
                ::close(in);
                return -2;
            }
            for (const int end : ends) fcntl(end, F_SETFD, FD_CLOEXEC);
            fcntl(ends[1], F_SETFL, O_NONBLOCK);
            const std::string name = "/dev/fd/" + std::to_string(ends[0]);
            auto job = std::async(std::launch::async, [&]() { return sam_index_build3(name.c_str(), to.c_str(), 0, threads); });
            // The reading end stays open here until the end, so writing never raises SIGPIPE
            auto finished = [&]() { return job.wait_for(std::chrono::seconds(0)) == std::future_status::ready; };
            std::vector<char> buffer(1 << 18);
            double fed = 0;
            bool more = true;
            while (more && !stopped) {
                const ssize_t got = ::read(in, buffer.data(), buffer.size());
                if (got <= 0) break;
                for (ssize_t at = 0; at < got && more;) {
                    const ssize_t put = ::write(ends[1], buffer.data() + at, got - at);
                    if (put > 0) {
                        at += put;
                        fed += (double)put;
                        continue;
                    }
                    if (put < 0 && errno != EAGAIN && errno != EINTR) more = false;
                    if (!progress(size > 0 ? (float)std::min(1.0, fed / size) : -1.0f)) {
                        stopped = true;
                        more = false;
                    }
                    if (finished()) more = false;  // it gave up
                    pollfd ready{ends[1], POLLOUT, 0};
                    if (more) poll(&ready, 1, 50);
                }
            }
            ::close(ends[1]);
            const int result = job.get();
            ::close(ends[0]);
            ::close(in);
            return result;
        }
#endif

        Made buildCram(const std::string& path, const std::string& to, int threads, double size, const Progress& progress) {
            Made made;
            made.ending = ".crai";
            int result = -2;
            errno = 0;
#ifndef _WIN32
            result = buildCramThroughPipe(path, to, threads, size, progress, made.stopped);
#endif
            if (result == -2 && !made.stopped) {  // there is no pipe to be had: the progress is unknown
                progress(-1);
                result = sam_index_build3(path.c_str(), to.c_str(), 0, threads);
                made.stopped = !progress(-1);
            }
            if (made.stopped) return made;
            if (result == -4) made.error = notWritten(path);
            else if (result < 0) made.error = damaged(path);
            else {
                const std::string where = cramUnsorted(to);
                if (!where.empty()) made.error = unsorted(path, Kind::Cram, where);
            }
            return made;
        }

    }

    std::string build(const std::string& path, int threads, const Progress& progress) {
        const Kind kind = kindOf(path);
        if (kind == Kind::Other) return "GW does not make indexes for this type of file: " + path;
        if (Utils::isRemote(path)) return whyNone(path);
        std::error_code ec;
        if (!fs::is_regular_file(path, ec)) return path + " was not found";
        if (!existing(path, kind).empty()) return "";
        const std::string problem = obstacle(path);
        if (!problem.empty()) return problem;

        const double size = (double)fs::file_size(path, ec);
        static std::atomic<int> count{0};
        const std::string part = path + ".gw-index-" + std::to_string((long)getpid()) + "-" + std::to_string(++count) + ".part";
        Made made = kind == Kind::Cram ? buildCram(path, part, threads, size, progress)
                  : kind == Kind::Bam || kind == Kind::Bcf ? buildRecords(path, part, kind, threads, size, progress)
                  : buildText(path, part, kind, size, progress);
        if (made.error.empty() && !made.stopped && existing(path, kind).empty()) {  // or it was made elsewhere meanwhile
            fs::rename(part, path + made.ending, ec);
            if (!ec) return "";
            made.error = "The index of " + path + " could not be saved: " + ec.message();
        }
        fs::remove(part, ec);
        return made.error;
    }

    static std::atomic<bool> interrupted{false};

    bool buildAll(const std::vector<std::string>& paths, int threads) {
        for (const auto& path : paths) {
            if (!missing(path)) continue;
            std::cerr << "Building the index of " << path << std::endl;
            const bool terminal = isatty(fileno(stderr)) != 0;
            int shown = -1;
            // CTRL + C stops it, and then takes away the unfinished file
            const auto before = std::signal(SIGINT, [](int) { interrupted = true; });
            const std::string error = build(path, threads, [&](float part) {
                const int percent = (int)(part * 100);
                if (terminal && part >= 0 && percent != shown) std::cerr << "\r" << (shown = percent) << "% " << std::flush;
                return !interrupted;
            });
            std::signal(SIGINT, before);
            if (terminal && shown >= 0) std::cerr << "\r     \r" << std::flush;
            if (interrupted) {
                std::cerr << "Stopped" << std::endl;
                return false;
            }
            if (!error.empty()) {
                std::cerr << "Error: " << error << std::endl;
                return false;
            }
        }
        return true;
    }

    struct Build::State {
        std::atomic<bool> stop{false}, done{false};
        std::atomic<float> part{-1};
        std::string error;
        std::thread thread;
    };

    Build::Build(const std::string& path, int threads) : state(std::make_shared<State>()) {
        state->thread = std::thread([s = state, path, threads]() {
            try {
                s->error = build(path, threads, [&](float part) { s->part = part; return !s->stop; });
            } catch (const std::exception& e) {
                s->error = path + " could not be indexed: " + e.what();
            }
            s->done = true;
        });
    }

    Build::~Build() {
        state->stop = true;
        for (int i = 0; i < 200 && !state->done; ++i) std::this_thread::sleep_for(std::chrono::milliseconds(10));
        // Only a CRAM on Windows can not be stopped. It finishes on its own, and its result is deleted
        if (state->done) state->thread.join();
        else state->thread.detach();
    }

    bool Build::done() const { return state->done; }
    float Build::progress() const { return state->part; }
    std::string Build::error() const { return state->done ? state->error : ""; }

#endif

    void Waiting::stop() {
        build.reset();
        files.clear();
        agreed = false;
        made = 0;
    }

}

namespace Manager {

    bool GwPlot::askForIndex(const std::string &path, bool vcf_as_track, bool bed_as_track) {
#ifdef __EMSCRIPTEN__
        return false;
#else
        if (!indexing.canAsk || remoteCommand || !Index::canBuild(path)) return false;
        for (const auto &f : indexing.files) {
            if (f.path == path && f.vcfAsTrack == vcf_as_track && f.bedAsTrack == bed_as_track) return true;
        }
        indexing.files.push_back({path, vcf_as_track, bed_as_track});
        redraw = true;
        return true;
#endif
    }

    void GwPlot::updateIndexing() {
        auto &w = indexing;
        if (w.build && w.build->done()) {
            const std::string error = w.build->error();
            w.build.reset();
            if (error.empty()) {
                ++w.made;
            } else {
                std::cerr << "Error: " << error << std::endl;
                if (!w.problems.empty()) w.problems += "\n\n";
                w.problems += Notices::shortText({error, w.files.empty() ? "" : w.files.front().path});
                if (!w.files.empty()) w.files.erase(w.files.begin());
            }
        }
        while (!w.build && !w.files.empty() && !Index::missing(w.files.front().path)) {
            Index::Waiting::File f = w.files.front();
            w.files.erase(w.files.begin());
            if (undo) undo->absorb();
            const auto isOpen = [&](const HGW::GwTrack &t) { return t.path == f.path; };
            if (!Index::needed(f.path) && std::any_of(tracks.begin(), tracks.end(), isOpen)) {
                try {
                    reloadPathBackedTracks();  // it was read whole
                } catch (...) {
                    notify("A track could not be read again");
                }
            } else if (std::find(bam_paths.begin(), bam_paths.end(), f.path) == bam_paths.end()
                       && addTrack(f.path, true, f.vcfAsTrack, f.bedAsTrack)) {
                rememberRecent("recent-files", f.path);
                if (w.resumeLabels && !variantTracks.empty() && currentVarTrack && currentVarTrack->path == f.path) {
                    resumeLabelling();
                    if (!showVariantFileInAlignmentView()) mode = Show::TILED;
                }
                fetchRefSeqs();
            }
            redraw = true;
            processed = false;
            imageCache.clear();
            imageCacheQueue.clear();
            for (auto &cl: collections) cl.resetDrawState();
            if (undo) undo->commit(Undo::History::CLICK, "open file");
        }
        if (w.files.empty()) {
            w.agreed = false;
            w.made = 0;
            w.resumeLabels = false;
            std::vector<std::string> commands;
            commands.swap(w.commands);
            for (const auto &c : commands) {
                inputText = c;
                commandProcessed();
            }
        } else if (w.agreed && !w.build) {
            w.build = std::make_unique<Index::Build>(w.files.front().path, opts.threads);
        }
    }

}
