#ifndef __EMSCRIPTEN__

// httplib brings in the system's socket headers (all of windows.h on Windows), so nothing else in
// GW includes it, and it comes after GW's own headers
#include "plot_manager.h"
#include "share.h"
#include "ui_style.h"
#include "utils.h"
#include "include/core/SkBitmap.h"
#include "include/core/SkPixmap.h"
#include "include/core/SkSamplingOptions.h"
#include "include/core/SkStream.h"
#include "include/encode/SkJpegEncoder.h"
#include "include/encode/SkPngEncoder.h"
#include "httplib.h"
#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
#include <openssl/bio.h>
#include <openssl/pem.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_map>
#include <zlib.h>


// The web version of GW, made by 'make viewer' or fetched by 'make prep'. Its files are already
// compressed: a line with the name, size and type of each, an empty line, then their bytes
#ifdef GW_VIEWER_PACK
#define GW_STR2(x) #x
#define GW_STR(x) GW_STR2(x)
#define GW_SYM(x) GW_STR(__USER_LABEL_PREFIX__) x
#if defined(__APPLE__)
#define GW_PACK_SECTION ".section __DATA,__const\n"
#elif defined(_WIN32)
#define GW_PACK_SECTION ".section .rdata,\"dr\"\n"
#else
#define GW_PACK_SECTION ".section .rodata\n"
#endif
__asm__(GW_PACK_SECTION
        ".globl " GW_SYM("gw_viewer_pack") "\n.globl " GW_SYM("gw_viewer_pack_end") "\n.balign 16\n"
        GW_SYM("gw_viewer_pack") ":\n.incbin \"" GW_VIEWER_PACK "\"\n"
        GW_SYM("gw_viewer_pack_end") ":\n.byte 0\n.text\n");
extern "C" const char gw_viewer_pack[];
extern "C" const char gw_viewer_pack_end[];
#endif

namespace Share {

    namespace fs = std::filesystem;
    using Clock = std::chrono::steady_clock;

    // Only http(s) addresses open in a browser
    static bool isWebAddress(const std::string& path) {
        return Utils::startsWith(path, "http://") || Utils::startsWith(path, "https://");
    }

    static std::string fileNameOf(const std::string& path) {
        if (Utils::isRemote(path)) {
            const std::string p = path.substr(0, path.find_first_of("?#"));
            return p.substr(p.find_last_of('/') + 1);
        }
        return fs::path(path).filename().string();
    }

    // The index files beside a file, as the web version looks for them
    static std::vector<std::string> indexesOf(const std::string& path, File::Kind kind) {
        const std::string stem = fs::path(path).replace_extension().string();
        std::vector<std::string> names;
        if (kind == File::Genome) names = {path + ".fai", path + ".gzi"};
        else if (Utils::endsWith(path, ".cram")) names = {path + ".crai", stem + ".crai"};
        else if (Utils::endsWith(path, ".bam")) names = {path + ".bai", stem + ".bai", path + ".csi"};
        else if (Utils::endsWith(path, ".gz") || Utils::endsWith(path, ".bgz")) names = {path + ".tbi", path + ".csi"};
        else if (Utils::endsWith(path, ".bcf")) names = {path + ".csi"};
        std::vector<std::string> found;
        std::error_code ec;
        for (const auto& name : names) if (fs::is_regular_file(name, ec)) found.push_back(name);
        return found;
    }

    static std::string problemWith(const std::string& path, File::Kind kind) {
        if (Utils::isRemote(path)) {
            return isWebAddress(path) ? "" : "Browsers cannot open " + path.substr(0, path.find("://")) + " addresses";
        }
        std::error_code ec;
        if (!fs::is_regular_file(path, ec)) return "Not a file";
        const std::string name = path;
        auto ends = [&](std::initializer_list<const char*> exts) {
            return std::any_of(exts.begin(), exts.end(), [&](const char* e) { return Utils::endsWith(name, e); });
        };
        const bool compressed = ends({".gz", ".bgz"});
        if (kind == File::Track || kind == File::Variants) {
            if (!ends({".bed", ".bed.gz", ".vcf", ".vcf.gz", ".bcf", ".gff", ".gff.gz", ".gff3", ".gff3.gz", ".gtf", ".gtf.gz",
                       ".bw", ".bb", ".bigwig", ".bigbed", ".bigWig", ".bigBed"})) return "The web version cannot open this type of file";
            if (ends({".bed", ".vcf", ".gff", ".gff3", ".gtf"}) && fs::file_size(path, ec) > 16u * 1024 * 1024) {
                return "Over 16 MB: compress it with bgzip and index it with tabix";
            }
        }
        const auto indexes = indexesOf(path, kind);
        if (kind == File::Genome) {
            if (indexes.empty() || !Utils::endsWith(indexes[0], ".fai")) return "Needs a .fai index beside it";
            if (compressed && indexes.size() < 2) return "Needs a .gzi index beside it";
        } else if (indexes.empty() && (kind == File::Bam || compressed || ends({".bcf"}))) {
            return "Needs an index beside it";
        }
        return "";
    }

    // The path and kind of every open file; no file is touched, so this is cheap enough for each frame
    static std::vector<std::pair<File::Kind, std::string>> openPaths(const Manager::GwPlot& plot) {
        std::vector<std::pair<File::Kind, std::string>> out;
        auto add = [&](File::Kind kind, const std::string& path) {
            if (path.empty()) return;
            for (const auto& o : out) if (o.second == path) return;
            out.emplace_back(kind, path);
        };
        add(File::Genome, plot.reference);
        for (const auto& path : plot.bam_paths) add(File::Bam, path);
        for (const auto& t : plot.tracks) {
            if (t.kind != HGW::FType::INTRON && t.kind != HGW::FType::MOTIF && t.kind != HGW::FType::ROI) add(File::Track, t.path);
        }
        for (const auto& v : plot.variantTracks) {
            if (v.type != HGW::TrackType::IMAGES) add(File::Variants, v.path);
        }
        return out;
    }

    static std::vector<File> describe(const std::vector<std::pair<File::Kind, std::string>>& paths) {
        std::vector<File> files;
        for (const auto& p : paths) {
            files.push_back({p.first, p.second, fileNameOf(p.second), problemWith(p.second, p.first), Utils::isRemote(p.second)});
        }
        return files;
    }

    std::vector<File> openFiles(const Manager::GwPlot& plot) { return describe(openPaths(plot)); }

    struct Asset { std::string type; const char* data; size_t size; };

    static const std::unordered_map<std::string, Asset>& viewerFiles() {
        static const auto files = [] {
            std::unordered_map<std::string, Asset> out;
#ifdef GW_VIEWER_PACK
            const char *at = gw_viewer_pack, *const end = gw_viewer_pack_end;
            std::vector<std::pair<std::string, Asset>> listed;
            while (at < end) {
                const char* eol = (const char*)std::memchr(at, '\n', end - at);
                if (!eol) break;
                std::istringstream line(std::string(at, eol));
                at = eol + 1;
                std::string name, type;
                size_t size = 0;
                if (!(line >> name >> size >> type)) break;
                listed.push_back({name, {type, nullptr, size}});
            }
            for (auto& item : listed) {
                if (item.second.size > (size_t)(end - at)) return std::unordered_map<std::string, Asset>();
                item.second.data = at;
                at += item.second.size;
                out.insert(item);
            }
#endif
            return out;
        }();
        return files;
    }

    bool available() { return viewerFiles().count("gw.html") > 0; }

    static std::string randomToken() {
        static const char letters[] = "ABCDEFGHJKLMNPQRSTUVWXYZabcdefghijkmnopqrstuvwxyz23456789";
        std::random_device source;
        std::uniform_int_distribution<int> pick(0, (int)sizeof(letters) - 2);
        std::string token;
        for (int i = 0; i < 24; ++i) token += letters[pick(source)];  // about 140 bits
        return token;
    }

    // The address other computers on the network reach this one by. Connecting a UDP socket sends nothing
    static std::string networkAddress() {
        std::string address = "127.0.0.1";
        const socket_t sock = ::socket(AF_INET, SOCK_DGRAM, 0);
        if (sock == INVALID_SOCKET) return address;
        sockaddr_in to{};
        to.sin_family = AF_INET;
        to.sin_port = htons(53);
        to.sin_addr.s_addr = htonl(0xC0000201);  // 192.0.2.1, an address set aside for documentation
        sockaddr_in self{};
        socklen_t length = sizeof(self);
        char text[INET_ADDRSTRLEN] = "";
        if (::connect(sock, (const sockaddr*)&to, sizeof(to)) == 0 && ::getsockname(sock, (sockaddr*)&self, &length) == 0
            && ::inet_ntop(AF_INET, &self.sin_addr, text, sizeof(text))) address = text;
#ifdef _WIN32
        ::closesocket(sock);
#else
        ::close(sock);
#endif
        return address;
    }

    // Whether this computer has an address, found by asking for a port on it
    static bool isOurs(const std::string& address) {
        sockaddr_in self{};
        self.sin_family = AF_INET;
        if (::inet_pton(AF_INET, address.c_str(), &self.sin_addr) != 1) return false;
        const socket_t sock = ::socket(AF_INET, SOCK_DGRAM, 0);
        if (sock == INVALID_SOCKET) return false;
        const bool ours = ::bind(sock, (const sockaddr*)&self, sizeof(self)) == 0;
#ifdef _WIN32
        ::closesocket(sock);
#else
        ::close(sock);
#endif
        return ours;
    }

    static std::string hostName() {
        char name[256] = "";
        return ::gethostname(name, sizeof(name) - 1) == 0 ? name : "";
    }

    // How people's own computers can get here
    struct Route {
        std::string address;  // of this computer
        std::string login;    // of the computer they came through, when this is a node of a cluster behind it
        bool ssh{false};
    };

    static Route route() {
        Route r;
        std::string reached;
        if (const char* ssh = std::getenv("SSH_CONNECTION")) {  // their address and port, then the ones they connected to
            std::istringstream parts(ssh);
            std::string from, port;
            parts >> from >> port >> reached;
            r.ssh = !reached.empty();
            if (Utils::startsWith(reached, "::ffff:")) reached = reached.substr(7);
        }
        // Not one that only means something on this computer: a tunnel's, or one named by a network card
        if (Utils::startsWith(reached, "127.") || reached == "::1" || reached.find('%') != std::string::npos) reached.clear();
        if (isOurs(reached)) {  // they got here with it, which can not be said of the others this computer has
            r.address = reached;
            return r;
        }
        r.address = networkAddress();
        // Jobs of a cluster are given the environment of the computer they were sent from
        const std::string here = hostName();
        for (const char* v : {"SLURM_SUBMIT_HOST", "PBS_O_HOST", "SGE_O_HOST", "LSB_SUB_HOST"}) {
            const char* host = std::getenv(v);
            if (!host || !*host) continue;
            const std::string from = host;
            if (from.substr(0, from.find('.')) == here.substr(0, here.find('.'))) return r;  // it runs where it was sent from
            r.login = from;
            break;
        }
        if (reached.find('.') != std::string::npos) r.login = reached;  // known to work from outside the cluster
        return r;
    }

    static std::string jsonString(const std::string& s) {
        std::string out = "\"";
        char hex[8];
        for (const char c : s) {
            if (c == '"' || c == '\\') { out += '\\'; out += c; }
            else if ((unsigned char)c < 0x20 || c == '<') { std::snprintf(hex, sizeof(hex), "\\u%04x", (unsigned)c); out += hex; }
            else out += c;
        }
        return out + "\"";
    }

    static std::string urlEncode(const std::string& s) {
        std::string out;
        char hex[4];
        for (const unsigned char c : s) {
            if (std::isalnum(c) || c == '-' || c == '_' || c == '.' || c == '~') out += (char)c;
            else { std::snprintf(hex, sizeof(hex), "%%%02X", c); out += hex; }
        }
        return out;
    }

    // Everything the server's threads share with GW, behind one lock
    // Where each chromosome is in a .bai file
    struct BamIndex {
        std::vector<std::pair<size_t, size_t>> parts;  // begin and end
        size_t size{0};
        fs::file_time_type changed;
    };

    static std::shared_ptr<const BamIndex> readBamIndex(const std::string& path) {
        std::error_code ec;
        auto out = std::make_shared<BamIndex>();
        out->changed = fs::last_write_time(path, ec);
        std::ifstream in(path, std::ios::binary);
        const std::string data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        out->size = data.size();
        size_t at = 0;
        bool good = !ec && data.compare(0, 4, "BAI\1", 4) == 0;
        auto number = [&](size_t where) {
            if (where + 4 > data.size()) { good = false; return (uint32_t)0; }
            const auto* b = (const unsigned char*)data.data() + where;
            return (uint32_t)b[0] | (uint32_t)b[1] << 8 | (uint32_t)b[2] << 16 | (uint32_t)b[3] << 24;
        };
        const uint32_t n = number(4);
        at = 8;
        for (uint32_t i = 0; good && i < n; ++i) {
            const size_t begin = at;
            const uint32_t bins = number(at);
            at += 4;
            for (uint32_t b = 0; good && b < bins; ++b) at += 8 + (size_t)number(at + 4) * 16;
            at += 4 + (size_t)number(at) * 8;
            if (at > data.size()) good = false;
            if (good) out->parts.emplace_back(begin, at);
        }
        return good ? out : nullptr;
    }

    static std::string gzip(const std::string& data) {
        z_stream z{};
        if (deflateInit2(&z, 4, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) != Z_OK) return "";
        std::string out(deflateBound(&z, (uLong)data.size()) + 32, '\0');
        z.next_in = (Bytef*)data.data();
        z.avail_in = (uInt)data.size();
        z.next_out = (Bytef*)&out[0];
        z.avail_out = (uInt)out.size();
        const bool done = deflate(&z, Z_FINISH) == Z_STREAM_END;
        out.resize(done ? z.total_out : 0);
        deflateEnd(&z);
        return out;
    }

    constexpr long long FOLLOWER_GONE_MS = 3000;
    constexpr int ROUGH_WIDTH = 1000;  // pixels, of a picture of a moving view

    struct Server {
        std::unique_ptr<httplib::Server> http;
        std::thread thread;
        std::string token, address;
        int port{0};
        bool network{false}, encrypted{false};
        bool warns{false};  // see browsersWarn()
        std::atomic<bool> closing{false};  // sharing stopped, so files half sent are not finished

        std::mutex lock;
        std::unordered_map<std::string, std::string> served;       // name in the link -> file on disk
        std::string view;                                          // the commands a new viewer runs, as JSON
        std::string password, pass;                                // what people type, and what their browser then shows
        std::unordered_map<std::string, std::pair<int, Clock::time_point>> wrong;  // address -> wrong passwords, and the last
        std::unordered_map<std::string, Clock::time_point> seen;   // viewer -> when it last said it was there

        // Only GW's own thread uses these
        std::vector<std::pair<File::Kind, std::string>> paths;
        std::vector<File> files;
        std::set<std::string> shared;
        std::unordered_map<std::string, int> ids;  // a file keeps its link while sharing lasts

        // Pictures for people who follow. The newest one only: a slow connection misses some, and never falls behind
        struct Sent { std::string data, type, place, colours; long number{0}; bool over{false}; };
        std::atomic<bool> following{false};
        std::atomic<long long> asked{-1};                              // when a follower last asked, in ms
        std::string colours;                                           // of the theme. This and the next four under lock
        std::string pointer;                                           // where it is, or nothing
        std::shared_ptr<const Sent> picture, over;                     // the whole window, and what changed since
        std::unordered_map<std::string, Clock::time_point> followers;
        long number{0};

        // One waits at most to be encoded, on a thread of its own as a large one takes 0.1 s
        struct Job { std::vector<uint32_t> pixels; int width, height; bool final; std::string place, colours; };
        std::mutex jobLock;
        std::condition_variable jobReady;
        std::unique_ptr<Job> job;
        std::atomic<bool> encoding{false};
        bool finished{false};
        std::thread encoder;

        double changedAt{-1e9}, sentAt{-1e9};  // GW's own thread
        bool owed{true};

        std::mutex indexLock;
        std::unordered_map<std::string, std::shared_ptr<const BamIndex>> indexes;  // of BAMs, for sending in parts
    };
    static Server* server = nullptr;  // never destroyed by exit(), whose static destructors must not find a running thread
    static std::atomic<int> ending{0};  // stopped, with connections still to close

    static void sendFile(const Server& s, const std::string& path, httplib::Response& res) {
        auto in = std::make_shared<std::ifstream>(path, std::ios::binary);
        std::error_code ec;
        const auto size = fs::file_size(path, ec);
        if (!*in || ec) { res.status = 404; return; }
        const auto changed = (long long)fs::last_write_time(path, ec).time_since_epoch().count();
        res.set_header("ETag", "\"" + std::to_string(size) + "-" + std::to_string(changed) + "\"");
        res.set_content_provider((size_t)size, "application/octet-stream", [in, &s](size_t offset, size_t length, httplib::DataSink& sink) {
            if (s.closing) return false;
            char buffer[64 * 1024];
            in->clear();
            in->seekg((std::streamoff)offset);
            in->read(buffer, (std::streamsize)std::min(length, sizeof(buffer)));
            return in->gcount() > 0 && sink.write(buffer, (size_t)in->gcount());
        });
    }

    // A .bai file where only one chromosome has anything, or none has. It is most of what a viewer would
    // otherwise wait for: about 9 MB for a human genome, and 0.4 MB this way
    static void sendIndexPart(Server& s, const std::string& path, const std::string& chrom, httplib::Response& res) {
        res.status = 404;
        if (!Utils::endsWith(path, ".bai")) return;
        std::shared_ptr<const BamIndex> index;
        {
            std::lock_guard<std::mutex> guard(s.indexLock);
            auto& known = s.indexes[path];
            std::error_code ec;
            if (!known || known->changed != fs::last_write_time(path, ec)) known = readBamIndex(path);
            index = known;
        }
        const long wanted = chrom == "none" ? -1 : std::strtol(chrom.c_str(), nullptr, 10);
        if (!index || wanted >= (long)index->parts.size()) return;
        std::ifstream in(path, std::ios::binary);
        std::string out(8, '\0');
        in.read(&out[0], 8);
        for (long i = 0; i < (long)index->parts.size(); ++i) {
            if (i != wanted) { out.append(8, '\0'); continue; }
            const auto& p = index->parts[i];
            const size_t at = out.size();
            out.resize(at + p.second - p.first);
            in.seekg((std::streamoff)p.first);
            in.read(&out[at], (std::streamsize)(p.second - p.first));
        }
        if (!in) return;
        const std::string packed = gzip(out);
        if (packed.empty()) return;
        res.status = 200;
        res.set_header("X-GW-Index", "part");
        res.set_header("Content-Encoding", "gzip");
        res.set_content(packed, "application/octet-stream");
    }

    static long long milliseconds() {
        return std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now().time_since_epoch()).count();
    }

    // picture?id=ME&full=F&after=N: the whole window if that is newer than number F, or what changed on it since if
    // that is newer than N (transparent where nothing did, to lay over it), or 204. Followers ask a few times a second. Holding
    // each request until there is one would take a thread per person
    static void sendFollower(Server& s, const httplib::Request& req, httplib::Response& res) {
        res.status = 204;
        if (!s.following) { res.set_header("X-GW-Follow", "off"); return; }
        const long after = std::strtol(req.get_param_value("after").c_str(), nullptr, 10);
        const long full = std::strtol(req.get_param_value("full").c_str(), nullptr, 10);
        const std::string id = req.get_param_value("id").substr(0, 32);
        std::shared_ptr<const Server::Sent> picture;
        std::string pointer;
        {
            std::lock_guard<std::mutex> guard(s.lock);
            const auto now = Clock::now();
            for (auto it = s.followers.begin(); it != s.followers.end();) {
                it = now - it->second > std::chrono::seconds(10) ? s.followers.erase(it) : std::next(it);
            }
            if (!id.empty() && s.followers.size() < 10000) s.followers[id] = now;
            picture = s.picture && s.picture->number == full ? s.over : s.picture;
            pointer = s.pointer;
        }
        if (!pointer.empty()) res.set_header("X-GW-Pointer", pointer);  // on every answer, as it moves more than the picture changes
        const long long now = milliseconds(), before = s.asked.exchange(now);
        if (before < 0 || now - before > FOLLOWER_GONE_MS) glfwPostEmptyEvent();  // GW may be asleep, and owe one
        if (!picture || picture->number == after) return;
        res.status = 200;
        res.set_header("X-GW-Picture", std::to_string(picture->number));
        if (picture->over) res.set_header("X-GW-Over", "1");
        res.set_header("X-GW-Place", picture->place);
        res.set_header("X-GW-Colours", picture->colours);
        res.set_content(picture->data, picture->type);
    }

    // Which squares of a picture differ from another, and the share of them that do. Squares and not pixels, as
    // those left in a moving view that happen to be the same would make it look still, and compress badly
    struct Changes {
        static constexpr int SIDE = 16;
        std::vector<char> square;
        int across{0};
        double share{1};
        Changes(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b, int w, int h) {
            if (a.size() != b.size() || a.size() != (size_t)w * (size_t)h) return;
            across = (w + SIDE - 1) / SIDE;
            square.assign((size_t)across * (size_t)((h + SIDE - 1) / SIDE), 0);
            for (int y = 0; y < h; ++y) {
                for (int i = 0; i < across; ++i) {
                    char& changed = square[(size_t)(y / SIDE) * across + i];
                    const size_t from = (size_t)y * w + (size_t)i * SIDE;
                    if (!changed) changed = std::memcmp(&a[from], &b[from], (size_t)std::min(SIDE, w - i * SIDE) * 4) != 0;
                }
            }
            share = (double)std::count(square.begin(), square.end(), 1) / (double)square.size();
        }
        bool at(int x, int y) const { return square[(size_t)(y / SIDE) * across + x / SIDE]; }
    };

    // While the view moves, each picture is small and rough. When it stops there is a sharp one, and after that
    // only what changes on it, such as menus, which stay sharp that way and take little to send
    static void encodePictures(Server& s) {
        std::vector<uint32_t> sharp, before;  // the sharp picture people have, if they do, and the last one of any kind
        constexpr double MUCH = 0.35;
        constexpr size_t LARGE = 40000;  // bytes
        size_t lastOver = 0;
        while (true) {
            std::unique_ptr<Server::Job> job;
            {
                std::unique_lock<std::mutex> wait(s.jobLock);
                s.jobReady.wait(wait, [&] { return s.finished || s.job; });
                if (s.finished) return;
                job = std::move(s.job);
            }
            const int w = job->width, h = job->height;
            for (int y = 0; y < h / 2; ++y) std::swap_ranges(job->pixels.begin() + (long)y * w, job->pixels.begin() + (long)(y + 1) * w, job->pixels.begin() + (long)(h - 1 - y) * w);
            for (auto& p : job->pixels) p |= 0xff000000u;
            {
                std::lock_guard<std::mutex> guard(s.lock);
                if (!s.picture) sharp.clear();  // following was turned off and on
            }
            auto sent = std::make_shared<Server::Sent>();
            const Changes changes(sharp, job->pixels, w, h);
            // Once a large change is over, a whole picture, so that what comes next is small again
            sent->over = changes.share <= MUCH && !(job->final && lastOver > LARGE && changes.share > 0.02);
            const bool rough = !sent->over && !job->final && Changes(before, job->pixels, w, h).share > MUCH;
            before = job->pixels;
            if (sent->over) {
                for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) if (!changes.at(x, y)) job->pixels[(size_t)y * w + x] = 0;
            } else if (rough) sharp.clear();
            else sharp = job->pixels;

            SkPixmap pixels(SkImageInfo::Make(w, h, kRGBA_8888_SkColorType, sent->over ? kUnpremul_SkAlphaType : kOpaque_SkAlphaType),
                            job->pixels.data(), (size_t)w * 4);
            SkBitmap reduced;
            SkDynamicMemoryWStream out;
            bool good = true;
            if (rough) {
                if (w > ROUGH_WIDTH) {
                    const int height = std::max(1, (int)((long long)h * ROUGH_WIDTH / w));
                    good = reduced.tryAllocPixels(pixels.info().makeWH(ROUGH_WIDTH, height))
                           && pixels.scalePixels(reduced.pixmap(), SkSamplingOptions(SkFilterMode::kLinear, SkMipmapMode::kNearest));
                    pixels = reduced.pixmap();
                }
                SkJpegEncoder::Options options;
                options.fQuality = 55;
                good = good && SkJpegEncoder::Encode(&out, pixels, options);
            } else good = SkPngEncoder::Encode(&out, pixels, SkPngEncoder::Options());
            if (good) {
                const auto data = out.detachAsData();
                sent->data.assign((const char*)data->data(), data->size());
                lastOver = sent->over ? sent->data.size() : 0;
                sent->type = rough ? "image/jpeg" : "image/png";
                sent->place = job->place;
                sent->colours = job->colours;
                std::lock_guard<std::mutex> guard(s.lock);
                const auto& old = sent->over ? s.over : s.picture;
                const bool same = old && old->data == sent->data && old->place == sent->place && old->colours == sent->colours;
                if (s.following && !same && (s.picture || !sent->over)) {
                    sent->number = ++s.number;
                    if (sent->over) s.over = std::move(sent);
                    else { s.picture = std::move(sent); s.over = nullptr; }
                }
            } else sharp.clear();
            s.encoding = false;
        }
    }

    constexpr int WRONG_PASSWORDS = 10;
    constexpr std::chrono::minutes WRONG_WAIT{5};

    // Takes as long wherever the first difference is, so that the time says nothing about it
    static bool same(const std::string& given, const std::string& right) {
        volatile unsigned char differs = given.size() != right.size();
        for (size_t i = 0; i < given.size() && !right.empty(); ++i) differs = differs | (unsigned char)(given[i] ^ right[i % right.size()]);
        return !differs;
    }

    static bool allowed(Server& s, const httplib::Request& req) {
        std::lock_guard<std::mutex> guard(s.lock);
        if (s.password.empty()) return true;
        std::istringstream cookies(req.get_header_value("Cookie"));
        for (std::string c; std::getline(cookies >> std::ws, c, ';');) if (Utils::startsWith(c, "gw_pass=") && same(c.substr(8), s.pass)) return true;
        return false;
    }

    static void askPassword(Server& s, httplib::Response& res) {
        std::string page = R"(<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>GW</title>
<style>
  :root { --canvas: #15171c; --panel: #20232b; --border: #3a3f4b; --text: #e8eaee; --accent: #2f6fdb; --ink: #fff; }
  * { box-sizing: border-box; margin: 0; }
  body { min-height: 100dvh; display: flex; align-items: center; justify-content: center; padding: 16px; background: var(--canvas); color: var(--text); font: 16px system-ui, sans-serif; }
  form { width: 100%; max-width: 340px; padding: 24px; border: 1px solid var(--border); border-radius: 10px; background: var(--panel); }
  h1 { font-size: 18px; margin-bottom: 14px; }
  input, button { width: 100%; min-height: 44px; border-radius: 6px; font: inherit; }
  input { padding: 0 12px; border: 1px solid var(--border); background: var(--canvas); color: var(--text); }
  button { margin-top: 12px; border: 0; background: var(--accent); color: var(--ink); font-weight: 600; cursor: pointer; }
  button:disabled { opacity: .5; cursor: default; }
  p { min-height: 1.4em; margin-top: 12px; line-height: 1.4; }
</style></head><body>
<form><h1><label for="password">Enter the password to open GW</label></h1>
<input id="password" type="password" autocomplete="current-password" autocapitalize="off" autofocus required>
<button>Open</button><p role="alert"></p></form>
<script>
const colours = 'COLOURS'.split(' ');
['canvas', 'panel', 'border', 'text', 'accent', 'ink'].forEach((name, i) => { if (/^[0-9a-f]{6}$/.test(colours[i])) document.documentElement.style.setProperty('--' + name, '#' + colours[i]); });
const form = document.querySelector('form'), input = form.querySelector('input'), button = form.querySelector('button'), message = form.querySelector('p');
form.onsubmit = async event => {
  event.preventDefault();
  button.disabled = true;
  message.textContent = '';
  try {
    const reply = await fetch('password', {method: 'POST', headers: {'Content-Type': 'text/plain'}, body: input.value});
    if (!reply.ok) { message.textContent = reply.status === 404 ? 'Sharing has stopped.' : await reply.text(); input.select(); }
    else if (!(await fetch('view', {cache: 'no-store'})).ok) message.textContent = 'The password is right, but this browser did not keep it. Allow cookies for this page.';
    else { location.reload(); return; }
  } catch (error) { message.textContent = 'GW did not answer. Sharing may have stopped.'; }
  button.disabled = false;
};
</script></body></html>
)";
        {
            std::lock_guard<std::mutex> guard(s.lock);
            page.replace(page.find("COLOURS"), 7, s.colours);
        }
        res.set_content(page, "text/html;charset=utf-8");
    }

    static void takePassword(Server& s, const httplib::Request& req, httplib::Response& res) {
        res.set_header("Cache-Control", "no-store");
        if (req.path != "/s/" + s.token + "/password") { res.status = 404; return; }
        std::lock_guard<std::mutex> guard(s.lock);
        const auto now = Clock::now();
        for (auto it = s.wrong.begin(); it != s.wrong.end();) it = now - it->second.second > WRONG_WAIT ? s.wrong.erase(it) : std::next(it);
        const auto before = s.wrong.find(req.remote_addr);
        if ((before != s.wrong.end() && before->second.first >= WRONG_PASSWORDS) || s.wrong.size() > 10000) {
            res.status = 429;
            res.set_content("Too many wrong passwords. Try again in 5 minutes.", "text/plain");
        } else if (!s.password.empty() && !same(req.body, s.password)) {
            auto& tries = s.wrong[req.remote_addr];
            ++tries.first;
            tries.second = now;
            res.status = 403;
            res.set_content("That is not the password.", "text/plain");
        } else {
            s.wrong.erase(req.remote_addr);
            // Only for this link, until the browser closes
            res.set_header("Set-Cookie", "gw_pass=" + s.pass + "; Path=/s/" + s.token + "; HttpOnly; SameSite=Lax" + (s.encrypted ? "; Secure" : ""));
            res.status = 204;
        }
    }

    static void handle(Server& s, const httplib::Request& req, httplib::Response& res) {
        res.set_header("Referrer-Policy", "no-referrer");  // the link is the key: other sites must not see it
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("X-Robots-Tag", "noindex");
        const std::string root = "/s/" + s.token;
        if (req.path == root) { res.set_redirect("./" + s.token + "/"); return; }
        if (!Utils::startsWith(req.path, root + "/")) {
            res.status = 404;
            res.set_content("Nothing is shared at this address. The link may be incomplete, or sharing may have been stopped.\n", "text/plain");
            return;
        }
        std::string name = req.path.substr(root.size() + 1);
        if (!allowed(s, req)) {
            res.status = 401;
            res.set_header("Cache-Control", "no-store");
            if (name.empty() || Utils::endsWith(name, ".html")) askPassword(s, res);
            else res.set_content("This link needs a password. Open it in a browser to enter it\n", "text/plain");
            return;
        }
        const bool front = name.empty();  // the page behind it depends on whether there is a view to follow
        if (front) name = s.following && viewerFiles().count("follow.html") ? "follow.html" : "gw.html";
        const auto asset = viewerFiles().find(name);
        if (asset != viewerFiles().end()) {
            res.set_header("Content-Encoding", "gzip");
            res.set_header("Cache-Control", front ? "no-store" : "private, max-age=86400");
            res.set_content(asset->second.data, asset->second.size, asset->second.type);
            return;
        }
        res.set_header("Cache-Control", "no-store");  // no copy of the data is left in the viewer's browser cache
        if (name == "view") {
            std::lock_guard<std::mutex> guard(s.lock);
            res.set_content(s.view, "application/json");
            return;
        }
        if (name == "picture") { sendFollower(s, req, res); return; }
        if (name == "here") {  // each viewer calls this every few seconds
            std::lock_guard<std::mutex> guard(s.lock);
            const auto now = Clock::now();
            for (auto it = s.seen.begin(); it != s.seen.end();) {
                it = now - it->second > std::chrono::seconds(60) ? s.seen.erase(it) : std::next(it);
            }
            const std::string id = req.get_param_value("id").substr(0, 32);
            if (req.has_param("gone")) s.seen.erase(id);
            else if (!id.empty() && s.seen.size() < 10000) s.seen[id] = now;
            res.set_content(s.following ? "{\"following\":true,\"colours\":" + jsonString(s.colours) + "}" : "{}", "application/json");
            return;
        }
        std::string path;
        {
            std::lock_guard<std::mutex> guard(s.lock);
            const auto file = s.served.find(name);
            if (file != s.served.end()) path = file->second;
        }
        if (path.empty()) { res.status = 404; return; }
        if (req.has_param("chrom")) sendIndexPart(s, path, req.get_param_value("chrom"), res);
        else sendFile(s, path, res);
    }

    // The commands that open the shared files at GW's current view. "@/" stands for the viewer's own address
    static std::vector<std::string> viewCommands(const Manager::GwPlot& plot, const Server& s) {
        std::vector<std::string> bams, tracks, scales, variants, out;
        int nTracks = 0;
        if (!plot.opts.theme_str.empty()) out.push_back("theme " + plot.opts.theme_str);
        bool allBams = true;
        for (const auto& f : s.files) {
            if (!s.shared.count(f.path)) { allBams = allBams && f.kind != File::Bam; continue; }
            const std::string url = f.remote ? f.path : "@/f/" + std::to_string(s.ids.at(f.path)) + "/" + urlEncode(f.name);
            if (f.kind == File::Genome) out.push_back("load genome " + url);
            else if (f.kind == File::Track) {
                tracks.push_back("load track " + url);
                for (const auto& t : plot.tracks) {
                    if (t.path != f.path || !t.isSignal() || t.scale == HGW::GwTrack::Scale::Auto) continue;
                    scales.push_back("track-scale " + std::to_string(nTracks) + " " + t.scaleText());
                    break;
                }
                ++nTracks;
            }
            else if (f.kind == File::Variants) variants.push_back("load tiled " + url);
            else {
                for (int i = 0; i < (int)plot.bam_paths.size(); ++i) {
                    if (plot.bam_paths[i] == f.path) tracks.push_back("name bam" + std::to_string(bams.size()) + " " + plot.bamLabel(i));
                }
                bams.push_back("load " + url);
            }
        }
        out.insert(out.end(), bams.begin(), bams.end());
        out.insert(out.end(), tracks.begin(), tracks.end());
        out.insert(out.end(), scales.begin(), scales.end());
        out.insert(out.end(), variants.begin(), variants.end());
        if (!variants.empty() && plot.labelTableDocked) out.push_back("dock on");
        for (const auto& c : plot.sessionCommands()) {
            if (allBams || !Utils::startsWith(c, "introns")) out.push_back(c);  // an intron track belongs to one BAM
        }
        if (plot.opts.link_op == 1) out.push_back("link sv");
        else if (plot.opts.link_op == 2) out.push_back("link all");
        bool first = true;
        for (const auto& r : plot.regions) {  // last: opening a variant file moves to its first variant
            if (r.chrom.empty()) continue;
            out.push_back((first ? "goto " : "add ") + r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end));
            first = false;
        }
        for (const auto& r : plot.regions) {
            if (r.sortOption == Utils::SortType::NONE || bams.empty()) continue;
            const std::string sort = Utils::sortForLink(r.sortOption, r.sortPos);
            if (!sort.empty()) out.push_back(sort);
            break;
        }
        // Nothing in view: start on the first chromosome rather than an empty page
        if (first && variants.empty() && plot.fai && faidx_nseq(plot.fai) > 0) out.push_back(std::string("goto ") + faidx_iseq(plot.fai, 0));
        return out;
    }

    static void refresh(const Manager::GwPlot& plot, Server& s) {
        std::unordered_map<std::string, std::string> served;
        for (const auto& f : s.files) {
            if (f.remote || !s.shared.count(f.path)) continue;
            const int id = s.ids.emplace(f.path, (int)s.ids.size()).first->second;
            const std::string folder = "f/" + std::to_string(id) + "/";
            served[folder + f.name] = f.path;
            for (const auto& index : indexesOf(f.path, f.kind)) served[folder + fileNameOf(index)] = index;
        }
        std::lock_guard<std::mutex> guard(s.lock);
        s.served = std::move(served);
    }

    // Background, panels, lines, text, buttons and their text, for the pages people see
    static std::string themeColours() {
        const auto& p = Themes::UI::palette();
        if (p.text.x == p.canvas.x && p.text.y == p.canvas.y && p.text.z == p.canvas.z) return "";  // never set, without a window
        auto part = [](float v) { return (int)std::lround(std::min(1.0f, std::max(0.0f, v)) * 255); };
        std::string out;
        for (const auto& c : {p.canvas, p.panel, p.border, p.text, p.accentFill, p.accentFillInk}) {
            char text[8];
            std::snprintf(text, sizeof(text), "%02x%02x%02x", part(c.x), part(c.y), part(c.z));
            out += (out.empty() ? "" : " ") + std::string(text);
        }
        return out;
    }

    static void publish(const Manager::GwPlot& plot, Server& s) {
        std::string view = "{\"commands\":[";
        for (const auto& c : viewCommands(plot, s)) view += (view.back() == '[' ? "" : ",") + jsonString(c);
        view += "]}";
        std::lock_guard<std::mutex> guard(s.lock);
        if (s.view != view) s.view = std::move(view);
        s.colours = themeColours();
    }

    void update(const Manager::GwPlot& plot) {
        if (!server) return;
        auto paths = openPaths(plot);
        if (paths != server->paths) {
            server->files = describe(paths);
            server->paths = std::move(paths);
            // A closed file is no longer shared, and has to be ticked if it is opened again
            for (auto it = server->shared.begin(); it != server->shared.end();) {
                const bool open = std::any_of(server->files.begin(), server->files.end(), [&](const File& f) { return f.path == *it; });
                it = open ? std::next(it) : server->shared.erase(it);
            }
            refresh(plot, *server);
        }
        publish(plot, *server);
    }

    bool canEncrypt() {
#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
        return true;
#else
        return false;
#endif
    }

    static bool encryptionOff() {
        const char* off = std::getenv("GW_NO_ENCRYPTION");
        return off && *off && std::string(off) != "0";
    }

    bool encryptByDefault() { return canEncrypt() && !encryptionOff(); }

#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
    struct Identity { std::string certificate, key; };

    static std::string pemText(BIO* b) {
        char* data = nullptr;
        const long n = BIO_get_mem_data(b, &data);
        return n > 0 ? std::string(data, (size_t)n) : "";
    }

    // One made earlier for this address, which browsers that accepted it still know
    static bool stillGood(const std::string& pem, const std::string& address) {
        std::unique_ptr<BIO, int (*)(BIO*)> in(BIO_new_mem_buf(pem.data(), (int)pem.size()), BIO_free);
        std::unique_ptr<X509, void (*)(X509*)> cert(in ? PEM_read_bio_X509(in.get(), nullptr, nullptr, nullptr) : nullptr, X509_free);
        std::unique_ptr<EVP_PKEY, void (*)(EVP_PKEY*)> key(cert ? PEM_read_bio_PrivateKey(in.get(), nullptr, nullptr, nullptr) : nullptr, EVP_PKEY_free);
        time_t soon = time(nullptr) + 7 * 24 * 3600;
        const bool good = key && X509_check_private_key(cert.get(), key.get()) == 1 && ASN1_TIME_cmp_time_t(X509_get0_notAfter(cert.get()), soon) > 0
                          && X509_check_ip_asc(cert.get(), address.c_str(), 0) == 1;
        ERR_clear_error();
        return good;
    }

    // Signed by itself, as no authority can vouch for an address on a private network
    static std::string makeIdentity(const std::string& address) {
        std::unique_ptr<EVP_PKEY, void (*)(EVP_PKEY*)> key(EVP_EC_gen("P-256"), EVP_PKEY_free);
        std::unique_ptr<X509, void (*)(X509*)> cert(X509_new(), X509_free);
        std::unique_ptr<BIO, int (*)(BIO*)> out(BIO_new(BIO_s_mem()), BIO_free);
        if (!key || !cert || !out) return "";
        unsigned char serial[16];
        if (RAND_bytes(serial, sizeof(serial)) != 1) return "";
        serial[0] = (serial[0] & 0x7f) | 1;  // positive, and not zero
        std::unique_ptr<BIGNUM, void (*)(BIGNUM*)> number(BN_bin2bn(serial, sizeof(serial), nullptr), BN_free);
        X509_set_version(cert.get(), X509_VERSION_3);
        BN_to_ASN1_INTEGER(number.get(), X509_get_serialNumber(cert.get()));
        X509_gmtime_adj(X509_getm_notBefore(cert.get()), -24L * 3600);  // other computers' clocks may be behind
        X509_gmtime_adj(X509_getm_notAfter(cert.get()), 397L * 24 * 3600);  // browsers refuse much longer ones
        X509_set_pubkey(cert.get(), key.get());
        std::unique_ptr<X509_NAME, void (*)(X509_NAME*)> name(X509_NAME_new(), X509_NAME_free);  // OpenSSL 4 does not let the one in it be changed
        if (!name || X509_NAME_add_entry_by_txt(name.get(), "CN", MBSTRING_ASC, (const unsigned char*)"GW sharing", -1, -1, 0) != 1
            || X509_set_subject_name(cert.get(), name.get()) != 1 || X509_set_issuer_name(cert.get(), name.get()) != 1) return "";
        const std::string names = "DNS:localhost,IP:127.0.0.1" + (address == "127.0.0.1" ? std::string() : ",IP:" + address);
        for (const auto& e : {std::make_pair(NID_subject_alt_name, names.c_str()), std::make_pair(NID_basic_constraints, "critical,CA:FALSE"),
                              std::make_pair(NID_key_usage, "critical,digitalSignature"), std::make_pair(NID_ext_key_usage, "serverAuth")}) {
            std::unique_ptr<X509_EXTENSION, void (*)(X509_EXTENSION*)> ext(X509V3_EXT_conf_nid(nullptr, nullptr, e.first, e.second), X509_EXTENSION_free);
            if (!ext || X509_add_ext(cert.get(), ext.get(), -1) != 1) return "";
        }
        if (!X509_sign(cert.get(), key.get(), EVP_sha256()) || PEM_write_bio_X509(out.get(), cert.get()) != 1
            || PEM_write_bio_PrivateKey(out.get(), key.get(), nullptr, nullptr, 0, nullptr, nullptr) != 1) return "";
        return pemText(out.get());
    }

    // The certificate and its key. Kept beside the settings, so that people who told their browser to trust
    // it are not asked again every time
    static std::string identity(const std::string& settings, const std::string& address) {
        std::error_code ec;
        const fs::path file = settings.empty() ? fs::path() : fs::path(settings).parent_path() / ".gw_share.pem";
        if (!file.empty()) {
            std::ifstream in(file, std::ios::binary);
            const std::string pem((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            if (!pem.empty() && stillGood(pem, address)) return pem;
        }
        const std::string pem = makeIdentity(address);
        if (pem.empty() || file.empty()) return pem;
        const fs::path part = file.string() + ".part";
        fs::remove(part, ec);
        { std::ofstream made(part, std::ios::binary); }
        fs::permissions(part, fs::perms::owner_read | fs::perms::owner_write, ec);  // before the key is in it
        if (!ec) {
            { std::ofstream out(part, std::ios::binary | std::ios::trunc); out << pem; if (!out.flush()) ec = std::make_error_code(std::errc::io_error); }
            if (!ec) fs::rename(part, file, ec);
        }
        if (ec) fs::remove(part, ec);  // used this once
        return pem;
    }

    // A file can hold several certificates, this computer's first, then those of who vouches for it. The library's
    // own way in sends only the first, and browsers then can not tell who that is
    struct Pem {
        std::vector<std::unique_ptr<X509, void (*)(X509*)>> certificates;
        std::unique_ptr<EVP_PKEY, void (*)(EVP_PKEY*)> key{nullptr, EVP_PKEY_free};
    };

    static Pem readPem(const std::string& certificates, const std::string& key) {
        Pem out;
        std::unique_ptr<BIO, int (*)(BIO*)> in(BIO_new_mem_buf(certificates.data(), (int)certificates.size()), BIO_free);
        while (X509* next = in ? PEM_read_bio_X509(in.get(), nullptr, nullptr, nullptr) : nullptr) out.certificates.emplace_back(next, X509_free);
        in.reset(BIO_new_mem_buf(key.data(), (int)key.size()));
        // Without the function, OpenSSL asks for a password in the terminal
        if (in) out.key.reset(PEM_read_bio_PrivateKey(in.get(), nullptr, [](char*, int, int, void*) { return -1; }, nullptr));
        ERR_clear_error();
        return out;
    }

    static bool usePem(SSL_CTX* context, const std::string& certificates, const std::string& key) {
        const Pem pem = readPem(certificates, key);
        if (pem.certificates.empty() || !pem.key || SSL_CTX_use_certificate(context, pem.certificates[0].get()) != 1
            || SSL_CTX_use_PrivateKey(context, pem.key.get()) != 1 || SSL_CTX_check_private_key(context) != 1) return false;
        for (size_t i = 1; i < pem.certificates.size(); ++i) {
            if (SSL_CTX_add1_chain_cert(context, pem.certificates[i].get()) != 1) return false;
        }
        return true;
    }

    // The name in a certificate to reach this computer by, or nothing
    static std::string nameIn(X509* cert, const std::string& address) {
        auto lower = [](std::string t) { for (char& c : t) c = (char)std::tolower((unsigned char)c); return t; };
        const std::string own = lower(hostName()), first = own.substr(0, own.find('.'));
        std::string best;
        int bestScore = 0;
        std::unique_ptr<GENERAL_NAMES, void (*)(GENERAL_NAMES*)> names((GENERAL_NAMES*)X509_get_ext_d2i(cert, NID_subject_alt_name, nullptr, nullptr), GENERAL_NAMES_free);
        for (int i = 0; names && i < sk_GENERAL_NAME_num(names.get()); ++i) {
            const GENERAL_NAME* n = sk_GENERAL_NAME_value(names.get(), i);
            if (n->type != GEN_DNS) continue;
            std::string name = lower(std::string((const char*)ASN1_STRING_get0_data(n->d.dNSName), (size_t)ASN1_STRING_length(n->d.dNSName)));
            const bool any = name.compare(0, 2, "*.") == 0;  // any computer there, so the one this is
            if (any) name = first + name.substr(1);
            if (name.empty() || name == "localhost" || name.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789-.") != std::string::npos) continue;
            const int score = name == own ? 4 : !any && name.substr(0, name.find('.')) == first ? 3 : any ? 1 : 2;
            if (score > bestScore) { best = name; bestScore = score; }
        }
        return best.empty() && X509_check_ip_asc(cert, address.c_str(), 0) == 1 ? address : best;
    }
#endif

    static std::string contents(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        std::string text(1 << 20, '\0');  // far more than these files have, if it is the wrong one
        in.read(text.data(), (std::streamsize)text.size());
        text.resize((size_t)std::max<std::streamsize>(0, in.gcount()));
        return text;
    }

    Certificate certificate(const Manager::GwPlot& plot) {
        Certificate c;
        auto& ini = const_cast<Manager::GwPlot&>(plot).opts.myIni;  // looking something up in it is not const
        if (!ini.has("sharing")) return c;
        c.file = ini["sharing"]["certificate"];
        c.key = ini["sharing"]["certificate_key"];
        if (c.file.empty()) { c.key.clear(); return c; }
        c.file = Parse::tilde_to_home(c.file);
        if (!c.key.empty()) c.key = Parse::tilde_to_home(c.key);
#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
        const std::string certificates = contents(c.file), key = c.key.empty() ? certificates : contents(c.key);
        if (certificates.empty()) { c.problem = "could not read the certificate " + c.file; return c; }
        const Pem pem = readPem(certificates, key);
        if (pem.certificates.empty()) { c.problem = "there is no certificate in " + c.file + ". It must be a PEM file, which starts with -----BEGIN CERTIFICATE-----"; return c; }
        X509* cert = pem.certificates[0].get();
        tm day{};
        char text[32];
        if (ASN1_TIME_to_tm(X509_get0_notAfter(cert), &day) == 1 && std::strftime(text, sizeof(text), "%Y-%m-%d", &day)) c.until = text;
        c.vouched = X509_check_issued(cert, cert) != X509_V_OK;
        c.chain = pem.certificates.size() > 1;
        c.name = nameIn(cert, route().address);
        time_t now = time(nullptr);
        if (key.empty()) c.problem = "could not read the private key " + c.key;
        else if (!pem.key) {
            c.problem = key.find("ENCRYPTED") != std::string::npos ? "the private key has a password, which GW can not use. Save a copy without one"
                        : c.key.empty() ? "the certificate's private key is not in the same file, so choose that too" : "there is no private key in " + c.key;
        } else if (X509_check_private_key(cert, pem.key.get()) != 1) c.problem = "the private key is not the one for this certificate";
        else if (ASN1_TIME_cmp_time_t(X509_get0_notAfter(cert), now) < 0) c.problem = "the certificate ended on " + c.until;
        else if (ASN1_TIME_cmp_time_t(X509_get0_notBefore(cert), now) > 0) c.problem = "the certificate can not be used yet";
        else if (c.name.empty()) c.problem = "the certificate does not have a name or address of this computer";
        ERR_clear_error();
#else
        c.problem = "this GW was built without encryption, which needs OpenSSL 3";
#endif
        return c;
    }

    void setCertificate(Manager::GwPlot& plot, const std::string& file, const std::string& key) {
        auto& ini = plot.opts.myIni;
        if (ini["sharing"]["certificate"] == file && ini["sharing"]["certificate_key"] == key) return;
        ini["sharing"]["certificate"] = file;
        ini["sharing"]["certificate_key"] = file.empty() ? "" : key;
        plot.opts.saveIniChanges();
    }

    // Whether a program on this computer already answers on a port. Except on Windows, one GW sharing with the
    // network and another with this computer only could otherwise both have it, and 'localhost' reach the wrong one
    static bool answers(int port) {
#ifdef _WIN32
        (void)port;
        return false;
#else
        const socket_t sock = ::socket(AF_INET, SOCK_STREAM, 0);
        if (sock == INVALID_SOCKET) return false;
        sockaddr_in to{};
        to.sin_family = AF_INET;
        to.sin_port = htons((uint16_t)port);
        to.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        const bool taken = ::connect(sock, (const sockaddr*)&to, sizeof(to)) == 0;
        ::close(sock);
        return taken;
#endif
    }

    bool isShared(const std::string& path) { return server && server->shared.count(path) > 0; }

    void setShared(const std::string& path, bool on) {
        if (!server || isShared(path) == on) return;
        if (on) server->shared.insert(path);
        else server->shared.erase(path);
        server->paths.clear();  // the next update() works out what is served
    }

    static void prepare(Server& s, httplib::Server& http) {
        http.set_payload_max_length(1024);
        http.set_keep_alive_max_count(100000);  // followers ask often, and a new encrypted connection costs both ends
        // Two GWs must not end up on the same port, as httplib's own choice (SO_REUSEPORT) allows
        http.set_socket_options([](socket_t sock) {
            const int on = 1;
#ifdef _WIN32
            ::setsockopt(sock, SOL_SOCKET, SO_EXCLUSIVEADDRUSE, (const char*)&on, sizeof(on));
#else
            ::setsockopt(sock, SOL_SOCKET, SO_REUSEADDR, &on, sizeof(on));
#endif
        });
        http.Post(".*", [&s](const httplib::Request& req, httplib::Response& res) { takePassword(s, req, res); });
        http.Get(".*", [&s](const httplib::Request& req, httplib::Response& res) { handle(s, req, res); });
    }

    // The first free port of a range, or 0
    static int bindFree(httplib::Server& http, const std::string& host, int first, int last) {
        for (int p = first; p <= last; ++p) {
            if (answers(p)) continue;
            if (http.bind_to_port(host, p)) return p;
            http.stop();  // after a port that is in use, httplib refuses every other until this
        }
        return 0;
    }

    // What stays the same when sharing changes while it is on
    struct Kept {
        std::string token, pass;
        std::set<std::string> shared;
        bool following;
        int port;
    };

    static bool begin(Manager::GwPlot& plot, bool network, bool encrypt, int port, const Kept* kept, std::string& error) {
        if (!available()) {
            error = "this GW was built without the web version, which sharing needs. Run 'make prep' or 'make viewer', then 'make'";
            return false;
        }
        auto s = std::make_unique<Server>();
        s->paths = openPaths(plot);
        s->files = describe(s->paths);
        for (const auto& f : s->files) if (f.problem.empty() && (!kept || kept->shared.count(f.path))) s->shared.insert(f.path);
        if (s->shared.empty() && !kept) {
            error = "there are no open files to share";
            return false;
        }
        s->network = network;
        s->token = kept ? kept->token : randomToken();
        s->password = password();
        s->pass = kept ? kept->pass : randomToken();
        s->address = network ? route().address : "localhost";
        s->encrypted = encrypt && network;  // a link to this computer sends nothing over the network
        if (s->encrypted) {
#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
            const Certificate given = certificate(plot);
            if (!given.problem.empty()) {
                error = given.problem;
                return false;
            }
            std::string pem, key;
            if (given.file.empty()) pem = key = identity(plot.opts.ini_path, s->address);
            else {
                pem = contents(given.file);
                key = contents(given.key.empty() ? given.file : given.key);
                s->address = given.name;
            }
            s->warns = !given.vouched;
            s->http = std::make_unique<httplib::SSLServer>([&](httplib::tls::ctx_t context) { return usePem((SSL_CTX*)context, pem, key); });
            if (!s->http->is_valid()) {
                error = given.file.empty() ? "could not make a certificate to encrypt the link with" : "OpenSSL does not accept " + given.file;
                return false;
            }
#else
            error = "this GW was built without encryption, which needs OpenSSL 3";
            return false;
#endif
        } else s->http = std::make_unique<httplib::Server>();
        prepare(*s, *s->http);
        stop();  // not before here, so that a mistake above changes nothing
        const std::string host = network ? "0.0.0.0" : "127.0.0.1";
        const int first = port > 0 ? port : DEFAULT_PORT, last = port > 0 ? port : DEFAULT_PORT + 99;
        // The port can take a moment to come free. Another would change the link
        for (int i = 0; kept && !s->port && i < 50; ++i) {
            if (i) std::this_thread::sleep_for(std::chrono::milliseconds(10));
            s->port = bindFree(*s->http, host, kept->port, kept->port);
        }
        if (!s->port) s->port = bindFree(*s->http, host, first, last);
        if (!s->port) {
            error = port > 0 ? "port " + std::to_string(port) + " is in use or not allowed" : "no free port was found";
            return false;
        }
        server = s.release();
        refresh(plot, *server);
        publish(plot, *server);
        Server* raw = server;
        server->thread = std::thread([raw] { raw->http->listen_after_bind(); });
        server->encoder = std::thread([raw] { encodePictures(*raw); });
        server->http->wait_until_ready();
        if (kept) setFollowing(kept->following);
        return true;
    }

    bool start(Manager::GwPlot& plot, bool network, bool encrypt, int port, std::string& error) {
        return begin(plot, network, encrypt, port, nullptr, error);
    }

    bool change(Manager::GwPlot& plot, bool network, bool encrypt, std::string& error) {
        if (!server) return false;
        Kept kept{server->token, server->pass, {}, following(), server->port};
        for (const auto& f : server->files) if (isShared(f.path)) kept.shared.insert(f.path);
        const bool oldNetwork = server->network, oldEncrypted = server->encrypted;
        if (begin(plot, network, encrypt, 0, &kept, error)) return true;
        std::string ignored;
        if (!server) begin(plot, oldNetwork, oldEncrypted, 0, &kept, ignored);
        return false;
    }

    void stop(bool wait) {
        if (server) {
            Server* old = server;
            server = nullptr;
            old->closing = true;
            old->http->stop();
            {
                std::lock_guard<std::mutex> guard(old->jobLock);
                old->finished = true;
            }
            old->jobReady.notify_all();
            // A connection that hangs is given up after 5 seconds, and GW's window must not wait for that
            ++ending;
            std::thread([old] {
                if (old->thread.joinable()) old->thread.join();
                if (old->encoder.joinable()) old->encoder.join();
                delete old;
                --ending;
            }).detach();
        }
        while (wait && ending) std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }

    bool running() { return server != nullptr; }
    int port() { return server ? server->port : 0; }
    bool onNetwork() { return server && server->network; }
    bool encrypted() { return server && server->encrypted; }
    static std::string& chosenPassword() {
        static std::string chosen = [] { const char* given = std::getenv("GW_SHARE_PASSWORD"); return std::string(given ? given : ""); }();
        return chosen;
    }

    const std::string& password() { return chosenPassword(); }

    void setPassword(const std::string& password) {
        if (password == chosenPassword()) return;
        chosenPassword() = password;
        if (!server) return;
        std::lock_guard<std::mutex> guard(server->lock);
        server->password = password;
        server->pass = randomToken();
        server->wrong.clear();
        if (password.empty()) return;
        server->seen.clear();  // they are counted again once they have entered it
        server->followers.clear();
    }

    bool browsersWarn() { return server && server->warns; }

    std::string link() {
        return server ? (server->encrypted ? "https://" : "http://") + server->address + ":" + std::to_string(server->port) + "/s/" + server->token + "/" : "";
    }

    int viewers() {
        if (!server) return 0;
        std::lock_guard<std::mutex> guard(server->lock);
        const auto now = Clock::now();
        return (int)std::count_if(server->seen.begin(), server->seen.end(),
                                  [&](const auto& v) { return now - v.second < std::chrono::seconds(25); });
    }

    bool following() { return server && server->following; }

    void setFollowing(bool on) {
        if (!server || server->following == on) return;
        {
            std::lock_guard<std::mutex> guard(server->lock);
            server->picture = server->over = nullptr;  // what was on show before is not shown to people who come later
            server->followers.clear();
        }
        server->owed = true;
        server->following = on;
    }

    int followers() {
        if (!following()) return 0;
        std::lock_guard<std::mutex> guard(server->lock);
        const auto now = Clock::now();
        return (int)std::count_if(server->followers.begin(), server->followers.end(),
                                  [&](const auto& v) { return now - v.second < std::chrono::seconds(5); });
    }

    bool followed() {
        if (!following()) return false;
        const long long asked = server->asked;
        return asked >= 0 && milliseconds() - asked <= FOLLOWER_GONE_MS;
    }

    void sendPointer(float x, float y) {
        if (!server) return;
        std::string at;
        if (x >= 0 && x <= 1 && y >= 0 && y <= 1) {  // in whole numbers, as some languages write 0.5 with a comma
            at = std::to_string((int)std::lround(x * 10000)) + " " + std::to_string((int)std::lround(y * 10000));
        }
        std::lock_guard<std::mutex> guard(server->lock);
        server->pointer = std::move(at);
    }

    Picture pictureDue(bool changed, double now, double& wake) {
        wake = 0;
        if (!following()) return Picture::None;
        Server& s = *server;
        if (changed) { s.changedAt = now; s.owed = true; }
        if (!s.owed || !followed()) return Picture::None;
        constexpr double STILL = 0.25, BETWEEN = 0.2;
        if (s.encoding) { wake = now + 0.03; return Picture::None; }
        if (now - s.changedAt >= STILL) { s.owed = false; return Picture::Final; }
        wake = s.changedAt + STILL;
        if (!changed || now - s.sentAt < BETWEEN) return Picture::None;
        s.sentAt = now;
        return Picture::Changing;
    }

    void sendPicture(std::vector<uint32_t> rgba, int width, int height, Picture kind, const Manager::GwPlot& plot) {
        if (!following() || kind == Picture::None || width < 1 || height < 1 || rgba.size() != (size_t)width * (size_t)height) return;
        auto job = std::make_unique<Server::Job>();
        job->pixels = std::move(rgba);
        job->width = width;
        job->height = height;
        job->final = kind == Picture::Final;
        for (const auto& r : plot.regions) {
            if (r.chrom.empty() || plot.mode != Manager::Show::SINGLE) continue;
            job->place += (job->place.empty() ? "" : "  ") + r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end);
        }
        for (char& c : job->place) if ((unsigned char)c < 32 || (unsigned char)c > 126) c = '?';  // it goes in a header
        if (job->place.size() > 400) job->place = job->place.substr(0, 400);
        job->colours = themeColours();
        server->encoding = true;
        {
            std::lock_guard<std::mutex> guard(server->jobLock);
            server->job = std::move(job);
        }
        server->jobReady.notify_all();
    }

    static std::atomic<bool> interrupted{false};

    int serve(Manager::GwPlot& plot, bool network, int port) {
        std::string error;
        for (const auto& f : openFiles(plot)) {
            if (!f.problem.empty()) std::cerr << "Warning: not sharing " << f.path << ". " << f.problem << "\n";
        }
        if (network && !canEncrypt() && !encryptionOff()) std::cerr << "Warning: this GW was built without OpenSSL 3, so the link is not encrypted\n";
        std::error_code ec;
        const bool container = std::filesystem::exists("/.dockerenv", ec) || std::filesystem::exists("/run/.containerenv", ec);
        const Route way = route();
        if (!start(plot, network, encryptByDefault(), port, error)) {
            std::cerr << "Error: " << error << "\n";
            return EXIT_FAILURE;
        }
        std::cout << "Sharing, read only. Anyone with this link" << (password().empty() ? "" : " and the password in GW_SHARE_PASSWORD") << " can see and copy the data:\n";
        for (const auto& f : server->files) if (isShared(f.path)) std::cout << "  " << f.name << (f.remote ? "  (from the web)" : "") << "\n";
        std::cout << "\n" << link() << "\n\n";
        if (container && network) {
            const std::string p = std::to_string(server->port);
            std::cout << "GW is in a container. Publish its port (docker run -p " << p << ":" << p << "), and in the link use the address of\n"
                         "the computer running the container instead of " << server->address << ", or localhost on that computer\n\n";
        } else if (container) std::cout << "Works only inside this container. For a link that can be opened from outside it, use --serve-network\n\n";
        else if (network) std::cout << "Works from other computers on your network\n\n";
        else std::cout << "Works on this computer only. For a link that other computers on your network can open, use --serve-network\n\n";
        if (server->warns) std::cout << ENCRYPTED_NOTE << "\n\n";
        else if (server->encrypted) std::cout << "Encrypted with your certificate for " << server->address << "\n\n";
        else if (network) std::cout << "The link is not encrypted" << (password().empty() ? "" : ", and nor is the password") << ": use it on a network you trust. GW is slow in Safari through it\n\n";
        if (!container && (way.ssh || !way.login.empty())) {
            const char* name = std::getenv("USER");
            const std::string user = name && *name ? std::string(name) + "@" : "", p = std::to_string(server->port);
            std::string tunnel = "ssh -N -L " + p + ":";
            if (way.login.empty()) tunnel += "localhost:" + p + " " + user + way.address;
            else if (network) tunnel += way.address + ":" + p + " " + user + way.login;  // needs no SSH access to this node
            else tunnel += "localhost:" + p + " -J " + user + way.login + " " + user + way.address;
            if (network) {
                const std::string l = link();
                std::cout << "If it does not open, a firewall may be in the way. Run this on your own computer and leave it running:\n  " << tunnel
                          << "\nand open this there instead:\n  " << (server->encrypted ? "https" : "http") << "://localhost:" << p << l.substr(l.find("/s/")) << "\n"
                          << (server->encrypted && !server->warns ? "The browser warns there, as the certificate is for another name\n" : "") << "\n";
            } else {
                std::cout << "Or, to open the link above on your own computer, first run this there and leave it running:\n  " << tunnel << "\n";
                if (!way.login.empty()) std::cout << "If you can not use SSH to reach this node, share with --serve-network instead\n";
                std::cout << "\n";
            }
            std::cout << "If that computer already uses port " << p << ", change the first " << p << " of the command and the one in the link\n\n";
        }
        std::cout << "Press Ctrl+C to stop" << std::endl;
        std::signal(SIGINT, [](int) { interrupted = true; });
        std::signal(SIGTERM, [](int) { interrupted = true; });
        int shown = 0;
        while (!interrupted) {
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
            const int now = viewers();
            if (now != shown) std::cout << now << (now == 1 ? " person viewing" : " people viewing") << std::endl;
            shown = now;
        }
        stop(true);
        std::cout << "\nSharing stopped" << std::endl;
        return EXIT_SUCCESS;
    }
}

#endif
