#ifndef __EMSCRIPTEN__

// httplib brings in the system's socket headers (all of windows.h on Windows), so nothing else in
// GW includes it, and it comes after GW's own headers
#include "plot_manager.h"
#include "share.h"
#include "utils.h"
#include "httplib.h"

#include <algorithm>
#include <atomic>
#include <chrono>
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
    struct Server {
        httplib::Server http;
        std::thread thread;
        std::string token, address;
        int port{0};
        bool network{false};

        std::mutex lock;
        std::unordered_map<std::string, std::string> served;       // name in the link -> file on disk
        std::string view;                                          // the commands a new viewer runs, as JSON
        std::unordered_map<std::string, Clock::time_point> seen;   // viewer -> when it last said it was there

        // Only GW's own thread uses these
        std::vector<std::pair<File::Kind, std::string>> paths;
        std::vector<File> files;
        std::set<std::string> shared;
        std::unordered_map<std::string, int> ids;  // a file keeps its link while sharing lasts
    };
    static Server* server = nullptr;  // never destroyed by exit(), whose static destructors must not find a running thread

    static void sendFile(const std::string& path, const httplib::Request&, httplib::Response& res) {
        auto in = std::make_shared<std::ifstream>(path, std::ios::binary);
        std::error_code ec;
        const auto size = fs::file_size(path, ec);
        if (!*in || ec) { res.status = 404; return; }
        const auto changed = (long long)fs::last_write_time(path, ec).time_since_epoch().count();
        res.set_header("ETag", "\"" + std::to_string(size) + "-" + std::to_string(changed) + "\"");
        res.set_content_provider((size_t)size, "application/octet-stream", [in](size_t offset, size_t length, httplib::DataSink& sink) {
            char buffer[64 * 1024];
            in->clear();
            in->seekg((std::streamoff)offset);
            in->read(buffer, (std::streamsize)std::min(length, sizeof(buffer)));
            return in->gcount() > 0 && sink.write(buffer, (size_t)in->gcount());
        });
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
        if (name.empty()) name = "gw.html";
        const auto asset = viewerFiles().find(name);
        if (asset != viewerFiles().end()) {
            res.set_header("Content-Encoding", "gzip");
            res.set_header("Cache-Control", "private, max-age=86400");
            res.set_content(asset->second.data, asset->second.size, asset->second.type);
            return;
        }
        res.set_header("Cache-Control", "no-store");  // no copy of the data is left in the viewer's browser cache
        if (name == "view") {
            std::lock_guard<std::mutex> guard(s.lock);
            res.set_content(s.view, "application/json");
            return;
        }
        if (name == "here") {  // each viewer calls this every few seconds
            std::lock_guard<std::mutex> guard(s.lock);
            const auto now = Clock::now();
            for (auto it = s.seen.begin(); it != s.seen.end();) {
                it = now - it->second > std::chrono::seconds(60) ? s.seen.erase(it) : std::next(it);
            }
            const std::string id = req.get_param_value("id").substr(0, 32);
            if (req.has_param("gone")) s.seen.erase(id);
            else if (!id.empty() && s.seen.size() < 10000) s.seen[id] = now;
            res.set_content("{}", "application/json");
            return;
        }
        std::string path;
        {
            std::lock_guard<std::mutex> guard(s.lock);
            const auto file = s.served.find(name);
            if (file != s.served.end()) path = file->second;
        }
        if (path.empty()) { res.status = 404; return; }
        sendFile(path, req, res);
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
            const std::string words = Utils::sortWords(r.sortOption);
            out.push_back("sort" + (words.empty() ? "" : " " + words) + (r.sortOption & Utils::SortType::POS ? " " + std::to_string(r.sortPos) : ""));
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

    static void publish(const Manager::GwPlot& plot, Server& s) {
        std::string view = "{\"commands\":[";
        for (const auto& c : viewCommands(plot, s)) view += (view.back() == '[' ? "" : ",") + jsonString(c);
        view += "]}";
        std::lock_guard<std::mutex> guard(s.lock);
        if (s.view != view) s.view = std::move(view);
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

    bool isShared(const std::string& path) { return server && server->shared.count(path) > 0; }

    void setShared(const std::string& path, bool on) {
        if (!server || isShared(path) == on) return;
        if (on) server->shared.insert(path);
        else server->shared.erase(path);
        server->paths.clear();  // the next update() works out what is served
    }

    bool start(Manager::GwPlot& plot, bool network, int port, std::string& error) {
        if (server) stop();
        if (!available()) {
            error = "this GW was built without the web version, which sharing needs. Run 'make prep' or 'make viewer', then 'make'";
            return false;
        }
        auto s = std::make_unique<Server>();
        s->paths = openPaths(plot);
        s->files = describe(s->paths);
        for (const auto& f : s->files) if (f.problem.empty()) s->shared.insert(f.path);
        if (s->shared.empty()) {
            error = "there are no open files to share";
            return false;
        }
        s->network = network;
        s->token = randomToken();
        s->http.set_payload_max_length(1024);
        // Two GWs must not end up on the same port, as httplib's own choice (SO_REUSEPORT) allows
        s->http.set_socket_options([](socket_t sock) {
            const int on = 1;
#ifdef _WIN32
            ::setsockopt(sock, SOL_SOCKET, SO_EXCLUSIVEADDRUSE, (const char*)&on, sizeof(on));
#else
            ::setsockopt(sock, SOL_SOCKET, SO_REUSEADDR, &on, sizeof(on));
#endif
        });
        Server* raw = s.get();
        s->http.Get(".*", [raw](const httplib::Request& req, httplib::Response& res) { handle(*raw, req, res); });
        const std::string host = network ? "0.0.0.0" : "127.0.0.1";
        const int first = port > 0 ? port : DEFAULT_PORT, last = port > 0 ? port : DEFAULT_PORT + 99;
        for (int p = first; p <= last && !s->port; ++p) {
            if (s->http.bind_to_port(host, p)) s->port = p;
            else s->http.stop();  // after a port that is in use, httplib refuses every other until this
        }
        if (!s->port) {
            error = port > 0 ? "port " + std::to_string(port) + " is in use or not allowed" : "no free port was found";
            return false;
        }
        s->address = network ? networkAddress() : "localhost";
        server = s.release();
        refresh(plot, *server);
        publish(plot, *server);
        server->thread = std::thread([raw] { raw->http.listen_after_bind(); });
        server->http.wait_until_ready();
        return true;
    }

    void stop() {
        if (!server) return;
        server->http.stop();
        if (server->thread.joinable()) server->thread.join();
        delete server;
        server = nullptr;
    }

    bool running() { return server != nullptr; }
    int port() { return server ? server->port : 0; }
    bool onNetwork() { return server && server->network; }

    std::string link() {
        return server ? "http://" + server->address + ":" + std::to_string(server->port) + "/s/" + server->token + "/" : "";
    }

    int viewers() {
        if (!server) return 0;
        std::lock_guard<std::mutex> guard(server->lock);
        const auto now = Clock::now();
        return (int)std::count_if(server->seen.begin(), server->seen.end(),
                                  [&](const auto& v) { return now - v.second < std::chrono::seconds(25); });
    }

    static std::atomic<bool> interrupted{false};

    int serve(Manager::GwPlot& plot, bool network, int port) {
        std::string error;
        for (const auto& f : openFiles(plot)) {
            if (!f.problem.empty()) std::cerr << "Warning: not sharing " << f.path << ". " << f.problem << "\n";
        }
        if (!start(plot, network, port, error)) {
            std::cerr << "Error: " << error << "\n";
            return EXIT_FAILURE;
        }
        std::cout << "Sharing, read only. Anyone with this link can see and copy the data:\n";
        for (const auto& f : server->files) if (isShared(f.path)) std::cout << "  " << f.name << (f.remote ? "  (from the web)" : "") << "\n";
        std::cout << "\n" << link() << "\n\n";
        std::error_code ec;
        const bool container = std::filesystem::exists("/.dockerenv", ec) || std::filesystem::exists("/run/.containerenv", ec);
        if (container && network) {
            const std::string p = std::to_string(server->port);
            std::cout << "GW is in a container. Publish its port (docker run -p " << p << ":" << p << "), and in the link use the address of\n"
                         "the computer running the container instead of " << server->address << ", or localhost on that computer\n\n";
        } else if (container) std::cout << "Works only inside this container. For a link that can be opened from outside it, use --serve-network\n\n";
        else if (network) std::cout << "Works from other computers on your network\n\n";
        else std::cout << "Works on this computer only. For a link that other computers on your network can open, use --serve-network\n\n";
        const char *ssh = std::getenv("SSH_CONNECTION"), *user = std::getenv("USER");
        if (ssh && !network) {
            std::istringstream parts(ssh);
            std::string from, fromPort, here;
            parts >> from >> fromPort >> here;
            if (here.find('%') != std::string::npos) here = networkAddress();  // named by a network card of this computer
            const std::string p = std::to_string(server->port);
            std::cout << "Or, to open the link above on the computer you are connected from, first run this there:\n  ssh -N -L " << p << ":localhost:" << p << " "
                      << (user ? std::string(user) + "@" : "") << here << "\n\n";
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
        stop();
        std::cout << "\nSharing stopped" << std::endl;
        return EXIT_SUCCESS;
    }
}

#endif
