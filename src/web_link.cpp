#include "plot_manager.h"
#include "web_link.h"
#include "utils.h"

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <filesystem>

namespace WebLink {

    using HGW::FType;

    // References the page has a short name for: GENOME_ALIASES in deps/wasm/shell.html
    struct Genome { const char* name; const char* assembly; const char* url; };
    static const Genome genomes[] = {
        {"hg38", "hg38", "https://igv.org/genomes/data/hg38/hg38.fa"},
        {"hg19", "hg19", "https://igv.org/genomes/data/hg19/hg19.fasta"},
        {"hs1", "t2t", "https://s3.amazonaws.com/igv.org.genomes/chm13v2.0/chm13v2.0.fa"},
    };

    static std::string lower(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return (char)std::tolower(c); });
        return s;
    }

    static std::string decoded(const std::string& s) {
        std::string out;
        for (size_t i = 0; i < s.size(); ++i) {
            if (s[i] == '%' && i + 2 < s.size() && std::isxdigit((unsigned char)s[i + 1]) && std::isxdigit((unsigned char)s[i + 2])) {
                out += (char)std::strtol(s.substr(i + 1, 2).c_str(), nullptr, 16);
                i += 2;
            } else {
                out += s[i];
            }
        }
        return out;
    }

    static std::string encoded(const std::string& s) {
        static const char hex[] = "0123456789ABCDEF";
        std::string out;
        for (const unsigned char c : s) {
            // : / and , mean nothing special in a query, and links are easier to read with them
            if ((c < 128 && std::isalnum(c)) || std::strchr("-_.~:/,", c)) out += (char)c;
            else { out += '%'; out += hex[c >> 4]; out += hex[c & 15]; }
        }
        return out;
    }

    // Letters and digits with no obvious meaning, as in a key
    static bool looksRandom(const std::string& s) {
        if (s.size() < 20) return false;
        int digits = 0, letters = 0;
        for (const unsigned char c : s) {
            if (std::isdigit(c)) ++digits;
            else if (std::isalpha(c)) ++letters;
            else if (!std::strchr("+/=_-", c)) return false;
        }
        return digits >= 2 && letters >= 2;
    }

    struct Address { std::string scheme, host, path, query; bool user{false}; };

    static Address split(const std::string& address) {
        Address a;
        const size_t at = address.find("://");
        a.scheme = lower(address.substr(0, at));
        const std::string rest = address.substr(at + 3, address.find('#') == std::string::npos ? std::string::npos : address.find('#') - at - 3);
        const size_t hostEnd = rest.find_first_of("/\\?");
        a.host = rest.substr(0, hostEnd);
        const size_t user = a.host.rfind('@');
        if (user != std::string::npos) { a.user = true; a.host = a.host.substr(user + 1); }
        a.host = lower(a.host);
        const std::string after = hostEnd == std::string::npos ? "" : rest.substr(hostEnd);
        a.path = after.substr(0, after.find('?'));
        if (after.find('?') != std::string::npos) a.query = after.substr(after.find('?') + 1);
        return a;
    }

    static bool hasSecret(const Address& a) {
        if (a.user) return true;
        // Signed and pre-authorised addresses. Better to leave out a harmless file than to give away a key
        static const char* const words[] = {"token", "sig", "key", "secret", "pass", "pwd", "auth", "cred", "session", "jwt", "ticket",
                                            "policy", "cookie", "x-amz-", "x-goog-", "googleaccessid", "code"};
        std::string query = a.query;
        std::replace(query.begin(), query.end(), ';', '&');
        for (const auto& part : Utils::split(query, '&')) {
            const size_t eq = part.find('=');
            const std::string name = lower(decoded(part.substr(0, eq)));
            const std::string value = decoded(eq == std::string::npos ? part : part.substr(eq + 1));
            if (name == "versionid" || name == "generation") continue;  // which copy of a file, on S3 and Google
            for (const char* w : words) if (name.find(w) != std::string::npos) return true;
            if (looksRandom(value) || Utils::startsWith(value, "eyJ") || value.find("://") != std::string::npos) return true;
        }
        // Where the path itself is the key: GW's own Share links (/s/ and a long code), Oracle and DNAnexus downloads
        const bool oracle = Utils::endsWith(a.host, ".oraclecloud.com");
        const auto folders = Utils::split(decoded(a.path), '/');
        for (size_t i = 0; i + 1 < folders.size(); ++i) {
            const std::string& next = folders[i + 1];
            const bool code = next.size() >= 16 && std::all_of(next.begin(), next.end(), [](unsigned char c) { return std::isalnum(c); });
            if ((folders[i] == "s" && code) || (folders[i] == "p" && oracle)) return true;
        }
        return Utils::endsWith(a.host, "dnanex.us");
    }

    Problem problemWith(const std::string& address) {
        if (!Utils::isRemote(address)) return Problem::Local;
        const Address a = split(address);
        if (hasSecret(a)) return Problem::Secret;
        if (a.scheme != "https") return Problem::NotHttps;
        const std::string host = a.host.substr(0, a.host[0] == '[' ? a.host.find(']') + 1 : a.host.find(':'));
        if (host.empty() || host == "localhost" || Utils::endsWith(host, ".localhost") || Utils::startsWith(host, "127.") || host == "[::1]") {
            return Problem::Private;
        }
        return Problem::None;
    }

    std::string reason(Problem problem) {
        switch (problem) {
            case Problem::Local: return "on this computer";
            case Problem::NotHttps: return "the online GW can only open https:// addresses";
            case Problem::Secret: return "the address has a password, key or private link in it";
            case Problem::Private: return "the address only works on this computer";
            default: return "";
        }
    }

    // The address a file was opened from. The web version reads online files through paths of its own
    static std::string addressOf(const std::string& path) {
#ifdef __EMSCRIPTEN__
        char* found = reinterpret_cast<char*>(EM_ASM_PTR({
            var from = Module.gwOnlineSources && Module.gwOnlineSources[UTF8ToString($0)];
            if (!from) return 0;
            var bytes = lengthBytesUTF8(from) + 1;
            var ptr = _malloc(bytes);
            stringToUTF8(from, ptr, bytes);
            return ptr;
        }, path.c_str()));
        if (found) {
            const std::string address = found;
            std::free(found);
            return address;
        }
#endif
        return path;
    }

    // As given to the page: no fragment, and nothing that would split a command
    static std::string clean(const std::string& address) {
        std::string out;
        for (const unsigned char c : address.substr(0, address.find('#'))) {
            if (c <= ' ' || c == '"' || c == '\'' || c == 127) out += encoded(std::string(1, (char)c));
            else out += (char)c;
        }
        return "https" + out.substr(out.find("://"));  // the scheme in lower case
    }

    // Without the parts of an address that may be secret
    static std::string nameOf(const std::string& path) {
        if (!Utils::isRemote(path)) return std::filesystem::path(path).filename().string();
        const Address a = split(path);
        const std::string file = a.path.substr(a.path.find_last_of("/\\") + 1);
        return file.empty() ? a.host : file;
    }

    static bool endsWithAny(const std::string& address, std::initializer_list<const char*> endings) {
        const std::string path = lower(split(address).path);
        return std::any_of(endings.begin(), endings.end(), [&](const char* e) { return Utils::endsWith(path, e); });
    }

    // Sites known not to let other web pages read their files
    static bool refusesBrowsers(const std::string& address) {
        const std::string host = split(address).host;
        return host == "github.com" || host == "www.dropbox.com" || host == "drive.google.com";
    }

    // Recognising a reference takes a moment, and the menu asks on every frame
    static std::string assemblyOf(Manager::GwPlot& plot) {
        static std::string reference, assembly;
        static const void* index = nullptr;
        if (reference != plot.reference || index != plot.fai) {
            assembly = plot.matchIdeogramToReference();
            reference = plot.reference;
            index = plot.fai;
        }
        return assembly;
    }

    Link make(Manager::GwPlot& plot) {
        Link link;
        std::vector<std::string> commands, blocked;
        auto add = [&](const std::string& name, const std::string& value) { link.params.push_back(name + "=" + value); };
        // The address to use for a file, or "" after noting why it is left out
        auto usable = [&](const std::string& path) -> std::string {
            const std::string address = addressOf(path);
            const Problem problem = problemWith(address);
            if (problem == Problem::None) {
                if (refusesBrowsers(address)) blocked.push_back(nameOf(address));
                return clean(address);
            }
            link.localFiles = link.localFiles || problem == Problem::Local;
            link.leftOut.emplace_back(nameOf(address), reason(problem));
            return "";
        };

        // Built-in themes only: the web version does not have the user's own
        const std::string& theme = plot.opts.theme_str;
        const bool ownTheme = std::any_of(plot.opts.custom_themes.begin(), plot.opts.custom_themes.end(),
                                          [&](const auto& t) { return t.name == theme; });
        if (!theme.empty() && !ownTheme) add("theme", theme);

        // The reference: by its short name if it has one. One that cannot be linked to is replaced by the
        // online copy of the same assembly
        bool genome = false;
        if (!plot.reference.empty()) {
            const std::string address = addressOf(plot.reference);
            const Genome* known = nullptr;
            for (const auto& g : genomes) if (address == g.url) known = &g;
            const bool direct = problemWith(address) == Problem::None && !refusesBrowsers(address);
            if (!known && !direct) {
                const std::string assembly = assemblyOf(plot);
                for (const auto& g : genomes) if (assembly == g.assembly) known = &g;
                if (known) link.notes.push_back(std::string("The link opens the online copy of ") + known->name + " in place of " + nameOf(address));
            }
            const std::string url = known ? known->name : usable(plot.reference);
            if (!url.empty()) { add("genome", url); genome = true; }
        }

        // Alignment files; the numbers they have in the link differ when some are left out
        std::vector<int> bams(plot.bam_paths.size(), -1);
        std::vector<std::string> names;
        int nBams = 0, nTracks = 0, nVariants = 0;
        size_t named = 0;
        for (int i = 0; i < (int)plot.bam_paths.size(); ++i) {
            const std::string url = usable(plot.bam_paths[i]);
            if (url.empty()) continue;
            add("bam", url);
            bams[i] = nBams++;
            const auto label = plot.bam_labels.find(plot.bam_paths[i]);
            names.push_back(label == plot.bam_labels.end() ? "" : label->second);
            if (!names.back().empty()) named = names.size();
            if (plot.bamHidden(i)) commands.push_back("hide bam" + std::to_string(bams[i]));
        }
        names.resize(named);
        for (const auto& name : names) add("name", name);

        for (const auto& t : plot.tracks) {
            if (t.kind == FType::INTRON || t.kind == FType::MOTIF || t.kind == FType::ROI || t.path.empty()) continue;
            const std::string url = usable(t.path);
            if (url.empty()) continue;
            if (!endsWithAny(url, {".bed", ".bed.gz", ".bed.bgz", ".vcf", ".vcf.gz", ".vcf.bgz", ".bcf", ".gff", ".gff.gz", ".gff3",
                                   ".gff3.gz", ".gtf", ".gtf.gz", ".bw", ".bb", ".bigwig", ".bigbed"})) {
                link.leftOut.emplace_back(nameOf(url), "the online GW cannot open this type of file");
                continue;
            }
            add("track", url);
            const std::string id = std::to_string(nTracks++);
            if (!t.name.empty() && t.name != std::filesystem::path(t.path).filename().string()) commands.push_back("name track" + id + " " + t.name);
            if (t.isSignal() && t.scale != HGW::GwTrack::Scale::Auto) commands.push_back("track-scale " + id + " " + t.scaleText());
            if (t.hidden) commands.push_back("hide track" + id);
        }

        std::vector<std::string> tiled;
        for (const auto& v : plot.variantTracks) {
            if (v.type == HGW::TrackType::IMAGES) {
                link.leftOut.emplace_back(nameOf(v.path), "pictures cannot be in a link");
                continue;
            }
            const std::string url = usable(v.path);
            if (!url.empty()) tiled.push_back(url);
        }
        nVariants = (int)tiled.size();

        // The place. With a variant file it has to come last, as opening the file moves to its first variant
        std::vector<std::string> places;
        std::string chrom;
        const Utils::Region* sorted = nullptr;
        const bool grid = nVariants > 0 && plot.mode == Manager::Show::TILED;
        if (!grid) {
            for (const auto& r : plot.regions) {
                if (r.chrom.empty()) continue;
                places.push_back(r.chrom + ":" + std::to_string(r.start) + "-" + std::to_string(r.end));
                if (r.sortOption != Utils::SortType::NONE && !sorted) sorted = &r;
            }
        }
        if (nBams + nTracks + nVariants == 0 && (!genome || places.empty())) {
            link.params.clear();
            return link;
        }
        std::vector<std::string> after;
        if (nVariants > 0) {
            if (grid) add("grid", std::to_string(plot.opts.number.x) + "x" + std::to_string(plot.opts.number.y));
            for (const auto& url : tiled) add("tiled", url);
        } else if (!places.empty()) {
            add("region", places[0]);
        }
        for (size_t i = nVariants > 0 ? 0 : 1; i < places.size(); ++i) after.push_back((i == 0 ? "goto " : "add ") + places[i]);

        // How the reads are shown, regions of interest and so on
        std::vector<std::string> marks;
        for (const auto& c : plot.sessionCommands()) {
            const std::string word = c.substr(0, c.find(' '));
            if (word == "roi" || word == "marker") { marks.push_back(c); continue; }
            if (word == "introns") continue;  // below, with the number the file has in the link
            const bool reads = word == "filter" || word == "colour-by" || word == "find";
            if (!reads || nBams > 0) after.push_back(c);
        }
        for (const auto& t : plot.tracks) {
            if (t.kind != FType::INTRON || t.bamIndex < 0 || t.bamIndex >= (int)bams.size() || bams[t.bamIndex] < 0) continue;
            after.push_back(std::string("introns ") + (t.sashimi ? "sashimi " : "bars ") + std::to_string(bams[t.bamIndex]));
        }
        if (nBams > 0) {
            if (plot.opts.link_op == 1) after.push_back("link sv");
            else if (plot.opts.link_op == 2) after.push_back("link all");
            if (sorted) {
                const std::string words = Utils::sortWords(sorted->sortOption);
                std::string sort = words.empty() ? "sort" : "sort " + words;
                if (sorted->sortOption & Utils::SortType::POS) sort += " " + std::to_string(sorted->sortPos);
                if (sort != "sort") after.push_back(sort);
            }
        }
        if (nVariants > 0 && plot.labelTableDocked) after.push_back("dock on");
        after.insert(after.end(), commands.begin(), commands.end());
        for (const auto& c : after) add("cmd", c);

        auto write = [&](const std::vector<std::string>& params) {
            std::string url = APP;
            for (size_t i = 0; i < params.size(); ++i) {
                const size_t eq = params[i].find('=');
                url += (i ? "&" : "?") + params[i].substr(0, eq) + "=" + encoded(params[i].substr(eq + 1));
            }
            return url;
        };
        std::vector<std::string> withMarks = link.params;
        for (const auto& c : marks) withMarks.push_back("cmd=" + c);
        link.url = write(withMarks);
        if (link.url.size() > 7000 && !marks.empty()) {  // the server refuses links of about 8000
            link.url = write(link.params);
            link.notes.push_back("Markers and regions of interest are not in the link, as it would be too long");
        } else {
            link.params = std::move(withMarks);
        }
        if (link.url.size() > 7000) link.notes.push_back("The link is very long and may not open");
        for (const auto& name : blocked) link.notes.push_back(name + " may not open: its website does not let web pages read its files");
        if (ownTheme) link.notes.push_back("Your own theme is not in the link");
        return link;
    }
}
