// imgui_genome_menu.cpp
// "Genome" submenu at the foot of the chromosome list. Lists reference genomes from .gw.ini,
// the GW downloads folder and the IGV / Broad catalogue, one row per assembly with local files
// taking precedence. Picking one opens it together with its ideogram; when the open reference
// is unrecognised but turns out to be that assembly, only the ideogram is added.
// Nothing is gathered until the submenu is first opened.

#include <algorithm>
#include <atomic>
#include <cctype>
#include <filesystem>
#include <future>
#include <memory>
#include <string>
#include <vector>

#include "menu.h"
#include "plot_manager.h"
#include "ideogram.h"
#include "online/online_files.h"
#include "online/downloads.h"
#include "imgui.h"
#include "imgui_internal.h"
#include "imgui_impl_opengl3.h"
#include "include/core/SkData.h"
#include "include/core/SkImage.h"
#include "gw_logo.h"
#include "ui_style.h"

namespace Menu {

struct GenomeItem {
    std::string key;        // assembly id or .gw.ini tag; becomes the genome tag once opened
    std::string label;
    Online::Entry entry;    // reference url and index companions
    bool local = false;     // a file on disk (drawn with a dot)
    bool iniTag = false;    // listed in .gw.ini, so loaded through its tag
    bool scanned = false;   // found in the downloads folder; named by filename until matched
};

struct GenomeMenuState {
    bool built = false;
    bool loading = false;
    std::vector<GenomeItem> items;
    // An unrecognised reference that was matched to an assembly (ideogram only)
    std::string matchedKey, matchedReference;
    bool browserOpening = false;  // GW-wasm: a reference is being prepared by gwOpenOnline
#ifndef __EMSCRIPTEN__
    std::future<std::vector<Online::Entry>> igv;
    std::shared_ptr<std::atomic<bool>> stop;
#endif
};

static GenomeMenuState& genomeMenuState() {
    static GenomeMenuState s;
    return s;
}

static std::string genomeLower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

static bool samePath(const std::string& a, const std::string& b) {
    if (a == b) return true;
    if (Online::httpURL(a) || Online::httpURL(b)) return false;
    std::error_code ec;
    return std::filesystem::equivalent(a, b, ec);
}

// GW's genome tags that IGV names differently
static bool sameAssembly(const std::string& a, const std::string& b) {
    std::string x = genomeLower(a), y = genomeLower(b);
    if (x == y) return true;
    auto t2t = [](const std::string& s) { return s == "t2t" || s == "hs1"; };
    return t2t(x) && t2t(y);
}

// Add catalogue references, skipping assemblies or files already listed (local ones win)
static void mergeGenomeCatalogue(GenomeMenuState& s, const std::vector<Online::Entry>& entries) {
    for (const auto& e : entries) {
        if (e.category != "reference" || e.url.empty()) continue;
        const std::string key = e.assembly.empty() ? e.name : e.assembly;
        std::string label = e.name.empty() ? key : e.name;
        Utils::trim(label);  // IGV names carry stray spaces
        const std::string file = Online::resourceName(e.url);
        bool listed = false;
        for (auto& item : s.items) {
            const bool sameKey = sameAssembly(item.key, key);
            const bool sameFile = item.local && Online::resourceName(item.entry.url) == file;
            if (!sameKey && !sameFile && item.entry.url != e.url) continue;
            listed = true;
            if (item.scanned) {  // a download of this assembly: adopt its id so ideograms resolve
                item.key = key;
                item.entry.assembly = key;
                item.scanned = false;
            }
            if (item.label == item.key || sameFile) item.label = label;
#ifdef __EMSCRIPTEN__
            // A browser can rarely read a .gw.ini URL (no CORS); the catalogue's copy is served for it
            if (!item.local && sameKey) {
                item.entry.url = e.url;
                item.entry.indexURL = e.indexURL;
                item.entry.compressedIndexURL = e.compressedIndexURL;
                item.iniTag = false;
            }
#endif
            break;
        }
        if (listed) continue;
        GenomeItem item;
        item.key = key;
        item.label = label;
        item.entry = e;
        item.entry.assembly = key;
        s.items.push_back(std::move(item));
    }
}

static void sortGenomeList(GenomeMenuState& s) {
    std::stable_sort(s.items.begin(), s.items.end(), [](const GenomeItem& a, const GenomeItem& b) {
        return genomeLower(a.label) < genomeLower(b.label);
    });
}

// GitHub release downloads send no CORS headers, so a browser can't fetch them
static bool blockedInBrowser(const GenomeItem& item) {
#ifdef __EMSCRIPTEN__
    return item.entry.url.find("github.com/") != std::string::npos &&
           item.entry.url.find("/releases/download/") != std::string::npos;
#else
    (void)item;
    return false;
#endif
}

static void buildGenomeList(Manager::GwPlot* plot, GenomeMenuState& s) {
    s.built = true;
    s.items.clear();
    // A remote viewer opens genomes on its server, so this machine's files don't apply
    if (!plot->remoteCommand) {
        for (const auto& kv : plot->opts.myIni["genomes"]) {
            GenomeItem item;
            item.key = item.label = kv.first;
            item.entry.category = "reference";
            item.entry.assembly = kv.first;
            item.entry.url = kv.second;
            item.local = !Online::httpURL(kv.second);
            item.iniTag = true;
            s.items.push_back(std::move(item));
        }
        std::error_code ec;
        // Reference files opened recently
        for (const auto& path : plot->recentItems("recent-files")) {
            const std::string name = genomeLower(path);
            bool reference = false;
            for (const char* ext : {".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz", ".fa.bgz", ".2bit"}) {
                const std::string e = ext;
                if (name.size() > e.size() && name.compare(name.size() - e.size(), e.size(), e) == 0) reference = true;
            }
            if (!reference || (!Utils::isRemote(path) && !std::filesystem::exists(path, ec))) continue;
            bool listed = false;
            for (const auto& item : s.items) listed = listed || samePath(item.entry.url, path);
            if (listed) continue;
            GenomeItem item;
            item.key = item.label = std::filesystem::path(path).filename().string();
            item.label += "  (recent)";
            item.entry.category = "reference";
            item.entry.assembly = item.key;
            item.entry.url = path;
            item.local = item.scanned = !Utils::isRemote(path);
            s.items.push_back(std::move(item));
        }
        const std::filesystem::path folder = Online::downloadDirectory(plot->opts.ini_path);
        for (const auto& f : std::filesystem::directory_iterator(folder, ec)) {
            const std::string path = f.path().string();
            const std::string name = genomeLower(f.path().filename().string());
            bool fasta = false;
            for (const char* ext : {".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz"}) {
                const std::string e = ext;
                if (name.size() > e.size() && name.compare(name.size() - e.size(), e.size(), e) == 0) fasta = true;
            }
            if (!fasta || !std::filesystem::exists(path + ".fai", ec)) continue;
            bool listed = false;
            for (const auto& item : s.items) listed = listed || samePath(item.entry.url, path);
            if (listed) continue;
            GenomeItem item;
            item.key = item.label = f.path().filename().string();
            item.entry.category = "reference";
            item.entry.assembly = item.key;
            item.entry.url = path;
            item.local = item.scanned = true;
            s.items.push_back(std::move(item));
        }
    }
    try {
        mergeGenomeCatalogue(s, Online::bundledCatalogue());
    } catch (...) {}
    sortGenomeList(s);
#ifdef __EMSCRIPTEN__
    if (!plot->remoteCommand) {
        s.loading = EM_ASM_INT({
            if (!Module.gwFetchCatalogue) return 0;
            Module.gwFetchCatalogue(UTF8ToString($0));
            return 1;
        }, genomeCatalogueURL);
    }
#else
    if (!plot->remoteCommand) {
        s.loading = true;
        s.stop = std::make_shared<std::atomic<bool>>(false);
        auto stop = s.stop;
        s.igv = std::async(std::launch::async, [stop] {
            return Online::parseCatalogue(Online::fetchCatalogue(genomeCatalogueURL, stop));
        });
    }
#endif
}

// Errors go to the Output popup, like command output
static void reportGenomeError(Manager::GwPlot* plot, const std::string& message) {
    std::string text = message;
    while (!text.empty() && (text.back() == '\n' || text.front() == '\n')) {
        if (text.back() == '\n') text.pop_back(); else text.erase(0, 1);
    }
    appendCommandOutput(plot, "\nGenome: " + text + "\n");
}

static void pollGenomeList(Manager::GwPlot* plot, GenomeMenuState& s) {
    if (!s.loading) return;
    try {
#ifdef __EMSCRIPTEN__
        auto text = onlineBrowserResult(true);
        if (text.empty()) return;
        s.loading = false;
        if (text.rfind("error:", 0) == 0) throw std::runtime_error(text.substr(6));
        mergeGenomeCatalogue(s, Online::parseCatalogue(text));
        sortGenomeList(s);
#else
        if (!s.igv.valid() || s.igv.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
        s.loading = false;
        mergeGenomeCatalogue(s, s.igv.get());
        sortGenomeList(s);
#endif
    } catch (const std::exception& e) {
        reportGenomeError(plot, std::string("IGV genome list unavailable: ") + e.what());
    }
}

static bool genomeIsOpen(const Manager::GwPlot* plot, const GenomeMenuState& s, const GenomeItem& item) {
    if (!plot->fai || plot->reference.empty()) return false;
    if (item.key == s.matchedKey && plot->reference == s.matchedReference) return true;
    return samePath(plot->reference, item.entry.url);
}

#ifdef __EMSCRIPTEN__
// When the open reference's chromosome lengths equal the ends of an assembly's ideogram, keep
// that ideogram (it is already loaded) and return true; otherwise restore the previous one.
// Needs no index download, so it suits the browser build.
static bool ideogramMatchesReference(Manager::GwPlot* plot, const std::string& key) {
    if (!plot->fai) return false;
    auto saved = plot->ideogram;
    auto savedPath = plot->ideogram_path;
    plot->loadIdeogramForAssembly(key);
    size_t shared = 0;
    bool mismatch = false;
    for (const auto& kv : plot->ideogram) {
        if (kv.second.empty() || !faidx_has_seq(plot->fai, kv.first.c_str())) continue;
        int end = 0;
        for (const auto& band : kv.second) end = std::max(end, band.end);
        if (end != faidx_seq_len(plot->fai, kv.first.c_str())) { mismatch = true; break; }
        ++shared;
    }
    if (!mismatch && shared > 0 && shared >= std::min<size_t>(3, plot->ideogram.size())) return true;
    plot->ideogram = std::move(saved);
    plot->ideogram_path = std::move(savedPath);
    return false;
}
#endif

static void selectGenome(Manager::GwPlot* plot, GenomeMenuState& s, const GenomeItem& item, bool recognised, bool& redraw) {
    if (plot->remoteCommand) {
        execCommand(plot, "load genome " + item.entry.url, redraw);
        std::string ideo = Ideo::ideogramForAssembly(item.key);
        execCommand(plot, "rm ideogram", redraw);
        if (!ideo.empty()) execCommand(plot, "load ideogram " + ideo, redraw);
        return;
    }
    try {
        const bool open = plot->fai && samePath(plot->reference, item.entry.url);
#ifdef __EMSCRIPTEN__
        // Remote indexes can't be read from the render loop; compare against the ideogram instead
        const bool same = !open && plot->fai && !recognised && ideogramMatchesReference(plot, item.key);
#else
        const bool same = !open && plot->fai && !recognised && Online::referenceMatches(plot, item.entry);
#endif
        if (open || same) {
            // Already have this assembly locally: only the ideogram is needed
            plot->opts.genome_tag = item.key;
            if (!same) plot->loadIdeogramForAssembly(item.key);  // the ideogram check already loaded it
#ifdef __EMSCRIPTEN__
        } else if (Online::httpURL(item.entry.url)) {
            // Same route as Open > Online file: JS prepares the remote file, then GW opens it
            // (with its ideogram) through Online::open. gwOpenOnline reports its own errors.
            Online::Entry e = item.entry;
            e.category = "reference";
            e.assembly = item.key;
            if (e.id.empty()) e.id = "genome:" + item.key;  // the catalogue format requires both
            if (e.name.empty()) e.name = item.label;
            auto encoded = Online::encodeCatalogue({e});
            EM_ASM({ if (Module.gwOpenOnline) Module.gwOpenOnline(UTF8ToString($0), false, false, false); }, encoded.c_str());
            s.browserOpening = true;
            s.matchedKey = item.key;
            s.matchedReference.clear();
            return;
#endif
        } else {
            std::string error = Online::openReference(plot, item.entry, item.iniTag);
            if (!error.empty()) {
                reportGenomeError(plot, "could not open " + item.label + "\n" + stripAnsiCodes(error));
                return;
            }
        }
        s.matchedKey = item.key;
        s.matchedReference = plot->reference;
    } catch (const std::exception& e) {
        reportGenomeError(plot, "could not open " + item.label + ": " + e.what());
    } catch (...) {
        reportGenomeError(plot, "could not open " + item.label);
    }
    plot->processed = false;
    redraw = true;
}

// GW-wasm: pick up gwOpenOnline's result for a genome chosen from the menu
static void pollGenomeOpen(Manager::GwPlot* plot) {
#ifdef __EMSCRIPTEN__
    auto& s = genomeMenuState();
    if (!s.browserOpening) return;
    auto text = onlineBrowserResult(false);
    if (text.empty()) return;
    s.browserOpening = false;
    if (text.rfind("error:", 0) == 0) {
        s.matchedKey.clear();
        reportGenomeError(plot, "could not open genome: " + text.substr(6));
    } else {
        s.matchedReference = plot->reference;
        // The frame drawn as the reference mounts misses the ruler and ideogram;
        // revisiting the region (as typing it would) redraws everything
        std::string region = plot->regions.size() == 1 ? plot->regions[0].toString() : "refresh";
        std::ostringstream out;
        Commands::run_command_map(plot, region, out);
        plot->processed = false;
        plot->redraw = true;
    }
#else
    (void)plot;
#endif
}

// Short name of the open reference for the menu title: its genome tag (hg38, GRCh38, ...) where
// one is known, otherwise the file name without its extensions
static std::string openGenomeName(const Manager::GwPlot* plot, const GenomeMenuState& s) {
    if (!plot->fai || plot->reference.empty()) return "Genome";
    std::string name;
    if (!s.matchedKey.empty() && s.matchedReference == plot->reference) {
        name = s.matchedKey;
    } else {
        // A tag is only trusted while it still names the open file
        const auto genomes = plot->opts.myIni.get("genomes");
        if (genomes.has(plot->opts.genome_tag) && samePath(genomes.get(plot->opts.genome_tag), plot->reference)) {
            name = plot->opts.genome_tag;
        } else {
            for (const auto& kv : genomes) {
                if (samePath(kv.second, plot->reference)) { name = kv.first; break; }
            }
        }
        if (name.empty()) name = Online::referenceAssembly(plot);
    }
    if (name.empty()) {
        name = Online::resourceName(plot->reference);
        for (const char* ext : {".gz", ".bgz", ".fa", ".fasta", ".fna", ".fas"}) {
            const std::string e = ext;
            if (name.size() > e.size() && genomeLower(name.substr(name.size() - e.size())) == e)
                name.erase(name.size() - e.size());
        }
    }
    if (name.size() > 24) name = name.substr(0, 23) + "…";
    return name.empty() ? "Genome" : name;
}

// A BAM/CRAM/VCF opened before any reference: open the online reference its header matches
void openReferenceForData(Manager::GwPlot* plot, const std::string& path) {
    if (!plot->reference.empty() || plot->remoteCommand) return;
    auto& s = genomeMenuState();
    if (s.browserOpening) return;  // a reference is already on its way
    Online::Entry e;
    std::string message;
    bool found = false;
    try {
        found = Online::referenceForData(path, e, message);
    } catch (...) {
        return;
    }
    if (!found) {
        if (!message.empty()) reportGenomeError(plot, message);
        return;
    }
#ifdef __EMSCRIPTEN__
    // Same route as choosing the genome from this menu
    auto encoded = Online::encodeCatalogue({e});
    EM_ASM({ if (Module.gwOpenOnline) Module.gwOpenOnline(UTF8ToString($0), false, false, false); }, encoded.c_str());
    s.browserOpening = true;
    s.matchedKey = e.assembly;
    s.matchedReference.clear();
#else
    const bool iniTag = plot->opts.myIni.get("genomes").has(e.assembly);  // a local copy wins
    std::string error = Online::openReference(plot, e, iniTag);
    if (!error.empty()) {
        reportGenomeError(plot, "could not open " + e.name + "\n" + stripAnsiCodes(error));
        return;
    }
    s.matchedKey = e.assembly;
    s.matchedReference = plot->reference;
    if (!e.locus.empty()) {
        std::ostringstream out;
        Commands::run_command_map(plot, e.locus, out);
    }
    plot->processed = false;
    plot->redraw = true;
#endif
}

// What the previous session would restore, shown above the genome list
struct PreviousSessionSummary { std::string genome, files, region; };
static PreviousSessionSummary previousSessionSummary;

static std::string sessionFileName(const std::string& path) {
    const size_t slash = path.find_last_of("/\\");
    return slash == std::string::npos ? path : path.substr(slash + 1);
}

void openGenomeSelector(const std::string& previousSession) {
    genomeSelectorOpen = true;
    genomeSelectorSession.clear();
    previousSessionSummary = {};
    if (previousSession.empty()) return;
    mINI::INIStructure sesh;
    mINI::INIFile file(previousSession);
    if (!file.read(sesh) || !sesh.has("data") || !sesh.has("show")) return;
    auto& data = sesh["data"];
    PreviousSessionSummary sum;
    if (data.has("genome_tag") && !data["genome_tag"].empty()) sum.genome = data["genome_tag"];
    else if (data.has("genome_path")) sum.genome = sessionFileName(data["genome_path"]);
    std::vector<std::string> names;
    for (const auto& kv : data) {
        const std::string& k = kv.first;
        if (kv.second.empty()) continue;
        if (k.rfind("bam", 0) == 0 || k.rfind("var", 0) == 0 || k.rfind("track", 0) == 0)
            names.push_back(sessionFileName(kv.second));
    }
    if (sum.genome.empty() && names.empty()) return;  // nothing to restore
    for (size_t i = 0; i < names.size() && i < 3; ++i) sum.files += (i ? ", " : "") + names[i];
    if (names.size() > 3) sum.files += ", +" + std::to_string(names.size() - 3) + " more";
    auto& show = sesh["show"];
    if (show.has("region0")) sum.region = show["region0"];
    genomeSelectorSession = previousSession;
    previousSessionSummary = sum;
}

// The GW logo for the chooser's header, decoded once into an ImGui texture
namespace {
struct GenomeLogo {
    ImTextureData texture;
    bool tried = false;
};
std::unique_ptr<GenomeLogo> genomeLogo;
}

void clearGenomeLogo() {
    if (!genomeLogo) return;
    auto& tex = genomeLogo->texture;
    if (tex.GetTexID() != ImTextureID_Invalid) {
        tex.WantDestroyNextFrame = true;
        tex.UnusedFrames = 1;
        tex.SetStatus(ImTextureStatus_WantDestroy);
        ImGui_ImplOpenGL3_UpdateTexture(&tex);
    }
    tex.DestroyPixels();
    genomeLogo.reset();
}

// Draws the logo at size x size, or reserves the space when it can't be shown (no GL backend)
static void drawGenomeLogo(float size) {
    if (!genomeLogo) genomeLogo = std::make_unique<GenomeLogo>();
    auto& logo = *genomeLogo;
    if (!logo.tried) {
        logo.tried = true;
        sk_sp<SkData> data = SkData::MakeWithoutCopy(GwLogo::png, sizeof(GwLogo::png));
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        sk_sp<SkImage> image = SkImages::DeferredFromEncodedData(data);
#else
        sk_sp<SkImage> image = SkImage::MakeFromEncoded(data);
#endif
        if (image) image = image->makeRasterImage(SkImage::kAllow_CachingHint);
        if (image) {
            const int w = image->width(), h = image->height();
            auto& tex = logo.texture;
            tex.SetStatus(ImTextureStatus_Destroyed);
            tex.Create(ImTextureFormat_RGBA32, w, h);
            const auto info = SkImageInfo::Make(w, h, kRGBA_8888_SkColorType, kUnpremul_SkAlphaType);
            if (!image->readPixels(info, tex.Pixels, tex.GetPitch(), 0, 0)) tex.DestroyPixels();
        }
    }
    if (logo.texture.Pixels && ImGui::GetIO().BackendRendererUserData) {
        ImGui_ImplOpenGL3_UpdateTexture(&logo.texture);
        ImGui::Image(logo.texture.GetTexRef(), ImVec2(size, size));
    } else {
        ImGui::Dummy(ImVec2(size, size));
    }
}

// Reference chooser in the middle of the window, shown when GW starts without a reference.
// Tabs: Local (genomes in .gw.ini or the downloads folder; only when there are any), Online
// (the bundled and IGV catalogues) and Session (the last session; only when there is one).
// Genomes open the same way as from the Genome menu. The window stays usable behind it, so
// files can still be dropped in or opened from the menu.
static void drawGenomeSelector(Manager::GwPlot* plot, bool& redraw) {
    if (!genomeSelectorOpen) return;
    auto& s = genomeMenuState();
    if (!plot->reference.empty() || plot->remoteCommand || s.browserOpening) { genomeSelectorOpen = false; return; }
    // Alignments given on the command line that matched no .gw.ini genome: try the bundled
    // references once, as for a file dropped onto an empty window
    static bool triedData = false;
    if (!triedData) {
        triedData = true;
        if (!plot->bam_paths.empty()) {
            openReferenceForData(plot, plot->bam_paths.front());
            if (!plot->reference.empty()) { genomeSelectorOpen = false; redraw = true; return; }
        }
    }
    // Step aside for the dialogs it opens
    if (onlineFileDialogOpen || plot->openDialogOpen) return;
    if (!s.built) buildGenomeList(plot, s);
    pollGenomeList(plot, s);

    static char filter[128] = {};
    const ImGuiIO& io = ImGui::GetIO();
    const ImGuiStyle& style = ImGui::GetStyle();
    const float width = std::min(440.0f, io.DisplaySize.x - 32.0f);
    // Centre again whenever the display changes size: the browser canvas is sized after the first frame
    static ImVec2 centredFor(0, 0);
    const bool recentre = centredFor.x != io.DisplaySize.x || centredFor.y != io.DisplaySize.y;
    centredFor = io.DisplaySize;
    ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x * 0.5f, io.DisplaySize.y * 0.5f),
                            recentre ? ImGuiCond_Always : ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSize(ImVec2(width, 0.0f), ImGuiCond_Always);
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoResize |
                                   ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoScrollbar;
    if (!Themes::UI::begin("Reference genome###genome_selector", &genomeSelectorOpen, flags)) { ImGui::End(); return; }
    if (closeOnEscape(&genomeSelectorOpen)) { ImGui::End(); return; }

    // Header: logo beside a title and a one-line hint
    const float logoSize = std::round(ImGui::GetTextLineHeight() * 2 + style.ItemSpacing.y);
    drawGenomeLogo(logoSize);
    ImGui::SameLine(0, style.ItemSpacing.x * 1.5f);
    ImGui::BeginGroup();
    ImGui::TextUnformatted("Choose a reference genome");
    ImGui::TextDisabled("Pick one below, or open a FASTA file");
    ImGui::EndGroup();
    ImGui::Spacing();

    // Which list each genome belongs to
    bool anyLocal = false;
    for (const auto& item : s.items) anyLocal = anyLocal || item.iniTag || item.local;
    const bool haveSession = !genomeSelectorSession.empty();

    // Every tab's body is the same height, so switching tabs doesn't resize the window
    const float rowH = ImGui::GetTextLineHeightWithSpacing();
    const float maxRows = std::max(4.0f, std::min(12.0f, (io.DisplaySize.y * 0.45f) / rowH));
    const float listH = maxRows * rowH + style.WindowPadding.y * 2;
    const float bodyH = ImGui::GetFrameHeightWithSpacing() + listH;

    int pick = -1;
    // An online genome is only selected by a click (it may be a large download); the footer
    // button opens it. Kept by URL, as the list is re-sorted when the IGV catalogue arrives.
    static std::string onlineSelected;
    int onlineIndex = -1;
    for (int i = 0; i < (int)s.items.size() && !onlineSelected.empty(); ++i) {
        const auto& item = s.items[i];
        if (!item.iniTag && !item.local && item.entry.url == onlineSelected) { onlineIndex = i; break; }
    }
    enum class Tab { Local, Online, Session } tab = Tab::Online;
    auto genomeList = [&](bool local, const char* empty) {
        ImGui::SetNextItemWidth(-FLT_MIN);
        ImGui::InputTextWithHint("##genome_filter", "Filter", filter, sizeof(filter));
        const std::string needle = genomeLower(filter);
        std::vector<int> shown;
        for (int i = 0; i < (int)s.items.size(); ++i) {
            const auto& item = s.items[i];
            if ((item.iniTag || item.local) != local || blockedInBrowser(item)) continue;
            if (!needle.empty() && genomeLower(item.label).find(needle) == std::string::npos &&
                genomeLower(item.key).find(needle) == std::string::npos) continue;
            shown.push_back(i);
        }
        ImGui::BeginChild("##genome_list", ImVec2(0, listH), ImGuiChildFlags_Borders);
        ImGuiListClipper clipper;
        clipper.Begin((int)shown.size());
        while (clipper.Step()) {
            for (int r = clipper.DisplayStart; r < clipper.DisplayEnd; ++r) {
                const auto& item = s.items[shown[r]];
                ImGui::PushID(shown[r]);
                if (local) {
                    if (ImGui::Selectable(item.label.c_str())) pick = shown[r];
                } else if (ImGui::Selectable(item.label.c_str(), shown[r] == onlineIndex)) {
                    onlineSelected = item.entry.url;
                    onlineIndex = shown[r];
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("%s", item.entry.url.c_str());
                ImGui::PopID();
            }
        }
        if (!local && s.loading) ImGui::TextDisabled("Loading IGV genomes...");
        else if (shown.empty()) ImGui::TextDisabled("%s", needle.empty() ? empty : "No match");
        ImGui::EndChild();
    };

    bool loadSession = false;
    if (ImGui::BeginTabBar("##genome_tabs")) {
        if (anyLocal && Themes::UI::tabItem("Local")) {
            tab = Tab::Local;
            genomeList(true, "No local genomes");
            ImGui::EndTabItem();
        }
        if (Themes::UI::tabItem("Online")) {
            tab = Tab::Online;
            genomeList(false, "No online genomes listed");
            ImGui::EndTabItem();
        }
        if (haveSession && Themes::UI::tabItem("Session")) {
            tab = Tab::Session;
            ImGui::BeginChild("##session_body", ImVec2(0, bodyH), ImGuiChildFlags_None);
            const auto& sum = previousSessionSummary;
            ImGui::TextUnformatted("Pick up where you left off");
            ImGui::Spacing();
            // Labels keep their width; values take the rest of the row and wrap within it
            if (ImGui::BeginTable("##session_summary", 2, ImGuiTableFlags_None)) {
                ImGui::TableSetupColumn("key", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("value", ImGuiTableColumnFlags_WidthStretch);
                auto row = [](const char* key, const std::string& value) {
                    if (value.empty()) return;
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::TextDisabled("%s", key);
                    ImGui::TableNextColumn();
                    ImGui::TextWrapped("%s", value.c_str());
                };
                row("Genome", sum.genome);
                row("Files", sum.files);
                row("Region", sum.region);
                ImGui::EndTable();
            }
            ImGui::EndChild();
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }

    // The footer's button acts on the open tab
    ImGui::Separator();
    if (tab == Tab::Local) {
        if (Themes::UI::primaryButton("Open local file...")) plot->openDialogOpen = true;
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("Open a FASTA, or a BAM/CRAM/VCF to match a reference to it");
    } else if (tab == Tab::Online) {
        ImGui::BeginDisabled(onlineIndex < 0);
        if (Themes::UI::primaryButton("Open online file")) pick = onlineIndex;
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal | ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("%s", onlineIndex < 0 ? "Select a genome first" : s.items[onlineIndex].entry.url.c_str());
    } else {
        if (Themes::UI::primaryButton("Open session file")) loadSession = true;
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("%s", genomeSelectorSession.c_str());
    }
    if (tab == Tab::Local) {
        ImGui::SameLine();
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("or drop a file on the window");
    }
    ImGui::End();

    if (pick >= 0) {
        const GenomeItem chosen = s.items[pick];
        selectGenome(plot, s, chosen, false, redraw);
    } else if (loadSession) {
        execCommand(plot, "load session \"" + genomeSelectorSession + "\"", redraw);
        plot->processed = false;
        redraw = true;
    }
    if (!plot->reference.empty()) genomeSelectorOpen = false;
}

static void drawGenomeMenu(Manager::GwPlot* plot, bool& redraw) {
    auto& s = genomeMenuState();
    ImGui::SetNextWindowSizeConstraints(ImVec2(0, 0), ImVec2(FLT_MAX, ImGui::GetIO().DisplaySize.y * 0.6f));
    // Titled with the open genome; the ### id keeps the submenu the same item when it changes
    const std::string title = openGenomeName(plot, s) + "###genome_menu";
    if (!ImGui::BeginMenu(title.c_str())) return;
    if (!s.built) buildGenomeList(plot, s);
    pollGenomeList(plot, s);

    bool recognised = false;
    for (const auto& item : s.items) recognised = recognised || genomeIsOpen(plot, s, item);

    const float dotR = ImGui::GetFontSize() * 0.16f;
    const ImU32 dotCol = ImGui::GetColorU32(ImGuiCol_CheckMark);
    auto drawDot = [&](float textWidth) {
        const ImVec2 lo = ImGui::GetItemRectMin(), hi = ImGui::GetItemRectMax();
        ImGui::GetWindowDrawList()->AddCircleFilled(
            ImVec2(lo.x + textWidth + ImGui::GetStyle().ItemInnerSpacing.x + dotR, (lo.y + hi.y) * 0.5f), dotR, dotCol);
    };

    int pick = -1;
    bool anyLocal = false;
    for (int i = 0; i < (int)s.items.size(); ++i) {  // alphabetical; local files carry a dot
        const auto& item = s.items[i];
        if (blockedInBrowser(item)) continue;  // can't be loaded here, so not offered
        anyLocal = anyLocal || item.local;
        ImGui::PushID(i);
        if (ImGui::MenuItem(item.label.c_str(), nullptr, genomeIsOpen(plot, s, item))) pick = i;
        if (item.local) drawDot(ImGui::CalcTextSize(item.label.c_str()).x);
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("%s", item.entry.url.c_str());
        ImGui::PopID();
    }
    if (s.loading) ImGui::TextDisabled("Loading IGV genomes...");
    if (anyLocal) {
        ImGui::Separator();
        ImGui::TextDisabled("Local file");
        drawDot(ImGui::CalcTextSize("Local file").x);
    }
    ImGui::EndMenu();

    if (pick >= 0) {
        const GenomeItem chosen = s.items[pick];
        selectGenome(plot, s, chosen, recognised, redraw);
        ImGui::CloseCurrentPopup();
    }
}

} // namespace Menu
