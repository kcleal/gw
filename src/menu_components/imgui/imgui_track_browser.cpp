// imgui_track_browser.cpp
// The Tracks window's genome picker and its UCSC-style browse panels. Each panel is a
// UCSC track group ("Mapping and Sequencing", "Genes and Gene Predictions" ...) holding
// the tracks the bundled catalogue lists for the open genome, at fixed, checked URLs.
// Ticking a track opens it (indexed files are streamed; UCSC database tables are
// downloaded once into gw_downloads and converted to BED); unticking closes it.
// "More UCSC tracks" searches UCSC for anything not listed.
// Included into menu.cpp after imgui_genome_menu.cpp, whose genome list it reuses.

#include <filesystem>
#include <future>
#include <map>
#include <string>
#include <vector>

#include "online/online_catalogue.h"
#include "online/online_files.h"
#include "online/downloads.h"

namespace Menu {

namespace {

struct TrackJob {
    Online::Entry entry;
    bool openWhenDone = true;  // false: only download a local copy
#ifdef __EMSCRIPTEN__
    bool cancelled = false;
#else
    std::future<Online::Entry> task;
    std::shared_ptr<Online::DownloadProgress> progress;
#endif
};

struct TrackBrowserState {
    std::vector<Online::Entry> catalogue;   // grouped entries, all genomes
    std::vector<std::string> groups;        // headings in catalogue order
    char filter[96] = "";
    std::map<std::string, TrackJob> jobs;   // by entry id
    std::map<std::string, std::string> errors;
    std::vector<std::string> deleteWhenClosed;  // local copies to delete once their track closes
    // The path GW opened for an entry, when that isn't its URL or local copy (the browser
    // build opens a streamed file from a prepared /online/... path)
    std::map<std::string, std::string> openedPaths;
    // UCSC search
    char search[96] = "";
    std::string searchedAssembly, searchedQuery, searchError;
    std::string searchedFilter;  // filter text last copied into the search box
    std::vector<Online::Entry> results;
    std::chrono::steady_clock::time_point lastRequest{};
#ifndef __EMSCRIPTEN__
    std::future<std::vector<Online::Entry>> searchTask;
#endif
};

TrackBrowserState& trackBrowserState() {
    static TrackBrowserState s;
    if (s.groups.empty()) {
        try {
            // Tracks and variant files only: references are the genome picker's, and alignment
            // bundles switch the reference, so they stay in the catalogue for other front ends
            for (auto& e : Online::bundledCatalogue()) {
                if ((e.category != "track" && e.category != "variant") || !e.bundle.empty()) continue;
                if (e.group.empty()) e.group = "Example data";
                if (e.assembly == "GRCh38") e.assembly = "hg38";
                if (e.assembly == "GRCh37") e.assembly = "hg19";
                s.catalogue.push_back(e);
            }
        } catch (const std::exception&) {}
        // UCSC's groups first, in catalogue order, then any others
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto& e : s.catalogue) {
                if ((e.provider == "ucsc") != (pass == 0)) continue;
                if (std::find(s.groups.begin(), s.groups.end(), e.group) == s.groups.end()) s.groups.push_back(e.group);
            }
        }
    }
    return s;
}

std::string browserLower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

// The assembly the open reference is (hg38, hg19, hs1 ...), as the catalogue names it
std::string browserAssembly(Manager::GwPlot* plot) {
    if (!plot->fai || plot->reference.empty()) return {};
    auto& g = genomeMenuState();
    std::string key;
    if (!g.matchedKey.empty() && g.matchedReference == plot->reference) key = g.matchedKey;
    if (key.empty()) key = Online::referenceAssembly(plot);
    if (key.empty()) key = plot->opts.genome_tag;
    std::string k = browserLower(key);
    if (k == "grch38") return "hg38";
    if (k == "grch37") return "hg19";
    if (k == "t2t" || k == "chm13" || k == "chm13v2" || k == "chm13v2.0") return "hs1";
    return k;
}

bool isTable(const Online::Entry& e) { return e.format == "ucsc-table"; }
// A search result whose file isn't known until it is resolved
bool unresolved(const Online::Entry& e) { return e.provider == "ucsc" && e.format.empty(); }

// Where Online::download keeps an entry's local copy: <assembly>.<track>.bed for a UCSC table,
// <assembly>.<file name> for other UCSC files, the file name otherwise. The browser build
// stores a sorted table as <assembly>.<track>.bed.gz with a tabix index.
std::string localCopyPath(Manager::GwPlot* plot, const Online::Entry& e) {
    if (unresolved(e)) return {};
    std::string name = isTable(e) ? e.assembly + "." + e.providerId + ".bed" : Online::resourceName(e.url);
    if (!isTable(e) && e.provider == "ucsc" && !e.assembly.empty()) name = e.assembly + "." + name;
    for (auto& c : name) if (!std::isalnum(static_cast<unsigned char>(c)) && c != '.' && c != '-' && c != '_') c = '_';
    const std::string path = (std::filesystem::path(Online::downloadDirectory(plot->opts.ini_path)) / name).string();
    std::error_code ec;
    if (isTable(e) && std::filesystem::is_regular_file(path + ".gz", ec)) return path + ".gz";
    return path;
}

bool hasLocalCopy(Manager::GwPlot* plot, const Online::Entry& e) {
    const std::string local = localCopyPath(plot, e);
    std::error_code ec;
    return !local.empty() && std::filesystem::is_regular_file(local, ec);
}

// The local copy as an entry GW can open
Online::Entry localEntry(Manager::GwPlot* plot, const Online::Entry& e) {
    Online::Entry local = e;
    local.url = localCopyPath(plot, e);
    local.indexURL.clear();
    local.compressedIndexURL.clear();
    if (isTable(e)) local.format = "bed";
    return local;
}

// Index of the open track showing this entry (streamed or its local copy), or -1
int openTrackIndex(Manager::GwPlot* plot, const Online::Entry& e) {
    const std::string local = localCopyPath(plot, e);
    const auto& opened = trackBrowserState().openedPaths;
    const auto prepared = opened.find(e.id);
    for (int i = 0; i < (int)plot->tracks.size(); ++i) {
        const auto& p = plot->tracks[i].path;
        if (p == e.url || (!local.empty() && p == local) || (prepared != opened.end() && p == prepared->second)) return i;
    }
    return -1;
}

void addBrowserTrack(Manager::GwPlot* plot, const Online::Entry& e, bool& redraw) {
    Online::rememberIndexes(e);
    std::string path = e.url;
    const size_t before = plot->tracks.size();
    {
        Notices::Held held;  // the caller shows what is thrown
        if (!plot->addTrack(path, true, true, true)) throw std::runtime_error(held.text().empty() ? "GW could not open this file" : held.text());
        held.show(plot->notices);
    }
    // Labelled as the Tracks window lists it, rather than by file name
    if (plot->tracks.size() > before && plot->tracks.back().path == path) plot->tracks.back().name = e.name;
    // As a refresh, but the read filters stay
    plot->imageCache.clear();
    plot->imageCacheQueue.clear();
    plot->clearZoomCache();
    plot->tracksLayoutDirty = true;
    plot->processed = false;
    redraw = true;
}

// Delete a local copy and the index downloaded with it
void deleteLocalCopy(const std::string& path) {
    std::error_code ec;
    for (const char* ext : {"", ".tbi", ".csi", ".bai", ".crai"}) std::filesystem::remove(path + ext, ec);
#ifdef __EMSCRIPTEN__
    // Downloads live in IndexedDB-backed storage: save the deletion there too
    EM_ASM({ if (UTF8ToString($0).indexOf('/persistent/') === 0) FS.syncfs(false, function() {}); }, path.c_str());
#endif
}

// Open the entry: its local copy when there is one, else stream it (a table is downloaded first).
// With openWhenDone false, only download a local copy.
void startTrack(Manager::GwPlot* plot, TrackBrowserState& s, const Online::Entry& entry, bool& redraw, bool openWhenDone = true) {
    s.errors.erase(entry.id);
    if (openWhenDone && hasLocalCopy(plot, entry)) {
        try { addBrowserTrack(plot, localEntry(plot, entry), redraw); }
        catch (const std::exception& ex) { s.errors[entry.id] = ex.what(); }
        return;
    }
#ifdef __EMSCRIPTEN__
    // The browser build prepares remote files in JS, as Open > Online file does, and reports
    // back in Module.gwTrackResult. One at a time: jobs share the page's progress and cancel.
    if (!s.jobs.empty()) return;
    auto encoded = Online::encodeCatalogue({entry});
    const int started = EM_ASM_INT({
        Module.gwTrackResult = null;
        if (($1 || !$3) && Module.gwDownloadOnline) {
            Module.gwDownloadOnline(UTF8ToString($0), true, true, false, UTF8ToString($2), 'gwTrackResult', !!$3);
            return 1;
        }
        if (!$1 && $3 && Module.gwOpenOnline) { Module.gwOpenOnline(UTF8ToString($0), true, true, false, 'gwTrackResult'); return 1; }
        return 0;
    }, encoded.c_str(), isTable(entry), Online::downloadDirectory(plot->opts.ini_path).c_str(), openWhenDone);
    if (!started) { s.errors[entry.id] = "This page cannot open online tracks"; return; }
    TrackJob job;
    job.entry = entry;
    job.openWhenDone = openWhenDone;
    s.jobs[entry.id] = std::move(job);
    (void)redraw;
#else
    TrackJob job;
    job.entry = entry;
    job.openWhenDone = openWhenDone;
    job.progress = std::make_shared<Online::DownloadProgress>();
    const auto contigs = Online::contigsFor(plot, false);
    const auto directory = Online::downloadDirectory(plot->opts.ini_path);
    auto progress = job.progress;
    job.task = std::async(std::launch::async, [entry, contigs, directory, progress, openWhenDone]() {
        Online::Entry e = entry;
        if (unresolved(e)) {  // a search result: find its file first
            e = Online::resolveUcscTrack(Online::fetchCatalogue(e.url, std::make_shared<std::atomic<bool>>(false)), e);
            if (e.format == "unavailable" || e.format == "ucsc-raw")
                throw std::runtime_error(e.format == "ucsc-raw" ? "This UCSC table has no genomic intervals to draw"
                                                                : e.description);
        }
        if (isTable(e) || !openWhenDone) {
            Online::Entry local = Online::download(e, directory, progress);
            local.id = e.id;
            return local;
        }
        return Online::validate(e, contigs, true);
    });
    s.jobs[entry.id] = std::move(job);
#endif
}

void pollTrackJobs(Manager::GwPlot* plot, TrackBrowserState& s, bool& redraw) {
    // A local copy whose track was closed last frame can now be deleted
    for (auto it = s.deleteWhenClosed.begin(); it != s.deleteWhenClosed.end();) {
        const bool stillOpen = std::any_of(plot->tracks.begin(), plot->tracks.end(),
                                           [&](const HGW::GwTrack& t) { return t.path == *it; });
        if (stillOpen) { ++it; continue; }
        deleteLocalCopy(*it);
        it = s.deleteWhenClosed.erase(it);
    }
#ifndef __EMSCRIPTEN__
    for (auto it = s.jobs.begin(); it != s.jobs.end();) {
        auto& job = it->second;
        if (job.task.wait_for(std::chrono::seconds(0)) != std::future_status::ready) { ++it; continue; }
        try {
            const Online::Entry e = job.task.get();
            if (job.openWhenDone) addBrowserTrack(plot, e, redraw);
            // a search result now knows its file (for a table, the one downloaded)
            for (auto& r : s.results) if (r.id == e.id && unresolved(r)) r = e;
        } catch (const std::exception& ex) {
            if (!job.progress->cancelled) s.errors[it->first] = ex.what();
        }
        it = s.jobs.erase(it);
    }
    if (s.searchTask.valid() && s.searchTask.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        try {
            s.results = s.searchTask.get();
            s.searchError = s.results.empty() ? "No UCSC tracks match" : "";
        } catch (const std::exception& ex) {
            s.results.clear();
            s.searchError = ex.what();
        }
    }
#else
    if (s.jobs.empty()) return;
    char* reply = reinterpret_cast<char*>(EM_ASM_PTR({
        var text = Module.gwTrackResult;
        if (!text) return 0;
        Module.gwTrackResult = null;
        var size = lengthBytesUTF8(text) + 1;
        var ptr = _malloc(size);
        stringToUTF8(text, ptr, size);
        return ptr;
    }));
    if (!reply) return;
    const std::string text(reply);
    std::free(reply);
    const auto job = s.jobs.begin();
    const std::string id = job->first;
    const Online::Entry entry = job->second.entry;
    const bool cancelled = job->second.cancelled;
    s.jobs.erase(job);
    if (text.rfind("error:", 0) == 0) {
        if (!cancelled) s.errors[id] = text.substr(6);
        return;
    }
    const auto colon = text.find(':');
    if (colon == std::string::npos) return;  // a download only: its local copy is now listed
    try {
        const auto opened = Online::parseCatalogue(text.substr(colon + 1), true);
        if (opened.empty() || text.rfind("saved:", 0) == 0) return;
        s.openedPaths[id] = opened.front().url;
        // Labelled as the Tracks window lists it, rather than by file name
        for (auto& t : plot->tracks) if (t.path == opened.front().url) t.name = entry.name;
        redraw = true;
    } catch (const std::exception& ex) {
        s.errors[id] = ex.what();
    }
#endif
}

void startSearch(TrackBrowserState& s, const std::string& assembly) {
#ifndef __EMSCRIPTEN__
    try {
        const auto url = Online::ucscSearchURL(assembly, s.search);
        s.searchedAssembly = assembly;
        s.searchedQuery = s.search;
        s.searchError.clear();
        s.results.clear();
        s.lastRequest = std::chrono::steady_clock::now();
        s.searchTask = std::async(std::launch::async, [url, assembly]() {
            return Online::parseUcscSearch(Online::fetchCatalogue(url, std::make_shared<std::atomic<bool>>(false)), assembly);
        });
    } catch (const std::exception& ex) {
        s.searchError = ex.what();
    }
#else
    (void)s; (void)assembly;
#endif
}

std::string sizeHint(Manager::GwPlot* plot, const Online::Entry& e) {
    if (unresolved(e)) return "";
    if (hasLocalCopy(plot, e)) return "downloaded";
    if (isTable(e)) return "download " + Online::fileSizeLabel(e.sizeBytes);
    return "streamed";
}

// Whether a streamed file can be downloaded here: the browser build keeps downloads in
// browser storage and refuses files over 512 MiB
bool downloadable(const Online::Entry& e) {
#ifdef __EMSCRIPTEN__
    return e.sizeBytes >= 0 && e.sizeBytes <= 512LL * 1024 * 1024;
#else
    (void)e;
    return true;
#endif
}

// Small square icon buttons at the end of a row
enum class RowIcon { Download, Delete, Cancel };
bool rowIconButton(RowIcon icon, const char* tooltip) {
    const float side = ImGui::GetFrameHeight();
    const bool clicked = ImGui::InvisibleButton(icon == RowIcon::Download ? "##download" : icon == RowIcon::Delete ? "##delete" : "##cancel",
                                                ImVec2(side, side));
    const bool hovered = ImGui::IsItemHovered();
    const ImVec2 p = ImGui::GetItemRectMin();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    if (hovered) dl->AddRectFilled(p, ImGui::GetItemRectMax(), ImGui::GetColorU32(ImGuiCol_ButtonHovered), ImGui::GetStyle().FrameRounding);
    const ImU32 col = ImGui::GetColorU32(hovered ? ImGuiCol_Text : ImGuiCol_TextDisabled);
    const float t = std::max(1.0f, ImGui::GetFontSize() / 11.f);
    const float u = side / 18.f;  // drawn on an 18-unit grid
    auto P = [&](float x, float y) { return ImVec2(p.x + x * u, p.y + y * u); };
    if (icon == RowIcon::Download) {  // arrow down onto a tray
        dl->AddLine(P(9, 3.5f), P(9, 11.5f), col, t);
        dl->PathLineTo(P(5.5f, 8.5f)); dl->PathLineTo(P(9, 12)); dl->PathLineTo(P(12.5f, 8.5f));
        dl->PathStroke(col, 0, t);
        dl->PathLineTo(P(4, 12.5f)); dl->PathLineTo(P(4, 15)); dl->PathLineTo(P(14, 15)); dl->PathLineTo(P(14, 12.5f));
        dl->PathStroke(col, 0, t);
    } else if (icon == RowIcon::Delete) {  // bin: lid with a handle, body with two stripes
        dl->AddLine(P(3.5f, 5), P(14.5f, 5), col, t);
        dl->PathLineTo(P(7, 5)); dl->PathLineTo(P(7, 3.5f)); dl->PathLineTo(P(11, 3.5f)); dl->PathLineTo(P(11, 5));
        dl->PathStroke(col, 0, t);
        dl->AddRect(P(5, 5), P(13, 15), col, 1.5f * u, ImDrawFlags_RoundCornersBottom, t);
        dl->AddLine(P(7.7f, 7.5f), P(7.7f, 12.5f), col, t);
        dl->AddLine(P(10.3f, 7.5f), P(10.3f, 12.5f), col, t);
    } else {  // x
        dl->AddLine(P(5.5f, 5.5f), P(12.5f, 12.5f), col, t);
        dl->AddLine(P(12.5f, 5.5f), P(5.5f, 12.5f), col, t);
    }
    if (hovered) ImGui::SetTooltip("%s", tooltip);
    return clicked;
}

// One track row: checkbox and name; then its state (streamed / downloaded / download size /
// progress / error) and one icon: download a streamed file, delete a local copy, or cancel
void trackRow(Manager::GwPlot* plot, TrackBrowserState& s, const Online::Entry& e, std::string& pending, bool& redraw) {
    ImGui::PushID(e.id.c_str());
    const int open = openTrackIndex(plot, e);
    const auto job = s.jobs.find(e.id);
    const bool busy = job != s.jobs.end();
    const bool downloadOnly = busy && !job->second.openWhenDone;
    const bool local = hasLocalCopy(plot, e);
#ifdef __EMSCRIPTEN__
    const bool otherBusy = !busy && !s.jobs.empty();  // the browser build loads one track at a time
#else
    const bool otherBusy = false;
#endif
    bool on = open >= 0 || (busy && !downloadOnly);
    ImGui::BeginDisabled((busy && !downloadOnly) || (otherBusy && open < 0));
    if (ImGui::Checkbox(e.name.c_str(), &on)) {
        if (on) startTrack(plot, s, e, redraw);
        else if (open >= 0) pending = "rm track" + std::to_string(open);
    }
    ImGui::EndDisabled();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled | ImGuiHoveredFlags_DelayShort)) {
        ImGui::BeginTooltip();
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 28.f);
        if (!e.description.empty() && e.description != e.name) ImGui::TextUnformatted(e.description.c_str());
        std::string source = e.source;
        if (!e.providerId.empty()) source += (source.empty() ? "" : " track ") + e.providerId;
        if (!source.empty()) ImGui::TextDisabled("%s", source.c_str());
        if (isTable(e) && !local) ImGui::TextDisabled("Database table: downloaded once (%s), then opened as BED",
                                                      Online::fileSizeLabel(e.sizeBytes).c_str());
        if (local) ImGui::TextDisabled("Opens the downloaded copy: %s", localCopyPath(plot, e).c_str());
        else if (!unresolved(e)) ImGui::TextDisabled("%s", e.url.c_str());
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }
    // State, right-aligned, then the icon column
    std::string state;
    float fraction = -1.f;
    auto err = s.errors.find(e.id);
    if (busy) {
#ifdef __EMSCRIPTEN__
        const long long got = (long long)EM_ASM_DOUBLE({ return Module.gwDownloadReceived || 0; });
        const long long total = (long long)EM_ASM_DOUBLE({ return Module.gwDownloadTotal || 0; });
#else
        const long long got = job->second.progress->received, total = job->second.progress->total;
#endif
        if (isTable(e) || downloadOnly || (unresolved(e) && got > 0)) {
            state = Online::fileSizeLabel(got) + (total > 0 ? " / " + Online::fileSizeLabel(total) : "");
            if (total > 0) fraction = float(double(got) / double(total));
        } else {
            state = "opening…";
        }
    } else if (err != s.errors.end()) {
        state = "failed";
    } else {
        state = sizeHint(plot, e);
    }
    const float iconW = ImGui::GetFrameHeight();
    const float right = ImGui::GetWindowContentRegionMax().x - iconW;
    if (!state.empty()) {
        const float w = fraction >= 0 ? ImGui::GetFontSize() * 9.f : ImGui::CalcTextSize(state.c_str()).x;
        ImGui::SameLine(std::max(right - ImGui::GetStyle().ItemSpacing.x - w, ImGui::GetCursorPosX() + ImGui::GetStyle().ItemSpacing.x));
        if (fraction >= 0) {
            ImGui::ProgressBar(fraction, ImVec2(w, ImGui::GetFrameHeight()), state.c_str());
        } else {
            ImGui::AlignTextToFramePadding();
            if (err != s.errors.end()) {
                ImGui::TextColored(ImGui::GetStyleColorVec4(ImGuiCol_PlotHistogram), "%s", state.c_str());
                if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", err->second.c_str());
            } else {
                ImGui::TextDisabled("%s", state.c_str());
            }
        }
    }
    if (busy) {
        ImGui::SameLine(right);
        if (rowIconButton(RowIcon::Cancel, "Cancel")) {
#ifdef __EMSCRIPTEN__
            job->second.cancelled = true;
            EM_ASM({ if (Module.gwOnlineCancel) Module.gwOnlineCancel(); });
#else
            job->second.progress->cancelled = true;
#endif
        }
    } else if (local) {
        ImGui::SameLine(right);
        std::error_code ec;
        const auto bytes = std::filesystem::file_size(localCopyPath(plot, e), ec);
        const std::string tip = "Delete the downloaded copy (" + Online::fileSizeLabel(ec ? -1 : (std::int64_t)bytes) + ")"
                              + (isTable(e) ? "" : "; the track will be streamed again");
        if (rowIconButton(RowIcon::Delete, tip.c_str())) {
            const std::string path = localCopyPath(plot, e);
            const bool openLocal = open >= 0 && plot->tracks[open].path == path;
            if (openLocal) {  // close the track first; the file goes once it is closed
                pending = "rm track" + std::to_string(open);
                s.deleteWhenClosed.push_back(path);
            } else {
                deleteLocalCopy(path);
            }
        }
    } else if (!isTable(e) && !unresolved(e) && !otherBusy && downloadable(e)) {
        ImGui::SameLine(right);
        const std::string tip = "Download a local copy (" + Online::fileSizeLabel(e.sizeBytes) + "), then open that instead of streaming";
        if (rowIconButton(RowIcon::Download, tip.c_str())) startTrack(plot, s, e, redraw, false);
    }
    ImGui::PopID();
}

}  // namespace

// Genome picker for the top of the Tracks window: the genome menu's list, as a combo
static void drawTrackBrowserGenome(Manager::GwPlot* plot, bool& redraw) {
    auto& g = genomeMenuState();
    auto& s = trackBrowserState();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Genome");
    ImGui::SameLine();
    const std::string title = plot->reference.empty() ? std::string("Choose a genome") : openGenomeName(plot, g);
    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 13.f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(0, 0), ImVec2(FLT_MAX, ImGui::GetIO().DisplaySize.y * 0.5f));
    int pick = -1;
    bool recognised = false;
    if (ImGui::BeginCombo("##track_browser_genome", title.c_str())) {
        if (!g.built) buildGenomeList(plot, g);
        pollGenomeList(plot, g);
        for (const auto& item : g.items) recognised = recognised || genomeIsOpen(plot, g, item);
        for (int i = 0; i < (int)g.items.size(); ++i) {
            const auto& item = g.items[i];
            if (blockedInBrowser(item)) continue;
            ImGui::PushID(i);
            if (ImGui::Selectable(item.label.c_str(), genomeIsOpen(plot, g, item))) pick = i;
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("%s", item.entry.url.c_str());
            ImGui::PopID();
        }
        if (g.loading) ImGui::TextDisabled("Loading IGV genomes...");
        ImGui::EndCombo();
    }
    if (pick >= 0) {
        const GenomeItem chosen = g.items[pick];
        selectGenome(plot, g, chosen, recognised, redraw);
    }
    ImGui::SameLine();
    ImGui::SetNextItemWidth(-FLT_MIN);
    ImGui::InputTextWithHint("##track_browser_filter", "Filter tracks", s.filter, sizeof(s.filter));
}

// The browse panels: one collapsing header per track group, then "More UCSC tracks"
static void drawTrackBrowserGroups(Manager::GwPlot* plot, std::string& pending, bool& redraw) {
    auto& s = trackBrowserState();
    pollTrackJobs(plot, s, redraw);
    if (plot->remoteCommand) return;
    const std::string assembly = browserAssembly(plot);
    if (assembly.empty()) {
        ImGui::Spacing();
        ImGui::TextDisabled("Choose a genome to see its tracks");
        return;
    }
    const std::string needle = browserLower(s.filter);
    auto matches = [&](const Online::Entry& e) {
        if (needle.empty()) return true;
        return browserLower(e.name + " " + e.description + " " + e.providerId + " " + e.group).find(needle) != std::string::npos;
    };
    bool any = false;
    for (const auto& group : s.groups) {
        std::vector<const Online::Entry*> rows;
        for (const auto& e : s.catalogue)
            if (e.group == group && browserLower(e.assembly) == assembly && matches(e)) rows.push_back(&e);
        if (rows.empty()) continue;
        any = true;
        int shown = 0;
        for (auto* e : rows) shown += openTrackIndex(plot, *e) >= 0;
        const std::string label = group + (shown ? "  (" + std::to_string(shown) + " open)" : "") + "###group_" + group;
        if (!needle.empty()) ImGui::SetNextItemOpen(true, ImGuiCond_Always);
        if (Themes::UI::collapsingHeader(label.c_str())) {
            ImGui::Indent(ImGui::GetStyle().IndentSpacing * 0.5f);
            for (auto* e : rows) trackRow(plot, s, *e, pending, redraw);
            ImGui::Unindent(ImGui::GetStyle().IndentSpacing * 0.5f);
        }
    }
    if (!any && !needle.empty()) {
        ImGui::TextDisabled("No listed %s tracks match; search UCSC below", assembly.c_str());
        // Offer the filter as the search, so searching UCSC is one click
        if (std::strcmp(s.searchedFilter.c_str(), s.filter) != 0) {
            std::snprintf(s.search, sizeof(s.search), "%s", s.filter);
            s.searchedFilter = s.filter;
        }
    } else if (!any) {
        ImGui::TextDisabled("No tracks are listed for %s; search UCSC below", assembly.c_str());
    }
#ifndef __EMSCRIPTEN__
    if (!needle.empty()) ImGui::SetNextItemOpen(true, ImGuiCond_Always);
    if (Themes::UI::collapsingHeader("More UCSC tracks###group_more")) {
        ImGui::Indent(ImGui::GetStyle().IndentSpacing * 0.5f);
        const bool searching = s.searchTask.valid() && s.searchTask.wait_for(std::chrono::seconds(0)) != std::future_status::ready;
        ImGui::SetNextItemWidth(ImGui::GetFontSize() * 16.f);
        const bool enter = ImGui::InputTextWithHint("##ucsc_search", "e.g. methylation, GTEx, ENCODE", s.search, sizeof(s.search),
                                                    ImGuiInputTextFlags_EnterReturnsTrue);
        ImGui::SameLine();
        const bool tooSoon = std::chrono::steady_clock::now() - s.lastRequest < std::chrono::seconds(1);
        ImGui::BeginDisabled(searching || tooSoon || std::strlen(s.search) < 2);
        if (ImGui::Button("Search UCSC") || (enter && !searching && !tooSoon && std::strlen(s.search) >= 2)) startSearch(s, assembly);
        ImGui::EndDisabled();
        if (searching) {
            ImGui::SameLine();
            ImGui::TextDisabled("Searching…");
        }
        if (!s.searchError.empty()) ImGui::TextDisabled("%s", s.searchError.c_str());
        if (!s.results.empty() && s.searchedAssembly == assembly) {
            ImGui::TextDisabled("%d matches for \"%s\"", (int)s.results.size(), s.searchedQuery.c_str());
            ImGui::BeginChild("##ucsc_results", ImVec2(0, std::min((float)s.results.size(), 10.f) * ImGui::GetFrameHeightWithSpacing()),
                              ImGuiChildFlags_None);
            for (const auto& e : s.results) trackRow(plot, s, e, pending, redraw);
            ImGui::EndChild();
        }
        ImGui::Unindent(ImGui::GetStyle().IndentSpacing * 0.5f);
    }
#endif
}

} // namespace Menu
