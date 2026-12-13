// Shared online picker. Discovery and reading are separate from the ImGui layout.
#include "online/online_catalogue.h"
#include "online/online_files.h"
#include "online/downloads.h"
#include <atomic>
#include <chrono>
#include <cstring>
#include <future>
#include <map>
#include "ui_style.h"

namespace Menu {
namespace {
bool onlineFileDialogOpen = false;
// In-window reference chooser, shown when GW starts without a reference (imgui_genome_menu.cpp)
bool genomeSelectorOpen = false;
std::string genomeSelectorSession;  // previous session offered by the chooser, when one exists
constexpr const char* genomeCatalogueURL = "https://s3.amazonaws.com/igv.org.genomes/genomes.json";
const char* onlineCategories[] = {"reference", "alignment", "track", "variant"};

struct OnlineDialogState {
    std::vector<Online::Entry> entries, recent;
    Online::Entry selected;
    char search[256]{}, url[2048]{}, index[2048]{}, gzi[2048]{}, assembly[81]{};
    std::string status, error, persistencePath, catalogueError;
    int category = 0, list = 0;
    bool discovering=false;
    std::string lastReference, discoveryError, discoveryInfo, discoveryKind, discoveryAssembly, discoveryKey, discoveryQuery, ucscQuery;
    Online::Entry inspecting, pendingInspection;
    std::map<std::string,std::vector<Online::Entry>> searchCache;
    std::map<std::string,Online::Entry> detailCache;
    std::chrono::steady_clock::time_point lastApiRequest{};
    bool downloading=false;
    bool busy = false, asTrack = true, asTable = false, checkAssembly = true;
    bool cancelled = false;
#ifndef __EMSCRIPTEN__
    std::future<std::vector<Online::Entry>> task, catalogueTask;
    std::future<std::string> discoveryTask;
    std::shared_ptr<std::atomic<bool>> catalogueStop;
    std::shared_ptr<Online::DownloadProgress> progress;
#endif
};
OnlineDialogState& onlineState() { static OnlineDialogState state; return state; }
void onlineCopy(char* dest, size_t size, const std::string& text) {
    std::snprintf(dest, size, "%s", text.c_str());
}
void onlineSelect(OnlineDialogState& s, const Online::Entry& entry) {
    s.selected = entry;
    onlineCopy(s.url, sizeof(s.url), entry.url);
    onlineCopy(s.index, sizeof(s.index), entry.indexURL);
    onlineCopy(s.gzi, sizeof(s.gzi), entry.compressedIndexURL);
    s.error.clear();
}
void onlineRemember(Manager::GwPlot* plot, OnlineDialogState& s) {
    s.recent.erase(std::remove_if(s.recent.begin(), s.recent.end(),
        [&](const auto& entry) { return entry.url == s.selected.url; }), s.recent.end());
    s.recent.insert(s.recent.begin(), s.selected);
    if (s.recent.size() > 12) s.recent.resize(12);
    auto& saved = plot->opts.myIni["online-recent"];
    saved.clear();
    for (size_t i = 0; i < s.recent.size(); ++i)
        saved[std::to_string(i)] = Online::encodeEntry(s.recent[i]);
    plot->opts.saveSettings();
}
void onlineCancel(OnlineDialogState& s) {
    s.cancelled = true;
#ifndef __EMSCRIPTEN__
    if(s.progress)s.progress->cancelled=true;
#endif
    s.status = "Cancelling…";
#ifdef __EMSCRIPTEN__
    EM_ASM({ if(Module.gwOnlineCancel) Module.gwOnlineCancel(); });
#endif
    // Native preflight owns separate file handles; discard its result when it finishes.
}
#ifdef __EMSCRIPTEN__
std::string onlineBrowserResult(int catalogue) {
    char* result = reinterpret_cast<char*>(EM_ASM_PTR({
        var key=$0===2?'gwDiscoveryResult':($0?'gwCatalogueResult':'gwOnlineResult');
        if(!Module[key]) return 0;
        var text=Module[key];Module[key]=null;
        var ptr=_malloc(lengthBytesUTF8(text)+1);
        stringToUTF8(text,ptr,lengthBytesUTF8(text)+1);return ptr;
    }, catalogue));
    if (!result) return {};
    std::string text(result); free(result); return text;
}
#endif
void onlineUnavailable(OnlineDialogState& s, Online::Entry entry) {
    entry.format="unavailable";
    if(entry.description.find("individual data track")==std::string::npos)entry.description+=" — Track group or unavailable table; select an individual data track.";
    s.detailCache[entry.id]=entry;
    for(auto& old:s.entries)if(old.id==entry.id)old=entry;
    if(s.selected.id==entry.id)onlineSelect(s,entry);
}
bool onlineNeedsResolution(const Online::Entry& entry){return entry.provider=="ucsc"&&entry.format.empty();}
void onlineBeginDiscovery(OnlineDialogState& s,const std::string& url,const std::string& kind){
    s.discovering=true;s.discoveryKind=kind;s.discoveryError.clear();
    if(kind!="size")s.lastApiRequest=std::chrono::steady_clock::now();
#ifdef __EMSCRIPTEN__
    EM_ASM({
        if($1){if(Module.gwOnlineFileSize)Module.gwOnlineFileSize(UTF8ToString($0));}
        else if(Module.gwDiscoverOnline)Module.gwDiscoverOnline(UTF8ToString($0));
    },url.c_str(),kind=="size");
#else
    s.discoveryTask=std::async(std::launch::async,[url,kind]{
        if(kind=="size")return std::to_string(Online::fetchFileSize(url));
        return Online::fetchCatalogue(url,std::make_shared<std::atomic<bool>>(false));
    });
#endif
}
void onlineInspect(OnlineDialogState& s,const Online::Entry& entry){
    if(!onlineNeedsResolution(entry)&&(Online::regionalFile(entry)||entry.sizeBytes>=0))return;
    auto key=onlineNeedsResolution(entry)?entry.id:entry.url;
    auto cached=s.detailCache.find(key);
    if(cached!=s.detailCache.end()){s.pendingInspection={};if(cached->second.format=="unavailable")onlineUnavailable(s,cached->second);else if(s.selected.id==entry.id)onlineSelect(s,cached->second);return;}
    if(s.discovering||(onlineNeedsResolution(entry)&&std::chrono::steady_clock::now()-s.lastApiRequest<std::chrono::seconds(1))){
        s.pendingInspection=entry;return;
    }
    s.pendingInspection={};s.inspecting=entry;s.discoveryKey=key;
    onlineBeginDiscovery(s,entry.url,onlineNeedsResolution(entry)?"resolve":"size");
}
void onlinePollDiscovery(OnlineDialogState& s){
    if(s.discovering){
        try{
            std::string text;
#ifdef __EMSCRIPTEN__
            text=onlineBrowserResult(2);
#else
            if(s.discoveryTask.valid()&&s.discoveryTask.wait_for(std::chrono::seconds(0))==std::future_status::ready){text=s.discoveryTask.get();if(text.empty())throw std::runtime_error("Empty metadata response");}
#endif
            if(!text.empty()){
                s.discovering=false;
                if(text.rfind("error:",0)==0)throw std::runtime_error(text.substr(6));
                {
                    auto entry=s.inspecting;
                    if(s.discoveryKind=="resolve"){
                        entry=Online::resolveUcscTrack(text,entry);
                        if(entry.format=="unavailable"){
                            onlineUnavailable(s,entry);
                            return;
                        }
                    }
                    else entry.sizeBytes=std::stoll(text);
                    if(s.detailCache.size()>=128)s.detailCache.erase(s.detailCache.begin());
                    s.detailCache[s.discoveryKey]=entry;
                    for(auto& old:s.entries)if(old.id==entry.id)old=entry;
                    if(s.selected.id==entry.id){
                        if(s.discoveryKind=="resolve")onlineSelect(s,entry);
                        else s.selected.sizeBytes=entry.sizeBytes;
                    }
                }
            }
        }catch(const std::runtime_error& error){s.discovering=false;s.discoveryError=error.what();
            if(s.discoveryKind=="resolve" && (s.discoveryError.find("HTTP 400")!=std::string::npos || s.discoveryError.find("HTTP 404")!=std::string::npos)) {
                onlineUnavailable(s,s.inspecting);s.discoveryError.clear();
            }
            if(s.discoveryKind=="search"&&s.discoveryError.find("2 MiB")!=std::string::npos)s.discoveryError+=" Try a more specific UCSC search.";}
        catch(...){s.discovering=false;s.discoveryError="Could not inspect online track metadata";}
    }
    if(!s.discovering&&!s.pendingInspection.id.empty()&&onlineFileDialogOpen){auto entry=s.pendingInspection;if(s.selected.id==entry.id)onlineInspect(s,entry);else s.pendingInspection={};}
}
void onlinePoll(Manager::GwPlot* plot, OnlineDialogState& s, bool& redraw) {
    onlinePollDiscovery(s);
    if (!s.busy) return;
#ifdef __EMSCRIPTEN__
    auto text = onlineBrowserResult(false);
    if (text.empty()) return;
    s.busy = false;
    if (s.cancelled) { s.status = "Cancelled"; return; }
    if (text.rfind("error:", 0) == 0) { s.error = text.substr(6); s.status.clear(); return; }
    if (text.rfind("downloaded:",0)==0 || text.rfind("saved:",0)==0) {
        try {
            auto entries=Online::parseCatalogue(text.substr(text.rfind("saved:",0)==0?6:11),true);
            for(const auto& e:entries)if(e.category=="reference")plot->opts.myIni["genomes"][!e.assembly.empty()?e.assembly:(e.name.empty()?Online::resourceName(e.url):e.name)]=e.url;
            plot->opts.saveSettings();
        }catch(const std::runtime_error& error){s.error=error.what();}
        onlineRemember(plot,s);s.status=text.rfind("saved:",0)==0?"Downloaded table dump (not a drawable track)":"Downloaded and opened";redraw=true;
    }
    if (text == "opened") { onlineRemember(plot, s); s.status = "Opened"; redraw = true; }
#else
    if (!s.task.valid() || s.task.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    s.busy = false;
    try {
        auto entries = s.task.get();
        if (s.cancelled) { s.status = "Cancelled"; return; }
        if(!entries.empty()&&entries.front().format=="ucsc-raw"){onlineRemember(plot,s);s.status="Downloaded table dump (not a drawable track)";return;}
        Online::openGroup(plot, entries, s.asTrack, s.checkAssembly, true, s.asTable);
        if(s.downloading) {
            for(const auto& e:entries)if(e.category=="reference")plot->opts.myIni["genomes"][!e.assembly.empty()?e.assembly:(e.name.empty()?Online::resourceName(e.url):e.name)]=e.url;
            plot->opts.saveSettings();
        }
        onlineRemember(plot, s); s.status = s.downloading ? "Downloaded and opened" : "Opened"; redraw = true;
    } catch (const std::runtime_error& error) { s.error = error.what(); s.status.clear(); }
    catch (...) { s.error = "Could not open the online file"; s.status.clear(); }
#endif
}
void onlineStart(Manager::GwPlot* plot, OnlineDialogState& s, bool download) {
    auto entry = s.selected;
    if (entry.url != s.url) {
        entry = {}; entry.id = s.url; entry.name = Online::resourceName(s.url);
        entry.category = onlineCategories[s.category];
    }
    entry.url = s.url; entry.indexURL = s.index; entry.compressedIndexURL = s.gzi;
    if (!Online::httpURL(entry.url)) { s.error = "Enter an HTTP(S) file URL"; return; }
    try {
        auto resources = std::vector<Online::Entry>{entry};
        s.downloading=download;
        s.selected = entry; s.busy = true; s.cancelled = false; s.error.clear();
        s.status = download ? "Downloading data and indexes…" : "Checking header and index…";
#ifdef __EMSCRIPTEN__
        auto encoded = Online::encodeCatalogue(resources);
        EM_ASM({
            if($4 && Module.gwDownloadOnline) {Module.gwDownloadOnline(UTF8ToString($0),!!$1,!!$2,!!$3,UTF8ToString($5));return;}
            if(Module.gwOpenOnline) Module.gwOpenOnline(UTF8ToString($0),!!$1,!!$2,!!$3);
        }, encoded.c_str(), s.asTrack, s.checkAssembly, s.asTable, download, Online::downloadDirectory(plot->opts.ini_path).c_str());
#else
        auto reference = Online::contigsFor(plot, false), alignments = Online::contigsFor(plot, true);
        bool check = s.checkAssembly;
        s.progress=std::make_shared<Online::DownloadProgress>();
        auto progress=s.progress;auto directory=Online::downloadDirectory(plot->opts.ini_path);
        s.task = std::async(std::launch::async, [resources, reference, alignments, check, download, directory, progress]() mutable {
            if(download)for(auto& resource:resources)resource=Online::download(resource,directory,progress);
            if(!resources.empty()&&resources.front().format=="ucsc-raw")return resources;
            return Online::validateGroup(resources, reference, alignments, check);
        });
#endif
    } catch (const std::runtime_error& error) { s.busy = false; s.error = error.what(); }
    catch (...) { s.busy = false; s.error = "Could not prepare the online file"; }
}
}

// The kind of file a URL names, as an index into onlineCategories
static int onlineCategoryFor(const std::string& url) {
    std::string name = Online::resourceName(url);
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
    auto ends = [&](const char* ext) { const std::string e = ext; return name.size() > e.size() && name.compare(name.size() - e.size(), e.size(), e) == 0; };
    for (const char* gz : {".gz", ".bgz"}) if (ends(gz)) { name.erase(name.size() - std::strlen(gz)); break; }
    if (ends(".fa") || ends(".fasta") || ends(".fna") || ends(".fas")) return 0;
    if (ends(".bam") || ends(".cram")) return 1;
    if (ends(".vcf") || ends(".bcf")) return 3;
    return 2;
}

// Open > Online file: a file at a web address GW doesn't list. Genomes are chosen from the
// Genome menu and annotation tracks from the Tracks window.
static void drawImGuiOnlineFileDialog(Manager::GwPlot* plot, bool& redraw) {
    auto& s = onlineState();
    onlinePoll(plot, s, redraw);
    if (!onlineFileDialogOpen) return;
    if (s.persistencePath != plot->opts.ini_path) {
        s.persistencePath = plot->opts.ini_path; s.recent.clear();
        if (plot->opts.myIni.has("online-recent"))
            for (const auto& item : plot->opts.myIni["online-recent"]) try {
                auto entries = Online::parseCatalogue(item.second);
                s.recent.insert(s.recent.end(), entries.begin(), entries.end());
            } catch (...) {}
    }
    auto display = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowSize(ImVec2(std::min(640.f, display.x-16), std::min(380.f, display.y-16)), ImGuiCond_FirstUseEver);
    if (!Themes::UI::begin("Online file", &onlineFileDialogOpen, ImGuiWindowFlags_NoCollapse)) { ImGui::End(); return; }
    if (closeOnEscape(&onlineFileDialogOpen) && s.busy) onlineCancel(s);

    // Keep actions at the bottom; the body scrolls when the window is small.
    float footer = ImGui::GetFrameHeightWithSpacing() + ((s.selected.format=="ucsc-table"||s.selected.format=="ucsc-raw"||s.selected.format=="unavailable")?2*ImGui::GetTextLineHeightWithSpacing():0) + ((s.busy&&s.downloading)?ImGui::GetFrameHeightWithSpacing():0) + ((!s.error.empty() || !s.discoveryError.empty() || !s.status.empty()) ? 2 * ImGui::GetTextLineHeightWithSpacing() : 0);
    ImGui::BeginChild("##online_body", ImVec2(0, -footer), false);
    ImGui::BeginDisabled(s.busy);
    ImGui::TextDisabled("Open a file from a web address. Genome annotation tracks are listed in");
    ImGui::SameLine(0, ImGui::CalcTextSize(" ").x);
    if (ImGui::SmallButton("Tracks")) plot->trackManagerOpen = true;
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Open the Tracks window");
    ImGui::Spacing();
    static const char* kinds[] = {"Reference genome", "Alignment file", "Annotation track", "Variant file"};
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::InputTextWithHint("##online_url", "https://… .bam .cram .vcf.gz .bcf .bed.gz .bb .bw .fa", s.url, sizeof(s.url))) {
        s.selected = {};s.pendingInspection={};
        s.index[0] = s.gzi[0] = 0; // A pasted URL discovers its own companions.
        s.category = onlineCategoryFor(s.url);
    }
    if(ImGui::IsItemDeactivatedAfterEdit()&&Online::httpURL(s.url)){
        Online::Entry pasted;pasted.id=s.url;pasted.url=s.url;pasted.name=Online::resourceName(s.url);pasted.category=onlineCategories[s.category];
        s.selected=pasted;onlineInspect(s,pasted);
    }
    if (Online::httpURL(s.url)) {
        ImGui::AlignTextToFramePadding();
        ImGui::TextDisabled("Opens as: %s", kinds[s.category]);
        if (s.category == 3) {
            ImGui::SameLine();
            ImGui::Checkbox("Variant browser", &s.asTable); ImGui::SameLine();
            ImGui::Checkbox("Annotation track", &s.asTrack);
        }
    }
    if (!s.recent.empty()) {
        Themes::UI::sectionHeading("Recent");
        ImGui::BeginChild("##online_recent", ImVec2(0, std::max(ImGui::GetFrameHeight() * 2.f,
                          ImGui::GetContentRegionAvail().y - ImGui::GetFrameHeightWithSpacing() * 1.5f)), ImGuiChildFlags_None);
        for (const auto& entry : s.recent) {
            ImGui::PushID(entry.id.c_str());
            if (ImGui::Selectable(entry.name.c_str(), s.selected.id == entry.id)) {
                onlineSelect(s, entry);
                s.discoveryError.clear();
                for (int c = 0; c < 4; ++c) if (entry.category == onlineCategories[c]) s.category = c;
                onlineInspect(s, entry);
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) ImGui::SetTooltip("%s", entry.url.c_str());
            ImGui::PopID();
        }
        ImGui::EndChild();
    }
    if (Themes::UI::collapsingHeader("Configure paths")) {
        ImGui::SetNextItemWidth(-100);
        ImGui::InputTextWithHint("Index URL", "Automatic (.fai, .bai, .csi, .tbi)", s.index, sizeof(s.index));
        if (s.category == 0) {
            ImGui::SetNextItemWidth(-100);
            ImGui::InputTextWithHint("GZI URL", "Automatic for BGZF FASTA", s.gzi, sizeof(s.gzi));
        }
        if(s.category!=0)ImGui::Checkbox("Check reference assembly", &s.checkAssembly);
    }
    ImGui::EndDisabled();
    ImGui::EndChild();
    if (!s.error.empty() || !s.discoveryError.empty() || !s.status.empty()) {
    ImGui::BeginChild("##online_status", ImVec2(0, 2 * ImGui::GetTextLineHeightWithSpacing()), false);
    if (!s.error.empty()) ImGui::TextWrapped("%s", s.error.c_str());
    else if(!s.discoveryError.empty())ImGui::TextWrapped("%s",s.discoveryError.c_str());
    else if (!s.status.empty()) ImGui::TextUnformatted(s.status.c_str());
    ImGui::EndChild();
    }
    if(!s.busy&&s.selected.format=="ucsc-table")ImGui::TextDisabled("Database track: use Download to create a local BED file.");
    if(!s.busy&&s.selected.format=="ucsc-raw")ImGui::TextDisabled("Download available as a table dump; this schema cannot be drawn.");
    if(!s.busy&&s.selected.format=="unavailable")ImGui::TextWrapped("%s",s.selected.description.c_str());
    if(s.busy&&s.downloading) {
        long long received=0,total=0;
#ifdef __EMSCRIPTEN__
        received=static_cast<long long>(EM_ASM_DOUBLE({return Module.gwDownloadReceived||0;}));
        total=static_cast<long long>(EM_ASM_DOUBLE({return Module.gwDownloadTotal||0;}));
#else
        if(s.progress){received=s.progress->received;total=s.progress->total;}
#endif
        auto label=Online::fileSizeLabel(received)+(total>0?" / "+Online::fileSizeLabel(total):" downloaded");
        ImGui::ProgressBar(total>0?float(double(received)/double(total)):-float(ImGui::GetTime()),ImVec2(-1,0),label.c_str());
    }
    ImGui::BeginDisabled(s.busy || !Online::httpURL(s.url) || s.selected.format=="unavailable" || onlineNeedsResolution(s.selected) || (s.category == 3 && !s.asTrack && !s.asTable));
    ImGui::BeginDisabled(s.selected.format=="ucsc-table"||s.selected.format=="ucsc-raw");
    if (ImGui::Button("Open", ImVec2(110, 0))) onlineStart(plot, s, false);
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Download", ImVec2(110, 0))) onlineStart(plot, s, true);
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Close")) {
        if (s.busy) onlineCancel(s);
        onlineFileDialogOpen = false;
    }
    ImGui::End();
    if (!onlineFileDialogOpen && s.busy && !s.cancelled) onlineCancel(s);
}

// Bottom-left shortcuts to the reference genomes, shown until a reference is open.
static void drawImGuiOnlineGenomesButton(Manager::GwPlot* plot) {
    if (!plot->reference.empty() || plot->remoteCommand || !plot->startupHints || onlineFileDialogOpen || genomeSelectorOpen) return;
    float pad = plot->gap / plot->monitorScale;
    ImGui::SetNextWindowPos(ImVec2(pad, ImGui::GetIO().DisplaySize.y - pad - plot->commandBarSpace / plot->monitorScale), ImGuiCond_Always, ImVec2(0.f, 1.f));
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration
                            | ImGuiWindowFlags_NoBackground
                            | ImGuiWindowFlags_AlwaysAutoResize
                            | ImGuiWindowFlags_NoMove
                            | ImGuiWindowFlags_NoSavedSettings
                            | ImGuiWindowFlags_NoFocusOnAppearing
                            | ImGuiWindowFlags_NoNav;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    ImGui::Begin("##OnlineGenomesButton", nullptr, flags);
    if (ImGui::Button("Select genome")) genomeSelectorOpen = true;
    ImGui::End();
    ImGui::PopStyleVar();
}
}
