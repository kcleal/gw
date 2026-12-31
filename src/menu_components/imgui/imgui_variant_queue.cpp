// imgui_variant_queue.cpp
// Working through a variant file in the order of the Variants table. Included after
// imgui_label_table.cpp, which works out that order (updateVariantOrder).

#include <algorithm>
#include <chrono>
#include <sstream>
#include <string>
#include <vector>

#include "menu.h"
#include "plot_commands.h"
#include "plot_manager.h"
#include "undo.h"
#include "utils.h"

#include "imgui.h"
#include "ui_style.h"

namespace Menu {

namespace {

enum class Found { Variant, Reading, Nothing };
constexpr int unlabelledMove = 2;  // the kind of a move that is not a step of -1 or 1

struct QueueMove {
    int kind{0};               // 0: none
    unsigned long serial{0};   // the track, and what was shown when the move was asked for
    int from{-1};
    bool tiled{false};
    std::string filter, expr;
    std::pair<int, bool> sort;
    size_t looked{0};          // rows already looked at, in a list that is still growing
    unsigned long edits{0};
};
QueueMove waiting;             // for more of the file to be read

std::string queueMessage;
double queueMessageUntil = 0;
unsigned long lastShownSerial = 0;  // the tile the queue last went to
int lastShownTile = -1;

HGW::GwVariantTrack* currentTrack(Manager::GwPlot* plot) {
    if (plot->variantTracks.empty()) return nullptr;
    if (plot->variantFileSelection < 0 || plot->variantFileSelection >= (int)plot->variantTracks.size())
        plot->variantFileSelection = 0;
    return &plot->variantTracks[plot->variantFileSelection];
}

// The variant a move starts from. 'inclusive': it is not open yet, so it can be the one to go to
int startOf(Manager::GwPlot* plot, const HGW::GwVariantTrack& vt, bool& inclusive) {
    if (plot->mode != Manager::Show::TILED && plot->liveVariantIndex >= 0) {
        inclusive = false;
        return plot->liveVariantIndex;
    }
    const int at = vt.blockStart + std::max(0, plot->mouseOverTileIndex);
    inclusive = plot->mode != Manager::Show::TILED || lastShownSerial != vt.serial || lastShownTile != at;
    return at;
}

// Where a variant is in the list, or would be if the filters let it through
size_t placeInOrder(const HGW::GwVariantTrack& vt, const VariantOrder& order, int variant) {
    const auto& rows = *order.rows;
    // A variant that is not read yet comes after those that are
    if (order.sort != SortFile && variant >= (int)vt.multiLabels.size()) return rows.size();
    return (size_t)(std::lower_bound(rows.begin(), rows.end(), variant, [&](int x, int y) {
        return variantBefore(vt.multiLabels, x, y, order.sort, order.descending);
    }) - rows.begin());
}

Found findStep(const HGW::GwVariantTrack& vt, const VariantOrder& order, int from, bool inclusive, int delta, int& target) {
    const auto& rows = *order.rows;
    const size_t at = placeInOrder(vt, order, from);
    const bool listed = at < rows.size() && rows[at] == from;
    const long i = delta > 0 || (inclusive && listed) ? (long)at + (listed && !inclusive ? 1 : 0) : (long)at - 1;
    target = i >= 0 && i < (long)rows.size() ? rows[(size_t)i] : -1;
    // In the order of the file, a variant that is still to be read or checked may come first
    if (delta < 0) return order.sort == SortFile && from > order.decided ? Found::Reading
                        : target < 0 ? Found::Nothing : Found::Variant;
    if (target < 0) return order.complete ? Found::Nothing : Found::Reading;
    return order.sort == SortFile && target > order.decided ? Found::Reading : Found::Variant;
}

Found findUnlabelled(const HGW::GwVariantTrack& vt, const VariantOrder& order, int from, bool inclusive, size_t& looked,
                     int& target, bool& wrapped) {
    const auto& rows = *order.rows;
    const bool fileOrder = order.sort == SortFile;
    const size_t at = placeInOrder(vt, order, from);
    const size_t begin = at + (at < rows.size() && rows[at] == from && !inclusive ? 1 : 0);
    auto unlabelled = [&](size_t i) { return !labelledByHand(vt.multiLabels[(size_t)rows[i]]); };
    wrapped = false;
    target = -1;
    // While the list grows at its end, rows that were labelled are not looked at again
    for (size_t i = fileOrder && !order.complete ? std::max(begin, looked) : begin; i < rows.size(); ++i) {
        if (!unlabelled(i)) continue;
        looked = i;
        target = rows[i];
        return fileOrder && target > order.decided ? Found::Reading : Found::Variant;
    }
    looked = rows.size();
    // Then once from the top; in the order of the file, not before the rest of it has been read
    if (fileOrder && !order.complete) return Found::Reading;
    for (size_t i = 0; i < begin && i < rows.size(); ++i) {
        if (rows[i] == from || !unlabelled(i)) continue;
        target = rows[i];
        wrapped = true;
        return Found::Variant;
    }
    return order.complete ? Found::Nothing : Found::Reading;
}

bool show(Manager::GwPlot* plot, HGW::GwVariantTrack& vt, int target) {
    bool shown = true;
    if (plot->mode == Manager::Show::TILED) {
        const int perPage = std::max(1, plot->opts.number.x * plot->opts.number.y);
        vt.blockStart = (target / perPage) * perPage;
        plot->mouseOverTileIndex = target - vt.blockStart;
        lastShownSerial = vt.serial;
        lastShownTile = target;
        // The table marks this tile, also when it was the selected one already
        pendingRowTrack = vt.path;
        pendingRow = target;
        plot->redraw = true;
        plot->processed = false;
    } else {
        shown = plot->openVariantInAlignmentView(target);
    }
    if (plot->undo) plot->undo->absorb();  // browsing variants is not an edit
    return shown;
}

void say(Manager::GwPlot* plot, const std::string& text) {
    queueMessage = text;
    if (!ImGui::GetCurrentContext()) return;
    queueMessageUntil = ImGui::GetTime() + 3.0;
    plot->requestUiWake(ImGui::GetTime());
}

std::string nothingFound(const HGW::GwVariantTrack& vt, const VariantOrder& order, int kind, int from) {
    const char* list = order.filtered ? " in the filtered list" : "";
    if (order.rows->empty()) return order.filtered ? "No variants pass the filter" : "No variants";
    if (kind != unlabelledMove) return std::string(kind > 0 ? "No more variants" : "No variants before this one") + list;
    const int n = (int)order.rows->size();
    const size_t at = placeInOrder(vt, order, from);
    if (at < order.rows->size() && (*order.rows)[at] == from && !labelledByHand(vt.multiLabels[(size_t)from]))
        return std::string("Only this variant is left to label") + list;
    return "All done: " + Utils::formatNum(n) + " of " + Utils::formatNum(n) + " labelled" + list;
}

// Makes the move, or keeps it for the next frame when more of the file has to be read first
bool attempt(Manager::GwPlot* plot, HGW::GwVariantTrack& vt, QueueMove move) {
    waiting = QueueMove();
    bool inclusive = false;
    const int from = startOf(plot, vt, inclusive);
    const bool inUi = ImGui::GetCurrentContext() != nullptr;
    const auto t0 = std::chrono::steady_clock::now();
    while (true) {
        const VariantOrder& order = updateVariantOrder(plot, vt);
        if (move.edits != Utils::labelEdits) {
            move.edits = Utils::labelEdits;
            move.looked = 0;
        }
        int target = -1;
        bool wrapped = false;
        const Found found = move.kind == unlabelledMove ? findUnlabelled(vt, order, from, inclusive, move.looked, target, wrapped)
                                                        : findStep(vt, order, from, inclusive, move.kind, target);
        if (found == Found::Variant) {
            queueMessage.clear();
            queueMessageUntil = 0;
            if (!show(plot, vt, target)) {
                say(plot, "This variant can not be opened in the alignment view");
                return false;
            }
            if (wrapped) say(plot, "Back at the top of the list");
            return true;
        }
        if (found == Found::Nothing) {
            say(plot, nothingFound(vt, order, move.kind, from));
            return false;
        }
        // With a filter, updateVariantOrder reads the file itself, a slice a frame
        const double spent = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!inUi || (!order.filtered && spent < 8.0)) {
            readVariants(vt, 8.0);
            continue;
        }
        // A sorted list is not worth reading the whole file for, when what was read just now does not
        // follow: 'last position first' never has more to come
        if (move.kind != unlabelledMove && !order.filtered && order.sort != SortFile) {
            say(plot, move.kind > 0 ? "No more variants in the part of the file read so far" : "No variants before this one");
            return false;
        }
        move.serial = vt.serial;
        move.from = from;
        move.tiled = plot->mode == Manager::Show::TILED;
        move.filter = filterCommittedByTrack[vt.path];
        move.expr = exprFilterByTrack[vt.path];
        move.sort = sortByTrack[vt.path];
        waiting = move;
        say(plot, "Reading the file... " + Utils::formatNum((int)vt.multiLabels.size()) + " variants");
        return false;
    }
}

bool startMove(Manager::GwPlot* plot, int kind) {
    HGW::GwVariantTrack* vt = currentTrack(plot);
    if (!vt) return false;
    plot->currentVarTrack = vt;
    QueueMove move;
    move.kind = kind;
    return attempt(plot, *vt, move);
}

// A line of text over the plot, above the label chip
void drawQueueMessage(Manager::GwPlot* plot) {
    if (queueMessage.empty() || ImGui::GetTime() >= queueMessageUntil) return;
    const float scale = std::max(1.f, plot->monitorScale);
    const float plotRight = plot->drawingWidth() / scale;
    const float bottom = (plot->fb_height - plot->sliderSpace) / scale;
    const ImVec2 pad(12, 5);
    const float wrap = std::max(80.0f, plotRight - 16 - pad.x * 2);
    const ImVec2 text = ImGui::CalcTextSize(queueMessage.c_str(), nullptr, false, wrap);
    const ImVec2 size(text.x + pad.x * 2, text.y + pad.y * 2);
    ImGui::SetNextWindowPos(ImVec2((plotRight - size.x) * 0.5f, bottom - size.y - 8), ImGuiCond_Always);
    ImGui::SetNextWindowSize(size, ImGuiCond_Always);
    ImGui::SetNextWindowBgAlpha(1.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, pad);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowMinSize, ImVec2(1, 1));
    ImGui::Begin("##variant_queue_message", nullptr, (overlayFlags & ~ImGuiWindowFlags_NoBackground) | ImGuiWindowFlags_NoInputs);
    ImGui::PushTextWrapPos(pad.x + wrap);
    ImGui::TextUnformatted(queueMessage.c_str());
    ImGui::PopTextWrapPos();
    ImGui::End();
    ImGui::PopStyleVar(2);
    plot->requestUiWake(queueMessageUntil);  // to take it away
}

}  // namespace

bool variantOrderSet(Manager::GwPlot* plot) {
    HGW::GwVariantTrack* vt = currentTrack(plot);
    if (!vt) return false;
    auto set = [&](const std::unordered_map<std::string, std::string>& texts) {
        auto it = texts.find(vt->path);
        return it != texts.end() && it->second.find_first_not_of(" \t") != std::string::npos;
    };
    auto sort = sortByTrack.find(vt->path);
    return set(filterCommittedByTrack) || (vt->type == HGW::TrackType::VCF && set(exprFilterByTrack)) ||
           (sort != sortByTrack.end() && sort->second.first != SortFile);
}

VariantNeighbours variantNeighbours(Manager::GwPlot* plot) {
    VariantNeighbours n;
    HGW::GwVariantTrack* vt = currentTrack(plot);
    if (!vt) return n;
    const VariantOrder& order = updateVariantOrder(plot, *vt);
    bool inclusive = false;
    const int from = startOf(plot, *vt, inclusive);
    int target = -1;
    n.filtered = order.filtered;
    n.previous = findStep(*vt, order, from, inclusive, -1, target) != Found::Nothing;
    n.next = findStep(*vt, order, from, inclusive, 1, target) != Found::Nothing;
    return n;
}

bool stepInVariantOrder(Manager::GwPlot* plot, int delta) { return startMove(plot, delta > 0 ? 1 : -1); }

bool goToNextUnlabelled(Manager::GwPlot* plot) { return startMove(plot, unlabelledMove); }

const std::string& variantQueueMessage() { return queueMessage; }

void pressNextUnlabelled(Manager::GwPlot* plot, bool& redraw) {
    std::string command = "next-unlabelled";
    if (plot->remoteCommand) {
        plot->remoteCommand(command);
        return;
    }
    std::ostringstream shown;  // as a message over the plot
    Commands::run_command_map(plot, command, shown);
    redraw = true;
}

VariantProgress variantProgress(Manager::GwPlot* plot) {
    VariantProgress progress;
    HGW::GwVariantTrack* vt = currentTrack(plot);
    if (!vt) return progress;
    const VariantOrder& order = updateVariantOrder(plot, *vt);
    // Counted again only when a label or the filtered list changes. As more of the file is read, an
    // unfiltered list has only the new variants counted, and a filtered one is counted now and then
    static struct { unsigned long serial, edits; bool filtered, complete; unsigned version; size_t looked, labelled; double at; } tally{};
    const unsigned version = order.filtered ? variantTableFilter(vt->path).version : 0;
    const auto& labels = vt->multiLabels;
    const double now = ImGui::GetCurrentContext() ? ImGui::GetTime() : 0;
    const bool other = tally.serial != vt->serial || tally.edits != Utils::labelEdits || tally.filtered != order.filtered ||
                       now < tally.at;  // another plot's clock
    if (other || (order.filtered && tally.version != version && (order.complete || now - tally.at > 0.5)))
        tally = {vt->serial, Utils::labelEdits, order.filtered, order.complete, version, 0, 0, now};
    if (!order.filtered) {
        for (; tally.looked < labels.size(); ++tally.looked) tally.labelled += labelledByHand(labels[tally.looked]);
    } else if (tally.looked == 0) {
        for (int i : *order.rows) tally.labelled += labelledByHand(labels[(size_t)i]);
        tally.looked = order.rows->size();
    }
    progress.labelled = tally.labelled;
    progress.listed = order.rows->size();
    progress.complete = order.complete;
    return progress;
}

static void drawReviewProgress(Manager::GwPlot* plot, HGW::GwVariantTrack&, bool& redraw) {
    const VariantProgress p = variantProgress(plot);
    const std::string done = Utils::formatNum((int)p.labelled), listed = Utils::formatNum((int)p.listed);
    const bool all = p.complete && p.listed > 0 && p.labelled == p.listed;
    std::string text = !p.complete ? done + " labelled so far"
                     : p.listed == 0 ? "No variants listed"
                     : all ? "All " + listed + " labelled" : done + " of " + listed + " labelled";
    const ImGuiStyle& style = ImGui::GetStyle();
    const float avail = ImGui::GetContentRegionAvail().x;
    auto buttonWidth = [&](const char* label) { return ImGui::CalcTextSize(label).x + style.FramePadding.x * 2; };
    // In a narrow panel the button is shortened first, then the count
    const char* label = "Next unlabelled";
    auto fits = [&]() { return ImGui::CalcTextSize(text.c_str()).x + style.ItemSpacing.x + buttonWidth(label) <= avail; };
    if (!fits()) label = "Next";
    if (!fits()) text = !p.complete ? done + " so far" : done + " / " + listed;
    const float left = ImGui::GetCursorPosX();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted(text.c_str());
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip(p.complete ? "Labelled by hand, of the variants listed"
                                     : "Labelled by hand, of the variants read so far.\nThe total shows once the whole file is read");
    ImGui::SameLine(std::max(left, left + avail - buttonWidth(label)));
    ImGui::PushID("next_unlabelled");
    if (ImGui::Button(label)) pressNextUnlabelled(plot, redraw);
    ImGui::PopID();
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Go to the next variant without a label (N)");
    if (p.complete && p.listed > 0) {
        const float h = 3.0f;
        const ImVec2 a = ImGui::GetCursorScreenPos();
        ImGui::Dummy(ImVec2(avail, h));
        ImDrawList* dl = ImGui::GetWindowDrawList();
        dl->AddRectFilled(a, ImVec2(a.x + avail, a.y + h), ImGui::GetColorU32(ImGuiCol_Border), h * 0.5f);
        // A first label shows, however long the list
        const float w = p.labelled ? std::max(h, avail * (float)((double)p.labelled / (double)p.listed)) : 0;
        if (w > 0) dl->AddRectFilled(a, ImVec2(a.x + w, a.y + h), ImGui::GetColorU32(ImGuiCol_PlotHistogram), h * 0.5f);
    }
}

void updateVariantQueue(Manager::GwPlot* plot, bool& redraw) {
    if (waiting.kind) {
        HGW::GwVariantTrack* vt = currentTrack(plot);
        bool inclusive = false;
        // Dropped when the user has done something else since
        if (!vt || vt->serial != waiting.serial || startOf(plot, *vt, inclusive) != waiting.from ||
            (plot->mode == Manager::Show::TILED) != waiting.tiled || filterCommittedByTrack[vt->path] != waiting.filter ||
            exprFilterByTrack[vt->path] != waiting.expr || sortByTrack[vt->path] != waiting.sort) {
            waiting = QueueMove();
            queueMessage.clear();
        } else if (attempt(plot, *vt, waiting)) {
            redraw = true;
        }
    }
    drawQueueMessage(plot);
}

}  // namespace Menu
