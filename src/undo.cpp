#include "undo.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <functional>
#include <utility>
#include <vector>

#include "imgui.h"
#include "plot_manager.h"

namespace Undo {

    using Manager::GwPlot;

    namespace {

        constexpr size_t MAX_STEPS = 100;
        constexpr size_t MAX_CLOSED_FILES = 8;  // kept open so that they can be reopened
        constexpr double MERGE_SECONDS = 1.0;   // repeated key presses on one setting
        constexpr float WIDGET_DRAG_PX = 10.0f; // touch-friendly: less than this is a click

        // What a change needs before the next frame, in increasing cost
        enum Refresh { REDRAW, RESTACK, RELOAD };

        // ---- plain values -----------------------------------------------------------------------
        // One entry per setting. Detecting, undoing, redoing and labelling all use it.
        struct Field {
            const char* label;
            Refresh refresh;
            double (*get)(const GwPlot&);
            void (*set)(GwPlot&, double);
        };

        #define OPT(label, refresh, member) \
            Field{label, refresh, [](const GwPlot& p) { return (double)p.opts.member; }, \
                  [](GwPlot& p, double v) { p.opts.member = static_cast<decltype(p.opts.member)>(v); }}

        const std::vector<Field>& fields() {
            static const std::vector<Field> table = {
                OPT("y limit", RESTACK, ylim),
                OPT("max template length", RESTACK, max_tlen),
                OPT("template length axis", RELOAD, tlen_yscale),
                OPT("coverage", RELOAD, max_coverage),
                OPT("log2 coverage", REDRAW, log2_cov),
                OPT("alignments", RELOAD, alignments),
                OPT("labels", REDRAW, data_labels),
                OPT("indels", RELOAD, small_indel_threshold),
                OPT("mismatches", RELOAD, snp_threshold),
                OPT("edges", RELOAD, edge_highlights),
                OPT("soft-clips", RELOAD, soft_clip_threshold),
                OPT("modifications", RELOAD, parse_mods),
                OPT("unmodified bases", RELOAD, mods_unmodified),
                OPT("indel length", RELOAD, indel_length),
                OPT("expand tracks", RELOAD, expand_tracks),
                OPT("track height", REDRAW, tab_track_height),
                OPT("junction reads", RELOAD, min_junction_reads),
                OPT("grid", RELOAD, number.x),
                OPT("grid", RELOAD, number.y),
                OPT("translation", RELOAD, show_translation),
                OPT("translation frame", REDRAW, translation_frame),
                OPT("translation strand", REDRAW, translation_strand),
                OPT("strand", REDRAW, forward_strand),
                OPT("centre line", REDRAW, centre_line),
                OPT("sync regions", REDRAW, sync_regions),
                Field{"max view", RELOAD,
                      [](const GwPlot& p) { return (double)p.opts.max_view; },
                      [](GwPlot& p, double v) {
                          p.opts.max_view = (int)v;
                          p.opts.myIni["view_thresholds"]["max_view"] = std::to_string((int)v);
                      }},
                Field{"colour by", REDRAW,  // a tag is two characters
                      [](const GwPlot& p) {
                          const std::string& t = p.opts.colour_by_tag;
                          return t.size() == 2 ? (double)(((unsigned char)t[0] << 8) | (unsigned char)t[1]) : 0.0;
                      },
                      [](GwPlot& p, double v) {
                          const int c = (int)v;
                          if (c == 0) p.opts.colour_by_tag.clear();
                          else p.opts.colour_by_tag = {(char)(c >> 8), (char)(c & 0xFF)};
                      }},
                Field{"translation code", REDRAW,
                      [](const GwPlot& p) { return (double)p.opts.translation_code; },
                      [](GwPlot& p, double v) {
                          p.opts.translation_code = (int)v;
                          p.opts.myIni["general"]["translation_code"] = std::to_string((int)v);
                      }},
                Field{"link reads", RELOAD,
                      [](const GwPlot& p) { return (double)p.opts.link_op; },
                      [](GwPlot& p, double v) {
                          p.opts.link_op = (int)v;
                          p.opts.link = p.opts.link_op == 0 ? "none" : (p.opts.link_op == 1 ? "sv" : "all");
                      }},
                Field{"font size", RELOAD,
                      // 0 stands for the size that follows the system's
                      [](const GwPlot& p) { return p.opts.system_font_size ? 0.0 : (double)p.opts.font_size; },
                      [](GwPlot& p, double v) {
                          p.opts.system_font_size = v == 0;
                          p.opts.font_size = v == 0 ? p.systemFontSize() : (int)v;
                          p.fonts.setTypeface(p.opts.font_str, p.opts.font_size);
                          p.fonts.setOverlayHeight(p.monitorScale);
                      }},
                Field{"cursor line", REDRAW,
                      [](const GwPlot& p) { return (double)p.drawLine; },
                      [](GwPlot& p, double v) { p.drawLine = v != 0; }},
                Field{"sort", RELOAD,
                      [](const GwPlot& p) { return (double)p.tileSortOption; },
                      [](GwPlot& p, double v) { p.tileSortOption = static_cast<Utils::SortType>((int)v); }},
                Field{"sort", RELOAD,
                      [](const GwPlot& p) { return (double)p.tileSortPos; },
                      [](GwPlot& p, double v) { p.tileSortPos = (int)v; }},
            };
            return table;
        }
        #undef OPT

        // ---- lists ------------------------------------------------------------------------------
        struct RegionRec {
            std::string chrom;
            int start, end;
            std::vector<std::pair<int, int>> markers;
            Utils::SortType sortOption;
            int sortPos;
            float widthWeight;
            bool sameView(const RegionRec& o) const { return chrom == o.chrom && start == o.start && end == o.end; }
            bool sameStyle(const RegionRec& o) const {
                return markers == o.markers && sortOption == o.sortOption && sortPos == o.sortPos &&
                       widthWeight == o.widthWeight;
            }
            bool operator==(const RegionRec& o) const { return sameView(o) && sameStyle(o); }
        };

        struct BamRec {
            const sam_hdr_t* header;  // identity: file order changes
            bool hidden;
            std::string label;
            float height{1};  // pane height weight
            bool fit{false};  // reads fitted to the pane
            int covMax{0};    // coverage scale the user set; 0 follows the data
            bool operator==(const BamRec& o) const {
                return header == o.header && hidden == o.hidden && label == o.label && height == o.height && fit == o.fit &&
                       covMax == o.covMax;
            }
        };

        struct TrackRec {
            uint64_t id;
            bool hidden;
            double height;
            std::string name, labelFields;
            std::vector<std::string> genotypeLabels;
            const sam_hdr_t* bam;  // splice-junction track: its alignment file
            bool scrollRows;
            std::string scale;  // of a signal track, see GwTrack::scaleText()
            bool operator==(const TrackRec& o) const {
                return bam == o.bam && id == o.id && hidden == o.hidden && height == o.height && name == o.name &&
                       labelFields == o.labelFields && genotypeLabels == o.genotypeLabels && scrollRows == o.scrollRows &&
                       scale == o.scale;
            }
        };

        struct RoiRec {
            std::string chrom, name, line;
            int start, end;
            uint32_t colour;
            bool operator==(const RoiRec& o) const {
                return start == o.start && end == o.end && chrom == o.chrom && name == o.name && line == o.line &&
                       colour == o.colour;
            }
        };

        // The tiled / alignment view, and what it shows of the variant files
        struct ViewRec {
            Manager::Show mode{Manager::Show::SINGLE};
            bool pinned{false};
            std::string path;  // selected variant file
            int blockStart{0}, live{-1};
            bool operator==(const ViewRec& o) const {
                return mode == o.mode && pinned == o.pinned && path == o.path && blockStart == o.blockStart && live == o.live;
            }
        };

        struct State {
            std::vector<double> values;
            std::vector<RegionRec> regions;
            std::vector<std::string> filters;
            std::vector<Utils::Marker> markers;
            std::vector<RoiRec> rois;
            std::vector<BamRec> bams;
            std::vector<TrackRec> tracks;
            ViewRec view;
            std::string theme;
            // Not undoable, but decide whether a change can be
            std::string reference;
            size_t variantFiles{0};
        };

        bool sameMarkers(const std::vector<Utils::Marker>& a, const std::vector<Utils::Marker>& b) {
            return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const auto& x, const auto& y) {
                return x.start == y.start && x.end == y.end && x.chrom == y.chrom;
            });
        }

        constexpr uint64_t ROI_TRACK_ID = 1;  // there is one ROI track, made and dropped as needed

        uint64_t trackId(HGW::GwTrack& t) {
            static uint64_t next = ROI_TRACK_ID;
            if (t.kind == HGW::FType::ROI) return ROI_TRACK_ID;
            if (t.undoId == 0) t.undoId = ++next;
            return t.undoId;
        }

        // Label fields set by the user ("" is the default label), or those from the label rules
        constexpr const char* LABEL_RULES = "*";
        std::string labelSpec(const HGW::GwTrack& t) { return t.labelFieldsUserSet ? t.labelFields : LABEL_RULES; }

        Manager::Show shownMode(const GwPlot& p) {
            return p.mode == Manager::Show::SETTINGS ? p.last_mode : p.mode;
        }

        State capture(GwPlot& p) {
            State s;
            s.values.reserve(fields().size());
            for (const auto& f : fields()) s.values.push_back(f.get(p));
            for (const auto& r : p.regions)
                s.regions.push_back({r.chrom, r.start, r.end, r.markers, r.sortOption, r.sortPos, r.widthWeight});
            for (const auto& f : p.filters) s.filters.push_back(f.filter_str);
            s.markers = p.markers;
            for (size_t i = 0; i < p.bams.size(); ++i) {
                auto it = p.bam_labels.find(p.bam_paths[i]);
                s.bams.push_back({p.headers[i], p.bamHidden((int)i), it == p.bam_labels.end() ? "" : it->second,
                                  p.bamHeightWeight((int)i), p.bamFit((int)i), p.bamCovMax((int)i)});
            }
            for (auto& t : p.tracks) {
                s.tracks.push_back({trackId(t), t.hidden, t.height_fraction, t.name,
                                    labelSpec(t), t.genotypeLabels,
                                    t.kind == HGW::FType::INTRON && t.bamIndex >= 0 && t.bamIndex < (int)p.headers.size()
                                        ? p.headers[t.bamIndex] : nullptr, t.scrollRows, t.scaleText()});
                if (t.kind != HGW::FType::ROI) continue;
                for (const auto& chrom : t.allBlocks)
                    for (const auto& b : chrom.second.data)
                        s.rois.push_back({b.chrom, b.name, b.line, b.start, b.end, b.colour});
            }
            s.view.mode = shownMode(p);
            s.view.pinned = p.tileViewPinned;
            s.view.live = p.liveVariantIndex;
            if (p.variantFileSelection >= 0 && p.variantFileSelection < (int)p.variantTracks.size()) {
                s.view.path = p.variantTracks[p.variantFileSelection].path;
                s.view.blockStart = p.variantTracks[p.variantFileSelection].blockStart;
            }
            s.theme = p.opts.custom_theme_enabled ? "custom:" + p.opts.custom_theme_name : p.opts.theme_str;
            s.reference = p.reference;
            s.variantFiles = p.variantTracks.size();
            return s;
        }

        std::vector<const sam_hdr_t*> bamIds(const State& s) {
            std::vector<const sam_hdr_t*> v;
            for (const auto& x : s.bams) v.push_back(x.header);
            return v;
        }

        std::vector<uint64_t> trackIds(const State& s) {  // the ROI track is restored from its regions
            std::vector<uint64_t> v;
            for (const auto& x : s.tracks) if (x.id != ROI_TRACK_ID) v.push_back(x.id);
            return v;
        }

        template<typename Id>
        std::vector<Id> without(const std::vector<Id>& a, const std::vector<Id>& b) {
            std::vector<Id> v;
            for (const auto& x : a) if (std::find(b.begin(), b.end(), x) == b.end()) v.push_back(x);
            return v;
        }

        // A closed file or track that can still be reopened
        struct ClosedBam {
            htsFile* file;
            sam_hdr_t* header;
            hts_idx_t* index;
            std::string path;
        };

        struct ClosedFiles {
            std::vector<ClosedBam> bams;
            std::vector<HGW::GwTrack> tracks;
            std::vector<ClosedBam>::iterator bam(const sam_hdr_t* h) {
                return std::find_if(bams.begin(), bams.end(), [h](const auto& b) { return b.header == h; });
            }
            std::vector<HGW::GwTrack>::iterator track(uint64_t id) {
                return std::find_if(tracks.begin(), tracks.end(), [id](const auto& t) { return t.undoId == id; });
            }
        };

        // ---- steps ------------------------------------------------------------------------------
        template<typename T> struct Change { bool on{false}; T value{}; };

        // A run of regions: regions [at, at + replaces) become `regions`
        struct RegionChange {
            size_t at{0}, replaces{0};
            std::vector<RegionRec> regions;
            bool moved{true};  // false when only sorting or markers changed, so the view stays where it is
            bool widthsOnly{false};  // only the column widths changed
        };

        struct Step {
            std::string label;
            History::Kind kind{History::COMMAND};
            std::chrono::steady_clock::time_point when;
            std::vector<std::pair<size_t, double>> values;
            Change<RegionChange> regions;
            Change<std::vector<std::string>> filters;
            Change<std::vector<Utils::Marker>> markers;
            Change<std::vector<RoiRec>> rois;
            Change<std::vector<BamRec>> bams;
            bool bamHeightsOnly{false};  // only pane heights or fit changed
            Change<std::vector<TrackRec>> tracks;
            Change<ViewRec> view;
            Change<std::string> theme;
            // Files to open and close when the step is applied
            std::vector<const sam_hdr_t*> openBams, closeBams;
            std::vector<uint64_t> openTracks, closeTracks;
            bool files() const {
                return !openBams.empty() || !closeBams.empty() || !openTracks.empty() || !closeTracks.empty();
            }
            std::vector<std::string> commands;  // added to commandsApplied, which sessions replay
            bool onlyValues() const {
                return !values.empty() && !regions.on && !filters.on && !markers.on && !rois.on && !bams.on &&
                       !tracks.on && !view.on && !theme.on;
            }
            bool onlyMoves() const {  // to another place, with the same number of regions
                return regions.on && regions.value.moved && regions.value.regions.size() == regions.value.replaces &&
                       values.empty() && !filters.on && !markers.on && !rois.on && !bams.on && !tracks.on &&
                       !view.on && !theme.on;
            }
            bool empty() const { return values.empty() && !regions.on && !filters.on && !markers.on && !rois.on &&
                                        !bams.on && !tracks.on && !view.on && !theme.on; }
        };

        // A step that turns `to` back into `from`
        Step difference(const State& from, const State& to) {
            Step s;
            for (size_t i = 0; i < from.values.size(); ++i)
                if (from.values[i] != to.values[i]) s.values.emplace_back(i, from.values[i]);
            if (!(from.regions == to.regions)) {
                const auto& a = from.regions;
                const auto& b = to.regions;
                const size_t shared = std::min(a.size(), b.size());
                size_t head = 0, tail = 0;
                while (head < shared && a[head] == b[head]) ++head;
                while (tail < shared - head && a[a.size() - 1 - tail] == b[b.size() - 1 - tail]) ++tail;
                s.regions.on = true;
                auto& r = s.regions.value;
                r.at = head;
                r.replaces = b.size() - head - tail;
                r.regions.assign(a.begin() + (long)head, a.end() - (long)tail);
                r.moved = r.regions.size() != r.replaces;
                for (size_t i = 0; !r.moved && i < r.replaces; ++i) r.moved = !r.regions[i].sameView(b[head + i]);
                // Column widths changed (the regions' spans follow them, keeping their scale)
                r.widthsOnly = r.regions.size() == r.replaces;
                bool anyWidth = false;
                for (size_t i = 0; r.widthsOnly && i < r.replaces; ++i) {
                    anyWidth = anyWidth || r.regions[i].widthWeight != b[head + i].widthWeight;
                    r.widthsOnly = r.regions[i].chrom == b[head + i].chrom && r.regions[i].markers == b[head + i].markers &&
                                   r.regions[i].sortOption == b[head + i].sortOption && r.regions[i].sortPos == b[head + i].sortPos;
                }
                r.widthsOnly = r.widthsOnly && anyWidth;
            }
            if (from.filters != to.filters) s.filters = {true, from.filters};
            if (!sameMarkers(from.markers, to.markers)) s.markers = {true, from.markers};
            if (!(from.rois == to.rois)) s.rois = {true, from.rois};
            if (!(from.bams == to.bams)) {
                s.bams = {true, from.bams};
                s.bamHeightsOnly = from.bams.size() == to.bams.size();
                for (size_t i = 0; s.bamHeightsOnly && i < from.bams.size(); ++i) {
                    BamRec same = from.bams[i];
                    same.height = to.bams[i].height;
                    same.fit = to.bams[i].fit;
                    s.bamHeightsOnly = same == to.bams[i];
                }
            }
            if (!(from.tracks == to.tracks)) s.tracks = {true, from.tracks};
            if (!(from.view == to.view)) s.view = {true, from.view};
            if (from.theme != to.theme) s.theme = {true, from.theme};
            s.openBams = without(bamIds(from), bamIds(to));
            s.closeBams = without(bamIds(to), bamIds(from));
            s.openTracks = without(trackIds(from), trackIds(to));
            s.closeTracks = without(trackIds(to), trackIds(from));
            return s;
        }

        std::string describe(const Step& s) {
            if (!s.closeBams.empty() || !s.closeTracks.empty()) return "open file";
            if (s.files()) return "close file";
            if (s.view.on) return "change view";
            if (s.regions.on) {
                const auto& r = s.regions.value;
                if (r.regions.size() > r.replaces) return "close region";
                if (r.regions.size() < r.replaces) return "add region";
                if (r.widthsOnly) return "region width";
                return r.moved ? "move view" : "sort";
            }
            if (s.theme.on) return "theme";
            if (s.filters.on) return "filter";
            if (s.rois.on) return "region of interest";
            if (s.markers.on) return "markers";
            if (s.bams.on) return s.bamHeightsOnly ? "alignment layout" : "alignment files";
            if (s.tracks.on) return "tracks";
            if (!s.values.empty()) return fields()[s.values.front().first].label;
            return "change";
        }

        // ---- applying a step --------------------------------------------------------------------
        void applyRegions(GwPlot& p, RegionChange& c) {
            const size_t at = std::min(c.at, p.regions.size());
            const size_t replaces = std::min(c.replaces, p.regions.size() - at);
            std::vector<RegionRec> live;
            for (size_t i = at; i < at + replaces; ++i) {
                const auto& r = p.regions[i];
                live.push_back({r.chrom, r.start, r.end, r.markers, r.sortOption, r.sortPos, r.widthWeight});
            }
            const bool keepView = !c.moved && live.size() == c.regions.size();
            std::vector<Utils::Region> incoming;
            for (size_t i = 0; i < c.regions.size(); ++i) {
                const auto& r = c.regions[i];
                Utils::Region rgn(r.chrom, r.start, r.end);
                if (keepView) {
                    rgn.chrom = live[i].chrom;
                    rgn.start = live[i].start;
                    rgn.end = live[i].end;
                }
                rgn.markers = r.markers;
                rgn.sortOption = r.sortOption;
                rgn.sortPos = r.sortPos;
                rgn.widthWeight = r.widthWeight;
                p.fetchRefSeq(rgn);
                if (rgn.sortPos >= 0) rgn.setRefBaseAtPos();
                incoming.push_back(std::move(rgn));
            }
            // Read collections are ordered by file, then region. Those of regions that stay keep
            // their vertical scroll.
            const size_t added = incoming.size(), before = p.regions.size(), after = before - replaces + added;
            p.clearZoomCache();
            if (added != replaces && before > 0 && p.collections.size() % before == 0) {
                std::vector<Segs::ReadCollection> next;
                for (size_t row = 0; row < p.collections.size() / before; ++row) {
                    for (size_t j = 0; j < after; ++j) {
                        const bool fresh = j >= at && j < at + added;
                        const size_t old = j < at ? j : j - added + replaces;
                        if (fresh) next.emplace_back();
                        else next.push_back(std::move(p.collections[row * before + old]));
                        next.back().bamIdx = p.collections[row * before].bamIdx;
                        next.back().regionIdx = (int)j;
                    }
                    for (size_t j = at; j < at + replaces; ++j) p.collections[row * before + j].clear();
                }
                p.collections = std::move(next);
            } else if (added != replaces) {
                p.clearCollections();
            }
            p.regions.erase(p.regions.begin() + (long)at, p.regions.begin() + (long)(at + replaces));
            p.regions.insert(p.regions.begin() + (long)at, std::make_move_iterator(incoming.begin()),
                             std::make_move_iterator(incoming.end()));
            if (p.regions.empty()) {
                p.clearCollections();  // nothing left to point at
                p.regionSelection = 0;
            } else {
                for (auto& cl : p.collections) {
                    cl.regionIdx = std::min(cl.regionIdx, (int)p.regions.size() - 1);
                    cl.region = &p.regions[cl.regionIdx];
                }
                if (added > 0) p.regionSelection = (int)at;
                p.regionSelection = std::clamp(p.regionSelection, 0, (int)p.regions.size() - 1);
            }
            c.at = at;
            c.replaces = added;
            c.regions = std::move(live);
        }

        void applyFilters(GwPlot& p, const std::vector<std::string>& filters) {
            p.filters.clear();
            for (std::string f : filters) p.addFilter(f);
        }

        void applyRois(GwPlot& p, const std::vector<RoiRec>& rois) {
            auto isRoi = [](const HGW::GwTrack& t) { return t.kind == HGW::FType::ROI; };
            p.tracksLayoutDirty = true;
            for (auto& rgn : p.regions) {
                rgn.featuresInView.clear();
                rgn.featureLevels.clear();
            }
            if (rois.empty()) {
                p.tracks.erase(std::remove_if(p.tracks.begin(), p.tracks.end(), isRoi), p.tracks.end());
                return;
            }
            auto it = std::find_if(p.tracks.begin(), p.tracks.end(), isRoi);
            if (it == p.tracks.end()) {
                p.tracks.emplace_back();
                it = p.tracks.end() - 1;
                it->kind = HGW::FType::ROI;
                it->name = "ROI";
                it->add_to_dict = true;
                it->faceColour = p.opts.theme.fcRoi;
            }
            it->allBlocks.clear();
            for (const auto& r : rois) {
                Utils::TrackBlock b;
                b.chrom = r.chrom; b.name = r.name; b.line = r.line;
                b.start = r.start; b.end = r.end;
                b.colour = r.colour;
                b.strand = 0;
                it->allBlocks[r.chrom].add(b.start, b.end, b);
            }
            for (auto& chrom : it->allBlocks) chrom.second.index();
        }

        // The live order, rearranged to match `wanted`. Files opened since stay at the end, and files
        // closed since are skipped. Returns indices into the live list.
        template<typename Id>
        std::vector<int> reorder(const std::vector<Id>& live, const std::vector<Id>& wanted) {
            std::vector<int> order;
            for (const auto& id : wanted) {
                auto it = std::find(live.begin(), live.end(), id);
                if (it != live.end()) order.push_back((int)(it - live.begin()));
            }
            for (int i = 0; i < (int)live.size(); ++i)
                if (std::find(order.begin(), order.end(), i) == order.end()) order.push_back(i);
            return order;
        }

        template<typename V>
        void permute(V& v, const std::vector<int>& order) {
            V next;
            next.reserve(v.size());
            for (int i : order) next.push_back(std::move(v[i]));
            v = std::move(next);
        }

        void openBam(GwPlot& p, const ClosedBam& b) {
            const int index = (int)p.bams.size();
            p.bams.push_back(b.file);
            p.headers.push_back(b.header);
            p.indexes.push_back(b.index);
            p.bam_paths.push_back(b.path);
            // Rows for its reads; those of the other files are kept. Drop placeholders, which are
            // drawn when there are no alignments to show.
            p.collections.erase(std::remove_if(p.collections.begin(), p.collections.end(),
                                               [](const auto& cl) { return cl.bamIdx < 0; }), p.collections.end());
            for (size_t j = 0; j < p.regions.size(); ++j) {
                p.collections.emplace_back();
                p.collections.back().bamIdx = index;
                p.collections.back().regionIdx = (int)j;
                p.collections.back().region = &p.regions[j];
            }
        }

        // Closed files come from, and go to, `closed`
        void applyFiles(GwPlot& p, Step& s, ClosedFiles& closed, History& history) {
            for (const auto* h : s.openBams) {
                auto it = closed.bam(h);
                if (it == closed.bams.end()) continue;
                openBam(p, *it);
                closed.bams.erase(it);
            }
            for (uint64_t id : s.openTracks) {
                auto it = closed.track(id);
                if (it == closed.tracks.end()) continue;
                p.tracks.push_back(std::move(*it));
                closed.tracks.erase(it);
            }
            for (uint64_t id : s.closeTracks) {
                for (size_t i = 0; i < p.tracks.size(); ++i) {
                    if (trackId(p.tracks[i]) != id) continue;
                    history.keepTrack(p.tracks[i]);
                    p.tracks.erase(p.tracks.begin() + (long)i);
                    break;
                }
            }
            for (const auto* h : s.closeBams) {
                auto it = std::find(p.headers.begin(), p.headers.end(), h);
                if (it != p.headers.end()) p.removeBam((int)(it - p.headers.begin()));
            }
            std::swap(s.openBams, s.closeBams);
            std::swap(s.openTracks, s.closeTracks);
            for (auto& rgn : p.regions) {
                rgn.featuresInView.clear();
                rgn.featureLevels.clear();
            }
            p.tracksLayoutDirty = true;
        }

        void applyBams(GwPlot& p, const std::vector<BamRec>& bams) {
            std::vector<const sam_hdr_t*> live(p.headers.begin(), p.headers.end()), wanted;
            for (const auto& b : bams) wanted.push_back(b.header);
            const auto order = reorder(live, wanted);
            if (!std::is_sorted(order.begin(), order.end())) {
                permute(p.bams, order);
                permute(p.headers, order);
                permute(p.indexes, order);
                permute(p.bam_paths, order);
                auto moved = [&order](int old) {
                    return (int)(std::find(order.begin(), order.end(), old) - order.begin());
                };
                for (auto& t : p.tracks)
                    if (t.kind == HGW::FType::INTRON && t.bamIndex >= 0) t.bamIndex = moved(t.bamIndex);
                // Reads are reloaded, but collections must follow their files for setBamHidden()
                for (auto& cl : p.collections) if (cl.bamIdx >= 0) cl.bamIdx = moved(cl.bamIdx);
                std::stable_sort(p.collections.begin(), p.collections.end(),
                                 [](const auto& a, const auto& b) { return a.bamIdx < b.bamIdx; });
            }
            for (const auto& b : bams) {
                auto it = std::find(p.headers.begin(), p.headers.end(), b.header);
                if (it == p.headers.end()) continue;
                const int i = (int)(it - p.headers.begin());
                if (b.label.empty()) p.bam_labels.erase(p.bam_paths[i]);
                else p.bam_labels[p.bam_paths[i]] = b.label;
                if (b.height == 1.0f) p.bam_height_weights.erase(p.bam_paths[i]);
                else p.bam_height_weights[p.bam_paths[i]] = b.height;
                p.setBamFit(i, b.fit);
                if (p.bamCovMax(i) != b.covMax) p.setBamCovMax(i, b.covMax);
                p.setBamHidden(i, b.hidden);
            }
        }

        void applyTracks(GwPlot& p, const std::vector<TrackRec>& tracks) {
            std::vector<uint64_t> live, wanted;
            for (auto& t : p.tracks) live.push_back(trackId(t));
            for (const auto& t : tracks) wanted.push_back(t.id);
            const auto order = reorder(live, wanted);
            if (!std::is_sorted(order.begin(), order.end())) {
                permute(p.tracks, order);
                for (auto& rgn : p.regions) {
                    rgn.featuresInView.clear();
                    rgn.featureLevels.clear();
                }
            }
            for (const auto& r : tracks) {
                for (auto& t : p.tracks) {
                    if (trackId(t) != r.id) continue;
                    t.hidden = r.hidden;
                    t.height_fraction = r.height;
                    t.name = r.name;
                    t.genotypeLabels = r.genotypeLabels;
                    t.scrollRows = r.scrollRows;
                    t.setScale(r.scale);
                    if (t.kind == HGW::FType::INTRON) {
                        auto it = std::find(p.headers.begin(), p.headers.end(), r.bam);
                        t.bamIndex = it == p.headers.end() ? -1 : (int)(it - p.headers.begin());
                    }
                    if (!t.supportsLabelFields() || r.labelFields == labelSpec(t)) continue;
                    if (r.labelFields == LABEL_RULES) t.labelFieldsUserSet = t.labelFieldsReady = false;
                    else t.setLabelFields(r.labelFields);
                }
            }
            p.tracksLayoutDirty = true;
        }

        void applyView(GwPlot& p, const ViewRec& v) {
            for (int i = 0; i < (int)p.variantTracks.size(); ++i) {
                if (p.variantTracks[i].path != v.path) continue;
                // The same file can be open twice: keep the current one if it matches
                if (p.variantFileSelection >= 0 && p.variantFileSelection < (int)p.variantTracks.size() &&
                    p.variantTracks[p.variantFileSelection].path == v.path) i = p.variantFileSelection;
                p.variantFileSelection = i;
                p.currentVarTrack = &p.variantTracks[i];
                p.currentVarTrack->blockStart = v.blockStart;
                break;
            }
            p.mode = p.variantTracks.empty() ? Manager::Show::SINGLE : v.mode;
            p.tileViewPinned = v.pinned;
            p.liveVariantIndex = p.variantTracks.empty() ? -1 : v.live;
            p.mouseOverTileIndex = 0;
        }

        void applyTheme(GwPlot& p, const std::string& name) {
            if (!p.opts.selectThemeByName(name)) return;
            if (ImGui::GetCurrentContext()) Themes::applyImGuiTheme(p.opts.theme);
            for (auto& t : p.tracks)
                t.setPaint(t.isSignal() ? p.opts.theme.fcBigWig : p.opts.theme.fcTrack);
        }

        void addCommands(GwPlot& p, const std::vector<std::string>& commands) {
            p.commandsApplied.insert(p.commandsApplied.end(), commands.begin(), commands.end());
        }

        void dropCommands(GwPlot& p, const std::vector<std::string>& commands) {
            for (auto c = commands.rbegin(); c != commands.rend(); ++c) {
                auto it = std::find(p.commandsApplied.rbegin(), p.commandsApplied.rend(), *c);
                if (it != p.commandsApplied.rend()) p.commandsApplied.erase(std::next(it).base());
            }
        }

        // Swap a step's values with the live ones
        void swapStep(GwPlot& p, Step& s, ClosedFiles& closed, History& history) {
            const State live = capture(p);
            Refresh refresh = REDRAW;
            if (!s.onlyValues()) refresh = RELOAD;
            if (s.theme.on) { applyTheme(p, s.theme.value); s.theme.value = live.theme; }
            if (s.view.on) { applyView(p, s.view.value); s.view.value = live.view; }
            if (s.regions.on) applyRegions(p, s.regions.value);  // swaps in place
            if (s.files()) applyFiles(p, s, closed, history);  // swaps in place
            if (s.bams.on) { applyBams(p, s.bams.value); s.bams.value = live.bams; }
            if (s.rois.on) { applyRois(p, s.rois.value); s.rois.value = live.rois; }
            if (s.tracks.on) { applyTracks(p, s.tracks.value); s.tracks.value = live.tracks; }
            if (s.markers.on) { p.markers = s.markers.value; s.markers.value = live.markers; }
            if (s.filters.on) { applyFilters(p, s.filters.value); s.filters.value = live.filters; }
            for (auto& v : s.values) {
                const auto& f = fields()[v.first];
                f.set(p, v.second);
                v.second = live.values[v.first];
                refresh = std::max(refresh, f.refresh);
            }
            p.fonts.setOverlayHeight(p.monitorScale);
            p.setScaling();
            const bool loaded = p.processed && !p.collections.empty();
            p.refreshHidden();  // layout, caches and draw state; reads are reloaded
            if (refresh == RESTACK) {
                p.samMaxY = p.opts.tlen_yscale ? p.opts.max_tlen : p.opts.ylim;
            }
            if (loaded && refresh == REDRAW) {
                p.processed = true;
            } else if (loaded && refresh == RESTACK && !p.regions.empty() && shownMode(p) == Manager::Show::SINGLE) {
                p.restackAlignments();  // sets processed
            }
            p.redraw = true;
        }

    }  // namespace

    struct History::Impl {
        GwPlot* plot;
        History* self;
        ClosedFiles closed;
        State baseline;
        bool hasBaseline{false};
        std::deque<Step> done, undone;
        int commandDepth{0};
        size_t commandsBefore{0};
        double pressX{0}, pressY{0};
        bool keepDrag{false};
        bool widgetActive{false};

        void add(Step s, Kind kind, const std::string& label) {
            s.kind = kind;
            s.when = std::chrono::steady_clock::now();
            s.label = label.empty() ? describe(s) : label;
            if (kind == COMMAND)
                for (size_t i = commandsBefore; i < plot->commandsApplied.size(); ++i)
                    s.commands.push_back(plot->commandsApplied[i]);
            // Going somewhere else does not conflict with what was undone, so it can still be redone
            if (!s.onlyMoves()) undone.clear();
            if (kind == KEY && s.onlyValues() && !done.empty()) {
                Step& last = done.back();
                const bool same = last.kind == KEY && last.onlyValues() &&
                    std::equal(s.values.begin(), s.values.end(), last.values.begin(), last.values.end(),
                               [](const auto& x, const auto& y) { return x.first == y.first; });
                if (same && std::chrono::duration<double>(s.when - last.when).count() < MERGE_SECONDS) {
                    last.when = s.when;  // it already holds the earliest values
                    return;
                }
            }
            done.push_back(std::move(s));
        }

        // Every change so far is now either in a step or accepted, so closed files that no step
        // reopens can be released
        void rebase(State s) {
            baseline = std::move(s);
            hasBaseline = true;
            while (done.size() > MAX_STEPS) done.pop_front();
            releaseUnused();
            while (closed.bams.size() + closed.tracks.size() > MAX_CLOSED_FILES && !(done.empty() && undone.empty())) {
                if (!done.empty()) done.pop_front();
                else undone.pop_front();
                releaseUnused();
            }
        }

        void drop() { done.clear(); undone.clear(); }

        void releaseUnused() {
            if (closed.bams.empty() && closed.tracks.empty()) return;
            auto used = [this](auto member, const auto& id) {
                for (const auto* steps : {&done, &undone})
                    for (const auto& s : *steps)
                        if (std::find((s.*member).begin(), (s.*member).end(), id) != (s.*member).end()) return true;
                return false;
            };
            for (size_t i = closed.bams.size(); i-- > 0;) {
                const ClosedBam b = closed.bams[i];
                if (used(&Step::openBams, (const sam_hdr_t*)b.header)) continue;
                closed.bams.erase(closed.bams.begin() + (long)i);
                forget(b.header);
                hts_close(b.file);
                bam_hdr_destroy(b.header);
                hts_idx_destroy(b.index);
            }
            for (size_t i = closed.tracks.size(); i-- > 0;) {
                if (used(&Step::openTracks, closed.tracks[i].undoId)) continue;
                closed.tracks[i].close();
                closed.tracks.erase(closed.tracks.begin() + (long)i);
            }
        }

        // The address may be used again for another file
        void forget(const sam_hdr_t* header) {
            for (auto* steps : {&done, &undone}) {
                for (auto& s : *steps) {
                    for (auto& b : s.bams.value) if (b.header == header) b.header = nullptr;
                    for (auto& t : s.tracks.value) if (t.bam == header) t.bam = nullptr;
                }
            }
        }

        std::string step(std::deque<Step>& from, std::deque<Step>& to, bool undoing) {
            if (from.empty() || commandDepth > 0 || plot->mode == Manager::Show::SETTINGS) return "";
            Step s = std::move(from.back());
            from.pop_back();
            swapStep(*plot, s, closed, *self);
            if (undoing) dropCommands(*plot, s.commands);
            else addCommands(*plot, s.commands);
            std::string label = s.label;
            s.when = {};  // never merged with later key presses
            to.push_back(std::move(s));
            rebase(capture(*plot));
            return label;
        }
    };

    History::History(GwPlot* plot) : impl(std::make_unique<Impl>()) {
        impl->plot = plot;
        impl->self = this;
    }

    History::~History() { clear(); }

    void History::clear() {
        impl->drop();
        impl->releaseUnused();
        impl->hasBaseline = false;
    }

    void History::keepBam(htsFile* file, sam_hdr_t* header, hts_idx_t* index, const std::string& path) {
        impl->closed.bams.push_back({file, header, index, path});
    }

    void History::keepTrack(HGW::GwTrack& track) {
        trackId(track);
        impl->closed.tracks.push_back(std::move(track));
    }

    void History::absorb() {
        if (impl->commandDepth > 0) return;
        State now = capture(*impl->plot);
        if (impl->hasBaseline && now.reference != impl->baseline.reference) impl->drop();
        impl->rebase(std::move(now));
    }

    void History::commit(Kind kind, const std::string& label) {
        if (impl->commandDepth > 0 || !impl->hasBaseline) return;
        GwPlot& p = *impl->plot;
        State now = capture(p);
        if (now.reference != impl->baseline.reference) {
            impl->drop();
            impl->rebase(std::move(now));
            return;
        }
        // Not undoable yet: edits in the Settings dialog, which are kept in .gw.ini, and opening or
        // closing a variant file. Nor is closing a file that was not handed to keepBam/keepTrack.
        Step s = difference(impl->baseline, now);
        bool possible = p.mode != Manager::Show::SETTINGS && impl->baseline.variantFiles == now.variantFiles;
        for (const auto* h : s.openBams) possible = possible && impl->closed.bam(h) != impl->closed.bams.end();
        for (uint64_t id : s.openTracks) possible = possible && impl->closed.track(id) != impl->closed.tracks.end();
        if (!possible) {
            impl->rebase(std::move(now));
            return;
        }
        if (kind == KEY && s.regions.on) {
            // Panning and zooming keys
            const auto& a = impl->baseline.regions;
            const auto& b = now.regions;
            if (!s.view.on && std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const auto& x, const auto& y) {
                    return x.chrom == y.chrom && x.sameStyle(y);
                })) s.regions = {};
        }
        if (kind == KEY && s.view.on && impl->baseline.view.mode == now.view.mode &&
            impl->baseline.view.path == now.view.path) s.view = {};  // turning a page of tiles
        if (!s.empty()) {
            impl->add(std::move(s), kind, label);
        } else {
            // Giving a command again changes nothing, but a session would replay it. It goes with
            // the step it repeats.
            if (kind == COMMAND && !impl->done.empty()) {
                auto& commands = impl->done.back().commands;
                for (size_t i = impl->commandsBefore; i < p.commandsApplied.size(); ++i) {
                    const std::string repeated = p.commandsApplied[i];
                    if (std::find(commands.begin(), commands.end(), repeated) != commands.end()) commands.push_back(repeated);
                }
            }
        }
        impl->rebase(std::move(now));  // last, as it releases closed files that no step refers to
    }

    void History::beginCommand() {
        if (impl->commandDepth == 0) {
            absorb();
            impl->commandsBefore = impl->plot->commandsApplied.size();
        }
        ++impl->commandDepth;
    }

    void History::endCommand(const std::string& command) {
        if (--impl->commandDepth > 0) return;
        std::string label = command;
        Utils::trim(label);
        if (label.size() > 40) {
            size_t n = 37;
            while (n > 0 && ((unsigned char)label[n] & 0xC0) == 0x80) --n;  // whole UTF-8 characters
            label = label.substr(0, n) + "...";
        }
        commit(COMMAND, label);
    }

    void History::pressed(double x, double y, bool keepDrag) {
        absorb();
        impl->pressX = x;
        impl->pressY = y;
        impl->keepDrag = keepDrag;
    }

    void History::released(double x, double y, bool dragged) {
        dragged = dragged || std::fabs(x - impl->pressX) >= 5 || std::fabs(y - impl->pressY) >= 5;
        if (dragged && !impl->keepDrag) absorb();
        else commit(CLICK);
        impl->keepDrag = false;
    }

    void History::beginWidgets() {
        if (!ImGui::IsMouseClicked(0) || !ImGui::GetIO().WantCaptureMouse) return;
        // A press elsewhere ends the edit of a text box
        if (impl->widgetActive) commit(WIDGET);
        else absorb();
    }

    void History::endWidgets() {
        ImGuiIO& io = ImGui::GetIO();
        const bool active = ImGui::IsAnyItemActive();
        if (impl->widgetActive && !active) {
            const bool dragged = io.MouseReleased[0] &&
                io.MouseDragMaxDistanceSqr[0] > WIDGET_DRAG_PX * WIDGET_DRAG_PX;
            if (dragged) absorb();
            else commit(WIDGET);
        }
        impl->widgetActive = active;
    }

    std::string History::undo() { return impl->step(impl->done, impl->undone, true); }
    std::string History::redo() { return impl->step(impl->undone, impl->done, false); }
    std::string History::undoLabel() const { return impl->done.empty() ? "" : impl->done.back().label; }
    std::string History::redoLabel() const { return impl->undone.empty() ? "" : impl->undone.back().label; }

    CommandScope::CommandScope(const std::shared_ptr<History>& h, std::string command) : history(h) {
        if (!history) return;
        text = std::move(command);
        history->beginCommand();
    }

    CommandScope::~CommandScope() {
        if (history) history->endCommand(text);
    }

}
