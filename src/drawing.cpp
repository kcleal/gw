#include "find_mismatches.hpp"
//
// Created by Kez Cleal on 12/08/2022.
//
#include <charconv>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <vector>
#include <utility>
#include <cstdio>
#include <sstream>
#include <string>
#include <memory>
#include <filesystem>
#include <htslib/sam.h>

#include "include/core/SkCanvas.h"
#include "include/core/SkData.h"
#include "include/core/SkImageInfo.h"
#include "include/core/SkPaint.h"
#include "include/core/SkMilestone.h"
#include "include/core/SkPathBuilder.h"
#include "include/core/SkPathEffect.h"
#include "include/effects/SkDashPathEffect.h"
#include "include/core/SkTypeface.h"
#include "include/core/SkTextBlob.h"
#include "include/core/SkFontMetrics.h"

#include "BS_thread_pool.h"
#include "ankerl_unordered_dense.h"
#include "hts_funcs.h"
#include "introns.h"
#include "drawing.h"
#include "parser.h"
#include "term_out.h"


namespace Drawing {

    // A cached frame already contains its background. Copy its pixels rather
    // than blending transparent pixels with the previous frame or background.
    void drawFrameImage(SkCanvas* canvas, const sk_sp<SkImage>& image) {
        SkPaint replace;
        replace.setBlendMode(SkBlendMode::kSrc);
        canvas->drawImage(image, 0, 0, SkSamplingOptions(), &replace);
    }

    static thread_local char indelChars[50];  // tiles are drawn in parallel

    struct TextItem{
        sk_sp<SkTextBlob> text;
        float x, y;
        TextItem(sk_sp<SkTextBlob> blob, float posX, float posY)
            : text(std::move(blob)), x(posX), y(posY) {}
        TextItem() = default;
    };

    struct TextItemIns{
        sk_sp<SkTextBlob> text;
        float x, y;
        float box_y, box_w;
        TextItemIns(sk_sp<SkTextBlob> blob, float posX, float posY, float boxY, float boxW)
            : text(std::move(blob)), x(posX), y(posY), box_y{boxY}, box_w{boxW} {}
        TextItemIns() = default;
    };

    void drawCoverage(const Themes::IniOptions &opts, std::vector<Segs::ReadCollection> &collections,
                      SkCanvas * const canvas, const Themes::Fonts &fonts,
                      std::vector<std::string> &bam_paths, const drawContext& ctx) {
        const float refSpace = ctx.refSpace;
        (void)refSpace;
        // const float gap = ctx.gap;
        const float monitorScale = ctx.monitorScale;

        const Themes::BaseTheme &theme = opts.theme;
        SkPaint paint = theme.fcCoverage;
        SkPathBuilder path;
        SkRect rect{};
        std::vector<sk_sp<SkTextBlob> > text;
        std::vector<sk_sp<SkTextBlob> > text_ins;
        std::vector<float> textX, textY;
        std::vector<float> textX_ins, textY_ins;
        float yOffsetAll;

        for (auto &cl: collections) {
            if (cl.skipDrawingCoverage || cl.bamIdx < 0) {
                continue;
            }
            cl.skipDrawingCoverage = true;
            // Each pane has its own coverage height
            yOffsetAll = cl.paneTop;
            const float covY = cl.covH * 0.95;
            const float covY_f = covY * 0.3;

            float xScaling = cl.xScaling;
            float xOffset = cl.xOffset;
            // A scale the user set for this file, or 0 to follow the deepest coverage in view
            int fixedMax = 0;
            if (ctx.covMax && cl.bamIdx < (int)bam_paths.size()) {
                auto fm = ctx.covMax->find(bam_paths[cl.bamIdx]);
                if (fm != ctx.covMax->end()) fixedMax = fm->second;
            }
            bool draw_mismatch_info = (opts.snp_threshold > (int) cl.covArr.size()) && !cl.mmVector.empty();
            bool draw_reference_info = (draw_mismatch_info && opts.soft_clip_threshold > (int) cl.covArr.size());
            std::vector<Segs::Mismatches> &mmVector = cl.mmVector;
            // find mismatches in reads out of view
            if (draw_mismatch_info && !cl.collection_processed) {
                Segs::findMismatches(opts, cl);
            }

            if (!cl.sampledCov.empty()) {  // max-view: depth sampled at evenly spaced points
                float peak = 10;
                for (float v : cl.sampledCov) peak = std::max(peak, v);
                cl.maxCoverage = (int)peak;
                float top = fixedMax > 0 ? (opts.log2_cov ? std::log2((float)std::max(2, fixedMax)) : (float)fixedMax)
                          : opts.log2_cov ? std::log2(peak) : std::min(peak, (float)std::max(1, opts.max_coverage));
                if (top <= 0) top = 1;
                const float bottom = yOffsetAll + covY;
                const float binW = cl.regionPixels / (float)cl.sampledCov.size();
                path.reset();
                path.moveTo(xOffset, bottom);
                for (size_t i = 0; i < cl.sampledCov.size(); ++i) {
                    float v = cl.sampledCov[i];
                    if (opts.log2_cov && v > 0) v = std::log2(v);
                    v = std::min(v, top);
                    const float y = yOffsetAll + covY_f + (1 - v / top) * covY * 0.7f;
                    path.lineTo(xOffset + (float)i * binW, y);
                    path.lineTo(xOffset + (float)(i + 1) * binW, y);
                }
                path.lineTo(xOffset + cl.regionPixels, bottom);
                path.close();
                canvas->drawPath(path.snapshot(), paint);
                if (fixedMax > 0) std::snprintf(indelChars, sizeof(indelChars), "%d", fixedMax);
                else std::snprintf(indelChars, sizeof(indelChars), "~%d", (int)peak);  // approximate: sampled
                canvas->drawTextBlob(SkTextBlob::MakeFromString(indelChars, fonts.overlay),
                                     xOffset + 8 * monitorScale, covY_f + yOffsetAll + fonts.overlayHeight, theme.tcDel);
                path.reset();
                path.moveTo(xOffset, covY_f + yOffsetAll);
                path.lineTo(xOffset + 6 * monitorScale, covY_f + yOffsetAll);
                path.moveTo(xOffset, covY + yOffsetAll);
                path.lineTo(xOffset + 6 * monitorScale, covY + yOffsetAll);
                canvas->drawPath(path.snapshot(), theme.lcJoins);
                continue;
            }
            if (cl.covArr.empty()) {
                continue;
            }
            const std::vector<int> &covArr_r = cl.covArr;
            auto& c = cl.coverageScratch;
            c.resize(cl.covArr.size());
            c[0] = (float) cl.covArr[0];
            int cMaxi = (c[0] > 10) ? (int) c[0] : 10;
            float cMax;
            bool processThis = draw_mismatch_info && !cl.collection_processed;
            for (size_t i = 0; i < c.size(); ++i) { // cum sum
                if (i > 0) {
                    c[i] = ((float) covArr_r[i]) + c[i - 1];
                    if (c[i] > cMaxi) {
                        cMaxi = (int) c[i];
                    }
                }
                // Includes the first base: un-normalised counts there would be drawn as >100% bars
                if (c[i] > 0) {
                    // normalise mismatched bases to nearest whole percentage (avoids extra memory allocation)
                    if (processThis) {  //
                        if (mmVector[i].A || mmVector[i].T || mmVector[i].C || mmVector[i].G) {
                            mmVector[i].A = (mmVector[i].A > 1) ? (uint32_t) ((((float) mmVector[i].A) / c[i]) * 100)
                                                                : 0;
                            mmVector[i].T = (mmVector[i].T > 1) ? (uint32_t) ((((float) mmVector[i].T) / c[i]) * 100)
                                                                : 0;
                            mmVector[i].C = (mmVector[i].C > 1) ? (uint32_t) ((((float) mmVector[i].C) / c[i]) * 100)
                                                                : 0;
                            mmVector[i].G = (mmVector[i].G > 1) ? (uint32_t) ((((float) mmVector[i].G) / c[i]) * 100)
                                                                : 0;
                        }
                    }
                }
            }
            cl.collection_processed = true;
            cl.maxCoverage = cMaxi;

            if (fixedMax > 0) {  // the user's scale: deeper coverage is drawn at the top
                cMaxi = fixedMax;
            }
            if (opts.log2_cov) {
                for (size_t i = 0; i < c.size(); ++i) {
                    if (c[i] > 0) { c[i] = std::log2(c[i]); }
                }
                cMax = std::log2((float)std::max(2, cMaxi));
            } else if (cMaxi < opts.max_coverage) {
                cMax = cMaxi;
            } else {
                cMax = (float) opts.max_coverage;
                cMaxi = (int) cMax;
            }
            // normalize to space available
            for (auto &i: c) {
                if (i > cMax) {
                    i = 0;
                } else {
                    i = ((1 - (i / cMax)) * covY) * 0.7;
                }
                i += yOffsetAll + covY_f;
            }
            int step;
            if (c.size() > 2000) {
                step = std::max(1, (int) (c.size() / 2000));
            } else {
                step = 1;
            }
            float startY = yOffsetAll + covY;
            float lastY = startY;
            double x = xOffset;

            path.reset();
            path.moveTo(x, lastY);
            for (size_t i = 0; i < c.size(); i += (size_t)step) {
                // Each step shows its deepest base, so a narrow peak is not lost between steps
                const size_t stop = std::min(c.size(), i + (size_t)step);
                const float y = *std::min_element(c.begin() + (long)i, c.begin() + (long)stop);
                path.lineTo(x, lastY);
                path.lineTo(x, y);
                lastY = y;
                x = xOffset + (double)stop * xScaling;
            }
            if (step > 1) path.lineTo(x - xScaling, lastY);
            path.lineTo(x - xScaling, yOffsetAll + covY);
            path.lineTo(xOffset, yOffsetAll + covY);
            path.close();
            canvas->drawPath(path.snapshot(), paint);

            if (draw_mismatch_info && cl.region->refSeq != nullptr) {
                const char *refSeq = cl.region->refSeq;
                float mmPosOffset, mmScaling;
                if ((int) mmVector.size() < 500) {
                    mmPosOffset = 0.05;
                    mmScaling = 0.9;
                } else {
                    mmPosOffset = 0;
                    mmScaling = 1;
                }
                float width;
                if ((int) mmVector.size() <= opts.snp_threshold) {
                    float mms = xScaling * mmScaling;
                    width = ((int)mmVector.size() < opts.snp_threshold) ? ((1. > mms) ? 1. : mms) : xScaling;
                } else {
                    width = xScaling;
                }

                int i = 0;
                int refSeqLen = cl.region->refSeqLen;
                for (const auto &mm: mmVector) {
                    float cum_h = 0;
                    float mm_h;
                    bool any_mm = false;
                    if (mm.A > 2) {
                        mm_h = (float) mm.A * 0.01 * (yOffsetAll + covY - c[i]);
                        rect.setXYWH(xOffset + (i * xScaling) + mmPosOffset, startY - cum_h - mm_h, width, mm_h);
                        canvas->drawRect(rect, theme.fcA);
                        cum_h += mm_h;
                        any_mm = true;
                    }
                    if (mm.C > 2) {
                        mm_h = (float) mm.C * 0.01 * (yOffsetAll + covY - c[i]);
                        rect.setXYWH(xOffset + (i * xScaling) + mmPosOffset, startY - cum_h - mm_h, width, mm_h);
                        canvas->drawRect(rect, theme.fcC);
                        cum_h += mm_h;
                        any_mm = true;
                    }
                    if (mm.T > 2) {
                        mm_h = (float) mm.T * 0.01 * (yOffsetAll + covY - c[i]);
                        rect.setXYWH(xOffset + (i * xScaling) + mmPosOffset, startY - cum_h - mm_h, width, mm_h);
                        canvas->drawRect(rect, theme.fcT);
                        cum_h += mm_h;
                        any_mm = true;
                    }
                    if (mm.G > 2) {
                        mm_h = (float) mm.G * 0.01 * (yOffsetAll + covY - c[i]);
                        rect.setXYWH(xOffset + (i * xScaling) + mmPosOffset, startY - cum_h - mm_h, width, mm_h);
                        canvas->drawRect(rect, theme.fcG);
                        cum_h += mm_h;
                        any_mm = true;
                    }
                    if (draw_reference_info && any_mm) {
                        mm_h = yOffsetAll + covY - c[i] - cum_h;
                        if (mm_h < 0.001 || (cum_h / (yOffsetAll + covY - c[i]) < 0.2)) {
                            i += 1;
                            continue;
                        }
                        const SkPaint *paint_ref;
                        if (i >= refSeqLen) {
                            break;
                        }
                        switch (refSeq[i]) {
                            case 'A':
                                paint_ref = &theme.fcA;
                                break;
                            case 'C':
                                paint_ref = &theme.fcC;
                                break;
                            case 'G':
                                paint_ref = &theme.fcG;
                                break;
                            case 'T':
                                paint_ref = &theme.fcT;
                                break;
                            case 'N':
                                paint_ref = &theme.fcN;
                                break;
                            case 'a':
                                paint_ref = &theme.fcA;
                                break;
                            case 'c':
                                paint_ref = &theme.fcC;
                                break;
                            case 'g':
                                paint_ref = &theme.fcG;
                                break;
                            case 't':
                                paint_ref = &theme.fcT;
                                break;
                            default:
                                paint_ref = &theme.fcCoverage;
                                break;
                        }
                        rect.setXYWH(xOffset + (i * xScaling) + mmPosOffset, startY - cum_h - mm_h, width, mm_h);
                        canvas->drawRect(rect, *paint_ref);
                    }
                    i += 1;
                }
            }

            auto drawTriangle = [&](int pos) {
                // Nudged down so the top edge stays inside the panel's clip area
                const float top = cl.paneTop + 4 * monitorScale;
                const float half = fonts.overlayHeight * 0.5f;
                const float x = (cl.xScaling * (float)(pos - cl.region->start)) + cl.xOffset;
                // No clip is set here, and only the panel is cleared between redraws, so a
                // triangle that would cross either side of the panel is not drawn
                if (x - half < cl.xOffset || x + half > cl.xOffset + cl.regionPixels) return;
                path.reset();
                path.moveTo(x - half, top);
                path.lineTo(x, top + fonts.overlayHeight);
                path.lineTo(x + half, top);
                path.close();
                canvas->drawPath(path.snapshot(), theme.fcMarkers);
            };
            auto drawMarker = [&](int first, int second) {
                drawTriangle(first);
                if (second > first + 1) drawTriangle(second);
            };
            for (const auto& mp : cl.region->markers) {
                drawMarker(mp.first, mp.second);
            }
            if (ctx.markers) {
                for (const auto& m : *ctx.markers) {
                    if (m.chrom == cl.region->chrom) {
                        drawMarker(m.start, m.end);
                    }
                }
            }

            std::snprintf(indelChars, sizeof(indelChars), "%d", cMaxi);

            sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(indelChars, fonts.overlay);
            canvas->drawTextBlob(blob, xOffset + 8 * monitorScale, covY_f + yOffsetAll + fonts.overlayHeight, theme.tcDel);
            path.reset();
            path.moveTo(xOffset, covY_f + yOffsetAll);
            path.lineTo(xOffset + 6 * monitorScale, covY_f + yOffsetAll);
            path.moveTo(xOffset, covY + yOffsetAll);
            path.lineTo(xOffset + 6 * monitorScale, covY + yOffsetAll);
            canvas->drawPath(path.snapshot(), theme.lcJoins);

            // Draw data labels when alignments are not shown
            if (opts.data_labels && !opts.alignments && cl.regionIdx == 0) {
                if (cl.name.empty()) {
                    std::filesystem::path fsp(bam_paths[cl.bamIdx]);
#if defined(_WIN32) || defined(_WIN64)
                    std::wstring ws = fsp.filename().wstring();  // keep the path temporary's buffer alive
                    std::string p(ws.begin(), ws.end());
                    cl.name = p;
#else
                    cl.name = fsp.filename();
#endif
                }
                if (!cl.name.empty()) {
                    const char * name_s = cl.name.c_str();
                    sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(name_s, fonts.overlay);
                    float text_width = fonts.overlay.measureText(name_s, cl.name.size(), SkTextEncoding::kUTF8);
                    rect.setXYWH(cl.xOffset - 20, cl.yOffset - fonts.overlayHeight * 3, text_width + 20 + 8 * monitorScale + 8 * monitorScale, fonts.overlayHeight * 2);
                    canvas->drawRect(rect, theme.bgPaint);
                    canvas->drawTextBlob(blob, cl.xOffset + 8 * monitorScale, cl.yOffset - fonts.overlayHeight * 1.6, theme.tcDel);
                }
            }
        }
    }

    inline void
    chooseFacecolors(const int mapq, const Segs::Align &a, const SkPaint *&faceColor, const Themes::BaseTheme &theme) {
        if (mapq == 0) {
            switch (a.orient_pattern) {
                case Segs::NORMAL:
                    faceColor = &theme.fcNormal0;
                    break;
                case Segs::DEL:
                    faceColor = &theme.fcDel0;
                    break;
                case Segs::INV_F:
                    faceColor = &theme.fcInvF0;
                    break;
                case Segs::INV_R:
                    faceColor = &theme.fcInvR0;
                    break;
                case Segs::DUP:
                    faceColor = &theme.fcDup0;
                    break;
                case Segs::TRA: {
                    int mate_idx = (a.delegate->core.tid + ((a.delegate->core.mtid >= 0) ? a.delegate->core.mtid : 0)) % 48;
                    if (mate_idx < 0) mate_idx += 48;
                    faceColor = &theme.mate_fc0[mate_idx];
                    break;
                }
            }
        } else {
            switch (a.orient_pattern) {
                case Segs::NORMAL:
                    faceColor = &theme.fcNormal;
                    break;
                case Segs::DEL:
                    faceColor = &theme.fcDel;
                    break;
                case Segs::INV_F:
                    faceColor = &theme.fcInvF;
                    break;
                case Segs::INV_R:
                    faceColor = &theme.fcInvR;
                    break;
                case Segs::DUP:
                    faceColor = &theme.fcDup;
                    break;
                case Segs::TRA: {
                    int mate_idx = (a.delegate->core.tid + ((a.delegate->core.mtid >= 0) ? a.delegate->core.mtid : 0)) % 48;
                    if (mate_idx < 0) mate_idx += 48;
                    faceColor = &theme.mate_fc[mate_idx];
                    break;
                }
            }
        }
    }

    // Categorical colours for 'colour-by <TAG>'. Integer values 1, 2, ... take the colours in
    // order (so HP 1 and 2 are always blue and orange); other values are hashed to a colour
    static constexpr std::array<std::array<uint8_t, 3>, 12> kTagColours = {{
        {66, 133, 214}, {232, 125, 44}, {52, 168, 104}, {196, 82, 160}, {218, 186, 46}, {62, 190, 206},
        {190, 70, 62}, {128, 122, 214}, {140, 170, 50}, {226, 120, 160}, {120, 96, 70}, {150, 150, 150}}};

    SkColor getTagColour(int i) {
        const auto &c = kTagColours[(size_t)i % kTagColours.size()];
        return SkColorSetRGB(c[0], c[1], c[2]);
    }

    struct TagPalette {
        std::array<SkPaint, kTagColours.size()> fc, fc0;  // mapq > 0 and mapq 0 (fainter, as the theme's)
        char tag[2]{0, 0};
        bool on{false};
    };

    static TagPalette makeTagPalette(const Themes::IniOptions &opts) {
        TagPalette pal;
        if (opts.colour_by_tag.size() != 2) return pal;
        pal.on = true;
        pal.tag[0] = opts.colour_by_tag[0];
        pal.tag[1] = opts.colour_by_tag[1];
        const U8CPU alpha = opts.theme.fcNormal.getAlpha(), alpha0 = opts.theme.fcNormal0.getAlpha();
        for (size_t i = 0; i < kTagColours.size(); ++i) {
            const auto &c = kTagColours[i];
            pal.fc[i] = opts.theme.fcNormal;
            pal.fc[i].setARGB(alpha, c[0], c[1], c[2]);
            pal.fc0[i] = opts.theme.fcNormal0;
            pal.fc0[i].setARGB(std::max<U8CPU>(alpha0, 60), c[0], c[1], c[2]);
        }
        return pal;
    }

    // Colour index for a read's tag value, or -1 when the read has no such tag
    int tagColourIndex(const bam1_t *b, const char tag[2]) {
        const uint8_t *aux = bam_aux_get(b, tag);
        if (!aux) return -1;
        const size_t n = kTagColours.size();
        auto hashed = [](const char *s, size_t len) {
            uint32_t h = 2166136261u;  // FNV-1a
            for (size_t i = 0; i < len; ++i) h = (h ^ (uint8_t) s[i]) * 16777619u;
            return (int)(h % kTagColours.size());
        };
        switch (bam_aux_type(aux)) {
            case 'c': case 'C': case 's': case 'S': case 'i': case 'I': {
                const int64_t v = bam_aux2i(aux);
                if (v >= 1) return (int)((v - 1) % (int64_t) n);
                const std::string s = std::to_string(v);
                return hashed(s.data(), s.size());
            }
            case 'A': {
                const char c = bam_aux2A(aux);
                return hashed(&c, 1);
            }
            case 'Z': case 'H': {
                const char *s = bam_aux2Z(aux);
                return s ? hashed(s, std::strlen(s)) : -1;
            }
            case 'f': case 'd': {
                const std::string s = std::to_string(bam_aux2f(aux));
                return hashed(s.data(), s.size());
            }
            default:
                return -1;
        }
    }

    inline void
    chooseEdgeColor(const int edge_type, const SkPaint *&edgeColor, const Themes::BaseTheme &theme) {
        if (edge_type == 2) {
            edgeColor = &theme.ecSplit;
        } else if (edge_type == 4) {
            edgeColor = &theme.ecSelected;
        } else {
            edgeColor = &theme.ecMateUnmapped;
        }
    }

    inline void
    drawRectangle(SkCanvas *const canvas, const float polygonH, const float yScaledOffset, const float start,
                  const float width, const SkPaint &faceColor, SkRect &rect) {
        rect.setXYWH(start, yScaledOffset, width, polygonH);
        canvas->drawRect(rect, faceColor);
    }

    static thread_local SkPoint points[5];

    // The WASM build links an older Skia (m133) whose span overloads are missing,
    // while m143 hides the pointer/count overloads behind SK_SUPPORT_UNSPANNED_APIS.
    inline void addClosedPolygon(SkPathBuilder &path, const SkPoint *pts, int count) {
#if SK_MILESTONE >= 143
        path.addPolygon({pts, static_cast<size_t>(count)}, true);
#else
        path.addPolygon(pts, count, true);
#endif
    }

    inline void drawLeftPointedRectangleNoEdge(SkCanvas *const canvas, const float polygonH, const float yScaledOffset, const float start,
                                         const float width, const float xOffset, const SkPaint &faceColor,
                                         SkPathBuilder &path, const float slop) {
        const float startX = start + xOffset;
        const float midY = yScaledOffset + (polygonH * 0.5);
        const float endY = yScaledOffset + polygonH;
        const float endX = start + width + xOffset;
        const float slopedStartX = start - slop + xOffset;
        points[0] = SkPoint::Make(startX, yScaledOffset);
        points[1] = SkPoint::Make(slopedStartX, midY);
        points[2] = SkPoint::Make(startX, endY);
        points[3] = SkPoint::Make(endX, endY);
        points[4] = SkPoint::Make(endX, yScaledOffset);
        path.reset();
        addClosedPolygon(path, points, 5);
        canvas->drawPath(path.snapshot(), faceColor);
    }

    inline void drawRightPointedRectangleNoEdge(SkCanvas *const canvas, const float polygonH, const float yScaledOffset, const float start,
                                          const float width, const float xOffset, const SkPaint &faceColor,
                                          SkPathBuilder &path, const float slop) {
        const float startX = start + xOffset;
        const float endY = yScaledOffset + polygonH;
        const float midY = yScaledOffset + (polygonH * 0.5);
        const float endX = start + width + xOffset;
        const float slopedEndX = endX + slop;
        points[0] = SkPoint::Make(startX, yScaledOffset);
        points[1] = SkPoint::Make(startX, endY);
        points[2] = SkPoint::Make(endX, endY);
        points[3] = SkPoint::Make(slopedEndX, midY);
        points[4] = SkPoint::Make(endX, yScaledOffset);
        path.reset();
        addClosedPolygon(path, points, 5);
        canvas->drawPath(path.snapshot(), faceColor);
    }

    inline void drawStrandChevrons(SkCanvas *const canvas, const float x0, const float x1, const float yMid,
                                   const float halfH, const int strand, const SkPaint &paint, const float spacing,
                                   const double referenceX, const float pixelsPerBase) {
        if ((strand != 1 && strand != 2) || x1 - x0 < spacing || halfH <= 0 || pixelsPerBase <= 0) {
            return;
        }
        const float dx = (strand == 1) ? -halfH * 0.7f : halfH * 0.7f;
        const float margin = halfH * 0.7f + paint.getStrokeWidth();
        // Snap the spacing to whole reference bases and keep its phase at genomic zero.
        // Reduce the origin before converting to screen coordinates to retain precision.
        const double step=std::ceil(double(spacing)/pixelsPerBase)*pixelsPerBase;
        const double phase=std::fmod(referenceX,step);
        SkPathBuilder chevrons;
        for (double cx = phase+std::ceil((x0+margin-phase)/step)*step; cx <= x1-margin; cx += step) {
            const float tipX = cx - dx * 0.5f;
            chevrons.moveTo(tipX + dx, yMid - halfH);
            chevrons.lineTo(tipX, yMid);
            chevrons.lineTo(tipX + dx, yMid + halfH);
        }
        canvas->drawPath(chevrons.snapshot(), paint);
    }

    // Where whole pixels fall on a canvas, for filling reads with crisp rows and smooth points
    struct PixelGrid {
        bool on{false};  // false for PDF and SVG, which have no pixels, and for scaled canvases
        float dx{0}, dy{0};
        explicit PixelGrid(SkCanvas *canvas) {
            const SkMatrix m = canvas->getTotalMatrix();
            on = canvas->getSurface() != nullptr && m.isTranslate();
            dx = m.getTranslateX();
            dy = m.getTranslateY();
        }
        // The pixel edge an unsmoothed fill would use
        float x(float v) const { return std::ceil(v + dx - 0.5f) - dx; }
        float y(float v) const { return std::ceil(v + dy - 0.5f) - dy; }
    };

    // Fills the read shape in 'points': corners 0 and 2 to 4 are square, and 'tip' is the point.
    // The square sides are put on whole pixels, so only the slopes are smoothed. Smoothing the
    // shape where it lies would blur the top and bottom of every row
    inline void fillPointedRead(SkCanvas *const canvas, SkPathBuilder &path, const SkPaint &faceColor,
                                const PixelGrid &grid, const int tip) {
        path.reset();
        if (!grid.on) {
            addClosedPolygon(path, points, 5);
            canvas->drawPath(path.snapshot(), faceColor);
            return;
        }
        SkPoint p[5];
        for (int i = 0; i < 5; ++i) p[i] = SkPoint::Make(grid.x(points[i].fX), grid.y(points[i].fY));
        const int base = tip == 1 ? 0 : 2;  // a corner on the pointed side
        p[tip].fX = p[base].fX + (points[tip].fX - points[base].fX);
        p[tip].fY = (p[0].fY + p[2].fY) * 0.5f;
        addClosedPolygon(path, p, 5);
        SkPaint smooth = faceColor;
        smooth.setAntiAlias(true);
        canvas->drawPath(path.snapshot(), smooth);
    }

    inline void drawLeftPointedRectangle(SkCanvas *const canvas, const float polygonH, const float yScaledOffset, const float start,
                                         const float width, const float xOffset, const SkPaint &faceColor,
                                         SkPathBuilder &path, const float slop, bool edged, const SkPaint &edgeColor,
                                         const PixelGrid &grid, const SkPaint *highlight = nullptr) {
        const float startX = start + xOffset;
        const float midY = yScaledOffset + (polygonH * 0.5);
        const float endY = yScaledOffset + polygonH;
        const float endX = start + width + xOffset;
        const float slopedStartX = start - slop + xOffset;
        points[0] = SkPoint::Make(startX, yScaledOffset);
        points[1] = SkPoint::Make(slopedStartX, midY);
        points[2] = SkPoint::Make(startX, endY);
        points[3] = SkPoint::Make(endX, endY);
        points[4] = SkPoint::Make(endX, yScaledOffset);
        fillPointedRead(canvas, path, faceColor, grid, 1);
        if (edged || highlight) {
            points[0].fY += 0.5;
            points[4].fY += 0.5;
            path.reset();
            addClosedPolygon(path, points, 5);
            const SkPath outline = path.snapshot();
            // a selected read: a heavy line first, then its split/mate edge on top, so both show
            if (highlight) canvas->drawPath(outline, *highlight);
            if (edged) canvas->drawPath(outline, edgeColor);
        }
    }

    inline void drawRightPointedRectangle(SkCanvas *const canvas, const float polygonH, const float yScaledOffset, float start,
                                          float width, const float xOffset, const SkPaint &faceColor,
                                          SkPathBuilder &path, const float slop, bool edged, const SkPaint &edgeColor,
                                          const PixelGrid &grid, const SkPaint *highlight = nullptr) {

        const float startX = start + xOffset;
        const float endY = yScaledOffset + polygonH;
        const float midY = yScaledOffset + (polygonH * 0.5);
        const float endX = start + width + xOffset;
        const float slopedEndX = endX + slop;
        points[0] = SkPoint::Make(startX, yScaledOffset);
        points[1] = SkPoint::Make(startX, endY);
        points[2] = SkPoint::Make(endX, endY);
        points[3] = SkPoint::Make(slopedEndX, midY);
        points[4] = SkPoint::Make(endX, yScaledOffset);
        fillPointedRead(canvas, path, faceColor, grid, 3);
        if (edged || highlight) {
            points[0].fY += 0.5;
            points[4].fY += 0.5;
            path.reset();
            addClosedPolygon(path, points, 5);
            const SkPath outline = path.snapshot();
            // a selected read: a heavy line first, then its split/mate edge on top, so both show
            if (highlight) canvas->drawPath(outline, *highlight);
            if (edged) canvas->drawPath(outline, edgeColor);
        }
    }

    inline void
    drawHLine(SkCanvas * const canvas, SkPathBuilder &path, const SkPaint &lc, const float startX, const float y, const float endX) {
        path.reset();
        path.moveTo(startX, y);
        path.lineTo(endX, y);
        canvas->drawPath(path.snapshot(), lc);
    }

    inline void
    drawIns(SkCanvas * const canvas, const float y0, const float start, const float yScaling, const float xOffset,
            const float yOffset, const SkPaint &faceColor, SkRect &rect, const float pH, const float overhang, const float width) {

        const float x = start + xOffset;
        const float y = y0 * yScaling;
        const float box_left = x - (width * 0.5);

        rect.setXYWH(box_left, y + yOffset, width, pH);
        canvas->drawRect(rect, faceColor);  // middle bar

        rect.setXYWH(box_left - overhang, yOffset + y, overhang + width + overhang, overhang);
        canvas->drawRect(rect, faceColor);  // top bar

        rect.setXYWH(box_left - overhang, yOffset + y + pH - overhang, overhang + width + overhang, overhang);
        canvas->drawRect(rect, faceColor);  // bottom bar

    }

    constexpr std::array<char, 256> make_lookup_ref_base() {
        std::array<char, 256> a{};
        for (auto& elem : a) {
            elem = 15;  // Initialize all elements to 15
        }
        a['A'] = 1; a['a'] = 1;
        a['C'] = 2; a['c'] = 2;
        a['G'] = 4; a['g'] = 4;
        a['T'] = 8; a['t'] = 8;
        a['N'] = 15; a['n'] = 15;
        return a;
    }
    constexpr std::array<char, 256> lookup_ref_base = make_lookup_ref_base();

    void update_A(Segs::Mismatches& elem) { elem.A += 1; }
    void update_C(Segs::Mismatches& elem) { elem.C += 1; }
    void update_G(Segs::Mismatches& elem) { elem.G += 1; }
    void update_T(Segs::Mismatches& elem) { elem.T += 1; }
    void update_pass(Segs::Mismatches& elem) {}  // For N bases

    // Lookup table for function pointers, initialized statically
    void (*lookup_table_mm[16])(Segs::Mismatches&) = {
            update_pass,     // 0
            update_A,        // 1
            update_C,        // 2
            update_pass,     // 3
            update_G,        // 4
            update_pass,     // 5
            update_pass,     // 6
            update_pass,     // 7
            update_T,        // 8
            update_pass,     // 9
            update_pass,     // 10
            update_pass,     // 11
            update_pass,     // 12
            update_pass,     // 13
            update_pass,     // 14
            update_pass      // 15
    };

    // Lookup table of pre-created text blobs
    // Per thread: headless -v export draws several plots at once, one per thread
    thread_local std::array<sk_sp<SkTextBlob>, 16> lookup_table_bam_textblobs;

    // Single base letters start on a whole pixel, so the same base looks the same everywhere
    static SkFont letterFont(const Themes::Fonts &fonts) {
        SkFont font = fonts.overlay;
        font.setSubpixel(false);
        return font;
    }

    void initializeTextBlobs(const Themes::Fonts &fonts) {
        // Nibble to text
        std::array<const char*, 16> lookup_table_bam_text = {
                "",     // 0
                "A",    // 1
                "C",    // 2
                "",     // 3
                "G",    // 4
                "",     // 5
                "",     // 6
                "",     // 7
                "T",    // 8
                "",     // 9
                "",     // 10
                "",     // 11
                "",     // 12
                "",     // 13
                "",     // 14
                "N"      // 15
        };
        // Only rebuild when the font changes; this used to run on every drawCollection call
        static thread_local SkFont builtFor;
        static thread_local bool built = false;
        if (built && builtFor == fonts.overlay) {
            return;
        }
        for (int i = 0; i < 16; i++) {
            lookup_table_bam_textblobs[i] = SkTextBlob::MakeFromString(
                lookup_table_bam_text[i], letterFont(fonts));
        }
        builtFor = fonts.overlay;
        built = true;
    }

    // Indel-length labels repeat heavily, so shape each length once per font
    const sk_sp<SkTextBlob>& indelLengthBlob(uint32_t length, const SkFont &font) {
        static thread_local ankerl::unordered_dense::map<uint32_t, sk_sp<SkTextBlob>> cache;
        static thread_local SkFont cachedFont;
        if (!(cachedFont == font) || cache.size() > 4096) {
            cache.clear();
            cachedFont = font;
        }
        auto it = cache.find(length);
        if (it == cache.end()) {
            char buf[16];
            auto res = std::to_chars(buf, buf + sizeof(buf) - 1, length);
            *res.ptr = '\0';
            it = cache.emplace(length, SkTextBlob::MakeFromString(buf, font)).first;
        }
        return it->second;
    }

    int countDigits(uint32_t number) {
        if (number < 10) return 1;
        if (number < 100) return 2;
        if (number < 1000) return 3;
        if (number < 10000) return 4;
        if (number < 100000) return 5;
        if (number < 1000000) return 6;
        if (number < 10000000) return 7;
        return 8;
    }

    void drawMismatchesNoMD(SkCanvas *const canvas, SkRect &rect, const Themes::BaseTheme &theme,
                       const Themes::Fonts &fonts, const Utils::Region *region,
                       const Segs::Align &align,
                       float width, float xScaling, float xOffset, float mmPosOffset, float yScaledOffset,
                       float pH, int l_qseq, std::vector<Segs::Mismatches> &mm_array,
                       bool &collection_processed, bool charFits, float textOffsetX, float textOffsetY) {
        if (!region->refSeq || align.blocks.empty() || mm_array.empty()) {
            collection_processed = true;
            return;
        }

        uint8_t *ptr_seq = bam_get_seq(align.delegate);
        if (ptr_seq == nullptr) return;

        uint8_t *ptr_qual = bam_get_qual(align.delegate);
        int refSeqLen = region->refSeqLen;

        // Pre-calculate constants used in loops
        const float precalculated_xOffset_mmPosOffset = xOffset + mmPosOffset;
        const float text_x_offset = textOffsetX;
        const float text_y_offset = textOffsetY;

        const auto backend = FindMismatches::selectedBackend();
        const auto& reference = FindMismatches::prepareReference(*region);
        const size_t cacheOffset = region->refSeqBuffer ? region->start - region->refBufferStart : 0;
        auto emit = [&](size_t i, size_t ref_idx, uint8_t bam_base) {
            float p = ref_idx * xScaling;
            uint32_t colorIdx = (l_qseq == 0) ? 10 : (ptr_qual[i] > 10) ? 10 : ptr_qual[i];
            rect.setXYWH(p + precalculated_xOffset_mmPosOffset, yScaledOffset, width, pH);
            canvas->drawRect(rect, theme.BasePaints[bam_base][colorIdx]);
            if (!collection_processed) lookup_table_mm[bam_base](mm_array[ref_idx]);
            if (charFits) {
                canvas->drawTextBlob(lookup_table_bam_textblobs[bam_base],
                    p + precalculated_xOffset_mmPosOffset + text_x_offset,
                    yScaledOffset + text_y_offset, theme.tcIns);
            }
        };
        for (const auto& blk : align.blocks) {
            uint32_t idx_start, idx_end;
            uint32_t pos_start;
            if ((int)blk.end < region->start) {
                continue;
            } else if ((int)blk.start >= region->end) {
                return;
            }
            if ((int)blk.start < region->start) {
                pos_start = region->start;
                idx_start = blk.seq_index + (pos_start - blk.start);
            } else {
                pos_start = blk.start;
                idx_start = blk.seq_index;
            }
            if ((int)blk.end < region->end) {
                idx_end = blk.seq_index + (blk.end - blk.start);
            } else {
                idx_end = (blk.seq_index + (blk.end - blk.start)) - (blk.end - region->end);
            }

            size_t ref_idx = pos_start - region->start;
            size_t available = std::min((size_t)refSeqLen, mm_array.size());
            if (ref_idx >= available || idx_start >= align.delegate->core.l_qseq) continue;
            size_t count = std::min({(size_t)(idx_end - idx_start), available - ref_idx,
                                    (size_t)align.delegate->core.l_qseq - idx_start});
            FindMismatches::scan(ptr_seq, reference, idx_start, cacheOffset + ref_idx, count,
                [&](size_t q, size_t r, uint8_t base) { emit(q, r - cacheOffset, base); }, backend);
        }
    }

    void drawMismatchesNoMD2(SkCanvas *const canvas, SkRect &rect, const Themes::BaseTheme &theme,
                            const Themes::Fonts &fonts, const Utils::Region *region,
                            const Segs::Align &align,
                            float width, float xScaling, float xOffset, float mmPosOffset, float yScaledOffset,
                            float pH, int l_qseq, std::vector<Segs::Mismatches> &mm_array,
                            bool &collection_processed) {
        if (mm_array.empty()) {
            collection_processed = true;
            return;
        }
        size_t mm_array_len = mm_array.size();

        uint32_t r_pos = align.pos;
        uint32_t cigar_l = align.delegate->core.n_cigar;
        uint8_t *ptr_seq = bam_get_seq(align.delegate);
        uint32_t *cigar_p = bam_get_cigar(align.delegate);
        auto *ptr_qual = bam_get_qual(align.delegate);

        if (cigar_l == 0 || ptr_seq == nullptr || cigar_p == nullptr) {
            return;
        }

        if (!region->refSeq) return;
        const char *refSeq = region->refSeq;
        uint32_t qseq_len = align.delegate->core.l_qseq;
        const uint32_t rlen = std::max(0, region->refSeqLen);
        const uint32_t rbegin = region->start;
        const uint32_t rend = region->end;
        uint32_t idx = 0, op, l;
        float p, precalculated_xOffset_mmPosOffset = xOffset + mmPosOffset; // Precalculate this sum

        for (uint32_t k = 0; k < cigar_l; k++) {
            op = cigar_p[k] & BAM_CIGAR_MASK;
            l = cigar_p[k] >> BAM_CIGAR_SHIFT;
            if (idx >= qseq_len) {  // shouldn't happen
                break;
            }
            if (r_pos >= rend) break;
            if ((op == BAM_CMATCH || op == BAM_CDIFF || op == BAM_CEQUAL) && r_pos < rbegin) {
                uint32_t skip = std::min(l, rbegin - r_pos);
                idx += skip; r_pos += skip; l -= skip;
            }
            switch (op) {
                case BAM_CMATCH:
                    for (uint32_t i = 0; i < l; ++i) {
                        int r_idx = (int) r_pos - rbegin;
                        if (r_idx < 0) {
                            idx += 1;
                            r_pos += 1;
                            continue;
                        }
                        if (r_idx >= (int) rlen) {
                            break;
                        }
                        if (r_pos - rbegin >= mm_array_len) {
                            break;
                        }

                        char ref_base;
                        char current_base = refSeq[r_idx];
                        ref_base = lookup_ref_base[(unsigned char)current_base];

                        char bam_base = bam_seqi(ptr_seq, idx);
                        if (bam_base != ref_base) {
                            p = (r_pos - rbegin) * xScaling;
                            uint32_t colorIdx = (l_qseq == 0) ? 10 : (ptr_qual[idx] > 10) ? 10 : ptr_qual[idx];
                            rect.setXYWH(p + precalculated_xOffset_mmPosOffset, yScaledOffset, width, pH);
                            canvas->drawRect(rect, theme.BasePaints[bam_base][colorIdx]);
                            if (!collection_processed) {
                                lookup_table_mm[(size_t)bam_base](mm_array[r_pos - rbegin]);
                            }
                        }
                        idx += 1;
                        r_pos += 1;
                    }
                    break;
                case BAM_CSOFT_CLIP:
                case BAM_CINS:
                    idx += l;
                    break;
                case BAM_CDEL:
                case BAM_CREF_SKIP:
                    r_pos += l;
                    break;
                case BAM_CDIFF:
                    for (uint32_t i = 0; i < l; ++i) {
                        if (r_pos >= rbegin && r_pos < rend && r_pos - rbegin < mm_array_len) {
                            char bam_base = bam_seqi(ptr_seq, idx);
                            p = (r_pos - rbegin) * xScaling;
                            uint32_t colorIdx = (l_qseq == 0) ? 10 : (ptr_qual[idx] > 10) ? 10 : ptr_qual[idx];
                            rect.setXYWH(p + precalculated_xOffset_mmPosOffset, yScaledOffset, width, pH);
                            canvas->drawRect(rect, theme.BasePaints[bam_base][colorIdx]);

                            if (!collection_processed) {
                                lookup_table_mm[(size_t) bam_base](mm_array[r_pos - rbegin]);
                            }
                        }
                        idx += 1;
                        r_pos += 1;
                    }
                    break;
                case BAM_CHARD_CLIP:
                    continue;
                default:
                    idx += l;
                    r_pos += l;
            }
        }
    }

    void drawBlock(const bool plotPointedPolygons, const bool pointLeft, const bool edged, const float s, const float width,
                   const float pointSlop, const float pH, const float yScaledOffset, const float xOffset,
                   SkCanvas *const canvas, SkPathBuilder &path, SkRect &rect, const SkPaint &faceColor, const SkPaint &edgeColor,
                   const PixelGrid &grid, const SkPaint *highlight = nullptr) {

        if (plotPointedPolygons) {
            if (pointLeft) {
                drawLeftPointedRectangle(canvas, pH, yScaledOffset, s, width,
                                         xOffset, faceColor, path, pointSlop, edged, edgeColor, grid, highlight);

            } else {
                drawRightPointedRectangle(canvas, pH, yScaledOffset, s, width,
                                          xOffset, faceColor, path, pointSlop, edged, edgeColor, grid, highlight);

            }
        } else {
            drawRectangle(canvas, pH, yScaledOffset, s  + xOffset, width, faceColor,rect);
            if (highlight) {  // a marked read keeps its outline when reads are plain rectangles
                canvas->drawRect(rect, *highlight);
            }
        }
    }

    void drawDeletionLine(SkCanvas *const canvas, SkPathBuilder &path, const Themes::IniOptions &opts,
                  const Themes::Fonts &fonts,
                  const int regionBegin, const int Y, const int regionLen, const int starti, int const lastEndi,
                  const float regionPixels, const float xScaling, const float yScaling, const float xOffset, const float yOffset,
                  std::vector<TextItem> &text, const bool indelTextFits, const float halfPolygonHeight,
                  const float monitorScale) {
        const int isize = starti - lastEndi;
        const int lastEnd = lastEndi - regionBegin;
        const int startRelative = starti - regionBegin;
        const int size = startRelative - lastEnd;
        if (size <= 0) {
            return;
        }
        const float delBegin = lastEnd * xScaling;
        const float delEnd = delBegin + (size * xScaling);
        const float yh = (Y * yScaling + yOffset) + halfPolygonHeight;
        if (isize >= opts.indel_length) {
            if (regionLen < 500000 && indelTextFits) {
                const int digits = countDigits(isize);
                const float textWidth = fonts.textWidths[digits - 1];
                const float textCenter = (lastEnd + size * 0.5f) * xScaling;
                const float textBegin = textCenter - (textWidth * 0.5f);
                const float textEnd = textBegin + textWidth;
                const float textYPosition = yh + (fonts.overlayHeight * 0.5f);
                text.emplace_back(
                    indelLengthBlob((uint32_t) isize, fonts.overlay),
                    textBegin + xOffset,
                    textYPosition
                );
                if (textBegin > delBegin) {
                    drawHLine(canvas, path, opts.theme.lcGap, delBegin + xOffset, yh, textBegin + xOffset);
                    drawHLine(canvas, path, opts.theme.lcGap, textEnd + xOffset, yh, delEnd + xOffset);
                }
            } else { // Draw dot or line without text
                if (delEnd - delBegin < 2) {
                    // A filled dot, a little wider than the line width, so large deletions stand out
                    SkPaint dotPaint = opts.theme.fcDelDot;
                    dotPaint.setStyle(SkPaint::kFill_Style);
                    dotPaint.setAntiAlias(true);
                    const float r = std::fmin(halfPolygonHeight, 1.5f * std::fmax(1.0f, monitorScale));
                    canvas->drawCircle(delBegin + xOffset, yh, r, dotPaint);
                } else {
                    drawHLine(canvas, path, opts.theme.lcGap, delBegin + xOffset, yh, delEnd + xOffset);
                }
            }
        } else if ((float)size * 2000.0f > (float)regionLen) { // Equivalent to size/regionLen > 0.0005, but avoids division
            drawHLine(canvas, path, opts.theme.lcGap, delBegin + xOffset, yh, delEnd + xOffset);
        }
    }

    // modPaints: the theme's ModPaints with the dot size set for this pane (see drawCollection)
    void drawMods(SkCanvas *const canvas, SkRect &rect, const std::array<std::array<SkPaint, 4>, 4> &modPaints,
                  const Utils::Region *region,
                  const Segs::Align &align,
                  const float width, const float xScaling, const float xOffset, const float mmPosOffset, const float yScaledOffset,
                  const float pH, const int l_qseq, const float monitorScale, const bool as_dots,
                  const bool show_unmodified) {
        if (align.any_mods.empty()) {
            return;
        }
        float precalculated_xOffset_mmPosOffset, h, top, middle, bottom, w;
        if (as_dots) {
            precalculated_xOffset_mmPosOffset = xOffset + mmPosOffset + (0.5 * xScaling);
            top = yScaledOffset + (pH * 0.3333);
            middle = yScaledOffset + pH - (pH * 0.5);
            bottom = yScaledOffset + pH - (pH * 0.3333);
        } else {
            precalculated_xOffset_mmPosOffset = xOffset + mmPosOffset;
            h = pH * 0.25;
            top = yScaledOffset + h;
            middle = top + h;
            bottom = top + h;
            w = std::fmax(monitorScale, xScaling);
        }

        auto mod_it = align.any_mods.begin();
        auto mod_end = align.any_mods.end();

        auto mc_paint = &modPaints[0];
        auto hmc_paint = &modPaints[1];
        auto other_paint = &modPaints[2];
        auto unmod_paint = &modPaints[3];
        // Each paint row holds four opacities; a call's probability (0-255) picks one, >> 6 giving 0-3
        // Unmodified bases sit in the row of the modification they were called against
        auto unmodY = [&](char type) { return type == 'm' ? top : (type == 'h' ? bottom : middle); };

        if (as_dots) {
            for (const auto& blk : align.blocks) {
                if ((int)blk.end < region->start) {
                    continue;
                } else if ((int)blk.start >= region->end) {
                    return;
                }
                int idx_start = blk.seq_index;
                int idx_end = blk.seq_index + (blk.end - blk.start);
                while (mod_it != mod_end && mod_it->index < idx_start) {
                    ++mod_it;
                }
                while (mod_it != mod_end && mod_it->index < idx_end) {
                    float x = ((((int)blk.start + (int)mod_it->index - idx_start) - region->start) * xScaling) + precalculated_xOffset_mmPosOffset;
                    if (x < 0) {
                        ++mod_it;
                        continue;
                    }
                    int n_mods = mod_it->n_mods;
                    for (size_t j=0; j < (size_t)n_mods; ++j) {
                        switch (mod_it->mods[j]) {
                            case 'm':  // 5mC
                                canvas->drawPoint(x, top, (*mc_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                            case 'h':  // 5hmC
                                canvas->drawPoint(x, bottom, (*hmc_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                            default:
                                canvas->drawPoint(x, middle, (*other_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                        }
                    }
                    if (show_unmodified && mod_it->unmod) {
                        canvas->drawPoint(x, unmodY(mod_it->unmod), (*unmod_paint)[ mod_it->unmod_qual >> 6 ]);
                    }
                    ++mod_it;
                }
            }
        } else {
            for (const auto& blk : align.blocks) {
                if ((int)blk.end < region->start) {
                    continue;
                } else if ((int)blk.start >= region->end) {
                    return;
                }
                int idx_start = blk.seq_index;
                int idx_end = blk.seq_index + (blk.end - blk.start);
                while (mod_it != mod_end && mod_it->index < idx_start) {
                    ++mod_it;
                }
                while (mod_it != mod_end && mod_it->index < idx_end) {
                    float x = ((((int)blk.start + (int)mod_it->index - idx_start) - region->start) * xScaling) + precalculated_xOffset_mmPosOffset;
                    if (x < 0) {
                        ++mod_it;
                        continue;
                    }
                    int n_mods = mod_it->n_mods;
                    for (size_t j=0; j < (size_t)n_mods; ++j) {
                        switch (mod_it->mods[j]) {
                            case 'm':  // 5mC
                                rect.setXYWH(x, top, w, h);
                                canvas->drawRect(rect, (*mc_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                            case 'h':  // 5hmC
                                rect.setXYWH(x, bottom, w, h);
                                canvas->drawRect(rect, (*hmc_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                            default:
                                rect.setXYWH(x, middle, w, h);
                                canvas->drawRect(rect, (*other_paint)[ mod_it->quals[j] >> 6 ]);
                                break;
                        }
                    }
                    if (show_unmodified && mod_it->unmod) {
                        rect.setXYWH(x, unmodY(mod_it->unmod), w, h);
                        canvas->drawRect(rect, (*unmod_paint)[ mod_it->unmod_qual >> 6 ]);
                    }
                    ++mod_it;
                }
            }
        }
    }

    void drawCollection(const Themes::IniOptions &opts, Segs::ReadCollection &cl,
                  SkCanvas *const canvas, const Themes::Fonts &fonts,
                  std::vector<std::string> &bam_paths, const drawContext& ctx, bool drawName) {
        // Row pitch, read height and arrow length belong to this collection's pane
        const float yScaling = cl.yScaling;
        const int linkOp = ctx.linkOp;
        const float pointSlop = cl.pointSlop;
        const float textDrop = cl.textDrop;
        const float pH = cl.pH;
        const float monitorScale = ctx.monitorScale;
        // Mod dots scale with this pane's read height, but stay big enough to see when rows are thin
        std::array<std::array<SkPaint, 4>, 4> modPaints;
        if (opts.parse_mods) {
            modPaints = opts.theme.ModPaints;
            float sw = std::fmax(std::fmin(pH * 0.333f, 6 * monitorScale), 2.5f * monitorScale);
            if (cl.fitted && pH < sw) sw = std::fmax(pH, 1.0f);  // fitted rows can be a pixel high: stay in the row
            for (auto &row : modPaints) {
                for (auto &paint : row) {
                    paint.setStrokeWidth(sw);
                }
            }
        }

        const Themes::BaseTheme &theme = opts.theme;
        // Pointers into the theme: avoids copy-assigning an SkPaint per read
        const SkPaint *faceColor = &theme.fcNormal;
        const SkPaint *edgeColor = &theme.ecMateUnmapped;

        SkRect rect;
        SkPathBuilder path;
        const PixelGrid grid(canvas);

        // Reused between calls to save allocations; per thread, as plots may be drawn in parallel
        static thread_local std::vector<TextItemIns> text_ins;
        static thread_local std::vector<TextItem> text_del;
        text_ins.clear();
        text_del.clear();
        // A selected read: a heavy line in the theme's selection colour, drawn under its split/mate edge
        SkPaint highlightPaint = theme.ecSelected;
        highlightPaint.setStyle(SkPaint::kStroke_Style);
        highlightPaint.setAntiAlias(true);
        highlightPaint.setStrokeWidth(std::fmax(2.0f, theme.ecSelected.getStrokeWidth()) * std::fmax(1.0f, monitorScale));
        // Reads on the path chosen in the Pangenome window: the selection colour let down part of
        // the way to the colour of a read, and thinner
        SkPaint pathPaint = highlightPaint;
        {
            const SkColor h = theme.ecSelected.getColor(), g = theme.fcNormal.getColor();
            pathPaint.setColor(SkColorSetARGB(255, (SkColorGetR(h) * 3 + SkColorGetR(g) * 2) / 5, (SkColorGetG(h) * 3 + SkColorGetG(g) * 2) / 5,
                                              (SkColorGetB(h) * 3 + SkColorGetB(g) * 2) / 5));
            pathPaint.setStrokeWidth(1.25f * std::fmax(1.0f, monitorScale));
        }

        const int regionBegin = cl.region->start;
        const int regionEnd = cl.region->end;
        const int regionLen = regionEnd - regionBegin;
        if (regionLen <= 0) {
            return;
        }

        const float xScaling = cl.xScaling;
        const float xOffset = cl.xOffset;
        const float yOffset = cl.yOffset;
        const float regionPixels = cl.regionPixels;

        const float halfPolygonHeight = pH * 0.5f;

        const float ins_block_h = std::fmin(pH * 0.3, monitorScale * 2);
        const float ins_block_w = std::fmax(ins_block_h, xScaling * 0.5);

        const int min_gap_size = 1 + (1 / (cl.regionPixels / regionLen));

        const bool plotSoftClipAsBlock = cl.plotSoftClipAsBlock;
        const bool plotPointedPolygons = cl.plotPointedPolygons;
        // A fitted pane's rows can be too thin for an outline, which would cover the rows beside it
        const bool drawEdges = cl.drawEdges && !(cl.fitted && pH < 3 * monitorScale);

        std::vector<Segs::Mismatches> &mm_vector = cl.mmVector;

        // Mismatch properties
        float mmPosOffset, mmScaling;
        if (regionLen < 500) {
            mmPosOffset = 0.05;
            mmScaling = 0.9;
        } else {
            mmPosOffset = 0;
            mmScaling = 1;
        }

        const float mms = xScaling * mmScaling;
        float mm_textOffsetX = 0;
        float mm_textOffsetY = 0;
        const float mm_width = (regionLen < 500000) ? ((1. > mms) ? 1. : mms) : xScaling;
        const bool mm_charFits = ( (fonts.overlayCharWidth + (monitorScale*2)) < mm_width - mmPosOffset) &
                    ( (fonts.overlayHeight < pH - (monitorScale)) );
        if (mm_charFits) {
            initializeTextBlobs(fonts);
            mm_textOffsetX = ((mm_width - mmPosOffset) / 2) - (fonts.overlayCharWidth / 2);
            mm_textOffsetY = (pH / 2) + (fonts.overlayHeight / 2);
        }

        cl.skipDrawingReads = true;
        const TagPalette tagPalette = makeTagPalette(opts);

        for (const auto &a: cl.readQueue) {
            int Y = a.y;
            assert (Y >= -2);
            if (Y < 0) {
                continue;
            }
            const bool indelTextFits = fonts.overlayHeight < yScaling;
            const int mapq = a.delegate->core.qual;
            const float yScaledOffset = (Y * yScaling) + yOffset;
            chooseFacecolors(mapq, a, faceColor, theme);
            if (tagPalette.on) {  // reads without the tag keep their usual colour
                const int ti = tagColourIndex(a.delegate, tagPalette.tag);
                if (ti >= 0) faceColor = mapq == 0 ? &tagPalette.fc0[ti] : &tagPalette.fc[ti];
            }
            bool pointLeft, edged;
            if (plotPointedPolygons) {
                pointLeft = (a.delegate->core.flag & 16) != 0;
            } else {
                pointLeft = false;
            }
            size_t nBlocks = a.blocks.size();
            if (nBlocks == 0) continue;  // no aligned bases
            const int edgeKind = a.edge_type & Segs::EDGE_KIND_MASK;
            if (drawEdges && edgeKind != 1) {
                edged = true;
                chooseEdgeColor(edgeKind, edgeColor, theme);
            } else {
                edged = false;
            }
            const SkPaint *highlight = (a.edge_type & Segs::EDGE_HIGHLIGHT) ? &highlightPaint
                                    : (a.edge_type & Segs::EDGE_PATH) ? &pathPaint : nullptr;
            double width, s, e; //, textW;
            int lastEnd = 1215752191;
            int starti = 0;
            size_t idx;

            // draw gapped
            if (nBlocks > 1) {
                idx = 1;
                size_t idx_begin = 0;
                for (; idx < nBlocks; ++idx) {
                    starti = (int) a.blocks[idx].start;
                    lastEnd = (int) a.blocks[idx - 1].end;
                    if (starti - lastEnd == 0) {
                        continue;  // insertion, draw over the top later on
                    }
                    if (starti - lastEnd >= min_gap_size) {
                        s = (double)a.blocks[idx_begin].start - regionBegin;
                        e = (double)a.blocks[idx - 1].end - regionBegin;
                        width = (e - s) * xScaling;
                        drawBlock(plotPointedPolygons, pointLeft, edged, (float) s * xScaling, (float) width,
                                  pointSlop, pH, yScaledOffset, xOffset, canvas, path, rect, *faceColor, *edgeColor, grid, highlight);
                        idx_begin = idx;
                    }
                }
                // Draw final block
                s = (double)a.blocks[idx_begin].start - regionBegin;
                e = (double)a.blocks[idx - 1].end - regionBegin;
                width = (e - s) * xScaling;
                drawBlock(plotPointedPolygons, pointLeft, edged, (float) s * xScaling, (float) width,
                          pointSlop, pH, yScaledOffset, xOffset, canvas, path, rect, *faceColor, *edgeColor, grid, highlight);
                idx_begin = idx;

                idx = 1;
                idx_begin = 0;
                float lastGapX = -1e9f;
                const float gapW = std::fmax(1.0f, monitorScale);
                // Cuts stay inside the read's border, so the outline still runs unbroken across them
                const float gapInset = std::fmin(pH * 0.25f,
                        std::fmax(monitorScale, highlight ? highlight->getStrokeWidth()
                                                          : edged ? edgeColor->getStrokeWidth() : 0.0f));
                for (; idx < nBlocks; ++idx) {
                    starti = (int) a.blocks[idx].start;
                    lastEnd = (int) a.blocks[idx - 1].end;
                    if (starti - lastEnd == 0) {
                        continue;  // insertion
                    }
                    if (lastEnd <= regionEnd && regionBegin <= starti) {
                        // Too small to split the read, so cut a thin gap where it is instead. Like
                        // insertions, short ones only appear once zoomed in past the small-indel threshold,
                        // and none appear when indels are switched off
                        if (starti - lastEnd < min_gap_size && opts.small_indel_threshold > 0 &&
                            (regionLen < opts.small_indel_threshold || starti - lastEnd >= opts.indel_length)) {
                            const float gx = (((float)(lastEnd + starti) * 0.5f) - (float)regionBegin) * xScaling + xOffset;
                            if (gx - lastGapX >= gapW) {  // one cut per pixel is enough
                                rect.setXYWH(gx - gapW * 0.5f, yScaledOffset + gapInset, gapW, pH - gapInset - gapInset);
                                canvas->drawRect(rect, theme.bgPaint);
                                lastGapX = gx;
                            }
                        }
                        drawDeletionLine(canvas, path, opts, fonts, regionBegin, Y, regionLen, starti, lastEnd,
                            regionPixels, xScaling, yScaling, xOffset, yOffset, text_del, indelTextFits, halfPolygonHeight,
                            monitorScale);
                    }
                }

            } else {
                s = (double)a.blocks[0].start - regionBegin;
                e = (double)a.blocks[0].end - regionBegin;
                width = (e - s) * xScaling;
                drawBlock(plotPointedPolygons, pointLeft, edged, (float) s * xScaling, (float) width,
                          pointSlop, pH, yScaledOffset, xOffset, canvas, path, rect, *faceColor, *edgeColor, grid, highlight);
            }

            // add soft-clip blocks
            const int start = (int) a.pos - regionBegin;
            const int end = (int) a.reference_end - regionBegin;
            auto l_qseq = (int) a.delegate->core.l_qseq;
            if (opts.soft_clip_threshold != 0) {
                if (a.left_soft_clip > 0) {
                    // Intersect the clip span with the viewport independently of
                    // BAM POS: the aligned start can already be past the right edge.
                    s = std::max(0, start - a.left_soft_clip);
                    e = std::min(start, regionLen);
                    width = (plotSoftClipAsBlock || l_qseq == 0) ? e - s : 0;
                    if (e > 0 && s < regionLen && width > 0) {
                        if (pointLeft && plotPointedPolygons) {
                            drawLeftPointedRectangle(canvas, pH, yScaledOffset, s * xScaling, width * xScaling,
                                                     xOffset, (mapq == 0) ? theme.fcSoftClip0 : theme.fcSoftClip,
                                                     path, pointSlop, false, *edgeColor, grid);
                        } else {
                            drawRectangle(canvas, pH, yScaledOffset, (s * xScaling) + xOffset, width * xScaling,
                                          (mapq == 0) ? theme.fcSoftClip0 : theme.fcSoftClip, rect);
                        }
                    }
                }
                if (a.right_soft_clip > 0) {
                    if (plotSoftClipAsBlock || l_qseq == 0) {
                        s = end;
                        width = (float) a.right_soft_clip;
                    } else {
                        s = end + a.right_soft_clip;
                        width = 0;
                    }
                    e = s + width;
                    if (s < 0) {
                        width += s;
                        s = 0;
                    }
                    if (e > regionLen) {
                        width = regionLen - s;
                        e = regionLen;
                    }
                    if (s < regionLen && e > 0) {
                        if (!pointLeft && plotPointedPolygons) {
                            drawRightPointedRectangle(canvas, pH, yScaledOffset, s * xScaling, width * xScaling,
                                                      xOffset, (mapq == 0) ? theme.fcSoftClip0 : theme.fcSoftClip, path,
                                                      pointSlop, false, *edgeColor, grid);
                        } else {
                            drawRectangle(canvas, pH, yScaledOffset, (s * xScaling) + xOffset, width * xScaling,
                                          (mapq == 0) ? theme.fcSoftClip0 : theme.fcSoftClip, rect);
                        }
                    }
                }
            }

            // add mismatches
            if (l_qseq == 0) {
                continue;
            }

            if (regionLen <= opts.snp_threshold) {
                drawMismatchesNoMD(canvas, rect, theme, fonts, cl.region, a, mm_width, xScaling, xOffset, mmPosOffset,
                                   yScaledOffset, pH, l_qseq, mm_vector, cl.collection_processed, mm_charFits, mm_textOffsetX, mm_textOffsetY);
            }

            // add insertions
            if (!a.any_ins.empty()) {
                for (auto &ins: a.any_ins) {
                    const float p = (ins.pos - regionBegin) * xScaling;
                    if (!cl.expandedInsPos.empty() &&  // opened as a gap: its bases are drawn there
                        std::find(cl.expandedInsPos.begin(), cl.expandedInsPos.end(), (int)ins.pos) != cl.expandedInsPos.end()) {
                        continue;
                    }
                    if (0 <= p && p < regionPixels) {
                        if (ins.length >= (uint32_t) opts.indel_length) {
                            if (regionLen < 500000 && indelTextFits) {  // line and text
                                const int sl = countDigits(ins.length);
                                text_ins.emplace_back() = {indelLengthBlob(ins.length, fonts.overlay),
                                                           p + mm_textOffsetX + xOffset,  // x
                                                           yScaledOffset - textDrop, // y
                                                           yScaledOffset,  // box_y
                                                           fonts.textWidths[sl - 1]};

                            } else {  // line only
                                drawIns(canvas, Y, p, yScaling, xOffset, yOffset, theme.fcIns, rect, pH, ins_block_h, ins_block_w);
                            }
                        } else if (regionLen < opts.small_indel_threshold) {  // line only
                            drawIns(canvas, Y, p, yScaling, xOffset, yOffset, theme.fcIns, rect, pH, ins_block_h, ins_block_w);
                        }
                    }
                }
            }
            // add soft-clips
            if (!plotSoftClipAsBlock) {
                uint8_t *ptr_seq = bam_get_seq(a.delegate);
                uint8_t *ptr_qual = bam_get_qual(a.delegate);
                if (a.right_soft_clip > 0) {
                    int pos = (int) a.reference_end - regionBegin;
                    if (pos < regionLen && a.cov_end > regionBegin) {
                        const int opLen = (int) a.right_soft_clip;
                        int skip = std::max(0, -pos);
                        int first = l_qseq - opLen + std::min(skip, opLen);
                        int last = l_qseq - opLen + std::min(opLen, regionLen - pos);
                        pos += first - (l_qseq - opLen);
                        for (int idx = first; idx < last; ++idx) {
                            const float p = pos * xScaling;
                            const uint8_t base = bam_seqi(ptr_seq, idx);
                            const uint8_t qual = ptr_qual[idx];
                            const int colorIdx = (l_qseq == 0) ? 10 : (qual > 10) ? 10 : qual;
                            rect.setXYWH(p + xOffset + mmPosOffset, yScaledOffset, xScaling * mmScaling, pH);
                            canvas->drawRect(rect, theme.BasePaints[base][colorIdx]);
                            if (mm_charFits) {
                                canvas->drawTextBlob(lookup_table_bam_textblobs[(int)base],
                                                   p + xOffset + mmPosOffset + mm_textOffsetX,
                                                   yScaledOffset + mm_textOffsetY,
                                                   theme.tcIns);
                            }
                            pos += 1;
                        }
                    }
                }
                if (a.left_soft_clip > 0) {
                    const int opLen = (int) a.left_soft_clip;
                    int pos = (int) a.pos - regionBegin - opLen;
                    int first = std::min(opLen, std::max(0, -pos));
                    int last = std::min(opLen, regionLen - pos);
                    pos += first;
                    for (int idx = first; idx < last; ++idx) {
                        const float p = pos * xScaling;
                        const uint8_t base = bam_seqi(ptr_seq, idx);
                        const uint8_t qual = ptr_qual[idx];
                        const int colorIdx = (l_qseq == 0) ? 10 : (qual > 10) ? 10 : qual;
                        rect.setXYWH(p + xOffset + mmPosOffset, yScaledOffset, xScaling * mmScaling, pH);
                        canvas->drawRect(rect, theme.BasePaints[base][colorIdx]);
                        if (mm_charFits) {
                            canvas->drawTextBlob(lookup_table_bam_textblobs[(int)base],
                                               p + xOffset + mmPosOffset + mm_textOffsetX,
                                               yScaledOffset + mm_textOffsetY,
                                               theme.tcIns);
                        }
                        pos += 1;
                    }
                }
            }
            // Add modifications
            if (opts.parse_mods && regionLen <= opts.mod_threshold) {
                drawMods(canvas, rect, modPaints, cl.region, a, (float) width, xScaling, xOffset, mmPosOffset,
                         yScaledOffset, pH, l_qseq, monitorScale, regionLen <= 20000, opts.mods_unmodified);
            }
        }
        // draw text deletions + insertions
        for (const auto &t : text_del) {
            canvas->drawTextBlob(t.text.get(), t.x + (monitorScale * 0.5), t.y, theme.tcDel);
        }
        for (const auto &t : text_ins) {
            rect.setXYWH(t.x - monitorScale, t.box_y, t.box_w, pH);  // middle
            canvas->drawRect(rect, theme.fcIns);
            rect.setXYWH(t.x - monitorScale - ins_block_h, t.box_y, t.box_w + ins_block_h + ins_block_h, ins_block_h);  // top
            canvas->drawRect(rect, theme.fcIns);
            rect.setXYWH(t.x - monitorScale - ins_block_h, t.box_y + pH - ins_block_h, t.box_w + ins_block_h + ins_block_h, ins_block_h);  // bottom
            canvas->drawRect(rect, theme.fcIns);
            canvas->drawTextBlob(t.text.get(), t.x, t.y + pH, theme.tcIns);
        }

        // draw connecting lines between linked alignments
        if (linkOp > 0) {
            if (!cl.linked.empty()) {
                const Segs::map_t &lm = cl.linked;
                SkPaint paint;
                const float offsety = (yScaling * 0.5) + cl.yOffset;
                for (auto const &keyVal: lm) {
                    const std::vector<Segs::Align *> &ind = keyVal.second;
                    const int size = (int) ind.size();
                    if (size > 1) {
                        const float max_x = cl.xOffset + (((float) cl.region->end - (float) cl.region->start) * cl.xScaling);

                        for (int jdx = 0; jdx < size - 1; ++jdx) {

                            const Segs::Align *segA = ind[jdx];
                            const Segs::Align *segB = ind[jdx + 1];

                            if (segA->y == -1 || segB->y == -1 || segA->blocks.empty() ||
                                segB->blocks.empty() ||
                                (segA->delegate->core.tid != segB->delegate->core.tid)) { continue; }

                            const Segs::Align *leftSeg = (segA->blocks.front().start <= segB->blocks.front().start) ? segA : segB;
                            const Segs::Align *rightSeg = (leftSeg == segA) ? segB : segA;
                            // From the end of the left read to the start of the right one, soft-clips included
                            // when they are drawn, so the line does not run over them
                            const bool clips = opts.soft_clip_threshold != 0;
                            const long cstart = leftSeg->blocks.back().end + (clips ? leftSeg->right_soft_clip : 0);
                            const long cend = rightSeg->blocks.front().start - (clips ? rightSeg->left_soft_clip : 0);
                            if (cstart >= cend) { continue; }
                            double x_a = ((double) cstart - (double) cl.region->start) * cl.xScaling;
                            double x_b = ((double) cend - (double) cl.region->start) * cl.xScaling;

                            x_a = (x_a < 0) ? 0 : x_a;
                            x_b = (x_b < 0) ? 0 : x_b;
                            x_a += cl.xOffset;
                            x_b += cl.xOffset;
                            x_a = (x_a > max_x) ? max_x : x_a;
                            x_b = (x_b > max_x) ? max_x : x_b;

                            const float y = ((float) segA->y * yScaling) + offsety;

                            switch (segA->orient_pattern) {
                                case Segs::DEL:
                                    paint = theme.fcDel;
                                    break;
                                case Segs::DUP:
                                    paint = theme.fcDup;
                                    break;
                                case Segs::INV_F:
                                    paint = theme.fcInvF;
                                    break;
                                case Segs::INV_R:
                                    paint = theme.fcInvR;
                                    break;
                                default:
                                    paint = theme.fcNormal;
                                    break;
                            }
                            paint.setStyle(SkPaint::kStroke_Style);
                            paint.setStrokeWidth(monitorScale);
                            path.reset();
                            path.moveTo(x_a, y);
                            path.lineTo(x_b, y);
                            canvas->drawPath(path.snapshot(), paint);
                        }
                    }
                }
            }
        }

        // Group boundaries (strand, haplotype ...) use the same reserved rows as the packing code.
        const Utils::SortType sortGroup = Utils::sortGroup(cl.region->sortOption);
        if (regionLen < opts.low_memory && !opts.tlen_yscale &&
            sortGroup != Utils::SortType::NONE &&
            !cl.sortLevels.empty() && yScaling > 0) {
            const int groups = (int)cl.sortLevels.size();
            SkPaint separator = theme.tcLabels;
            separator.setAlphaf(0.35f);
            separator.setStyle(SkPaint::kStroke_Style);
            separator.setStrokeWidth(monitorScale);
            const SkScalar dashes[] = {4 * monitorScale, 4 * monitorScale};
            #if SK_MILESTONE >= 143
            separator.setPathEffect(SkDashPathEffect::Make({dashes, 2}, 0));
#else
            separator.setPathEffect(SkDashPathEffect::Make(dashes, 2, 0));
#endif
            SkPaint label = theme.tcLabels;
            label.setAlphaf(0.7f);
            for (int group = 0; group < groups; ++group) {
                const int rowsShown = cl.rowLimit(opts.ylim);
                const int row = group * rowsShown / groups;
                const float top = yOffset + row * yScaling;
                if (group > 0) {
                    const int previous = (group - 1) * rowsShown / groups;
                    const bool gap = row - previous >= 3;
                    const float lineY = top - (gap ? yScaling * 0.5f : (yScaling - pH) * 0.5f);
                    canvas->drawLine(xOffset, lineY, xOffset + regionPixels, lineY, separator);
                }
                const std::string text = Utils::isTagSort(sortGroup) ? cl.tagGroups.label(cl.sortLevels[group])
                                                                     : Utils::sortGroupLabel(sortGroup, cl.sortLevels[group]);
                // Omit labels when the group is too short to fit the text.
                const int endRow = (group + 1) * rowsShown / groups;
                if ((endRow - row) * yScaling < fonts.overlayHeight + 4 * monitorScale) continue;
                const float width = fonts.overlay.measureText(text.data(), text.size(), SkTextEncoding::kUTF8);
                if (width + 8 * monitorScale > regionPixels) continue;
                const float clear = width + 8 * monitorScale + ctx.hintSpace <= regionPixels ? ctx.hintSpace : 0;
                const float x = xOffset + regionPixels - width - 4 * monitorScale - clear;
                rect.setXYWH(x - 2 * monitorScale, top + monitorScale,
                             width + 4 * monitorScale, fonts.overlayHeight + 3 * monitorScale);
                canvas->drawRect(rect, theme.bgPaint);
                canvas->drawTextBlob(SkTextBlob::MakeFromString(text.c_str(), fonts.overlay),
                                     x, top + fonts.overlayHeight + monitorScale, label);
            }
        }

        if (drawName) drawCollectionName(opts, cl, canvas, fonts, bam_paths, ctx);
    }

    void drawCollectionName(const Themes::IniOptions &opts, Segs::ReadCollection &cl, SkCanvas *const canvas,
                            const Themes::Fonts &fonts, std::vector<std::string> &bam_paths, const drawContext& ctx) {
        const float monitorScale = ctx.monitorScale;
        const Themes::BaseTheme &theme = opts.theme;
        SkRect rect;
        // Draw data labels
        if (opts.data_labels && cl.regionIdx == 0) {
            if (cl.name.empty()) {
                std::filesystem::path fsp(bam_paths[cl.bamIdx]);
#if defined(_WIN32) || defined(_WIN64)
                std::wstring ws = fsp.filename().wstring();  // keep the path temporary's buffer alive
                std::string p(ws.begin(), ws.end());
                cl.name = p;
#else
                cl.name = fsp.filename();
#endif
            }
            if (!cl.name.empty()) {
                const char * name_s = cl.name.c_str();
                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(name_s, fonts.overlay);
                const float text_width = fonts.overlay.measureText(name_s, cl.name.size(), SkTextEncoding::kUTF8);
                float ypos = cl.yOffset + monitorScale * 4;
                rect.setXYWH(cl.xOffset + monitorScale * 4, ypos, text_width + 8 * monitorScale, fonts.overlayHeight * 2);
                float rr = 2.5*monitorScale;
                canvas->drawRoundRect(rect, rr, rr, theme.bgPaint);
                canvas->drawRoundRect(rect, rr, rr, theme.lcLabel);
                canvas->drawTextBlob(blob, cl.xOffset + 8 * monitorScale, ypos + (fonts.overlayHeight * 1.33), theme.tcDel);
            }
        }
    }

    // Forward declaration: used by drawRef before its definition below.
    static void drawStrandArrowIcon(SkCanvas* canvas, float x, float y, float size, bool forward,
                                    const SkPaint& paint);

    // Complement of a reference base (A<->T, C<->G), keeping case; anything else unchanged.
    static inline char complementBase(char c) {
        switch (c) {
            case 'A': return 'T';
            case 'T': return 'A';
            case 'C': return 'G';
            case 'G': return 'C';
            case 'a': return 't';
            case 't': return 'a';
            case 'c': return 'g';
            case 'g': return 'c';
            default: return c;
        }
    }

    bool strandArrowShown(const std::vector<Utils::Region> &regions, const drawContext& ctx) {
        if (ctx.show_translation) {
            return true;
        }
        for (const auto &rgn : regions) {  // drawRef draws the sequence below 20 kb
            const int size = rgn.end - rgn.start;
            if (rgn.refSeq != nullptr && size > 0 && size < 20000) {
                return true;
            }
        }
        return false;
    }

    void drawRef(const Themes::IniOptions &opts,
                 std::vector<Utils::Region> &regions,
                 SkCanvas *const canvas, const Themes::Fonts &fonts, const drawContext& ctx) {
        const float refSpace = ctx.refSpace;
        const float gap = ctx.gap;
        if (regions.empty()) {
            return;
        }
        SkRect rect;
        static const SkPaint defaultPaint;
        const SkPaint *faceColor = &defaultPaint;  // pointer into the theme: no SkPaint copy per base
        const Themes::BaseTheme &theme = opts.theme;
        const float textW = fonts.overlayWidth;
        int index = 0;
        const float refBaselineShift = ctx.show_translation ? ctx.translationTrackHeight : 0.0f;
        const double mmPosOffset = refSpace - refRowHeight(fonts) - (gap*0.25) - refBaselineShift;
        const float yp = refSpace - (gap*0.25) - refBaselineShift;
        const float boxHeight = refRowHeight(fonts);
        const bool complement = !opts.forward_strand;  // the - strand is shown
        for (auto &rgn: regions) {

            const int size = rgn.end - rgn.start;
            if (size <= 0) {
                continue;
            }
            const double regionW = (double) ctx.colWidth((size_t) index);
            const double xPixels = regionW - gap - gap;
            const float minLetterSize = (textW > 0) ? ctx.colWidth((size_t) index) / textW : 0;
            const double xScaling = xPixels / size;
            const char *ref = rgn.refSeq;
            if (ref == nullptr) {
                ++index;
                continue;
            }
            double mmScaling;
            if (size < 250) {
                mmScaling = 0.9 * xScaling;
            } else {
                mmScaling = 1 * xScaling;
            }
            double i = (double) ctx.colLeft((size_t) index);
            i += gap;
            if (textW > 0 && (float) size < minLetterSize && fonts.overlayHeight <= refSpace * 1.35) {
                const double v = (xScaling - textW) * 0.5;
                std::array<sk_sp<SkTextBlob>, 256> letterBlobs;  // one shaped blob per distinct base letter

                const char* refEnd = ref + rgn.refSeqLen;
                while (ref < refEnd) {
                    const char base = complement ? complementBase(*ref) : *ref;
                    switch ((unsigned int) base) {
                        case 65:
                            faceColor = &theme.fcA;
                            break;
                        case 67:
                            faceColor = &theme.fcC;
                            break;
                        case 71:
                            faceColor = &theme.fcG;
                            break;
                        case 78:
                            faceColor = &theme.fcN;
                            break;
                        case 84:
                            faceColor = &theme.fcT;
                            break;
                        case 97:
                            faceColor = &theme.fcA;
                            break;
                        case 99:
                            faceColor = &theme.fcC;
                            break;
                        case 103:
                            faceColor = &theme.fcG;
                            break;
                        case 110:
                            faceColor = &theme.fcN;
                            break;
                        case 116:
                            faceColor = &theme.fcT;
                            break;
                    }
                    sk_sp<SkTextBlob> &blob = letterBlobs[(unsigned char) base];
                    if (!blob) {
                        blob = SkTextBlob::MakeFromText(&base, 1, letterFont(fonts), SkTextEncoding::kUTF8);
                    }
                    canvas->drawTextBlob(blob, i + v, yp, *faceColor);
                    i += xScaling;
                    ++ref;
                }
            } else if (size < 20000) {
                const char* refEnd = ref + rgn.refSeqLen;
                while (ref < refEnd) {
                    rect.setXYWH(i, mmPosOffset, mmScaling, boxHeight);
                    switch ((unsigned int) (complement ? complementBase(*ref) : *ref)) {
                        case 65:
                            canvas->drawRect(rect, theme.fcA);
                            break;
                        case 67:
                            canvas->drawRect(rect, theme.fcC);
                            break;
                        case 71:
                            canvas->drawRect(rect, theme.fcG);
                            break;
                        case 78:
                            canvas->drawRect(rect, theme.fcN);
                            break;
                        case 84:
                            canvas->drawRect(rect, theme.fcT);
                            break;
                        case 97:
                            canvas->drawRect(rect, theme.fcA);
                            break;
                        case 99:
                            canvas->drawRect(rect, theme.fcC);
                            break;
                        case 103:
                            canvas->drawRect(rect, theme.fcG);
                            break;
                        case 110:
                            canvas->drawRect(rect, theme.fcN);
                            break;
                        case 116:
                            canvas->drawRect(rect, theme.fcT);
                            break;
                    }
                    i += xScaling;
                    ++ref;
                }
            }
            index += 1;
        }

        // Strand triangle next to the reference track: the strand shown, for the reference
        // and the translation track. Clicking it switches strand (GwPlot::mouseButton).
        if (strandArrowShown(regions, ctx)) {
            const float arrowSize = std::min(fonts.overlayHeight, gap * 0.7f);
            const float arrowX = (gap - arrowSize) * 0.5f;
            const float arrowY = (float)mmPosOffset + (boxHeight - arrowSize) * 0.5f;
            // Background box masks the reference genome underneath the arrow.
            SkRect arrowBg;
            arrowBg.setXYWH(arrowX - 1, arrowY - 1, arrowSize + 2, arrowSize + 2);
            canvas->drawRect(arrowBg, theme.bgPaint);
            drawStrandArrowIcon(canvas, arrowX, arrowY, arrowSize, ctx.forward_strand, theme.lcJoins);
        }
    }

    static void drawStrandArrowIcon(SkCanvas* canvas, float x, float y, float size, bool forward,
                                    const SkPaint& paint) {
        SkPaint fillPaint = paint;
        fillPaint.setStyle(SkPaint::kFill_Style);
        SkPathBuilder path;
        const float midY = y + size * 0.5f;
        const float endX = x + size;
        const float endY = y + size;
        if (forward) {
            path.moveTo(x, y);
            path.lineTo(endX, midY);
            path.lineTo(x, endY);
        } else {
            path.moveTo(endX, y);
            path.lineTo(x, midY);
            path.lineTo(endX, endY);
        }
        path.close();
        canvas->drawPath(path.snapshot(), fillPaint);
    }

    void drawTranslationTrack(const Themes::IniOptions &opts,
                              std::vector<Utils::Region> &regions,
                              SkCanvas *const canvas, const Themes::Fonts &fonts,
                              const drawContext& ctx,
                              int hover_frame, bool hover_active) {
        if (!ctx.show_translation || regions.empty()) {
            return;
        }

        const float gap = ctx.gap;
        const float monitorScale = ctx.monitorScale;
        const Themes::BaseTheme &theme = opts.theme;
        const int picked = ctx.translationFrames & 7;
        const TranslationLayout L = translationLayout(ctx.refSpace - ctx.translationTrackHeight, fonts, gap,
                                                      monitorScale, picked);

        const float minCodonTextWidth = fonts.overlayWidth * 1.2f;

        // With none picked, one frame (hovered, or the set frame) is emphasised and written below
        int activeFrame = opts.translation_frame;
        if (!picked && hover_frame >= 0 && hover_active) {
            activeFrame = hover_frame;
        }
        auto isPicked = [&](int f) { return (picked & (1 << f)) != 0; };
        auto emphasised = [&](int f) { return picked ? isPicked(f) : f == activeFrame; };
        // The frame whose codon boundaries are ticked above the lanes
        int tickFrame = activeFrame;
        if (picked) for (int f = 2; f >= 0; --f) if (isPicked(f)) tickFrame = f;

        // Frame of the codon starting at genomic position g is (g - 1) mod 3
        auto mod3 = [](int v) { int m = v % 3; return (m < 0) ? m + 3 : m; };

        const float tickY = L.lanesTop() - gap * 0.5f;
        const float tickLen = monitorScale * 5.0f;
        SkPaint tickPaint = theme.lcCodonTick;
        tickPaint.setStrokeWidth(3.0f * monitorScale);

        // Letters in a tall lane sit on the lane's background, or on a start or stop codon's colour
        auto contrastOn = [&](const SkPaint &bgPaint) {
            const SkColor c = bgPaint.getColor();
            const float lum = 0.299f * SkColorGetR(c) + 0.587f * SkColorGetG(c) + 0.114f * SkColorGetB(c);
            SkPaint p;
            p.setAntiAlias(true);
            p.setColor(lum > 150 ? SkColorSetRGB(20, 24, 32) : SK_ColorWHITE);
            return p;
        };
        const SkColor bgc = theme.bgPaint.getColor();
        const bool darkBg = 0.299f * SkColorGetR(bgc) + 0.587f * SkColorGetG(bgc) + 0.114f * SkColorGetB(bgc) < 128;
        SkPaint shade;  // every other codon in a tall lane
        shade.setColor(darkBg ? SK_ColorWHITE : SK_ColorBLACK);
        shade.setAlphaf(darkBg ? 0.07f : 0.05f);
        SkFontMetrics metrics;
        fonts.overlay.getMetrics(&metrics);
        const float capH = metrics.fCapHeight > 0 ? metrics.fCapHeight : fonts.overlayHeight * 0.7f;

        SkRect rect;
        char triplet[4];
        int regionIdx = 0;
        for (auto &rgn : regions) {
            const int size = rgn.end - rgn.start;
            if (size <= 0 || rgn.refSeq == nullptr) {
                regionIdx += 1;
                continue;
            }
            // Only show translation when the reference sequence is also being drawn.
            if (size >= 20000) {
                regionIdx += 1;
                continue;
            }
            const double xPixels = std::max(0.0, (double) ctx.colWidth((size_t) regionIdx) - gap - gap);
            const double xScaling = xPixels / size;
            const double codonW = xScaling * 3.0;
            const double regionX = (double) ctx.colLeft((size_t) regionIdx) + gap;
            const float laneW = (float)xPixels;
            const bool letters = codonW >= minCodonTextWidth;
            auto triplet_at = [&](int idx0) {
                if (opts.forward_strand) Parse::fillTriplet(rgn.refSeq, idx0, idx0 + 1, idx0 + 2, triplet);
                else Parse::fillTripletRevComp(rgn.refSeq, idx0, idx0 + 1, idx0 + 2, triplet);
            };
            auto codonsOf = [&](int f, auto &&fn) {  // each whole codon of frame f in view
                for (int g = rgn.start + mod3(f + 1 - rgn.start); g + 2 < rgn.end && g - rgn.start + 2 < rgn.refSeqLen; g += 3) {
                    fn(g, g - rgn.start);
                }
            };

            // Clip to this pane, so codons straddling the right edge don't bleed into the next pane
            canvas->save();
            rect.setXYWH((float)regionX, L.top, laneW, ctx.translationTrackHeight);
            canvas->clipRect(rect);

            for (int f = 0; f < 3; ++f) {
                const float laneY = L.laneTop[f], laneH = L.laneH[f];
                const bool strong = emphasised(f);
                // Lane background: emphasised lanes stand out, the others stay faint
                SkPaint lanePaint = theme.fcCodonOther;
                lanePaint.setAlpha(isPicked(f) ? 45 : strong ? 70 : 14);
                rect.setXYWH((float)regionX, laneY, laneW, laneH);
                canvas->drawRect(rect, lanePaint);
                if (strong) {
                    SkPaint activeBg = theme.bgCodonSelected;
                    activeBg.setAlpha(isPicked(f) ? 55 : 85);
                    canvas->drawRect(rect, activeBg);
                }
                if (isPicked(f)) {
                    // A picked frame: every codon is a cell, shaded alternately, holding its amino acid
                    int k = 0;
                    codonsOf(f, [&](int g, int idx0) {
                        triplet_at(idx0);
                        const bool isStart = Parse::isStartCodon(triplet), isStop = Parse::isStopCodon(triplet);
                        rect.setXYWH((float)(regionX + idx0 * xScaling), laneY, (float)codonW, laneH);
                        const SkPaint *cell = nullptr;
                        if (isStart) cell = &theme.fcCodonStart;
                        else if (isStop) cell = &theme.fcCodonStop;
                        if (cell) {
                            SkPaint p = *cell;
                            p.setAlpha(220);
                            canvas->drawRect(rect, p);
                        } else if (k % 2 == 1) {
                            canvas->drawRect(rect, shade);
                        }
                        if (letters) {
                            const char *aa = Parse::translateCodon(triplet, opts.translation_code);
                            const float tw = fonts.overlay.measureText(aa, 1, SkTextEncoding::kUTF8);
                            const float cx = (float)(regionX + idx0 * xScaling + codonW * 0.5);
                            canvas->drawTextBlob(SkTextBlob::MakeFromText(aa, 1, fonts.overlay, SkTextEncoding::kUTF8),
                                                 cx - tw * 0.5f, laneY + (laneH + capH) * 0.5f,
                                                 cell ? contrastOn(*cell) : theme.tcLabels);
                        }
                        ++k;
                    });
                } else {
                    // A thin lane: only its start and stop codons, faint unless emphasised
                    codonsOf(f, [&](int g, int idx0) {
                        triplet_at(idx0);
                        const bool isStart = Parse::isStartCodon(triplet);
                        if (!isStart && !Parse::isStopCodon(triplet)) return;
                        SkPaint p = isStart ? theme.fcCodonStart : theme.fcCodonStop;
                        p.setAlpha(strong ? 220 : 40);
                        rect.setXYWH((float)(regionX + idx0 * xScaling), laneY, (float)codonW, laneH);
                        canvas->drawRect(rect, p);
                    });
                }
            }

            // The codon of each emphasised frame that holds the selected reference base
            if (ctx.selectedBasePos >= rgn.start && ctx.selectedBasePos < rgn.end && ctx.selectedBaseChrom == rgn.chrom) {
                for (int f = 0; f < 3; ++f) {
                    if (!emphasised(f)) continue;
                    const int g = ctx.selectedBasePos - mod3(ctx.selectedBasePos - 1 - f);
                    if (g < rgn.start || g + 2 >= rgn.end || g - rgn.start + 2 >= rgn.refSeqLen) continue;
                    rect.setXYWH((float)(regionX + (g - rgn.start) * xScaling), L.laneTop[f], (float)codonW, L.laneH[f]);
                    rect.outset(monitorScale, monitorScale);
                    if (!isPicked(f)) canvas->drawRect(rect, theme.fcSelectedCodon);
                    SkPaint outline = theme.lcSelectedBase;
                    outline.setStrokeWidth(1.5f * monitorScale);
                    canvas->drawRect(rect, outline);
                }
            }

            if (letters) {
                // Codon boundaries of one frame, as small ticks just under the reference: TTA|CCT|TGT
                bool firstCodon = true;
                codonsOf(tickFrame, [&](int g, int idx0) {
                    const float bx = (float)(regionX + idx0 * xScaling);
                    if (!firstCodon) canvas->drawLine(bx, tickY, bx, tickY + tickLen, tickPaint);
                    firstCodon = false;
                });
                // With none picked, the emphasised frame's amino acids in the row under the lanes
                if (L.letterRow) {
                    codonsOf(activeFrame, [&](int g, int idx0) {
                        triplet_at(idx0);
                        const char *aa = Parse::translateCodon(triplet, opts.translation_code);
                        const float tw = fonts.overlay.measureText(aa, 1, SkTextEncoding::kUTF8);
                        const float cx = (float)(regionX + idx0 * xScaling + codonW * 0.5);
                        canvas->drawTextBlob(SkTextBlob::MakeFromText(aa, 1, fonts.overlay, SkTextEncoding::kUTF8),
                                             cx - tw * 0.5f, L.rowBaseline, theme.tcLabels);
                    });
                }
            }

            canvas->restore();
            regionIdx += 1;
        }
        // The line tool's guide is drawn over the frame with the pointer (GwPlot::drawOverlay)
    }

    void drawBorders(const Themes::IniOptions &opts,
                     SkCanvas *const canvas, std::vector<HGW::GwTrack> &tracks, const drawContext& ctx) {
        const float fb_width = ctx.fb_width;
        const float fb_height = ctx.fb_height;
        const size_t nRegions = ctx.nRegions;
        const size_t nbams = ctx.nbams;
        const int nTracks = (int)ctx.nTracks;
        const float gap = ctx.gap;
        if (nRegions == 0) {
            return;  // nothing is plotted yet, so there are no panels to separate
        }
        SkPathBuilder path;
        // Separator line below top menu buttons
        // if (ctx.topMenuSpace > 0) {
        //     float sepY = ctx.topMenuSpace;
        //     path.moveTo(0, sepY);
        //     path.lineTo(fb_width, sepY);
        //     canvas->drawPath(path.snapshot(), opts.theme.lcLightJoins);
        //     path.reset();
        // }
        if (nRegions > 1) {
            path.reset();
            for (size_t i = 0; i + 1 < nRegions; ++i) {
                const float x = ctx.colLeft(i) + ctx.colWidth(i);
                path.moveTo(x, 0);
                path.lineTo(x, fb_height);
            }
            canvas->drawPath(path.snapshot(), opts.theme.lcLightJoins);
        }
        if (nbams > 1) {
            // One line at the bottom of each pane's reads (GwPlot::panes); the gap sits below it
            path.reset();
            for (const float y : ctx.paneSeparators) {
                path.moveTo(gap, y);
                path.lineTo(fb_width - gap, y);
            }
            canvas->drawPath(path.snapshot(), opts.theme.lcLightJoins);
        }
        if (nTracks > 0) {
            // Same origin as drawTracks() and the divider drag handles (GwPlot::tracksTop)
            float y = ctx.tracksTop;
            for (const auto &trk: tracks) {
                if (trk.px_height <= 0) continue;  // hidden
                if (y < ctx.pageTop || y > ctx.pageBottom) { y += trk.px_height; continue; }  // scrolled out of view
                path.reset();
                path.moveTo(gap, y);
                path.lineTo(fb_width - gap, y);
                canvas->drawPath(path.snapshot(), opts.theme.lcLightJoins);
                y += trk.px_height;
            }
        }
    }

    void drawLabel(const Themes::IniOptions &opts, SkCanvas *const canvas, SkRect &rect, Utils::Label &label, const Themes::Fonts &fonts,
              const ankerl::unordered_dense::set<std::string> &seenLabels, const std::vector<std::string> &srtLabels,
              float bottomInset) {
        // Centred along the bottom of the tile; bottomInset lifts it clear of the tile's ideogram
        float pad = 2;
        const float bottom = rect.bottom() - bottomInset;
        const std::string &cur = label.current();
        if (cur.empty()) {
            return;
        }
        sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(cur.c_str(), fonts.overlay);
        float wl = fonts.overlayWidth * (cur.size() + 1);
        SkRect bg;
        SkPaint p;
        // PASS is the sole inverted label; all others share a high-contrast pair.
        bool lightBackground = (cur == "PASS") != Themes::isLightTheme(opts.theme.name);
        p.setColor(lightBackground ? SK_ColorWHITE : SK_ColorBLACK);
        SkPaint textPaint;
        textPaint.setColor(lightBackground ? SK_ColorBLACK : SK_ColorWHITE);

        if ((wl + pad) > (rect.width() * 0.5)) {
            bg.setXYWH(rect.centerX() - fonts.overlayHeight * 0.5f, bottom - fonts.overlayHeight - pad - pad - pad - pad, fonts.overlayHeight,
                       fonts.overlayHeight);
            canvas->drawRoundRect(bg, fonts.overlayHeight, fonts.overlayHeight, p);
            canvas->drawRoundRect(bg, fonts.overlayHeight, fonts.overlayHeight, opts.theme.lcLabel);
        } else {
            const float x = rect.centerX() - (wl + pad) * 0.5f - pad;
            bg.setXYWH(x + pad, bottom - fonts.overlayHeight - pad - pad - pad - pad, wl + pad,
                       fonts.overlayHeight + pad + pad);
            canvas->drawRoundRect(bg, 5, 5, p);
            canvas->drawRoundRect(bg, 5, 5, opts.theme.lcLabel);

            canvas->drawTextBlob(blob, x + pad + pad, bg.bottom() - pad - pad, textPaint);
        }

        if (label.i != label.ori_i) {

            canvas->drawRect(rect, opts.theme.lcJoins);
        }
        if (!label.comment.empty()) {
            bg.setXYWH(rect.right() - fonts.overlayHeight - (4*pad), bottom - fonts.overlayHeight - pad - pad - pad - pad, fonts.overlayHeight,
                       fonts.overlayHeight);
            canvas->drawRoundRect(bg, fonts.overlayHeight, fonts.overlayHeight, opts.theme.fcG);
        }
    }

    // The lowest and highest value of the signal held for a region. All of it, or only what is in view
    static void signalRange(const HGW::GwTrack &trk, const Utils::Region &rgn, bool inViewOnly, float &lo, float &hi) {
        const bwOverlappingIntervals_t *iv = trk.bigWig_intervals;
        for (uint32_t i = 0; iv && i < iv->l; ++i) {
            if (inViewOnly) {
                const int64_t s = iv->start[i], e = iv->end ? iv->end[i] : s + 1;
                if (e <= rgn.start || s >= rgn.end) continue;
            }
            if (!std::isfinite(iv->value[i])) continue;
            lo = std::fmin(lo, iv->value[i]);
            hi = std::fmax(hi, iv->value[i]);
        }
    }

    // The automatic scale for data between lo and hi: from 0 up, or evenly about 0 when there are negative values
    static std::pair<float, float> signalAxis(float lo, float hi) {
        if (lo > hi) return {0.0f, 0.0f};  // no data
        if (lo >= 0) return {0.0f, hi};
        const float top = std::fmax(-lo, hi);
        return {-top, top};
    }

    std::string signalScaleText(const HGW::GwTrack &trk, float value) {
        char text[32];
        const float size = std::fabs(value);
        if (trk.scale == HGW::GwTrack::Scale::Fixed) std::snprintf(text, sizeof(text), "%.7g", value);  // as typed
        else if (size == 0) return "0";
        else if (size >= 1e7f || size < 1e-3f) std::snprintf(text, sizeof(text), "%.3g", value);
        else std::snprintf(text, sizeof(text), "%.*f", std::clamp(3 - (int)std::floor(std::log10(size)), 0, 6), value);
        std::string out = text;
        if (out.find('.') != std::string::npos && out.find('e') == std::string::npos) {
            out.erase(out.find_last_not_of('0') + 1);
            if (out.back() == '.') out.pop_back();
        }
        return out;
    }

    float signalScaleLeft(const HGW::GwTrack &trk, const Themes::Fonts &fonts, float padX, float right, float textWidth,
                          bool named, float monitorScale) {
        const float left = padX + 25;
        if (!named || trk.kind == HGW::BIGWIG) return left;  // the name of a bigWig is not drawn
        const float height = trackNameHeight((float) trk.px_height, fonts.overlayHeight, monitorScale);
        const float beside = padX + fonts.measureTextWidth(trk.name) + 2 * height + 27 * monitorScale;
        return std::fmax(left, std::fmin(beside, right - textWidth - 4 * monitorScale));
    }

    // 'axis' is the bottom and top of the scale
    static void drawTrackSignal(const HGW::GwTrack &trk, const Utils::Region &rgn, std::pair<float, float> axis, const float padX,
                                const float y, const float stepX, const float stepY, const float xScaling, const bool named,
                                const Themes::IniOptions &opts, SkCanvas *const canvas, const Themes::Fonts &fonts,
                                const drawContext& ctx) {
        // see chr19:5,930,464-5,931,225 in test/test_fixedStep.bigwig
        const float gap = ctx.gap, monitorScale = ctx.monitorScale;
        const float lo = axis.first, hi = axis.second;
        const float range = hi > lo ? hi - lo : 1.0f;
        const float available = stepY - 2 * gap;
        const float bottom = y + available + (gap * 0.5f), top = bottom - available;
        const float right = padX + stepX - 2 * gap;
        auto yOf = [&](float v) { return bottom - (std::clamp(v, lo, hi) - lo) / range * available; };
        const float zeroY = yOf(0);
        SkPathBuilder path;
        path.moveTo(padX, zeroY);
        path.lineTo(right, zeroY);
        canvas->drawPath(path.snapshot(), trk.faceColour);

        // Where values run off a fixed scale, as stretches of x: above, below
        std::vector<std::pair<float, float>> beyond[2];
        const bwOverlappingIntervals_t *iv = trk.bigWig_intervals;
        const int length = iv ? (int) iv->l : 0;
        const int step = std::max(1, length / 100000);
        // bigWig values come one per base (no ends); bedGraph values span intervals
        const uint32_t *ends = iv ? iv->end : nullptr;
        for (int i = 0; i < length; i += step) {
            const int s0 = (int) iv->start[i];
            const int e0 = ends ? (int) ends[i] : s0 + 1;
            if (e0 <= rgn.start) {
                continue;
            } else if (s0 >= rgn.end) {
                break;
            }
            float v = iv->value[i];
            for (int k = i + 1; k < std::min(length, i + step); ++k) {  // the tallest of those skipped
                if (std::isnan(v) || std::fabs(iv->value[k]) > std::fabs(v)) v = iv->value[k];
            }
            if (std::isnan(v)) continue;
            const float x = padX + ((float) (std::max(s0, rgn.start) - rgn.start) * xScaling);
            const float xEnd = std::fmax(x + 1, padX + ((float) (std::min(e0, rgn.end) - rgn.start) * xScaling));
            const float valueY = yOf(v);
            canvas->drawRect(SkRect::MakeLTRB(x, std::fmin(zeroY, valueY), xEnd, std::fmax(zeroY, valueY)), trk.faceColour);
            if (hi > lo && (v > hi || v < lo)) {
                auto &marks = beyond[v > hi ? 0 : 1];
                if (!marks.empty() && x <= marks.back().second + 1) marks.back().second = std::fmax(marks.back().second, xEnd);
                else marks.emplace_back(x, xEnd);
            }
        }
        // Each is capped with a line, set off from the bar by a thin gap
        const float cap = std::fmin(2.5f * monitorScale, available * 0.2f), space = cap * 0.5f;
        for (int below = 0; below < 2; ++below) {
            for (const auto &m : beyond[below]) {
                const float widen = std::fmax(0.0f, 4 * monitorScale - (m.second - m.first)) * 0.5f;
                const float l = std::fmax(padX, m.first - widen), r = std::fmin(right, m.second + widen);
                const float edge = below ? bottom - cap : top;
                canvas->drawRect(SkRect::MakeLTRB(l, below ? edge - space : edge, r, below ? bottom : edge + cap + space), opts.theme.bgPaint);
                canvas->drawRect(SkRect::MakeLTRB(l, edge, r, edge + cap), opts.theme.tcDel);
            }
        }

        if (available > 2 * fonts.overlayHeight) {
            path.reset();
            path.moveTo(padX, top);
            path.lineTo(padX + 20, top);
            path.moveTo(padX, bottom);
            path.lineTo(padX + 20, bottom);
            canvas->drawPath(path.snapshot(), opts.theme.lcJoins);
            // On a patch of background, to be read over the bars
            SkPaint patch = opts.theme.bgPaint;
            patch.setAlphaf(0.8f);
            auto number = [&](float value, float baseline) {
                const std::string text = signalScaleText(trk, value);
                const float w = fonts.measureTextWidth(text);
                const float x = signalScaleLeft(trk, fonts, padX, right, w, named, monitorScale);
                canvas->drawRect(SkRect::MakeLTRB(x - 2 * monitorScale, baseline - fonts.overlayHeight, x + w + 2 * monitorScale,
                                                  baseline + monitorScale), patch);
                canvas->drawTextBlob(SkTextBlob::MakeFromString(text.c_str(), fonts.overlay), x, baseline, opts.theme.tcDel);
            };
            number(hi, top + fonts.overlayHeight);
            if (lo != 0) number(lo, bottom);
        }
    }

    // The scales that cover more than one region have to be known before the first is drawn. The values
    // read for that are kept for drawing, up to a limit, so that few files are read twice
    struct SignalScales {
        std::map<const HGW::GwTrack*, std::pair<float, float>> axes;
        std::map<std::pair<const HGW::GwTrack*, int>, bwOverlappingIntervals_t*> held;

        SignalScales(std::vector<HGW::GwTrack> &tracks, const std::vector<Utils::Region> &regions) {
            const float inf = std::numeric_limits<float>::infinity();
            size_t room = 8000000;
            // No room is wasted below 0 when only some tracks have negative values
            auto axisOf = [](const std::pair<float, float> &r) {
                return r.first > r.second ? std::make_pair(0.0f, 0.0f) : std::make_pair(std::fmin(r.first, 0.0f), std::fmax(r.second, 0.0f));
            };
            std::pair<float, float> shared{inf, -inf};
            std::vector<const HGW::GwTrack*> sharing;
            for (auto &trk : tracks) {
                if (!trk.isSignal() || trk.px_height <= 0) continue;
                if (trk.scale == HGW::GwTrack::Scale::Fixed) axes[&trk] = {trk.scaleMin, trk.scaleMax};
                if (trk.scale != HGW::GwTrack::Scale::Regions && trk.scale != HGW::GwTrack::Scale::Shared) continue;
                std::pair<float, float> own{inf, -inf};
                for (int i = 0; i < (int) regions.size(); ++i) {
                    if (regions[i].end <= regions[i].start) continue;
                    trk.fetch(&regions[i]);
                    signalRange(trk, regions[i], true, own.first, own.second);
                    const size_t n = trk.bigWig_intervals ? trk.bigWig_intervals->l : 0;
                    if (n > room) continue;
                    room -= n;
                    held[{&trk, i}] = trk.releaseSignal();
                }
                if (trk.scale == HGW::GwTrack::Scale::Regions) {
                    axes[&trk] = axisOf(own);
                } else {
                    shared = {std::fmin(shared.first, own.first), std::fmax(shared.second, own.second)};
                    sharing.push_back(&trk);
                }
            }
            for (const auto *trk : sharing) axes[trk] = axisOf(shared);
        }
        ~SignalScales() { for (auto &h : held) if (h.second) bwDestroyOverlappingIntervals(h.second); }
        SignalScales(const SignalScales&) = delete;
        SignalScales& operator=(const SignalScales&) = delete;

        void fetch(HGW::GwTrack &trk, int regionIdx, const Utils::Region &rgn) {
            auto it = held.find({&trk, regionIdx});
            if (it == held.end()) { trk.fetch(&rgn); return; }
            trk.holdSignal(it->second);
            held.erase(it);
        }
    };

    // A selected feature is outlined by drawing its blocks' own shapes (arrows included)
    // three times: enlarged in the selection colour, then filled with the background to
    // knock the inside back out, then normally. Only a thin border is left, around the
    // outside of the whole feature, with no seams where blocks meet.
    SkPaint selectionHaloPaint(const Themes::IniOptions &opts, float monitorScale) {
        SkPaint halo = opts.theme.ecSelected;
        halo.setStyle(SkPaint::kStrokeAndFill_Style);
        halo.setStrokeWidth(2.0f * monitorScale);  // extends monitorScale beyond the block
        halo.setStrokeJoin(SkPaint::kRound_Join);
        halo.setAntiAlias(true);
        return halo;
    }

    SkPaint selectionKnockoutPaint(const Themes::IniOptions &opts) {
        SkPaint knockout = opts.theme.bgPaint;
        knockout.setStyle(SkPaint::kFill_Style);
        knockout.setAntiAlias(true);
        return knockout;
    }

    void drawTrackBlock(int start, int stop, std::string &rid, const Utils::Region &rgn, SkRect &rect, SkPathBuilder &path,
                        const float padX, const float padY,
                        const float y, const float h, const float stepX, const float stepY, const float xScaling,
                        Themes::IniOptions &opts, SkCanvas *const canvas, const Themes::Fonts &fonts,
                        const bool add_text, const bool add_rect, const bool shaded, float *const labelsEnd, std::string &vartype,
                        std::vector<TextItem> &text, bool addArc, const bool isRoi, SkPaint &faceColour, const float strand,
                        const float pointSlop,
                        const drawContext& ctx, const bool haloPass = false, const bool chevrons = true) {
        if (start > rgn.end || stop < rgn.start) {
            return;
        }
        const float gap = ctx.gap;
        const float gap2 = 2 * gap;
        const float monitorScale = ctx.monitorScale;

        if (haloPass) {
            // Selection outline pass (see selectionHaloPaint): draw only the block's shape,
            // in faceColour, with no chevrons, arcs or label.
            if (!add_rect) {
                return;
            }
            const float hx = (float) (start - rgn.start) * xScaling + padX;
            const float hw = std::fmax(monitorScale, (float) (stop - start) * xScaling);
            if (strand == 1) {
                drawRightPointedRectangleNoEdge(canvas, h, y + padY, hx, hw, 0, faceColour, path, pointSlop);
            } else if (strand == 2) {
                drawLeftPointedRectangleNoEdge(canvas, h, y + padY, hx, hw, 0, faceColour, path, pointSlop);
            } else {
                canvas->drawRect(SkRect::MakeXYWH(hx, y + padY, hw, h), faceColour);
            }
            return;
        }
        
        float x = 0;
        float w;

        SkPaint arcColour;
        SkPaint faceColour2 = faceColour;

        if (!vartype.empty()) {
            if (vartype == "DEL") {
                if (addArc) {
                    arcColour = opts.theme.fcT;
                } else {
                    faceColour2 = opts.theme.fcT;
                    faceColour2.setAlpha(150);
                }

            } else if (vartype == "DUP") {
                if (addArc) {
                    arcColour = opts.theme.fcC;
                } else {
                    faceColour2 = opts.theme.fcC;
                    faceColour2.setAlpha(150);
                }
            } else if (vartype == "INV") {
                if (addArc) {
                    arcColour = opts.theme.fcA;
                } else {
                    faceColour2 = opts.theme.fcA;
                    faceColour2.setAlpha(150);
                }
            } else {
                addArc = false;
            }
        } else {
            addArc = false;
        }

        x = (float) (start - rgn.start) * xScaling;
        w = std::fmax(monitorScale, (float) (stop - start) * xScaling);
        rect.setXYWH(x + padX, (int)y + padY, w, h);

        if (addArc) {
            arcColour.setStyle(SkPaint::kStroke_Style);
            arcColour.setStrokeWidth(monitorScale);
            arcColour.setAntiAlias(true);

            int rLen = rgn.end - rgn.start;
            float leftY;
            bool closeLeft, closeRight;
            if (rgn.start - start < -rLen) {
                leftY = y + padY + stepY;
                closeLeft = false;
            } else {
                leftY = rect.top();
                closeLeft = true;
            }
            if (stop - rgn.end > rLen) {
                closeRight = false;
            } else {
                closeRight = true;
            }

            float virtual_left = ((float) (start - rgn.start) * xScaling) + padX;
            float virtual_right = ((float) (stop - rgn.start) * xScaling) + padX;
            float arcTop;
            SkPathBuilder arc;
            arc.moveTo(x + padX, y + padY);
            arc.lineTo(x + padX, y + h + padY);
            arc.moveTo(virtual_left, leftY);
            if (closeRight || closeLeft) {
                arcTop = y + h + padY + h;
                arc.quadTo(((virtual_right - virtual_left) / 2) + virtual_left, arcTop,  virtual_right, leftY);
            } else {
                arc.moveTo(virtual_left, leftY);
                arc.lineTo(virtual_right, leftY);
            }
            arc.moveTo(virtual_right, y + padY);
            arc.lineTo(virtual_right, y + h + padY);
            canvas->drawPath(arc.snapshot(), arcColour);

        } else if (add_rect) {
            if (!shaded) {
                // The pointed polygon covers the whole block, so only draw the rect for unstranded blocks
                if (strand == 1) {  // +
                    drawRightPointedRectangleNoEdge(canvas, h, y + padY, x + padX, w, 0, faceColour2, path, pointSlop);
                } else if (strand == 2) {  // -
                    drawLeftPointedRectangleNoEdge(canvas, h, y + padY, x + padX, w, 0, faceColour2, path, pointSlop);
                } else if (faceColour2.getStyle() != SkPaint::kStroke_Style) {
                    canvas->drawRect(rect, faceColour2);
                }
                if (chevrons && faceColour2.getStyle() != SkPaint::kStroke_Style) {
                    SkPaint chevronPaint = opts.theme.bgPaint;
                    chevronPaint.setStyle(SkPaint::kStroke_Style);
                    chevronPaint.setStrokeWidth(1.2f * monitorScale);
                    chevronPaint.setAntiAlias(true);
                    drawStrandChevrons(canvas, rect.left(), rect.right(), rect.centerY(), h * 0.3f, (int) strand,
                                       chevronPaint, std::fmax(6 * h, 24 * monitorScale),
                                       double(padX)-double(rgn.start)*xScaling,xScaling);
                }

            } else {
                if (strand == 1) {  // +
                    drawRightPointedRectangleNoEdge(canvas, h, y + padY, x + padX, w, 0, faceColour2, path, pointSlop);
                } else if (strand == 2) {  // -
                    drawLeftPointedRectangleNoEdge(canvas, h, y + padY, x + padX, w, 0, faceColour2, path, pointSlop);
                }
            }
        }

        if (!add_text) {
            return;
        }

        if (rid.empty()) {
            return;
        }
        // Centre the label under the visible part of the block, then keep it inside the
        // region. Clamp before the overlap test: a label pushed left from the right edge
        // must not land on top of the previous label on this row.
        const float textWidth = fonts.measureTextWidth(rid);
        const float regionLeft = padX;
        const float regionRight = padX + stepX - gap2;
        const float visLeft = std::fmax(rect.left(), regionLeft);
        const float visRight = std::fmin(rect.right(), regionRight);
        float leftPoint = (visLeft + visRight) * 0.5f - textWidth * 0.5f;
        leftPoint = std::fmin(leftPoint, regionRight - textWidth);
        leftPoint = std::fmax(leftPoint, regionLeft);
        if (leftPoint < *labelsEnd) {
            return;
        }
        if (leftPoint + textWidth > regionRight + 0.5f) {
            return;  // wider than the space left; skip instead of overflowing
        }

        *labelsEnd = leftPoint + textWidth + fonts.overlayWidth;  // keep a small space between labels
        rect.fLeft = leftPoint;
        text.emplace_back() = {SkTextBlob::MakeFromString(rid.c_str(), fonts.overlay),
                            leftPoint,
                            rect.bottom() + fonts.overlayHeight + monitorScale * 2};

    }

    // Amino acids over a transcript's coding blocks, as IGV draws them: codons counted along the
    // transcript (so split codons across introns and minus-strand genes read correctly), shaded
    // alternately, start and stop codons in the theme's codon colours, and the one-letter code
    // when it fits. Bases come from the region's reference window; a codon with bases outside it
    // (a long intron) is left blank.
    void drawCodingTranslation(const Themes::IniOptions &opts, SkCanvas *const canvas, const Themes::Fonts &fonts,
                               const Utils::TrackBlock &trk, const Utils::Region &rgn, const SkPaint &faceColour,
                               const float padX, const float top, const float h, const float xScaling,
                               const drawContext &ctx) {
        const size_t n = trk.cdsS.size();
        if (n == 0 || (trk.strand != 1 && trk.strand != 2) || !rgn.refSeqBuffer || rgn.refBufferLen <= 0) return;
        const float codonW = xScaling * 3.0f;
        if (codonW < 3.0f * ctx.monitorScale) return;  // too far out to tell codons apart
        if (trk.end <= rgn.start || trk.start >= rgn.end) return;
        const bool forward = trk.strand == 1;
        const char *ref = rgn.refSeqBuffer.get();
        const int bufStart = rgn.refBufferStart, bufEnd = rgn.refBufferStart + rgn.refBufferLen;

        // Letters contrast with the block colour; shading darkens or lightens every other codon
        const SkColor fc = faceColour.getColor();
        const float lum = 0.299f * SkColorGetR(fc) + 0.587f * SkColorGetG(fc) + 0.114f * SkColorGetB(fc);
        const bool lightBlock = lum > 140;
        SkPaint shade;
        shade.setColor(lightBlock ? SK_ColorBLACK : SK_ColorWHITE);
        shade.setAlphaf(0.16f);
        SkPaint startPaint = opts.theme.fcCodonStart, stopPaint = opts.theme.fcCodonStop;
        SkPaint letterPaint;
        letterPaint.setAntiAlias(true);
        letterPaint.setColor(lightBlock ? SkColorSetRGB(20, 24, 32) : SK_ColorWHITE);
        SkPaint markedLetter = letterPaint;
        markedLetter.setColor(SK_ColorWHITE);
        // Letters are the size of the reference's, centred on their cap height
        const SkFont &font = fonts.overlay;
        SkFontMetrics metrics;
        font.getMetrics(&metrics);
        const float capH = metrics.fCapHeight > 0 ? metrics.fCapHeight : fonts.overlayHeight * 0.7f;
        const float charW = font.measureText("W", 1, SkTextEncoding::kUTF8);
        const bool letters = codonW >= charW * 1.2f && capH >= 5.0f * ctx.monitorScale;
        const float baseline = top + (h + capH) * 0.5f;

        // Coding segments in genomic order, overlaps merged (a stop_codon row can repeat the end of
        // a CDS row). The phase used is that of the first segment in transcript order
        std::vector<std::pair<int, int>> segs;
        segs.reserve(n);
        size_t first = 0;
        for (size_t i = 0; i < n; ++i) {
            segs.emplace_back(trk.cdsS[i], trk.cdsE[i]);
            if (forward ? trk.cdsS[i] < trk.cdsS[first] : trk.cdsE[i] > trk.cdsE[first]) first = i;
        }
        std::sort(segs.begin(), segs.end());
        std::vector<std::pair<int, int>> merged;
        for (auto &sg : segs) {
            if (sg.second <= sg.first) continue;
            if (!merged.empty() && sg.first <= merged.back().second) {
                merged.back().second = std::max(merged.back().second, sg.second);
            } else {
                merged.push_back(sg);
            }
        }

        // Walk the coding bases in transcript order, three at a time
        int pos[3];
        int have = 0;
        int skip = trk.cdsPhase[first] > 0 ? trk.cdsPhase[first] : 0;
        long codonIndex = 0;
        auto emit = [&]() {
            const long index = codonIndex++;
            const int lo = std::min(pos[0], pos[2]), hi = std::max(pos[0], pos[2]);
            if (hi < rgn.start || lo >= rgn.end) return;
            char triplet[4];
            for (int k = 0; k < 3; ++k) {
                if (pos[k] < bufStart || pos[k] >= bufEnd) return;
                const char b = (char)std::toupper((unsigned char)ref[pos[k] - bufStart]);
                if (forward) triplet[k] = b;
                else triplet[k] = b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : b == 'G' ? 'C' : 'N';
            }
            triplet[3] = '\0';
            const bool isStart = Parse::isStartCodon(triplet) && index == 0;
            const bool isStop = Parse::isStopCodon(triplet);
            const SkPaint *fill = isStart ? &startPaint : isStop ? &stopPaint : (index % 2 ? &shade : nullptr);
            // Each run of adjacent bases of the codon is drawn on its own, so a split codon shows on
            // both sides of the intron; the letter goes on the longest run
            float bestX = 0, bestW = -1;
            int k = 0;
            while (k < 3) {
                int runLo = pos[k], runHi = pos[k], m = k + 1;
                while (m < 3 && std::abs(pos[m] - pos[m - 1]) == 1) {
                    runLo = std::min(runLo, pos[m]); runHi = std::max(runHi, pos[m]); ++m;
                }
                const float x = padX + (float)(runLo - rgn.start) * xScaling;
                const float w = (float)(runHi - runLo + 1) * xScaling;
                if (fill) canvas->drawRect(SkRect::MakeXYWH(x, top, w, h), *fill);
                if (w > bestW) { bestW = w; bestX = x; }
                k = m;
            }
            if (letters && bestW >= charW) {
                const char *aa = Parse::translateCodon(triplet, opts.translation_code);
                const float tw = font.measureText(aa, 1, SkTextEncoding::kUTF8);
                canvas->drawTextBlob(SkTextBlob::MakeFromText(aa, 1, font, SkTextEncoding::kUTF8),
                                     bestX + (bestW - tw) * 0.5f, baseline, (isStart || isStop) ? markedLetter : letterPaint);
            }
        };
        // Segments away from the view are only counted; the bases that finish a codon begun
        // earlier, and those that start the next one, are still placed
        const size_t m = merged.size();
        for (size_t i = 0; i < m; ++i) {
            const int s = merged[forward ? i : m - 1 - i].first, e = merged[forward ? i : m - 1 - i].second;
            int len = e - s, done = 0;
            auto at = [&](int k) { return forward ? s + k : e - 1 - k; };  // k-th base in transcript order
            const bool offView = e + 3 < rgn.start || s - 3 > rgn.end;
            while (done < len && skip > 0) { ++done; --skip; }
            if (offView) {
                while (done < len && have > 0) {  // finish a codon begun in an earlier segment
                    pos[have++] = at(done++);
                    if (have == 3) { emit(); have = 0; }
                }
                const int rest = len - done;
                codonIndex += rest / 3;
                done += rest - rest % 3;
            }
            for (; done < len; ++done) {
                pos[have++] = at(done);
                if (have == 3) { emit(); have = 0; }
            }
        }
    }

    void drawGappedTrackBlock(Themes::IniOptions &opts, SkCanvas *const canvas,
                            std::vector<HGW::GwTrack> &tracks, const std::vector<Utils::Region> &regions,
                            const Themes::Fonts &fonts, Utils::TrackBlock &trk, const bool any_text,
                            const Utils::Region &rgn, SkRect &rect, SkPathBuilder &path, SkPathBuilder &path2,
                            const float padX, const float padY, const float stepX, const float stepY,
                            const float y, const float h, const float h2, const float h4, const float xScaling,
                            const int nLevels, float *const labelsEnd, std::vector<TextItem> &text,
                            SkPaint &faceColour, SkPaint &shadedFaceColour, const int strand, const float customPointSlop,
                            const drawContext& ctx) {

        int target = (int) trk.s.size();
        float screenLeftEdge = padX;
        float screenRightEdge = padX + (((float) rgn.end - (float) rgn.start) * xScaling);
        std::string empty_str;
        if (any_text) {
            drawTrackBlock(trk.start, trk.end, trk.displayName(), rgn, rect, path, padX, padY, y, h, stepX, stepY,
                        xScaling, opts, canvas, fonts, true, false, false, labelsEnd, empty_str, text, false, false, faceColour, strand, customPointSlop, ctx);
        }
        const float yy = y + padY + (h / 2);
        const float lineWidth = std::fmax(opts.theme.lcGTFJoins.getStrokeWidth(), ctx.monitorScale);

        // Lines joining the blocks (introns), with strand chevrons. `linePaint` overrides
        // the normal line paint for the selection outline passes, which skip chevrons.
        auto drawJoins = [&](const SkPaint *linePaint) {
            SkPaint chevronPaint = opts.theme.lcGTFJoins;
            chevronPaint.setPathEffect(nullptr);
            chevronPaint.setStrokeWidth(ctx.monitorScale);
            chevronPaint.setAntiAlias(true);
            const float chevronSpacing = std::fmax(6 * h, 24 * ctx.monitorScale);
            for (int i = 1; i < target; ++i) {
                int s = trk.s[i];
                if (trk.e[i] < rgn.start) {
                    continue;
                }
                int lastEnd = trk.e[i - 1];
                if (lastEnd >= s) {
                    continue;
                }
                float x = std::max(((float) (lastEnd - rgn.start) * xScaling) + padX, screenLeftEdge);
                float w = std::min(((float) (s - rgn.start) * xScaling) + padX, screenRightEdge);
                if (w <= x) {
                    continue;
                }
                path2.reset();
                path2.moveTo(x, yy);
                path2.lineTo(w, yy);
                canvas->drawPath(path2.snapshot(), linePaint ? *linePaint : opts.theme.lcGTFJoins);
                if (!linePaint) {
                    drawStrandChevrons(canvas, x, w, yy, h * 0.3f, strand, chevronPaint, chevronSpacing,
                                       double(padX)-double(rgn.start)*xScaling,xScaling);
                }
            }
        };

        // The blocks themselves (exons; thin for UTR/non-coding, thick for CDS). With
        // `override` set, every block is drawn in that paint as a selection outline pass.
        auto drawBlocks = [&](SkPaint *override) {
            const bool halo = override != nullptr;
            SkPaint &fc = halo ? *override : faceColour;
            SkPaint &sfc = halo ? *override : shadedFaceColour;
            SkPaint &split = halo ? *override : opts.theme.ecSplit;
            // Amino acids replace the strand chevrons on coding blocks (see drawCodingTranslation)
            const bool chev = trk.cdsS.empty() || xScaling < ctx.monitorScale;
            int left_cds = std::min(trk.coding_start, trk.coding_end);
            int right_cds = std::max(trk.coding_start, trk.coding_end);
            for (int i = 0; i < target; ++i) {
                int s = trk.s[i];
                int e = trk.e[i];
                if (e < rgn.start || !(s < rgn.end && e > rgn.start)) {
                    continue;
                }
                assert (i < trk.drawThickness.size());
                uint8_t thickness = trk.drawThickness[i];
                // A block crossing the CDS start and/or stop is split: thin UTR outside, thick CDS inside
                const int cdsL = std::max(s, left_cds), cdsR = std::min(e, right_cds);
                if (left_cds < right_cds && cdsL < cdsR && (s < left_cds || e > right_cds)) {
                    if (s < cdsL)
                        drawTrackBlock(s, cdsL, trk.name, rgn, rect, path, padX, padY, y + (h * 0.25), h * 0.5, stepX, stepY,
                                    xScaling, opts, canvas, fonts, false, true, true, labelsEnd, empty_str, text, false, false, sfc, strand, customPointSlop, ctx, halo);
                    drawTrackBlock(cdsL, cdsR, trk.name, rgn, rect, path, padX, padY, y, h, stepX, stepY,
                                xScaling, opts, canvas, fonts, false, true, false, labelsEnd, empty_str, text, false, false, fc, strand, customPointSlop, ctx, halo, chev);
                    if (cdsR < e)
                        drawTrackBlock(cdsR, e, trk.name, rgn, rect, path, padX, padY, y + (h * 0.25), h * 0.5, stepX, stepY,
                                    xScaling, opts, canvas, fonts, false, true, true, labelsEnd, empty_str, text, false, false, sfc, strand, customPointSlop, ctx, halo);
                } else if (thickness <= 1) {
                    drawTrackBlock(s, e, trk.name, rgn, rect, path, padX, padY, y + (h * 0.25), h * 0.5, stepX, stepY, xScaling,
                                opts, canvas, fonts, false, true, true, labelsEnd, empty_str, text, false, false, sfc, strand, customPointSlop, ctx, halo);
                } else if (thickness == 2) {
                    drawTrackBlock(s, e, trk.name, rgn, rect, path, padX, padY, y, h, stepX, stepY, xScaling,
                                opts, canvas, fonts, false, true, false, labelsEnd, empty_str, text, false, false, fc, strand, customPointSlop, ctx, halo, chev);
                } else if (thickness == 3) {
                    drawTrackBlock(s, e, trk.name, rgn, rect, path, padX, padY, y, h, stepX, stepY, xScaling,
                                opts, canvas, fonts, false, true, false, labelsEnd, empty_str, text, false, false, split, strand, customPointSlop, ctx, halo);
                }
            }
        };

        if (trk.selected) {
            // Outline the whole feature: introns and blocks enlarged in the selection
            // colour, then the blocks' insides cleared, then the feature drawn normally.
            SkPaint halo = selectionHaloPaint(opts, ctx.monitorScale);
            SkPaint haloLine = halo;
            haloLine.setStyle(SkPaint::kStroke_Style);
            haloLine.setStrokeCap(SkPaint::kButt_Cap);
            haloLine.setStrokeWidth(lineWidth + 2.0f * ctx.monitorScale);
            SkPaint knockout = selectionKnockoutPaint(opts);
            drawJoins(&haloLine);
            drawBlocks(&halo);
            drawBlocks(&knockout);
        }
        drawJoins(nullptr);
        drawBlocks(nullptr);
        drawCodingTranslation(opts, canvas, fonts, trk, rgn, faceColour, padX, y + padY, h, xScaling, ctx);
    }

    SkColor getIntronColor(float support) {
        // stolen from https://vega.github.io/vega/docs/schemes/
        // The 30 colours, built once (thread-safe: a static initialised by a lambda)
        static const std::array<SkColor, 30> precomputedColors = [] {
            std::array<SkColor, 30> c{};
            const int pal[5][3] = {
                {197, 228, 195}, {202, 223, 149}, {245, 220, 130}, {235, 182, 95}, {228, 134, 78},
            };
            for (int i = 0; i < 30; ++i) {
                float t = i / 29.0f;
                float seg = t * 4.0f;
                int i0 = (int)seg;
                if (i0 > 3) i0 = 3;
                float u = seg - (float)i0;

                int R = pal[i0][0] + (pal[i0+1][0] - pal[i0][0]) * u;
                int G = pal[i0][1] + (pal[i0+1][1] - pal[i0][1]) * u;
                int B = pal[i0][2] + (pal[i0+1][2] - pal[i0][2]) * u;

                c[i] = SkColorSetARGB(230, R, G, B);
            }
            return c;
        }();

        // Clamp support to index bounds (0 to 29)
        int idx = (int)support - 1;
        if (idx < 0) idx = 0;
        if (idx > 29) idx = 29;
        
        return precomputedColors[idx];
    }

    void drawIntronBlock(SkCanvas* canvas, const Themes::IniOptions& opts,
                        const Utils::TrackBlock& f, const Utils::Region& rgn,
                        float xScaling, float padX, float y, float padY_track, float h,
                        float monitorScale, float customPointSlop,
                        const Themes::Fonts& fonts, int trk_px_height, int nLevels,
                        std::vector<TextItem>& text, SkPathBuilder& path, bool selected) {

        if (!f.anyToDraw) return;
        
        // Allow off-screen endpoints: we still want a bar drawn when the
        // intron straddles the viewport. Only skip if both ends are off.
        if (f.end < rgn.start || f.start > rgn.end) return;

        float xStart = ((f.start - rgn.start) * xScaling) + padX;
        float xEnd   = ((f.end   - rgn.start) * xScaling) + padX;
        if (xEnd - xStart < 1.0f) xEnd = xStart + 1.0f;

        float support = f.value;
        if (support < 1.0f) support = 1.0f;
        if (support > 30.0f) support = 30.0f;
        float t = (support - 1.0f) / 29.0f;

        // Thickness grows with support (1→35% of h, 30→100%).
        float barH = std::fmax(monitorScale, h * (0.35f + 0.65f * t));
        float yMid = y + padY_track + (h * 0.5f);
        float yTop = yMid - barH * 0.5f;

        SkPaint p;
        p.setAntiAlias(true);
        p.setStyle(SkPaint::kFill_Style);
        p.setColor(getIntronColor(support)); // Uses our fast O(1) precomputed lookup

        int strand = f.strand;
        float slop = std::fmin(customPointSlop, (xEnd - xStart) * 0.5f);

        // Draw a strand-pointed bar so the direction of splicing is visible.
        auto drawBar = [&](const SkPaint &paint) {
            if (strand == 1) {
                drawRightPointedRectangleNoEdge(canvas, barH, yTop, xStart, xEnd - xStart, 0, paint, path, slop);
            } else if (strand == 2) {
                drawLeftPointedRectangleNoEdge(canvas, barH, yTop, xStart, xEnd - xStart, 0, paint, path, slop);
            } else {
                canvas->drawRect(SkRect::MakeLTRB(xStart, yTop, xEnd, yTop + barH), paint);
            }
        };
        if (selected) {
            // Thin outline following the bar's shape (see selectionHaloPaint)
            drawBar(selectionHaloPaint(opts, monitorScale));
            drawBar(selectionKnockoutPaint(opts));
        }
        drawBar(p);

        // Support label: midpoint, only if the bar is wide enough.
        if (xEnd - xStart > 30.0f && fonts.overlayHeight * nLevels < trk_px_height / 2) {
            TextItem ti;
            ti.text = SkTextBlob::MakeFromString(f.name.c_str(), fonts.overlay);
            ti.x = (xStart + xEnd) * 0.5f;
            ti.y = yTop + barH + (fonts.overlayHeight * 1.1);
            text.push_back(std::move(ti));
        }
    }



    // Sashimi style for an intron track: each junction is an arc from donor to acceptor whose
    // colour and thickness follow read support (as the bars do), labelled with the read count.
    // Forward-strand (and unstranded) junctions arc above a shared baseline, reverse below
    static void drawSashimi(SkCanvas *canvas, const std::vector<Utils::TrackBlock> &features, const Utils::Region &rgn,
                            float padX, float xScaling, float top, float height, float gap, float monitorScale,
                            const Themes::IniOptions &opts, const Themes::Fonts &fonts, const drawContext &ctx) {
        const float base = top + height * 0.5f;
        const float maxH = std::fmax(4.0f, height * 0.5f - gap - fonts.overlayHeight);
        SkPaint baseLine = opts.theme.lcLightJoins;
        canvas->drawLine(padX, base, padX + (float)(rgn.end - rgn.start) * xScaling, base, baseLine);
        SkPaint p;
        p.setAntiAlias(true);
        p.setStyle(SkPaint::kStroke_Style);
        p.setStrokeCap(SkPaint::kRound_Cap);
        for (const auto &f : features) {
            if (!f.anyToDraw || f.end < rgn.start || f.start > rgn.end) continue;
            const float support = std::clamp(f.value, 1.0f, 30.0f);
            const float t = (support - 1.0f) / 29.0f;
            const float x1 = padX + (float)(f.start - rgn.start) * xScaling;
            const float x2 = padX + (float)(f.end - rgn.start) * xScaling;
            const float dir = f.strand == 2 ? 1.0f : -1.0f;  // reverse strand below the line
            const float h = std::fmin(maxH, std::fmax(8.0f * monitorScale, (x2 - x1) * 0.4f));
            const bool selected = ctx.selectedIntronStart == f.start && ctx.selectedIntronEnd == f.end
                               && ctx.selectedIntronStrand == f.strand && ctx.selectedIntronChrom == rgn.chrom;
            SkPathBuilder path;
            path.moveTo(x1, base);
            path.cubicTo(x1, base + dir * h * 1.33f, x2, base + dir * h * 1.33f, x2, base);  // peaks at h
            const SkPath arc = path.snapshot();
            const float width = monitorScale * (1.0f + 3.0f * t);
            if (selected) {
                SkPaint halo = opts.theme.ecSelected;
                halo.setStyle(SkPaint::kStroke_Style);
                halo.setAntiAlias(true);
                halo.setStrokeWidth(width + 3.0f * monitorScale);
                canvas->drawPath(arc, halo);
            }
            p.setColor(getIntronColor(support));
            p.setStrokeWidth(width);
            canvas->drawPath(arc, p);
            if (x2 - x1 > 18.0f * monitorScale) {
                const float tw = fonts.measureTextWidth(f.name);
                const float ty = dir < 0 ? base - h - 2.0f * monitorScale : base + h + fonts.overlayHeight + 2.0f * monitorScale;
                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(f.name.c_str(), fonts.overlay);
                canvas->drawTextBlob(blob, (x1 + x2 - tw) * 0.5f, ty, opts.theme.tcDel);
            }
        }
    }

    // Genotypes of a VCF/BCF track: one slim row per sample, coloured as in the variant list.
    // Each row has one lane per haplotype and each alt copy is a bar in a lane: a het is one
    // bar, a hom alt a second bar (in the hom alt colour) stacked on top of it. Hom ref is a
    // thin tick and missing an empty outline.
    // A phased genotype splits its row into one lane per haplotype, so alleles on the same
    // haplotype line up along the lane.
    static void drawTrackGenotypes(SkCanvas *const canvas, const Themes::IniOptions &opts, const Themes::Fonts &fonts,
                                   const std::vector<Utils::TrackBlock> &features, const HGW::GwTrack &trk,
                                   const Utils::Region &rgn, float padX, float xScaling, float top, float band,
                                   float glyph, float monitorScale, bool drawNames) {
        SkPaint kindPaint[4];
        for (int k = 0; k < 4; ++k) {
            kindPaint[k].setARGB(Utils::GENOTYPE_RGBA[k][3], Utils::GENOTYPE_RGBA[k][0], Utils::GENOTYPE_RGBA[k][1], Utils::GENOTYPE_RGBA[k][2]);
            kindPaint[k].setAntiAlias(true);
        }
        kindPaint[0].setStyle(SkPaint::kStroke_Style);
        kindPaint[0].setStrokeWidth(monitorScale);
        kindPaint[2].setAlpha(Utils::GENOTYPE_TRACK_ALPHA);
        kindPaint[3].setAlpha(Utils::GENOTYPE_TRACK_ALPHA);
        const SkPaint lanePaint[2] = {kindPaint[2], kindPaint[3]};  // first haplotype's bar, then the others
        const SkPaint halo = selectionHaloPaint(opts, monitorScale);
        const SkPaint knockout = selectionKnockoutPaint(opts);
        const int nSamples = (int)trk.sampleNames.size();
        const float minWidth = 3 * monitorScale;
        const float viewWidth = (float)(rgn.end - rgn.start) * xScaling;
        const float tick = std::fmin(std::fmax(monitorScale * 1.5f, glyph * 0.2f), glyph);
        SkRect rect{};
        int alleles[8];
        auto pill = [&](float x0, float y0, float x1, float y1, const SkPaint &paint) {
            rect.setLTRB(x0, y0, x1, y1);
            const float r = std::fmin(std::fmin(2 * monitorScale, (x1 - x0) * 0.5f), (y1 - y0) * 0.5f);
            canvas->drawRoundRect(rect, r, r, paint);
        };
        // Faint guide along each haplotype lane of samples with phased genotypes in view
        std::vector<int> phasedRows(nSamples, 0);
        for (const auto &f : features) {
            const char *g = f.genotypes.data();
            const char *gEnd = g + f.genotypes.size();
            for (int sample = 0; sample < nSamples && g < gEnd; ++sample) {
                const char *tokenEnd = std::find(g, gEnd, ',');
                const int bars = (int)std::count(g, tokenEnd, '|');
                if (bars > 0) phasedRows[sample] = std::max(phasedRows[sample], std::min(bars + 1, 8));
                g = tokenEnd + 1;
            }
        }
        SkPaint guide = kindPaint[1];
        guide.setAlpha(60);
        guide.setAntiAlias(false);
        guide.setStyle(SkPaint::kStroke_Style);
        guide.setStrokeWidth(monitorScale);
        for (int sample = 0; sample < nSamples; ++sample) {
            const float y0 = top + ((float)sample + 0.5f) * band - glyph * 0.5f;
            const float lane = glyph / (float)std::max(phasedRows[sample], 1);
            if (phasedRows[sample] < 2 || lane < 2 * monitorScale) continue;
            for (int h = 0; h < phasedRows[sample]; ++h) {
                const float y = std::floor(y0 + ((float)h + 0.5f) * lane) + 0.5f * monitorScale;
                canvas->drawLine(padX, y, padX + viewWidth, y, guide);
            }
        }
        // pass 0 outlines the selected variant's genotypes, pass 1 draws every genotype
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto &f : features) {
                if (f.genotypes.empty() || f.end < rgn.start || f.start > rgn.end) continue;
                if (pass == 0 && !f.selected) continue;
                float x0 = std::fmax((float)(f.start - rgn.start) * xScaling, 0);
                float x1 = std::fmin((float)(f.end - rgn.start) * xScaling, viewWidth);
                if (x1 - x0 < minWidth) {  // keep point variants visible when zoomed out
                    const float mid = (x0 + x1) * 0.5f;
                    x0 = mid - minWidth * 0.5f;
                    x1 = mid + minWidth * 0.5f;
                }
                x0 += padX;
                x1 += padX;
                const char *g = f.genotypes.data();
                const char *gEnd = g + f.genotypes.size();
                for (int sample = 0; sample < nSamples && g <= gEnd; ++sample) {
                    const char *tokenEnd = std::find(g, gEnd, ',');
                    const size_t length = (size_t)(tokenEnd - g);
                    // alleles of this sample: -1 missing, 0 ref, >0 alt
                    int nAlleles = 0;
                    bool phased = false;
                    for (const char *c = g; c < tokenEnd && nAlleles < 8;) {
                        if (*c == '|') { phased = true; ++c; }
                        else if (*c == '/') { ++c; }
                        else if (*c >= '0' && *c <= '9') {
                            int a = 0;
                            while (c < tokenEnd && *c >= '0' && *c <= '9') a = a * 10 + (*c++ - '0');
                            alleles[nAlleles++] = a;
                        } else { alleles[nAlleles++] = -1; ++c; }
                    }
                    const int kind = Utils::genotypeKind(g, length);
                    const float mid = top + ((float)sample + 0.5f) * band;
                    const float y0 = mid - glyph * 0.5f;
                    const float y1 = mid + glyph * 0.5f;
                    if (pass == 0) {
                        pill(x0, y0, x1, y1, halo);
                        pill(x0, y0, x1, y1, knockout);
                    } else if (kind >= 2 || (phased && nAlleles > 1)) {
                        // One lane per haplotype, the first at the bottom. A phased allele sits
                        // in its own haplotype's lane; unphased alt copies fill from the bottom,
                        // so a het is one bar and a hom alt adds a second bar on top of it.
                        const int lanes = std::max(nAlleles, 2);
                        const float lane = glyph / (float)lanes;
                        const float laneGap = lane >= 4 * monitorScale ? monitorScale * 0.5f : 0;
                        int filled = 0;
                        for (int h = 0; h < nAlleles; ++h) {
                            const int at = phased ? h : filled;
                            const float bottom = y1 - (float)at * lane;
                            if (alleles[h] > 0) {
                                pill(x0, bottom - lane + laneGap, x1, bottom - laneGap, lanePaint[at == 0 ? 0 : 1]);
                                ++filled;
                            } else if (!phased) {
                                continue;
                            } else if (alleles[h] == 0) {  // ref: a thin tick, so the lane reads as continuous
                                const float t = std::fmin(tick, lane) * 0.5f;
                                rect.setLTRB(x0, bottom - lane * 0.5f - t, x1, bottom - lane * 0.5f + t);
                                canvas->drawRect(rect, kindPaint[1]);
                            } else {
                                pill(x0, bottom - lane + laneGap, x1, bottom - laneGap, kindPaint[0]);
                            }
                        }
                    } else if (kind == 1) {
                        rect.setLTRB(x0, mid - tick * 0.5f, x1, mid + tick * 0.5f);
                        canvas->drawRect(rect, kindPaint[1]);
                    } else {
                        const float inset = monitorScale * 0.5f;
                        pill(x0 + inset, y0 + inset, x1 - inset, y1 - inset, kindPaint[0]);
                    }
                    g = tokenEnd + 1;
                }
            }
        }
        // "GT: sample" labels, boxed like the track name, when a row is tall enough for text
        const float labelHeight = fonts.overlayHeight + 4 * monitorScale;
        if (drawNames && band >= labelHeight) {
            const float rr = 2.5f * monitorScale;
            for (int sample = 0; sample < nSamples; ++sample) {
                const std::string name = trk.genotypeLabel((size_t)sample);  // same box as the editable label in drawImGuiDataLabels
                const float width = fonts.measureTextWidth(name);
                const float mid = top + ((float)sample + 0.5f) * band;
                rect.setXYWH(padX + monitorScale, mid - labelHeight * 0.5f, width + 16 * monitorScale, labelHeight);
                canvas->drawRoundRect(rect, rr, rr, opts.theme.bgPaint);
                canvas->drawRoundRect(rect, rr, rr, opts.theme.lcLabel);
                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(name.c_str(), fonts.overlay);
                canvas->drawTextBlob(blob, padX + 8 * monitorScale, mid + fonts.overlayHeight * 0.5f - monitorScale, opts.theme.tcDel);
            }
        }
    }

    // The file name (or the name given with 'name') in a box at the top left of a track
    static void nameTrack(HGW::GwTrack &trk) {
        if (trk.name.empty()) {
            std::filesystem::path fsp(trk.path);
#if defined(_WIN32) || defined(_WIN64)
            std::wstring ws = fsp.filename().wstring();
            trk.name = std::string(ws.begin(), ws.end());
#else
            trk.name = fsp.filename();
#endif
        }
    }

    static void drawTrackNameLabel(HGW::GwTrack &trk, const Themes::IniOptions &opts, SkCanvas *const canvas,
                                   const Themes::Fonts &fonts, float padX, float trackTop, float gap, float monitorScale) {
        nameTrack(trk);
        sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(trk.name.c_str(), fonts.overlay);
        const float text_width = fonts.measureTextWidth(trk.name);
        const float rr = 2.5f * monitorScale;
        const float height = trackNameHeight((float) trk.px_height, fonts.overlayHeight, monitorScale);
        const float top = trackNameTop(trackTop, (float) trk.px_height, height, gap, monitorScale);
        SkRect rect = SkRect::MakeXYWH(padX + monitorScale, top, text_width + 16 * monitorScale, height);
        canvas->drawRoundRect(rect, rr, rr, opts.theme.bgPaint);
        canvas->drawRoundRect(rect, rr, rr, opts.theme.lcLabel);
        canvas->drawTextBlob(blob, padX + 8 * monitorScale, top - monitorScale + (height + fonts.overlayHeight) * 0.5f, opts.theme.tcDel);
    }

    static SkColor mixColour(SkColor a, SkColor b, float t) {
        t = std::clamp(t, 0.0f, 1.0f);
        auto ch = [&](unsigned x, unsigned y) { return (U8CPU) std::lround((float)x + ((float)y - (float)x) * t); };
        return SkColorSetARGB(255, ch(SkColorGetR(a), SkColorGetR(b)), ch(SkColorGetG(a), SkColorGetG(b)),
                              ch(SkColorGetB(a), SkColorGetB(b)));
    }

    // SEG copy-number segments: a row per sample, coloured by the segment mean (a log2 ratio):
    // blue for losses, red for gains, fading to the background near zero
    static void drawTrackSeg(HGW::GwTrack &trk, const Utils::Region &rgn, float padX, float trackTop, float height,
                             float width, float xScaling, const Themes::IniOptions &opts, SkCanvas *const canvas,
                             const Themes::Fonts &fonts, float gap, float monitorScale, bool labels) {
        const int nRows = (int) trk.segSamples.size();
        auto *held = trk.blocksFor(rgn.chrom);
        if (nRows == 0 || !held) return;
        const float top = trackTop + gap * 0.5f;
        const float rowH = std::fmax(1.0f, (height - gap) / (float) nRows);
        std::vector<Utils::TrackBlock> blocks;
        held->findOverlaps(rgn.start, rgn.end, blocks);
        const SkColor bg = opts.theme.bgPaint.getColor();
        const SkColor gain = SkColorSetRGB(214, 55, 55), loss = SkColorSetRGB(40, 96, 214), neutral = SkColorSetRGB(128, 128, 128);
        SkPaint paint;
        paint.setAntiAlias(false);
        SkRect rect;
        for (const auto &b : blocks) {
            const float t = std::fmin(1.0f, std::fabs(b.value) / 1.5f);
            paint.setColor(std::fabs(b.value) < 0.1f ? mixColour(bg, neutral, 0.2f)
                                                     : mixColour(bg, b.value < 0 ? loss : gain, 0.15f + 0.85f * t));
            const float x0 = padX + (float)(std::max(b.start, rgn.start) - rgn.start) * xScaling;
            const float x1 = padX + (float)(std::min(b.end, rgn.end) - rgn.start) * xScaling;
            rect.setLTRB(x0, top + (float) b.level * rowH, std::fmax(x0 + 1, x1),
                         top + (float)(b.level + 1) * rowH - (rowH > 4 ? monitorScale : 0));
            canvas->drawRect(rect, paint);
        }
        if (labels && rowH >= fonts.overlayHeight * 1.1f) {  // sample names at the right, clear of the track name
            for (int i = 0; i < nRows; ++i) {
                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(trk.segSamples[i].c_str(), fonts.overlay);
                const float tw = fonts.measureTextWidth(trk.segSamples[i]);
                canvas->drawTextBlob(blob, padX + width - tw - 6 * monitorScale,
                                     top + (float) i * rowH + (rowH + fonts.overlayHeight) * 0.5f, opts.theme.tcDel);
            }
        }
    }

    // Index of the region showing chrom:pos, other than 'skip'; -1 if none
    static int regionShowing(const std::vector<Utils::Region> &regions, const std::string &chrom, int pos, int skip) {
        for (int i = 0; i < (int) regions.size(); ++i) {
            if (i != skip && Utils::sameChrom(regions[i].chrom, chrom) && pos >= regions[i].start && pos <= regions[i].end) return i;
        }
        return -1;
    }

    static SkPaint bedpeArcPaint(const SkPaint &faceColour, float monitorScale) {
        SkPaint p = faceColour;
        p.setStyle(SkPaint::kStroke_Style);
        p.setStrokeWidth(1.5f * monitorScale);
        p.setAntiAlias(true);
        return p;
    }

    // An arc between x1 and x2 rising from 'base', at most 'maxH' tall
    static void drawArc(SkCanvas *canvas, float x1, float x2, float base, float maxH, const SkPaint &paint) {
        const float h = std::fmin(maxH, std::fmax(6.0f, std::fabs(x2 - x1) * 0.5f));
        SkPathBuilder path;
        path.moveTo(x1, base);
        path.quadTo((x1 + x2) * 0.5f, base - 2.0f * h, x2, base);  // the curve peaks at h
        canvas->drawPath(path.snapshot(), paint);
    }

    // BEDPE pairs within one region: arcs when both ends are in view, and a short curve towards
    // the partner (labelled with its position) when it is elsewhere. Pairs whose other end is in
    // another region shown side by side are drawn by drawBedpeLinks()
    static void drawTrackBedpe(HGW::GwTrack &trk, const std::vector<Utils::Region> &regions, int regionIdx,
                               float padX, float trackTop, float height, float xScaling,
                               const Themes::IniOptions &opts, SkCanvas *const canvas, const Themes::Fonts &fonts,
                               float gap, float monitorScale) {
        const Utils::Region &rgn = regions[regionIdx];
        auto *held = trk.blocksFor(rgn.chrom);
        if (!held) return;
        std::vector<Utils::TrackBlock> blocks;
        held->findOverlaps(rgn.start, rgn.end, blocks);
        const float base = trackTop + height - gap;
        const float maxH = std::fmax(4.0f, height - 3.0f * gap);
        const SkPaint arc = bedpeArcPaint(trk.faceColour, monitorScale);
        SkPaint tick = arc;
        tick.setStrokeWidth(monitorScale);
        for (const auto &b : blocks) {
            if (b.parts.size() < 3) continue;
            const int mid = (b.start + b.end) / 2;
            const float x = padX + (float)(mid - rgn.start) * xScaling;
            canvas->drawLine(x, base, x, base + gap * 0.6f, tick);
            int ps = 0, pe = 0;
            try { ps = std::stoi(b.parts[1]); pe = std::stoi(b.parts[2]); } catch (...) { continue; }
            const std::string &pc = b.parts[0];
            const int pmid = (ps + pe) / 2;
            const bool sameView = Utils::sameChrom(pc, rgn.chrom) && pmid >= rgn.start && pmid <= rgn.end;
            if (sameView) {
                if (b.vartype == "A") {
                    drawArc(canvas, x, padX + (float)(pmid - rgn.start) * xScaling, base, maxH, arc);
                }
                continue;
            }
            if (regionShowing(regions, pc, pmid, regionIdx) >= 0) continue;  // drawn across regions
            // Partner out of view: a curve leaving towards it, with its position
            const bool left = Utils::sameChrom(pc, rgn.chrom) && pmid < rgn.start;
            const float w = std::fmin(40.0f * monitorScale, maxH);
            const float xe = left ? x - w : x + w;
            SkPathBuilder path;
            path.moveTo(x, base);
            path.quadTo(x, base - w, xe, base - w);
            canvas->drawPath(path.snapshot(), arc);
            if (opts.data_labels || height > fonts.overlayHeight * 3) {
                std::string label = pc + ":" + std::to_string(pmid + 1);
                const float tw = fonts.measureTextWidth(label);
                const float tx = left ? xe - tw - 2 * monitorScale : xe + 2 * monitorScale;
                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(label.c_str(), fonts.overlay);
                canvas->drawTextBlob(blob, tx, base - w + fonts.overlayHeight * 0.4f, opts.theme.tcDel);
            }
        }
    }

    // BEDPE pairs whose two ends are in different regions shown side by side: one arc across
    // the columns, drawn after the tracks so it is not clipped to either column
    static void drawBedpeLinks(std::vector<HGW::GwTrack> &tracks, const std::vector<Utils::Region> &regions,
                               SkCanvas *const canvas, const drawContext &ctx) {
        if (regions.size() < 2) return;
        float trackTop = ctx.tracksTop;
        const float left = ctx.colLeft(0);
        const float right = ctx.colLeft(regions.size() - 1) + ctx.colWidth(regions.size() - 1);
        for (auto &trk : tracks) {
            const float height = (float) trk.px_height;
            if (height > 0 && trk.kind == HGW::BEDPE) {
                const float base = trackTop + height - ctx.gap;
                const SkPaint arc = bedpeArcPaint(trk.faceColour, ctx.monitorScale);
                canvas->save();
                canvas->clipRect({left, trackTop, right, std::fmin(trackTop + height, ctx.fb_height - ctx.sliderSpace)}, false);
                for (int i = 0; i < (int) regions.size(); ++i) {
                    const Utils::Region &rgn = regions[i];
                    auto *held = trk.blocksFor(rgn.chrom);
                    if (rgn.end <= rgn.start || !held) continue;
                    std::vector<Utils::TrackBlock> blocks;
                    held->findOverlaps(rgn.start, rgn.end, blocks);
                    for (const auto &b : blocks) {
                        if (b.parts.size() < 3) continue;
                        int ps = 0, pe = 0;
                        try { ps = std::stoi(b.parts[1]); pe = std::stoi(b.parts[2]); } catch (...) { continue; }
                        const int pmid = (ps + pe) / 2;
                        const std::string &pc = b.parts[0];
                        if (Utils::sameChrom(pc, rgn.chrom) && pmid >= rgn.start && pmid <= rgn.end) continue;  // drawn in its column
                        const int j = regionShowing(regions, pc, pmid, i);
                        // each pair once: from the end in the lower-numbered region
                        if (j < 0 || j < i) continue;
                        const Utils::Region &other = regions[j];
                        const float xScaleI = (ctx.colWidth(i) - 2 * ctx.gap) / (float)(rgn.end - rgn.start);
                        const float xScaleJ = (ctx.colWidth(j) - 2 * ctx.gap) / (float)(other.end - other.start);
                        const float x1 = ctx.colLeft(i) + ctx.gap + (float)((b.start + b.end) / 2 - rgn.start) * xScaleI;
                        const float x2 = ctx.colLeft(j) + ctx.gap + (float)(pmid - other.start) * xScaleJ;
                        drawArc(canvas, x1, x2, base, std::fmax(4.0f, height - 3.0f * ctx.gap), arc);
                    }
                }
                canvas->restore();
            }
            trackTop += (float) std::fmax(0.0, trk.px_height);
        }
    }

    void drawTracks(Themes::IniOptions &opts, SkCanvas *const canvas, std::vector<HGW::GwTrack> &tracks,
                    std::vector<Utils::Region> &regions, const Themes::Fonts &fonts, const drawContext& ctx,
                    std::vector<Segs::ReadCollection>* collections) {

        // Extract values from ctx
        const float fb_height = ctx.fb_height;
        const float gap = ctx.gap;
        const float monitorScale = ctx.monitorScale;
        const float sliderSpace = ctx.sliderSpace;
        
        // All tracks are converted to TrackBlocks and then drawn
        if (tracks.empty() || regions.empty()) {
            return;
        }
        float gap2 = 2 * gap;
        float padX = gap;

        // start of tracks on canvas (GwPlot::tracksTop). Floored at refSpace: drawRef()
        // paints the reference bases before this runs, so an oversized panel would
        // otherwise cover that row.
        const float y = ctx.tracksTop;

        SkRect rect{};
        SkPathBuilder path{};
        SkPathBuilder path2{};

        bool expanded = opts.expand_tracks;
        for (auto &trk: tracks) {
            trk.contentPx = 0;  // the tallest region's rows, measured below
            trk.scaleShown.assign(trk.isSignal() ? regions.size() : 0, {0.0f, -1.0f});
        }
        SignalScales signalScales(tracks, regions);

        int regionIdx = 0;
        for (auto &rgn: regions) {
            if (rgn.end <= rgn.start) {
                regionIdx += 1;
                continue;
            }
            // This region's column (GwPlot::regionLefts / regionWidths)
            const float stepX = ctx.colWidth((size_t) regionIdx);
            padX = ctx.colLeft((size_t) regionIdx) + gap;
            bool any_text = true;
            float xScaling = (stepX - gap2) / (float) (rgn.end - rgn.start);
            float trackTop = y;  // top of the current track
            int trackIdx = 0;

            // resize without clear(): each inner vector is cleared below, so its capacity is kept between redraws
            rgn.featuresInView.resize(tracks.size());
            rgn.featureLevels.assign(tracks.size(), 0);
            for (auto &trk: tracks) {
                if (trk.px_height <= 0) {  // hidden
                    rgn.featuresInView[trackIdx].clear();
                    trackIdx += 1;
                    continue;
                }

                SkPaint &faceColour = trk.faceColour;
                SkPaint &shadedFaceColour = trk.shadedFaceColour;

                float right = ((float) (rgn.end - rgn.start) * xScaling) + padX;
                const float trackBottom = std::fmin(trackTop + trk.px_height, fb_height - sliderSpace);
                canvas->save();
                // Clip to this track so features and labels cannot spill into its neighbours
                canvas->clipRect({padX, trackTop, right, trackBottom}, false);

                if (trk.isSignal()) {
                    signalScales.fetch(trk, regionIdx, rgn);
                } else if (trk.kind != HGW::INTRON) {
                    trk.fetch(&rgn);
                }
                if (trk.isSignal() || trk.kind == HGW::SEG || trk.kind == HGW::BEDPE) {
                    rgn.featuresInView[trackIdx].clear();  // no stale features if tracks were reordered
                    if (trk.isSignal()) {
                        const auto known = signalScales.axes.find(&trk);
                        const bool empty = trk.bigWig_intervals == nullptr || trk.bigWig_intervals->l == 0;
                        if (known != signalScales.axes.end() || !empty) {
                            float lo = std::numeric_limits<float>::infinity(), hi = -lo;
                            if (known == signalScales.axes.end()) signalRange(trk, rgn, false, lo, hi);
                            const auto axis = known == signalScales.axes.end() ? signalAxis(lo, hi) : known->second;
                            trk.scaleShown[regionIdx] = axis;
                            const bool named = regionIdx == 0 && opts.data_labels && trk.kind != HGW::BIGWIG;
                            if (named) nameTrack(trk);
                            drawTrackSignal(trk, rgn, axis, padX, trackTop, stepX, (float) trk.px_height, xScaling, named,
                                            opts, canvas, fonts, ctx);
                        }
                    } else if (trk.kind == HGW::SEG) {
                        drawTrackSeg(trk, rgn, padX, trackTop, (float) trk.px_height, stepX - 2 * gap, xScaling, opts, canvas,
                                     fonts, gap, monitorScale, regionIdx == 0 && opts.data_labels);
                    } else {
                        drawTrackBedpe(trk, regions, regionIdx, padX, trackTop, (float) trk.px_height, xScaling,
                                       opts, canvas, fonts, gap, monitorScale);
                    }
                    if (trk.kind != HGW::BIGWIG && opts.data_labels && regionIdx == 0) {
                        drawTrackNameLabel(trk, opts, canvas, fonts, padX, trackTop, gap, monitorScale);
                    }
                    trackIdx += 1;
                    trackTop += trk.px_height;
                    canvas->restore();
                    continue;
                }

                std::vector<TextItem> text;

                bool isGFF = trk.kind == HGW::GFF3_NOI || trk.kind == HGW::GFF3_IDX || trk.kind == HGW::GTF_NOI || trk.kind == HGW::GTF_IDX;

                // features are the visible blocks (bed, genes, transcripts etc)
                std::vector<Utils::TrackBlock> &features = rgn.featuresInView[trackIdx];
                features.clear();
                if (trk.kind == HGW::INTRON) {
                    if (collections != nullptr && trk.bamIndex >= 0) {
                        // Match the ReadCollection for this bam + this region.
                        for (auto& rc : *collections) {
                            if (rc.bamIdx == trk.bamIndex && rc.region == &rgn) {
                                Intron::extractCanonicalIntrons(rc, opts.splice_cluster_eps,
                                                                opts.min_junction_reads, features);
                                break;
                            }
                        }
                    }
                } else if (isGFF) {
                    HGW::collectGFFTrackData(trk, features);
                } else {
                    HGW::collectTrackData(trk, features);
                }

                if (trk.kind == HGW::INTRON && trk.sashimi) {
                    for (auto &f : features) f.level = 0;
                    rgn.featureLevels[trackIdx] = 1;
                    drawSashimi(canvas, features, rgn, padX, xScaling, trackTop, (float) trk.px_height, gap,
                                monitorScale, opts, fonts, ctx);
                    if (opts.data_labels && regionIdx == 0) {
                        drawTrackNameLabel(trk, opts, canvas, fonts, padX, trackTop, gap, monitorScale);
                    }
                    trackIdx += 1;
                    trackTop += trk.px_height;
                    canvas->restore();
                    continue;
                }

                // Label fields chosen for this track replace the default feature label
                if (trk.resolveLabelFields()) {
                    for (auto &f : features) trk.featureLabel(f, f.label);
                }

                // find the level of each feature
                int nLevels = Segs::findTrackY(features, expanded, rgn);
                rgn.featureLevels[trackIdx] = nLevels;
                std::vector<float> labelsEndLevels(nLevels, 0);

                // VCF/BCF tracks keep a slim row per sample below the variants, for genotypes
                const int nSamples = (int)trk.sampleNames.size();
                float genotypeBand = 0;
                trk.genotypePx = 0;
                if (nSamples > 0 && !isGFF && trk.kind != HGW::INTRON) {
                    // room for the boxed sample label when labels are shown, else just the glyph
                    const float wanted = opts.data_labels ? fonts.overlayHeight + 6 * monitorScale : 12 * monitorScale;
                    const float space = std::fmin((float)nSamples * wanted, (float)trk.px_height * 0.65f);
                    if (space / (float)nSamples >= 3 * monitorScale) {
                        genotypeBand = space / (float)nSamples;
                        trk.genotypePx = space + gap * 0.5f;
                    }
                }
                const float featureHeight = (float)trk.px_height - trk.genotypePx;

                const TrackRowLayout rows = trackRowLayout(trackTop, featureHeight, nLevels,
                                                           fonts.overlayHeight, gap, monitorScale,
                                                           trk.scrollRows, trk.scrollPx);
                trk.contentPx = std::fmax(trk.contentPx, rows.content);
                const bool scrolled = rows.content > featureHeight;
                if (scrolled) {  // rows scroll under the feature area only, not the genotype bands
                    canvas->save();
                    canvas->clipRect({padX, trackTop + monitorScale, right, std::fmin(trackTop + featureHeight, trackBottom)}, false);  // below the divider
                }
                float blockStep = rows.rowStep;
                float h = rows.h;

                float h2 = h * 0.5;
                float h4 = h2 * 0.5;

                float customPointSlop = h2 * 0.9f;

                float textLevelEnd = 0;  // makes sure text doesnt overlap on same level

                // For INTRON tracks the colour/thickness encoding uses a FIXED support
                // range of 1..30 (anything >=30 is clamped). Palette is theme-aware
                // light=low for 'igv', reversed for dark/slate.
                // const bool intronLightIsLow = (opts.theme_str == "igv");

                for (auto &f: features) {
                    const int level = std::clamp(f.level, 0, nLevels - 1);  // -1 = not drawn
                    // Block top in canvas coordinates; the draw helpers take y=0 plus this.
                    float padY_track = std::round(trackRowBlockTop(rows, level));
                    float *fLevelEnd = (nLevels > 1) ? &labelsEndLevels[level] : &textLevelEnd;
                    int strand = f.strand;
                    f.selected = ctx.selectedFeatureTrack == trackIdx
                              && f.start == ctx.selectedFeatureStart
                              && f.end == ctx.selectedFeatureEnd
                              && f.name == ctx.selectedFeatureName
                              && f.parent == ctx.selectedFeatureParent
                              && f.line == ctx.selectedFeatureLine
                              && rgn.chrom == ctx.selectedFeatureChrom;

                    if (trk.kind == HGW::INTRON) {
                        bool intronSelected = ctx.selectedIntronStart == f.start
                                           && ctx.selectedIntronEnd == f.end
                                           && ctx.selectedIntronStrand == f.strand
                                           && ctx.selectedIntronChrom == rgn.chrom;
                        drawIntronBlock(canvas, opts, f, rgn, xScaling, padX, 0, padY_track, h,
                                        monitorScale, customPointSlop, fonts, trk.px_height, nLevels,
                                        text, path, intronSelected);
                        continue;
                    }

                    bool isBed12Feature = !f.s.empty() && !f.e.empty() && f.s.size() == f.e.size();
                    if (isGFF || isBed12Feature) {
                        if (!f.anyToDraw || f.start > rgn.end || f.end < rgn.start) {
                            continue;
                        }
                        SkPaint own = faceColour, ownShaded = shadedFaceColour;
                        if (f.colour != 0) {
                            own.setColor((SkColor)f.colour);
                            ownShaded.setColor(SkColorSetA((SkColor)f.colour, 127));
                        }
                        drawGappedTrackBlock(opts, canvas, tracks, regions, fonts, f, any_text, rgn, rect, path, path2,
                                            padX, padY_track, stepX, blockStep, 0, h, h2, h4, xScaling, nLevels, fLevelEnd,
                                            text, own, ownShaded, strand, customPointSlop, ctx);

                    } else {
                        if (f.selected) {
                            SkPaint halo = selectionHaloPaint(opts, monitorScale);
                            SkPaint knockout = selectionKnockoutPaint(opts);
                            for (SkPaint *p : {&halo, &knockout}) {
                                drawTrackBlock(f.start, f.end, f.name, rgn, rect, path, padX, padY_track, 0, h, stepX, featureHeight,
                                            xScaling, opts, canvas, fonts, false, true, false, fLevelEnd, f.vartype,
                                            text, false, false, *p, strand, customPointSlop, ctx, true);
                            }
                        }
                        SkPaint ownColour;  // a region of interest given its own colour, or a BED itemRgb
                        const bool hasOwn = f.colour != 0;
                        if (hasOwn) { ownColour = faceColour; ownColour.setColor((SkColor)f.colour); }
                        drawTrackBlock(f.start, f.end, f.displayName(), rgn, rect, path, padX, padY_track, 0, h, stepX, featureHeight,
                                    xScaling, opts, canvas, fonts, any_text, true, false, fLevelEnd, f.vartype,
                                    text, opts.sv_arcs, trk.kind == HGW::FType::ROI, hasOwn ? ownColour : faceColour, strand, customPointSlop, ctx);
                    }
                }

                if (rows.labels) {
                    for (const auto&t: text) {
                        canvas->drawTextBlob(t.text, t.x, t.y, opts.theme.tcDel);
                    }
                }
                if (scrolled) canvas->restore();

                if (genotypeBand > 0) {
                    // the stacked pills together are as tall as one of the track's own blocks
                    const float glyph = std::fmax(std::fmin(h, genotypeBand - monitorScale), monitorScale);
                    drawTrackGenotypes(canvas, opts, fonts, features, trk, rgn, padX, xScaling,
                                       trackTop + featureHeight, genotypeBand, glyph, monitorScale,
                                       regionIdx == 0 && opts.data_labels);
                }

                // Draw data labels
                if (opts.data_labels && regionIdx == 0) {
                    drawTrackNameLabel(trk, opts, canvas, fonts, padX, trackTop, gap, monitorScale);
                }

                trackIdx += 1;
                trackTop += trk.px_height;

                canvas->restore();
            }
            regionIdx += 1;
        }
        drawBedpeLinks(tracks, regions, canvas, ctx);
        opts.theme.lcLightJoins.setAntiAlias(false);

    }

    std::string floatToStringCommas(double num, int precision=1) {
        std::stringstream stream;
        std::string s;
        int n;
        if ((float)((int)num) == num) {
            precision = 0;
        }
        if (precision > 0) {
            stream << std::fixed << std::setprecision(precision) << num;
            s = stream.str();
            size_t dotPos = s.find('.');
            if (dotPos != std::string::npos) {
                n = dotPos - 3;
            } else {
                n = s.size() - 3;
            }
        } else {
            s = std::to_string(int(num));
            n = s.size() - 3;
        }
        int end = (num >= 0) ? 0 : 1;
        while (n > end) {
            s.insert(n, ",");
            n -= 3;
        }
        return s;
    }

    void posToText(int num, int regionLen, std::string &a) {
        assert (num >= 0);
        if (num == 0) {
            a = "0";
            return;
        }
        int rounding = std::ceil(std::log10(regionLen));
        double d;
        switch (rounding) {
            case 0:
            case 1:
            case 2:
                a = floatToStringCommas(num, 0);
                a += " bp";
                break;
            case 3:
            case 4:
                d = (double)num / 1e3;
                d = std::floor(d * 10) / 10;
                a = floatToStringCommas((float)d, 1);
                a += " kb";
                break;
            case 5:
                d = (double)num / 1e3;
                d = std::floor(d * 10) / 10;
                a = Term::intToStringCommas((int)d - 1);
                a += " kb";
                break;
            case 6:
                d = (double)num / 1e6;
                d = std::floor(d * 10) / 10;
                a = Utils::removeZeros((float)d);
                a += " mb";
                break;
            default:
                d = (double)num / 1e6;
                d = std::ceil(d * 10) / 10;
                a = floatToStringCommas(d);
                a += " mb";
                break;
        }
    }

    double NiceNumber (const double Value, const int Round) {  // https://stackoverflow.com/questions/4947682/intelligently-calculating-chart-tick-positions
        int    Exponent;
        double Fraction;
        double NiceFraction;
        Exponent = (int) floor(log10(Value));
        Fraction = Value/pow(10, (double)Exponent);
        if (Round) {
            if (Fraction < 1.5)
                NiceFraction = 1.0;
            else if (Fraction < 3.0)
                NiceFraction = 2.0;
            else if (Fraction < 7.0)
                NiceFraction = 5.0;
            else
                NiceFraction = 10.0;
        }
        else {
            if (Fraction <= 1.0)
                NiceFraction = 1.0;
            else if (Fraction <= 2.0)
                NiceFraction = 2.0;
            else if (Fraction <= 5.0)
                NiceFraction = 5.0;
            else
                NiceFraction = 10.0;
        }

        return NiceFraction*pow(10, (double)Exponent);
    }

    int calculateInterval(int regionLen) {
        assert (regionLen > 0);
        int interval = std::pow(10, std::floor(std::log10(regionLen)) - 1);
        return interval;
    }

    // The outline of a chromosome: rounded ends, and a waist at the centromere (cen0 to cen1, empty
    // when there is none or it is too close to an end)
    static SkPath chromosomeShape(const SkRect& r, float cen0, float cen1) {
        SkPathBuilder p;
        const float h = r.height(), rad = std::min(h, r.width()) * 0.5f, k = rad * 0.5523f;
        const float mid = (cen0 + cen1) * 0.5f, half = std::max((cen1 - cen0) * 0.5f, h * 0.55f);
        const float a = mid - half, b = mid + half;
        const bool waist = cen1 > cen0 && a > r.left() + rad && b < r.right() - rad;
        const float pinch = h * 0.34f, bend = half * 0.6f;  // the waist keeps a third of the height
        p.moveTo(r.left() + rad, r.top());
        if (waist) {
            p.lineTo(a, r.top());
            p.cubicTo(a + bend, r.top(), mid - bend * 0.5f, r.top() + pinch, mid, r.top() + pinch);
            p.cubicTo(mid + bend * 0.5f, r.top() + pinch, b - bend, r.top(), b, r.top());
        }
        p.lineTo(r.right() - rad, r.top());
        p.cubicTo(r.right() - rad + k, r.top(), r.right(), r.centerY() - k, r.right(), r.centerY());
        p.cubicTo(r.right(), r.centerY() + k, r.right() - rad + k, r.bottom(), r.right() - rad, r.bottom());
        if (waist) {
            p.lineTo(b, r.bottom());
            p.cubicTo(b - bend, r.bottom(), mid + bend * 0.5f, r.bottom() - pinch, mid, r.bottom() - pinch);
            p.cubicTo(mid - bend * 0.5f, r.bottom() - pinch, a + bend, r.bottom(), a, r.bottom());
        }
        p.lineTo(r.left() + rad, r.bottom());
        p.cubicTo(r.left() + rad - k, r.bottom(), r.left(), r.centerY() + k, r.left(), r.centerY());
        p.cubicTo(r.left(), r.centerY() - k, r.left() + rad - k, r.top(), r.left() + rad, r.top());
        p.close();
        return p.snapshot();
    }

    // draw scale bar and ideogram
    void drawChromLocation(const Themes::IniOptions &opts,
                           const Themes::Fonts &fonts,
                           std::vector<Utils::Region> &regions,
                           const std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                           SkCanvas *const canvas, const drawContext& ctx) {
        const float fb_height = ctx.fb_height - ctx.commandBarSpace - ctx.sliderLift;
        const float monitorScale = ctx.monitorScale;
        const float plot_gap = ctx.gap;
        const bool addLocation = ctx.drawLocation;

        SkPaint paint, line;
//        paint.setARGB(255, 240, 32, 73);
        paint.setARGB(255, 220, 32, 73);

        paint.setStrokeWidth(monitorScale * 2);
        paint.setStyle(SkPaint::kStroke_Style);

        paint.setAntiAlias(true);

        line.setColor((opts.theme_str == "dark" || opts.theme_str == "tide" || opts.theme_str == "okabe") ? SK_ColorGRAY : SK_ColorBLACK);
        line.setStrokeWidth(monitorScale);
        line.setStyle(SkPaint::kStroke_Style);
        line.setAntiAlias(true);
        SkRect rect{};
        SkRect clip{};
        SkPathBuilder path{};

        // Note sliderSpace = plot_gap * 4;
        // Region box
        float box_height = plot_gap * 2;
        float box_top = fb_height - (plot_gap * 3 );
        // Ideogram box
        float ideo_box_height = plot_gap;
        float ideo_box_top = fb_height - (plot_gap * 2.5);
        float horizontal_line = ideo_box_top + (ideo_box_height / 2);;

        float yh = scaleBarTickHeight(ctx.fb_height, plot_gap, monitorScale);

        float chrom_name_text_bottom = fb_height - plot_gap - plot_gap + (fonts.overlayHeight / 2);
        int regionIdx = -1;
        for (auto& region: regions) {
            regionIdx += 1;

            if (region.regionLen <= 0 || region.chromLen <= 0) {
                continue;
            }

            // This region's column (GwPlot::regionLefts / regionWidths)
            const float colLeftX = ctx.colLeft((size_t) regionIdx);
            const float colWidth = ctx.colWidth((size_t) regionIdx);
            sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(region.chrom.c_str(), fonts.overlay);
            canvas->drawTextBlob(blob, colLeftX + plot_gap, chrom_name_text_bottom, opts.theme.tcDel);

            region.chromNameWidth = fonts.measureTextWidth(region.chrom);

            float h_gap = region.chromNameWidth + plot_gap + plot_gap;

            const float drawWidth = colWidth - h_gap - plot_gap - plot_gap;  // Ideogram
            const float scaleWidth = colWidth - plot_gap - plot_gap;

            if (drawWidth < 0) {
                region.ideogramStart = -1;
                region.ideogramEnd = -1;
                continue;
            }

            float s = (float)region.start / (float)region.chromLen;
            float e = (float)region.end / (float)region.chromLen;
            float w = (e - s) * drawWidth;
            if (w < 3) {
                w = 3;
            }
            float xp = colLeftX + h_gap;

            region.ideogramStart = xp;
            region.ideogramEnd = xp + drawWidth;

            if (addLocation || !ideogram.empty()) {
                auto it = ideogram.find(region.chrom);
                if (it == ideogram.end() || it->second.empty()) {
                    path.reset();
                    path.moveTo(region.ideogramStart, horizontal_line );
                    path.lineTo(region.ideogramEnd, horizontal_line);
                    canvas->drawPath(path.snapshot(), line);
                } else {
                    auto xOf = [&](int pos) { return xp + (float)((double)pos / (double)region.chromLen) * drawWidth; };
                    float cen0 = 0, cen1 = 0;
                    for (const auto& b : it->second) {
                        if (!b.centromere) continue;
                        if (cen1 <= cen0) cen0 = xOf(b.start);
                        cen1 = xOf(b.end);
                    }
                    rect.setLTRB(xp, ideo_box_top, xp + drawWidth, ideo_box_top + ideo_box_height);
                    const SkPath shape = chromosomeShape(rect, cen0, cen1);
                    canvas->save();
                    canvas->clipPath(shape, SkClipOp::kIntersect, true);
                    for (const auto& b : it->second) {
                        rect.setLTRB(xOf(b.start), ideo_box_top, xOf(b.end), ideo_box_top + ideo_box_height);
                        SkPaint fill = b.paint;
                        fill.setAntiAlias(false);  // no light seams where bands meet
                        canvas->drawRect(rect, fill);
                    }
                    canvas->restore();
                    canvas->drawPath(shape, line);
                }
            }
            if (addLocation) {
                rect.setXYWH(xp + (s * drawWidth),
                             box_top,
                             w,
                             box_height);
                const float round = std::min(3 * monitorScale, w * 0.5f);
                SkPaint inside = paint;
                inside.setStyle(SkPaint::kFill_Style);
                inside.setAlpha(40);
                canvas->drawRoundRect(rect, round, round, inside);
                canvas->drawRoundRect(rect, round, round, paint);
            }

            // draw scale bar at top
            if (opts.scale_bar) {

                float top2 = fonts.overlayHeight + plot_gap + ctx.topMenuSpace;

                // Scale number of tick divisions by column width (10 ticks at ~800px, fewer for narrower)
                int nTicks = std::max(2, (int)(scaleWidth / (80 * monitorScale)));
                double nice_range = NiceNumber((double)region.regionLen, 0);
                double nice_tick = NiceNumber(nice_range/(nTicks - 1), 1) * 2;
                if (nice_tick < 1) {
                    continue;
                }

                canvas->save();
                clip.setXYWH(plot_gap + colLeftX, ctx.topMenuSpace + 1, scaleWidth, fonts.overlayHeight * 2 + plot_gap);
                canvas->clipRect(clip, SkClipOp::kIntersect );

                int position = (region.start / (int)nice_tick) * (int)nice_tick;
                int num_divisions = nice_range / nice_tick;

                std::string text;
                std::string last;
                SkPathBuilder path;
                double xScaling = (scaleWidth / (double)region.regionLen);

                float xOffset = plot_gap + colLeftX;
                float last_x = -1;

                for (int i = 0; i <= num_divisions; ++i) {

                    float x_pos = xOffset + ((position - region.start) * xScaling) - (xScaling*0.5);
                    if (ctx.gapX) x_pos = ctx.gapX(x_pos, regionIdx);
                    if (position == 0) {
                        last_x = x_pos;
                        position += nice_tick;
                        continue;
                    }
                    last_x = last_x + ((x_pos - last_x) * 0.5);

                    if (last_x > 0) {
                        path.moveTo(last_x, top2 + yh*0.2);
                        path.lineTo(last_x, top2 + yh*0.70);
                        canvas->drawPath(path.snapshot(), opts.theme.lcJoins);
                    }

                    path.moveTo(x_pos, top2 + yh*0.2);
                    path.lineTo(x_pos, top2 + yh*0.70);
                    canvas->drawPath(path.snapshot(), opts.theme.lcJoins);

                    last_x = x_pos;

                    posToText(position, region.regionLen, text);

                    sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(text.c_str(), fonts.overlay);
                    float text_width = fonts.overlay.measureText(text.c_str(), text.length(), SkTextEncoding::kUTF8);
                    float t_half = text_width * 0.5;
                    canvas->drawTextBlob(blob, x_pos - t_half, top2, opts.theme.tcDel);
                    last = text;
                    position += nice_tick;
                }
                canvas->restore();

            }
        }
    }

} // Drawing
