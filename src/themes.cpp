//
// Created by kez on 01/08/22.
//
#include <filesystem>
#include <cstdlib>
#if !defined(_WIN32) && !defined(_WIN64)
#include <pwd.h>
#include <sys/types.h>
#include <unistd.h>
#endif
#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif
#include "imgui.h"
#include "menu.h"
#include "themes.h"
#include "glfw_keys.h"
#include "parser.h"
#include "defaultIni.hpp"
#include "ankerl_unordered_dense.h"
#include "gw_fonts.h"
#include "htslib/bgzf.h"
#include "htslib/hfile.h"
#include "htslib/kstring.h"

#include "include/core/SkFontMgr.h"
#include "include/core/SkPathEffect.h"
#include "include/effects/SkDashPathEffect.h"
#if !defined(OLD_SKIA) || OLD_SKIA == 0
    #if defined(__APPLE__)
        #include <CoreText/CoreText.h>
        #include "include/ports/SkFontMgr_mac_ct.h"
    #elif defined(_WIN32) || defined(_WIN64)
        #include "include/ports/SkTypeface_win.h"
    #elif defined(__EMSCRIPTEN__)
        // No platform font service in WASM. Use the custom/FreeType manager so
        // that makeFromData() can parse the embedded Aileron font bytes.
        #include "include/ports/SkFontMgr_empty.h"
    #else
        #include <fontconfig/fontconfig.h>
        #include "include/ports/SkFontMgr_fontconfig.h"
        #include "include/ports/SkFontScanner_FreeType.h"
        #include "include/ports/SkFontConfigInterface.h"
        #include "include/ports/SkFontMgr_FontConfigInterface.h"
    #endif
    #include "include/core/SkFontMetrics.h"
#endif

#if !defined(__EMSCRIPTEN__)
    #include <curl/curl.h>
    #include <curl/easy.h>
#endif


namespace Themes {

    SkScalar intervals[] = {10.0f, 5.0f}; // Length of dash, length of gap

    EXPORT BaseTheme::BaseTheme() {

//        fcCoverage.setStyle(SkPaint::kStrokeAndFill_Style);
        fcCoverage.setStyle(SkPaint::kFill_Style);
        fcCoverage.setStrokeWidth(0);

        // Set ARGB values directly for each SkPaint object in the mate_fc vector
        mate_fc[0].setARGB(255, 158, 1, 66);
        mate_fc[1].setARGB(255, 179, 24, 71);
        mate_fc[2].setARGB(255, 203, 51, 76);
        mate_fc[3].setARGB(255, 220, 73, 75);
        mate_fc[4].setARGB(255, 233, 92, 71);
        mate_fc[5].setARGB(255, 244, 114, 69);
        mate_fc[6].setARGB(255, 248, 142, 82);
        mate_fc[7].setARGB(255, 252, 167, 94);
        mate_fc[8].setARGB(255, 253, 190, 110);
        mate_fc[9].setARGB(255, 253, 212, 129);
        mate_fc[10].setARGB(255, 254, 228, 147);
        mate_fc[11].setARGB(255, 254, 242, 169);
        mate_fc[12].setARGB(255, 254, 254, 190);
        mate_fc[13].setARGB(255, 244, 250, 174);
        mate_fc[14].setARGB(255, 233, 246, 158);
        mate_fc[15].setARGB(255, 213, 238, 155);
        mate_fc[16].setARGB(255, 190, 229, 160);
        mate_fc[17].setARGB(255, 164, 218, 164);
        mate_fc[18].setARGB(255, 134, 206, 164);
        mate_fc[19].setARGB(255, 107, 196, 164);
        mate_fc[20].setARGB(255, 83, 173, 173);
        mate_fc[21].setARGB(255, 61, 148, 183);
        mate_fc[22].setARGB(255, 57, 125, 184);
        mate_fc[23].setARGB(255, 76, 101, 172);
        mate_fc[24].setARGB(255, 94, 79, 162);
        mate_fc[25].setARGB(255, 255, 255, 229);
        mate_fc[26].setARGB(255, 252, 254, 215);
        mate_fc[27].setARGB(255, 249, 253, 200);
        mate_fc[28].setARGB(255, 246, 251, 184);
        mate_fc[29].setARGB(255, 237, 248, 178);
        mate_fc[30].setARGB(255, 227, 244, 170);
        mate_fc[31].setARGB(255, 216, 239, 162);
        mate_fc[32].setARGB(255, 202, 233, 156);
        mate_fc[33].setARGB(255, 187, 227, 149);
        mate_fc[34].setARGB(255, 172, 220, 141);
        mate_fc[35].setARGB(255, 155, 213, 135);
        mate_fc[36].setARGB(255, 137, 205, 127);
        mate_fc[37].setARGB(255, 119, 197, 120);
        mate_fc[38].setARGB(255, 101, 189, 111);
        mate_fc[39].setARGB(255, 82, 179, 102);
        mate_fc[40].setARGB(255, 64, 170, 92);
        mate_fc[41].setARGB(255, 55, 158, 84);
        mate_fc[42].setARGB(255, 44, 144, 75);
        mate_fc[43].setARGB(255, 34, 131, 66);
        mate_fc[44].setARGB(255, 23, 122, 62);
        mate_fc[45].setARGB(255, 11, 112, 58);
        mate_fc[46].setARGB(255, 0, 103, 54);
        mate_fc[47].setARGB(255, 0, 92, 50);
        mate_fc[48].setARGB(255, 0, 79, 45);
        mate_fc[49].setARGB(255, 0, 69, 41);

        ecMateUnmapped.setARGB(255, 255, 0, 0);
        ecMateUnmapped.setStyle(SkPaint::kStroke_Style);
        ecMateUnmapped.setStrokeWidth(1);

        fcIns.setStyle(SkPaint::kFill_Style);

        lwMateUnmapped = 0.5;
        lwSplit = 0.5;
        lwCoverage = 1;

        lcCoverage.setARGB(255, 162, 192, 192);

        alpha = 204;
        mapq0_alpha = 102;

        fcMarkers.setStyle(SkPaint::kStrokeAndFill_Style);
        fcMarkers.setStrokeWidth(3);

        fcOther.setARGB(127, 255, 0, 0);
        fcUnmod.setARGB(255, 0, 175, 185);  // light themes; dark themes set their own
        fcDelDot.setARGB(255, 80, 80, 80);  // dot marking a large deletion when zoomed out
        // UI accent: selected tabs, checkboxes, slider thumbs and focus in the ImGui chrome
        fcAccent.setARGB(255, 88, 146, 240);   // light blue face of the GW logo
        fcRoi.setARGB(180, 230, 10, 45);
        fcRoi.setStyle(SkPaint::kStrokeAndFill_Style);

        fcBigWig.setARGB(255, 20, 90, 190);
        fcBigWig.setStyle(SkPaint::kStrokeAndFill_Style);
        fcBigWig.setStrokeWidth(1);
    }

    void BaseTheme::setAlphas() {
        for (const auto& color : colorOverrides) {
            const auto c = color.second;
            setPaintARGB(color.first, SkColorGetA(c), SkColorGetR(c), SkColorGetG(c), SkColorGetB(c));
        }
        fcNormal0 = fcNormal;
        fcDel0 = fcDel;
        fcDup0 = fcDup;
        fcInvF0 = fcInvF;
        fcInvR0 = fcInvR;
        fcTra0 = fcTra;
        fcSoftClip0 = fcSoftClip;

        bgPaint.setStyle(SkPaint::kStrokeAndFill_Style);
        bgPaint.setStrokeWidth(0);
        // Backgrounds replace the previous frame, including its alpha. SrcOver
        // would accumulate old colors when a custom background is translucent.
        bgPaint.setBlendMode(SkBlendMode::kSrc);
        bgPaintTiled.setBlendMode(SkBlendMode::kSrc);
        bgMenu.setBlendMode(SkBlendMode::kSrc);

        fcNormal.setAlpha(alpha);

        fcNormal0.setAlpha(mapq0_alpha);
        fcDel0.setAlpha(mapq0_alpha);
        fcDup0.setAlpha(mapq0_alpha);
        fcInvF0.setAlpha(mapq0_alpha);
        fcInvR0.setAlpha(mapq0_alpha);
        fcTra0.setAlpha(mapq0_alpha);
        fcSoftClip0.setAlpha(mapq0_alpha);

        fcTrack.setStyle(SkPaint::kStrokeAndFill_Style);
        fcTrack.setStrokeWidth(0);
        fcTrack.setAntiAlias(true);

        lcJoins.setStyle(SkPaint::kStroke_Style);
        lcJoins.setStrokeWidth(2);
        lcJoins.setAntiAlias(true);

        lcLightJoins.setStyle(SkPaint::kStroke_Style);
        lcLightJoins.setStrokeWidth(1);

        lcGTFJoins.setStyle(SkPaint::kStroke_Style);
        lcGTFJoins.setStrokeWidth(2);
#if SK_MILESTONE >= 143
        lcGTFJoins.setPathEffect(SkDashPathEffect::Make({intervals, 2}, 0.0f));
#else
        lcGTFJoins.setPathEffect(SkDashPathEffect::Make(intervals, 2, 0.0f));
#endif

        lcLabel.setStyle(SkPaint::kStroke_Style);
        lcLabel.setStrokeWidth(1);
        lcLabel.setAntiAlias(true);

        lcBright.setStyle(SkPaint::kStroke_Style);
        lcBright.setStrokeWidth(2);
        lcBright.setAntiAlias(true);

        lcGap.setStyle(SkPaint::kStroke_Style);
        lcGap.setStrokeWidth(1);
        lcGap.setAntiAlias(true);

        ecSelected.setAntiAlias(true);
        ecSplit.setAntiAlias(true);

        fcSelectedBase.setStyle(SkPaint::kFill_Style);
        fcSelectedBase.setAntiAlias(true);
        fcSelectedCodon.setStyle(SkPaint::kFill_Style);
        fcSelectedCodon.setAntiAlias(true);
        lcSelectedBase.setStyle(SkPaint::kStroke_Style);
        lcSelectedBase.setStrokeWidth(1.5);
        lcSelectedBase.setAntiAlias(true);
        lcCodonTick.setStyle(SkPaint::kStroke_Style);
        lcCodonTick.setStrokeWidth(1.5);
        lcCodonTick.setAntiAlias(true);

        fcMarkers.setStyle(SkPaint::kStrokeAndFill_Style);
        fcMarkers.setAntiAlias(true);
        fcMarkers.setStrokeMiter(0.1);
        fcMarkers.setStrokeWidth(0.5);

        fc5mc.setAntiAlias(true);
        fc5mc.setStrokeCap(SkPaint::kRound_Cap);
        fc5hmc.setAntiAlias(true);
        fc5hmc.setStrokeCap(SkPaint::kRound_Cap);
        fcOther.setAntiAlias(true);
        fcOther.setStrokeCap(SkPaint::kRound_Cap);
        fcUnmod.setAntiAlias(true);
        fcUnmod.setStrokeCap(SkPaint::kRound_Cap);
        mate_fc0 = mate_fc;
        for (size_t i=0; i < mate_fc.size(); ++i) {
//            SkPaint p = mate_fc[i];
            mate_fc[i].setAlpha(alpha);
            mate_fc0[i].setAlpha(mapq0_alpha);
//            p.setAlpha(mapq0_alpha);
//            mate_fc0.emplace_back(p);
        }
        auto qualityAlpha = [&](int paint, int quality) {
            auto color = colorOverrides.find(paint);
            return color == colorOverrides.end() ? quality :
                   (quality * SkColorGetA(color->second) + 127) / 255;
        };
        SkPaint p;
        // A==1, C==2, G==4, T==8, N==>8
        for (size_t i=0; i<11; ++i) {
            p = fcA;
            p.setAlpha(qualityAlpha(GwPaint::fcA, base_qual_alpha[i]));
            BasePaints[1][i] = p;

            p = fcT;
            p.setAlpha(qualityAlpha(GwPaint::fcT, base_qual_alpha[i]));
            BasePaints[8][i] = p;

            p = fcC;
            p.setAlpha(qualityAlpha(GwPaint::fcC, base_qual_alpha[i]));
            BasePaints[2][i] = p;

            p = fcG;
            p.setAlpha(qualityAlpha(GwPaint::fcG, base_qual_alpha[i]));
            BasePaints[4][i] = p;

            p = fcN;
            p.setAlpha(qualityAlpha(GwPaint::fcN, base_qual_alpha[i]));
            BasePaints[9][i] = p;
            BasePaints[10][i] = p;
            BasePaints[11][i] = p;
            BasePaints[12][i] = p;
            BasePaints[13][i] = p;
            BasePaints[14][i] = p;
            BasePaints[15][i] = p;
        }
        int alph = 63;
        for (size_t i=0; i < 4; ++i) {
            ModPaints[0][i] = fc5mc;
            ModPaints[0][i].setAlpha(qualityAlpha(GwPaint::fc5mc, alph));

            ModPaints[1][i] = fc5hmc;
            ModPaints[1][i].setAlpha(qualityAlpha(GwPaint::fc5hmc, alph));

            ModPaints[2][i] = fcOther;
            ModPaints[2][i].setAlpha(qualityAlpha(GwPaint::fcOther, alph));

            ModPaints[3][i] = fcUnmod;
            ModPaints[3][i].setAlpha(qualityAlpha(GwPaint::fcUnmod, alph));

            alph += 64;
        }
        // Preserve explicit MQ0 colors and opacity after computing defaults.
        for (const auto& color : colorOverrides) {
            const auto c = color.second;
            setPaintARGB(color.first, SkColorGetA(c), SkColorGetR(c), SkColorGetG(c), SkColorGetB(c));
        }
    }

    void BaseTheme::setPaintARGB(int paint_enum, int a, int r, int g, int b) {
        switch (paint_enum) {
            case GwPaint::bgPaint: this->bgPaint.setARGB(a, r, g, b); break;
            case GwPaint::bgPaintTiled: this->bgPaintTiled.setARGB(a, r, g, b); break;
            case GwPaint::bgMenu: this->bgMenu.setARGB(a, r, g, b); break;
            case GwPaint::mate_fc: for (auto& p : mate_fc) p.setARGB(a, r, g, b); break;
            case GwPaint::mate_fc0: for (auto& p : mate_fc0) p.setARGB(a, r, g, b); break;
            case GwPaint::fcNormal: this->fcNormal.setARGB(a, r, g, b); break;
            case GwPaint::fcDel: this->fcDel.setARGB(a, r, g, b); break;
            case GwPaint::fcDup: this->fcDup.setARGB(a, r, g, b); break;
            case GwPaint::fcInvF: this->fcInvF.setARGB(a, r, g, b); break;
            case GwPaint::fcInvR: this->fcInvR.setARGB(a, r, g, b); break;
            case GwPaint::fcTra: this->fcTra.setARGB(a, r, g, b); break;
            case GwPaint::fcIns: this->fcIns.setARGB(a, r, g, b); break;
            case GwPaint::fcSoftClip: this->fcSoftClip.setARGB(a, r, g, b); break;
            case GwPaint::fcA: this->fcA.setARGB(a, r, g, b); break;
            case GwPaint::fcT: this->fcT.setARGB(a, r, g, b); break;
            case GwPaint::fcC: this->fcC.setARGB(a, r, g, b); break;
            case GwPaint::fcG: this->fcG.setARGB(a, r, g, b); break;
            case GwPaint::fcN: this->fcN.setARGB(a, r, g, b); break;
            case GwPaint::fc5mc: this->fc5mc.setARGB(a, r, g, b); break;
            case GwPaint::fc5hmc: this->fc5hmc.setARGB(a, r, g, b); break;
            case GwPaint::fcOther: this->fcOther.setARGB(a, r, g, b); break;
            case GwPaint::fcUnmod: this->fcUnmod.setARGB(a, r, g, b); break;
            case GwPaint::fcDelDot: this->fcDelDot.setARGB(a, r, g, b); break;
            case GwPaint::fcAccent: this->fcAccent.setARGB(a, r, g, b); break;
            case GwPaint::fcCoverage: this->fcCoverage.setARGB(a, r, g, b); break;
            case GwPaint::fcTrack: this->fcTrack.setARGB(a, r, g, b); break;
            case GwPaint::fcNormal0: this->fcNormal0.setARGB(a, r, g, b); break;
            case GwPaint::fcDel0: this->fcDel0.setARGB(a, r, g, b); break;
            case GwPaint::fcDup0: this->fcDup0.setARGB(a, r, g, b); break;
            case GwPaint::fcInvF0: this->fcInvF0.setARGB(a, r, g, b); break;
            case GwPaint::fcInvR0: this->fcInvR0.setARGB(a, r, g, b); break;
            case GwPaint::fcTra0: this->fcTra0.setARGB(a, r, g, b); break;
            case GwPaint::fcSoftClip0: this->fcSoftClip0.setARGB(a, r, g, b); break;
            case GwPaint::fcBigWig: this->fcBigWig.setARGB(a, r, g, b); break;
            case GwPaint::ecMateUnmapped: this->ecMateUnmapped.setARGB(a, r, g, b); break;
            case GwPaint::ecSplit: this->ecSplit.setARGB(a, r, g, b); break;
            case GwPaint::ecSelected: this->ecSelected.setARGB(a, r, g, b); break;
            case GwPaint::lcJoins: this->lcJoins.setARGB(a, r, g, b); break;
            case GwPaint::lcCoverage: this->lcCoverage.setARGB(a, r, g, b); break;
            case GwPaint::lcLightJoins: this->lcLightJoins.setARGB(a, r, g, b); break;
            case GwPaint::lcGTFJoins: this->lcGTFJoins.setARGB(a, r, g, b); break;
            case GwPaint::lcLabel: this->lcLabel.setARGB(a, r, g, b); break;
            case GwPaint::lcBright: this->lcBright.setARGB(a, r, g, b); break;
            case GwPaint::lcGap: this->lcGap.setARGB(a, r, g, b); break;
            case GwPaint::tcDel: this->tcDel.setARGB(a, r, g, b); break;
            case GwPaint::tcIns: this->tcIns.setARGB(a, r, g, b); break;
            case GwPaint::tcLabels: this->tcLabels.setARGB(a, r, g, b); break;
            case GwPaint::tcBackground: this->tcBackground.setARGB(a, r, g, b); break;
            case GwPaint::fcMarkers: this->fcMarkers.setARGB(a, r, g, b); break;
            case GwPaint::fcRoi: this->fcRoi.setARGB(a, r, g, b); break;
            case GwPaint::fcCodonStart: this->fcCodonStart.setARGB(a, r, g, b); break;
            case GwPaint::fcCodonStop: this->fcCodonStop.setARGB(a, r, g, b); break;
            case GwPaint::fcCodonOther: this->fcCodonOther.setARGB(a, r, g, b); break;
            case GwPaint::bgCodonSelected: this->bgCodonSelected.setARGB(a, r, g, b); break;
            case GwPaint::fcSelectedBase: this->fcSelectedBase.setARGB(a, r, g, b); break;
            case GwPaint::fcSelectedCodon: this->fcSelectedCodon.setARGB(a, r, g, b); break;
            case GwPaint::lcSelectedBase: this->lcSelectedBase.setARGB(a, r, g, b); break;
            case GwPaint::lcCodonTick: this->lcCodonTick.setARGB(a, r, g, b); break;
            default: break;
        }
    }

    void BaseTheme::getPaintARGB(int paint_enum, int& alpha, int& red, int& green, int& blue) {
        SkPaint p;
        switch (paint_enum) {
            case GwPaint::bgPaint: p = this->bgPaint; break;
            case GwPaint::bgPaintTiled: p = this->bgPaintTiled; break;
            case GwPaint::bgMenu: p = this->bgMenu; break;
            case GwPaint::mate_fc: p = mate_fc[0]; break;
            case GwPaint::mate_fc0: p = mate_fc0[0]; break;
            case GwPaint::fcNormal: p = this->fcNormal; break;
            case GwPaint::fcDel: p = this->fcDel; break;
            case GwPaint::fcDup: p = this->fcDup; break;
            case GwPaint::fcInvF: p = this->fcInvF; break;
            case GwPaint::fcInvR: p = this->fcInvR; break;
            case GwPaint::fcTra: p = this->fcTra; break;
            case GwPaint::fcIns: p = this->fcIns; break;
            case GwPaint::fcSoftClip: p = this->fcSoftClip; break;
            case GwPaint::fcA: p = this->fcA; break;
            case GwPaint::fcT: p = this->fcT; break;
            case GwPaint::fcC: p = this->fcC; break;
            case GwPaint::fcG: p = this->fcG; break;
            case GwPaint::fcN: p = this->fcN; break;
            case GwPaint::fc5mc: p = this->fc5mc; break;
            case GwPaint::fc5hmc: p = this->fc5hmc; break;
            case GwPaint::fcOther: p = this->fcOther; break;
            case GwPaint::fcUnmod: p = this->fcUnmod; break;
            case GwPaint::fcDelDot: p = this->fcDelDot; break;
            case GwPaint::fcAccent: p = this->fcAccent; break;
            case GwPaint::fcCoverage: p = this->fcCoverage; break;
            case GwPaint::fcTrack: p = this->fcTrack; break;
            case GwPaint::fcNormal0: p = this->fcNormal0; break;
            case GwPaint::fcDel0: p = this->fcDel0; break;
            case GwPaint::fcDup0: p = this->fcDup0; break;
            case GwPaint::fcInvF0: p = this->fcInvF0; break;
            case GwPaint::fcInvR0: p = this->fcInvR0; break;
            case GwPaint::fcTra0: p = this->fcTra0; break;
            case GwPaint::fcSoftClip0: p = this->fcSoftClip0; break;
            case GwPaint::fcBigWig: p = this->fcBigWig; break;
            case GwPaint::ecMateUnmapped: p = this->ecMateUnmapped; break;
            case GwPaint::ecSplit: p = this->ecSplit; break;
            case GwPaint::ecSelected: p = this->ecSelected; break;
            case GwPaint::lcJoins: p = this->lcJoins; break;
            case GwPaint::lcCoverage: p = this->lcCoverage; break;
            case GwPaint::lcLightJoins: p = this->lcLightJoins; break;
            case GwPaint::lcGTFJoins: p = this->lcGTFJoins; break;
            case GwPaint::lcLabel: p = this->lcLabel; break;
            case GwPaint::lcBright: p = this->lcBright; break;
            case GwPaint::lcGap: p = this->lcGap; break;
            case GwPaint::tcDel: p = this->tcDel; break;
            case GwPaint::tcIns: p = this->tcIns; break;
            case GwPaint::tcLabels: p = this->tcLabels; break;
            case GwPaint::tcBackground: p = this->tcBackground; break;
            case GwPaint::fcMarkers: p = this->fcMarkers; break;
            case GwPaint::fcRoi: p = this->fcRoi; break;
            case GwPaint::fcCodonStart: p = this->fcCodonStart; break;
            case GwPaint::fcCodonStop: p = this->fcCodonStop; break;
            case GwPaint::fcCodonOther: p = this->fcCodonOther; break;
            case GwPaint::bgCodonSelected: p = this->bgCodonSelected; break;
            case GwPaint::fcSelectedBase: p = this->fcSelectedBase; break;
            case GwPaint::fcSelectedCodon: p = this->fcSelectedCodon; break;
            case GwPaint::lcSelectedBase: p = this->lcSelectedBase; break;
            case GwPaint::lcCodonTick: p = this->lcCodonTick; break;
            default: break;
        }
        SkColor clr = p.getColor();
        alpha = SkColorGetA(clr);
        red = SkColorGetR(clr);
        green = SkColorGetG(clr);
        blue = SkColorGetB(clr);
    }

    EXPORT IgvTheme::IgvTheme() {
        name = "igv";
        fcAccent.setARGB(255, 22, 92, 204);   // logo blue, deepened to read on white
        fcCoverage.setARGB(255, 195, 195, 195);
        fcTrack.setARGB(200, 20, 20, 20);
        bgPaint.setARGB(255, 255, 255, 255);
        bgPaintTiled.setARGB(255, 235, 235, 235);
        bgMenu.setARGB(255, 248, 248, 246);
        fcNormal.setARGB(255, 202, 202, 202);
        fcDel.setARGB(255, 225, 19, 67);
        fcDup.setARGB(255, 0, 54, 205);
        fcInvF.setARGB(255, 0, 199, 50);
        fcInvR.setARGB(255, 0, 199, 50);
        fcTra.setARGB(255, 255, 105, 180);
        fcSoftClip.setARGB(255, 96,160,176);
        fcA.setARGB(255, 109, 230, 64);
        fcT.setARGB(255, 255, 0, 107);
        fcC.setARGB(255, 66, 127, 255);
        fcG.setARGB(255, 235, 150, 23);
        fcN.setARGB(255, 128, 128, 128);
        fcIns.setARGB(255, 158, 112, 250);

        fc5mc.setARGB(255, 155, 20, 15);
        fc5hmc.setARGB(255, 10, 100, 250);
        lcJoins.setARGB(255, 80, 80, 80);
        lcLightJoins.setARGB(255, 140, 140, 140);
        lcGTFJoins.setARGB(255, 145, 172, 190);
        lcLabel.setARGB(255, 80, 80, 80);
        lcBright.setColor(SK_ColorBLACK);
        fcDelDot.setARGB(255, 80, 80, 80);
        lcGap.setARGB(255, 202, 202, 202);
        tcDel.setARGB(255, 80, 80, 80);
        tcLabels.setARGB(255, 0, 0, 0);
        tcIns.setARGB(255, 255, 255, 255);
        tcBackground.setARGB(255, 255, 255, 255);
        fcMarkers.setARGB(255, 0, 0, 0);
        fcCodonStart.setARGB(255, 95, 137, 195);
        fcCodonStop.setARGB(255, 193, 116, 73);
        fcCodonOther.setARGB(255, 212, 206, 198);
        bgCodonSelected.setARGB(255, 232, 226, 218);
        fcSelectedBase.setARGB(60, 0, 0, 0);
        fcSelectedCodon.setARGB(80, 0, 0, 0);
        lcSelectedBase.setARGB(255, 0, 0, 0);
        lcCodonTick.setARGB(100, 0, 0, 0);
        ecSelected.setARGB(255, 0, 0, 0);
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 0, 0, 255);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT DarkTheme::DarkTheme() {
        name = "dark";
        fcAccent.setARGB(255, 88, 146, 240);   // light blue face of the GW logo
        fcCoverage.setARGB(255, 95, 95, 105);
        fcTrack.setARGB(200, 227, 232, 255);
        bgPaint.setARGB(255, 10, 10, 20);
        bgPaintTiled.setARGB(255, 40, 40, 40);
        bgMenu.setARGB(255, 30, 30, 40);
        fcNormal.setARGB(255, 90, 90, 95);
        fcDel.setARGB(255, 185, 25, 25);
        fcDup.setARGB(255, 24, 100, 198);
        fcInvF.setARGB(255, 49, 167, 118);
        fcInvR.setARGB(255, 49, 167, 0);
        fcTra.setARGB(255, 225, 185, 185);
        fcSoftClip.setARGB(255, 0, 128, 128);
        fcA.setARGB(255, 106, 186, 79);
        fcT.setARGB(255, 232, 55, 99);
        fcC.setARGB(255, 77, 125, 245);
        fcG.setARGB(255, 226, 132, 19);
        fcN.setARGB(255, 128, 128, 128);
        fcIns.setARGB(255, 158, 112, 250);
//        fc5mc.setARGB(127, 252, 186, 3);
        fc5mc.setARGB(227, 30, 176, 230);
//        fc5hmc.setARGB(127, 52, 255, 96);
        fc5hmc.setARGB(227, 215, 85, 23);
        fcUnmod.setARGB(227, 120, 205, 110);  // green, clear of the mod, insertion and deletion-dot colours
        lcJoins.setARGB(255, 142, 142, 142);
        lcLightJoins.setARGB(255, 82, 82, 82);
        lcGTFJoins.setARGB(255, 140, 140, 170);
        lcLabel.setARGB(255, 182, 182, 182);
        lcBright.setColor(SK_ColorWHITE);
        fcDelDot.setARGB(255, 200, 200, 200);
        lcGap.setARGB(255, 90, 90, 95);
        tcDel.setARGB(255, 227, 227, 227);
        tcLabels.setARGB(255, 255, 255, 255);
        tcIns.setARGB(255, 227, 227, 227);
        tcBackground.setARGB(255, 10, 10, 20);
        fcMarkers.setARGB(255, 220, 220, 220);
        fcCodonStart.setARGB(255, 95, 137, 195);
        fcCodonStop.setARGB(255, 193, 116, 73);
        fcCodonOther.setARGB(255, 90, 90, 95);
        bgCodonSelected.setARGB(255, 70, 70, 75);
        fcSelectedBase.setARGB(60, 255, 255, 255);
        fcSelectedCodon.setARGB(80, 255, 255, 255);
        lcSelectedBase.setARGB(255, 255, 255, 255);
        lcCodonTick.setARGB(100, 255, 255, 255);
        ecSelected.setARGB(255, 255, 255, 255);
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 109, 160, 199);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT SlateTheme::SlateTheme() {
        name = "slate";
        fcAccent.setARGB(255, 88, 146, 240);   // light blue face of the GW logo
        fcCoverage.setARGB(255, 103, 102, 109);
        fcTrack.setARGB(220, 227, 232, 255);
        bgPaint.setARGB(255, 45, 45, 48);
        bgPaintTiled.setARGB(255, 25, 25, 28);
        bgMenu.setARGB(255, 31, 31, 34);
        fcNormal.setARGB(255, 93, 92, 99);
        fcDel.setARGB(255, 185, 25, 25);
        fcIns.setARGB(255, 128, 91, 240);
        fcDup.setARGB(255, 24, 100, 198);
        fcInvF.setARGB(255, 49, 167, 118);
        fcInvR.setARGB(255, 49, 167, 0);
        fcTra.setARGB(255, 225, 185, 185);
        fcSoftClip.setARGB(255, 0, 128, 128);
        fcA.setARGB(255, 105, 213, 92);
        fcT.setARGB(255, 232, 55, 99);
        fcC.setARGB(255, 77, 155, 245);
        fcG.setARGB(255, 226, 132, 19);
        fcN.setARGB(255, 128, 128, 128);
//        fc5mc.setARGB(127, 252, 186, 3);
        fc5mc.setARGB(227, 30, 176, 230);
//        fc5hmc.setARGB(127, 52, 255, 96);
        fc5hmc.setARGB(227, 215, 85, 23);
        fcUnmod.setARGB(227, 120, 205, 110);  // green, clear of the mod, insertion and deletion-dot colours
        lcJoins.setARGB(255, 142, 142, 142);
        lcLightJoins.setARGB(255, 82, 82, 82);
        lcGTFJoins.setARGB(255, 140, 140, 170);
        lcLabel.setARGB(255, 182, 182, 182);
        lcBright.setColor(SK_ColorWHITE);
        fcDelDot.setARGB(255, 200, 200, 200);
        lcGap.setARGB(255, 93, 92, 99);
        tcDel.setARGB(255, 255, 255, 255);
        tcLabels.setARGB(255, 255, 255, 255);
        tcIns.setARGB(255, 227, 227, 227);
        tcBackground.setARGB(255, 10, 10, 20);
        fcMarkers.setARGB(255, 220, 220, 220);
        fcCodonStart.setARGB(255, 95, 137, 195);
        fcCodonStop.setARGB(255, 193, 116, 73);
        fcCodonOther.setARGB(255, 93, 92, 99);
        bgCodonSelected.setARGB(255, 70, 70, 75);
        fcSelectedBase.setARGB(60, 255, 255, 255);
        fcSelectedCodon.setARGB(80, 255, 255, 255);
        lcSelectedBase.setARGB(255, 255, 255, 255);
        lcCodonTick.setARGB(100, 255, 255, 255);
        ecSelected.setARGB(255, 255, 255, 255);
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 109, 160, 199);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT TideTheme::TideTheme() {
        name = "tide";
        fcAccent.setARGB(255, 98, 156, 240);   // logo blue, a touch lighter against the navy
        fcCoverage.setARGB(255, 74, 98, 120);
        fcTrack.setARGB(220, 198, 220, 236);
        bgPaint.setARGB(255, 13, 22, 32);
        bgPaintTiled.setARGB(255, 22, 34, 48);
        bgMenu.setARGB(255, 18, 29, 42);
        fcNormal.setARGB(255, 58, 78, 98);
        fcDel.setARGB(255, 232, 88, 96);
        fcIns.setARGB(255, 170, 130, 255);
        fcDup.setARGB(255, 64, 140, 232);
        fcInvF.setARGB(255, 52, 190, 150);
        fcInvR.setARGB(255, 128, 198, 84);
        fcTra.setARGB(255, 242, 160, 196);
        fcSoftClip.setARGB(255, 36, 158, 168);
        fcA.setARGB(255, 112, 208, 118);
        fcT.setARGB(255, 242, 88, 112);
        fcC.setARGB(255, 92, 156, 255);
        fcG.setARGB(255, 244, 170, 66);
        fcN.setARGB(255, 120, 134, 150);
        fc5mc.setARGB(227, 64, 200, 232);
        fc5hmc.setARGB(227, 242, 134, 58);
        fcUnmod.setARGB(227, 120, 205, 110);  // green, clear of the mod, insertion and deletion-dot colours
        lcJoins.setARGB(255, 132, 152, 172);
        lcLightJoins.setARGB(255, 66, 86, 106);
        lcGTFJoins.setARGB(255, 112, 150, 184);
        lcLabel.setARGB(255, 172, 192, 210);
        lcBright.setARGB(255, 234, 242, 248);
        fcDelDot.setARGB(255, 190, 200, 210);
        lcGap.setARGB(255, 58, 78, 98);
        tcDel.setARGB(255, 240, 246, 250);
        tcLabels.setARGB(255, 234, 242, 248);
        tcIns.setARGB(255, 240, 246, 250);
        tcBackground.setARGB(255, 13, 22, 32);
        fcMarkers.setARGB(255, 212, 226, 238);
        fcCodonStart.setARGB(255, 60, 150, 190);
        fcCodonStop.setARGB(255, 214, 124, 92);
        fcCodonOther.setARGB(255, 58, 78, 98);
        bgCodonSelected.setARGB(255, 40, 58, 76);
        fcSelectedBase.setARGB(60, 200, 240, 255);
        fcSelectedCodon.setARGB(80, 200, 240, 255);
        lcSelectedBase.setARGB(255, 234, 242, 248);
        lcCodonTick.setARGB(100, 200, 240, 255);
        ecSelected.setARGB(255, 255, 212, 122);
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 96, 196, 208);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT FrostTheme::FrostTheme() {
        name = "frost";
        fcAccent.setARGB(255, 30, 84, 180);    // deep logo blue, readable on near-white
        fcCoverage.setARGB(255, 186, 196, 214);
        fcTrack.setARGB(225, 38, 50, 84);
        bgPaint.setARGB(255, 250, 251, 253);
        bgPaintTiled.setARGB(255, 238, 241, 246);
        bgMenu.setARGB(255, 244, 246, 250);
        fcNormal.setARGB(255, 208, 215, 227);
        fcDel.setARGB(255, 226, 54, 76);
        fcIns.setARGB(255, 140, 92, 246);
        fcDup.setARGB(255, 50, 96, 220);
        fcInvF.setARGB(255, 16, 160, 120);
        fcInvR.setARGB(255, 110, 180, 50);
        fcTra.setARGB(255, 226, 90, 170);
        fcSoftClip.setARGB(255, 20, 160, 170);
        fcA.setARGB(255, 34, 170, 110);
        fcT.setARGB(255, 236, 72, 110);
        fcC.setARGB(255, 48, 128, 246);
        fcG.setARGB(255, 245, 158, 30);
        fcN.setARGB(255, 148, 156, 172);
        fc5mc.setARGB(255, 190, 40, 60);
        fc5hmc.setARGB(255, 40, 110, 230);
        lcJoins.setARGB(255, 92, 102, 124);
        lcLightJoins.setARGB(255, 160, 168, 186);
        lcGTFJoins.setARGB(255, 120, 140, 190);
        lcLabel.setARGB(255, 78, 88, 110);
        lcBright.setARGB(255, 20, 26, 44);
        fcDelDot.setARGB(255, 70, 76, 94);
        lcGap.setARGB(255, 208, 215, 227);
        tcDel.setARGB(255, 44, 52, 74);
        tcLabels.setARGB(255, 20, 26, 44);
        tcIns.setARGB(255, 255, 255, 255);
        tcBackground.setARGB(255, 250, 251, 253);
        fcMarkers.setARGB(255, 20, 26, 44);
        fcCodonStart.setARGB(255, 86, 130, 220);
        fcCodonStop.setARGB(255, 232, 120, 88);
        fcCodonOther.setARGB(255, 222, 227, 236);
        bgCodonSelected.setARGB(255, 232, 236, 244);
        fcSelectedBase.setARGB(60, 20, 26, 44);
        fcSelectedCodon.setARGB(80, 20, 26, 44);
        lcSelectedBase.setARGB(255, 20, 26, 44);
        lcCodonTick.setARGB(100, 20, 26, 44);
        ecSelected.setARGB(255, 79, 70, 229);
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 48, 128, 246);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT OkabeTheme::OkabeTheme() {
        name = "okabe";
        // Colours that have to be told apart were tuned for protanopia, deuteranopia and tritanopia
        fcAccent.setARGB(255, 80, 160, 255);
        fcCoverage.setARGB(255, 96, 104, 116);
        fcTrack.setARGB(220, 206, 214, 224);
        bgPaint.setARGB(255, 15, 17, 21);
        bgPaintTiled.setARGB(255, 26, 29, 35);
        bgMenu.setARGB(255, 21, 24, 29);
        fcNormal.setARGB(255, 74, 80, 90);
        fcDel.setARGB(255, 250, 118, 20);
        fcIns.setARGB(255, 186, 96, 200);
        fcDup.setARGB(255, 40, 112, 246);
        fcInvF.setARGB(255, 60, 176, 104);
        fcInvR.setARGB(255, 250, 240, 80);
        fcTra.setARGB(255, 232, 122, 170);
        fcSoftClip.setARGB(255, 110, 232, 240);
        fcA.setARGB(255, 20, 214, 124);
        fcT.setARGB(255, 214, 72, 28);
        fcC.setARGB(255, 52, 140, 255);
        fcG.setARGB(255, 255, 206, 60);
        fcN.setARGB(255, 186, 196, 204);
        fc5mc.setARGB(227, 40, 220, 255);
        fc5hmc.setARGB(227, 255, 190, 50);
        fcUnmod.setARGB(227, 150, 160, 170);  // neutral grey, so only the modified bases carry a hue
        lcJoins.setARGB(255, 150, 158, 170);
        lcLightJoins.setARGB(255, 84, 90, 102);
        lcGTFJoins.setARGB(255, 130, 150, 180);
        lcLabel.setARGB(255, 184, 192, 202);
        lcBright.setARGB(255, 240, 243, 247);
        fcDelDot.setARGB(255, 235, 238, 242);
        lcGap.setARGB(255, 74, 80, 90);
        tcDel.setARGB(255, 240, 243, 247);
        tcLabels.setARGB(255, 240, 243, 247);
        tcIns.setARGB(255, 255, 255, 255);
        tcBackground.setARGB(255, 15, 17, 21);
        fcMarkers.setARGB(255, 220, 226, 234);
        fcCodonStart.setARGB(255, 40, 130, 220);
        fcCodonStop.setARGB(255, 226, 110, 30);
        fcCodonOther.setARGB(255, 74, 80, 90);
        bgCodonSelected.setARGB(255, 48, 54, 64);
        fcSelectedBase.setARGB(60, 255, 255, 255);
        fcSelectedCodon.setARGB(80, 255, 255, 255);
        lcSelectedBase.setARGB(255, 240, 243, 247);
        lcCodonTick.setARGB(100, 255, 255, 255);
        ecSelected.setARGB(255, 255, 255, 255);  // white: no read colour is white
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 130, 190, 255);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    EXPORT OkabeLightTheme::OkabeLightTheme() {
        name = "okabe-light";
        // Light counterpart of okabe, tuned the same way for protanopia, deuteranopia and tritanopia
        fcAccent.setARGB(255, 28, 84, 200);
        fcCoverage.setARGB(255, 176, 182, 192);
        fcTrack.setARGB(225, 40, 44, 54);
        bgPaint.setARGB(255, 250, 250, 251);
        bgPaintTiled.setARGB(255, 238, 240, 243);
        bgMenu.setARGB(255, 244, 245, 247);
        fcNormal.setARGB(255, 198, 203, 210);
        fcDel.setARGB(255, 216, 88, 6);
        fcIns.setARGB(255, 100, 14, 166);
        fcDup.setARGB(255, 28, 60, 240);
        fcInvF.setARGB(255, 20, 110, 66);
        fcInvR.setARGB(255, 245, 180, 0);
        fcTra.setARGB(255, 184, 70, 160);
        fcSoftClip.setARGB(255, 0, 176, 246);
        fcA.setARGB(255, 36, 176, 92);
        fcT.setARGB(255, 170, 20, 20);
        fcC.setARGB(255, 40, 90, 245);
        fcG.setARGB(255, 245, 176, 20);
        fcN.setARGB(255, 108, 104, 112);
        fc5mc.setARGB(255, 0, 160, 220);
        fc5hmc.setARGB(255, 226, 130, 0);
        fcUnmod.setARGB(255, 130, 136, 146);  // neutral grey, so only the modified bases carry a hue
        lcJoins.setARGB(255, 92, 98, 110);
        lcLightJoins.setARGB(255, 160, 166, 176);
        lcGTFJoins.setARGB(255, 110, 130, 170);
        lcLabel.setARGB(255, 78, 84, 96);
        lcBright.setARGB(255, 20, 22, 28);
        fcDelDot.setARGB(255, 40, 44, 52);
        lcGap.setARGB(255, 198, 203, 210);
        tcDel.setARGB(255, 40, 44, 52);
        tcLabels.setARGB(255, 20, 22, 28);
        tcIns.setARGB(255, 255, 255, 255);
        tcBackground.setARGB(255, 250, 250, 251);
        fcMarkers.setARGB(255, 20, 22, 28);
        fcCodonStart.setARGB(255, 40, 110, 230);
        fcCodonStop.setARGB(255, 222, 110, 30);
        fcCodonOther.setARGB(255, 214, 218, 224);
        bgCodonSelected.setARGB(255, 230, 233, 238);
        fcSelectedBase.setARGB(60, 20, 22, 28);
        fcSelectedCodon.setARGB(80, 20, 22, 28);
        lcSelectedBase.setARGB(255, 20, 22, 28);
        lcCodonTick.setARGB(100, 20, 22, 28);
        ecSelected.setARGB(255, 20, 22, 28);  // near-black: no read colour is black
        ecSelected.setStyle(SkPaint::kStroke_Style);
        ecSelected.setStrokeWidth(2);
        ecSplit.setARGB(255, 40, 90, 245);
        ecSplit.setStyle(SkPaint::kStroke_Style);
        ecSplit.setStrokeWidth(1);
    }

    const std::vector<std::string>& baseThemeNames() {
        static const std::vector<std::string> names = {"dark", "igv", "slate", "tide", "frost", "okabe", "okabe-light"};
        return names;
    }

    bool isLightTheme(const std::string& name) {
        return name == "igv" || name == "frost" || name == "okabe-light";
    }

    bool isBaseTheme(const std::string& name) {
        const auto& names = baseThemeNames();
        return std::find(names.begin(), names.end(), name) != names.end();
    }

    EXPORT IniOptions::IniOptions() {
        menu_level = "";
        menu_table = MAIN;
        theme_str = "dark";
        dimensions_str = "1366x768";
        dimensions = {1366, 768};
        link = "none";
        link_op = 0;
        number_str = "1x1";
        number = {1, 1};
        labels = "PASS,FAIL";
        canvas_width = 0;
        canvas_height = 0;
        indel_length = 10;
        ylim = 50;
        split_view_size = 10000;
        threads = 3;
        pad = 500;
        start_index = 0;
        font_str = "Menlo";
        font_size = defaultFontSize;
        track_label_parser_rules = "auto";
        mods_qual_threshold = 50;

        soft_clip_threshold = 20000;
        small_indel_threshold = 100000;
        snp_threshold = 1000000;
        mod_threshold = 250000;
        edge_highlights = 100000;
        variant_distance = 100000;
        low_memory = 1500000;
        max_view = 10000000;

        max_coverage = 100000;
        max_tlen = 2000;

        editing_underway = false;
        no_show = false;
        log2_cov = false;
        tlen_yscale = false;
        expand_tracks = true;
        vcf_as_tracks = false;
        bed_as_tracks = false;
        sv_arcs = true;
        parse_mods = false;
        scale_bar = true;
        alignments = true;
        data_labels = true;
        dock_windows = false;

        scroll_speed = 0.15;
        wheel_scrolls = false;
        tab_track_height = 0.25;
        read_y_gap = 1;
        scroll_right = GLFW_KEY_RIGHT;
        scroll_left = GLFW_KEY_LEFT;
        scroll_down = GLFW_KEY_PAGE_DOWN;
        scroll_up = GLFW_KEY_PAGE_UP;
        next_region_view = GLFW_KEY_RIGHT_BRACKET;
        previous_region_view = GLFW_KEY_LEFT_BRACKET;
        zoom_out = GLFW_KEY_DOWN;
        zoom_in = GLFW_KEY_UP;
        cycle_link_mode = GLFW_KEY_L;
        find_alignments=GLFW_KEY_F;
        repeat_command=GLFW_KEY_R;
    }

    void IniOptions::setTheme(std::string &name) {
        if (!isBaseTheme(name)) {
            std::cerr << "theme must be dark, igv, slate, tide, frost, okabe, or okabe-light\n";
            return;
        }
        theme_str = name;
        custom_theme_enabled = false;
        rebuildTheme();
    }

    float uiScaleFrom(const std::string &value) {
        const float v = std::strtof(value.c_str(), nullptr);
        return v >= 0.5f && v <= 4.0f ? v : 0.0f;
    }

    // A settings value that is not a number leaves the option as it was
    template<typename T>
    static void readNumber(const std::string &s, T &v) {
        try {
            const double d = std::stod(s);
            if (std::isfinite(d) && std::fabs(d) < 2e9) {
                v = (T)d;
                return;
            }
        } catch (...) {
        }
        std::cerr << "Warning: expected a number in the settings or session file, found '" << s << "'\n";
    }

    static void readDims(std::string &s, Utils::Dims &v) {
        try {
            const Utils::Dims d = Utils::parseDimensions(s);
            if (d.x > 0 && d.y > 0) {
                v = d;
                return;
            }
        } catch (...) {
        }
        std::cerr << "Warning: expected a size such as 1366x768 in the settings or session file, found '" << s << "'\n";
        s = std::to_string(v.x) + "x" + std::to_string(v.y);
    }

    // Fills in the sections and options missing from .gw.ini, e.g. when it is damaged or could not be written
    static void addDefaultOptions(mINI::INIStructure &ini) {
        std::istringstream in(DefaultIni::defaultIniString());
        std::string line, section;
        while (std::getline(in, line)) {
            Utils::trim(line);
            if (line.empty() || line[0] == ';' || line[0] == '#') continue;
            if (line.front() == '[' && line.back() == ']') {
                section = line.substr(1, line.size() - 2);
                continue;
            }
            const size_t eq = line.find('=');
            if (section.empty() || eq == std::string::npos) continue;
            std::string key = line.substr(0, eq), value = line.substr(eq + 1);
            Utils::trim(key);
            Utils::trim(value);
            if (!ini[section].has(key)) ini[section][key] = value;
        }
    }

    void IniOptions::getOptionsFromIni() {

        std::unordered_map<std::string, int> key_table;
        Keys::getKeyTable(key_table);
        bool update_ini = false;

        mINI::INIMap<std::string>& sub = myIni["general"];

        theme_str = sub["theme"];
        custom_theme_enabled = myIni.has("custom_theme") && myIni["custom_theme"]["enabled"] == "true";
        if (myIni.has("custom_theme") && myIni["custom_theme"].has("name"))
            custom_theme_name = myIni["custom_theme"]["name"];
        if (custom_theme_enabled && !loadCustomTheme(customThemePath())) custom_theme_enabled = false;
        rebuildTheme();
        dimensions_str = sub["dimensions"];
        readDims(dimensions_str, dimensions);

        link = sub["link"];
        link_op = 0;
        if (link == "sv") {
            link_op = 1;
        } else if (link == "all") {
            link_op = 2;
        } else {
            link = "none";
        }

        readNumber(sub["indel_length"], indel_length);
        readNumber(sub["ylim"], ylim);
        readNumber(sub["split_view_size"], split_view_size);
        readNumber(sub["threads"], threads);
        readNumber(sub["pad"], pad);
        max_coverage = (sub["coverage"] == "true") ? 100000 : 0;
        log2_cov = sub["log2_cov"] == "true";
        readNumber(sub["scroll_speed"], scroll_speed);
        readNumber(sub["tabix_track_height"], tab_track_height);
        if (sub.has("font")) {
            font_str = sub["font"];
        } else {
            sub["font"] = "Menlo";
            update_ini = true;
        }
        if (sub.has("font_size")) {
            readNumber(sub["font_size"], font_size);
        } else {
            sub["font_size"] = "14";
            update_ini = true;
        }
        if (sub.has("system_font_size")) {
            system_font_size = sub["system_font_size"] == "true";
        } else {
            system_font_size = font_size == defaultFontSize;  // a size picked before this setting is kept
            sub["system_font_size"] = system_font_size ? "true" : "false";
        }
        if (sub.has("ui_scale")) {
            ui_scale = uiScaleFrom(sub["ui_scale"]);
        } else {
            sub["ui_scale"] = "auto";
        }
        if (sub.has("track_label_parser_rules")) {
            track_label_parser_rules = sub["track_label_parser_rules"];
        } else {
            sub["track_label_parser_rules"] = "auto";
            update_ini = true;
        }
        if (sub.has("expand_tracks")) {
            expand_tracks = sub["expand_tracks"] == "true";
        } else {
            sub["expand_tracks"] = "true";
            update_ini = true;
        }
        if (sub.has("scale_bar")) {
            scale_bar = sub["scale_bar"] == "true";
        } else {
            sub["scale_bar"] = "true";
            update_ini = true;
        }
        // Newer options are listed in Settings without rewriting an existing .gw.ini
        if (sub.has("centre_line")) {
            centre_line = sub["centre_line"] == "true";
        } else {
            sub["centre_line"] = "false";
        }
        if (sub.has("data_labels")) {
            data_labels = sub["data_labels"] == "true";
        } else {
            sub["data_labels"] = data_labels ? "true" : "false";
            update_ini = true;
        }
        if (sub.has("dock_windows")) {
            dock_windows = sub["dock_windows"] == "true";
        } else {
            sub["dock_windows"] = "false";
            update_ini = true;
        }
        if (sub.has("hide_icons")) {
            hide_icons = sub["hide_icons"] == "true";
        } else {
            sub["hide_icons"] = "false";
        }
        if (sub.has("sv_arcs")) {
            sv_arcs = sub["sv_arcs"] == "true";
        } else {
            sub["sv_arcs"] = "true";
            update_ini = true;
        }
        if (sub.has("mods")) {
            parse_mods = sub["mods"] == "true";
        } else {
            sub["mods"] = "false";
            update_ini = true;
        }
        if (sub.has("mods_qual_threshold")) {
            readNumber(sub["mods_qual_threshold"], mods_qual_threshold);
        } else {
            sub["mods_qual_threshold"] = "50";
            update_ini = true;
        }
        if (sub.has("mods_unmodified")) {
            mods_unmodified = sub["mods_unmodified"] == "true";
        } else {
            sub["mods_unmodified"] = "false";
            update_ini = true;
        }
        if (sub.has("elide_small_deletions")) {  // briefly an option; small deletions are always marked now
            sub.remove("elide_small_deletions");
            update_ini = true;
        }
        if (sub.has("read_y_gap")) {
            readNumber(sub["read_y_gap"], read_y_gap);
        } else {
            sub["read_y_gap"] = "1";
            update_ini = true;
        }
        if (sub.has("translation_code")) {
            try {
                translation_code = std::max(1, std::stoi(sub["translation_code"]));
            } catch (...) {
                translation_code = 1;
            }
        } else {
            sub["translation_code"] = "1";
            update_ini = true;
        }
        // In memory only: the user's file is not rewritten for these
        if (sub.has("splice_cluster_eps")) readNumber(sub["splice_cluster_eps"], splice_cluster_eps);
        else sub["splice_cluster_eps"] = std::to_string(splice_cluster_eps);
        if (sub.has("min_junction_reads")) readNumber(sub["min_junction_reads"], min_junction_reads);
        else sub["min_junction_reads"] = std::to_string(min_junction_reads);
        if (sub.has("session_file")) {
            session_file = sub["session_file"];
        }  // defer update to saveCurrentSession

        mINI::INIMap<std::string>& vt = myIni["view_thresholds"];

        readNumber(vt["soft_clip"], soft_clip_threshold);
        readNumber(vt["small_indel"], small_indel_threshold);
        readNumber(vt["snp"], snp_threshold);
        if (vt.has("edge_highlights")) {
            readNumber(vt["edge_highlights"], edge_highlights);
        } else {
            vt["edge_highlights"] = "1000000";
            update_ini = true;
        }
        if (vt.has("variant_distance")) {
            readNumber(vt["variant_distance"], variant_distance);
        } else {
            vt["variant_distance"] = "100000";
            update_ini = true;
        }
        if (vt.has("low_memory")) {
            readNumber(vt["low_memory"], low_memory);
        } else {
            vt["low_memory"] = "1500000";
            update_ini = true;
        }
        if (vt.has("max_view")) {
            try { max_view = std::max(0, std::stoi(vt["max_view"])); } catch (...) { max_view = 10000000; }
        } else {
            vt["max_view"] = "10000000";  // in memory only: the user's file is not rewritten for it
        }
        if (vt.has("mod")) {
            readNumber(vt["mod"], mod_threshold);
        } else {
            vt["mod"] = "1000000";
        }

        mINI::INIMap<std::string>& ng = myIni["navigation"];

        scroll_right = key_table[ng["scroll_right"]];
        scroll_left = key_table[ng["scroll_left"]];
        scroll_up = key_table[ng["scroll_up"]];
        scroll_down = key_table[ng["scroll_down"]];
        zoom_out = key_table[ng["zoom_out"]];
        zoom_in = key_table[ng["zoom_in"]];
        if (ng.has("mouse_wheel")) {
            wheel_scrolls = ng["mouse_wheel"] == "scroll";
        } else {
            ng["mouse_wheel"] = "zoom";  // in memory only: the user's file is not rewritten for it
        }

        mINI::INIMap<std::string>& ia = myIni["interaction"];

        cycle_link_mode = key_table[ia["cycle_link_mode"]];

        if (ia.has("find_alignments")) {
            find_alignments = key_table[ia["find_alignments"]];
        } else {
            ia["find_alignments"] = "F";
            update_ini = true;
        }
        if (ia.has("repeat_command")) {
            repeat_command = key_table[ia["repeat_command"]];
        } else {
            ia["repeat_command"] = "R";
            update_ini = true;
        }
        if (ia.has("vcf_as_tracks")) {
            vcf_as_tracks = ia["vcf_as_tracks"] == "true";
        } else {
            ia["vcf_as_tracks"] = "false";
            update_ini = true;
        }
        if (ia.has("bed_as_tracks")) {
            bed_as_tracks = ia["bed_as_tracks"] == "true";
        } else {
            ia["bed_as_tracks"] = "true";
            update_ini = true;
        }

        mINI::INIMap<std::string>& lb = myIni["labelling"];

        number_str = lb["number"];
        readDims(number_str, number);
        parse_label = lb["parse_label"];

        labels = lb["labels"];

        if (myIni.has("shift_keymap") && buildShiftKeymap()) {
            update_ini = true;
        }
        if (update_ini) {
            saveIniChanges();
        }
    }

    // Build shift_keymap from the [shift_keymap] ini section. Returns true when a
    // default had to be used for a missing key (the caller may then save the ini).
    bool IniOptions::buildShiftKeymap() {
        shift_keymap.clear();
        shift_keymap["'"] = "@";
        shift_keymap["="] = "+";
        shift_keymap["2"] = "\"";
        shift_keymap["3"] = "£";
        shift_keymap["5"] = "%";
        shift_keymap["6"] = "^";
        shift_keymap["8"] = "*";
        shift_keymap["9"] = "(";
        shift_keymap["0"] = ")";
        shift_keymap["`"] = "~";
        struct Entry { const char *name; const char *defKey; const char *symbol; };
        static const Entry entries[] = {
            {"ampersand", "7", "&"}, {"bar", "\\", "|"}, {"colon", ";", ":"},
            {"curly_open", "[", "{"}, {"curly_close", "]", "}"}, {"dollar", "4", "$"},
            {"exclamation", "1", "!"}, {"greater_than", ".", ">"}, {"less_than", ",", "<"},
            {"tilde", "`", "~"}, {"underscore", "-", "_"},
        };
        bool usedDefault = false;
        mINI::INIMap<std::string>& km = myIni["shift_keymap"];
        for (const auto &e : entries) {
            if (km.has(e.name) && !km[e.name].empty()) {
                shift_keymap[km[e.name]] = e.symbol;
            } else {
                shift_keymap[e.defKey] = e.symbol;
                usedDefault = true;
            }
        }
        return usedDefault;
    }

    void IniOptions::getOptionsFromSessionIni(mINI::INIStructure& sesh) {
        if (sesh.has("general")) {
            mINI::INIMap<std::string>& sub = sesh["general"];
            if (sub.has("theme")) {
                theme_str = sub["theme"];
                if (sub.has("custom_theme")) custom_theme_enabled = sub["custom_theme"] == "true";
                if (sub.has("custom_theme_name")) custom_theme_name = sub["custom_theme_name"];
                if (custom_theme_enabled && !loadCustomTheme(customThemePath())) custom_theme_enabled = false;
                rebuildTheme();
            }
            if (sub.has("dimensions")) {
                dimensions_str = sub["dimensions"];
                readDims(dimensions_str, dimensions);
            }
            if (sub.has("indel_length")) {
                readNumber(sub["indel_length"], indel_length);
            }
            if (sub.has("ylim")) {
                readNumber(sub["ylim"], ylim);
            }
            if (sub.has("coverage")) {
                max_coverage = (sub["coverage"] == "true") ? 100000 : 0;
            }
            if (sub.has("log2_cov")) {
                log2_cov = sub["log2_cov"] == "true";
            }
            if (sub.has("expand_tracks")) {
                expand_tracks = sub["expand_tracks"] == "true";
            }
            if (sub.has("scale_bar")) {
                scale_bar = sub["scale_bar"] == "true";
            }
            if (sub.has("centre_line")) {
                centre_line = sub["centre_line"] == "true";
            }
            if (sub.has("alignments")) {
                alignments = sub["alignments"] == "true";
            }
            if (sub.has("data_labels")) {
                data_labels = sub["data_labels"] == "true";
            }
            if (sub.has("link")) {
                link = sub["link"];
                link_op = 0;
                if (link == "sv") {
                    link_op = 1;
                } else if (link == "all") {
                    link_op = 2;
                } else {
                    link = "none";
                }
            }
            if (sub.has("split_view_size")) {
                readNumber(sub["split_view_size"], split_view_size);
            }
            if (sub.has("pad")) {
                readNumber(sub["pad"], pad);
            }
            if (sub.has("read_y_gap")) {
                readNumber(sub["read_y_gap"], read_y_gap);
            }
            if (sub.has("tabix_track_height")) {
                readNumber(sub["tabix_track_height"], tab_track_height);
            }
            if (sub.has("font")) {
                font_str = sub["font"];
            }
            if (sub.has("font_size")) {
                readNumber(sub["font_size"], font_size);
                system_font_size = sub.has("system_font_size") ? sub["system_font_size"] == "true" : font_size == defaultFontSize;
            }
            if (sub.has("track_label_parser_rules")) {
                track_label_parser_rules = sub["track_label_parser_rules"];
            }
            if (sub.has("mods_qual_threshold")) {
                readNumber(sub["mods_qual_threshold"], mods_qual_threshold);
            }
            if (sub.has("mods")) {
                parse_mods = sub["mods"] == "true";
            }
            if (sub.has("mods_unmodified")) {
                mods_unmodified = sub["mods_unmodified"] == "true";
            }
        }
        if (sesh.has("view_thresholds")) {
            mINI::INIMap<std::string>& vt = sesh["view_thresholds"];
            if (vt.has("soft_clip")) {
                readNumber(vt["soft_clip"], soft_clip_threshold);
            }
            if (vt.has("small_indel")) readNumber(vt["small_indel"], small_indel_threshold);
            if (vt.has("snp")) readNumber(vt["snp"], snp_threshold);
            if (vt.has("mod")) readNumber(vt["mod"], mod_threshold);
            if (vt.has("edge_highlights")) {
                readNumber(vt["edge_highlights"], edge_highlights);
            }
            if (vt.has("max_view")) {
                try { max_view = std::max(0, std::stoi(vt["max_view"])); } catch (...) {}
            }
        }
        if (sesh.has("labelling")) {
            mINI::INIMap<std::string> &lb = sesh["labelling"];
            if (lb.has("number")) {
                number_str = lb["number"];
                readDims(number_str, number);
            }
            if (lb.has("parse_label")) {
                parse_label =lb["parse_label"];
            }
            if (lb.has("labels")) {
                labels = lb["labels"];
            }
        }
    }

    std::filesystem::path IniOptions::writeDefaultIni(std::filesystem::path &homedir, std::filesystem::path &home_config, std::filesystem::path &gwIni) {
        std::ofstream outIni;
        std::filesystem::path outPath;
        if (std::filesystem::exists(homedir / home_config)) {
            outPath = homedir / home_config / gwIni ;
        } else if (std::filesystem::exists(homedir)) {
            outPath = homedir / gwIni;
        } else {
            return outPath;
        }
        outIni.open(outPath);
        if (!outIni) {
            return outPath;
        }
        std::cerr << "Saving .gw.ini file to " << outPath.string() << std::endl;
        outIni << DefaultIni::defaultIniString();
        outIni.close();
        return outPath;
    }

    Utils::RemoteSettings IniOptions::remoteSettingsFromIni() {
        Utils::RemoteSettings s;
        if (!myIni.has("remote")) return s;
        auto &r = myIni["remote"];
        auto get = [&](const char *k) { return r.has(k) ? r[k] : std::string(); };
        s.ssh_key = Parse::tilde_to_home(get("ssh_key"));
        s.ssh_known_hosts = Parse::tilde_to_home(get("ssh_known_hosts"));
        s.aws_profile = get("aws_profile");
        s.aws_region = get("aws_region");
        s.gcs_project = get("gcs_project");
        s.gcs_token_command = get("gcs_token_command");
        return s;
    }

    void IniOptions::applyRemoteSettings(bool overwrite) {
        Utils::applyRemoteSettings(remoteSettingsFromIni(), overwrite);
    }

    bool IniOptions::readIni() {

        std::filesystem::path path;
        std::filesystem::path gwini(".gw.ini");

#ifdef __EMSCRIPTEN__
        // In WASM, use the IndexedDB-backed /persistent directory mounted in shell.html.
        // Falls back to /tmp if /persistent is not available (e.g. private browsing).
        {
            std::filesystem::path pers("/persistent");
            std::filesystem::path empty;
            if (std::filesystem::exists(pers / gwini)) {
                path = pers / gwini;
            } else if (std::filesystem::exists(pers)) {
                path = writeDefaultIni(pers, empty, gwini);
            }
            if (path.empty()) {
                std::filesystem::path tmp("/tmp");
                path = writeDefaultIni(tmp, empty, gwini);
            }
            if (path.empty()) {
                std::cerr << "Error: .gw.ini could not be created in WASM sandbox\n";
                theme = Themes::DarkTheme();
                return false;
            }
        }
#else
#if defined(_WIN32) || defined(_WIN64)
        const char *homedrive_c = std::getenv("HOMEDRIVE");
        const char *homepath_c = std::getenv("HOMEPATH");
        std::string homedrive(homedrive_c ? homedrive_c : "");
        std::string homepath(homepath_c ? homepath_c : "");
        std::string home = homedrive + homepath;
#else
        struct passwd *pw = getpwuid(getuid());
        std::string home;
        if (pw && pw->pw_dir) {
            home = pw->pw_dir;
        } else {
            const char *env_home = std::getenv("HOME");
            if (env_home) {
                home = env_home;
            }
        }
        if (home.empty()) {
            std::cerr << "Error: could not determine home directory\n";
            theme = Themes::DarkTheme();
            return false;
        }
#endif
        std::filesystem::path homedir(home);
//        std::filesystem::path gw_session(".gw_session.ini");
        if (std::filesystem::exists(homedir / gwini)) {
            path = homedir / gwini;
        } else {
            std::filesystem::path home_config(".config");
            if (std::filesystem::exists(homedir / home_config / gwini)) {
                path = homedir / home_config / gwini;
            } else {
                std::filesystem::path exe_path (Utils::getExecutableDir());
                if (std::filesystem::exists(exe_path / gwini)) {
                    path = exe_path / gwini;
                } else {
                    path = writeDefaultIni(homedir, home_config, gwini);
                    if (path.empty()) {
                        std::cerr << "Error: .gw.ini file could not be read or created. Unexpected behavior may arise\n";
                        theme = Themes::DarkTheme();
                        return false;
                    }
                }
            }
        }
#endif
        ini_path = path.string();
        mINI::INIFile file(ini_path);
        file.read(myIni);
        iniSaved = myIni;
        for (const char *section : {"general", "view_thresholds", "navigation", "interaction", "labelling"}) {
            if (!myIni.has(section)) {
                addDefaultOptions(myIni);
                break;
            }
        }
        getOptionsFromIni();
        applyRemoteSettings(false);
        return true;
    }

    // Writes the options changed here. Another GW window may have saved since this one read the
    // file, so its changes are kept, and the file is replaced in one step
    bool IniOptions::writeIni(std::string &err) {
        if (ini_path.empty()) {
            err = "no settings file";
            return false;
        }
        mINI::INIStructure disk;
        std::error_code ec;
        std::filesystem::path target(ini_path);
        if (std::filesystem::is_symlink(target, ec)) {  // keep the link, replace what it points at
            auto real = std::filesystem::canonical(target, ec);
            if (!ec) target = real;
        }
        const bool exists = std::filesystem::exists(target, ec);
        if (!exists || !mINI::INIFile(target.string()).read(disk) || !disk.has("general")) {
            disk = myIni;
        } else {
            for (const auto &section : myIni) {
                for (const auto &item : section.second) {
                    const std::string &key = item.first;
                    const bool same = iniSaved.has(section.first) && iniSaved[section.first].has(key) &&
                                      iniSaved[section.first][key] == item.second;
                    if (!same) disk[section.first][key] = item.second;
                }
            }
            for (const auto &section : iniSaved) {  // options removed here
                for (const auto &item : section.second) {
                    if ((!myIni.has(section.first) || !myIni[section.first].has(item.first)) && disk.has(section.first)) {
                        disk[section.first].remove(item.first);
                    }
                }
            }
        }
        // The writer keeps the comments of the file it updates, so it is given a copy of it
        const std::filesystem::path tmp = target.string() + ".gw_tmp";
        bool ok = false;
        std::filesystem::remove(tmp, ec);
        if (exists) std::filesystem::copy_file(target, tmp, ec);
        if (!exists || !ec) {
            mINI::INIFile file(tmp.string());
            ok = exists ? file.write(disk, true) : file.generate(disk, true);
            if (ok) {
                std::filesystem::rename(tmp, target, ec);
                ok = !ec;
            }
            std::filesystem::remove(tmp, ec);
        }
        if (!ok) {  // the folder takes no new files, but the file itself may be writable
            mINI::INIFile file(target.string());
            ok = exists ? file.write(disk, true) : file.generate(disk, true);
        }
        if (!ok) {
            err = "could not write " + ini_path;
            return false;
        }
        iniSaved = myIni;
        return true;
    }

    int IniOptions::savedThreshold(const std::string &key) {
        try {
            return std::stoi(myIni["view_thresholds"][key]);
        } catch (...) {
            return key == "snp" ? 500000 : key == "soft_clip" ? 20000 : 100000;
        }
    }

    void IniOptions::saveIniChanges() {
        std::string err;
        static bool warned = false;
        if (!writeIni(err) && !warned) {
            warned = true;
            std::cerr << "Warning: settings are not saved, " << err << std::endl;
        }
#ifdef __EMSCRIPTEN__
        // Flush the updated .gw.ini from MemFS back to IndexedDB so it
        // survives page reloads.
        EM_ASM(
            if (typeof IDBFS !== 'undefined') {
                FS.syncfs(false, function(err) {
                    if (err) console.warn('[GW] IDBFS save error:', err);
                });
            }
        );
#endif
    }

    void IniOptions::saveCurrentSession(std::string& genome_path, std::string& ideogram_path, std::vector<std::string>& bam_paths,
                                        std::vector<std::string>& track_paths, std::vector<Utils::Region>& regions,
                                        std::vector<std::pair<std::string, int>>& variant_paths_info,
                                        std::vector<std::string>& commands, std::string output_session,
                                        int mode, int window_x_pos, int window_y_pos, float monitorScale,
                                        int screen_width, int screen_height, int sortReadsBy,
                                        const std::vector<std::pair<std::string, std::string>>& extra_show) {
        if (output_session.empty()) {

            if (session_file.empty()) {  // fill new session
                std::filesystem::path gwini(ini_path);
                std::filesystem::path sesh(".gw_session.ini");
                std::filesystem::path sesh_path = gwini.parent_path() / sesh;
                myIni["general"]["session_file"] = sesh_path.string();
                saveIniChanges();
            }
            output_session = myIni["general"]["session_file"];
        }
        mINI::INIFile file(output_session);
        // Files are saved by their full path, so the session opens from any folder; web addresses as they are
        auto fullPath = [](const std::string &path) {
            std::error_code ec;
            if (path.empty() || Utils::isRemote(path) || !std::filesystem::exists(path, ec)) return path;
            const auto full = std::filesystem::absolute(path, ec);
            return ec ? path : full.string();
        };

        seshIni.clear();
        seshIni["data"]["genome_tag"] = genome_tag;
        seshIni["data"]["genome_path"] = fullPath(genome_path);
        if (!ideogram_path.empty()) {
            seshIni["data"]["ideogram_path"] = fullPath(ideogram_path);
        }
        int count = 0;
        for (const auto& item : bam_paths) {
            seshIni["data"]["bam" + std::to_string(count)] = fullPath(item);
            count += 1;
        }
        count = 0;
        for (const auto& item : track_paths) {
            seshIni["data"]["track" + std::to_string(count)] = fullPath(item);
            count += 1;
        }
        count = 0;
        for (auto& item: variant_paths_info) {
            seshIni["data"]["var" + std::to_string(count)] = fullPath(item.first);
            count += 1;
        }
        count = 0;
        for (auto& item: regions) {
            seshIni["show"]["region" + std::to_string(count)] = item.toString();
            count += 1;
        }
        // Relative column widths, when not all equal. Not named region*: those keys are loci.
        bool equalWidths = true;
        for (auto& item: regions) equalWidths = equalWidths && item.widthWeight == regions.front().widthWeight;
        if (!equalWidths) {
            std::string widths;
            for (auto& item: regions) {
                if (!widths.empty()) widths += ",";
                char buf[32];
                std::snprintf(buf, sizeof(buf), "%.4g", (double)item.widthWeight);
                widths += buf;
            }
            seshIni["show"]["column_widths"] = widths;
        }
        seshIni["show"]["mode"] = (mode == 1) ? "tiled" : "single";

        if (sortReadsBy == 0) {
            seshIni["show"]["sort"] = "none";
        } else if (sortReadsBy == 1) {
            seshIni["show"]["sort"] = "strand";
        } else if (sortReadsBy == 2) {
            seshIni["show"]["sort"] = "hap";
        }

        count = 0;
        for (auto& item: variant_paths_info) {
            seshIni["show"]["var" + std::to_string(count)] = std::to_string(item.second);
            count += 1;
        }

        count = 0;
        for (auto& item: commands) {  // what no option above holds: filters, regions of interest, sorting
            seshIni["commands"][std::to_string(count)] = item;
            count += 1;
        }
        mINI::INIMap<std::string>& sub = seshIni["general"];
        sub["theme"] = theme_str;
        sub["custom_theme"] = custom_theme_enabled ? "true" : "false";
        sub["custom_theme_name"] = custom_theme_name;
        sub["dimensions"] = std::to_string(screen_width) + "x" + std::to_string(screen_height);
        sub["window_position"] = std::to_string(window_x_pos) + "x" + std::to_string(window_y_pos);
        sub["ylim"] = std::to_string(ylim);
        sub["coverage"] = (max_coverage) ? "true" : "false";
        sub["log2_cov"] = (log2_cov) ? "true" : "false";
        sub["expand_tracks"] = (expand_tracks) ? "true" : "false";
        sub["scale_bar"] = (scale_bar) ? "true" : "false";
        sub["centre_line"] = (centre_line) ? "true" : "false";
        sub["alignments"] = (alignments) ? "true" : "false";
        sub["data_labels"] = (data_labels) ? "true" : "false";
        sub["mods"] = (parse_mods) ? "true" : "false";
        sub["link"] = link;
        sub["split_view_size"] = std::to_string(split_view_size);
        sub["pad"] = std::to_string(pad);
        sub["read_y_gap"] = std::to_string(read_y_gap);
        sub["tabix_track_height"] = std::to_string(tab_track_height);
        sub["font"] = font_str;
        sub["font_size"] = std::to_string(font_size);
        sub["system_font_size"] = system_font_size ? "true" : "false";
        sub["track_label_parser_rules"] = track_label_parser_rules;
        sub["mods_qual_threshold"] = std::to_string(mods_qual_threshold);
        sub["mods_unmodified"] = mods_unmodified ? "true" : "false";

        mINI::INIMap<std::string>& vt = seshIni["view_thresholds"];
        vt["soft_clip"] = std::to_string(soft_clip_threshold);
        vt["small_indel"] = std::to_string(small_indel_threshold);
        vt["snp"] = std::to_string(snp_threshold);
        vt["mod"] = std::to_string(mod_threshold);
        vt["edge_highlights"] = std::to_string(edge_highlights);
        vt["max_view"] = std::to_string(max_view);

        mINI::INIMap<std::string>& lb = seshIni["labelling"];
        lb["number"] = std::to_string(number.x) + "x" + std::to_string(number.y);
        lb["parse_label"] = parse_label;
        lb["labels"] = labels;

        for (const auto& kv : extra_show) {  // view state only GwPlot knows (open variant, track heights)
            seshIni["show"][kv.first] = kv.second;
        }

        file.generate(seshIni, true);
    }

    void printAvailableFonts() {
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        sk_sp<SkFontMgr> fontManager = SkFontMgr::RefEmpty();
#else
        sk_sp<SkFontMgr> fontManager = SkFontMgr::RefDefault();
#endif
        int familyCount = fontManager->countFamilies();
        std::cerr << "Available font families:" << std::endl;
        std::vector<std::string> fontFamilies;
        for (int i = 0; i < familyCount; ++i) {
            SkString familyName;
            fontManager->getFamilyName(i, &familyName);
            fontFamilies.push_back(familyName.c_str());
        }
        std::sort(fontFamilies.begin(), fontFamilies.end());
        for (const auto& family : fontFamilies) {
            std::cerr << family << std::endl;
        }
        std::cerr << "Total font families: " << familyCount << std::endl;
    }

    const SkGlyphID glyphs[1] = {100};

    // Letters keep their own widths and spacing, and are only sharpened from top to bottom. FreeType
    // (Linux, browser) otherwise fits them to whole pixels both ways, which looks blocky on a screen
    // at 100% scaling
    static void smoothText(SkFont& font) {
        font.setEdging(SkFont::Edging::kAntiAlias);
        font.setHinting(SkFontHinting::kSlight);
        font.setSubpixel(true);
    }

    EXPORT Fonts::Fonts() {
        rect = SkRect::MakeEmpty();
        path = SkPath();
    }

#if !defined(OLD_SKIA) || OLD_SKIA == 0
    sk_sp<SkFontMgr> createFontManager(bool system_default) {
        sk_sp<SkFontMgr> fontMgr;

#if defined(__APPLE__)

        if (system_default) {
            // This tries to avoid loading all the system fonts, and just choose the default system font
            CFStringRef fontFamilyName = CFSTR(".AppleSystemUIFont");

            CFDictionaryRef attributes = CFDictionaryCreate(
                    kCFAllocatorDefault,
                    (const void**)&kCTFontFamilyNameAttribute,
                    (const void**)&fontFamilyName,
                    1,
                    &kCFTypeDictionaryKeyCallBacks,
                    &kCFTypeDictionaryValueCallBacks
            );
            if (!attributes) { return nullptr; }

            CTFontDescriptorRef descriptor = CTFontDescriptorCreateWithAttributes(attributes);
            CFRelease(attributes);
            if (!descriptor) { return nullptr; }

            CFArrayRef descriptorArray = CFArrayCreate(
                    kCFAllocatorDefault,
                    (const void**)&descriptor,
                    1,
                    &kCFTypeArrayCallBacks
            );
            CFRelease(descriptor);
            if (!descriptorArray) { return nullptr; }

            CTFontCollectionRef collection = CTFontCollectionCreateWithFontDescriptors(
                    descriptorArray,
                    nullptr
            );
            CFRelease(descriptorArray);
            if (!collection) { return nullptr; }

            fontMgr = SkFontMgr_New_CoreText(collection);
            CFRelease(collection);

        } else {
            CTFontCollectionRef collection = CTFontCollectionCreateFromAvailableFonts(nullptr);
            fontMgr = SkFontMgr_New_CoreText(collection);
            CFRelease(collection);
        }

        if (!fontMgr) {
            std::cerr << (fontMgr != nullptr) << " Error: failed to create font manager. Text will likely be missing\n";
        } else {
            char *val = getenv("GW_DEBUG");
            if (val) {
                std::cerr << "SkFontMgr\n";
                int count = fontMgr->countFamilies();
                std::cerr << "SkFontMgr has " << count << " different fonts" << std::endl;
                if (count > 0) {
                    SkString familyName;
                    fontMgr->getFamilyName(0, &familyName);
                    std::cerr << "First family name is " << familyName.c_str() << std::endl;
                }
            }

        }
#elif defined(_WIN32) || defined(_WIN64)
        fontMgr = SkFontMgr_New_DirectWrite();
        if (!fontMgr) {
            std::cerr << "Error: failed to create DirectWrite font manager on Windows\n";
        }
#elif defined(__EMSCRIPTEN__)
        // No platform font service in WASM. SkFontMgr_New_Custom_Empty() gives
        // a FreeType-backed manager that starts empty but supports makeFromData(),
        // which is how setTypeface() loads the embedded Aileron font bytes.
        fontMgr = SkFontMgr_New_Custom_Empty();
#else
        // Use FontConfig for all other platforms
        FcInit();
        FcConfig* config = FcInitLoadConfigAndFonts();
        if (system_default) {
            FcPattern* pattern = FcPatternCreate();
            FcPatternAddString(pattern, FC_FAMILY, (const FcChar8*)"sans-serif");
            FcConfigSubstitute(config, pattern, FcMatchPattern);
            FcDefaultSubstitute(pattern);

            FcResult result;
            FcPattern* font = FcFontMatch(config, pattern, &result);

            if (font) {
                fontMgr = SkFontMgr_New_FontConfig(config, SkFontScanner_Make_FreeType());
                FcPatternDestroy(font);
            }
            FcPatternDestroy(pattern);
        } else {
            // Load all fonts
            fontMgr = SkFontMgr_New_FontConfig(nullptr, SkFontScanner_Make_FreeType());
        }
#endif
        return fontMgr;

    }

    void Fonts::setTypeface(std::string &fontStr, int size) {

#ifdef __EMSCRIPTEN__
        // CanvasKit's libskia.a includes FreeType and skia_enable_fontmgr_custom_empty=true,
        // so SkFontMgr_New_Custom_Empty() is available and makeFromData() works.
        // The earlier "no-op" here was a workaround for a stack-overflow crash on the
        // old 64KB WASM stack; with -sTOTAL_STACK=4MB that crash is gone.
        {
            sk_sp<SkFontMgr> fontMgr = SkFontMgr_New_Custom_Empty();
            sk_sp<SkTypeface> face;
            if (fontMgr) {
                sk_sp<SkData> fontData = SkData::MakeWithoutCopy(
                    GwFonts::Aileron_Regular_otf, GwFonts::Aileron_Regular_otf_len);
                face = fontMgr->makeFromData(fontData);
            }
            if (face) {
                overlay = SkFont(face);
                smoothText(overlay);
            } else {
                std::cerr << "WASM: font loading failed, falling back to default typeface\n";
                overlay = SkFont();
            }
            overlay.setSize(SkScalar(size));
            fontTypefaceSize = size;
            return;
        }
#endif
        bool system_default = (fontStr == "Default");
        sk_sp<SkFontMgr> fontMgr = createFontManager(system_default);
        sk_sp<SkTypeface> face;
        if (!fontMgr) {
            std::cerr << "Error: failed to create font manager. Falling back to empty typeface\n";
            face = SkTypeface::MakeEmpty();
        } else if (system_default) {
            sk_sp<SkData> fontData = SkData::MakeWithoutCopy(GwFonts::Aileron_Regular_otf, GwFonts::Aileron_Regular_otf_len);
            face = fontMgr->makeFromData(fontData);
            if (!face) {
                std::cerr << "Error: failed to create font. Text might be missing\n";
                face = fontMgr->matchFamilyStyle(nullptr, SkFontStyle::Normal());
            }
        } else {
            const char * font_c = fontStr.c_str();
            face = fontMgr->matchFamilyStyle(font_c, SkFontStyle::Normal());
            if (!face) {
                face = fontMgr->matchFamilyStyle(nullptr, SkFontStyle::Normal());
                SkString familyName;
                face->getFamilyName(&familyName);
                std::cerr << "\nWarning: font '" << fontStr << "' could not be loaded, using system default instead '" << familyName.c_str() << ". et GW_DEBUG=1 to display available fonts.\n";
                char *val = getenv("GW_DEBUG");
                if (val) {
                    printAvailableFonts();
                }
            } else {
                SkString familyName;
                face->getFamilyName(&familyName);
                if (familyName.c_str() != fontStr) {
                    std::cerr << "\nWarning: font '" << fontStr << "' could not be loaded, swapped for '" << familyName.c_str() << " instead. Set GW_DEBUG=1 to display available fonts.\n";
                    char *val = getenv("GW_DEBUG");
                    if (val) {
                        printAvailableFonts();
                    }
                }
            }
        }

        overlay = SkFont(face);
        smoothText(overlay);
        SkScalar ts = size;
        overlay.setSize(ts);
        fontTypefaceSize = size;
    }

#else
    void Fonts::setTypeface(std::string &fontStr, int size) {

        if (fontStr == "Default") {
            face = SkTypeface::MakeDefault();
            if (!face) {
                std::cerr << "Error: failed to create font. Text will likely be missing\n";
            }
        } else {
            const char * font_c = fontStr.c_str();
            face = SkTypeface::MakeFromName(font_c, SkFontStyle::Normal());
            if (!face) {
                face = SkTypeface::MakeDefault();
                SkString familyName;
                face->getFamilyName(&familyName);
                std::cerr << "\nWarning: font '" << fontStr << "' could not be loaded, using system default instead '" << familyName.c_str() << ". et GW_DEBUG=1 to display available fonts.\n";
                char *val = getenv("GW_DEBUG");
                if (val) {
                    printAvailableFonts();
                }
            } else {
                SkString familyName;
                face->getFamilyName(&familyName);
                if (familyName.c_str() != fontStr) {
                    std::cerr << "\nWarning: font '" << fontStr << "' could not be loaded, swapped for '" << familyName.c_str() << " instead. Set GW_DEBUG=1 to display available fonts.\n";
                    char *val = getenv("GW_DEBUG");
                    if (val) {
                        printAvailableFonts();
                    }
                }
            }
        }

        SkScalar ts = size;
        overlay.setSize(ts);
        overlay.setTypeface(face);
        smoothText(overlay);
        fontTypefaceSize = size;
    }

#endif


    void Fonts::setOverlayHeight(float yScale) {
        SkRect bounds[1];
        SkPaint paint1;
        const SkPaint* pnt = &paint1;
        overlay.setSize(fontTypefaceSize * yScale);
#if SK_MILESTONE >= 143
        bounds[0] = overlay.getBounds(glyphs[0], pnt);
#else
        overlay.getBounds(glyphs, 1, bounds, pnt);
#endif
        overlayCharWidth = bounds[0].width();
        overlayHeight = bounds[0].height();
        overlayWidth = overlay.measureText("Gy", 1, SkTextEncoding::kUTF8);
        SkScalar w = overlay.measureText("Gy", 1, SkTextEncoding::kUTF8);
        for (int i = 0; i < 10; ++i) {
            textWidths[i] = (float)w * (i + 1);
        }
    }

    float Fonts::measureTextWidth(const std::string& text) const {
        SkScalar width = this->overlay.measureText(text.c_str(), text.size(), SkTextEncoding::kUTF8);
        return (float)width;
    }

    #define next_t std::getline(iss, token, '\t')

    void readIdeogramFile(const std::string &file_path, std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                          Themes::BaseTheme &theme) {
        // htslib opens local paths and URLs alike, and reads plain or gzip-compressed text
        // (UCSC/IGV serve cytoBandIdeo.txt.gz)
        BGZF* bg = bgzf_open(file_path.c_str(), "r");
        if (!bg) {
            std::cerr << "Error: opening ideogram file " << file_path << std::endl;
            throw std::runtime_error("Error opening file");
        }
        std::string content;
        kstring_t ks = KS_INITIALIZE;
        while (bgzf_getline(bg, '\n', &ks) >= 0) {
            content.append(ks.s, ks.l);
            content.push_back('\n');
        }
        ks_free(&ks);
        bgzf_close(bg);
        auto fpu = std::make_shared<std::istringstream>(content);

        std::unordered_map<std::string, Ideo::Band> custom;
        std::string line, token, chrom, name, property;
        int acen = theme.fcT.getColor();
        int gvar = theme.fcC.getColor();
        while (std::getline(*fpu, line)) {
            std::istringstream iss(line);
            if (line.empty()) {
                continue;
            }
            if (line[0] == '#') {
                if (Utils::startsWith(line, "#gw ")) {
                    std::vector<std::string> parts = Utils::split( line, ' ');
                    if (parts.size() == 3) {
                        std::vector<std::string> c = Utils::split(parts.back(), ',');
                        if (c.size() == 4) {
                            custom[parts[1]] = {0, 0, std::stoi(c[0]), std::stoi(c[1]), std::stoi(c[2]), std::stoi(c[3]), {}, parts[1]};
                        }
                    }
                }
                continue;
            }

            next_t;
            chrom = token;
            int start, end;
            try {
                next_t;
                start = std::stoi(token);
                next_t;
                end = std::stoi(token);
            } catch (...) {
                continue;  // not a band line
            }
            // Unplaced contigs in cytoBandIdeo files can leave the name/stain columns empty
            name = next_t ? token : std::string();
            property = next_t ? token : std::string();
            // Stains used by other UCSC assemblies (mouse, rat, fly...)
            if (property == "n/a") property = "gneg";
            else if (property == "stalk") property = "gvar";
            if (property == "gpos33") {
                ideogram[chrom].emplace_back() = {start, end, 255, 215, 215, 215, {}, name};
            } else if (property == "gpos66") {
                ideogram[chrom].emplace_back() = {start, end, 255, 135, 135, 135, {}, name};
            } else if (property == "gpos") {
                ideogram[chrom].emplace_back() = {start, end, 255, 110, 110, 110, {}, name};
            } else if (property == "gneg") {
                ideogram[chrom].emplace_back() = {start, end, 255, 255, 255, 255, {}, name};
            } else if (property == "gpos25") {
                ideogram[chrom].emplace_back() = {start, end, 255, 235, 235, 235, {}, name};
            } else if (property == "gpos50") {
                ideogram[chrom].emplace_back() = {start, end, 255, 185, 185, 185, {}, name};
            } else if (property == "gpos75") {
                ideogram[chrom].emplace_back() = {start, end, 255, 110, 110, 110, {}, name};
            } else if (property == "gpos100") {
                ideogram[chrom].emplace_back() = {start, end, 255, 60, 60, 60, {}, name};
            } else if (property == "acen") {
                ideogram[chrom].emplace_back() = {start, end, 255, SkColorGetR(acen), SkColorGetG(acen), SkColorGetB(acen), {}, name, true};
            } else if (property == "gvar") {
                ideogram[chrom].emplace_back() = {start, end, 255, SkColorGetR(gvar), SkColorGetG(gvar), SkColorGetB(gvar), {}, name};
            } else if (custom.find(name) != custom.end()) {
                Ideo::Band cust = custom[name];
                cust.start = start;
                cust.end = end;
                ideogram[chrom].emplace_back() = cust;
            } else if (!property.empty()) {  // try custom color scheme
                std::vector<std::string> a = Utils::split(property, ',');
                if (a.size() == 4) {
                    try {
                        ideogram[chrom].emplace_back() = {start, end, std::stoi(a[0]), std::stoi(a[1]), std::stoi(a[2]),
                                                          std::stoi(a[3]), {}, name};
                    } catch (...) {

                    }
                } else {
                    ideogram[chrom].emplace_back() = {start, end, 255, 85, 171, 159, {}, name};
                }
            } else {
                ideogram[chrom].emplace_back() = {start, end, 255, 85, 171, 159, {}, name};
            }
        }
        for (auto& kv : ideogram) {
            for (auto& i : kv.second) {
                i.paint.setARGB(i.alpha, i.red, i.green, i.blue);
            }
        }
    }


    void readIdeogramData(const unsigned char *data, size_t size, std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                          Themes::BaseTheme &theme, bool strip_chr) {
        if (size == 0) {
            return;
        }
        std::istringstream fpu(std::string(reinterpret_cast<const char*>(data), size));

        std::unordered_map<std::string, Ideo::Band> custom;
        std::string line, token, chrom, name, property;
        int acen = theme.fcT.getColor();
        int gvar = theme.fcC.getColor();
        while (std::getline(fpu, line)) {
            std::istringstream iss(line);
            if (line.empty()) {
                continue;
            }
            if (line[0] == '#') {
                if (Utils::startsWith(line, "#gw ")) {
                    std::vector<std::string> parts = Utils::split(line, ' ');
                    if (parts.size() == 3) {
                        std::vector<std::string> c = Utils::split(parts.back(), ',');
                        if (c.size() == 4) {
                            custom[parts[1]] = {0, 0, std::stoi(c[0]), std::stoi(c[1]), std::stoi(c[2]), std::stoi(c[3]), {}, parts[1]};
                        }
                    }
                }
                continue;
            }

            next_t;
            chrom = token;
            if (strip_chr && chrom.size() >= 3) {
                chrom.erase(chrom.begin(), chrom.begin() + 3);
            }
            next_t;
            int start = std::stoi(token);
            next_t;
            int end = std::stoi(token);
            next_t;
            name = token;
            next_t;
            property = token;
            if (property == "gneg") {
                ideogram[chrom].emplace_back() = {start, end, 255, 255, 255, 255, {}, name};
            } else if (property == "gpos25") {
                ideogram[chrom].emplace_back() = {start, end, 255, 235, 235, 235, {}, name};
            } else if (property == "gpos50") {
                ideogram[chrom].emplace_back() = {start, end, 255, 185, 185, 185, {}, name};
            } else if (property == "gpos75") {
                ideogram[chrom].emplace_back() = {start, end, 255, 110, 110, 110, {}, name};
            } else if (property == "gpos100") {
                ideogram[chrom].emplace_back() = {start, end, 255, 60, 60, 60, {}, name};
            } else if (property == "acen") {
                ideogram[chrom].emplace_back() = {start, end, 255, SkColorGetR(acen), SkColorGetG(acen), SkColorGetB(acen), {}, name, true};
            } else if (property == "gvar") {
                ideogram[chrom].emplace_back() = {start, end, 255, SkColorGetR(gvar), SkColorGetG(gvar), SkColorGetB(gvar), {}, name};
            } else if (custom.find(name) != custom.end()) {
                Ideo::Band cust = custom[name];
                cust.start = start;
                cust.end = end;
                ideogram[chrom].emplace_back() = cust;
            } else if (!property.empty()) {  // try custom color scheme
                std::vector<std::string> a = Utils::split(property, ',');
                if (a.size() == 4) {
                    try {
                        ideogram[chrom].emplace_back() = {start, end, std::stoi(a[0]), std::stoi(a[1]), std::stoi(a[2]),
                                                          std::stoi(a[3]), {}, name};
                    } catch (...) {

                    }
                } else {
                    ideogram[chrom].emplace_back() = {start, end, 255, 85, 171, 159, {}, name};
                }
            } else {
                ideogram[chrom].emplace_back() = {start, end, 255, 85, 171, 159, {}, name};
            }
        }
        for (auto& kv : ideogram) {
            for (auto& i : kv.second) {
                i.paint.setARGB(i.alpha, i.red, i.green, i.blue);
            }
        }
    }

}
