//
// Created by Kez Cleal on 25/07/2022.
//
#pragma once

#include <array>
#include <filesystem>
#include <GLFW/glfw3.h>
#include <iostream>

#if defined(_WIN32)

#else
    #include <pwd.h>
#endif

#include <string>
#include <vector>
#include <unistd.h>
#include <unordered_map>

#define SK_GL

#if !defined(OLD_SKIA) || OLD_SKIA == 0
    #include "include/gpu/ganesh/GrBackendSurface.h"
    #include "include/gpu/ganesh/GrDirectContext.h"
    #include "include/gpu/ganesh/gl/GrGLInterface.h"
#else
    #include "include/gpu/GrBackendSurface.h"
    #include "include/gpu/GrDirectContext.h"
    #include "include/gpu/gl/GrGLInterface.h"
#endif
#include "include/core/SkMilestone.h"
#include "include/core/SkCanvas.h"
#include "include/core/SkColorSpace.h"
#include "include/core/SkSurface.h"
#include "include/core/SkData.h"
#include "include/core/SkStream.h"
#include "include/core/SkImage.h"
#include "include/core/SkImageInfo.h"
#include "include/core/SkSize.h"
#include "include/core/SkPaint.h"
#include "include/core/SkPath.h"
#include "include/core/SkPoint.h"
#include "include/core/SkTypeface.h"
#include "include/core/SkFont.h"
#include "include/core/SkTextBlob.h"

#include "argparse.h"
#include "glob_cpp.hpp"
#define MINI_CASE_SENSITIVE
#include "ini.h"
#include "utils.h"
#include "export_definitions.h"
#include "ideogram.h"
#include "gw_fonts.h"


namespace Themes {

    enum MenuTable {
        MAIN,
        GENOMES,
        TRACKS,
        GENERAL,
        VIEW_THRESHOLDS,
        NAVIGATION,
        INTERACTION,
        LABELLING,
        SHIFT_KEYMAP,
        CONTROLS,
    };

    constexpr float base_qual_alpha[11] = {51, 51, 51, 51, 51, 128, 128, 128, 128, 128, 255};

    /*
    bg - background, fc - face color, ec - edge color, lc - line color, tc - text color
    if an item has 0 at the end this is the color when mapq == 0
    */
    enum GwPaint {
        bgPaint, bgPaintTiled, bgMenu, fcNormal, fcDel, fcDup, fcInvF, fcInvR, fcTra, fcIns, fcSoftClip,
        fcA, fcT, fcC, fcG, fcN, fcCoverage, fcTrack, fcNormal0, fcDel0, fcDup0, fcInvF0, fcInvR0, fcTra0,
        fcSoftClip0, fcBigWig, fcRoi, mate_fc, mate_fc0, ecMateUnmapped, ecSplit, ecSelected,
        lcJoins, lcCoverage, lcLightJoins, lcGTFJoins, lcLabel, lcBright, lcGap, tcDel, tcIns, tcLabels, tcBackground,
        fcMarkers, fc5mc, fc5hmc, fcOther,
        fcCodonStart, fcCodonStop, fcCodonOther, bgCodonSelected,
        fcSelectedBase, fcSelectedCodon, lcSelectedBase, lcCodonTick, fcUnmod, fcDelDot,
        fcAccent  // UI accent for the ImGui chrome
    };

    class EXPORT BaseTheme {
    public:
        BaseTheme();
        ~BaseTheme() = default;

        std::string name;
        // face colours
        SkPaint bgPaint, bgPaintTiled, bgMenu, fcNormal, fcDel, fcDup, fcInvF, fcInvR, fcTra, fcIns, fcSoftClip, \
                fcA, fcT, fcC, fcG, fcN, fcCoverage, fcTrack, fcRoi;
        SkPaint fcNormal0, fcDel0, fcDup0, fcInvF0, fcInvR0, fcTra0, fcSoftClip0, fcBigWig, fc5mc, fc5hmc, fcOther, fcUnmod, fcDelDot;

        // translation track colours
        SkPaint fcCodonStart, fcCodonStop, fcCodonOther, bgCodonSelected;

        // selected reference base and its codon; stroke widths are scaled by monitorScale in setScaling
        SkPaint fcSelectedBase, fcSelectedCodon, lcSelectedBase, lcCodonTick;
        // accent colour of the ImGui menus and dialogs (selected tab, checkbox, slider thumb)
        SkPaint fcAccent;

        std::array<SkPaint, 50> mate_fc;
        std::array<SkPaint, 50> mate_fc0;

        // edge colours
        SkPaint ecMateUnmapped, ecSplit, ecSelected;

        // line widths
        float lwMateUnmapped, lwSplit, lwCoverage;

        // line colours and Insertion paint
        SkPaint lcJoins, lcCoverage, lcLightJoins, lcLabel, lcBright, lcGTFJoins, lcGap;

        // text colours
        SkPaint tcDel, tcIns, tcLabels, tcBackground;

        // Markers
        SkPaint fcMarkers;

        uint8_t alpha, mapq0_alpha;

        std::array<std::array<SkPaint, 11>, 16> BasePaints;
        std::array<std::array<SkPaint, 4>, 4> ModPaints;  // 5mc, 5hm, Other, unmodified

        // Explicit colors are reapplied when derived quality paints are rebuilt.
        std::unordered_map<int, SkColor> colorOverrides;
        void setAlphas();
        void setPaintARGB(int paint_enum, int alpha, int red, int green, int blue);
        void getPaintARGB(int paint_enum, int& alpha, int& red, int& green, int& blue);
    };

    struct ThemeColor {
        const char* name;  // gwplot JSON palette name
        const char* label;
        const char* group;
        int paint;
    };
    const std::vector<ThemeColor>& themeColors();

    class EXPORT IgvTheme: public BaseTheme {
        public:
            IgvTheme();
            ~IgvTheme() = default;
    };

    class EXPORT DarkTheme: public BaseTheme {
        public:
            DarkTheme();
            ~DarkTheme() = default;
    };

    class EXPORT SlateTheme: public BaseTheme {
    public:
        SlateTheme();
        ~SlateTheme() = default;
    };

    // Deep-sea dark theme: ink-blue background, teal and coral accents
    class EXPORT TideTheme: public BaseTheme {
    public:
        TideTheme();
        ~TideTheme() = default;
    };

    // Cool light theme: near-white background, blue-grey reads, ink text, indigo accents
    class EXPORT FrostTheme: public BaseTheme {
    public:
        FrostTheme();
        ~FrostTheme() = default;
    };

    // Colour-blind-safe dark theme: neutral near-black background, read and base colours
    // that stay apart under protanopia, deuteranopia and tritanopia
    class EXPORT OkabeTheme: public BaseTheme {
    public:
        OkabeTheme();
        ~OkabeTheme() = default;
    };

    // Colour-blind-safe light theme, the counterpart of okabe
    class EXPORT OkabeLightTheme: public BaseTheme {
    public:
        OkabeLightTheme();
        ~OkabeLightTheme() = default;
    };

    // Built-in base themes, in menu order
    EXPORT const std::vector<std::string>& baseThemeNames();
    EXPORT bool isBaseTheme(const std::string& name);
    // Base themes with a light background (igv, frost, okabe-light)
    EXPORT bool isLightTheme(const std::string& name);

    struct CustomTheme {
        std::string name;
        std::string base;
        std::unordered_map<int, SkColor> colors;
    };

    class EXPORT IniOptions {
    public:
        IniOptions();
        ~IniOptions() {};

        mINI::INIStructure myIni, seshIni;
        mINI::INIStructure iniSaved;  // myIni as last read or written, to tell which options changed here
        std::unordered_map<std::string, std::string> shift_keymap;
        BaseTheme theme;
        bool custom_theme_enabled{false};
        std::unordered_map<int, SkColor> custom_theme_colors;
        std::string custom_theme_name{"Custom"};
        std::vector<CustomTheme> custom_themes;
        bool custom_theme_file_checked{false};
        bool custom_theme_loaded{false};  // the theme file was read, or written, by this process
        void ensureCustomThemesLoaded();
        bool selectThemeByName(const std::string& name);
        void storeCustomTheme();
        bool selectCustomTheme(const std::string& name);
        bool createCustomTheme(const std::string& name, bool duplicate);
        bool renameCustomTheme(const std::string& name);
        unsigned theme_revision{0};
        bool settings_save_pending{false}, custom_theme_save_pending{false};
        std::string settings_save_error, custom_theme_error;
        std::filesystem::path customThemePath() const;
        bool loadCustomTheme(const std::filesystem::path& path);
        bool saveCustomTheme();
        void rebuildTheme();
        bool saveSettings();
        Utils::Dims dimensions, number;
        std::string session_file;
        std::string genome_tag;
        std::string theme_str, font_str, parse_label, labels, link, dimensions_str, number_str, ini_path, outdir;
        std::string track_label_parser_rules;
        std::string menu_level, control_level, previous_level;
        MenuTable menu_table;
        bool editing_underway;
        int canvas_width, canvas_height;
        int indel_length, ylim, split_view_size, threads, pad, link_op, max_coverage, max_tlen, mods_qual_threshold;
        bool no_show, log2_cov, tlen_yscale, expand_tracks, vcf_as_tracks, bed_as_tracks, sv_arcs, parse_mods,
            scale_bar, alignments, data_labels,
            dock_windows;  // Tools, Variants and info popups open docked on the right
        bool hide_icons{false};  // plot buttons show only near the pointer; else small marks show where they are
        float scroll_speed, read_y_gap;
        bool wheel_scrolls{false};  // [navigation] mouse_wheel: "zoom" (default) or "scroll" the pane under the pointer
        double tab_track_height;
        int scroll_right;
        int scroll_left;
        int scroll_down;
        int scroll_up;
        int next_region_view;
        int previous_region_view;
        int zoom_out;
        int zoom_in;
        int cycle_link_mode;
        int find_alignments;

        int repeat_command;
        int start_index;
        int soft_clip_threshold, small_indel_threshold, snp_threshold, mod_threshold, variant_distance, low_memory;
        // Regions longer than this (bp) show coverage only, sampled from the index; 0 is off
        int max_view{10000000};  // longer regions show sampled coverage only; 0 = no limit
        bool centre_line{false};  // a line down the middle of each region, framing the centre base
        // Experimental: draw bases called as unmodified, in the fcUnmod colour
        bool mods_unmodified{false};
        int edge_highlights;
        int font_size;               // in use; follows the system's text size while system_font_size is set
        bool system_font_size{true};
        float ui_scale{0};           // scale of the interface; 0 = automatic, from the size of the window
        std::string colour_by_tag;  // two-letter SAM tag that picks each read's colour ('colour-by'), "" for off
        bool sync_regions{false};  // panning or zooming one region moves the others the same way ('sync-regions')
        // Variant files given with -v show only records passing all of these ('--vcf-filter', e.g. "BD=FP,FN")
        std::vector<std::string> vcf_filters;
        int splice_cluster_eps{2};
        int min_junction_reads{2};

        bool show_translation{false};
        int translation_frame{0};      // 0,1,2 for +1/+2/+3 or -1/-2/-3
        bool translation_strand{true}; // true = forward, false = reverse
        bool forward_strand{true};     // strand shown, for the reference row and the translation
                                       // track: false draws the reference complemented and
                                       // translates the - strand
        int translation_code{1};       // NCBI genetic code number

        bool readIni();
        // [remote] of .gw.ini, put in the environment for htslib and libcurl (see Utils::RemoteSettings)
        Utils::RemoteSettings remoteSettingsFromIni();
        void applyRemoteSettings(bool overwrite);
        static std::filesystem::path writeDefaultIni(std::filesystem::path &homedir, std::filesystem::path &home_config, std::filesystem::path &gwIni);
        void getOptionsFromIni();
        void getOptionsFromSessionIni(mINI::INIStructure& seshIni);
        bool buildShiftKeymap();
        int savedThreshold(const std::string &key);  // a [view_thresholds] number, or the usual one if it is not a number
        bool writeIni(std::string &err);
        void saveIniChanges();
        void setTheme(std::string &theme_str);
        void saveCurrentSession(std::string& genome_path, std::string& ideogram_path, std::vector<std::string>& bam_paths,
                                std::vector<std::string>& track_paths, std::vector<Utils::Region>& regions,
                                std::vector<std::pair<std::string, int>>& variant_paths_info,
                                std::vector<std::string>& commands, std::string output_session,
                                int mode, int window_x_pos, int window_y_pos, float monitorScale, int screen_width, int screen_height,
                                int sortReadsBy,
                                const std::vector<std::pair<std::string, std::string>>& extra_show = {});

    };

    constexpr int defaultFontSize = 14;
    // The 'ui_scale' setting: a number from 0.5 to 4, or 0 for "auto" and anything else
    EXPORT float uiScaleFrom(const std::string &value);

    class EXPORT Fonts {
    public:
        Fonts();
        ~Fonts() = default;
        int fontTypefaceSize;
        float overlayWidth; // Includes white space between next character
        float overlayHeight, overlayCharWidth;  // No white space added
        SkRect rect;
        SkPath path;
        sk_sp<SkTypeface> face;
        SkFont overlay;
        float textWidths[10];  // text size is scaled between 10 values to try and fill a read

        void setTypeface(std::string &fontStr, int size);
        void setOverlayHeight(float yScale);
        float measureTextWidth(const std::string& text) const;
    };

    // Styles the ImGui menus and dialogs from the theme's colours (see ui_style.h)
    void applyImGuiTheme(const BaseTheme &theme);
    // As above, for a built-in theme by name (dark, igv, slate, tide, frost, okabe, okabe-light)
    void applyImGuiTheme(const std::string &theme_name);

    void readIdeogramFile(const std::string &file_path, std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                          Themes::BaseTheme &theme);

    void readIdeogramData(const unsigned char *data, size_t size, std::unordered_map<std::string, std::vector<Ideo::Band>> &ideogram,
                          Themes::BaseTheme &theme, bool strip_chr);

}
