
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <exception>
#include <filesystem>
#include <htslib/faidx.h>
#include <iostream>
#include <mutex>
#include <string>
#include <unistd.h>
#include "argparse.h"
#include "bundle.h"
#include "BS_thread_pool.h"
#include "cli_interface.h"
#include "glob_cpp.hpp"
#include "help.h"
#include "hts_funcs.h"
#include "plot_manager.h"
#include "share.h"
#include "themes.h"
#include "ui_style.h"
#include "utils.h"
#include "gw_version.h"

#include "termcolor.h"
#include "GLFW/glfw3.h"
#include "gw_fonts.h"
#include "imgui.h"
#include "imgui_internal.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"

#define SK_GL
#include "include/core/SkDocument.h"
#include "pdf_document.h"
#include "include/core/SkPictureRecorder.h"
#include "include/core/SkPicture.h"
#ifndef __EMSCRIPTEN__
#include "include/svg/SkSVGCanvas.h"
#endif
#if !defined(OLD_SKIA) || OLD_SKIA == 0
    #include "include/gpu/ganesh/gl/GrGLAssembleInterface.h"
#else
    #include "include/gpu/gl/GrGLAssembleInterface.h"
#endif

#ifdef __EMSCRIPTEN__
    #include <emscripten.h>
#endif

// note to developer - update version in gw_version.h, Makefile, workflows/main.yml, and deps/gw.desktop, and installers .md in docs (post release)

// skia context has to be managed from global space
GrDirectContext *sContext = nullptr;
SkSurface *sSurface = nullptr;
std::mutex mtx;

#ifdef __EMSCRIPTEN__
// Global plot pointer so the exported resize notification can reach it.
static Manager::GwPlot* g_wasm_plot = nullptr;
// Called from JavaScript (via Module._gw_notify_resize(w, h)) when the
// canvas container changes size.  Calls glfwSetWindowSize so the
// contrib.glfw3 port resizes the canvas and fires the GLFW window-size
// callback → windowResize → resizeTriggered, letting startUIwasm rebuild
// the Skia surface with the correct DPR-scaled framebuffer dimensions.
extern "C" EMSCRIPTEN_KEEPALIVE void gw_notify_resize(int w, int h) {
    if (!g_wasm_plot || !g_wasm_plot->window) return;
    glfwSetWindowSize(g_wasm_plot->window, w, h);
}

// Mobile browsers only open the on-screen keyboard for a focused text field, so the
// page types into a hidden <input> while GW wants text and forwards it here. Input
// goes through ImGui's GLFW callbacks, which chain on to GW's own key/char handlers.
extern "C" EMSCRIPTEN_KEEPALIVE int gw_wants_text_input() {
    return g_wasm_plot && (ImGui::GetIO().WantTextInput || g_wasm_plot->commandBoxOpen());
}
extern "C" EMSCRIPTEN_KEEPALIVE void gw_text_char(unsigned int codepoint) {
    if (g_wasm_plot && g_wasm_plot->window) ImGui_ImplGlfw_CharCallback(g_wasm_plot->window, codepoint);
}
extern "C" EMSCRIPTEN_KEEPALIVE void gw_text_key(int key) {
    if (!g_wasm_plot || !g_wasm_plot->window) return;
    ImGui_ImplGlfw_KeyCallback(g_wasm_plot->window, key, 0, GLFW_PRESS, 0);
    ImGui_ImplGlfw_KeyCallback(g_wasm_plot->window, key, 0, GLFW_RELEASE, 0);
}
// A second finger turns a touch into a pinch, so the first finger's press must not
// end in a click when the page releases it.
extern "C" EMSCRIPTEN_KEEPALIVE void gw_cancel_press() {
    if (g_wasm_plot) g_wasm_plot->cancelPointerPress();
}
// GW's commands for scripts on the page: a line each, with name, aliases, arguments, summary and category
extern "C" EMSCRIPTEN_KEEPALIVE const char* gw_command_list() {
    static const std::string list = [] {
        std::string text;
        for (const auto& c : Help::commands())
            text += std::string(c.name) + '\t' + c.aliases + '\t' + c.args + '\t' + c.summary + '\t' + Help::categoryName(c.category) + '\n';
        return text;
    }();
    return list.c_str();
}
#endif


static int reportFailure(const std::exception& error) {
    const char* message = error.what();
    if (!message || !*message) {
        std::cerr << "Error: operation failed; see diagnostics above\n";
    } else {
        if (std::strncmp(message, "Error:", 6) != 0) std::cerr << "Error: ";
        std::cerr << message << '\n';
    }
    return EXIT_FAILURE;
}


// Record names can hold characters that are not allowed in a file name, or be very long
static std::string fileNameSafe(std::string s) {
    for (char &c : s) {
        if (c == '/' || c == '\\' || c == ':' || (unsigned char)c < 32) c = '_';
    }
    if (s.size() > 120) s.resize(120);
    return s;
}

int main(int argc, char *argv[]) try {
    // Options needed by GW at runtime
    Themes::IniOptions iopts;

    // Additional setup options for initializing GW
    CLIOptions options = CLIInterface::parseArguments(argc, argv, iopts);
    iopts.threads = std::max(1, iopts.threads);

    // All cli arguments and options, some parsing is deferred below
    argparse::ArgumentParser& program = options.program;

    // Writing labels to a VCF needs neither a window nor a reference
    if (program.is_used("--out-vcf")) {
        const auto paths = program.is_used("--variants") ? program.get<std::vector<std::string>>("--variants") : std::vector<std::string>();
        if (paths.size() != 1 || !program.is_used("--in-labels")) {
            throw std::runtime_error("--out-vcf needs one variant file (-v) and the labels to write to it (--in-labels)");
        }
        std::string in_vcf = paths[0], in_labels = program.get<std::string>("--in-labels"), out_vcf = program.get<std::string>("--out-vcf");
        HGW::saveVcf(in_vcf, out_vcf, in_labels);
        std::cerr << "Labels written to " << out_vcf << "\n";
        return EXIT_SUCCESS;
    }
    if (program.is_used("--build-index")) {
        std::vector<std::string> paths = options.bamPaths;
        paths.insert(paths.end(), options.tracks.begin(), options.tracks.end());
        if (program.is_used("--variants")) {
            for (const auto &v : program.get<std::vector<std::string>>("--variants")) paths.push_back(v);
        }
        if (!Index::buildAll(paths, iopts.threads)) return EXIT_FAILURE;
    }
    // 'gw view.gw.zip' without a window
    const auto openBundle = [&](Manager::GwPlot &plotter) {
        if (options.bundle.empty()) return true;
        const std::string why = Bundle::open(plotter, options.bundle);
        if (!why.empty()) std::cerr << "Error: could not open " << options.bundle << ": " << why << "\n";
        return why.empty();
    };
    int failures = 0;  // without a window: images not written and commands that failed

#ifndef __EMSCRIPTEN__
    if (program.is_used("--serve-network") || program.is_used("--serve-local")) {
        Manager::GwPlot plotter = Manager::GwPlot(options.genome, options.bamPaths, iopts, options.regions, options.tracks);
        if (!openBundle(plotter)) return EXIT_FAILURE;
        for (auto &s: options.filters) plotter.addFilter(s);
        if (program.is_used("--variants")) {
            for (auto &v : program.get<std::vector<std::string>>("--variants")) plotter.addVariantTrack(v, iopts.start_index, false, false);
            plotter.labelTableDocked = plotter.circosDocked = true;  // as in a window
        }
        plotter.setImageSize(iopts.dimensions.x, iopts.dimensions.y);
        for (const auto &command : options.extra_commands) {
            plotter.regionSelection = 0;
            plotter.inputText = command;
            plotter.commandProcessed();
        }
        if (plotter.commandErrors) return EXIT_FAILURE;
        return Share::serve(plotter, program.is_used("--serve-network"), program.get<int>("--port"));
    }
#endif

    if (!iopts.no_show) {  // draw something to screen
        std::string previousSession;
        if (options.useSession) {
            mINI::INIFile file(iopts.session_file);
            file.read(iopts.seshIni);
            if (!iopts.seshIni.has("data") || !iopts.seshIni.has("show")) {
                std::cerr << "Error: session file is missing 'data' or 'show' headings. Invalid session file\n";
                std::exit(-1);
            }
            iopts.getOptionsFromSessionIni(iopts.seshIni);
            iopts.threads = std::max(1, iopts.threads);
        } else {
            previousSession = iopts.session_file;
            iopts.session_file = "";
        }
        // The window asks about files that lack an index, and opens them after
        const std::vector<std::string> bamsToAsk = Index::takeMissing(options.bamPaths), tracksToAsk = Index::takeMissing(options.tracks);
        Manager::GwPlot plotter = Manager::GwPlot(options.genome, options.bamPaths, iopts, options.regions, options.tracks);
        plotter.indexing.canAsk = true;
        for (const auto &files : {bamsToAsk, tracksToAsk}) for (const auto &path : files) plotter.askForIndex(path, true, true);
        // --wait: an empty window that waits for a server or another program to drive it
        const bool waitForInput = program.get<bool>("--wait");
        plotter.startupHints = !waitForInput;
        bool chooseGenome = !waitForInput && plotter.reference.empty() && !options.useSession && !program.is_used("--images") && options.bundle.empty();
        if (!options.bundle.empty()) options.extra_commands.insert(options.extra_commands.begin(), "load \"" + options.bundle + "\"");
#ifdef __EMSCRIPTEN__
        g_wasm_plot = &plotter;
        previousSession.clear();
        // A page link that names its genome (?genome=hg38) loads it right after startup
        if (chooseGenome && EM_ASM_INT({ return new URLSearchParams(location.search).has('genome') ? 1 : 0; })) chooseGenome = false;
#endif
        // Started without a reference: it is chosen in the window
        if (chooseGenome) {
            std::error_code ec;
            if (!std::filesystem::is_regular_file(previousSession, ec)) previousSession.clear();
            Menu::openGenomeSelector(previousSession);
        }

        if (options.showBanner) {
            print_gw_banner();
        }

        for (auto &s: options.filters) {
            plotter.addFilter(s);
        }

        if (program.is_used("--ideogram")) {
            plotter.addIdeogram(program.get("--ideogram"));
        } else if (!iopts.genome_tag.empty() && plotter.ideogram_path.empty()) {
            plotter.loadIdeogramTag();
        } else if (plotter.ideogram.empty()) {
            const std::string assembly = plotter.matchIdeogramToReference();
            if (!assembly.empty()) plotter.loadIdeogramForAssembly(assembly);
        }

        // initialize graphics window
        {
            // Without --scale, the 'ui_scale' setting decides
            float uiScale = program.is_used("--scale") ? program.get<float>("--scale") : 0;
            if (program.is_used("--scale") && !(uiScale >= 0.5f && uiScale <= 4.0f)) {
                std::cerr << "Warning: --scale must be between 0.5 and 4, ignoring it\n";
                uiScale = 0;
            }
            plotter.uiScale = uiScale;
        }
        plotter.init(iopts.dimensions.x, iopts.dimensions.y);
        int fb_height, fb_width;
        glfwGetFramebufferSize(plotter.window, &fb_width, &fb_height);
#ifdef __EMSCRIPTEN__
        // The canvas may not be sized yet at init time; fall back to the
        // logical window dimensions requested via --dimensions / defaults.
        if (fb_width == 0 || fb_height == 0) {
            fb_width  = (int)iopts.dimensions.x;
            fb_height = (int)iopts.dimensions.y;
        }
#endif

        plotter.setGlfwFrameBufferSize();

        // sk_sp<const GrGLInterface> interface = GrGLMakeNativeInterface();
        // if (!interface) {
        //     interface = GrGLMakeAssembledInterface(
        //             nullptr,
        //             [](void*, const char* name) -> GrGLFuncPtr {
        //                 return (GrGLFuncPtr)glfwGetProcAddress(name);
        //             }
        //     );
        // }
        // if (!interface) {
        //     std::cerr << "Error: could not create OpenGL interface\n";
        //     std::exit(-1);
        // }

        // Detect what context was actually created.
        // In WebGL, GL_VERSION may return "WebGL 2.0" without "OpenGL ES", so
        // always use the ES path in WASM — WebGL is inherently OpenGL ES-based.
#ifdef __EMSCRIPTEN__
        bool usingGLES = true;
#else
        const char* glVersionStr = (const char*)glGetString(GL_VERSION);
        bool usingGLES = (glVersionStr && strstr(glVersionStr, "OpenGL ES") != nullptr);
        if (plotter.debug_gw) {
            std::cerr << "GL version string: " << (glVersionStr ? glVersionStr : "null") << std::endl;
            std::cerr << "Using GLES: " << usingGLES << std::endl;
        }
#endif

        sk_sp<const GrGLInterface> interface;

        if (usingGLES) {
            // ES path (EGL on Linux / WebGL in WASM)
#ifdef __EMSCRIPTEN__
            // In Emscripten, GL symbols are statically linked — glfwGetProcAddress returns
            // NULL for them.  GrGLMakeNativeInterface() uses Skia's built-in symbol table
            // which works correctly for WebGL2 (same approach as CanvasKit).
            interface = GrGLMakeNativeInterface();
#else
            interface = GrGLMakeAssembledGLESInterface(
                nullptr,
                [](void*, const char* name) -> GrGLFuncPtr {
                    return (GrGLFuncPtr)glfwGetProcAddress(name);
                }
            );
#endif
            if (plotter.debug_gw) { std::cerr << "Created GLES interface\n"; }
        } else {
            // Desktop GL path (GLX on Linux, native on macOS)
            interface = GrGLMakeNativeInterface();
            if (!interface) {
                interface = GrGLMakeAssembledInterface(
                    nullptr,
                    [](void*, const char* name) -> GrGLFuncPtr {
                        return (GrGLFuncPtr)glfwGetProcAddress(name);
                    }
                );
            }
            if (plotter.debug_gw) { std::cerr << "Created desktop GL interface\n"; }
        }

        if (!interface) {
            std::cerr << "Error: could not create OpenGL interface\n";
            std::exit(-1);
        }

#if !defined(OLD_SKIA) || OLD_SKIA == 0
        if (!interface || !interface->validate()) {
            std::cerr << "Error: skia GrGLInterface was not valid" << std::endl;
            if (!interface) {
                std::cerr << "    GrGLMakeNativeInterface() returned nullptr" << std::endl;
                std::cerr << "    GrGLInterface probably missing some GL functions" << std::endl;
            } else {
                std::cerr << "    fStandard was " << interface->fStandard << std::endl;
            }
            std::cerr << "GL error code: " << glGetError() << std::endl;
            std::exit(-1);
        }

        sContext = GrDirectContexts::MakeGL(interface).release();
        if (!sContext) {
            std::cerr << "Error: could not create skia context using MakeGL\n";
            std::exit(-1);
        }

        GrGLFramebufferInfo framebufferInfo;
        framebufferInfo.fFBOID = 0;

        constexpr int fbFormats[3] = {GL_RGBA8, GL_RGB8, GL_RGBA4};
        constexpr SkColorType colorTypes[3] = {kRGBA_8888_SkColorType, kRGB_888x_SkColorType, kARGB_4444_SkColorType};
        int valid = false;
        for (int i=0; i < 3; ++i) {

            framebufferInfo.fFormat = fbFormats[i];

            auto backendRenderTarget = GrBackendRenderTargets::MakeGL(
                    fb_width,
                    fb_height,
                    0,        // sampleCnt
                    0,        // stencilBits
                    framebufferInfo
            );

            if (!backendRenderTarget.isValid()) {
                std::cerr << "ERROR: backendRenderTarget was invalid" << std::endl;
                glfwTerminate();
                std::exit(-1);
            }

            // Now create the surface
            SkSurfaceProps props(0, kUnknown_SkPixelGeometry);
            sSurface = SkSurfaces::WrapBackendRenderTarget(
                    sContext,
                    backendRenderTarget,
                    kBottomLeft_GrSurfaceOrigin,
                    colorTypes[i],
                    nullptr,
                    &props
            ).release();

            if (!sSurface) {
                std::stringstream sstream;
                sstream << std::hex << fbFormats[i];
                std::string result = sstream.str();
                std::cerr << "ERROR: sSurface could not be initialized (nullptr). The frame buffer format was 0x" << result << std::endl;
                continue;
            }
            valid = true;
            break;
        }
        if (!valid) {
            std::cerr << "ERROR: could not create a valid frame buffer\n";
            std::exit(-1);
        }

        // In WASM, init() updates plotter.opts.dimensions to the browser viewport;
        // use plotter.opts.dimensions so the raster surface matches what was created.
        auto imageInfo = SkImageInfo::MakeN32Premul(
                (int)(plotter.opts.dimensions.x * plotter.displayScale),
                (int)(plotter.opts.dimensions.y * plotter.displayScale));
        sk_sp<SkSurface> rasterSurface = SkSurfaces::Raster(imageInfo);
        if (!rasterSurface) {
            std::cerr << "ERROR: could not create raster surface\n";
            std::exit(-1);
        }
#else
        sContext = GrDirectContext::MakeGL(interface).release();
        if (!sContext) {
            std::cerr << "Error: could not create skia-m93 context using MakeGL\n";
            std::exit(-1);
        }

        GrGLFramebufferInfo framebufferInfo;
        framebufferInfo.fFBOID = 0;

        constexpr int fbFormats[2] = {GL_RGBA8, GL_RGB8};  // GL_SRGB8_ALPHA8
        constexpr SkColorType colorTypes[2] = {kRGBA_8888_SkColorType, kRGB_888x_SkColorType};
        int valid = false;
        for (int i=0; i < 2; ++i) {
            framebufferInfo.fFormat = fbFormats[i];  // GL_SRGB8_ALPHA8; //
            GrBackendRenderTarget backendRenderTarget(fb_width, fb_height, 0, 0, framebufferInfo);
            if (!backendRenderTarget.isValid()) {
                std::cerr << "ERROR: backendRenderTarget was invalid" << std::endl;
                glfwTerminate();
                std::exit(-1);
            }
            sSurface = SkSurface::MakeFromBackendRenderTarget(sContext,
                                                              backendRenderTarget,
                                                              kBottomLeft_GrSurfaceOrigin,
                                                              colorTypes[i], //kRGBA_8888_SkColorType,
                                                              nullptr,
                                                              nullptr).release();
            if (!sSurface) {
                std::stringstream sstream;
                sstream << std::hex << fbFormats[i];
                std::string result = sstream.str();
                std::cerr << "ERROR: sSurface could not be initialized (nullptr). The frame buffer format was 0x" << result << std::endl;
                continue;
            }
            valid = true;
            break;
        }
        if (!valid) {
            std::cerr << "ERROR: could not create a valid frame buffer\n";
            std::exit(-1);
        }
        sk_sp<SkSurface> rasterSurface = SkSurface::MakeRasterN32Premul(
                (int)(plotter.opts.dimensions.x * plotter.displayScale),
                (int)(plotter.opts.dimensions.y * plotter.displayScale));
        if (!rasterSurface) {
            std::cerr << "ERROR: could not create raster surface\n";
            std::exit(-1);
        }
#endif

        plotter.rasterCanvas = rasterSurface->getCanvas();
        plotter.rasterSurfacePtr = &rasterSurface;

        // Dear ImGui setup - must run after GL context is current and GW GLFW callbacks are installed.
        // install_callbacks=true chains ImGui's handlers in front of the existing GW callbacks.
        IMGUI_CHECKVERSION();
        ImGui::CreateContext();
        ImGui::GetIO().IniFilename = nullptr;  // disable imgui.ini
        // Over 'ssh -X/-Y' every frame crosses the network; a blinking text cursor would keep
        // redrawing the window while a text box has focus
        if (plotter.remoteDisplay) ImGui::GetIO().ConfigInputTextCursorBlink = false;
        // TAB is a GW hotkey (TILED/SINGLE toggle). Stop ImGui from stealing it for nav.
        ImGui::GetCurrentContext()->ConfigNavEnableTabbing = false;
        Themes::applyImGuiTheme(plotter.opts.theme);
        // Aileron, the font GW uses for Skia rendering, in regular and bold
        Themes::UI::loadFonts(14.0f);
        {
            // Load a scalable vector monospace font for the reference-sequence
            // popup so every DNA base has exactly the same width.  ProggyForever
            // is ImGui's embedded vector alternative to the pixelated ProggyClean.
            ImFontConfig cfg;
            cfg.SizePixels = 14.0f;
            plotter.monoFont = ImGui::GetIO().Fonts->AddFontDefaultVector(&cfg);
        }
        // WebGL2 requires GLSL ES 3.00; desktop GL 3.2+ uses GLSL 1.50.
#ifdef __EMSCRIPTEN__
        const char* glsl_version = "#version 300 es";
#else
        const char* glsl_version = usingGLES ? "#version 100" : "#version 150";
#endif
        ImGui_ImplGlfw_InitForOpenGL(plotter.window, true);
        ImGui_ImplOpenGL3_Init(glsl_version);

        if (!program.is_used("--variants") && !program.is_used("--images")) {
            int res = plotter.startUI(sContext, sSurface,
                                      program.get<int>("--delay"),
                                      options.extra_commands);  // plot regions
            if (res < 0) {
                std::cerr << "ERROR: Plot to screen returned " << res << std::endl;
                std::exit(-1);
            }
        } else if (program.is_used("--variants")) {  // plot variants as tiled images

            std::vector<std::string> labels = Utils::split_keep_empty_str(iopts.labels, ',');
            plotter.setLabelChoices(labels);
            std::string img;
            if (program.is_used("--in-labels")) {
                Utils::openLabels(program.get<std::string>("--in-labels"), img, plotter.inputLabels, labels, plotter.seenLabels);
                plotter.labelFilesRead.push_back(program.get<std::string>("--in-labels"));
            }
            if (program.is_used("--out-labels")) {
                plotter.setOutLabelFile(program.get<std::string>("--out-labels"));
            }
            auto variant_paths = program.get<std::vector<std::string>>("--variants");
            for (auto &v : variant_paths) {
                bool cacheStdin = (v == "-");
                if (plotter.askForIndex(v, false, false)) {
                    plotter.indexing.resumeLabels = program.is_used("--resume");
                    continue;
                }
                plotter.addVariantTrack(v, iopts.start_index, cacheStdin, false);
            }
            // The Variants table, and the Circos plot under it, start docked whatever 'dock_windows' says
            plotter.labelTableDocked = plotter.circosDocked = true;
            if (program.is_used("--resume")) plotter.resumeLabelling();
            // Variant files open on their first variant in the alignment view; Tab shows the tiles
            if (!plotter.showVariantFileInAlignmentView() && !plotter.variantTracks.empty()) {
                plotter.mode = Manager::Show::TILED;
            }

            int res = plotter.startUI(sContext, sSurface,
                                      program.get<int>("--delay"),
                                      options.extra_commands);
            if (res < 0) {
                std::cerr << "ERROR: Plot to screen returned " << res << std::endl;
                std::exit(-1);
            }
        } else if (program.is_used("--images")) {

            auto img = program.get<std::string>("-i");
            if (img == ".") {
                img += "/";
            }
            std::vector<std::string> labels = Utils::split_keep_empty_str(iopts.labels, ',');
            plotter.setLabelChoices(labels);

            if (program.is_used("--in-labels")) {
                Utils::openLabels(program.get<std::string>("--in-labels"), img, plotter.inputLabels, labels, plotter.seenLabels);
                plotter.labelFilesRead.push_back(program.get<std::string>("--in-labels"));
            }
            if (program.is_used("--out-labels")) {
                plotter.setOutLabelFile(program.get<std::string>("--out-labels"));
            }
            plotter.addVariantTrack(img, iopts.start_index, false, true);
            if (plotter.variantTracks.back().image_glob.size() == 1) {
                plotter.opts.number.x = 1; plotter.opts.number.y = 1;
            }

            plotter.mode = Manager::Show::TILED;

            int res = plotter.startUI(sContext, sSurface,
                                      program.get<int>("--delay"),
                                      options.extra_commands);
            if (res < 0) {
                std::cerr << "ERROR: Plot to screen returned " << res << std::endl;
                std::exit(-1);
            }
        }

#ifndef __EMSCRIPTEN__
        Share::stop(true);
#endif
        Menu::clearThemePreview();
        Menu::clearGenomeLogo();
        Menu::clearZoomIcons();
        ImGui_ImplOpenGL3_Shutdown();
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();

    // save plot to file. If no regions are
    // provided, but if --outdir is present then the whole genome is plotted using raster backend
    } else {

        if (!program.is_used("--variants") && !program.is_used("--images")) {

            if (program.is_used("--file") && program.is_used("--outdir")) {
                std::cerr << "Error: provide --file or --outdir, not both\n";
                std::exit(-1);
            }
            std::filesystem::path fname;
            std::filesystem::path out_path;
            std::string format_str = ".png";
            if (program.is_used("--file")) {
                fname = program.get<std::string>("--file");
                format_str = fname.extension().generic_string();
                std::transform(format_str.begin(), format_str.end(), format_str.begin(), [](unsigned char c) { return (char)std::tolower(c); });
                if (format_str.empty() && program.is_used("--fmt")) format_str = "." + program.get<std::string>("--fmt");
                if (format_str != ".png" && format_str != ".pdf" && format_str != ".svg") {
                    std::cerr << "Error: --file must end in .png, .pdf or .svg, or be used with --fmt: " << fname.string() << "\n";
                    return EXIT_FAILURE;
                }
            } else if (program.is_used("--fmt") && program.get<std::string>("--fmt") != "png") {
                format_str = "." + program.get<std::string>("--fmt");
            }
            const bool toTerminal = !program.is_used("--file") && options.outdir.empty() && isatty(fileno(stdout));
            if (toTerminal && format_str == ".png" && options.extra_commands.empty() && (!options.regions.empty() || !options.bundle.empty())) {
                std::cerr << Manager::NO_IMAGE;
                return EXIT_FAILURE;
            }
            // The image is written to standard output: anything GW prints there goes to stderr instead
            if (format_str == ".png" && !program.is_used("--file") && options.outdir.empty()) std::cout.rdbuf(std::cerr.rdbuf());

            Manager::GwPlot plotter = Manager::GwPlot(options.genome, options.bamPaths, iopts, options.regions, options.tracks);
            if (!openBundle(plotter)) return EXIT_FAILURE;
            if (!options.bundle.empty()) options.regions = plotter.regions;

            for (auto &s: options.filters) {
                plotter.addFilter(s);
            }
            if (program.is_used("--ideogram")) {
                plotter.addIdeogram(program.get("--ideogram"));
            }

            plotter.opts.theme.setAlphas();

#ifndef __EMSCRIPTEN__
            if (format_str != ".png") {
                if (options.regions.empty()) {
                    std::cerr << "Error: please provide a --region\n";
                    std::exit(-1);
                }

                if (fname.empty()) {
                    fname = options.regions[0].chrom + "_" + std::to_string(options.regions[0].start) + "_" +
                            std::to_string(options.regions[0].end) + format_str;

                }
                out_path = options.outdir / fname;

#if defined(_WIN32) || defined(_WIN64)
                const wchar_t* outp = out_path.c_str();
                std::wstring pw(outp);
                std::string outp_str(pw.begin(), pw.end());
                SkFILEWStream out(outp_str.c_str());
#else
                SkFILEWStream out(out_path.c_str());
#endif
                SkDynamicMemoryWStream buffer;

                if (!out.isValid()) {
                    std::cerr << "Error: could not open output stream: " << out_path << std::endl;
                    std::exit(-1);
                }

                if (format_str == ".pdf") {
                    auto pdfDocument = PdfExport::makeDocument(&buffer);
                    if (!pdfDocument) {
                        std::cerr << "Error: could not create PDF document\n";
                        std::exit(-1);
                    }
                    SkCanvas *canvas = pdfDocument->beginPage(iopts.dimensions.x, iopts.dimensions.y);
                    Manager::drawImageCommands(plotter, canvas, options.extra_commands);

                    pdfDocument->close();
                    if (!buffer.writeToStream(&out)) {
                        std::cerr << "Error: could not write " << out_path.string() << "\n";
                        ++failures;
                    }
                } else {

                    plotter.setImageSize(iopts.dimensions.x, iopts.dimensions.y);
                    SkPictureRecorder recorder;
                    SkCanvas* canvas = recorder.beginRecording(SkRect::MakeWH(iopts.dimensions.x, iopts.dimensions.y));
                    Manager::drawImageCommands(plotter, canvas, options.extra_commands);

                    sk_sp<SkPicture> picture = recorder.finishRecordingAsPicture();
                    std::unique_ptr<SkCanvas> svgCanvas = SkSVGCanvas::Make(SkRect::MakeWH(iopts.dimensions.x, iopts.dimensions.y), &out);
                    if (svgCanvas) {
                        picture->playback(svgCanvas.get());
                    };
                }
                failures += plotter.commandErrors;

            } else {
#else
            if (true) {  // EMSCRIPTEN: only PNG output path is compiled
#endif
                // Plot a png image, either of target region or whole chromosome
                sk_sp<SkImage> img;
                if (!plotter.regions.empty()) {  // plot target regions

#if !defined(OLD_SKIA) || OLD_SKIA == 0
                    auto imageInfo = SkImageInfo::MakeN32Premul(
                            iopts.dimensions.x * plotter.monitorScale,
                            iopts.dimensions.y * plotter.monitorScale);
                    sk_sp<SkSurface> rasterSurface = SkSurfaces::Raster(imageInfo);
                    if (!rasterSurface) {
                        std::cerr << "ERROR: could not create raster surface\n";
                        std::exit(-1);
                    }
#else
                    sk_sp<SkSurface> rasterSurface = SkSurface::MakeRasterN32Premul(iopts.dimensions.x,
                                                                                    iopts.dimensions.y);
#endif
                    SkCanvas *canvas = rasterSurface->getCanvas();
                    Manager::drawImageCommands(plotter, canvas, options.extra_commands);

                    img = rasterSurface->makeImageSnapshot();

                    if (options.outdir.empty()) {
                        std::string fpath;
                        if (program.is_used("--file")) {
                            fpath = program.get<std::string>("--file");
                            if (!Manager::imagePngToFile(img, fpath)) ++failures;
                        } else {
                            if (!Manager::imagePngToStdOut(img)) ++failures;
                        }
                    } else {
                        std::filesystem::path fname = Utils::makeFilenameFromRegions(options.regions);
                        std::filesystem::path out_path = options.outdir / fname;
                        if (!Manager::imageToPng(img, out_path)) ++failures;
                    }
                    failures += plotter.commandErrors;
                    return failures ? EXIT_FAILURE : EXIT_SUCCESS;

                } else {  // chromosome plot

                    if (program.is_used("--file")) {
                        std::cerr << "Error: --file option not supported without --region";
                        return -1;
                    }
                    if (iopts.link_op != 0) {
                        std::cerr << "Error: Only --link none is supported for chromosome plots";
                        return -1;
                    }
                    std::cerr << "Plotting chromosomes\n";
                    if (toTerminal) std::cerr << "The images go in this folder. To look at the files in a web browser instead, use --serve-network\n";

                    // Each thread draws whole chromosomes, so its own reading needs only the one
                    const int nThreads = iopts.threads;
                    iopts.threads = 1;
                    std::vector<Manager::GwPlot *> managers;
                    auto addManager = [&]() {
                        auto *m = new Manager::GwPlot(options.genome, options.bamPaths, iopts, options.regions, options.tracks);
                        m->opts.theme.setAlphas();
                        m->setImageSize(iopts.dimensions.x, iopts.dimensions.y);
                        m->gap = 0;
                        m->drawLocation = false;
                        m->regions.resize(1);

                        for (auto &s: options.filters) {
                            m->addFilter(s);
                        }
                        if (program.is_used("--ideogram")) {
                            m->addIdeogram(program.get("--ideogram"));
                        }
                        managers.push_back(m);
                    };
                    addManager();
                    if (!managers[0]->fai) {
                        std::cerr << "Error: chromosome plots need a reference genome\n";
                        return -1;
                    }

                    std::vector<Utils::Region> chroms;
                    int min_chrom_size = program.get<int>("--min-chrom-size");
                    for (int i = 0; i < faidx_nseq(managers[0]->fai); ++i) {
                        const char *chrom = faidx_iseq(managers[0]->fai, i);
                        int seq_len = faidx_seq_len(managers[0]->fai, chrom);
                        if (seq_len < min_chrom_size) {
                            continue;
                        }
                        Utils::Region N;
                        N.chrom = chrom;
                        N.start = 1;
                        N.end = seq_len;
                        chroms.push_back(N);
                    }
                    if (chroms.empty()) {
                        std::cerr << "Error: no chromosome is " << min_chrom_size << " bp or longer, see --min-chrom-size\n";
                        return -1;
                    }
                    std::vector<std::vector<Utils::Region> > jobs((size_t)std::min(nThreads, (int)chroms.size()));
                    for (size_t i = 0; i < chroms.size(); ++i) jobs[i % jobs.size()].push_back(chroms[i]);
                    while (managers.size() < jobs.size()) addManager();

                    int ts = (int) jobs.size();
                    BS::thread_pool pool(ts);
                    int block = 0;
                    pool.parallelize_loop(0, jobs.size(),
                                          [&](const int a, const int b) {
                                              mtx.lock();
                                              int this_block = block;
                                              block += 1;
                                              mtx.unlock();
                                              Manager::GwPlot *plt = managers[this_block];
                                              plt->makeRasterSurface();
                                              std::vector<Utils::Region> &all_regions = jobs[this_block];

                                              for (auto &rgn: all_regions) {
                                                  plt->clearCollections();
                                                  plt->regions[0].refSeq = nullptr;
                                                  plt->regions[0].chrom = rgn.chrom;
                                                  plt->regions[0].start = rgn.start;
                                                  plt->regions[0].end = rgn.end;
                                                  if (!options.extra_commands.empty()) {
                                                      for (const auto& command: options.extra_commands) {
                                                          plt->inputText = command;
                                                          plt->commandProcessed();
                                                      }
                                                  }
                                                  if (plt->bam_fit.empty()) plt->runDrawNoBuffer();
                                                  else plt->runDraw();  // fitting needs buffered reads

                                                  sk_sp<SkImage> img(plt->rasterSurface->makeImageSnapshot());
                                                  std::filesystem::path fname = "GW~" + plt->regions[0].chrom + "~" +
                                                                   std::to_string(plt->regions[0].start) + "~" +
                                                                   std::to_string(plt->regions[0].end) + "~.png";
                                                  std::filesystem::path out_path = options.outdir / fname;
                                                  if (!Manager::imageToPng(img, out_path)) {
                                                      std::lock_guard<std::mutex> lock(mtx);
                                                      ++failures;
                                                  }
                                              }
                                          })
                            .wait();

                    for (auto &itm: managers) {
                        failures += itm->commandErrors;
                        delete (itm);
                    }
                }
            }
        // Save images of all variants to a folder .png format
        } else if (program.is_used("--variants")) {
            if (options.outdir.empty()) {
                std::cerr << "Error: please provide an output directory using --outdir, or --serve-network to look at the variants in a web browser\n";
                std::exit(-1);
            }
            auto variant_paths = program.get<std::vector<std::string>>("--variants");
            if (variant_paths.size() >1) {
                std::cerr << "Error: only a single --variant file can be used with these options\n";
                std::exit(-1);
            }

            std::string &v = variant_paths[0];

            const bool isVcf = Utils::endsWith(v, ".vcf") || Utils::endsWith(v, ".vcf.gz") || Utils::endsWith(v, ".vcf.bgz") || Utils::endsWith(v, ".bcf");
            const bool isBed = Utils::endsWith(v, ".bed") || Utils::endsWith(v, ".bed.gz");
            if (!isVcf && !isBed) {
                std::cerr << "Error: images can be made from .vcf, .vcf.gz, .bcf, .bed and .bed.gz files, not " << v << "\n";
                return -1;
            }
            {
                if (program.is_used("--fmt") && program.get<std::string>("--fmt") != "png") {
                    std::cerr << "Error: only --fmt png is supported with -v\n";
                    return -1;
                }
                iopts.theme.setAlphas();
                auto vcf = HGW::VCFfile();
                vcf.cacheStdin = false;
                vcf.label_to_parse = iopts.parse_label.c_str();
                vcf.filters = iopts.vcf_filters;

                std::filesystem::path dir(options.outdir);

                bool writeLabel;
                std::ofstream fLabels;
                if (!iopts.parse_label.empty()) {
                    writeLabel = true;
                    std::filesystem::path file ("gw.parsed_labels.tsv");
                    std::filesystem::path full_path = dir / file;
                    std::string outname = full_path.string();
                    fLabels.open(full_path);
                    fLabels << Utils::LABEL_FILE_HEADER;
                } else {
                    writeLabel = false;
                }

                std::vector<Manager::VariantJob> jobs;
                std::vector<std::string> empty_labels;
                std::string dateStr;

                std::string fileName;
                std::string empty_comment;
                std::filesystem::path fsp(v);
#if defined(_WIN32) || defined(_WIN64)
                std::wstring ws = fsp.filename().wstring();  // keep the path temporary's buffer alive
                std::string p(ws.begin(), ws.end());
                fileName = p;
#else
                fileName = fsp.filename();
#endif
                if (isBed) {
                    HGW::GwTrack bed;
                    bed.open(v, false);
                    bed.fetch(nullptr);  // the whole file
                    while (true) {
                        bed.next();
                        if (bed.done) break;
                        Manager::VariantJob job;
                        job.chrom = job.chrom2 = bed.chrom;
                        job.start = bed.start;
                        job.stop = bed.stop;
                        job.varType = "BED";
                        job.rid = bed.rid;
                        jobs.push_back(job);
                    }
                } else {
                    vcf.open(v);
                }
                while (!isBed) {
                    vcf.next();
                    if (vcf.done) {
                        break;
                    }
                    Manager::VariantJob job;
                    job.chrom = vcf.chrom;
                    job.chrom2 = vcf.chrom2;
                    job.start = vcf.start;
                    job.stop = vcf.stop;
                    job.varType = vcf.vartype;
                    job.rid = vcf.rid;
                    jobs.push_back(job);
                    if (writeLabel) {
                        Utils::Label l = Utils::makeLabel(vcf.chrom, vcf.start, vcf.label, empty_labels, vcf.rid, vcf.vartype, "", false, false, empty_comment);
                        l.alleles = vcf.alleles;
                        Utils::labelToFile(fLabels, l, dateStr, fileName);
                    }
                }
                // shuffling might help distribute high cov regions between jobs
                // std::shuffle(std::begin(jobs), std::end(jobs), std::random_device());
                if (jobs.empty()) {
                    std::cerr << "Warning: no records in " << v << "\n";
                    return 0;
                }
                // Each thread draws whole images, so its own reading needs only the one
                int ts = std::min(iopts.threads, (int)jobs.size());
                iopts.threads = 1;
                std::vector<Manager::GwPlot *> managers;
                managers.reserve(ts);
                for (int i = 0; i < ts; ++i) {
                    auto *m = new Manager::GwPlot(options.genome, options.bamPaths, iopts, options.regions, options.tracks);
                    m->opts.theme.setAlphas();
                    m->setImageSize(iopts.dimensions.x, iopts.dimensions.y);
                    m->makeRasterSurface();
                    for (auto &s: options.filters) {
                        m->addFilter(s);
                    }
                    if (program.is_used("--ideogram")) {
                        m->addIdeogram(program.get("--ideogram"));
                    }
                    managers.push_back(m);
                }
                BS::thread_pool pool(ts);
                int block = 0;
                pool.parallelize_loop(0, jobs.size(),
                                      [&](const int a, const int b) {
                                            mtx.lock();
                                            int this_block = block;
                                            block += 1;
                                            mtx.unlock();
                                            Manager::GwPlot *plt = managers[this_block];

//                                            sk_sp<SkSurface> rasterSurface = SkSurface::MakeRasterN32Premul(iopts.dimensions.x, iopts.dimensions.y);
//                                            SkCanvas *canvas = rasterSurface->getCanvas();
                                            for (int i = a; i < b; ++i) {
                                                Manager::VariantJob job = jobs[i];
                                                plt->setVariantSite(job.chrom, job.start, job.chrom2, job.stop);

                                                bool stream_reads = iopts.link_op == 0;
                                                if (!options.extra_commands.empty()) {
                                                    plt->regionSelection = 0;
                                                    for (const auto& command: options.extra_commands) {
                                                        plt->inputText = command;
                                                        plt->commandProcessed();
                                                        if (std::any_of(plt->regions.begin(), plt->regions.end(), [](const Utils::Region& r) { return r.sortOption != 0; })) {
                                                            stream_reads = false;
                                                        }
                                                    }
                                                }
                                                if (!plt->bam_fit.empty()) stream_reads = false;  // fitting needs buffered reads
                                                if (stream_reads) {
                                                    plt->runDrawNoBuffer();
                                                } else {
                                                    plt->runDraw();
                                                }
                                                sk_sp<SkImage> img(plt->rasterSurface->makeImageSnapshot());
                                                std::filesystem::path fname = job.varType + "~" + job.chrom + "~" + std::to_string(job.start) + "~" + job.chrom2 + "~" + std::to_string(job.stop) + "~" + fileNameSafe(job.rid) + ".png";
                                                std::filesystem::path full_path = options.outdir / fname;
                                                if (!Manager::imageToPng(img, full_path)) {
                                                    std::lock_guard<std::mutex> lock(mtx);
                                                    ++failures;
                                                }
                                          }
                                      })
                        .wait();

                fLabels.close();

                for (auto &itm : managers) {
                    failures += itm->commandErrors;
                    delete(itm);
                }
            }

        }
    }
    if (!iopts.no_show) {
        std::cout << "\nGw finished\n";
    }
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
} catch (const std::runtime_error& error) {
    // Some bundled Skia builds contain private std::exception RTTI. Catch the
    // input-error families explicitly so their diagnostics survive that boundary.
    return reportFailure(error);
} catch (const std::logic_error& error) {
    return reportFailure(error);
} catch (const std::exception& error) {
    return reportFailure(error);
} catch (...) {
    std::cerr << "Error: unexpected failure\n";
    return EXIT_FAILURE;
}
