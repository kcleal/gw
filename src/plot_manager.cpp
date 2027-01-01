#include "include/core/SkPathBuilder.h"
#include "online/online_files.h"
#include "online/downloads.h"
#include "bundle.h"

#include <algorithm>
#include <iomanip>
#include <array>
#include <chrono>
#include <cstdlib>
#include <fcntl.h>
#include <filesystem>
#include <mutex>
#include <string>
#include <cstdio>
#include <unistd.h>
#include <vector>
#ifdef __EMSCRIPTEN__
#include <deque>
#endif
#ifndef __EMSCRIPTEN__
#include <glad.h>
#endif

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#include <emscripten/html5.h>
#include <GLES3/gl3.h>
#endif

#include "htslib/faidx.h"
#include "htslib/hts.h"
#include "htslib/sam.h"

#include <GLFW/glfw3.h>
#define SK_GL
#include "include/core/SkCanvas.h"
#include "include/core/SkSurface.h"
#include "include/encode/SkPngEncoder.h"
#include "include/encode/SkJpegEncoder.h"
#include "include/encode/SkWebpEncoder.h"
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

#include "ankerl_unordered_dense.h"
#include "drawing.h"
#include "utils.h"
#include "imgui.h"
#include "imgui_internal.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include "plot_manager.h"
#ifdef __EMSCRIPTEN__
#include "plot_commands.h"
#endif
#include "menu.h"
#include "help.h"
#include "system_font.h"
#include "menu_components/imgui/imgui_pangenome.h"
#include "segments.h"
#include "share.h"
#include "termcolor.h"
#include "term_out.h"
#include "themes.h"
#include "ui_style.h"
#include "window_icon.h"



using namespace std::literals;

namespace Manager {

#ifdef __EMSCRIPTEN__
    // DOM callbacks must never start genomic I/O: another input event can arrive
    // while a previous File read is suspended. Drain these on the RAF stack.
    struct WasmInputEvent {
        GwPlot* plot;
        int type, a=0,b=0,c=0,d=0;
        double x=0,y=0;
    };
    static std::deque<WasmInputEvent> wasmInputEvents;

    // Sends GW's view (regions, files, names, mode) to the page and any embedding host. drawAgain: the
    // picture is not finished, as the next frame changes it
    static void publishBrowserState(GwPlot* p, bool drawAgain=false) {
        std::string browserRegions, browserFiles, browserNames, browserTracks;
        for(const auto& region:p->regions) browserRegions+=region.chrom+":"+std::to_string(region.start+1)+"-"+std::to_string(region.end)+"\n";
        for(const auto& path:p->bam_paths) browserFiles+=path+"\n";
        for(int i=0;i<(int)p->bam_paths.size();++i) browserNames+=p->bamLabel(i)+"\n";
        for(const auto& trk:p->tracks) browserTracks+=(trk.name.empty()?std::filesystem::path(trk.path).filename().string():trk.name)+"\n";
        std::string browserTiles;
        for(const auto& vt:p->variantTracks) browserTiles+=vt.fileName+"\n";
        EM_ASM({
            var lines=function(ptr){return UTF8ToString(ptr).split(String.fromCharCode(10)).filter(Boolean);};
            if(Module.gwPublishState)Module.gwPublishState({shared:{theme:UTF8ToString($0),regions:lines($1),alignments:lines($2),alignment_names:lines($3),tracks:lines($4),tiled:lines($5),mode:$6?'tiled':'single'}},!!$7);
        },p->opts.theme_str.c_str(),browserRegions.c_str(),browserFiles.c_str(),browserNames.c_str(),browserTracks.c_str(),browserTiles.c_str(),p->mode==Manager::Show::TILED,drawAgain);
    }

    static void queueWasmInput(WasmInputEvent event) {
        if(event.type==3 && !wasmInputEvents.empty() && wasmInputEvents.back().type==3 && wasmInputEvents.back().plot==event.plot)
            wasmInputEvents.back()=event;
        else wasmInputEvents.push_back(event);
    }
    // Whether ImGui would take a click at (x, y), judged from last frame's windows.
    static bool imguiOwnsPoint(double x, double y) {
        ImGuiContext& g = *ImGui::GetCurrentContext();
        if (!g.OpenPopupStack.empty()) return true;
        ImGuiWindow *hovered = nullptr, *underMoving = nullptr;
        ImGui::FindHoveredWindowEx(ImVec2((float)x, (float)y), false, &hovered, &underMoving);
        return hovered != nullptr;
    }
    // Set when the page turns a touch into a pinch: the next left release ends the
    // press without acting as a click.
    static bool pressCancelled = false;
    void GwPlot::cancelPointerPress() {
        pressCancelled = true;
        queueWasmInput({this,5});
    }
#endif

    // Whether an ImGui window is under the pointer at window coordinates (x, y), judged from last
    // frame's windows. WantCaptureMouse is last frame's too, so a pointer that moved onto a window
    // and scrolled before ImGui's next frame (one batch of events, or a page's next animation
    // frame in the browser) scrolled the view behind the window as well
    static bool imguiWindowUnderPointer(GwPlot* plot, double x, double y) {
        if (!ImGui::GetCurrentContext()) return false;
#ifndef __EMSCRIPTEN__
        // ImGui works in framebuffer / monitorScale units (see prepareImGui)
        int winW = 0, winH = 0;
        plot->windowSize(winW, winH);
        if (winW > 0 && plot->fb_width > 0 && plot->monitorScale > 0) {
            const double div = plot->monitorScale * (double)winW / (double)plot->fb_width;
            if (std::fabs(div - 1.0) > 1e-3) { x /= div; y /= div; }
        }
#else
        (void)plot;
#endif
        ImGuiWindow *hovered = nullptr, *underMoving = nullptr;
        ImGui::FindHoveredWindowEx(ImVec2((float)x, (float)y), false, &hovered, &underMoving);
        return hovered != nullptr;
    }

    std::mutex g_mutex;

    // A .2bit genome is replaced by an indexed FASTA converted from it once into the GW downloads
    // folder, so everything that reads the reference (including CRAM decoding) sees a FASTA
    bool resolveTwoBitReference(std::string &reference, const std::string &iniPath) {
        std::string lower = reference;
        std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return (char) std::tolower(c); });
        if (!Utils::endsWith(lower, ".2bit")) return true;
        const std::string dir = iniPath.empty() ? (std::filesystem::temp_directory_path() / "gw_downloads").string()
                                                : Online::downloadDirectory(iniPath);
        std::string err;
        const std::string fasta = HGW::twoBitAsFasta(reference, dir, err);
        if (fasta.empty()) {
            std::cerr << "Error: " << err << std::endl;
            return false;
        }
        reference = fasta;
        return true;
    }

#ifndef __EMSCRIPTEN__  // the browser build mounts remote references instead
    // Load a FASTA index, suppressing htslib's stderr chatter for remote URLs.
    static faidx_t* fai_load_quiet(const char* path) {
        bool isRemote = Utils::isRemote(path);
        int old_stderr = -1;
        if (isRemote) {
            fflush(stderr);
            old_stderr = dup(STDERR_FILENO);
            int dev_null = open("/dev/null", O_WRONLY);
            if (dev_null >= 0) {
                dup2(dev_null, STDERR_FILENO);
                close(dev_null);
            }
        }
        faidx_t* fai = fai_load(path);
        if (isRemote) {
            fflush(stderr);
            if (old_stderr >= 0) {
                dup2(old_stderr, STDERR_FILENO);
                close(old_stderr);
            }
        }
        return fai;
    }
#endif

    void HiddenWindow::init(int width, int height) {
        // Stop GLFW on macOS changing cwd to the executable dir, which breaks relative input paths
        glfwInitHint(GLFW_COCOA_CHDIR_RESOURCES, GLFW_FALSE);
        if (!glfwInit()) {
            std::cerr << "Error: could not initialize GLFW3" << std::endl;
            std::exit(-1);
        }
        glfwWindowHint(GLFW_STENCIL_BITS, 8);
        glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
        window = glfwCreateWindow(width, height, "GW", NULL, NULL);
        if (!window) {
            std::cerr << "Error: could not create back window with GLFW3" << std::endl;
            glfwTerminate();
            std::exit(-1);
        }
        glfwMakeContextCurrent(window);

    }

    EXPORT GwPlot::GwPlot(std::string reference, std::vector<std::string> &bampaths, Themes::IniOptions &opt,
                          std::vector<Utils::Region> &regions,
                          std::vector<std::string> &track_paths) {
        this->reference = reference;
        this->bam_paths = bampaths;
        this->regions = regions;
        this->opts = opt;
        setAllDocked(opts.dock_windows);
        pangenomeDocked = true;  // starts so whatever the setting, which is for the right-hand dock
        frameId = 0;
        redraw = true;
        processed = false;
        resizeTriggered = false;
        regionSelectionTriggered = false;
        drawLine = false;
        drawLocation = true;
        captureText = false;
        drawToBackWindow = false;
        textFromSettings = false;
        terminalOutput = true;
        monitorScale = 1;
        xPos_fb = 0;
        yPos_fb = 0;
        fonts = Themes::Fonts();
        fonts.setTypeface(opt.font_str, opt.font_size);
        if (!reference.empty()) {
#ifdef __EMSCRIPTEN__
            // For http/https URLs, mount as a virtual FS node before fai_load.
            std::string resolved = resolve_genome_path(reference);
            if (resolved.empty()) {
                std::cerr << "Warning: could not mount remote genome, starting without reference" << std::endl;
            } else {
                if (resolved != reference) {
                    std::cerr << "Remote genome mounted at " << resolved << std::endl;
                    reference = resolved;
                }
                fai = fai_load(reference.c_str());
                if (fai == nullptr) {
                    std::cerr << "Warning: fai_load failed for " << reference
                              << " — starting without reference genome" << std::endl;
                }
            }
#else
            if (resolveTwoBitReference(reference, opts.ini_path)) {
                this->reference = reference;  // the converted FASTA, for everything that reads the reference
                fai = fai_load_quiet(reference.c_str());
            }
            if (fai == nullptr) {
                std::cerr << "Error: reference genome could not be opened " << reference << std::endl;
                std::exit(-1);
            }
#endif
        }
        this->bam_paths.clear();
        for (auto &fn: bampaths) {
            if (!addBam(fn)) std::exit(EXIT_FAILURE);
        }

        if (!opts.genome_tag.empty() && !opts.ini_path.empty() && opts.myIni["tracks"].size() > 0 && (opts.myIni["tracks"].has(opts.genome_tag) || opts.myIni["tracks"].has(opts.genome_tag + "_ideogram"))) {
            std::vector<std::string> track_paths_temp = Utils::split(opts.myIni["tracks"][opts.genome_tag], ',');
            tracks.reserve(track_paths.size() + track_paths_temp.size());
            for (const auto &trk_item: track_paths_temp) {
                if (!Utils::isRemote(trk_item) && !Utils::is_file_exist(trk_item)) {
                    if (terminalOutput) {
                        std::cerr << "Warning: track file does not exists - " << trk_item << std::endl;
                    }
                } else {
                    tracks.emplace_back() = HGW::GwTrack();
                    tracks.back().genome_tag = opts.genome_tag;
                    tracks.back().track_label_parser_rules = opts.track_label_parser_rules;
                    tracks.back().open(trk_item, true);
                    tracks.back().variant_distance = &opts.variant_distance;
                    tracks.back().setPaint(tracks.back().isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
                }
            }
            if (opts.myIni["tracks"].has(opts.genome_tag + "_ideogram")) {
                ideogram_path = opts.genome_tag + "_ideogram";
                addIdeogram(opts.myIni["tracks"][ideogram_path]);
            }
        } else {
            tracks.reserve(track_paths.size());
        }
        for (const auto &tp: track_paths) {
            tracks.emplace_back() = HGW::GwTrack();
            tracks.back().track_label_parser_rules = opts.track_label_parser_rules;
            tracks.back().open(tp, true);
            tracks.back().variant_distance = &opts.variant_distance;
            tracks.back().setPaint(tracks.back().isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
        }
        samMaxY = 0;
        yScaling = 0;
        covY = totalCovY = totalTabixY = 0;
        captureText = shiftPress = ctrlPress = processText = tabBorderPress = mouseDragged = false;
        xDrag = xOri = yDrag = yOri = -1000000;
        lastX = lastY = -1;
        commandIndex = 0;
        regionSelection = 0;
        variantFileSelection = 0;
        commandToolTipIndex = -1;
        mode = Show::SINGLE;
        if (opts.threads > 1) {
            pool.reset(opts.threads);
        }
        triggerClose = false;
        window = nullptr;
        if (goToNamedRegions(this->regions)) regions = this->regions;  // the caller names files after them

    }

    GwPlot::~GwPlot() {
        if (indexing.canAsk) Notices::setWindow(nullptr);
        if (window != nullptr) {
            glfwDestroyWindow(window);
        }
        for (auto &bm: bams) {
            hts_close(bm);
        }
        for (auto &hd: headers) {
            bam_hdr_destroy(hd);
        }
        for (auto &idx: indexes) {
            hts_idx_destroy(idx);
        }
    }

    void ErrorCallback(int, const char *err_str) {
#ifdef __EMSCRIPTEN__
        // Filter out harmless per-frame WASM warnings that spam the console.
        if (err_str && (strstr(err_str, "glfwSwapBuffers") ||
                        strstr(err_str, "glfwSetDropCallback"))) {
            return;
        }
#endif
        std::cerr << "GLFW Error: " << err_str << std::endl;
    }

    int GwPlot::makeRasterSurface() {
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkImageInfo imageInfo = SkImageInfo::MakeN32Premul(opts.dimensions.x * displayScale,
                                                           opts.dimensions.y * displayScale);
        size_t rowBytes = imageInfo.minRowBytes();
        size_t size = imageInfo.computeByteSize(rowBytes);
        this->pixelMemory.resize(size);

        this->rasterSurface = SkSurfaces::WrapPixels(
                imageInfo,
                &pixelMemory[0],
                rowBytes);
#else
        SkImageInfo info = SkImageInfo::MakeN32Premul(opts.dimensions.x * displayScale,
                                                      opts.dimensions.y * displayScale);
        size_t rowBytes = info.minRowBytes();
        size_t size = info.computeByteSize(rowBytes);
        this->pixelMemory.resize(size);
        this->rasterSurface = SkSurface::MakeRasterDirect(
                info, &pixelMemory[0], rowBytes);
#endif
        rasterCanvas = rasterSurface->getCanvas();
        rasterSurfacePtr = &rasterSurface;
        if (pixelMemory.empty()) {
            std::cerr << "Error: pixelMemory empty, makeRasterSurface failed\n";
        }

        return pixelMemory.size();
    }

    void GwPlot::init(int width, int height) {

        this->fb_width = 0;
        this->fb_height = 0;

        int major_v = -1;
        int minor_v = -1;
        char *v_major = getenv("GLFW_CONTEXT_VERSION_MAJOR");
        if (v_major) {
            major_v = std::stoi(v_major);
        }
        char *v_minor = getenv("GLFW_CONTEXT_VERSION_MINOR");
        if (v_minor) {
            minor_v = std::stoi(v_minor);
        }

        char *val = getenv("GW_USE_GL");
        bool use_gl = (val != nullptr && *val != '0');
        val = getenv("GW_DEBUG");
        bool debug = (val != nullptr && *val != '0');
        this->debug_gw = debug;
        if (debug) {
            std::cerr << "GW_USE_GL=" << use_gl << std::endl;
            const char *env_vars[] = {"DISPLAY",
                                      "LIBGL_DEBUG", "LIBGL_ALWAYS_INDIRECT", "LIBGL_ALWAYS_SOFTWARE",
                                      "MESA_DEBUG", "MESA_GL_VERSION_OVERRIDE", "GLX_DEBUG",
                                      "GALLIUM_DRIVER", "__GL_LOG_LEVEL", "LD_DEBUG",
                                      "XDG_SESSION_TYPE", "WAYLAND_DEBUG"};
            for (const char *var: env_vars) {
                const char *val = getenv(var);
                std::cerr << var << "=" << (val ? val : "") << std::endl;
            }

            std::cerr << "GLFW version: " << glfwGetVersionString() << std::endl;
            glfwWindowHint(GLFW_OPENGL_DEBUG_CONTEXT, GLFW_TRUE);

            std::cerr << "GLFW_CONTEXT_VERSION_MAJOR=" << ((major_v == -1) ? "" : v_major) << std::endl;
            std::cerr << "GLFW_CONTEXT_VERSION_MINOR=" << ((minor_v == -1) ? "" : v_minor) << std::endl;
        }

        glfwSetErrorCallback(ErrorCallback);

        // Stop GLFW on macOS changing cwd to the executable dir, which breaks relative input paths
        glfwInitHint(GLFW_COCOA_CHDIR_RESOURCES, GLFW_FALSE);
        if (!glfwInit()) {
            throw std::runtime_error("Error: could not initialize GLFW3");
        }
        bool opengl_es_loader;

#ifdef __EMSCRIPTEN__
        // pongasoft emscripten-glfw uses GLFW_SCALE_FRAMEBUFFER (GLFW 3.4 name)
        // to create a HiDPI framebuffer sized to devicePixelRatio * CSS size.
        glfwWindowHint(GLFW_SCALE_FRAMEBUFFER, GLFW_TRUE);
        // Embedded in another page (e.g. a slide deck), GW leaves the keyboard with the
        // host page until GW is clicked; '?focus=1' in GW's URL restores focus-on-start.
        {
            const int takeFocus = EM_ASM_INT({
                return (window.parent === window || new URLSearchParams(location.search).get('focus') === '1') ? 1 : 0;
            });
            glfwWindowHint(GLFW_FOCUSED, takeFocus ? GLFW_TRUE : GLFW_FALSE);
            glfwWindowHint(GLFW_FOCUS_ON_SHOW, takeFocus ? GLFW_TRUE : GLFW_FALSE);
        }
#else
        glfwWindowHint(GLFW_SCALE_TO_MONITOR, GLFW_TRUE);
#endif
        glfwWindowHint(GLFW_SRGB_CAPABLE, GLFW_TRUE);
        glfwWindowHint(GLFW_RED_BITS, 8);
        glfwWindowHint(GLFW_GREEN_BITS, 8);
        glfwWindowHint(GLFW_BLUE_BITS, 8);
        glfwWindowHint(GLFW_ALPHA_BITS, 8);
        glfwWindowHint(GLFW_DEPTH_BITS, 0);
        glfwWindowHint(GLFW_STENCIL_BITS, 0);
        glfwWindowHint(GLFW_STEREO, GLFW_FALSE);
        // Smooths the edges of what ImGui draws as plain triangles (the Circos rings), which are jagged
        // where one point is one pixel. High resolution screens don't need it, and over 'ssh -X/-Y'
        // (see below) it would only slow down the software renderer
        {
            float sx = 1;
#ifdef __EMSCRIPTEN__
            sx = (float)EM_ASM_DOUBLE({ return window.devicePixelRatio || 1; });
#else
            if (GLFWmonitor* m = glfwGetPrimaryMonitor()) glfwGetMonitorContentScale(m, &sx, nullptr);
#endif
            multisample = sx < 1.75f;
            glfwWindowHint(GLFW_SAMPLES, multisample ? 4 : 0);
        }


        // Default window setup

#ifndef __APPLE__  // linux, windows, termux
    // Detect at runtime whether we should use EGL or GLX
    // EGL fails over X11 forwarding - need to use GLX in that case
    bool forceGL = use_gl;  // existing GW_USE_GL env var
    {
        // An X display on another machine, e.g. "localhost:10.0" under 'ssh -X/-Y'
        const char* display = getenv("DISPLAY");
        const char* wayland = getenv("WAYLAND_DISPLAY");
        remoteDisplay = display && display[0] && display[0] != ':' && !(wayland && wayland[0]);
        if (remoteDisplay) {
            multisample = false;
            glfwWindowHint(GLFW_SAMPLES, 0);
        }
    }
    
    if (!forceGL) {
        // Detect X11 forwarding: DISPLAY set but not Wayland
        const char* display    = getenv("DISPLAY");
        const char* wayland    = getenv("WAYLAND_DISPLAY");
        const char* xdgSession = getenv("XDG_SESSION_TYPE");
        
        bool hasWayland = (wayland != nullptr && strlen(wayland) > 0);
        bool hasX11     = (display != nullptr && strlen(display) > 0);
        bool sessionIsX11 = (xdgSession && strcmp(xdgSession, "x11") == 0);
        
        // X11 forwarding: DISPLAY looks like "localhost:10.0" or "hostname:10.0"
        // Local X11: DISPLAY looks like ":0" or ":1"
        bool isRemoteX11 = false;
        if (hasX11 && !hasWayland) {
            // If DISPLAY contains a hostname before the colon, it's remote
            isRemoteX11 = (display[0] != ':');
        }
        
        // Force GLX if: explicitly X11 session, remote X11, 
        // or no Wayland (pure X11 local)
        if (isRemoteX11 || sessionIsX11 || (hasX11 && !hasWayland)) {
            forceGL = true;
            if (debug) {
                std::cerr << "X11 detected (DISPLAY=" << display 
                          << "), switching from EGL to GLX\n";
            }
        }
    }

    #ifdef USE_GL
    forceGL = true;  // compile-time flag still works as override
    #endif

    // Desktop GL through GLX, or OpenGL ES through EGL. Whichever is tried first, the other is
    // the fallback when its window can't be made (see glfwCreateWindow below).
    const int userMajor = major_v, userMinor = minor_v;
    auto useGLX = [&](bool glx) {
        if (glx) {
            glfwWindowHint(GLFW_CLIENT_API, GLFW_OPENGL_API);
            glfwWindowHint(GLFW_CONTEXT_CREATION_API, GLFW_NATIVE_CONTEXT_API);  // forces GLX on Linux
            major_v = (userMajor == -1) ? 3 : userMajor;
            minor_v = (userMinor == -1) ? 3 : userMinor;
            glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
            glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
        } else {
            glfwWindowHint(GLFW_CLIENT_API, GLFW_OPENGL_ES_API);
            glfwWindowHint(GLFW_CONTEXT_CREATION_API, GLFW_EGL_CONTEXT_API);
            major_v = (userMajor == -1) ? 2 : userMajor;
            minor_v = (userMinor == -1) ? 0 : userMinor;
            glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_ANY_PROFILE);
            glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_FALSE);
        }
        glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, major_v);
        glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, minor_v);
        opengl_es_loader = !glx;
        if (debug) {
            std::cerr << (glx ? "Using desktop OpenGL " : "Using OpenGL ES ") << major_v << "."
                      << minor_v << (glx ? " via GLX\n" : " via EGL\n");
        }
    };
    useGLX(forceGL);
    // #ifdef USE_GL
    //     // Use OpenGL 4.1 context
    //     glfwWindowHint(GLFW_CLIENT_API, GLFW_OPENGL_API);
    //     major_v = (major_v == -1) ? 4 : major_v;
    //     minor_v = (minor_v == -1) ? 1 : minor_v;
    //     glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, major_v);
    //     glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, minor_v);
    //     glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    //     glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
    //     opengl_es_loader = false;
    //     if (debug) {
    //         std::cerr << "Using OpenGL " << major_v << "." << minor_v << " core profile (forward compatible)\n";
    //     }
    // #else
    //     // OpenGL ES 2.0
    //     glfwWindowHint(GLFW_CLIENT_API, GLFW_OPENGL_ES_API);
    //     glfwWindowHint(GLFW_CONTEXT_CREATION_API, GLFW_EGL_CONTEXT_API);
    //     major_v = (major_v == -1) ? 2 : major_v;
    //     minor_v = (minor_v == -1) ? 0 : minor_v;
    //     glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, major_v);
    //     glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, minor_v);
    //     opengl_es_loader = true;
    //     if (debug) {
    //         std::cerr << "Using OpenGL ES " << major_v << "." << minor_v << " with EGL\n";
    //     }
    // #endif
#else
        // Native macOS use OpenGL 4.1
        major_v = (major_v == -1) ? 4 : major_v;
        minor_v = (minor_v == -1) ? 1 : minor_v;
        glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, major_v);
        glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, minor_v);
        glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
        glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
        opengl_es_loader = false;
        if (debug) {
            std::cerr << "Using OpenGL " << major_v << "." << minor_v << " core profile (forward compatible)\n";
        }
#endif


#ifdef __EMSCRIPTEN__
        // JS syncCanvasSize() sets canvas.width/height to the container dimensions
        // (full window minus toolbar) before callMain() runs — read those values so
        // glfwCreateWindow uses the correct initial size.
        {
            int vp_w = EM_ASM_INT({ return document.getElementById('canvas').width  || window.innerWidth;  });
            int vp_h = EM_ASM_INT({ return document.getElementById('canvas').height || window.innerHeight; });
            if (vp_w > 0 && vp_h > 0) {
                width  = vp_w;
                height = vp_h;
                // Keep opts.dimensions in sync so makeRasterSurface() uses the right size.
                opts.dimensions.x = vp_w;
                opts.dimensions.y = vp_h;
            }
        }
#endif
        if (debug) {
            std::cerr << "Creating window with size " << width << "x" << height << std::endl;
        }

        window = glfwCreateWindow(width, height, "GW", NULL, NULL);
#if !defined(__APPLE__) && !defined(__EMSCRIPTEN__)
        if (!window) {
            // Over 'ssh -X/-Y' the X server (e.g. XQuartz with indirect GLX off) may offer no GLX
            // at all, while EGL still works there with Mesa's software renderer; and a Wayland
            // session without EGL may still have GLX through XWayland. Try the other one.
            std::cerr << "GW: could not create an OpenGL window with " << (forceGL ? "GLX" : "EGL")
                      << ", trying " << (forceGL ? "EGL" : "GLX") << std::endl;
            useGLX(!forceGL);
            window = glfwCreateWindow(width, height, "GW", NULL, NULL);
        }
#endif

        if (!window) {
            glfwTerminate();
            std::cerr << "Error: glfwCreateWindow failed\n";
#if !defined(__APPLE__) && !defined(__EMSCRIPTEN__)
            if (getenv("DISPLAY") && getenv("DISPLAY")[0] != ':') {
                std::cerr << "Over 'ssh -X/-Y', GW draws with Mesa's EGL software renderer when the X server has no GLX.\n"
                             "Check that Mesa's EGL is installed on this machine (e.g. 'sudo apt install libegl-mesa0'),\n"
                             "or see https://kcleal.github.io/gw/guide/remote.html#graphics-troubleshooting\n";
            }
#endif
            std::exit(-1);
        }
#if defined(_WIN32) || defined(_WIN64)
        GLFWimage iconimage;
        getWindowIconImage(&iconimage);
        glfwSetWindowIcon(window, 1, &iconimage);
#endif

        // https://stackoverflow.com/questions/7676971/pointing-to-a-function-that-is-a-class-member-glfw-setkeycallback/28660673#28660673
        glfwSetWindowUserPointer(window, this);

        // Note: ImGui_ImplGlfw_InitForOpenGL (called after init()) installs its own callbacks on
        // top of these, chaining back here. By the time these lambdas run, ImGui has already
        // processed the event and WantCapture* flags are up-to-date.
        auto func_key = [](GLFWwindow *w, int k, int s, int a, int m) {
            auto* plot = static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
            if (k == GLFW_KEY_ESCAPE && plot->showUIOverlay && Menu::hasImGuiEscapeTarget()) return;
            // A modifier released while a text box has the keyboard must still be seen,
            // otherwise ctrlPress / shiftPress stay set and change wheel-zoom and clicks
            if (a == GLFW_RELEASE) {
                if (k == GLFW_KEY_LEFT_CONTROL || k == GLFW_KEY_RIGHT_CONTROL ||
                    k == GLFW_KEY_LEFT_SUPER || k == GLFW_KEY_RIGHT_SUPER) {
                    plot->ctrlPress = false;
                } else if (k == GLFW_KEY_LEFT_SHIFT || k == GLFW_KEY_RIGHT_SHIFT) {
                    plot->shiftPress = false;
                }
            }
            if (ImGui::GetIO().WantCaptureKeyboard) return;
#ifdef __EMSCRIPTEN__
            queueWasmInput({plot,0,k,s,a,m});
#else
            plot->keyPress(k, s, a, m);
#endif
        };
        glfwSetKeyCallback(window, func_key);

        // Character input callback: handles printable Unicode text in captureText mode.
        // glfwGetKeyName() returns "DOM_PK_*" strings in the pongasoft emscripten-glfw
        // port, so all text insertion is done here via the char callback instead.
        auto func_char = [](GLFWwindow *w, unsigned int codepoint) {
            if (ImGui::GetIO().WantCaptureKeyboard) return;
            auto *p = static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
#ifdef __EMSCRIPTEN__
            queueWasmInput({p,1,int(codepoint)});
#else
            p->commandChar(codepoint);
#endif
        };
        glfwSetCharCallback(window, func_char);

        auto func_drop = [](GLFWwindow *w, int c, const char **paths) {
            static_cast<GwPlot *>(glfwGetWindowUserPointer(w))->pathDrop(c, paths);
        };
        glfwSetDropCallback(window, func_drop);

        auto func_mouse = [](GLFWwindow *w, int b, int a, int m) {
            auto* plot=static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
#ifdef __EMSCRIPTEN__
            // A touch moves the cursor and presses in the same instant, before ImGui's next
            // frame refreshes WantCaptureMouse, so presses are tested at the press point.
            // A release is always sent for a press GW received, so drags cannot stick.
            static bool pressSent[GLFW_MOUSE_BUTTON_LAST + 1] = {};
            bool known = b >= 0 && b <= GLFW_MOUSE_BUTTON_LAST;
            double x,y;glfwGetCursorPos(w,&x,&y);
            if (b == GLFW_MOUSE_BUTTON_LEFT && pressCancelled) {
                pressCancelled = false;
                if (a == GLFW_RELEASE) { pressSent[b] = false; return; }
            }
            if (a == GLFW_PRESS ? imguiOwnsPoint(x, y)
                                : !(known && pressSent[b]) && ImGui::GetIO().WantCaptureMouse) return;
            if (known) pressSent[b] = a == GLFW_PRESS;
            queueWasmInput({plot,2,b,a,m,0,x,y});
#else
            if (ImGui::GetIO().WantCaptureMouse) return;
            // Take the modifiers from the event, the tracked key state can be stale
            plot->ctrlPress = (m & (GLFW_MOD_CONTROL | GLFW_MOD_SUPER)) != 0;
            plot->shiftPress = (m & GLFW_MOD_SHIFT) != 0;
            plot->mouseButton(b,a,m);
#endif
        };
        glfwSetMouseButtonCallback(window, func_mouse);

        auto func_pos = [](GLFWwindow *w, double x, double y) {
            auto* plot=static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
            plot->cursorX = x; plot->cursorY = y; plot->cursorKnown = true;
            if (ImGui::GetIO().WantCaptureMouse) return;
#ifdef __EMSCRIPTEN__
            queueWasmInput({plot,3,glfwGetMouseButton(w,GLFW_MOUSE_BUTTON_LEFT),0,0,0,x,y});
#else
            plot->mousePos(x,y);
#endif
        };
        glfwSetCursorPosCallback(window, func_pos);

        auto func_scroll = [](GLFWwindow *w, double x, double y) {
            auto* plot=static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
            if (ImGui::GetIO().WantCaptureMouse) return;
            double cx, cy;
            glfwGetCursorPos(w, &cx, &cy);
            if (plot->showUIOverlay && imguiWindowUnderPointer(plot, cx, cy)) return;
#ifdef __EMSCRIPTEN__
            queueWasmInput({plot,4,0,0,0,0,x,y});
#else
            // Scroll events carry no modifiers, so read the keys (ctrl + wheel zooms by 1 bp)
            plot->ctrlPress = glfwGetKey(w, GLFW_KEY_LEFT_CONTROL) == GLFW_PRESS || glfwGetKey(w, GLFW_KEY_RIGHT_CONTROL) == GLFW_PRESS ||
                              glfwGetKey(w, GLFW_KEY_LEFT_SUPER) == GLFW_PRESS || glfwGetKey(w, GLFW_KEY_RIGHT_SUPER) == GLFW_PRESS;
            plot->shiftPress = glfwGetKey(w, GLFW_KEY_LEFT_SHIFT) == GLFW_PRESS || glfwGetKey(w, GLFW_KEY_RIGHT_SHIFT) == GLFW_PRESS;
            plot->scrollGesture(x,y);
#endif
        };
        glfwSetScrollCallback(window, func_scroll);

        // Keys released while another window has focus are never reported
        auto func_focus = [](GLFWwindow *w, int focused) {
            auto* plot=static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
            if (!focused) { plot->ctrlPress = false; plot->shiftPress = false; }
        };
        glfwSetWindowFocusCallback(window, func_focus);

        auto func_resize = [](GLFWwindow *w, int x, int y) {
            auto* plot = static_cast<GwPlot *>(glfwGetWindowUserPointer(w));
            plot->winW = x; plot->winH = y;
            plot->windowResize(x, y);
        };
        glfwSetWindowSizeCallback(window, func_resize);

        if (!window) {
            std::cerr << "Error: could not create window with GLFW3" << std::endl;
            glfwTerminate();
            std::exit(-1);
        }
        glfwMakeContextCurrent(window);
#if !defined(BUILDING_LIBGW) && !defined(__EMSCRIPTEN__)
        // Use glad loader
        glIsES = opengl_es_loader;
        if (opengl_es_loader) {
            if (!gladLoadGLES2Loader((GLADloadproc) glfwGetProcAddress)) {
                std::cerr << "Error: failed to initialize GLAD ES\n";
            }

            if (debug) {
                if (GLAD_GL_ES_VERSION_2_0) {
                    std::cerr << "OpenGL ES 2.0 is supported\n";
                } else {
                    std::cerr << "OpenGL ES 2.0 is not supported\n";
                }
            }

        } else {
            if (!gladLoadGLLoader((GLADloadproc) glfwGetProcAddress)) {
                std::cerr << "Error: failed to initialize GLAD GL\n";
            }

            if (debug) {
                if (GLAD_GL_VERSION_4_1) {
                    std::cerr << "OpenGL 4.1 is supported\n";
                } else {
                    std::cerr << "OpenGL 4.1 is not supported\n";
                    std::cerr << "OpenGL 3.3 is " << ((GLAD_GL_VERSION_3_3) ? "" : "not ") << "supported\n";
                    std::cerr << "OpenGL 2.1 is " << ((GLAD_GL_VERSION_2_1) ? "" : "not ") << "supported\n";
                }
            }

        }
#else
        if (opengl_es_loader) {}  // suppress unused compiler warning
#endif
        if (debug) {
#ifndef BUILDING_LIBGW
            const GLubyte *rend = glGetString(GL_RENDERER);
            const GLubyte *ver = glGetString(GL_VERSION);
            const GLubyte *ven = glGetString(GL_VENDOR);
            std::cerr << "OpenGL renderer: " << rend << std::endl;
            std::cerr << "OpenGL version: " << ver << std::endl;
            std::cerr << "OpenGL vendor: " << ven << std::endl;
#endif
            float xscale;
            float yscale;
            int windX, windY;
            glfwGetWindowContentScale(window, &xscale, &yscale);
            glfwGetFramebufferSize(window, &fb_width, &fb_height);
            glfwGetWindowSize(window, &windX, &windY);
            std::cerr << "Content x-scale=" << xscale << " y-scale=" << yscale << std::endl;
            std::cerr << "Window width=" << windX << " height=" << windY << std::endl;
            std::cerr << "Framebuffer width=" << fb_width << " height=" << fb_height << std::endl;
        }

        if (rasterSurfacePtr == nullptr) {
            makeRasterSurface();
        }

    }

    void GwPlot::initBack(int width, int height) {
        // Stop GLFW on macOS changing cwd to the executable dir, which breaks relative input paths
        glfwInitHint(GLFW_COCOA_CHDIR_RESOURCES, GLFW_FALSE);
        if (!glfwInit()) {
            std::cerr << "Error: could not initialize GLFW3" << std::endl;
            std::exit(-1);
        }

        glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
        window = glfwCreateWindow(width, height, "GW", NULL, NULL);
        if (!window) {
            glfwTerminate();
            throw std::runtime_error("Error: could not create back window with GLFW3");
        }
        glfwMakeContextCurrent(window);
        drawToBackWindow = true;

        setGlfwFrameBufferSize();
    }

    void GwPlot::fetchRefSeq(Utils::Region & rgn) {
        rgn.start = std::max(0, rgn.start);
        if (rgn.end <= rgn.start) rgn.end = rgn.start + 1;
        rgn.regionLen = rgn.end - rgn.start;
        rgn.refSeq = nullptr;
        rgn.refSeqLen = 0;
        rgn.refBaseAtPos = '\0';
        rgn.chromLen = 0;
        for(auto* header:headers) {
            const int tid=HGW::bamContigId(header,rgn.chrom);
            if(tid>=0) rgn.chromLen=std::max(rgn.chromLen,int(sam_hdr_tid2len(header,tid)));
        }
        if (!fai) return;
        // Resolve against reference and BAM independently: naming may differ.
        std::string refChrom = rgn.chrom;
        if (!faidx_has_seq(fai, refChrom.c_str())) {
            refChrom = Utils::startsWith(refChrom, "chr") ? refChrom.substr(3) : "chr" + refChrom;
        }
        const int referenceLength = faidx_seq_len(fai, refChrom.c_str());
        rgn.chromLen = std::max(rgn.chromLen,std::max(0,referenceLength));
        if (referenceLength <= 0 || rgn.start >= referenceLength) {
            std::cerr << "Warning: reference has no bases for " << rgn.chrom
                      << ":" << rgn.start << "-" << rgn.end << "\n";
            return;
        }
        const int limit = std::max(20000, opts.snp_threshold);
        if (rgn.regionLen >= limit) return;
        int end = std::min(rgn.end, referenceLength);
        bool cached = rgn.refSeqBuffer && rgn.refBufferIndex == fai &&
            rgn.refBufferReference == reference && rgn.refBufferChrom == refChrom &&
            rgn.refBufferStart <= rgn.start && end <= rgn.refBufferStart + rgn.refBufferLen;
        if (!cached) {
            rgn.packedReference.reset();
            // Fetch a bounded window with room to pan in either direction.
            int room = limit;
#ifdef __EMSCRIPTEN__
            const bool overNetwork = true;
#else
            const bool overNetwork = Utils::isRemote(reference);
#endif
            if (overNetwork) room = std::min(limit, std::max(20000, (end - rgn.start) * 8));  // half a megabyte otherwise
            int begin = std::max(0, rgn.start - (room - (end - rgn.start)) / 2);
            int windowEnd = begin + std::min(room, referenceLength - begin);
            int fetched = 0;
            char* bases = faidx_fetch_seq(fai, refChrom.c_str(), begin, windowEnd - 1, &fetched);
            rgn.refSeqBuffer = std::shared_ptr<char>(bases, [](char* p) { std::free(p); });
            rgn.refBufferStart = begin;
            rgn.refBufferLen = bases && fetched > 0 ? fetched : 0;
            rgn.refBufferChrom = refChrom;
            rgn.refBufferReference = reference;
            rgn.refBufferIndex = fai;
        }
        int offset = rgn.start - rgn.refBufferStart;
        if (rgn.refSeqBuffer && offset >= 0 && offset < rgn.refBufferLen) {
            rgn.refSeq = rgn.refSeqBuffer.get() + offset;
            rgn.refSeqLen = std::min(end - rgn.start, rgn.refBufferLen - offset);
        }
    }

    void GwPlot::fetchRefSeqs() {
        for (auto &rgn: regions) {
            fetchRefSeq(rgn);
        }
    }

    std::string GwPlot::bamLabel(int bamIdx) const {
        if (bamIdx < 0 || bamIdx >= (int) bam_paths.size()) return {};
        auto it = bam_labels.find(bam_paths[bamIdx]);
        if (it != bam_labels.end() && !it->second.empty()) return it->second;
        return std::filesystem::path(bam_paths[bamIdx]).filename().string();
    }

    float GwPlot::bamHeightWeight(int bamIdx) const {
        if (bamIdx < 0 || bamIdx >= (int) bam_paths.size()) return 1.0f;
        auto it = bam_height_weights.find(bam_paths[bamIdx]);
        if (it == bam_height_weights.end() || !std::isfinite(it->second) || it->second <= 0) return 1.0f;
        return it->second;
    }

    // ── Expanded insertions ─────────────────────────────────────────────────────

    bool GwPlot::toggleExpandedInsertion(const std::string &chrom, int pos) {
        auto it = std::find_if(expandedIns.begin(), expandedIns.end(),
                               [&](const ExpandedInsertion &e) { return e.pos == pos && e.chrom == chrom; });
        const bool open = it == expandedIns.end();
        if (open) expandedIns.push_back({chrom, pos});
        else expandedIns.erase(it);
        for (auto &cl : collections) cl.resetDrawState();  // the insertion's markers come or go
        imageCacheQueue.clear();
        redraw = true;
        return open;
    }

    // The gaps for this frame: each expanded insertion inside a region, as wide as the longest
    // insertion there among the loaded reads. Cheap when nothing is expanded.
    void GwPlot::updateInsertionGaps() {
        if (expandedIns.empty() && insGaps.empty()) return;
        insGaps.clear();
        for (auto &cl : collections) cl.expandedInsPos.clear();
        if (expandedIns.empty()) return;
        for (int r = 0; r < (int)regions.size(); ++r) {
            const Utils::Region &rgn = regions[r];
            const int len = rgn.end - rgn.start;
            const float width = regionW(r) - 2 * gap;
            if (len <= 0 || width <= 0) continue;
            const float xs = width / (float)len;
            const size_t first = insGaps.size();
            for (const auto &e : expandedIns) {
                if (e.chrom != rgn.chrom || e.pos <= rgn.start || e.pos >= rgn.end) continue;
                InsGap g;
                g.regionIdx = r;
                g.pos = e.pos;
                for (auto &cl : collections) {
                    if (cl.regionIdx != r) continue;
                    cl.expandedInsPos.push_back(e.pos);
                    for (const auto &a : cl.readQueue) {
                        if ((int)a.pos > e.pos || (int)a.reference_end < e.pos) continue;
                        for (const auto &ins : a.any_ins) {
                            if ((int)ins.pos == e.pos) {
                                g.bases = std::max(g.bases, (int)ins.length);
                                g.reads += 1;
                                break;
                            }
                        }
                    }
                }
                if (g.bases == 0) continue;  // no loaded read has it (e.g. reads streamed, not kept)
                g.x = regionLeft(r) + gap + (float)(e.pos - rgn.start) * xs;
                // One base per base width, at least a few pixels, at most 40% of the column
                g.w = std::min(std::max((float)g.bases * xs, 4.0f * monitorScale), width * 0.4f);
                insGaps.push_back(g);
            }
            std::sort(insGaps.begin() + (long)first, insGaps.end(),
                      [](const InsGap &a, const InsGap &b) { return a.pos < b.pos; });
            float shift = 0;
            for (size_t i = first; i < insGaps.size(); ++i) {
                insGaps[i].shift = shift;
                shift += insGaps[i].w;
            }
        }
    }

    // Gaps cover the plot from the top down to the chromosome slider
    // Gaps open from the reference row down; the top bar and scale bar above are not cut
    float GwPlot::gapBandTop() const {
        return refSpace - translationHeight() - Drawing::refRowHeight(fonts) - gap * 0.5f;
    }

    float GwPlot::translationHeight() const {
        return opts.show_translation ? Drawing::translationTrackHeight(fonts, gap, monitorScale, translationFrames) : 0.0f;
    }

    std::vector<std::pair<float, float>> GwPlot::translationGuideSpans() const {
        const Drawing::TranslationLayout L = translationLayout();
        const float pad = 2 * monitorScale;
        std::vector<std::pair<float, float>> spans;
        float from = L.lanesTop() - gap * 0.5f;
        for (int f = 0; f < 3; ++f) {
            if (!(translationFrames & (1 << f))) continue;
            spans.push_back({from, L.laneTop[f]});
            from = L.laneTop[f] + L.laneH[f];
        }
        if (L.letterRow) {
            spans.push_back({from, L.rowBaseline - fonts.overlayHeight - pad});
            from = std::min(refSpace, L.rowBaseline + pad);
        }
        spans.push_back({from, refSpace});
        return spans;
    }

    Drawing::TranslationLayout GwPlot::translationLayout() const {
        return Drawing::translationLayout(refSpace - translationHeight(), fonts, gap, monitorScale, translationFrames);
    }

    float GwPlot::gapBandBottom() const {
        return (float)fb_height - sliderSpace;
    }

    // Screen x (framebuffer pixels) to the x of the linear frame drawn under it. Inside a gap,
    // gives the insertion point and sets inGap to the gap's index.
    float GwPlot::gapScreenToLinear(float x, float y, int *inGap) const {
        if (inGap) *inGap = -1;
        if (insGaps.empty() || y >= gapBandBottom()) return x;
        const int r = regionAt(x);
        float lastShift = 0;
        for (int i = 0; i < (int)insGaps.size(); ++i) {
            const InsGap &g = insGaps[i];
            if (g.regionIdx != r) continue;
            const float sx = g.x + g.shift;
            if (x < sx) return x - g.shift;
            if (x < sx + g.w) {
                if (inGap) *inGap = i;
                return g.x;
            }
            lastShift = g.shift + g.w;
        }
        return x - lastShift;
    }

    float GwPlot::gapLinearToScreen(float x, int regionIdx) const {
        float shift = 0;
        for (const auto &g : insGaps) {
            if (g.regionIdx == regionIdx && g.x < x) shift = g.shift + g.w;
        }
        return x + shift;
    }

    // Opens each column's gaps in a frame: 'copy' draws part of the frame moved right by 'shift'
    void GwPlot::openGaps(SkCanvas *canvas, float bottom, const std::function<void(const SkRect &part, float shift)> &copy) {
        const float y0 = gapBandTop(), y1 = std::min(gapBandBottom(), bottom);
        const size_t n = insGaps.size();
        for (size_t i = 0; i < n;) {
            const int r = insGaps[i].regionIdx;
            size_t j = i;
            while (j < n && insGaps[j].regionIdx == r) ++j;
            const float right = regionLeft(r) + regionW(r) - gap;  // content past it is pushed out of view
            for (size_t k = i; k < j; ++k) {
                const InsGap &g = insGaps[k];
                const float s = g.shift + g.w;
                const float next = k + 1 < j ? insGaps[k + 1].x : right;
                const float srcRight = std::min(next, right - s);
                if (srcRight > g.x) copy(SkRect::MakeLTRB(g.x, y0, srcRight, y1), s);
            }
            for (size_t k = i; k < j; ++k) drawInsertionGap(canvas, insGaps[k]);
            i = j;
        }
    }

    void GwPlot::drawFrameWithGaps(SkCanvas *canvas, const sk_sp<SkImage> &image) {
        Drawing::drawFrameImage(canvas, image);
        SkPaint src;
        src.setBlendMode(SkBlendMode::kSrc);
        openGaps(canvas, (float)image->height(), [&](const SkRect &part, float shift) {
            canvas->drawImageRect(image, part, part.makeOffset(shift, 0), SkSamplingOptions(), &src,
                                  SkCanvas::kStrict_SrcRectConstraint);
        });
        drawCentreLines(canvas);
    }

    void GwPlot::drawPictureWithGaps(SkCanvas *canvas, const sk_sp<SkPicture> &picture) {
        canvas->drawPicture(picture);
        openGaps(canvas, (float)fb_height, [&](const SkRect &part, float shift) {
            canvas->save();
            canvas->clipRect(part.makeOffset(shift, 0));
            canvas->translate(shift, 0);
            canvas->drawPicture(picture);
            canvas->restore();
        });
        drawCentreLines(canvas);
    }

    // The inserted bases of each read that has the insertion, a line through reads that span it
    // without one, the insertion size in the coverage, and a marker above (click to collapse)
    void GwPlot::drawInsertionGap(SkCanvas *canvas, const InsGap &g) {
        const Themes::BaseTheme &theme = opts.theme;
        const float x0 = g.x + g.shift, w = g.w, y0 = gapBandTop(), y1 = gapBandBottom();
        canvas->drawRect(SkRect::MakeLTRB(x0, y0, x0 + w, y1), theme.bgPaint);
        SkPaint edge = theme.fcIns;
        edge.setAlpha(110);
        canvas->drawRect(SkRect::MakeLTRB(x0, y0, x0 + monitorScale, y1), edge);
        canvas->drawRect(SkRect::MakeLTRB(x0 + w - monitorScale, y0, x0 + w, y1), edge);
        // Marker in the reference row, where the gap has no reference: a click on it, or anywhere in
        // the gap outside the reads, collapses it
        const float markH = fonts.overlayHeight;
        const float r = std::min(markH, w) * 0.25f;
        canvas->drawRoundRect(SkRect::MakeXYWH(x0, y0 + gap * 0.25f, w, markH), r, r, theme.fcIns);

        const float bw = w / (float)g.bases;  // width of one inserted base
        const bool letters = bw >= fonts.overlayWidth * 1.1f;
        char label[32];
        std::snprintf(label, sizeof(label), "+%d", g.bases);
        const float labelW = fonts.overlay.measureText(label, std::strlen(label), SkTextEncoding::kUTF8);
        for (auto &cl : collections) {
            if (cl.regionIdx != g.regionIdx) continue;
            // Insertion size in the coverage strip, boxed so it reads over neighbouring bars
            if (cl.covH > fonts.overlayHeight) {
                const float cy = cl.yOffset - cl.covH * 0.5f;
                const float bx = x0 + w * 0.5f - labelW * 0.5f - 2 * monitorScale;
                canvas->drawRect(SkRect::MakeXYWH(bx, cy - fonts.overlayHeight * 0.75f, labelW + 4 * monitorScale,
                                                  fonts.overlayHeight * 1.5f), theme.bgPaint);
                canvas->drawTextBlob(SkTextBlob::MakeFromText(label, std::strlen(label), fonts.overlay, SkTextEncoding::kUTF8),
                                     bx + 2 * monitorScale, cy + fonts.overlayHeight * 0.5f, theme.tcLabels);
            }
            if (cl.readQueue.empty() || !opts.alignments) continue;
            canvas->save();
            canvas->clipRect(SkRect::MakeXYWH(x0, cl.yOffset, w, std::max(0.0f, cl.readH - gap)));
            const bool charFits = letters && cl.pH >= fonts.overlayHeight * 0.9f;
            const float textY = cl.pH * 0.5f + fonts.overlayHeight * 0.5f;
            for (const auto &a : cl.readQueue) {
                if (a.y < 0 || a.delegate == nullptr) continue;
                if ((int)a.pos > g.pos || (int)a.reference_end < g.pos) continue;
                const float y = cl.yOffset + (float)a.y * cl.yScaling;
                // Query index of the insertion at g.pos, if this read has one there
                const bam1_t *b = a.delegate;
                const uint32_t *cig = bam_get_cigar(b);
                int rp = (int)b->core.pos, q = 0, qs = -1, ql = 0;
                for (uint32_t k = 0; k < b->core.n_cigar && rp <= g.pos; ++k) {
                    const int op = bam_cigar_op(cig[k]), l = (int)bam_cigar_oplen(cig[k]);
                    if (op == BAM_CINS && rp == g.pos) { qs = q; ql = l; break; }
                    if (bam_cigar_type(op) & 1) q += l;
                    if (bam_cigar_type(op) & 2) rp += l;
                }
                if (qs < 0) {
                    if ((int)a.pos < g.pos && (int)a.reference_end > g.pos) {  // spans it, no insertion
                        canvas->drawRect(SkRect::MakeXYWH(x0, y + cl.pH * 0.5f - monitorScale * 0.5f, w, monitorScale), theme.lcJoins);
                    }
                    continue;
                }
                if (qs + ql > b->core.l_qseq) {  // the record has no sequence: show the length only
                    canvas->drawRect(SkRect::MakeXYWH(x0, y, std::max(bw * (float)ql, 1.0f), cl.pH), theme.fcIns);
                    continue;
                }
                const uint8_t *seq = bam_get_seq(b);
                const uint8_t *qual = bam_get_qual(b);
                for (int k = 0; k < ql; ++k) {
                    const uint8_t base = bam_seqi(seq, qs + k);
                    const uint8_t qv = qual[0] == 0xff ? 10 : std::min<uint8_t>(qual[qs + k], 10);
                    const float bx = x0 + (float)k * bw;
                    canvas->drawRect(SkRect::MakeXYWH(bx, y, std::max(bw, 1.0f), cl.pH), theme.BasePaints[base][qv]);
                    if (charFits) {
                        const char c = seq_nt16_str[base];
                        const float tw = fonts.overlay.measureText(&c, 1, SkTextEncoding::kUTF8);
                        canvas->drawTextBlob(SkTextBlob::MakeFromText(&c, 1, fonts.overlay, SkTextEncoding::kUTF8),
                                             bx + (bw - tw) * 0.5f, y + textY, theme.tcIns);
                    }
                }
            }
            canvas->restore();
        }
    }

    // A line down the middle of each region, through the reads and tracks. Zoomed in far enough
    // to see bases, two lines frame the centre base instead, as in IGV.
    void GwPlot::drawCentreLines(SkCanvas *canvas) {
        if (!opts.centre_line || regions.empty() || mode != Manager::SINGLE) return;
        SkPaint line = opts.theme.lcJoins;
        line.setStyle(SkPaint::kFill_Style);
        line.setAntiAlias(false);
        const float top = gapBandTop(), bottom = gapBandBottom() - gap;
        const float lw = std::max(1.0f, monitorScale);
        const float dashOn = std::round(4 * lw), dashOff = std::round(3 * lw);
        // Vertical spans the line covers: the reference row, each alignment pane, and in the tracks
        // only the feature blocks, so it crosses no label and none of the gaps between panes or tracks
        auto spansFor = [&](int r) {
            std::vector<std::pair<float, float>> spans;
            const float tTop = tracksTop();
            if (!panes.empty()) {
                spans.emplace_back(top, panes.front().top);
                for (const auto &p : panes) spans.emplace_back(p.top, p.readTop + p.readH - gap * 0.5f);
            } else {
                spans.emplace_back(top, std::min(tTop, bottom));
            }
            float trackTop = tTop;
            for (int t = 0; t < (int)tracks.size(); ++t) {
                const HGW::GwTrack &trk = tracks[t];
                const float h = (float)std::max(0.0, (double)trk.px_height);
                if (h <= 0) continue;
                const bool signal = trk.kind == HGW::BIGWIG || trk.kind == HGW::BEDGRAPH ||
                                    trk.kind == HGW::SEG || trk.kind == HGW::BEDPE || (trk.kind == HGW::INTRON && trk.sashimi);
                if (signal) {
                    spans.emplace_back(trackTop + gap * 0.5f, trackTop + h - gap * 0.5f);
                } else {
                    const int nLevels = (r < (int)regions.size() && t < (int)regions[r].featureLevels.size())
                                        ? std::max(1, regions[r].featureLevels[t]) : 1;
                    const float featureH = h - trk.genotypePx;
                    const Drawing::TrackRowLayout L = Drawing::trackRowLayout(trackTop, featureH, nLevels, fonts.overlayHeight,
                                                                              gap, monitorScale, trk.scrollRows, trk.scrollPx);
                    // Only rows with a feature at the centre, so an empty row gets no stray dash
                    std::vector<char> hit((size_t)nLevels, 0);
                    if (r < (int)regions.size() && t < (int)regions[r].featuresInView.size()) {
                        const int c = regions[r].start + (regions[r].end - regions[r].start) / 2;
                        for (const auto &f : regions[r].featuresInView[t]) {
                            if (f.start <= c && c < f.end && f.level >= 0) hit[(size_t)std::min(f.level, nLevels - 1)] = 1;
                        }
                    }
                    for (int lv = 0; lv < nLevels; ++lv) {
                        if (!hit[(size_t)lv]) continue;
                        const float y0 = Drawing::trackRowBlockTop(L, lv);
                        const float a = std::max(y0, trackTop + gap * 0.5f), b2 = std::min(y0 + L.h, trackTop + featureH);
                        if (b2 > a) spans.emplace_back(a, b2);
                    }
                }
                trackTop += h;
            }
            for (auto &sp : spans) { sp.first = std::max(sp.first, top); sp.second = std::min(sp.second, bottom); }
            return spans;
        };
        for (int r = 0; r < (int)regions.size(); ++r) {
            const Utils::Region &rgn = regions[r];
            const int len = rgn.end - rgn.start;
            const float left = regionLeft(r) + gap, width = regionW(r) - 2 * gap;
            if (len <= 0 || width <= 0) continue;
            const float xs = width / (float)len;
            const int centre = rgn.start + len / 2;
            const float bx = left + (float)(centre - rgn.start) * xs;
            canvas->save();
            canvas->clipRect(SkRect::MakeLTRB(left, top, left + width, bottom));
            // Dashed, each span starting on a dash, so a short track block still gets one
            auto dashed = [&](float x, float y0, float y1) {
                for (float y = y0; y < y1; y += dashOn + dashOff) {
                    canvas->drawRect(SkRect::MakeLTRB(x, y, x + lw, std::min(y + dashOn, y1)), line);
                }
            };
            for (const auto &[y0, y1] : spansFor(r)) {
                if (y1 <= y0) continue;
                if (xs >= 4 * monitorScale) {
                    const float l = gapLinearToScreen(bx, r), rr = gapLinearToScreen(bx + xs, r);
                    dashed(std::floor(l), y0, y1);
                    dashed(std::floor(rr) - lw, y0, y1);
                } else {
                    const float x = gapLinearToScreen(left + width * 0.5f, r);
                    dashed(std::floor(x), y0, y1);
                }
            }
            canvas->restore();
        }
    }

    // ── max-view ────────────────────────────────────────────────────────────────

    // Depth across a region beyond max-view, without loading its reads. Unmapped, secondary,
    // QC-fail and duplicate reads are not counted.
    //  - BAM, 300+ index windows: estimated from the index alone. Reads are stored in position
    //    order, so the file offset where each 16 kb window's reads begin (from the index) grows by
    //    the bytes of reads in that window; a few exact depth samples turn bytes into depth. One
    //    bin per screen point, at the cost of those samples only, on local or remote files.
    //  - otherwise exact: one pass over the reads when the region is small, else a depth count at
    //    a few hundred evenly spaced points.
    void GwPlot::sampleCoverage(Segs::ReadCollection &cl, int bamIdx) {
        cl.sampledCov.clear();
        if (bamIdx < 0 || bamIdx >= (int)bams.size() || cl.region == nullptr) return;
        const Utils::Region &rgn = *cl.region;
        const int tid = HGW::bamContigId(headers[bamIdx], rgn.chrom);
        if (tid < 0 || indexes[bamIdx] == nullptr) return;
        cl.sampledChrom = rgn.chrom;
        cl.sampledStart = rgn.start;
        cl.sampledEnd = rgn.end;
        const int len = rgn.end - rgn.start;
        if (len <= 0) return;
        // The column's width; before the first layout, an equal share of the window
        const float colW = (regionW(cl.regionIdx) > 0 ? regionW(cl.regionIdx)
                                                      : drawingWidth() / (float)std::max<size_t>(1, regions.size())) - 2 * gap;
        const int points = std::max(16, (int)(colW / std::max(1.0f, monitorScale)));  // screen points
        hts_idx_t *idx = indexes[bamIdx];
        htsFile *fp = bams[bamIdx];
        bam1_t *b = bam_init1();
        const uint16_t skip = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP;
        // Exact depth at one position, from the reads of the index window it is in
        auto depthAt = [&](hts_pos_t p) {
            hts_itr_t *itr = sam_itr_queryi(idx, tid, p, p + 1);
            if (!itr) return -1;
            int depth = 0, seen = 0;
            while (sam_itr_next(fp, itr, b) >= 0 && ++seen < 200000) {
                if (b->core.flag & skip) continue;
                if (b->core.pos <= p && bam_endpos(b) > p) ++depth;
            }
            hts_itr_destroy(itr);
            return depth;
        };

        const int W = 16384;  // BAI linear index window
        const hts_pos_t w0 = rgn.start / W, w1 = (rgn.end + W - 1) / W;  // windows [w0, w1)
        const int nWin = (int)(w1 - w0);
        const bool isCram = fp->format.format == cram;
        if (!isCram && nWin >= 300) {
            // Offset where the reads of each window (and of the window after the last) begin
            std::vector<double> off((size_t)nWin + 1, -1.0);
            for (int k = 0; k <= nWin; ++k) {
                hts_itr_t *itr = sam_itr_queryi(idx, tid, (w0 + k) * W, (w0 + k) * W + 1);
                if (itr && itr->n_off > 0) {
                    const uint64_t v = itr->off[0].u;
                    // compressed block offset, plus the offset within the block scaled to a typical
                    // BAM compression ratio, so offsets inside one block still grow
                    off[k] = (double)(v >> 16) + (double)(v & 0xffff) * 0.33;
                }
                if (itr) hts_itr_destroy(itr);
            }
            // A window with no reads begins where the next one does
            for (int k = nWin - 1; k >= 0; --k) if (off[k] < 0) off[k] = off[k + 1];
            std::vector<double> bytes((size_t)nWin, 0.0);
            for (int k = 0; k < nWin; ++k) {
                if (off[k] >= 0 && off[k + 1] > off[k]) bytes[k] = off[k + 1] - off[k];
            }
            // Bytes to depth, from the exact depth in the middle of evenly spaced windows
            double sumDepth = 0, sumBytes = 0;
            const int samples = 16;
            for (int s = 0; s < samples; ++s) {
                const int k = (int)(((double)s + 0.5) * nWin / samples);
                const hts_pos_t mid = std::clamp<hts_pos_t>((w0 + k) * W + W / 2, rgn.start, rgn.end - 1);
                const int d = depthAt(mid);
                if (d < 0) continue;
                sumDepth += d;
                sumBytes += bytes[k];
            }
            if (sumBytes > 0) {
                const double scale = sumDepth / sumBytes;
                const int n = std::min(2000, points);
                cl.sampledCov.assign((size_t)n, 0.0f);
                for (int i = 0; i < n; ++i) {
                    const double bs = rgn.start + (double)i * len / n, be = rgn.start + (double)(i + 1) * len / n;
                    const int k0 = std::clamp((int)(std::floor(bs / W) - (double)w0), 0, nWin - 1);
                    const int k1 = std::clamp((int)(std::floor((be - 1) / W) - (double)w0), k0, nWin - 1);
                    double sum = 0;
                    for (int k = k0; k <= k1; ++k) sum += bytes[k];
                    cl.sampledCov[i] = (float)(scale * sum / (k1 - k0 + 1));
                }
                bam_destroy1(b);
                return;
            }
            // no offsets to go on: count exactly below
        }

        const int n = std::min(isCram || nWin >= 300 ? 400 : 2000, points);
        cl.sampledCov.assign((size_t)n, 0.0f);
        auto midOf = [&](int i) { return rgn.start + (hts_pos_t)(((double)i + 0.5) * len / n); };
        // Each query reads from the start of a 16 kb index window, so with points closer than that
        // one pass over the region reads less than a query per point
        if ((double)len / n < W) {
            hts_itr_t *itr = sam_itr_queryi(idx, tid, rgn.start, rgn.end);
            if (itr) {
                while (sam_itr_next(fp, itr, b) >= 0) {
                    if (b->core.flag & skip) continue;
                    const hts_pos_t s = b->core.pos, e = bam_endpos(b);
                    // points from the first midpoint at or after s, while before e
                    int i = (int)std::max<double>(0.0, std::ceil((double)(s - rgn.start) * n / len - 0.5));
                    for (; i < n && midOf(i) < e; ++i) {
                        if (midOf(i) >= s) cl.sampledCov[i] += 1;
                    }
                }
                hts_itr_destroy(itr);
            }
        } else {
            for (int i = 0; i < n; ++i) cl.sampledCov[i] = (float)std::max(0, depthAt(midOf(i)));
        }
        bam_destroy1(b);
    }

    static bool sampleStale(const Segs::ReadCollection &cl) {
        return cl.sampledCov.empty() || cl.region == nullptr || cl.sampledChrom != cl.region->chrom ||
               cl.sampledStart != cl.region->start || cl.sampledEnd != cl.region->end;
    }

    // True when a view crossed max-view either way, or moved while beyond it, since its reads were
    // loaded: pans and zooms that keep the loaded reads (trimming or appending) do not suit either
    // change, so the next draw loads afresh
    bool GwPlot::coverageOnlyStale() const {
        for (const auto &cl : collections) {
            if (cl.region == nullptr || cl.bamIdx < 0) continue;
            const bool beyond = coverageOnly(*cl.region);
            if (beyond != cl.coverageOnlyView) return true;
            if (beyond && opts.max_coverage && sampleStale(cl)) return true;
        }
        return false;
    }

    // Shown in the reads area of a pane beyond max-view
    void GwPlot::drawCoverageOnlyNote(SkCanvas *canvas, const Segs::ReadCollection &cl) {
        char msg[160];
        const double mb = opts.max_view / 1e6;
        if (mb >= 1) std::snprintf(msg, sizeof(msg), "Coverage only beyond %g Mb (max-view): zoom in to see reads", mb);
        else std::snprintf(msg, sizeof(msg), "Coverage only beyond %g kb (max-view): zoom in to see reads", opts.max_view / 1e3);
        const float w = fonts.overlay.measureText(msg, std::strlen(msg), SkTextEncoding::kUTF8);
        const float x = cl.xOffset + std::max(0.0f, (cl.regionPixels - w) * 0.5f);
        const float y = cl.yOffset + std::min(cl.readH * 0.5f, fonts.overlayHeight * 3.0f);
        if (y > cl.yOffset + cl.readH - gap) return;
        canvas->drawTextBlob(SkTextBlob::MakeFromText(msg, std::strlen(msg), fonts.overlay, SkTextEncoding::kUTF8),
                             x, y, opts.theme.tcLabels);
    }

    bool GwPlot::bamFit(int bamIdx) const {
        return bamIdx >= 0 && bamIdx < (int)bam_paths.size() && bam_fit.count(bam_paths[bamIdx]) > 0;
    }

    void GwPlot::setBamFit(int bamIdx, bool fit) {
        if (bamIdx < 0 || bamIdx >= (int)bam_paths.size() || bamFit(bamIdx) == fit) return;
        if (fit) bam_fit.insert(bam_paths[bamIdx]);
        else bam_fit.erase(bam_paths[bamIdx]);
        for (auto &cl : collections) {
            if (cl.bamIdx != bamIdx) continue;
            cl.vScroll = 0;  // a fitted pane starts at the top; a scrolled one would hide the fit
            cl.fitCap = cl.fitUsed = 0;
            cl.rows = -1;    // differs from any target, so setScaling packs the reads again
        }
        imageCacheQueue.clear();
        redraw = true;
    }

    // Fit needs every read in memory and rows stacked by depth, so not for streamed (low memory)
    // views or the insert-size layout
    bool GwPlot::fitApplies(int bamIdx, int regionLen) const {
        return !opts.tlen_yscale && regionLen < opts.low_memory && bamFit(bamIdx);
    }

    // One row per device pixel: one per point on a standard screen, two on a HiDPI one
    int GwPlot::fitCapacity(float readH) const {
        return std::max(1, (int)std::floor(readH - gap));
    }

    // Packs a fitted pane's reads against its capacity and sets the row pitch so that the rows in
    // use fill the pane. Only ever shrinks rows: a shallow pileup keeps the normal pitch.
    void GwPlot::fitCollection(Segs::ReadCollection &cl, const PaneLayout &pane, bool &repack) {
        const int cap = fitCapacity(pane.readH);
        const Utils::SortType group = Utils::sortGroup(cl.region->getSortOption());
        const bool grouped = group != Utils::SortType::NONE;
        auto pack = [&](int rows) {
            cl.rows = rows;
            if (cl.readQueue.empty()) return;
            cl.levelsStart.clear();
            cl.levelsEnd.clear();
            cl.linked.clear();
            for (auto &a : cl.readQueue) if (a.y != -2) a.y = -1;
            Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, cl.region->getSortOption());
            cl.resetDrawState();
            repack = true;
        };
        if (cl.fitCap != cap || cl.rows <= 0 || cl.rows > cap) {
            cl.fitCap = cap;
            if (cl.rows != cap) pack(cap);
        } else if (grouped && cl.rows < cap && cl.vScroll == 0) {
            // Reads added by panning may not fit the compacted bands: measure again at capacity
            for (const auto &a : cl.readQueue) {
                if (a.y == -1) { pack(cap); break; }
            }
        }
        int used = 0;
        if (grouped) {
            // Groups share the rows equally, so compact them to the deepest group's band, plus
            // the spare row that findYWithSort keeps between groups
            const int n = std::max(1, (int)cl.sortLevels.size());
            if (cl.rows == cap && cl.vScroll == 0 && !cl.readQueue.empty()) {
                int band = 0;
                for (const auto &a : cl.readQueue) {
                    if (a.y < 0) continue;
                    // findYWithSort places group g from row g * rows / n
                    int g = std::min(n - 1, (int)((int64_t)a.y * n / cap));
                    while (g + 1 < n && (g + 1) * cap / n <= a.y) ++g;
                    while (g > 0 && g * cap / n > a.y) --g;
                    band = std::max(band, a.y - g * cap / n + 1);
                }
                const int want = std::max(1, n > 1 ? n * (band + 1) : band);
                if (want < cap) pack(want);
            }
            used = cl.rows;
        } else {
            for (const auto &a : cl.readQueue) used = std::max(used, a.y + 1);
        }
        // Grows at once; shrinks only past a margin, so the pitch holds steady while panning
        if (used > cl.fitUsed || used < cl.fitUsed * 0.8) cl.fitUsed = used;

        const float area = pane.readH - gap;
        double pitch = cl.fitUsed > 0 ? area / (double)cl.fitUsed : pane.yScaling;
        cl.fitted = pitch < pane.yScaling;
        if (!cl.fitted) return;  // the normal pitch already shows every row
        pitch = std::max(1.0, pitch);  // one device pixel
        if (pitch > 3 * monitorScale) pitch = std::floor(pitch);
        cl.yScaling = pitch;
        cl.pH = (pitch > 3 * monitorScale) ? (float)pitch - monitorScale * opts.read_y_gap : (float)pitch;
        if (cl.pH > 8) cl.pH = (float)(int)cl.pH;
        cl.pointSlop = (float)(tan(0.55) * (pitch * 0.5));
        cl.textDrop = std::fmax(0, ((float)pitch - fonts.overlayHeight) * 0.5f);
    }

    bool GwPlot::addBam(std::string &bam_path) {
        std::ostream& outerr = terminalOutput ? std::cerr : outStr;
#ifdef __EMSCRIPTEN__
        if (bam_path.rfind("http://",0)==0 || bam_path.rfind("https://",0)==0) {
            std::string resolved = resolve_genome_path(bam_path);
            if (resolved.empty()) {
                outerr << "Error: could not stream " << bam_path << "\n";
                notify("Could not stream " + bam_path, bam_path, "Try again", "load \"" + bam_path + "\"");
                return false;
            }
            bam_path = resolved;
        }
#endif
        htsFile *f = sam_open(bam_path.c_str(), "r");
        if (!f) {
            outerr << "Error: could not open " << bam_path << "\n";
            const bool retry = Utils::isRemote(bam_path);
            notify("Could not open " + bam_path, bam_path, retry ? "Try again" : "", retry ? "load \"" + bam_path + "\"" : "");
            return false;
        }
        hts_set_fai_filename(f, reference.c_str());
        // A file that was cut short: HTSlib's reading threads can wait for ever on one, so it is read without them
        const bool truncated = !Utils::isRemote(bam_path) && hts_check_EOF(f) == 0;
        if (truncated) {
            outerr << "Warning: " << bam_path << " has no end-of-file marker, it may be incomplete\n";
            notify(bam_path + " has no end-of-file marker, so part of it may be missing", bam_path);
        } else {
            hts_set_threads(f, opts.threads);
        }
        sam_hdr_t *hdr = sam_hdr_read(f);
        hts_idx_t *idx = hdr ? sam_index_load2(f, bam_path.c_str(), Online::indexPath(bam_path)) : nullptr;
        if (!hdr || !idx) {
            const std::string why = !hdr ? bam_path + " has no readable SAM header" : Index::whyNone(bam_path);
            outerr << "Error: " << why << "\n";
            notify(why, bam_path);
            if (idx) hts_idx_destroy(idx);
            if (hdr) sam_hdr_destroy(hdr);
            sam_close(f);
            return false;
        }
        bams.push_back(f);
        headers.push_back(hdr);
        indexes.push_back(idx);
        bam_paths.push_back(bam_path);
        noteIndexState(bam_path);
        return true;
    }

    void GwPlot::noteIndexState(const std::string &path) {
        const std::string index = Index::outOfDate(path);
        if (!index.empty()) {  // HTSlib says so in the terminal
            notify("The index of " + path + " is older than the file, so some of it may not show. If the file has changed since, delete " +
                   std::filesystem::path(index).filename().string() + " and open the file again to make a new one", path);
        }
    }

    void GwPlot::addVariantTrack(std::string &path, int startIndex, bool cacheStdin, bool useFullPath) {
        std::string baseName = std::filesystem::path(path).filename().string();
        const bool sharedName = std::any_of(variantTracks.begin(), variantTracks.end(), [&](const HGW::GwVariantTrack &vt) {
            return vt.fileName == baseName && vt.path != path;
        });
        auto inLabels = std::make_shared<Utils::LabelMap>();
        std::string name = sharedName ? path : baseName;
        if (Utils::endsWith(path, ".png")) {  // tiles: a label file names the image of each label
            for (const auto &file : inputLabels) {
                if (file.first != path && !Utils::endsWith(file.first, ".png")) continue;
                for (const auto &item : file.second.items) inLabels->put(item.second);
            }
        } else {
            auto it = inputLabels.find(path);
            if (it == inputLabels.end() && !sharedName) it = inputLabels.find(baseName);
            if (it != inputLabels.end()) *inLabels = it->second;
        }
        auto seen = seenLabels.find(useFullPath && seenLabels.contains(path) ? path : name);
        auto sLabels = std::make_shared<ankerl::unordered_dense::set<std::string>>();
        if (seen != seenLabels.end()) *sLabels = seen->second;

        HGW::GwVariantTrack track(path, cacheStdin, &opts, startIndex, labelChoices, inLabels, sLabels);
        track.labelName = name;
        const long current = currentVarTrack ? currentVarTrack - variantTracks.data() : -1;
        variantTracks.push_back(std::move(track));
        // The list may have moved in memory
        if (current >= 0 && current < (long)variantTracks.size() - 1) currentVarTrack = &variantTracks[current];
        labelTableDialogOpen = true;
    }

    void GwPlot::setOutLabelFile(const std::string &path) {
        outLabelFile = path;
    }

    void GwPlot::commitLabels() {
        ankerl::unordered_dense::set<std::string> started;
        for (auto &vt : variantTracks) {
            const std::string &name = vt.type == HGW::TrackType::IMAGES ? vt.path : vt.labelName;
            auto &kept = inputLabels[name];
            // The file's own copy also knows which rows of an older label file were matched to a variant
            if (vt.inputLabels && started.insert(name).second) kept = *vt.inputLabels;
            for (size_t i = 0; i < vt.multiLabels.size(); ++i) {
                auto &l = vt.multiLabels[i];
                if (!(l.visited || l.clicked || !l.comment.empty() || !l.savedDate.empty())) continue;
                if (!l.alleles.empty()) {  // replaces the row it came from, if that had no alleles
                    Utils::Label old = l;
                    old.alleles.clear();
                    kept.erase(old);
                }
                l.sourceFile = vt.type != HGW::TrackType::IMAGES ? name
                             : i < vt.image_glob.size() ? vt.image_glob[i].filename().string() : l.sourceFile;
                kept.put(l);
            }
        }
    }

    void GwPlot::loadLabels(const std::string &path) {
        std::string img;
        std::vector<std::string> labels = Utils::split_keep_empty_str(opts.labels, ',');
        Utils::LabelFiles loaded;
        ankerl::unordered_dense::map<std::string, ankerl::unordered_dense::set<std::string>> seen;
        if (Utils::openLabels(path, img, loaded, labels, seen) == 0) {
            throw std::runtime_error("no labels found in " + path);
        }
        commitLabels();  // labels made so far stay, unless the file has its own for the same variant
        for (auto &file : loaded) {
            auto &kept = inputLabels[file.first];
            for (auto &item : file.second.items) kept.put(item.second);
        }
        for (auto &file : seen) seenLabels[file.first].insert(file.second.begin(), file.second.end());
        labelFilesRead.push_back(path);
        reopenVariantTracks();
    }

    // Label choices changed (Settings > Labelling > labels): rebuild the choice list of every label
    // already made, keeping its current and original label.
    void GwPlot::applyLabelChoices() {
        std::vector<std::string> labels = Utils::split_keep_empty_str(opts.labels, ',');
        setLabelChoices(labels);
        auto rebuild = [&labels](Utils::Label &l) {
            const std::string current = l.i >= 0 && l.i < (int)l.labels.size() ? l.labels[l.i] : std::string();
            const std::string original = l.ori_i >= 0 && l.ori_i < (int)l.labels.size() ? l.labels[l.ori_i] : current;
            l.labels = labels;
            auto indexOf = [&l](const std::string &v) {
                auto it = std::find(l.labels.begin(), l.labels.end(), v);
                if (it == l.labels.end()) {
                    l.labels.push_back(v);
                    return (int)l.labels.size() - 1;
                }
                return (int)(it - l.labels.begin());
            };
            l.ori_i = indexOf(original);
            l.i = indexOf(current);
        };
        for (auto &vt : variantTracks) {
            vt.labelChoices = labels;
            for (auto &l : vt.multiLabels) rebuild(l);
            if (vt.inputLabels) {
                for (auto &item : vt.inputLabels->items) rebuild(item.second);
            }
        }
        for (auto &file : inputLabels) {
            for (auto &item : file.second.items) rebuild(item.second);
        }
        imageCache.clear();
        imageCacheQueue.clear();
        processed = false;
        redraw = true;
    }

    // The field parsed as the label changed (Settings > Labelling > parse_label): read the variant
    // files again. Labels set by hand are carried over; untouched ones take the newly parsed value.
    void GwPlot::applyParseLabel() {
        commitLabels();
        for (auto &vt : variantTracks) {
            if (vt.type == HGW::TrackType::IMAGES) continue;
            auto &kept = inputLabels[vt.labelName].items;
            for (auto it = kept.begin(); it != kept.end();) {
                const Utils::Label &l = it->second;
                if (!l.clicked && l.savedDate.empty() && l.comment.empty()) it = kept.erase(it);
                else ++it;
            }
        }
        seenLabels.clear();
        reopenVariantTracks();
        if (currentVarTrack != nullptr && liveVariantIndex >= 0) {
            currentVarTrack->iterateToIndex(liveVariantIndex + 1);
        }
        imageCache.clear();
        imageCacheQueue.clear();
        processed = false;
        redraw = true;
    }

    void GwPlot::reopenVariantTracks() {
        std::vector<HGW::GwVariantTrack> old;
        old.swap(variantTracks);
        currentVarTrack = nullptr;
        for (auto &v : old) {
            if (v.vcf.cacheStdin || v.path == "-") {
                // Standard input can not be read again: apply the labels to what was read
                auto it = inputLabels.find(v.labelName);
                if (it != inputLabels.end()) {
                    *v.inputLabels = it->second;
                    for (auto &l : v.multiLabels) {
                        const Utils::Label *saved = v.inputLabels->find(l.chrom, l.pos, l.variantId, l.alleles);
                        if (!saved) continue;
                        const std::string alleles = l.alleles, genotypes = l.genotypes;
                        l = *saved;
                        l.alleles = alleles;
                        l.genotypes = genotypes;
                    }
                    v.serial = HGW::GwVariantTrack::nextSerial();
                }
                variantTracks.push_back(v);
                continue;
            }
            addVariantTrack(v.path, v.blockStart, false, false);
            variantTracks.back().labelName = v.labelName;
        }
        // the old tracks are gone: never leave the current-track pointer on one of them
        currentVarTrack = variantTracks.empty() ? nullptr
                        : &variantTracks[std::clamp(variantFileSelection, 0, (int)variantTracks.size() - 1)];
    }

    bool GwPlot::labelsWouldBeLost() {
        return Utils::labelEdits != labelEditsSaved && !saveLabels();
    }

    std::string GwPlot::labelText() {
        std::string dateStr = Utils::dateTime();
        std::ostringstream f;
        f << Utils::LABEL_FILE_HEADER;
        auto byPosition = [](const Utils::Label* a, const Utils::Label* b) {
            return a->chrom != b->chrom ? a->chrom < b->chrom : a->pos != b->pos ? a->pos < b->pos
                 : a->variantId != b->variantId ? a->variantId < b->variantId : a->alleles < b->alleles;
        };
        ankerl::unordered_dense::set<std::string> openNames;
        for (auto &vf: variantTracks) {
            const bool images = vf.type == HGW::TrackType::IMAGES;
            openNames.insert(images ? vf.path : vf.labelName);
            openNames.insert(vf.path);
            // Only variants the user has seen are written: ones shown as a tile or in the alignment
            // view, labelled or commented, or already in the label file that was loaded
            ankerl::unordered_dense::set<std::string> loaded;
            for (size_t i = 0; i < vf.multiLabels.size(); ++i) {
                auto &l = vf.multiLabels[i];
                loaded.insert(Utils::LabelMap::key(l));
                loaded.insert(Utils::LabelMap::key(l.chrom, l.pos, l.variantId, ""));
                if (!(l.visited || l.clicked || !l.comment.empty())) continue;
                std::string fileName = !images ? vf.labelName
                                     : i < vf.image_glob.size() ? vf.image_glob[i].filename().string() : l.sourceFile;
                Utils::saveLabels(l, f, dateStr, fileName);
            }
            // Labels from the loaded label file whose variants have not been read from the variant
            // file yet (it is read lazily) are carried over, so earlier work is never dropped
            if (!vf.inputLabels) continue;
            std::vector<Utils::Label*> pending;
            for (auto &item: vf.inputLabels->items) {
                if (images) openNames.insert(item.second.sourceFile);
                if (!loaded.contains(item.first)) pending.push_back(&item.second);
            }
            std::sort(pending.begin(), pending.end(), byPosition);
            for (auto* l: pending) {
                std::string fileName = images || l->sourceFile == vf.path ? l->sourceFile : vf.labelName;
                Utils::saveLabels(*l, f, dateStr, fileName);
            }
        }
        // Labels of variant files that are not open: closed since, or only named in the label file
        std::vector<std::string> closed;
        for (const auto &file : inputLabels) {
            if (!openNames.contains(file.first)) closed.push_back(file.first);
        }
        std::sort(closed.begin(), closed.end());
        for (const auto &name : closed) {
            std::vector<Utils::Label*> rows;
            for (auto &item : inputLabels[name].items) rows.push_back(&item.second);
            std::sort(rows.begin(), rows.end(), byPosition);
            for (auto* l : rows) {
                std::string fileName = l->sourceFile.empty() ? name : l->sourceFile;
                Utils::saveLabels(*l, f, dateStr, fileName);
            }
        }

        return f.str();
    }

    bool GwPlot::saveLabels() {
        if (outLabelFile.empty()) return false;
        const std::string content = labelText(), path = Parse::tilde_to_home(outLabelFile);
        std::error_code ec;
        const bool exists = std::filesystem::exists(path, ec);
        if (exists && labelsSaved == path + "\n" + content) {
            labelEditsSaved = Utils::labelEdits;
            return true;
        }
        // A label file from an earlier session that was not loaded is about to be replaced: keep a copy
        if (exists && labelsSaved.rfind(path + "\n", 0) != 0
            && std::none_of(labelFilesRead.begin(), labelFilesRead.end(), [&](const std::string &p) { return Utils::samePath(p, path); })) {
            std::ifstream before(path, std::ios::binary);
            std::stringstream text;
            text << before.rdbuf();
            const std::string was = text.str();
            if (was.find('\n') != std::string::npos && was.find('\n') + 1 < was.size() && was != content) {
                std::filesystem::copy_file(path, path + ".bak", std::filesystem::copy_options::overwrite_existing, ec);
                std::ostream& out = terminalOutput ? std::cerr : outStr;
                if (ec) {
                    out << "Error: " << path << " holds labels that were not loaded, and could not be copied to " << path << ".bak. Labels not saved\n";
                    return false;
                }
                out << "The labels already in " << path << " were kept as " << path << ".bak\n";
            }
        }
        if (!Utils::writeFileAtomic(path, content)) {
            std::ostream& outerr = terminalOutput ? std::cerr : outStr;
            outerr << termcolor::red << "Error:" << termcolor::reset << " could not write the label file " << path << std::endl;
            notices.push({"Your labels are not saved: could not write " + path, path}, 300);  // tried again every minute
            return false;
        }
        labelsSaved = path + "\n" + content;
        labelEditsSaved = Utils::labelEdits;
        return true;
    }

    void GwPlot::addIdeogram(const std::string &path) {
        if (path == "hg19" || path == "hg38" || path == "grch38" || path == "grch37" || path == "t2t" ||
            path == "mm39" || path == "ce11" || path == "danrer11") {
            std::string original_tag = opts.genome_tag;
            opts.genome_tag = path;
            loadIdeogramTag();
            opts.genome_tag = original_tag;
            return;
        }
        ideogram_path = path;
        Themes::readIdeogramFile(path, ideogram, opts.theme);
    }

    void GwPlot::loadIdeogramForAssembly(const std::string& assembly) {
        // Replace the old genome's ideogram; an unknown assembly is left without one
        ideogram.clear();
        ideogram_path.clear();
        std::string source = Ideo::ideogramForAssembly(assembly);
        if (source.empty()) return;
#ifdef __EMSCRIPTEN__
        // htslib can't fetch URLs from the browser render loop; only embedded ideograms load here
        if (Utils::startsWith(source, "http")) return;
#endif
        try {
            addIdeogram(source);
        } catch (...) {
            ideogram.clear();
            ideogram_path.clear();
            return;
        }
        // Follow the open reference's chromosome spelling (chr1 vs 1)
        if (!fai || ideogram.empty()) return;
        for (const auto& kv : ideogram) {
            if (faidx_has_seq(fai, kv.first.c_str())) return;
        }
        std::unordered_map<std::string, std::vector<Ideo::Band>> renamed;
        for (auto& kv : ideogram) {
            std::string name = Utils::startsWith(kv.first, "chr") ? kv.first.substr(3) : "chr" + kv.first;
            if (name == "M" && !faidx_has_seq(fai, "M")) name = "MT";
            else if (name == "chrMT") name = "chrM";
            renamed[name] = std::move(kv.second);
        }
        ideogram = std::move(renamed);
    }

    // The embedded ideogram whose chromosome lengths match the open reference, so a genome
    // opened by path or URL (e.g. igv.org's hg38.fa) still gets its bands; "" when none fits.
    // grch37/grch38 are not tried: loadIdeogramForAssembly follows the reference's chr spelling.
    std::string GwPlot::matchIdeogramToReference() {
        if (!fai) return "";
        auto saved = std::move(ideogram);
        const std::string savedTag = opts.genome_tag;
        std::string found;
        for (const char* tag : {"hg38", "hg19", "t2t", "mm39", "danrer11", "ce11"}) {
            ideogram.clear();
            opts.genome_tag = tag;
            if (!loadIdeogramTag()) continue;
            int checked = 0, matched = 0;
            for (const auto& kv : ideogram) {
                int end = 0;
                for (const auto& band : kv.second) end = std::max(end, band.end);
                std::string name = kv.first;
                if (!faidx_has_seq(fai, name.c_str())) {
                    name = Utils::startsWith(name, "chr") ? name.substr(3) : "chr" + name;
                    if (!faidx_has_seq(fai, name.c_str())) continue;
                }
                ++checked;
                if (std::abs((long long) faidx_seq_len(fai, name.c_str()) - end) <= 1) ++matched;
            }
            if (checked >= 3 && matched * 10 >= checked * 9) {
                found = tag;
                break;
            }
        }
        ideogram = std::move(saved);
        opts.genome_tag = savedTag;
        return found;
    }

    bool GwPlot::loadIdeogramTag() {
        const unsigned char* ptr;
        size_t size = 0;
        bool good = false;
        if (opts.genome_tag == "hg19") {
            Ideo::get_hg19_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        } else if (opts.genome_tag == "hg38") {
            Ideo::get_hg38_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        } else if (opts.genome_tag == "t2t") {
            Ideo::get_t2t_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        } else if (opts.genome_tag == "grch37") {
            Ideo::get_hg19_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, true);
            good = true;
        } else if (opts.genome_tag == "grch38") {
            Ideo::get_hg38_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, true);
            good = true;
        } else if (opts.genome_tag == "mm39") {
            Ideo::get_mm39_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        } else if (opts.genome_tag == "ce11") {
            Ideo::get_ce11_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        } else if (opts.genome_tag == "danrer11") {
            Ideo::get_danrer11_cytoBand_bed(ptr, size);
            Themes::readIdeogramData(ptr, size, ideogram, opts.theme, false);
            good = true;
        }
        return good;
    }

    void GwPlot::addFilter(std::string &filter_str) {
        Parse::Parser p = Parse::Parser(outStr);
        if (p.set_filter(filter_str, bams.size(), regions.size()) > 0) {
            filters.push_back(std::move(p));
        }
    }

    void GwPlot::setLabelChoices(std::vector<std::string> &labels) {
        labelChoices = labels;
    }

    void GwPlot::setVariantSite(std::string &chrom, long start, std::string &chrom2, long stop) {
        this->clearCollections();
        this->regions.clear();
        const long first = std::min(start, stop), last = std::max(start, stop);  // a breakend's mate may come first
        bool isTrans = chrom != chrom2;
        if (!isTrans && last - first <= opts.split_view_size) {
            regions.resize(1);
            regions[0].chrom = chrom;
            regions[0].start = (1 > first - opts.pad) ? 1 : first - opts.pad;
            regions[0].end = last + opts.pad;
            regions[0].markers = {{first, last}};
            if (opts.tlen_yscale) {
                opts.max_tlen = last - first;
            }
        } else {
            regions.resize(2);
            regions[0].chrom = chrom;
            regions[0].start = (1 > start - opts.pad) ? 1 : start - opts.pad;
            regions[0].end = start + opts.pad;
            regions[0].markers = {{start, start}};
            regions[1].chrom = chrom2;
            regions[1].start = (1 > stop - opts.pad) ? 1 : stop - opts.pad;
            regions[1].end = stop + opts.pad;
            regions[1].markers = {{stop, stop}};
            if (opts.tlen_yscale) {
                opts.max_tlen = 1500;
            }
        }
    }

    // Why a session can not be opened, or "" when it can
    std::string GwPlot::sessionProblem(mINI::INIStructure &s) {
        if (!s.has("data") || !s.has("show")) return "session file is missing 'data' or 'show' headings";
        if (s["show"].has("bundle") && s["show"].has("bundle_folder")) {
            std::map<std::string, std::string> files;
            for (const auto &item : s["data"]) files[item.first] = item.second;
            std::string folder = s["show"]["bundle_folder"];
            Bundle::restore(files, s["show"]["bundle"], folder);
            s["show"]["bundle_folder"] = folder;
            for (const auto &item : files) s["data"][item.first] = item.second;
        }
        const std::string genome = s["data"].has("genome_path") ? s["data"]["genome_path"] : "";
        if (!genome.empty() && !Utils::isRemote(genome) && !std::filesystem::exists(genome)) {
            return "the session's reference genome was not found: " + genome;
        }
        return "";
    }

    // Opens a session file in place of what is open. Nothing changes if it can not be used
    void GwPlot::openSession(const std::string &path) {
        mINI::INIStructure s;
        mINI::INIFile file(path);
        if (!file.read(s)) throw std::runtime_error("could not read " + path);
        const std::string problem = sessionProblem(s);
        if (!problem.empty()) throw std::runtime_error(problem);
        opts.session_file = path;
        opts.seshIni = s;
        opts.getOptionsFromSessionIni(opts.seshIni);
        opts.theme.setAlphas();
        Themes::applyImGuiTheme(opts.theme);
        loadSession();
        fetchRefSeqs();
    }

    // read tracks and data from session, other options already read IniOptions::getOptionsFromSessionIni
    void GwPlot::loadSession() {
        mINI::INIFile file(opts.session_file);
        file.read(opts.seshIni);
        const std::string problem = sessionProblem(opts.seshIni);
        if (!problem.empty()) throw std::runtime_error(problem);
        bundlePath = opts.seshIni["show"].has("bundle") ? opts.seshIni["show"]["bundle"] : "";
        bundleFolder = opts.seshIni["show"].has("bundle_folder") ? opts.seshIni["show"]["bundle_folder"] : "";
        commitLabels();  // of the files closed below: they are still saved
        if (undo) undo->clear();
        reference = opts.seshIni["data"]["genome_path"];
        opts.genome_tag = opts.seshIni["data"]["genome_tag"];
        if (opts.seshIni["data"].has("ideogram_path")) {
            if (std::filesystem::exists(opts.seshIni["data"]["ideogram_path"])) {
                addIdeogram(opts.seshIni["data"]["ideogram_path"]);
            } else {
                std::cerr << "Ideogram file does not exists: " << opts.seshIni["data"]["ideogram_path"] << std::endl;
            }
        } else {
            loadIdeogramTag();
        }
        if (opts.seshIni["data"].has("mode")) {
            mode = (opts.seshIni["data"]["mode"] == "tiled") ? Show::TILED : Show::SINGLE;
        }
        if (opts.seshIni["show"].has("sort")) {
            if (opts.seshIni["show"]["sort"] == "none") {
//                sortReadsBy = SortType::NONE;  // todo
            } else if (opts.seshIni["show"]["sort"] == "strand") {
//                sortReadsBy = SortType::STRAND;
            } else if (opts.seshIni["show"]["sort"] == "hap") {
//                sortReadsBy = SortType::HP;
            }
        }
        if (!reference.empty()) {
            if (fai != nullptr) {
                fai_destroy(fai);
                fai = nullptr;
            }
#ifdef __EMSCRIPTEN__
            std::string resolved = resolve_genome_path(reference);
            if (!resolved.empty()) {
                if (resolved != reference) reference = resolved;
                fai = fai_load(reference.c_str());
                if (fai == nullptr)
                    std::cerr << "Warning: fai_load failed for " << reference << std::endl;
                else
                    std::cout << "Genome:  " << reference << std::endl;
            } else {
                std::cerr << "Warning: could not mount remote genome, continuing without reference" << std::endl;
            }
#else
            fai = resolveTwoBitReference(reference, opts.ini_path) ? fai_load_quiet(reference.c_str()) : nullptr;
            if (fai == nullptr) {
                std::cerr << "Error: reference genome could not be opened " << reference << std::endl;
                notify("The reference genome of this session could not be opened: " + reference, reference, "Open reference", "load");
                reference.clear();
            } else {
                std::cout << "Genome:  " << reference << std::endl;
            }
#endif
        }

        if (opts.seshIni.has("labelling") && opts.seshIni["labelling"].has("labels")) {
            std::vector<std::string> labels = Utils::split_keep_empty_str(opts.seshIni["labelling"]["labels"], ',');
            setLabelChoices(labels);
        }

        clearCollections();
        for (auto &bm: bams) { hts_close(bm); }
        for (auto &hd: headers) { bam_hdr_destroy(hd); }
        for (auto &idx: indexes) { hts_idx_destroy(idx); }
        bam_paths.clear();
        tracks.clear();
        regions.clear();
        filters.clear();
        variantTracks.clear();
        currentVarTrack = nullptr;
        markers.clear();
        regionSelection = 0;
        bams.clear();
        hiddenBams.clear();
        headers.clear();
        indexes.clear();
        collections.clear();
        std::vector<std::string> bamKeys;
        std::vector<std::string> trackKeys;  // the [data] key each opened track came from
        std::vector<std::string> notFound;
        for (const auto &item: opts.seshIni["data"]) {
            if (Utils::startsWith(item.first, "ideogram") || Utils::startsWith(item.first, "genome")) {
                continue;
            }
            bool maybe_online = Utils::isRemote(item.second);
            if (!maybe_online && !std::filesystem::exists(item.second)) {
                std::cerr << item.first << " data file does not exists: " << item.second << std::endl;
                notFound.push_back(std::filesystem::path(item.second).filename().string());
                continue;
            }
            if (Utils::startsWith(item.first, "track") && askForIndex(item.second, true, true)) continue;
            if (Utils::startsWith(item.first, "var") && askForIndex(item.second, false, false)) continue;
            try {
            if (Utils::startsWith(item.first, "bam")) {
                bam_paths.push_back(item.second);
                bamKeys.push_back(item.first);
            } else if (Utils::startsWith(item.first, "track")) {
                tracks.emplace_back(HGW::GwTrack());
                tracks.back().track_label_parser_rules = opts.track_label_parser_rules;
                tracks.back().open(item.second, true);
                tracks.back().setPaint(tracks.back().isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
                tracks.back().variant_distance = &opts.variant_distance;
                trackKeys.push_back(item.first);
            } else if (Utils::startsWith(item.first, "region")) {
                std::string rgn = item.second;
                regions.push_back(Utils::parseRegion(rgn));
            } else if (Utils::startsWith(item.first, "var")) {
                std::string v = item.second;
                addVariantTrack(v, 0, false, true);
            }
            } catch (...) {  // the rest of the session is still worth opening
                if (Utils::startsWith(item.first, "track") && tracks.size() > trackKeys.size()) tracks.pop_back();
                std::cerr << "Warning: could not open " << item.first << " of the session: " << item.second << std::endl;
                notify("Could not open " + item.second + ", from the session", item.second);
            }
        }
        if (!notFound.empty()) {
            std::string names;
            for (size_t i = 0; i < notFound.size() && i < 4; ++i) names += (i ? ", " : "") + notFound[i];
            if (notFound.size() > 4) names += " and " + std::to_string(notFound.size() - 4) + " more";
            notify("The session has files that were not found: " + names);
        }

        if (mode == Show::TILED && variantTracks.empty()) {
            mode = Show::SINGLE;
        }

        size_t count = 0;
        for (const auto &item: opts.seshIni["show"]) {
            try {
                if (Utils::startsWith(item.first, "region")) {
                    std::string rgn = item.second;
                    regions.push_back(Utils::parseRegion(rgn));
                } else if (Utils::startsWith(item.first, "mode")) {
                    mode = (item.second == "tiled") ? Show::TILED : Show::SINGLE;
                } else if (Utils::startsWith(item.first, "var") && count < variantTracks.size()) {
                    const int first = std::max(0, std::stoi(item.second));
                    variantTracks[count].iterateToIndex(first + (opts.number.x * opts.number.y));
                    variantTracks[count].blockStart = first;
                    count += 1;
                }
            } catch (...) {
                std::cerr << "Warning: " << item.first << " of the session was not understood: " << item.second << std::endl;
            }
        }
        if (opts.seshIni["show"].has("column_widths")) {
            const auto widths = Utils::split(opts.seshIni["show"]["column_widths"], ',');
            if (widths.size() == regions.size()) {
                for (size_t i = 0; i < regions.size(); ++i) {
                    try {
                        const float w = std::stof(widths[i]);
                        regions[i].widthWeight = (std::isfinite(w) && w > 0) ? w : 1.0f;
                    } catch (...) {
                        regions[i].widthWeight = 1.0f;
                    }
                }
                normalizeRegionWeights();  // sessions saved with pixel widths
            }
        }

        fonts.setTypeface(opts.font_str, opts.font_size);
        fonts.setOverlayHeight(monitorScale);  // setTypeface sets the unscaled size; HiDPI screens need it scaled

        auto sessionBams = bam_paths;
        bam_paths.clear();
        for (size_t i = 0; i < sessionBams.size(); ++i) {
            if (askForIndex(sessionBams[i], true, true) || !addBam(sessionBams[i])) continue;
            if (opts.seshIni["show"].has("bam_hidden" + bamKeys[i].substr(3)))
                hiddenBams.insert(headers.back());
            const std::string heightKey = "bam_height" + bamKeys[i].substr(3);
            if (opts.seshIni["show"].has(heightKey)) {
                try {
                    const float w = std::stof(opts.seshIni["show"][heightKey]);
                    if (std::isfinite(w) && w > 0) bam_height_weights[bam_paths.back()] = w;
                } catch (...) {}
            }
            if (opts.seshIni["show"].has("bam_fit" + bamKeys[i].substr(3)) &&
                    opts.seshIni["show"]["bam_fit" + bamKeys[i].substr(3)] == "1")
                bam_fit.insert(bam_paths.back());
        }
        if (opts.seshIni.has("commands")) {
            // Older sessions list commands that switch a display option on or off. The option itself is
            // saved too, so giving the command again would undo it
            static const std::set<std::string> toggles = {"edges", "egdes", "expand-tracks", "soft-clips", "sc", "mm",
                                                          "mismatches", "ins", "insertions", "indels", "mods"};
            std::vector<std::string> commands;
            for (auto &item: opts.seshIni["commands"]) {
                if (!toggles.count(item.second.substr(0, item.second.find(' ')))) commands.push_back(item.second);
            }
            for (const auto &c : commands) {
                inputText = c;
                commandProcessed();
            }
        }

        auto& show = opts.seshIni["show"];
        auto showInt = [&show](const char* key, int fallback) {
            if (!show.has(key)) return fallback;
            try { return std::stoi(show[key]); } catch (...) { return fallback; }
        };
        // Hidden tracks, and track heights, saved as track_heightN beside the trackN data key
        for (size_t i = 0; i < tracks.size() && i < trackKeys.size(); ++i) {
            tracks[i].hidden = show.has("track_hidden" + trackKeys[i].substr(5));
            tracks[i].scrollRows = show.has("track_scroll" + trackKeys[i].substr(5));
            const std::string scaleKey = "track_scale" + trackKeys[i].substr(5);
            if (show.has(scaleKey)) tracks[i].setScale(show[scaleKey]);
            const std::string key = "track_height" + trackKeys[i].substr(5);
            if (!show.has(key)) continue;
            try {
                const double frac = std::stod(show[key]);
                if (frac > 0.0 && frac < 1.0) tracks[i].height_fraction = frac;
            } catch (...) {}
        }

        for (size_t i = 0; i < regions.size(); ++i) {
            const std::string key = "sort" + std::to_string(i);
            if (!show.has(key)) continue;
            int option = 0, pos = 0;
            if (std::sscanf(show[key].c_str(), "%d:%d", &option, &pos) == 2) {
                regions[i].sortOption = static_cast<Utils::SortType>(option);
                // Not one of ours: a tag sort holds the name of its tag
                if (Utils::isTagSort(regions[i].sortOption) && !Utils::isTagName(Utils::sortTag(regions[i].sortOption)))
                    regions[i].sortOption = Utils::SortType::NONE;
                regions[i].sortPos = pos;
            }
        }
        // The variant file and variant on show. The old pointer belonged to the tracks cleared above.
        currentVarTrack = nullptr;
        liveVariantIndex = -1;
        mouseOverTileIndex = 0;
        variantFileSelection = 0;
        if (!variantTracks.empty()) {
            variantFileSelection = std::clamp(showInt("selected_file", 0), 0, (int)variantTracks.size() - 1);
            currentVarTrack = &variantTracks[variantFileSelection];
            auto& vt = *currentVarTrack;
            if (mode == Show::SINGLE && vt.type != HGW::TrackType::IMAGES) {
                const int open = showInt("open_variant", -1);
                if (open >= 0) {
                    vt.iterateToIndex(open + 1);  // the file is read lazily
                    if (regions.empty()) {
                        openVariantInAlignmentView(open);
                    } else if (open < (int)vt.multiLabels.size()) {
                        liveVariantIndex = open;  // keep the saved regions, which may have been zoomed or moved
                        vt.multiLabels[open].visited = true;
                    }
                } else if (regions.empty()) {
                    showVariantFileInAlignmentView();
                }
            }
        }
        imageCache.clear();
        imageCacheQueue.clear();
        processed = false;
        if (opts.seshIni["general"].has("window_position")) {
            Utils::Dims pos = Utils::parseDimensions(opts.seshIni["general"]["window_position"]);
            if (window) glfwSetWindowPos(window, pos.x, pos.y);
        }
//        glfwSetWindowSize(window, opts.dimensions.x, opts.dimensions.y);
//        windowResize(opts.dimensions.x, opts.dimensions.y);
        redraw = true;
    }

    // Commands that bring back what a session has no option for
    std::vector<std::string> GwPlot::sessionCommands() const {
        std::vector<std::string> out;
        for (const auto &f : filters) out.push_back("filter " + f.filter_str);
        for (const auto &t : tracks) {
            if (t.kind == HGW::FType::INTRON && t.bamIndex >= 0) {
                out.push_back(std::string("introns ") + (t.sashimi ? "sashimi " : "bars ") + std::to_string(t.bamIndex));
            }
            if (t.kind == HGW::FType::MOTIF) out.push_back("motif " + t.motif + " stay");
            if (t.kind != HGW::FType::ROI || regions.empty()) continue;
            for (const auto &chrom : t.allBlocks) {
                for (const auto &b : chrom.second.data) {
                    std::string c = "roi " + b.chrom + ":" + std::to_string(b.start) + "-" + std::to_string(b.end);
                    if (!b.name.empty()) c += " " + b.name;
                    if (b.colour != 0) {
                        char hex[16];
                        std::snprintf(hex, sizeof(hex), " #%06X%02X", b.colour & 0xFFFFFF, b.colour >> 24);
                        c += hex;
                    }
                    out.push_back(c);
                }
            }
        }
        for (const auto &m : markers) {
            out.push_back("marker " + m.chrom + ":" + std::to_string(m.start) + "-" + std::to_string(m.end));
        }
        if (!opts.colour_by_tag.empty()) out.push_back("colour-by " + opts.colour_by_tag);
        if (opts.sync_regions) out.push_back("sync-regions on");
        if (!target_qname.empty()) out.push_back("find " + target_qname);
        return out;
    }

    void GwPlot::saveSession(const std::string &output_session = "") {
        // Leaving GW with nothing open (e.g. the genome chooser was closed) keeps the previous
        // session, so it can still be offered next time
        if (output_session.empty() && reference.empty() && bam_paths.empty() && variantTracks.empty()) return;
        std::vector<std::string> track_paths;
        std::vector<std::pair<std::string, std::string>> extraShow;
        for (const auto &item: tracks) {
            if (item.kind != HGW::FType::ROI && item.kind != HGW::FType::INTRON && item.kind != HGW::FType::MOTIF) {  // those are saved as commands
                if (item.height_fraction > 0.0) {  // a height set by dragging or track-height
                    extraShow.emplace_back("track_height" + std::to_string(track_paths.size()),
                                           std::to_string(item.height_fraction));
                }
                if (item.hidden) extraShow.emplace_back("track_hidden" + std::to_string(track_paths.size()), "1");
                if (item.scrollRows) extraShow.emplace_back("track_scroll" + std::to_string(track_paths.size()), "1");
                if (item.scale != HGW::GwTrack::Scale::Auto) {
                    extraShow.emplace_back("track_scale" + std::to_string(track_paths.size()), item.scaleText());
                }
                track_paths.push_back(item.path);
            }
        }
        for (int i = 0; i < (int)bam_paths.size(); ++i) {
            if (bamHidden(i)) extraShow.emplace_back("bam_hidden" + std::to_string(i), "1");
            if (bamHeightWeight((int)i) != 1.0f) {
                char buf[32];
                std::snprintf(buf, sizeof(buf), "%.4g", (double)bamHeightWeight((int)i));
                extraShow.emplace_back("bam_height" + std::to_string(i), buf);
            }
            if (bamFit(i)) extraShow.emplace_back("bam_fit" + std::to_string(i), "1");
        }
        for (size_t i = 0; i < regions.size(); ++i) {
            if (regions[i].sortOption == Utils::SortType::NONE) continue;
            extraShow.emplace_back("sort" + std::to_string(i), std::to_string((int)regions[i].sortOption) + ":" + std::to_string(regions[i].sortPos));
        }
        const Show shownMode = (mode == Show::SETTINGS) ? last_mode : mode;
        if (!variantTracks.empty() && variantFileSelection >= 0 && variantFileSelection < (int)variantTracks.size()) {
            extraShow.emplace_back("selected_file", std::to_string(variantFileSelection));
            if (shownMode == Show::SINGLE && liveVariantIndex >= 0) {
                extraShow.emplace_back("open_variant", std::to_string(liveVariantIndex));
            }
        }
        std::vector<std::pair<std::string, int>> variant_paths_info;
        for (const auto &item: variantTracks) {
            variant_paths_info.push_back({item.path, item.blockStart});
        }
        std::vector<std::string> commands = sessionCommands();
        int xpos = 0, ypos = 0, windX = opts.dimensions.x, windY = opts.dimensions.y;
        if (window) {
            glfwGetWindowPos(window, &xpos, &ypos);
            glfwGetWindowSize(window, &windX, &windY);
        }
        // Files unpacked from a bundle are gone once GW closes
        const auto unpacked = [this](const std::string &path) { return !bundleFolder.empty() && Utils::startsWith(path, bundleFolder); };
        if (unpacked(reference) || std::any_of(bam_paths.begin(), bam_paths.end(), unpacked) || std::any_of(track_paths.begin(), track_paths.end(), unpacked)
            || std::any_of(variantTracks.begin(), variantTracks.end(), [&](const HGW::GwVariantTrack &v) { return unpacked(v.path); })) {
            extraShow.emplace_back("bundle", bundlePath);
            extraShow.emplace_back("bundle_folder", bundleFolder);
        }
        opts.saveCurrentSession(reference, ideogram_path, bam_paths, track_paths, regions, variant_paths_info,
                                commands, output_session, (int)shownMode, xpos, ypos, monitorScale, windX, windY, 0,  // todo sortReadBy
                                extraShow);
    }

    int GwPlot::startUI(GrDirectContext *sContext, SkSurface *sSurface, int delay, std::vector<std::string> &extra_commands) {
        Notices::setWindow(&notices);
        indexing.canAsk = true;
        if (!opts.session_file.empty() && reference.empty()) {
            std::cout << "Loading session: " << opts.session_file << std::endl;
            loadSession();
        }
        if (terminalOutput) {
            std::cout << "\nType" << termcolor::green << " '/help'" << termcolor::reset << " for more info\n";
        } else {
            outStr << "Type '/help' for more info\n";
        }

#if !defined(__EMSCRIPTEN__)
        Term::startVersionCheck();
#endif
        showUIOverlay = true;
        fonts.setOverlayHeight(monitorScale);
        vCursor = glfwCreateStandardCursor(GLFW_VRESIZE_CURSOR);
        hCursor = glfwCreateStandardCursor(GLFW_HRESIZE_CURSOR);
	    normalCursor = glfwCreateStandardCursor(GLFW_ARROW_CURSOR);

        fetchRefSeqs();

        opts.theme.setAlphas();
        GLFWwindow *wind = this->window;

        if (!indexing.files.empty()) {
            indexing.commands = extra_commands;
        } else if (!extra_commands.empty()) {
            for (const auto& command: extra_commands) {
                inputText = command;
                commandProcessed();
            }
        }

        // Changes made from here on can be undone. Nothing is recorded until the first one
        if (!remoteCommand) undo = std::make_shared<Undo::History>(this);

        if (mode == Show::SINGLE) {
            printRegionInfo();
        } else {
            mouseOverTileIndex = 0;
            bboxes = tileBoundingBoxes();
            if (terminalOutput) {
                std::cout << termcolor::magenta << "File    " << termcolor::reset
                          << variantTracks[variantFileSelection].path << "\n";
            } else {
                outStr << "File    " << variantTracks[variantFileSelection].path << "\n";
            }
        }
        bool wasResized = false;
        bool pending_settings_close = false;
        redraw = true;
        processed = false;
        glfwSwapInterval(1);
        std::chrono::high_resolution_clock::time_point autoSaveTimer = std::chrono::high_resolution_clock::now();

#ifdef __EMSCRIPTEN__
        return startUIwasm(sContext, sSurface, wind, delay, autoSaveTimer);
#endif

        while (true) {
            if (glfwWindowShouldClose(wind) || triggerClose) {
                if (quitConfirmed || !labelsWouldBeLost()) break;
                glfwSetWindowShouldClose(wind, GLFW_FALSE);
                triggerClose = false;
                quitPending = true;
                requestUiWake(ImGui::GetTime());
            }

            // Deferred settings-close: applied at the top of the frame so the GW render
            // below sees the restored mode and redraws the scene in the same pass.
            if (pending_settings_close) {
                pending_settings_close = false;
                mode = last_mode;
                opts.editing_underway = false;
                processed = false;
                redraw = true;
            }

            if (delay > 0) {
                // --delay: frames start at least this many ms apart, so a slow remote link is not
                // sent frames faster than it can carry them. Input that arrives meanwhile is
                // handled together in the next frame. (Sleeping the full delay on every pass,
                // as before, delayed each of the frames a click needs, without capping anything.)
                static double lastFrameStart = 0;
                const double wait = lastFrameStart + delay / 1000.0 - glfwGetTime();
                if (wait > 0) std::this_thread::sleep_for(std::chrono::duration<double>(wait));
                lastFrameStart = glfwGetTime();
            }

            if (resizeTriggered && std::chrono::duration_cast<std::chrono::milliseconds>(
                    std::chrono::high_resolution_clock::now() - resizeTimer) > 100ms) {
                redraw = true;
                processed = false;
                wasResized = true;
                setGlfwFrameBufferSize();
                setScaling();
                bboxes = tileBoundingBoxes();

                resizeTriggered = false;

#if !defined(OLD_SKIA) || OLD_SKIA == 0
                GrGLFramebufferInfo framebufferInfo;
                framebufferInfo.fFBOID = 0;
                framebufferInfo.fFormat = GL_RGBA8;

                auto backendRenderTarget = GrBackendRenderTargets::MakeGL(
                        fb_width,
                        fb_height,
                        0,        // sampleCnt
                        0,        // stencilBits
                        framebufferInfo
                );

                if (!backendRenderTarget.isValid()) {
                    std::cerr << "Error: backendRenderTarget was invalid" << std::endl;
                    glfwTerminate();
                    std::exit(-1);
                }

                SkSurfaceProps props(0, kUnknown_SkPixelGeometry);
                sSurface->unref();  // drawn on the old size of the window; the context is kept
                sSurface = SkSurfaces::WrapBackendRenderTarget(
                        sContext,
                        backendRenderTarget,
                        kBottomLeft_GrSurfaceOrigin,
                        kRGBA_8888_SkColorType,
                        nullptr,
                        &props
                ).release();

                if (!sSurface) {
                    std::cerr
                            << "Error: sSurface could not be initialized (nullptr). The frame buffer format needs changing\n";
                    std::exit(-1);
                }

                auto imageInfo = SkImageInfo::MakeN32Premul(fb_width, fb_height);
                rasterSurface = SkSurfaces::Raster(imageInfo);
#else
                GrGLFramebufferInfo framebufferInfo;
                framebufferInfo.fFBOID = 0;
                framebufferInfo.fFormat = GL_RGBA8;
                GrBackendRenderTarget backendRenderTarget(fb_width, fb_height, 0, 0, framebufferInfo);

                if (!backendRenderTarget.isValid()) {
                    std::cerr << "ERROR: backendRenderTarget was invalid" << std::endl;
                    glfwTerminate();
                    std::exit(-1);
                }

                sSurface->unref();
                sSurface = SkSurface::MakeFromBackendRenderTarget(sContext,
                                                                  backendRenderTarget,
                                                                  kBottomLeft_GrSurfaceOrigin,
                                                                  kRGBA_8888_SkColorType,
                                                                  nullptr,
                                                                  nullptr).release();
                if (!sSurface) {
                    std::cerr
                            << "ERROR: sSurface could not be initialized (nullptr). The frame buffer format needs changing\n";
                    std::exit(-1);
                }

                rasterSurface = SkSurface::MakeRasterN32Premul(fb_width, fb_height);
#endif
                rasterCanvas = rasterSurface->getCanvas();
                rasterSurfacePtr = &rasterSurface;

                imageCache.clear();
                imageCacheQueue.clear();
                clearZoomCache();
                tracksLayoutDirty = true;  // re-derive track heights after the resize
                resizeTimer = std::chrono::high_resolution_clock::now();

            }
            if (std::chrono::duration_cast<std::chrono::milliseconds>(
                    std::chrono::high_resolution_clock::now() - autoSaveTimer) > 1min) {
                saveLabels();
                autoSaveTimer = std::chrono::high_resolution_clock::now();
            }

            bool uiRedraw = false;
            const bool sceneRedraw = uiFrame([&]() {
                uiWakeAt = 0;
                prepareImGui(pending_settings_close);
            }, uiRedraw);
            if (sceneRedraw) {
                if (mode == Show::SINGLE) {
                    drawScreen();
                } else if (mode == Show::TILED) {
//                    drawTiles(sSurface->getCanvas(), sContext, sSurface);
                    drawTiles();
                    printIndexInfo();
                }
            }
            if (!resizeTriggered) {
                drawOverlay(sSurface->getCanvas());
            } else {
                // The back buffer is undefined after a swap on most Linux drivers, so it is
                // always painted in full before ImGui draws over it
                sSurface->getCanvas()->drawPaint(opts.theme.bgPaint);
            }
            sContext->flush();
            useMultisample();
            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
            sharePicture(sceneRedraw);
            // ImGui changed GL state behind Skia's back (texture bindings, pixel store, ...)
            sContext->resetContext();
            redraw = uiRedraw;
            glfwSwapBuffers(window);
            if (remoteDisplay) {
                // Over 'ssh -X/-Y' a swap just queues the whole frame for the X server and returns.
                // Without waiting, frames drawn for mouse motion pile up in the ssh and X buffers
                // faster than they reach the screen, and the window lags further and further
                // behind until it looks frozen. Asking the X server for the pointer is a round
                // trip, answered only after the frame ahead of it, so one frame is in flight at most.
                double cx, cy;
                glfwGetCursorPos(window, &cx, &cy);
            }
            if (redraw) {
                glfwPostEmptyEvent();
            }
            // While ImGui has the mouse or keyboard, draw a couple more frames after each input so
            // clicks, hover highlights and popups settle, then keep waking briefly for a second for
            // hover tooltips, and after that wait for the next event. Redrawing nonstop instead
            // kept a CPU busy, and over 'ssh -X/-Y' sent the whole window across the network
            // several times a second, so input lagged by seconds.
            {
                const ImGuiIO& io = ImGui::GetIO();
                const double now = ImGui::GetTime();
                if (uiHadInput) {
                    uiLastInput = now;
                    uiSettleFrames = 2;
                }
                if (io.WantCaptureMouse || io.WantCaptureKeyboard) {
                    double wake = 0;
                    if (uiSettleFrames > 0) {
                        --uiSettleFrames;
                        glfwPostEmptyEvent();
                    } else if (now - uiLastInput < 1.0 && !remoteDisplay) {
                        // hover delays and tooltips. Not over 'ssh -X/-Y', where each of these
                        // frames sends the whole window and the next click waits behind them:
                        // tooltips there appear with the next pointer move instead.
                        wake = now + 0.15;
                    } else if (io.WantTextInput && !remoteDisplay) {
                        wake = now + 0.6;   // the text cursor's blink
                    }
                    if (wake > 0 && (uiWakeAt == 0 || wake < uiWakeAt)) uiWakeAt = wake;
                }
            }

            // One extra frame after the first scene is drawn (needed on Wayland). Only once:
            // frameId stays 1 until the scene is redrawn, so posting on every pass kept the loop
            // spinning until the first interaction (and, over 'ssh -X', the network busy).
            static bool wokeAfterFirstScene = false;
            if (frameId == 1 && !wokeAfterFirstScene) {
                wokeAfterFirstScene = true;
                glfwPostEmptyEvent();
            }

            if (uiWakeAt > 0) {  // an overlay is fading: wake for its next frame
                glfwWaitEventsTimeout(std::max(0.005, uiWakeAt - ImGui::GetTime()));
            } else {
                glfwWaitEvents();
            }

            while (imageCacheQueue.size() > 100) {
                imageCacheQueue.pop_front();
            }
            if (imageCache.size() > 1000) {
                imageCache.clear();
            }

        }
        indexing.stop();
        saveLabels();
        saveSession();
        if (wasResized) {
            // no idea why, but unless exit is here then we get an abort error if we return to main. Something to do with lifetime of backendRenderTarget?
            if (terminalOutput) {
                std::cerr << "\nGw finished\n";
            }
            exit(EXIT_SUCCESS);
        }

        return 1;
    }

#ifdef __EMSCRIPTEN__
    int GwPlot::startUIwasm(GrDirectContext* sContext, SkSurface* sSurface, GLFWwindow* wind,
                            int delay,
                            std::chrono::high_resolution_clock::time_point autoSaveTimer) {
        Notices::setWindow(&notices);
        // Local struct keeps all per-frame state alive beyond the stack frame.
        // Being inside a GwPlot member function, the non-capturing lambda below
        // inherits full private-member access per C++ [expr.prim.lambda].
        struct WasmState {
            GwPlot*          plot{nullptr};
            GrDirectContext* sCtx{nullptr};
            SkSurface*       sSurf{nullptr};
            GLFWwindow*      wind{nullptr};
            bool             pending_settings_close{false};
            bool             wasResized{false};
            int              delay{0};
            std::chrono::high_resolution_clock::time_point autoSaveTimer;
        };
        static WasmState s_ws;
        s_ws = WasmState{this, sContext, sSurface, wind, false, false, delay, autoSaveTimer};

        // Non-capturing lambda → implicitly convertible to a plain C function pointer.
        static auto wasm_cb = [](void* arg) noexcept {
            WasmState& s  = *static_cast<WasmState*>(arg);
            GwPlot*    p  = s.plot;
            GrDirectContext*& sCtx  = s.sCtx;
            SkSurface*&       sSurf = s.sSurf;

            // Process a bounded batch. New DOM events only append while reads
            // are suspended; they cannot re-enter HTSlib or change its iterator.
            for(size_t remaining=std::min<size_t>(128,wasmInputEvents.size());remaining;--remaining) {
                auto event=wasmInputEvents.front();wasmInputEvents.pop_front();
                if(event.plot!=p)continue;
                switch(event.type) {
                    case 0:p->keyPress(event.a,event.b,event.c,event.d);break;
                    case 1:p->commandChar(event.a);break;
                    case 2:case 3:
                        p->replayingInput=true;p->replayX=event.x;p->replayY=event.y;
                        if(event.type==2)p->mouseButton(event.a,event.b,event.c);
                        else{p->replayLeftState=event.a;p->mousePos(event.x,event.y);}
                        p->replayingInput=false;break;
                    case 4:p->scrollGesture(event.x,event.y);break;
                    case 5:p->pointerEvent("cancel",0,0,0,0,0,0);break;
                }
            }

            // Browser-host commands execute inside GW's normal frame callback,
            // so lazy File reads can suspend through the same Asyncify stack.
            char* browserCommand = reinterpret_cast<char*>(EM_ASM_PTR({
                if(!Module.gwCommandQueue || !Module.gwCommandQueue.length || Module.gwDrawing) return 0;
                Module.gwActiveCommand=Module.gwCommandQueue.shift();
                var text=Module.gwActiveCommand.text;
                var bytes=lengthBytesUTF8(text)+1;var ptr=_malloc(bytes);
                stringToUTF8(text,ptr,bytes);return ptr;
            }));
            if(browserCommand) {
                std::string command(browserCommand); std::free(browserCommand);
                std::ostringstream output;
                try {
                    if(command.rfind("__gw_online ",0)==0){
                        if(EM_ASM_INT({return Module.gwOnlineCancelled?1:0;}))throw std::runtime_error("Cancelled");
                        auto entries=Online::parseCatalogue(command.substr(12),true);
                        if(entries.empty()||entries.size()>16)throw std::runtime_error("Expected 1..16 online resources");
                        Online::openGroup(p,entries,EM_ASM_INT({return Module.gwOnlineAsTrack?1:0;}),EM_ASM_INT({return Module.gwOnlineCheckAssembly?1:0;}),false,EM_ASM_INT({return Module.gwOnlineAsTable?1:0;}));
                    }else{
                        // 'help', and 'load' alone, open a window if they can. A script wants the text instead
                        const Help::Command* asked=Help::findCommand(command);
                        const bool textOnly=asked && (std::string(asked->name)=="help" || command=="load") && EM_ASM_INT({return Module.gwActiveCommand.textOnly?1:0;});
                        const bool overlay=p->showUIOverlay;
                        if(textOnly)p->showUIOverlay=false;
                        Commands::run_command_map(p,command,output);
                        if(textOnly)p->showUIOverlay=overlay;
                    }
                }
                catch(const std::runtime_error& error) {output << "Error: " << error.what();}
                catch(...) {output << "Error: could not complete browser command";}
                p->processed=false;p->redraw=true;
                // Before the reply, so a host's snapshot() right after a command sees its result
                publishBrowserState(p);
                const auto result=output.str();
                EM_ASM({if(Module.gwCompleteCommand)Module.gwCompleteCommand(UTF8ToString($0));},result.c_str());
            }

            // Non-blocking — glfwWaitEvents() would stall the browser event loop.
            glfwPollEvents();

            if (glfwWindowShouldClose(s.wind) || p->triggerClose) {
                emscripten_cancel_main_loop();
                return;
            }

            if (s.pending_settings_close) {
                s.pending_settings_close = false;
                p->mode = p->last_mode;
                p->opts.editing_underway = false;
                p->processed = false;
                p->redraw = true;
            }

            // Resize: update layout geometry and rebuild the Skia render surface.
            // The WebGL backbuffer auto-resizes with canvas.width/canvas.height,
            // but the Skia GrBackendRenderTarget must be explicitly re-created.
            if (p->resizeTriggered && std::chrono::duration_cast<std::chrono::milliseconds>(
                    std::chrono::high_resolution_clock::now() - p->resizeTimer) > 100ms) {
                p->redraw    = true;
                p->processed = false;
                s.wasResized = true;
                p->setGlfwFrameBufferSize();  // reads new fb_width/fb_height from canvas

                // Resize GL viewport to match new canvas dimensions.
                glViewport(0, 0, p->fb_width, p->fb_height);

                // Recreate the Skia GPU surface at the new dimensions.
                {
                    GrGLFramebufferInfo fbInfo;
                    fbInfo.fFBOID  = 0;
                    fbInfo.fFormat = GL_RGBA8;
                    auto newTarget = GrBackendRenderTargets::MakeGL(
                            p->fb_width, p->fb_height, 0, 0, fbInfo);
                    SkSurfaceProps props(0, kUnknown_SkPixelGeometry);
                    SkSurface* newSurf = SkSurfaces::WrapBackendRenderTarget(
                            sCtx, newTarget, kBottomLeft_GrSurfaceOrigin,
                            kRGBA_8888_SkColorType, nullptr, &props).release();
                    if (newSurf) {
                        if (sSurf) sSurf->unref();
                        sSurf = newSurf;
                    }
                }

                // Recreate the CPU raster surface for off-screen drawing.
                auto newInfo = SkImageInfo::MakeN32Premul(p->fb_width, p->fb_height);
                p->rasterSurface    = SkSurfaces::Raster(newInfo);
                p->rasterCanvas     = p->rasterSurface->getCanvas();
                p->rasterSurfacePtr = &p->rasterSurface;

                p->setScaling();
                p->bboxes = p->tileBoundingBoxes();
                p->resizeTriggered = false;
                p->resizeTimer     = std::chrono::high_resolution_clock::now();
                p->tracksLayoutDirty = true;  // re-derive track heights after the resize
                p->imageCache.clear();
                p->imageCacheQueue.clear();
                p->clearZoomCache();
            }

            if (std::chrono::duration_cast<std::chrono::milliseconds>(
                    std::chrono::high_resolution_clock::now() - s.autoSaveTimer) > 1min) {
                p->saveLabels();
                s.autoSaveTimer = std::chrono::high_resolution_clock::now();
            }

            // Complete variant-list/detail reads before touching the WebGL backbuffer.
            // Asyncify can return control to the browser while those reads are pending.
            bool uiRedraw = false;
            const bool sceneRedraw = p->uiFrame([&]() { p->prepareImGui(s.pending_settings_close); }, uiRedraw);
            if (sceneRedraw) {
                if (p->mode == Show::SINGLE) {
                    p->drawScreen();
                } else if (p->mode == Show::TILED) {
                    p->drawTiles();
                    p->printIndexInfo();
                }
            }
            if (!p->resizeTriggered) {
                p->drawOverlay(sSurf->getCanvas());
            } else {
                sSurf->getCanvas()->drawPaint(p->opts.theme.bgPaint);
            }
            sCtx->flush();
            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
            sCtx->resetContext();  // ImGui changed GL state behind Skia's back
            p->redraw = uiRedraw;
            glfwSwapBuffers(s.wind);
            publishBrowserState(p, p->redraw || p->resizeTriggered);


            while (p->imageCacheQueue.size() > 100) { p->imageCacheQueue.pop_front(); }
            if (p->imageCache.size() > 1000)         { p->imageCache.clear(); }
        };

        // 0 fps → driven by requestAnimationFrame.
        // simulate_infinite_loop=1 → Emscripten never returns from startUIwasm.
        emscripten_set_main_loop_arg(wasm_cb, &s_ws, 0, 1);
        return 1;  // unreachable; silences -Wreturn-type
    }
#endif  // __EMSCRIPTEN__

    // Replaces the regions on show. The reads held belong to the old ones
    void GwPlot::showRegions(const std::vector<Utils::Region> &r) {
        clearCollections();
        regions = r;
        regionSelection = 0;
        processed = false;
        redraw = true;
    }

    // The list of regions may have moved in memory, or lost some, since the reads were loaded
    void GwPlot::relinkCollections() {
        for (size_t i = collections.size(); i-- > 0;) {
            auto &cl = collections[i];
            if (cl.regionIdx >= 0 && cl.regionIdx < (int)regions.size()) {
                cl.region = &regions[cl.regionIdx];
            } else {
                cl.clear();
                collections.erase(collections.begin() + (long)i);
            }
        }
        if (regionSelection >= (int)regions.size()) regionSelection = 0;
    }

    void GwPlot::clearCollections() {
//        regions.clear();
        for (auto &cl: collections) {
            if (cl.ownsBamPtrs) {
                for (auto &a: cl.readQueue) {
                    bam_destroy1(a.delegate);
                }
            }
        }
        collections.clear();
    }

    // Views at or beyond low_memory are drawn without holding their reads, unless linking needs them
    bool GwPlot::streamsReads(int regionLen) const {
        return regionLen >= opts.low_memory && opts.link_op == 0 && !holdReads;
    }

    void GwPlot::streamReads(Segs::ReadCollection &cl, SkCanvas *canvas) {
        cl.keepIntrons = std::any_of(tracks.begin(), tracks.end(), [&](const HGW::GwTrack &t) {
            return t.kind == HGW::FType::INTRON && t.bamIndex == cl.bamIdx;
        });
        if (opts.threads == 1) {
            HGW::iterDraw(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx],
                          &regions[cl.regionIdx], (bool) opts.max_coverage,
                          filters, opts, canvas, fonts, bam_paths, ctx);
        } else {
            HGW::iterDrawParallel(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx],
                                  opts.threads, &regions[cl.regionIdx], (bool) opts.max_coverage,
                                  filters, opts, canvas, fonts, pool, bam_paths, ctx);
        }
    }

    void GwPlot::processBam() {  // collect reads, calc coverage and find y positions on plot
        if (processed) {
            return;
        }
        const int parse_mods_threshold = (opts.parse_mods) ? opts.mods_qual_threshold : 0;
        int idx = 0;
        for (auto &cl: collections) {
            for (auto &aln: cl.readQueue) {
                bam_destroy1(aln.delegate);
            }
            cl.readQueue.clear();
            cl.bufferedStart = cl.bufferedEnd = cl.bufferedTid = -1;
            cl.covArr.clear();
            cl.mmVector.clear();
            cl.levelsStart.clear();
            cl.levelsEnd.clear();
            cl.linked.clear();
            cl.sortLevels.clear();
            cl.fitUsed = 0;  // a new view fits its own depth
            cl.sampledCov.clear();
            cl.coverageOnlyView = false;
            cl.resetDrawState();
        }
        const int shownBams = visibleBams();
        if (collections.size() != shownBams * regions.size()) {
            collections.resize(shownBams * regions.size());
        }

        for (int i = 0, slot = -1; i < (int) bams.size(); ++i) {
            if (bamHidden(i)) continue;
            ++slot;
            htsFile *b = bams[i];
            sam_hdr_t *hdr_ptr = headers[i];
            hts_idx_t *index = indexes[i];

            for (int j = 0; j < (int) regions.size(); ++j) {
                Utils::Region * reg = &regions[j];

                collections[idx].bamIdx = i;
                collections[idx].slot = slot;
                collections[idx].rows = slot < (int)panes.size() ? panes[slot].rows : 0;  // before packing
                if (slot < (int)panes.size() && fitApplies(i, reg->end - reg->start)) {
                    // Packed straight to the fit capacity, so setScaling has no second pass to do
                    collections[idx].rows = collections[idx].fitCap = fitCapacity(panes[slot].readH);
                }
                collections[idx].name = bamLabel(i);  // slots move when panes change
                collections[idx].regionIdx = j;
                collections[idx].region = &regions[j];
                if (collections[idx].skipDrawingReads) {
                    continue;
                }
                if (coverageOnly(*reg)) {  // beyond max-view: sampled coverage, no reads
                    collections[idx].coverageOnlyView = true;
                    if (opts.max_coverage) sampleCoverage(collections[idx], i);
                    samMaxY = opts.ylim;
                    idx += 1;
                    continue;
                }
                if (opts.max_coverage) {
                    collections[idx].covArr.resize(reg->end - reg->start + 1, 0);
                }
                if (opts.snp_threshold > reg->end - reg->start) {
                    collections[idx].makeEmptyMMArray();
                } else if (!collections[idx].mmVector.empty()) {
                    collections[idx].mmVector.clear();
                }

                if (!streamsReads(reg->end - reg->start)) {

                    HGW::collectReadsAndCoverage(collections[idx], b, hdr_ptr, index, opts.threads, reg,
                                                 (bool) opts.max_coverage, filters, pool, parse_mods_threshold,
                                                 opts.soft_clip_threshold > 0);

                    int sort_state = Segs::getSortCodes(collections[idx], hdr_ptr, opts, pool, reg);
                    int maxY = Segs::findY(collections[idx], collections[idx].readQueue, opts.link_op, opts,
                                           false, sort_state);
                    samMaxY = maxY;
                } else {
                    samMaxY = opts.ylim;
                }

                idx += 1;
            }
        }

        if (shownBams == 0) {
            collections.resize(regions.size());
            for (int j = 0; j < (int) regions.size(); ++j) {
                collections[idx].bamIdx = -1;
                collections[idx].slot = 0;
                collections[idx].name.clear();
                collections[idx].regionIdx = j;
                collections[idx].region = &regions[j];
                idx += 1;
            }
        }
        if (!pendingHighlightQname.empty()) {
            target_qname = pendingHighlightQname;
            pendingHighlightQname.clear();
        }
        // The selected read stays marked when the reads are loaded again (a refresh clears it)
        if (!target_qname.empty()) highlightQname();
        Menu::PangenomeView::remarkReads(this);  // and so do the reads of the path chosen in the Pangenome window
        if (pendingReveal.regionIdx >= 0) {
            const PendingReveal wanted = std::move(pendingReveal);
            pendingReveal = PendingReveal{};
            revealAlignment(wanted.regionIdx, wanted.qname, wanted.pos);
        }
    }

    bool GwPlot::bamHidden(int bamIdx) const {
        return bamIdx >= 0 && bamIdx < (int)headers.size() && hiddenBams.count(headers[bamIdx]) > 0;
    }

    int GwPlot::visibleBams() const {
        return (int)bams.size() - (int)hiddenBams.size();
    }

    bool GwPlot::trackHidden(const HGW::GwTrack &trk) const {
        return trk.hidden || (trk.kind == HGW::FType::INTRON && bamHidden(trk.bamIndex));
    }

    void GwPlot::refreshHidden() {
        tracksLayoutDirty = true;
        clickedIdx = -1;  // an index into collections
        clearZoomCache();  // holds collections laid out as before
        for (auto &cl : collections) cl.resetDrawState();
        imageCache.clear();
        imageCacheQueue.clear();
        processed = false;
        redraw = true;
    }

    void GwPlot::setBamHidden(int bamIdx, bool hide) {
        if (bamIdx < 0 || bamIdx >= (int)bams.size() || hide == bamHidden(bamIdx)) return;
        // Only this file's collections come and go; the others keep their scroll position
        auto removeCollections = [this](int idx) {
            for (auto &cl : collections) {
                if (cl.bamIdx == idx) cl.clear();
            }
            collections.erase(std::remove_if(collections.begin(), collections.end(),
                                             [idx](const Segs::ReadCollection &cl) { return cl.bamIdx == idx; }),
                              collections.end());
        };
        removeCollections(-1);  // placeholders, drawn when there are no alignments to show
        if (hide) {
            hiddenBams.insert(headers[bamIdx]);
            removeCollections(bamIdx);
        } else {
            hiddenBams.erase(headers[bamIdx]);
            auto it = std::find_if(collections.begin(), collections.end(),
                                   [bamIdx](const Segs::ReadCollection &cl) { return cl.bamIdx > bamIdx; });
            std::vector<Segs::ReadCollection> added(regions.size());
            for (size_t j = 0; j < regions.size(); ++j) {
                added[j].bamIdx = bamIdx;
                added[j].regionIdx = (int)j;
                added[j].region = &regions[j];
            }
            collections.insert(it, std::make_move_iterator(added.begin()), std::make_move_iterator(added.end()));
        }
        refreshHidden();
    }

    void GwPlot::setTrackHidden(int trackIdx, bool hide) {
        if (trackIdx < 0 || trackIdx >= (int)tracks.size() || tracks[trackIdx].hidden == hide) return;
        tracks[trackIdx].hidden = hide;
        refreshHidden();
    }

    void GwPlot::resetCollectionRegionPtrs() {
        for (auto& cl: collections) {
            cl.region = &regions[cl.regionIdx];
        }
    }

    void GwPlot::windowSize(int &w, int &h) {
        if (remoteDisplay && winW > 0 && winH > 0) { w = winW; h = winH; return; }
        if (!window) { w = fb_width; h = fb_height; return; }  // GLFW may stop the program over one that is not there
        glfwGetWindowSize(window, &w, &h);
        winW = w; winH = h;
    }

    void GwPlot::cursorPos(double &x, double &y) {
        if (remoteDisplay && cursorKnown) { x = cursorX; y = cursorY; return; }
        if (!window) { x = y = 0; return; }
        glfwGetCursorPos(window, &x, &y);
    }

    // How far a window (in points: pixels over the screen's own scale) is past laptop size: 0 up to
    // 1600 x 950, 1 for one that fills a 27 inch 2560 x 1440 screen, and on up from there
    static float windowRoom(float w, float h) {
        return std::clamp(std::min((w - 1600.0f) / 800.0f, (h - 950.0f) / 350.0f), 0.0f, 3.0f);
    }

    float GwPlot::wantedUiScale(float &room) const {
        room = 1;
        if (remoteCommand) return uiScale > 0 ? uiScale : 1;  // the server lays out the plot
        const float w = (float)fb_width / displayScale, h = (float)fb_height / displayScale;
        const float fixed = uiScale > 0 ? uiScale : opts.ui_scale;
        const float t = fixed > 0 ? windowRoom(w / fixed, h / fixed) : windowRoom(w, h);
        // In steps, so that dragging the window's edge does not redraw all text at every pixel
        auto step = [](float v) { return std::round(v * 20.0f) / 20.0f; };
        room = 1.0f + step(0.35f * std::min(t, 1.0f));
        return fixed > 0 ? fixed : 1.0f + step(0.25f * t);
    }

    int GwPlot::systemFontSize() {
        if (!window || drawToBackWindow || remoteCommand) return Themes::defaultFontSize;
        static float ratio = 0;  // asked once: it can take running a program
        if (ratio <= 0) {
            bool scaleHasText = true;
#if defined(GLFW_PLATFORM_WAYLAND) && !defined(__EMSCRIPTEN__)
            scaleHasText = glfwGetPlatform() != GLFW_PLATFORM_WAYLAND;
#elif defined(_GLFW_WAYLAND) || defined(USE_WAYLAND)
            scaleHasText = false;
#endif
            ratio = remoteDisplay ? 1.0f : Themes::systemTextRatio(scaleHasText);
        }
        return std::clamp((int)std::lround(Themes::defaultFontSize * ratio), 6, 48);
    }

    void GwPlot::syncDisplaySettings() {
        if (!window || drawToBackWindow || remoteCommand || fb_width <= 0) return;
        if (opts.system_font_size) opts.font_size = systemFontSize();
        const bool text = fonts.fontTypefaceSize != opts.font_size;
        float room = 1;
        const bool scale = std::fabs(displayScale * wantedUiScale(room) - monitorScale) > 1e-3f || room != roomy;
        if (!text && !scale) return;
        if (text) fonts.setTypeface(opts.font_str, opts.font_size);
        setGlfwFrameBufferSize();
        tracksLayoutDirty = true;
        imageCache.clear();
        imageCacheQueue.clear();
        clearZoomCache();
        setScaling();
        bboxes = tileBoundingBoxes();
        setDrawContext(ctx);
        processed = false;
        redraw = true;
    }

    void GwPlot::setGlfwFrameBufferSize() {
        if (!drawToBackWindow) {
            float xscale = 1;
            float yscale = 1;
            glfwGetWindowContentScale(window, &xscale, &yscale);
            displayScale = std::fmax(xscale, (float)1);  // we assume xscale and yscale are the same
            glfwGetFramebufferSize(window, &fb_width, &fb_height);
            monitorScale = displayScale * wantedUiScale(roomy);
            if (monitorScale > 1) {
                opts.theme.lcBright.setStrokeWidth(monitorScale);
            }
        } else {
            monitorScale = displayScale = roomy = 1;
//            glfwGetFramebufferSize(window, &fb_width, &fb_height);
        }
        gap = monitorScale * 10 * roomy;
        fonts.setOverlayHeight(monitorScale);
    }

    void GwPlot::setImageSize(int width, int height) {
        fb_width = width;
        fb_height = height;
        gap = monitorScale * 10 * roomy;
        fonts.setOverlayHeight(monitorScale);
    }

    int GwPlot::resizeCanvas(int width, int height) {
        opts.dimensions.x = width;
        opts.dimensions.y = height;
        setImageSize(width, height);
        int bytes = makeRasterSurface();
        // As a window resize does (the UI loops in this file), except setScaling: the
        // collections may still point at regions changed since the last draw, and the next
        // draw (processed = false) rebuilds them and then sets the scaling itself.
        bboxes = tileBoundingBoxes();
        tracksLayoutDirty = true;  // re-derive track heights for the new size
        imageCache.clear();
        imageCacheQueue.clear();
        clearZoomCache();
        processed = false;
        redraw = true;
        return bytes;
    }

    double GwPlot::trackFraction(const HGW::GwTrack &trk) const {
        if (trk.height_fraction > 0.0) {
            return trk.height_fraction;
        }
        // Same default as the track-height command and track manager. With no BAMs the
        // shares are normalised in computeTrackHeights, so this scale only matters once
        // alignments are opened, when the tracks should take tab_track_height of the view.
        return opts.tab_track_height / std::max((double)tracks.size(), 1.0);
    }

    int GwPlot::bamCovMax(int bamIdx) const {
        if (bamIdx < 0 || bamIdx >= (int)bam_paths.size()) return 0;
        auto it = bam_cov_max.find(bam_paths[bamIdx]);
        return it == bam_cov_max.end() ? 0 : it->second;
    }

    void GwPlot::setBamCovMax(int bamIdx, int value) {
        if (bamIdx < 0 || bamIdx >= (int)bam_paths.size()) return;
        if (value > 0) bam_cov_max[bam_paths[bamIdx]] = value;
        else bam_cov_max.erase(bam_paths[bamIdx]);
        for (auto &cl : collections) cl.resetDrawState();
        imageCache.clear();
        imageCacheQueue.clear();
        redraw = true;
    }

    float GwPlot::tracksTop() const {
        // Below the panes: at the foot of the page, which is pageExtra below the window's
        return std::fmax((float)fb_height - sliderSpace + pageExtra - pageScroll - totalTabixY, refSpace - pageScroll);
    }

    void GwPlot::clipToPage(SkCanvas *canvas) const {
        if (!pageScrollEnabled()) return;
        canvas->clipRect(SkRect::MakeLTRB(0, pageViewTop(), (float)drawingWidth(), pageViewBottom()), false);
    }

    bool GwPlot::pageFitsInMemory() const {
        // A page more than four windows tall, or over 256 MB, is drawn straight to the window
        // raster instead: each scroll step then redraws the reads in view
        const double h = (double)fb_height + pageExtra;
        return h <= 4.0 * fb_height + 1 && (double)fb_width * h * 4.0 <= 256.0 * 1024 * 1024;
    }

    bool GwPlot::usePageCanvas() {
        if (!pageScrollEnabled() || pageExtra <= 0 || !pageFitsInMemory() || fb_width <= 0 || fb_height <= 0) return false;
        const int w = fb_width, h = fb_height + (int)pageExtra;
        if (!pageSurface || pageSurface->width() != w || pageSurface->height() != h) {
#if !defined(OLD_SKIA) || OLD_SKIA == 0
            pageSurface = SkSurfaces::Raster(SkImageInfo::MakeN32Premul(w, h));
#else
            pageSurface = SkSurface::MakeRasterN32Premul(w, h);
#endif
            pageSurfaceValid = false;
            if (!pageSurface) return false;
        }
        if (!pageSurfaceValid || imageCacheQueue.empty()) {
            // Nothing kept, or a full redraw (the layout may have moved): draw every collection afresh
            pageSurface->getCanvas()->drawPaint(opts.theme.bgPaint);
            for (auto &cl : collections) cl.resetDrawState();
            pageSurfaceValid = true;
        }
        return true;
    }

    void GwPlot::copyPageToWindow(SkCanvas *canvas) {
        // The page rows in view, pixel for pixel: pageScroll and pageExtra are whole pixels
        SkPixmap page;
        if (!pageSurface || !pageSurface->peekPixels(&page)) return;
        const int top = (int)std::ceil(pageViewTop()), bottom = (int)std::floor(pageViewBottom());
        const int w = std::min(drawingWidth(), page.width());
        const int y0 = top + (int)pageScroll;
        if (bottom <= top || w <= 0 || y0 < 0 || y0 + (bottom - top) > page.height()) return;
        SkPixmap rows;
        if (page.extractSubset(&rows, SkIRect::MakeXYWH(0, y0, w, bottom - top))) {
            canvas->writePixels(rows.info(), rows.addr(), rows.rowBytes(), 0, top);
        }
    }

    void GwPlot::setPageScroll(float y) {
        y = std::clamp(std::round(y), 0.0f, std::fmax(pageExtra, 0.0f));
        if (std::fabs(y - pageScroll) < 0.5f) return;
        pageScroll = y;
        if (pageScrollEnabled() && pageExtra > 0 && pageFitsInMemory() && pageSurfaceValid) {
            // The page raster keeps the reads: the next frame copies a different slice of it
            setScaling();
            redraw = true;
            if (window) glfwPostEmptyEvent();
        } else {
            layoutChanged();  // everything below the reference rows moves; the cached frame is stale
        }
    }

    float GwPlot::trackTopOf(int trackIdx) const {
        float top = tracksTop();
        for (int i = 0; i < trackIdx && i < (int)tracks.size(); ++i) {
            top += tracks[i].px_height;
        }
        return top;
    }

    int GwPlot::trackLevelAt(int trackIdx, int regionIdx, float y) const {
        if (trackIdx < 0 || trackIdx >= (int)tracks.size() || regionIdx < 0 || regionIdx >= (int)regions.size()
                || trackIdx >= (int)regions[regionIdx].featureLevels.size()) {
            return 0;
        }
        const int nLevels = std::max(regions[regionIdx].featureLevels[trackIdx], 1);
        // Feature rows sit above any genotype bands
        const Drawing::TrackRowLayout rows = Drawing::trackRowLayout(trackTopOf(trackIdx),
                                                                     tracks[trackIdx].px_height - tracks[trackIdx].genotypePx,
                                                                     nLevels, fonts.overlayHeight, gap, monitorScale,
                                                                     tracks[trackIdx].scrollRows, tracks[trackIdx].scrollPx);
        return Drawing::trackRowAt(rows, y, nLevels);
    }

    float GwPlot::trackScrollRange(int trackIdx) const {
        if (trackIdx < 0 || trackIdx >= (int)tracks.size()) return 0;
        const auto &t = tracks[trackIdx];
        if (!t.scrollRows || t.px_height <= 0) return 0;
        return std::fmax(t.contentPx - float(t.px_height - t.genotypePx), 0.0f);
    }

    bool GwPlot::scrollTrackRows(int trackIdx, float dy) {
        const float range = trackScrollRange(trackIdx);
        if (range <= 0) return false;
        auto &t = tracks[trackIdx];
        const float next = std::clamp(std::fmin(t.scrollPx, range) + dy, 0.0f, range);
        if (next == t.scrollPx) return false;
        t.scrollPx = next;
        redraw = true;  // the reads are unchanged, so processed stays as it is
        return true;
    }

    // Derives each annotation track's pixel height from its height_fraction. Only
    // called when one of the cached inputs changed, so this must always recompute from
    // scratch (never scale px_height in place) to keep the clamp from compounding.
    void GwPlot::computeTrackHeights(float availableHeight) {
        float nbams = (float)visibleBams();
        float nTracks = 0;
        for (auto &item : tracks) {
            item.px_height = 0;
            if (!trackHidden(item)) ++nTracks;
        }
        if (nTracks == 0) {
            totalTabixY = 0;
        } else {
            // Each track gets its own height
            double fracSum = 0;
            for (auto &item : tracks) {
                if (trackHidden(item)) continue;
                fracSum += trackFraction(item);
            }
            // With no alignments the tracks are the whole view: treat the fractions as
            // relative shares so the panel always fills the space below the reference.
            // Otherwise fractions set while BAMs were open leave a gap at the top, and
            // the panel no longer starts where the borders and dividers expect it.
            const bool fill = (nbams == 0);
            totalTabixY = 0;
            for (auto &item : tracks) {
                if (trackHidden(item)) continue;
                double frac = !fill ? trackFraction(item)
                            : (fracSum > 0 ? trackFraction(item) / fracSum : 1.0 / nTracks);
                item.px_height = (float)(availableHeight * frac);
                if (!fill && roomy > 1 && item.height_fraction <= 0) {
                    // A large window has space for the track's name to sit clear above its features
                    const float clear = 2 * (gap + 2 * fonts.overlayHeight + 3 * monitorScale)
                                        + fonts.overlayHeight + 12 * monitorScale;
                    item.px_height = std::max((float)item.px_height, std::min({clear, (float)item.px_height * 2,
                                                                               availableHeight * 0.35f / nTracks}));
                }
                totalTabixY += item.px_height;
            }
            // Alignment space is only reserved when there are bams to put in it. A page that
            // scrolls keeps the tracks' heights and grows instead (setScaling)
            float reserve = (nbams > 0) ? (MIN_ALIGN_PX * monitorScale) : 0.0f;
            float maxPanel = std::fmax(availableHeight - reserve, 0.0f);
            if (totalTabixY > maxPanel && totalTabixY > 0 && !(pageScrollEnabled() && nbams > 0)) {
                double shrink = maxPanel / totalTabixY;  // keeps each track's relative share
                for (auto &item : tracks) {
                    item.px_height *= shrink;
                }
                totalTabixY = maxPanel;
            }
            tabixY = totalTabixY / nTracks;
        }
        // Refresh the cache here
        tracksLayoutDirty     = false;
        cachedAvailableHeight = availableHeight;
        cachedNbams           = (size_t)nbams;
        cachedNTracks         = tracks.size();
        cachedTabTrackHeight  = opts.tab_track_height;
        cachedMonitorScale    = monitorScale;
        cachedPageScroll      = pageScrollEnabled();
    }

    // sets scaling of y-position for various elements
    void GwPlot::setScaling() {

        if (opts.scale_bar) {
            refSpace = gap + fonts.overlayHeight + gap + fonts.overlayHeight + gap;
        } else {
            refSpace = gap + fonts.overlayHeight + gap;
        }
        topMenuSpace = showUIOverlay ? (gap + fonts.overlayHeight + gap * 0.5f) : 0;
        refSpace += topMenuSpace;
        refSpace += translationHeight();
        commandBarSpace = (showUIOverlay && commandBarVisible) ? topMenuSpace : 0;
        variantChipSpace = 0;
        if (showUIOverlay && mode == Show::SINGLE && liveVariantIndex >= 0 && !variantTracks.empty() &&
            ImGui::GetCurrentContext() != nullptr) {
            variantChipSpace = (ImGui::GetFontSize() + 16.0f) * std::max(1.0f, monitorScale);
        }
        pangenomeSpace = wantPangenomeSpace();
        sliderSpace = gap * 4 + commandBarSpace + variantChipSpace + pangenomeSpace;

        // Calculate available space
        float availableHeight = fb_height - refSpace - sliderSpace;

        // Calculate track heights when flagged or when values change from cache
        float nbams = (float)visibleBams();
        if (tracksLayoutDirty
                || availableHeight       != cachedAvailableHeight
                || (size_t)nbams         != cachedNbams
                || tracks.size()         != cachedNTracks
                || opts.tab_track_height != cachedTabTrackHeight
                || monitorScale          != cachedMonitorScale
                || pageScrollEnabled()   != cachedPageScroll) {
            computeTrackHeights(availableHeight);
        }
        availableHeight -= totalTabixY;
        // Room below each line between alignment files, so neighbouring files don't run together
        bamGap = (nbams > 1) ? gap : 0;
        if (nbams > 1) {
            availableHeight -= bamGap * (nbams - 1);
        }
        // A page taller than the window: every alignment pane keeps at least MIN_PANE_PX, and
        // tracks keep the height they were given, the rest scrolls (see pageScroll)
        const bool hadPageBar = pageExtra > 0 && pageScrollEnabled();
        pageExtra = 0;
        if (pagePinned) {
            // A page the user sized belongs to the files and tracks it was sized for
            int nTracks = 0;
            for (const auto &t : tracks) if (t.px_height > 0) ++nTracks;
            if ((int)nbams != pagePinBams || nTracks != pagePinTracks || !pageScrollEnabled()) {
                pagePinned = false;
                pageGrow = 0;
            }
        }
        if (pageScrollEnabled() && nbams > 0 && pageGrow > 0) {
            pageExtra = std::round(pageGrow);  // the height the user gave the page below the window
            availableHeight += pageExtra;
        }
        if (pageScrollEnabled()) {
            // Each pane keeps MIN_PANE_PX, or once the user has sized the page, room for its coverage
            const float perPane = pagePinned ? MIN_ALIGN_PX * monitorScale : MIN_PANE_PX * std::max(1.0f, monitorScale);
            const float need = (nbams > 0) ? nbams * perPane : 0.0f;
            if (availableHeight < need) {
                const float more = std::ceil(need - availableHeight);  // whole pixels, as the page raster is copied by rows
                pageExtra += more;
                availableHeight += more;
            }
        }
        pageScroll = std::clamp(std::round(pageScroll), 0.0f, pageExtra);
        const float pageTop = refSpace - pageScroll;  // where the first pane starts
        if (hadPageBar != (pageExtra > 0 && pageScrollEnabled())) {
            // The page scroll bar came or went, so the columns are wider or narrower: redraw them
            imageCacheQueue.clear();
            for (auto &cl : collections) cl.resetDrawState();
            redraw = true;
        }
        // Known only now, as the page scroll bar takes width only while the page overflows
        const float availableWidth = (float)drawingWidth();
        const float alignAvail = availableHeight;  // for the panes' shares, below
        if (nbams == 0) {
            covY = 0;
            totalCovY = 0;
            trackY = 0;
        } else if (opts.max_coverage == 0) {
            // Coverage is off - give all available height to alignment tracks.
            covY = 0;
            totalCovY = 0;
            trackY = (availableHeight - fonts.overlayHeight) / nbams;
            if (samMaxY > 0) {
                yScaling = trackY / (double)samMaxY;
                if (yScaling > 1) {
                    yScaling = std::ceil(yScaling);
                }
                if (opts.tlen_yscale) {
                    pH = trackY / (float)opts.ylim;
                    yScaling *= 0.95;
                } else {
                    if (yScaling > 3 * monitorScale) {
                        pH = yScaling - (monitorScale * opts.read_y_gap);
                    } else {
                        pH = yScaling;
                    }
                }
                if (pH > 8) {
                    pH = (float)(int)pH;
                } else if (opts.tlen_yscale) {
                    pH = std::fmax(pH, 8);
                }
            }
        } else if (!opts.alignments) {  // Only coverage, no alignments
            totalCovY = availableHeight;
            covY = totalCovY / nbams;
            yScaling = 0;
            trackY = 0;
            pH = 0;
        } else {
            // Both coverage and alignments
            float covProportion = 0.15f;
            totalCovY = availableHeight * covProportion;
            covY = totalCovY / nbams;

            // Remaining space goes to alignments
            availableHeight -= totalCovY;
            trackY = availableHeight / nbams;

            // Calculate scaling factors
            if (samMaxY > 0) {
                yScaling = trackY / (double)samMaxY;
                // Ensure yScaling is an integer if possible
                if (yScaling > 1) {
                    yScaling = std::ceil(yScaling);
                }
                if (opts.tlen_yscale) {
                    pH = trackY / (float)opts.ylim;
                    yScaling *= 0.95;
                } else {
                    if (yScaling > 3 * monitorScale) {
                        pH = yScaling - (monitorScale * opts.read_y_gap);
                    } else {
                        pH = yScaling;
                    }
                }
                // Scale to pixel boundary
                if (pH > 8) {
                    pH = (float)(int)pH;
                } else if (opts.tlen_yscale) {
                    pH = std::fmax(pH, 8);
                }
            }
        }
        regionWidth = availableWidth / (float)regions.size();
        bamHeight = covY + trackY;

        pointSlop = (tan(0.55) * (yScaling * 0.5));  // radians from vertical; larger gives a longer, pointier arrow
        textDrop = std::fmax(0, (yScaling - fonts.overlayHeight) * 0.5);

        // Region columns, left to right
        regionLefts.resize(regions.size());
        regionWidths.resize(regions.size());
        // Each region takes a share of the width in proportion to its widthWeight. Equal weights
        // (the default) keep the plain equal split.
        bool equalWidths = true;
        double weightSum = 0;
        for (const auto &rgn : regions) {
            weightSum += regionWeight(rgn);
            if (regionWeight(rgn) != regionWeight(regions.front())) equalWidths = false;
        }
        if (equalWidths || weightSum <= 0) {
            for (size_t i = 0; i < regions.size(); ++i) {
                regionLefts[i] = regionWidth * (float)i;
                regionWidths[i] = regionWidth;
            }
        } else {
            double left = 0;
            for (size_t i = 0; i < regions.size(); ++i) {
                const double w = availableWidth * (regionWeight(regions[i]) / weightSum);
                regionLefts[i] = (float)left;
                regionWidths[i] = (float)w;
                left += w;
            }
        }
        // Alignment panes, top to bottom. Each visible file takes a share of the coverage and read
        // areas in proportion to its height weight. Equal weights keep the plain equal split.
        panes.resize((size_t)nbams);
        std::vector<double> paneWeights;
        for (int i = 0; i < (int)bams.size() && paneWeights.size() < panes.size(); ++i) {
            if (!bamHidden(i)) paneWeights.push_back(bamHeightWeight(i));
        }
        paneWeights.resize(panes.size(), 1.0);
        bool equalPanes = true;
        double paneWeightSum = 0;
        for (double w : paneWeights) {
            paneWeightSum += w;
            if (w != paneWeights.front()) equalPanes = false;
        }
        if (equalPanes || paneWeightSum <= 0) {
            for (size_t s = 0; s < panes.size(); ++s) {
                PaneLayout &pane = panes[s];
                pane.top = (float)s * (bamHeight + bamGap) + pageTop;
                pane.readTop = (float)s * (bamHeight + bamGap) + covY + pageTop + ((totalCovY == 0) ? fonts.overlayHeight: 0);
                pane.covH = covY;
                pane.readH = trackY;
                pane.yScaling = yScaling;
                pane.pH = pH;
                pane.pointSlop = pointSlop;
                pane.textDrop = textDrop;
                pane.rows = 0;  // ylim
            }
        } else {
            // Each pane takes a share of the alignment area by weight, but its data is drawn as in the
            // equal split: the same coverage height, row height and read height. A taller pane shows
            // more rows below; a shorter one culls rows from the bottom.
            const float paneTotal = alignAvail - ((opts.max_coverage == 0) ? fonts.overlayHeight : 0);
            const bool reads = trackY > 0;
            float top = pageTop;
            for (size_t s = 0; s < panes.size(); ++s) {
                PaneLayout &pane = panes[s];
                const float paneH = (float)(paneTotal * (paneWeights[s] / paneWeightSum));
                pane.covH = reads ? std::fmin(covY, paneH) : paneH;  // coverage alone fills its pane
                pane.readH = reads ? paneH - pane.covH : 0;
                pane.top = top;
                pane.readTop = top + pane.covH + ((totalCovY == 0) ? fonts.overlayHeight: 0);
                pane.yScaling = yScaling;
                pane.pH = pH;
                pane.pointSlop = pointSlop;
                pane.textDrop = textDrop;
                // Rows in proportion to the equal-split pane, which shows ylim rows
                pane.rows = (reads && !opts.tlen_yscale)
                            ? std::max(1, (int)std::lround((double)opts.ylim * pane.readH / trackY)) : 0;
                top += pane.covH + pane.readH + bamGap;
            }
        }
        // A collection whose row count changed is packed again
        bool repack = false;

        for (auto &cl: collections) {
            const float colW = regionW(cl.regionIdx);
            cl.xScaling = (float)((colW - gap - gap) / ((double)(cl.region->end - cl.region->start)));
            cl.xOffset = regionLeft(cl.regionIdx) + gap;
            if (cl.slot >= 0 && cl.slot < (int)panes.size()) {
                const PaneLayout &pane = panes[cl.slot];
                const double lastPitch = cl.yScaling;  // last frame's, to see if a fitted pitch moved
                cl.yOffset = pane.readTop;
                cl.yPixels = pane.readH + pane.covH;
                cl.paneTop = pane.top;
                cl.covH = pane.covH;
                cl.readH = pane.readH;
                cl.yScaling = pane.yScaling;
                cl.pH = pane.pH;
                cl.pointSlop = pane.pointSlop;
                cl.textDrop = pane.textDrop;
                cl.fitted = false;
                if (fitApplies(cl.bamIdx, cl.region->end - cl.region->start) && pane.readH > gap) {
                    fitCollection(cl, pane, repack);
                    if (cl.yScaling != lastPitch) repack = true;  // a new pitch redraws the whole pane
                } else if (cl.rows != pane.rows) {
                    cl.rows = pane.rows;
                    if (!cl.readQueue.empty()) {
                        // Fewer rows hold fewer groups of a tag sort
                        if (Utils::isTagSort(cl.region->sortOption) && cl.bamIdx >= 0 && cl.bamIdx < (int)headers.size())
                            Segs::getSortCodes(cl, headers[cl.bamIdx], opts, pool, cl.region);
                        cl.levelsStart.clear();
                        cl.levelsEnd.clear();
                        cl.linked.clear();
                        for (auto &a : cl.readQueue) if (a.y != -2) a.y = -1;
                        Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, cl.region->getSortOption());
                        cl.resetDrawState();
                        repack = true;
                    }
                }
            } else {  // no visible alignment file: the collection only carries the region
                cl.yOffset = pageTop + ((totalCovY == 0) ? fonts.overlayHeight: 0);
                cl.yPixels = 0;
                cl.paneTop = pageTop;
                cl.covH = cl.readH = 0;
                cl.yScaling = yScaling;
                cl.pH = pH;
                cl.pointSlop = pointSlop;
                cl.textDrop = textDrop;
            }
            cl.xPixels = colW;

            cl.regionLen = cl.region->end - cl.region->start;
            cl.regionPixels = cl.regionLen * cl.xScaling;

            cl.plotSoftClipAsBlock = cl.regionLen > opts.soft_clip_threshold;
            cl.plotPointedPolygons = cl.regionLen < 50000;
            cl.drawEdges = cl.regionLen < opts.edge_highlights;
        }
        if (repack) {
            imageCacheQueue.clear();
            redraw = true;
        }

        minGapSize = (uint32_t)(drawingWidth() * 0.005);
        setDrawContext(ctx);
        updateInsertionGaps();
    }

    bool GwPlot::collectionsNeedRedrawing() {
        for (auto &cl: collections) {
            if (!cl.skipDrawingCoverage || !cl.skipDrawingReads) {  // keep read and coverage area
                return true;
            }
        }
        return false;
    }

    void GwPlot::drawBackground() {
        rasterCanvas->drawPaint(opts.theme.bgPaint);
    }

    void GwPlot::rememberRecent(const std::string &section, const std::string &value) {
        // Only for people at the window: scripts and image runs leave .gw.ini alone
        if (value.empty() || window == nullptr || remoteCommand || opts.ini_path.empty()) return;
        std::vector<std::string> items = recentItems(section);
        items.erase(std::remove(items.begin(), items.end(), value), items.end());
        items.insert(items.begin(), value);
        if (items.size() > 12) items.resize(12);
        auto &saved = opts.myIni[section];
        saved.clear();
        for (size_t i = 0; i < items.size(); ++i) saved[std::to_string(i)] = items[i];
        opts.saveSettings();
    }

    std::vector<std::string> GwPlot::recentItems(const std::string &section) const {
        std::vector<std::string> items;
        if (!opts.myIni.has(section)) return items;
        const auto &saved = opts.myIni.get(section);
        for (int i = 0; i < 12; ++i) {
            const std::string key = std::to_string(i);
            if (saved.has(key) && !saved.get(key).empty()) items.push_back(saved.get(key));
        }
        return items;
    }

    // Gene and transcript names from an indexed GFF3/GTF, or names (column 4) from an indexed BED
    static void scanFeatureNames(const std::string &path, HGW::FType kind, std::vector<FeatureName> &out) {
        htsFile *fp = hts_open(path.c_str(), "r");
        if (!fp) return;
        kstring_t str = {0, 0, nullptr};
        auto attr = [](const std::string &attrs, const char *key, bool gtf) -> std::string {
            const std::string k = gtf ? std::string(key) + " \"" : std::string(key) + "=";
            size_t p = 0;
            while ((p = attrs.find(k, p)) != std::string::npos) {
                if (p == 0 || attrs[p - 1] == ';' || attrs[p - 1] == ' ') break;
                p += 1;
            }
            if (p == std::string::npos) return "";
            p += k.size();
            const size_t e = attrs.find(gtf ? '"' : ';', p);
            return attrs.substr(p, e == std::string::npos ? std::string::npos : e - p);
        };
        const bool gtf = kind == HGW::GTF_IDX;
        size_t lines = 0;
        while (hts_getline(fp, '\n', &str) >= 0 && ++lines < 20000000) {
            if (str.l == 0 || str.s[0] == '#') continue;
            std::string line(str.s, str.l);
            std::vector<std::string> f = Utils::split(line, '\t');
            if (kind == HGW::BED_IDX) {
                if (f.size() < 4 || f[3].empty()) continue;
                try { out.push_back({f[3], f[0], std::stoi(f[1]), std::stoi(f[2])}); } catch (...) {}
                continue;
            }
            if (f.size() < 9 || (f[2] != "gene" && f[2] != "transcript" && f[2] != "mRNA")) continue;
            int s = 0, e = 0;
            try { s = std::stoi(f[3]) - 1; e = std::stoi(f[4]); } catch (...) { continue; }
            // the gene's name and its ids; a transcript adds its own ids
            const bool isGene = f[2] == "gene";
            std::vector<std::string> keys = {"gene_name", "Name"};
            if (isGene) keys.push_back("gene_id");
            else { keys.push_back("transcript_id"); keys.push_back("transcript_name"); }
            for (const auto &key : keys) {
                std::string v = attr(f[8], key.c_str(), gtf);
                if (!gtf && v.rfind("gene:", 0) == 0) v = v.substr(5);
                if (!v.empty()) out.push_back({v, f[0], s, e});
            }
        }
        free(str.s);
        hts_close(fp);
    }

    // Sorted by name, one entry per name and chromosome spanning all of its records
    static void finishFeatureNames(std::vector<FeatureName> &v) {
        std::sort(v.begin(), v.end(), [](const FeatureName &a, const FeatureName &b) {
            const int c = strcasecmp(a.name.c_str(), b.name.c_str());
            return c != 0 ? c < 0 : a.chrom < b.chrom;
        });
        std::vector<FeatureName> merged;
        merged.reserve(v.size());
        for (auto &f : v) {
            if (!merged.empty() && merged.back().name == f.name && merged.back().chrom == f.chrom) {
                merged.back().start = std::min(merged.back().start, f.start);
                merged.back().end = std::max(merged.back().end, f.end);
            } else {
                merged.push_back(std::move(f));
            }
        }
        v.swap(merged);
    }

    void GwPlot::updateFeatureNames() {
        std::string key;
        for (const auto &t : tracks) key += t.path + "|";
        if (featureNamesJob.valid() &&
            featureNamesJob.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            featureNames = featureNamesJob.get();
        }
        if (key == featureNamesKey) return;
        if (featureNamesJob.valid()) return;  // reading the last set: replacing it would wait for it
        featureNamesKey = key;
        // In-memory tracks are read here, files with an index are scanned in the background
        auto names = std::make_shared<std::vector<FeatureName>>();
        std::vector<std::pair<std::string, HGW::FType>> files;
        for (auto &t : tracks) {
            if (t.kind == HGW::GFF3_IDX || t.kind == HGW::GTF_IDX || t.kind == HGW::BED_IDX) {
                files.emplace_back(t.path, t.kind);
            } else if (t.kind == HGW::BED_NOI || t.kind == HGW::GFF3_NOI || t.kind == HGW::GTF_NOI || t.kind == HGW::BEDPE) {
                for (auto &kv : t.allBlocks) {
                    for (const auto &b : kv.second.data) {
                        if (!b.name.empty()) names->push_back({b.name, b.chrom, b.start, b.end});
                    }
                }
            }
        }
#ifdef __EMSCRIPTEN__
        files.clear();  // no background threads in the browser build
#endif
        featureNamesJob = std::async(files.empty() ? std::launch::deferred : std::launch::async,
                                     [names, files]() {
            for (const auto &f : files) scanFeatureNames(f.first, f.second, *names);
            finishFeatureNames(*names);
            return names;
        });
        if (files.empty()) featureNames = featureNamesJob.get();
    }

    void GwPlot::waitForFeatureNames() {
        updateFeatureNames();
        if (featureNamesJob.valid()) {
            featureNames = featureNamesJob.get();
            updateFeatureNames();  // tracks opened meanwhile
            if (featureNamesJob.valid()) featureNames = featureNamesJob.get();
        }
    }

    const FeatureName* GwPlot::findFeatureName(const std::string &name) const {
        if (!featureNames || name.empty()) return nullptr;
        const auto &v = *featureNames;
        auto it = std::lower_bound(v.begin(), v.end(), name, [](const FeatureName &a, const std::string &n) {
            return strcasecmp(a.name.c_str(), n.c_str()) < 0;
        });
        const FeatureName *found = nullptr;
        for (; it != v.end() && strcasecmp(it->name.c_str(), name.c_str()) == 0; ++it) {
            if (it->name == name) return &*it;  // exact case first
            if (!found) found = &*it;
        }
        return found;
    }

    std::vector<const FeatureName*> GwPlot::featureNamesStartingWith(const std::string &prefix, size_t max) const {
        std::vector<const FeatureName*> out;
        if (!featureNames || prefix.empty()) return out;
        const auto &v = *featureNames;
        auto it = std::lower_bound(v.begin(), v.end(), prefix, [](const FeatureName &a, const std::string &n) {
            return strcasecmp(a.name.c_str(), n.c_str()) < 0;
        });
        for (; it != v.end() && out.size() < max; ++it) {
            if (strncasecmp(it->name.c_str(), prefix.c_str(), prefix.size()) != 0) break;
            if (!out.empty() && out.back()->name == it->name) continue;  // one row per name
            out.push_back(&*it);
        }
        return out;
    }

    void GwPlot::syncLinkedRegions() {
        auto snapshot = [&]() {
            syncSnapshot.clear();
            for (const auto &r : regions) {
                Utils::Region s;
                s.chrom = r.chrom;
                s.start = r.start;
                s.end = r.end;
                syncSnapshot.push_back(s);
            }
        };
        if (!opts.sync_regions || regions.size() < 2 || syncSnapshot.size() != regions.size()) {
            snapshot();
            return;
        }
        int changed = -1;
        for (int i = 0; i < (int) regions.size(); ++i) {
            const auto &r = regions[i], &s = syncSnapshot[i];
            if (r.chrom != s.chrom) { snapshot(); return; }  // a jump elsewhere is not a pan
            if (r.start != s.start || r.end != s.end) {
                if (changed >= 0) { snapshot(); return; }  // more than one moved: nothing to follow
                changed = i;
            }
        }
        if (changed < 0) return;
        const auto &moved = regions[changed], &before = syncSnapshot[changed];
        const double oldW = std::max(1, before.end - before.start), newW = std::max(1, moved.end - moved.start);
        const double ratio = newW / oldW;
        const double shift = ((double) moved.start + moved.end - before.start - before.end) * 0.5;  // same distance in bp
        const bool zoomed = (moved.end - moved.start) != (before.end - before.start);
        for (int i = 0; i < (int) regions.size(); ++i) {
            if (i == changed) continue;
            Utils::Region &r = regions[i];
            const double centre = (r.start + r.end) * 0.5 + shift;
            const double w = std::max(1.0, (r.end - r.start) * ratio);
            const int oldStart = r.start;
            r.start = std::max(0, (int) std::lround(centre - w * 0.5));
            r.end = std::max(r.start + 1, (int) std::lround(r.start + w));
            if (r.start == oldStart && !zoomed) continue;
            fetchRefSeq(r);
            r.featuresInView.clear();
            for (auto &cl : collections) {
                if (cl.regionIdx != i) continue;
                cl.region = &regions[i];
                cl.resetDrawState();
                if (processed && !zoomed && cl.regionLen < opts.low_memory && visibleBams() > 0) {
                    HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx], opts,
                                                (bool) opts.max_coverage, r.start < oldStart, &samMaxY, filters, pool, r);
                } else {
                    processed = false;  // reloaded in full
                }
            }
        }
        imageCacheQueue.clear();
        snapshot();
    }

    void GwPlot::drawScreen(bool force_buffered_reads) {
        visited.follow(*this);
        syncLinkedRegions();
        // Every alignment redraw can reflect visual edits (including track drags).
        // Preserve the alignment frame queue used for partial redraws, but retire
        // all generated variant images so the next tiled view uses current settings.
        if (!variantTracks.empty()) imageCache.clear();
        // The variant open in the alignment view has been seen (see GwPlot::saveLabels)
        if (liveVariantIndex >= 0 && variantFileSelection >= 0 && variantFileSelection < (int)variantTracks.size() &&
            liveVariantIndex < (int)variantTracks[variantFileSelection].multiLabels.size()) {
            variantTracks[variantFileSelection].multiLabels[liveVariantIndex].visited = true;
        }
//        std::chrono::high_resolution_clock::time_point initial = std::chrono::high_resolution_clock::now();
        SkCanvas *canvasR = rasterCanvas;
        canvasR->drawPaint(opts.theme.bgPaint);

        frameId += 1;
        const int shownBams = visibleBams();
        // Where the reads and coverage go: the window raster, or the page-tall raster that keeps
        // them while the page scrolls (see usePageCanvas)
        SkCanvas *body = canvasR;
        bool paged = false;
        if (shownBams == 0 && !regions.empty()) {
            canvasR->drawPaint(opts.theme.bgPaint);
            setScaling();
            if (!regions.empty()) {
                fetchRefSeqs();
            }
        } else {
            if (coverageOnlyStale()) processed = false;
            processBam();  // Reads may be buffered here, or else streamed using the runDrawNoBuffer functions below
            setScaling();
            paged = usePageCanvas();
            if (paged) {
                body = pageSurface->getCanvas();
                body->save();
                body->translate(0, pageScroll);  // window y (scroll applied) to page y
            }

            // Panes scrolled out of view are left for the frame that scrolls them in: their
            // flags say they still need drawing, so a redraw costs what the window shows
            if (pageScrollEnabled() && pageExtra > 0) {
                for (size_t i = 0; i < collections.size(); ++i) {
                    auto &cl = collections[i];
                    if (cl.paneTop > pageViewBottom() || cl.yOffset + cl.readH < pageViewTop()) {
                        if (!cl.skipDrawingCoverage || !cl.skipDrawingReads) {
                            pageDeferred.push_back({i, cl.skipDrawingCoverage, cl.skipDrawingReads});
                            cl.skipDrawingCoverage = cl.skipDrawingReads = true;
                        }
                    }
                }
            }

            SkRect clip;
            if (paged) {
                // The page keeps the reads between frames; clear what other frames draw over
                const float pageTop = refSpace - pageScroll;
                if (totalCovY == 0 && !panes.empty()) {
                    clip.setLTRB(0, pageTop, drawingWidth(), panes.front().readTop);
                    body->drawRect(clip, opts.theme.bgPaint);
                }
                const float bamBottomY = panes.empty() ? pageTop : panes.back().readTop + panes.back().readH;
                clip.setLTRB(0, bamBottomY, drawingWidth(), (float)fb_height + pageExtra);
                body->drawRect(clip, opts.theme.bgPaint);
            } else if (!imageCacheQueue.empty() && !collections.empty()) {  // Draw background image
                Drawing::drawFrameImage(canvasR, imageCacheQueue.back().second);
                // When coverage is off, cl.yOffset is shifted down by overlayHeight; extend
                // the top clear to cover that gap so ghost coverage bars don't linger. Once the
                // page is scrolled, that gap has moved up under the reference rows.
                float topH = refSpace + (totalCovY == 0 && shownBams > 0 ? std::fmax(0.0f, fonts.overlayHeight - pageScroll) : 0);
                clip.setXYWH(0, 0, drawingWidth(), topH);
                canvasR->drawRect(clip, opts.theme.bgPaint);
                // Bottom clear: start exactly where BAM content ends (same formula as topH + bam tracks).
                float bamBottomY = panes.empty() ? topH : std::fmax(topH, panes.back().readTop + panes.back().readH);
                clip.setXYWH(0, bamBottomY, drawingWidth(), fb_height);
                canvasR->drawRect(clip, opts.theme.bgPaint);
            }

            // Update changes parts of image
            for (auto &cl: collections) {
                if (cl.skipDrawingCoverage && cl.skipDrawingReads) {  // keep read and coverage area
                    continue;
                }
                body->save();
                // for now cl.skipDrawingCoverage and cl.skipDrawingReads are almost always the same
                // When alignments are off, trackY == 0; don't leave a `-gap` strip at
                // the bottom of coverage uncleared, since no reads region sits below it
                // to absorb that strip — otherwise the previous frame bleeds through.
                const float bottomPad = (cl.readH > 0) ? gap : 0;
                if ((!cl.skipDrawingCoverage && !cl.skipDrawingReads) || imageCacheQueue.empty()) {
                    clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.readH + cl.covH - bottomPad);
                    body->clipRect(clip, false);
                } else if (cl.skipDrawingCoverage) {
                    clip.setXYWH(cl.xOffset, cl.yOffset, cl.regionPixels, cl.readH - bottomPad);
                    body->clipRect(clip, false);
                } else if (cl.skipDrawingReads){
                    clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.covH);
                    body->clipRect(clip, false);
                }  // else no clip
                if (!paged) clipToPage(body);
                body->drawPaint(opts.theme.bgPaint);

                // No read rows (alignments off): reads at the top of the pane would still reach a
                // pixel or two up into the coverage (edges, insertion marks), so draw none
                if (!cl.skipDrawingReads && cl.bamIdx >= 0 && shownBams > 0 && (cl.readH > 0 || streamsReads(cl.regionLen))) {
                    if (coverageOnly(*cl.region)) {
                        if (cl.readH > 0) drawCoverageOnlyNote(body, cl);
                    } else if (streamsReads(cl.regionLen)) {
                        cl.clear();
                        streamReads(cl, body);
                    } else {
                        Drawing::drawCollection(opts, cl, body, fonts, bam_paths, ctx);
                    }
                }
                body->restore();
            }
        }

        if (opts.max_coverage) {
            SkAutoCanvasRestore keep(body, true);
            if (!paged) clipToPage(body);
            Drawing::drawCoverage(opts, collections, body, fonts, bam_paths, ctx);
        }
        if (paged) {
            body->restore();
            copyPageToWindow(canvasR);
        } else {
            pageSurfaceValid = false;  // this frame was not drawn on the page
            if (pageExtra <= 0) pageSurface.reset();  // the page fits: free its raster
        }
        for (const auto &d : pageDeferred) {  // still to draw when they scroll into view
            if (d.index < collections.size()) {
                collections[d.index].skipDrawingCoverage = d.coverage;
                collections[d.index].skipDrawingReads = d.reads;
            }
        }
        pageDeferred.clear();
        Drawing::drawRef(opts, regions, canvasR, fonts, ctx);
        Drawing::drawTranslationTrack(opts, regions, canvasR, fonts, ctx, translation_hover_frame, translation_hover_active);
        Drawing::drawBorders(opts, canvasR, tracks, ctx);
        {
            SkAutoCanvasRestore keep(canvasR, true);
            clipToPage(canvasR);
            Navigate::updateMotifTracks(*this);
            Drawing::drawTracks(opts, canvasR, tracks, regions, fonts, ctx, &collections);
        }
        Drawing::drawChromLocation(opts, fonts, regions, ideogram, canvasR, ctx);

        imageCacheQueue.emplace_back(frameId, rasterSurfacePtr[0]->makeImageSnapshot());
        // Drawn on the raster after the cache snapshot, so gwplot  users reading the raster see the
        // selected base, while the cached background stays clean for the next partial redraw
        if (selectedBasePos >= 0) {
            drawSelectedBase(canvasR);
        }

        redraw = false;
//        std::cerr << " time " << (std::chrono::duration_cast<std::chrono::milliseconds >(std::chrono::high_resolution_clock::now() - initial).count()) << std::endl;
    }

    void GwPlot::drawScreenNoBuffer() {
        visited.follow(*this);
        syncLinkedRegions();
        if (!variantTracks.empty()) imageCache.clear();
        //        std::chrono::high_resolution_clock::time_point initial = std::chrono::high_resolution_clock::now();
        frameId += 1;
        if (regions.empty()) {
            setScaling();
        } else {
            runDrawNoBuffer();
        }
        imageCacheQueue.emplace_back(frameId, rasterSurfacePtr[0]->makeImageSnapshot());
        redraw = false;
//                std::cerr << " time " << (std::chrono::duration_cast<std::chrono::milliseconds >(std::chrono::high_resolution_clock::now() - initial).count()) << std::endl;
    }

    void GwPlot::drawCursorPosOnRefSlider(SkCanvas *canvas) {
        // determine if cursor is in the slider region
        if (regions.empty() || xPos_fb <= 0 || yPos_fb <= 0 || yPos_fb < sliderTop() + (gap*0.5) || regionSelection < 0) {
            return;
        }
        const float sliderBottom = fb_height - commandBarSpace - sliderLift();
        // The label stands over the ideogram on a line, shorter where there is less room for it
        const float above = gap * 1.5f + (sliderLift() > 0 ? sliderLabelRoom() - sliderLift() : fonts.overlayHeight * 2);
        const float stem = std::clamp(above - fonts.overlayHeight, 2 * monitorScale, std::max(2 * monitorScale, fonts.overlayHeight));
        regionSelection = regionAt((float)xPos_fb);
        Utils::Region &rgn = regions[regionSelection];
        if (rgn.ideogramStart <= 0 || xPos_fb < rgn.ideogramStart || xPos_fb > rgn.ideogramEnd) {
            return;
        }
        float drawWidth = rgn.ideogramEnd - rgn.ideogramStart;
        if (drawWidth <= 0) {
            return;
        }
        int pos = (int)(((xPos_fb - rgn.ideogramStart) / drawWidth) * (float)regions[regionSelection].chromLen);
        std::string s = regions[regionSelection].chrom + ":" + Term::intToStringCommas(pos);
        float text_width = fonts.measureTextWidth(s);
        sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(s.c_str(), fonts.overlay);
        SkPathBuilder path;
        path.moveTo(xPos_fb, sliderBottom - (gap * 2.5));
        path.lineTo(xPos_fb, sliderBottom - (gap * 2.5) - stem);
        canvas->drawPath(path.snapshot(), opts.theme.lcBright);
        float xbox = xPos_fb;
        if (xbox + text_width > rgn.ideogramEnd) {
            xbox -= text_width + monitorScale + monitorScale + monitorScale;
        } else {
            xbox += monitorScale + monitorScale;
        }
        float font_y_pos = sliderBottom - (gap * 2.5) - stem;
        SkRect rect;
        rect.setXYWH(xbox - (monitorScale*3), font_y_pos - fonts.overlayHeight, text_width + (monitorScale *6), fonts.overlayHeight);
        canvas->drawRoundRect(rect, 5*monitorScale, 5*monitorScale, opts.theme.bgPaint);
        canvas->drawTextBlob(blob, xbox, font_y_pos, opts.theme.tcDel);
    }

    void GwPlot::drawSelectedBase(SkCanvas *canvas) {
        // The base column belongs to the translation view; it is not drawn without it
        if (!opts.show_translation) {
            return;
        }
        // Top of the reference base row, matching mmPosOffset in Drawing::drawRef
        const float refTop = refSpace - Drawing::refRowHeight(fonts) - (gap * 0.25f) - ctx.translationTrackHeight;
        // The base box is padded above and below the reference cell; the column starts at the box top
        const float boxPad = 3 * monitorScale;
        const float boxTop = refTop - boxPad;
        const float boxBottom = refTop + Drawing::refRowHeight(fonts) + boxPad;
        // The guide lines skip the translation track so its bars and letters stay clear
        const float trackTop = refSpace - ctx.translationTrackHeight;
        const float bottom = fb_height - sliderSpace;
        const Themes::BaseTheme &theme = opts.theme;
        SkPaint linePaint = theme.lcSelectedBase;
        linePaint.setStrokeWidth(monitorScale);
        linePaint.setAlpha(140);
        auto guide = [&](float lx) {
            if (trackTop > boxBottom) canvas->drawLine(lx, boxBottom, lx, trackTop, linePaint);
            canvas->drawLine(lx, refSpace, lx, bottom, linePaint);
        };
        SkRect rect;
        for (size_t i = 0; i < regions.size(); ++i) {
            const Utils::Region &rgn = regions[i];
            if (rgn.chrom != selectedBaseChrom || selectedBasePos < rgn.start || selectedBasePos >= rgn.end) {
                continue;
            }
            const float xScaling = (regionW((int)i) - gap - gap) / (float)(rgn.end - rgn.start);
            const float x = regionLeft((int)i) + gap + ((float)(selectedBasePos - rgn.start) * xScaling);
            // Clip to this pane, so the padded box can't cross into a neighbouring pane
            canvas->save();
            rect.setXYWH(regionLeft((int)i) + gap, 0, regionW((int)i) - gap - gap, (float)fb_height);
            canvas->clipRect(rect);
            if (xScaling < 4 * monitorScale) {
                // Zoomed out: a single line at the base centre
                const float cx = x + (xScaling * 0.5f);
                canvas->drawLine(cx, boxTop, cx, boxBottom, linePaint);
                guide(cx);
            } else {
                // Two thin, translucent lines along the base's edges leave mismatch colours visible
                guide(x);
                guide(x + xScaling);
                // Solid box around the reference base cell
                rect.setLTRB(x - monitorScale, boxTop, x + xScaling + monitorScale, boxBottom);
                SkPaint boxPaint = theme.lcSelectedBase;
                boxPaint.setStrokeWidth(1.5f * monitorScale);
                canvas->drawRoundRect(rect, 2 * monitorScale, 2 * monitorScale, boxPaint);
            }
            canvas->restore();
        }
    }

    void GwPlot::syncImageCacheQueue() {
        while (!imageCacheQueue.empty() && imageCacheQueue.front().first != frameId) {
            imageCacheQueue.pop_front();
        }
    }

    void GwPlot::clearImageCacheQueue() {
        imageCacheQueue.clear();
    }

    void GwPlot::setDrawContext(Drawing::drawContext& ctx) {
        ctx.fb_width = drawingWidth();
        ctx.fb_height = fb_height;
        ctx.covYh = covY;
        ctx.refSpace = refSpace;
        ctx.sliderSpace = sliderSpace;
        ctx.commandBarSpace = commandBarSpace;
        ctx.sliderLift = sliderLift();
        ctx.gap = gap;
        ctx.bamGap = bamGap;
        ctx.monitorScale = monitorScale;
        ctx.hintSpace = showUIOverlay && mode == Show::SINGLE ? 24 * monitorScale + fonts.overlayHeight * 1.2f : 0;
        ctx.trackY = trackY;
        ctx.covY = covY;
        ctx.yScaling = yScaling;
        ctx.linkOp = opts.link_op;
        ctx.totalTabixY = totalTabixY;
        ctx.tracksTop = tracksTop();
        ctx.covMax = &bam_cov_max;
        ctx.pointSlop = pointSlop;
        ctx.textDrop = textDrop;
        ctx.pH = pH;
        ctx.nRegions = regions.size();
        ctx.regionLefts = &regionLefts;
        ctx.regionWidths = &regionWidths;
        ctx.paneSeparators.clear();
        for (size_t s = 0; s + 1 < panes.size(); ++s) {
            const float y = panes[s].readTop + panes[s].readH;
            // A line scrolled out of the page view is not drawn over the rows above or below it
            if (pageScrollEnabled() && (y < pageViewTop() || y > pageViewBottom())) continue;
            ctx.paneSeparators.push_back(y);
        }
        ctx.pageTop = pageScrollEnabled() ? pageViewTop() : -1e9f;
        ctx.pageBottom = pageScrollEnabled() ? pageViewBottom() : 1e9f;
        ctx.nbams = visibleBams();
        ctx.nTracks = tracks.size();
        ctx.scale_bar = opts.scale_bar;
        ctx.totalCovY = totalCovY;
        ctx.topMenuSpace = topMenuSpace;
        ctx.overlayHeight = fonts.overlayHeight;
        ctx.drawLocation = drawLocation;
        ctx.markers = &markers;
        ctx.selectedIntronChrom = selectedIntronChrom;
        ctx.selectedIntronStart = selectedIntronStart;
        ctx.selectedIntronEnd = selectedIntronEnd;
        ctx.selectedIntronStrand = selectedIntronStrand;
        ctx.selectedFeatureChrom = selectedFeatureChrom;
        ctx.selectedFeatureName = selectedFeatureName;
        ctx.selectedFeatureParent = selectedFeatureParent;
        ctx.selectedFeatureLine = selectedFeatureLine;
        ctx.selectedFeatureStart = selectedFeatureStart;
        ctx.selectedFeatureEnd = selectedFeatureEnd;
        ctx.selectedFeatureTrack = selectedFeatureTrack;
        ctx.selectedBaseChrom = selectedBaseChrom;
        ctx.selectedBasePos = selectedBasePos;
        ctx.show_translation = opts.show_translation;
        ctx.translation_frame = opts.translation_frame;
        ctx.forward_strand = opts.forward_strand;
        ctx.translation_row_locked = translation_row_locked;
        ctx.translationFrames = translationFrames;
        ctx.translationTrackHeight = translationHeight();
        ctx.translationButtonPanelWidth = 0.0f;
        ctx.drawLine = drawLine && !showUIOverlay;
        ctx.mouseX = xPos_fb;
        if (insGaps.empty() || mode != Manager::SINGLE) ctx.gapX = nullptr;
        else ctx.gapX = [this](float x, int r) { return gapLinearToScreen(x, r); };
    }

    bool GwPlot::uiFrame(const std::function<void()>& ui, bool& uiRedraw) {
        const bool asked = redraw;
        // Cleared first, so uiRedraw is only what the UI asks for in this frame. Left set (as for a
        // while on the desktop), the scene was drawn again on every frame after any redraw, which
        // showed as a hang where drawing is slow: two regions of a deep BAM, after a translocation
        redraw = false;
        ui();
        uiRedraw = redraw;
        return asked || redraw;
    }

    void GwPlot::prepareImGui(bool& pending_settings_close, void (*background)(), void (*input)()) {
        syncDisplaySettings();
        ImGui_ImplOpenGL3_NewFrame();
        if (remoteDisplay && window) {
            // ImGui_ImplGlfw_NewFrame asks the X server for the window size, framebuffer size,
            // focus and sometimes the pointer: four round trips a frame, a good part of a second
            // over 'ssh -X/-Y'. Size and time are all ImGui needs from it here; the pointer,
            // buttons, keys and focus arrive through the backend's callbacks. (Cursor shapes
            // are not updated over a remote display.)
            ImGuiIO& io = ImGui::GetIO();
            int w = 0, h = 0;
            windowSize(w, h);
            if (w > 0 && h > 0) {
                io.DisplaySize = ImVec2((float)w, (float)h);
                io.DisplayFramebufferScale = ImVec2((float)fb_width / (float)w, (float)fb_height / (float)h);
            }
            static double lastTime = 0;
            double now = glfwGetTime();
            io.DeltaTime = lastTime > 0 ? (float)std::max(now - lastTime, 1e-5) : 1.0f / 60.0f;
            lastTime = now;
        } else {
            ImGui_ImplGlfw_NewFrame();
        }

        // X11 with GLFW_SCALE_TO_MONITOR reports window size in physical pixels while
        // glfwGetWindowContentScale reflects the monitor DPI scale. ImGui's GLFW backend
        // derives DisplayFramebufferScale from window/framebuffer size, so on X11 it
        // stays 1.0 and ImGui renders at half the logical resolution. Normalize to the
        // same logical coordinates GW uses for Skia (physical / monitorScale).
        // The pointer is scaled on ImGui's queued mouse-position events, each one once. Scaling
        // io.MousePos instead does not work: NewFrame overwrites it from the queue when the mouse
        // moved, and otherwise keeps last frame's already-scaled value, which was then divided
        // again. ImGui saw the pointer jump between x, x/2, x/4..., so dragged windows jumped
        // and a release missed the button that was pressed.
        ImGuiIO& io = ImGui::GetIO();
        ImGuiContext& g = *ImGui::GetCurrentContext();
        // The same applies whenever monitorScale differs from framebuffer/window size, e.g. with
        // --scale: ImGui works in fb / monitorScale units and the pointer, reported in window
        // coordinates, is divided by mouseDiv = monitorScale * window / framebuffer.
        bool scaleMouse = false;
        float mouseDiv = 1.0f;
        {
            int win_w = 0, win_h = 0;
            windowSize(win_w, win_h);
            if (win_w > 0 && win_h > 0 && fb_width > 0 && fb_height > 0 && monitorScale > 0) {
                mouseDiv = monitorScale * (float)win_w / (float)fb_width;
                if (std::fabs(mouseDiv - 1.0f) > 1e-3f) {
                    io.DisplaySize = ImVec2((float)fb_width / monitorScale, (float)fb_height / monitorScale);
                    io.DisplayFramebufferScale = ImVec2(monitorScale, monitorScale);
                    scaleMouse = true;
                }
            }
        }
        for (ImGuiInputEvent& e : g.InputEventsQueue) {
            // Events left in the queue by ImGui's input trickling were scaled in an earlier frame
            if (!scaleMouse || e.EventId <= lastScaledMouseEvent || e.Type != ImGuiInputEventType_MousePos) continue;
            ImVec2 pos(e.MousePos.PosX, e.MousePos.PosY);
            if (ImGui::IsMousePosValid(&pos)) {
                e.MousePos.PosX /= mouseDiv;
                e.MousePos.PosY /= mouseDiv;
            }
        }
        lastScaledMouseEvent = g.InputEventsNextEventId - 1;

        // Some widgets (tabs, selectable rows) take a click only if the pointer was over them on
        // the previous frame. Locally, motion events always arrive before a click, but over
        // 'ssh -X/-Y' the move and the press often come in one batch, ImGui handles both in one
        // frame, and the click is lost. So a press that follows a pointer move in this frame is
        // held back, with everything after it, and handed to ImGui at the start of the next frame.
        // (Held events have old ids, so the mouse scaling above leaves them alone.)
        {
            static ImVector<ImGuiInputEvent> held;
            if (!held.empty()) {
                // Events ImGui left queued last frame came before the held ones: merge by id
                for (const ImGuiInputEvent& e : g.InputEventsQueue) held.push_back(e);
                std::stable_sort(held.begin(), held.end(), [](const ImGuiInputEvent& x, const ImGuiInputEvent& y) {
                    return x.EventId < y.EventId; });
                g.InputEventsQueue.swap(held);
                held.clear();
            }
            ImVec2 pos = io.MousePos;
            bool moved = false;
            for (int i = 0; i < g.InputEventsQueue.Size; ++i) {
                const ImGuiInputEvent& e = g.InputEventsQueue[i];
                if (e.Type == ImGuiInputEventType_MousePos) {
                    if (e.MousePos.PosX != pos.x || e.MousePos.PosY != pos.y) moved = true;
                    pos = ImVec2(e.MousePos.PosX, e.MousePos.PosY);
                } else if (e.Type == ImGuiInputEventType_MouseButton && e.MouseButton.Down && moved) {
                    held.reserve(g.InputEventsQueue.Size - i);
                    for (int j = i; j < g.InputEventsQueue.Size; ++j) held.push_back(g.InputEventsQueue[j]);
                    g.InputEventsQueue.resize(i);
                    if (window) glfwPostEmptyEvent();
                    break;
                }
            }
        }
        uiHadInput = !g.InputEventsQueue.empty();

        // GW_DEBUG_MOUSE=1 logs what ImGui receives from GLFW each frame, and what it makes of it
        static const bool debugMouse = std::getenv("GW_DEBUG_MOUSE") != nullptr;
        static long debugFrame = 0;
        std::string debugEvents;
        if (debugMouse) {
            ++debugFrame;
            if (debugFrame == 1) {
                std::cerr << "[mouse] glfw " << glfwGetVersionString();
#if !defined(__EMSCRIPTEN__) && defined(GLFW_VERSION_MINOR) && (GLFW_VERSION_MAJOR > 3 || GLFW_VERSION_MINOR >= 4)
                const int platform = glfwGetPlatform();
                std::cerr << " platform " << (platform == GLFW_PLATFORM_X11 ? "x11" : platform == GLFW_PLATFORM_WAYLAND ? "wayland" :
                                              platform == GLFW_PLATFORM_COCOA ? "cocoa" : platform == GLFW_PLATFORM_WIN32 ? "win32" : "other");
#endif
                const char* session = std::getenv("XDG_SESSION_TYPE");
                std::cerr << " session " << (session ? session : "?") << " imgui " << IMGUI_VERSION << "\n";
            }
            for (const ImGuiInputEvent& e : g.InputEventsQueue) {
                char buf[96];
                if (e.Type == ImGuiInputEventType_MousePos) {
                    snprintf(buf, sizeof(buf), " pos#%u(%.1f,%.1f)", e.EventId, e.MousePos.PosX, e.MousePos.PosY);
                } else if (e.Type == ImGuiInputEventType_MouseButton) {
                    snprintf(buf, sizeof(buf), " btn#%u(%d,%s)", e.EventId, e.MouseButton.Button, e.MouseButton.Down ? "down" : "up");
                } else {
                    continue;
                }
                debugEvents += buf;
            }
        }

        ImGui::NewFrame();
        Themes::UI::newFrame();  // one-device-pixel borders and anti-aliasing
        if (debugMouse) {
            static ImVec2 lastPos(-1, -1);
            static std::string lastState;
            int win_w = 0, win_h = 0;
            if (window) windowSize(win_w, win_h);
            double cx = -1, cy = -1;
            if (window) cursorPos(cx, cy);
            char buf[512];
            snprintf(buf, sizeof(buf), "win %dx%d fb %dx%d ms %.2f disp %.0fx%.0f fbscale %.2f | down %d hovered %s moving %s active 0x%08X capture %d",
                     win_w, win_h, fb_width, fb_height, monitorScale, io.DisplaySize.x, io.DisplaySize.y,
                     io.DisplayFramebufferScale.x, io.MouseDown[0] ? 1 : 0,
                     g.HoveredWindow ? g.HoveredWindow->Name : "-", g.MovingWindow ? g.MovingWindow->Name : "-",
                     g.ActiveId, io.WantCaptureMouse ? 1 : 0);
            // Only frames where something changed, so the log stays readable
            if (!debugEvents.empty() || lastPos.x != io.MousePos.x || lastPos.y != io.MousePos.y || lastState != buf) {
                std::cerr << "[mouse] f" << debugFrame << " t" << std::fixed << std::setprecision(2) << glfwGetTime()
                          << std::defaultfloat << " glfw(" << cx << "," << cy << ") imgui(" << io.MousePos.x << ","
                          << io.MousePos.y << ")" << " events:" << (debugEvents.empty() ? " none" : debugEvents) << " | " << buf << "\n";
                lastPos = io.MousePos;
                lastState = buf;
            }
        }
        if (undo) undo->beginWidgets();
        if (background) background();
        io.FontGlobalScale = std::max(0.5f, opts.font_size / 14.0f);

        // Scale-bar drag-to-zoom: draw shaded selection box over the data area.
        // scaleBarDragStartX is in framebuffer coords; ImGui works in logical (display) coords.
        // Use ImGui::GetMousePos() for the live end-point to avoid the coordinate mismatch
        // that occurs because xPos_fb is set to un-converted window coords in mouseButton().
        if (scaleBarDragging && opts.scale_bar && !regions.empty()) {
            float startImGui = (float)scaleBarDragStartX / monitorScale;
            float curImGui   = ImGui::GetMousePos().x;
            float x0 = std::min(startImGui, curImGui);
            float x1 = std::max(startImGui, curImGui);
            float y0 = topMenuSpace / monitorScale;
            float y1 = (float)(fb_height - sliderSpace) / monitorScale;
            ImDrawList* dl = ImGui::GetForegroundDrawList();
            dl->AddRectFilled(ImVec2(x0, y0), ImVec2(x1, y1), IM_COL32(100, 150, 255, 50));
            dl->AddRect(ImVec2(x0, y0), ImVec2(x1, y1), IM_COL32(100, 150, 255, 200), 0.0f, 0, 1.5f);
        }

        // The Tools selector: a band over the region being marked, or a line where a marker would go
        if (plotPick != PlotPick::NONE && mode == Show::SINGLE && !regions.empty()) {
            const float s = std::max(1.0f, monitorScale);
            ImVec4 accent = ImGui::GetStyleColorVec4(ImGuiCol_ScrollbarGrabActive);
            const ImU32 edge = ImGui::GetColorU32(accent);
            accent.w *= 0.22f;
            const ImU32 fill = ImGui::GetColorU32(accent);
            const float y0 = topMenuSpace / s, y1 = ((float)fb_height - sliderSpace) / s;
            ImDrawList* dl = ImGui::GetForegroundDrawList();
            const ImVec2 m = ImGui::GetMousePos();
            const bool overPlot = !ImGui::GetIO().WantCaptureMouse && plotPickAt(m.x * s, m.y * s);
            if (plotPickDragging) {
                const float l = regionLeft(plotPickRegion), r = l + regionW(plotPickRegion);
                const float a = std::clamp(std::fmin(plotPickStartX, plotPickCurX), l, r) / s;
                const float b = std::clamp(std::fmax(plotPickStartX, plotPickCurX), l, r) / s;
                dl->AddRectFilled(ImVec2(a, y0), ImVec2(b, y1), fill);
                dl->AddRect(ImVec2(a, y0), ImVec2(b, y1), edge, 0.0f, 0, 1.5f);
            } else if (overPlot) {
                dl->AddLine(ImVec2(m.x, y0), ImVec2(m.x, y1), edge, 1.5f);
            }
            if (overPlot || plotPickDragging) {
                const char* hint = plotPick == PlotPick::ROI ? "Drag to mark a region of interest (Esc cancels)"
                                                             : "Click to place a marker (Esc cancels)";
                ImGui::SetTooltip("%s", hint);
            }
        }

        bool settings_open = (mode == Show::SETTINGS);
        bool redraw_before = redraw;
        std::string themeBefore = opts.theme_str;
        unsigned themeRevisionBefore = opts.theme_revision;
        Menu::drawImGuiSettings(this, &settings_open, redraw, &drawLine);

        if (!settings_open && mode == Show::SETTINGS) {
            pending_settings_close = true;
            glfwPostEmptyEvent();
        } else if (redraw && !redraw_before) {
            processed = false;
        }
        if (opts.theme_str != themeBefore || opts.theme_revision != themeRevisionBefore) {
            clearZoomCache();
            processed = false;
            imageCache.clear();
            imageCacheQueue.clear();
            for (auto &t : tracks) { t.setPaint(t.isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack); }
        }

        redraw_before = redraw;
        Menu::drawImGuiCommandDialog(this, &commandDialogOpen, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }

        Menu::drawImGuiTopMenu(this, gap, fonts.overlayHeight, redraw);
        redraw_before = redraw;
        Menu::drawImGuiDataLabels(this, gap, fonts.overlayHeight, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }
        redraw_before = redraw;
        Menu::drawImGuiOpenDialog(this, &openDialogOpen, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }
        redraw_before = redraw;
        Menu::drawImGuiHelpDialog(this, &helpDialogOpen, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }
        redraw_before = redraw;
        Menu::drawImGuiCloseDialog(this, &closeDialogOpen, redraw);
        Menu::drawImGuiQuitDialog(this, redraw);
        Menu::drawImGuiBundleDialog(this, &bundleDialogOpen);
#ifndef __EMSCRIPTEN__
        Menu::drawImGuiShareDialog(this, &shareDialogOpen);
        Share::update(*this);
        Menu::drawImGuiIndexDialog(this, redraw);
#endif
        if (redraw && !redraw_before) {
            processed = false;
        }
        redraw_before = redraw;
        Menu::drawImGuiTrackManager(this, &trackManagerOpen, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }

        Menu::drawImGuiCursorLine(this);
        Menu::drawImGuiTrackSeparators(this);
        Menu::drawImGuiPageFootGrip(this);  // first, so the bars below go further back than it
        Menu::drawImGuiAlignmentScrollbars(this);
        Menu::drawImGuiTrackScrollbars(this);
        Menu::drawImGuiPageScrollbar(this);
        Menu::drawImGuiYlimBox(this);
        redraw_before = redraw;
        Menu::drawImGuiChromosomeList(this, redraw);
        if (redraw && !redraw_before) {
            processed = false;
        }
        Menu::drawImGuiInfoPopup(this);
        Menu::drawImGuiCovPopup(this);
        Menu::drawImGuiTrackPopup(this);
        Menu::drawImGuiSeqPopup(this);
        Menu::drawImGuiLabelTableDialog(this, redraw);
        Menu::drawImGuiCircos(this, redraw);
        Menu::drawImGuiPangenome(this, redraw);
        Menu::drawImGuiVariantNav(this, redraw);
        const float wantBarSpace = (showUIOverlay && commandBarVisible) ? topMenuSpace : 0;
        if (drawingWidth() != lastDrawingWidth || wantBarSpace != commandBarSpace ||
            wantPangenomeSpace() != pangenomeSpace) {
            lastDrawingWidth = drawingWidth();
            imageCache.clear();
            imageCacheQueue.clear();
            setScaling();
            bboxes = tileBoundingBoxes();
            setDrawContext(ctx);
            processed = false;
            redraw = true;
        }
        Menu::drawImGuiCommandStatus(this);
        Menu::drawImGuiNotices(this, redraw);
        redraw_before = redraw;
        Menu::drawImGuiCommandBar(this, redraw);  // last, so Escape in the bar is seen before other windows act on it
        if (redraw && !redraw_before) {
            processed = false;
        }

        if (undo) undo->endWidgets();

        if (input) input(); // Consume wheel deltas before EndFrame clears them.
        ImGui::Render();
    }

    // Skia turns multisampling off for its own drawing. In OpenGL ES (and WebGL) it is always on
    void GwPlot::useMultisample() {
#if !defined(__EMSCRIPTEN__)
        if (multisample && !glIsES) glEnable(GL_MULTISAMPLE);
#endif
    }

    void GwPlot::overlayImGui(bool& pending_settings_close, void (*background)(), void (*input)()) {
        prepareImGui(pending_settings_close, background, input);
        useMultisample();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
    }

    void GwPlot::drawCommandBox(SkCanvas* canvas) {
        // Skia command box, for callers that draw without the ImGui overlay (which has its own bar)
        if (captureText && !opts.editing_underway && !showUIOverlay) {
            SkRect rect{};
            float height_f = fonts.overlayHeight * 2;
            float x = 25 * monitorScale;
            SkPaint bg = opts.theme.bgMenu;
            float y = fb_height - (fb_height * 0.025);
            float y2 = fb_height - (height_f * 2.5);
            float yy = (y2 < y) ? y2 : y;
            float padT = fonts.overlayHeight * 0.3;

            // Command Box text width
            float txt_w = fonts.overlay.measureText(inputText.c_str(), inputText.size(), SkTextEncoding::kUTF8);
            float max_w = drawingWidth() - 14 - (fonts.overlayWidth*5);
            std::string inputText2 = inputText;
            int charIndex2 = charIndex;
            if (txt_w > max_w) {
                std::string sub;
                int i = 0;
                for ( ; i < charIndex; ++i) {
                    sub = inputText2.substr(i, inputText2.size());
                    if (fonts.overlay.measureText(sub.c_str(), sub.size(), SkTextEncoding::kUTF8) < max_w) {
                        break;
                    }
                }
                inputText2 = inputText2.substr(i, inputText2.size());;
                charIndex2 = charIndex - i;
            }
            float to_cursor_width = fonts.overlay.measureText(inputText2.substr(0, charIndex2).c_str(), charIndex2, SkTextEncoding::kUTF8);
            rect.setXYWH(0, yy, drawingWidth(), fb_height);
            canvas->drawRect(rect, bg);

            // Cursor and text
            SkPathBuilder path;
            path.moveTo(x + 14 + to_cursor_width, yy + (fonts.overlayHeight * 0.3) + padT + padT);
            path.lineTo(x + 14 + to_cursor_width, yy + (fonts.overlayHeight * 1.5) + padT + padT);
            canvas->drawPath(path.snapshot(), opts.theme.lcBright);
            if (!inputText2.empty()) {

                sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(inputText2.c_str(), fonts.overlay);
                canvas->drawTextBlob(blob, x + 14, yy + (fonts.overlayHeight * 1.3) + padT + padT, opts.theme.tcDel);
            }
            if (mode != SETTINGS && (commandToolTipIndex != -1 || !inputText.empty())) {
                if (inputText.empty() && yy - (Help::basicCommands().size() * (fonts.overlayHeight+ padT)) < covY) {
                    sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(Help::basicCommands()[commandToolTipIndex], fonts.overlay);
                    SkPaint grey;
                    grey.setColor(SK_ColorGRAY);
                    canvas->drawTextBlob(blob, x + 14 + fonts.overlayWidth + fonts.overlayWidth, yy + (fonts.overlayHeight * 1.3) + padT + padT, grey);
                }

                SkPaint tip_paint = opts.theme.lcBright;
                tip_paint.setAntiAlias(true);
                float n = 0;
                for (const auto &cmd : Help::basicCommands()) {
                    std::string cmd_s = cmd;
                    if (!inputText.empty() && !Utils::startsWith(cmd_s, inputText)) {
                        continue;
                    }
                    if (cmd_s == inputText) {
                        n = 0;
                        break;
                    }
                    n += 1;
                }
                if (n > 0) {
                    float step = fonts.overlayHeight + padT;
                    float top = yy - (n * step);
                    rect.setXYWH(0, top, x + fonts.overlayWidth * 18, (n * step) + padT + padT);
                    canvas->drawRoundRect(rect, 10, 10, bg);
                }

                for (const auto &cmd : Help::basicCommands()) {
                    std::string cmd_s = cmd;
                    if (!inputText.empty() && !Utils::startsWith(cmd_s, inputText)) {
                        continue;
                    }
                    if (cmd_s == inputText) {
                        break;
                    }

                    sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(cmd, fonts.overlay);
                    canvas->drawTextBlob(blob, x + (fonts.overlayWidth * 3), yy, opts.theme.tcDel);
                    tip_paint.setStyle(SkPaint::kStrokeAndFill_Style);
                    if (commandToolTipIndex >= 0 && Help::basicCommands()[commandToolTipIndex] == cmd) {
                        canvas->drawCircle(x + (fonts.overlayWidth), yy - (fonts.overlayHeight*0.5), 3, tip_paint);
                    }
                    tip_paint.setStyle(SkPaint::kStroke_Style);
                    int cs_val = Menu::getCommandSwitchValue(opts, cmd_s, drawLine);
                    if (cs_val == 1) {
                        path.reset();
                        path.moveTo(x + (2.*fonts.overlayWidth), yy - (fonts.overlayHeight*0.25));
                        path.lineTo(x + (2.25*fonts.overlayWidth), yy);
                        path.lineTo(x + (2.75*fonts.overlayWidth), yy - (fonts.overlayHeight*0.75));
                        canvas->drawPath(path.snapshot(), tip_paint);
                    }
                    yy -= fonts.overlayHeight + padT;
                }
            }
        }

    }

    // For people who follow this window in a browser: everything in it, just before it goes on the screen
    void GwPlot::sharePicture(bool changed) {
#ifndef __EMSCRIPTEN__
        if (!window || resizeTriggered || !Share::followed()) {
            if (changed && Share::following()) sharedPicture = {};
            return;
        }
        const ImGuiIO& io = ImGui::GetIO();
        const bool inside = ImGui::IsMousePosValid(&io.MousePos) && io.DisplaySize.x > 0 && io.DisplaySize.y > 0;
        Share::sendPointer(inside ? io.MousePos.x / io.DisplaySize.x : -1, inside ? io.MousePos.y / io.DisplaySize.y : -1);
        // Menus and windows are drawn anew for each frame, so what they are made of is compared
        uint64_t hash = imageCacheQueue.empty() ? 0 : imageCacheQueue.back().second->uniqueID();
        auto mix = [&](const void* data, size_t size) {
            hash = (hash ^ ankerl::unordered_dense::detail::wyhash::hash(data, size)) * 0x9E3779B97F4A7C15ull;
        };
        if (const ImDrawData* drawn = ImGui::GetDrawData()) {
            for (const ImDrawList* list : drawn->CmdLists) {
                mix(list->VtxBuffer.Data, (size_t)list->VtxBuffer.size_in_bytes());
                mix(list->IdxBuffer.Data, (size_t)list->IdxBuffer.size_in_bytes());
            }
        }
        const bool onSlider = yPos_fb >= sliderTop();
        const double rest[] = {(double)selectedBasePos, (double)regionSelectionTriggered, onSlider ? (double)xPos_fb : -1.0};
        mix(rest, sizeof(rest));
        changed = changed || hash != sharedPicture;
        sharedPicture = hash;
        double wake = 0;
        const Share::Picture kind = Share::pictureDue(changed, ImGui::GetTime(), wake);
        if (wake > 0) requestUiWake(wake);
        if (kind == Share::Picture::None || fb_width < 2 || fb_height < 2) return;
        std::vector<uint32_t> pixels((size_t)fb_width * (size_t)fb_height);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        if (!glIsES) {
            glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);
            glReadBuffer(GL_BACK);
            glPixelStorei(GL_PACK_ROW_LENGTH, 0);
            glPixelStorei(GL_PACK_SKIP_ROWS, 0);
            glPixelStorei(GL_PACK_SKIP_PIXELS, 0);
        }
        glPixelStorei(GL_PACK_ALIGNMENT, 4);
        glReadPixels(0, 0, fb_width, fb_height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        Share::sendPicture(std::move(pixels), fb_width, fb_height, kind, *this);
#else
        (void)changed;
#endif
    }

    void GwPlot::drawOverlay(SkCanvas *canvas) {

        if (!imageCacheQueue.empty()) {
            syncImageCacheQueue();
            if (imageCacheQueue.empty()) {
                // Paint the whole frame anyway: the back buffer is undefined after a swap on most
                // Linux drivers, and ImGui would otherwise draw over stale pixels
                canvas->drawPaint(opts.theme.bgPaint);
                return;
            }
            drawFrameWithGaps(canvas, imageCacheQueue.back().second);
        } else {
            canvas->drawPaint(opts.theme.bgPaint);
        }

        // Top menu background bar (matches command box color; drawn before ImGui renders on top)
        if (showUIOverlay && topMenuSpace > 0) {
            SkRect menuBar;
            menuBar.setXYWH(0, 0, fb_width, topMenuSpace);
            canvas->drawRect(menuBar, opts.theme.bgMenu);
        }

        // slider overlay
        if (mode == Show::SINGLE && bams.size() > 0) {
            drawCursorPosOnRefSlider(canvas);
        }

        // Highlight column for a clicked reference base. Drawn on the overlay so it never
        // leaves stale copies in the cached read/coverage image when the selection moves.
        if (mode == Show::SINGLE && selectedBasePos >= 0) {
            drawSelectedBase(canvas);
        }

        // draw box when a change in region selection happens via keyboard
        if (regionSelectionTriggered && regions.size() > 1) {
            SkRect rect{};
            if (std::chrono::duration_cast<std::chrono::milliseconds >(std::chrono::high_resolution_clock::now() - regionTimer) > 500ms) {
                regionSelectionTriggered = false;
            }
            float height = (float)fb_height - gap - gap;
            float y = gap;
            SkPaint box{};
            box.setColor(SK_ColorGRAY);
            box.setStrokeWidth(monitorScale);
            box.setAntiAlias(true);
            box.setStyle(SkPaint::kStroke_Style);
            if (opts.scale_bar) {
                rect.setXYWH(regionLeft(regionSelection) + gap, gap, regionW(regionSelection) - gap - gap, height + gap);
            } else {
                rect.setXYWH(regionLeft(regionSelection) + gap, y + gap, regionW(regionSelection) - gap - gap, height);
            }
            canvas->drawRoundRect(rect, 2 * monitorScale, 2 * monitorScale, box);
        }

        // icon information for vcf-file

        double xposm, yposm;
        cursorPos(xposm, yposm);
        int windowW, windowH;  // convert screen coords to frame buffer coords
        windowSize(windowW, windowH);
        if (fb_width > windowW) {
            xposm *= (float) fb_width / (float) windowW;
            yposm *= (float) fb_height / (float) windowH;
        }


        drawCommandBox(canvas);

        // Line at mouse position
        if (drawLine && !showUIOverlay && mode != SETTINGS) {
            SkPathBuilder path;
            float top = refSpace;
            if (opts.show_translation && mode == Show::SINGLE) {
                for (const auto &[a, b] : translationGuideSpans()) {
                    if (b <= a) continue;
                    path.moveTo(xposm, a);
                    path.lineTo(xposm, b);
                }
            }
            path.moveTo(xposm, top);
            path.lineTo(xposm, fb_height - sliderSpace);
            canvas->drawPath(path.snapshot(), opts.theme.lcJoins);
        }

        // Help messages
        bool current_view_is_images = (!variantTracks.empty() && variantTracks[variantFileSelection].type == HGW::TrackType::IMAGES);
        if (!startupHints) {
            // Waiting for input from elsewhere: the empty view stays blank
        } else if (bams.empty() && !current_view_is_images && mode != SETTINGS && frameId < 10) {
            float trackBoundary = fb_height - totalTabixY - refSpace;
            std::string dd_msg = "Drag-and-drop bam or cram files here";
            float msg_width = fonts.overlay.measureText(dd_msg.c_str(), dd_msg.size(), SkTextEncoding::kUTF8);
            float txt_start = ((float)drawingWidth() / 2) - (msg_width / 2);
            sk_sp<SkTextBlob> blob = SkTextBlob::MakeFromString(dd_msg.c_str(), fonts.overlay);
            SkPaint tcMenu;
            tcMenu.setARGB(255, 100, 100, 100);
            tcMenu.setStyle(SkPaint::kStrokeAndFill_Style);
            tcMenu.setAntiAlias(true);
            if (trackBoundary > (float)fb_height / 2) {
                canvas->drawTextBlob(blob.get(), txt_start, (float)fb_height / 2, tcMenu);
            }
        }
    }

    bool GwPlot::tileDataLabelsEnabled() const {
        if (!opts.data_labels) return false;
        int count = opts.number.x * opts.number.y;
        if (variantFileSelection >= 0 && variantFileSelection < (int)variantTracks.size()) {
            const auto& track = variantTracks[variantFileSelection];
            int total = track.type == HGW::TrackType::IMAGES ? (int)track.image_glob.size()
                                                          : (int)track.multiRegions.size();
            count = std::min(count, std::max(0, total - track.blockStart));
        }
        return count == 1;
    }

    void GwPlot::prepareTileCache() {
        std::string key = std::to_string(opts.number.x) + ":" + std::to_string(opts.number.y)
            + ":" + std::to_string(drawingWidth()) + ":" + std::to_string(fb_height)
            + ":" + std::to_string(topMenuSpace) + ":" + std::to_string(commandBarSpace) + ":" + std::to_string(monitorScale)
            + ":" + std::to_string(tileDataLabelsEnabled()) + ":" + std::to_string(variantFileSelection);
        if (key != cachedTileLayout) {
            cachedTileLayout = key;
            imageCache.clear();
            imageCacheQueue.clear();
        }
    }

    std::vector<Utils::BoundingBox> GwPlot::tileBoundingBoxes() const {
        std::vector<Utils::BoundingBox> boxes;
        int nx = std::max(1, opts.number.x), ny = std::max(1, opts.number.y);
        float pad = 6 * monitorScale;
        float top = showUIOverlay ? topMenuSpace : 0;
        float cellW = std::max(1.0f, (drawingWidth() - pad) / nx);
        float cellH = std::max(1.0f, (fb_height - commandBarSpace - top - pad) / ny);
        for (int x = 0; x < nx; ++x) {
            for (int y = 0; y < ny; ++y) {
                Utils::BoundingBox box{};
                box.xStart = pad + x * cellW;
                box.yStart = top + pad + y * cellH;
                box.width = std::max(1.0f, cellW - pad);
                box.height = std::max(1.0f, cellH - pad);
                box.xEnd = box.xStart + box.width;
                box.yEnd = box.yStart + box.height;
                boxes.push_back(box);
            }
        }
        return boxes;
    }

    // Tiles are rendered larger than small cells and scaled down when composited
    static float tileRenderScale(const Utils::BoundingBox& box, float monitorScale) {
        return std::max({1.0f, 200.0f * monitorScale / std::max(1.0f, box.width),
                               100.0f * monitorScale / std::max(1.0f, box.height)});
    }

    sk_sp<SkImage> GwPlot::renderVariantTile(int index, const Utils::BoundingBox& box) {
        // Render small cells at a useful logical resolution, preserving aspect
        // ratio; the composite then downsamples the result into the actual cell.
        float renderScale = tileRenderScale(box, monitorScale);
        int width = std::max(1, (int)std::ceil(box.width * renderScale));
        int height = std::max(1, (int)std::ceil(box.height * renderScale));
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        auto surface = SkSurfaces::Raster(SkImageInfo::MakeN32Premul(width, height));
#else
        auto surface = SkSurface::MakeRasterN32Premul(width, height);
#endif
        if (!surface) return nullptr;
        int savedWidth = fb_width, savedHeight = fb_height;
        bool savedOverlay = showUIOverlay;
        bool savedDataLabels = opts.data_labels;
        opts.data_labels = tileDataLabelsEnabled();
        // The dock and main menu are outside the tile's own drawing area.
        fb_width = width;
        fb_height = height;
        showUIOverlay = false;
        showRegions(currentVarTrack->multiRegions[index]);
        for (auto& rgn : regions) {
            rgn.sortOption = tileSortOption;
            rgn.sortPos = tileSortPos;
            rgn.refBaseAtPos = '\0';
        }
        processed = false;
        runDrawOnCanvas(surface->getCanvas());
        auto image = surface->makeImageSnapshot();
        fb_width = savedWidth;
        fb_height = savedHeight;
        showUIOverlay = savedOverlay;
        opts.data_labels = savedDataLabels;
        setScaling();
        return image;
    }

    void GwPlot::tileDrawingThread() {
        currentVarTrack = &variantTracks[variantFileSelection];
        int bStart = currentVarTrack->blockStart;
        int bLen = (int)opts.number.x * (int)opts.number.y;
        int endIdx = bStart + bLen;
        currentVarTrack->iterateToIndex(endIdx);
        for (int i=bStart; i<endIdx; ++i) {
            bool c = imageCache.find(i) != imageCache.end();
            if (!c && i < (int)currentVarTrack->multiRegions.size() && visibleBams() > 0) {
                int boxIndex = i - bStart;
                if (boxIndex < (int)bboxes.size()) {
                    auto image = renderVariantTile(i, bboxes[boxIndex]);
                    if (image) imageCache[i] = image;
                }
            }
        }
    }

    void GwPlot::tileLoadingThread() {
        currentVarTrack = &variantTracks[variantFileSelection];
        int bStart = currentVarTrack->blockStart;
        int bLen = (int)opts.number.x * (int)opts.number.y;
        int endIdx = bStart + bLen;
        int n_images = (int)currentVarTrack->image_glob.size();
        pool.parallelize_loop(bStart, endIdx,
                              [&](const int a, const int b) {
                                  for (int i=a; i<b; ++i) {
                                      g_mutex.lock();
                                      bool c = imageCache.find(i) != imageCache.end();
                                      g_mutex.unlock();
                                      if (!c && i < n_images) {
                                          sk_sp<SkData> data(nullptr);
                                          g_mutex.lock();

#if defined(_WIN32)
                                          const wchar_t *outp = currentVarTrack->image_glob[i].c_str();
                                          std::wstring pw(outp);
                                          std::string outp_str(pw.begin(), pw.end());
                                          const char *fname = outp_str.c_str();
#else
                                          const char *fname = currentVarTrack->image_glob[i].c_str();
#endif
                                          g_mutex.unlock();
                                          data = SkData::MakeFromFileName(fname);
                                          if (!data)
                                              throw std::runtime_error("Error: file not found");
#if !defined(OLD_SKIA) || OLD_SKIA == 0
                                          sk_sp<SkImage> image = SkImages::DeferredFromEncodedData(data);
#else
                                          sk_sp<SkImage> image = SkImage::MakeFromEncoded(data);
#endif
                                          if (!image)
                                              throw std::runtime_error("Failed to decode an image");
                                          // if image is not explicitly decoded, it might be lazily decoded during drawing
                                          sk_sp<SkImage> image_decoded = image->makeRasterImage( SkImage::kAllow_CachingHint);
                                          g_mutex.lock();
                                          imageCache[i] = image_decoded;
                                          g_mutex.unlock();
                                      }
                                  }
                              }).wait();

        if (currentVarTrack->type == HGW::TrackType::IMAGES) {
            currentVarTrack->appendImageLabels(bStart, bLen);
        }
    }

    void GwPlot::drawTiles() {
        liveVariantIndex = -1;  // no variant is open in the alignment view
        currentVarTrack = &variantTracks[variantFileSelection];
        int bStart = currentVarTrack->blockStart;

        setGlfwFrameBufferSize();
        setScaling();
        currentVarTrack->iterateToIndex(bStart + opts.number.x * opts.number.y);
        prepareTileCache();
        bboxes = tileBoundingBoxes();
        if (currentVarTrack->image_glob.empty()) {
            tileDrawingThread();  // draws images from variant file
        } else {
            tileLoadingThread();  // loads static images in .png format
        }

        std::vector<std::string> srtLabels;
        std::string &fileName = variantTracks[variantFileSelection].fileName;
        auto &fileSeenLabels = seenLabels[fileName];  // looked up once, not per tile
        srtLabels.reserve(fileSeenLabels.size());
        for (auto &itm: fileSeenLabels) {
            srtLabels.push_back(itm);
        }
        std::sort(srtLabels.begin(), srtLabels.end());
        auto pivot = std::find_if(srtLabels.begin(),  // put PASS at front if available, forces labels to have some order
                                  srtLabels.end(),
                                  [](const std::string& s) -> bool {
                                      return s == "PASS";
                                  });
        if (pivot != srtLabels.end()) {
            std::rotate(srtLabels.begin(), pivot, pivot + 1);
        }

        rasterCanvas->drawPaint(opts.theme.bgPaintTiled);
        SkSamplingOptions sampOpts = SkSamplingOptions();
        int i = bStart;
        for (auto &b : bboxes) {
            SkRect rect;
            auto cached = imageCache.find(i);
            if (cached != imageCache.end()) {
                const sk_sp<SkImage> &img = cached->second;
                int w = img->width();
                int h = img->height();
                float ratio = (float)w / (float)h;
                float box_ratio = (float)b.width / (float)b.height;
                if (currentVarTrack->type != HGW::TrackType::IMAGES) {
                    rect.setXYWH(b.xStart, b.yStart, b.width, b.height);
                } else if (box_ratio > ratio) {
                    // Box is wider than the image (relative to their heights)
                    float newHeight = b.height;
                    float newWidth = newHeight * ratio;
                    rect.setXYWH(b.xStart, b.yStart, newWidth, newHeight);
                } else {
                    // Box is taller than the image (relative to their widths)
                    float newWidth = b.width;
                    float newHeight = newWidth / ratio;
                    rect.setXYWH(b.xStart, b.yStart, newWidth, newHeight);
                }
                rasterCanvas->drawImageRect(img, rect, sampOpts);
                if (i >= (int)currentVarTrack->multiLabels.size()) {
                    ++i; continue;
                }
                if (i - bStart != mouseOverTileIndex) {
                    currentVarTrack->multiLabels[i].mouseOver = false;
                }
                currentVarTrack->multiLabels[i].visited = true;  // its tile is on screen
                // A rendered tile ends with its chromosome name and ideogram, gap * 4 tall before scaling
                const float ideogramHeight = currentVarTrack->type != HGW::TrackType::IMAGES
                                             ? gap * 4 / tileRenderScale(b, monitorScale) : 0;
                Drawing::drawLabel(opts, rasterCanvas, rect, currentVarTrack->multiLabels[i], fonts, fileSeenLabels, srtLabels,
                                   ideogramHeight);
            }
            ++i;
        }
        ++frameId;
        imageCacheQueue.clear();
        imageCacheQueue.emplace_back(frameId, rasterSurfacePtr[0]->makeImageSnapshot());
        // The main loop presents once, after Skia and ImGui have finished.
        redraw = false;
    }

    void GwPlot::runDrawOnCanvas(SkCanvas *canvas, bool force_buffered_reads) {
        fetchRefSeqs();
        if (force_buffered_reads && !holdReads) processed = false;  // the reads held may be none
        holdReads = force_buffered_reads;
        if (coverageOnlyStale()) processed = false;
        processBam();
        setScaling();
        canvas->drawPaint(opts.theme.bgPaint);
        SkRect clip;

        for (auto &cl: collections) {
            if (cl.skipDrawingCoverage && cl.skipDrawingReads) {  // keep read and coverage area
                continue;
            }
            canvas->save();
            // for now cl.skipDrawingCoverage and cl.skipDrawingReads are almost always the same
            if ((!cl.skipDrawingCoverage && !cl.skipDrawingReads) || imageCacheQueue.empty()) {
                clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.readH + cl.covH - gap);
                canvas->clipRect(clip, false);
            } else if (cl.skipDrawingCoverage) {
                clip.setXYWH(cl.xOffset, cl.yOffset, cl.regionPixels, cl.readH - gap);
                canvas->clipRect(clip, false);
            } else if (cl.skipDrawingReads){
                clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.covH);
                canvas->clipRect(clip, false);
            }  // else no clip
            clipToPage(canvas);  // a saved PDF or SVG shows the page as it is scrolled on screen
            canvas->drawPaint(opts.theme.bgPaint);

            if (!cl.skipDrawingReads && cl.bamIdx >= 0 && !bams.empty() && (cl.readH > 0 || streamsReads(cl.regionLen))) {  // none with no read rows

                if (coverageOnly(*cl.region)) {
                    if (cl.readH > 0) drawCoverageOnlyNote(canvas, cl);
                } else if (streamsReads(cl.regionLen)) {
                    cl.clear();
                    streamReads(cl, canvas);
                } else {
                    Drawing::drawCollection(opts, cl, canvas, fonts, bam_paths, ctx);
                }
            }
            canvas->restore();
        }

        if (opts.max_coverage) {
            SkAutoCanvasRestore keep(canvas, true);
            clipToPage(canvas);
            Drawing::drawCoverage(opts, collections, canvas, fonts, bam_paths, ctx);
        }
        Drawing::drawRef(opts, regions, canvas, fonts, ctx);
        Drawing::drawTranslationTrack(opts, regions, canvas, fonts, ctx, translation_hover_frame, translation_hover_active);
        Drawing::drawBorders(opts, canvas, tracks, ctx);
        {
            SkAutoCanvasRestore keep(canvas, true);
            clipToPage(canvas);
            Navigate::updateMotifTracks(*this);
            Drawing::drawTracks(opts, canvas, tracks, regions, fonts, ctx, &collections);
        }
        Drawing::drawChromLocation(opts, fonts, regions, ideogram, canvas, ctx);
        if (selectedBasePos >= 0) {
            drawSelectedBase(canvas);
        }
    }

    void GwPlot::runDraw(bool force_buffered_reads) {
        runDrawOnCanvas(rasterCanvas, force_buffered_reads);
    }

    void GwPlot::runDrawNoBufferOnCanvas(SkCanvas* canvas) {
//        std::chrono::high_resolution_clock::time_point initial = std::chrono::high_resolution_clock::now();
        const int shownBams = visibleBams();
        if (shownBams == 0) {
            runDrawOnCanvas(canvas, false);  // none open, or all hidden: tracks only
            return;
        }
        canvas->drawPaint(opts.theme.bgPaint);

        fetchRefSeqs();

        // This is a subset of processBam function:
        samMaxY = opts.ylim;
        collections.resize(shownBams * regions.size());
        int idx = 0;
        for (int i=0, slot=-1; i<(int)bams.size(); ++i) {
            if (bamHidden(i)) continue;
            ++slot;
            for (int j=0; j<(int)regions.size(); ++j) {
                Utils::Region *reg = &regions[j];
                Segs::ReadCollection &col = collections[idx];
                col.skipDrawingCoverage = false;
                col.bamIdx = i;
                col.slot = slot;
                col.rows = slot < (int)panes.size() ? panes[slot].rows : 0;
                col.name = bamLabel(i);
                if (!col.levelsStart.empty()) {
                    col.clear();
                }
                col.regionIdx = j;
                col.region = reg;
                if (coverageOnly(*reg)) {  // beyond max-view: sampled coverage, no reads
                    col.covArr.clear();
                    col.mmVector.clear();
                    col.coverageOnlyView = true;
                    if (!opts.max_coverage) col.sampledCov.clear();
                    else if (sampleStale(col)) sampleCoverage(col, i);  // kept while the view is unchanged
                    idx += 1;
                    continue;
                }
                col.sampledCov.clear();
                col.coverageOnlyView = false;
                if (opts.max_coverage) {
                    col.covArr.resize(reg->end - reg->start + 1, 0);
                }
                if (opts.snp_threshold > reg->end - reg->start) {
                    col.makeEmptyMMArray();
                } else if (!col.mmVector.empty()) {
                    col.mmVector.clear();
                }
                idx += 1;
            }
        }
        setScaling();

        SkRect clip;
        if (!imageCacheQueue.empty() && collections.size() > 1) {
            Drawing::drawFrameImage(canvas, imageCacheQueue.back().second);
            float topH = refSpace + (totalCovY == 0 ? fonts.overlayHeight : 0);
            clip.setXYWH(0, 0, drawingWidth(), topH);
            canvas->drawRect(clip, opts.theme.bgPaint);
            float bamBottomY = panes.empty() ? topH : panes.back().readTop + panes.back().readH;
            clip.setXYWH(0, bamBottomY, drawingWidth(), fb_height);
            canvas->drawRect(clip, opts.theme.bgPaint);

        }

        for (auto &cl: collections) {
            if (cl.skipDrawingCoverage && cl.skipDrawingReads) {  // keep read and coverage area
                continue;
            }
            canvas->save();

            // for now cl.skipDrawingCoverage and cl.skipDrawingReads are almost always the same
            if ((!cl.skipDrawingCoverage && !cl.skipDrawingReads) || imageCacheQueue.empty()) {
                clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.yPixels - gap);
                canvas->clipRect(clip, false);
            } else if (cl.skipDrawingCoverage) {
                clip.setXYWH(cl.xOffset, cl.yOffset, cl.regionPixels, cl.readH - gap);
                canvas->clipRect(clip, false);
            } else if (cl.skipDrawingReads){
                clip.setXYWH(cl.xOffset, cl.yOffset - cl.covH, cl.regionPixels, cl.covH);
                canvas->clipRect(clip, false);
            }  // else no clip

            canvas->drawPaint(opts.theme.bgPaint);

            if (!cl.skipDrawingReads && coverageOnly(*cl.region)) {
                drawCoverageOnlyNote(canvas, cl);
            } else if (!cl.skipDrawingReads) {
                streamReads(cl, canvas);
            }
            canvas->restore();
        }

        if (opts.max_coverage) {
            Drawing::drawCoverage(opts, collections, canvas, fonts, bam_paths, ctx);
        }

        Drawing::drawRef(opts, regions, canvas, fonts, ctx);
        Drawing::drawTranslationTrack(opts, regions, canvas, fonts, ctx, translation_hover_frame, translation_hover_active);
        Drawing::drawBorders(opts, canvas, tracks, ctx);
        Navigate::updateMotifTracks(*this);
        Drawing::drawTracks(opts, canvas, tracks, regions, fonts, ctx, &collections);
        Drawing::drawChromLocation(opts, fonts, regions, ideogram, canvas, ctx);
        if (selectedBasePos >= 0) {
            drawSelectedBase(canvas);
        }
//        std::cerr << " time runDrawNoBufferOnCanvas " << (std::chrono::duration_cast<std::chrono::milliseconds >(std::chrono::high_resolution_clock::now() - initial).count()) << std::endl;
    }

    void GwPlot::runDrawNoBuffer() {
        runDrawNoBufferOnCanvas(rasterCanvas);
    }


    void GwPlot::prepareSelectedRegion() {

    }


    std::string GwPlot::flushLog() {
        std::string raw_output = outStr.str();
        // Remove any lines containing carriage returns
        std::stringstream processed;
        std::string line;
        std::istringstream lines(raw_output);
        while (std::getline(lines, line)) {
            if (line.find('\r') == std::string::npos) {
                processed << line;
                if (!lines.eof()) {
                    processed << '\n';
                }
            }
        }
        outStr.str("");
        outStr.clear();
        return processed.str();
    }

    void addAlignmentToSelectedRegion() {

    }


    sk_sp<SkImage> GwPlot::makeImage() {
        makeRasterSurface();
        runDraw();
        sk_sp<SkImage> img(rasterSurfacePtr[0]->makeImageSnapshot());
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
        return img;
    }

    void GwPlot::rasterToPng(const char* path) {
        sk_sp<SkImage> img(rasterSurfacePtr[0]->makeImageSnapshot());
        if (!img) { return; }

#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkPngEncoder::Options options;
        sk_sp<SkData> png(SkPngEncoder::Encode(nullptr, img.get(), options));
#else
        sk_sp<SkData> png(img->encodeToData());
#endif

        if (!png) { return; }
        FILE* fout = fopen(path, "wb");
        if (fout == nullptr) {
            std::cerr << "Error: could not open " << path << " for writing\n";
            return;
        }
        fwrite(png->data(), 1, png->size(), fout);
        fclose(fout);
    }

#ifndef __EMSCRIPTEN__
    void GwPlot::saveToPdf(const char* path, bool force_buffered_reads) {
        SkFILEWStream out(path);
        SkDynamicMemoryWStream buffer;
        // We need to redraw everything
        redraw = true;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
        auto pdfDocument = PdfExport::makeDocument(&buffer);
        SkCanvas *canvas = pdfDocument->beginPage(opts.dimensions.x, opts.dimensions.y);
        setImageSize(opts.dimensions.x, opts.dimensions.y);
        if (opts.link_op == 0 && !force_buffered_reads) {
            runDrawNoBufferOnCanvas(canvas);
        } else {
            runDrawOnCanvas(canvas, force_buffered_reads);
        }
        pdfDocument->close();
        buffer.writeToStream(&out);
        // Make sure later draw calls are not skipped
        redraw = true;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
    }

    void GwPlot::saveToSvg(const char* path, bool force_buffered_reads) {
        SkFILEWStream out(path);
        redraw = true;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
        setImageSize(opts.dimensions.x, opts.dimensions.y);
        SkPictureRecorder recorder;
        SkCanvas* canvas = recorder.beginRecording(SkRect::MakeWH(opts.dimensions.x, opts.dimensions.y));
        if (opts.link_op == 0 && !force_buffered_reads) {
            runDrawNoBufferOnCanvas(canvas);
        } else {
            runDrawOnCanvas(canvas, force_buffered_reads);
        }
        sk_sp<SkPicture> picture = recorder.finishRecordingAsPicture();
        std::unique_ptr<SkCanvas> svgCanvas = SkSVGCanvas::Make(SkRect::MakeWH(opts.dimensions.x, opts.dimensions.y), &out);
        if (svgCanvas) {
            picture->playback(svgCanvas.get());
        };
        redraw = true;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
    }
#endif  // __EMSCRIPTEN__

    std::pair<const uint8_t*, size_t> GwPlot::encodeToPng(int compression_level) {
        assert (rasterSurface != nullptr);
        sk_sp<SkImage> img = rasterSurface->makeImageSnapshot();
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkPngEncoder::Options options;
        options.fZLibLevel = compression_level;
        sk_sp<SkData> png(SkPngEncoder::Encode(nullptr, img.get(), options));
#else
        sk_sp<SkData> png(img->encodeToData());  // sk_sp is a shared pointer
#endif
        m_encodedPngData = png; // Store as a member variable of type sk_sp<SkData>
        return {static_cast<const uint8_t*>(m_encodedPngData->data()), m_encodedPngData->size()};
    }

    std::pair<const uint8_t*, size_t> GwPlot::encodeToJpeg(int quality) {
        assert(rasterSurface != nullptr);
        sk_sp<SkImage> img = rasterSurface->makeImageSnapshot();
        SkJpegEncoder::Options options;
        options.fQuality = quality;
#if defined(_WIN32)  // For Windows convert SkImage to SkPixmap
        std::cerr << "Error: this function is not supported for Windows at the moment\n";
        return {nullptr, 0};
#else
    #if !defined(OLD_SKIA) || OLD_SKIA == 0
        m_encodedJpegData = SkJpegEncoder::Encode(nullptr, img.get(), options);
        return {static_cast<const uint8_t*>(m_encodedJpegData->data()), m_encodedJpegData->size()};
    #else
        SkBitmap bitmap;
        if (!bitmap.tryAllocPixels(SkImageInfo::MakeN32Premul(img->width(), img->height()))) {
            std::cerr << "Error: failed to allocate bitmap for JPEG encoding\n";
            return {nullptr, 0};
        }
        if (!img->readPixels(nullptr, bitmap.pixmap(), 0, 0)) {
            std::cerr << "Error: failed to read pixels from image\n";
            return {nullptr, 0};
        }
        SkDynamicMemoryWStream stream;
        if (!SkJpegEncoder::Encode(&stream, bitmap.pixmap(), options)) {
            std::cerr << "Error: JPEG encoding failed\n";
            return {nullptr, 0};
        }
        sk_sp<SkData> data = stream.detachAsData();
        m_encodedJpegData = data;
        return {static_cast<const uint8_t*>(data->data()), data->size()};
    #endif
#endif
    }

    bool imageToPng(sk_sp<SkImage> &img, std::filesystem::path &path) {
        if (!img) { std::cerr << "Error: there is no image to write\n"; return false; }
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkPngEncoder::Options options;
        sk_sp<SkData> png(SkPngEncoder::Encode(nullptr, img.get(), options));
#else
        sk_sp<SkData> png(img->encodeToData());
#endif
        if (!png) { std::cerr << "Error: Png creation failed\n"; return false; }
#if defined(_WIN32)
        const wchar_t* outp = path.c_str();
        std::wstring pw(outp);
        std::string outp_str(pw.begin(), pw.end());
        SkFILEWStream out(outp_str.c_str());
#else
        SkFILEWStream out(path.c_str());
#endif
        if (!out.isValid() || !out.write(png->data(), png->size())) {
            std::cerr << "Error: could not write " << path.string() << "\n";
            return false;
        }
        return true;
    }

    bool imagePngToStdOut(sk_sp<SkImage> &img) {
        if (!img) { std::cerr << "Error: there is no image to write\n"; return false; }
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkPngEncoder::Options options;
        sk_sp<SkData> png(SkPngEncoder::Encode(nullptr, img.get(), options));
#else
        sk_sp<SkData> png(img->encodeToData());
#endif
        if (!png) { std::cerr << "Error: Png creation failed\n"; return false; }
        FILE* fout = stdout;
        if (isatty(fileno(fout))) {  // it would fill the terminal with nonsense
            std::cerr << NO_IMAGE;
            return true;
        }
#if defined(_WIN32) || defined(_WIN64)
        HANDLE h = (HANDLE) _get_osfhandle(_fileno(fout));
        DWORD t = GetFileType(h);
	    if (t == FILE_TYPE_CHAR) {
        } // fine
	    if (t != FILE_TYPE_PIPE) {
	        std::cerr << "Error: attempting to write to a bad PIPE. This is unsupported on Windows" <<  std::endl;
            std::exit(-1);
        }
#endif
        if (fwrite(png->data(), 1, png->size(), fout) != png->size() || fflush(fout) != 0) {
            std::cerr << "Error: could not write the image to standard output\n";
            return false;
        }
        return true;
    }

    bool imagePngToFile(sk_sp<SkImage> &img, const std::string &path) {
        if (!img) { std::cerr << "Error: there is no image to write\n"; return false; }
#if !defined(OLD_SKIA) || OLD_SKIA == 0
        SkPngEncoder::Options options;
        sk_sp<SkData> png(SkPngEncoder::Encode(nullptr, img.get(), options));
#else
        sk_sp<SkData> png(img->encodeToData());
#endif
        if (!png) { std::cerr << "Error: Png creation failed\n"; return false; }
        FILE* fout = fopen(path.c_str(), "wb");
        if (fout == nullptr) {
            std::cerr << "Error: could not open " << path << " for writing\n";
            return false;
        }
        const bool written = fwrite(png->data(), 1, png->size(), fout) == png->size();
        if (fclose(fout) != 0 || !written) {
            std::cerr << "Error: could not write " << path << "\n";
            return false;
        }
        return true;
    }


    void drawImageCommands(Manager::GwPlot &plot, SkCanvas *canvas, std::vector<std::string> &extra_commands) {

        plot.setImageSize(plot.opts.dimensions.x, plot.opts.dimensions.y);
        bool stream_reads = plot.opts.link_op == 0;
        if (!extra_commands.empty()) {
            plot.regionSelection = 0;
            for (const auto& command: extra_commands) {
                plot.inputText = command;
                plot.commandProcessed();
                if (std::any_of(plot.regions.begin(), plot.regions.end(), [](const Utils::Region& r) { return r.sortOption != 0; })) {
                    stream_reads = false;
                }
            }
        }
        if (!plot.bam_fit.empty()) stream_reads = false;  // fitting needs every read placed first
        if (!plot.expandedIns.empty()) {
            // Gaps need the reads kept, and are opened by copying slices of the finished frame
            const int w = std::max(1, (int)plot.fb_width), h = std::max(1, (int)plot.fb_height);
#if !defined(OLD_SKIA) || OLD_SKIA == 0
            auto surface = SkSurfaces::Raster(SkImageInfo::MakeN32Premul(w, h));
#else
            auto surface = SkSurface::MakeRasterN32Premul(w, h);
#endif
            if (surface) {
                plot.runDrawOnCanvas(surface->getCanvas());
                plot.drawFrameWithGaps(canvas, surface->makeImageSnapshot());
                return;
            }
        }
        if (stream_reads) {
            plot.runDrawNoBufferOnCanvas(canvas);
        } else {
            plot.runDrawOnCanvas(canvas);
        }
        plot.drawCentreLines(canvas);
    }

    size_t GwPlot::sizeOfBams() {
        return bams.size();
    }

    size_t GwPlot::sizeOfRegions() {
        return regions.size();
    }

    // Get terminal size
//    void GwPlot::getTerminalSize() {
//        terminal_cols = 80;  // defaults
//        terminal_rows = 24;
//        terminal_width_pixels = -1;
//        terminal_height_pixels = -1;
//
//#ifdef G_OS_WIN32
//        HANDLE chd = GetStdHandle(STD_OUTPUT_HANDLE);
//        CONSOLE_SCREEN_BUFFER_INFO csb_info;
//
//        if (chd != INVALID_HANDLE_VALUE && GetConsoleScreenBufferInfo(chd, &csb_info)) {
//            terminal_cols = csb_info.srWindow.Right - csb_info.srWindow.Left + 1;
//            terminal_rows = csb_info.srWindow.Bottom - csb_info.srWindow.Top + 1;
//        }
//#else
//        struct winsize w;
//        if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &w) >= 0 ||
//            ioctl(STDERR_FILENO, TIOCGWINSZ, &w) >= 0 ||
//            ioctl(STDIN_FILENO, TIOCGWINSZ, &w) >= 0) {
//            terminal_cols = w.ws_col;
//            terminal_rows = w.ws_row;
//            terminal_width_pixels = w.ws_xpixel;
//            terminal_height_pixels = w.ws_ypixel;
//        }
//#endif
//
//        if (terminal_cols <= 0) terminal_cols = 80;
//        if (terminal_rows <= 2) terminal_rows = 24;
//        if (terminal_width_pixels <= 0) terminal_width_pixels = -1;
//        if (terminal_height_pixels <= 0) terminal_height_pixels = -1;
//    }
}
