#include "online/online_files.h"
//
// Created by Kez Cleal on 23/08/2022.
//
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <streambuf>
#include <iterator>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <GLFW/glfw3.h>
#define SK_GL
#include "hts_funcs.h"
#include "parser.h"
#include "plot_manager.h"
#include "drawing.h"
#include "plot_commands.h"
#include "bundle.h"
#include "menu.h"
#include "help.h"
#include "imgui.h"
#include "segments.h"
#include "termcolor.h"
#include "term_out.h"
#include "themes.h"


namespace Manager {

    enum PlotItem {
        NO_REGIONS = -1,
        REFERENCE_TRACK = -2,
        TRACK = -3
    };

    constexpr int DRAG_UNSET = -1000000;

    struct TipBounds {
        int lower, upper;
        std::string cmd;
    };
    TipBounds getToolTipBounds(std::string &inputText) {
        if (inputText.empty()) {
            return {0, (int)  Help::basicCommands().size()-1, ""};
        }
        int max_i = 0;
        int min_i = 0;
        int idx = 0;
        bool any_matches = false;
        for (const auto &cmd : Help::basicCommands()) {
            std::string cmd_s = cmd;
            if (Utils::startsWith(cmd_s, inputText) || Utils::startsWith(inputText, cmd_s)) {
                if (min_i == 0 && idx) {
                    min_i = idx;
                }
                if (idx > max_i) {
                    max_i = idx;
                }
                any_matches = true;
            }
            idx += 1;
        }
        if (any_matches) {
            return {min_i, max_i, Help::basicCommands()[max_i]};
        } else {
            return {0, (int)Help::basicCommands().size()-1, ""};
        }
    }

    void GwPlot::resizeTrackBoundary(size_t index, float y) {
        if (index>=tracks.size() || tracks[index].px_height<=0) return;  // hidden
        const int previousRegion=regionSelection;
        const float x=drawingWidth()*.5f;
        float top=trackTopOf((int)index);
        // Enter the existing native drag path with a known boundary, then apply
        // its final pointer position. No read/track resize mathematics is copied.
        pointerEvent("press",x,top,GLFW_MOUSE_BUTTON_LEFT,0,0,0);
        // Boundary 0 is the top of the panel, i.e. of the first track shown
        bool first=true;
        for (size_t i=0;i<index;++i) if (tracks[i].px_height>0) first=false;
        boundaryIndex=first?0:int(index); tabBorderPress=true;
        mousePos(x,y);
        pointerEvent("cancel",x,y,GLFW_MOUSE_BUTTON_LEFT,0,0,0);
        regionSelection=previousRegion;
    }

    void GwPlot::setCollectionVScroll(size_t index, int value) {
        if (remoteCommand) {
            if (index < remoteScrollbars.size()) remoteScrollbars[index].value = value;
            remoteCommand("vscroll " + std::to_string(index) + " " + std::to_string(value));
            return;
        }
        if (index >= collections.size()) return;
        auto& cl = collections[index];
        if (cl.regionIdx < 0 || cl.regionIdx >= (int)regions.size()) return;
        const int nextScroll = std::max(0, value);
        if (nextScroll == cl.vScroll) return;
        cl.vScroll = nextScroll;
        cl.resetDrawState();
        cl.levelsStart.clear();
        cl.levelsEnd.clear();
        cl.linked.clear();
        for (auto& read : cl.readQueue) read.y = -1;
        int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false,
                              regions[cl.regionIdx].getSortOption());
        samMaxY = std::max(samMaxY, maxY);
        redraw = true;
        processed = true;
    }

    // Set an absolute vertical read-scroll offset across all collections and
    // re-run the layout. Mirrors the Ctrl+[ / Ctrl+] handling in registerKey
    // (see the reset block below), but takes an absolute value rather than a step.
    void GwPlot::setVScroll(int value) {
        if (collections.empty() || regions.empty()) {
            return;
        }
        int v = std::max(0, value);
        for (auto & cl : collections) {
            cl.vScroll = v;
        }
        redraw = true;
        processed = true;
        imageCacheQueue.clear();
        for (auto & cl : collections) {
            cl.resetDrawState();
            cl.levelsStart.clear();
            cl.levelsEnd.clear();
            cl.linked.clear();
            Utils::SortType srt_option = regions[cl.regionIdx].getSortOption();
            for (auto &itm: cl.readQueue) { itm.y = -1; }
            int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, srt_option);
            samMaxY = (maxY > samMaxY || opts.tlen_yscale) ? maxY : samMaxY;
        }
    }

    static std::string longestCommonPrefix(const std::vector<std::string>& v) {
        if (v.empty()) return "";
        if (v.size() == 1) return v[0];
        std::string prefix = v[0];
        for (size_t i = 1; i < v.size(); ++i) {
            size_t j = 0;
            while (j < prefix.size() && j < v[i].size() && prefix[j] == v[i][j]) ++j;
            prefix.resize(j);
            if (prefix.empty()) break;
        }
        return prefix;
    }

    static bool tryGenomeTagCompletion(std::string& inputText, int& charIndex, Themes::IniOptions& opts) {
        std::vector<std::string> parts = Utils::split(inputText, ' ');
        size_t tagIdx = 0;
        bool wantsTag = false;
        if (parts.size() >= 2 && parts[0] == "online") {
            wantsTag = true;
            tagIdx = 1;
        } else if (parts.size() >= 3 && parts[0] == "load" && parts[1] == "ideogram") {
            wantsTag = true;
            tagIdx = 2;
        }
        if (!wantsTag) return false;

        std::string prefix = parts[tagIdx];
        std::vector<std::string> matches;
        for (const auto& kv : opts.myIni["genomes"]) {
            if (Utils::startsWith(kv.first, prefix)) {
                matches.push_back(kv.first);
            }
        }
        if (matches.empty()) return false;

        std::string lcp = longestCommonPrefix(matches);
        if (lcp.empty()) return false;

        parts[tagIdx] = lcp;
        inputText = parts[0];
        for (size_t i = 1; i < parts.size(); ++i) inputText += " " + parts[i];
        charIndex = (int)inputText.size();
        return true;
    }

    // True for a key the user has given to something in Settings > Keymap
    bool GwPlot::keyInKeymap(int key) const {
        for (int used : {opts.scroll_right, opts.scroll_left, opts.scroll_down, opts.scroll_up, opts.next_region_view,
                         opts.previous_region_view, opts.zoom_out, opts.zoom_in, opts.cycle_link_mode, opts.find_alignments}) {
            if (key == used) return true;
        }
        return false;
    }

    // keeps track of input commands. returning GLFW_KEY_UNKNOWN stops further processing of key codes
    int GwPlot::registerKey(GLFWwindow* wind, int key, int scancode, int action, int mods) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
	    if (key == GLFW_KEY_LEFT_CONTROL || key == GLFW_KEY_LEFT_SUPER || key == GLFW_KEY_RIGHT_CONTROL || key == GLFW_KEY_RIGHT_SUPER) {
		    if (action == GLFW_PRESS || action == GLFW_REPEAT) {
			    ctrlPress = true;
		    } else if (action == GLFW_RELEASE) {
                ctrlPress = false;
            }
            return key;
	    } else if (key == GLFW_KEY_LEFT_SHIFT || key == GLFW_KEY_RIGHT_SHIFT) {
            if (action == GLFW_PRESS || action == GLFW_REPEAT) {
                shiftPress = true;
            } else if (action == GLFW_RELEASE) {
                shiftPress = false;
            }
            return key;
        } else if (action == GLFW_RELEASE) {
            return key;
        }
        // intercept a few shortcuts here
        if (ctrlPress) {
            bool reset = false;
            if (undo && !captureText && mode != SETTINGS) {
                // Match the letter typed, not its place on the keyboard: Z and Y move between layouts
                const char* name = wind ? glfwGetKeyName(key, scancode) : nullptr;
                const char letter = name && name[0] && !name[1] ? (char)std::tolower((unsigned char)name[0])
                                  : key == GLFW_KEY_Z ? 'z' : (key == GLFW_KEY_Y ? 'y' : '\0');
                if (letter == 'z' || letter == 'y') {
                    inputText = (letter == 'y' || shiftPress || (mods & GLFW_MOD_SHIFT)) ? "redo" : "undo";
                    charIndex = (int)inputText.size();
                    std::ostringstream ignored;  // a shortcut that does nothing should not open the output window
                    Commands::run_command_map(this, inputText, ignored);
                    inputText.clear();
                    charIndex = 0;
                    return GLFW_KEY_UNKNOWN;
                }
            }
            if (key == GLFW_KEY_C) {
                triggerClose = true;
                return GLFW_KEY_UNKNOWN;
            } else if ((key == GLFW_KEY_KP_ADD || key == GLFW_KEY_EQUAL) && !regions.empty()) {
                int step = std::max(2, (int)((opts.tlen_yscale ? opts.max_tlen : opts.ylim) * 0.1));
                if (!opts.tlen_yscale) {
                    opts.ylim += step;
                    samMaxY = opts.ylim;
                } else {
                    opts.max_tlen += step;
                    samMaxY = opts.max_tlen;
                }
                reset = true;
            } else if (key == GLFW_KEY_MINUS && !regions.empty()) {
                if (!opts.tlen_yscale) {
                    opts.ylim = std::max(1, opts.ylim - std::max((int)(opts.ylim * 0.1), 2));
                    samMaxY = opts.ylim;
                } else {
                    opts.max_tlen = std::max(10, opts.max_tlen - std::max((int)(opts.max_tlen * 0.1), 2));
                    samMaxY = opts.max_tlen;
                }
                reset = true;
            } else if (key == GLFW_KEY_LEFT_BRACKET && !collections.empty() && !regions.empty()) {
                for (auto & cl: collections) {
                    cl.vScroll = std::max(0, cl.vScroll - std::max((int)(opts.ylim * 0.1), 2));
                }
                reset = true;
            } else if (key == GLFW_KEY_RIGHT_BRACKET && !collections.empty() && !regions.empty()) {
                for (auto & cl: collections) {
                    cl.vScroll += std::max((int)(opts.ylim * 0.1), 2);
                }
                reset = true;
            }
            if (reset) {
                restackAlignments();
                return GLFW_KEY_UNKNOWN;
            }
            // Fall though to other functions
        }

        if ( (key == GLFW_KEY_SLASH && !captureText) || (shiftPress && key == GLFW_KEY_SEMICOLON && !captureText)) {
            captureText = true;
            skipNextChar = true;  // don't forward the activating '/' or ':' into the command box
            inputText = "";
            charIndex = 0;
            textFromSettings = false;
            return key;
        }
        if (key == GLFW_KEY_TAB && !captureText) {
            if (variantTracks.empty()) {
                return GLFW_KEY_UNKNOWN;
            }
            assert (variantFileSelection < variantTracks.size());
            currentVarTrack = &variantTracks[variantFileSelection];
            if (currentVarTrack == nullptr) {
                return key;
            }

            if (mode == Manager::SINGLE && singleTileIsLive()) {
                return GLFW_KEY_UNKNOWN;  // a 1 x 1 grid is the alignment view, there are no tiles to show
            }
            if (mode == Manager::SINGLE && !regions.empty() && (!currentVarTrack->multiRegions.empty() || currentVarTrack->type == HGW::TrackType::IMAGES) ) {
                mode = Manager::TILED;
                redraw = true;
                processed = false;
                imageCacheQueue.clear();
                mouseOverTileIndex = 0;
                return key;
            }
            if (mode == Manager::TILED && !regions.empty()) {
                mode = Manager::SINGLE;
                redraw = true;
                processed = false;
                imageCacheQueue.clear();
                if (currentVarTrack->blockStart < (int)currentVarTrack->multiRegions.size()) {
                    assert (!currentVarTrack->multiRegions[currentVarTrack->blockStart].empty());
                    if (currentVarTrack->multiRegions[currentVarTrack->blockStart][0].chrom.empty()) {
                        return key; // check for "" no chrom set
                    } else {
                        showRegions(currentVarTrack->multiRegions[currentVarTrack->blockStart]);
                        liveVariantIndex = currentVarTrack->blockStart;
                        redraw = true;
                        processed = false;
                        fetchRefSeqs();
                        glfwPostEmptyEvent();
                    }
                }
                return key;
            }
        }
        if (!captureText) {
            if (ctrlPress && key == opts.repeat_command) {
                if (mode == SETTINGS) {
                    return key;
                }
                out << std::endl;
                if (!commandHistory.empty()) {
                    inputText = commandHistory.back();
                }
            } else if ((mods & GLFW_MOD_ALT) && (key == GLFW_KEY_LEFT || key == GLFW_KEY_RIGHT) && mode != SETTINGS) {
                inputText = key == GLFW_KEY_LEFT ? "back" : "forward";  // as in a web browser
                commandProcessed(false);
                return GLFW_KEY_UNKNOWN;
            } else if (ctrlPress && (key == GLFW_KEY_F || key == GLFW_KEY_B) && mode == SINGLE && !regions.empty() && !tracks.empty()) {
                inputText = key == GLFW_KEY_F ? "next-feature" : "prev-feature";
                commandProcessed(false);
                return GLFW_KEY_UNKNOWN;
            } else if (ctrlPress && (key == GLFW_KEY_LEFT || key == GLFW_KEY_RIGHT) && !variantTracks.empty() &&
                       (mode == TILED || (mode == SINGLE && liveVariantIndex >= 0))) {
                // Ctrl / Cmd + arrow: next or previous variant (alignment view) or page of tiles
                stepVariant(key == GLFW_KEY_RIGHT ? 1 : -1);
                return GLFW_KEY_UNKNOWN;
            } else if (key == GLFW_KEY_N && action == GLFW_PRESS && !ctrlPress && !(mods & (GLFW_MOD_ALT | GLFW_MOD_CONTROL | GLFW_MOD_SUPER)) &&
                       !variantTracks.empty() && (mode == TILED || mode == SINGLE) && !keyInKeymap(key)) {
                Menu::pressNextUnlabelled(this, redraw);
                return GLFW_KEY_UNKNOWN;
            } else if ((key == GLFW_KEY_RIGHT || key == GLFW_KEY_LEFT || key == GLFW_KEY_UP || key == GLFW_KEY_DOWN) && shiftPress) {
#ifndef __EMSCRIPTEN__
                GLFWmonitor * monitor = glfwGetPrimaryMonitor();
                int monitor_xpos, monitor_ypos, monitor_w, monitor_h;
                int current_x, current_y;
                int current_w, current_h;
                glfwGetMonitorWorkarea(monitor, &monitor_xpos, &monitor_ypos, &monitor_w, &monitor_h);
                glfwGetWindowPos(wind, &current_x, &current_y);
                glfwGetWindowSize(wind, &current_w, &current_h);
                int new_x, new_y;
                int new_width, new_height;
                int step_x = monitor_w / 8;
                int step_y = monitor_h / 8;

                redraw = true;
                imageCacheQueue.clear();

                if (key == GLFW_KEY_RIGHT) {
                    if (current_x <= 0 && current_w < monitor_w ) {
                        new_x = 0;
                        new_width = std::min(current_w + step_x, monitor_w);
                    } else {
                        new_x = current_x + step_x;
                        new_width = monitor_w - new_x;
                    }
                    if (new_width < step_x) {
                        return GLFW_KEY_UNKNOWN; // key press is now ignored
                    }
                    glfwSetWindowPos(wind, new_x, current_y);
                    glfwSetWindowSize(wind, new_width, current_h);
                } else if (key == GLFW_KEY_LEFT) {
                    if (current_x <= 0 && current_w <= monitor_w ) {
                        new_x = 0;
                        new_width = current_w - step_x;
                    } else {
                        new_x = std::max(0, current_x - step_x);
                        new_width = std::min(monitor_w, current_w + new_x);
                    }
                    if (new_width < step_x) {
                        return GLFW_KEY_UNKNOWN;
                    }
                    glfwSetWindowPos(wind, new_x, current_y);
                    glfwSetWindowSize(wind, new_width, current_h);
                } else if (key == GLFW_KEY_UP) {
                    if (current_y <= step_y && current_h <= monitor_h ) {
                        new_y = 0;
                        new_height = current_h - step_y;
                    } else {
                        new_y = std::max(0, current_y - step_y);
                        new_height = std::min(monitor_h, current_h + step_y);
                    }
                    if (new_height < step_y) {
                        return GLFW_KEY_UNKNOWN;
                    }
                    glfwSetWindowPos(wind, current_x, new_y);
                    glfwSetWindowSize(wind, current_w, new_height);
                } else if (key == GLFW_KEY_DOWN) {
                    if (current_y <= step_y && current_h <= monitor_h - step_y) {
                        new_y = 0;
                        new_height = std::min(current_h + step_y, monitor_h);
                    } else {
                        new_y = std::min(monitor_h - step_y, current_y + step_y);
                        new_height = std::min(monitor_h - new_y, current_h + step_y);
                    }
                    if (new_height < step_y) {
                        return GLFW_KEY_UNKNOWN;
                    }
                    glfwSetWindowPos(wind, current_x, new_y);
                    glfwSetWindowSize(wind, current_w, new_height);
                }
                return GLFW_KEY_UNKNOWN;
#endif  // __EMSCRIPTEN__
            }
        } else { //  captureText here
            if (key == GLFW_KEY_ESCAPE) {
                captureText = false;
                processText = false;
                shiftPress = false;
                commandToolTipIndex = -1;
                xDrag = -1000000;
                yDrag = -1000000;
                if (mode == SETTINGS) {
                    if (opts.editing_underway) {
                        opts.editing_underway = false;
                        inputText = "";
                        charIndex = 0;
                        textFromSettings = true;
                    }
                    return GLFW_KEY_UNKNOWN;
                } else {
                    inputText = "";
                    charIndex = 0;
                }
                return GLFW_KEY_UNKNOWN;
            }

            const bool no_command_selected = commandToolTipIndex == -1;

            if (no_command_selected) {
                if (key == GLFW_KEY_ENTER || key == GLFW_KEY_KP_ENTER) {
                    captureText = false;
                    processText = true;
                    shiftPress = false;
                    redraw = false;
                    processed = true;
                    commandToolTipIndex = -1;
                    out << "\n";
                    return key;
                } else if (key == GLFW_KEY_TAB) {
                    if (mode != SETTINGS) {
                        if (tryGenomeTagCompletion(inputText, charIndex, opts)) {
                            commandToolTipIndex = -1;
                            return GLFW_KEY_UNKNOWN;
                        }
                        if ((Utils::startsWith(inputText, "load ") && !(inputText == "load ")) ||
                                (Utils::startsWith(inputText, "save ") && !(inputText == "save ")) ||
                                (Utils::startsWith(inputText, "snapshot ") && !(inputText == "snapshot "))) {
                            Term::clearLine(out);
                            Parse::tryTabCompletion(inputText, out, charIndex);
                            commandToolTipIndex = -1;
                            return GLFW_KEY_UNKNOWN;
                        }
                        TipBounds tip_bounds = getToolTipBounds(inputText);
                        if (tip_bounds.lower == tip_bounds.upper) {
                            inputText = tip_bounds.cmd;
                            charIndex = (int)inputText.size();
                        }
                        commandToolTipIndex = tip_bounds.upper;
                        return GLFW_KEY_UNKNOWN;
                    } else {
                        captureText = false;
                        processText = true;
                        shiftPress = false;
                        redraw = false;
                        processed = true;
                        commandToolTipIndex = -1;
                        return GLFW_KEY_ENTER;
                    }
                }
            } else {
                if (key == GLFW_KEY_ENTER || key == GLFW_KEY_KP_ENTER ) {
                    std::string inputText2 = Help::basicCommands()[commandToolTipIndex];
                    int charIndex2 = (int)inputText2.size();
                    if (Utils::startsWith(inputText2, inputText)) {
                        // immediately execute functions that don't need additional args
                        if ( Help::runsNow(inputText2) || (inputText2 == "online" && !opts.genome_tag.empty())) {
                            captureText = false;
                            processText = true;
                            shiftPress = false;
                            redraw = true;
                            processed = true;
                            inputText = inputText2;
                            charIndex = charIndex2;
                            commandToolTipIndex = -1;
                            out << "\n";
                            return GLFW_KEY_ENTER;
                        }

                    }
                    captureText = true;
                    processText = false;
                    shiftPress = false;
                    redraw = false;
                    processed = true;
                    inputText = inputText2;
                    inputText += " ";
                    charIndex = inputText.size();
                    commandToolTipIndex = -1;
                    return GLFW_KEY_UNKNOWN;
                }
            }

            if (!commandHistory.empty()) {
                if (mode != SETTINGS && commandToolTipIndex == -1) {
                    if (key == GLFW_KEY_UP && commandIndex > 0) {
                        commandIndex -= 1;
                        inputText = commandHistory[commandIndex];
                        charIndex = (int)inputText.size();
                        Term::clearLine(out);
                        return key;
                    } else if (key == GLFW_KEY_DOWN && commandIndex < (int)commandHistory.size() - 1) {
                        commandIndex += 1;
                        inputText = commandHistory[commandIndex];
                        charIndex = (int)inputText.size();
                        Term::clearLine(out);
                        return key;
                    }
                }
            }

            if (key == GLFW_KEY_LEFT) {
                charIndex = (charIndex - 1 >= 0) ? charIndex - 1 : charIndex;
                return key;
            } else if (key == GLFW_KEY_RIGHT) {
                charIndex = (charIndex < (int)inputText.size()) ? charIndex + 1 : charIndex;
                return key;
            }

            if (ctrlPress) {
                if (key == GLFW_KEY_V) {
                    const char* clipboard = glfwGetClipboardString(window);
                    if (clipboard != nullptr) {
                        std::string string = clipboard;
                        if (!string.empty()) {
                            inputText.append(string);
                            charIndex = (int)inputText.size();
                        }
                    }
                } else if (!inputText.empty()) {
                    if (key == GLFW_KEY_A) {
                        charIndex = 0;
                    } else if (key == GLFW_KEY_E) {
                        charIndex = (int)inputText.size();
                    } else if (key == GLFW_KEY_C) {
                        glfwSetClipboardString(window, inputText.c_str());
                    }
                }
                ctrlPress = false;
            } else {
                if (key == GLFW_KEY_BACKSPACE) {
                    if (!inputText.empty() && charIndex > 0) {
                        inputText.erase(charIndex - 1, 1);
                        charIndex -= 1;
                    }
                } else if (key == GLFW_KEY_DELETE) {
                    if (!inputText.empty() && charIndex < (int)inputText.size()) {
                        inputText.erase(charIndex, 1);
                    }
                }
                // Printable character insertion is handled by glfwSetCharCallback
                // (which receives correct Unicode codepoints from the OS).
                // determine which command prefix the user has typed
                TipBounds tip_bounds = getToolTipBounds(inputText);
                if (key == GLFW_KEY_TAB || key == GLFW_KEY_DOWN) {
                    if (Utils::startsWith(inputText, "load ") && !(inputText == "load ")) {
                        Term::clearLine(out);
                        Parse::tryTabCompletion(inputText, out, charIndex);
                        commandToolTipIndex = -1;
                        return GLFW_KEY_UNKNOWN;
                    }
                    if (commandToolTipIndex <= 0 || commandToolTipIndex <= tip_bounds.lower) {
                        commandToolTipIndex = tip_bounds.upper;
                    } else {
                        commandToolTipIndex = std::max(commandToolTipIndex - 1, tip_bounds.lower);
                    }
                    return GLFW_KEY_UNKNOWN;
                } else if (key == GLFW_KEY_UP) {
                    if (commandToolTipIndex < 0 || commandToolTipIndex >= tip_bounds.upper) {
                        commandToolTipIndex = tip_bounds.lower;
                    } else {
                        commandToolTipIndex = commandToolTipIndex + 1;
                    }
                    return GLFW_KEY_UNKNOWN;
                }
                if (tip_bounds.lower == tip_bounds.upper) {
                    commandToolTipIndex = -1;
                }
            }
        }
        if (key == GLFW_KEY_ENTER) {
            out << std::endl;
        }
        return key;
    }

    void GwPlot::removeBam(int index) {
        if (index < 0 || index >= (int) bams.size()) {
            std::ostream& outerr = (terminalOutput) ? std::cerr : outStr;
            outerr << termcolor::red << "Error:" << termcolor::reset << " bam index is out of range. Use 0-based indexing\n";
            return;
        }
        for (auto &cl: collections) {
            if (cl.bamIdx == index) cl.clear();  // free its reads
        }
        collections.erase(std::remove_if(collections.begin(), collections.end(), [&index](const auto &col) {
            return col.bamIdx == index;
        }), collections.end());
        for (auto &cl: collections) {
            if (cl.bamIdx > index) {
                cl.bamIdx -= 1;
            }
        }
        hiddenBams.erase(headers[index]);
        // The file's splice-junction track closes with it
        for (size_t i = tracks.size(); i-- > 0;) {
            if (tracks[i].kind != HGW::FType::INTRON) continue;
            if (tracks[i].bamIndex == index) {
                if (undo) undo->keepTrack(tracks[i]);
                tracks.erase(tracks.begin() + (long)i);
                tracksLayoutDirty = true;
                for (auto &rgn : regions) {
                    rgn.featuresInView.clear();
                    rgn.featureLevels.clear();
                }
            } else if (tracks[i].bamIndex > index) {
                tracks[i].bamIndex -= 1;
            }
        }
        if (undo) {
            undo->keepBam(bams[index], headers[index], indexes[index], bam_paths[index]);
        } else {
            hts_close(bams[index]);
            bam_hdr_destroy(headers[index]);
            hts_idx_destroy(indexes[index]);
        }
        bams.erase(bams.begin() + index, bams.begin() + index + 1);
        bam_paths.erase(bam_paths.begin() + index, bam_paths.begin() + index + 1);
        indexes.erase(indexes.begin() + index, indexes.begin() + index + 1);
        headers.erase(headers.begin() + index, headers.begin() + index + 1);
        processed = false;
        redraw = true;
        inputText = "";
        imageCache.clear();
        imageCacheQueue.clear();
    }

    void GwPlot::removeTrack(int index) {
        if (index < 0 || index >= (int)tracks.size()) {
            std::ostream& outerr = (terminalOutput) ? std::cerr : outStr;
            outerr << termcolor::red << "Error:" << termcolor::reset << " track index is out of range. Use 0-based indexing\n";
            return;
        }
        for (auto &rgn : regions) {
            rgn.featuresInView.clear();
            rgn.featureLevels.clear();
        }
        if (undo && tracks[index].kind != HGW::FType::ROI) undo->keepTrack(tracks[index]);
        else tracks[index].close();
        tracks.erase(tracks.begin() + index, tracks.begin() + index + 1);
        processed = false;
        redraw = true;
        inputText = "";
        imageCache.clear();
        imageCacheQueue.clear();
    }

    void GwPlot::removeVariantTrack(int index) {
        if (index < 0 || index >= (int)variantTracks.size()) {
            std::ostream& outerr = (terminalOutput) ? std::cerr : outStr;
            outerr << termcolor::red << "Error:" << termcolor::reset << " var index is out of range. Use 0-based indexing\n";
            return;
        }
        for (auto &rgn : regions) {
            rgn.featuresInView.clear();
            rgn.featureLevels.clear();
        }
        commitLabels();  // its labels are still saved
        const int current = currentVarTrack ? (int)(currentVarTrack - variantTracks.data()) : -1;
        variantTracks.erase(variantTracks.begin() + index);
        if (index < variantFileSelection) {
            variantFileSelection -= 1;
        } else if (variantFileSelection >= (int)variantTracks.size()) {
            variantFileSelection = 0;
        }
        if (variantTracks.empty()) {
            variantFileSelection = 0;
            currentVarTrack = nullptr;
            liveVariantIndex = -1;
            mode = Show::SINGLE;
        } else {
            currentVarTrack = &variantTracks[variantFileSelection];
            if (current == index) liveVariantIndex = -1;  // it was in the closed file
        }
        mouseOverTileIndex = 0;
        processed = false;
        redraw = true;
        inputText = "";
        imageCache.clear();
        imageCacheQueue.clear();
    }

    void GwPlot::reloadPathBackedTracks() {
        bool reloaded = false;
        for (auto &rgn : regions) {
            rgn.featuresInView.clear();
            rgn.featureLevels.clear();
        }
        for (auto &trk : tracks) {
            if (trk.path.empty() || trk.kind == HGW::FType::ROI
                || trk.kind == HGW::FType::INTRON || trk.kind == HGW::FType::MOTIF) {
                continue;
            }
            std::string path = trk.path;
            const bool keepLabels = trk.labelFieldsUserSet;  // label fields chosen for this track survive a reload
            const std::string labelSpec = trk.labelFields;
            trk.close();
            trk.clear();
            trk.track_label_parser_rules = opts.track_label_parser_rules;
            trk.open(path, true);
            trk.labelFieldsReady = false;
            if (keepLabels) trk.setLabelFields(labelSpec);
            trk.variant_distance = &opts.variant_distance;
            trk.setPaint(trk.isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
            reloaded = true;
        }
        if (reloaded) {
            processed = false;
            redraw = true;
            imageCache.clear();
            imageCacheQueue.clear();
        }
    }

    bool GwPlot::selectVariantFile(int index) {
        if (index < 0 || index >= (int)variantTracks.size()) {
            return false;
        }
        variantFileSelection = index;
        liveVariantIndex = -1;
        currentVarTrack = &variantTracks[variantFileSelection];
        if (mode == Show::TILED) {
            imageCache.clear();
            imageCacheQueue.clear();
            mouseOverTileIndex = 0;
            processed = false;
            redraw = true;
            glfwPostEmptyEvent();
        }
        return true;
    }

    bool GwPlot::openVariantInAlignmentView(int index) {
        if (variantTracks.empty() || index < 0) {
            return false;
        }
        if (variantFileSelection < 0 || variantFileSelection >= (int)variantTracks.size()) {
            variantFileSelection = 0;
        }
        currentVarTrack = &variantTracks[variantFileSelection];
        auto& vt = *currentVarTrack;
        if (vt.type == HGW::TrackType::IMAGES) {
            if (index >= (int)vt.image_glob.size()) {
                return false;
            }
            std::vector<Utils::Region> rt;
            if (!Utils::parseFilenameToRegions(vt.image_glob[index], rt, fai, opts.pad, opts.split_view_size)) {
                return false;
            }
            showRegions(rt);
        } else {
            if (index >= (int)vt.multiRegions.size() || vt.multiRegions[index].empty() ||
                    vt.multiRegions[index][0].chrom.empty()) {
                return false;
            }
            showRegions(vt.multiRegions[index]);
        }
        // Keep the tile page in step, so going back to tiles shows this variant
        int perPage = std::max(1, opts.number.x * opts.number.y);
        vt.blockStart = (index / perPage) * perPage;
        mouseOverTileIndex = index - vt.blockStart;
        regionSelection = 0;
        switchToSingleMode();
        liveVariantIndex = index;
        if (index < (int)vt.multiLabels.size()) {
            vt.multiLabels[index].visited = true;  // shown in the alignment view
        }
        return true;
    }

    bool GwPlot::showVariantFileInAlignmentView() {
        if (variantTracks.empty()) {
            return false;
        }
        if (variantFileSelection < 0 || variantFileSelection >= (int)variantTracks.size()) {
            variantFileSelection = 0;
        }
        auto& vt = variantTracks[variantFileSelection];
        if (vt.type == HGW::TrackType::IMAGES) {
            return false;
        }
        const int index = std::max(0, vt.blockStart);
        vt.iterateToIndex(index + 1);  // the file is read lazily
        return openVariantInAlignmentView(index);
    }

    void GwPlot::resumeLabelling() {
        for (auto &vt : variantTracks) {
            if (vt.type == HGW::TrackType::IMAGES) continue;
            vt.iterateToIndex(std::numeric_limits<int>::max());  // labels can be anywhere in the file
            for (int i = (int)vt.multiLabels.size() - 1; i >= 0; --i) {
                const Utils::Label &l = vt.multiLabels[i];
                if (l.clicked || !l.savedDate.empty()) {
                    vt.blockStart = i;
                    break;
                }
            }
        }
    }

    bool GwPlot::stepVariant(int delta) {
        if (variantTracks.empty() || delta == 0) {
            return false;
        }
        if (variantFileSelection < 0 || variantFileSelection >= (int)variantTracks.size()) {
            variantFileSelection = 0;
        }
        currentVarTrack = &variantTracks[variantFileSelection];
        auto& vt = *currentVarTrack;
        if (mode == Show::TILED) {
            // Paging is the tiled view's own left / right; ctrl is cleared so the key is not
            // taken for this shortcut again
            const bool ctrl = ctrlPress;
            ctrlPress = false;
            keyPress(delta > 0 ? opts.scroll_right : opts.scroll_left, 0, GLFW_PRESS, 0);
            ctrlPress = ctrl;
            return true;
        }
        if (mode != Show::SINGLE) {
            return false;
        }
        if (Menu::variantOrderSet(this)) {  // the Variants table is filtered or sorted
            return Menu::stepInVariantOrder(this, delta);
        }
        int target = liveVariantIndex >= 0 ? liveVariantIndex + delta : vt.blockStart + std::max(0, mouseOverTileIndex);
        if (target < 0) {
            return false;
        }
        if (vt.type != HGW::TrackType::IMAGES) {
            vt.iterateToIndex(target + 1);  // the file is read lazily
        }
        const bool opened = openVariantInAlignmentView(target);
        if (undo) undo->absorb();  // browsing variants is not an edit
        return opened;
    }

    bool GwPlot::setLiveVariantLabel(int choice) {
        if (mode != Show::SINGLE || variantTracks.empty() || liveVariantIndex < 0 ||
            variantFileSelection < 0 || variantFileSelection >= (int)variantTracks.size()) {
            return false;
        }
        auto& vt = variantTracks[variantFileSelection];
        if (liveVariantIndex >= (int)vt.multiLabels.size()) {
            return false;
        }
        Utils::Label& lbl = vt.multiLabels[liveVariantIndex];
        if (choice < 0 || choice >= (int)lbl.labels.size()) {
            return false;
        }
        lbl.clicked = true;
        lbl.i = choice;
        ++Utils::labelEdits;
        return true;
    }

    bool GwPlot::toggleCurrentVariantTiledView() {
        if (variantTracks.empty()) {
            return false;
        }
        if (variantFileSelection < 0 || variantFileSelection >= (int)variantTracks.size()) {
            variantFileSelection = 0;
        }
        currentVarTrack = &variantTracks[variantFileSelection];
        if (currentVarTrack == nullptr) {
            return false;
        }

        if (mode == Show::TILED) {
            mode = Manager::Show::SINGLE;
            imageCacheQueue.clear();
            auto& vt = *currentVarTrack;
            if (vt.blockStart < (int)vt.multiRegions.size() &&
                !vt.multiRegions[vt.blockStart].empty() &&
                !vt.multiRegions[vt.blockStart][0].chrom.empty()) {
                showRegions(vt.multiRegions[vt.blockStart]);
                liveVariantIndex = vt.blockStart;
                fetchRefSeqs();
            }
            redraw = true;
            processed = false;
            glfwPostEmptyEvent();
            return true;
        }

        auto& vt = *currentVarTrack;
        if (vt.multiRegions.empty() && vt.type != HGW::TrackType::IMAGES) {
            return false;
        }
        if (singleTileIsLive()) {
            return false;  // a 1 x 1 grid is the alignment view
        }
        mode = Manager::Show::TILED;
        imageCache.clear();
        imageCacheQueue.clear();
        mouseOverTileIndex = 0;
        redraw = true;
        processed = false;
        glfwPostEmptyEvent();
        return true;
    }

    void GwPlot::removeRegion(int index) {
        regionSelection = 0;
        if (index >= 0 && index < (int)regions.size()) {
            for (auto &cl : collections) {
                if (cl.regionIdx == index) cl.clear();  // free its reads
            }
            if (regions.size() == 1 && index == 0) {
                regions.clear();
            } else {
                regions.erase(regions.begin() + index);
            }
        } else {
            std::ostream& outerr = (terminalOutput) ? std::cerr : outStr;
            outerr << termcolor::red << "Error:" << termcolor::reset << " region index is out of range. Use 0-based indexing\n";
            return;
        }
        collections.erase(std::remove_if(collections.begin(), collections.end(), [&index](const auto &col) {
            return col.regionIdx == index;
        }), collections.end());
        for (auto &cl: collections) {
            if (cl.regionIdx > index) cl.regionIdx -= 1;
            if (cl.regionIdx < (int)regions.size()) cl.region = &regions[cl.regionIdx];
        }
        processed = false;
        redraw = true;
        inputText = "";
        imageCache.clear();
        imageCacheQueue.clear();
    }

    void GwPlot::highlightQname() {
        for (auto &cl : collections) {
            for (auto &a: cl.readQueue) {
                if (a.delegate && bam_get_qname(a.delegate) == target_qname) {
                    a.edge_type |= Segs::EDGE_HIGHLIGHT;
                    cl.resetDrawState();
                }
            }
        }
    }

    // Scrolls the reads of a region until this alignment is in the middle of its pane. Reads that are
    // out of view have no row, so the reads are first stacked with room for all of them to find it
    void GwPlot::revealAlignment(int regionIdx, const std::string &qname, long long pos) {
        if (opts.tlen_yscale) return;  // rows are template lengths, and nothing is scrolled
        for (auto &cl : collections) {
            if (cl.regionIdx != regionIdx || cl.readQueue.empty()) continue;
            const bam1_t *wanted = nullptr;
            for (const auto &a : cl.readQueue) {
                if (a.delegate && a.delegate->core.pos == pos && qname == bam_get_qname(a.delegate)) wanted = a.delegate;
            }
            if (!wanted) continue;
            auto row = [&]() {  // stacking may reorder the reads
                for (const auto &a : cl.readQueue) if (a.delegate == wanted) return a.y;
                return -2;
            };
            if (row() != -1) continue;  // in view already, or filtered out
            const Utils::SortType sort = regions[regionIdx].getSortOption();
            auto stack = [&](int rows, int scroll) {
                cl.rows = rows;
                cl.vScroll = scroll;
                cl.levelsStart.clear();
                cl.levelsEnd.clear();
                cl.linked.clear();
                for (auto &a : cl.readQueue) if (a.y != -2) a.y = -1;
                Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, sort);
            };
            // Groups share the rows equally, and are all scrolled by the same number of rows
            const int groups = Utils::sortGroup(sort) != Utils::SortType::NONE ? std::max(1, (int)cl.sortLevels.size()) : 1;
            const int rows = cl.rows, scroll = cl.vScroll, shown = std::max(1, cl.rowLimit(opts.ylim) / groups);
            const int most = (int)cl.readQueue.size() + 1;
            stack(most * groups, 0);
            const int found = row();
            stack(rows, found < 0 ? scroll : std::max(0, found % most - shown / 2));
            cl.resetDrawState();
            redraw = true;
        }
    }

    void GwPlot::jumpToAlignment(int regionIdx, const std::string &chrom, long long pos, int refLen, const std::string &qname) {
        if (regions.empty() || chrom.empty()) return;
        if (regionIdx < 0 || regionIdx >= (int)regions.size()) regionIdx = 0;
        Utils::Region &cur = regions[regionIdx];
        const int aStart = (int)std::max(0LL, pos - 1), aEnd = aStart + std::max(1, refLen);

        // A view left earlier that shows this alignment, other than the current one
        const AlignmentJumpView *back = nullptr;
        for (auto it = alignmentJumpViews.rbegin(); it != alignmentJumpViews.rend(); ++it) {
            if (it->regionIdx == regionIdx && it->chrom == chrom && it->start < aEnd && aStart < it->end &&
                !(it->chrom == cur.chrom && it->start == cur.start && it->end == cur.end)) {
                back = &*it;
                break;
            }
        }
        Utils::Region rgn;
        std::vector<std::pair<int, int>> scroll;
        if (back) {
            rgn = Utils::Region(back->chrom, back->start, back->end);
            rgn.sortOption = back->sortOption;
            rgn.sortPos = back->sortPos;
            scroll = back->scroll;
        } else {
            const long long pad = std::max(50LL, (long long)refLen / 5);
            rgn = Utils::Region(chrom, (int)std::max(0LL, aStart - pad), (int)(aEnd + pad));
            // Grouping carries over; sorting by the base at a position belongs to that position
            rgn.sortOption = Utils::sortGroup(cur.sortOption);
        }

        // Remember the view being left, in place of an earlier visit to the same place
        AlignmentJumpView here{regionIdx, cur.chrom, cur.start, cur.end, cur.sortOption, cur.sortPos, {}};
        for (const auto &cl : collections) {
            if (cl.regionIdx == regionIdx) here.scroll.emplace_back(cl.bamIdx, cl.vScroll);
        }
        alignmentJumpViews.erase(std::remove_if(alignmentJumpViews.begin(), alignmentJumpViews.end(),
                                                [&](const AlignmentJumpView &v) {
                                                    return v.regionIdx == regionIdx && v.chrom == here.chrom &&
                                                           v.start < here.end && here.start < v.end;
                                                }), alignmentJumpViews.end());
        alignmentJumpViews.push_back(std::move(here));
        if (alignmentJumpViews.size() > 32) alignmentJumpViews.erase(alignmentJumpViews.begin());

        if (cur.chrom == rgn.chrom) rgn.markers = cur.markers;
        rgn.widthWeight = cur.widthWeight;
        regions[regionIdx] = rgn;
        fetchRefSeq(regions[regionIdx]);
        if (regions[regionIdx].sortPos >= 0) regions[regionIdx].setRefBaseAtPos();
        for (auto &cl : collections) {
            if (cl.regionIdx != regionIdx) continue;
            int v = 0;
            for (const auto &s : scroll) if (s.first == cl.bamIdx) v = s.second;
            cl.vScroll = v;
            cl.resetDrawState();
        }
        mode = Show::SINGLE;
        target_qname = qname;
        pendingHighlightQname = qname;
        pendingReveal = {regionIdx, qname, pos - 1};
        imageCache.clear();
        imageCacheQueue.clear();
        clearZoomCache();
        processed = false;
        redraw = true;
    }

    bool GwPlot::commandKey(int key, int scancode, int action, int mods) {
        if (!captureText && !(action == GLFW_PRESS && (key == GLFW_KEY_SLASH ||
            (key == GLFW_KEY_SEMICOLON && (mods & GLFW_MOD_SHIFT))))) return false;
        ctrlPress = mods & GLFW_MOD_CONTROL;
        shiftPress = mods & GLFW_MOD_SHIFT;
        registerKey(window, key, scancode, action, mods);
        if (processText && !captureText) commandProcessed();
        return true;
    }

    void GwPlot::commandChar(unsigned int codepoint) {
        if (!captureText) return;
        if (skipNextChar) { skipNextChar = false; return; }
        char text[5] = {};
        if (codepoint < 0x80) text[0] = char(codepoint);
        else if (codepoint < 0x800) { text[0] = char(0xc0 | (codepoint >> 6)); text[1] = char(0x80 | (codepoint & 63)); }
        else if (codepoint < 0x10000) { text[0] = char(0xe0 | (codepoint >> 12)); text[1] = char(0x80 | ((codepoint >> 6) & 63)); text[2] = char(0x80 | (codepoint & 63)); }
        else if (codepoint <= 0x10ffff) { text[0] = char(0xf0 | (codepoint >> 18)); text[1] = char(0x80 | ((codepoint >> 12) & 63)); text[2] = char(0x80 | ((codepoint >> 6) & 63)); text[3] = char(0x80 | (codepoint & 63)); }
        Term::editInputText(inputText, text, charIndex);
        redraw = true;
    }

    void GwPlot::appendCommandOutput(const std::string& text) {
        if (text.empty()) return;
        constexpr size_t maxHistory = 64 * 1024;
        lastCommandOutputLatest = lastCommandOutputAnsi.size();
        lastCommandOutputAnsi += text;
        if (lastCommandOutputAnsi.size() > maxHistory) {
            const size_t drop = lastCommandOutputAnsi.size() - maxHistory;
            lastCommandOutputAnsi.erase(0, drop);
            lastCommandOutputLatest = lastCommandOutputLatest > drop ? lastCommandOutputLatest - drop : 0;
        }
        lastCommandOutputFrame = frameId;
        showCommandStatus = true;  // stays open until the user closes it
        if (window) {
            glfwPostEmptyEvent();
        }
    }

    // Commands say what went wrong in a line that starts with "Error:"
    static bool reportsError(const std::string &text) {
        for (size_t at = text.find("Error:"); at != std::string::npos; at = text.find("Error:", at + 1)) {
            if (at == 0 || text[at - 1] == '\n' || text[at - 1] == '\r') return true;
        }
        return false;
    }

    void GwPlot::showCommandOutput(const std::string& captured, Notices::Held& held) {
        const std::string errors = Notices::errorsIn(captured);
        if (errors.empty() || showCommandStatus) {
            appendCommandOutput(captured);  // the Output window opens, or shows the error as it is open
            if (errors.empty()) held.show(notices);
            else if (const std::string more = held.text(captured); !more.empty()) appendCommandOutput(more + "\n");
            return;
        }
        appendCommandOutput(captured);  // kept there for later
        showCommandStatus = false;
        // What was noticed on the way says more than the command did
        if (held.notices.empty()) {
            const bool noReference = errors.find("o reference genome") != std::string::npos;
            held.notices.push_back({errors, "", noReference ? "Open reference" : "", noReference ? "load" : ""});
        }
        held.show(notices);
    }

    bool GwPlot::commandProcessed(bool typed) {
        if (remoteCommand) {
            if (inputText.empty()) return false;
            commandHistory.push_back(inputText);
            commandIndex = int(commandHistory.size());
            processText = false;
            remoteCommand(inputText);
            inputText.clear();
            return true;
        }
        // text commands are forwarded to run_command_map, menu inputs are handled elsewhere
        Utils::rtrim(inputText);
        if (charIndex >= (int)inputText.size()) {
            charIndex = (int)inputText.size() - 1;
        }
        if (inputText.empty()) {
            if (textFromSettings) {
                Menu::processTextEntry(opts, inputText);
            }
            return false;
        }
        if (mode != SETTINGS) {
            commandHistory.push_back(inputText);
            commandIndex = (int)commandHistory.size();
        } else {
            if (opts.editing_underway) {
                Menu::processTextEntry(opts, inputText);
                imageCache.clear();
                return false;
            }
            if (textFromSettings) { // process this elsewhere
                return false;
            }
        }
        processText = false;  // text will be processed by run_command_map
        if (window) {
            glfwSetCursor(window, normalCursor);
        }
        if (showUIOverlay) {
            Notices::Held held;
            std::ostringstream capture;
            Commands::run_command_map(this, inputText, capture);
            std::string captured = capture.str();
            if (reportsError(captured)) ++commandErrors;
            if (!captured.empty() && captured.front() != '\n' && captured.front() != '\r') {
                captured.insert(captured.begin(), '\n');
            }
            std::ostream& termOut = terminalOutput ? std::cout : outStr;
            termOut << captured;

            if (typed) {  // the Output window has room for the details, which are in the terminal already
                const std::string more = held.text(captured);
                appendCommandOutput(captured + (more.empty() ? "" : more + "\n"));
            } else {
                showCommandOutput(captured, held);
            }
        } else {
            std::ostream& out = (terminalOutput) ? std::cout : outStr;
            std::ostringstream capture;
            Commands::run_command_map(this, inputText, capture);
            if (reportsError(capture.str())) ++commandErrors;
            out << capture.str() << std::flush;
        }
        return true;
    }

    void GwPlot::printIndexInfo() {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        int term_width = Utils::get_terminal_width() - 1;
        Term::clearLine(out);
        std::string i_str = "\rIndex   ";
        if (term_width <= (int)i_str.size()) {
            return;
        }
        Term::clearLine(out);
        out << termcolor::bold << i_str << termcolor::reset;
        term_width -= (int)i_str.size();
        int blockStart = currentVarTrack->blockStart;

        std::string ind;
        if (opts.number.x * opts.number.y > 1) {
            ind = std::to_string(blockStart) + "-" + std::to_string(blockStart + (opts.number.x * opts.number.y) - 1);
        } else {
            ind = std::to_string(blockStart);
        }

        if (term_width <= (int)ind.size()) {
            out << std::flush;
            return;
        }
        out << ind;
        term_width -= (int)ind.size();

        if ((int)currentVarTrack->multiRegions.size() <= blockStart) {
            out << std::flush;
            return;
        }
        Utils::Region &start_region = currentVarTrack->multiRegions[blockStart].front();
        std::string chrom = start_region.chrom;
        int start = start_region.start;

        std::string region_str1 = "   " + chrom + ":" + std::to_string(start);
        if (term_width <= (int)region_str1.size()) {
            out << std::flush;
            return;
        }
        out << region_str1;
        term_width -= (int)region_str1.size();

        if ((int)currentVarTrack->multiRegions.size() <= blockStart + (opts.number.x * opts.number.y) - 1) {
            out << std::flush;
            return;
        }

        Utils::Region &end_region = currentVarTrack->multiRegions[blockStart + (opts.number.x * opts.number.y) - 1].front();
        int end = end_region.end;
        std::string region_str2 = + "-" + std::to_string(end);
        if (term_width <= (int)region_str2.size()) {
            out << std::flush;
            return;
        }
        out << region_str2;
        out << std::flush;
    }

    int GwPlot::printRegionInfo() {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        int term_width = Utils::get_terminal_width() - 1;
        if (regions.empty()) {
            out << "\r" << std::flush;
            return term_width;
        }
        if (regionSelection < 0 || regionSelection >= (int)regions.size()) {
            regionSelection = 0;
        }
        std::string pos_str = "\rPos     ";
        if (term_width <= (int)pos_str.size()) {
            return term_width;
        }
        Term::clearLine(out);
        out << termcolor::bold << pos_str << termcolor::reset;
        term_width -= (int)pos_str.size();

        const auto& r = regions[regionSelection];
        std::string region_str = r.chrom + ":" + std::to_string(r.start + 1) + "-" + std::to_string(r.end + 1);
        if (term_width <= (int)region_str.size()) {
            out << std::flush;
            return term_width;
        }
        out << termcolor::cyan << region_str << termcolor::white;
        term_width -= (int)region_str.size();

        std::string size_str = "  (" + Utils::getSize(r.end - r.start) + ")";
        if (term_width <= (int)size_str.size()) {
            out << std::flush;
            return term_width;
        }
        out << size_str;
        term_width -= (int)size_str.size();
        out << termcolor::reset << std::flush;
        return term_width;
    }

    // The tracks listed for the open genome in .gw.ini, in place of those of the last genome
    void GwPlot::loadGenomeTracks(std::ostream& outerr) {
        const std::string tag = opts.genome_tag;
        for (size_t i = tracks.size(); i-- > 0;) {
            if (!tracks[i].genome_tag.empty() && tracks[i].genome_tag != tag) removeTrack((int)i);
        }
        if (tag.empty() || !opts.myIni.get("tracks").has(tag)) return;
        for (const auto &item : Utils::split(opts.myIni["tracks"][tag], ',')) {
            std::string path = item;
            Utils::trim(path);
            if (path.empty()) continue;
            if (!Utils::isRemote(path) && !Utils::is_file_exist(path)) {
                outerr << "Warning: track file does not exists - " << path << std::endl;
                notify("A track of this genome was not found: " + path, path);
                continue;
            }
            if (std::any_of(tracks.begin(), tracks.end(), [&](const HGW::GwTrack &t) { return t.path == path; })) continue;
            if (askForIndex(path, true, true)) continue;
            tracks.emplace_back();
            try {
                tracks.back().track_label_parser_rules = opts.track_label_parser_rules;
                tracks.back().genome_tag = tag;
                tracks.back().open(path, true);
                tracks.back().variant_distance = &opts.variant_distance;
                tracks.back().setPaint(tracks.back().isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
            } catch (...) {
                tracks.pop_back();
                outerr << termcolor::red << "Error:" << termcolor::reset << " could not open track " << path << std::endl;
                notify("Could not open track " + path, path);
            }
        }
        tracksLayoutDirty = true;
        processed = false;
        redraw = true;
    }

    void GwPlot::loadGenome(std::string genome_tag_or_path, std::ostream& outerr) {

        if (opts.myIni.get("genomes").has(genome_tag_or_path)) {
            std::string ini_path = opts.myIni["genomes"][genome_tag_or_path];
#ifdef __EMSCRIPTEN__
            std::string resolved = resolve_genome_path(ini_path);
            if (resolved.empty()) {
                outerr << termcolor::red << "Error:" << termcolor::reset
                       << " could not mount remote genome " << ini_path << std::endl;
                notify("Could not mount remote genome " + ini_path, "", "Try again", "load genome \"" + genome_tag_or_path + "\"");
                return;
            }
            ini_path = resolved;
#endif
            faidx_t *fai_test = Online::loadFai(ini_path);
            if (fai_test != nullptr) {
                reference = ini_path;
                opts.genome_tag = genome_tag_or_path;
                if (fai != nullptr) { fai_destroy(fai); }
                fai = Online::loadFai(reference);
                for (auto &bm: bams) {
                    hts_set_fai_filename(bm, reference.c_str());
                }
                if (opts.myIni["tracks"].has(opts.genome_tag + "_ideogram")) {
                    ideogram.clear();
                    ideogram_path = opts.genome_tag + "_ideogram";
                    addIdeogram(opts.myIni["tracks"][ideogram_path]);
                } else {
                    loadIdeogramForAssembly(opts.genome_tag);
                }

                outerr << termcolor::bold << "\n" << opts.genome_tag << termcolor::reset << " loaded from " << reference << std::endl;
            } else {
                outerr << termcolor::red << "Error:" << termcolor::reset << " could not open " << genome_tag_or_path << " at " << ini_path << std::endl;
                notify("Could not open " + genome_tag_or_path + " at " + ini_path, "", "Try again", "load genome \"" + genome_tag_or_path + "\"");
            }
            if (fai_test != nullptr) { fai_destroy(fai_test); }
        } else {
#ifdef __EMSCRIPTEN__
            {
                std::string resolved = resolve_genome_path(genome_tag_or_path);
                if (!resolved.empty() && resolved != genome_tag_or_path)
                    genome_tag_or_path = resolved;
            }
#endif
            const std::string asGiven = genome_tag_or_path;
#ifndef __EMSCRIPTEN__
            if (!resolveTwoBitReference(genome_tag_or_path, opts.ini_path)) {
                notify("Could not convert " + asGiven + " to FASTA", asGiven);
                return;
            }
#endif
            faidx_t *fai_test = Online::loadFai(genome_tag_or_path);
            if (fai_test != nullptr) {
                rememberRecent("recent-files", asGiven);
                reference = genome_tag_or_path;
                opts.genome_tag.clear();  // that of the last genome
                for (const auto &g : opts.myIni["genomes"]) {
                    if (g.second == asGiven) opts.genome_tag = g.first;
                }
                if (fai != nullptr) { fai_destroy(fai); }
                fai = Online::loadFai(reference);
                for (auto &bm: bams) {
                    hts_set_fai_filename(bm, reference.c_str());
                }
                outerr << termcolor::bold << "\nGenome" << termcolor::reset << " loaded from " << reference << std::endl;
                // No tag to look the ideogram up by: recognise the assembly from its lengths
                const std::string assembly = matchIdeogramToReference();
                if (!assembly.empty()) loadIdeogramForAssembly(assembly);
            } else {
                outerr << termcolor::red << "Error:" << termcolor::reset << " could not open " << genome_tag_or_path << std::endl;
                const bool retry = Utils::isRemote(asGiven);
                notify("Could not open " + genome_tag_or_path + ". A reference must be FASTA, compressed with bgzip or not at all", genome_tag_or_path,
                       retry ? "Try again" : "Open reference", retry ? "load genome \"" + asGiven + "\"" : "load");
            }
            if (fai_test != nullptr) { fai_destroy(fai_test); }
        }
        loadGenomeTracks(outerr);
        pool.reset(opts.threads);
    }

    void GwPlot::updateSettings() {
        mode = last_mode;
        redraw = true;
        processed = false;
        imageCache.clear();
        imageCacheQueue.clear();
        inputText = "";
        opts.editing_underway = false;
        textFromSettings = false;
        samMaxY = opts.ylim;
        //fonts.setTypeface(opts.font_str, opts.font_size);
        fonts = Themes::Fonts();
        fonts.setTypeface(opts.font_str, opts.font_size);
        fonts.setOverlayHeight(monitorScale);
        std::ostream& outerr = (terminalOutput) ? std::cerr : outStr;

        if (opts.myIni.get("genomes").has(opts.genome_tag) && reference != opts.myIni["genomes"][opts.genome_tag]) {
            std::string ini_genome = opts.myIni["genomes"][opts.genome_tag];
#ifdef __EMSCRIPTEN__
            {
                std::string resolved = resolve_genome_path(ini_genome);
                if (!resolved.empty()) ini_genome = resolved;
            }
#endif
            faidx_t *fai_test = Online::loadFai(ini_genome);
            if (fai_test != nullptr) {
                reference = ini_genome;
                if (fai != nullptr) { fai_destroy(fai); }
                fai = Online::loadFai(reference);
                for (auto &bm: bams) {
                    hts_set_fai_filename(bm, reference.c_str());
                }
                outerr << termcolor::bold << "\n" << opts.genome_tag << termcolor::reset << " loaded from " << reference << std::endl;
            } else {
                outerr << termcolor::red << "Error:" << termcolor::reset << " could not open " << opts.myIni["genomes"][opts.genome_tag].c_str() << std::endl;
                notify("Could not open the reference " + opts.myIni["genomes"][opts.genome_tag], "", "Open reference", "load");
            }
            if (fai_test != nullptr) { fai_destroy(fai_test); }
        }
        loadGenomeTracks(outerr);
        pool.reset(opts.threads);
    }

    void convertScreenCoordsToFrameBufferCoords(int windowW, int windowH, double *xPos, double *yPos, int fb_width, int fb_height) {
        if (fb_width > windowW) {
            *xPos *= (double) fb_width / (double) windowW;
            *yPos *= (double) fb_height / (double) windowH;
        }
    }

    void GwPlot::viewKey(int key, int mods) {
        ctrlPress = mods & GLFW_MOD_CONTROL; shiftPress = mods & GLFW_MOD_SHIFT;
        keyPress(key,0,GLFW_PRESS,mods);
        ctrlPress = false; shiftPress = false;
    }

    void GwPlot::keyPress(int key, int scancode, int action, int mods) {
        // Decide if the key is part of a user input command (inputText) or a request to process a command / refresh screen
        // Of note, mouse Button events may be translated into keyPress events and processed here
        // For example, clicking on a commands from the menu pop-up will translate into a keyPress ENTER and
        // processed using registerKey
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        struct UndoScope {
            Undo::History* history;
            ~UndoScope() { if (history) history->commit(Undo::History::KEY); }
        } undoScope{action != GLFW_RELEASE && !captureText ? undo.get() : nullptr};
        if (undoScope.history) undoScope.history->absorb();
        key = registerKey(window, key, scancode, action, mods);
        if (key == GLFW_KEY_UNKNOWN || captureText) {
            return;
        }
        // text based commands from the user are stored in inputText and handled here
        try {
            if (commandProcessed()) {
                return;
            }
        } catch (CloseException & mce) {
            glfwSetWindowShouldClose(window, GLFW_TRUE);
        }
        // Escape puts the Tools selector down
        if (key == GLFW_KEY_ESCAPE && action == GLFW_PRESS && plotPick != PlotPick::NONE) {
            plotPick = PlotPick::NONE;
            plotPickDragging = false;
            return;
        }
        // Cancel scale-bar drag on Escape
        if (key == GLFW_KEY_ESCAPE && action == GLFW_PRESS && scaleBarDragging) {
            scaleBarDragging = false;
            return;
        }
        // key events concerning the menu are handled here
        // ESC no longer opens SETTINGS — it was conflicting with ESC to close ImGui popups/text boxes.
        if (mode == Show::SETTINGS && (action == GLFW_PRESS || action == GLFW_REPEAT)) {
            if (key == GLFW_KEY_ESCAPE && opts.menu_table == Themes::MenuTable::MAIN) {
                mode = last_mode;
                redraw = true;
                processed = false;
                updateSettings();
                for (auto &cl: collections) { cl.resetDrawState(); }
            } else {
                bool keep_alive = Menu::navigateMenu(opts, key, action, inputText, &charIndex, &captureText, &textFromSettings, &processText, reference);
                xDrag = DRAG_UNSET;
                yDrag = DRAG_UNSET;
                if (opts.editing_underway) {
                    textFromSettings = true;
                }
                if (!keep_alive) {
                    updateSettings();
                }
            }
            return;
        }
        // Navigation key events are handled below
        if (mode == Show::SINGLE) {
            // Shift + Page Up / Page Down scroll the page (alone, they scroll the reads)
            if ((action == GLFW_PRESS || action == GLFW_REPEAT) && pageScrollEnabled() &&
                    (shiftPress || (mods & GLFW_MOD_SHIFT)) && (key == GLFW_KEY_PAGE_UP || key == GLFW_KEY_PAGE_DOWN)) {
                const float step = 0.9f * (pageViewBottom() - pageViewTop());
                scrollPage(key == GLFW_KEY_PAGE_DOWN ? step : -step);
                return;
            }
            if (regions.empty() || regionSelection < 0) {
                return;
            }

            if (action == GLFW_PRESS || action == GLFW_REPEAT) {
                // Translation track shortcuts (only when track is visible)
                if (opts.show_translation && key == GLFW_KEY_F) {
                    if (shiftPress) {
                        opts.forward_strand = !opts.forward_strand;
                    } else {
                        opts.translation_frame = (opts.translation_frame + 1) % 3;
                        if (translationFrames) translationFrames = 1 << opts.translation_frame;  // the picked frame moves on
                    }
                    setScaling();  // also refreshes the draw context
                    redraw = true;
                    processed = false;
                    return;
                }
                Utils::Region &region = regions[regionSelection];
                if (key == opts.scroll_right) {
                    int shift = (int)(((float)region.end - (float)region.start) * opts.scroll_speed);
                    if (region.chromLen > 0) shift = std::min(shift, region.chromLen - region.end);  // stop at the end
                    if (shift <= 0) {
                        return;
                    }

                    region.start = std::max(0, region.start + shift);
                    region.end = std::max(region.start + 1, region.end + shift);
                    fetchRefSeq(region);
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            cl.region = &regions[regionSelection];
                            if (visibleBams() > 0) {
                                cl.resetDrawState();
                                if (cl.regionLen < opts.low_memory) {
                                    HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx],
                                                                indexes[cl.bamIdx], opts, (bool)opts.max_coverage, false,
                                                                &samMaxY, filters, pool, region);
                                    processed = true;
                                    redraw = true;
                                } else {
                                    processed = false;
                                    redraw = true;
                                }
                            } else {
                                processed = false;
                                redraw = true;
                            }
                        }
                    }
                    if (collections.empty()) {
                        processed = false;
                        redraw = true;
                    }
                    printRegionInfo();

                } else if (key == opts.scroll_left) {
                    int shift = (int)(((float)region.end - (float)region.start) * opts.scroll_speed);
                    shift = std::min(shift, region.start);  // stop at the beginning
                    if (shift <= 0) {
                        return;
                    }

                    region.start = std::max(0, region.start - shift);
                    region.end = std::max(region.start + 1, region.end - shift);
                    fetchRefSeq(region);
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            cl.region = &regions[regionSelection];
                            if (visibleBams() > 0) {
                                cl.resetDrawState();
                                if (cl.regionLen < opts.low_memory) {
                                    HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx],
                                                                indexes[cl.bamIdx], opts, (bool) opts.max_coverage,
                                                                true, &samMaxY, filters, pool, region);
                                    processed = true;
                                    redraw = true;
                                } else {
                                    processed = false;
                                    redraw = true;
                                }
                            } else {
                                processed = false;
                                redraw = true;
                            }
                        }
                    }
                    if (collections.empty()) {
                        processed = false;
                        redraw = true;
                    }
                    printRegionInfo();

                } else if (key == opts.zoom_out) {
                    if (ctrlPress) {
                        if (region.chromLen <= 0 || region.end < region.chromLen) region.end += 1;
                    } else {
                        int shift = (int)((((float)region.end - (float)region.start) * opts.scroll_speed)) + 10;
                        int shift_left = (region.start - shift > 0) ? shift : region.start;
                        if (shift == 0) {
                            return;
                        }
                        region.start = std::max(0, region.start - shift_left);
                        region.end = std::max(region.start + 1, region.end + shift);
                        if (region.chromLen > 0) region.end = std::max(region.start + 1, std::min(region.end, region.chromLen));
                    }

                    fetchRefSeq(region);
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            cl.region = &regions[regionSelection];
                            cl.collection_processed = false;
                            if (visibleBams() > 0) {
                                cl.resetDrawState();
                                if (cl.regionLen < opts.low_memory && region.end - region.start < opts.low_memory) {

                                    HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx],
                                                                opts, false, true,  &samMaxY, filters, pool, region);
                                    HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx],
                                                                opts, false, false, &samMaxY, filters, pool, region);

                                    if (opts.max_coverage) {  // re process coverage for all reads
                                        cl.covArr.resize(cl.region->end - cl.region->start + 1);
                                        std::fill(cl.covArr.begin(), cl.covArr.end(), 0);
                                        for (auto &i: cl.readQueue) {
                                            Segs::addToCovArray(cl.covArr, i, cl.region->start, cl.region->end);
                                        }
                                        if (opts.snp_threshold > cl.region->end - cl.region->start) {
                                            cl.makeEmptyMMArray();
                                        } else {
                                            cl.mmVector.clear();
                                        }
                                    }
                                    processed = true;
                                    redraw = true;
                                } else {
                                    processed = false;
                                    redraw = true;
                                }
                            } else {
                                processed = false;
                                redraw = true;
                            }
                        }
                    }
                    if (collections.empty()) {
                        processed = false;
                        redraw = true;
                    }
                    printRegionInfo();

                } else if (key == opts.zoom_in) {
                    if (region.end - region.start > 50) {
                        if (ctrlPress) {
                            region.end -= 1;
                        } else {
                            int shift = (int)(((float)region.end - (float)region.start) * opts.scroll_speed);
                            region.start = std::max(0, region.start + shift);
                            region.end = std::max(region.start + 1, region.end - shift);
                        }
                        Utils::SortType sort_option = region.getSortOption();
                        fetchRefSeq(region);
                        for (auto &cl : collections) {
                            if (cl.regionIdx == regionSelection) {
                                // Refresh the region pointer before any use. If regions was
                                // reassigned during a variant switch (potentially reallocating),
                                // cl.region would be a dangling pointer. trimToRegion() and
                                // collectReadsAndCoverage() both dereference it, so update it first.
                                cl.region = &regions[regionSelection];
                                if (visibleBams() > 0 && cl.regionLen >= opts.low_memory && region.end - region.start < opts.low_memory) {
                                    cl.clear();
                                    const int parse_mods_threshold = (opts.parse_mods) ? opts.mods_qual_threshold: 0;
                                    HGW::collectReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx], indexes[cl.bamIdx],
                                        opts.threads, &region, (bool)opts.max_coverage, filters, pool, parse_mods_threshold, opts.soft_clip_threshold > 0);
                                    sort_option = static_cast<Utils::SortType>(Segs::getSortCodes(cl, headers[cl.bamIdx], opts, pool, &region));
                                    int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, sort_option);
                                    if (maxY > samMaxY) {
                                        samMaxY = maxY;
                                    }
                                } else {
                                    if (visibleBams() > 0) {
                                        HGW::trimToRegion(cl, opts.max_coverage, opts.snp_threshold);
                                        if (opts.tlen_yscale) {
                                        } else if (opts.link_op == 0) {
                                            samMaxY = std::max(samMaxY, Segs::placeUnassignedReads(cl, opts, sort_option));
                                        } else {  // reads trimmed away leave their rows; pairs keep theirs
                                            samMaxY = std::max(samMaxY, Segs::placeUnassignedLinked(cl, opts, sort_option, opts.link_op));
                                        }
                                    }
                                }
                                cl.resetDrawState();
                                cl.collection_processed = false;
                            }
                        }
                        if (collections.empty()) {
                            processed = false;
                            redraw = true;
                        } else {
                            processed = true;
                            redraw = true;
                        }

                        if (opts.tlen_yscale && opts.link_op != 0) {
                            HGW::refreshLinked(collections, regions, opts, &samMaxY);
                        }
                        printRegionInfo();
                    }
                } else if (key == opts.next_region_view) {
                    if (regions.size() <= 1) { return; }
                    regionSelection += 1;
                    if (regionSelection >= (int)regions.size()) {
                        regionSelection = 0;
                    }
                    out << "\nRegion    " << regionSelection << std::endl;
                    regionSelectionTriggered = true;
                    regionTimer = std::chrono::high_resolution_clock::now();
                } else if (key == opts.previous_region_view) {
                    if (regions.size() <= 1) { return; }
                    regionSelection -= 1;
                    if (regionSelection < 0) {
                        regionSelection = (int)regions.size() - 1;
                    }
                    out << "\nRegion    " << regionSelection << std::endl;
                    regionSelectionTriggered = true;
                    regionTimer = std::chrono::high_resolution_clock::now();
                } else if (key == opts.scroll_down) {
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            cl.vScroll += 2;
                            cl.levelsStart.clear();
                            cl.levelsEnd.clear();
                            cl.linked.clear();
                            cl.resetDrawState();
                            Utils::SortType sort_option = regions[cl.regionIdx].getSortOption();
                            for (auto &itm: cl.readQueue) { itm.y = -1; }
                            int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, sort_option);
                            samMaxY = (maxY > samMaxY || opts.tlen_yscale) ? maxY : samMaxY;
                        }
                    }
                    redraw = true;
                    processed = true;
                } else if (key == opts.scroll_up) {
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            if (opts.tlen_yscale) {
                                cl.vScroll -= 2;
                            } else {
                                cl.vScroll = (cl.vScroll - 2 <= 0) ? 0 : cl.vScroll - 2;
                            }
                            cl.levelsStart.clear();
                            cl.levelsEnd.clear();
                            cl.linked.clear();
                            cl.resetDrawState();
                            Utils::SortType sort_option = regions[cl.regionIdx].getSortOption();
                            for (auto &itm: cl.readQueue) { itm.y = -1; }
                            int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, sort_option);
                            samMaxY = (maxY > samMaxY || opts.tlen_yscale) ? maxY : samMaxY;
                        }
                    }
                    redraw = true;
                    processed = true;
                } else if (key == opts.find_alignments && !selectedAlign.empty()) {
                    std::string qname = Utils::split(selectedAlign, '\t')[0];
                    inputText = "find " + qname;
                    commandProcessed();
                } else if (key == GLFW_KEY_S) {
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            int pos = ((int) (((double) xPos_fb - (double) cl.xOffset) / (double) cl.xScaling)) +
                                      regions[regionSelection].start + 1;
                            if (pos >= 0) {
                                regions[regionSelection].sortPos = pos;
                                regions[regionSelection].refBaseAtPos = '\0';
                                regions[regionSelection].setRefBaseAtPos();
                                regions[regionSelection].sortOption = Utils::sortWithPos(regions[regionSelection].sortOption);
                            }
                            processed = false;
                            redraw = true;
                        }
                    }
                }
            }
        } else if (mode == Show::TILED) {
            currentVarTrack = &variantTracks[variantFileSelection];
            int bLen = opts.number.x * opts.number.y;
            if (action == GLFW_PRESS || action == GLFW_REPEAT) {
                if (key == opts.scroll_right) {
                    // List prefetch may already have reached EOF. Page through
                    // loaded records as well as records still waiting to be read.
                    if (currentVarTrack->type != HGW::TrackType::IMAGES)
                        currentVarTrack->iterateToIndex(currentVarTrack->blockStart + bLen + 1);
                    size_t currentSize = currentVarTrack->type == HGW::TrackType::IMAGES
                        ? currentVarTrack->image_glob.size() : currentVarTrack->multiRegions.size();
                    if (currentVarTrack->blockStart + bLen < (int)currentSize) {
                        currentVarTrack->blockStart += bLen;
                        mouseOverTileIndex = 0;
                        redraw = true;
                    }
                } else if (key == opts.scroll_left) {
                    if (currentVarTrack->blockStart == 0) {
                        return;
                    }
                    currentVarTrack->blockStart = (currentVarTrack->blockStart - bLen > 0) ? currentVarTrack->blockStart - bLen : 0;
                    mouseOverTileIndex = 0;
                    redraw = true;
                } else if (key >= GLFW_KEY_1 && key <= GLFW_KEY_9 && mouseOverTileIndex >= 0) {
                    int num_idx = key - (int)GLFW_KEY_1;
                    if (currentVarTrack->multiLabels.empty() || currentVarTrack->blockStart + mouseOverTileIndex >= (int)currentVarTrack->multiLabels.size()) {
                        return;
                    }
                    Utils::Label &lbl = currentVarTrack->multiLabels[currentVarTrack->blockStart + mouseOverTileIndex];
                    if (num_idx < (int)lbl.labels.size()) {
                        redraw = true;
                        lbl.clicked = true;
                        lbl.i = num_idx;
                        ++Utils::labelEdits;
                    }
                }
            }
        }

        // Number keys label the variant shown in the alignment view, as they label a tile
        if (mode == Show::SINGLE && liveVariantIndex >= 0 && action == GLFW_PRESS && !ctrlPress &&
            key >= GLFW_KEY_1 && key <= GLFW_KEY_9) {
            if (setLiveVariantLabel(key - (int)GLFW_KEY_1)) {
                glfwPostEmptyEvent();
            }
            return;
        }

        if (key == opts.cycle_link_mode && action == GLFW_PRESS) {
            if (opts.link_op == 2) {
                opts.link_op = 0;
            } else {
                opts.link_op += 1;
            }
            std::string lk = (opts.link_op > 0) ? ((opts.link_op == 1) ? "sv" : "all") : "none";
            Term::clearLine(out);
            out << "\rLinking selection " << lk << std::flush;
            opts.link = lk;
            imageCache.clear();
            imageCacheQueue.clear();
            HGW::refreshLinked(collections, regions, opts, &samMaxY);
            redraw = true;
        }
    }

    bool GwPlot::addTrack(std::string &path, bool print_message=true, bool vcf_as_track=false, bool bed_as_track=true) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        bool good = false;
        if (askForIndex(path, vcf_as_track, bed_as_track)) return true;
        if (Utils::endsWith(Online::typedName(path), ".bam") || Utils::endsWith(Online::typedName(path), ".cram")) {
            good = addBam(path);
            if (good && print_message)
                out << termcolor::magenta << "\nAlignments  " << termcolor::reset << path << "\n";
        } else if (
                (!vcf_as_track && (Utils::endsWith(Online::typedName(path), ".vcf.gz") || Utils::endsWith(Online::typedName(path), ".vcf") || Utils::endsWith(Online::typedName(path), ".bcf")))
             || (!bed_as_track && (Utils::endsWith(Online::typedName(path), ".bed") || Utils::endsWith(Online::typedName(path), ".bed.gz")))) {
#ifdef __EMSCRIPTEN__
            // Tiled VCF/BED from a URL: stream it like other remote files (a .gz needs
            // its .tbi/.csi; plain text up to 16 MiB is read whole)
            if (Utils::startsWith(path, "http://") || Utils::startsWith(path, "https://")) {
                std::string resolved = resolve_genome_path(path);
                if (resolved.empty()) {
                    outStr << termcolor::red << "Error:" << termcolor::reset << " could not stream " << path << "\n";
                    notify("Could not stream " + path, path, "Try again", "load \"" + path + "\"");
                    redraw = false;
                    return false;
                }
                path = resolved;
            }
#endif
            std::vector<std::string> labels = Utils::split(opts.labels, ',');
            setLabelChoices(labels);
            try {
                addVariantTrack(path, opts.start_index, false, false);
            } catch (const std::exception& error) {
                out << termcolor::red << "Error:" << termcolor::reset << " could not open " << path << " as tiles: " << error.what() << "\n";
                notify(Index::needed(path) && Index::missing(path) ? Index::whyNone(path) : "Could not open " + path + " as images", path);
                redraw = false;
                return false;
            }
            good = true;
            mouseOverTileIndex = 0;
            bboxes = tileBoundingBoxes();
            imageCache.clear();

            variantFileSelection = (int) variantTracks.size() - 1;
            currentVarTrack = &variantTracks[variantFileSelection];
            currentVarTrack->blockStart = 0;
            // Variant files open on their first variant in the alignment view; Tab shows the tiles
            if (!showVariantFileInAlignmentView()) {
                mode = Manager::Show::TILED;
            }

            if (print_message) {
                out << termcolor::magenta << "\nFile        " << termcolor::reset
                    << variantTracks[variantFileSelection].path << "\n";
            }
        } else if (Bundle::isBundle(path)) {
            std::string file = path;
#ifdef __EMSCRIPTEN__
            if (Utils::startsWith(path, "http://") || Utils::startsWith(path, "https://")) file = resolve_genome_path(path);
#endif
            const std::string why = file.empty() ? "it could not be read" : Bundle::open(*this, file);
            if (!why.empty()) {
                if (print_message) out << termcolor::red << "Error:" << termcolor::reset << " could not open " << path << ": " << why << "\n";
                notify("Could not open " + path + ": " + why, path);
                return false;
            }
            if (print_message) out << termcolor::magenta << "\nBundle      " << termcolor::reset << path << "\n";
            good = true;
        } else if (Utils::endsWith(Online::typedName(path), ".ini")) {  // Assume session file
            try {
                openSession(path);
            } catch (const std::exception &e) {
                if (print_message) {
                    outStr << termcolor::red << "Error:" << termcolor::reset << " " << e.what() << "\n";
                }
                notify("Could not open the session " + path + ": " + e.what(), path);
                return false;
            }
            good = true;
        } else {
#ifdef __EMSCRIPTEN__
            // The browser has no libcurl: stream http(s) tracks over the same HTTP range
            // bridge as remote BAM/CRAM files (bigBed/bigWig directly, BGZF with its index)
            if (Utils::startsWith(path, "http://") || Utils::startsWith(path, "https://")) {
                std::string resolved = resolve_genome_path(path);
                if (resolved.empty()) {
                    outStr << termcolor::red << "Error:" << termcolor::reset << " could not stream " << path << "\n";
                    notify("Could not stream " + path, path, "Try again", "load \"" + path + "\"");
                    redraw = false;
                    return false;
                }
                path = resolved;
            }
#endif
            tracks.push_back(HGW::GwTrack());
            try {
                tracks.back().track_label_parser_rules = opts.track_label_parser_rules;
                tracks.back().open(path, true);
                tracks.back().variant_distance = &opts.variant_distance;
                tracks.back().setPaint(tracks.back().isSignal() ? opts.theme.fcBigWig : opts.theme.fcTrack);
//                if (tracks.back().kind == HGW::FType::BIGWIG) {
//                    tracks.back().faceColour = opts.theme.fcBigWig;
//                } else {
//                    tracks.back().faceColour = opts.theme.fcTrack;
//                }

                if (print_message) {
                    out << termcolor::magenta << "\nTrack       " << termcolor::reset << path << "\n";
                }
                good = true;
            } catch (...) {
                tracks.pop_back();
                if (print_message) {
                    out << termcolor::red << "Error:" << termcolor::reset << " could not open track " << path << "\n";
                }
                const bool retry = Utils::isRemote(path);
                notify(Index::needed(path) && Index::missing(path) ? Index::whyNone(path) : "Could not open track " + path, path,
                       retry ? "Try again" : "", retry ? "load track \"" + path + "\"" : "");
            }
        }
        if (good) {
            processed = false;
            redraw = true;
            imageCacheQueue.clear();
            imageCache.clear();
            if (Utils::endsWith(path, ".bam") || Utils::endsWith(path, ".cram")) {
                // addBam() has looked at its index
            } else if (!Index::missing(path)) {
                noteIndexState(path);
            } else if (std::error_code ec; indexing.canAsk && std::filesystem::file_size(path, ec) > 10000000 && !ec) {
                notify(path + " has no index, so all of it was read", path, "Build index", "build-index \"" + path + "\"");
            }
            // Data opened before any reference brings in the reference it was made with
            if (reference.empty()) Menu::openReferenceForData(this, path);
        } else {
            redraw = false;
        }
        return good;
    }

    void GwPlot::pathDrop(int count, const char** paths) {
        if (undo) undo->absorb();
        for (int i=0; i < count; ++ i) {
            std::string pth = paths[i];
            if (Utils::isReferencePath(pth)) {
                loadGenome(pth, terminalOutput ? std::cerr : outStr);
                continue;
            }
            addTrack(pth, true, opts.vcf_as_tracks, opts.bed_as_tracks);
        }
        redraw = true;
        processed = false;
        imageCache.clear();
        imageCacheQueue.clear();
        for (auto &cl: collections) { cl.resetDrawState(); }
        if (undo) undo->commit(Undo::History::CLICK, "open file");
    }

    int GwPlot::regionAt(float x) const {
        const int n = (int)regionLefts.size();
        if (n == 0) return 0;
        for (int i = 0; i < n - 1; ++i) {
            if (x < regionLefts[i] + regionWidths[i]) return i;
        }
        return n - 1;
    }

    int GwPlot::paneAt(float y) const {
        if (pageScrollEnabled() && (y <= pageViewTop() || y >= pageViewBottom())) return -1;  // scrolled under the fixed rows
        for (int i = 0; i < (int)panes.size(); ++i) {
            const float top = panes[i].readTop - panes[i].covH;
            if (y > top && y < top + panes[i].readH + panes[i].covH) return i;
        }
        return -1;
    }

    int GwPlot::regionDividerAt(float x, float y) const {
        if (mode != Manager::SINGLE || regions.size() < 2 || regionLefts.size() != regions.size()) return -1;
        // Below the reference row (the scale bar above it has its own drag) and above the
        // chromosome slider
        if (y <= refSpace || y >= fb_height - sliderSpace) return -1;
        const float tol = 5 * monitorScale;
        for (int i = 1; i < (int)regions.size(); ++i) {
            if (std::fabs(x - regionLefts[i]) < tol) return i;
        }
        return -1;
    }

    void GwPlot::keepRegionScale(const std::vector<std::pair<int,int>> &spans, const std::vector<float> &widths) {
        bool changed = false;
        for (size_t j = 0; j < regions.size() && j < spans.size() && j < widths.size(); ++j) {
            const double px0 = widths[j] - 2.0 * gap, px1 = regionW((int)j) - 2.0 * gap;
            if (px0 <= 0 || px1 <= 0) continue;
            const int len0 = spans[j].second - spans[j].first;
            int len = std::fabs(px1 - px0) < 0.25 ? len0 : (int)std::max(1LL, std::llround(len0 * px1 / px0));
            Utils::Region &rgn = regions[j];
            if (rgn.chromLen > 0) len = std::min(len, rgn.chromLen - 1);
            // Keep the middle where it was
            int start = (int)std::floor((spans[j].first + (double)spans[j].second - len) * 0.5);
            if (rgn.chromLen > 0 && start + len > rgn.chromLen) start = rgn.chromLen - len;
            start = std::max(1, start);
            if (start == rgn.start && start + len == rgn.end) continue;
            rgn.start = start;
            rgn.end = start + len;
            fetchRefSeq(rgn);
            changed = true;
        }
        if (changed) {
            processed = false;  // the reads of the new spans are fetched
            setScaling();
        }
    }

    void GwPlot::dragRegionDivider(int i, float x) {
        const auto &bw = dividerBaseWidths;
        if (i < 1 || i >= (int)regions.size() || bw.size() != regions.size() || dividerBaseSpans.size() != regions.size()) return;
        float left = 0;
        for (int j = 0; j < i - 1; ++j) left += bw[j];
        const float span = bw[i - 1] + bw[i];
        const float right = left + span;
        const float minW = std::fmin(MIN_REGION_PX * monitorScale, span * 0.5f);
        if (span <= 0) return;
        x = std::clamp(x, left + minW, right - minW);
        if (std::fabs(x - regionLefts[i]) < 0.5f) return;
        // Widths as at the press, with this pair split at x; the other columns keep theirs
        for (size_t j = 0; j < regions.size(); ++j) regions[j].widthWeight = bw[j];
        regions[i - 1].widthWeight = x - left;
        regions[i].widthWeight = right - x;
        normalizeRegionWeights();
        lastDividerPress = -1;  // a press that dragged does not start a double-click
        setScaling();
        keepRegionScale(dividerBaseSpans, dividerBaseWidths);
        layoutChanged();
    }

    void GwPlot::normalizeRegionWeights() {
        // Weights only matter relative to each other, but a region added later starts at 1, so
        // keep their mean at 1: weights left in pixels would give it a column a pixel or so wide
        if (regions.empty()) return;
        double sum = 0;
        for (const auto &rgn : regions) sum += regionWeight(rgn);
        if (!(sum > 0) || !std::isfinite(sum)) return;
        const double k = (double)regions.size() / sum;
        for (auto &rgn : regions) rgn.widthWeight = (float)(regionWeight(rgn) * k);
    }

    void GwPlot::setRegionWidths(const std::vector<float> &weights) {
        setScaling();  // the widths now, which the regions' scale is kept against
        std::vector<std::pair<int,int>> spans;
        for (const auto &rgn : regions) spans.emplace_back(rgn.start, rgn.end);
        const std::vector<float> widths = regionWidths;
        for (size_t i = 0; i < regions.size(); ++i) {
            const float w = i < weights.size() ? weights[i] : 1.0f;
            regions[i].widthWeight = (std::isfinite(w) && w > 0) ? w : 1.0f;
        }
        normalizeRegionWeights();
        setScaling();
        keepRegionScale(spans, widths);
        layoutChanged();
    }

    void GwPlot::pinPage() {
        if (pagePinned || !pageScrollEnabled()) return;
        pageGrow = pageExtra;  // what the minimum pane height added becomes the user's
        pagePinned = true;
        int nTracks = 0;
        for (const auto &t : tracks) if (t.px_height > 0) ++nTracks;
        pagePinBams = (int)visibleBams();
        pagePinTracks = nTracks;
    }

    bool GwPlot::pageFootGripShown() const {
        if (!pageScrollEnabled() || mode != Manager::SINGLE || visibleBams() == 0 || panes.empty()) return false;
        const float foot = pageFootY();
        return foot > pageViewTop() + 8 * std::max(1.0f, monitorScale) && foot <= pageViewBottom() + 0.5f;
    }

    void GwPlot::beginPageFootDrag(float y) {
        pinPage();
        auto &d = pageFootDrag;
        d.track = -1;
        for (int i = 0; i < (int)tracks.size(); ++i) if (tracks[i].px_height > 0) d.track = i;
        d.startH = d.track >= 0 ? (float)tracks[d.track].px_height : panes.back().covH + panes.back().readH;
        d.startPageY = y + pageScroll;  // in page pixels, so scrolling while dragging counts
        d.startGrow = pageGrow;
        d.lastDelta = 0;
    }

    void GwPlot::dragPageFoot(float y) {
        if (panes.empty()) return;
        auto &d = pageFootDrag;
        const float ms = std::max(1.0f, monitorScale);
        const float limit = pageViewBottom() - 12 * ms;
        float delta = std::round(y + pageScroll - d.startPageY);
        // Past the foot of the view the page scrolls on under the pointer, a few pixels a move
        if (y > limit) delta = std::fmin(delta, d.lastDelta + 6 * ms);
        if (std::fabs(delta - d.lastDelta) < 1) return;
        d.lastDelta = delta;
        float applied;
        if (d.track >= 0 && d.track < (int)tracks.size()) {
            const float h = std::fmax(MIN_TRACK_PX * monitorScale, d.startH + delta);
            tracks[d.track].px_height = h;
            const float windowAvail = (float)fb_height - refSpace - sliderSpace;
            if (windowAvail > 0) tracks[d.track].height_fraction = std::fmax((double)h / windowAvail, 0.005);
            tracksLayoutDirty = true;
            applied = h - d.startH;
        } else {
            // No tracks: the lowest pane. Weights in pixels, so the shares are the heights
            const float minA = std::fmax(MIN_ALIGN_PX * monitorScale, covY + 2 * (float)yScaling);
            std::vector<float> heights;
            for (const auto &p : panes) heights.push_back(p.covH + p.readH);
            const float h = std::fmax(minA, d.startH + delta);
            heights.back() = h;
            for (int i = 0, slot = -1; i < (int)bams.size(); ++i) {
                if (bamHidden(i)) continue;
                ++slot;
                if (slot < (int)heights.size()) bam_height_weights[bam_paths[i]] = heights[slot];
            }
            applied = h - d.startH;
        }
        // The page grows with it; it never ends above the window's foot, so then the panes take the rest
        pageGrow = std::fmax(0.0f, std::round(d.startGrow + applied));
        layoutChanged();
        if (pageFootY() > limit) setPageScroll(pageScroll + (pageFootY() - limit));
    }

    bool GwPlot::dragPanelTop(float y) {
        // Like the lines between panes: the lowest pane and the first track trade height
        if (mode != Manager::SINGLE || panes.empty() || visibleBams() == 0) return false;
        int first = -1;
        for (int i = 0; i < (int)tracks.size(); ++i) if (tracks[i].px_height > 0) { first = i; break; }
        if (first < 0) return false;
        pinPage();
        const PaneLayout &a = panes.back();
        const float hA = a.covH + a.readH, hT = (float)tracks[first].px_height;
        const float minA = std::fmin(std::fmax(MIN_ALIGN_PX * monitorScale, covY + 2 * (float)yScaling), hA);
        const float minT = std::fmin(MIN_TRACK_PX * monitorScale, hT);
        const float newA = std::clamp(hA + std::round(y - tracksTop()), minA, std::fmax(minA, hA + hT - minT));
        const float delta = newA - hA;
        if (std::fabs(delta) < 0.5f) return true;
        std::vector<float> heights;
        for (const auto &p : panes) heights.push_back(p.covH + p.readH);
        heights.back() = newA;
        for (int i = 0, slot = -1; i < (int)bams.size(); ++i) {  // weights in pixels: the shares are the heights
            if (bamHidden(i)) continue;
            ++slot;
            if (slot < (int)heights.size()) bam_height_weights[bam_paths[i]] = heights[slot];
        }
        const float windowAvail = (float)fb_height - refSpace - sliderSpace;
        tracks[first].px_height = hT - delta;
        if (windowAvail > 0) tracks[first].height_fraction = std::fmax((double)(hT - delta) / windowAvail, 0.005);
        tracksLayoutDirty = true;
        layoutChanged();
        return true;
    }

    int GwPlot::paneDividerAt(float x, float y) const {
        if (mode != Manager::SINGLE || panes.size() < 2 || x < 0 || x >= drawingWidth()) return -1;
        if (pageScrollEnabled() && (y <= pageViewTop() || y >= pageViewBottom())) return -1;
        const float tol = 5 * monitorScale;
        for (int s = 1; s < (int)panes.size(); ++s) {
            // The line drawn below the reads of the pane above, the same distance either side
            const float line = panes[s - 1].readTop + panes[s - 1].readH;
            if (std::fabs(y - line) < tol) return s;
        }
        return -1;
    }

    void GwPlot::dragPaneDivider(int s, float y) {
        if (s < 1 || s >= (int)panes.size()) return;
        int above = -1, below = -1;
        for (int i = 0, slot = -1; i < (int)bams.size(); ++i) {
            if (bamHidden(i)) continue;
            ++slot;
            if (slot == s - 1) above = i;
            if (slot == s) below = i;
        }
        if (above < 0 || below < 0 || bam_paths[above] == bam_paths[below]) return;  // one weight per path
        const PaneLayout &a = panes[s - 1], &b = panes[s];
        const float hA = a.covH + a.readH, hB = b.covH + b.readH;
        const float pair = hA + hB;
        if (pair <= 0) return;
        // Where the line sits relative to the pane's own height (the file-name row when coverage is off)
        const float offset = (a.readTop + a.readH) - a.top - hA;
        // Room for the coverage and a couple of rows, as panes keep their row height
        const float minH = std::fmin(std::fmax(MIN_ALIGN_PX * monitorScale, covY + 2 * (float)yScaling), pair * 0.5f);
        const float newA = std::clamp(y - a.top - offset, minH, pair - minH);
        if (std::fabs(newA - hA) < 0.5f) return;
        const double pairW = (double)bamHeightWeight(above) + bamHeightWeight(below);
        const double share = newA / pair;
        bam_height_weights[bam_paths[above]] = (float)(pairW * share);
        bam_height_weights[bam_paths[below]] = (float)(pairW * (1.0 - share));
        lastPaneDividerPress = -1;  // a press that dragged does not start a double-click
        layoutChanged();
    }

    void GwPlot::setBamHeights(const std::vector<float> &weights) {
        for (size_t i = 0; i < bam_paths.size(); ++i) {
            const float w = i < weights.size() ? weights[i] : 1.0f;
            if (std::isfinite(w) && w > 0 && w != 1.0f) bam_height_weights[bam_paths[i]] = w;
            else bam_height_weights.erase(bam_paths[i]);
        }
        layoutChanged();
    }

    void GwPlot::layoutChanged() {
        setScaling();
        for (auto &cl : collections) {
            cl.resetDrawState();
        }
        imageCache.clear();
        imageCacheQueue.clear();
        redraw = true;
        if (window) glfwPostEmptyEvent();
    }

    int GwPlot::getCollectionIdx(float x, float y) {
        regionSelection = regionAt(x);
        if (y <= refSpace) {
            return REFERENCE_TRACK;
        } else if (pageScrollEnabled() && y >= pageViewBottom()) {
            return NO_REGIONS;  // the slider rows, over the page scrolled under them
        } else if (!tracks.empty() && y > tracksTop() && y < (fb_height - sliderSpace)) {
            float top_y = tracksTop();
            // Track index counts down from -3, to find the actual index
            // idx=0 --> index=-3
            // idx=1 --> index=-4
            int index = 0;
            bool found = false;
            for (auto& trk: tracks) {
                if (y > top_y && y < top_y + trk.px_height) {
                    found = true;
                    break;
                }
                index += 1;
                top_y += trk.px_height;
            }
            if (found) {
                return -3 - index ;
            }
			return NO_REGIONS;
		}
        if (regions.empty()) {
            return NO_REGIONS;
        }
        int i = 0;
        if (visibleBams() == 0) {
            return regionAt(x);
        } else if (visibleBams() <= 1) {
            for (auto &cl: collections) {
                float min_x = cl.xOffset;
                float max_x = cl.xScaling * ((float) (cl.region->end - cl.region->start)) + min_x;
                float min_y = refSpace;
                float max_y = tracksTop();
                if (x > min_x && x < max_x && y > min_y && y < max_y) {
                    return i;
                }
                i += 1;
            }
        } else {
            for (auto &cl: collections) {
                float min_x = cl.xOffset;
                float max_x = cl.xScaling * ((float) (cl.region->end - cl.region->start)) + min_x;
                float min_y = cl.yOffset - cl.covH;
                float max_y = min_y + cl.readH + cl.covH;
                if (x > min_x && x < max_x && y > min_y && y < max_y)
                    return i;
                i += 1;
            }
        }
        return NO_REGIONS;
    }

    void GwPlot::updateSlider(float xW) {
        for (size_t i = 0; i < regions.size(); ++i) {
            auto& rgn = regions[i];
            if (xW <= rgn.ideogramStart - gap || xW >= rgn.ideogramEnd + gap) continue;
            float drawWidth = rgn.ideogramEnd - rgn.ideogramStart;
            if (drawWidth <= 0 || rgn.chromLen <= 0) return;
            float relP = (xW - rgn.ideogramStart) / drawWidth;
            int regionL = rgn.end - rgn.start;
            int start = std::clamp((int)(rgn.chromLen * relP), 0, std::max(0, rgn.chromLen - regionL));
            int end = std::min(rgn.chromLen, start + regionL);
            // Slow mouse movement often maps to the same base. Do no work then.
            if (start == rgn.start && end == rgn.end) return;
            bool reuse = processed && visibleBams() > 0 &&
                         regionL < opts.low_memory && start < rgn.end && end > rgn.start;
            size_t buffered = 0;
            for (const auto& cl : collections) {
                if (cl.regionIdx != (int)i) continue;
                ++buffered;
                if (cl.bufferedStart < 0 || cl.bufferedTid < 0 ||
                    cl.bufferedStart > rgn.start || cl.bufferedEnd < rgn.end) reuse = false;
            }
            reuse = reuse && buffered == (size_t)visibleBams();
            bool left = start < rgn.start;
            rgn.start = start;
            rgn.end = end;
            regionSelection = (int)i;
            if (reuse) {
                fetchRefSeq(rgn);
                updateRegionReads(left);
            } else {
                processed = false;
                redraw = true;
                if (regionL <= opts.snp_threshold) fetchRefSeq(rgn);
            }
            return;
        }
    }

    // Main entry point for mouse button events
    void GwPlot::pointerEvent(const std::string& kind, double x, double y, int button, int mods, double dx, double dy) {
        ctrlPress = mods & GLFW_MOD_CONTROL;
        shiftPress = mods & GLFW_MOD_SHIFT;
        if (kind == "cancel") {
            leftMouseDown = false;
            scaleBarDragging = false; tabBorderPress=false; boundaryIndex=0; regionDividerDrag=-1; paneDividerDrag=-1;
            resetDragState();
            return;
        }
        mousePos(x, y);
        if (kind == "press" || kind == "release")
            mouseButton(button, kind == "press" ? GLFW_PRESS : GLFW_RELEASE, mods);
        if (kind == "wheel") scrollGesture(dx, dy);
    }

    void GwPlot::mouseButton(int button, int action, int mods) {
        if (button == GLFW_MOUSE_BUTTON_LEFT) leftMouseDown = action != GLFW_RELEASE;
        float xW, yW;
        calculateCursorCoordinates(button, action, xW, yW);
        // Expanded insertions open gaps in the view: map x back to the linear frame drawn under it
        if (!insGaps.empty() && mode == Manager::SINGLE) {
            int gi = -1;
            const float lx = gapScreenToLinear(xW, yW, &gi);
            if (gi >= 0 && button == GLFW_MOUSE_BUTTON_LEFT && !captureText) {
                // Outside the read panes (ruler, reference, coverage, tracks) a click closes the gap
                const InsGap g = insGaps[gi];
                bool inReads = yW < gapBandTop();  // the scale bar above the gap works as usual
                for (const auto &cl : collections) {
                    if (cl.regionIdx == g.regionIdx && yW >= cl.yOffset && yW < cl.yOffset + cl.readH) inReads = true;
                }
                if (!inReads) {
                    if (action == GLFW_RELEASE && !mouseDragged && g.regionIdx < (int)regions.size()) {
                        toggleExpandedInsertion(regions[g.regionIdx].chrom, g.pos);
                    }
                    return;
                }
            }
            xW = lx;  // hit tests use the linear frame; xPos_fb stays in screen pixels for drags
        }
        // The Tools selector is armed: a press on the plot starts the pick, the release ends it
        if (plotPick != PlotPick::NONE && mode == Manager::SINGLE && button == GLFW_MOUSE_BUTTON_LEFT &&
                !regions.empty() && !captureText) {
            if (action == GLFW_PRESS && plotPickAt(xW, yW)) {
                plotPickDragging = true;
                plotPickStartX = plotPickCurX = xW;
                plotPickRegion = regionAt(xW);
                xDrag = DRAG_UNSET; yDrag = DRAG_UNSET;
                return;
            }
            if (action == GLFW_RELEASE && plotPickDragging) {
                finishPlotPick(xW);
                resetDragState();
                return;
            }
        }
        struct UndoScope {
            Undo::History* history;
            double x, y;
            bool dragged;
            ~UndoScope() { if (history) history->released(x, y, dragged); }
        } undoScope{action == GLFW_RELEASE ? undo.get() : nullptr, xPos_fb, yPos_fb, mouseDragged};
        // Dragging the line between two regions resizes them; a double-click makes all regions equal
        if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS && !captureText) {
            const int divider = regionDividerAt(xW, yW);
            if (divider >= 0) {
                if (undo) undo->pressed(xPos_fb, yPos_fb, true);  // the resize is recorded on release
                const double now = std::chrono::duration<double>(
                    std::chrono::steady_clock::now().time_since_epoch()).count();
                if (divider == lastDividerIdx && now - lastDividerPress < 0.4) {
                    setRegionWidths({});
                    lastDividerPress = -1;
                    lastDividerIdx = -1;
                    regionDividerDrag = 0;  // held until release, but there is no line 0 to drag
                } else {
                    lastDividerPress = now;
                    lastDividerIdx = divider;
                    regionDividerDrag = divider;
                    dividerBaseSpans.clear();
                    for (const auto &rgn : regions) dividerBaseSpans.emplace_back(rgn.start, rgn.end);
                    dividerBaseWidths = regionWidths;
                }
                return;
            }
        }
        // The same for the line between two alignment files
        if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS && !captureText && regionDividerDrag < 0) {
            const int divider = paneDividerAt(xW, yW);
            if (divider >= 0) {
                if (undo) undo->pressed(xPos_fb, yPos_fb, true);
                const double now = std::chrono::duration<double>(
                    std::chrono::steady_clock::now().time_since_epoch()).count();
                if (divider == lastPaneDividerIdx && now - lastPaneDividerPress < 0.4) {
                    setBamHeights({});
                    lastPaneDividerPress = -1;
                    lastPaneDividerIdx = -1;
                    paneDividerDrag = 0;  // held until release, but there is no line 0 to drag
                } else {
                    lastPaneDividerPress = now;
                    lastPaneDividerIdx = divider;
                    paneDividerDrag = divider;
                }
                return;
            }
        }
        if (paneDividerDrag >= 0) {
            if (action == GLFW_RELEASE) {
                paneDividerDrag = -1;
                resetDragState();
            }
            return;
        }
        if (regionDividerDrag >= 0) {
            if (action == GLFW_RELEASE) {
                regionDividerDrag = -1;
                resetDragState();
            }
            return;
        }
        if (undo && action == GLFW_PRESS) {
            // Dragging the view is not recorded, but jumping along the chromosome or selecting on the
            // scale bar is, when the button is released
            const bool onSlider = mode == SINGLE && yW >= (sliderTop() + (gap*0.5));
            const float ticks = Drawing::scaleBarTickHeight((float)fb_height, gap, monitorScale);
            const bool onScaleBar = mode == SINGLE && opts.scale_bar && yW >= topMenuSpace &&
                                    yW <= topMenuSpace + fonts.overlayHeight + gap + ticks * 0.70f;
            undo->pressed(xPos_fb, yPos_fb, button == GLFW_MOUSE_BUTTON_LEFT && (onSlider || onScaleBar));
        }
        if (xW >= drawingWidth()) {
            if (action == GLFW_RELEASE) resetDragState();
            return;
        }
        if (handleCommandTooltipInteraction(button, action, xW, yW)) {
            return;
        }
        updateDragState();
        const bool dragRelease = action == GLFW_RELEASE &&
            (mouseDragged || std::fabs(xDrag) >= 5 || std::fabs(yDrag) >= 5);

        // Right-click cancels an in-progress scale-bar drag without zooming
        if (scaleBarDragging && button == GLFW_MOUSE_BUTTON_RIGHT && action == GLFW_RELEASE) {
            scaleBarDragging = false;
            return;
        }

        // Translation track mouse controls
        const float translationTrackHeight = ctx.translationTrackHeight;
        if (opts.show_translation && mode == Manager::SINGLE &&
            yW >= refSpace - translationTrackHeight && yW < refSpace) {
            const Drawing::TranslationLayout L = translationLayout();
            const bool inLaneArea = (yW >= L.lanesTop() && yW < L.lanesBottom());
            const int lane = L.laneAt(yW);
            // With no frame picked the letters are in a row under the lanes; clicks anywhere below
            // the lanes open that frame's amino-acid sequence, not the reference popup
            const bool inLetterRow = L.letterRow && yW >= L.lanesBottom() && yW < refSpace;
            const bool click = button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE && !dragRelease &&
                               std::fabs(xDrag) < 5 && std::fabs(yDrag) < 5;
            if (click && inLetterRow && !ctrlPress) {
                printAminoAcidSequence(xW, yW, translation_hover_active && translation_hover_frame >= 0
                                               ? translation_hover_frame : opts.translation_frame);
                return;
            }
            // Shift-click on a lane opens its frame's amino-acid sequence
            if (click && inLaneArea && shiftPress) {
                printAminoAcidSequence(xW, yW, lane);
                return;
            }
            // A lane click picks its frame, which then holds its amino acids, or unpicks it
            if (click && inLaneArea) {
                translationFrames ^= (1 << lane);
                if (translationFrames == 0) {
                    translation_row_locked = false;
                    translation_hover_active = true;
                    translation_hover_frame = lane;
                } else {
                    if (translationFrames & (1 << lane)) {
                        opts.translation_frame = lane;
                    } else {
                        for (int f = 0; f < 3; ++f) if (translationFrames & (1 << f)) { opts.translation_frame = f; break; }
                    }
                    translation_row_locked = true;
                    translation_hover_active = false;
                }
                setScaling();  // also refreshes the draw context
                redraw = true;
                for (auto& cl : collections) cl.resetDrawState();
                resetDragState();
                return;
            }
            // Update hover frame from lane position (only when no row is picked)
            if (inLaneArea && translationFrames == 0) {
                translation_hover_frame = lane;
                translation_hover_active = true;
            }
            // Consume any left-button release inside the translation track area that
            // wasn't handled above, so it cannot fall through to the reference popup.
            if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE && !dragRelease) {
                resetDragState();
                return;
            }
        }

        // Strand triangle next to the reference track: switches the strand shown
        if (mode == Manager::SINGLE && Drawing::strandArrowShown(regions, ctx) &&
            button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE && !dragRelease) {
            const float boxHeight = Drawing::refRowHeight(fonts);
            const float arrowSize = std::min(fonts.overlayHeight, gap * 0.7f);
            const float arrowX = (gap - arrowSize) * 0.5f;
            const float arrowY = refSpace - boxHeight - gap * 0.25f - ctx.translationTrackHeight + (boxHeight - arrowSize) * 0.5f;
            if (xW >= arrowX && xW < arrowX + arrowSize && yW >= arrowY && yW < arrowY + arrowSize) {
                opts.forward_strand = !opts.forward_strand;
                setScaling();  // also refreshes the draw context
                redraw = true;
                processed = false;
                return;
            }
        }

        // Dispatch to mode-specific handlers
        if (mode == Manager::SINGLE) {
            if (button == GLFW_MOUSE_BUTTON_LEFT) {
                handleSingleModeLeftClick(button, action, xW, yW);
            } else if (button == GLFW_MOUSE_BUTTON_RIGHT && action == GLFW_RELEASE) {
                handleSingleModeRightClick();
            }
        } else if (mode == Manager::TILED) {
            currentVarTrack = &variantTracks[variantFileSelection];
            if (button == GLFW_MOUSE_BUTTON_RIGHT && action == GLFW_RELEASE) {
                handleTiledModeRightClick(xW, yW);
            } else if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE) {
                handleTiledModeLeftClick(xW, yW);
            }
        } else if (mode == Manager::SETTINGS && button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE) {
            handleSettingsModeClick();
        }
    }

    void GwPlot::calculateCursorCoordinates(int button, int action, float& xW, float& yW) {
        double x, y;
        bool windowlessMode = window == nullptr;
        if (!windowlessMode) {
            if (replayingInput) { x = replayX; y = replayY; }
            else cursorPos(x, y);
            windowSize(windowW, windowH);
            if (fb_width > windowW) {
                float ratio = (float) fb_width / (float) windowW;
                xW = (float)x * ratio;
                yW = (float)y * ratio;
            } else {
                xW = (float)x;
                yW = (float)y;
            }
        } else {
            // The existing position, in screen pixels if a hover mapped it across gaps
            x = (xPosIsMapped && xPos_fb == xPosMapped_fb) ? xPosRaw_fb : xPos_fb;
            y = yPos_fb;
            windowW = fb_width;
            windowH = fb_height;
            if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS) {
                xOri = x;
                yOri = y;
                xDrag = 0;
                yDrag = 0;
                mouseDragged = false;
            }
            xW = x;
            yW = y;
        }
        // Update mouse position
        xPos_fb = x;
        yPos_fb = y;
        xPosIsMapped = false;
    }

    void GwPlot::toggleSettingsMode() {
        if (mode != SETTINGS) {
            last_mode = mode;
            mode = Show::SETTINGS;
            opts.menu_table = Themes::MenuTable::MAIN;
            opts.menu_level = "";
        } else {
            mode = last_mode;
            updateSettings();
            opts.editing_underway = false;
        }
        commandToolTipIndex = -1;
    }

    void GwPlot::toggleCommandCapture() {
        if (!captureText) {
            captureText = true;
            inputText = "";
            charIndex = 0;
            textFromSettings = false;
        } else {
            captureText = false;
            textFromSettings = false;
            opts.editing_underway = false;
        }
        commandToolTipIndex = 0;
    }

    void GwPlot::setCommandCapture(bool on) {
        if (on == captureText) return;
        captureText = on;
        processText = false;
        textFromSettings = false;
        commandToolTipIndex = -1;
        if (on) {
            inputText.clear();
            charIndex = 0;
        }
    }

    void GwPlot::setCommandText(const std::string& text) {
        inputText = text;
        charIndex = (int)inputText.size();
    }

    bool GwPlot::submitCommand(const std::string& text) {
        captureText = false;
        processText = false;
        shiftPress = false;
        commandToolTipIndex = -1;
        setCommandText(text);
        return commandProcessed();
    }

    bool GwPlot::tabCompleteCommand(std::string& text) {
        int index = (int)text.size();
        if (tryGenomeTagCompletion(text, index, opts)) return true;
        for (const char* cmd : {"load ", "save ", "snapshot "}) {
            if (Utils::startsWith(text, cmd) && text != cmd) {
                std::ostringstream discard;
                Parse::tryTabCompletion(text, discard, index);
                return true;
            }
        }
        return false;
    }

    bool GwPlot::handleCommandTooltipInteraction(int button, int action, float xW, float yW) {
        if (commandToolTipIndex >= 0 && captureText && !showUIOverlay && mode != SETTINGS && button == GLFW_MOUSE_BUTTON_LEFT) {
            double xPos_fb_local = xPos_fb;
            double yPos_fb_local = yPos_fb;
            int ww = 0, wh = 0;
            windowSize(ww, wh);
            convertScreenCoordsToFrameBufferCoords(ww, wh, &xPos_fb_local, &yPos_fb_local, fb_width, fb_height);
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            if (xPos_fb_local > 50 && xPos_fb_local < 50 + fonts.overlayWidth * 20 && action == GLFW_RELEASE) {
                keyPress(GLFW_KEY_ENTER, 0, GLFW_PRESS, 0);
                return true;
            }
            return true;
        }
        return false;
    }

    void GwPlot::updateDragState() {
        if (xDrag == DRAG_UNSET) {
            xDrag = 0;
            xOri = xPos_fb;
            yDrag = 0;
            yOri = yPos_fb;
            mouseDragged = false;  // new press — clear drag flag
        }
        xDrag = xPos_fb - xOri;
        yDrag = yPos_fb - yOri;
    }

    void GwPlot::resetDragState() {
        xDrag = DRAG_UNSET;
        yDrag = DRAG_UNSET;
        xOri = xPos_fb;
        yOri = yPos_fb;
        mouseDragged = false;
        scaleBarDragging = false;
    }

    bool GwPlot::beginScaleBarSelection(double x, double y) {
        if (mode != SINGLE || !opts.scale_bar || regions.empty()) return false;
        const float ticks = Drawing::scaleBarTickHeight((float)fb_height, gap, monitorScale);
        const float bottom = topMenuSpace + fonts.overlayHeight + gap + ticks * 0.70f;
        if (y < topMenuSpace || y > bottom || x < 0 || x >= drawingWidth()) return false;
        scaleBarDragging = true;
        scaleBarDragStartX = x;
        scaleBarDragRegionIdx = regionAt(x);
        xDrag = DRAG_UNSET; yDrag = DRAG_UNSET;
        return true;
    }

    void GwPlot::handleSingleModeLeftClick(int button, int action, float xW, float yW) {
        if (regions.empty()) {
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            return;
        }
        // Scale-bar drag-to-zoom: click+drag on the scale bar draws a selection box,
        // release zooms into the highlighted genomic range.
        // Note: release check is placed before the slider check so that dragging from
        // the scale bar down to the slider area still triggers the zoom on release.
        if (opts.scale_bar) {
            if (action == GLFW_RELEASE && scaleBarDragging) {
                scaleBarDragging = false;
                // xW is in framebuffer coords (same as scaleBarDragStartX)
                if (std::abs(xW - (float)scaleBarDragStartX) >= 5) {
                    float colWidth = regionW(scaleBarDragRegionIdx);
                    float xOffset = gap + regionLeft(scaleBarDragRegionIdx);
                    float scaleWidth = colWidth - gap - gap;
                    Utils::Region& region = regions[scaleBarDragRegionIdx];
                    double xScaling = scaleWidth / (double)(region.end - region.start);
                    double dragMin = std::min(scaleBarDragStartX, (double)xW);
                    double dragMax = std::max(scaleBarDragStartX, (double)xW);
                    int gStart = (int)((dragMin - xOffset) / xScaling) + region.start;
                    int gEnd   = (int)((dragMax - xOffset) / xScaling) + region.start;
                    gStart = std::max(1, gStart);
                    if (region.chromLen > 0) gEnd = std::min(region.chromLen, gEnd);
                    if (gStart < gEnd - 1) {
                        region.start = gStart;
                        region.end   = gEnd;
                        regionSelection = scaleBarDragRegionIdx;
                        fetchRefSeq(region);
                        processed = false;
                        redraw = true;
                    }
                }
                resetDragState();
                return;
            }
            if (action == GLFW_PRESS && beginScaleBarSelection(xW, yW)) return;
        }

        if (yW >= (sliderTop() + (gap*0.5))) {
            if (action == GLFW_PRESS) {
                updateSlider(xW);
            }
            xOri = xPos_fb;
            yOri = yPos_fb;
            return;
        }

        // During a drag-release, do NOT call getCollectionIdx: it recalculates
        // regionSelection from the current mouse X and would switch to the adjacent
        // region if the cursor crossed a region boundary mid-drag.  Use clickedIdx
        // (captured at press time) so the drag stays locked to the original region.
        bool isDrag = (action == GLFW_RELEASE) && (mouseDragged || std::abs(xDrag) >= 5);
        int idx = isDrag ? clickedIdx : getCollectionIdx(xW, yW);
        if (!isDrag) {
            handleTrackClick(idx, action, xW, yW);
        }
        // if (handleTrackClick(idx, action, xW, yW)) {
            // return;
        // }
        // Handle region selection
        if (action == GLFW_PRESS) {
            selectRegion(idx);
            handleRegionDragging();
        } else if (action == GLFW_RELEASE) {
            if (!mouseDragged && std::abs(xDrag) < 5 && visibleBams() > 0 && idx >= 0 && !ctrlPress) {
                handleReadSelection(idx, xW, yW);
            } else {
                handleRegionDragging();
                resetDragState();
            }
        }
        xOri = xPos_fb;
        yOri = yPos_fb;
    }

    bool GwPlot::handleTrackClick(int idx, int action, float xW, float yW) {
        if (idx == REFERENCE_TRACK && action == GLFW_RELEASE && !ctrlPress && std::fabs(xDrag) < 5 && std::fabs(yDrag) < 5) {
            printReferenceSequence(xW, yW);
            return true;
        } else if (idx <= TRACK && action == GLFW_RELEASE && !ctrlPress) {
            if (std::abs(xDrag) < 5 && std::abs(yDrag) < 5) {
                printTrackInformation(idx, xW, yW);
            }
            clickedIdx = -1;
            return true;
        }

        if (ctrlPress && action == GLFW_PRESS && idx >= 0 && idx < (int)collections.size()) {
            Segs::ReadCollection &cl = collections[idx];
            int pos = cl.region->start + (int)(((double)xW - cl.xOffset) / cl.xScaling);
            zoomToPosition(pos);
            return true;
        }
        return false;
    }

    void GwPlot::printReferenceSequence(float xW, float yW) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        // Helper: capture ANSI output and push a sequence popup
        // With the translation table shown, a click selects the base (column + codon) and opens
        // no popup; otherwise it opens the sequence popup and selects nothing.
        auto pushSeqPopup = [&](Utils::Region* region, float xOffset, float xScaling) {
            std::ostringstream uiOut;
            uiOut << termcolor::colorize;
            Term::printRefSeq(region, xW, xOffset, xScaling, uiOut);
            std::string ansiStr = uiOut.str();
            if (!ansiStr.empty() && !opts.show_translation) {
                SeqPopup rp;
                rp.ansi = std::move(ansiStr);
                rp.x    = xW / monitorScale;
                rp.y    = yW / monitorScale;
                rp.uid  = nextPopupUid++;
                rp.kind = SeqPopup::Reference;
                seqPopups.push_back(std::move(rp));
            }
            // create a parsable text output of selected feature 
            int pos = (int)((xW - xOffset) / xScaling) + region->start;
            int i = pos - region->start;
            if (region->refSeq != nullptr && i >= 0 && i < region->refSeqLen) {
                char b = region->refSeq[i];
                char up = (b >= 'a' && b <= 'z') ? (char)(b - 32) : b;
                selectedFeature = "Reference\tPosition\t" + region->chrom + ":"
                                + Term::intToStringCommas(pos) + "\tBase\t" + std::string(1, up);
                // Select the base (persists across redraws); clicking the selected base again deselects it
                if (opts.show_translation) {
                    if (selectedBaseChrom == region->chrom && selectedBasePos == pos) {
                        selectedBaseChrom.clear();
                        selectedBasePos = -1;
                    } else {
                        selectedBaseChrom = region->chrom;
                        selectedBasePos = pos;
                    }
                    redraw = true;
                }
            }
        };
        if (collections.empty()) {
            float xScaling = (float)((regionW(regionSelection) - gap - gap) /
                              ((double)(regions[regionSelection].end - regions[regionSelection].start)));
            float xOffset = regionLeft(regionSelection) + gap;
            Term::printRefSeq(&regions[regionSelection], xW, xOffset, xScaling, out);
            pushSeqPopup(&regions[regionSelection], xOffset, xScaling);
        } else {
            for (auto &cl: collections) {
                float min_x = cl.xOffset;
                float max_x = cl.xScaling * ((float)(cl.region->end - cl.region->start)) + min_x;
                if (xW > min_x && xW < max_x) {
                    Term::printRefSeq(cl.region, xW, cl.xOffset, cl.xScaling, out);
                    pushSeqPopup(cl.region, cl.xOffset, cl.xScaling);
                    break;
                }
            }
        }
    }

    void GwPlot::printAminoAcidSequence(float xW, float yW, int aaFrame) {
        if (!opts.show_translation) {
            return;
        }
        if (aaFrame < 0 || aaFrame > 2) aaFrame = opts.translation_frame;
        Utils::Region* region = nullptr;
        if (collections.empty()) {
            region = &regions[regionSelection];
            if (region->end <= region->start) {
                return;
            }
        } else {
            for (auto &cl : collections) {
                float min_x = cl.xOffset;
                float max_x = cl.xScaling * ((float)(cl.region->end - cl.region->start)) + min_x;
                if (xW > min_x && xW < max_x) {
                    region = cl.region;
                    break;
                }
            }
        }
        if (region == nullptr || region->refSeq == nullptr) {
            return;
        }
        int size = region->end - region->start;
        if (size <= 0 || size > 20000) {
            return;
        }

        std::ostringstream uiOut;
        uiOut << termcolor::colorize;
        int displayFrame = opts.forward_strand ? (aaFrame + 1) : -(aaFrame + 1);
        uiOut << "\n\n>frame " << displayFrame << " (" << (opts.forward_strand ? "forward" : "reverse")
              << ") code " << opts.translation_code << "\n";

        for (int g = region->start; g + 2 < region->end && g - region->start + 2 < region->refSeqLen; ++g) {
            int frame = (g - 1) % 3;
            if (frame < 0) frame += 3;
            if (frame != aaFrame) continue;

            int idx0 = g - region->start;
            char triplet[4];
            if (opts.forward_strand) {
                Parse::fillTriplet(region->refSeq, idx0, idx0 + 1, idx0 + 2, triplet);
            } else {
                Parse::fillTripletRevComp(region->refSeq, idx0, idx0 + 1, idx0 + 2, triplet);
            }
            const char* aa = Parse::translateCodon(triplet, opts.translation_code);
            if (aa && aa[0]) {
                bool start = Parse::isStartCodon(triplet);
                bool stop = Parse::isStopCodon(triplet);
                if (start) uiOut << termcolor::green;
                else if (stop) uiOut << termcolor::red;
                uiOut << aa[0];
                if (start || stop) uiOut << termcolor::reset;
            } else {
                uiOut << "?";
            }
        }
        uiOut << termcolor::reset << std::endl << std::endl;

        SeqPopup ap;
        ap.ansi = uiOut.str();
        ap.x = xW / monitorScale;
        ap.y = yW / monitorScale;
        ap.uid = nextPopupUid++;
        ap.kind = SeqPopup::AminoAcid;
        ap.aaFrame = aaFrame;
        ap.aaStrand = opts.forward_strand;
        ap.aaCode = opts.translation_code;
        seqPopups.push_back(std::move(ap));
    }

    void GwPlot::printTrackInformation(int idx, float xW, float yW) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        int tIdx = regionAt(xW);
        if (tIdx < (int)regions.size()) {
            const float rS = regionW(tIdx);
            float relX = xW - gap - regionLeft(tIdx);
            relX /= (rS - gap - gap);
            if (relX < 0 || relX > 1) {
                return;
            }
            int trackIdx = (idx * -1) - 3;
            if (trackIdx < 0 || trackIdx >= (int)tracks.size()) {
                return;
            }
            HGW::GwTrack &targetTrack = tracks[trackIdx];
            // Same row layout as drawTracks(), so the click resolves to the row drawn here
            int featureLevel = trackLevelAt(trackIdx, tIdx, yW);
            // A click in the genotype rows below the variants picks the variant at that
            // position, whichever row of the track it was drawn on
            if (targetTrack.genotypePx > 0 && trackIdx < (int)regions[tIdx].featuresInView.size()
                    && yW >= trackTopOf(trackIdx) + targetTrack.px_height - targetTrack.genotypePx) {
                const Utils::Region &gr = regions[tIdx];
                const int gTarget = (int)((float)(gr.end - gr.start) * relX) + gr.start;
                int best = (int)((gr.end - gr.start) * 0.025) + 1;
                for (const auto &b : gr.featuresInView[trackIdx]) {
                    if (b.genotypes.empty() || !b.anyToDraw) continue;
                    const int dist = (gTarget < b.start) ? b.start - gTarget : (gTarget > b.end) ? gTarget - b.end : 0;
                    if (dist < best) {
                        best = dist;
                        featureLevel = b.level;
                    }
                }
            }
            // Save state that printTrack mutates (same-name/same-pos detection)
            std::string saved_qname = target_qname;
            int saved_pos = target_pos;
            // Capture ANSI output for on-screen popup (colorize forces ANSI codes into the stream)
            std::ostringstream uiOut;
            uiOut << termcolor::colorize;
            Term::printTrack(relX, targetTrack, &regions[tIdx], false, featureLevel, trackIdx, target_qname, &target_pos, uiOut);
            // Restore state so the terminal call sees the same initial conditions
            target_qname = saved_qname;
            target_pos = saved_pos;
            Term::printTrack(relX, targetTrack, &regions[tIdx], false, featureLevel, trackIdx, target_qname, &target_pos, out);
            std::string featureDetails;
            // Capture the clicked feature for  terminal output
            // introns use the dedicated selectedIntron TSV; other GFF/BED features use the
            // generic selectedFeature record
            // Remember the current selection: clicking the selected feature again clears it.
            const std::string prevIntronChrom = selectedIntronChrom;
            const int prevIntronStart = selectedIntronStart, prevIntronEnd = selectedIntronEnd;
            const int prevIntronStrand = selectedIntronStrand;
            const std::string prevChrom = selectedFeatureChrom, prevName = selectedFeatureName;
            const std::string prevParent = selectedFeatureParent;
            const std::string prevLine = selectedFeatureLine;
            const int prevStart = selectedFeatureStart, prevEnd = selectedFeatureEnd;
            const int prevTrack = selectedFeatureTrack;
            const bool hadSelection = !prevIntronChrom.empty() || !prevChrom.empty();
            bool deselected = false;

            selectedIntron.clear();
            selectedFeature.clear();
            selectedIntronChrom.clear();
            selectedIntronStart = -1;
            selectedIntronEnd = -1;
            selectedIntronStrand = -2;
            selectedFeatureChrom.clear();
            selectedFeatureName.clear();
            selectedFeatureParent.clear();
            selectedFeatureLine.clear();
            selectedFeatureStart = -1;
            selectedFeatureEnd = -1;
            selectedFeatureTrack = -1;
            if (trackIdx < (int)regions[tIdx].featuresInView.size()) {
                auto *rgn = &regions[tIdx];
                int target = (int)((float)(rgn->end - rgn->start) * relX) + rgn->start;
                int jitter = (rgn->end - rgn->start) * 0.025;
                // Prefer a feature under the click; otherwise the nearest one within `jitter`
                Utils::TrackBlock *hit = nullptr;
                int hitDist = jitter + 1;
                for (auto &b : rgn->featuresInView.at(trackIdx)) {
                    if (b.level != featureLevel || !b.anyToDraw) {
                        continue;
                    }
                    int dist = (target < b.start) ? b.start - target : (target > b.end) ? target - b.end : 0;
                    if (dist < hitDist) {
                        hit = &b;
                        hitDist = dist;
                        if (dist == 0) {
                            break;
                        }
                    }
                }
                if (hit != nullptr) {
                    Utils::TrackBlock &b = *hit;
                    {
                        featureDetails = b.line;
                        // Tracks with many samples are drawn without them, see formatForTrack
                        if ((targetTrack.kind == HGW::FType::BCF_IDX || targetTrack.kind == HGW::FType::VCF_IDX) &&
                                targetTrack.hdr != nullptr && targetTrack.sampleNames.empty() && bcf_hdr_nsamples(targetTrack.hdr) > 0) {
                            const std::vector<std::string> cols = Utils::split(b.line, '\t');
                            Utils::Label want;
                            want.chrom = b.chrom;
                            want.pos = b.start;
                            want.variantId = b.name;
                            if (cols.size() > 4) want.alleles = Utils::alleleKey(cols[3], cols[4]);
                            targetTrack.variantString.clear();
                            targetTrack.printTargetRecord(want);
                            if (!targetTrack.variantString.empty()) featureDetails = targetTrack.variantString;
                        }
                        if (featureDetails.empty()) {
                            for (const auto& part : b.parts) {
                                if (!featureDetails.empty() && featureDetails.back() != '\n' && part != "\n")
                                    featureDetails += '\t';
                                featureDetails += part;
                            }
                        }
                        if (targetTrack.kind == HGW::FType::INTRON) {
                            selectedIntron = b.chrom + "\t" + std::to_string(b.start) + "\t"
                                           + std::to_string(b.end) + "\t" + std::to_string(b.strand) + "\t"
                                           + std::to_string((int)b.value);
                            // Record the highlight identity (persists across redraws) and force a
                            // redraw so the selection outline renders on this click.
                            if (prevIntronChrom == b.chrom && prevIntronStart == b.start
                                    && prevIntronEnd == b.end && prevIntronStrand == b.strand) {
                                selectedIntron.clear();  // second click on the selected junction
                                deselected = true;
                            } else {
                                selectedIntronChrom = b.chrom;
                                selectedIntronStart = b.start;
                                selectedIntronEnd = b.end;
                                selectedIntronStrand = b.strand;
                            }
                        } else {
                            // Resolve the click to a specific exon (a drawn box) or intron
                            // (a gap between boxes). Merge the drawn sub-blocks
                            // (drawThickness>=1; skip undrawn codons) into disjoint spans so
                            // overlapping exon/CDS/UTR entries collapse to the visible box.
                            std::vector<std::pair<int,int>> spans;
                            for (size_t k = 0; k < b.s.size() && k < b.e.size(); ++k) {
                                if (k < b.drawThickness.size() && b.drawThickness[k] == 0) continue;  // undrawn codon
                                if (b.s[k] <= b.start && b.e[k] >= b.end) continue;  // whole-transcript container (mRNA/gene) — would swallow the introns
                                spans.emplace_back(b.s[k], b.e[k]);
                            }
                            if (spans.empty()) spans.emplace_back(b.start, b.end);
                            std::sort(spans.begin(), spans.end());
                            std::vector<std::pair<int,int>> merged;
                            for (auto &sp : spans) {
                                if (!merged.empty() && sp.first <= merged.back().second) {
                                    merged.back().second = std::max(merged.back().second, sp.second);
                                } else {
                                    merged.push_back(sp);
                                }
                            }
                            const char *label = "Gene";  // fallback when the click resolves to no specific exon/intron
                            int segStart = b.start, segEnd = b.end;  // fallback: whole transcript/gene span
                            size_t segIdx = 0;  // the clicked box, or the box left of the clicked intron
                            for (size_t k = 0; k < merged.size(); ++k) {
                                if (merged[k].first <= target && target <= merged[k].second) {
                                    label = "Exon"; segStart = merged[k].first; segEnd = merged[k].second; segIdx = k; break;
                                }
                                if (k + 1 < merged.size() && target > merged[k].second && target < merged[k + 1].first) {
                                    label = "Intron"; segStart = merged[k].second; segEnd = merged[k + 1].first; segIdx = k; break;
                                }
                            }
                            // b.name is the label of the transcript's first child, so name the
                            // clicked exon or intron from the exon lines themselves.
                            // b.parts holds each child's GFF columns then a "\n".
                            auto exonAttrsAt = [&](int pos) -> const std::string* {
                                size_t i = 0;
                                while (i < b.parts.size()) {
                                    size_t j = i;
                                    while (j < b.parts.size() && b.parts[j] != "\n") ++j;
                                    if (j - i >= 9 && b.parts[i + 2] == "exon") {
                                        int exStart = std::atoi(b.parts[i + 3].c_str()) - 1;
                                        int exEnd = std::atoi(b.parts[i + 4].c_str());
                                        if (exStart <= pos && pos <= exEnd) return &b.parts[i + 8];
                                    }
                                    i = j + 1;
                                }
                                return nullptr;
                            };
                            // Value of a GFF3 (key=value) or GTF (key "value") attribute, or "".
                            auto attrValue = [](const std::string *attrs, const std::string &key) -> std::string {
                                if (attrs == nullptr) return "";
                                for (const std::string sep : {"=", " \""}) {
                                    const std::string pat = key + sep;
                                    size_t p = attrs->find(pat);
                                    while (p != std::string::npos && p != 0 && (*attrs)[p - 1] != ';' && (*attrs)[p - 1] != ' ') {
                                        p = attrs->find(pat, p + 1);
                                    }
                                    if (p == std::string::npos) continue;
                                    p += pat.size();
                                    size_t q = attrs->find_first_of(";\"", p);
                                    return attrs->substr(p, q == std::string::npos ? std::string::npos : q - p);
                                }
                                return "";
                            };
                            auto exonId = [&](const std::string *attrs) -> std::string {
                                std::string id = attrValue(attrs, "ID");
                                return id.empty() ? attrValue(attrs, "exon_id") : id;
                            };
                            std::string displayName = b.name;
                            std::string extraRows;
                            if (std::strcmp(label, "Exon") == 0) {
                                std::string id = exonId(exonAttrsAt(target));
                                if (!id.empty()) displayName = id;
                            } else if (std::strcmp(label, "Intron") == 0) {
                                // Name the intron by its transcript and report the exons either
                                // side in transcript order; numbering is left to the caller.
                                const std::string *left = exonAttrsAt(merged[segIdx].second);
                                const std::string *right = exonAttrsAt(merged[segIdx + 1].first);
                                std::string transcript = attrValue(left, "transcript_id");
                                if (transcript.empty()) transcript = attrValue(right, "transcript_id");
                                displayName = transcript.empty() ? b.parent : transcript;
                                if (b.strand == 2) std::swap(left, right);
                                std::string id5 = exonId(left), id3 = exonId(right);
                                if (!id5.empty()) extraRows += "\t5' exon\t" + id5;
                                if (!id3.empty()) extraRows += "\t3' exon\t" + id3;
                            }
                            const char *strand = (b.strand == 1) ? "+" : (b.strand == 2) ? "-" : ".";
                            selectedFeature = std::string(label) + "\tName\t" + (displayName.empty() ? "(unnamed)" : displayName)
                                            + extraRows
                                            + "\tLocation\t" + b.chrom + ":" + Term::intToStringCommas(segStart)
                                            + "-" + Term::intToStringCommas(segEnd)
                                            + "\tStrand\t" + strand
                                            + "\tParent\t" + (b.parent.empty() ? "-" : b.parent);
                            // Highlight the whole feature (gene/transcript/element), not just the
                            // clicked exon or intron. The identity persists across redraws, as
                            // the blocks are rebuilt each frame; drawTracks() sets b.selected.
                            if (prevTrack == trackIdx && prevChrom == b.chrom && prevName == b.name
                                    && prevParent == b.parent && prevStart == b.start && prevEnd == b.end
                                    && prevLine == b.line) {
                                selectedFeature.clear();  // second click on the selected feature
                                deselected = true;
                            } else {
                                selectedFeatureChrom = b.chrom;
                                selectedFeatureName = b.name;
                                selectedFeatureParent = b.parent;
                                selectedFeatureLine = b.line;
                                selectedFeatureStart = b.start;
                                selectedFeatureEnd = b.end;
                                selectedFeatureTrack = trackIdx;
                            }
                        }
                    }
                }
            }
            // Redraw whenever the selection changed, including a click on empty space
            // that cleared it.
            if (hadSelection || !selectedIntronChrom.empty() || !selectedFeatureChrom.empty()) {
                redraw = true;
            }
            if (deselected) {
                return;  // a deselecting click doesn't open another popup
            }
            // Build track popup
            std::string ansiStr = uiOut.str();
            if (!ansiStr.empty()) {
                TrackPopup tp;
                tp.details = std::move(featureDetails);
                tp.ansi  = std::move(ansiStr);
                tp.x     = xW / monitorScale;
                tp.y     = yW / monitorScale;
                tp.uid   = nextPopupUid++;
                tp.isVcf = (targetTrack.kind == HGW::FType::VCF_IDX ||
                             targetTrack.kind == HGW::FType::VCF_NOI ||
                             targetTrack.kind == HGW::FType::BCF_IDX);
                switch (targetTrack.kind) {
                    case HGW::FType::GFF3_IDX: case HGW::FType::GFF3_NOI:
                    case HGW::FType::GTF_IDX:  case HGW::FType::GTF_NOI:
                        tp.format = TrackPopup::DataFormat::Gff; break;
                    case HGW::FType::BED_IDX: case HGW::FType::BED_NOI:
                        tp.format = TrackPopup::DataFormat::Bed; break;
                    case HGW::FType::BIGBED:
                        tp.format = TrackPopup::DataFormat::BigBed;
                        tp.detailsOpen = true;  // the fields are the useful part of a bigBed popup
                        tp.fieldNames = targetTrack.bbFieldNames;
                        tp.fieldDescs = targetTrack.bbFieldDescs;
                        break;
                    case HGW::FType::VCF_IDX: case HGW::FType::VCF_NOI: case HGW::FType::BCF_IDX:
                        tp.format = TrackPopup::DataFormat::Vcf;
                        if (targetTrack.hdr != nullptr) {
                            bcf_hdr_t *hdr = targetTrack.hdr;
                            const int nSamples = bcf_hdr_nsamples(hdr);
                            if (nSamples > 0) tp.sampleNames.assign(hdr->samples, hdr->samples + nSamples);
                            for (int i = 0; i < hdr->nhrec; ++i) {
                                const bcf_hrec_t *rec = hdr->hrec[i];
                                if (rec->type != BCF_HL_INFO && rec->type != BCF_HL_FMT) continue;
                                const int idKey = bcf_hrec_find_key(const_cast<bcf_hrec_t*>(rec), "ID");
                                const int descKey = bcf_hrec_find_key(const_cast<bcf_hrec_t*>(rec), "Description");
                                if (idKey < 0 || descKey < 0 || rec->vals[idKey] == nullptr || rec->vals[descKey] == nullptr) continue;
                                std::string desc = rec->vals[descKey];
                                if (desc.size() >= 2 && desc.front() == '"' && desc.back() == '"') desc = desc.substr(1, desc.size() - 2);
                                tp.fieldNames.push_back(std::string(rec->type == BCF_HL_INFO ? "INFO/" : "FORMAT/") + rec->vals[idKey]);
                                tp.fieldDescs.push_back(std::move(desc));
                            }
                        }
                        break;
                    default: break;
                }
                tp.chrom = regions[tIdx].chrom;
                tp.clickPos = (int)((float)(regions[tIdx].end - regions[tIdx].start) * relX) + regions[tIdx].start;
                tp.regionIdx = tIdx;
                trackPopups.push_back(std::move(tp));
            }
        }
    }

    void GwPlot::selectRegion(int idx) {
        if (collections.empty() || idx < 0) {
            clicked = regions[regionSelection];
            clickedIdx = -1;
        } else {
            clicked = *collections[idx].region;
            clickedIdx = idx;
            regionSelection = collections[idx].regionIdx;
        }
    }

    void GwPlot::handleReadSelection(int idx, float xW, float yW) {
        Segs::ReadCollection &cl = collections[idx];
        // Keep the genomic origin integral: floats lose base precision past 2^24.
        int pos = cl.region->start + (int)(((double)xW - cl.xOffset) / cl.xScaling);
        // Coverage-area click (above the reads): open coverage popup
        if (yW < cl.yOffset && (cl.region->end - cl.region->start < 75000 || !cl.sampledCov.empty())) {
            std::ostringstream uiOut;
            // Capture a machine-readable record for the terminal (depth + per-base counts).
            Term::printCoverage(pos, cl, uiOut, &selectedFeature);
            CovPopup cp;
            cp.ansi     = uiOut.str();
            cp.chromPos = cl.region->chrom + ":" + Term::intToStringCommas(pos);
            cp.x        = xW / monitorScale;
            cp.y        = yW / monitorScale;
            cp.uid      = nextPopupUid++;
            covPopups.push_back(std::move(cp));
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            clickedIdx = -1;
            return;
        }
        selectReadAtPosition(cl, pos, xW, yW);
        xDrag = DRAG_UNSET;
        yDrag = DRAG_UNSET;
        clickedIdx = -1;
    }

    void GwPlot::clearZoomCache() {
        if (zoomCacheActive) {
            for (auto &cl : zoomCacheCollections) {
                cl.clear();
            }
            zoomCacheCollections.clear();
            zoomCacheImage.reset();
            zoomCacheActive = false;
        }
    }

    void GwPlot::zoomToPosition(int pos) {
        if (regions.empty() || regionSelection < 0 || regionSelection >= (int)regions.size()) {
            return;
        }
        int currentSelection = regionSelection;

        // If we already have a cached zoom and the current view still overlaps
        // the zoomed-in window (with a small tolerance), restore the original view.
        int zoomedLen = zoomCacheZoomedEnd - zoomCacheZoomedStart;
        int tol = zoomedLen / 10;
        if (zoomCacheActive &&
            currentSelection == zoomCacheZoomedSelection &&
            regions[currentSelection].chrom == zoomCacheChrom &&
            regions[currentSelection].start <= zoomCacheZoomedEnd + tol &&
            regions[currentSelection].end >= zoomCacheZoomedStart - tol) {

            regions[zoomCacheOriginalSelection].start = zoomCacheOriginalStart;
            regions[zoomCacheOriginalSelection].end = zoomCacheOriginalEnd;
            regionSelection = zoomCacheOriginalSelection;
            fetchRefSeq(regions[zoomCacheOriginalSelection]);

            for (auto &cl : collections) {
                cl.clear();
            }
            collections = std::move(zoomCacheCollections);
            resetCollectionRegionPtrs();

            samMaxY = zoomCacheSamMaxY;
            setScaling();

            if (zoomCacheImage && rasterCanvas) {
                rasterCanvas->drawImage(zoomCacheImage, 0, 0);
                imageCacheQueue.emplace_back(frameId, std::move(zoomCacheImage));
            }

            zoomCacheActive = false;
            processed = true;
            redraw = false;
            return;
        }

        // Not toggling back: discard any stale cache and cache the current view
        // before zooming in.
        clearZoomCache();

        zoomCacheOriginalSelection = currentSelection;
        zoomCacheOriginalStart = regions[currentSelection].start;
        zoomCacheOriginalEnd = regions[currentSelection].end;
        zoomCacheChrom = regions[currentSelection].chrom;
        zoomCacheSamMaxY = samMaxY;
        zoomCacheCollections = std::move(collections);
        if (rasterSurfacePtr != nullptr) {
            zoomCacheImage = rasterSurfacePtr[0]->makeImageSnapshot();
        }
        zoomCacheActive = true;

        int strt = pos - 2500;
        strt = (strt < 0) ? 0 : strt;
        Utils::Region &region = regions[currentSelection];
        region.start = strt;
        region.end = region.start + 5000;
        zoomCacheZoomedStart = region.start;
        zoomCacheZoomedEnd = region.end;
        zoomCacheZoomedSelection = currentSelection;
        fetchRefSeq(region);
        processed = false;
        redraw = true;
    }

    void GwPlot::selectReadAtPosition(Segs::ReadCollection &cl, int pos, float xW, float yW) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        int level = -1;
        int slop = 0;
        // Calculate vertical level based on y-scale mode
        if (!opts.tlen_yscale) {
            if (yW < cl.yOffset) {
                out << std::endl;
                xDrag = DRAG_UNSET;
                yDrag = DRAG_UNSET;
                return;
            }
            level = ((yW - (float)cl.yOffset) / cl.yScaling);
            if (level < 0) {
                out << std::endl;
                xDrag = DRAG_UNSET;
                yDrag = DRAG_UNSET;
                return;
            }
            level = (int)level;
            if (cl.vScroll < 0) {
                level += cl.vScroll + 1;
            }
        } else {
            int max_bound = opts.max_tlen;
            level = (int)((yW - (float)cl.yOffset) / (((cl.readH - gap) * 0.95) / (float)(max_bound)));
            slop = (int)(max_bound * 0.025);
            slop = (slop <= 0) ? 25 : slop;
        }

        // Find the read at the position
        if (cl.readQueue.empty()) {
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            return;
        }
        std::vector<Segs::Align>::iterator bnd;
        bnd = std::lower_bound(cl.readQueue.begin(), cl.readQueue.end(), pos,
                              [&](const Segs::Align &lhs, const int pos) { return (int)lhs.pos <= pos; });
        if (bnd == cl.readQueue.end()) {
            bnd = cl.readQueue.end() - 1;
        }
        redraw = false;
        // Find and toggle the read highlight
        while (true) {
            if (bnd == cl.readQueue.end()) {
                break;
            }
            if (!opts.tlen_yscale) {
                if (bnd->y == level && (int)bnd->cov_start <= pos && pos < (int)bnd->cov_end) {
                    toggleReadHighlight(bnd, cl, pos);
                    break;
                }
            } else {
                if ((bnd->y >= level - slop && bnd->y < level) && (int)bnd->cov_start <= pos && pos < (int)bnd->cov_end) {
                    toggleReadHighlight(bnd, cl, pos);
                    break;
                }
            }
            if (bnd == cl.readQueue.begin()) {
                break;
            }
            --bnd;
        }
    }

    // Toggle read highlight state
    // The insertion in read 'b' nearest reference position 'pos' (within 'tol' bp). Gives its
    // reference position and query start; false if there is none
    static bool insertionNear(const bam1_t *b, int pos, int tol, int &insPos, int &queryStart, int &length) {
        const uint32_t *cigar = bam_get_cigar(b);
        int r = (int) b->core.pos, q = 0, best = tol + 1;
        for (uint32_t k = 0; k < b->core.n_cigar; ++k) {
            const int op = bam_cigar_op(cigar[k]), l = (int) bam_cigar_oplen(cigar[k]);
            if (op == BAM_CINS) {
                const int d = std::abs(r - pos);
                if (d < best) {
                    best = d;
                    insPos = r;
                    queryStart = q;
                    length = l;
                }
            }
            if (bam_cigar_type(op) & 1) q += l;
            if (bam_cigar_type(op) & 2) r += l;
            if (r > pos + tol) break;
        }
        return best <= tol;
    }

    // Every read in 'cl' with an insertion by 'insPos', for the read popup's insertion pile
    static void buildInsertionPile(GwPlot::ReadPopup &rp, const Segs::ReadCollection &cl, const bam1_t *clicked, int insPos,
                                   const sam_hdr_t *hdr) {
        static const char bases[] = "=ACMGRSVTWYHKDBN";
        const int tol = 3;  // aligners place the same insertion a few bases apart in repeats
        ankerl::unordered_dense::map<std::string, size_t> rowOf;  // inserted sequence -> row
        std::string ins;
        for (const auto &a : cl.readQueue) {
            if (a.delegate == nullptr || a.y < -1) continue;
            if (a.pos > insPos || a.reference_end < insPos) continue;
            rp.insPileSpanning += 1;
            int p, qs, len;
            if (!insertionNear(a.delegate, insPos, tol, p, qs, len)) continue;
            const uint8_t *seq = bam_get_seq(a.delegate);
            ins.resize(len);
            for (int i = 0; i < len; ++i) ins[i] = bases[bam_seqi(seq, qs + i)];
            auto it = rowOf.find(ins);
            if (it == rowOf.end()) {
                if (rp.insPile.size() >= 2000) continue;
                it = rowOf.emplace(ins, rp.insPile.size()).first;
                rp.insPile.emplace_back();
                rp.insPile.back().seq = ins;
                rp.insPile.back().qname = bam_get_qname(a.delegate);
            }
            auto &row = rp.insPile[it->second];
            row.reads += 1;
            row.rev += (a.delegate->core.flag & 16) != 0;
            if (a.delegate == clicked) {
                row.clicked = true;
                row.qname = bam_get_qname(a.delegate);
            }
            rp.insPileReads += 1;
        }
        // Most common first, then longest
        std::stable_sort(rp.insPile.begin(), rp.insPile.end(), [](const auto &x, const auto &y) {
            return x.reads != y.reads ? x.reads > y.reads : x.seq.size() > y.seq.size();
        });
        const char *chrom = sam_hdr_tid2name(hdr, clicked->core.tid);
        std::string num = std::to_string(insPos);
        for (int i = (int) num.size() - 3; i > 0; i -= 3) num.insert((size_t) i, ",");
        rp.insPileLocus = std::string(chrom ? chrom : "?") + ":" + num;
        rp.insPilePos = insPos;
    }

    void GwPlot::toggleReadHighlight(std::vector<Segs::Align>::iterator bnd, Segs::ReadCollection &cl, int pos) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        if (bnd == cl.readQueue.end() || bnd->delegate == nullptr) {
            return;
        }
        if (bnd->edge_type & Segs::EDGE_HIGHLIGHT) {
            // Currently highlighted, un-highlight (its split or mate edge stays) and close its popup
            bnd->edge_type &= ~Segs::EDGE_HIGHLIGHT;
            const std::string qname = bam_get_qname(bnd->delegate);
            readPopups.erase(std::remove_if(readPopups.begin(), readPopups.end(),
                                            [&](const ReadPopup &p) { return p.qname == qname; }),
                             readPopups.end());
            target_qname = "";
        } else if (bnd->delegate != nullptr) {
            // Not highlighted, highlight it
            bnd->edge_type |= Segs::EDGE_HIGHLIGHT;
            target_qname = bam_get_qname(bnd->delegate);
            selectedAlignBamIdx = cl.bamIdx;
            Term::printRead(bnd, headers[cl.bamIdx], selectedAlign, cl.region->refSeq,
                           cl.region->start, cl.region->start + cl.region->refSeqLen, opts.low_memory, out,
                           pos, opts.indel_length, opts.parse_mods);
            // Capture for on-screen popup (enable ANSI codes on the stringstream)
            std::ostringstream uiOut;
            uiOut << termcolor::colorize;
            ReadPopup rp;
            Term::printRead(bnd, headers[cl.bamIdx], selectedAlign, cl.region->refSeq,
                           cl.region->start, cl.region->start + cl.region->refSeqLen, opts.low_memory, uiOut,
                           pos, opts.indel_length, opts.parse_mods, &rp.seqInsPositions);
            {
                const char *chrom = sam_hdr_tid2name(headers[cl.bamIdx], bnd->delegate->core.tid);
                rp.chrom = chrom ? chrom : cl.region->chrom;
            }
            rp.ansi = uiOut.str();
            rp.sam  = selectedAlign;
            rp.qname = target_qname;
            rp.x    = (float)(xPos_fb / monitorScale);
            rp.y    = (float)(yPos_fb / monitorScale);
            rp.uid  = nextPopupUid++;
            rp.regionSelection = cl.regionIdx;
            rp.bamIdx = cl.bamIdx;
            {
                // Within a few pixels of the click, an insertion counts as clicked
                const float bpPerPx = cl.xScaling > 0 ? 1.0f / cl.xScaling : 1.0f;
                const int tol = std::max(2, (int)std::ceil(6.0f * monitorScale * bpPerPx));
                int insPos, qs, len;
                bool isNear = insertionNear(bnd->delegate, pos, tol, insPos, qs, len);
                // A click on the label with the length of one is on that one, whatever is under the
                // label: it is drawn to the right of it
                if (fonts.overlayHeight < cl.yScaling) {
                    for (const auto &ins : bnd->any_ins) {
                        const int at = (int)ins.pos, n = (int)ins.length;
                        if (n < opts.indel_length || pos < at) continue;
                        const int digits = std::min((int)std::to_string(n).size(), 10);
                        if ((float)(pos - at) > fonts.textWidths[digits - 1] * bpPerPx) continue;
                        int p, q, l;
                        if (insertionNear(bnd->delegate, at, 0, p, q, l)) { insPos = p; qs = q; len = l; isNear = true; }
                    }
                }
                if (isNear) {
                    buildInsertionPile(rp, cl, bnd->delegate, insPos, headers[cl.bamIdx]);
                }
            }
            readPopups.push_back(std::move(rp));
        }
        redraw = true;
        processed = true;
        for (auto &cl : collections) {
            cl.resetDrawState();
        }
    }

    void GwPlot::handleRegionDragging() {
        if (xDrag == DRAG_UNSET || regions.empty() || windowW <= 0) return;
        if ((!mouseDragged && std::fabs(xDrag) < 5) || std::fabs(yDrag) > std::fabs(xDrag)) return;
        Utils::Region &region = regions[regionSelection];
        // The drag spans the clicked column, so its width sets how far the region moves
        auto w = (float)(clicked.end - clicked.start) * ((float)drawingWidth() / std::fmax(1.0f, regionW(regionSelection)));
        int travel = (int)(w * (xDrag / (windowW * (double)drawingWidth() / fb_width)));
        int start = std::max(0, clicked.start - travel);
        int end = start + (clicked.end - clicked.start);
        int oldStart = region.start;
        // Live alignment dragging may already have applied this exact position.
        if (start != region.start || end != region.end) {
            region.start = start;
            region.end = end;
            fetchRefSeq(region);
            if (region.end - region.start >= opts.low_memory) {
                processed = false;
                redraw = true;
            } else {
                // Reference-track and alignment drags share the buffered pan path.
                updateRegionReads(region.start < oldStart);
            }
        }
        clickedIdx = -1;
    }

    void GwPlot::panRegionBy(int regionIdx, int bases) {
        if (bases == 0 || regionIdx < 0 || regionIdx >= (int)regions.size()) return;
        Utils::Region &region = regions[regionIdx];
        const int span = region.end - region.start;
        const int start = std::max(0, region.start + bases);
        if (start == region.start) return;
        const bool left = start < region.start;
        region.start = start;
        region.end = start + span;
        fetchRefSeq(region);
        if (span >= opts.low_memory || regionIdx != regionSelection) {
            processed = false;
            redraw = true;
        } else {
            updateRegionReads(left);
        }
    }

    void GwPlot::updateRegionReads(bool lt_last) {
        processed = true;
        redraw = true;
        if (visibleBams() == 0) {
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            return;
        }
        for (auto &col : collections) {
            if (col.regionIdx == regionSelection) {
                col.region = &regions[regionSelection];
                col.resetDrawState();
                HGW::appendReadsAndCoverage(col, bams[col.bamIdx], headers[col.bamIdx],
                                           indexes[col.bamIdx], opts, (bool)opts.max_coverage,
                                           lt_last, &samMaxY, filters, pool, regions[regionSelection]);
            }
        }
    }

    // Re-assign read rows after ylim / vertical scroll changes, keeping filters and the loaded reads
    void GwPlot::restackAlignments() {
        redraw = true;
        processed = true;
        imageCacheQueue.clear();
        for (auto & cl : collections) {
            cl.resetDrawState();
            cl.levelsStart.clear();
            cl.levelsEnd.clear();
            cl.linked.clear();
            Utils::SortType srt_option = regions[cl.regionIdx].getSortOption();
            for (auto &itm: cl.readQueue) { itm.y = -1; }
            int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, srt_option);
            samMaxY = (maxY > samMaxY || opts.tlen_yscale) ? maxY : samMaxY;
        }
    }

    void GwPlot::setYlimValue(int value) {
        value = std::max(1, value);
        if (!opts.tlen_yscale) {
            opts.ylim = value;
        } else {
            opts.max_tlen = value;
        }
        samMaxY = value;
        if (!regions.empty()) {
            restackAlignments();
        }
    }

    void GwPlot::handleSingleModeRightClick() {
        if (regions.empty() || variantTracks.empty()) {
            xDrag = DRAG_UNSET;
            yDrag = DRAG_UNSET;
            return;
        }
        currentVarTrack = &variantTracks[variantFileSelection];
        if (currentVarTrack != nullptr && !singleTileIsLive() &&
            (!currentVarTrack->multiRegions.empty() || currentVarTrack->type == HGW::TrackType::IMAGES)) {
            switchToTiledMode();
        }
    }

    void GwPlot::switchToTiledMode() {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        mode = Manager::TILED;
        xDrag = DRAG_UNSET;
        yDrag = DRAG_UNSET;
        redraw = true;
        processed = false;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
        imageCacheQueue.clear();
        if (currentVarTrack->type == HGW::TrackType::IMAGES) {
            currentVarTrack->multiRegions.clear();
        }
        out << std::endl;
    }

    void GwPlot::handleTiledModeRightClick(float xW, float yW) {
        int boxIdx = findBoxIndex(xW, yW);
        if (boxIdx == (int)bboxes.size()) {
            resetDragState();
            return;
        }
        // Update tile selection so the label table dialog syncs to this tile
        if (currentVarTrack->blockStart + boxIdx < (int)currentVarTrack->multiLabels.size()) {
            mouseOverTileIndex = boxIdx;
        }
        if (!bams.empty()) {
            if (currentVarTrack->type != HGW::TrackType::IMAGES) {
                handleMultiRegionSelection(boxIdx);
            } else if (currentVarTrack->blockStart + boxIdx < (int)currentVarTrack->image_glob.size()) {
                handleImageSelection(boxIdx, xW);
            }
        }
    }

    int GwPlot::findBoxIndex(float xW, float yW) {
        int i = 0;
        for (auto &b: bboxes) {
            if (xW > b.xStart && xW < b.xEnd && yW > b.yStart && yW < b.yEnd) {
                break;
            }
            ++i;
        }
        return i;
    }

    void GwPlot::handleMultiRegionSelection(int boxIdx) {
        if (currentVarTrack->blockStart + boxIdx < (int)currentVarTrack->multiRegions.size()) {
            if (currentVarTrack->multiRegions[currentVarTrack->blockStart + boxIdx][0].chrom.empty()) {
                resetDragState();
                return; // check for "" no chrom set
            } else {
                showRegions(currentVarTrack->multiRegions[currentVarTrack->blockStart + boxIdx]);
                switchToSingleMode();
                liveVariantIndex = currentVarTrack->blockStart + boxIdx;
            }
        }
    }

    void GwPlot::handleImageSelection(int boxIdx, float xW) {
        std::vector<Utils::Region> rt;
        bool parsed = Utils::parseFilenameToRegions(
            currentVarTrack->image_glob[currentVarTrack->blockStart + boxIdx],
            rt, fai, opts.pad, opts.split_view_size
        );
        if (parsed) {
            if (rt.size() == 1 && rt[0].end - rt[0].start > 500000) {
                int posX = (int)(((xW - gap) / (float)(drawingWidth() - gap - gap)) *
                            (float)(rt[0].end - rt[0].start)) + rt[0].start;
                rt[0].start = (posX - 10000 > 0) ? posX - 100000 : 1;
                rt[0].end = posX + 100000;
            }
            showRegions(rt);
            switchToSingleMode();
            liveVariantIndex = currentVarTrack->blockStart + boxIdx;
        }
    }

    void GwPlot::switchToSingleMode() {
        redraw = true;
        processed = false;
        fetchRefSeqs();
        mode = Manager::SINGLE;
        for (auto &cl: collections) {
            cl.resetDrawState();
        }
        imageCacheQueue.clear();
        glfwPostEmptyEvent();
    }

    void GwPlot::resetTextCapture() {
        captureText = false;
        processText = false;
        shiftPress = false;
        commandToolTipIndex = -1;
        xDrag = DRAG_UNSET;
        yDrag = DRAG_UNSET;
    }

    void GwPlot::handleTiledModeLeftClick(float xW, float yW) {
        if (captureText) {
            resetTextCapture();
            return;
        }
        if (std::fabs(xDrag) > drawingWidth() / 16.) {
            handleTiledModeScroll();
        }
        else if (std::fabs(xDrag) < 5) {
            handleTiledModeBoxClick(xW, yW);
        }
        resetDragState();
    }


    void GwPlot::handleTiledModeScroll() {
        int nmb = opts.number.x * opts.number.y;
        bool scroll_left = (xDrag > 0);
        if (!scroll_left) {  // Scroll right
            // Some of the next page may be read already, or still waiting to be
            if (currentVarTrack->type != HGW::TrackType::IMAGES) {
                currentVarTrack->iterateToIndex(currentVarTrack->blockStart + nmb + 1);
            }
            const int size = (int)(currentVarTrack->type == HGW::TrackType::IMAGES ? currentVarTrack->image_glob.size()
                                                                                   : currentVarTrack->multiRegions.size());
            if (currentVarTrack->blockStart + nmb >= size) {
                resetDragState();
                return;
            }
            currentVarTrack->blockStart += nmb;
            redraw = true;
        } else {  // Scroll left
            if (currentVarTrack->blockStart == 0) {
                return;
            }
            currentVarTrack->blockStart = std::max(0, currentVarTrack->blockStart - nmb);
            redraw = true;
        }
    }

    void GwPlot::handleTiledModeBoxClick(float xW, float yW) {
        int boxIdx = findBoxIndex(xW, yW);
        if (boxIdx == (int)bboxes.size()) {
            resetDragState();
            return;
        }
        if (currentVarTrack->blockStart + boxIdx < (int)currentVarTrack->multiLabels.size()) {
            currentVarTrack->multiLabels[currentVarTrack->blockStart + boxIdx].next();
            currentVarTrack->multiLabels[currentVarTrack->blockStart + boxIdx].clicked = true;
            currentVarTrack->multiLabels[currentVarTrack->blockStart + boxIdx].savedDate = Utils::dateTime();
            redraw = true;
        }
    }

    void GwPlot::handleSettingsModeClick() {
        bool keep_alive = Menu::navigateMenu(opts, GLFW_KEY_ENTER, GLFW_PRESS,
                                           inputText, &charIndex, &captureText,
                                           &textFromSettings, &processText, reference);
        resetDragState();
        redraw = true;
        if (opts.editing_underway) {
            textFromSettings = true;
        }
        if (!keep_alive) {
            updateSettings();
        }
    }


    void GwPlot::updateCursorGenomePos(float xOffset, float xScaling, float xPos, Utils::Region *region, int bamIdx=0) {
        if (regions.empty() || mode == TILED || !region) {
            return;
        }
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        int pos = ((int) (((double)xPos - (double)xOffset) / (double)xScaling)) + region->start;
        std::string s = Term::intToStringCommas(pos);
        int term_width_remaining = printRegionInfo();
        s = "    " + s;
        if (term_width_remaining < (int)s.size()) {
            return;
        }
        out << s << std::flush;
        if (bamIdx >= 0 && bamIdx < (int)bam_paths.size()) {
            term_width_remaining -= (int)s.size();
            std::string base_filename = "  -  " + bam_paths[bamIdx].substr(bam_paths[bamIdx].find_last_of("/\\") + 1);
            if (term_width_remaining < (int)base_filename.size()) {
                out << std::flush;
                return;
            }
            out << base_filename << std::flush;
            term_width_remaining -= base_filename.size();
            if (bam_paths.size() > 1) {
                std::string bidx = "    bam" + std::to_string(bamIdx);
                if (term_width_remaining < (int)bidx.size()) {
                    return;
                }
                out << termcolor::bold << bidx << termcolor::reset << std::flush;
            }
        }
    }

    void GwPlot::mousePos(double xPos, double yPos) {
        std::ostream& out = (terminalOutput) ? std::cout : outStr;
        GLFWwindow* wind = window;
        int windX = fb_width, windY = fb_height;
        if (wind) windowSize(windX, windY);
        if (yPos < 0 || xPos < 0 || xPos > windX || yPos > windY) {
            return;
        }
        if (lastX == -1) {
            lastX = xPos;
            lastY = yPos;
        }
        int state = replayingInput ? replayLeftState :
                    wind ? glfwGetMouseButton(wind, GLFW_MOUSE_BUTTON_LEFT) :
                           (leftMouseDown ? GLFW_PRESS : GLFW_RELEASE);

        bool lt_last = xPos < lastX;
        lastX = xPos;
        lastY = yPos;

        xPos_fb = xPos;
        yPos_fb = yPos;
        double xPosOri_fb = xOri;
        double yPosOri_fb = yOri;
        if (wind) {
            convertScreenCoordsToFrameBufferCoords(windX, windY, &xPos_fb, &yPos_fb, fb_width, fb_height);
            convertScreenCoordsToFrameBufferCoords(windX, windY, &xPosOri_fb, &yPosOri_fb, fb_width, fb_height);
        }
        xPosRaw_fb = xPos_fb;  // screen pixels: hover lookups below map across expanded-insertion gaps
        xPosIsMapped = false;
        if (plotPickDragging) {  // marking a region: the view stays put under the selection
            plotPickCurX = (float)xPos_fb;
            return;
        }
        // register popup toolbar
        if (captureText && !showUIOverlay && mode != SETTINGS && xPos_fb < (50 + fonts.overlayWidth * 20)) {
            int tip_lb = 0;
            int tip_ub = (int)inputText.size();
            if (!inputText.empty()) {
                TipBounds tip_bounds = getToolTipBounds(inputText);
                tip_lb = tip_bounds.lower;
                tip_ub = tip_bounds.upper;
            }
            float height_f = fonts.overlayHeight * 2;
            float x = 50;
            float w = fb_width - 100;
            if (x > w) {
                return;
            }
            float y = fb_height - (fb_height * 0.025);
            float y2 = fb_height - (height_f * 2.5);
            float yy = (y2 < y) ? y2 : y;
            float padT = fonts.overlayHeight * 0.3;

            for (int idx=0; idx < (int)Help::basicCommands().size(); idx++) {
                if (!inputText.empty() && (idx < tip_lb || idx > tip_ub)) {
                    continue;
                }
                if (yy >= yPos_fb && yy - fonts.overlayHeight <= yPos_fb ) {
                    commandToolTipIndex = idx;
                    break;
                }
                yy -= fonts.overlayHeight + padT;
            }
        }
        else {
            commandToolTipIndex = -1;
        }

        // Translation track hover preview
        const float translationTrackHeight = ctx.translationTrackHeight;
        if (opts.show_translation && mode == Manager::SINGLE &&
            xPos_fb >= 0 && xPos_fb < drawingWidth() &&
            yPos_fb >= refSpace - translationTrackHeight && yPos_fb < refSpace) {
            // Only with no frame picked: picked frames show their own letters
            const Drawing::TranslationLayout L = translationLayout();
            const bool inLaneArea = (yPos_fb >= L.lanesTop() && yPos_fb < L.lanesBottom());
            if (inLaneArea && translationFrames == 0) {
                const int lane = L.laneAt((float)yPos_fb);
                if (translation_hover_frame != lane || !translation_hover_active) {
                    translation_hover_frame = lane;
                    translation_hover_active = true;
                    redraw = true;
                }
            }
        } else if (translation_hover_active) {
            translation_hover_active = false;
            redraw = true;
        }

        // Resizing two regions or two alignment panes
        if (regionDividerDrag >= 0) {
            if (state == GLFW_PRESS) {
                dragRegionDivider(regionDividerDrag, (float)xPos_fb);
            } else {
                regionDividerDrag = -1;
            }
            if (wind) glfwSetCursor(wind, hCursor);
            return;
        }
        if (paneDividerDrag >= 0) {
            if (state == GLFW_PRESS) {
                dragPaneDivider(paneDividerDrag, (float)yPos_fb);
            } else {
                paneDividerDrag = -1;
            }
            if (wind) glfwSetCursor(wind, vCursor);
            return;
        }
        const bool nearDivider = state != GLFW_PRESS && !tabBorderPress &&
                                 regionDividerAt((float)xPos_fb, (float)yPos_fb) >= 0;
        const bool nearPaneDivider = !nearDivider && state != GLFW_PRESS && !tabBorderPress &&
                                     paneDividerAt((float)xPos_fb, (float)yPos_fb) >= 0;

        std::vector<float> trackBoundaries;
        bool nearBoundary = false;
        if (!tracks.empty()) {
            // Must match where drawTracks() starts the panel (drawing.cpp)
            float currentY = tracksTop();
            trackBoundaries.push_back(currentY);
            for (size_t i = 0; i < tracks.size() - 1; ++i) {
                trackBoundaries.push_back(trackBoundaries.back() + tracks[i].px_height);
            }
        }
        // Update cursor if hovering over any boundary
        if (!tracks.empty() && !trackBoundaries.empty() && !tabBorderPress) {
            // With no alignments the panel always fills the view, so its top edge (boundary
            // 0, which sizes the whole panel against the alignments) is not draggable.
            bool first = true;
            for (size_t i = 0; i < trackBoundaries.size(); ++i) {
                if (tracks[i].px_height <= 0) continue;  // hidden
                const bool panelTop = first;
                first = false;
                if (panelTop && visibleBams() == 0) continue;
                if (pageScrollEnabled() && (trackBoundaries[i] < pageViewTop() || trackBoundaries[i] > pageViewBottom())) continue;
                if (std::fabs(yPos_fb - trackBoundaries[i]) < 5 * monitorScale) {
                    if (wind) glfwSetCursor(wind, vCursor);
                    nearBoundary = true;
                    boundaryIndex = panelTop ? 0 : (int)i;
                    break;
                }
            }
            if (!nearBoundary) {
                if (wind) glfwSetCursor(wind, normalCursor);
            }
        }
        if (nearDivider) {
            if (wind) glfwSetCursor(wind, hCursor);
        } else if (nearPaneDivider) {
            if (wind) glfwSetCursor(wind, vCursor);
        } else if (tracks.empty() && state != GLFW_PRESS && wind) {
            glfwSetCursor(wind, normalCursor);
        }

        if (state == GLFW_PRESS) {
            xDrag = xPos - xOri;  // still in window co-ords not frame buffer co-ords
            yDrag = yPos - yOri;
            if (std::abs(xDrag) > 5 || std::abs(yDrag) > 5) {
                captureText = false;
                mouseDragged = true;
            }

            if (mode == Manager::SINGLE) {
                if (regions.empty()) {
                    return;
                }

                if (yPos_fb >= (sliderTop() + (gap*0.5)) && yPosOri_fb >= (sliderTop() + (gap*0.5))) {
                    updateSlider((float) xPos_fb);
                    yDrag = DRAG_UNSET;
                    xDrag = DRAG_UNSET;
                    return;
                }
                if (scaleBarDragging) {
                    return;  // the selection box is an ImGui overlay; the plot beneath is not re-rendered
                }
                if (!tracks.empty()) {
                    if (nearBoundary || tabBorderPress) {
                        if (yPos_fb > fb_height - sliderSpace + (10 * monitorScale)) {
                            return;
                        }
                        tabBorderPress = true;
                        // Inverse of setScaling()'s px_height = availableHeight * height_fraction,
                        // so a drag can persist by writing the source-of-truth height_fraction.
                        float availableHeight = (float)fb_height - refSpace - sliderSpace;
                        if (boundaryIndex == 0) {
                            // The line between the alignments and the tracks: the lowest pane and
                            // the first track trade height, as two panes do across their line
                            dragPanelTop((float)yPos_fb);
                            return;
                        } else {

                            int above = boundaryIndex - 1;  // the track shown above this boundary
                            while (above > 0 && tracks[above].px_height <= 0) --above;
                            double top_px_height = tracks[above].px_height;
                            double bottom_px_height = tracks[boundaryIndex].px_height;
                            double combined_height = top_px_height + bottom_px_height;

                            // Calculate the new position relative to the start of the top track
                            float top_track_start = trackBoundaries[boundaryIndex] - top_px_height;
                            float new_top_height = yPos_fb - top_track_start;
                            float new_bottom_height = combined_height - new_top_height;

                            // Apply minimum height constraints
                            float minHeight = MIN_TRACK_PX * monitorScale;
                            if (new_top_height < minHeight) {
                                new_top_height = minHeight;
                                new_bottom_height = combined_height - minHeight;
                            } else if (new_bottom_height < minHeight) {
                                new_bottom_height = minHeight;
                                new_top_height = combined_height - minHeight;
                            }

                            // Only update if there's an actual change
                            if (std::abs(new_top_height - top_px_height) > 0.5) {
                                tracks[above].px_height = new_top_height;
                                tracks[boundaryIndex].px_height = new_bottom_height;

                                if (availableHeight > 0) {
                                    // Split the pair's combined fraction in the new ratio. The
                                    // other tracks and the total are unchanged, so this holds
                                    // whether or not computeTrackHeights() rescales the panel
                                    // (it does with no BAMs, or when the panel is too tall).
                                    double pairFrac = trackFraction(tracks[above])
                                                    + trackFraction(tracks[boundaryIndex]);
                                    double topShare = new_top_height / combined_height;
                                    tracks[above].height_fraction =
                                        std::fmax(pairFrac * topShare, 0.005);
                                    tracks[boundaryIndex].height_fraction =
                                        std::fmax(pairFrac * (1.0 - topShare), 0.005);
                                    tracksLayoutDirty = true;
                                }

                                // Recalculate total height
                                double consumedHeight = 0;
                                for (auto &trk: tracks) {
                                    consumedHeight += trk.px_height;
                                }
                                totalTabixY = consumedHeight;
                                for (auto & cl: collections) {
                                    cl.resetDrawState();
                                }
                            } else {
                                return;
                            }
                        }
                        redraw = true;
                        imageCache.clear();
                        imageCacheQueue.clear();
                        return;
                    }
                }

                // Save regionSelection before getCollectionIdx overwrites it.
                // Horizontal drags must stay locked to the region where the press
                // originated, even if the cursor has crossed into an adjacent column.
                int dragRegionSelection = regionSelection;
                int idx = getCollectionIdx((float) xPos_fb, (float) yPos_fb);
                int windowW = windX, windowH = windY;
                Utils::Region &region = regions[dragRegionSelection];
                if (std::fabs(xDrag) > std::fabs(yDrag) && region.end - region.start < 75000) {
                    regionSelection = dragRegionSelection;  // restore before updating reads
                    printRegionInfo();
                    auto w = (float) (region.end - region.start) * ((float)drawingWidth() / std::fmax(1.0f, regionW(regionSelection)));
                    int travel = (int) (w * (xDrag / (windowW * (double)drawingWidth() / fb_width)));
                    if (region.start - travel < 1) {
                        return;
                    } else if (clicked.start - travel > 0) {
                        region.start = clicked.start - travel;
                        region.end = clicked.end - travel;
                    } else {
                        return;
                    }
                    if (region.start < 1 || region.end < 1) {
                        return;
                    }

                    fetchRefSeq(region);
                    for (auto &cl : collections) {
                        if (cl.regionIdx == regionSelection) {
                            if (visibleBams() > 0) {
                                cl.resetDrawState();
                                HGW::appendReadsAndCoverage(cl, bams[cl.bamIdx], headers[cl.bamIdx],
                                                            indexes[cl.bamIdx], opts, (bool)opts.max_coverage, !lt_last,
                                                            &samMaxY, filters, pool, region);
                            }
                        }
                    }
                    processed = true;
                    redraw = true;
                    if (wind) glfwPostEmptyEvent();
                    return;
                } else {
                    if (collections.empty()) {
                        redraw = false;
                        return;
                    }
                    if (idx < 0) {
                        return;
                    }
                    Segs::ReadCollection &cl = collections[idx];
                    regionSelection = cl.regionIdx;
                    if (std::fabs(yDrag) > std::fabs(xDrag) && std::fabs(yDrag) > 1) {
                        float travel_y;
                        if (!opts.tlen_yscale) {
                            travel_y = ((yDrag / monitorScale) /  (windowH / (cl.readH / fb_height)) ) * windowH;
                        } else {
                            travel_y = yDrag /
                                       ((float) ((windowH * (1 - opts.tab_track_height)) / (float) std::max(visibleBams(), 1)) /
                                        (float) opts.max_tlen);
                        }
                        if (std::fabs(travel_y) > 1) {
                            if (opts.tlen_yscale) {
                                opts.max_tlen -= (int)travel_y;
                                opts.ylim -= (int)travel_y;
                            } else {
                                const int nextScroll = std::max(0, cl.vScroll - (int)travel_y);
                                if (nextScroll == cl.vScroll) {
                                    // At the top limit, preserve the buffered row
                                    // layout and consume motion for immediate reversal.
                                    yOri = yPos;
                                    mouseDragged = true;
                                    return;
                                }
                                cl.vScroll = nextScroll;
                            }

                            cl.levelsStart.clear();
                            cl.levelsEnd.clear();
                            cl.linked.clear();
                            Utils::SortType srt_option = regions[cl.regionIdx].getSortOption();
                            for (auto &itm: cl.readQueue) { itm.y = -1; }
                            int maxY = Segs::findY(cl, cl.readQueue, opts.link_op, opts, false, srt_option);
                            samMaxY = (maxY > samMaxY || opts.tlen_yscale) ? maxY : samMaxY;
                            yOri = yPos;
                            mouseDragged = true;
                        }
                    }
                    processed = true;
                    redraw = false;
                    if (wind) glfwPostEmptyEvent();
                    return;
                }
            }
        } else {
            if (mode == Manager::SINGLE) {
                tabBorderPress = false;
                boundaryIndex = 0;
                if (regions.empty()) {
                    return;
                }
                if (!insGaps.empty()) {  // hovering: the reads and tracks under the pointer, across gaps
                    xPos_fb = xPosMapped_fb = gapScreenToLinear((float)xPos_fb, (float)yPos_fb);
                    xPosIsMapped = true;
                }
                int rs = getCollectionIdx((float)xPos_fb, (float)yPos_fb);
	            if (rs <= TRACK) {  // print track info
                    if (tracks.empty()) {
                        return;
                    }
		            int tIdx = regionAt((float)xPos_fb);
		            if (tIdx < (int)regions.size()) {
			            const float rgS = regionW(tIdx);
			            float relX = (float)xPos_fb - gap - regionLeft(tIdx);
			            relX /= (rgS - gap - gap);
						if (relX < 0 || relX > 1) {
							return;
						}
                        int targetIndex = (rs * -1) -3;
                        if (targetIndex >= (int)tracks.size()) {
                            return;
                        }
                        HGW::GwTrack &targetTrack = tracks[targetIndex];

                        if (targetIndex < 0 || tIdx >= (int)regions.size() || targetIndex >= (int)regions[tIdx].featureLevels.size()) {
                            return;
                        }
                        int featureLevel = trackLevelAt(targetIndex, tIdx, (float)yPos_fb);
			            Term::printTrack(relX, targetTrack, &regions[tIdx], true, featureLevel, targetIndex, target_qname, &target_pos, out);
		            }
                    return;
	            }
                if (rs == REFERENCE_TRACK) { // print reference info
                    if (regionSelection >= (int)regions.size()) {
                        return;
                    }
                    float xScaling = (float)((regionW(regionSelection) - gap - gap) / ((double)(regions[regionSelection].end -regions[regionSelection].start)));
                    float xOffset = regionLeft(regionSelection) + gap;
                    if (collections.empty()) {
                        Term::updateRefGenomeSeq(&regions[regionSelection], (float) xPos_fb, xOffset, xScaling, out);
                    } else {
                        for (auto &cl: collections) {
                            float min_x = cl.xOffset;
                            float max_x = cl.xScaling * ((float) (cl.region->end - cl.region->start)) + min_x;
                            if (xPos_fb > min_x && xPos_fb < max_x) {
                                Term::updateRefGenomeSeq(cl.region, (float) xPos_fb, cl.xOffset, cl.xScaling, out);
                                break;
                            }
                        }
                    }
                    return;
                }
                if (collections.empty() || rs < 0) {
                    redraw = false;
                    return;
                }
                assert (rs < collections.size());
                Segs::ReadCollection &cl = collections[rs];
                assert (!cl.levelsStart.empty());
                assert (cl.region != nullptr);
                regionSelection = cl.regionIdx;
	            int pos = (int) ((((double)xPos_fb - (double)cl.xOffset) / (double)cl.xScaling) + (double)cl.region->start);
                float f_level = ((yPos_fb - (float) cl.yOffset) / (cl.readH / (float)(cl.levelsStart.size() - cl.vScroll )));
	            int level = (f_level < 0) ? -1 : (int)(f_level);
	            if (level < 0 && cl.region->end - cl.region->start < 75000) {
		            Term::clearLine(out);
		            Term::printCoverage(pos, cl, out);
		            return;
	            }
                updateCursorGenomePos(cl.xOffset, cl.xScaling, (float)xPos_fb, cl.region, cl.bamIdx);
            } else if (mode == TILED) {
                assert (variantFileSelection < variantTracks.size());
                assert (currentVarTrack != nullptr);
                currentVarTrack = &variantTracks[variantFileSelection];
                int i = 0;
                for (auto &b: bboxes) {
                    if (xPos_fb > b.xStart && xPos_fb < b.xEnd && yPos_fb > b.yStart && yPos_fb < b.yEnd) {
                        break;
                    }
                    ++i;
                }
                if (i == (int)bboxes.size()) {
                    return;
                }
                if (currentVarTrack->blockStart + i < (int)currentVarTrack->multiRegions.size()) {
                    if (i != mouseOverTileIndex) {
                        mouseOverTileIndex = i;
                    }
                    Utils::Label *label = &currentVarTrack->multiLabels[currentVarTrack->blockStart + i];
                    label->mouseOver = true;
                    Term::printVariantFileInfo(label, mouseOverTileIndex + currentVarTrack->blockStart, out);
                } else if (currentVarTrack->blockStart + i < (int)currentVarTrack->image_glob.size()) {
                    if (i != mouseOverTileIndex) {
                        mouseOverTileIndex = i;
                    }
                    Utils::Label *label = &currentVarTrack->multiLabels[currentVarTrack->blockStart + i];
                    label->mouseOver = true;
                    Term::printVariantFileInfo(label, mouseOverTileIndex + currentVarTrack->blockStart, out);
                }
            } else if (mode == SETTINGS) {
                Menu::menuMousePos(opts, fonts, (float)xPos_fb, (float)yPos_fb, (float)fb_height, (float)fb_width, monitorScale, &redraw);
            }
        }
    }


    void GwPlot::scrollGesture(double xoffset, double yoffset) {
        // Shift + wheel scrolls the page (macOS turns shift + wheel into a sideways scroll)
        if (shiftPress && pageScrollEnabled() && pageExtra > 0) {
            const double d = std::fabs(yoffset) >= std::fabs(xoffset) ? yoffset : xoffset;
            if (std::fabs(d) > 0.01) scrollPage((float)-d * fonts.overlayHeight * 3.0f);
            return;
        }
        // Over a track whose rows scroll, the wheel scrolls them (ctrl + wheel still zooms)
        if (mode == Manager::SINGLE && !ctrlPress && std::fabs(yoffset) > std::fabs(xoffset) &&
                ImGui::GetCurrentContext() != nullptr) {
            const ImVec2 m = ImGui::GetIO().MousePos;
            const float s = std::max(1.0f, monitorScale);
            const float y = m.y * s;
            for (int i = 0; i < (int)tracks.size(); ++i) {
                if (trackScrollRange(i) <= 0) continue;
                const float top = trackTopOf(i);
                if (y < top || y >= top + tracks[i].px_height - tracks[i].genotypePx || m.x * s >= drawingWidth()) continue;
                scrollTrackRows(i, (float)-yoffset * fonts.overlayHeight * 2.0f);
                return;
            }
        }
        // mouse_wheel = scroll: the wheel scrolls the reads of the pane under the pointer, and the
        // page once those can go no further or away from the panes; ctrl + wheel zooms
        if (mode == Manager::SINGLE && opts.wheel_scrolls && !ctrlPress && std::fabs(yoffset) > std::fabs(xoffset)) {
            wheelScroll(yoffset);
            return;
        }
        if (mode == Manager::SINGLE) {
            if (std::fabs(yoffset) > std::fabs(xoffset) && 0.1 < std::fabs(yoffset)) {
                if (yoffset < 0) {
                    keyPress(opts.zoom_out, 0, GLFW_PRESS, 0);
                } else {
                    keyPress(opts.zoom_in, 0, GLFW_PRESS, 0);
                }
            } else if (std::fabs(xoffset) > std::fabs(yoffset) && 0.1 < std::fabs(xoffset)) {
                if (xoffset < 0) {
                    keyPress(opts.scroll_left, 0, GLFW_PRESS, 0);
                } else {
                    keyPress(opts.scroll_right, 0, GLFW_PRESS, 0);
                }
            }
        } else if (std::fabs(yoffset) > std::fabs(xoffset) && 0.1 < std::fabs(yoffset)) {
            if (yoffset < 0) {
                keyPress(opts.scroll_right, 0, GLFW_PRESS, 0);
            } else {
                keyPress(opts.scroll_left, 0, GLFW_PRESS, 0);
            }
        }
    }

    bool GwPlot::plotPickAt(float x, float y) const {
        // Anywhere over the plot: the scale bar and reference rows, the alignments and the tracks
        return x >= 0 && x < drawingWidth() && y > topMenuSpace && y < (float)fb_height - sliderSpace;
    }

    int GwPlot::basePosAt(int regionIdx, float x) const {
        if (regionIdx < 0 || regionIdx >= (int)regions.size()) return 0;
        const Utils::Region &rgn = regions[regionIdx];
        // As the reads are laid out: a gap either side of the column
        const float left = regionLeft(regionIdx) + gap;
        const float width = std::fmax(1.0f, regionW(regionIdx) - gap - gap);
        const double bp = rgn.start + (double)(x - left) / width * (double)(rgn.end - rgn.start);
        return (int)std::clamp(bp, (double)rgn.start, (double)rgn.end);
    }

    void GwPlot::finishPlotPick(float x) {
        const PlotPick kind = plotPick;
        plotPickDragging = false;
        plotPick = PlotPick::NONE;  // one pick per arming
        if (plotPickRegion < 0 || plotPickRegion >= (int)regions.size()) return;
        const Utils::Region &rgn = regions[plotPickRegion];
        // Kept to the column the pick started in
        const float left = regionLeft(plotPickRegion), right = left + regionW(plotPickRegion);
        x = std::clamp(x, left, right);
        std::string cmd;
        if (kind == PlotPick::MARKER) {
            cmd = "marker " + rgn.chrom + ":" + std::to_string(std::max(1, basePosAt(plotPickRegion, x)));
        } else if (kind == PlotPick::ROI) {
            int a = basePosAt(plotPickRegion, std::fmin(plotPickStartX, x));
            int b = basePosAt(plotPickRegion, std::fmax(plotPickStartX, x));
            if (std::fabs(x - plotPickStartX) < 3 * std::max(1.0f, monitorScale) || b <= a) return;  // a click: nothing marked
            cmd = "roi " + rgn.chrom + ":" + std::to_string(std::max(1, a)) + "-" + std::to_string(b);
            std::string name = plotPickName;
            Utils::trim(name);
            if (!name.empty()) cmd += " " + name;
            if (plotPickColour != 0) {
                char hex[16];
                std::snprintf(hex, sizeof(hex), " #%06X%02X", (unsigned)(plotPickColour & 0xFFFFFF), (unsigned)(plotPickColour >> 24));
                cmd += hex;
            }
        }
        if (cmd.empty()) return;
        if (remoteCommand) {
            remoteCommand(cmd);
        } else {
            Notices::Held held;
            std::ostringstream captured;
            Commands::run_command_map(this, cmd, captured);
            (terminalOutput ? std::cout : outStr) << captured.str();
            showCommandOutput(captured.str(), held);
        }
        redraw = true;
    }

    void GwPlot::wheelScroll(double yoffset) {
        if (ImGui::GetCurrentContext() != nullptr && visibleBams() > 0 && opts.alignments && !opts.tlen_yscale) {
            const ImVec2 m = ImGui::GetIO().MousePos;
            const float s = std::max(1.0f, monitorScale);
            const float x = m.x * s, y = m.y * s;
            const int idx = x < drawingWidth() ? getCollectionIdx(x, y) : NO_REGIONS;
            if (idx >= 0 && idx < (int)collections.size() && collections[idx].readH > 0) {
                // Three rows a notch; a trackpad's small steps add up until they make a row
                wheelRows += -yoffset * 3.0;
                const int step = (int)wheelRows;
                if (step == 0) return;
                wheelRows -= step;
                auto &cl = collections[idx];
                // No further than the deepest pile, give or take, leaving the last rows in view
                const int rows = std::max(cl.rowLimit(opts.ylim), 1);
                const int deepest = cl.maxCoverage > 0 ? cl.maxCoverage + 4 : (int)cl.readQueue.size();
                const int limit = std::max(cl.vScroll, std::max(0, deepest - rows / 2));
                const int next = std::clamp(cl.vScroll + step, 0, limit);
                if (next != cl.vScroll) {
                    setCollectionVScroll((size_t)idx, next);
                    return;
                }
                wheelRows = 0;  // at the top or foot of the reads: the page takes it
            }
        }
        if (pageScrollEnabled() && pageExtra > 0 && std::fabs(yoffset) > 0.01) {
            scrollPage((float)-yoffset * fonts.overlayHeight * 3.0f);
        }
    }

    void GwPlot::windowResize(int x, int y) {
        resizeTriggered = true;
        resizeTimer = std::chrono::high_resolution_clock::now();
#ifndef __EMSCRIPTEN__
        // In the WASM build the main loop (startUIwasm) re-reads the framebuffer
        // size and rebuilds the Skia surface each time resizeTriggered is set.
        // GL calls here would access GLctx outside the main loop and crash.
        glfwGetFramebufferSize(window, &fb_width, &fb_height);
        bboxes = tileBoundingBoxes();
        if (Themes::isLightTheme(opts.theme_str)) {
            glClearColor(1.0f, 1.0f, 1.0f, 1.0f);
        } else {
            glClearColor(0.f, 0.f, 0.f, 1.0f);
        }
        glClear(GL_COLOR_BUFFER_BIT);
#endif
    }
}
