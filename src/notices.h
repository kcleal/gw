//
// Short messages for someone looking at the window: what went wrong and, where there is one, a
// button that puts it right. They are drawn by imgui_notices.cpp, and fade or go when clicked. The
// terminal still gets every error as before: this is for those who never see it.
//
// GwPlot::notify() is the usual way to show one. Code with no GwPlot uses report().
//
#pragma once

#include <chrono>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "export_definitions.h"

namespace Notices {

    struct Notice {
        std::string text;
        std::string path;             // the file it is about, if any: 'text' has it in full, the window only its name
        std::string button, command;  // the command the button runs; both empty for no button
        int id{0};
        double shownAt{-1};           // ImGui time, set when it is first drawn
    };

    class EXPORT Queue {
    public:
        // From any thread. A text that keeps arriving, less than 'quiet' seconds after the last time,
        // is shown only once
        void push(Notice notice, double quiet = 1);

        // The window's thread only: what to draw now, oldest first
        std::vector<Notice>& collect(double now);
        std::vector<Notice> showing;

        static constexpr size_t MOST = 3;  // the oldest makes way for a new one

    private:
        std::mutex lock;
        std::vector<Notice> arrived;
        std::unordered_map<std::string, std::chrono::steady_clock::time_point> last;
        int nextId{0};
    };

    // While one of these is alive, notices from this thread are kept here and not shown. For callers
    // that show errors themselves, such as a dialog
    class EXPORT Held {
    public:
        Held();
        ~Held();
        Held(const Held&) = delete;
        Held& operator=(const Held&) = delete;
        std::vector<Notice> notices;
        // One per line, without those that 'output' already says
        std::string text(const std::string& output = "") const;
        void show(Queue& queue);  // let them through after all
    private:
        Held* outer;
        bool active{true};
        void stop();
    };

    // For code that reads data, on any thread, and has no GwPlot. Does nothing without a window. These
    // come from every redraw of a view that can not be read, so each is quiet for a minute
    EXPORT void report(const std::string& text, const std::string& path = "");
    EXPORT void setWindow(Queue* queue);  // where report() goes

    // The errors in the output of a command, as sentences; empty when it worked
    EXPORT std::string errorsIn(const std::string& output);
    EXPORT std::string shortText(const Notice& notice);  // as the window shows it

}
