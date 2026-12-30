//
// See notices.h
//
#include "notices.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <filesystem>
#include <sstream>

#include <GLFW/glfw3.h>

namespace Notices {

    static thread_local Held* holding = nullptr;
    static std::atomic<Queue*> windowQueue{nullptr};

    void Queue::push(Notice notice, double quiet) {
        if (notice.text.empty()) return;
        if (holding) {
            holding->notices.push_back(std::move(notice));
            return;
        }
        {
            std::lock_guard<std::mutex> guard(lock);
            const auto now = std::chrono::steady_clock::now();
            if (last.size() > 200) last.clear();
            const auto before = last.find(notice.text);
            const bool repeated = before != last.end() && std::chrono::duration<double>(now - before->second).count() < quiet;
            last[notice.text] = now;
            if (repeated) return;
            notice.id = ++nextId;
            notice.shownAt = -1;
            arrived.push_back(std::move(notice));
            if (arrived.size() > MOST) arrived.erase(arrived.begin());
        }
        if (windowQueue.load() == this) glfwPostEmptyEvent();  // the window may be waiting for input
    }

    std::vector<Notice>& Queue::collect(double now) {
        std::vector<Notice> incoming;
        {
            std::lock_guard<std::mutex> guard(lock);
            incoming.swap(arrived);
        }
        for (auto& n : incoming) {
            showing.erase(std::remove_if(showing.begin(), showing.end(), [&](const Notice& s) { return s.text == n.text; }), showing.end());
            n.shownAt = now;
            showing.push_back(std::move(n));
            if (showing.size() > MOST) showing.erase(showing.begin());
        }
        return showing;
    }

    Held::Held() : outer(holding) { holding = this; }
    Held::~Held() { stop(); }

    void Held::stop() {
        if (active) holding = outer;
        active = false;
    }

    std::string Held::text(const std::string& output) const {
        std::string all;
        for (const auto& n : notices) {
            // The first letter may be a capital here and not there
            if (!output.empty() && output.find(n.text.substr(1)) != std::string::npos) continue;
            if (!all.empty()) all += "\n";
            all += n.text;
        }
        return all;
    }

    void Held::show(Queue& queue) {
        stop();
        for (auto& n : notices) queue.push(std::move(n));
        notices.clear();
    }

    void report(const std::string& text, const std::string& path) {
        if (Queue* queue = windowQueue.load()) queue->push({text, path}, 60);
    }

    void setWindow(Queue* queue) { windowQueue = queue; }

    static std::string plain(const std::string& s) {  // without colours
        std::string out;
        for (size_t i = 0; i < s.size(); ++i) {
            if (s[i] == '\033') {
                while (i < s.size() && s[i] != 'm') ++i;
            } else if (s[i] != '\r') {
                out += s[i];
            }
        }
        return out;
    }

    std::string errorsIn(const std::string& output) {
        std::istringstream in(plain(output));
        std::string line, all;
        while (std::getline(in, line)) {
            if (line.rfind("Error:", 0) != 0) continue;
            line.erase(0, 6);
            line.erase(0, line.find_first_not_of(' '));
            if (line.empty()) continue;
            line[0] = (char)std::toupper((unsigned char)line[0]);
            if (!all.empty()) all += "\n";
            all += line;
        }
        return all;
    }

    std::string shortText(const Notice& notice) {
        std::string text = notice.text;
        const std::string& path = notice.path;
        const std::string name = path.substr(path.find_last_of("/\\") + 1);
        if (name.empty() || name == path) return text;
        for (size_t at = text.find(path); at != std::string::npos; at = text.find(path, at + name.size())) {
            text.replace(at, path.size(), name);
        }
        return text;
    }

}
