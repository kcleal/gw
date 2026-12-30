//
// The text size set in the desktop's or browser's preferences. See system_font.h.
//
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

#include "system_font.h"

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif
#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#endif

namespace Themes {

#if defined(__linux__) && !defined(__EMSCRIPTEN__)
    namespace {
        std::string outputOf(const char* command) {
            std::string out;
            FILE* p = popen(command, "r");
            if (!p) return out;
            char buf[256];
            while (fgets(buf, sizeof(buf), p)) out += buf;
            pclose(p);
            return out;
        }

        // The value of key in an ini-style file, "" when it is not there
        std::string valueIn(const std::string& path, const std::string& key) {
            std::ifstream in(path);
            std::string line;
            while (std::getline(in, line)) {
                const size_t eq = line.find('=');
                if (eq == std::string::npos) continue;
                std::string k = line.substr(0, eq);
                while (!k.empty() && k.back() == ' ') k.pop_back();
                if (k == key) return line.substr(eq + 1);
            }
            return "";
        }

        // "Cantarell Bold 11" (quoted or not) ends in the size in points
        double lastNumber(std::string s) {
            while (!s.empty() && !std::isdigit((unsigned char)s.back())) s.pop_back();
            size_t from = s.size();
            while (from > 0 && (std::isdigit((unsigned char)s[from - 1]) || s[from - 1] == '.')) --from;
            return std::atof(s.c_str() + from);
        }
    }
#endif

    float systemTextRatio(bool scaleHasText) {
        double ratio = 1;
#if defined(__EMSCRIPTEN__)
        // The browser's own font size setting, which 'medium' text follows; 16 px unless changed
        ratio = EM_ASM_DOUBLE({
            try {
                var s = document.createElement('span');
                s.style.cssText = 'position:absolute;visibility:hidden;font-size:medium';
                document.body.appendChild(s);
                var px = parseFloat(getComputedStyle(s).fontSize);
                s.remove();
                return px > 0 ? px / 16 : 1;
            } catch (e) { return 1; }
        });
#elif defined(_WIN32) || defined(_WIN64)
        // Settings > Accessibility > Text size, in percent. Display scaling is reported apart from it
        DWORD percent = 100, bytes = sizeof(percent);
        if (RegGetValueA(HKEY_CURRENT_USER, "Software\\Microsoft\\Accessibility", "TextScaleFactor",
                         RRF_RT_REG_DWORD, nullptr, &percent, &bytes) == ERROR_SUCCESS) ratio = percent / 100.0;
#elif defined(__linux__)
        const char* env = std::getenv("XDG_CURRENT_DESKTOP");
        const std::string desktop = env ? env : "";
        auto runs = [&](const char* name) { return desktop.find(name) != std::string::npos; };
        const char* xdg = std::getenv("XDG_CONFIG_HOME");
        const char* home = std::getenv("HOME");
        const std::string config = xdg && *xdg ? xdg : std::string(home ? home : "") + "/.config";
        double points = 0, usual = 10;
        if (runs("GNOME") || runs("Unity") || runs("Budgie") || runs("Pantheon")) {
            usual = 11;
            points = lastNumber(outputOf("gsettings get org.gnome.desktop.interface font-name 2>/dev/null"));
            if (!scaleHasText) {
                const double f = std::atof(outputOf("gsettings get org.gnome.desktop.interface text-scaling-factor 2>/dev/null").c_str());
                if (f > 0) ratio = f;
            }
        } else if (runs("KDE")) {
            const std::string font = valueIn(config + "/kdeglobals", "font");  // "Noto Sans,10,-1,5,..."
            const size_t comma = font.find(',');
            if (comma != std::string::npos) points = std::atof(font.c_str() + comma + 1);
        } else {
            points = lastNumber(valueIn(config + "/gtk-3.0/settings.ini", "gtk-font-name"));
        }
        if (points > 0) ratio *= points / usual;
#endif
        // macOS has no text size setting that applies to every program
        (void)scaleHasText;
        if (!std::isfinite(ratio) || ratio <= 0) ratio = 1;
        return (float)std::clamp(ratio, 0.7, 2.5);
    }
}
