// A link that opens the current view in the online GW, for files that are already on the web.
// Files on this computer cannot be in it (see share.h for those), nor anything that would give away
// a password or key.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "export_definitions.h"

namespace Manager { class GwPlot; }

namespace WebLink {

    constexpr const char* APP = "https://kcleal.github.io/gw/app/";

    struct Link {
        std::string url;  // empty when nothing open can be put in a link
        std::vector<std::pair<std::string, std::string>> leftOut;  // name of a file, and why
        std::vector<std::string> notes;  // what may not work, or differs from this view
        bool localFiles{false};  // some were left out because they are on this computer
        std::vector<std::string> params;  // name=value before encoding, in order
    };

    EXPORT Link make(Manager::GwPlot& plot);

    // Why the online GW could not be given this address; empty when it can
    enum class Problem { None, Local, NotHttps, Secret, Private };
    EXPORT Problem problemWith(const std::string& address);
    std::string reason(Problem problem);
}
