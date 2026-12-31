// Shares the files open in GW with web browsers. A small web server hands out the web version of
// GW and byte ranges of the ticked files; each viewer's browser does the reading and drawing.
#pragma once

#include <ostream>
#include <string>
#include <vector>

#include "export_definitions.h"

namespace Manager { class GwPlot; }

namespace Share {

    constexpr int DEFAULT_PORT = 8080;

    struct File {
        enum Kind { Genome, Bam, Track, Variants };
        Kind kind;
        std::string path;
        std::string name;     // shown in the window
        std::string problem;  // why a browser cannot open it; empty when it can
        bool remote;          // on the web already: viewers read it from there
    };

    // The files open in GW, the reference first
    std::vector<File> openFiles(const Manager::GwPlot& plot);

    // False when this GW was built without the web version inside it
    bool available();

    // False when this GW was built without OpenSSL 3
    bool canEncrypt();
    // Whether network links are encrypted unless told otherwise: not with GW_NO_ENCRYPTION=1 in the environment
    bool encryptByDefault();

    // What people see the first time they open an encrypted link, and what to do
    constexpr const char* ENCRYPTED_NOTE = "The first time, each browser warns that it cannot check who runs the link. "
                                           "Choose Advanced or Show Details, then continue";

    // Starts sharing the files that can be shared. port 0 is the first free one from DEFAULT_PORT.
    // network: other computers can connect, otherwise only this one. encrypt: for the network only. Besides
    // hiding the data from others on it, Safari runs GW many times slower on a page that is not encrypted
    bool start(Manager::GwPlot& plot, bool network, bool encrypt, int port, std::string& error);
    void stop();
    bool running();

    std::string link();
    int port();
    bool onNetwork();
    bool encrypted();
    int viewers();  // browsers with the link open now

    // Files opened while sharing are not shared until ticked
    bool isShared(const std::string& path);
    void setShared(const std::string& path, bool on);

    // Keeps the files and view that new viewers open in step with GW. Does nothing when not sharing
    void update(const Manager::GwPlot& plot);

    // 'gw --serve-network' and 'gw --serve-local': shares until interrupted, without a window
    int serve(Manager::GwPlot& plot, bool network, int port);
}
