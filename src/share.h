// Shares the files open in GW with web browsers. A small web server hands out the web version of
// GW and byte ranges of the ticked files; each viewer's browser does the reading and drawing.
#pragma once

#include <cstdint>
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
                                           "In the browser, choose Advanced or Show Details, then continue";

    // A certificate to encrypt links with instead of the one GW makes, from [sharing] in .gw.ini: 'certificate' and
    // 'certificate_key', PEM files. The key can be in the same file, and is then left out
    struct Certificate {
        std::string file, key;
        std::string name;        // of this computer, which the link then starts with
        std::string until;       // its last day
        std::string problem;     // why it can not be used
        bool vouched{false};     // by someone else, rather than signed by itself
        bool chain{false};       // the file also has the certificates of who vouches for it
    };
    Certificate certificate(const Manager::GwPlot& plot);  // reads the files. All is empty when none is set
    void setCertificate(Manager::GwPlot& plot, const std::string& file, const std::string& key);

    // Starts sharing the files that can be shared. port 0 is the first free one from DEFAULT_PORT.
    // network: other computers can connect, otherwise only this one. encrypt: for the network only. Besides
    // hiding the data from others on it, Safari runs GW many times slower on a page that is not encrypted
    bool start(Manager::GwPlot& plot, bool network, bool encrypt, int port, std::string& error);
    // Changes who can connect, or the certificate, while sharing. The secret part of the link, the ticked files and
    // following stay as they are. When it can not, sharing goes on as before
    bool change(Manager::GwPlot& plot, bool network, bool encrypt, std::string& error);
    // Nobody can connect after this. wait: also until every connection has ended, for when GW closes. That can take
    // some seconds if one hangs
    void stop(bool wait = false);
    bool running();

    std::string link();
    int port();
    bool onNetwork();
    bool encrypted();
    // People must enter this before they can see anything. Empty for none. Kept until GW closes and never saved;
    // the first is GW_SHARE_PASSWORD in the environment. Changing it while sharing asks everyone again
    void setPassword(const std::string& password);
    const std::string& password();
    bool browsersWarn();  // the link is encrypted with a certificate that no authority vouches for
    int viewers();  // browsers with the link open now

    // Files opened while sharing are not shared until ticked
    bool isShared(const std::string& path);
    void setShared(const std::string& path, bool on);

    // Following: people with the link see pictures of this window instead of running a GW each, which takes
    // far less from the network. One picture is made however many follow. Off until asked for
    bool following();
    void setFollowing(bool on);
    int followers();  // people looking at the pictures now

    // Whether to send the window now: a few times a second while it changes, and once more when that stops.
    // changed: the window shows something new. now: in seconds. wake: when to ask again, or 0
    enum class Picture { None, Changing, Final };
    Picture pictureDue(bool changed, double now, double& wake);
    bool followed();  // someone is looking now
    // Where the pointer is, each from 0 to 1 across and down the window. Outside that when it is elsewhere
    void sendPointer(float x, float y);
    // rgba: the window's pixels from the bottom row up, as OpenGL gives them
    void sendPicture(std::vector<uint32_t> rgba, int width, int height, Picture kind, const Manager::GwPlot& plot);

    // Keeps the files and view that new viewers open in step with GW. Does nothing when not sharing
    void update(const Manager::GwPlot& plot);

    // 'gw --serve-network' and 'gw --serve-local': shares until interrupted, without a window
    int serve(Manager::GwPlot& plot, bool network, int port);
}
