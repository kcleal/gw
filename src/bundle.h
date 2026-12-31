// A bundle: one file (.gw.zip) with the view that is open and the part of each file it shows, to send to someone
// who opens it in GW or drops it on the web version.
//
// It is an ordinary zip. session.ini is a GW session whose files are the ones in the zip: standard BAM, VCF,
// BED... files cut down to the places in view and some way around them, which other programs can read too.
// The reference keeps the coordinates of the genome, with N for everything that was left out.
#pragma once

#include <atomic>
#include <functional>
#include <future>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "export_definitions.h"

namespace Manager { class GwPlot; }

namespace Bundle {

    constexpr int DEFAULT_PAD = 1000;

    struct Options {
        int pad{DEFAULT_PAD};        // bases to add on each side of what is in view
        bool allVariants{false};     // every variant of the open variant files, rather than the view
        bool mates{true};            // also the mates and split parts of these reads, wherever they are
        std::set<std::string> leave;  // paths of open files to leave out
    };

    using Places = std::map<std::string, std::vector<std::pair<long, long>>>;  // chromosome -> starts and ends

    struct Source;
    // What is needed to write a bundle, taken from the plot so that another thread can do the work
    struct Job {
        Job();
        ~Job();
        std::string error;  // why there can be no bundle; the rest is then empty
        Options options;
        Places places;
        long bases{0};
        std::string reference, target;
        std::vector<Source> sources;
        std::map<std::string, std::map<std::string, std::string>> session;
        std::string labels;
        std::string variantChrom, variantId;  // the variant that is open
        long variantPos{-1};
        int threads{1};
    };

    struct Result {
        std::string error;
        long long bytes{0};
        long reads{0};
        std::vector<std::string> notes;  // what is missing or differs
    };

    // The work done, 0 to 1. Return false to stop
    using Progress = std::function<bool(float)>;

    // The name is made to end in .gw.zip
    EXPORT std::shared_ptr<Job> prepare(Manager::GwPlot& plot, const std::string& target, const Options& options);
    EXPORT Result write(const Job& job, const Progress& progress = [](float) { return true; });

    // Writes one bundle at a time while GW carries on. The web version has no threads, so there start() returns
    // when it is done, and the browser downloads the file
    class Export {
    public:
        ~Export();
        std::string start(std::shared_ptr<Job> job);  // why it can not, or empty
        bool active();
        float progress() const { return done; }
        void stop() { stopping = true; }
        const std::string& target() const { return path; }
        const Result* result();  // of the last one, until clear()
        bool fresh() const { return finished && !shown; }  // nobody has seen the result
        void clear() { finished.reset(); }
    private:
        std::atomic<float> done{0};
        std::atomic<bool> stopping{false};
        std::future<Result> work;
        std::unique_ptr<Result> finished;
        bool shown{false};
        std::string path;
    };
    EXPORT Export& current();

    // Any .zip, as browsers rename a second download to 'view.gw (1).zip'
    EXPORT bool isBundle(const std::string& path);

    // Opens a bundle in place of what is open. Returns what went wrong, with nothing changed, or empty.
    // A bundle can only set up a view of its own files: anything else in it is refused or ignored
    EXPORT std::string open(Manager::GwPlot& plot, const std::string& path);

    // A saved session of a bundle's files, which are gone once GW closes: unpacks them again
    // and points 'data' and 'folder' at them. Changes nothing if they are still there, or the bundle is not
    void restore(std::map<std::string, std::string>& data, const std::string& path, std::string& folder);

    // "1.2 MB"
    EXPORT std::string sizeText(long long bytes);
}
