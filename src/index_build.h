//
// Makes the index of a file that has none: .bai (.csi for contigs over 512 Mb), .crai, .tbi or .csi.
// An index that is already there is never replaced. The new one is written under another name and
// renamed once it is finished, so stopping half way leaves nothing that looks like an index.
//
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "export_definitions.h"

namespace Index {

    // A local file of a type that is read through an index, with none beside it
    EXPORT bool missing(const std::string& path);
    // GW cannot open this type of file without its index. A bgzipped BED is read whole instead
    EXPORT bool needed(const std::string& path);
    // What stops GW from making the index, and what to do instead. Empty if nothing is known to
    EXPORT std::string obstacle(const std::string& path);
    // For an error message: why 'path' could not be opened through its index, and what to do
    EXPORT std::string whyNone(const std::string& path);
    // GW needs an index for this file, has none, and can make it
    EXPORT bool canBuild(const std::string& path);
    // Takes the files canBuild() is true for out of 'paths'
    EXPORT std::vector<std::string> takeMissing(std::vector<std::string>& paths);
    // The index beside a file if it is older than the file, or empty
    EXPORT std::string outOfDate(const std::string& path);

    // Called now and then with the part done, 0 to 1, or less than 0 when that is not known. Return
    // false to stop
    using Progress = std::function<bool(float)>;
    // Returns what went wrong, or empty when the index is there or 'progress' stopped it
    EXPORT std::string build(const std::string& path, int threads, const Progress& progress);

    // Makes the missing ones of these, with the progress in the terminal. False if one could not be made
    EXPORT bool buildAll(const std::vector<std::string>& paths, int threads);

    // build() on a thread of its own. Destroying it stops it
    class EXPORT Build {
    public:
        Build(const std::string& path, int threads);
        ~Build();
        bool done() const;
        float progress() const;
        std::string error() const;  // once done
    private:
        struct State;
        std::shared_ptr<State> state;
    };

    // Files the window is asking about, or making an index for. They open, in order, once they have one
    struct EXPORT Waiting {
        struct File { std::string path; bool vcfAsTrack, bedAsTrack; };
        bool canAsk{false};    // there is a window to ask in
        bool agreed{false};    // yes was the answer
        std::vector<File> files;
        size_t made{0};
        std::unique_ptr<Build> build;
        std::string problems;  // why some could not be made, shown until closed
        // From the command line: they may be about the files above, so they run after those open
        std::vector<std::string> commands;
        bool resumeLabels{false};
        void stop();           // forget the files
    };

}
