//
// Moving about the genome: back and forward through the places visited, stepping from feature to
// feature along a track, and searching the reference for a sequence.
//

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "hts_funcs.h"

namespace Manager { class GwPlot; }

namespace Navigate {

    // What was on show at one point: the regions, and the variant they were opened from
    struct Place {
        struct Locus {
            std::string chrom;
            int start{0}, end{0};
            bool operator==(const Locus& o) const { return start == o.start && end == o.end && chrom == o.chrom; }
        };
        std::vector<Locus> loci;
        int selection{0};
        int variantFile{-1}, variant{-1};
    };

    // The places visited, as in a web browser
    class History {
    public:
        // Called as the view is drawn: panning and zooming move the current place along, and a view
        // that shares nothing with it is a new one
        void follow(const Manager::GwPlot& p);
        // Called after a command that began at 'before'
        void jumped(const Place& before, const Manager::GwPlot& p);
        bool canGo(int step) const { return at + step >= 0 && at + step < (int)places.size(); }
        bool go(Manager::GwPlot& p, int step);

    private:
        void add(Place place);
        std::vector<Place> places;
        int at{-1};
    };

    Place currentPlace(const Manager::GwPlot& p);

    // Moves the selected region to the next (step 1) or previous (-1) feature of a track. 'which' is
    // the track's index or name; empty for the first track shown that has features.
    // Returns false, with the reason in 'out', if there is none
    bool stepFeature(Manager::GwPlot& p, int step, const std::string& which, std::ostream& out);

    // A sequence of IUPAC codes, e.g. GAATTC or CCWGG
    bool validMotif(const std::string& motif);

    // Adds matches of 'motif' to either strand of 'seq' (which starts at 'offset' on 'chrom') to 'out'.
    // A sequence that is its own reverse complement matches once, with no strand
    void findMotif(const std::string& motif, const char* seq, int length, const std::string& chrom, int offset,
                   std::vector<Utils::TrackBlock>& out);

    // Fills the motif tracks with the matches in the regions on show, before the tracks are drawn
    void updateMotifTracks(Manager::GwPlot& p);

    // Regions longer than this do not show motif matches
    constexpr int motifViewLimit = 5000000;
}
