#pragma once

#include <array>
#include <string>
#include <utility>
#include <vector>

#include "export_definitions.h"

namespace Segs {

    class ReadCollection;

    // What the reads show at one position, for the coverage popup. The reads are those of the coverage
    // plot: loaded, and passing the filters. The depth is the number with a base there, as it is drawn;
    // reads with a deletion or a splice there are counted apart from it.
    struct EXPORT BaseCounts {
        enum Kind { A, C, G, T, N, Deleted, Inserted, Kinds };  // Inserted is just before the position
        enum Source {
            Reads,      // counted from the reads
            DepthOnly,  // the reads were not kept (a large view, drawn in parts): only the depth is known
            Estimate    // beyond max-view: the depth is estimated from the index
        };
        // Reads by HP tag: 0 has none, and -1 is any further haplotypes. Empty if no read here has the tag
        struct Haplotype { int hp; std::array<int, Kinds> reads; };
        typedef std::vector<std::pair<std::string, int>> Common;  // bases, or a length, and the reads

        Source source{Reads};
        int pos{0};     // 0-based
        char ref{'.'};  // reference base, '.' if not known
        int depth{0};
        int spliced{0};  // reads that skip the position (N in the CIGAR)
        std::array<int, Kinds> reads{}, forward{};
        std::vector<Haplotype> haplotypes;
        Common insertions, deletions;  // the commonest few
        int moreInsertions{0}, moreDeletions{0};  // how many other kinds there are

        // One line, to travel with the popup text to the browser viewer
        std::string toText() const;
        // Reads the line back from any text that holds it
        bool fromText(const std::string &text);
    };

    // details: also the haplotypes, and which insertions and deletions there are
    EXPORT BaseCounts countBases(int pos, const ReadCollection &cl, bool details);
}
