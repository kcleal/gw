#pragma once

#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "htslib/sam.h"

#include "export_definitions.h"
#include "utils.h"

namespace Segs {

    class ReadCollection;

    // The groups 'sort tag XX' puts the reads of one collection in. A read's group is a code in the
    // low six bits of its sort_tag, as for the other sorts: 0 has no tag, OTHER is every value
    // without a group of its own, and code n is values[n - 1]. A value keeps its code while it has
    // reads, so groups stay in order when the view moves.
    struct EXPORT TagGroups {
        static constexpr int OTHER = 63;
        static constexpr int MOST = 24;  // groups shown, with those for the other values and no tag
        int sort{0};                     // the Utils::SortType these are for
        std::vector<std::string> values, labels;  // an empty value is a free code
        std::vector<int> ranks;          // of each code's group, from the top
        int others{0};                   // values that share the OTHER group
        std::unordered_map<std::string, std::string> readGroups;  // names of the header's read groups by ID

        int rank(int code) const;
        std::string label(int code) const;
    };

    // The value of an aux field as text, "" if there is none
    EXPORT std::string tagText(const uint8_t *aux);

    // Adds the tags of a sample of the reads that could be worth grouping by. Sequences, base
    // modifications and the like differ for every read, and are left out
    EXPORT void collectTags(const ReadCollection &cl, std::set<std::string> &tags);

    // What a well known tag holds, e.g. "Read group", or ""
    EXPORT const char *tagDescription(const std::string &tag);
}
