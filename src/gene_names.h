#pragma once

#include <array>
#include <string>
#include <string_view>
#include <vector>

#include "hts_funcs.h"


/* Gene names built into GW, so that a gene can be typed with no track open. The tables are in
 * include/resources/genes, with the script that makes them and where they come from
 */
namespace Genes {

    struct Gene {
        std::string_view name;
        int chrom;        // 0 to 23 for chr1 to chrY, 24 for chrM as in hg38, 25 for the assembly's own chrM
        int start, end;   // from 0, end not included
        char strand;
    };

    struct Table {
        std::string text;               // unpacked; the names point into it
        std::array<int, 25> lengths{};  // of chr1 to chrM
        std::vector<Gene> genes;        // by name ignoring case, then by place
    };

    // The table of hg38, hg19 or hs1, unpacked the first time it is asked for. Null for anything else
    const Table* table(const std::string &assembly);

    // hg38, hg19 or hs1 for the names these go by (GRCh38, t2t...), or ""
    std::string assemblyOfTag(const std::string &tag);

    // A name in the index some bigBed files have of a column, usually the name one. As typed, or in capitals.
    // Looks only in the files that are remote, or only in the others
    bool searchBigBedIndexes(const std::vector<HGW::GwTrack> &tracks, const std::string &name, Utils::Region &region, bool remote);

}
