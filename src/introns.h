#pragma once

#include <vector>

#include "segments.h"
#include "utils.h"

namespace Intron {

    // Adds the splices of one read that overlap start-end to 'out'
    void addReadIntrons(const Segs::Align& a, int start, int end, std::vector<Segs::RawIntron>& out);

    // Extract canonical introns from a ReadCollection by walking the CIGAR
    // of every read for BAM_CREF_SKIP (N) operations. Each cluster of
    // (donor, acceptor) positions becomes one TrackBlock whose `value` is
    // the supporting read count. Clustering is 1D DBSCAN per-strand on
    // donor and acceptor axes independently (eps in bp).
    //
    // Only introns whose support >= minReads are emitted. Reads hidden by a filter do not
    // count. With keepIntrons set the reads were streamed, and rc.introns is used instead.
    void extractCanonicalIntrons(const Segs::ReadCollection& rc,
                                 int eps,
                                 int minReads,
                                 std::vector<Utils::TrackBlock>& out);

}  // namespace Intron
