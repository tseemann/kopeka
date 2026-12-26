#pragma once

#include "types.hpp"
#include <vector>

namespace kopeka {

// Builds a miniasm-style bi-directed string graph from trimmed reads + dovetail overlaps,
// performs transitive reduction, tip trimming, bubble popping, and short-overlap pruning,
// and extracts unitigs + GFA links.
void build_and_extract_unitigs(
    const Config& cfg,
    const std::vector<Read>& trimmed_reads,
    const std::vector<Overlap>& dovetails,
    const std::vector<uint32_t>& contained_count_per_read,
    std::vector<Contig>& unitigs,
    std::vector<GfaLink>& gfa_links,
    GraphStats& stats
);

} // namespace kopeka
