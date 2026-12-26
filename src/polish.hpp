#pragma once

#include "types.hpp"
#include <vector>

namespace kopeka {

// Polishes draft contigs using libminimap2 (lr:hq / map-ont with CIGAR) + multithreaded
// quality-weighted pileup consensus, computes exact mean read depth, and removes
// low-depth / short / redundant contained contigs.
void polish_and_filter_contigs(
    const Config& cfg,
    const InputStats& in_stats,
    const std::vector<Read>& polish_reads,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    PolishStats& stats
);

} // namespace kopeka
