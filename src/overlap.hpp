#pragma once

#include "types.hpp"
#include <vector>

namespace kopeka {

// Runs all-vs-all overlap detection with libminimap2, trims/de-chimerizes reads,
// removes contained reads, and outputs trimmed reads (in-place) + dovetail overlaps.
void find_overlaps_and_trim(
    const Config& cfg,
    const InputStats& in_stats,
    std::vector<Read>& asm_reads,
    std::vector<Overlap>& dovetails,
    std::vector<uint32_t>& contained_count_per_read,
    OverlapStats& stats,
    double& overlap_sec,
    double& trim_sec
);

} // namespace kopeka
