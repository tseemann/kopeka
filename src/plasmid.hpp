#pragma once

#include "types.hpp"
#include <string>
#include <vector>

namespace kopeka {

// Detects and trims any circular end-overhang or tandem duplication (2x, 3x concatemer)
// using minimap2 self-alignment. Returns true if trimmed (and sets circular = true).
bool trim_tandem_and_overhang(std::string& seq, bool& circular);

// 1. Checks existing contigs (<=500 kb) for circular overhangs / tandem duplications and trims them.
// 2. Maps short-read rescue pool against existing contigs to find unmapped reads.
// 3. Clusters unmapped reads without high-copy mid_occ masking, assembles/polishes each plasmid,
//    trims any tandem duplication/overhang, verifies circularity by junction-spanning reads,
//    rotates and polishes across the junction, and appends unique rescued plasmids to contigs + gfa_links.
void rescue_small_plasmids(
    const Config& cfg,
    const InputStats& in_stats,
    const std::vector<Read>& plasmid_reads,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    PlasmidStats& stats
);

} // namespace kopeka
