#pragma once

#include "types.hpp"

#include <vector>

namespace kopeka {

// Reorient circular contigs to start at canonical replication/origin genes on the '+' strand:
//   - Contigs >= 500 kb: dnaA -> cdc6/orc1 (archaea) -> parA/rctB (secondary chr/chromids)
//   - Contigs <  500 kb: repA/B/C/E/L/N/U -> terL (phage) -> parA -> mobA
// Uses an embedded gzip-compressed UniProtKB protein database and a pure C++17
// 6-frame reduced-alphabet seed + banded BLOSUM62 Smith-Waterman engine.
void rotate_circular_contigs(
    const Config& cfg,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    RotateStats& stats
);

} // namespace kopeka
