#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace kopeka {

struct PoaRead {
    std::string seq;
    uint16_t weight = 1;
};

// Compute a polished consensus sequence for a short genomic window (~300-600 bp)
// using banded Partial Order Alignment (POA) initialized with `backbone`.
// All `reads` should span the window from start anchor to end anchor.
std::string poa_consensus(
    const std::string& backbone,
    const std::vector<PoaRead>& reads,
    int min_band = 48,
    double min_support = 0.50,
    double hp_min_support = 0.50
);

} // namespace kopeka
