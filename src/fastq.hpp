#pragma once

#include "types.hpp"
#include <vector>

namespace kopeka {

// Reads one or more FASTQ/FASTA (plain or .gz) files, computes input stats,
// and fills asm_reads (longest + short-plasmid reservoir) and polish_reads (uniform reservoir).
// Returns true on success.
bool load_reads(
    const Config& cfg,
    std::vector<Read>& asm_reads,
    std::vector<Read>& polish_reads,
    std::vector<Read>& plasmid_reads,
    InputStats& stats
);

} // namespace kopeka
