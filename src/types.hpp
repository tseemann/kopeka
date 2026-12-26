#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace kopeka {

// Continuous quality-adaptive parameter profile derived from empirical read mean_q.
// Smoothly adapts across noisy R9 (Q10-Q13), transitional ONT (Q14-Q17),
// modern R10.4.1 SUP (Q18-Q23), and Duplex / HiFi / future Q25-Q40+ technologies.
struct QualityProfile {
    double mean_q = 18.0;
    std::string tier = "hq_r10";

    // Coverage scaling multipliers (x estimated genome size)
    double asm_cov_x = 25.0;
    double polish_cov_x = 35.0;

    // Overlap minimap2 parameters
    int overlap_k = 19;
    int overlap_w = 15;
    int overlap_min_chain = 150;

    // Polishing minimap2 & consensus parameters
    std::string polish_preset = "lr:hq";
    int polish_rounds = 2;
    int polish_bw = 200;
    int polish_bw_long = 500;
    int polish_zdrop = 200;
    int polish_zdrop_inv = 100;
    double ins_min_top_frac = 0.50; // exact top-ins weight fraction when total ins weight > 50%

    static QualityProfile from_mean_q(double q_raw) {
        QualityProfile p;
        double q = std::max(8.0, std::min(40.0, q_raw));
        p.mean_q = q_raw;

        if (q < 13.5) {
            p.tier = "noisy_r9";
            p.overlap_k = 15;
            p.overlap_w = 5;
            p.overlap_min_chain = 100;
        } else if (q < 16.5) {
            p.tier = "mid_ont";
            p.overlap_k = 17;
            p.overlap_w = 9;
            p.overlap_min_chain = 120;
        } else if (q < 24.0) {
            p.tier = "hq_r10";
            p.overlap_k = 19;
            p.overlap_w = 15;
            p.overlap_min_chain = 150;
        } else {
            p.tier = "ultra_hq";
            p.overlap_k = 21;
            p.overlap_w = 19;
            p.overlap_min_chain = 200;
        }

        // Smooth assembly coverage target: Q10 -> 35x, Q20 -> 25x, Q30+ -> 18x
        if (q <= 20.0) {
            p.asm_cov_x = std::min(35.0, 25.0 + 1.0 * (20.0 - q));
        } else {
            p.asm_cov_x = std::max(18.0, 25.0 - 0.7 * (q - 20.0));
        }

        // Smooth polishing coverage target: Q12 -> 55x, Q20 -> 35x, Q30+ -> 20x
        if (q <= 12.0) {
            p.polish_cov_x = 55.0;
        } else if (q <= 20.0) {
            p.polish_cov_x = 35.0 + 2.5 * (20.0 - q);
        } else {
            p.polish_cov_x = std::max(20.0, 35.0 - 1.5 * (q - 20.0));
        }

        // Polishing preset & auto rounds
        if (q < 15.0) {
            p.polish_preset = "map-ont";
        } else if (q < 26.0) {
            p.polish_preset = "lr:hq";
        } else {
            p.polish_preset = "map-hifi";
        }

        if (q < 13.0) {
            p.polish_rounds = 4;
        } else if (q < 16.5) {
            p.polish_rounds = 3;
        } else if (q < 27.0) {
            p.polish_rounds = 2;
        } else {
            p.polish_rounds = 1;
        }

        // Smooth DP bandwidth & z-drop interpolation: alpha=1 at Q10, alpha=0 at Q20+
        double alpha = std::max(0.0, std::min(1.0, (20.0 - q) / 10.0));
        p.polish_bw = static_cast<int>(std::lround(200.0 + 300.0 * alpha));
        p.polish_bw_long = static_cast<int>(std::lround(500.0 + 1500.0 * alpha));
        p.polish_zdrop = static_cast<int>(std::lround(200.0 + 200.0 * alpha));
        p.polish_zdrop_inv = static_cast<int>(std::lround(100.0 + 100.0 * alpha));

        // Smooth insertion top-string support threshold: 0.25 at Q<=10 -> 0.50 at Q>=20
        p.ins_min_top_frac = std::max(0.25, std::min(0.50, 0.25 + 0.025 * (q - 10.0)));

        return p;
    }
};

struct Config {
    std::vector<std::string> input_files;
    std::string out_dir = "kopeka_out";
    int threads = 4;

    // Genome size (0 = auto-estimate from input reads)
    double genome_size_mb = 0.0;

    // Read selection (0 = auto-computed from genome size)
    int min_read_len = 1000;
    double min_read_q = -1.0; // -1 = auto (7 for Q<12, 10 for Q12-24, 15 for Q>=25)
    uint64_t asm_target_bases = 0;    // default: 25x estimated genome size
    uint64_t polish_target_bases = 0; // default: 35x estimated genome size
    uint64_t max_input_bases = 0;     // default: 200x estimated genome size (-1 / UINT64_MAX = read all)
    bool read_all_input = false;

    // Overlap & trimming
    int min_ovlp = 1500;
    int min_match = 100;
    double min_iden = 0.05; // mlen/blen in minimap2 chaining (note: mlen is exact minimizer span, not base identity)
    int max_hang = 1000;
    double int_frac = 0.8;
    int min_span = 3;

    // Graph cleaning
    int max_tip_arcs = 4;
    int max_tip_len = 25000;
    int max_bubble_dist = 100000;
    double short_ovlp_ratio = 0.6;

    // Polishing & output filtering
    int polish_rounds = -1; // -1 = auto (2 for Q>=15 R10, 4 for Q<15 R9)
    int min_contig_len = 500;
    double min_contig_depth = 3.0;
    bool keep_redundant = false;
    bool rescue_plasmids = true;
    bool rotate_circular = true;
    bool fast_mode = false;
    bool verbose = false;
};

struct Read {
    uint32_t id = 0;
    std::string seq;
    std::string qual; // raw Phred+33 ASCII (empty if FASTA)
    float mean_q = 15.0f;
};

struct InputStats {
    uint64_t total_reads = 0;
    uint64_t total_bases = 0;
    uint64_t passed_reads = 0;
    uint64_t passed_bases = 0;
    uint32_t min_len = 0;
    uint32_t max_len = 0;
    double mean_len = 0.0;
    uint32_t n50 = 0;
    double gc_percent = 0.0;
    double mean_q = 0.0;

    uint64_t asm_reads = 0;
    uint64_t asm_bases = 0;
    uint32_t asm_n50 = 0;
    uint64_t polish_reads = 0;
    uint64_t polish_bases = 0;

    // Genome size estimation
    bool genome_size_auto = true;
    uint64_t estimated_genome_bp = 0;
    int kmer_est_k = 0;
    int kmer_est_peak = 0;
    int kmer_est_valley = 0;
    uint64_t chosen_asm_target_bases = 0;
    uint64_t chosen_polish_target_bases = 0;
    uint64_t chosen_max_input_bases = 0;
    double chosen_min_read_q = 10.0;
    QualityProfile qprof;
};

struct Overlap {
    uint32_t qid;
    uint32_t qlen;
    uint32_t qs;
    uint32_t qe;
    uint32_t tid;
    uint32_t tlen;
    uint32_t ts;
    uint32_t te;
    uint8_t rev; // 0 = same strand, 1 = opposite strand
    uint32_t mlen;
    uint32_t blen;
};

struct OverlapStats {
    int mm_k = 15;
    int mm_w = 5;
    uint64_t raw_overlaps = 0;
    uint64_t trimmed_reads = 0;
    uint64_t contained_reads = 0;
    uint64_t dovetail_overlaps = 0;
};

struct GfaLink {
    uint32_t from_id;
    char from_orient; // '+' or '-'
    uint32_t to_id;
    char to_orient;   // '+' or '-'
    uint32_t overlap;
};

struct Contig {
    uint32_t id = 0;
    std::string name;
    std::string seq;
    bool circular = false;
    uint32_t circular_overlap = 0;
    uint32_t n_reads = 0;
    double mean_depth = 0.0;
    std::string rotated_gene;
    char rotated_strand = '+';
    uint32_t rotated_shift_bp = 0;
    double rotated_aa_id = 0.0;
};

struct GraphStats {
    uint64_t vertices = 0;
    uint64_t initial_arcs = 0;
    uint64_t transitive_removed = 0;
    uint64_t tips_removed = 0;
    uint64_t bubbles_popped = 0;
    uint64_t short_arcs_removed = 0;
    uint64_t raw_unitigs = 0;
    uint64_t gfa_links = 0;
};

struct PolishStats {
    int rounds = 0;
    uint64_t total_alignments = 0;
    uint64_t subs_corrected = 0;
    uint64_t ins_corrected = 0;
    uint64_t del_corrected = 0;
    uint64_t redundant_removed = 0;
    uint64_t low_depth_removed = 0;
};

struct PlasmidStats {
    uint64_t unmapped_reads = 0;
    uint64_t clusters_found = 0;
    uint64_t plasmids_rescued = 0;
    uint64_t plasmids_circular = 0;
    uint64_t tandems_trimmed = 0;
};

struct RotateStats {
    bool enabled = true;
    uint64_t rotated_contigs = 0;
};

struct Timings {
    double io_sec = 0.0;
    double overlap_sec = 0.0;
    double trim_sec = 0.0;
    double graph_sec = 0.0;
    double polish_sec = 0.0;
    double plasmid_sec = 0.0;
    double rotate_sec = 0.0;
    double output_sec = 0.0;
    double total_sec = 0.0;
    double peak_rss_mb = 0.0;
};

} // namespace kopeka
