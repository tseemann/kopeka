#include "fastq.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <mutex>
#include <queue>
#include <thread>
#include <unordered_set>
#ifdef KOPEKA_USE_ZLIB_NG
#ifndef WITH_GZFILEOP
#define WITH_GZFILEOP
#endif
#include <zlib-ng.h>
#define KOPEKA_GZOPEN   zng_gzopen
#define KOPEKA_GZBUFFER zng_gzbuffer
#define KOPEKA_GZREAD   zng_gzread
#define KOPEKA_GZCLOSE  zng_gzclose
#else
#include <zlib.h>
#define KOPEKA_GZOPEN   gzopen
#define KOPEKA_GZBUFFER gzbuffer
#define KOPEKA_GZREAD   gzread
#define KOPEKA_GZCLOSE  gzclose
#endif

namespace kopeka {

namespace {

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Fast open-addressed subsampled homopolymer-compressed (HPC) canonical 17-mer counter
// for streaming genome size estimation across Q10-Q22 and AT-rich eukaryotic genomes (0.5-30 Mb).
class StreamingKmerEstimator {
public:
    static constexpr int INIT_K = 17;
    static constexpr int FALLBACK_K = 15;
    static constexpr uint64_t SUBSAMPLE_MASK = 63ULL; // 1/64 subsampling (fits 600 Mb noisy reads cleanly in 64 MB)
    static constexpr double SUBSAMPLE_FACTOR = 64.0;
    static constexpr size_t TABLE_BITS = 23; // 8,388,608 slots (64 MB, freed after estimation)
    static constexpr size_t TABLE_SIZE = 1ULL << TABLE_BITS;
    static constexpr size_t TABLE_MASK = TABLE_SIZE - 1;
    static constexpr uint64_t INITIAL_SAMPLE_BASES = 250ULL * 1000000ULL;
    static constexpr uint64_t EXTENDED_SAMPLE_BASES = 350ULL * 1000000ULL;

    StreamingKmerEstimator() : table_(TABLE_SIZE, 0), k_(INIT_K), k_mask_((1ULL << (2 * INIT_K)) - 1ULL), sample_cap_(INITIAL_SAMPLE_BASES) {}

    int current_k() const { return k_; }
    bool done() const { return raw_bases_sampled_ >= sample_cap_; }
    bool extended() const { return extended_; }
    void extend_with_shorter_k(bool use_hpc = true) {
        extended_ = true;
        use_hpc_ = use_hpc;
        k_ = FALLBACK_K;
        k_mask_ = (1ULL << (2 * k_)) - 1ULL;
        std::fill(table_.begin(), table_.end(), 0ULL);
        raw_bases_sampled_ = 0;
        hpc_bases_sampled_ = 0;
        sample_cap_ = EXTENDED_SAMPLE_BASES;
    }
    uint64_t bases_sampled() const { return raw_bases_sampled_; }

    void add_read(const std::string& seq) {
        if (done() || static_cast<int>(seq.size()) < k_) return;
        raw_bases_sampled_ += seq.size();

        uint64_t fwd = 0, rev = 0;
        int valid = 0;
        char prev = 0;
        const int rev_shift = 2 * (k_ - 1);
        for (char ch : seq) {
            if (use_hpc_ && ch == prev) continue; // homopolymer compression (disabled for extreme AT/GC)
            prev = ch;
            uint64_t b;
            switch (ch) {
                case 'A': b = 0; break;
                case 'C': b = 1; break;
                case 'G': b = 2; break;
                case 'T': b = 3; break;
                default:  valid = 0; fwd = 0; rev = 0; continue;
            }
            hpc_bases_sampled_++;
            fwd = ((fwd << 2) | b) & k_mask_;
            rev = (rev >> 2) | ((3ULL - b) << rev_shift);
            if (++valid >= k_) {
                uint64_t canon = (fwd < rev) ? fwd : rev;
                uint64_t h = splitmix64(canon);
                if ((h & SUBSAMPLE_MASK) == 0) {
                    insert(canon, h >> 6);
                }
            }
        }
    }

    uint64_t estimate(int& out_valley, int& out_peak) const {
        constexpr int MAX_C = 512;
        std::vector<uint64_t> hist(MAX_C, 0);

        for (uint64_t entry : table_) {
            if (entry == 0) continue;
            uint32_t cnt = static_cast<uint32_t>(entry & 0xFFFFu);
            if (cnt < MAX_C) {
                hist[cnt]++;
            }
        }

        // Compute k-mer mass (c * hist[c]) for valley & peak detection
        std::vector<double> mass(MAX_C, 0.0);
        double total_mass = 0.0;
        for (int c = 1; c < MAX_C; ++c) {
            mass[c] = static_cast<double>(c) * static_cast<double>(hist[c]);
            total_mass += mass[c];
        }

        // Find valley on mass[c]: first local minimum after singleton error peak (search up to c=45
        // so high-depth small genomes like 2.8 Mb at 85x never miss the rise).
        int valley = 2;
        bool found_rise = false;
        for (int c = 2; c <= 45; ++c) {
            if (mass[c] < mass[valley]) {
                valley = c;
            } else if (c >= valley + 2 && mass[c] > mass[valley] * 1.05) {
                found_rise = true;
                break;
            }
        }
        if (!found_rise) valley = 3;
        if (valley < 2) valley = 2;

        // Compute 3-bin smoothed mass strictly for c > valley so error bins < valley never bleed in
        std::vector<double> sm(MAX_C, 0.0);
        for (int c = valley + 1; c < MAX_C - 2; ++c) {
            sm[c] = mass[c - 1] + mass[c] + mass[c + 1];
        }

        // Prefer a true interior local maximum above valley (never a boundary point on the error slope)
        double max_m = 0.0;
        int peak = 0;
        for (int c = valley + 2; c < MAX_C - 3; ++c) {
            if (sm[c] >= sm[c - 1] && sm[c] >= sm[c + 1] && sm[c] > max_m) {
                max_m = sm[c];
                peak = c;
            }
        }

        // Sanity check: the nuclear genome peak must represent a meaningful fraction (>=15%)
        // of total k-mer mass; otherwise valley walked past a noisy Q10 nuclear shoulder onto a
        // tiny organelle/rDNA repeat bump (e.g. C. auris at c=45).
        if (peak > 0 && total_mass > 0.0) {
            int max_c_chk = std::min(MAX_C - 1, std::max(peak * 4, peak + 20));
            double chk_mass = 0.0;
            for (int c = valley; c <= max_c_chk; ++c) chk_mass += mass[c];
            if (chk_mass < 0.15 * total_mass) {
                peak = 0; // trigger shoulder fallback below
            }
        }

        // Fallback for very noisy Q10 low-depth genomes where the nuclear peak is a shoulder:
        // maximize c^2 * hist[c] for c in [4, 25] and exclude the c=2,3 Q10 error tail from solid_mass
        if (peak == 0) {
            double best_m2 = 0.0;
            for (int c = 4; c <= 25; ++c) {
                double m2 = static_cast<double>(c) * mass[c];
                if (m2 > best_m2) {
                    best_m2 = m2;
                    peak = c;
                }
            }
            valley = std::max(4, peak - 1);
        }

        out_valley = valley;
        out_peak = peak;

        if (peak < 3) {
            return 4500000ULL; // safe fallback (4.5 Mb)
        }

        // Refine peak with local centroid around [peak-2, peak+2]
        double num = 0.0, den = 0.0;
        int lo = std::max(valley, peak - 2);
        int hi = std::min(MAX_C - 1, peak + 2);
        for (int c = lo; c <= hi; ++c) {
            num += static_cast<double>(c) * static_cast<double>(hist[c]);
            den += static_cast<double>(hist[c]);
        }
        double peak_f = (den > 0.0) ? (num / den) : static_cast<double>(peak);

        // Total solid HPC k-mer instances >= valley (capped at 4*peak to exclude high-copy plasmids/organelles)
        int max_c = std::min(MAX_C - 1, std::max(peak * 4, peak + 20));
        double solid_mass = 0.0;
        for (int c = valley; c <= max_c; ++c) {
            solid_mass += static_cast<double>(c) * static_cast<double>(hist[c]);
        }

        double hpc_ratio = (hpc_bases_sampled_ > 0)
            ? (static_cast<double>(raw_bases_sampled_) / static_cast<double>(hpc_bases_sampled_))
            : 1.333;
        double est = ((solid_mass * SUBSAMPLE_FACTOR) / peak_f) * hpc_ratio;
        uint64_t g = static_cast<uint64_t>(std::llround(est));
        // Clamp to plausible haploid microbial / small eukaryotic genome range [0.5 Mb, 30.0 Mb]
        if (g < 500000ULL) g = 500000ULL;
        if (g > 30000000ULL) g = 30000000ULL;
        return g;
    }

    void release() {
        table_.clear();
        table_.shrink_to_fit();
    }

private:
    inline void insert(uint64_t canon, uint64_t h) {
        uint64_t tag = (canon + 1ULL) << 16;
        size_t idx = static_cast<size_t>(h & TABLE_MASK);
        for (int probe = 0; probe < 32; ++probe) {
            uint64_t e = table_[idx];
            if (e == 0) {
                table_[idx] = tag | 1ULL;
                return;
            }
            if ((e & ~0xFFFFULL) == tag) {
                if ((e & 0xFFFFULL) < 0xFFFFULL) {
                    table_[idx] = e + 1ULL;
                }
                return;
            }
            idx = (idx + 1) & TABLE_MASK;
        }
    }

    std::vector<uint64_t> table_;
    int k_ = INIT_K;
    uint64_t k_mask_ = (1ULL << (2 * INIT_K)) - 1ULL;
    bool extended_ = false;
    bool use_hpc_ = true;
    uint64_t sample_cap_ = INITIAL_SAMPLE_BASES;
    uint64_t raw_bases_sampled_ = 0;
    uint64_t hpc_bases_sampled_ = 0;
};

// Asynchronous double-buffered gzip line reader: a dedicated producer thread
// runs zlib decompression in parallel with FASTQ parsing, k-mer hashing, and heap updates.
class FastGzReader {
public:
    static constexpr size_t BUF_SIZE = 2 << 20; // 2 MB per ring slot
    static constexpr size_t RING_SLOTS = 4;

    explicit FastGzReader(const std::string& path) {
        fp_ = KOPEKA_GZOPEN(path.c_str(), "rb");
        if (fp_) {
            KOPEKA_GZBUFFER(fp_, 1 << 20);
            for (size_t i = 0; i < RING_SLOTS; ++i) {
                ring_[i].resize(BUF_SIZE);
                ring_len_[i] = 0;
            }
            producer_ = std::thread([this]() { producer_loop(); });
        }
    }

    ~FastGzReader() {
        {
            std::lock_guard<std::mutex> lk(mtx_);
            stop_ = true;
        }
        cv_empty_.notify_all();
        cv_full_.notify_all();
        if (producer_.joinable()) producer_.join();
        if (fp_) KOPEKA_GZCLOSE(fp_);
    }

    bool ok() const { return fp_ != nullptr; }

    bool next_line(std::string& out) {
        out.clear();
        while (true) {
            if (pos_ >= len_) {
                if (!fetch_chunk()) {
                    return !out.empty();
                }
            }
            const char* start = cur_buf_.data() + pos_;
            const char* nl = static_cast<const char*>(std::memchr(start, '\n', len_ - pos_));
            if (nl) {
                size_t chunk = static_cast<size_t>(nl - start);
                out.append(start, chunk);
                pos_ += chunk + 1;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            } else {
                out.append(start, len_ - pos_);
                pos_ = len_;
            }
        }
    }

private:
    void producer_loop() {
        while (true) {
            size_t slot = 0;
            {
                std::unique_lock<std::mutex> lk(mtx_);
                cv_empty_.wait(lk, [&]() { return stop_ || count_ < RING_SLOTS; });
                if (stop_) break;
                slot = write_idx_;
            }
            int r = KOPEKA_GZREAD(fp_, ring_[slot].data(), static_cast<unsigned int>(BUF_SIZE));
            {
                std::lock_guard<std::mutex> lk(mtx_);
                if (r <= 0) {
                    eof_ = true;
                    cv_full_.notify_all();
                    break;
                }
                ring_len_[slot] = static_cast<size_t>(r);
                write_idx_ = (write_idx_ + 1) % RING_SLOTS;
                ++count_;
            }
            cv_full_.notify_one();
        }
    }

    bool fetch_chunk() {
        std::unique_lock<std::mutex> lk(mtx_);
        cv_full_.wait(lk, [&]() { return count_ > 0 || eof_ || stop_; });
        if (count_ == 0) return false;
        size_t slot = read_idx_;
        cur_buf_.swap(ring_[slot]);
        len_ = ring_len_[slot];
        pos_ = 0;
        read_idx_ = (read_idx_ + 1) % RING_SLOTS;
        --count_;
        lk.unlock();
        cv_empty_.notify_one();
        return len_ > 0;
    }

    gzFile fp_ = nullptr;
    std::vector<char> ring_[RING_SLOTS];
    size_t ring_len_[RING_SLOTS] = {0};
    std::vector<char> cur_buf_ = std::vector<char>(BUF_SIZE);
    size_t pos_ = 0;
    size_t len_ = 0;

    std::mutex mtx_;
    std::condition_variable cv_full_;
    std::condition_variable cv_empty_;
    size_t read_idx_ = 0;
    size_t write_idx_ = 0;
    size_t count_ = 0;
    bool eof_ = false;
    bool stop_ = false;
    std::thread producer_;
};

struct LongHeapItem {
    uint64_t score;
    uint32_t slot;
    bool operator>(const LongHeapItem& o) const { return score > o.score; }
};

struct RandHeapItem {
    uint64_t key;
    uint32_t slot;
    bool operator<(const RandHeapItem& o) const { return key < o.key; }
};

uint32_t compute_n50(const std::vector<uint32_t>& lengths, uint64_t total_bp) {
    if (lengths.empty() || total_bp == 0) return 0;
    std::vector<uint32_t> sorted = lengths;
    std::sort(sorted.begin(), sorted.end(), std::greater<uint32_t>());
    uint64_t half = (total_bp + 1) / 2;
    uint64_t acc = 0;
    for (uint32_t l : sorted) {
        acc += l;
        if (acc >= half) return l;
    }
    return sorted.back();
}

uint64_t clamp_u64(uint64_t v, uint64_t lo, uint64_t hi) {
    return std::max(lo, std::min(hi, v));
}

} // namespace

bool load_reads(
    const Config& cfg,
    std::vector<Read>& asm_reads,
    std::vector<Read>& polish_reads,
    std::vector<Read>& plasmid_reads,
    InputStats& stats
) {
    double phred_err[128];
    for (int i = 0; i < 128; ++i) {
        int q = std::max(0, std::min(93, i - 33));
        phred_err[i] = std::pow(10.0, -q / 10.0);
    }

    struct PoolSlot {
        Read r;
        uint64_t orig_idx = 0;
        bool active = false;
    };

    // Dynamic budgets: start generous if genome size is auto (matching upper clamps so
    // large >10 Mb genomes using the extended 600 Mb k=15 pass don't drop reads early),
    // then trim_heaps() immediately tightens them to g_bp * cov_x once estimated.
    bool budgets_finalized = false;
    uint64_t asm_budget = 250ULL * 1000000ULL;
    uint64_t long_budget = static_cast<uint64_t>(asm_budget * 0.70);
    uint64_t short_budget = asm_budget - long_budget;
    uint64_t polish_budget = 800ULL * 1000000ULL;
    uint64_t max_input_bases = cfg.read_all_input ? 0ULL : (cfg.max_input_bases > 0 ? cfg.max_input_bases : 1500ULL * 1000000ULL);

    std::vector<uint32_t> all_lengths;
    all_lengths.reserve(200000);
    uint64_t total_gc = 0;
    uint32_t min_len = UINT32_MAX;
    uint32_t max_len = 0;

    std::unique_ptr<StreamingKmerEstimator> kmer_est;
    double total_q_weighted = 0.0;
    double active_min_q = (cfg.min_read_q >= 0.0) ? cfg.min_read_q : 10.0;

    auto apply_genome_size = [&](uint64_t g_bp, bool is_auto) {
        stats.genome_size_auto = is_auto;
        stats.estimated_genome_bp = g_bp;
        double running_q = (stats.total_bases > 0) ? (total_q_weighted / static_cast<double>(stats.total_bases)) : 18.0;
        QualityProfile qp = QualityProfile::from_mean_q(running_q);
        stats.qprof = qp;

        if (cfg.min_read_q < 0.0) {
            if (running_q >= 25.0) active_min_q = 15.0;
            else if (cfg.fast_mode && running_q >= 16.0) active_min_q = 14.0;
            else if (running_q < 10.0) active_min_q = std::max(5.0, running_q - 2.5);
            else active_min_q = 10.0;
        } else {
            active_min_q = cfg.min_read_q;
        }
        stats.chosen_min_read_q = active_min_q;

        double n50_mult = 1.0;
        uint32_t running_n50 = 0;
        if (stats.total_bases > 0 && !all_lengths.empty()) {
            running_n50 = compute_n50(all_lengths, stats.total_bases);
            if (running_n50 > 0 && running_n50 < 10000u) {
                double t = (10000.0 - static_cast<double>(std::max<uint32_t>(running_n50, 6000u))) / 4000.0;
                n50_mult = 1.0 + 0.6 * t; // up to 1.6x asm_cov_x when N50 <= 6 kb
            }
        }
        double eff_asm_cov_x = std::min(cfg.fast_mode ? 20.0 : 40.0, qp.asm_cov_x * n50_mult);
        uint64_t asm_calc = static_cast<uint64_t>(std::llround(static_cast<double>(g_bp) * eff_asm_cov_x));
        asm_budget = (cfg.asm_target_bases > 0)
            ? cfg.asm_target_bases
            : clamp_u64(asm_calc,
                        cfg.fast_mode ? (30ULL * 1000000ULL) : (40ULL * 1000000ULL),
                        cfg.fast_mode ? (180ULL * 1000000ULL) : (400ULL * 1000000ULL));
        // For short-read noisy R9 datasets (Q < 14 and N50 < 6 kb), keep 85% in long_pool
        // so 1-3 kb noisy R9 reads don't fragment the string graph.
        double long_frac = (running_q < 14.0 && running_n50 > 0 && running_n50 < 6000u) ? 0.85 : 0.70;
        long_budget = static_cast<uint64_t>(asm_budget * long_frac);
        short_budget = asm_budget - long_budget;

        double eff_pol_cov_x = cfg.fast_mode ? std::min(qp.polish_cov_x, 25.0) : qp.polish_cov_x;
        uint64_t pol_calc = static_cast<uint64_t>(std::llround(static_cast<double>(g_bp) * eff_pol_cov_x));
        polish_budget = (cfg.polish_target_bases > 0)
            ? cfg.polish_target_bases
            : clamp_u64(pol_calc,
                        cfg.fast_mode ? (40ULL * 1000000ULL) : (60ULL * 1000000ULL),
                        cfg.fast_mode ? (250ULL * 1000000ULL) : (800ULL * 1000000ULL));
        if (cfg.read_all_input) {
            max_input_bases = 0ULL;
        } else if (cfg.max_input_bases > 0) {
            max_input_bases = cfg.max_input_bases;
        } else if (cfg.fast_mode) {
            max_input_bases = clamp_u64(g_bp * 80ULL, 150ULL * 1000000ULL, 600ULL * 1000000ULL);
        } else {
            max_input_bases = clamp_u64(g_bp * 200ULL, 300ULL * 1000000ULL, 2500ULL * 1000000ULL);
        }
        stats.chosen_asm_target_bases = asm_budget;
        stats.chosen_polish_target_bases = polish_budget;
        stats.chosen_max_input_bases = max_input_bases;
        budgets_finalized = true;
    };

    if (cfg.genome_size_mb > 0.0) {
        apply_genome_size(static_cast<uint64_t>(std::llround(cfg.genome_size_mb * 1000000.0)), false);
    } else {
        kmer_est = std::make_unique<StreamingKmerEstimator>();
        stats.kmer_est_k = StreamingKmerEstimator::INIT_K;
    }

    std::vector<PoolSlot> long_pool;
    std::vector<uint32_t> long_free;
    std::priority_queue<LongHeapItem, std::vector<LongHeapItem>, std::greater<LongHeapItem>> long_heap;
    uint64_t long_bases = 0;

    std::vector<PoolSlot> short_pool;
    std::vector<uint32_t> short_free;
    std::priority_queue<RandHeapItem> short_heap;
    uint64_t short_bases = 0;

    std::vector<PoolSlot> polish_pool;
    std::vector<uint32_t> polish_free;
    std::priority_queue<RandHeapItem> polish_heap;
    uint64_t polish_bases = 0;

    // 4. Dedicated short-read reservoir (700 bp .. 20 kb) for small plasmid rescue
    const uint64_t plasmid_budget = cfg.rescue_plasmids ? (120ULL * 1000000ULL) : 0ULL;
    std::vector<PoolSlot> plasmid_pool;
    std::vector<uint32_t> plasmid_free;
    std::priority_queue<RandHeapItem> plasmid_heap;
    uint64_t plasmid_bases = 0;

    // Anti-spike-in coverage sketch (4 MB fixed): counts hash-subsampled (1/256) canonical
    // 17-mers admitted into short_pool so ultra-high-copy spike-ins (e.g. 2,600x-10,000x DCS
    // or tiny plasmids) cap at ~100x in short_pool instead of displacing real chromosomal and
    // mid-size plasmid reads (and stay below ava-ont's max_mid_occ=150).
    static constexpr uint32_t SKETCH_BITS = 21;
    static constexpr uint32_t SKETCH_MASK = (1u << SKETCH_BITS) - 1u;
    static constexpr uint16_t SPIKEIN_MAX_COV = 250;
    std::vector<uint16_t> cov_sketch(1u << SKETCH_BITS, 0);
    std::vector<uint32_t> sketch_slots;
    std::vector<uint16_t> sketch_vals;
    sketch_slots.reserve(256);
    sketch_vals.reserve(256);

    auto is_spikein_saturated = [&](const std::string& s) -> bool {
        if (s.size() < 17) return false;
        sketch_slots.clear();
        sketch_vals.clear();
        uint64_t fwd = 0, rev = 0;
        int valid = 0;
        static constexpr uint64_t K17_MASK = (1ULL << 34) - 1ULL;
        for (char ch : s) {
            uint64_t b;
            switch (ch) {
                case 'A': b = 0; break;
                case 'C': b = 1; break;
                case 'G': b = 2; break;
                case 'T': b = 3; break;
                default:  valid = 0; fwd = 0; rev = 0; continue;
            }
            fwd = ((fwd << 2) | b) & K17_MASK;
            rev = (rev >> 2) | ((3ULL - b) << 32);
            if (++valid >= 17) {
                uint64_t canon = (fwd < rev) ? fwd : rev;
                uint64_t h = splitmix64(canon);
                if ((h & 255ULL) == 0) {
                    uint32_t slot = static_cast<uint32_t>((h >> 8) & SKETCH_MASK);
                    sketch_slots.push_back(slot);
                    sketch_vals.push_back(cov_sketch[slot]);
                }
            }
        }
        if (sketch_vals.size() < 4) return false;
        size_t mid = sketch_vals.size() / 2;
        std::nth_element(sketch_vals.begin(), sketch_vals.begin() + mid, sketch_vals.end());
        if (sketch_vals[mid] >= SPIKEIN_MAX_COV) {
            return true;
        }
        for (uint32_t slot : sketch_slots) {
            if (cov_sketch[slot] < 65535u) cov_sketch[slot]++;
        }
        return false;
    };

    auto offer_to_short_pool = [&](std::string&& s_seq, float s_q, uint64_t s_idx) {
        uint32_t s_len = static_cast<uint32_t>(s_seq.size());
        if (short_budget == 0 || s_len > 50000) return;
        uint64_t rkey = splitmix64(s_idx ^ 0xA5A5A5A5A5A5A5A5ULL);
        if (short_bases < short_budget || (!short_heap.empty() && rkey < short_heap.top().key)) {
            if (is_spikein_saturated(s_seq)) return;
            uint32_t slot;
            if (!short_free.empty()) {
                slot = short_free.back();
                short_free.pop_back();
            } else {
                slot = static_cast<uint32_t>(short_pool.size());
                short_pool.emplace_back();
            }
            short_pool[slot].r.seq = std::move(s_seq);
            short_pool[slot].r.qual.clear();
            short_pool[slot].r.mean_q = s_q;
            short_pool[slot].orig_idx = s_idx;
            short_pool[slot].active = true;
            short_heap.push({rkey, slot});
            short_bases += s_len;

            while (short_bases > short_budget && short_heap.size() > 1) {
                uint32_t drop = short_heap.top().slot;
                uint64_t drop_len = short_pool[drop].r.seq.size();
                if (short_bases - drop_len < short_budget) break;
                short_heap.pop();
                short_bases -= drop_len;
                short_pool[drop].active = false;
                short_pool[drop].r.seq.clear();
                short_pool[drop].r.seq.shrink_to_fit();
                short_free.push_back(drop);
            }
        }
    };

    auto trim_heaps = [&]() {
        while (long_bases > long_budget && long_heap.size() > 1) {
            uint32_t drop = long_heap.top().slot;
            uint64_t drop_len = long_pool[drop].r.seq.size();
            if (long_bases - drop_len < long_budget) break;
            long_heap.pop();
            long_bases -= drop_len;
            long_pool[drop].active = false;
            std::string evicted_seq = std::move(long_pool[drop].r.seq);
            float evicted_q = long_pool[drop].r.mean_q;
            uint64_t evicted_idx = long_pool[drop].orig_idx;
            long_pool[drop].r.seq.clear();
            long_pool[drop].r.seq.shrink_to_fit();
            long_free.push_back(drop);
            offer_to_short_pool(std::move(evicted_seq), evicted_q, evicted_idx);
        }
        while (short_bases > short_budget && short_heap.size() > 1) {
            uint32_t drop = short_heap.top().slot;
            uint64_t drop_len = short_pool[drop].r.seq.size();
            if (short_bases - drop_len < short_budget) break;
            short_heap.pop();
            short_bases -= drop_len;
            short_pool[drop].active = false;
            short_pool[drop].r.seq.clear();
            short_pool[drop].r.seq.shrink_to_fit();
            short_free.push_back(drop);
        }
        while (polish_bases > polish_budget && polish_heap.size() > 1) {
            uint32_t drop = polish_heap.top().slot;
            uint64_t drop_len = polish_pool[drop].r.seq.size();
            if (polish_bases - drop_len < polish_budget) break;
            polish_heap.pop();
            polish_bases -= drop_len;
            polish_pool[drop].active = false;
            polish_pool[drop].r.seq.clear();
            polish_pool[drop].r.seq.shrink_to_fit();
            polish_pool[drop].r.qual.clear();
            polish_pool[drop].r.qual.shrink_to_fit();
            polish_free.push_back(drop);
        }
    };

    uint64_t read_counter = 0;
    bool stop_early = false;

    auto process_record = [&](std::string& seq, std::string& qual) {
        if (seq.empty()) return;
        uint32_t len = static_cast<uint32_t>(seq.size());
        uint64_t gc = 0;
        for (char& c : seq) {
            if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
            if (c == 'G' || c == 'C') ++gc;
            else if (c != 'A' && c != 'T' && c != 'N') c = 'N';
        }

        double mean_q = 15.0;
        if (!qual.empty() && qual.size() == seq.size()) {
            double err_sum = 0.0;
            for (unsigned char c : qual) {
                err_sum += phred_err[c < 128 ? c : 127];
            }
            double mean_err = err_sum / static_cast<double>(len);
            if (mean_err < 1e-6) mean_err = 1e-6;
            mean_q = -10.0 * std::log10(mean_err);
        }

        uint64_t idx = read_counter++;
        stats.total_reads++;
        stats.total_bases += len;
        total_gc += gc;
        total_q_weighted += mean_q * len;
        if (len < min_len) min_len = len;
        if (len > max_len) max_len = len;
        all_lengths.push_back(len);

        if (cfg.min_read_q < 0.0 && !budgets_finalized && stats.total_bases >= 50ULL * 1000000ULL) {
            double rq = total_q_weighted / static_cast<double>(stats.total_bases);
            if (rq < 10.0) active_min_q = std::max(5.0, rq - 2.5);
        }
        if (mean_q < active_min_q) {
            if (budgets_finalized && max_input_bases > 0 && stats.total_bases >= max_input_bases) {
                stop_early = true;
            }
            return;
        }

        // 4. Small-plasmid rescue reservoir (accepts 700 bp .. 20 kb, even below min_read_len=1000)
        if (plasmid_budget > 0 && len >= 700 && len <= 20000) {
            uint64_t plkey = splitmix64(idx ^ 0xC3C3C3C3C3C3C3C3ULL);
            if (plasmid_bases < plasmid_budget || (!plasmid_heap.empty() && plkey < plasmid_heap.top().key)) {
                uint32_t slot;
                if (!plasmid_free.empty()) {
                    slot = plasmid_free.back();
                    plasmid_free.pop_back();
                } else {
                    slot = static_cast<uint32_t>(plasmid_pool.size());
                    plasmid_pool.emplace_back();
                }
                plasmid_pool[slot].r.seq = seq;
                plasmid_pool[slot].r.qual = qual;
                plasmid_pool[slot].r.mean_q = static_cast<float>(mean_q);
                plasmid_pool[slot].orig_idx = idx;
                plasmid_pool[slot].active = true;
                plasmid_heap.push({plkey, slot});
                plasmid_bases += len;

                while (plasmid_bases > plasmid_budget && plasmid_heap.size() > 1) {
                    uint32_t drop = plasmid_heap.top().slot;
                    uint64_t drop_len = plasmid_pool[drop].r.seq.size();
                    if (plasmid_bases - drop_len < plasmid_budget) break;
                    plasmid_heap.pop();
                    plasmid_bases -= drop_len;
                    plasmid_pool[drop].active = false;
                    plasmid_pool[drop].r.seq.clear();
                    plasmid_pool[drop].r.seq.shrink_to_fit();
                    plasmid_pool[drop].r.qual.clear();
                    plasmid_pool[drop].r.qual.shrink_to_fit();
                    plasmid_free.push_back(drop);
                }
            }
        }

        if (static_cast<int>(len) < cfg.min_read_len) {
            if (budgets_finalized && max_input_bases > 0 && stats.total_bases >= max_input_bases) {
                stop_early = true;
            }
            return;
        }

        stats.passed_reads++;
        stats.passed_bases += len;

        // Feed streaming k-mer estimator until 250 Mb sampled; if peak is low (noisy R9 or large
        // genome) or GC is extreme (<25% or >75%, where HPC collapses poly-A/T runs), adaptively
        // switch to 15-mers (disabling HPC for extreme AT/GC) over the next 350 Mb.
        if (!budgets_finalized && kmer_est) {
            kmer_est->add_read(seq);
            if (kmer_est->done()) {
                int valley = 0, peak = 0;
                uint64_t est_g = kmer_est->estimate(valley, peak);
                double gc_frac = (stats.total_bases > 0) ? (static_cast<double>(total_gc) / static_cast<double>(stats.total_bases)) : 0.5;
                bool extreme_gc = (gc_frac < 0.28 || gc_frac > 0.65);
                bool low_peak = (peak < 10);
                if (!kmer_est->extended() && (low_peak || extreme_gc)) {
                    kmer_est->extend_with_shorter_k(!extreme_gc);
                } else {
                    stats.kmer_est_k = kmer_est->current_k();
                    stats.kmer_est_valley = valley;
                    stats.kmer_est_peak = peak;
                    kmer_est->release();
                    kmer_est.reset();
                    apply_genome_size(est_g, true);
                    trim_heaps();
                }
            }
        }

        if (budgets_finalized && max_input_bases > 0 && stats.total_bases >= max_input_bases) {
            stop_early = true;
        }

        // 1. Assembly longest-read pool (cap length bonus at 50 kb so clean high-Q 50 kb reads
        // outrank noisy >80 kb fold-back/chimeric ultra-long reads).
        // Reads rejected or evicted from long_pool are offered to short_pool (1 kb .. 50 kb) so the
        // two pools stay strictly disjoint and deliver 100% of asm_budget without deduplication loss.
        uint32_t eff_len = std::min<uint32_t>(len, 50000u);
        uint64_t lscore = (static_cast<uint64_t>(eff_len) << 16) | static_cast<uint64_t>(std::min(65535.0, mean_q * 100.0));
        if (long_bases < long_budget || (!long_heap.empty() && lscore > long_heap.top().score)) {
            uint32_t slot;
            if (!long_free.empty()) {
                slot = long_free.back();
                long_free.pop_back();
            } else {
                slot = static_cast<uint32_t>(long_pool.size());
                long_pool.emplace_back();
            }
            long_pool[slot].r.seq = seq;
            long_pool[slot].r.qual.clear();
            long_pool[slot].r.mean_q = static_cast<float>(mean_q);
            long_pool[slot].orig_idx = idx;
            long_pool[slot].active = true;
            long_heap.push({lscore, slot});
            long_bases += len;

            while (long_bases > long_budget && long_heap.size() > 1) {
                uint32_t drop = long_heap.top().slot;
                uint64_t drop_len = long_pool[drop].r.seq.size();
                if (long_bases - drop_len < long_budget) break;
                long_heap.pop();
                long_bases -= drop_len;
                long_pool[drop].active = false;
                std::string evicted_seq = std::move(long_pool[drop].r.seq);
                float evicted_q = long_pool[drop].r.mean_q;
                uint64_t evicted_idx = long_pool[drop].orig_idx;
                long_pool[drop].r.seq.clear();
                long_pool[drop].r.seq.shrink_to_fit();
                long_free.push_back(drop);
                offer_to_short_pool(std::move(evicted_seq), evicted_q, evicted_idx);
            }
        } else if (short_budget > 0 && len <= 50000) {
            std::string copy_seq = seq;
            offer_to_short_pool(std::move(copy_seq), static_cast<float>(mean_q), idx);
        }

        // 3. Polishing uniform reservoir
        if (cfg.polish_rounds != 0 && polish_budget > 0) {
            uint64_t pkey = splitmix64(idx ^ 0x5A5A5A5A5A5A5A5AULL);
            if (polish_bases < polish_budget || (!polish_heap.empty() && pkey < polish_heap.top().key)) {
                uint32_t slot;
                if (!polish_free.empty()) {
                    slot = polish_free.back();
                    polish_free.pop_back();
                } else {
                    slot = static_cast<uint32_t>(polish_pool.size());
                    polish_pool.emplace_back();
                }
                polish_pool[slot].r.seq = std::move(seq);
                polish_pool[slot].r.qual = std::move(qual);
                polish_pool[slot].r.mean_q = static_cast<float>(mean_q);
                polish_pool[slot].orig_idx = idx;
                polish_pool[slot].active = true;
                polish_heap.push({pkey, slot});
                polish_bases += len;

                while (polish_bases > polish_budget && polish_heap.size() > 1) {
                    uint32_t drop = polish_heap.top().slot;
                    uint64_t drop_len = polish_pool[drop].r.seq.size();
                    if (polish_bases - drop_len < polish_budget) break;
                    polish_heap.pop();
                    polish_bases -= drop_len;
                    polish_pool[drop].active = false;
                    polish_pool[drop].r.seq.clear();
                    polish_pool[drop].r.seq.shrink_to_fit();
                    polish_pool[drop].r.qual.clear();
                    polish_pool[drop].r.qual.shrink_to_fit();
                    polish_free.push_back(drop);
                }
            }
        }
    };

    std::string line, seq, qual;
    for (const auto& path : cfg.input_files) {
        if (stop_early) break;
        FastGzReader reader(path);
        if (!reader.ok()) {
            std::cerr << "[kopeka] ERROR: cannot open input file: " << path << "\n";
            return false;
        }

        if (!reader.next_line(line)) continue;
        while (!stop_early) {
            if (line.empty()) {
                if (!reader.next_line(line)) break;
                continue;
            }
            if (line[0] == '@') {
                if (!reader.next_line(seq)) break;
                std::string plus;
                if (!reader.next_line(plus)) break;
                if (!reader.next_line(qual)) break;
                process_record(seq, qual);
                if (!reader.next_line(line)) break;
            } else if (line[0] == '>') {
                seq.clear();
                qual.clear();
                bool has_next = false;
                while (reader.next_line(line)) {
                    if (!line.empty() && (line[0] == '>' || line[0] == '@')) {
                        has_next = true;
                        break;
                    }
                    seq.append(line);
                }
                process_record(seq, qual);
                if (!has_next) break;
            } else {
                if (!reader.next_line(line)) break;
            }
        }
    }

    // If EOF reached before sampling finished, finalize genome size estimate now
    if (!budgets_finalized && kmer_est) {
        int valley = 0, peak = 0;
        uint64_t est_g = kmer_est->estimate(valley, peak);
        stats.kmer_est_k = kmer_est->current_k();
        stats.kmer_est_valley = valley;
        stats.kmer_est_peak = peak;
        kmer_est->release();
        kmer_est.reset();
        apply_genome_size(est_g, true);
        trim_heaps();
    }

    if (stats.total_reads == 0) {
        std::cerr << "[kopeka] ERROR: no reads found in input files\n";
        return false;
    }

    stats.min_len = (min_len == UINT32_MAX) ? 0 : min_len;
    stats.max_len = max_len;
    stats.mean_len = static_cast<double>(stats.total_bases) / static_cast<double>(stats.total_reads);
    stats.gc_percent = 100.0 * static_cast<double>(total_gc) / static_cast<double>(stats.total_bases);
    stats.mean_q = total_q_weighted / static_cast<double>(stats.total_bases);
    stats.qprof = QualityProfile::from_mean_q(stats.mean_q);
    stats.n50 = compute_n50(all_lengths, stats.total_bases);

    // Collect deduplicated assembly reads
    std::unordered_set<uint64_t> seen_orig;
    seen_orig.reserve(long_pool.size() + short_pool.size());
    asm_reads.clear();
    asm_reads.reserve(long_pool.size() + short_pool.size());

    std::vector<uint32_t> asm_lens;
    for (auto& s : long_pool) {
        if (!s.active) continue;
        if (seen_orig.insert(s.orig_idx).second) {
            asm_lens.push_back(static_cast<uint32_t>(s.r.seq.size()));
            stats.asm_bases += s.r.seq.size();
            asm_reads.push_back(std::move(s.r));
        }
    }
    for (auto& s : short_pool) {
        if (!s.active) continue;
        if (seen_orig.insert(s.orig_idx).second) {
            asm_lens.push_back(static_cast<uint32_t>(s.r.seq.size()));
            stats.asm_bases += s.r.seq.size();
            asm_reads.push_back(std::move(s.r));
        }
    }

    std::sort(asm_reads.begin(), asm_reads.end(), [](const Read& a, const Read& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.mean_q > b.mean_q;
    });
    for (uint32_t i = 0; i < asm_reads.size(); ++i) {
        asm_reads[i].id = i;
    }
    stats.asm_reads = asm_reads.size();
    stats.asm_n50 = compute_n50(asm_lens, stats.asm_bases);

    polish_reads.clear();
    polish_reads.reserve(polish_pool.size());
    for (auto& s : polish_pool) {
        if (!s.active) continue;
        stats.polish_bases += s.r.seq.size();
        polish_reads.push_back(std::move(s.r));
    }
    for (uint32_t i = 0; i < polish_reads.size(); ++i) {
        polish_reads[i].id = i;
    }
    stats.polish_reads = polish_reads.size();

    plasmid_reads.clear();
    plasmid_reads.reserve(plasmid_pool.size());
    for (auto& s : plasmid_pool) {
        if (!s.active) continue;
        plasmid_reads.push_back(std::move(s.r));
    }
    for (uint32_t i = 0; i < plasmid_reads.size(); ++i) {
        plasmid_reads[i].id = i;
    }

    return !asm_reads.empty();
}

} // namespace kopeka
