#include "overlap.hpp"

#include "minimap.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

namespace kopeka {

namespace {

double now_sec() {
    using clk = std::chrono::steady_clock;
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

} // namespace

void find_overlaps_and_trim(
    const Config& cfg,
    const InputStats& in_stats,
    std::vector<Read>& asm_reads,
    std::vector<Overlap>& dovetails,
    std::vector<uint32_t>& contained_count_per_read,
    OverlapStats& stats,
    double& overlap_sec,
    double& trim_sec
) {
    double t0 = now_sec();
    const uint32_t n_reads = static_cast<uint32_t>(asm_reads.size());
    dovetails.clear();
    contained_count_per_read.assign(n_reads, 0);
    if (n_reads < 2) {
        overlap_sec = now_sec() - t0;
        trim_sec = 0.0;
        return;
    }

    // Configure minimap2 for all-vs-all ONT overlapping
    mm_verbose = 0;
    mm_idxopt_t iopt;
    mm_mapopt_t mopt;
    mm_set_opt(nullptr, &iopt, &mopt);
    mm_set_opt("ava-ont", &iopt, &mopt);

    // Use continuous quality-adaptive (k, w, min_chain_score) from QualityProfile
    const QualityProfile& qp = in_stats.qprof;
    iopt.k = qp.overlap_k;
    iopt.w = qp.overlap_w;
    stats.mm_k = iopt.k;
    stats.mm_w = iopt.w;

    mopt.flag |= MM_F_ALL_CHAINS | MM_F_NO_DIAG | MM_F_NO_DUAL | MM_F_NO_LJOIN;
    mopt.min_chain_score = qp.overlap_min_chain;
    mopt.pri_ratio = 0.0f;
    mopt.max_chain_skip = 25;
    mopt.max_chain_iter = 500;
    mopt.bw = mopt.bw_long = 2000;
    mopt.occ_dist = 0;
    mopt.max_mid_occ = 150;
    mopt.min_mid_occ = 50;
    mopt.cap_kalloc = 32000000; // 32 MB per thread to keep peak RSS low

    // Build zero-padded 8-digit names so strcmp matches integer order for MM_F_NO_DUAL
    std::vector<std::string> names(n_reads);
    std::vector<const char*> seq_ptrs(n_reads);
    std::vector<const char*> name_ptrs(n_reads);
    for (uint32_t i = 0; i < n_reads; ++i) {
        char buf[16];
        std::snprintf(buf, sizeof(buf), "%08u", i);
        names[i] = buf;
        seq_ptrs[i] = asm_reads[i].seq.c_str();
        name_ptrs[i] = names[i].c_str();
    }

    mm_idx_t* mi = mm_idx_str(
        iopt.w, iopt.k,
        (iopt.flag & MM_I_HPC) ? 1 : 0,
        iopt.bucket_bits,
        static_cast<int>(n_reads),
        seq_ptrs.data(),
        name_ptrs.data()
    );
    mm_mapopt_update(&mopt, mi);

    // Parallel all-vs-all mapping (also detects reverse-complement self-hits = fold-back chimeras)
    int n_threads = std::max(1, cfg.threads);
    std::vector<std::vector<Overlap>> thread_ovlps(n_threads);
    std::vector<uint8_t> is_foldback(n_reads, 0);
    std::atomic<uint32_t> next_idx{0};

    auto worker = [&](int tid_worker) {
        mm_tbuf_t* tbuf = mm_tbuf_init();
        auto& local = thread_ovlps[tid_worker];
        local.reserve(65536);

        constexpr uint32_t CHUNK = 32;
        while (true) {
            uint32_t start = next_idx.fetch_add(CHUNK, std::memory_order_relaxed);
            if (start >= n_reads) break;
            uint32_t end = std::min(start + CHUNK, n_reads);

            for (uint32_t qid = start; qid < end; ++qid) {
                int qlen = static_cast<int>(asm_reads[qid].seq.size());
                int n_reg = 0;
                mm_reg1_t* regs = mm_map(
                    mi, qlen, seq_ptrs[qid], &n_reg, tbuf, &mopt, name_ptrs[qid]
                );

                for (int r = 0; r < n_reg; ++r) {
                    const mm_reg1_t& reg = regs[r];
                    uint32_t tid = static_cast<uint32_t>(reg.rid);
                    if (tid == qid) {
                        // Reverse-complement self-alignment covering >= 40% of the read (>= 1000 bp)
                        // indicates a true fold-back/hairpin chimera, without discarding long reads
                        // that merely span a local genomic inverted repeat or palindrome.
                        uint32_t self_span = static_cast<uint32_t>(reg.qe - reg.qs);
                        if (reg.rev && self_span >= 1000 && reg.mlen >= 200 &&
                            static_cast<uint64_t>(self_span) * 5ULL >= static_cast<uint64_t>(qlen) * 2ULL) {
                            is_foldback[qid] = 1;
                        }
                        free(reg.p);
                        continue;
                    }
                    uint32_t tlen = static_cast<uint32_t>(asm_reads[tid].seq.size());
                    uint32_t qspan = static_cast<uint32_t>(reg.qe - reg.qs);
                    uint32_t tspan = static_cast<uint32_t>(reg.re - reg.rs);
                    uint32_t ovlp_span = std::min(qspan, tspan);
                    uint32_t min_len_pair = std::min(static_cast<uint32_t>(qlen), tlen);
                    uint32_t min_ovlp_eff = std::min(
                        static_cast<uint32_t>(cfg.min_ovlp),
                        std::max(500u, min_len_pair / 2)
                    );

                    if (ovlp_span >= min_ovlp_eff &&
                        reg.mlen >= cfg.min_match &&
                        reg.blen > 0 &&
                        static_cast<double>(reg.mlen) / static_cast<double>(reg.blen) >= cfg.min_iden) {
                        Overlap ov;
                        ov.qid = qid;
                        ov.qlen = static_cast<uint32_t>(qlen);
                        ov.qs = static_cast<uint32_t>(reg.qs);
                        ov.qe = static_cast<uint32_t>(reg.qe);
                        ov.tid = tid;
                        ov.tlen = tlen;
                        ov.ts = static_cast<uint32_t>(reg.rs);
                        ov.te = static_cast<uint32_t>(reg.re);
                        ov.rev = static_cast<uint8_t>(reg.rev);
                        ov.mlen = static_cast<uint32_t>(reg.mlen);
                        ov.blen = static_cast<uint32_t>(reg.blen);
                        local.push_back(ov);
                    }
                    free(reg.p);
                }
                free(regs);
            }
        }
        mm_tbuf_destroy(tbuf);
    };

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t) {
        threads.emplace_back(worker, t);
    }
    for (auto& th : threads) th.join();

    mm_idx_destroy(mi);

    // Merge thread-local overlaps
    size_t total_raw = 0;
    for (const auto& v : thread_ovlps) total_raw += v.size();
    std::vector<Overlap> raw_ovlps;
    raw_ovlps.reserve(total_raw);
    for (auto& v : thread_ovlps) {
        raw_ovlps.insert(raw_ovlps.end(), v.begin(), v.end());
        v.clear();
        v.shrink_to_fit();
    }
    stats.raw_overlaps = raw_ovlps.size();
    overlap_sec = now_sec() - t0;

    // -------------------------------------------------------------------------
    // Stage 2b: Miniasm-style Read Trimming & Chimera Filtering
    // -------------------------------------------------------------------------
    double t1 = now_sec();

    // Build sweep-line coverage intervals per read
    // Event encoding: (pos << 1) | (is_end ? 0 : 1) so starts sort after ends? Actually end=0, start=1
    // Wait: if an interval ends at x and another starts at x, we want coverage to stay continuous,
    // so process START (+1) before END (-1) at the same position: start=0, end=1.
    std::vector<std::vector<uint64_t>> events(n_reads);
    for (const auto& ov : raw_ovlps) {
        if (is_foldback[ov.qid] || is_foldback[ov.tid]) continue;
        events[ov.qid].push_back((static_cast<uint64_t>(ov.qs) << 1) | 0ULL);
        events[ov.qid].push_back((static_cast<uint64_t>(ov.qe) << 1) | 1ULL);
        events[ov.tid].push_back((static_cast<uint64_t>(ov.ts) << 1) | 0ULL);
        events[ov.tid].push_back((static_cast<uint64_t>(ov.te) << 1) | 1ULL);
    }

    std::vector<uint32_t> trim_s(n_reads, 0);
    std::vector<uint32_t> trim_e(n_reads, 0);
    std::vector<uint8_t> read_ok(n_reads, 0);

    for (uint32_t i = 0; i < n_reads; ++i) {
        auto& ev = events[i];
        if (ev.empty()) continue;
        std::sort(ev.begin(), ev.end());

        int cov = 0;
        uint32_t cur_s = 0;
        bool in_seg = false;
        uint32_t best_s = 0, best_e = 0;

        for (uint64_t e : ev) {
            uint32_t pos = static_cast<uint32_t>(e >> 1);
            bool is_end = (e & 1ULL) != 0;
            if (!is_end) {
                ++cov;
                if (!in_seg && cov >= cfg.min_span) {
                    in_seg = true;
                    cur_s = pos;
                }
            } else {
                --cov;
                if (in_seg && cov < cfg.min_span) {
                    in_seg = false;
                    if (pos - cur_s > best_e - best_s) {
                        best_s = cur_s;
                        best_e = pos;
                    }
                }
            }
        }
        ev.clear();
        ev.shrink_to_fit();

        uint32_t tlen = best_e - best_s;
        if (tlen >= static_cast<uint32_t>(cfg.min_read_len)) {
            trim_s[i] = best_s;
            trim_e[i] = best_e;
            read_ok[i] = 1;
            stats.trimmed_reads++;
        }
    }

    // Apply trimming to read sequences
    for (uint32_t i = 0; i < n_reads; ++i) {
        if (read_ok[i]) {
            asm_reads[i].seq = asm_reads[i].seq.substr(trim_s[i], trim_e[i] - trim_s[i]);
        } else {
            asm_reads[i].seq.clear();
        }
    }

    // Project overlaps onto trimmed read coordinates and classify containments vs dovetails
    std::vector<uint8_t> contained(n_reads, 0);
    std::vector<Overlap> projected;
    projected.reserve(raw_ovlps.size());

    for (const auto& ov : raw_ovlps) {
        if (!read_ok[ov.qid] || !read_ok[ov.tid]) continue;

        uint32_t q_ts = trim_s[ov.qid], q_te = trim_e[ov.qid];
        uint32_t t_ts = trim_s[ov.tid], t_te = trim_e[ov.tid];

        // Check overlap with trimmed intervals
        if (ov.qe <= q_ts || ov.qs >= q_te || ov.te <= t_ts || ov.ts >= t_te) continue;

        int64_t qs = static_cast<int64_t>(ov.qs);
        int64_t qe = static_cast<int64_t>(ov.qe);
        int64_t ts = static_cast<int64_t>(ov.ts);
        int64_t te = static_cast<int64_t>(ov.te);

        // Clip left/right on query
        if (qs < static_cast<int64_t>(q_ts)) {
            int64_t d = static_cast<int64_t>(q_ts) - qs;
            qs = q_ts;
            if (!ov.rev) ts += d; else te -= d;
        }
        if (qe > static_cast<int64_t>(q_te)) {
            int64_t d = qe - static_cast<int64_t>(q_te);
            qe = q_te;
            if (!ov.rev) te -= d; else ts += d;
        }
        // Clip left/right on target
        if (ts < static_cast<int64_t>(t_ts)) {
            int64_t d = static_cast<int64_t>(t_ts) - ts;
            ts = t_ts;
            if (!ov.rev) qs += d; else qe -= d;
        }
        if (te > static_cast<int64_t>(t_te)) {
            int64_t d = te - static_cast<int64_t>(t_te);
            te = t_te;
            if (!ov.rev) qe -= d; else qs += d;
        }

        if (qe <= qs || te <= ts) continue;

        uint32_t n_ql = q_te - q_ts;
        uint32_t n_tl = t_te - t_ts;
        uint32_t n_qs = static_cast<uint32_t>(qs - q_ts);
        uint32_t n_qe = static_cast<uint32_t>(qe - q_ts);
        uint32_t n_ts = static_cast<uint32_t>(ts - t_ts);
        uint32_t n_te = static_cast<uint32_t>(te - t_ts);

        uint32_t qspan = n_qe - n_qs;
        uint32_t tspan = n_te - n_ts;
        uint32_t ovlp_len = std::min(qspan, tspan);
        uint32_t min_len_pair = std::min(n_ql, n_tl);
        uint32_t min_ovlp_eff = std::min(
            static_cast<uint32_t>(cfg.min_ovlp),
            std::max(500u, min_len_pair / 2)
        );
        if (ovlp_len < min_ovlp_eff) continue;

        // Compute overhangs
        uint32_t oh_l, oh_r;
        if (!ov.rev) {
            oh_l = std::min(n_qs, n_ts);
            oh_r = std::min(n_ql - n_qe, n_tl - n_te);
        } else {
            oh_l = std::min(n_qs, n_tl - n_te);
            oh_r = std::min(n_ql - n_qe, n_ts);
        }

        uint32_t max_hang = static_cast<uint32_t>(cfg.max_hang);
        if (oh_l > max_hang || oh_r > max_hang) continue;
        if (static_cast<double>(ovlp_len) < cfg.int_frac * static_cast<double>(ovlp_len + oh_l + oh_r)) {
            continue;
        }

        // Check containment
        constexpr uint32_t CONT_FUZZ = 100;
        bool q_in_t = false, t_in_q = false;
        if (!ov.rev) {
            if (n_qs <= n_ts + CONT_FUZZ && (n_ql - n_qe) <= (n_tl - n_te) + CONT_FUZZ) q_in_t = true;
            if (n_ts <= n_qs + CONT_FUZZ && (n_tl - n_te) <= (n_ql - n_qe) + CONT_FUZZ) t_in_q = true;
        } else {
            if (n_qs <= (n_tl - n_te) + CONT_FUZZ && (n_ql - n_qe) <= n_ts + CONT_FUZZ) q_in_t = true;
            if ((n_tl - n_te) <= n_qs + CONT_FUZZ && n_ts <= (n_ql - n_qe) + CONT_FUZZ) t_in_q = true;
        }

        if (q_in_t && t_in_q) {
            // Nearly identical length: contain the shorter (or higher id)
            if (n_ql < n_tl || (n_ql == n_tl && ov.qid > ov.tid)) {
                contained[ov.qid] = 1;
                contained_count_per_read[ov.tid]++;
            } else {
                contained[ov.tid] = 1;
                contained_count_per_read[ov.qid]++;
            }
            continue;
        } else if (q_in_t) {
            contained[ov.qid] = 1;
            contained_count_per_read[ov.tid]++;
            continue;
        } else if (t_in_q) {
            contained[ov.tid] = 1;
            contained_count_per_read[ov.qid]++;
            continue;
        }

        // Valid dovetail candidate
        Overlap nov = ov;
        nov.qlen = n_ql;
        nov.qs = n_qs;
        nov.qe = n_qe;
        nov.tlen = n_tl;
        nov.ts = n_ts;
        nov.te = n_te;
        projected.push_back(nov);
    }

    for (uint32_t i = 0; i < n_reads; ++i) {
        if (read_ok[i] && contained[i]) {
            stats.contained_reads++;
        }
    }

    // Keep only dovetails between non-contained reads
    dovetails.reserve(projected.size());
    for (const auto& ov : projected) {
        if (!contained[ov.qid] && !contained[ov.tid]) {
            dovetails.push_back(ov);
        }
    }
    stats.dovetail_overlaps = dovetails.size();
    trim_sec = now_sec() - t1;
}

} // namespace kopeka
