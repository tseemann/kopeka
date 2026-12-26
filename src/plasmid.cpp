#include "plasmid.hpp"
#include "minimap.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace kopeka {

namespace {

inline int base_to_idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char idx_to_base(int i) {
    static constexpr char LUT[4] = {'A', 'C', 'G', 'T'};
    return LUT[i & 3];
}

inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

inline uint32_t pack_ins(const char* s, uint32_t len) {
    uint32_t key = (len << 28);
    for (uint32_t i = 0; i < len; ++i) {
        int b = base_to_idx(s[i]);
        if (b < 0) return 0;
        key |= (static_cast<uint32_t>(b) << (2 * i));
    }
    return key;
}

inline void unpack_ins(uint32_t key, std::string& out) {
    uint32_t len = key >> 28;
    for (uint32_t i = 0; i < len; ++i) {
        out.push_back(idx_to_base((key >> (2 * i)) & 3u));
    }
}

struct MiniPosPileup {
    uint32_t w[5] = {0, 0, 0, 0, 0};
    uint32_t cov = 0;
    uint32_t ins_key[2] = {0, 0};
    uint32_t ins_w[2] = {0, 0};

    inline void add_ins(uint32_t key, uint32_t weight) {
        if (key == 0) return;
        if (ins_key[0] == key) { ins_w[0] += weight; return; }
        if (ins_key[1] == key) {
            ins_w[1] += weight;
            if (ins_w[1] > ins_w[0]) {
                std::swap(ins_key[0], ins_key[1]);
                std::swap(ins_w[0], ins_w[1]);
            }
            return;
        }
        if (ins_key[0] == 0) { ins_key[0] = key; ins_w[0] = weight; return; }
        if (ins_key[1] == 0) { ins_key[1] = key; ins_w[1] = weight; return; }
        if (weight > ins_w[1]) {
            ins_key[1] = key;
            ins_w[1] = weight - ins_w[1];
        } else {
            ins_w[1] -= weight;
            if (ins_w[1] == 0) ins_key[1] = 0;
        }
    }
};

uint64_t merged_span(std::vector<std::pair<uint32_t, uint32_t>>& ivs) {
    if (ivs.empty()) return 0;
    std::sort(ivs.begin(), ivs.end());
    uint64_t cov = 0;
    uint32_t cs = ivs[0].first, ce = ivs[0].second;
    for (size_t k = 1; k < ivs.size(); ++k) {
        if (ivs[k].first <= ce) {
            if (ivs[k].second > ce) ce = ivs[k].second;
        } else {
            cov += (ce - cs);
            cs = ivs[k].first;
            ce = ivs[k].second;
        }
    }
    cov += (ce - cs);
    return cov;
}

// Single-contig fast CIGAR-pileup polish (with optional circular origin padding)
double polish_single_contig(
    std::string& seq,
    bool circular,
    const std::vector<const Read*>& reads,
    double mean_q,
    int rounds
) {
    if (seq.size() < 200 || reads.empty() || rounds <= 0) return 0.0;
    double mean_depth = 0.0;

    mm_idxopt_t iopt;
    mm_mapopt_t mopt;
    mm_set_opt(nullptr, &iopt, &mopt);
    if (mean_q >= 26.0) {
        mm_set_opt("map-hifi", &iopt, &mopt);
        iopt.k = 15;
        iopt.w = 10;
    } else if (mean_q >= 15.0) {
        mm_set_opt("lr:hq", &iopt, &mopt);
        iopt.k = 15;
        iopt.w = 10;
    } else {
        mm_set_opt("map-ont", &iopt, &mopt);
    }
    mopt.flag |= MM_F_CIGAR | MM_F_NO_PRINT_2ND;
    mopt.best_n = 1;
    mopt.bw = 200;
    mopt.bw_long = 500;
    mopt.min_chain_score = 40;
    mopt.min_dp_max = 60;
    mopt.cap_kalloc = 16000000;

    mm_tbuf_t* tbuf = mm_tbuf_init();
    char ins_buf[16];

    for (int round = 0; round < rounds; ++round) {
        uint32_t L = static_cast<uint32_t>(seq.size());
        uint32_t pad = (circular && L >= 500) ? std::min(L, 3000u) : 0u;
        std::string target = seq;
        if (pad > 0) target.append(seq, 0, pad);
        const uint32_t tlen = static_cast<uint32_t>(target.size());

        const char* tptr = target.c_str();
        mm_idx_t* mi = mm_idx_str(iopt.w, iopt.k, (iopt.flag & MM_I_HPC) ? 1 : 0, 10, 1, &tptr, nullptr);
        mm_mapopt_update(&mopt, mi);

        std::vector<MiniPosPileup> pileup(tlen);

        for (const Read* rd : reads) {
            int qlen = static_cast<int>(rd->seq.size());
            int n_reg = 0;
            mm_reg1_t* regs = mm_map(mi, qlen, rd->seq.c_str(), &n_reg, tbuf, &mopt, nullptr);

            for (int r = 0; r < n_reg; ++r) {
                const mm_reg1_t& reg = regs[r];
                if (reg.id == reg.parent && reg.p != nullptr && reg.p->n_cigar > 0 && reg.blen >= 250) {
                    bool rev = (reg.rev != 0);
                    bool has_qual = (rd->qual.size() == rd->seq.size());
                    uint32_t rpos = static_cast<uint32_t>(reg.rs);
                    int32_t qpos = rev ? (reg.qe - 1) : reg.qs;
                    int32_t qstep = rev ? -1 : 1;

                    for (uint32_t ci = 0; ci < reg.p->n_cigar; ++ci) {
                        uint32_t op = reg.p->cigar[ci] & 0xfu;
                        uint32_t len = reg.p->cigar[ci] >> 4;
                        if (op == MM_CIGAR_MATCH || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (rpos < tlen && qpos >= 0 && qpos < qlen) {
                                    char bc = rev ? comp_base(rd->seq[qpos]) : rd->seq[qpos];
                                    int bi = base_to_idx(bc);
                                    if (bi >= 0) {
                                        uint32_t w = 2;
                                        if (has_qual) {
                                            int qv = static_cast<int>(static_cast<unsigned char>(rd->qual[qpos])) - 33;
                                            qv = std::max(1, std::min(40, qv));
                                            w = static_cast<uint32_t>(1 + (qv >> 2));
                                        }
                                        pileup[rpos].w[bi] += w;
                                        pileup[rpos].cov += 1;
                                    }
                                }
                                ++rpos;
                                qpos += qstep;
                            }
                        } else if (op == MM_CIGAR_DEL) {
                            uint32_t dw = static_cast<uint32_t>(
                                std::max(1, std::min(11, 1 + (static_cast<int>(rd->mean_q) >> 2)))
                            );
                            for (uint32_t k = 0; k < len; ++k) {
                                if (rpos < tlen) {
                                    pileup[rpos].w[4] += dw;
                                    pileup[rpos].cov += 1;
                                }
                                ++rpos;
                            }
                        } else if (op == MM_CIGAR_INS) {
                            if (len >= 1 && len <= 14 && rpos > 0 && rpos <= tlen) {
                                uint32_t wsum = 0;
                                bool valid = true;
                                for (uint32_t k = 0; k < len; ++k) {
                                    int32_t qp = qpos + static_cast<int32_t>(k) * qstep;
                                    if (qp < 0 || qp >= qlen) { valid = false; break; }
                                    char bc = rev ? comp_base(rd->seq[qp]) : rd->seq[qp];
                                    if (base_to_idx(bc) < 0) { valid = false; break; }
                                    ins_buf[k] = bc;
                                    if (has_qual) {
                                        int qv = static_cast<int>(static_cast<unsigned char>(rd->qual[qp])) - 33;
                                        qv = std::max(1, std::min(40, qv));
                                        wsum += static_cast<uint32_t>(1 + (qv >> 2));
                                    } else {
                                        wsum += 2;
                                    }
                                }
                                if (valid) {
                                    uint32_t key = pack_ins(ins_buf, len);
                                    uint32_t iw = std::max(1u, wsum / len);
                                    pileup[rpos - 1].add_ins(key, iw);
                                }
                            }
                            qpos += static_cast<int32_t>(len) * qstep;
                        } else if (op == MM_CIGAR_SOFTCLIP) {
                            qpos += static_cast<int32_t>(len) * qstep;
                        } else if (op == MM_CIGAR_N_SKIP) {
                            rpos += len;
                        }
                    }
                }
                free(reg.p);
            }
            free(regs);
        }

        mm_idx_destroy(mi);

        if (pad > 0) {
            for (uint32_t k = 0; k < pad; ++k) {
                for (int b = 0; b < 5; ++b) pileup[k].w[b] += pileup[L + k].w[b];
                pileup[k].cov += pileup[L + k].cov;
                if (pileup[L + k].ins_key[0]) pileup[k].add_ins(pileup[L + k].ins_key[0], pileup[L + k].ins_w[0]);
                if (pileup[L + k].ins_key[1]) pileup[k].add_ins(pileup[L + k].ins_key[1], pileup[L + k].ins_w[1]);
            }
        }

        std::string next_seq;
        next_seq.reserve(L + 64);
        uint64_t cov_sum = 0;
        for (uint32_t p = 0; p < L; ++p) {
            const auto& pp = pileup[p];
            cov_sum += pp.cov;
            uint32_t tot_w = pp.w[0] + pp.w[1] + pp.w[2] + pp.w[3] + pp.w[4];
            if (pp.cov < 2 || tot_w == 0) {
                next_seq.push_back(seq[p]);
            } else {
                int best_b = 0;
                uint32_t best_w = pp.w[0];
                for (int b = 1; b < 5; ++b) {
                    if (pp.w[b] > best_w) { best_w = pp.w[b]; best_b = b; }
                }
                if (best_b < 4) next_seq.push_back(idx_to_base(best_b));
            }
            if (pp.cov >= 3 && tot_w > 0 && pp.ins_key[0] != 0) {
                uint32_t bk = (pp.ins_w[1] > pp.ins_w[0]) ? pp.ins_key[1] : pp.ins_key[0];
                uint32_t bw = (pp.ins_w[1] > pp.ins_w[0]) ? pp.ins_w[1] : pp.ins_w[0];
                if (bw * 2 > tot_w) unpack_ins(bk, next_seq);
            }
        }
        seq = std::move(next_seq);
        mean_depth = (L > 0) ? (static_cast<double>(cov_sum) / static_cast<double>(L)) : 0.0;
    }

    mm_tbuf_destroy(tbuf);
    return mean_depth;
}

// Map a list of reads against `target_seq` (or `target_seq + target_seq` if circular_check).
// Recruits reads with high query coverage and counts reads spanning the circular junction L.
void recruit_reads_to_seed(
    const std::string& seed,
    bool doubled_target,
    const std::vector<const Read*>& pool,
    const std::vector<uint8_t>& active,
    double mean_q,
    int n_threads,
    double min_qcov_frac,
    std::vector<uint32_t>& recruited_indices,
    int& spanning_reads
) {
    recruited_indices.clear();
    spanning_reads = 0;
    const uint32_t L = static_cast<uint32_t>(seed.size());
    if (L < 400 || pool.empty()) return;

    std::string target = seed;
    if (doubled_target) {
        target.reserve(2 * L);
        target.append(seed);
    }

    mm_idxopt_t iopt;
    mm_mapopt_t mopt;
    mm_set_opt(nullptr, &iopt, &mopt);
    if (mean_q >= 26.0) {
        mm_set_opt("map-hifi", &iopt, &mopt);
        iopt.k = 15;
        iopt.w = 10;
    } else if (mean_q >= 15.0) {
        mm_set_opt("lr:hq", &iopt, &mopt);
        iopt.k = 15;
        iopt.w = 10;
    } else {
        mm_set_opt("map-ont", &iopt, &mopt);
    }
    mopt.flag |= MM_F_NO_PRINT_2ND;
    mopt.best_n = 2;
    mopt.min_chain_score = 40;
    mopt.cap_kalloc = 16000000;

    const char* tptr = target.c_str();
    mm_idx_t* mi = mm_idx_str(iopt.w, iopt.k, (iopt.flag & MM_I_HPC) ? 1 : 0, 10, 1, &tptr, nullptr);
    mm_mapopt_update(&mopt, mi);

    const uint32_t n = static_cast<uint32_t>(pool.size());
    std::vector<uint8_t> hit_flag(n, 0);
    std::atomic<uint32_t> next_idx{0};
    std::atomic<int> span_cnt{0};
    const uint32_t margin = std::min(100u, L / 8);

    auto worker = [&]() {
        mm_tbuf_t* tbuf = mm_tbuf_init();
        std::vector<std::pair<uint32_t, uint32_t>> ivs;
        constexpr uint32_t CHUNK = 128;
        while (true) {
            uint32_t start = next_idx.fetch_add(CHUNK, std::memory_order_relaxed);
            if (start >= n) break;
            uint32_t end = std::min(start + CHUNK, n);
            for (uint32_t i = start; i < end; ++i) {
                if (!active[i]) continue;
                const Read* rd = pool[i];
                int qlen = static_cast<int>(rd->seq.size());
                int n_reg = 0;
                mm_reg1_t* regs = mm_map(mi, qlen, rd->seq.c_str(), &n_reg, tbuf, &mopt, nullptr);

                ivs.clear();
                bool spans = false;
                for (int r = 0; r < n_reg; ++r) {
                    const mm_reg1_t& reg = regs[r];
                    if (reg.blen >= 200 && static_cast<double>(reg.mlen) / reg.blen >= 0.25) {
                        ivs.push_back({static_cast<uint32_t>(reg.qs), static_cast<uint32_t>(reg.qe)});
                        if (doubled_target &&
                            static_cast<uint32_t>(reg.rs) + margin <= L &&
                            static_cast<uint32_t>(reg.re) >= L + margin) {
                            spans = true;
                        }
                    }
                    free(reg.p);
                }
                free(regs);

                uint64_t cov = merged_span(ivs);
                // Require high coverage of the read (or of the plasmid if read is a concatemer)
                double denom = static_cast<double>(std::min<uint32_t>(static_cast<uint32_t>(qlen), L));
                if (static_cast<double>(cov) >= min_qcov_frac * denom) {
                    hit_flag[i] = 1;
                    if (spans) span_cnt.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
        mm_tbuf_destroy(tbuf);
    };

    int nt = std::max(1, std::min(n_threads, 8));
    std::vector<std::thread> threads;
    threads.reserve(nt);
    for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();

    mm_idx_destroy(mi);

    for (uint32_t i = 0; i < n; ++i) {
        if (hit_flag[i]) recruited_indices.push_back(i);
    }
    spanning_reads = span_cnt.load();
}

} // namespace

// Detects and trims any circular end-overhang or tandem duplication (2x, 3x concatemer)
// using minimap2 self-alignment. Returns true if trimmed (and sets circular = true).
bool trim_tandem_and_overhang(std::string& seq, bool& circular) {
    bool trimmed_any = false;

    for (int iter = 0; iter < 3; ++iter) {
        uint32_t L = static_cast<uint32_t>(seq.size());
        if (L < 600) break;
        const bool is_large = (L >= 50000);

        mm_idxopt_t iopt;
        mm_mapopt_t mopt;
        mm_set_opt(nullptr, &iopt, &mopt);
        mm_set_opt("asm20", &iopt, &mopt);
        if (is_large) {
            iopt.k = 19;
            iopt.w = 10;
            mopt.min_chain_score = 200;
            mopt.min_dp_max = 400;
        } else {
            iopt.k = 13;
            iopt.w = 5;
            mopt.min_chain_score = 30;
            mopt.min_dp_max = 60;
        }
        mopt.flag |= MM_F_ALL_CHAINS | MM_F_CIGAR;
        mopt.pri_ratio = 0.0f;
        mopt.cap_kalloc = 16000000;

        const char* sptr = seq.c_str();
        mm_idx_t* mi = mm_idx_str(iopt.w, iopt.k, 0, is_large ? 12 : 10, 1, &sptr, nullptr);
        mm_mapopt_update(&mopt, mi);
        mm_tbuf_t* tbuf = mm_tbuf_init();

        int n_reg = 0;
        mm_reg1_t* regs = mm_map(mi, static_cast<int>(L), sptr, &n_reg, tbuf, &mopt, nullptr);

        const uint32_t min_period = is_large ? 10000u : 500u;
        const uint32_t min_ovlp = is_large ? 2000u : 80u;
        const uint32_t end_tol = is_large ? 500u : 250u;
        const double min_id = is_large ? 0.90 : 0.85;

        uint32_t best_period = 0;
        for (int r = 0; r < n_reg; ++r) {
            const mm_reg1_t& reg = regs[r];
            if (reg.rev == 0 && reg.rs > reg.qs) {
                uint32_t period = static_cast<uint32_t>(reg.rs - reg.qs);
                uint32_t ovlp = static_cast<uint32_t>(std::min(reg.qe - reg.qs, reg.re - reg.rs));
                if (period >= min_period && period < L &&
                    ovlp >= min_ovlp &&
                    static_cast<uint32_t>(reg.qs) <= end_tol &&
                    static_cast<uint32_t>(reg.re) + end_tol >= L &&
                    reg.blen > 0 &&
                    static_cast<double>(reg.mlen) / static_cast<double>(reg.blen) >= min_id) {
                    if (best_period == 0 || period < best_period) {
                        best_period = period;
                    }
                }
            }
            free(reg.p);
        }
        free(regs);
        mm_tbuf_destroy(tbuf);
        mm_idx_destroy(mi);

        if (best_period >= min_period && best_period < L) {
            seq.resize(best_period);
            circular = true;
            trimmed_any = true;
        } else {
            break;
        }
    }

    return trimmed_any;
}

void rescue_small_plasmids(
    const Config& cfg,
    const InputStats& in_stats,
    const std::vector<Read>& plasmid_reads,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    PlasmidStats& stats
) {
    mm_verbose = 0;
    const int n_threads = std::max(1, cfg.threads);

    // -------------------------------------------------------------------------
    // Step 1: Trim tandem duplications / circular overhangs on existing short contigs (<50 kb)
    // -------------------------------------------------------------------------
    for (auto& c : contigs) {
        if (c.seq.size() >= 500 && c.seq.size() < 50000) {
            bool was_circ = c.circular;
            if (trim_tandem_and_overhang(c.seq, c.circular)) {
                stats.tandems_trimmed++;
                c.circular_overlap = 0;
                if (!was_circ && c.circular) {
                    gfa_links.push_back({c.id, '+', c.id, '+', 0});
                }
            }
        }
    }

    // Skip unmapped bacterial small-plasmid rescue on large eukaryotic genomes (>10 Mb)
    if (!cfg.rescue_plasmids || plasmid_reads.empty() || contigs.empty() ||
        in_stats.estimated_genome_bp > 10000000ULL) {
        return;
    }

    // -------------------------------------------------------------------------
    // Step 2: Map plasmid_reads to existing contigs to collect unmapped reads
    // -------------------------------------------------------------------------
    const size_t n_ctg = contigs.size();
    std::vector<std::string> targets(n_ctg);
    std::vector<const char*> target_ptrs(n_ctg);
    for (size_t i = 0; i < n_ctg; ++i) {
        uint32_t L = static_cast<uint32_t>(contigs[i].seq.size());
        if (contigs[i].circular && L >= 500) {
            uint32_t pad = std::min(L, 3000u);
            targets[i] = contigs[i].seq;
            targets[i].append(contigs[i].seq, 0, pad);
        } else {
            targets[i] = contigs[i].seq;
        }
        target_ptrs[i] = targets[i].c_str();
    }

    mm_idxopt_t iopt;
    mm_mapopt_t mopt;
    mm_set_opt(nullptr, &iopt, &mopt);
    if (in_stats.mean_q >= 15.0) {
        mm_set_opt("lr:hq", &iopt, &mopt);
    } else {
        mm_set_opt("map-ont", &iopt, &mopt);
    }
    mopt.flag |= MM_F_NO_PRINT_2ND;
    mopt.best_n = 2;
    mopt.cap_kalloc = 32000000;

    mm_idx_t* mi = mm_idx_str(
        iopt.w, iopt.k,
        (iopt.flag & MM_I_HPC) ? 1 : 0,
        iopt.bucket_bits,
        static_cast<int>(n_ctg),
        target_ptrs.data(),
        nullptr
    );
    mm_mapopt_update(&mopt, mi);

    const uint32_t n_preads = static_cast<uint32_t>(plasmid_reads.size());
    std::vector<uint8_t> is_unmapped(n_preads, 0);
    std::atomic<uint32_t> next_idx{0};

    auto map_worker = [&]() {
        mm_tbuf_t* tbuf = mm_tbuf_init();
        std::vector<std::pair<uint32_t, uint32_t>> ivs;
        constexpr uint32_t CHUNK = 128;
        while (true) {
            uint32_t start = next_idx.fetch_add(CHUNK, std::memory_order_relaxed);
            if (start >= n_preads) break;
            uint32_t end = std::min(start + CHUNK, n_preads);
            for (uint32_t i = start; i < end; ++i) {
                const Read& rd = plasmid_reads[i];
                int qlen = static_cast<int>(rd.seq.size());
                int n_reg = 0;
                mm_reg1_t* regs = mm_map(mi, qlen, rd.seq.c_str(), &n_reg, tbuf, &mopt, nullptr);

                ivs.clear();
                for (int r = 0; r < n_reg; ++r) {
                    if (regs[r].blen >= 200) {
                        ivs.push_back({static_cast<uint32_t>(regs[r].qs), static_cast<uint32_t>(regs[r].qe)});
                    }
                    free(regs[r].p);
                }
                free(regs);

                uint64_t cov = merged_span(ivs);
                // Keep reads that are substantially unmapped (<65% covered by existing contigs)
                if (static_cast<double>(cov) < 0.65 * static_cast<double>(qlen)) {
                    is_unmapped[i] = 1;
                }
            }
        }
        mm_tbuf_destroy(tbuf);
    };

    {
        std::vector<std::thread> threads;
        threads.reserve(n_threads);
        for (int t = 0; t < n_threads; ++t) threads.emplace_back(map_worker);
        for (auto& th : threads) th.join();
    }
    mm_idx_destroy(mi);

    std::vector<const Read*> unmapped;
    for (uint32_t i = 0; i < n_preads; ++i) {
        if (is_unmapped[i]) unmapped.push_back(&plasmid_reads[i]);
    }
    stats.unmapped_reads = unmapped.size();
    if (unmapped.size() < 5) return;

    // -------------------------------------------------------------------------
    // Step 3: Fast Iterative Length-Mode Seed-and-Subtract (O(K * N), ~0.5s total!)
    // Each small plasmid forms a sharp read-length mode in unmapped reads.
    // Strict per-read coverage recruitment keeps homologous plasmids (e.g. shared ColE1) separate!
    // -------------------------------------------------------------------------
    const size_t nu = unmapped.size();
    std::vector<uint8_t> active(nu, 1);
    std::vector<uint8_t> tried_seed(nu, 0);
    std::vector<Contig> rescued;

    constexpr int MAX_ITERS = 20;
    constexpr uint32_t BIN_WIDTH = 100; // 100 bp length bins
    constexpr size_t MAX_BINS = 250;    // up to 25 kb

    for (int iter = 0; iter < MAX_ITERS; ++iter) {
        // Build 100 bp read-length histogram over remaining active unmapped reads
        std::vector<uint32_t> bin_cnt(MAX_BINS, 0);
        for (size_t i = 0; i < nu; ++i) {
            if (!active[i] || tried_seed[i]) continue;
            size_t b = unmapped[i]->seq.size() / BIN_WIDTH;
            if (b < MAX_BINS) bin_cnt[b]++;
        }

        // Find the sharpest 3-bin smoothed length peak weighted by total bases (sm * b)
        // so full-length plasmid modes (e.g. 4.2 kb) always outrank sheared 800-1000 bp fragment tails.
        size_t best_bin = 0;
        uint64_t best_score = 0;
        for (size_t b = 8; b + 1 < MAX_BINS; ++b) {
            uint32_t sm = bin_cnt[b - 1] + 2 * bin_cnt[b] + bin_cnt[b + 1];
            uint64_t sc = static_cast<uint64_t>(sm) * static_cast<uint64_t>(b);
            if (bin_cnt[b] >= 3 && sm >= 12 && sc > best_score) {
                best_score = sc;
                best_bin = b;
            }
        }
        if (best_bin == 0) break;

        // Pick the highest-Q read in [best_bin, best_bin + 2) so we avoid both truncated
        // (best_bin - 1) reads and chimeric long outliers.
        size_t seed_idx = nu;
        float best_q = -1.0f;
        uint32_t lo_len = static_cast<uint32_t>(best_bin * BIN_WIDTH);
        uint32_t hi_len = static_cast<uint32_t>((best_bin + 2) * BIN_WIDTH);
        for (size_t i = 0; i < nu; ++i) {
            if (!active[i] || tried_seed[i]) continue;
            uint32_t l = static_cast<uint32_t>(unmapped[i]->seq.size());
            if (l >= lo_len && l < hi_len && unmapped[i]->mean_q > best_q) {
                best_q = unmapped[i]->mean_q;
                seed_idx = i;
            }
        }
        if (seed_idx == nu) break;
        tried_seed[seed_idx] = 1;

        std::string seq = unmapped[seed_idx]->seq;
        bool is_circ = false;

        // Recruit reads strictly belonging to this plasmid (>= 75% query coverage on P + P)
        std::vector<uint32_t> rec_idx;
        int span_reads = 0;
        recruit_reads_to_seed(seq, true, unmapped, active, in_stats.mean_q, n_threads, 0.75, rec_idx, span_reads);

        if (rec_idx.size() < 5) {
            // Noise seed; mark its bin reads as tried so we don't spin on noise
            continue;
        }
        stats.clusters_found++;

        // Select up to 250 highest-Q recruited reads for polishing
        std::vector<const Read*> pol_reads;
        pol_reads.reserve(rec_idx.size());
        for (uint32_t idx : rec_idx) pol_reads.push_back(unmapped[idx]);
        if (pol_reads.size() > 250) {
            std::sort(pol_reads.begin(), pol_reads.end(), [](const Read* a, const Read* b) {
                return a->mean_q > b->mean_q;
            });
            pol_reads.resize(250);
        }

        // Round 1 polish before self-alignment
        double depth = polish_single_contig(seq, false, pol_reads, in_stats.mean_q, 1);

        // Trim any tandem duplication (2x/3x concatemer) or circular overhang
        if (trim_tandem_and_overhang(seq, is_circ)) {
            stats.tandems_trimmed++;
        }

        // Re-recruit against trimmed P + P to verify circularity and subtract all reads of this plasmid
        recruit_reads_to_seed(seq, true, unmapped, active, in_stats.mean_q, n_threads, 0.75, rec_idx, span_reads);
        if (span_reads >= 3) {
            is_circ = true;
        }

        // Subtract recruited reads from active pool:
        // - If circular: subtract all recruited reads (full-length + fragments of this plasmid).
        // - If NOT circular: only subtract reads no longer than 1.25x seed length so a short
        //   sheared fragment can never wipe out full-length reads of a larger plasmid!
        uint64_t max_sub_len = is_circ ? UINT64_MAX : (seq.size() * 5ULL / 4ULL);
        for (uint32_t idx : rec_idx) {
            if (unmapped[idx]->seq.size() <= max_sub_len) {
                active[idx] = 0;
            }
        }

        // Update polishing read list from refined recruitment
        pol_reads.clear();
        for (uint32_t idx : rec_idx) pol_reads.push_back(unmapped[idx]);
        if (pol_reads.size() > 250) {
            std::sort(pol_reads.begin(), pol_reads.end(), [](const Read* a, const Read* b) {
                return a->mean_q > b->mean_q;
            });
            pol_reads.resize(250);
        }

        // If circular: rotate by L/2 so old junction is in the middle, then polish 2 rounds!
        if (is_circ && seq.size() >= 500) {
            size_t half = seq.size() / 2;
            seq = seq.substr(half) + seq.substr(0, half);
            depth = polish_single_contig(seq, true, pol_reads, in_stats.mean_q, 2);
            if (trim_tandem_and_overhang(seq, is_circ)) {
                stats.tandems_trimmed++;
            }
        } else {
            depth = polish_single_contig(seq, false, pol_reads, in_stats.mean_q, 1);
        }

        // Only emit circular rescued plasmids (prevents fragmented >15 kb regions from being
        // shredded into dozens of spurious ~1 kb linear pieces)
        if (!is_circ) continue;

        if (static_cast<int>(seq.size()) < cfg.min_contig_len) continue;
        // True depth across all recruited reads
        if (rec_idx.size() > 250) {
            depth *= static_cast<double>(rec_idx.size()) / 250.0;
        }
        if (depth < cfg.min_contig_depth) continue;

        Contig p;
        p.seq = std::move(seq);
        p.circular = is_circ;
        p.circular_overlap = 0;
        p.n_reads = static_cast<uint32_t>(rec_idx.size());
        p.mean_depth = depth;
        rescued.push_back(std::move(p));
    }

    if (rescued.empty()) return;

    // -------------------------------------------------------------------------
    // Step 4: Deduplicate rescued plasmids against existing contigs & each other
    // -------------------------------------------------------------------------
    std::vector<const char*> all_ptrs;
    all_ptrs.reserve(contigs.size() + rescued.size());
    for (const auto& c : contigs) all_ptrs.push_back(c.seq.c_str());

    std::sort(rescued.begin(), rescued.end(), [](const Contig& a, const Contig& b) {
        return a.seq.size() > b.seq.size();
    });

    mm_idxopt_t diopt;
    mm_mapopt_t dmopt;
    mm_set_opt(nullptr, &diopt, &dmopt);
    mm_set_opt("asm20", &diopt, &dmopt);
    dmopt.cap_kalloc = 16000000;

    std::vector<Contig> accepted;
    for (auto& cand : rescued) {
        std::vector<const char*> ref_ptrs = all_ptrs;
        for (const auto& a : accepted) ref_ptrs.push_back(a.seq.c_str());

        mm_idx_t* dmi = mm_idx_str(diopt.w, diopt.k, 0, 12, static_cast<int>(ref_ptrs.size()), ref_ptrs.data(), nullptr);
        mm_mapopt_update(&dmopt, dmi);
        mm_tbuf_t* tbuf = mm_tbuf_init();

        int n_reg = 0;
        mm_reg1_t* regs = mm_map(dmi, static_cast<int>(cand.seq.size()), cand.seq.c_str(), &n_reg, tbuf, &dmopt, nullptr);
        std::vector<std::pair<uint32_t, uint32_t>> ivs;
        for (int r = 0; r < n_reg; ++r) {
            if (regs[r].blen > 0 && static_cast<double>(regs[r].mlen) / regs[r].blen >= 0.40) {
                ivs.push_back({static_cast<uint32_t>(regs[r].qs), static_cast<uint32_t>(regs[r].qe)});
            }
            free(regs[r].p);
        }
        free(regs);
        mm_tbuf_destroy(tbuf);
        mm_idx_destroy(dmi);

        uint64_t cov = merged_span(ivs);
        if (static_cast<double>(cov) < 0.85 * static_cast<double>(cand.seq.size())) {
            stats.plasmids_rescued++;
            if (cand.circular) stats.plasmids_circular++;
            accepted.push_back(std::move(cand));
        }
    }

    if (accepted.empty()) return;

    // Append accepted plasmids and re-sort/rename contigs cleanly while preserving GFA links
    uint32_t base_id = static_cast<uint32_t>(contigs.size());
    for (auto& a : accepted) {
        a.id = base_id++;
        if (a.circular) {
            gfa_links.push_back({a.id, '+', a.id, '+', 0});
        }
        contigs.push_back(std::move(a));
    }

    std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.mean_depth > b.mean_depth;
    });

    std::unordered_map<uint32_t, uint32_t> id_map;
    for (size_t i = 0; i < contigs.size(); ++i) {
        id_map[contigs[i].id] = static_cast<uint32_t>(i);
        contigs[i].id = static_cast<uint32_t>(i);
        char buf[32];
        std::snprintf(buf, sizeof(buf), "ctg%05zu", i + 1);
        contigs[i].name = buf;
    }

    for (auto& lk : gfa_links) {
        lk.from_id = id_map[lk.from_id];
        lk.to_id = id_map[lk.to_id];
    }
}

} // namespace kopeka
