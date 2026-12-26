#include "polish.hpp"
#include "plasmid.hpp"
#include "poa.hpp"

#include "minimap.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <mutex>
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

// Pack a 1..14 bp DNA insertion into a single uint32_t:
// top 4 bits = length (1..14), bottom 28 bits = 2 bits per base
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

// Compact per-position pileup with inline 2-slot Misra-Gries insertion tracker
// plus total insertion weight (for noisy R9 reads where insertion lengths vary across reads).
struct PosPileup {
    uint16_t w[5] = {0, 0, 0, 0, 0}; // A, C, G, T, DEL
    uint16_t cov = 0;
    uint32_t ins_key[2] = {0, 0};
    uint16_t ins_w[2] = {0, 0};
    uint16_t ins_tot_w = 0;

    inline void add_base(int bi, uint16_t weight) {
        uint32_t nv = static_cast<uint32_t>(w[bi]) + weight;
        w[bi] = (nv > 65535u) ? 65535u : static_cast<uint16_t>(nv);
        if (cov < 65535u) ++cov;
    }

    inline void add_ins(uint32_t key, uint16_t weight) {
        if (key == 0) return;
        uint32_t nt = static_cast<uint32_t>(ins_tot_w) + weight;
        ins_tot_w = (nt > 65535u) ? 65535u : static_cast<uint16_t>(nt);
        if (ins_key[0] == key) {
            uint32_t nv = static_cast<uint32_t>(ins_w[0]) + weight;
            ins_w[0] = (nv > 65535u) ? 65535u : static_cast<uint16_t>(nv);
            return;
        }
        if (ins_key[1] == key) {
            uint32_t nv = static_cast<uint32_t>(ins_w[1]) + weight;
            ins_w[1] = (nv > 65535u) ? 65535u : static_cast<uint16_t>(nv);
            if (ins_w[1] > ins_w[0]) {
                std::swap(ins_key[0], ins_key[1]);
                std::swap(ins_w[0], ins_w[1]);
            }
            return;
        }
        if (ins_key[0] == 0) {
            ins_key[0] = key;
            ins_w[0] = weight;
            return;
        }
        if (ins_key[1] == 0) {
            ins_key[1] = key;
            ins_w[1] = weight;
            return;
        }
        // Misra-Gries replacement: decrement weaker slot or replace it
        if (weight > ins_w[1]) {
            ins_key[1] = key;
            ins_w[1] = static_cast<uint16_t>(weight - ins_w[1]);
        } else {
            ins_w[1] = static_cast<uint16_t>(ins_w[1] - weight);
            if (ins_w[1] == 0) ins_key[1] = 0;
        }
    }
};

struct ContigPileup {
    uint32_t orig_len = 0;
    uint32_t pad_len = 0;
    std::vector<PosPileup> pos;
    std::deque<std::mutex> block_mtx; // 1 mutex per 64 kb block

    static constexpr uint32_t BLOCK_SHIFT = 16; // 65536 bp per lock

    void init(uint32_t o_len, uint32_t p_len) {
        orig_len = o_len;
        pad_len = p_len;
        uint32_t tot = o_len + p_len;
        pos.assign(tot, PosPileup{});
        size_t n_blocks = (tot >> BLOCK_SHIFT) + 1;
        block_mtx.clear();
        for (size_t i = 0; i < n_blocks; ++i) {
            block_mtx.emplace_back();
        }
    }
};

} // namespace

void polish_and_filter_contigs(
    const Config& cfg,
    const InputStats& in_stats,
    const std::vector<Read>& polish_reads,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    PolishStats& stats
) {
    if (contigs.empty()) return;

    mm_verbose = 0;
    const int n_threads = std::max(1, cfg.threads);
    const QualityProfile& qp = in_stats.qprof;
    const int req_rounds = (cfg.polish_rounds < 0) ? qp.polish_rounds : cfg.polish_rounds;
    const int rounds = polish_reads.empty() ? 0 : req_rounds;
    const int max_rounds = (cfg.polish_rounds < 0 && rounds > 0) ? (rounds + 2) : rounds;
    stats.rounds = 0;

    static constexpr uint32_t POA_WIN_SIZE = 400;
    static constexpr size_t MAX_POA_READS = 20;
    struct DirtyWin {
        uint32_t ctg_idx = 0;
        uint32_t ws = 0;
        uint32_t we = 0;
        std::vector<PoaRead> reads;
        std::vector<float> quals;
        std::string polished;
    };
    std::vector<std::vector<uint8_t>> dirty_windows;
    std::vector<int32_t> read_primary_ctg(polish_reads.size(), -1);
    std::vector<uint8_t> read_skip(polish_reads.size(), 0);
    std::vector<uint8_t> ctg_converged(contigs.size(), 0);

    for (int round = 0; round < max_rounds; ++round) {
        stats.rounds = round + 1;
        const uint64_t prev_indels = stats.ins_corrected + stats.del_corrected;
        const size_t n_ctg = contigs.size();

        // Reuse the final scheduled pileup round's minimap2 CIGAR alignments to slice
        // dirty windows flagged in the previous round (zero extra minimap2 pass!).
        std::vector<DirtyWin> dwin;
        std::vector<std::vector<uint32_t>> ctg_dwin_ids(n_ctg);
        if (rounds >= 2 && round + 1 == rounds && dirty_windows.size() == n_ctg) {
            for (size_t ci = 0; ci < n_ctg; ++ci) {
                uint32_t L = static_cast<uint32_t>(contigs[ci].seq.size());
                if (L < POA_WIN_SIZE) continue;
                const auto& flags = dirty_windows[ci];
                for (uint32_t w = 0; w < flags.size(); ++w) {
                    if (!flags[w]) continue;
                    uint32_t ws = w * POA_WIN_SIZE;
                    uint32_t we = std::min(L, ws + POA_WIN_SIZE);
                    if (we <= ws + 100) continue;
                    uint32_t id = static_cast<uint32_t>(dwin.size());
                    dwin.push_back(DirtyWin{static_cast<uint32_t>(ci), ws, we, {}, {}, {}});
                    ctg_dwin_ids[ci].push_back(id);
                }
            }
        }
        const bool collect_poa = !dwin.empty();
        std::deque<std::mutex> win_mtx(dwin.size());
        dirty_windows.assign(n_ctg, {});

        // R9 Homopolymer Run-Length (RLE) consensus histogram (active only on final round when meanQ < 14.0;
        // zero runtime/memory overhead on R10 or Q >= 14 datasets).
        struct HpRun {
            uint32_t start = 0;
            uint32_t end = 0;
            char base = 'A';
            uint16_t cnt[16] = {0};
        };
        const bool collect_rle = (rounds >= 2 && round + 1 == rounds && in_stats.mean_q < 14.0);
        std::vector<std::vector<HpRun>> hp_runs(n_ctg);
        std::vector<std::vector<int32_t>> hp_at(n_ctg);
        std::vector<std::deque<std::mutex>> hp_mtx(n_ctg);
        if (collect_rle) {
            for (size_t ci = 0; ci < n_ctg; ++ci) {
                const std::string& s = contigs[ci].seq;
                const uint32_t L = static_cast<uint32_t>(s.size());
                hp_at[ci].assign(L, -1);
                uint32_t p = 0;
                while (p < L) {
                    uint32_t q = p + 1;
                    while (q < L && s[q] == s[p]) ++q;
                    uint32_t rlen = q - p;
                    if (rlen >= 3 && rlen <= 12 && base_to_idx(s[p]) >= 0) {
                        int32_t hid = static_cast<int32_t>(hp_runs[ci].size());
                        HpRun hr;
                        hr.start = p;
                        hr.end = q;
                        hr.base = s[p];
                        hp_runs[ci].push_back(hr);
                        for (uint32_t k = p; k < q; ++k) hp_at[ci][k] = hid;
                    }
                    p = q;
                }
                size_t nb = (hp_runs[ci].size() >> 8) + 1;
                for (size_t b = 0; b < nb; ++b) hp_mtx[ci].emplace_back();
            }
        }
        std::vector<std::string> targets(n_ctg);
        std::vector<const char*> target_ptrs(n_ctg);
        std::vector<ContigPileup> pileups(n_ctg);

        for (size_t i = 0; i < n_ctg; ++i) {
            uint32_t L = static_cast<uint32_t>(contigs[i].seq.size());
            uint32_t pad = 0;
            if (contigs[i].circular && L >= 2000) {
                pad = std::min(5000u, L / 2);
                targets[i].reserve(L + pad);
                targets[i] = contigs[i].seq;
                targets[i].append(contigs[i].seq, 0, pad);
            } else {
                targets[i] = contigs[i].seq;
            }
            target_ptrs[i] = targets[i].c_str();
            pileups[i].init(L, pad);
        }

        // Configure minimap2 for read-to-contig alignment with CIGAR using QualityProfile
        mm_idxopt_t iopt;
        mm_mapopt_t mopt;
        mm_set_opt(nullptr, &iopt, &mopt);
        mm_set_opt(qp.polish_preset.c_str(), &iopt, &mopt);
        // On Round 2+, draft contigs are already >=96% accurate, so bumping k=15 -> k=17
        // (and tightening bw_long) speeds up R9/eukaryote polishing ~30-40% without losing accuracy.
        if (round >= 1 && iopt.k < 17) {
            iopt.k = 17;
        }
        mopt.bw = qp.polish_bw;
        mopt.bw_long = (round >= 1 && qp.polish_bw_long > 1000) ? 1000 : qp.polish_bw_long;
        mopt.zdrop = qp.polish_zdrop;
        mopt.zdrop_inv = qp.polish_zdrop_inv;
        mopt.flag |= MM_F_CIGAR | MM_F_NO_PRINT_2ND;
        mopt.best_n = 1;
        mopt.cap_kalloc = 32000000; // 32 MB per thread to keep peak RSS low

        mm_idx_t* mi = mm_idx_str(
            iopt.w, iopt.k,
            (iopt.flag & MM_I_HPC) ? 1 : 0,
            iopt.bucket_bits,
            static_cast<int>(n_ctg),
            target_ptrs.data(),
            nullptr
        );
        mm_mapopt_update(&mopt, mi);

        // Extreme-GC genomes (e.g. 19%-GC P. falciparum) have dense low-complexity AT/GC
        // minimizer collisions; cap mid_occ, chain iterations, and bw_long to prevent DP blowup.
        if (in_stats.gc_percent < 25.0 || in_stats.gc_percent > 75.0) {
            if (mopt.mid_occ > 50) mopt.mid_occ = 50;
            if (mopt.max_chain_iter > 500) mopt.max_chain_iter = 500;
            if (mopt.bw_long > 500) mopt.bw_long = 500;
        }

        const uint32_t n_reads = static_cast<uint32_t>(polish_reads.size());
        std::atomic<uint32_t> next_idx{0};
        std::atomic<uint64_t> aln_count{0};

        auto worker = [&]() {
            mm_tbuf_t* tbuf = mm_tbuf_init();
            char ins_buf[16];
            std::vector<uint32_t> hit_wins;
            std::vector<int32_t> q_starts;
            std::vector<int32_t> q_ends;

            constexpr uint32_t CHUNK = 64;
            while (true) {
                uint32_t start = next_idx.fetch_add(CHUNK, std::memory_order_relaxed);
                if (start >= n_reads) break;
                uint32_t end = std::min(start + CHUNK, n_reads);

                for (uint32_t ri = start; ri < end; ++ri) {
                    if (round >= 1 && read_skip[ri]) continue;
                    if (round >= rounds && read_primary_ctg[ri] >= 0 && ctg_converged[read_primary_ctg[ri]]) continue;
                    const Read& rd = polish_reads[ri];
                    int qlen = static_cast<int>(rd.seq.size());
                    int n_reg = 0;
                    mm_reg1_t* regs = mm_map(mi, qlen, rd.seq.c_str(), &n_reg, tbuf, &mopt, nullptr);

                    int32_t best_rid = -1;
                    int32_t best_blen = 0;
                    for (int r = 0; r < n_reg; ++r) {
                        const mm_reg1_t& reg = regs[r];
                        if (reg.id == reg.parent && reg.p != nullptr && reg.p->n_cigar > 0 && reg.blen >= 500) {
                            if (reg.blen > best_blen) {
                                best_blen = reg.blen;
                                best_rid = static_cast<int32_t>(reg.rid);
                            }
                            if (round >= rounds && ctg_converged[reg.rid]) {
                                free(reg.p);
                                continue;
                            }
                            aln_count.fetch_add(1, std::memory_order_relaxed);
                            ContigPileup& cp = pileups[reg.rid];
                            const uint32_t tlen = static_cast<uint32_t>(cp.pos.size());
                            const bool rev = (reg.rev != 0);
                            const bool has_qual = (rd.qual.size() == rd.seq.size());

                            uint32_t rpos = static_cast<uint32_t>(reg.rs);
                            int32_t qpos = rev ? (reg.qe - 1) : reg.qs;
                            const int32_t qstep = rev ? -1 : 1;

                            uint32_t cur_block = UINT32_MAX;
                            auto unlock_cur = [&]() {
                                if (cur_block != UINT32_MAX) {
                                    cp.block_mtx[cur_block].unlock();
                                    cur_block = UINT32_MAX;
                                }
                            };
                            auto lock_pos = [&](uint32_t rp) {
                                uint32_t b = rp >> ContigPileup::BLOCK_SHIFT;
                                if (b != cur_block) {
                                    unlock_cur();
                                    cp.block_mtx[b].lock();
                                    cur_block = b;
                                }
                            };

                            uint16_t last_w = 2;
                            for (uint32_t ci = 0; ci < reg.p->n_cigar; ++ci) {
                                uint32_t op = reg.p->cigar[ci] & 0xfu;
                                uint32_t len = reg.p->cigar[ci] >> 4;

                                if (op == MM_CIGAR_MATCH || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) {
                                    for (uint32_t k = 0; k < len; ++k) {
                                        if (rpos < tlen && qpos >= 0 && qpos < qlen) {
                                            char bc = rev ? comp_base(rd.seq[qpos]) : rd.seq[qpos];
                                            int bi = base_to_idx(bc);
                                            if (bi >= 0) {
                                                uint16_t w = 2;
                                                if (has_qual) {
                                                    int qv = static_cast<int>(static_cast<unsigned char>(rd.qual[qpos])) - 33;
                                                    if (qv < 1) qv = 1;
                                                    if (qv > 40) qv = 40;
                                                    w = static_cast<uint16_t>(1 + (qv >> 2));
                                                }
                                                last_w = w;
                                                lock_pos(rpos);
                                                cp.pos[rpos].add_base(bi, w);
                                            }
                                        }
                                        ++rpos;
                                        qpos += qstep;
                                    }
                                } else if (op == MM_CIGAR_DEL) {
                                    // Use local flanking base quality rather than whole-read mean_q
                                    // so deletions don't get inflated weight inside low-Q homopolymers.
                                    uint16_t dw = 2;
                                    if (has_qual) {
                                        int q1 = 40, q2 = 40;
                                        bool has1 = false, has2 = false;
                                        int32_t qp1 = qpos - qstep;
                                        if (qp1 >= 0 && qp1 < qlen) {
                                            q1 = static_cast<int>(static_cast<unsigned char>(rd.qual[qp1])) - 33;
                                            has1 = true;
                                        }
                                        if (qpos >= 0 && qpos < qlen) {
                                            q2 = static_cast<int>(static_cast<unsigned char>(rd.qual[qpos])) - 33;
                                            has2 = true;
                                        }
                                        int qv = (has1 && has2) ? std::min(q1, q2) : (has1 ? q1 : (has2 ? q2 : 10));
                                        if (qv < 1) qv = 1;
                                        if (qv > 40) qv = 40;
                                        dw = static_cast<uint16_t>(1 + (qv >> 2));
                                    }
                                    last_w = dw;
                                    for (uint32_t k = 0; k < len; ++k) {
                                        if (rpos < tlen) {
                                            lock_pos(rpos);
                                            cp.pos[rpos].add_base(4, dw);
                                        }
                                        ++rpos;
                                    }
                                } else if (op == MM_CIGAR_INS) {
                                    if (len >= 1 && len <= 14 && rpos > 0 && rpos <= tlen) {
                                        bool valid = true;
                                        bool is_hp = true;
                                        char first_bc = 0;
                                        for (uint32_t k = 0; k < len; ++k) {
                                            int32_t qp = qpos + static_cast<int32_t>(k) * qstep;
                                            if (qp < 0 || qp >= qlen) { valid = false; break; }
                                            char bc = rev ? comp_base(rd.seq[qp]) : rd.seq[qp];
                                            if (base_to_idx(bc) < 0) { valid = false; break; }
                                            ins_buf[k] = bc;
                                            if (k == 0) first_bc = bc;
                                            else if (bc != first_bc) is_hp = false;
                                        }
                                        if (valid) {
                                            uint32_t key = pack_ins(ins_buf, len);
                                            uint32_t ipos = rpos - 1;
                                            // Tier 1: Left-align homopolymer insertions to the anchor base
                                            // immediately before the homopolymer run so insertions scattered
                                            // across a homopolymer by noisy reads pool into a single column.
                                            if (is_hp && len <= 6) {
                                                const std::string& tseq = targets[reg.rid];
                                                while (ipos > 0 && tseq[ipos] == first_bc) {
                                                    --ipos;
                                                }
                                            }
                                            // Match the weight this read contributed to tot_w at anchor rpos-1
                                            // so high-Q anchor bases cannot suppress low-Q homopolymer insertions.
                                            lock_pos(ipos);
                                            cp.pos[ipos].add_ins(key, last_w);
                                        }
                                    }
                                    qpos += static_cast<int32_t>(len) * qstep;
                                } else if (op == MM_CIGAR_SOFTCLIP) {
                                    qpos += static_cast<int32_t>(len) * qstep;
                                } else if (op == MM_CIGAR_N_SKIP) {
                                    rpos += len;
                                }
                            }
                            unlock_cur();

                            // R9 Homopolymer RLE tallying (quality-weighted): measure exact read run length
                            // across each spanned homopolymer in this alignment (zero extra pass).
                            if (collect_rle && !hp_runs[reg.rid].empty()) {
                                const auto& runs = hp_runs[reg.rid];
                                const auto& at = hp_at[reg.rid];
                                const uint32_t orig_L = static_cast<uint32_t>(at.size());
                                uint32_t rw_hp = static_cast<uint32_t>(
                                    std::max(1, std::min(10, static_cast<int>(rd.mean_q) / 2))
                                );
                                uint32_t hrpos = static_cast<uint32_t>(reg.rs);
                                int32_t hqpos = rev ? (reg.qe - 1) : reg.qs;
                                int32_t cur_hid = -1;
                                uint32_t cur_obs = 0;

                                auto flush_hp = [&]() {
                                    if (cur_hid >= 0 &&
                                        static_cast<uint32_t>(reg.rs) + 2 <= runs[cur_hid].start &&
                                        static_cast<uint32_t>(reg.re) >= runs[cur_hid].end + 2) {
                                        uint32_t bin = std::min<uint32_t>(15u, cur_obs);
                                        std::lock_guard<std::mutex> hlk(hp_mtx[reg.rid][cur_hid >> 8]);
                                        uint32_t nv = static_cast<uint32_t>(hp_runs[reg.rid][cur_hid].cnt[bin]) + rw_hp;
                                        hp_runs[reg.rid][cur_hid].cnt[bin] = (nv > 65535u) ? 65535u : static_cast<uint16_t>(nv);
                                    }
                                };

                                for (uint32_t ci = 0; ci < reg.p->n_cigar; ++ci) {
                                    uint32_t op = reg.p->cigar[ci] & 0xfu;
                                    uint32_t len = reg.p->cigar[ci] >> 4;
                                    if (op == MM_CIGAR_MATCH || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) {
                                        for (uint32_t k = 0; k < len; ++k) {
                                            int32_t hid = (hrpos < orig_L) ? at[hrpos] : -1;
                                            if (hid != cur_hid) {
                                                flush_hp();
                                                cur_hid = hid;
                                                cur_obs = 0;
                                            }
                                            if (cur_hid >= 0 && hqpos >= 0 && hqpos < qlen) {
                                                // Count every non-deleted aligned base in the run so
                                                // substitution errors don't bias run-length downward.
                                                ++cur_obs;
                                            }
                                            ++hrpos;
                                            hqpos += qstep;
                                        }
                                    } else if (op == MM_CIGAR_DEL || op == MM_CIGAR_N_SKIP) {
                                        for (uint32_t k = 0; k < len; ++k) {
                                            int32_t hid = (hrpos < orig_L) ? at[hrpos] : -1;
                                            if (hid != cur_hid) {
                                                flush_hp();
                                                cur_hid = hid;
                                                cur_obs = 0;
                                            }
                                            ++hrpos;
                                        }
                                    } else if (op == MM_CIGAR_INS) {
                                        // Count inserted bases matching either active homopolymer or adjacent run
                                        int32_t ins_hid = cur_hid;
                                        if (ins_hid < 0 && hrpos < orig_L) ins_hid = at[hrpos];
                                        if (ins_hid >= 0) {
                                            if (cur_hid != ins_hid) {
                                                cur_hid = ins_hid;
                                                cur_obs = 0;
                                            }
                                            for (uint32_t k = 0; k < len; ++k) {
                                                int32_t qp = hqpos + static_cast<int32_t>(k) * qstep;
                                                if (qp >= 0 && qp < qlen) {
                                                    char bc = rev ? comp_base(rd.seq[qp]) : rd.seq[qp];
                                                    if (bc == runs[cur_hid].base) ++cur_obs;
                                                }
                                            }
                                        }
                                        hqpos += static_cast<int32_t>(len) * qstep;
                                    } else if (op == MM_CIGAR_SOFTCLIP) {
                                        hqpos += static_cast<int32_t>(len) * qstep;
                                    }
                                }
                                flush_hp();
                            }

                            // Fused Tier 2 POA slicing: reuse this exact CIGAR alignment
                            // for any dirty window spanned by [reg.rs, reg.re)
                            if (collect_poa && !ctg_dwin_ids[reg.rid].empty()) {
                                const auto& wids = ctg_dwin_ids[reg.rid];
                                uint32_t rs_a = static_cast<uint32_t>(reg.rs);
                                uint32_t re_a = static_cast<uint32_t>(reg.re);
                                auto it = std::lower_bound(
                                    wids.begin(), wids.end(), rs_a,
                                    [&](uint32_t id, uint32_t val) { return dwin[id].ws < val; }
                                );
                                hit_wins.clear();
                                for (; it != wids.end(); ++it) {
                                    const DirtyWin& dw = dwin[*it];
                                    if (dw.ws >= re_a) break;
                                    if (rs_a <= dw.ws && re_a >= dw.we) {
                                        hit_wins.push_back(*it);
                                    }
                                }
                                if (!hit_wins.empty()) {
                                    q_starts.assign(hit_wins.size(), -1);
                                    q_ends.assign(hit_wins.size(), -1);
                                    uint32_t srpos = rs_a;
                                    int32_t sqpos = rev ? (reg.qe - 1) : reg.qs;
                                    size_t cur_w = 0;
                                    for (uint32_t ci = 0; ci < reg.p->n_cigar && cur_w < hit_wins.size(); ++ci) {
                                        uint32_t op = reg.p->cigar[ci] & 0xfu;
                                        uint32_t len = reg.p->cigar[ci] >> 4;
                                        if (op == MM_CIGAR_MATCH || op == MM_CIGAR_EQ_MATCH || op == MM_CIGAR_X_MISMATCH) {
                                            uint32_t r_next = srpos + len;
                                            while (cur_w < hit_wins.size()) {
                                                const DirtyWin& dw = dwin[hit_wins[cur_w]];
                                                if (q_starts[cur_w] < 0 && dw.ws >= srpos && dw.ws < r_next) {
                                                    q_starts[cur_w] = sqpos + static_cast<int32_t>(dw.ws - srpos) * qstep;
                                                }
                                                if (dw.we >= srpos && dw.we <= r_next) {
                                                    q_ends[cur_w] = sqpos + static_cast<int32_t>(dw.we - srpos) * qstep;
                                                    ++cur_w;
                                                } else {
                                                    break;
                                                }
                                            }
                                            srpos = r_next;
                                            sqpos += static_cast<int32_t>(len) * qstep;
                                        } else if (op == MM_CIGAR_DEL || op == MM_CIGAR_N_SKIP) {
                                            uint32_t r_next = srpos + len;
                                            while (cur_w < hit_wins.size()) {
                                                const DirtyWin& dw = dwin[hit_wins[cur_w]];
                                                if (q_starts[cur_w] < 0 && dw.ws >= srpos && dw.ws < r_next) {
                                                    q_starts[cur_w] = sqpos;
                                                }
                                                if (dw.we >= srpos && dw.we <= r_next) {
                                                    q_ends[cur_w] = sqpos;
                                                    ++cur_w;
                                                } else {
                                                    break;
                                                }
                                            }
                                            srpos = r_next;
                                        } else if (op == MM_CIGAR_INS || op == MM_CIGAR_SOFTCLIP) {
                                            sqpos += static_cast<int32_t>(len) * qstep;
                                        }
                                    }

                                    uint16_t rw = static_cast<uint16_t>(
                                        std::max(1, std::min(10, static_cast<int>(rd.mean_q) / 2))
                                    );
                                    for (size_t hi = 0; hi < hit_wins.size(); ++hi) {
                                        if (q_starts[hi] < 0 || q_ends[hi] < 0) continue;
                                        uint32_t wid = hit_wins[hi];
                                        uint32_t wlen = dwin[wid].we - dwin[wid].ws;
                                        int32_t slen = rev ? (q_starts[hi] - q_ends[hi]) : (q_ends[hi] - q_starts[hi]);
                                        if (slen <= 0 || static_cast<uint32_t>(slen) * 100 < wlen * 65 ||
                                            static_cast<uint32_t>(slen) * 100 > wlen * 135) {
                                            continue;
                                        }
                                        std::string slice;
                                        slice.reserve(static_cast<size_t>(slen));
                                        if (!rev) {
                                            if (q_starts[hi] >= 0 && q_ends[hi] <= qlen) {
                                                slice.assign(rd.seq, static_cast<size_t>(q_starts[hi]), static_cast<size_t>(slen));
                                            }
                                        } else {
                                            if (q_starts[hi] < qlen && q_ends[hi] >= -1) {
                                                for (int32_t k = 0; k < slen; ++k) {
                                                    slice.push_back(comp_base(rd.seq[q_starts[hi] - k]));
                                                }
                                            }
                                        }
                                        if (slice.empty()) continue;

                                        std::lock_guard<std::mutex> lk(win_mtx[wid]);
                                        auto& dw = dwin[wid];
                                        if (dw.reads.size() < MAX_POA_READS) {
                                            dw.reads.push_back({std::move(slice), rw});
                                            dw.quals.push_back(rd.mean_q);
                                        } else {
                                            size_t min_i = 0;
                                            for (size_t k = 1; k < dw.quals.size(); ++k) {
                                                if (dw.quals[k] < dw.quals[min_i]) min_i = k;
                                            }
                                            if (rd.mean_q > dw.quals[min_i]) {
                                                dw.reads[min_i] = {std::move(slice), rw};
                                                dw.quals[min_i] = rd.mean_q;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        free(reg.p);
                    }
                    free(regs);
                    if (round == 0) {
                        read_primary_ctg[ri] = best_rid;
                    }
                }
            }
            mm_tbuf_destroy(tbuf);
        };

        std::vector<std::thread> threads;
        threads.reserve(n_threads);
        for (int t = 0; t < n_threads; ++t) {
            threads.emplace_back(worker);
        }
        for (auto& th : threads) th.join();
        mm_idx_destroy(mi);

        stats.total_alignments += aln_count.load();

        // If we collected dirty-window slices during this round, run banded affine-gap POA in parallel
        if (collect_poa) {
            std::atomic<uint32_t> next_win{0};
            const uint32_t n_dwin = static_cast<uint32_t>(dwin.size());
            auto poa_worker = [&]() {
                while (true) {
                    uint32_t wid = next_win.fetch_add(1, std::memory_order_relaxed);
                    if (wid >= n_dwin) break;
                    DirtyWin& dw = dwin[wid];
                    if (dw.reads.size() < 6) continue;
                    std::string backbone = contigs[dw.ctg_idx].seq.substr(dw.ws, dw.we - dw.ws);
                    std::string cons = poa_consensus(backbone, dw.reads, 48, 0.50, 0.50);
                    uint32_t wlen = dw.we - dw.ws;
                    if (cons.size() * 100 >= wlen * 70 && cons.size() * 100 <= wlen * 130) {
                        dw.polished = std::move(cons);
                    }
                    dw.reads.clear();
                    dw.reads.shrink_to_fit();
                }
            };
            std::vector<std::thread> pthreads;
            pthreads.reserve(n_threads);
            for (int t = 0; t < n_threads; ++t) pthreads.emplace_back(poa_worker);
            for (auto& th : pthreads) th.join();
        }

        // Call consensus for each contig (fusing POA-polished dirty windows with pileup clean windows)
        for (size_t i = 0; i < n_ctg; ++i) {
            if (round >= rounds && ctg_converged[i]) continue;
            const uint64_t ctg_edits_before = stats.subs_corrected + stats.ins_corrected + stats.del_corrected;
            Contig& ctg = contigs[i];
            ContigPileup& cp = pileups[i];
            const uint32_t L = cp.orig_len;
            const uint32_t pad = cp.pad_len;

            // Merge circular padded region [L, L+pad) back into [0, pad)
            if (pad > 0) {
                for (uint32_t k = 0; k < pad; ++k) {
                    const PosPileup& src = cp.pos[L + k];
                    PosPileup& dst = cp.pos[k];
                    for (int b = 0; b < 5; ++b) {
                        uint32_t nv = static_cast<uint32_t>(dst.w[b]) + src.w[b];
                        dst.w[b] = (nv > 65535u) ? 65535u : static_cast<uint16_t>(nv);
                    }
                    uint32_t nc = static_cast<uint32_t>(dst.cov) + src.cov;
                    dst.cov = (nc > 65535u) ? 65535u : static_cast<uint16_t>(nc);
                    if (src.ins_key[0]) dst.add_ins(src.ins_key[0], src.ins_w[0]);
                    if (src.ins_key[1]) dst.add_ins(src.ins_key[1], src.ins_w[1]);
                }
            }

            std::string new_seq;
            new_seq.reserve(L + L / 100);
            uint64_t cov_sum = 0;

            std::vector<uint16_t> win_indel_cols((L / POA_WIN_SIZE) + 4, 0);
            std::vector<uint16_t> win_disagree_cols((L / POA_WIN_SIZE) + 4, 0);

            const auto& wids = ctg_dwin_ids[i];
            size_t next_poa_idx = 0;
            while (next_poa_idx < wids.size() && dwin[wids[next_poa_idx]].polished.empty()) {
                ++next_poa_idx;
            }

            for (uint32_t p = 0; p < L; ++p) {
                if (next_poa_idx < wids.size() && p == dwin[wids[next_poa_idx]].ws) {
                    const DirtyWin& dw = dwin[wids[next_poa_idx]];
                    new_seq.append(dw.polished);
                    for (uint32_t q = dw.ws; q < dw.we && q < L; ++q) {
                        cov_sum += cp.pos[q].cov;
                    }
                    p = dw.we - 1;
                    ++next_poa_idx;
                    while (next_poa_idx < wids.size() && dwin[wids[next_poa_idx]].polished.empty()) {
                        ++next_poa_idx;
                    }
                    continue;
                }

                // R9 Homopolymer RLE consensus on non-POA long homopolymers (>= 4 bp, >= 10 spanning reads)
                // Only fires if no position inside the run has a majority non-homopolymer substitution.
                if (collect_rle && hp_at[i][p] >= 0) {
                    const HpRun& hr = hp_runs[i][hp_at[i][p]];
                    uint32_t orig_len = hr.end - hr.start;
                    if (p == hr.start && orig_len >= 4) {
                        bool has_sub = false;
                        for (uint32_t q = hr.start; q < hr.end && q < L; ++q) {
                            const PosPileup& qp_pos = cp.pos[q];
                            uint32_t tw = static_cast<uint32_t>(qp_pos.w[0]) + qp_pos.w[1] + qp_pos.w[2] + qp_pos.w[3] + qp_pos.w[4];
                            if (qp_pos.cov >= 2 && tw > 0) {
                                int bb = 0;
                                uint16_t bw = qp_pos.w[0];
                                for (int b = 1; b < 5; ++b) {
                                    if (qp_pos.w[b] > bw) { bw = qp_pos.w[b]; bb = b; }
                                }
                                if (bb != 4 && idx_to_base(bb) != hr.base) {
                                    has_sub = true;
                                    break;
                                }
                            }
                        }
                        uint32_t tot_obs = 0;
                        for (int b = 1; b < 16; ++b) tot_obs += hr.cnt[b];
                        if (!has_sub && tot_obs >= 50) {
                            // Gentle quality-weighted quantile target: 0.50 (Q=14) -> 0.58 (Q<=10.5)
                            double t = std::max(0.0, std::min(1.0, (14.0 - in_stats.mean_q) / 3.5));
                            double q_target = 0.50 + 0.08 * t;
                            uint32_t thresh = static_cast<uint32_t>(std::ceil(q_target * static_cast<double>(tot_obs)));
                            uint32_t acc = 0;
                            uint32_t rle_len = orig_len;
                            for (uint32_t b = 1; b < 16; ++b) {
                                acc += hr.cnt[b];
                                if (acc >= thresh) { rle_len = b; break; }
                            }
                            // Clamp upward adjustment to +2 bp; only expand under-called R9 homopolymers
                            // (never shrink, since R9 reads are deletion-biased and pileup already handles insertions).
                            if (rle_len > orig_len) {
                                if (rle_len > orig_len + 2) rle_len = orig_len + 2;
                                new_seq.append(rle_len, hr.base);
                                for (uint32_t q = hr.start; q < hr.end && q < L; ++q) {
                                    cov_sum += cp.pos[q].cov;
                                }
                                // Preserve any non-homopolymer majority insertion after hr.end - 1
                                const PosPileup& end_pp = cp.pos[hr.end - 1];
                                uint32_t end_tw = static_cast<uint32_t>(end_pp.w[0]) + end_pp.w[1] + end_pp.w[2] + end_pp.w[3] + end_pp.w[4];
                                if (end_pp.cov >= 3 && end_tw > 0 && end_pp.ins_key[0] != 0) {
                                    uint32_t bk = (end_pp.ins_w[1] > end_pp.ins_w[0]) ? end_pp.ins_key[1] : end_pp.ins_key[0];
                                    uint16_t biw = (end_pp.ins_w[1] > end_pp.ins_w[0]) ? end_pp.ins_w[1] : end_pp.ins_w[0];
                                    if (static_cast<uint32_t>(biw) * 2 > end_tw) {
                                        std::string tmp_ins;
                                        unpack_ins(bk, tmp_ins);
                                        bool is_hp_ins = !tmp_ins.empty();
                                        for (char c : tmp_ins) { if (c != hr.base) { is_hp_ins = false; break; } }
                                        if (!is_hp_ins) new_seq.append(tmp_ins);
                                    }
                                }
                                stats.ins_corrected += (rle_len - orig_len);
                                p = hr.end - 1;
                                continue;
                            }
                        }
                    }
                }
                const PosPileup& pp = cp.pos[p];
                cov_sum += pp.cov;
                uint32_t tot_w = static_cast<uint32_t>(pp.w[0]) + pp.w[1] + pp.w[2] + pp.w[3] + pp.w[4];
                char orig_b = ctg.seq[p];
                uint32_t widx = static_cast<uint32_t>(new_seq.size()) / POA_WIN_SIZE;
                if (widx >= win_indel_cols.size()) {
                    win_indel_cols.resize(widx + 4, 0);
                    win_disagree_cols.resize(widx + 4, 0);
                }

                if (pp.cov < 2 || tot_w == 0) {
                    new_seq.push_back(orig_b);
                } else {
                    int best_b = 0;
                    uint16_t best_w = pp.w[0];
                    for (int b = 1; b < 5; ++b) {
                        if (pp.w[b] > best_w) {
                            best_w = pp.w[b];
                            best_b = b;
                        }
                    }
                    if (pp.cov >= 6) {
                        bool is_indel_dis = (static_cast<uint32_t>(pp.w[4]) * 4 >= tot_w) ||
                                            (static_cast<uint32_t>(pp.ins_tot_w) * 4 >= tot_w);
                        if (is_indel_dis) win_indel_cols[widx]++;
                        if (is_indel_dis || static_cast<uint32_t>(best_w) * 4 < tot_w * 3) {
                            win_disagree_cols[widx]++;
                        }
                    }
                    if (best_b == 4) {
                        stats.del_corrected++;
                    } else {
                        char nb = idx_to_base(best_b);
                        if (nb != orig_b) stats.subs_corrected++;
                        new_seq.push_back(nb);
                    }
                }

                // Check majority insertion after position p using smooth QualityProfile threshold:
                // At Q>=20: ins_min_top_frac == 0.50 (requires exact top insertion > 50%).
                // At Q<20: scales smoothly down to 0.25 at Q<=10 when total insertion weight > 50%.
                if (pp.cov >= 3 && tot_w > 0 && pp.ins_key[0] != 0) {
                    uint32_t best_key = (pp.ins_w[1] > pp.ins_w[0]) ? pp.ins_key[1] : pp.ins_key[0];
                    uint16_t best_iw = (pp.ins_w[1] > pp.ins_w[0]) ? pp.ins_w[1] : pp.ins_w[0];
                    bool emit_ins = (static_cast<uint32_t>(best_iw) * 2 > tot_w);
                    if (!emit_ins && qp.ins_min_top_frac < 0.50 &&
                        static_cast<uint32_t>(pp.ins_tot_w) * 2 > tot_w &&
                        static_cast<double>(best_iw) >= qp.ins_min_top_frac * static_cast<double>(tot_w)) {
                        emit_ins = true;
                    }
                    if (emit_ins) {
                        uint32_t ilen = best_key >> 28;
                        unpack_ins(best_key, new_seq);
                        stats.ins_corrected += ilen;
                    }
                }
            }

            ctg.seq = std::move(new_seq);
            ctg.mean_depth = (L > 0) ? (static_cast<double>(cov_sum) / static_cast<double>(L)) : 0.0;

            // Mark contig converged if edit rate on this round is < 0.01% (for extra rounds >= rounds)
            if (round + 1 >= rounds && L > 0) {
                uint64_t ctg_edits = (stats.subs_corrected + stats.ins_corrected + stats.del_corrected) - ctg_edits_before;
                if (ctg_edits * 10000ULL <= L) {
                    ctg_converged[i] = 1;
                }
            }

            uint32_t n_wins = (ctg.seq.size() >= POA_WIN_SIZE)
                ? static_cast<uint32_t>((ctg.seq.size() + POA_WIN_SIZE - 1) / POA_WIN_SIZE)
                : 0;
            dirty_windows[i].assign(n_wins, 0);
            for (uint32_t w = 0; w < n_wins; ++w) {
                if (w < win_indel_cols.size() &&
                    (win_indel_cols[w] >= 3 || win_disagree_cols[w] >= 8)) {
                    dirty_windows[i][w] = 1;
                }
            }
        }

        // After Round 1 polishing (when base accuracy is already high), trim circular overhangs
        // and tandem duplications on plasmids (<= 500 kb) so Round 2+ polishes the single circular
        // copy cleanly and post-polishing deduplication catches any equal-length circular duplicates.
        if (round == 0 && rounds >= 2) {
            for (size_t ci = 0; ci < contigs.size(); ++ci) {
                auto& ctg = contigs[ci];
                if (ctg.seq.size() >= 500 && ctg.seq.size() <= 500000) {
                    bool was_circ = ctg.circular;
                    if (trim_tandem_and_overhang(ctg.seq, ctg.circular)) {
                        ctg.circular_overlap = 0;
                        dirty_windows[ci].clear(); // length changed; skip POA slicing on trimmed plasmid
                        if (!was_circ && ctg.circular) {
                            gfa_links.push_back({ctg.id, '+', ctg.id, '+', 0});
                        }
                    }
                }
            }
            // Cap ultra-high-copy plasmid reads to top-Q 80x on Rounds 2+ to avoid wasting
            // minimap2 CIGAR time on 500x-3000x small plasmids.
            std::vector<std::vector<uint32_t>> ctg_reads(n_ctg);
            for (uint32_t ri = 0; ri < n_reads; ++ri) {
                int32_t cid = read_primary_ctg[ri];
                if (cid >= 0 && static_cast<size_t>(cid) < n_ctg && contigs[cid].mean_depth > 80.0) {
                    ctg_reads[cid].push_back(ri);
                }
            }
            for (size_t ci = 0; ci < n_ctg; ++ci) {
                auto& rv = ctg_reads[ci];
                if (rv.size() <= 40) continue;
                std::sort(rv.begin(), rv.end(), [&](uint32_t a, uint32_t b) {
                    return polish_reads[a].mean_q > polish_reads[b].mean_q;
                });
                uint64_t cap_bp = 80ULL * contigs[ci].seq.size();
                uint64_t acc_bp = 0;
                for (size_t k = 0; k < rv.size(); ++k) {
                    if (k >= 40 && acc_bp >= cap_bp) {
                        read_skip[rv[k]] = 1;
                    } else {
                        acc_bp += polish_reads[rv[k]].seq.size();
                    }
                }
            }
        }

        // In auto mode, stop after `rounds` unless indel edits haven't converged yet (>0.2% of bp)
        if (round + 1 >= rounds) {
            uint64_t total_bp = 0;
            for (const auto& ctg : contigs) total_bp += ctg.seq.size();
            uint64_t round_indels = (stats.ins_corrected + stats.del_corrected) - prev_indels;
            if (total_bp == 0 || round_indels * 500ULL <= total_bp) {
                break;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Post-polishing filtering: min length, min depth, and containment deduplication
    // -------------------------------------------------------------------------
    std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.mean_depth > b.mean_depth;
    });

    std::vector<uint8_t> keep(contigs.size(), 1);
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (static_cast<int>(contigs[i].seq.size()) < cfg.min_contig_len) {
            keep[i] = 0;
        } else if (rounds > 0 && contigs[i].mean_depth < cfg.min_contig_depth) {
            keep[i] = 0;
            stats.low_depth_removed++;
        }
    }

    // Redundant/contained contig removal via libminimap2 (asm20)
    if (!cfg.keep_redundant && contigs.size() > 1) {
        std::vector<size_t> active_idx;
        std::vector<std::string> dedup_targets;
        std::vector<const char*> seq_ptrs;
        for (size_t i = 0; i < contigs.size(); ++i) {
            if (keep[i]) {
                active_idx.push_back(i);
                // Double short circular contigs (<25 kb) so rotated identical plasmids align end-to-end
                if (contigs[i].circular && contigs[i].seq.size() < 25000) {
                    std::string dbl;
                    dbl.reserve(contigs[i].seq.size() * 2);
                    dbl.append(contigs[i].seq);
                    dbl.append(contigs[i].seq);
                    dedup_targets.push_back(std::move(dbl));
                } else {
                    dedup_targets.push_back(contigs[i].seq);
                }
            }
        }
        seq_ptrs.reserve(dedup_targets.size());
        for (const auto& s : dedup_targets) seq_ptrs.push_back(s.c_str());
        if (active_idx.size() > 1) {
            mm_idxopt_t iopt;
            mm_mapopt_t mopt;
            mm_set_opt(nullptr, &iopt, &mopt);
            mm_set_opt("asm20", &iopt, &mopt);
            mopt.flag |= MM_F_NO_DIAG;

            mm_idx_t* mi = mm_idx_str(
                iopt.w, iopt.k,
                (iopt.flag & MM_I_HPC) ? 1 : 0,
                iopt.bucket_bits,
                static_cast<int>(active_idx.size()),
                seq_ptrs.data(),
                nullptr
            );
            mm_mapopt_update(&mopt, mi);
            mm_tbuf_t* tbuf = mm_tbuf_init();

            for (size_t ai = 1; ai < active_idx.size(); ++ai) {
                size_t ci = active_idx[ai];
                const std::string& seq = contigs[ci].seq;
                int n_reg = 0;
                mm_reg1_t* regs = mm_map(
                    mi, static_cast<int>(seq.size()), seq.c_str(), &n_reg, tbuf, &mopt, nullptr
                );

                std::vector<std::pair<uint32_t, uint32_t>> ivs;
                for (int r = 0; r < n_reg; ++r) {
                    const mm_reg1_t& reg = regs[r];
                    if (reg.rid < static_cast<int32_t>(ai) && keep[active_idx[reg.rid]]) {
                        if (reg.blen > 0 && static_cast<double>(reg.mlen) / reg.blen >= 0.40) {
                            ivs.push_back({static_cast<uint32_t>(reg.qs), static_cast<uint32_t>(reg.qe)});
                        }
                    }
                    free(reg.p);
                }
                free(regs);

                if (!ivs.empty()) {
                    std::sort(ivs.begin(), ivs.end());
                    uint64_t covered = 0;
                    uint32_t cs = ivs[0].first, ce = ivs[0].second;
                    for (size_t k = 1; k < ivs.size(); ++k) {
                        if (ivs[k].first <= ce) {
                            if (ivs[k].second > ce) ce = ivs[k].second;
                        } else {
                            covered += (ce - cs);
                            cs = ivs[k].first;
                            ce = ivs[k].second;
                        }
                    }
                    covered += (ce - cs);
                    if (static_cast<double>(covered) >= 0.88 * static_cast<double>(seq.size())) {
                        keep[ci] = 0;
                        stats.redundant_removed++;
                    }
                }
            }

            mm_tbuf_destroy(tbuf);
            mm_idx_destroy(mi);
        }
    }

    // Build old_id -> new_id map and filter contigs + GFA links
    std::unordered_map<uint32_t, uint32_t> id_map;
    std::vector<Contig> filtered;
    filtered.reserve(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (!keep[i]) continue;
        uint32_t new_id = static_cast<uint32_t>(filtered.size());
        id_map[contigs[i].id] = new_id;
        contigs[i].id = new_id;
        char buf[32];
        std::snprintf(buf, sizeof(buf), "ctg%05u", new_id + 1);
        contigs[i].name = buf;
        filtered.push_back(std::move(contigs[i]));
    }
    contigs = std::move(filtered);

    std::vector<GfaLink> filtered_links;
    filtered_links.reserve(gfa_links.size());
    for (auto lk : gfa_links) {
        auto it1 = id_map.find(lk.from_id);
        auto it2 = id_map.find(lk.to_id);
        if (it1 != id_map.end() && it2 != id_map.end()) {
            lk.from_id = it1->second;
            lk.to_id = it2->second;
            filtered_links.push_back(lk);
        }
    }
    gfa_links = std::move(filtered_links);
}

} // namespace kopeka
