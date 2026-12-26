#include "poa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define KOPEKA_POA_NEON 1
#elif defined(__AVX2__)
#include <immintrin.h>
#define KOPEKA_POA_AVX2 1
#endif

namespace kopeka {

namespace {

inline int base2idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char idx2base(uint8_t b) {
    static constexpr char LUT[4] = {'A', 'C', 'G', 'T'};
    return LUT[b & 3u];
}

struct PoaNode {
    uint8_t base = 0;         // 0..3 (A,C,G,T)
    uint32_t rank = 0;        // approximate backbone coordinate (for banding)
    uint32_t weight = 0;      // sum of read weights passing through this node
    int32_t align_group = -1; // column group ID (for merging identical aligned bases)
    std::vector<uint32_t> in_edges;
    std::vector<uint32_t> in_w;
    std::vector<uint32_t> out_edges;
};

class PoaGraph {
public:
    explicit PoaGraph(const std::string& backbone) : backbone_len_(static_cast<uint32_t>(backbone.size())) {
        nodes_.reserve(backbone.size() * 2 + 64);
        groups_.reserve(backbone.size() * 2 + 64);

        // Node 0 = virtual START, Node 1 = virtual END
        nodes_.push_back(PoaNode{0, 0, 0, -1, {}, {}, {}});
        nodes_.push_back(PoaNode{0, backbone_len_ + 1, 0, -1, {}, {}, {}});

        uint32_t prev = 0;
        for (uint32_t i = 0; i < backbone_len_; ++i) {
            int bi = base2idx(backbone[i]);
            if (bi < 0) bi = 0;
            uint32_t nid = add_node(static_cast<uint8_t>(bi), i + 1, 1, -1);
            add_edge(prev, nid, 1);
            prev = nid;
        }
        add_edge(prev, 1, 1);
        total_weight_ = 1;
    }

    void add_read(const std::string& seq, uint16_t read_w, int min_band) {
        const uint32_t M = static_cast<uint32_t>(seq.size());
        if (M == 0) return;

        topo_sort();
        const uint32_t N = static_cast<uint32_t>(topo_.size());
        const uint32_t num_nodes = static_cast<uint32_t>(nodes_.size());
        if (N != num_nodes) return; // safety guard

        // Dynamic band width: wide enough to accommodate large indels (e.g., 50+ bp)
        const int len_diff = std::abs(static_cast<int>(M) - static_cast<int>(backbone_len_));
        const int band = std::max(min_band, len_diff + 32);

        std::vector<int32_t> j_lo(num_nodes, 0);
        std::vector<int32_t> j_hi(num_nodes, 0);
        std::vector<uint32_t> row_off(num_nodes, 0);

        const double scale = (backbone_len_ > 0)
            ? (static_cast<double>(M) / static_cast<double>(backbone_len_))
            : 1.0;

        uint32_t total_cells = 0;
        for (uint32_t ti = 0; ti < N; ++ti) {
            uint32_t u = topo_[ti];
            if (u == 0) {
                j_lo[u] = 0;
                j_hi[u] = 0;
            } else if (u == 1) {
                j_lo[u] = static_cast<int32_t>(M);
                j_hi[u] = static_cast<int32_t>(M);
            } else {
                int32_t center = static_cast<int32_t>(std::lround(static_cast<double>(nodes_[u].rank) * scale));
                j_lo[u] = std::max<int32_t>(0, center - band);
                j_hi[u] = std::min<int32_t>(static_cast<int32_t>(M), center + band);
            }
            row_off[u] = total_cells;
            total_cells += static_cast<uint32_t>(j_hi[u] - j_lo[u] + 1);
        }

        // Affine-gap scoring: gap of length k costs (GAP_OPEN + k * GAP_EXT)
        static constexpr int32_t NEG_INF = -100000000;
        static constexpr int32_t SCORE_MATCH = 5;
        static constexpr int32_t SCORE_MISMATCH = -4;
        static constexpr int32_t GAP_OPEN = -6;
        static constexpr int32_t GAP_EXT = -1;
        static constexpr int32_t GAP_OE = GAP_OPEN + GAP_EXT;

        // 3 affine DP states per banded cell:
        // H: best overall score at (u, j)
        // D: best score ending with deletion in read (graph edge p -> u, same j)
        // I: best score ending with insertion in read (same node u, j-1 -> j)
        std::vector<int32_t> H(total_cells, NEG_INF);
        std::vector<int32_t> D(total_cells, NEG_INF);
        std::vector<int32_t> I(total_cells, NEG_INF);

        // Backtrace tables:
        // bt_h_node: predecessor node for Match/Mismatch into H (or end node)
        // bt_d_node: predecessor node for Deletion into D
        // bt_flags:
        //   bits 0..1: H source (0 = Match/Mismatch, 1 = D, 2 = I)
        //   bit  2:    D source (0 = opened from H[p,j], 1 = extended from D[p,j])
        //   bit  3:    I source (0 = opened from H[u,j-1], 1 = extended from I[u,j-1])
        std::vector<uint32_t> bt_h_node(total_cells, UINT32_MAX);
        std::vector<uint32_t> bt_d_node(total_cells, UINT32_MAX);
        std::vector<uint8_t> bt_flags(total_cells, 0);

        std::vector<int32_t> qbase(M + 1, -1);
        for (uint32_t j = 1; j <= M; ++j) {
            qbase[j] = static_cast<int32_t>(base2idx(seq[j - 1]));
        }

        H[row_off[0]] = 0;

        for (uint32_t ti = 1; ti < N; ++ti) {
            uint32_t u = topo_[ti];
            const int32_t lo = j_lo[u];
            const int32_t hi = j_hi[u];
            const uint32_t off_u = row_off[u];
            const bool is_end = (u == 1);
            const int32_t ub = static_cast<int32_t>(nodes_[u].base);

            for (uint32_t p : nodes_[u].in_edges) {
                const int32_t plo = j_lo[p];
                const int32_t phi = j_hi[p];
                const uint32_t off_p = row_off[p];

                if (is_end) {
                    if (static_cast<int32_t>(M) >= plo && static_cast<int32_t>(M) <= phi) {
                        int32_t sc = H[off_p + static_cast<uint32_t>(static_cast<int32_t>(M) - plo)];
                        if (sc > H[off_u]) {
                            H[off_u] = sc;
                            bt_h_node[off_u] = p;
                        }
                    }
                    continue;
                }

                // 1) Deletion in read: (p, j) -> (u, j)  [SIMD-vectorized over j]
                const int32_t j_start = std::max(lo, plo);
                const int32_t j_end = std::min(hi, phi);
                int32_t j = j_start;
#ifdef KOPEKA_POA_NEON
                {
                    const int32x4_t v_gap_oe  = vdupq_n_s32(GAP_OE);
                    const int32x4_t v_gap_ext = vdupq_n_s32(GAP_EXT);
                    const uint32x4_t v_p      = vdupq_n_u32(p);
                    for (; j + 3 <= j_end; j += 4) {
                        const uint32_t pidx = off_p + static_cast<uint32_t>(j - plo);
                        const uint32_t idx  = off_u + static_cast<uint32_t>(j - lo);
                        int32x4_t vh = vaddq_s32(vld1q_s32(&H[pidx]), v_gap_oe);
                        int32x4_t vd = vaddq_s32(vld1q_s32(&D[pidx]), v_gap_ext);
                        uint32x4_t ext_mask = vcgtq_s32(vd, vh);
                        int32x4_t vcand = vmaxq_s32(vh, vd);
                        int32x4_t vcur  = vld1q_s32(&D[idx]);
                        uint32x4_t imp  = vcgtq_s32(vcand, vcur);
                        if (vmaxvq_u32(imp)) {
                            vst1q_s32(&D[idx], vbslq_s32(imp, vcand, vcur));
                            vst1q_u32(&bt_d_node[idx], vbslq_u32(imp, v_p, vld1q_u32(&bt_d_node[idx])));
                            uint32_t imp_arr[4], ext_arr[4];
                            vst1q_u32(imp_arr, imp);
                            vst1q_u32(ext_arr, ext_mask);
                            for (int k = 0; k < 4; ++k) {
                                if (imp_arr[k]) {
                                    bt_flags[idx + k] = static_cast<uint8_t>((bt_flags[idx + k] & ~4u) | (ext_arr[k] ? 4u : 0u));
                                }
                            }
                        }
                    }
                }
#elif defined(KOPEKA_POA_AVX2)
                {
                    const __m256i v_gap_oe  = _mm256_set1_epi32(GAP_OE);
                    const __m256i v_gap_ext = _mm256_set1_epi32(GAP_EXT);
                    const __m256i v_p       = _mm256_set1_epi32(static_cast<int32_t>(p));
                    for (; j + 7 <= j_end; j += 8) {
                        const uint32_t pidx = off_p + static_cast<uint32_t>(j - plo);
                        const uint32_t idx  = off_u + static_cast<uint32_t>(j - lo);
                        __m256i vh = _mm256_add_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H[pidx])), v_gap_oe);
                        __m256i vd = _mm256_add_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&D[pidx])), v_gap_ext);
                        __m256i ext_mask = _mm256_cmpgt_epi32(vd, vh);
                        __m256i vcand = _mm256_max_epi32(vh, vd);
                        __m256i vcur  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&D[idx]));
                        __m256i imp   = _mm256_cmpgt_epi32(vcand, vcur);
                        int imp_bits  = _mm256_movemask_ps(_mm256_castsi256_ps(imp));
                        if (imp_bits) {
                            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&D[idx]), _mm256_blendv_epi8(vcur, vcand, imp));
                            __m256i vcur_n = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&bt_d_node[idx]));
                            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&bt_d_node[idx]), _mm256_blendv_epi8(vcur_n, v_p, imp));
                            int ext_bits = _mm256_movemask_ps(_mm256_castsi256_ps(ext_mask));
                            for (int k = 0; k < 8; ++k) {
                                if (imp_bits & (1 << k)) {
                                    bt_flags[idx + k] = static_cast<uint8_t>((bt_flags[idx + k] & ~4u) | ((ext_bits & (1 << k)) ? 4u : 0u));
                                }
                            }
                        }
                    }
                }
#endif
                for (; j <= j_end; ++j) {
                    const uint32_t pidx = off_p + static_cast<uint32_t>(j - plo);
                    const int32_t h_open = H[pidx] + GAP_OE;
                    const int32_t d_ext  = D[pidx] + GAP_EXT;
                    int32_t d_cand = h_open;
                    uint8_t d_is_ext = 0;
                    if (d_ext > d_cand) {
                        d_cand = d_ext;
                        d_is_ext = 1;
                    }
                    const uint32_t idx = off_u + static_cast<uint32_t>(j - lo);
                    if (d_cand > D[idx]) {
                        D[idx] = d_cand;
                        bt_d_node[idx] = p;
                        bt_flags[idx] = static_cast<uint8_t>((bt_flags[idx] & ~4u) | (d_is_ext << 2));
                    }
                }

                // 2) Match / Mismatch: (p, j-1) -> (u, j)  [SIMD-vectorized over j]
                const int32_t jm_start = std::max(lo, std::max<int32_t>(1, plo + 1));
                const int32_t jm_end = std::min(hi, phi + 1);
                int32_t jm = jm_start;
#ifdef KOPEKA_POA_NEON
                {
                    const int32x4_t v_ub    = vdupq_n_s32(ub);
                    const int32x4_t v_match = vdupq_n_s32(SCORE_MATCH);
                    const int32x4_t v_mis   = vdupq_n_s32(SCORE_MISMATCH);
                    const uint32x4_t v_p    = vdupq_n_u32(p);
                    for (; jm + 3 <= jm_end; jm += 4) {
                        const uint32_t pidx = off_p + static_cast<uint32_t>(jm - 1 - plo);
                        const uint32_t idx  = off_u + static_cast<uint32_t>(jm - lo);
                        int32x4_t vqb = vld1q_s32(&qbase[jm]);
                        uint32x4_t eq = vceqq_s32(vqb, v_ub);
                        int32x4_t vsc = vbslq_s32(eq, v_match, v_mis);
                        int32x4_t vcand = vaddq_s32(vld1q_s32(&H[pidx]), vsc);
                        int32x4_t vcur  = vld1q_s32(&H[idx]);
                        uint32x4_t imp  = vcgtq_s32(vcand, vcur);
                        if (vmaxvq_u32(imp)) {
                            vst1q_s32(&H[idx], vbslq_s32(imp, vcand, vcur));
                            vst1q_u32(&bt_h_node[idx], vbslq_u32(imp, v_p, vld1q_u32(&bt_h_node[idx])));
                            uint32_t imp_arr[4];
                            vst1q_u32(imp_arr, imp);
                            for (int k = 0; k < 4; ++k) {
                                if (imp_arr[k]) {
                                    bt_flags[idx + k] = static_cast<uint8_t>(bt_flags[idx + k] & ~3u);
                                }
                            }
                        }
                    }
                }
#elif defined(KOPEKA_POA_AVX2)
                {
                    const __m256i v_ub    = _mm256_set1_epi32(ub);
                    const __m256i v_match = _mm256_set1_epi32(SCORE_MATCH);
                    const __m256i v_mis   = _mm256_set1_epi32(SCORE_MISMATCH);
                    const __m256i v_p     = _mm256_set1_epi32(static_cast<int32_t>(p));
                    for (; jm + 7 <= jm_end; jm += 8) {
                        const uint32_t pidx = off_p + static_cast<uint32_t>(jm - 1 - plo);
                        const uint32_t idx  = off_u + static_cast<uint32_t>(jm - lo);
                        __m256i vqb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&qbase[jm]));
                        __m256i eq  = _mm256_cmpeq_epi32(vqb, v_ub);
                        __m256i vsc = _mm256_blendv_epi8(v_mis, v_match, eq);
                        __m256i vcand = _mm256_add_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H[pidx])), vsc);
                        __m256i vcur  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&H[idx]));
                        __m256i imp   = _mm256_cmpgt_epi32(vcand, vcur);
                        int imp_bits  = _mm256_movemask_ps(_mm256_castsi256_ps(imp));
                        if (imp_bits) {
                            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&H[idx]), _mm256_blendv_epi8(vcur, vcand, imp));
                            __m256i vcur_n = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(&bt_h_node[idx]));
                            _mm256_storeu_si256(reinterpret_cast<__m256i*>(&bt_h_node[idx]), _mm256_blendv_epi8(vcur_n, v_p, imp));
                            for (int k = 0; k < 8; ++k) {
                                if (imp_bits & (1 << k)) {
                                    bt_flags[idx + k] = static_cast<uint8_t>(bt_flags[idx + k] & ~3u);
                                }
                            }
                        }
                    }
                }
#endif
                for (; jm <= jm_end; ++jm) {
                    const uint32_t pidx = off_p + static_cast<uint32_t>(jm - 1 - plo);
                    const int32_t ph = H[pidx];
                    if (ph <= NEG_INF / 2) continue;
                    const int32_t cand = ph + ((qbase[jm] == ub) ? SCORE_MATCH : SCORE_MISMATCH);
                    const uint32_t idx = off_u + static_cast<uint32_t>(jm - lo);
                    if (cand > H[idx]) {
                        H[idx] = cand;
                        bt_h_node[idx] = p;
                        bt_flags[idx] = static_cast<uint8_t>(bt_flags[idx] & ~3u); // H src = 0 (Match)
                    }
                }
            }

            // 3) Combine D into H, then compute I (insertion in read: (u, j-1) -> (u, j)) and combine into H
            if (!is_end) {
                for (int32_t j = lo; j <= hi; ++j) {
                    const uint32_t idx = off_u + static_cast<uint32_t>(j - lo);
                    if (D[idx] > H[idx]) {
                        H[idx] = D[idx];
                        bt_flags[idx] = static_cast<uint8_t>((bt_flags[idx] & ~3u) | 1u); // H src = 1 (D)
                    }
                    if (j > lo && j >= 1) {
                        const uint32_t prev_idx = idx - 1;
                        const int32_t h_open = (H[prev_idx] > NEG_INF / 2) ? (H[prev_idx] + GAP_OE) : NEG_INF;
                        const int32_t i_ext  = (I[prev_idx] > NEG_INF / 2) ? (I[prev_idx] + GAP_EXT) : NEG_INF;
                        int32_t i_cand = h_open;
                        uint8_t i_is_ext = 0;
                        if (i_ext > i_cand) {
                            i_cand = i_ext;
                            i_is_ext = 1;
                        }
                        if (i_cand > I[idx]) {
                            I[idx] = i_cand;
                            bt_flags[idx] = static_cast<uint8_t>((bt_flags[idx] & ~8u) | (i_is_ext << 3));
                        }
                        if (I[idx] > H[idx]) {
                            H[idx] = I[idx];
                            bt_flags[idx] = static_cast<uint8_t>((bt_flags[idx] & ~3u) | 2u); // H src = 2 (I)
                        }
                    }
                }
            }
        }

        if (H[row_off[1]] <= NEG_INF / 2) {
            return;
        }

        // Affine-state backtrace from (1, M, state=H) to (0, 0)
        struct Step {
            uint32_t j;    // 1..M
            uint32_t node; // aligned DAG node, or UINT32_MAX if insertion
            uint32_t rank_hint;
        };
        std::vector<Step> path;
        path.reserve(M + 16);

        uint32_t cur_u = bt_h_node[row_off[1]];
        if (cur_u == UINT32_MAX) return;
        int32_t cur_j = static_cast<int32_t>(M);
        uint8_t state = 0; // 0 = H, 1 = D, 2 = I
        uint32_t steps = 0;
        const uint32_t max_steps = M + num_nodes + 32;

        while (!(cur_u == 0 && cur_j == 0)) {
            if (++steps > max_steps || cur_j < j_lo[cur_u] || cur_j > j_hi[cur_u]) return;
            const uint32_t idx = row_off[cur_u] + static_cast<uint32_t>(cur_j - j_lo[cur_u]);
            const uint8_t fl = bt_flags[idx];

            if (state == 0) {
                const uint8_t hsrc = fl & 3u;
                if (hsrc == 0) {
                    // Match / Mismatch
                    uint32_t pn = bt_h_node[idx];
                    if (pn == UINT32_MAX) return;
                    path.push_back({static_cast<uint32_t>(cur_j), cur_u, nodes_[cur_u].rank});
                    cur_u = pn;
                    cur_j -= 1;
                    state = 0;
                } else if (hsrc == 1) {
                    state = 1; // enter D state at same (cur_u, cur_j)
                } else {
                    state = 2; // enter I state at same (cur_u, cur_j)
                }
            } else if (state == 1) {
                // Deletion in read: move (cur_u, cur_j) -> (pn, cur_j)
                uint32_t pn = bt_d_node[idx];
                if (pn == UINT32_MAX) return;
                state = (fl & 4u) ? 1 : 0;
                cur_u = pn;
            } else {
                // Insertion in read: move (cur_u, cur_j) -> (cur_u, cur_j - 1)
                if (cur_j <= 0) return;
                path.push_back({static_cast<uint32_t>(cur_j), UINT32_MAX, nodes_[cur_u].rank});
                state = (fl & 8u) ? 2 : 0;
                cur_j -= 1;
            }
        }

        std::reverse(path.begin(), path.end());

        // Thread read through DAG, merging identical bases in the same alignment column
        uint32_t prev_nid = 0;
        for (const auto& st : path) {
            int bi = qbase[st.j];
            if (bi < 0) bi = 0;
            uint8_t b = static_cast<uint8_t>(bi);
            uint32_t target_nid = UINT32_MAX;

            if (st.node != UINT32_MAX) {
                if (nodes_[st.node].base == b) {
                    target_nid = st.node;
                } else {
                    int32_t gid = nodes_[st.node].align_group;
                    if (gid >= 0) {
                        for (uint32_t mate : groups_[gid]) {
                            if (nodes_[mate].base == b) {
                                target_nid = mate;
                                break;
                            }
                        }
                    }
                    if (target_nid == UINT32_MAX) {
                        if (gid < 0) {
                            gid = static_cast<int32_t>(groups_.size());
                            groups_.push_back({st.node});
                            nodes_[st.node].align_group = gid;
                        }
                        target_nid = add_node(b, nodes_[st.node].rank, 0, gid);
                        groups_[gid].push_back(target_nid);
                    }
                }
            } else {
                // Fresh insertion node (guaranteed acyclic; subsequent reads align to it via DP)
                target_nid = add_node(b, st.rank_hint, 0, -1);
            }

            nodes_[target_nid].weight += read_w;
            add_edge(prev_nid, target_nid, read_w);
            prev_nid = target_nid;
        }
        add_edge(prev_nid, 1, read_w);
        total_weight_ += read_w;
    }

    std::string consensus(double min_support = 0.50, double hp_min_support = 0.50) {
        topo_sort();
        const uint32_t N = static_cast<uint32_t>(topo_.size());
        const uint32_t num_nodes = static_cast<uint32_t>(nodes_.size());

        const double half_w = min_support * static_cast<double>(total_weight_);
        const double hp_half_w = hp_min_support * static_cast<double>(total_weight_);
        std::vector<double> score(num_nodes, -1e18);
        std::vector<uint32_t> pred(num_nodes, UINT32_MAX);
        score[0] = 0.0;

        for (uint32_t ti = 1; ti < N; ++ti) {
            uint32_t u = topo_[ti];
            double best = -1e18;
            uint32_t best_p = UINT32_MAX;
            for (size_t ei = 0; ei < nodes_[u].in_edges.size(); ++ei) {
                uint32_t p = nodes_[u].in_edges[ei];
                if (score[p] <= -1e17) continue;
                // Apply relaxed hp_min_support ONLY when u extends a homopolymer of length >= 2
                double thresh_w = half_w;
                if (u != 1 && hp_min_support < min_support && p != 0 && nodes_[p].base == nodes_[u].base) {
                    uint32_t pp = pred[p];
                    if (pp != UINT32_MAX && pp != 0 && nodes_[pp].base == nodes_[u].base) {
                        thresh_w = hp_half_w;
                    }
                }
                double node_bonus = (u == 1) ? 0.0 : (static_cast<double>(nodes_[u].weight) - thresh_w);
                double cand = score[p] + node_bonus + 1e-4 * static_cast<double>(nodes_[u].in_w[ei]);
                if (cand > best) {
                    best = cand;
                    best_p = p;
                }
            }
            score[u] = best;
            pred[u] = best_p;
        }

        std::string out;
        out.reserve(backbone_len_ + 32);
        uint32_t cur = pred[1];
        uint32_t csteps = 0;
        while (cur != UINT32_MAX && cur != 0 && ++csteps <= num_nodes) {
            out.push_back(idx2base(nodes_[cur].base));
            cur = pred[cur];
        }
        std::reverse(out.begin(), out.end());
        return out;
    }

private:
    uint32_t add_node(uint8_t base, uint32_t rank, uint32_t weight, int32_t group) {
        uint32_t id = static_cast<uint32_t>(nodes_.size());
        nodes_.push_back(PoaNode{base, rank, weight, group, {}, {}, {}});
        return id;
    }

    void add_edge(uint32_t u, uint32_t v, uint32_t w) {
        auto& ie = nodes_[v].in_edges;
        auto& iw = nodes_[v].in_w;
        for (size_t i = 0; i < ie.size(); ++i) {
            if (ie[i] == u) {
                iw[i] += w;
                return;
            }
        }
        ie.push_back(u);
        iw.push_back(w);
        nodes_[u].out_edges.push_back(v);
    }

    void topo_sort() {
        const uint32_t num_nodes = static_cast<uint32_t>(nodes_.size());
        std::vector<uint32_t> indeg(num_nodes, 0);
        for (uint32_t u = 0; u < num_nodes; ++u) {
            indeg[u] = static_cast<uint32_t>(nodes_[u].in_edges.size());
        }
        topo_.clear();
        topo_.reserve(num_nodes);
        std::vector<uint32_t> q;
        q.reserve(num_nodes);
        for (uint32_t u = 0; u < num_nodes; ++u) {
            if (indeg[u] == 0) q.push_back(u);
        }
        size_t head = 0;
        while (head < q.size()) {
            uint32_t u = q[head++];
            topo_.push_back(u);
            for (uint32_t v : nodes_[u].out_edges) {
                if (--indeg[v] == 0) {
                    q.push_back(v);
                }
            }
        }
    }

    uint32_t backbone_len_ = 0;
    uint64_t total_weight_ = 0;
    std::vector<PoaNode> nodes_;
    std::vector<std::vector<uint32_t>> groups_;
    std::vector<uint32_t> topo_;
};

} // namespace

std::string poa_consensus(
    const std::string& backbone,
    const std::vector<PoaRead>& reads,
    int min_band,
    double min_support,
    double hp_min_support
) {
    if (backbone.empty() || reads.empty()) return backbone;
    PoaGraph g(backbone);
    for (const auto& r : reads) {
        if (!r.seq.empty()) {
            g.add_read(r.seq, r.weight, min_band);
        }
    }
    std::string cons = g.consensus(min_support, hp_min_support);
    if (cons.empty()) return backbone;
    return cons;
}

} // namespace kopeka
