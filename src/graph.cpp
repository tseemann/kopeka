#include "graph.hpp"
#include "minimap.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <map>
#include <mutex>
#include <queue>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace kopeka {

namespace {

inline char comp_base(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default:  return 'N';
    }
}

std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        r[i] = comp_base(s[s.size() - 1 - i]);
    }
    return r;
}

std::string oriented_seq(const std::vector<Read>& reads, uint32_t v) {
    const std::string& s = reads[v >> 1].seq;
    return (v & 1u) ? revcomp(s) : s;
}

struct Arc {
    uint32_t v;   // target vertex
    uint32_t len; // advance length on source vertex u
    uint32_t ol;  // overlap length on target vertex v
    bool del = false;
};

class StringGraph {
public:
    explicit StringGraph(uint32_t n_reads)
        : n_v_(n_reads * 2), adj_(n_reads * 2), in_deg_(n_reads * 2, 0), out_deg_(n_reads * 2, 0) {}

    void add_arc_pair(uint32_t u, uint32_t v, uint32_t len_uv, uint32_t ol_uv,
                      uint32_t len_vu, uint32_t ol_vu) {
        if (u == v || u == (v ^ 1u)) return;
        if (len_uv == 0) len_uv = 1;
        if (len_vu == 0) len_vu = 1;
        adj_[u].push_back({v, len_uv, ol_uv, false});
        adj_[v ^ 1u].push_back({u ^ 1u, len_vu, ol_vu, false});
    }

    void deduplicate_and_sort() {
        for (uint32_t u = 0; u < n_v_; ++u) {
            auto& a = adj_[u];
            if (a.size() > 1) {
                std::sort(a.begin(), a.end(), [](const Arc& x, const Arc& y) {
                    if (x.v != y.v) return x.v < y.v;
                    return x.ol > y.ol; // keep longest overlap for duplicate (u, v)
                });
                size_t w = 0;
                for (size_t i = 0; i < a.size(); ++i) {
                    if (i == 0 || a[i].v != a[i - 1].v) {
                        a[w++] = a[i];
                    }
                }
                a.resize(w);
            }
            // Sort by ascending len for Myers transitive reduction
            std::sort(a.begin(), a.end(), [](const Arc& x, const Arc& y) {
                if (x.len != y.len) return x.len < y.len;
                return x.ol > y.ol;
            });
        }
        recompute_degrees();
    }

    void compact() {
        for (uint32_t u = 0; u < n_v_; ++u) {
            auto& a = adj_[u];
            a.erase(std::remove_if(a.begin(), a.end(), [](const Arc& e) { return e.del; }), a.end());
        }
        recompute_degrees();
    }

    void symmetrize_deletions() {
        // If u -> v is deleted, delete v^1 -> u^1 too
        for (uint32_t u = 0; u < n_v_; ++u) {
            for (const auto& e : adj_[u]) {
                if (e.del) {
                    mark_del(e.v ^ 1u, u ^ 1u);
                }
            }
        }
        compact();
    }

    void mark_del(uint32_t u, uint32_t v) {
        for (auto& e : adj_[u]) {
            if (e.v == v) e.del = true;
        }
    }

    void delete_arc_and_twin(uint32_t u, uint32_t v) {
        mark_del(u, v);
        mark_del(v ^ 1u, u ^ 1u);
    }

    void recompute_degrees() {
        std::fill(in_deg_.begin(), in_deg_.end(), 0);
        std::fill(out_deg_.begin(), out_deg_.end(), 0);
        for (uint32_t u = 0; u < n_v_; ++u) {
            uint32_t od = 0;
            for (const auto& e : adj_[u]) {
                if (!e.del) {
                    ++od;
                    in_deg_[e.v]++;
                }
            }
            out_deg_[u] = od;
        }
    }

    // Myers' O(E) transitive edge reduction
    uint64_t reduce_transitive(uint32_t fuzz = 1000) {
        constexpr uint8_t VACANT = 0;
        constexpr uint8_t INPLAY = 1;
        constexpr uint8_t ELIMINATED = 2;

        std::vector<uint8_t> mark(n_v_, VACANT);
        uint64_t n_del = 0;

        for (uint32_t v = 0; v < n_v_; ++v) {
            auto& av = adj_[v];
            if (av.size() < 2) continue;

            uint32_t longest = 0;
            for (const auto& e : av) {
                if (!e.del) {
                    mark[e.v] = INPLAY;
                    if (e.len > longest) longest = e.len;
                }
            }
            uint32_t max_dist = longest + fuzz;

            for (const auto& e : av) {
                if (e.del || mark[e.v] != INPLAY) continue;
                uint32_t w = e.v;
                for (const auto& ew : adj_[w]) {
                    if (ew.del) continue;
                    if (e.len + ew.len > max_dist) break;
                    if (mark[ew.v] == INPLAY) {
                        mark[ew.v] = ELIMINATED;
                    }
                }
            }

            for (const auto& e : av) {
                if (e.del) continue;
                uint32_t w = e.v;
                bool first = true;
                for (const auto& ew : adj_[w]) {
                    if (ew.del) continue;
                    if (ew.len < fuzz || first) {
                        if (mark[ew.v] == INPLAY) {
                            mark[ew.v] = ELIMINATED;
                        }
                    }
                    first = false;
                }
            }

            for (auto& e : av) {
                if (!e.del && mark[e.v] == ELIMINATED) {
                    e.del = true;
                    ++n_del;
                }
                mark[e.v] = VACANT;
            }
        }
        symmetrize_deletions();
        return n_del;
    }

    // Remove dead-end tips (up to max_arcs hops or max_len bp)
    uint64_t trim_tips(int max_arcs, int max_len) {
        uint64_t total_removed = 0;
        bool changed = true;
        while (changed) {
            changed = false;
            for (uint32_t v = 0; v < n_v_; ++v) {
                // Start at a dead-end (out_deg == 0, in_deg == 1 -> look at twin v^1 which has in_deg == 0, out_deg == 1)
                if (in_deg_[v] != 0 || out_deg_[v] != 1) continue;

                std::vector<std::pair<uint32_t, uint32_t>> path;
                uint32_t cur = v;
                uint64_t dist = 0;
                bool is_tip = false;

                for (int step = 0; step < max_arcs; ++step) {
                    const Arc* next_arc = first_active(cur);
                    if (!next_arc) break;
                    uint32_t nxt = next_arc->v;
                    path.push_back({cur, nxt});
                    dist += next_arc->len;
                    if (static_cast<int>(dist) > max_len) break;

                    if (in_deg_[nxt] > 1) {
                        // Reached a branch point! Only trim if nxt has another incoming path
                        is_tip = true;
                        break;
                    }
                    if (out_deg_[nxt] != 1) {
                        // Isolated short component (out_deg == 0) or forward fork (out_deg > 1)
                        break;
                    }
                    cur = nxt;
                }

                if (is_tip) {
                    for (const auto& p : path) {
                        delete_arc_and_twin(p.first, p.second);
                    }
                    total_removed += path.size();
                    changed = true;
                }
            }
            if (changed) {
                compact();
            }
        }
        return total_removed;
    }

    // Pop small bubbles (miniasm-style BFS from branching vertices)
    uint64_t pop_bubbles(int max_dist, const std::vector<uint32_t>& read_support) {
        uint64_t n_popped = 0;
        constexpr int MAX_VISITED = 256;

        for (uint32_t v0 = 0; v0 < n_v_; ++v0) {
            if (out_deg_[v0] < 2) continue;

            // Dijkstra/BFS from v0 up to max_dist
            struct NodeInfo {
                uint32_t dist = UINT32_MAX;
                uint32_t parent = UINT32_MAX;
                uint32_t support = 0;
                uint32_t hops = 0;
                uint32_t visited_in = 0;
                bool expanded = false;
            };

            std::unordered_map<uint32_t, NodeInfo> info;
            info.reserve(64);
            // Min-heap by distance
            using PQItem = std::pair<uint32_t, uint32_t>;
            std::priority_queue<PQItem, std::vector<PQItem>, std::greater<PQItem>> pq;

            info[v0] = {0, UINT32_MAX, 0, 0, 0, false};
            pq.push({0, v0});

            uint32_t sink = UINT32_MAX;
            int n_open = 0;
            bool aborted = false;

            while (!pq.empty()) {
                auto [d, u] = pq.top();
                pq.pop();
                auto& ui = info[u];
                if (ui.expanded) continue;
                ui.expanded = true;

                if (u != v0) {
                    --n_open;
                    if (n_open == 0) {
                        // All open paths converged at u!
                        sink = u;
                        break;
                    }
                }

                if (static_cast<int>(info.size()) > MAX_VISITED) {
                    aborted = true;
                    break;
                }

                bool has_out = false;
                for (const auto& e : adj_[u]) {
                    if (e.del) continue;
                    has_out = true;
                    uint32_t w = e.v;
                    if (w == v0 || w == (v0 ^ 1u)) {
                        aborted = true;
                        break;
                    }
                    uint32_t nd = d + e.len;
                    if (static_cast<int>(nd) > max_dist) {
                        aborted = true;
                        break;
                    }
                    uint32_t nsup = ui.support + 1 + read_support[w >> 1];
                    auto it = info.find(w);
                    if (it == info.end()) {
                        info[w] = {nd, u, nsup, ui.hops + 1, 1, false};
                        ++n_open;
                        if (in_deg_[w] == 1) {
                            pq.push({nd, w});
                        }
                    } else {
                        it->second.visited_in++;
                        // Keep higher-support (or fewer-hop) predecessor
                        if (nsup > it->second.support ||
                            (nsup == it->second.support && ui.hops + 1 < it->second.hops)) {
                            it->second.parent = u;
                            it->second.support = nsup;
                            it->second.hops = ui.hops + 1;
                            if (nd < it->second.dist) it->second.dist = nd;
                        }
                        if (it->second.visited_in == in_deg_[w]) {
                            pq.push({it->second.dist, w});
                        }
                    }
                }
                if (!has_out && u != v0) {
                    aborted = true;
                }
                if (aborted) break;
            }

            if (aborted || sink == UINT32_MAX || sink == v0) continue;

            // Reconstruct the winning path from sink back to v0
            std::unordered_map<uint32_t, bool> on_best;
            uint32_t cur = sink;
            bool ok = true;
            while (cur != v0) {
                on_best[cur] = true;
                auto it = info.find(cur);
                if (it == info.end() || it->second.parent == UINT32_MAX) {
                    ok = false;
                    break;
                }
                cur = it->second.parent;
            }
            if (!ok) continue;
            on_best[v0] = true;

            // Delete all edges inside the bubble not on the best path
            bool removed_any = false;
            for (const auto& kv : info) {
                uint32_t u = kv.first;
                if (u == sink) continue;
                for (const auto& e : adj_[u]) {
                    if (e.del) continue;
                    if (info.count(e.v)) {
                        // Keep edge iff both endpoints are on best path AND e.v's parent is u
                        if (!(on_best.count(u) && on_best.count(e.v) && info[e.v].parent == u)) {
                            delete_arc_and_twin(u, e.v);
                            removed_any = true;
                        }
                    }
                }
            }
            if (removed_any) {
                compact();
                ++n_popped;
            }
        }
        return n_popped;
    }

    // Prune weak/short-overlap outgoing arcs at branching nodes (miniasm asg_arc_del_short)
    uint64_t prune_short_overlaps(double ratio) {
        uint64_t n_del = 0;
        for (uint32_t u = 0; u < n_v_; ++u) {
            if (out_deg_[u] < 2) continue;
            uint32_t max_ol = 0;
            for (const auto& e : adj_[u]) {
                if (!e.del && e.ol > max_ol) max_ol = e.ol;
            }
            uint32_t thresh = static_cast<uint32_t>(ratio * static_cast<double>(max_ol));
            for (const auto& e : adj_[u]) {
                if (!e.del && e.ol < thresh) {
                    // Only drop if it doesn't leave target stranded with no other incoming edge
                    // or even if it does, drop weak repeat-induced edge
                    if (in_deg_[e.v] > 1 || e.ol < static_cast<uint32_t>(0.5 * thresh)) {
                        delete_arc_and_twin(u, e.v);
                        ++n_del;
                    }
                }
            }
        }
        if (n_del > 0) compact();
        return n_del;
    }

    // Mutually-dominated cross-repeat edge pruning (safe rRNA/repeat tangle resolution):
    // Drops an arc u -> v ONLY when BOTH endpoints have strictly stronger alternative arcs
    // (out_deg(u) >= 2, in_deg(v) >= 2, e.ol < ratio * max_out_ol(u), and e.ol < ratio * max_in_ol(v)).
    // Never creates dead ends and only removes repeat-induced cross-links.
    uint64_t prune_mutually_dominated(double ratio) {
        std::vector<uint32_t> max_out(n_v_, 0);
        std::vector<uint32_t> max_in(n_v_, 0);
        for (uint32_t u = 0; u < n_v_; ++u) {
            for (const auto& e : adj_[u]) {
                if (e.del) continue;
                if (e.ol > max_out[u]) max_out[u] = e.ol;
                if (e.ol > max_in[e.v]) max_in[e.v] = e.ol;
            }
        }
        uint64_t n_del = 0;
        for (uint32_t u = 0; u < n_v_; ++u) {
            if (out_deg_[u] < 2) continue;
            uint32_t out_thresh = static_cast<uint32_t>(ratio * static_cast<double>(max_out[u]));
            for (const auto& e : adj_[u]) {
                if (e.del) continue;
                if (in_deg_[e.v] < 2 || out_deg_[u] < 2) continue;
                uint32_t in_thresh = static_cast<uint32_t>(ratio * static_cast<double>(max_in[e.v]));
                if (e.ol < out_thresh && e.ol < in_thresh) {
                    delete_arc_and_twin(u, e.v);
                    ++n_del;
                }
            }
        }
        if (n_del > 0) compact();
        return n_del;
    }

    const Arc* first_active(uint32_t u) const {
        for (const auto& e : adj_[u]) {
            if (!e.del) return &e;
        }
        return nullptr;
    }

    uint32_t n_v() const { return n_v_; }
    uint32_t in_deg(uint32_t v) const { return in_deg_[v]; }
    uint32_t out_deg(uint32_t v) const { return out_deg_[v]; }
    const std::vector<Arc>& adj(uint32_t v) const { return adj_[v]; }

    uint64_t active_arcs() const {
        uint64_t c = 0;
        for (uint32_t u = 0; u < n_v_; ++u) c += out_deg_[u];
        return c;
    }

private:
    uint32_t n_v_;
    std::vector<std::vector<Arc>> adj_;
    std::vector<uint32_t> in_deg_;
    std::vector<uint32_t> out_deg_;
};

} // namespace

void build_and_extract_unitigs(
    const Config& cfg,
    const std::vector<Read>& trimmed_reads,
    const std::vector<Overlap>& dovetails,
    const std::vector<uint32_t>& contained_count_per_read,
    std::vector<Contig>& unitigs,
    std::vector<GfaLink>& gfa_links,
    GraphStats& stats
) {
    unitigs.clear();
    gfa_links.clear();
    const uint32_t n_reads = static_cast<uint32_t>(trimmed_reads.size());
    if (n_reads == 0) return;

    StringGraph g(n_reads);

    // Add dovetail overlaps as twin directed arcs
    for (const auto& ov : dovetails) {
        uint32_t q = ov.qid;
        uint32_t t = ov.tid;
        uint32_t ql = ov.qlen, tl = ov.tlen;
        uint32_t qs = ov.qs, qe = ov.qe;
        uint32_t ts = ov.ts, te = ov.te;

        if (!ov.rev) {
            if (qs > ts && (ql - qe) < (tl - te)) {
                // Case 1: q+ -> t+  and  t- -> q-
                uint32_t len_qt = qs - ts;
                uint32_t ol_qt = te;
                uint32_t len_tq = (tl - te) - (ql - qe);
                uint32_t ol_tq = qe;
                g.add_arc_pair(q << 1, t << 1, len_qt, ol_qt, len_tq, ol_tq);
            } else if (ts > qs && (tl - te) < (ql - qe)) {
                // Case 2: t+ -> q+  and  q- -> t-
                uint32_t len_tq = ts - qs;
                uint32_t ol_tq = qe;
                uint32_t len_qt = (ql - qe) - (tl - te);
                uint32_t ol_qt = te;
                g.add_arc_pair(t << 1, q << 1, len_tq, ol_tq, len_qt, ol_qt);
            }
        } else {
            uint32_t ts_rc = tl - te;
            uint32_t te_rc = tl - ts;
            if (qs > ts_rc && (ql - qe) < ts) {
                // Case 3: q+ -> t-  and  t+ -> q-
                uint32_t len_qt = qs - ts_rc;
                uint32_t ol_qt = te_rc;
                uint32_t len_tq = ts - (ql - qe);
                uint32_t ol_tq = ql - qs;
                g.add_arc_pair(q << 1, (t << 1) | 1u, len_qt, ol_qt, len_tq, ol_tq);
            } else if (ts_rc > qs && ts < (ql - qe)) {
                // Case 4: t- -> q+  and  q- -> t+
                uint32_t len_tq = ts_rc - qs;
                uint32_t ol_tq = qe;
                uint32_t len_qt = (ql - qe) - ts;
                uint32_t ol_qt = te;
                g.add_arc_pair((t << 1) | 1u, q << 1, len_tq, ol_tq, len_qt, ol_qt);
            }
        }
    }

    g.deduplicate_and_sort();
    stats.vertices = g.n_v();
    stats.initial_arcs = g.active_arcs();

    // 1. Transitive reduction
    stats.transitive_removed = g.reduce_transitive(1000);

    // 2. Iterative graph simplification (tips, bubbles, short overlaps)
    for (int round = 0; round < 3; ++round) {
        stats.tips_removed += g.trim_tips(cfg.max_tip_arcs, cfg.max_tip_len);
        stats.bubbles_popped += g.pop_bubbles(cfg.max_bubble_dist, contained_count_per_read);
        stats.tips_removed += g.trim_tips(cfg.max_tip_arcs, cfg.max_tip_len);
        if (round == 0 || round == 1) {
            stats.short_arcs_removed += g.prune_short_overlaps(cfg.short_ovlp_ratio);
            stats.short_arcs_removed += g.prune_mutually_dominated(0.75);
        }
    }

    // 3. Extract maximal non-branching unitigs (linear + circular)
    const uint32_t n_v = g.n_v();
    std::vector<uint8_t> visited(n_v, 0);

    // Map boundary vertices to (unitig_id, orient) for GFA link emission
    // start_map[v] = unitig starting at v; end_map[v] = unitig ending at v
    struct EndRef {
        uint32_t utg_id;
        char orient;
    };
    std::unordered_map<uint32_t, EndRef> start_map;
    std::unordered_map<uint32_t, EndRef> end_map;

    auto is_unitig_start = [&](uint32_t v) -> bool {
        if (g.in_deg(v) == 0 && g.out_deg(v) == 0) return false;
        if (g.in_deg(v) != 1) return true;
        // Check if unique predecessor has out_deg != 1
        // Predecessor of v is twin of target of v^1
        const Arc* back = g.first_active(v ^ 1u);
        if (!back) return true;
        uint32_t pred = back->v ^ 1u;
        return g.out_deg(pred) != 1;
    };

    // Pass A: Linear (non-isolated-cycle) unitigs
    for (uint32_t v0 = 0; v0 < n_v; ++v0) {
        if (visited[v0] || !is_unitig_start(v0)) continue;

        std::vector<uint32_t> path_v;
        std::vector<Arc> path_a;
        path_v.push_back(v0);

        uint32_t cur = v0;
        while (g.out_deg(cur) == 1) {
            const Arc* a = g.first_active(cur);
            if (!a) break;
            uint32_t nxt = a->v;
            if (g.in_deg(nxt) != 1 || nxt == v0 || nxt == (v0 ^ 1u)) {
                break;
            }
            path_a.push_back(*a);
            path_v.push_back(nxt);
            cur = nxt;
            if (visited[cur]) break;
        }

        // Check if already visited via twin
        bool any_vis = false;
        for (uint32_t x : path_v) {
            if (visited[x]) { any_vis = true; break; }
        }
        if (any_vis) continue;

        for (uint32_t x : path_v) {
            visited[x] = 1;
            visited[x ^ 1u] = 1;
        }

        // Stitch sequence
        Contig ctg;
        ctg.id = static_cast<uint32_t>(unitigs.size());
        ctg.circular = false;
        uint32_t support = 0;

        for (size_t i = 0; i < path_a.size(); ++i) {
            std::string s = oriented_seq(trimmed_reads, path_v[i]);
            uint32_t adv = std::min(static_cast<uint32_t>(s.size()), path_a[i].len);
            ctg.seq.append(s, 0, adv);
            support += 1 + contained_count_per_read[path_v[i] >> 1];
        }
        {
            std::string last_s = oriented_seq(trimmed_reads, path_v.back());
            ctg.seq.append(last_s);
            support += 1 + contained_count_per_read[path_v.back() >> 1];
        }
        ctg.n_reads = support;

        uint32_t v_start = path_v.front();
        uint32_t v_end = path_v.back();
        start_map[v_start] = {ctg.id, '+'};
        end_map[v_end] = {ctg.id, '+'};
        start_map[v_end ^ 1u] = {ctg.id, '-'};
        end_map[v_start ^ 1u] = {ctg.id, '-'};

        unitigs.push_back(std::move(ctg));
    }

    // Pass B: Pure circular loops (every vertex has in_deg == 1 and out_deg == 1)
    for (uint32_t v0 = 0; v0 < n_v; ++v0) {
        if (visited[v0]) continue;
        if (g.in_deg(v0) != 1 || g.out_deg(v0) != 1) continue;

        std::vector<uint32_t> path_v;
        std::vector<Arc> path_a;
        uint32_t cur = v0;
        bool closed = false;

        while (true) {
            path_v.push_back(cur);
            const Arc* a = g.first_active(cur);
            if (!a) break;
            path_a.push_back(*a);
            cur = a->v;
            if (cur == v0) {
                closed = true;
                break;
            }
            if (visited[cur] || path_v.size() > n_v) break;
        }

        for (uint32_t x : path_v) {
            visited[x] = 1;
            visited[x ^ 1u] = 1;
        }

        if (!closed || path_v.empty()) continue;

        Contig ctg;
        ctg.id = static_cast<uint32_t>(unitigs.size());
        ctg.circular = true;
        ctg.circular_overlap = path_a.back().ol;
        uint32_t support = 0;

        // Stitch around the exact circle: each step emits adv bases, closing seamlessly at v0[0]
        for (size_t i = 0; i < path_v.size(); ++i) {
            std::string s = oriented_seq(trimmed_reads, path_v[i]);
            uint32_t adv = std::min(static_cast<uint32_t>(s.size()), path_a[i].len);
            ctg.seq.append(s, 0, adv);
            support += 1 + contained_count_per_read[path_v[i] >> 1];
        }
        ctg.n_reads = support;

        // Self-link in GFA
        gfa_links.push_back({ctg.id, '+', ctg.id, '+', ctg.circular_overlap});
        unitigs.push_back(std::move(ctg));
    }

    // Pass C: Emit GFA links between linear unitigs
    // Also detect isolated single-unitig self-loops (where v_end has an arc back to v_start
    // and the unitig has no links to any other unitig)
    std::vector<uint8_t> has_external_link(unitigs.size(), 0);
    std::vector<uint32_t> self_loop_ol(unitigs.size(), 0);
    for (const auto& kv : end_map) {
        uint32_t u = kv.first;
        EndRef from = kv.second;
        for (const auto& e : g.adj(u)) {
            if (e.del) continue;
            auto it = start_map.find(e.v);
            if (it == start_map.end()) continue;
            EndRef to = it->second;

            // Canonicalize twin links to emit each link once
            // Twin of (from.id, from.o) -> (to.id, to.o) is (to.id, flip(to.o)) -> (from.id, flip(from.o))
            auto flip = [](char c) { return c == '+' ? '-' : '+'; };
            bool is_canonical = (from.utg_id < to.utg_id) ||
                                (from.utg_id == to.utg_id && from.orient <= flip(to.orient));
            if (is_canonical) {
                gfa_links.push_back({from.utg_id, from.orient, to.utg_id, to.orient, e.ol});
            }

            if (from.utg_id != to.utg_id) {
                has_external_link[from.utg_id] = 1;
                has_external_link[to.utg_id] = 1;
            } else if (from.orient == '+' && to.orient == '+') {
                if (e.ol > self_loop_ol[from.utg_id]) {
                    self_loop_ol[from.utg_id] = e.ol;
                }
            }
        }
    }

    for (size_t id = 0; id < unitigs.size(); ++id) {
        Contig& c = unitigs[id];
        if (!c.circular && !has_external_link[id] && self_loop_ol[id] > 0 && self_loop_ol[id] < c.seq.size()) {
            // Trim the redundant closing overlap from the end of the isolated circular unitig
            c.seq.resize(c.seq.size() - self_loop_ol[id]);
            c.circular = true;
            c.circular_overlap = self_loop_ol[id];
        }
    }

    // Pass C2: Prune low-depth dead-end spurs (< 15% median read density, < 30 kb)
    // and compact any resulting 1-in/1-out linear chains in the unitig GFA.
    if (unitigs.size() > 1 && !gfa_links.empty()) {
        const size_t n_utg = unitigs.size();
        auto flip_o = [](char c) -> char { return c == '+' ? '-' : '+'; };
        auto enc_end = [](uint32_t id, char o) -> uint32_t { return (id << 1) | (o == '-' ? 1u : 0u); };
        auto dec_id = [](uint32_t e) -> uint32_t { return e >> 1; };
        auto dec_o = [](uint32_t e) -> char { return (e & 1u) ? '-' : '+'; };

        // Compute read density (reads per kb) and length-weighted median density
        std::vector<double> dens(n_utg, 0.0);
        std::vector<std::pair<double, uint64_t>> dw;
        uint64_t tot_len_50k = 0;
        for (size_t i = 0; i < n_utg; ++i) {
            double kb = std::max(1.0, static_cast<double>(unitigs[i].seq.size()) / 1000.0);
            dens[i] = static_cast<double>(unitigs[i].n_reads) / kb;
            if (unitigs[i].seq.size() >= 50000) {
                dw.push_back({dens[i], unitigs[i].seq.size()});
                tot_len_50k += unitigs[i].seq.size();
            }
        }
        if (dw.empty()) {
            for (size_t i = 0; i < n_utg; ++i) {
                dw.push_back({dens[i], unitigs[i].seq.size()});
                tot_len_50k += unitigs[i].seq.size();
            }
        }
        std::sort(dw.begin(), dw.end());
        double med_dens = 0.0;
        uint64_t acc_l = 0;
        for (const auto& kv : dw) {
            acc_l += kv.second;
            if (acc_l * 2 >= tot_len_50k) { med_dens = kv.first; break; }
        }

        // Build adjacency
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> u_out(n_utg * 2), u_in(n_utg * 2);
        for (const auto& lk : gfa_links) {
            if (lk.from_id >= n_utg || lk.to_id >= n_utg) continue;
            uint32_t a = enc_end(lk.from_id, lk.from_orient);
            uint32_t b = enc_end(lk.to_id, lk.to_orient);
            uint32_t ta = enc_end(lk.to_id, flip_o(lk.to_orient));
            uint32_t tb = enc_end(lk.from_id, flip_o(lk.from_orient));
            u_out[a].push_back({b, lk.overlap});
            u_in[b].push_back({a, lk.overlap});
            if (ta != a || tb != b) {
                u_out[ta].push_back({tb, lk.overlap});
                u_in[tb].push_back({ta, lk.overlap});
            }
        }

        // Drop short dead-end spurs with read density < 15% of median
        std::vector<uint8_t> dropped(n_utg, 0);
        size_t n_dropped = 0;
        if (med_dens > 0.0) {
            for (size_t i = 0; i < n_utg; ++i) {
                if (unitigs[i].circular || unitigs[i].seq.size() >= 30000) continue;
                uint32_t ep = enc_end(static_cast<uint32_t>(i), '+');
                bool dead_end = u_in[ep].empty() || u_out[ep].empty();
                if (dead_end && dens[i] < 0.15 * med_dens) {
                    dropped[i] = 1;
                    ++n_dropped;
                }
            }
        }

        if (n_dropped > 0) {
            // Rebuild adjacency excluding dropped spurs
            u_out.assign(n_utg * 2, {});
            u_in.assign(n_utg * 2, {});
            for (const auto& lk : gfa_links) {
                if (lk.from_id >= n_utg || lk.to_id >= n_utg) continue;
                if (dropped[lk.from_id] || dropped[lk.to_id]) continue;
                uint32_t a = enc_end(lk.from_id, lk.from_orient);
                uint32_t b = enc_end(lk.to_id, lk.to_orient);
                uint32_t ta = enc_end(lk.to_id, flip_o(lk.to_orient));
                uint32_t tb = enc_end(lk.from_id, flip_o(lk.from_orient));
                u_out[a].push_back({b, lk.overlap});
                u_in[b].push_back({a, lk.overlap});
                if (ta != a || tb != b) {
                    u_out[ta].push_back({tb, lk.overlap});
                    u_in[tb].push_back({ta, lk.overlap});
                }
            }

            // Compact unambiguous 1-in/1-out linear chains
            auto can_step = [&](uint32_t u, uint32_t& nxt, uint32_t& ol) -> bool {
                uint32_t uid = dec_id(u);
                if (dropped[uid] || unitigs[uid].circular) return false;
                if (u_out[u].size() != 1) return false;
                nxt = u_out[u][0].first;
                ol = u_out[u][0].second;
                uint32_t vid = dec_id(nxt);
                if (vid == uid || dropped[vid] || unitigs[vid].circular) return false;
                if (u_in[nxt].size() != 1) return false;
                if (ol >= unitigs[uid].seq.size() || ol >= unitigs[vid].seq.size()) return false;
                return true;
            };

            std::vector<uint8_t> used(n_utg, 0);
            std::vector<Contig> compacted;
            // Map old oriented end -> new oriented end for preserving external GFA links
            std::vector<uint32_t> end_in_map(n_utg * 2, UINT32_MAX);
            std::vector<uint32_t> end_out_map(n_utg * 2, UINT32_MAX);

            // Linear chains
            for (uint32_t u = 0; u < n_utg * 2; ++u) {
                uint32_t uid = dec_id(u);
                if (dropped[uid] || used[uid] || unitigs[uid].circular) continue;
                uint32_t nxt = 0, ol = 0;
                if (!can_step(u, nxt, ol)) continue;
                // Only start if u has no compactable predecessor
                uint32_t prev_dummy = 0, ol_dummy = 0;
                if (u_in[u].size() == 1 && can_step(u_in[u][0].first, prev_dummy, ol_dummy)) continue;

                std::vector<uint32_t> chain_e;
                std::vector<uint32_t> chain_ol;
                uint32_t cur = u;
                chain_e.push_back(cur);
                while (can_step(cur, nxt, ol)) {
                    uint32_t nid = dec_id(nxt);
                    if (used[nid]) break;
                    bool dup = false;
                    for (uint32_t ce : chain_e) { if (dec_id(ce) == nid) { dup = true; break; } }
                    if (dup) break;
                    chain_ol.push_back(ol);
                    chain_e.push_back(nxt);
                    cur = nxt;
                }
                if (chain_ol.empty()) continue;

                Contig mc;
                mc.id = static_cast<uint32_t>(compacted.size());
                mc.circular = false;
                mc.seq = (dec_o(chain_e[0]) == '-') ? revcomp(unitigs[dec_id(chain_e[0])].seq)
                                                    : unitigs[dec_id(chain_e[0])].seq;
                mc.n_reads = unitigs[dec_id(chain_e[0])].n_reads;
                used[dec_id(chain_e[0])] = 1;
                for (size_t k = 0; k < chain_ol.size(); ++k) {
                    uint32_t nid = dec_id(chain_e[k + 1]);
                    std::string ns = (dec_o(chain_e[k + 1]) == '-') ? revcomp(unitigs[nid].seq)
                                                                    : unitigs[nid].seq;
                    mc.seq.append(ns, chain_ol[k], ns.size() - chain_ol[k]);
                    mc.n_reads += unitigs[nid].n_reads;
                    used[nid] = 1;
                }
                uint32_t first_e = chain_e.front();
                uint32_t last_e = chain_e.back();
                end_in_map[first_e] = enc_end(mc.id, '+');
                end_out_map[last_e] = enc_end(mc.id, '+');
                end_in_map[last_e ^ 1u] = enc_end(mc.id, '-');
                end_out_map[first_e ^ 1u] = enc_end(mc.id, '-');
                compacted.push_back(std::move(mc));
            }

            // Copy remaining non-dropped, non-used unitigs
            for (size_t i = 0; i < n_utg; ++i) {
                if (dropped[i] || used[i]) continue;
                uint32_t nid = static_cast<uint32_t>(compacted.size());
                unitigs[i].id = nid;
                end_in_map[enc_end(static_cast<uint32_t>(i), '+')] = enc_end(nid, '+');
                end_out_map[enc_end(static_cast<uint32_t>(i), '+')] = enc_end(nid, '+');
                end_in_map[enc_end(static_cast<uint32_t>(i), '-')] = enc_end(nid, '-');
                end_out_map[enc_end(static_cast<uint32_t>(i), '-')] = enc_end(nid, '-');
                compacted.push_back(std::move(unitigs[i]));
            }

            // Rebuild GFA links through end_out_map / end_in_map
            std::vector<GfaLink> new_links;
            for (const auto& lk : gfa_links) {
                if (lk.from_id >= n_utg || lk.to_id >= n_utg) continue;
                if (dropped[lk.from_id] || dropped[lk.to_id]) continue;
                uint32_t a = enc_end(lk.from_id, lk.from_orient);
                uint32_t b = enc_end(lk.to_id, lk.to_orient);
                uint32_t na = end_out_map[a];
                uint32_t nb = end_in_map[b];
                if (na == UINT32_MAX || nb == UINT32_MAX) continue;
                new_links.push_back({dec_id(na), dec_o(na), dec_id(nb), dec_o(nb), lk.overlap});
            }
            unitigs = std::move(compacted);
            gfa_links = std::move(new_links);
        }
    }

    // Pass D: Unitig-level read-threading across short repeat bridges (<= 25 kb)
    // Maps long trimmed reads (>= 6 kb) onto the unitig graph and unrolls short branching
    // repeat unitigs wherever unique (A, oA) -> (R, +) -> (B, oB) paths have >= 3 spanning
    // reads and >= 3x margin over any competing branch at both ends.
    {
        const size_t n_utg = unitigs.size();
        auto flip_o = [](char c) -> char { return c == '+' ? '-' : '+'; };
        auto enc_end = [](uint32_t id, char o) -> uint32_t { return (id << 1) | (o == '-' ? 1u : 0u); };
        auto dec_id = [](uint32_t e) -> uint32_t { return e >> 1; };
        auto dec_o = [](uint32_t e) -> char { return (e & 1u) ? '-' : '+'; };

        // Directed adjacency on oriented unitig ends: out_adj[u_end] -> (v_end, overlap)
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> u_out(n_utg * 2);
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> u_in(n_utg * 2);
        for (const auto& lk : gfa_links) {
            if (lk.from_id >= n_utg || lk.to_id >= n_utg) continue;
            uint32_t a = enc_end(lk.from_id, lk.from_orient);
            uint32_t b = enc_end(lk.to_id, lk.to_orient);
            uint32_t ta = enc_end(lk.to_id, flip_o(lk.to_orient));
            uint32_t tb = enc_end(lk.from_id, flip_o(lk.from_orient));
            u_out[a].push_back({b, lk.overlap});
            u_in[b].push_back({a, lk.overlap});
            if (ta != a || tb != b) {
                u_out[ta].push_back({tb, lk.overlap});
                u_in[tb].push_back({ta, lk.overlap});
            }
        }

        // Identify candidate short branching repeat unitigs R
        std::vector<uint8_t> is_repeat(n_utg, 0);
        size_t n_cand_rep = 0;
        for (size_t r = 0; r < n_utg; ++r) {
            if (unitigs[r].circular || unitigs[r].seq.size() > 25000 || unitigs[r].seq.size() < 500) continue;
            uint32_t rplus = enc_end(static_cast<uint32_t>(r), '+');
            size_t nin = 0, nout = 0;
            for (const auto& kv : u_in[rplus]) { if (dec_id(kv.first) != r) ++nin; }
            for (const auto& kv : u_out[rplus]) { if (dec_id(kv.first) != r) ++nout; }
            if (nin >= 2 && nout >= 2) {
                is_repeat[r] = 1;
                ++n_cand_rep;
            }
        }

        if (n_cand_rep > 0 && !trimmed_reads.empty()) {
            // Collect long reads (>= 6 kb)
            std::vector<uint32_t> long_rids;
            for (uint32_t i = 0; i < trimmed_reads.size(); ++i) {
                if (trimmed_reads[i].seq.size() >= 6000) long_rids.push_back(i);
            }

            if (!long_rids.empty()) {
                mm_verbose = 0;
                std::vector<const char*> uptrs(n_utg);
                for (size_t i = 0; i < n_utg; ++i) uptrs[i] = unitigs[i].seq.c_str();

                mm_idxopt_t iopt;
                mm_mapopt_t mopt;
                mm_set_opt(nullptr, &iopt, &mopt);
                mm_set_opt("map-ont", &iopt, &mopt);
                iopt.k = 17;
                iopt.w = 10;
                mopt.flag |= MM_F_NO_PRINT_2ND;
                mopt.best_n = 4;
                mopt.cap_kalloc = 16000000;

                mm_idx_t* mi = mm_idx_str(iopt.w, iopt.k, 0, iopt.bucket_bits, static_cast<int>(n_utg), uptrs.data(), nullptr);
                mm_mapopt_update(&mopt, mi);

                // votes[r][{a_end, b_end}] = count of spanning reads following a_end -> r+ -> b_end
                std::vector<std::map<std::pair<uint32_t, uint32_t>, uint32_t>> votes(n_utg);
                std::mutex v_mtx;
                std::atomic<size_t> next_ri{0};
                int nt = std::max(1, std::min(cfg.threads, 8));

                auto has_link = [&](uint32_t a, uint32_t b, uint32_t& out_ol) -> bool {
                    for (const auto& kv : u_out[a]) {
                        if (kv.first == b) { out_ol = kv.second; return true; }
                    }
                    return false;
                };

                auto map_worker = [&]() {
                    mm_tbuf_t* tbuf = mm_tbuf_init();
                    struct Hit { uint32_t qs, qe, rid; char orient; };
                    std::vector<Hit> hits;
                    std::map<uint32_t, std::map<std::pair<uint32_t, uint32_t>, uint32_t>> local_votes;

                    while (true) {
                        size_t start = next_ri.fetch_add(64, std::memory_order_relaxed);
                        if (start >= long_rids.size()) break;
                        size_t end = std::min(start + 64, long_rids.size());
                        for (size_t idx = start; idx < end; ++idx) {
                            const Read& rd = trimmed_reads[long_rids[idx]];
                            int n_reg = 0;
                            mm_reg1_t* regs = mm_map(mi, static_cast<int>(rd.seq.size()), rd.seq.c_str(), &n_reg, tbuf, &mopt, nullptr);
                            hits.clear();
                            for (int r = 0; r < n_reg; ++r) {
                                if (regs[r].blen >= 1000 && static_cast<double>(regs[r].mlen) / regs[r].blen >= 0.20) {
                                    hits.push_back({
                                        static_cast<uint32_t>(regs[r].qs),
                                        static_cast<uint32_t>(regs[r].qe),
                                        static_cast<uint32_t>(regs[r].rid),
                                        regs[r].rev ? '-' : '+'
                                    });
                                }
                                free(regs[r].p);
                            }
                            free(regs);
                            if (hits.size() < 2) continue;
                            std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) {
                                return x.qs < y.qs;
                            });
                            // Case 1: 3-hit spanning reads A -> R -> B (longer repeats)
                            for (size_t k = 1; k + 1 < hits.size(); ++k) {
                                uint32_t r = hits[k].rid;
                                if (!is_repeat[r]) continue;
                                uint32_t a = hits[k - 1].rid;
                                uint32_t b = hits[k + 1].rid;
                                if (a == r || b == r) continue;
                                uint32_t a_end = enc_end(a, hits[k - 1].orient);
                                uint32_t b_end = enc_end(b, hits[k + 1].orient);
                                if (hits[k].orient == '-') {
                                    // Canonicalize to r+
                                    uint32_t na = enc_end(b, flip_o(hits[k + 1].orient));
                                    uint32_t nb = enc_end(a, flip_o(hits[k - 1].orient));
                                    a_end = na;
                                    b_end = nb;
                                }
                                uint32_t rplus = enc_end(r, '+');
                                uint32_t ol1 = 0, ol2 = 0;
                                if (has_link(a_end, rplus, ol1) && has_link(rplus, b_end, ol2)) {
                                    local_votes[r][{a_end, b_end}]++;
                                }
                            }
                            // Case 2: 2-hit spanning reads A -> B where A and B overlap short repeat R
                            // so minimap2 suppresses R as a secondary alignment.
                            for (size_t k = 0; k + 1 < hits.size(); ++k) {
                                uint32_t a = hits[k].rid;
                                uint32_t b = hits[k + 1].rid;
                                if (a == b || is_repeat[a] || is_repeat[b]) continue;
                                uint32_t a_end = enc_end(a, hits[k].orient);
                                uint32_t b_end = enc_end(b, hits[k + 1].orient);
                                int64_t obs_gap = static_cast<int64_t>(hits[k + 1].qs) - static_cast<int64_t>(hits[k].qe);
                                for (const auto& e1 : u_out[a_end]) {
                                    uint32_t r_end = e1.first;
                                    uint32_t r = dec_id(r_end);
                                    if (!is_repeat[r]) continue;
                                    uint32_t ol1 = e1.second;
                                    uint32_t ol2 = 0;
                                    if (!has_link(r_end, b_end, ol2)) continue;
                                    int64_t exp_gap = static_cast<int64_t>(unitigs[r].seq.size()) -
                                                      static_cast<int64_t>(ol1) - static_cast<int64_t>(ol2);
                                    int64_t tol = 2500 + static_cast<int64_t>(unitigs[r].seq.size()) / 5;
                                    if (std::abs(obs_gap - exp_gap) <= tol) {
                                        if (dec_o(r_end) == '+') {
                                            local_votes[r][{a_end, b_end}]++;
                                        } else {
                                            local_votes[r][{b_end ^ 1u, a_end ^ 1u}]++;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    mm_tbuf_destroy(tbuf);
                    if (!local_votes.empty()) {
                        std::lock_guard<std::mutex> lk(v_mtx);
                        for (const auto& kv : local_votes) {
                            for (const auto& pk : kv.second) {
                                votes[kv.first][pk.first] += pk.second;
                            }
                        }
                    }
                };

                std::vector<std::thread> threads;
                threads.reserve(nt);
                for (int t = 0; t < nt; ++t) threads.emplace_back(map_worker);
                for (auto& th : threads) th.join();
                mm_idx_destroy(mi);

                // Select mutually unique, strongly supported (>= 3 reads, >= 3x margin) bridges
                struct Bridge {
                    uint32_t a_end;
                    uint32_t b_end;
                    uint32_t r_id;
                    uint32_t ol_in;
                    uint32_t ol_out;
                };
                std::vector<Bridge> accepted_bridges;
                std::vector<uint8_t> rep_consumed(n_utg, 0);

                for (size_t r = 0; r < n_utg; ++r) {
                    if (!is_repeat[r] || votes[r].empty()) continue;
                    uint32_t rplus = enc_end(static_cast<uint32_t>(r), '+');
                    std::unordered_map<uint32_t, std::pair<uint32_t, uint32_t>> best_for_a, second_for_a;
                    std::unordered_map<uint32_t, std::pair<uint32_t, uint32_t>> best_for_b, second_for_b;
                    for (const auto& kv : votes[r]) {
                        uint32_t a = kv.first.first, b = kv.first.second, cnt = kv.second;
                        if (cnt > best_for_a[a].second) { second_for_a[a] = best_for_a[a]; best_for_a[a] = {b, cnt}; }
                        else if (cnt > second_for_a[a].second) { second_for_a[a] = {b, cnt}; }
                        if (cnt > best_for_b[b].second) { second_for_b[b] = best_for_b[b]; best_for_b[b] = {a, cnt}; }
                        else if (cnt > second_for_b[b].second) { second_for_b[b] = {a, cnt}; }
                    }

                    size_t n_acc = 0;
                    for (const auto& kv : best_for_a) {
                        uint32_t a = kv.first;
                        uint32_t b = kv.second.first;
                        uint32_t cnt = kv.second.second;
                        if (cnt < 3) continue;
                        if (best_for_b[b].first != a) continue;
                        if (second_for_a[a].second * 3 > cnt) continue;
                        if (second_for_b[b].second * 3 > cnt) continue;
                        uint32_t ol1 = 0, ol2 = 0;
                        if (has_link(a, rplus, ol1) && has_link(rplus, b, ol2)) {
                            accepted_bridges.push_back({a, b, static_cast<uint32_t>(r), ol1, ol2});
                            ++n_acc;
                        }
                    }
                    if (n_acc > 0) {
                        // Mark repeat consumed if all non-self incoming links were resolved
                        size_t nin_ext = 0;
                        for (const auto& kv : u_in[rplus]) { if (dec_id(kv.first) != r) ++nin_ext; }
                        if (n_acc >= nin_ext) rep_consumed[r] = 1;
                    }
                }

                // Stitch non-branching chains of accepted bridges between non-repeat unitigs
                if (!accepted_bridges.empty()) {
                    // next_br[a_end] = bridge index; prev_br[b_end] = bridge index
                    std::unordered_map<uint32_t, size_t> next_br, prev_br;
                    std::unordered_map<uint32_t, int> out_cnt, in_cnt;
                    std::vector<Bridge> all_br;
                    for (const auto& br : accepted_bridges) {
                        // Only bridge between non-repeat unitigs
                        if (is_repeat[dec_id(br.a_end)] || is_repeat[dec_id(br.b_end)]) continue;
                        if (unitigs[dec_id(br.a_end)].circular || unitigs[dec_id(br.b_end)].circular) continue;
                        size_t idx = all_br.size();
                        all_br.push_back(br);
                        next_br[br.a_end] = idx;
                        prev_br[br.b_end] = idx;
                        out_cnt[br.a_end]++;
                        in_cnt[br.b_end]++;
                        // Also add twin bridge: flip(b_end) -> flip(a_end) via R-
                        uint32_t ta = br.b_end ^ 1u;
                        uint32_t tb = br.a_end ^ 1u;
                        if (ta != br.a_end || tb != br.b_end) {
                            size_t tidx = all_br.size();
                            all_br.push_back({ta, tb, br.r_id | 0x80000000u, br.ol_out, br.ol_in});
                            next_br[ta] = tidx;
                            prev_br[tb] = tidx;
                            out_cnt[ta]++;
                            in_cnt[tb]++;
                        }
                    }

                    // Keep only unambiguous 1-to-1 bridge endpoints
                    auto is_valid_step = [&](uint32_t u) -> bool {
                        auto it = next_br.find(u);
                        if (it == next_br.end()) return false;
                        uint32_t v = all_br[it->second].b_end;
                        return out_cnt[u] == 1 && in_cnt[v] == 1;
                    };

                    std::vector<uint8_t> utg_used(n_utg, 0);
                    std::vector<Contig> merged_unitigs;
                    std::unordered_map<uint32_t, uint32_t> old_to_new;

                    auto append_bridge = [&](std::string& dst, const Bridge& br, const std::string& b_seq) {
                        bool r_rev = (br.r_id & 0x80000000u) != 0;
                        uint32_t rid = br.r_id & 0x7FFFFFFFu;
                        const std::string& rseq_raw = unitigs[rid].seq;
                        std::string rseq = r_rev ? revcomp(rseq_raw) : rseq_raw;
                        if (br.ol_in + br.ol_out < rseq.size()) {
                            dst.append(rseq, br.ol_in, rseq.size() - br.ol_in - br.ol_out);
                            dst.append(b_seq);
                        } else {
                            uint32_t direct_ol = br.ol_in + br.ol_out - static_cast<uint32_t>(rseq.size());
                            if (direct_ol < b_seq.size()) {
                                dst.append(b_seq, direct_ol, b_seq.size() - direct_ol);
                            }
                        }
                    };

                    // First stitch linear chains (start where !has valid predecessor)
                    for (uint32_t u = 0; u < n_utg * 2; ++u) {
                        uint32_t uid = dec_id(u);
                        if (utg_used[uid] || !is_valid_step(u)) continue;
                        if (prev_br.count(u) && is_valid_step(all_br[prev_br[u]].a_end)) continue;

                        std::vector<uint32_t> chain_ends;
                        std::vector<Bridge> chain_br;
                        uint32_t cur = u;
                        chain_ends.push_back(cur);
                        while (is_valid_step(cur)) {
                            const Bridge& br = all_br[next_br[cur]];
                            uint32_t nxt = br.b_end;
                            if (dec_id(nxt) == uid || utg_used[dec_id(nxt)]) break;
                            bool seen_in_chain = false;
                            for (uint32_t ce : chain_ends) {
                                if (dec_id(ce) == dec_id(nxt)) { seen_in_chain = true; break; }
                            }
                            if (seen_in_chain) break;
                            chain_br.push_back(br);
                            chain_ends.push_back(nxt);
                            cur = nxt;
                        }
                        if (chain_br.empty()) continue;

                        Contig mc;
                        mc.id = static_cast<uint32_t>(merged_unitigs.size());
                        mc.circular = false;
                        mc.seq = (dec_o(chain_ends[0]) == '-') ? revcomp(unitigs[dec_id(chain_ends[0])].seq)
                                                               : unitigs[dec_id(chain_ends[0])].seq;
                        mc.n_reads = unitigs[dec_id(chain_ends[0])].n_reads;
                        utg_used[dec_id(chain_ends[0])] = 1;
                        old_to_new[dec_id(chain_ends[0])] = mc.id;
                        for (size_t k = 0; k < chain_br.size(); ++k) {
                            uint32_t nid = dec_id(chain_ends[k + 1]);
                            std::string nseq = (dec_o(chain_ends[k + 1]) == '-') ? revcomp(unitigs[nid].seq)
                                                                                 : unitigs[nid].seq;
                            append_bridge(mc.seq, chain_br[k], nseq);
                            mc.n_reads += unitigs[nid].n_reads;
                            utg_used[nid] = 1;
                            old_to_new[nid] = mc.id;
                        }
                        merged_unitigs.push_back(std::move(mc));
                    }

                    // Next stitch pure circular bridge chains (e.g. chromosome closed across rRNA operons!)
                    for (uint32_t u = 0; u < n_utg * 2; ++u) {
                        uint32_t uid = dec_id(u);
                        if (utg_used[uid] || !is_valid_step(u)) continue;

                        std::vector<uint32_t> chain_ends;
                        std::vector<Bridge> chain_br;
                        uint32_t cur = u;
                        bool closed = false;
                        while (is_valid_step(cur)) {
                            chain_ends.push_back(cur);
                            const Bridge& br = all_br[next_br[cur]];
                            chain_br.push_back(br);
                            cur = br.b_end;
                            if (cur == u) { closed = true; break; }
                            if (utg_used[dec_id(cur)] || chain_ends.size() > n_utg) break;
                        }
                        if (!closed || chain_ends.empty()) continue;

                        Contig mc;
                        mc.id = static_cast<uint32_t>(merged_unitigs.size());
                        mc.circular = true;
                        mc.seq = (dec_o(chain_ends[0]) == '-') ? revcomp(unitigs[dec_id(chain_ends[0])].seq)
                                                               : unitigs[dec_id(chain_ends[0])].seq;
                        mc.n_reads = unitigs[dec_id(chain_ends[0])].n_reads;
                        utg_used[dec_id(chain_ends[0])] = 1;
                        old_to_new[dec_id(chain_ends[0])] = mc.id;
                        for (size_t k = 0; k + 1 < chain_ends.size(); ++k) {
                            uint32_t nid = dec_id(chain_ends[k + 1]);
                            std::string nseq = (dec_o(chain_ends[k + 1]) == '-') ? revcomp(unitigs[nid].seq)
                                                                                 : unitigs[nid].seq;
                            append_bridge(mc.seq, chain_br[k], nseq);
                            mc.n_reads += unitigs[nid].n_reads;
                            utg_used[nid] = 1;
                            old_to_new[nid] = mc.id;
                        }
                        // Close last bridge back onto start of mc.seq
                        const Bridge& last_br = chain_br.back();
                        bool r_rev = (last_br.r_id & 0x80000000u) != 0;
                        uint32_t rid = last_br.r_id & 0x7FFFFFFFu;
                        std::string rseq = r_rev ? revcomp(unitigs[rid].seq) : unitigs[rid].seq;
                        if (last_br.ol_in + last_br.ol_out < rseq.size()) {
                            mc.seq.append(rseq, last_br.ol_in, rseq.size() - last_br.ol_in - last_br.ol_out);
                        } else {
                            uint32_t direct_ol = last_br.ol_in + last_br.ol_out - static_cast<uint32_t>(rseq.size());
                            if (direct_ol < mc.seq.size()) {
                                mc.seq.resize(mc.seq.size() - direct_ol);
                            }
                        }
                        merged_unitigs.push_back(std::move(mc));
                    }

                    if (!merged_unitigs.empty()) {
                        for (size_t i = 0; i < n_utg; ++i) {
                            if (utg_used[i] || rep_consumed[i]) continue;
                            uint32_t nid = static_cast<uint32_t>(merged_unitigs.size());
                            old_to_new[static_cast<uint32_t>(i)] = nid;
                            unitigs[i].id = nid;
                            merged_unitigs.push_back(std::move(unitigs[i]));
                        }
                        unitigs = std::move(merged_unitigs);

                        // Rebuild GFA links for surviving unitigs + newly circularized merged unitigs
                        std::vector<GfaLink> new_links;
                        for (const auto& c : unitigs) {
                            if (c.circular) {
                                new_links.push_back({c.id, '+', c.id, '+', c.circular_overlap});
                            }
                        }
                        for (const auto& lk : gfa_links) {
                            if (utg_used[lk.from_id] || utg_used[lk.to_id]) continue;
                            if (rep_consumed[lk.from_id] || rep_consumed[lk.to_id]) continue;
                            if (lk.from_id == lk.to_id && unitigs[old_to_new[lk.from_id]].circular) continue;
                            new_links.push_back({old_to_new[lk.from_id], lk.from_orient,
                                                 old_to_new[lk.to_id], lk.to_orient, lk.overlap});
                        }
                        gfa_links = std::move(new_links);
                    }
                }
                if (accepted_bridges.size() > 0) {
                    std::fprintf(stderr, "[kopeka]   RepeatThreading: %zu cand repeats, %zu accepted bridges -> %zu unitigs\n",
                                 n_cand_rep, accepted_bridges.size(), unitigs.size());
                }
            }
        }
    }

    stats.raw_unitigs = unitigs.size();
    stats.gfa_links = gfa_links.size();
}

} // namespace kopeka
