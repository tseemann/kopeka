#include "rotate.hpp"
#include "ori_db_data.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#ifdef KOPEKA_USE_ZLIB_NG
#include <zlib-ng.h>
#else
#include <zlib.h>
#endif

namespace kopeka {

namespace {

enum OriCat : uint8_t {
    CAT_DNAA = 0,
    CAT_CDC6 = 1,
    CAT_PARA = 2,
    CAT_REP  = 3,
    CAT_TERL = 4,
    CAT_MOBA = 5
};

struct OriProt {
    OriCat cat = CAT_DNAA;
    std::string gene;
    std::string seq;
};

// Standard 20-AA index (0..19, 20 = X/unknown)
inline int aa2idx(char c) {
    switch (c) {
        case 'A': return 0;  case 'R': return 1;  case 'N': return 2;  case 'D': return 3;
        case 'C': return 4;  case 'Q': return 5;  case 'E': return 6;  case 'G': return 7;
        case 'H': return 8;  case 'I': return 9;  case 'L': return 10; case 'K': return 11;
        case 'M': return 12; case 'F': return 13; case 'P': return 14; case 'S': return 15;
        case 'T': return 16; case 'W': return 17; case 'Y': return 18; case 'V': return 19;
        default:  return 20;
    }
}

// Murphy 12-letter reduced amino acid alphabet for high-sensitivity 5-mer seeding
// (12^5 = 248,832 buckets)
inline int aa2red12(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'D': case 'E': case 'N': case 'Q': return 2;
        case 'F': case 'Y': return 3;
        case 'G': return 4;
        case 'H': return 5;
        case 'I': case 'L': case 'V': case 'M': return 6;
        case 'K': case 'R': return 7;
        case 'P': return 8;
        case 'S': case 'T': return 9;
        case 'W': return 10;
        default:  return 11;
    }
}

// BLOSUM62 scoring matrix (21 x 21: A R N D C Q E G H I L K M F P S T W Y V X)
static const int8_t BLOSUM62[21][21] = {
    { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-1},
    {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1},
    {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-1},
    {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-1},
    { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-1},
    {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-1},
    {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-1},
    { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1},
    {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-1},
    {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-1},
    {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-1},
    {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-1},
    {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-1},
    {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-1},
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-1},
    { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-1},
    { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1},
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-1},
    {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-1},
    { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-1},
    {-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}
};

// Genetic code 11 (Bacterial, Archaeal and Plant Plastid)
// Index = (b0 << 4) | (b1 << 2) | b2, where A=0, C=1, G=2, T=3
static const char CODON11[64] = {
    'K','N','K','N', 'T','T','T','T', 'R','S','R','S', 'I','I','M','I',
    'Q','H','Q','H', 'P','P','P','P', 'R','R','R','R', 'L','L','L','L',
    'E','D','E','D', 'A','A','A','A', 'G','G','G','G', 'V','V','V','V',
    '*','Y','*','Y', 'S','S','S','S', '*','C','W','C', 'L','F','L','F'
};

inline int nt2b(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char comp_nt(char c) {
    switch (c) {
        case 'A': return 'T'; case 'T': return 'A';
        case 'C': return 'G'; case 'G': return 'C';
        case 'a': return 't'; case 't': return 'a';
        case 'c': return 'g'; case 'g': return 'c';
        default:  return 'N';
    }
}

std::string revcomp_str(const std::string& s) {
    std::string rc(s.size(), 'N');
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) rc[n - 1 - i] = comp_nt(s[i]);
    return rc;
}

bool inflate_ori_db(std::vector<OriProt>& db) {
    std::string raw(ORI_DB_RAW_SIZE, '\0');
#ifdef KOPEKA_USE_ZLIB_NG
    zng_stream zs{};
    if (zng_inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) return false;
    zs.next_in = const_cast<uint8_t*>(ORI_DB_GZ);
    zs.avail_in = static_cast<uint32_t>(ORI_DB_GZ_SIZE);
    zs.next_out = reinterpret_cast<uint8_t*>(&raw[0]);
    zs.avail_out = static_cast<uint32_t>(ORI_DB_RAW_SIZE);
    int ret = zng_inflate(&zs, Z_FINISH);
    size_t out_len = zs.total_out;
    zng_inflateEnd(&zs);
    if (ret != Z_STREAM_END) return false;
#else
    z_stream zs{};
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) return false;
    zs.next_in = const_cast<Bytef*>(ORI_DB_GZ);
    zs.avail_in = static_cast<uInt>(ORI_DB_GZ_SIZE);
    zs.next_out = reinterpret_cast<Bytef*>(&raw[0]);
    zs.avail_out = static_cast<uInt>(ORI_DB_RAW_SIZE);
    int ret = inflate(&zs, Z_FINISH);
    size_t out_len = zs.total_out;
    inflateEnd(&zs);
    if (ret != Z_STREAM_END) return false;
#endif
    raw.resize(out_len);

    db.clear();
    size_t pos = 0;
    while (pos < raw.size()) {
        size_t nl = raw.find('\n', pos);
        if (nl == std::string::npos) nl = raw.size();
        size_t t1 = raw.find('\t', pos);
        size_t t2 = (t1 != std::string::npos && t1 < nl) ? raw.find('\t', t1 + 1) : std::string::npos;
        if (t1 != std::string::npos && t2 != std::string::npos && t2 < nl) {
            std::string cat_s = raw.substr(pos, t1 - pos);
            OriProt p;
            if (cat_s == "dnaA") p.cat = CAT_DNAA;
            else if (cat_s == "cdc6") p.cat = CAT_CDC6;
            else if (cat_s == "parA") p.cat = CAT_PARA;
            else if (cat_s == "rep") p.cat = CAT_REP;
            else if (cat_s == "terL") p.cat = CAT_TERL;
            else if (cat_s == "mobA") p.cat = CAT_MOBA;
            else { pos = nl + 1; continue; }
            p.gene = raw.substr(t1 + 1, t2 - t1 - 1);
            p.seq = raw.substr(t2 + 1, nl - t2 - 1);
            if (p.seq.size() >= 80 && p.seq.size() < 1024) {
                db.push_back(std::move(p));
            }
        }
        pos = nl + 1;
    }
    return !db.empty();
}

struct Orf {
    std::string aa;
    uint32_t nt_start = 0; // 0-based start on padded_fwd or padded_rc
    bool rev = false;
};

void extract_orfs(const std::string& seq, bool rev, uint32_t min_aa, uint32_t orig_len, std::vector<Orf>& out) {
    const size_t N = seq.size();
    for (int frame = 0; frame < 3; ++frame) {
        std::string cur;
        cur.reserve(1024);
        uint32_t cur_start = static_cast<uint32_t>(frame);
        for (size_t i = static_cast<size_t>(frame); i + 2 < N; i += 3) {
            int b0 = nt2b(seq[i]);
            int b1 = nt2b(seq[i + 1]);
            int b2 = nt2b(seq[i + 2]);
            char aa = (b0 >= 0 && b1 >= 0 && b2 >= 0) ? CODON11[(b0 << 4) | (b1 << 2) | b2] : 'X';
            if (aa == '*') {
                if (cur.size() >= min_aa && cur_start < orig_len + 3000) {
                    out.push_back({std::move(cur), cur_start, rev});
                    cur.clear();
                    cur.reserve(1024);
                } else {
                    cur.clear();
                }
                cur_start = static_cast<uint32_t>(i + 3);
            } else {
                cur.push_back(aa);
            }
        }
        if (cur.size() >= min_aa && cur_start < orig_len + 3000) {
            out.push_back({std::move(cur), cur_start, rev});
        }
    }
}

struct SwHit {
    int score = 0;
    int q_start = 0;
    int q_end = 0;
    int t_start = 0;
    int t_end = 0;
    double identity = 0.0;
    double t_cov = 0.0;
};

// Banded local Smith-Waterman around seed diagonal (qpos - tpos) using BLOSUM62
SwHit banded_protein_sw(const std::string& q, const std::string& t, int diag_center, int band = 40) {
    const int Q = static_cast<int>(q.size());
    const int T = static_cast<int>(t.size());
    constexpr int GAP_OPEN = -11;
    constexpr int GAP_EXT  = -1;

    // Limit query window to [q_off, q_off + q_len) around diag_center
    int q_lo = std::max(0, diag_center - band - 30);
    int q_hi = std::min(Q, diag_center + T + band + 30);
    int QL = q_hi - q_lo;
    if (QL <= 0 || T <= 0) return {};

    // Standard local SW with affine gaps over the cropped query window (QL <= ~1000, T <= ~800)
    const int W = T + 1;
    std::vector<int> H(W, 0), E(W, -1000000);
    std::vector<int> prev_H(W, 0);
    // Backtrack: 0=stop, 1=diag, 2=up(del in t / ins in q), 3=left(del in q)
    std::vector<uint8_t> bt(static_cast<size_t>(QL + 1) * static_cast<size_t>(W), 0);

    int best_score = 0;
    int best_i = 0, best_j = 0;

    for (int i = 1; i <= QL; ++i) {
        int qi = aa2idx(q[q_lo + i - 1]);
        int F = -1000000;
        H[0] = 0;
        int j_min = std::max(1, (q_lo + i) - diag_center - band);
        int j_max = std::min(T, (q_lo + i) - diag_center + band);
        if (j_min > 1) {
            H[j_min - 1] = 0;
            E[j_min - 1] = -1000000;
        }
        uint8_t* bt_row = &bt[static_cast<size_t>(i) * static_cast<size_t>(W)];
        for (int j = j_min; j <= j_max; ++j) {
            int tj = aa2idx(t[j - 1]);
            int e_val = std::max(E[j] + GAP_EXT, prev_H[j] + GAP_OPEN);
            E[j] = e_val;
            F = std::max(F + GAP_EXT, H[j - 1] + GAP_OPEN);
            int d_val = prev_H[j - 1] + BLOSUM62[qi][tj];
            int h = 0;
            uint8_t dir = 0;
            if (d_val > h) { h = d_val; dir = 1; }
            if (e_val > h) { h = e_val; dir = 2; }
            if (F > h)     { h = F;     dir = 3; }
            H[j] = h;
            bt_row[j] = dir;
            if (h > best_score) {
                best_score = h;
                best_i = i;
                best_j = j;
            }
        }
        for (int j = j_min; j <= j_max; ++j) prev_H[j] = H[j];
        if (j_max < T) prev_H[j_max + 1] = 0;
        if (j_min > 1) prev_H[j_min - 1] = 0;
    }

    if (best_score < 100) return {};

    // Traceback to compute exact start/end and identity
    int ci = best_i, cj = best_j;
    int matches = 0, aln_len = 0;
    while (ci > 0 && cj > 0) {
        uint8_t dir = bt[static_cast<size_t>(ci) * static_cast<size_t>(W) + static_cast<size_t>(cj)];
        if (dir == 0) break;
        if (dir == 1) {
            if (q[q_lo + ci - 1] == t[cj - 1]) ++matches;
            ++aln_len;
            --ci; --cj;
        } else if (dir == 2) {
            ++aln_len;
            --ci;
        } else {
            ++aln_len;
            --cj;
        }
    }

    SwHit res;
    res.score = best_score;
    res.q_start = q_lo + ci;
    res.q_end = q_lo + best_i;
    res.t_start = cj;
    res.t_end = best_j;
    res.identity = (aln_len > 0) ? (static_cast<double>(matches) / static_cast<double>(aln_len)) : 0.0;
    res.t_cov = static_cast<double>(res.t_end - res.t_start) / static_cast<double>(T);
    return res;
}

// Check if codon at seq[pos..pos+2] is a bacterial/archaeal start codon:
// returns 3 for ATG, 2 for GTG, 1 for TTG, 0 otherwise
inline int start_codon_rank(const std::string& seq, size_t pos) {
    if (pos + 2 >= seq.size()) return 0;
    char c0 = seq[pos], c1 = seq[pos + 1], c2 = seq[pos + 2];
    if (c1 == 'T' && c2 == 'G') {
        if (c0 == 'A') return 3;
        if (c0 == 'G') return 2;
        if (c0 == 'T') return 1;
    }
    return 0;
}

} // namespace

void rotate_circular_contigs(
    const Config& cfg,
    std::vector<Contig>& contigs,
    std::vector<GfaLink>& gfa_links,
    RotateStats& stats
) {
    stats = RotateStats{};
    stats.enabled = cfg.rotate_circular;
    if (!cfg.rotate_circular || contigs.empty()) return;

    bool any_circ = false;
    for (const auto& c : contigs) {
        if (c.circular && c.seq.size() >= 1000) { any_circ = true; break; }
    }
    if (!any_circ) return;

    std::vector<OriProt> db;
    if (!inflate_ori_db(db)) return;

    // Build flat 12-letter 5-mer index (12^5 = 248,832 buckets)
    static constexpr size_t NUM_BUCKETS = 12u * 12u * 12u * 12u * 12u;
    std::vector<std::vector<uint32_t>> kidx(NUM_BUCKETS);
    for (uint32_t pid = 0; pid < db.size(); ++pid) {
        const std::string& s = db[pid].seq;
        if (s.size() < 5) continue;
        uint32_t code = 0;
        for (size_t i = 0; i < 4; ++i) code = code * 12u + static_cast<uint32_t>(aa2red12(s[i]));
        for (size_t i = 4; i < s.size(); ++i) {
            code = (code % (12u * 12u * 12u * 12u)) * 12u + static_cast<uint32_t>(aa2red12(s[i]));
            kidx[code].push_back((pid << 10) | static_cast<uint32_t>(i - 4));
        }
    }

    const int n_threads = std::max(1, cfg.threads);

    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        Contig& ctg = contigs[ci];
        if (!ctg.circular || ctg.seq.size() < 1000) continue;

        const uint32_t L = static_cast<uint32_t>(ctg.seq.size());
        const uint32_t pad = std::min<uint32_t>(5000u, L);
        std::string padded = ctg.seq + ctg.seq.substr(0, pad);
        std::string padded_rc = revcomp_str(padded);

        const bool is_chr = (L >= 500000u);
        const uint32_t min_aa = is_chr ? 220u : 100u;

        // Category priority table (0 = highest, -1 = not searched for this replicon size)
        int cat_prio[6] = {-1, -1, -1, -1, -1, -1};
        if (is_chr) {
            cat_prio[CAT_DNAA] = 0;
            cat_prio[CAT_CDC6] = 1;
            cat_prio[CAT_PARA] = 2;
        } else {
            cat_prio[CAT_REP]  = 0;
            cat_prio[CAT_TERL] = 1;
            cat_prio[CAT_PARA] = 2;
            cat_prio[CAT_MOBA] = 3;
        }

        std::vector<Orf> orfs;
        orfs.reserve(is_chr ? 6000 : 300);
        extract_orfs(padded, false, min_aa, L, orfs);
        extract_orfs(padded_rc, true, min_aa, L, orfs);
        if (orfs.empty()) continue;

        // Parallel 5-mer seeding across ORFs to collect top (orf_idx, prot_id, diag) candidates
        struct SeedCand {
            uint32_t orf_idx;
            uint32_t prot_id;
            int diag;
            uint32_t hits;
            int prio;
        };
        std::vector<SeedCand> all_cands;
        std::mutex cand_mtx;
        std::atomic<size_t> next_orf{0};

        auto seed_worker = [&]() {
            std::vector<SeedCand> local;
            std::unordered_map<uint64_t, uint32_t> diag_cnt;
            diag_cnt.reserve(512);

            while (true) {
                size_t start = next_orf.fetch_add(64, std::memory_order_relaxed);
                if (start >= orfs.size()) break;
                size_t end = std::min(start + 64, orfs.size());

                for (size_t oi = start; oi < end; ++oi) {
                    const std::string& aa = orfs[oi].aa;
                    if (aa.size() < 5) continue;
                    diag_cnt.clear();

                    uint32_t code = 0;
                    for (size_t i = 0; i < 4; ++i) code = code * 12u + static_cast<uint32_t>(aa2red12(aa[i]));
                    for (size_t i = 4; i < aa.size(); ++i) {
                        code = (code % (12u * 12u * 12u * 12u)) * 12u + static_cast<uint32_t>(aa2red12(aa[i]));
                        const auto& bucket = kidx[code];
                        if (bucket.empty() || bucket.size() > 256) continue;
                        int qpos = static_cast<int>(i - 4);
                        for (uint32_t entry : bucket) {
                            uint32_t pid = entry >> 10;
                            int pr = cat_prio[db[pid].cat];
                            if (pr < 0) continue;
                            int tpos = static_cast<int>(entry & 0x3FFu);
                            int dbin = (qpos - tpos + 8192) >> 3;
                            uint64_t key = (static_cast<uint64_t>(pid) << 16) | static_cast<uint64_t>(dbin & 0xFFFF);
                            diag_cnt[key]++;
                        }
                    }

                    // Keep best hit per priority tier for this ORF if >= 6 matching reduced 5-mers
                    SeedCand best_p[4];
                    bool has_p[4] = {false, false, false, false};
                    for (const auto& kv : diag_cnt) {
                        if (kv.second < 6) continue;
                        uint32_t pid = static_cast<uint32_t>(kv.first >> 16);
                        int pr = cat_prio[db[pid].cat];
                        if (!has_p[pr] || kv.second > best_p[pr].hits) {
                            int dbin = static_cast<int>(kv.first & 0xFFFFu);
                            best_p[pr] = {static_cast<uint32_t>(oi), pid, (dbin << 3) - 8192, kv.second, pr};
                            has_p[pr] = true;
                        }
                    }
                    for (int pr = 0; pr < 4; ++pr) {
                        if (has_p[pr]) local.push_back(best_p[pr]);
                    }
                }
            }
            if (!local.empty()) {
                std::lock_guard<std::mutex> lk(cand_mtx);
                all_cands.insert(all_cands.end(), local.begin(), local.end());
            }
        };

        int nt = std::min<int>(n_threads, static_cast<int>((orfs.size() + 63) / 64));
        if (nt <= 1) {
            seed_worker();
        } else {
            std::vector<std::thread> ths;
            ths.reserve(nt);
            for (int t = 0; t < nt; ++t) ths.emplace_back(seed_worker);
            for (auto& th : ths) th.join();
        }

        if (all_cands.empty()) continue;

        // Sort by priority ascending, then seed hits descending; verify top candidates per tier with BLOSUM62 SW
        std::sort(all_cands.begin(), all_cands.end(), [](const SeedCand& a, const SeedCand& b) {
            if (a.prio != b.prio) return a.prio < b.prio;
            return a.hits > b.hits;
        });

        bool found = false;
        int best_prio = 99;
        int best_score = 0;
        SwHit best_hit;
        SeedCand best_cand{};

        int tested_in_prio[4] = {0, 0, 0, 0};
        for (const auto& c : all_cands) {
            if (found && c.prio > best_prio) break;
            if (tested_in_prio[c.prio] >= 8) continue;
            tested_in_prio[c.prio]++;

            SwHit h = banded_protein_sw(orfs[c.orf_idx].aa, db[c.prot_id].seq, c.diag, 40);
            if (h.score >= 120 && h.identity >= 0.35 && h.t_cov >= 0.55) {
                if (!found || c.prio < best_prio || h.score > best_score) {
                    found = true;
                    best_prio = c.prio;
                    best_score = h.score;
                    best_hit = h;
                    best_cand = c;
                }
            }
        }

        if (!found) continue;

        // Snap aligned N-terminus to nearest in-frame bacterial start codon (ATG > GTG > TTG)
        const Orf& win_orf = orfs[best_cand.orf_idx];
        const std::string& scan_seq = win_orf.rev ? padded_rc : padded;
        int exp_aa = std::max(0, best_hit.q_start - best_hit.t_start);
        int win_lo = std::max(0, exp_aa - 40);
        int win_hi = std::min<int>(static_cast<int>(win_orf.aa.size()) - 1, exp_aa + 25);

        int best_start_aa = exp_aa;
        int best_start_score = -1000000;
        for (int a = win_lo; a <= win_hi; ++a) {
            size_t nt_p = static_cast<size_t>(win_orf.nt_start) + static_cast<size_t>(a) * 3u;
            int r = start_codon_rank(scan_seq, nt_p);
            if (r > 0) {
                int dist = std::abs(a - exp_aa);
                int sc = r * 10 - dist * 2;
                if (sc > best_start_score) {
                    best_start_score = sc;
                    best_start_aa = a;
                }
            }
        }

        uint32_t start_nt_scan = win_orf.nt_start + static_cast<uint32_t>(best_start_aa) * 3u;
        uint32_t shift_bp = 0;

        if (!win_orf.rev) {
            shift_bp = start_nt_scan % L;
            if (shift_bp > 0) {
                ctg.seq = ctg.seq.substr(shift_bp) + ctg.seq.substr(0, shift_bp);
            }
        } else {
            // Map start_nt_scan on padded_rc cleanly back to revcomp(ctg.seq)
            uint32_t orig_plus_end = (static_cast<uint32_t>(padded.size()) - 1u - start_nt_scan) % L;
            shift_bp = (L - 1u - orig_plus_end) % L;
            std::string rc = revcomp_str(ctg.seq);
            if (shift_bp > 0) {
                ctg.seq = rc.substr(shift_bp) + rc.substr(0, shift_bp);
            } else {
                ctg.seq = std::move(rc);
            }
        }

        ctg.circular_overlap = 0;
        {
            const OriProt& wp = db[best_cand.prot_id];
            static const char* CAT_NAME[6] = {"dnaA", "cdc6", "parA", "repA", "terL", "mobA"};
            bool clean_gene = (!wp.gene.empty() && wp.gene.size() <= 6 &&
                               wp.gene.find('_') == std::string::npos &&
                               (wp.gene.rfind("dna", 0) == 0 || wp.gene.rfind("cdc", 0) == 0 ||
                                wp.gene.rfind("orc", 0) == 0 || wp.gene.rfind("par", 0) == 0 ||
                                wp.gene.rfind("rct", 0) == 0 || wp.gene.rfind("rep", 0) == 0 ||
                                wp.gene.rfind("ter", 0) == 0 || wp.gene.rfind("mob", 0) == 0));
            ctg.rotated_gene = clean_gene ? wp.gene : CAT_NAME[wp.cat];
        }
        ctg.rotated_strand = win_orf.rev ? '-' : '+';
        ctg.rotated_shift_bp = shift_bp;
        ctg.rotated_aa_id = best_hit.identity * 100.0;
        stats.rotated_contigs++;

        // Ensure GFA self-link overlap reflects exact rotated circularity (0M)
        for (auto& lk : gfa_links) {
            if (lk.from_id == ctg.id && lk.to_id == ctg.id) {
                lk.overlap = 0;
            }
        }
    }
}

} // namespace kopeka
