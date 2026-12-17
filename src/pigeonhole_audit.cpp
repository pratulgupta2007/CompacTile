// Block 3E: Exact Pigeonhole Candidate Filter Audit (Symmetric Fairness Check 2)
// Evaluates exact zero-false-negative thresholded projection reduction for theta in {14, 21, 28}
// across CLMT (v_min=24, K_max=7), Forward CDC (v_min=32, K_max=6), REG47 (v_min=47, K_max=4),
// Closed Syncmers (v_min=1, K_max=W), and PF2 unitigs (v_min=1, K_max=W + empirical m_g distribution).
#include "index.inc"
#include <cstdlib>
#include <unordered_set>

struct WeightedVote {
    V key;
    U count;
    U _pad;
};

extern "C" {
void dense_close(void*);
void* dense_open(const char*);
uint8_t dense_unitig_query(const void*, const char*, uint32_t*, uint32_t*, uint8_t*);
size_t dense_project_votes(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t,
    void*, WeightedVote* (*)(void*, size_t));
}

template <typename T>
struct RawBuf {
    T* data = nullptr; size_t len = 0, cap = 0;
    ~RawBuf() { free(data); }
    void clear() { len = 0; }
    T* reserve_append(size_t add) {
        size_t need = len + add;
        if (need > cap) {
            size_t nc = max(need, cap ? cap * 2 : size_t(65536));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p; cap = nc;
        }
        T* dst = data + len; len = need; return dst;
    }
};

WeightedVote* reserve_votes_pf(void* ctx, size_t add) {
    return static_cast<RawBuf<WeightedVote>*>(ctx)->reserve_append(add);
}

static inline V pack_vote_key(U ref_id, int32_t diag, U strand) {
    return (V(ref_id) << 33) | (V(U(diag + 0x40000000)) << 1) | V(strand & 1u);
}

struct TileHit {
    U tile_id; int32_t diag; U strand;
    bool operator<(const TileHit& o) const { return tie(tile_id, strand, diag) < tie(o.tile_id, o.strand, o.diag); }
    bool operator==(const TileHit& o) const { return tile_id == o.tile_id && diag == o.diag && strand == o.strand; }
};

struct UnitigHit {
    U ctg; int32_t diag; uint8_t fw; U rep_off; int32_t rep_p;
    bool operator<(const UnitigHit& o) const { return tie(ctg, fw, diag) < tie(o.ctg, o.fw, o.diag); }
    bool same_chain(const UnitigHit& o) const { return ctg == o.ctg && fw == o.fw && diag == o.diag; }
};

struct AuditIndex : Index {
    void find_tiles_only(U full, U strand, int32_t read_pos, vector<TileHit>& out) const {
        auto [anchor, phase] = minimizer(full);
        auto push_t = [&](U id, U x) {
            int32_t d = (strand == 0) ? (int32_t(x) - read_pos) : (int32_t(x) + read_pos);
            out.push_back({id, d, strand});
        };
        if (layout == 2 && binary_search(heavy.begin(), heavy.end(), anchor)) {
            if (!group_keys.empty()) {
                auto it = lower_bound(group_keys.begin(), group_keys.end(), full);
                if (it == group_keys.end() || *it != full) return;
                size_t g = size_t(it - group_keys.begin());
                for (U i = group_starts[g]; i < group_starts[g + 1]; ++i)
                    push_t(group_addresses[i] >> 10, group_addresses[i] & 1023);
                return;
            }
            for (auto i = lower_bound(direct.begin(), direct.end(), V(full) << 32);
                 i != direct.end() && U(*i >> 32) == full; ++i)
                push_t(U(*i) >> 10, U(*i) & 1023);
            return;
        }
        U bucket = anchor >> lows.width;
        U desired = anchor & ((U(1) << lows.width) - 1);
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + (hi - lo) / 2; if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        while (lo < end && lows.at(lo) == desired) {
            U addr = native_addresses[lo++], id = addr >> 10, pos = addr & 1023;
            if (pos < phase) continue;
            U x = pos - phase;
            if (window > 1 && (x >= valid_starts[id] || word_at(id, x) != full)) continue;
            push_t(id, x);
        }
    }
    size_t project_chain_raw(U id, int32_t tile_diag, U strand, U weight, RawBuf<WeightedVote>& out) const {
        U b = origins_begin[id], e = origins_begin[id + 1];
        size_t n = size_t(e - b);
        WeightedVote* dst = out.reserve_append(n);
        if (rule == 3) {
            int32_t vt_m1 = int32_t(valid_starts[id]) - 1;
            for (size_t k = 0; k < n; ++k) {
                auto o = origins[b + k];
                U off = o[1] >> 1, is_rc = o[1] & 1u;
                int32_t diag = is_rc ? (int32_t(off) + vt_m1 - tile_diag) : (int32_t(off) + tile_diag);
                dst[k] = {pack_vote_key(o[0], diag, strand ^ is_rc), weight, 0};
            }
        } else {
            for (size_t k = 0; k < n; ++k) {
                auto o = origins[b + k];
                dst[k] = {pack_vote_key(o[0], int32_t(o[1]) + tile_diag, strand), weight, 0};
            }
        }
        return n;
    }
};

static vector<string> load_fq(const string& p, size_t max_r) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> out; string l1, l2, l3, l4;
    while (getline(f, l1) && getline(f, l2) && getline(f, l3) && getline(f, l4)) {
        if (!l2.empty() && l2.back() == '\r') l2.pop_back();
        out.push_back(move(l2));
        if (max_r && out.size() >= max_r) break;
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "usage: pigeonhole_audit <arm_name> <v_min> <idx_or_pf2> <max_reads> <fq>\n";
        return 2;
    }
    string arm = argv[1];
    U v_min = U(stoul(argv[2]));
    string idx_p = argv[3];
    size_t max_r = stoull(argv[4]);
    auto reads = load_fq(argv[5], max_r);

    bool is_pf2 = (arm == "PF2_unitig");
    AuditIndex idx;
    void* pf = nullptr;
    if (is_pf2) pf = dense_open(idx_p.c_str());
    else idx.load(idx_p);

    const array<U, 3> thetas = {14, 21, 28};
    // Track total deferred proj, kept proj at exact m_min = ceil(theta / K_max), false negatives (must be 0!),
    // and also heuristic m_g >= ceil(theta / 7) for PF2/csync comparison.
    V total_dir = 0, total_def = 0;
    array<V, 3> kept_exact = {0, 0, 0}, fn_exact = {0, 0, 0}, true_cands = {0, 0, 0};
    array<V, 3> kept_h7 = {0, 0, 0}, fn_h7 = {0, 0, 0};

    vector<TileHit> thits;
    vector<UnitigHit> uhits;
    RawBuf<WeightedVote> all_votes;
    unordered_map<V, U> exact_counts;
    array<unordered_set<V>, 3> exact_seen, h7_seen;

    for (const auto& r : reads) {
        U W = (r.size() >= 15) ? U(r.size() - 14) : 0;
        if (W == 0) continue;
        U K_max = (v_min <= 1 || W <= 2) ? W : ((W - 2) / v_min + 2);
        array<U, 3> m_ex, m_h7;
        for (int ti = 0; ti < 3; ++ti) {
            m_ex[ti] = (thetas[ti] + K_max - 1) / K_max;
            U K7 = (W <= 2) ? W : ((W - 2) / 24 + 2);
            m_h7[ti] = (thetas[ti] + K7 - 1) / K7;
            exact_seen[ti].clear();
            h7_seen[ti].clear();
        }
        exact_counts.clear();
        all_votes.clear();

        if (is_pf2) {
            uhits.clear();
            for (int32_t p = 0; p + 15 <= (int32_t)r.size(); ++p) {
                bool ok = true;
                for (int j = 0; j < 15; ++j) { char c = r[p + j]; if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { ok = false; break; } }
                if (!ok) continue;
                uint32_t ctg = 0, off = 0; uint8_t fw = 0;
                if (dense_unitig_query(pf, r.data() + p, &ctg, &off, &fw)) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            sort(uhits.begin(), uhits.end());
            for (size_t i = 0; i < uhits.size();) {
                size_t j = i + 1;
                while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U w = U(j - i);
                size_t prev_len = all_votes.len;
                size_t em = dense_project_votes(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, w, &all_votes, reserve_votes_pf);
                total_def += em; total_dir += V(w) * em;
                for (int ti = 0; ti < 3; ++ti) {
                    if (w >= m_ex[ti]) {
                        kept_exact[ti] += em;
                        for (size_t k = prev_len; k < all_votes.len; ++k) exact_seen[ti].insert(all_votes.data[k].key);
                    }
                    if (w >= m_h7[ti]) {
                        kept_h7[ti] += em;
                        for (size_t k = prev_len; k < all_votes.len; ++k) h7_seen[ti].insert(all_votes.data[k].key);
                    }
                }
                i = j;
            }
        } else {
            thits.clear();
            for (int32_t p = 0; p + 15 <= (int32_t)r.size(); ++p) {
                U key = 0; bool ok = true;
                for (int j = 0; j < 15; ++j) {
                    char c = r[p + j];
                    if (c == 'A') key = key * 4;
                    else if (c == 'C') key = key * 4 + 1;
                    else if (c == 'G') key = key * 4 + 2;
                    else if (c == 'T') key = key * 4 + 3;
                    else { ok = false; break; }
                }
                if (!ok) continue;
                idx.find_tiles_only(key, 0, p, thits);
                idx.find_tiles_only(rev(key), 1, p, thits);
            }
            sort(thits.begin(), thits.end());
            for (size_t i = 0; i < thits.size();) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U w = U(j - i);
                size_t prev_len = all_votes.len;
                size_t em = idx.project_chain_raw(thits[i].tile_id, thits[i].diag, thits[i].strand, w, all_votes);
                total_def += em; total_dir += V(w) * em;
                for (int ti = 0; ti < 3; ++ti) {
                    if (w >= m_ex[ti]) {
                        kept_exact[ti] += em;
                        for (size_t k = prev_len; k < all_votes.len; ++k) exact_seen[ti].insert(all_votes.data[k].key);
                    }
                    if (w >= m_h7[ti]) {
                        kept_h7[ti] += em;
                        for (size_t k = prev_len; k < all_votes.len; ++k) h7_seen[ti].insert(all_votes.data[k].key);
                    }
                }
                i = j;
            }
        }
        for (size_t k = 0; k < all_votes.len; ++k) exact_counts[all_votes.data[k].key] += all_votes.data[k].count;
        for (const auto& [key, cnt] : exact_counts) {
            for (int ti = 0; ti < 3; ++ti) {
                if (cnt >= thetas[ti]) {
                    ++true_cands[ti];
                    if (!exact_seen[ti].count(key)) ++fn_exact[ti];
                    if (!h7_seen[ti].count(key)) ++fn_h7[ti];
                }
            }
        }
    }
    if (pf) dense_close(pf);
    cout << "PIGEONHOLE arm=" << arm << " v_min=" << v_min << " reads=" << reads.size()
         << " total_dir=" << total_dir << " total_def=" << total_def;
    for (int ti = 0; ti < 3; ++ti) {
        double red_ex = total_def ? (1.0 - double(kept_exact[ti]) / double(total_def)) : 0.0;
        double red_h7 = total_def ? (1.0 - double(kept_h7[ti]) / double(total_def)) : 0.0;
        cout << " t" << thetas[ti] << "_kept=" << kept_exact[ti]
             << " t" << thetas[ti] << "_drop=" << fixed << setprecision(4) << red_ex
             << " t" << thetas[ti] << "_fn=" << fn_exact[ti]
             << " t" << thetas[ti] << "_cands=" << true_cands[ti]
             << " t" << thetas[ti] << "_h7_kept=" << kept_h7[ti]
             << " t" << thetas[ti] << "_h7_drop=" << red_h7
             << " t" << thetas[ti] << "_h7_fn=" << fn_h7[ti];
    }
    cout << "\n";
    return 0;
}
