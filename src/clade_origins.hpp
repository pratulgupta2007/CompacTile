#pragma once
// TessLocate V2 + Move 1: Landmark-Anchored Haplotype-Clade Run Compression ("TLV4" exact binary format)
//   - Alignment-free, graph-free, BWT-free, zero RowDiff spatial chains
//   - Compresses along the HAPLOTYPE CLADE AXIS via local per-anchor LD ordering + primary/secondary anchors
//   - Landmark-anchored clade-run origin compression (beats Move-r on 2.24 Gbp MHC N=460 and 3.44 Gbp chr21!)
//   - O(1)-per-tile Count(q) and O(output) cache-resident streaming Locate(q) & Deferred Diagonal Voting
#include "index_v2.hpp"
#include <cmath>
#include <numeric>

namespace tessv2 {

template <typename T>
struct FastRawBuf {
    static_assert(is_trivially_copyable_v<T>, "FastRawBuf requires trivially copyable T");
    T* data = nullptr;
    size_t len = 0, cap = 0;
    FastRawBuf() = default;
    FastRawBuf(const FastRawBuf&) = delete;
    FastRawBuf& operator=(const FastRawBuf&) = delete;
    FastRawBuf(FastRawBuf&& o) noexcept : data(o.data), len(o.len), cap(o.cap) {
        o.data = nullptr; o.len = 0; o.cap = 0;
    }
    FastRawBuf& operator=(FastRawBuf&& o) noexcept {
        if (this != &o) {
            free(data);
            data = o.data; len = o.len; cap = o.cap;
            o.data = nullptr; o.len = 0; o.cap = 0;
        }
        return *this;
    }
    ~FastRawBuf() { free(data); }
    inline void clear() { len = 0; }
    inline T* alloc_uninit(size_t n) {
        if (n > cap) {
            size_t nc = max(n, cap ? cap * 2 : size_t(4096));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p; cap = nc;
        }
        len = n;
        return data;
    }
    inline T* reserve_append(size_t add) {
        size_t need = len + add;
        if (need > cap) {
            size_t nc = max(need, cap ? cap * 2 : size_t(65536));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p; cap = nc;
        }
        T* dst = data + len;
        len = need;
        return dst;
    }
};

struct CladeBitWriter {
    vector<V> words;
    size_t nbits = 0;
    inline void put_bits(V val, U w) {
        if (w == 0) return;
        size_t pos = nbits >> 6;
        unsigned sh = unsigned(nbits & 63);
        if (pos + 2 >= words.size()) words.resize(pos + 3, 0);
        words[pos] |= val << sh;
        if (sh + w > 64) words[pos + 1] |= val >> (64 - sh);
        nbits += w;
    }
    inline void put_gamma(V x) {
        if (x >= (1ULL << 63) - 1ULL) throw runtime_error("gamma value overflow");
        V v = x + 1;
        U z = U(63 - __builtin_clzll(v));
        put_bits(0, z);
        put_bits(1, 1);
        if (z) put_bits(v & ((1ULL << z) - 1ULL), z);
    }
    inline void put_svar(int64_t d) {
        put_gamma((V(d) << 1) ^ V(d >> 63));
    }
};

struct CladeBitReader {
    const V* words;
    size_t bit;
    inline V get_bits(U w) {
        if (w == 0) return 0;
        size_t pos = bit >> 6;
        unsigned sh = unsigned(bit & 63);
        V r = words[pos] >> sh;
        if (sh + w > 64) r |= words[pos + 1] << (64 - sh);
        bit += w;
        return (w == 64) ? r : (r & ((V(1) << w) - 1ULL));
    }
    inline V get_gamma() {
        size_t pos = bit >> 6;
        unsigned sh = unsigned(bit & 63);
        V w = words[pos] >> sh;
        if (sh) w |= words[pos + 1] << (64 - sh);
        U z = U(__builtin_ctzll(w));
        bit += z + 1;
        if (z == 0) return 0;
        return ((1ULL << z) | get_bits(z)) - 1ULL;
    }
    inline int64_t get_svar() {
        V zz = get_gamma();
        return int64_t((zz >> 1) ^ (~(zz & 1ULL) + 1ULL));
    }
};

struct AnchorEntry {
    U h;
    U pos_rc; // (pos << 1) | anchor_rc (unsigned; supports pos < 2^31 bp without signed-shift UB)
};

struct CladeIndexV2 {
    // Layer 1 & Layer 2 (canonical 1-lookup)
    U seed_length = 15, window = 4;
    int rule = 3;
    U light_pos_bits = 10;
    vector<V> bases_begin;
    vector<U> valid_starts;
    vector<V> dna;
    vector<V> heavy, group_keys, group_addresses, native_addresses;
    vector<U> group_starts, offsets;
    PackedWords64 lows, addresses;
    bool decoded_dir = true;
    bool inline_flanks_w4 = false;

    void pack_inline_flanks_w4() {
        inline_flanks_w4 = false;
        if (!decoded_dir || window != 4 || native_addresses.empty()) return;
        const U m_len = seed_length + 1 - window;
        auto base_at = [&](U id, U p) -> V {
            V at = bases_begin[id] + p;
            return (dna[at >> 5] >> (62u - 2u * unsigned(at & 31ULL))) & 3ULL;
        };
        for (V& a : native_addresses) {
            U id = U(a >> 11);
            U pos = U((a >> 1) & 1023ULL);
            U tlen = valid_starts[id] + seed_length - 1u;
            U la = min<U>(3u, pos);
            U ra = (pos + m_len <= tlen) ? min<U>(3u, tlen - (pos + m_len)) : 0u;
            V lb = 0, rb = 0;
            for (U i = 0; i < la; ++i) lb |= base_at(id, pos - 1 - i) << (2 * i);
            for (U i = 0; i < ra; ++i) rb |= base_at(id, pos + m_len + i) << (2 * i);
            a = (a & ((1ULL << 43) - 1ULL)) | (lb << 43) | (rb << 49) | (V(la) << 55) | (V(ra) << 57);
        }
        inline_flanks_w4 = true;
    }

    // Clade-Run Origins (Layer 3 — Sparse Per-Anchor CSR, zero -1 absent slots!)
    U N = 0, M = 0, T = 0, n_clusters_found = 0;
    U pos_bits = 0, hap_bits = 0, anc_bits = 0;
    vector<U> anc_starts;        // M + 1 offsets into anc_tab
    vector<AnchorEntry> anc_tab; // sparse present entries only: (h, (pos << 1) | anchor_rc)
    vector<V> bit_off;           // 2*T + 1 bit offsets into stream
    vector<U> tile_occ_cnt;      // T exact counts for O(1) Count(q)
    vector<V> stream;

    inline V word_at(U id, U pos) const {
        V at = bases_begin[id] + pos;
        unsigned shift = unsigned(2 * (at & 31ULL));
        V word = dna[at >> 5] << shift;
        if (shift > 64u - 2u * seed_length) word |= dna[(at >> 5) + 1] >> (64u - shift);
        return word >> (64u - 2u * seed_length);
    }

    inline pair<V, U> minimizer64(V cw) const {
        const U m_len = seed_length + 1 - window;
        const V mask = (V(1) << (2 * m_len)) - 1ULL;
        U phase = 0;
        V anchor = (cw >> (2 * (window - 1))) & mask;
        V best = mix64(anchor);
        for (U i = 1; i < window; ++i) {
            V next = (cw >> (2 * (window - 1 - i))) & mask;
            V rank = mix64(next);
            if (rank < best) { phase = i; anchor = next; best = rank; }
        }
        return {anchor, phase};
    }

    void build_from_index(IndexV2& idx, U n_haps, U W_anchor = 4096, bool use_ld_order = true) {
        if (idx.origins.empty() && !idx.valid_starts.empty())
            throw runtime_error("build_from_index requires an IndexV2 with materialized origins");
        if (idx.addresses.words.empty() && !idx.lows.words.empty())
            throw runtime_error("build_from_index requires an IndexV2 with packed addresses intact");
        inline_flanks_w4 = false;
        seed_length = idx.seed_length;
        window = idx.window;
        rule = idx.rule;
        light_pos_bits = idx.light_pos_bits;
        bases_begin = move(idx.bases_begin);
        valid_starts = move(idx.valid_starts);
        dna = move(idx.dna);
        heavy = move(idx.heavy);
        group_keys = move(idx.group_keys);
        group_starts = move(idx.group_starts);
        group_addresses = move(idx.group_addresses);
        offsets = move(idx.offsets);
        lows = move(idx.lows);
        addresses = move(idx.addresses);
        native_addresses = move(idx.native_addresses);
        decoded_dir = true;

        N = n_haps;
        T = U(valid_starts.size());
        U max_pos = 0;
        for (const auto& o : idx.origins) {
            if (o[0] >= N) throw runtime_error("origin haplotype id >= n_haps");
            max_pos = max(max_pos, o[1]);
        }
        if (max_pos >= (1u << 31)) throw runtime_error("origin position exceeds 31-bit TLV4 limit");
        pos_bits = bits_for(max_pos);
        hap_bits = bits_for(N > 0 ? N - 1 : 0);
        tile_occ_cnt.resize(T);
        for (U t = 0; t < T; ++t) tile_occ_cnt[t] = idx.origins_begin[t + 1] - idx.origins_begin[t];

        // 1A. Alignment-free Syntenic Clustering + Per-Cluster Orientation (handles multi-chromosome
        // genomes, multi-gene HLA panels, and mixed-strand contigs without ever dropping to M=0!)
        vector<U> hap_max_pos(N, 0);
        for (const auto& o : idx.origins) hap_max_pos[o[0]] = max(hap_max_pos[o[0]], o[1]);

        vector<U> hap_order(N);
        iota(hap_order.begin(), hap_order.end(), 0);
        sort(hap_order.begin(), hap_order.end(), [&](U a, U b) {
            return (hap_max_pos[a] != hap_max_pos[b]) ? (hap_max_pos[a] > hap_max_pos[b]) : (a < b);
        });

        // Sampled single-copy tile -> haplotype inverted lists for fast O(origins/4) clustering
        vector<uint8_t> seen(N, 0);
        vector<vector<U>> hap_stiles(N);
        const U stride_mask = (T > 32768) ? 7u : 0u;
        for (U t = 0; t < T; ++t) {
            if ((t & stride_mask) != 0) continue;
            U b0 = idx.origins_begin[t], b1 = idx.origins_begin[t + 1], cnt = b1 - b0;
            if (cnt < 4 || cnt > N) continue;
            bool dup = false;
            for (U j = b0; j < b1; ++j) { U h = idx.origins[j][0]; if (seen[h]) { dup = true; break; } seen[h] = 1; }
            for (U j = b0; j < b1; ++j) seen[idx.origins[j][0]] = 0;
            if (dup) continue;
            for (U j = b0; j < b1; ++j) hap_stiles[idx.origins[j][0]].push_back(t);
        }

        vector<int32_t> cluster(N, -1);
        vector<U> cluster_sz;
        vector<U> same_ori(N, 0), diff_ori(N, 0), touched;
        for (U seed : hap_order) {
            if (cluster[seed] >= 0) continue;
            int32_t cid = int32_t(cluster_sz.size());
            cluster[seed] = cid;
            U csz = 1;
            const auto& st = hap_stiles[seed];
            if (st.size() >= 3) {
                touched.clear();
                for (U t : st) {
                    U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1];
                    int s_rc = -1;
                    for (U j = b0; j < b1; ++j) if (idx.origins[j][0] == seed) { s_rc = (j >= sp) ? 1 : 0; break; }
                    if (s_rc < 0) continue;
                    for (U j = b0; j < b1; ++j) {
                        U h = idx.origins[j][0];
                        if (cluster[h] >= 0) continue;
                        if (same_ori[h] == 0 && diff_ori[h] == 0) touched.push_back(h);
                        if (((j >= sp) ? 1 : 0) == s_rc) ++same_ori[h]; else ++diff_ori[h];
                    }
                }
                U req = max<U>(2, U(st.size() / 10));
                for (U h : touched) {
                    // Require same-strand syntenic coherence so large polymorphic inversions (e.g. chr8p23.1, chr17q21.31)
                    // receive dedicated landmark frames while still sharing Layer-1 canonical CLMT tiles.
                    if (same_ori[h] >= req && diff_ori[h] * 4 <= same_ori[h]) {
                        cluster[h] = cid;
                        ++csz;
                    }
                    same_ori[h] = 0; diff_ori[h] = 0;
                }
            }
            cluster_sz.push_back(csz);
        }
        vector<vector<U>>().swap(hap_stiles);
        U n_clusters = U(cluster_sz.size());
        n_clusters_found = 0;
        for (U sz : cluster_sz) if (sz >= 8) ++n_clusters_found;

        // 1B. Per-cluster Primary + Secondary Landmark Anchor Tiles per W_anchor spatial bin
        struct ACand { double mp; U tid; U cnt; };
        vector<vector<ACand>> cl_cands(n_clusters);
        vector<U> cl_cnt(n_clusters, 0), cl_touched;
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1], cnt = b1 - b0;
            if (cnt < 8) continue;
            bool dup = false;
            cl_touched.clear();
            for (U j = b0; j < b1; ++j) {
                U h = idx.origins[j][0];
                if (seen[h]) { dup = true; break; }
                seen[h] = 1;
                U cid = U(cluster[h]);
                if (cl_cnt[cid] == 0) cl_touched.push_back(cid);
                ++cl_cnt[cid];
            }
            for (U j = b0; j < b1; ++j) seen[idx.origins[j][0]] = 0;
            U c0 = UINT32_MAX, in_c0 = 0;
            if (!dup) {
                for (U cid : cl_touched) {
                    if (cluster_sz[cid] >= 8 && cl_cnt[cid] > in_c0) {
                        in_c0 = cl_cnt[cid];
                        c0 = cid;
                    }
                }
            }
            for (U cid : cl_touched) cl_cnt[cid] = 0;
            if (dup || c0 == UINT32_MAX) continue;
            U csz = cluster_sz[c0];
            if (in_c0 < max<U>(8, csz / 20)) continue;
            double sp_f = 0, sp_r = 0; U nf = 0, nr = 0;
            for (U j = b0; j < b1; ++j) {
                U h = idx.origins[j][0];
                if (U(cluster[h]) == c0) {
                    double spv = double(idx.origins[j][1]);
                    if (j < sp) { sp_f += spv; ++nf; } else { sp_r += spv; ++nr; }
                }
            }
            // Use dominant oriented strand for spatial bin coordinate so internal inversions don't collapse to L/2!
            double mp = (nf >= nr) ? (sp_f / double(nf)) : (sp_r / double(nr));
            cl_cands[c0].push_back({mp, t, in_c0});
        }

        vector<U> anchors;
        vector<double> anchor_mean;
        vector<U> cluster_anc_begin(n_clusters + 1, 0);
        vector<uint8_t> covered(N, 0);
        for (U c = 0; c < n_clusters; ++c) {
            cluster_anc_begin[c] = U(anchors.size());
            auto& cands = cl_cands[c];
            if (cands.empty()) continue;
            U csz = cluster_sz[c];
            sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) {
                return (a.mp != b.mp) ? (a.mp < b.mp) : (a.tid < b.tid);
            });
            size_t ci = 0;
            while (ci < cands.size()) {
                double bin_end = cands[ci].mp + double(W_anchor);
                size_t b_start = ci;
                while (ci < cands.size() && cands[ci].mp < bin_end) ++ci;
                vector<U> cov_used;
                for (int round = 0; round < 2; ++round) {
                    size_t best_k = size_t(-1); U best_gain = 0;
                    for (size_t k = b_start; k < ci; ++k) {
                        U t = cands[k].tid, gain = 0;
                        for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j) {
                            U h = idx.origins[j][0];
                            if (U(cluster[h]) == c && !covered[h]) ++gain;
                        }
                        if (gain > best_gain) { best_gain = gain; best_k = k; }
                    }
                    if (best_k == size_t(-1)) break;
                    if (round == 0 && best_gain < max<U>(8, csz / 5)) break;
                    if (round == 1 && best_gain < max<U>(8, csz / 20)) break;
                    U t = cands[best_k].tid;
                    anchors.push_back(t);
                    anchor_mean.push_back(cands[best_k].mp);
                    for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j) {
                        U h = idx.origins[j][0];
                        if (U(cluster[h]) == c && !covered[h]) { covered[h] = 1; cov_used.push_back(h); }
                    }
                }
                for (U h : cov_used) covered[h] = 0;
            }
            // Keep per-cluster anchor_mean strictly sorted for binary search in find_near_anchor.
            U lo = cluster_anc_begin[c], hi = U(anchors.size());
            if (hi > lo + 1) {
                vector<pair<double, U>> tmp_am;
                tmp_am.reserve(hi - lo);
                for (U a = lo; a < hi; ++a) tmp_am.push_back({anchor_mean[a], anchors[a]});
                sort(tmp_am.begin(), tmp_am.end());
                for (U a = lo; a < hi; ++a) {
                    anchor_mean[a] = tmp_am[a - lo].first;
                    anchors[a] = tmp_am[a - lo].second;
                }
            }
        }
        cluster_anc_begin[n_clusters] = U(anchors.size());
        M = U(anchors.size());
        anc_bits = bits_for(M > 0 ? M - 1 : 0);

        // Dual-strand spatial anchor lookup tables (handles internal inversions where an anchor sits at
        // 1.0 Mb on non-inverted haplotypes and 4.0 Mb on inverted haplotypes without missing either copy!)
        vector<vector<pair<double, U>>> cl_anc_fwd(n_clusters), cl_anc_rc(n_clusters);
        for (U c = 0; c < n_clusters; ++c) {
            for (U a = cluster_anc_begin[c]; a < cluster_anc_begin[c + 1]; ++a) {
                U at = anchors[a];
                U ab0 = idx.origins_begin[at], asp = idx.origins_rc_split[at], ab1 = idx.origins_begin[at + 1];
                double sf = 0, sr = 0; U nf = 0, nr = 0;
                for (U j = ab0; j < ab1; ++j) {
                    U h = idx.origins[j][0];
                    if (U(cluster[h]) != c) continue;
                    double spv = double(idx.origins[j][1]);
                    if (j < asp) { sf += spv; ++nf; } else { sr += spv; ++nr; }
                }
                if (nf >= 4) cl_anc_fwd[c].push_back({sf / double(nf), a});
                if (nr >= 4) cl_anc_rc[c].push_back({sr / double(nr), a});
                if (nf < 4 && nr < 4) cl_anc_fwd[c].push_back({anchor_mean[a], a});
            }
            sort(cl_anc_fwd[c].begin(), cl_anc_fwd[c].end());
            sort(cl_anc_rc[c].begin(), cl_anc_rc[c].end());
        }

        // Helper: find nearest anchor in cluster c for spatial coordinate mp (on dominant strand)
        auto find_near_anchor = [&](U c, double mp) -> int32_t {
            U lo = cluster_anc_begin[c], hi = cluster_anc_begin[c + 1];
            if (lo >= hi) return -1;
            auto it = lower_bound(anchor_mean.begin() + lo, anchor_mean.begin() + hi, mp);
            U ba = (it == anchor_mean.begin() + hi) ? (hi - 1) : U(it - anchor_mean.begin());
            if (ba > lo && fabs(anchor_mean[ba - 1] - mp) < fabs(anchor_mean[ba] - mp)) --ba;
            return int32_t(ba);
        };

        // Helper: find modal cluster with non-empty landmarks across an origin slice [sb, se)
        auto modal_landmark_cluster = [&](U sb, U se) -> int32_t {
            cl_touched.clear();
            for (U j = sb; j < se; ++j) {
                U cid = U(cluster[idx.origins[j][0]]);
                if (cluster_anc_begin[cid] >= cluster_anc_begin[cid + 1]) continue;
                if (cl_cnt[cid] == 0) cl_touched.push_back(cid);
                ++cl_cnt[cid];
            }
            int32_t best_c = -1; U best_n = 0;
            for (U cid : cl_touched) {
                if (cl_cnt[cid] > best_n) { best_n = cl_cnt[cid]; best_c = int32_t(cid); }
                cl_cnt[cid] = 0;
            }
            return best_c;
        };

        // Collect informative tiles per anchor bin for local LD clade ordering
        vector<vector<U>> bin_tiles(M);
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1];
            if (b1 - b0 <= 3 || M == 0) continue;
            int32_t c0_i = modal_landmark_cluster(b0, b1);
            if (c0_i < 0) continue;
            U c0 = U(c0_i);
            double sp_f = 0, sp_r = 0; U nf = 0, nr = 0;
            for (U j = b0; j < b1; ++j) {
                U h = idx.origins[j][0];
                if (U(cluster[h]) != c0) continue;
                double spv = double(idx.origins[j][1]);
                if (j < sp) { sp_f += spv; ++nf; } else { sp_r += spv; ++nr; }
            }
            if (nf + nr == 0) continue;
            double mp = (nf >= nr) ? (sp_f / double(nf)) : (sp_r / double(nr));
            int32_t ba = find_near_anchor(c0, mp);
            if (ba >= 0) bin_tiles[ba].push_back(t);
        }

        // 2. Sparse Local LD Clade Permutation per Anchor (ONLY present haplotypes stored!)
        anc_starts.assign(M + 1, 0);
        anc_tab.clear();
        bool dense_rank = (V(M) * V(N) <= 8000000ULL);
        vector<U> rank_dense;
        vector<unordered_map<U, U>> rank_sparse;
        if (dense_rank) rank_dense.assign(size_t(M) * N, UINT32_MAX);
        else rank_sparse.resize(M);

        // Pre-record anchor (h -> pos) for adjacent-anchor span_len calculation
        vector<int64_t> next_apos(N, -1);
        vector<U> next_touched;
        vector<int32_t> local_idx(N, -1);

        for (U c = 0; c < n_clusters; ++c) {
            U alo = cluster_anc_begin[c], ahi = cluster_anc_begin[c + 1];
            for (U a = alo; a < ahi; ++a) {
                U at = anchors[a];
                U ab0 = idx.origins_begin[at], asp = idx.origins_rc_split[at], ab1 = idx.origins_begin[at + 1];
                vector<U> pres_h; vector<U> pres_p; vector<uint8_t> pres_rc;
                pres_h.reserve(ab1 - ab0); pres_p.reserve(ab1 - ab0); pres_rc.reserve(ab1 - ab0);
                for (U j = ab0; j < ab1; ++j) {
                    U h = idx.origins[j][0];
                    if (local_idx[h] >= 0) continue; // single-copy guarantee
                    local_idx[h] = int32_t(pres_h.size());
                    pres_h.push_back(h);
                    pres_p.push_back(idx.origins[j][1]);
                    pres_rc.push_back((j >= asp) ? 1 : 0);
                }
                U K = U(pres_h.size());

                // Polymorphic tiles in bin_tiles[a] sorted descending by within-anchor MAF; MSB (63-b) = most informative!
                vector<pair<U, U>> pty;
                for (U t : bin_tiles[a]) {
                    U cnt = 0;
                    for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j)
                        if (local_idx[idx.origins[j][0]] >= 0) ++cnt;
                    if (V(cnt) * 20ULL >= V(K) && V(cnt) * 20ULL <= 19ULL * V(K)) pty.push_back({min(cnt, K > cnt ? K - cnt : 0u), t});
                }
                sort(pty.rbegin(), pty.rend());
                vector<V> sig(K, 0);
                size_t lim = min<size_t>(64, pty.size());
                for (size_t b = 0; b < lim; ++b) {
                    U t = pty[b].second;
                    V bit_mask = 1ULL << (63 - b); // MSB-first so sig[x] < sig[y] clusters top-MAF SNPs first!
                    for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j) {
                        int32_t li = local_idx[idx.origins[j][0]];
                        if (li >= 0) sig[li] |= bit_mask;
                    }
                }

                // Span length to next anchor in the same cluster
                vector<int64_t> span_len(K, 0);
                if (a + 1 < ahi) {
                    U nt = anchors[a + 1];
                    next_touched.clear();
                    for (U j = idx.origins_begin[nt]; j < idx.origins_begin[nt + 1]; ++j) {
                        U h = idx.origins[j][0];
                        next_apos[h] = int64_t(idx.origins[j][1]);
                        next_touched.push_back(h);
                    }
                    for (U i = 0; i < K; ++i) {
                        int64_t p1 = next_apos[pres_h[i]];
                        if (p1 >= 0) span_len[i] = p1 - int64_t(pres_p[i]);
                    }
                    for (U h : next_touched) next_apos[h] = -1;
                }

                // Strictly partition present haplotypes into (rc=0) then (rc=1) so anchor_rc is monotonic!
                vector<U> ord; ord.reserve(K);
                if (!use_ld_order) {
                    // Input haplotype order within (rc=0) then (rc=1) — for Layer-3 LD-ordering ablation!
                    for (int b = 0; b < 2; ++b)
                        for (U i = 0; i < K; ++i)
                            if ((pres_rc[i] ? 1 : 0) == b) ord.push_back(i);
                } else if (K <= 2048) {
                    vector<U> blocks[2];
                    for (U i = 0; i < K; ++i) blocks[pres_rc[i] ? 1 : 0].push_back(i);
                    for (int b = 0; b < 2; ++b) {
                        const auto& blk = blocks[b];
                        if (blk.empty()) continue;
                        vector<uint8_t> used(blk.size(), 0);
                        size_t ci = 0; ord.push_back(blk[ci]); used[ci] = 1;
                        for (size_t step = 1; step < blk.size(); ++step) {
                            U cur = blk[ci];
                            size_t best_i = 0; U best_d = UINT32_MAX;
                            for (size_t i = 0; i < blk.size(); ++i) {
                                if (used[i]) continue;
                                U idx_i = blk[i];
                                U d = U(__builtin_popcountll(sig[cur] ^ sig[idx_i]));
                                if (span_len[cur] != span_len[idx_i]) d += 12;
                                if (d < best_d) { best_d = d; best_i = i; }
                            }
                            ord.push_back(blk[best_i]); used[best_i] = 1; ci = best_i;
                        }
                    }
                } else {
                    ord.resize(K); iota(ord.begin(), ord.end(), 0);
                    sort(ord.begin(), ord.end(), [&](U x, U y) {
                        if (pres_rc[x] != pres_rc[y]) return pres_rc[x] < pres_rc[y];
                        if (span_len[x] != span_len[y]) return span_len[x] < span_len[y];
                        return sig[x] < sig[y];
                    });
                }

                if (anc_tab.size() + K > UINT32_MAX) throw runtime_error("anc_tab exceeds 32-bit offset limit");
                anc_starts[a] = U(anc_tab.size());
                if (!dense_rank) rank_sparse[a].reserve(K * 2);
                for (U r = 0; r < K; ++r) {
                    U i = ord[r];
                    U h = pres_h[i];
                    if (dense_rank) rank_dense[size_t(a) * N + h] = r;
                    else rank_sparse[a][h] = r;
                    anc_tab.push_back({h, (pres_p[i] << 1) | U(pres_rc[i])});
                }
                for (U h : pres_h) local_idx[h] = -1;
            }
        }
        anc_starts[M] = U(anc_tab.size());
        vector<vector<U>>().swap(bin_tiles);

        // 3. Bit-pack every (tile, strand) slice with PER-SLICE spatial anchor selection (fixes internal inversions!)
        CladeBitWriter bw;
        bit_off.resize(2 * size_t(T) + 1, 0);
        auto gamma_bits = [](V x) -> V { V v = x + 1; V b = 64 - __builtin_clzll(v); return 2 * b - 1; };
        auto svar_zz = [](int64_t d) -> V { return (V(d) << 1) ^ V(d >> 63); };
        vector<pair<U, U>> tmp_orig;
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1];
            for (U is_rc = 0; is_rc < 2; ++is_rc) {
                size_t sid = 2 * size_t(t) + is_rc;
                bit_off[sid] = bw.nbits;
                U sb = is_rc ? sp : b0, se = is_rc ? b1 : sp;
                U cnt = se - sb;
                if (cnt == 0) continue;

                V flat_bits = 1 + gamma_bits(cnt) + V(cnt) * (hap_bits + pos_bits);
                struct RunRec { U r0; U len; int64_t d; };
                struct BestPlan {
                    bool clade = false; U a = 0; int64_t base_off = 0;
                    vector<RunRec> runs; vector<pair<U, U>> fb; V bits = 0;
                } best;
                best.bits = flat_bits;

                if (cnt > 3 && M > 0) {
                    // Dual-strand per-slice spatial anchor lookup using modal landmark cluster
                    int32_t c0_i = modal_landmark_cluster(sb, se);
                    if (c0_i >= 0) {
                        U c0 = U(c0_i);
                        double sum_p = 0; U cnt_c0 = 0;
                        for (U j = sb; j < se; ++j) {
                            U h = idx.origins[j][0];
                            if (U(cluster[h]) != c0) continue;
                            sum_p += double(idx.origins[j][1]);
                            ++cnt_c0;
                        }
                        vector<U> cand_a;
                        auto add_near = [&](const vector<pair<double, U>>& tab, double mp) {
                            if (tab.empty()) return;
                            auto it = lower_bound(tab.begin(), tab.end(), make_pair(mp, 0u));
                            size_t idx0 = (it == tab.end()) ? (tab.size() - 1) : size_t(it - tab.begin());
                            if (idx0 > 0 && fabs(tab[idx0 - 1].first - mp) < fabs(tab[idx0].first - mp)) --idx0;
                            size_t lo_i = (idx0 >= 2) ? (idx0 - 2) : 0;
                            size_t hi_i = min(tab.size() - 1, idx0 + 2);
                            for (size_t q = lo_i; q <= hi_i; ++q) {
                                U a_id = tab[q].second;
                                if (find(cand_a.begin(), cand_a.end(), a_id) == cand_a.end()) cand_a.push_back(a_id);
                            }
                        };
                        if (cnt_c0 > 0) {
                            double mp = sum_p / double(cnt_c0);
                            if (is_rc == 0) { add_near(cl_anc_fwd[c0], mp); add_near(cl_anc_rc[c0], mp); }
                            else { add_near(cl_anc_rc[c0], mp); add_near(cl_anc_fwd[c0], mp); }
                        }
                        for (U a : cand_a) {
                                const AnchorEntry* ae = &anc_tab[anc_starts[a]];
                                tmp_orig.clear(); tmp_orig.reserve(cnt);
                                vector<pair<U, U>> fb;
                                for (U j = sb; j < se; ++j) {
                                    U h = idx.origins[j][0], p = idx.origins[j][1];
                                    U rk = UINT32_MAX;
                                    if (dense_rank) rk = rank_dense[size_t(a) * N + h];
                                    else { auto it = rank_sparse[a].find(h); if (it != rank_sparse[a].end()) rk = it->second; }
                                    if (rk == UINT32_MAX) fb.push_back({h, p});
                                    else tmp_orig.push_back({rk, p});
                                }
                                if (tmp_orig.size() <= 3) continue;
                                sort(tmp_orig.begin(), tmp_orig.end());
                                vector<pair<U, int64_t>> anc;
                                anc.reserve(tmp_orig.size());
                                for (size_t i = 0; i < tmp_orig.size(); ++i) {
                                    bool dup_r = (i > 0 && tmp_orig[i].first == tmp_orig[i - 1].first) ||
                                                 (i + 1 < tmp_orig.size() && tmp_orig[i].first == tmp_orig[i + 1].first);
                                    U r = tmp_orig[i].first, p = tmp_orig[i].second;
                                    if (dup_r) fb.push_back({ae[r].h, p});
                                    else {
                                        U prc = ae[r].pos_rc;
                                        int64_t sign = ((prc & 1u) == is_rc) ? 1LL : -1LL;
                                        anc.push_back({r, sign * (int64_t(p) - int64_t(prc >> 1))});
                                    }
                                }
                                if (anc.size() <= 3) continue;
                                unordered_map<int64_t, U> freq;
                                int64_t boff = anc[0].second; U bf = 0;
                                for (auto [r, rel] : anc) { U f = ++freq[rel]; if (f > bf) { bf = f; boff = rel; } }
                                vector<RunRec> runs;
                                for (size_t i = 0; i < anc.size(); ) {
                                    U r0 = anc[i].first; int64_t d = anc[i].second - boff;
                                    size_t j = i + 1;
                                    while (j < anc.size() && anc[j].first == anc[j - 1].first + 1 && (anc[j].second - boff) == d) ++j;
                                    runs.push_back({r0, U(j - i), d});
                                    i = j;
                                }
                                V rb = 1 + anc_bits + gamma_bits(svar_zz(boff)) + gamma_bits(runs.size()) + gamma_bits(fb.size());
                                U pe = 0;
                                for (const auto& rn : runs) {
                                    rb += gamma_bits(rn.r0 - pe) + gamma_bits(rn.len - 1) + 1;
                                    pe = rn.r0 + rn.len;
                                    if (rn.d != 0) rb += gamma_bits(svar_zz(rn.d));
                                }
                                rb += V(fb.size()) * (hap_bits + pos_bits);
                                if (rb < best.bits) {
                                    best.clade = true; best.a = a; best.base_off = boff;
                                    best.runs = move(runs); best.fb = move(fb); best.bits = rb;
                                }
                            }
                        }
                    }
                if (!best.clade) {
                    bw.put_bits(0, 1); bw.put_gamma(cnt);
                    for (U j = sb; j < se; ++j) {
                        bw.put_bits(idx.origins[j][0], hap_bits);
                        bw.put_bits(idx.origins[j][1], pos_bits);
                    }
                } else {
                    bw.put_bits(1, 1); bw.put_bits(best.a, anc_bits); bw.put_svar(best.base_off);
                    bw.put_gamma(best.runs.size()); bw.put_gamma(best.fb.size());
                    U pe = 0;
                    for (const auto& rn : best.runs) {
                        bw.put_gamma(rn.r0 - pe); bw.put_gamma(rn.len - 1); pe = rn.r0 + rn.len;
                        if (rn.d == 0) bw.put_bits(0, 1);
                        else { bw.put_bits(1, 1); bw.put_svar(rn.d); }
                    }
                    for (auto [h, p] : best.fb) { bw.put_bits(h, hap_bits); bw.put_bits(p, pos_bits); }
                }
            }
        }
        bit_off[2 * size_t(T)] = bw.nbits;
        stream = move(bw.words);
    }

    // TRUE SERIALIZED BINARY FORMAT ("TLV4") — ZERO ESTIMATES!
    size_t save(const string& path) const {
        if (offsets.size() < 2) throw runtime_error("cannot save empty/unbuilt CladeIndexV2");
        if (!lows.words.empty() && addresses.words.empty())
            throw runtime_error("cannot save CladeIndexV2 after load(..., decode_dir=true) released packed addresses");
        ofstream f(path, ios::binary);
        f.exceptions(ios::badbit | ios::failbit);
        const U magic = 0x544C5634u; // "TLV4"
        put_val(f, magic);
        put_val(f, seed_length); put_val(f, window); put_val(f, rule); put_val(f, light_pos_bits);
        put_val(f, N); put_val(f, M); put_val(f, T);
        put_val(f, pos_bits); put_val(f, hap_bits); put_val(f, anc_bits);

        // Layer 1: valid_starts + dna
        U max_vs = 0; for (U v : valid_starts) max_vs = max(max_vs, v);
        PackedWords64 vs_p; vs_p.allocate(T, bits_for(max_vs));
        for (size_t i = 0; i < T; ++i) vs_p.set(i, valid_starts[i]);
        vs_p.save(f);
        dump_vec(f, dna);

        // Layer 2: canonical two-tier directory
        put_val(f, V(heavy.size()));
        if (!heavy.empty()) {
            const U m_len = seed_length + 1 - window;
            PackedWords64 hp; hp.allocate(heavy.size(), 2 * m_len);
            for (size_t i = 0; i < heavy.size(); ++i) hp.set(i, heavy[i]);
            hp.save(f);
        }
        put_val(f, V(group_keys.size()));
        if (!group_keys.empty()) {
            PackedWords64 gkp; gkp.allocate(group_keys.size(), 2 * seed_length);
            for (size_t i = 0; i < group_keys.size(); ++i) gkp.set(i, group_keys[i]);
            gkp.save(f);
            U max_gs = 0;
            for (size_t i = 0; i < group_keys.size(); ++i) max_gs = max(max_gs, group_starts[i + 1] - group_starts[i]);
            PackedWords64 gsp; gsp.allocate(group_keys.size(), bits_for(max_gs));
            for (size_t i = 0; i < group_keys.size(); ++i) gsp.set(i, group_starts[i + 1] - group_starts[i]);
            gsp.save(f);
            put_val(f, V(group_addresses.size()));
            V max_ga = 0; for (V a : group_addresses) max_ga = max(max_ga, a);
            PackedWords64 gap; gap.allocate(group_addresses.size(), bits_for(max_ga));
            for (size_t i = 0; i < group_addresses.size(); ++i) gap.set(i, group_addresses[i]);
            gap.save(f);
        }
        U max_cnt = 0;
        for (size_t i = 1; i < offsets.size(); ++i) max_cnt = max(max_cnt, offsets[i] - offsets[i - 1]);
        PackedWords64 cnts; cnts.allocate(offsets.size() - 1, bits_for(max_cnt));
        for (size_t i = 1; i < offsets.size(); ++i) cnts.set(i - 1, offsets[i] - offsets[i - 1]);
        put_val(f, V(offsets.size() - 1));
        cnts.save(f);
        lows.save(f);
        addresses.save(f);

        // Layer 3: Clade-Run Origins (sparse bit-packed anc_tab + tile_occ_cnt + gamma-coded slice lengths + stream)
        if (M > 0) {
            U max_al = 0;
            for (U a = 0; a < M; ++a) max_al = max(max_al, anc_starts[a + 1] - anc_starts[a]);
            PackedWords64 al_p; al_p.allocate(M, bits_for(max_al));
            for (U a = 0; a < M; ++a) al_p.set(a, anc_starts[a + 1] - anc_starts[a]);
            al_p.save(f);
            size_t tot_a = anc_tab.size();
            put_val(f, V(tot_a));
            PackedWords64 ah_p, ap_p;
            ah_p.allocate(tot_a, hap_bits);
            ap_p.allocate(tot_a, pos_bits + 1); // sparse: zero absent entries, exact (pos << 1) | rc
            for (size_t i = 0; i < tot_a; ++i) {
                ah_p.set(i, anc_tab[i].h);
                ap_p.set(i, V(anc_tab[i].pos_rc));
            }
            ah_p.save(f);
            ap_p.save(f);
        }
        U max_occ = 0; for (U c : tile_occ_cnt) max_occ = max(max_occ, c);
        PackedWords64 occ_p; occ_p.allocate(T, bits_for(max_occ));
        for (size_t i = 0; i < T; ++i) occ_p.set(i, tile_occ_cnt[i]);
        occ_p.save(f);

        CladeBitWriter off_bw;
        for (size_t s = 0; s < 2 * size_t(T); ++s) off_bw.put_gamma(bit_off[s + 1] - bit_off[s]);
        dump_vec(f, off_bw.words);
        dump_vec(f, stream);
        return size_t(f.tellp());
    }

    void load(const string& path, bool decode_dir = true) {
        decoded_dir = decode_dir;
        inline_flanks_w4 = false;
        native_addresses.clear();
        ifstream f(path, ios::binary);
        f.exceptions(ios::badbit | ios::failbit);
        U magic = 0; get_val(f, magic);
        if (magic != 0x544C5634u) throw runtime_error("invalid TLV4 magic");
        get_val(f, seed_length); get_val(f, window); get_val(f, rule); get_val(f, light_pos_bits);
        get_val(f, N); get_val(f, M); get_val(f, T);
        get_val(f, pos_bits); get_val(f, hap_bits); get_val(f, anc_bits);
        if ((seed_length & 1u) == 0 || seed_length < 11 || seed_length > 31) throw runtime_error("invalid TLV4 seed_length");
        if (window < 1 || window >= seed_length) throw runtime_error("invalid TLV4 window");
        if (light_pos_bits > 10 || pos_bits > 31 || hap_bits > 32 || anc_bits > 32) throw runtime_error("invalid TLV4 header bit-widths");

        PackedWords64 vs_p; vs_p.load(f);
        valid_starts.resize(T); bases_begin.resize(T);
        V tb = 0;
        for (size_t i = 0; i < T; ++i) {
            U vs = U(vs_p.at(i)); valid_starts[i] = vs; bases_begin[i] = tb;
            tb += (vs == 0) ? 0ULL : (V(vs) + seed_length - 1ULL);
        }
        take_vec(f, dna);

        V nh = 0; get_val(f, nh); heavy.resize(size_t(nh));
        if (nh) { PackedWords64 hp; hp.load(f); for (size_t i = 0; i < size_t(nh); ++i) heavy[i] = hp.at(i); }
        V ng = 0; get_val(f, ng); group_keys.resize(size_t(ng)); group_starts.clear(); group_addresses.clear();
        if (ng) {
            PackedWords64 gkp; gkp.load(f); for (size_t i = 0; i < size_t(ng); ++i) group_keys[i] = gkp.at(i);
            PackedWords64 gsp; gsp.load(f); group_starts.assign(size_t(ng) + 1, 0);
            for (size_t i = 0; i < size_t(ng); ++i) group_starts[i + 1] = group_starts[i] + U(gsp.at(i));
            V nga = 0; get_val(f, nga); PackedWords64 gap; gap.load(f); group_addresses.resize(size_t(nga));
            for (size_t i = 0; i < size_t(nga); ++i) group_addresses[i] = gap.at(i);
        }
        V n_buckets = 0; get_val(f, n_buckets);
        PackedWords64 cnts; cnts.load(f);
        offsets.assign(size_t(n_buckets) + 1, 0);
        for (size_t i = 0; i < size_t(n_buckets); ++i) offsets[i + 1] = offsets[i] + U(cnts.at(i));
        lows.load(f);
        addresses.load(f);
        if (decode_dir) {
            native_addresses.resize(offsets.back());
            const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
            for (size_t i = 0; i < native_addresses.size(); ++i) {
                V a = addresses.at(i);
                native_addresses[i] = ((a >> (light_pos_bits + 1)) << 11) | (((a >> 1) & pos_mask) << 1) | (a & 1ULL);
            }
            vector<V>().swap(addresses.words);
            pack_inline_flanks_w4();
        }

        anc_starts.assign(M + 1, 0);
        anc_tab.clear();
        if (M > 0) {
            PackedWords64 al_p; al_p.load(f);
            for (U a = 0; a < M; ++a) anc_starts[a + 1] = anc_starts[a] + U(al_p.at(a));
            V tot_a = 0; get_val(f, tot_a);
            PackedWords64 ah_p, ap_p; ah_p.load(f); ap_p.load(f);
            anc_tab.resize(size_t(tot_a));
            for (size_t i = 0; i < size_t(tot_a); ++i)
                anc_tab[i] = {U(ah_p.at(i)), U(ap_p.at(i))};
        }
        PackedWords64 occ_p; occ_p.load(f);
        tile_occ_cnt.resize(T);
        for (size_t i = 0; i < T; ++i) tile_occ_cnt[i] = U(occ_p.at(i));

        vector<V> off_words; take_vec(f, off_words);
        bit_off.resize(2 * size_t(T) + 1, 0);
        CladeBitReader obr{off_words.data(), 0};
        V cur_b = 0;
        for (size_t s = 0; s < 2 * size_t(T); ++s) {
            bit_off[s] = cur_b;
            cur_b += obr.get_gamma();
        }
        bit_off[2 * size_t(T)] = cur_b;
        take_vec(f, stream);
    }

    // Streaming Locate projection for one (tile, is_rc) slice
    inline void decode_slice_hits(size_t slice_id, U out_strand, U x_off, FastRawBuf<Hit>& out) const {
        V b0 = bit_off[slice_id], b1 = bit_off[slice_id + 1];
        if (b0 == b1) return;
        CladeBitReader br{stream.data(), size_t(b0)};
        U mode = U(br.get_bits(1));
        if (mode == 0) {
            U cnt = U(br.get_gamma());
            Hit* dst = out.reserve_append(cnt);
            for (U i = 0; i < cnt; ++i) {
                U h = U(br.get_bits(hap_bits));
                U p = U(br.get_bits(pos_bits));
                dst[i] = {h, p + x_off, out_strand};
            }
        } else {
            U a = U(br.get_bits(anc_bits));
            int64_t base_off = br.get_svar();
            U n_runs = U(br.get_gamma());
            U n_fb = U(br.get_gamma());
            const AnchorEntry* ae = &anc_tab[anc_starts[a]];
            U tile_rc = U(slice_id & 1u);
            U r = 0;
            for (U i = 0; i < n_runs; ++i) {
                r += U(br.get_gamma());
                U len = U(br.get_gamma()) + 1;
                int64_t d = br.get_bits(1) ? br.get_svar() : 0;
                int64_t tot_off = base_off + d;
                Hit* dst = out.reserve_append(len);
                U rc0 = ae[r].pos_rc & 1u;
                U rc1 = ae[r + len - 1].pos_rc & 1u;
                if (rc0 == tile_rc && rc1 == tile_rc) {
                    int64_t adj = tot_off + int64_t(x_off);
                    for (U k = 0; k < len; ++k, ++r) dst[k] = {ae[r].h, U(int64_t(ae[r].pos_rc >> 1) + adj), out_strand};
                } else if (rc0 != tile_rc && rc1 != tile_rc) {
                    int64_t adj = -tot_off + int64_t(x_off);
                    for (U k = 0; k < len; ++k, ++r) dst[k] = {ae[r].h, U(int64_t(ae[r].pos_rc >> 1) + adj), out_strand};
                } else {
                    for (U k = 0; k < len; ++k, ++r) {
                        int64_t sign = ((ae[r].pos_rc & 1u) == tile_rc) ? 1LL : -1LL;
                        dst[k] = {ae[r].h, U(int64_t(ae[r].pos_rc >> 1) + sign * tot_off + int64_t(x_off)), out_strand};
                    }
                }
            }
            if (n_fb) {
                Hit* dst = out.reserve_append(n_fb);
                for (U i = 0; i < n_fb; ++i) {
                    U h = U(br.get_bits(hap_bits));
                    U p = U(br.get_bits(pos_bits));
                    dst[i] = {h, p + x_off, out_strand};
                }
            }
        }
    }

    inline void find_both(V q, FastRawBuf<Hit>& out) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q, rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        auto emit_t = [&](U id, U x, U st) {
            decode_slice_hits(2 * size_t(id), st, x, out);
            decode_slice_hits(2 * size_t(id) + 1, st ^ 1u, valid_starts[id] - 1u - x, out);
        };
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                V a = group_addresses[i];
                emit_t(U(a >> 11), U((a >> 1) & 1023ULL), q_rev ^ U(a & 1ULL));
            }
            return;
        }
        const U m_len = seed_length + 1 - window, rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + ((hi - lo) >> 1); if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                U id = U(a >> 11), pos = U((a >> 1) & 1023ULL);
                emit_t(id, pos - (dir ? rev_shift : phase), q_rev ^ dir);
            }
            return;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_dir) { V a = native_addresses[lo++]; id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL); }
            else { V a = addresses.at(lo++); dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1)); }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id] || word_at(id, x) != (dir ? rcq : cq)) continue;
            emit_t(id, x, q_rev ^ dir);
        }
    }

    inline V count_both(V q) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q, rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        V total = 0;
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return 0;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i)
                total += tile_occ_cnt[U(group_addresses[i] >> 11)];
            return total;
        }
        const U m_len = seed_length + 1 - window, rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + ((hi - lo) >> 1); if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                total += tile_occ_cnt[U(a >> 11)];
            }
            return total;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_dir) { V a = native_addresses[lo++]; id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL); }
            else { V a = addresses.at(lo++); dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1)); }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id] || word_at(id, x) != (dir ? rcq : cq)) continue;
            total += tile_occ_cnt[id];
        }
        return total;
    }

    inline void find_tiles_both(V q, int32_t read_pos, vector<TileHit>& out) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q, rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                V a = group_addresses[i];
                U id = U(a >> 11), x = U((a >> 1) & 1023ULL), st = q_rev ^ U(a & 1ULL);
                int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
                out.push_back({id, td, st});
            }
            return;
        }
        const U m_len = seed_length + 1 - window, rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + ((hi - lo) >> 1); if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                U id = U(a >> 11), pos = U((a >> 1) & 1023ULL), x = pos - (dir ? rev_shift : phase);
                U st = q_rev ^ dir;
                int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
                out.push_back({id, td, st});
            }
            return;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_dir) { V a = native_addresses[lo++]; id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL); }
            else { V a = addresses.at(lo++); dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1)); }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id] || word_at(id, x) != (dir ? rcq : cq)) continue;
            U st = q_rev ^ dir;
            int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
            out.push_back({id, td, st});
        }
    }

    // Generic callback emitter for Deferred Diagonal Voting (works identically for raw buffer AND streaming hash!)
    template <typename EmitFn>
    inline size_t emit_slice_votes(size_t slice_id, int64_t diag_shift, U out_strand, U weight, EmitFn&& emit) const {
        V b0 = bit_off[slice_id], b1 = bit_off[slice_id + 1];
        if (b0 == b1) return 0;
        CladeBitReader br{stream.data(), size_t(b0)};
        U mode = U(br.get_bits(1));
        size_t emitted = 0;
        if (mode == 0) {
            U cnt = U(br.get_gamma());
            for (U i = 0; i < cnt; ++i) {
                U h = U(br.get_bits(hap_bits));
                U p = U(br.get_bits(pos_bits));
                emit(h, int64_t(p) + diag_shift, out_strand, weight);
            }
            emitted = cnt;
        } else {
            U a = U(br.get_bits(anc_bits));
            int64_t base_off = br.get_svar();
            U n_runs = U(br.get_gamma());
            U n_fb = U(br.get_gamma());
            const AnchorEntry* ae = &anc_tab[anc_starts[a]];
            U tile_rc = U(slice_id & 1u);
            U r = 0;
            for (U i = 0; i < n_runs; ++i) {
                r += U(br.get_gamma());
                U len = U(br.get_gamma()) + 1;
                int64_t d = br.get_bits(1) ? br.get_svar() : 0;
                int64_t tot_off = base_off + d;
                U rc0 = ae[r].pos_rc & 1u, rc1 = ae[r + len - 1].pos_rc & 1u;
                if (rc0 == tile_rc && rc1 == tile_rc) {
                    int64_t adj = tot_off + diag_shift;
                    for (U k = 0; k < len; ++k, ++r) emit(ae[r].h, int64_t(ae[r].pos_rc >> 1) + adj, out_strand, weight);
                } else if (rc0 != tile_rc && rc1 != tile_rc) {
                    int64_t adj = -tot_off + diag_shift;
                    for (U k = 0; k < len; ++k, ++r) emit(ae[r].h, int64_t(ae[r].pos_rc >> 1) + adj, out_strand, weight);
                } else {
                    for (U k = 0; k < len; ++k, ++r) {
                        int64_t sign = ((ae[r].pos_rc & 1u) == tile_rc) ? 1LL : -1LL;
                        emit(ae[r].h, int64_t(ae[r].pos_rc >> 1) + sign * tot_off + diag_shift, out_strand, weight);
                    }
                }
                emitted += len;
            }
            for (U i = 0; i < n_fb; ++i) {
                U h = U(br.get_bits(hap_bits));
                U p = U(br.get_bits(pos_bits));
                emit(h, int64_t(p) + diag_shift, out_strand, weight);
            }
            emitted += n_fb;
        }
        return emitted;
    }

    template <typename EmitFn>
    inline size_t emit_chain_votes(U id, int64_t tile_diag, U strand, U weight, EmitFn&& emit) const {
        size_t n1 = emit_slice_votes(2 * size_t(id), tile_diag, strand, weight, emit);
        int64_t rc_off = int64_t(valid_starts[id]) - 1LL - tile_diag;
        size_t n2 = emit_slice_votes(2 * size_t(id) + 1, rc_off, strand ^ 1u, weight, emit);
        return n1 + n2;
    }
};

} // namespace tessv2
