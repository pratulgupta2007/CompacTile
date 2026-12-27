#pragma once
// CompacTile v3 — Native Wave-1 Directory (Unified LEG + M1b-LocalShard + Partitioned Skewed PTHash + FlatFP8),
// 8 KiB mod6_rank Minimizer, and RunCapTable (zero-byte exact l < k support).
// Included by compactile.hpp; zero external dependencies.

#include "bit_io.hpp"
#include <array>
#include <cmath>
#include <cstring>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>
#if defined(__SSE2__) || defined(__AVX2__)
#include <immintrin.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace compactile {

// ---- 8 KiB mod6_rank + 4-way unrolled branchless k=31, w=13 minimizer ----
struct FastMod6Min {
    alignas(64) std::array<uint16_t, 4096> rank16{};
    bool initialized = false;

    void init(const std::array<U32, 4096>& lut32) {
        std::array<std::pair<U32, U32>, 4096> ord;
        for (U32 x = 0; x < 4096u; ++x) ord[x] = {lut32[x], x};
        std::sort(ord.begin(), ord.end());
        uint16_t r = 0;
        for (U32 i = 0; i < 4096u; ++i) {
            if (i > 0 && ord[i].first != ord[i - 1].first) ++r;
            rank16[ord[i].second] = r;
        }
        initialized = true;
    }

    inline void minimizer_k31_w13(U64 cq, U64 rcq, U64& anchor, U32& phase, U32& q_mdir, bool& q_pal) const {
        const uint16_t* __restrict R = rank16.data();
        U32 m0 = (U32(R[size_t((cq >> 50) & 4095ULL)]) << 5) | 0u;
        U32 m1 = (U32(R[size_t((cq >> 48) & 4095ULL)]) << 5) | 1u;
        U32 m2 = (U32(R[size_t((cq >> 46) & 4095ULL)]) << 5) | 2u;
        U32 m3 = (U32(R[size_t((cq >> 44) & 4095ULL)]) << 5) | 3u;
#define CT_MOD6_STEP4(base_x, sh0, sh1, sh2, sh3) do { \
    U32 v0 = (U32(R[size_t((cq >> (sh0)) & 4095ULL)]) << 5) | (base_x); \
    U32 v1 = (U32(R[size_t((cq >> (sh1)) & 4095ULL)]) << 5) | ((base_x) + 1u); \
    U32 v2 = (U32(R[size_t((cq >> (sh2)) & 4095ULL)]) << 5) | ((base_x) + 2u); \
    U32 v3 = (U32(R[size_t((cq >> (sh3)) & 4095ULL)]) << 5) | ((base_x) + 3u); \
    if (v0 < m0) m0 = v0; \
    if (v1 < m1) m1 = v1; \
    if (v2 < m2) m2 = v2; \
    if (v3 < m3) m3 = v3; \
} while (0)
        CT_MOD6_STEP4(4u,  42, 40, 38, 36);
        CT_MOD6_STEP4(8u,  34, 32, 30, 28);
        CT_MOD6_STEP4(12u, 26, 24, 22, 20);
        CT_MOD6_STEP4(16u, 18, 16, 14, 12);
        CT_MOD6_STEP4(20u, 10,  8,  6,  4);
#undef CT_MOD6_STEP4
        U32 v24 = (U32(R[size_t((cq >> 2) & 4095ULL)]) << 5) | 24u;
        U32 v25 = (U32(R[size_t(cq & 4095ULL)]) << 5) | 25u;
        if (v24 < m0) m0 = v24;
        if (v25 < m1) m1 = v25;
        U32 a = (m0 < m1) ? m0 : m1;
        U32 b = (m2 < m3) ? m2 : m3;
        U32 best_x = ((a < b) ? a : b) & 31u;
        phase = (best_x >= 13u) ? (best_x - 13u) : best_x;
        constexpr U64 mask19 = (1ULL << 38) - 1ULL;
        U64 fi = (cq >> (2u * (12u - phase))) & mask19;
        U64 ri = (rcq >> (2u * phase)) & mask19;
        anchor = (ri < fi) ? ri : fi;
        q_mdir = (ri < fi) ? 1u : 0u;
        q_pal = false;
    }
};

// ---- Deterministic Multi-Thread Partitioned Skewed PTHash (~2.45 bits/key) ----
struct PartitionedPTHash {
    U64 n_keys = 0;
    U32 n_parts = 0;
    U32 p_bits = 0;
    U64 seed = 0x9e3779b97f4a7c15ULL;

    struct PartMeta {
        U32 key_off;
        U32 bkt_off;
        U32 rem_off;
    };
    std::vector<PartMeta> parts;
    std::vector<uint8_t> part_sidx;
    std::vector<uint8_t> pilots;
    std::vector<std::pair<U32, U32>> ov_pilots;
    PackedWords64 remap;

    void clear() {
        n_keys = 0; n_parts = 0; p_bits = 0;
        parts.clear(); part_sidx.clear(); pilots.clear(); ov_pilots.clear(); remap.clear();
    }

    static inline U64 fmix(U64 x) {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27; x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    static inline U64 fastrange(U64 h, U64 n) {
#if defined(__SIZEOF_INT128__)
        return U64((static_cast<unsigned __int128>(h) * static_cast<unsigned __int128>(n)) >> 64);
#else
        return h % n;
#endif
    }
    static inline U32 skewed_bkt(U64 h1, U32 nb, U32 b_dense) {
        static constexpr U64 THR = 11068046444225730969ULL; // 0.60 * 2^64
        U64 u = h1 * 0x9e3779b97f4a7c15ULL;
        return (h1 < THR) ? U32(fastrange(u, b_dense)) : (b_dense + U32(fastrange(u, nb - b_dense)));
    }
    inline U32 get_pilot(U32 gb) const {
        uint8_t p = pilots[gb];
        if (__builtin_expect(p != 255u, 1)) return p;
        auto it = std::lower_bound(ov_pilots.begin(), ov_pilots.end(), gb,
                                   [](const std::pair<U32, U32>& x, U32 v) { return x.first < v; });
        return it->second;
    }

    size_t byte_size() const {
        return parts.size() * sizeof(PartMeta) + part_sidx.size() + pilots.size()
             + ov_pilots.size() * sizeof(std::pair<U32, U32>) + remap.byte_size();
    }

    void build(const std::vector<U64>& keys, double c_load = 3.8, double alpha = 0.985, int n_threads = 1) {
        clear();
        n_keys = keys.size();
        if (n_keys == 0) return;
        if (n_keys > UINT32_MAX) throw std::overflow_error("PTHash n_keys > 2^32-1");

        p_bits = 0;
        while (p_bits < 12u && (1ULL << p_bits) * 131072ULL < n_keys) ++p_bits;
        n_parts = 1u << p_bits;

        std::vector<U32> pcnt(n_parts + 1, 0);
        for (size_t i = 0; i < n_keys; ++i) {
            U64 h1 = fmix(keys[i] ^ seed);
            U32 pid = (p_bits == 0) ? 0u : U32(h1 >> (64u - p_bits));
            ++pcnt[pid + 1];
        }
        for (U32 p = 0; p < n_parts; ++p) pcnt[p + 1] += pcnt[p];
        std::vector<U64> pkeys(static_cast<size_t>(n_keys));
        {
            std::vector<U32> cur = pcnt;
            for (size_t i = 0; i < n_keys; ++i) {
                U64 h1 = fmix(keys[i] ^ seed);
                U32 pid = (p_bits == 0) ? 0u : U32(h1 >> (64u - p_bits));
                pkeys[cur[pid]++] = keys[i];
            }
        }

        std::vector<std::vector<uint8_t>> p_pilots(n_parts);
        std::vector<std::vector<std::pair<U32, U32>>> p_ov(n_parts);
        std::vector<std::vector<U32>> p_remap(n_parts);
        part_sidx.assign(n_parts, 0u);
        U32 max_nk = 1;
        for (U32 pid = 0; pid < n_parts; ++pid) max_nk = std::max(max_nk, pcnt[pid + 1] - pcnt[pid]);

        bool any_fail = false;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, n_threads))
#endif
        for (U32 pid = 0; pid < n_parts; ++pid) {
            U32 k0 = pcnt[pid], k1 = pcnt[pid + 1];
            U32 nk = k1 - k0;
            if (nk == 0) continue;
            double loc_c = (nk < 4096u) ? std::min(c_load, 2.5) : c_load;
            double loc_a = (nk < 4096u) ? std::min(alpha, 0.94) : alpha;
            U32 nb = std::max<U32>(4u, U32(std::ceil(double(nk) / loc_c)));
            U32 b_dense = std::max<U32>(1u, std::min<U32>(nb - 1u, (nb * 3u) / 10u));
            U32 m_slots = std::max<U32>(nk + 4u, U32(std::ceil(double(nk) / loc_a)));

            std::vector<U32> cnt(nb + 1), b_of(nk);
            std::vector<U64> h2s(nk), bh2(nk);
            std::vector<U32> order(nb), tmp_pos;
            std::vector<U64> used;
            bool ok_part = false;
            for (U32 att = 0; att < 32u; ++att) {
                U64 lseed = seed ^ (U64(att) * 0x2545f4914f6cdd1dULL);
                std::fill(cnt.begin(), cnt.end(), 0u);
                for (U32 i = 0; i < nk; ++i) {
                    U64 k = pkeys[k0 + i];
                    U64 h1 = fmix(k ^ lseed);
                    h2s[i] = fmix(k ^ (lseed ^ 0x517cc1b727220a95ULL));
                    U32 b = skewed_bkt(h1, nb, b_dense);
                    b_of[i] = b;
                    ++cnt[b + 1];
                }
                for (U32 b = 0; b < nb; ++b) cnt[b + 1] += cnt[b];
                std::vector<U32> cur = cnt;
                for (U32 i = 0; i < nk; ++i) bh2[cur[b_of[i]]++] = h2s[i];
                U32 max_sz = 0;
                for (U32 b = 0; b < nb; ++b) max_sz = std::max(max_sz, cnt[b + 1] - cnt[b]);
                std::vector<U32> sz_cnt(max_sz + 2, 0), sz_off(max_sz + 2, 0);
                for (U32 b = 0; b < nb; ++b) ++sz_cnt[cnt[b + 1] - cnt[b]];
                U32 acc = 0;
                for (int s = int(max_sz); s >= 0; --s) { sz_off[s] = acc; acc += sz_cnt[s]; }
                for (U32 b = 0; b < nb; ++b) order[sz_off[cnt[b + 1] - cnt[b]]++] = b;

                used.assign((m_slots + 63u) / 64u, 0ULL);
                tmp_pos.reserve(max_sz);
                p_pilots[pid].assign(nb, 0u);
                p_ov[pid].clear();
                bool failed = false;
                for (U32 b : order) {
                    U32 lo = cnt[b], hi = cnt[b + 1];
                    if (hi == lo) continue;
                    bool placed = false;
                    for (U32 p = 0; p < 65536u; ++p) {
                        U64 ph = fmix(U64(p) ^ 0x94d049bb133111ebULL);
                        tmp_pos.clear();
                        bool ok = true;
                        for (U32 j = lo; j < hi; ++j) {
                            U32 pos = U32(fastrange(bh2[j] ^ ph, m_slots));
                            if ((used[pos >> 6] >> (pos & 63u)) & 1ULL) { ok = false; break; }
                            for (U32 prev : tmp_pos) if (prev == pos) { ok = false; break; }
                            if (!ok) break;
                            tmp_pos.push_back(pos);
                        }
                        if (ok) {
                            for (U32 pos : tmp_pos) used[pos >> 6] |= (1ULL << (pos & 63u));
                            if (p < 255u) p_pilots[pid][b] = uint8_t(p);
                            else { p_pilots[pid][b] = 255u; p_ov[pid].push_back({b, p}); }
                            placed = true;
                            break;
                        }
                    }
                    if (!placed) { failed = true; break; }
                }
                if (!failed) {
                    part_sidx[pid] = uint8_t(att);
                    U32 ex = m_slots - nk;
                    p_remap[pid].assign(ex, 0u);
                    std::vector<U32> free_lo; free_lo.reserve(ex);
                    for (U32 pos = 0; pos < nk; ++pos)
                        if (!((used[pos >> 6] >> (pos & 63u)) & 1ULL)) free_lo.push_back(pos);
                    size_t fi = 0;
                    for (U32 pos = nk; pos < m_slots; ++pos)
                        if ((used[pos >> 6] >> (pos & 63u)) & 1ULL) p_remap[pid][pos - nk] = free_lo[fi++];
                    ok_part = true;
                    break;
                }
                m_slots = U32(double(m_slots) * 1.02) + 8u;
            }
            if (!ok_part) {
#ifdef _OPENMP
                #pragma omp atomic write
#endif
                any_fail = true;
            }
        }
        if (any_fail) throw std::runtime_error("PartitionedPTHash partition failed");
        (void)n_threads;

        parts.resize(n_parts + 1);
        U64 b_acc = 0, r_acc = 0;
        for (U32 pid = 0; pid < n_parts; ++pid) {
            parts[pid] = {pcnt[pid], U32(b_acc), U32(r_acc)};
            b_acc += p_pilots[pid].size(); r_acc += p_remap[pid].size();
            if (b_acc > UINT32_MAX || r_acc > UINT32_MAX) throw std::overflow_error("PTHash offset > 2^32-1");
        }
        parts[n_parts] = {pcnt[n_parts], U32(b_acc), U32(r_acc)};
        pilots.resize(b_acc);
        ov_pilots.clear();
        remap.allocate(r_acc, bits_for(std::max<U64>(1, max_nk)));
        for (U32 pid = 0; pid < n_parts; ++pid) {
            U32 bo = parts[pid].bkt_off, ro = parts[pid].rem_off;
            if (!p_pilots[pid].empty()) std::memcpy(pilots.data() + bo, p_pilots[pid].data(), p_pilots[pid].size());
            for (auto& kv : p_ov[pid]) ov_pilots.push_back({bo + kv.first, kv.second});
            for (size_t i = 0; i < p_remap[pid].size(); ++i) remap.set(ro + i, p_remap[pid][i]);
        }
        std::sort(ov_pilots.begin(), ov_pilots.end());
    }

    inline U64 lookup(U64 key) const {
        if (n_keys == 0) return 0;
        U64 h1_0 = fmix(key ^ seed);
        U32 pid = (p_bits == 0) ? 0u : U32(h1_0 >> (64u - p_bits));
        const PartMeta& pm = parts[pid];
        const PartMeta& pm1 = parts[pid + 1];
        U32 nk = pm1.key_off - pm.key_off;
        if (__builtin_expect(nk == 0u, 0)) return 0;
        U32 nb = pm1.bkt_off - pm.bkt_off;
        U32 ex = pm1.rem_off - pm.rem_off;
        U32 m_slots = nk + ex;
        U64 lseed = seed ^ (U64(part_sidx[pid]) * 0x2545f4914f6cdd1dULL);
        U64 h1 = (part_sidx[pid] == 0u) ? h1_0 : fmix(key ^ lseed);
        U64 h2 = fmix(key ^ (lseed ^ 0x517cc1b727220a95ULL));
        U32 b_dense = std::max<U32>(1u, std::min<U32>(nb - 1u, (nb * 3u) / 10u));
        U32 p = get_pilot(pm.bkt_off + skewed_bkt(h1, nb, b_dense));
        U32 pos = U32(fastrange(h2 ^ fmix(U64(p) ^ 0x94d049bb133111ebULL), m_slots));
        U32 local = (pos < nk) ? pos : U32(remap.at(pm.rem_off + pos - nk));
        return U64(pm.key_off) + U64(local);
    }

    void save(std::ofstream& f) const {
        put_val(f, n_keys);
        if (n_keys == 0) return;
        put_val(f, n_parts);
        put_val(f, p_bits);
        put_val(f, seed);
        dump_vec(f, parts);
        dump_vec(f, part_sidx);
        dump_vec(f, pilots);
        dump_vec(f, ov_pilots);
        put_val(f, remap.count);
        remap.save(f);
    }

    void load(std::ifstream& f) {
        clear();
        get_val(f, n_keys);
        if (n_keys == 0) return;
        get_val(f, n_parts);
        get_val(f, p_bits);
        get_val(f, seed);
        if (p_bits > 12u || n_parts != (1u << p_bits)) throw std::runtime_error("corrupt PTHash partition header");
        take_vec(f, parts);
        take_vec(f, part_sidx);
        take_vec(f, pilots);
        take_vec(f, ov_pilots);
        if (parts.size() != size_t(n_parts) + 1 || part_sidx.size() != size_t(n_parts))
            throw std::runtime_error("corrupt PTHash parts/sidx size");
        if (parts.back().key_off != n_keys || parts.back().bkt_off != pilots.size())
            throw std::runtime_error("corrupt PTHash offsets");
        U64 rem_cnt = 0;
        get_val(f, rem_cnt);
        if (rem_cnt != parts.back().rem_off) throw std::runtime_error("corrupt PTHash remap count");
        remap.load(f, size_t(rem_cnt));
    }
};

// ---- Unified LEG (c >= 2 across BOTH L2_L and L2_H: Pool 0 zero-delta, Pool 1 delta) ----
struct UnifiedLEG {
    U32 n_tiles = 0, tid_bits = 1;
    U32 n_zleg = 0, zocc_bits = 1; U64 zocc_mask = 1;
    PackedWords64 zleg_meta, zleg_members;
    std::vector<std::pair<U32, U64>> zleg_occ_ov;

    U32 n_dleg = 0, docc_bits = 1; U64 docc_mask = 1;
    PackedWords64 dleg_meta, dleg_members;
    std::vector<std::pair<U32, U64>> dleg_occ_ov;

    void clear() {
        n_tiles = 0; tid_bits = 1;
        n_zleg = 0; zocc_bits = 1; zocc_mask = 1;
        zleg_meta.clear(); zleg_members.clear(); zleg_occ_ov.clear();
        n_dleg = 0; docc_bits = 1; docc_mask = 1;
        dleg_meta.clear(); dleg_members.clear(); dleg_occ_ov.clear();
    }

    size_t ram_bytes() const {
        return zleg_meta.byte_size() + zleg_members.byte_size() + zleg_occ_ov.size() * 16
             + dleg_meta.byte_size() + dleg_members.byte_size() + dleg_occ_ov.size() * 16;
    }

    inline void get_zmeta(U32 g, U64& s0, U64& s1, U64& occ) const {
        U64 e0 = zleg_meta.at(g), e1 = zleg_meta.at(g + 1);
        s0 = e0 >> zocc_bits; s1 = e1 >> zocc_bits;
        U64 oc = e0 & zocc_mask;
        if (!zleg_occ_ov.empty() && oc == zocc_mask) {
            auto it = std::lower_bound(zleg_occ_ov.begin(), zleg_occ_ov.end(), g,
                                       [](const std::pair<U32, U64>& x, U32 v) { return x.first < v; });
            occ = it->second;
        } else occ = oc;
    }

    inline void get_dmeta(U32 g, U64& s0, U64& s1, U64& occ) const {
        U64 e0 = dleg_meta.at(g), e1 = dleg_meta.at(g + 1);
        s0 = e0 >> docc_bits; s1 = e1 >> docc_bits;
        U64 oc = e0 & docc_mask;
        if (!dleg_occ_ov.empty() && oc == docc_mask) {
            auto it = std::lower_bound(dleg_occ_ov.begin(), dleg_occ_ov.end(), g,
                                       [](const std::pair<U32, U64>& x, U32 v) { return x.first < v; });
            occ = it->second;
        } else occ = oc;
    }

    void save(std::ofstream& f) const {
        put_val(f, n_tiles);
        put_val(f, tid_bits);
        put_val(f, n_zleg);
        if (n_zleg > 0) {
            CladeBitWriter gw;
            for (U32 g = 0; g < n_zleg; ++g) {
                U64 s0, s1, oc; get_zmeta(g, s0, s1, oc);
                gw.put_gamma(s1 - s0 - 2ULL);
            }
            gw.trim_to_exact(2);
            dump_vec(f, gw.words);
            put_val(f, zleg_members.count);
            zleg_members.save(f);
        }
        put_val(f, n_dleg);
        if (n_dleg > 0) {
            CladeBitWriter gw;
            for (U32 g = 0; g < n_dleg; ++g) {
                U64 s0, s1, oc; get_dmeta(g, s0, s1, oc);
                gw.put_gamma(s1 - s0 - 2ULL);
            }
            gw.trim_to_exact(2);
            dump_vec(f, gw.words);
            put_val(f, dleg_members.count);
            dleg_members.save(f);
        }
    }

    template <typename TileOccFn>
    void load(std::ifstream& f, U32 expected_nt, TileOccFn&& tile_occ_fn) {
        clear();
        get_val(f, n_tiles);
        get_val(f, tid_bits);
        if (n_tiles != expected_nt || tid_bits == 0 || tid_bits > 32u)
            throw std::runtime_error("corrupt UnifiedLEG header");
        get_val(f, n_zleg);
        if (n_zleg > 0) {
            std::vector<U64> gw;
            take_vec(f, gw);
            U64 zm_cnt = 0;
            get_val(f, zm_cnt);
            zleg_members.load(f, size_t(zm_cnt));
            if (zleg_members.width != tid_bits) throw std::runtime_error("corrupt zleg_members width");
            SafeBitReader br{gw.data(), gw.size(), 0};
            std::vector<U64> z_starts(size_t(n_zleg) + 1, 0), z_occs(n_zleg, 0);
            U64 acc = 0;
            for (U32 g = 0; g < n_zleg; ++g) {
                z_starts[g] = acc;
                U64 len = br.get_gamma() + 2ULL;
                if (len > zm_cnt - acc) throw std::runtime_error("corrupt zleg length overflow");
                U64 oc = 0;
                for (U64 k = 0; k < len; ++k) {
                    U32 tid = U32(zleg_members.at(size_t(acc + k)));
                    if (tid >= n_tiles) throw std::runtime_error("corrupt zleg member tid");
                    oc += tile_occ_fn(tid);
                }
                z_occs[g] = oc;
                acc += len;
            }
            if (acc != zm_cnt) throw std::runtime_error("corrupt zleg total member count");
            z_starts[n_zleg] = acc;
            U32 st_b = bits_for(std::max<U64>(1, zm_cnt));
            U32 max_ob = (st_b < 63u) ? (64u - st_b) : 1u;
            zocc_bits = choose_opt_occ_bits(z_occs, max_ob);
            zocc_mask = (1ULL << zocc_bits) - 1ULL;
            zleg_occ_ov.clear();
            zleg_meta.allocate(size_t(n_zleg) + 1, st_b + zocc_bits);
            for (U32 g = 0; g < n_zleg; ++g) {
                U64 oc = z_occs[g];
                if (oc >= zocc_mask) {
                    zleg_occ_ov.push_back({g, oc}); oc = zocc_mask;
                }
                zleg_meta.set(g, (z_starts[g] << zocc_bits) | oc);
            }
            zleg_meta.set(n_zleg, z_starts[n_zleg] << zocc_bits);
        }
        get_val(f, n_dleg);
        if (n_dleg > 0) {
            std::vector<U64> gw;
            take_vec(f, gw);
            U64 dm_cnt = 0;
            get_val(f, dm_cnt);
            dleg_members.load(f, size_t(dm_cnt));
            if (dleg_members.width != tid_bits + 9u) throw std::runtime_error("corrupt dleg_members width");
            SafeBitReader br{gw.data(), gw.size(), 0};
            std::vector<U64> d_starts(size_t(n_dleg) + 1, 0), d_occs(n_dleg, 0);
            U64 acc = 0;
            for (U32 g = 0; g < n_dleg; ++g) {
                d_starts[g] = acc;
                U64 len = br.get_gamma() + 2ULL;
                if (len > dm_cnt - acc) throw std::runtime_error("corrupt dleg length overflow");
                U64 oc = 0;
                for (U64 k = 0; k < len; ++k) {
                    U32 tid = U32(dleg_members.at(size_t(acc + k)) >> 9);
                    if (tid >= n_tiles) throw std::runtime_error("corrupt dleg member tid");
                    oc += tile_occ_fn(tid);
                }
                d_occs[g] = oc;
                acc += len;
            }
            if (acc != dm_cnt) throw std::runtime_error("corrupt dleg total member count");
            d_starts[n_dleg] = acc;
            U32 st_b = bits_for(std::max<U64>(1, dm_cnt));
            U32 max_ob = (st_b < 63u) ? (64u - st_b) : 1u;
            docc_bits = choose_opt_occ_bits(d_occs, max_ob);
            docc_mask = (1ULL << docc_bits) - 1ULL;
            dleg_occ_ov.clear();
            dleg_meta.allocate(size_t(n_dleg) + 1, st_b + docc_bits);
            for (U32 g = 0; g < n_dleg; ++g) {
                U64 oc = d_occs[g];
                if (oc >= docc_mask) {
                    dleg_occ_ov.push_back({g, oc}); oc = docc_mask;
                }
                dleg_meta.set(g, (d_starts[g] << docc_bits) | oc);
            }
            dleg_meta.set(n_dleg, d_starts[n_dleg] << docc_bits);
        }
    }
};

// ---- Deduplicated Run-Boundary Cap Table for 100% Exact Centered l < k Queries (19 <= l <= 30) ----
// Every ACGT run of length >= 31 contributes two 30-bp boundary caps (LEFT and RIGHT), whose uncovered
// hit sets are strictly disjoint and independent of run length; runs of length [19, 30] contribute one
// SHORT cap. Deduplicating identical (kind, dna) caps keeps both HLA (28k alleles) and chr19 tiny and fast.
struct RunCapTable {
    static constexpr uint8_t KIND_LEFT = 0;
    static constexpr uint8_t KIND_RIGHT = 1;
    static constexpr uint8_t KIND_SHORT = 2;
    static constexpr U32 BLOOM_BITS = 1u << 18; // 262,144 bits = 32 KiB L1-hot

    struct Cap {
        uint8_t kind = 0; // 0=LEFT (len=30), 1=RIGHT (len=30), 2=SHORT (19<=len<=30)
        uint8_t len = 0;
        U64 dna_bits = 0; // 2-bit packed MSB-aligned in low 2*len bits
        U32 occ_lo = 0;
        U32 occ_hi = 0;
    };
    struct Occ { U32 h; U32 pos; };

    std::vector<Cap> caps;
    std::vector<Occ> occs;
    std::vector<U64> bloom;

    // Build-time staging (cleared on finalize())
    struct RawCap {
        uint8_t kind, len;
        U64 dna_bits;
        U32 h, pos;
        bool operator<(const RawCap& o) const {
            if (kind != o.kind) return kind < o.kind;
            if (len != o.len) return len < o.len;
            if (dna_bits != o.dna_bits) return dna_bits < o.dna_bits;
            if (h != o.h) return h < o.h;
            return pos < o.pos;
        }
    };
    std::vector<RawCap> staging;

    void clear() { caps.clear(); occs.clear(); bloom.clear(); staging.clear(); }

    static inline U64 bhash1(U64 x) { x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; return x ^ (x >> 27); }
    static inline U64 bhash2(U64 x) { x ^= x >> 31; x *= 0x94d049bb133111ebULL; return x ^ (x >> 29); }

    static inline U64 pack_seg(std::string_view sv) {
        U64 v = 0;
        for (char c : sv) {
            int b = base4_safe(c);
            v = (v << 2) | U64(b >= 0 ? b : 0);
        }
        return v;
    }

    void index_cap_bloom(U64 dna_bits, U32 len) {
        if (len < 19u) return;
        const U64 m19 = (1ULL << 38) - 1ULL;
        for (U32 i = 0; i + 19u <= len; ++i) {
            U64 fw = (dna_bits >> (2u * (len - 19u - i))) & m19;
            U64 c19 = std::min(fw, rev64(fw, 19u));
            U32 h1 = U32(bhash1(c19)) & (BLOOM_BITS - 1u);
            U32 h2 = U32(bhash2(c19)) & (BLOOM_BITS - 1u);
            bloom[h1 >> 6] |= (1ULL << (h1 & 63u));
            bloom[h2 >> 6] |= (1ULL << (h2 & 63u));
        }
    }

    inline bool bloom_may_have(U64 k19) const {
        if (bloom.empty()) return false;
        U64 c19 = std::min(k19, rev64(k19, 19u));
        U32 h1 = U32(bhash1(c19)) & (BLOOM_BITS - 1u);
        U32 h2 = U32(bhash2(c19)) & (BLOOM_BITS - 1u);
        return ((bloom[h1 >> 6] >> (h1 & 63u)) & 1ULL) && ((bloom[h2 >> 6] >> (h2 & 63u)) & 1ULL);
    }

    void add_sequence_runs(U32 h, std::string_view s) {
        size_t i = 0, n = s.size();
        while (i < n) {
            while (i < n && base4_safe(s[i]) < 0) ++i;
            size_t j = i;
            while (j < n && base4_safe(s[j]) >= 0) ++j;
            U32 len = U32(j - i);
            if (len >= 19u) {
                if (len < 31u) {
                    staging.push_back({KIND_SHORT, uint8_t(len), pack_seg(s.substr(i, len)), h, U32(i)});
                } else {
                    staging.push_back({KIND_LEFT, 30u, pack_seg(s.substr(i, 30u)), h, U32(i)});
                    staging.push_back({KIND_RIGHT, 30u, pack_seg(s.substr(j - 30u, 30u)), h, U32(j - 30u)});
                }
            }
            i = j;
        }
    }

    void finalize() {
        caps.clear(); occs.clear(); bloom.clear();
        if (staging.empty()) return;
        if (staging.size() > UINT32_MAX) throw std::overflow_error("RunCapTable occ > 2^32-1");
        std::sort(staging.begin(), staging.end());
        occs.reserve(staging.size());
        for (size_t a = 0; a < staging.size(); ) {
            size_t b = a + 1;
            while (b < staging.size() &&
                   staging[b].kind == staging[a].kind &&
                   staging[b].len == staging[a].len &&
                   staging[b].dna_bits == staging[a].dna_bits) ++b;
            U32 lo = U32(occs.size());
            for (size_t q = a; q < b; ++q) occs.push_back({staging[q].h, staging[q].pos});
            caps.push_back({staging[a].kind, staging[a].len, staging[a].dna_bits, lo, U32(occs.size())});
            a = b;
        }
        std::vector<RawCap>().swap(staging);
        bloom.assign(BLOOM_BITS >> 6, 0ULL);
        for (const auto& c : caps) index_cap_bloom(c.dna_bits, c.len);
    }

    size_t byte_size() const {
        return caps.size() * sizeof(Cap) + occs.size() * sizeof(Occ) + bloom.size() * sizeof(U64);
    }

    void save(std::ofstream& f) const {
        U64 nc = caps.size(), no = occs.size();
        put_val(f, nc);
        put_val(f, no);
        if (nc == 0) return;
        CladeBitWriter bw;
        for (const auto& c : caps) {
            bw.put_bits(c.kind, 2u);
            bw.put_bits(c.len, 5u);
            bw.put_bits(c.dna_bits, 2u * U32(c.len));
            bw.put_gamma(U64(c.occ_hi - c.occ_lo - 1u));
            U32 prev_h = 0;
            for (U32 k = c.occ_lo; k < c.occ_hi; ++k) {
                U32 dh = occs[k].h - prev_h;
                prev_h = occs[k].h;
                bw.put_gamma(dh);
                bw.put_gamma(occs[k].pos);
            }
        }
        bw.trim_to_exact(2);
        dump_vec(f, bw.words);
    }

    void load(std::ifstream& f, U32 max_runs) {
        clear();
        U64 nc = 0, no = 0;
        get_val(f, nc);
        get_val(f, no);
        if (nc == 0) {
            if (no != 0) throw std::runtime_error("corrupt RunCapTable non-zero occs for zero caps");
            return;
        }
        std::vector<U64> words;
        take_vec(f, words);
        if (nc > words.size() * 64ULL || no > words.size() * 64ULL)
            throw std::runtime_error("corrupt RunCapTable counts");
        caps.resize(size_t(nc));
        occs.reserve(size_t(no));
        SafeBitReader br{words.data(), words.size(), 0};
        for (size_t i = 0; i < size_t(nc); ++i) {
            U32 kind = U32(br.get_bits(2u));
            U32 len = U32(br.get_bits(5u));
            if (kind > KIND_SHORT || len < 19u || len > 30u)
                throw std::runtime_error("corrupt RunCapTable kind/len");
            U64 dbits = br.get_bits(2u * len);
            U64 cnt = br.get_gamma() + 1ULL;
            if (cnt > no - occs.size()) throw std::runtime_error("corrupt RunCapTable occ count overflow");
            U32 lo = U32(occs.size());
            U64 h_acc = 0;
            for (U64 k = 0; k < cnt; ++k) {
                h_acc += br.get_gamma();
                U64 pos = br.get_gamma();
                if (h_acc >= max_runs || pos >= (1ULL << 31))
                    throw std::runtime_error("corrupt RunCapTable occ bounds");
                occs.push_back({U32(h_acc), U32(pos)});
            }
            caps[i] = {uint8_t(kind), uint8_t(len), dbits, lo, U32(occs.size())};
        }
        if (occs.size() != size_t(no)) throw std::runtime_error("corrupt RunCapTable occ total mismatch");
        bloom.assign(BLOOM_BITS >> 6, 0ULL);
        for (const auto& c : caps) index_cap_bloom(c.dna_bits, c.len);
    }

    template <bool Emit>
    U64 scan_uncovered(std::string_view P, U64 fwd_Q, U32 Lp, U32 Rp, FastRawBuf<Hit>* out) const {
        if (caps.empty()) return 0ULL;
        const U32 l = U32(P.size());
        const U64 m19 = (1ULL << 38) - 1ULL;
        U64 pfx19 = (fwd_Q >> (2u * (l - 19u))) & m19;
        U64 sfx19 = fwd_Q & m19;
        if (!bloom_may_have(pfx19) && !bloom_may_have(sfx19)) return 0ULL;
        const U64 rc_Q = rev64(fwd_Q, l);
        const U64 lmask = (l == 32u) ? ~U64(0) : ((1ULL << (2u * l)) - 1ULL);
        U64 tot = 0;
        for (const auto& c : caps) {
            if (c.len < l) continue;
            const U32 n_pos = U32(c.len) - l + 1u;
            const U64 n_occ = U64(c.occ_hi - c.occ_lo);
            auto emit_at = [&](U32 i, U32 st) {
                tot += n_occ;
                if constexpr (Emit) {
                    Hit* dst = out->reserve_append(size_t(n_occ));
                    for (U32 k = c.occ_lo; k < c.occ_hi; ++k) {
                        *dst++ = Hit{occs[k].h, occs[k].pos + i, st};
                    }
                }
            };
            for (U32 i = 0; i < n_pos; ++i) {
                U64 sub = (c.dna_bits >> (2u * (U32(c.len) - l - i))) & lmask;
                if (sub == fwd_Q) {
                    bool uncov = (c.kind == KIND_SHORT)
                              || (c.kind == KIND_LEFT && i < Lp)
                              || (c.kind == KIND_RIGHT && i + l + Rp > 30u);
                    if (uncov) emit_at(i, 0u);
                }
                if (sub == rc_Q) {
                    bool uncov = (c.kind == KIND_SHORT)
                              || (c.kind == KIND_LEFT && i < Rp)
                              || (c.kind == KIND_RIGHT && i + l + Lp > 30u);
                    if (uncov) emit_at(i, 1u);
                }
            }
        }
        return tot;
    }
};

// ---- Native Wave-1 L2 Directory (Real Compressed Disk Serialization + Fast SIMD/PTHash Query) ----
struct Wave1Directory {
    // Shared Unified LEG (c >= 2 across L2_L and L2_H)
    UnifiedLEG leg;

    // L2_L: HashFP8Light
    U32 m_bits = 38, p_bits = 1, bkt_shift = 37, fp_shift = 29;
    U64 mask_m = (1ULL << 38) - 1ULL;
    PackedWords64 offsets;       // (start << 1) | has_heavy_anchor_in_bucket
    std::vector<uint8_t> flat_fps;
    PackedWords64 light_slots;

    // L2_H: M1b-LocalShard
    U32 klen = 31, win = 13, pos_bits = 8, pos_shift = 9;
    U64 pos_mask = 255;
    std::vector<U64> hv_ancs;
    std::vector<U32> hv_anc_off; // derived RAM prefix dir
    U32 hv_anc_shift = 38;
    struct AncSpan { U32 a_lo, h_lo; };
    std::vector<AncSpan> anc_spans;
    PackedWords64 anc_slots;

    PartitionedPTHash phf[4];
    std::vector<uint8_t> val4;
    std::vector<uint8_t> val8;
    std::vector<uint16_t> val16;
    PackedWords64 val_wide;

    U32 heg_occ_bits = 1; U64 heg_occ_mask = 1;
    U32 heg_rel_bits = 1;
    std::vector<U64> heg_super_boff;
    PackedWords64 heg_meta;
    std::vector<std::pair<U32, U64>> heg_occ_ov;
    std::vector<U64> heg_stream;
    size_t n_hegs = 0;
    size_t n_heavy_keys = 0;

    void clear() {
        leg.clear();
        offsets.clear(); flat_fps.clear(); light_slots.clear();
        hv_ancs.clear(); hv_anc_off.clear(); anc_spans.clear(); anc_slots.clear();
        for (int i = 0; i < 4; ++i) phf[i].clear();
        val4.clear(); val8.clear(); val16.clear(); val_wide.clear();
        heg_super_boff.clear(); heg_meta.clear(); heg_occ_ov.clear(); heg_stream.clear();
        n_hegs = 0; n_heavy_keys = 0;
    }

    // Bijection on [0, 2^m_bits); matches perm38 exactly when m_bits == 38!
    inline U64 perm_anc(U64 x) const {
        const U32 half = m_bits >> 1;
        x = ((x ^ (x >> half)) * 0x2545F4914F6CDD1DULL) & mask_m;
        x = ((x ^ (x >> half)) * 0x9E3779B97F4A7C15ULL) & mask_m;
        return (x ^ (x >> half)) & mask_m;
    }

    size_t l2l_ram_bytes() const { return offsets.byte_size() + flat_fps.size() + light_slots.byte_size(); }
    size_t l2h_ram_bytes() const {
        size_t phf_b = phf[0].byte_size() + phf[1].byte_size() + phf[2].byte_size() + phf[3].byte_size();
        size_t val_b = val4.size() + val8.size() + val16.size() * 2 + val_wide.byte_size();
        return hv_ancs.size() * 8 + hv_anc_off.size() * 4 + anc_spans.size() * 8 + anc_slots.byte_size()
             + phf_b + val_b + heg_super_boff.size() * 8 + heg_meta.byte_size()
             + heg_occ_ov.size() * 16 + heg_stream.size() * 8;
    }
    size_t leg_ram_bytes() const { return leg.ram_bytes(); }

    void rebuild_hv_anc_off() {
        U32 dir_bits = 0;
        while (dir_bits < 22u && dir_bits < m_bits && (1ULL << dir_bits) * 4ULL < hv_ancs.size()) ++dir_bits;
        hv_anc_shift = m_bits - dir_bits;
        hv_anc_off.assign((1ULL << dir_bits) + 1ULL, 0u);
        for (U64 a : hv_ancs) ++hv_anc_off[size_t(a >> hv_anc_shift) + 1];
        for (size_t i = 1; i < hv_anc_off.size(); ++i) hv_anc_off[i] += hv_anc_off[i - 1];
    }

    inline size_t find_hv_anc(U64 anc) const {
        if (hv_ancs.empty()) return SIZE_MAX;
        size_t b = size_t(anc >> hv_anc_shift);
        U32 lo = hv_anc_off[b], hi = hv_anc_off[b + 1];
        if (hi - lo <= 16u) {
            for (U32 i = lo; i < hi; ++i) {
                U64 v = hv_ancs[i];
                if (v == anc) return i;
                if (v > anc) return SIZE_MAX;
            }
            return SIZE_MAX;
        }
        auto it = std::lower_bound(hv_ancs.begin() + lo, hv_ancs.begin() + hi, anc);
        if (it == hv_ancs.begin() + hi || *it != anc) return SIZE_MAX;
        return size_t(it - hv_ancs.begin());
    }

    inline U32 lookup_shard_val(U32 sh, U64 cq) const {
        U64 pos = phf[sh].lookup(cq);
        if (sh == 0u) return (val4[size_t(pos >> 1)] >> ((pos & 1ULL) << 2)) & 0xFu;
        if (sh == 1u) return val8[size_t(pos)];
        if (sh == 2u) return val16[size_t(pos)];
        return U32(val_wide.at(size_t(pos)));
    }

    inline void get_heg_meta(U32 hid, U64& b0, U64& b1, U64& occ) const {
        U64 sb = heg_super_boff[hid >> 5];
        U64 e0 = heg_meta.at(hid);
        b0 = sb + (e0 >> heg_occ_bits);
        U32 h1 = hid + 1u;
        if ((h1 & 31u) == 0u) b1 = heg_super_boff[h1 >> 5];
        else b1 = sb + (heg_meta.at(h1) >> heg_occ_bits);
        U64 oc = e0 & heg_occ_mask;
        if (!heg_occ_ov.empty() && oc == heg_occ_mask) {
            auto it = std::lower_bound(heg_occ_ov.begin(), heg_occ_ov.end(), hid,
                                       [](const std::pair<U32, U64>& x, U32 v) { return x.first < v; });
            occ = it->second;
        } else occ = oc;
    }

    inline bool find_fp_range(U64 lo, U64 end, uint8_t target, U64& out_lo, U64& out_hi) const {
        const uint8_t* ptr = flat_fps.data();
        U64 i = lo;
#if defined(__SSE2__)
        const __m128i vt = _mm_set1_epi8(char(target));
        while (i + 16 <= end) {
            __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ptr + i));
            int m = _mm_movemask_epi8(_mm_cmpeq_epi8(v, vt));
            if (m != 0) {
                U32 first = U32(__builtin_ctz(U32(m)));
                out_lo = i + first;
                U64 j = out_lo + 1;
                while (j < end && ptr[j] == target) ++j;
                out_hi = j;
                return true;
            }
            if (ptr[i + 15] > target) return false;
            i += 16;
        }
#endif
        while (i < end && ptr[i] < target) ++i;
        if (i >= end || ptr[i] != target) return false;
        out_lo = i;
        U64 j = i + 1;
        while (j < end && ptr[j] == target) ++j;
        out_hi = j;
        return true;
    }

    // ---- Real Compressed Disk Serialization (ZERO modeled disk — exact Rice/Gamma/Packed streams!) ----
    void save(std::ofstream& f) const {
        put_val(f, klen);
        put_val(f, win);
        put_val(f, pos_bits);
        put_val(f, m_bits);
        put_val(f, p_bits);
        put_val(f, bkt_shift);
        put_val(f, fp_shift);
        put_val(f, U64(n_heavy_keys));

        // 1. Unified LEG (gamma group lengths + packed members; meta/occ reconstructed on load!)
        leg.save(f);

        // 2. L2_L (Golomb-Rice bucket counts + Rice sorted FP gaps + packed light_slots; has_hv reconstructed from hv_ancs!)
        const size_t nb = (offsets.count > 0) ? size_t(offsets.count - 1) : 0;
        const U64 nl = light_slots.count;
        put_val(f, U64(nb));
        put_val(f, nl);
        if (nb > 0) {
            U32 rb_off = (nl > nb) ? bits_for(std::max<U64>(1, nl / nb)) : 1u;
            put_val(f, rb_off);
            U64 omask = (1ULL << rb_off) - 1ULL;
            CladeBitWriter cw;
            U64 n_uniq = 0, sum_gap = 0;
            for (size_t b = 0; b < nb; ++b) {
                U64 lo = offsets.at(b) >> 1, hi = offsets.at(b + 1) >> 1;
                U64 c = hi - lo;
                cw.put_gamma(c >> rb_off);
                if (rb_off > 0) cw.put_bits(c & omask, rb_off);
                int prev = -1;
                for (U64 i = lo; i < hi; ++i) {
                    int v = flat_fps[size_t(i)];
                    if (prev >= 0 && v == prev) continue;
                    ++n_uniq; sum_gap += U64(prev < 0 ? v : (v - prev - 1)); prev = v;
                }
            }
            cw.trim_to_exact(2);
            dump_vec(f, cw.words);

            if (nl > 0) {
                U32 rb_fp = (n_uniq > 0) ? std::min<U32>(7u, bits_for(std::max<U64>(1, sum_gap / n_uniq))) : 1u;
                put_val(f, rb_fp);
                U64 fmask = (1ULL << rb_fp) - 1ULL;
                CladeBitWriter fw;
                for (size_t b = 0; b < nb; ++b) {
                    U64 lo = offsets.at(b) >> 1, hi = offsets.at(b + 1) >> 1;
                    int prev = -1;
                    for (U64 i = lo; i < hi; ++i) {
                        int v = flat_fps[size_t(i)];
                        if (prev >= 0 && v == prev) { fw.put_bits(0u, 1u); continue; }
                        U64 g = U64(prev < 0 ? v : (v - prev - 1));
                        prev = v;
                        fw.put_bits(1u, 1u);
                        fw.put_gamma(g >> rb_fp);
                        if (rb_fp > 0) fw.put_bits(g & fmask, rb_fp);
                    }
                }
                fw.trim_to_exact(2);
                dump_vec(f, fw.words);
                light_slots.save(f);
            }
        }

        // 3. L2_H (delta-Rice hv_ancs, gamma (S_ai, H_ai), anc_slots, phf[0..3], val*, heg_rel without occ, heg_stream)
        const U64 nhv = hv_ancs.size();
        put_val(f, nhv);
        if (nhv > 0) {
            U32 log_h = U32(std::max(0.0, std::floor(std::log2(std::max(1.0, double(nhv))))));
            U32 rb_a = (m_bits > log_h + 1u) ? (m_bits - log_h - 1u) : 0u;
            put_val(f, rb_a);
            U64 amask = (rb_a == 64u) ? ~U64(0) : ((1ULL << rb_a) - 1ULL);
            CladeBitWriter aw;
            U64 prev = 0;
            for (U64 a : hv_ancs) {
                U64 gap = a - prev; prev = a;
                aw.put_gamma(gap >> rb_a);
                if (rb_a > 0) aw.put_bits(gap & amask, rb_a);
            }
            aw.trim_to_exact(2);
            dump_vec(f, aw.words);

            CladeBitWriter sw;
            for (size_t ai = 0; ai < size_t(nhv); ++ai) {
                sw.put_gamma(anc_spans[ai + 1].a_lo - anc_spans[ai].a_lo);
                sw.put_gamma(anc_spans[ai + 1].h_lo - anc_spans[ai].h_lo);
            }
            sw.trim_to_exact(2);
            dump_vec(f, sw.words);

            put_val(f, anc_slots.count);
            anc_slots.save(f);

            for (int sh = 0; sh < 4; ++sh) phf[sh].save(f);
            dump_vec(f, val4);
            dump_vec(f, val8);
            dump_vec(f, val16);
            put_val(f, val_wide.count);
            if (val_wide.count > 0) val_wide.save(f);

            put_val(f, U64(n_hegs));
            if (n_hegs > 0) {
                put_val(f, heg_rel_bits);
                dump_vec(f, heg_super_boff);
                PackedWords64 hrel;
                hrel.allocate(n_hegs + 1, heg_rel_bits);
                for (size_t h = 0; h <= n_hegs; ++h) hrel.set(h, heg_meta.at(h) >> heg_occ_bits);
                hrel.save(f);
                dump_vec(f, heg_stream);
            }
        }
    }

    template <typename TileOccFn>
    void load(std::ifstream& f, U32 expected_nt, TileOccFn&& tile_occ_fn) {
        clear();
        get_val(f, klen);
        get_val(f, win);
        get_val(f, pos_bits);
        get_val(f, m_bits);
        get_val(f, p_bits);
        get_val(f, bkt_shift);
        get_val(f, fp_shift);
        U64 nhk = 0;
        get_val(f, nhk);
        n_heavy_keys = size_t(nhk);

        if (m_bits == 0 || m_bits > 56u || pos_bits == 0 || pos_bits > 10u || p_bits > 26u || p_bits > m_bits)
            throw std::runtime_error("corrupt Wave1Directory header");
        pos_shift = pos_bits + 1u;
        pos_mask = (1ULL << pos_bits) - 1ULL;
        mask_m = (1ULL << m_bits) - 1ULL;
        if (bkt_shift != m_bits - p_bits) throw std::runtime_error("corrupt Wave1Directory bkt_shift");

        // 1. Unified LEG
        leg.load(f, expected_nt, tile_occ_fn);

        // 2. L2_L
        U64 nb = 0, nl = 0;
        get_val(f, nb);
        get_val(f, nl);
        if (nb > 0 && nb != (1ULL << p_bits)) throw std::runtime_error("corrupt Wave1Directory nb");
        std::vector<U64> boff;
        if (nb > 0) {
            U32 rb_off = 0;
            get_val(f, rb_off);
            if (rb_off > 32u) throw std::runtime_error("corrupt L2_L rb_off");
            std::vector<U64> cw;
            take_vec(f, cw);
            SafeBitReader br{cw.data(), cw.size(), 0};
            boff.assign(size_t(nb) + 1, 0ULL);
            U64 acc = 0;
            for (size_t b = 0; b < size_t(nb); ++b) {
                boff[b] = acc;
                U64 q = br.get_gamma();
                U64 rem = rb_off ? br.get_bits(rb_off) : 0ULL;
                U64 c = (q << rb_off) | rem;
                if (c > nl - acc) throw std::runtime_error("corrupt L2_L bucket count sum > nl");
                acc += c;
            }
            if (acc != nl) throw std::runtime_error("corrupt L2_L bucket count sum != nl");
            boff[size_t(nb)] = nl;

            if (nl > 0) {
                U32 rb_fp = 0;
                get_val(f, rb_fp);
                if (rb_fp > 8u) throw std::runtime_error("corrupt L2_L rb_fp");
                std::vector<U64> fw;
                take_vec(f, fw);
                SafeBitReader fbr{fw.data(), fw.size(), 0};
                flat_fps.resize(size_t(nl));
                for (size_t b = 0; b < size_t(nb); ++b) {
                    U64 lo = boff[b], hi = boff[b + 1];
                    int prev = -1;
                    for (U64 i = lo; i < hi; ++i) {
                        if (fbr.get_bits(1u) == 0ULL) {
                            if (prev < 0) throw std::runtime_error("corrupt L2_L fp repeat at bucket start");
                            flat_fps[size_t(i)] = uint8_t(prev);
                        } else {
                            U64 q = fbr.get_gamma();
                            U64 rem = rb_fp ? fbr.get_bits(rb_fp) : 0ULL;
                            U64 g = (q << rb_fp) | rem;
                            int v = (prev < 0) ? int(g) : (prev + 1 + int(g));
                            if (v < 0 || v > 255) throw std::runtime_error("corrupt L2_L fp value > 255");
                            flat_fps[size_t(i)] = uint8_t(v);
                            prev = v;
                        }
                    }
                }
                light_slots.load(f, size_t(nl));
            }
        }

        // 3. L2_H
        U64 nhv = 0;
        get_val(f, nhv);
        if (nhv > 0) {
            U32 rb_a = 0;
            get_val(f, rb_a);
            if (rb_a > 56u) throw std::runtime_error("corrupt L2_H rb_a");
            std::vector<U64> aw;
            take_vec(f, aw);
            SafeBitReader abr{aw.data(), aw.size(), 0};
            hv_ancs.resize(size_t(nhv));
            U64 prev = 0;
            for (size_t i = 0; i < size_t(nhv); ++i) {
                U64 q = abr.get_gamma();
                U64 rem = rb_a ? abr.get_bits(rb_a) : 0ULL;
                U64 gap = (q << rb_a) | rem;
                prev += gap;
                if (prev > mask_m) throw std::runtime_error("corrupt hv_anc out of range");
                hv_ancs[i] = prev;
            }
            rebuild_hv_anc_off();

            std::vector<U64> sw;
            take_vec(f, sw);
            SafeBitReader sbr{sw.data(), sw.size(), 0};
            anc_spans.resize(size_t(nhv) + 1);
            U64 a_acc = 0, h_acc = 0;
            for (size_t ai = 0; ai < size_t(nhv); ++ai) {
                anc_spans[ai] = {U32(a_acc), U32(h_acc)};
                a_acc += sbr.get_gamma(); h_acc += sbr.get_gamma();
                if (a_acc > UINT32_MAX || h_acc > UINT32_MAX) throw std::runtime_error("corrupt anc_spans > 2^32-1");
            }
            anc_spans[size_t(nhv)] = {U32(a_acc), U32(h_acc)};

            U64 as_cnt = 0;
            get_val(f, as_cnt);
            if (as_cnt != a_acc) throw std::runtime_error("corrupt anc_slots count");
            anc_slots.load(f, size_t(as_cnt));

            for (int sh = 0; sh < 4; ++sh) phf[sh].load(f);
            take_vec(f, val4);
            take_vec(f, val8);
            take_vec(f, val16);
            U64 vw_cnt = 0;
            get_val(f, vw_cnt);
            if (vw_cnt > 0) val_wide.load(f, size_t(vw_cnt));
            if (val4.size() != size_t((phf[0].n_keys + 1ULL) / 2ULL) ||
                val8.size() != size_t(phf[1].n_keys) ||
                val16.size() != size_t(phf[2].n_keys) ||
                vw_cnt != phf[3].n_keys) {
                throw std::runtime_error("corrupt PTHash shard value array size");
            }

            U64 nhg = 0;
            get_val(f, nhg);
            n_hegs = size_t(nhg);
            if (n_hegs != h_acc) throw std::runtime_error("corrupt n_hegs mismatch");
            if (n_hegs > 0) {
                get_val(f, heg_rel_bits);
                if (heg_rel_bits == 0 || heg_rel_bits > 62u) throw std::runtime_error("corrupt heg_rel_bits");
                take_vec(f, heg_super_boff);
                if (heg_super_boff.size() != (n_hegs + 31) / 32 + 1)
                    throw std::runtime_error("corrupt heg_super_boff size");
                PackedWords64 hrel;
                hrel.load(f, n_hegs + 1);
                if (hrel.width != heg_rel_bits) throw std::runtime_error("corrupt hrel width");
                take_vec(f, heg_stream);

                // Reconstruct heg_occ from anc_slots + leg without storing occ on disk!
                auto slot_occ = [&](U64 slot) -> U64 {
                    U32 id = U32(slot >> pos_shift);
                    if (id < leg.n_tiles) return tile_occ_fn(id);
                    U32 g = id - leg.n_tiles;
                    U64 s0, s1, oc;
                    if (g < leg.n_zleg) leg.get_zmeta(g, s0, s1, oc);
                    else if (g - leg.n_zleg < leg.n_dleg) leg.get_dmeta(g - leg.n_zleg, s0, s1, oc);
                    else throw std::runtime_error("corrupt anc_slot leg id");
                    return oc;
                };
                std::vector<U64> hoccs(n_hegs, 0);
                const U64 max_hbits = heg_stream.size() * 64ULL;
                for (size_t ai = 0; ai < size_t(nhv); ++ai) {
                    U32 alo = anc_spans[ai].a_lo, S = anc_spans[ai + 1].a_lo - alo;
                    U32 h0 = anc_spans[ai].h_lo, h1 = anc_spans[ai + 1].h_lo;
                    U32 w_loc = bits_for(std::max<U32>(1, S - 1u));
                    for (U32 hid = h0; hid < h1; ++hid) {
                        U64 sb = heg_super_boff[hid >> 5];
                        U64 b0 = sb + hrel.at(hid);
                        U32 hn = hid + 1u;
                        U64 b1 = ((hn & 31u) == 0u) ? heg_super_boff[hn >> 5] : (sb + hrel.at(hn));
                        if (b0 >= b1 || b1 > max_hbits) throw std::runtime_error("corrupt heg bit offsets");
                        U32 is_bm = U32(get_bits_u64(heg_stream.data(), b0, 1u));
                        U64 pos = b0 + 1u;
                        U64 oc = 0;
                        if (is_bm) {
                            if (pos + S > b1) throw std::runtime_error("corrupt heg bitmap length");
                            for (U32 s = 0; s < S; s += 64u) {
                                U64 w = get_bits_u64(heg_stream.data(), pos + s, std::min<U32>(64u, S - s));
                                while (w) {
                                    U32 loc = s + U32(std::countr_zero(w)); w &= (w - 1ULL);
                                    oc += slot_occ(anc_slots.at(size_t(alo) + size_t(loc)));
                                }
                            }
                        } else {
                            U32 deg = U32((b1 - pos) / w_loc);
                            for (U32 j = 0; j < deg; ++j) {
                                U32 loc = U32(get_bits_u64(heg_stream.data(), pos + U64(j) * w_loc, w_loc));
                                if (loc >= S) throw std::runtime_error("corrupt heg loc >= S");
                                oc += slot_occ(anc_slots.at(size_t(alo) + size_t(loc)));
                            }
                        }
                        hoccs[hid] = oc;
                    }
                }
                U32 max_ob = (heg_rel_bits < 63u) ? (64u - heg_rel_bits) : 1u;
                heg_occ_bits = choose_opt_occ_bits(hoccs, max_ob);
                heg_occ_mask = (1ULL << heg_occ_bits) - 1ULL;
                heg_occ_ov.clear();
                heg_meta.allocate(n_hegs + 1, heg_rel_bits + heg_occ_bits);
                for (size_t h = 0; h < n_hegs; ++h) {
                    U64 rel = hrel.at(h);
                    U64 oc = hoccs[h];
                    if (oc >= heg_occ_mask) {
                        heg_occ_ov.push_back({U32(h), oc}); oc = heg_occ_mask;
                    }
                    heg_meta.set(h, (rel << heg_occ_bits) | oc);
                }
                heg_meta.set(n_hegs, hrel.at(n_hegs) << heg_occ_bits);
            }
        }

        // Reconstruct offsets with exact has_hv_b discriminator bit from hv_ancs!
        if (nb > 0) {
            std::vector<uint8_t> has_hv_b(size_t(nb), 0u);
            for (U64 a : hv_ancs) has_hv_b[size_t(perm_anc(a) >> bkt_shift)] = 1u;
            offsets.allocate(size_t(nb) + 1, bits_for(std::max<U64>(1, nl)) + 1u);
            for (size_t b = 0; b < size_t(nb); ++b) offsets.set(b, (boff[b] << 1) | U64(has_hv_b[b]));
            offsets.set(size_t(nb), boff[size_t(nb)] << 1);
        }
    }
};

} // namespace compactile
