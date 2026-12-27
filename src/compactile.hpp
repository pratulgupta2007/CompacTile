#pragma once
// CompacTile — Standalone Zero-Dependency Exact Positional k-mer & Variable-Length (l >= k_min) Pangenome Index
// Architecture:
//   - Layer 1 (LP-SLT): Non-strict local-minimum canonical syncmer tiling (eliminates periodic tandem deserts, exact local edit stability)
//   - Layer 2 (Mod-Min + CSG): Bit-tight canonical m-mer / t=6 mod-minimizer directory with Canonical Super-k-mer Equivalence Groups (CSG, c>=4)
//     and derived gk_offsets heavy prefix directory
//   - Layer 3 (RIL + Clade-RLE + Mode 2): Proportional-gain single-copy + bounded multi-copy RIL landmarks (C_max=4), projected MAF local ordering,
//     multi-anchor clade-run compression, and Mode 2 periodic delta-RLE for high-copy satellite tandem arrays

#include "bit_io.hpp"
#include "compactile_l2.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <iostream>
#ifndef _WIN32
#include <cstdio>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace compactile {
#ifdef COMPACTILE_CUT_HOOK
// Ablation hook (src/unitig_ablate.cpp): if set, replaces LP-SLT cut placement; everything else is unchanged.
inline void (*g_cut_hook)(const uint8_t*, uint32_t, uint32_t, std::vector<uint32_t>&, std::vector<uint32_t>&) = nullptr;
#endif

enum class OrderMode : uint8_t {
    LOCAL_TREE = 0,       // default: unlimited-depth local iterative MAF tree within each (rc, ogap) group
    GLOBAL_RECURSIVE = 1, // ablation: unlimited-depth global iterative MAF tree: (rc, global_rank[h])
    INPUT = 2,            // ablation: input haplotype order within orientation: (rc, h)
    OGAP_ONLY = 3,        // ablation: (rc, ogap, h) without MAF tree splitting
    OGAP_GLOBAL = 4       // ablation: (rc, ogap, global_rank[h]) grouped global order
};

struct Config {
    U32 k_min = 31;            // odd in [11, 31]; supports exact queries of ANY length l >= k_min (odd or even)
    U32 window = 13;           // minimizer window w = k_min - m + 1
    U32 slt_r = 23;            // SLT syncmer half-window (23 human, 15 compact HLA, 11 microbial)
    U32 heavy_thresh = 128;    // tau
    U32 W_anc = 4096;          // even landmark spacing >= 2
    double prop_alpha = 0.25;  // proportional marginal gain -> |anc_tab| <= (2/alpha) N ceil(L/W_anc)
    U32 force_pass_bits = 0;   // 0 = auto; >0 forces 2^force_pass_bits Layer-2 radix passes
    U32 num_threads = 0;       // 0 = auto (all OpenMP threads if enabled, else 1); >=1 = explicit thread count
    OrderMode order_mode = OrderMode::LOCAL_TREE;
};

struct LayerBreakdown {
    size_t l1_bytes = 0;        // dna + fused_tm + occ_overflow + record_names
    size_t l2_light_bytes = 0;  // offsets + flat_fps + light_slots
    size_t l2_heavy_bytes = 0;  // hv_ancs + hv_anc_off + anc_spans + anc_slots + phf + vals + heg
    size_t l2_leg_bytes = 0;    // unified zleg + dleg pools
    size_t l3_anc_bytes = 0;    // anc_starts + anc_tab + anc_tile_start + tile_to_anc_bkt
    size_t l3_stream_bytes = 0; // stream_super_off + bit_off_ovf + stream
    size_t runcap_bytes = 0;    // RunCapTable + 32 KiB L1-hot Bloom prefilter
    size_t total_bytes() const {
        return l1_bytes + l2_light_bytes + l2_heavy_bytes + l2_leg_bytes
             + l3_anc_bytes + l3_stream_bytes + runcap_bytes;
    }
};

struct Layer3Audit {
    U64 total_slices = 0;
    U64 mode0_slices = 0;
    U64 mode1_slices = 0;
    U64 mode2_slices = 0;
    U64 total_occ = 0;
    U64 mode0_occ = 0;
    U64 mode1_run_occ = 0;
    U64 mode1_fb_occ = 0;
    U64 mode2_occ = 0;
    U64 total_runs = 0;
    U64 mode0_bits = 0;
    U64 mode1_bits = 0;
    U64 mode2_bits = 0;
};

struct VarLenStats {
    U64 queries = 0;
    U64 single_tile_only = 0;
    U64 boundary_streamed = 0;
    U64 zero_early_exits = 0;
};

struct PairHit {
    U32 h;
    U32 pos1;
    U32 pos2;
    U32 st1; // strand of P1 (0=fwd, 1=rc)
};

struct VerifiedTileHit {
    U32 id;
    U32 st;
    int64_t s0;
    U32 p_ov_lo;
    U32 p_ov_hi;
    bool full;
};

struct VarLenScratch {
    std::vector<U64> fwd_w;
    std::vector<U64> rc_w;
    std::vector<U32> probes;
    std::vector<U64> probe_occ;
    std::vector<size_t> req_order;
    std::vector<std::vector<VerifiedTileHit>> probe_hits;
    // Single-build epoch-stamped candidate hash table
    struct EpochHT { U64 key; U32 stamp; };
    std::vector<EpochHT> cand_ht;
    std::vector<U64> cur_cands[2];
    std::vector<U64> hap_bits, next_hap_bits; // V5A haplotype bitmask filter (for l >= 256)
    // Reusable scratch for short-l candidate anchors (19 <= l < k_min)
    struct ShortCand {
        U64 anc;
        uint8_t phase;
        uint8_t q_mdir;
        uint8_t pat_is_rc;
        bool operator<(const ShortCand& o) const {
            if (anc != o.anc) return anc < o.anc;
            if (phase != o.phase) return phase < o.phase;
            if (q_mdir != o.q_mdir) return q_mdir < o.q_mdir;
            return pat_is_rc < o.pat_is_rc;
        }
        bool operator==(const ShortCand& o) const {
            return anc == o.anc && phase == o.phase && q_mdir == o.q_mdir && pat_is_rc == o.pat_is_rc;
        }
    };
    std::vector<ShortCand> short_cands;
    // Reusable scratch for pair queries (zero per-call heap allocs!)
    FastRawBuf<Hit> pair_b1, pair_b2;
    std::vector<U64> pair_v1, pair_v2;
};

// 12-byte cache-compact slot for O(1) stamp-indexed vote_top1() (biased U32 diag matches pack_vote_key domain!)
struct DirectVoteScratch {
    struct Slot {
        U32 diag = 0;  // biased by DIAG_BIAS = 2^30 (exact bijection for d in [-2^30, 3*2^30))
        U32 sc_st = 0; // top 2 bits: 0=fwd, 1=rc, 2=multi-diagonal overflow; low 30 bits: score
        U32 stmp = 0;
    };
    static constexpr int64_t DIAG_BIAS = (1LL << 30);
    static constexpr U32 ST_SHIFT = 30u;
    static constexpr U32 SC_MASK = (1u << 30u) - 1u;
    std::vector<Slot> tab;
    std::vector<U32> touched;
    std::vector<std::pair<U64, U32>> ovf;
    std::vector<TileHit> th;
    U32 cur_stmp = 0;
};

struct LightSlot {
    static inline U64 pack(U32 id, U32 pos, U32 bit) {
        return (U64(id) << 11) | (U64(pos) << 1) | U64(bit & 1u);
    }
    static inline U32 bit(U64 s) { return U32(s & 1ULL); }
    static inline U32 pos(U64 s) { return U32((s >> 1) & 1023ULL); }
    static inline U32 id(U64 s) { return U32((s >> 11) & 0xFFFFFFFFULL); }
};

class CompacTile {
public:
    static constexpr U32 SLT_S = 16;
    static constexpr U32 SLT_M = 244; // locks max_mpos = 244 + 13 - 2 = 255 -> light_pos_bits = 8!
    static constexpr U32 TLV_MAGIC = 0x33565443u; // "CTV3" (v3 native Wave-1/Wave-2/TUC/Fused-TMB + 64-bit checksum)

    Config cfg;

    // Sequence metadata & zero-byte short-l run-boundary caps
    std::vector<std::string> record_names;
    RunCapTable run_caps;

    // Layer 1: Distinct tiles (2-bit MSB-first DNA + Fused-TMB)
    U32 n_runs = 0;
    U32 n_tiles = 0;
    U64 total_bases = 0;
    U32 tile_occ_bits = 1;
    U64 tile_occ_mask = 1;
    std::vector<U64> dna;
    static constexpr U32 FUSED_BSH = 7u; // 128 tiles per superblock
    U32 fused_bb_shift = 20u;
    U32 fused_occ_bits = 4u;
    U64 fused_occ_mask = 15ULL;
    std::vector<U64> fused_tm;                  // T + 1 aligned u64s: (bb << (16 + occ_bits)) | (rel_bo << occ_bits) | occ
    std::vector<U64> stream_super_off;          // (T >> FUSED_BSH) + 2 entries (derived at load, 0 B disk!)
    std::vector<std::pair<U32, U64>> bit_off_ovf;
    U64 total_stream_bits_saved = 0;
    std::vector<std::pair<U32, U32>> occ_overflow; // empty unless bb_bits + occ_bits > 64

    // Layer 2: Native Wave-1 Directory (Unified LEG + FlatFP8 + M1b-LocalShard + Partitioned PTHash) + 8 KiB mod6_rank
    Wave1Directory w1;
    FastMod6Min fast_mod6;

    // Build-only temporary legacy L2 buffers (freed immediately inside build_layer2() after w1 construction!)
    U32 light_pos_bits = 1;
    U32 low_bits = 0;
    U32 p_bits_val = 0;
    PackedWords64 offsets;
    PackedWords64 flat_lows;
    PackedWords64 light_slots;
    U32 csg_occ_bits = 1;
    U64 csg_occ_mask = 1;
    PackedWords64 csg_meta;
    std::vector<std::pair<U32, U64>> csg_occ_overflow;
    PackedWords64 csg_members;
    U32 gk_p_bits = 0;
    U32 gocc_bits = 1;
    U64 gocc_mask = 1;
    std::vector<U64> group_keys;
    std::vector<U32> gk_offsets;
    PackedWords64 group_meta;
    std::vector<std::pair<U32, U64>> gocc_overflow;
    PackedWords64 group_addresses;

    // Layer 3: Proportional-Gain Clade Compression (LOT + M1-Lite + bit-packed anc_tab + FastL3v2)
    struct AncBounds {
        U32 split_r = 0;
        U32 min_p0 = UINT32_MAX, max_p0 = 0;
        U32 min_p1 = UINT32_MAX, max_p1 = 0;
    };
    U32 M = 0;
    U32 hap_bits = 1;
    U32 pos_bits = 1;
    U32 anc_bits = 1;
    U64 anc_pos_mask = 1;
    std::vector<U64> anc_starts;
    PackedWords64 anc_tab;       // |anc_tab| entries of exact width hap_bits + pos_bits + 1
    std::vector<AncBounds> ab;   // derived at build/load (0 B disk!) for FastL3v2 split_r + VarLen V5A bounds
    U32 varlen_bin_shift = 18u;  // 256 position bins for VarLen V5A
    std::vector<U32> anc_tile_start;  // M + 1 entries: tiles [anc_tile_start[a]..anc_tile_start[a+1]) have primary landmark a
    std::vector<U32> tile_to_anc_bkt; // derived at load() (0 B disk!) for O(1) tile_implied_anc(tid)
    U32 lot_bkt_sh = 0;
    std::vector<U64> stream;

    void clear_legacy_l2() {
        offsets.clear(); flat_lows.clear(); light_slots.clear();
        csg_meta.clear(); csg_members.clear();
        std::vector<std::pair<U32, U64>>().swap(csg_occ_overflow);
        std::vector<U64>().swap(group_keys);
        std::vector<U32>().swap(gk_offsets);
        group_meta.clear(); group_addresses.clear();
        std::vector<std::pair<U32, U64>>().swap(gocc_overflow);
    }

    void build_anc_bounds() {
        ab.assign(M, {0u, UINT32_MAX, 0u, UINT32_MAX, 0u});
        U32 max_p_global = 1;
        const U32 pshift = pos_bits + 1u;
        const U64 pmask = anc_pos_mask;
        for (U32 a = 0; a < M; ++a) {
            const U64 a0 = anc_starts[a], a1 = anc_starts[a + 1];
            U32 sp_r = U32(a1 - a0);
            U32 mn0 = UINT32_MAX, mx0 = 0, mn1 = UINT32_MAX, mx1 = 0;
            bool seen_rc1 = false;
            for (U64 i = a0; i < a1; ++i) {
                U64 ent = anc_tab.at(size_t(i));
                U32 prc = U32(ent & pmask);
                U32 pos = prc >> 1;
                if (pos > max_p_global) max_p_global = pos;
                if ((prc & 1u) == 0u) {
                    if (pos < mn0) mn0 = pos;
                    if (pos > mx0) mx0 = pos;
                } else {
                    if (!seen_rc1) { sp_r = U32(i - a0); seen_rc1 = true; }
                    if (pos < mn1) mn1 = pos;
                    if (pos > mx1) mx1 = pos;
                }
            }
            ab[a] = {sp_r, mn0, mx0, mn1, mx1};
        }
        (void)pshift;
        varlen_bin_shift = 0u;
        while ((U64(max_p_global) >> varlen_bin_shift) >= 256ULL && varlen_bin_shift < 24u) ++varlen_bin_shift;
    }

    size_t num_tiles() const { return size_t(n_tiles); }
    U64 anc_tab_size() const { return anc_tab.count; }

    inline U32 m1_k_off() const {
        return (cfg.W_anc > 2u) ? (bits_for(cfg.W_anc) - 2u) : 0u;
    }

    inline U32 tile_implied_anc(U32 id) const {
        if (M == 0 || id >= anc_tile_start[M]) return M;
        U32 a = tile_to_anc_bkt[id >> lot_bkt_sh];
        while (a < M && anc_tile_start[a + 1] <= id) ++a;
        return a;
    }

    inline U64 tile_bit_off(U32 id) const {
        U64 rel = (fused_tm[id] >> fused_occ_bits) & 0xFFFFULL;
        if (!bit_off_ovf.empty() && rel == 0xFFFFULL) {
            auto it = std::lower_bound(bit_off_ovf.begin(), bit_off_ovf.end(), id,
                                       [](const auto& x, U32 v) { return x.first < v; });
            return it->second;
        }
        return stream_super_off[id >> FUSED_BSH] + rel;
    }

    inline void prefetch_tile_meta_only(U32 id) const {
        __builtin_prefetch(&fused_tm[id], 0, 1);
    }

    inline void prefetch_tile_meta_and_bo(U32 id) const {
        __builtin_prefetch(&fused_tm[id], 0, 1);
    }

    inline void get_tile_meta_and_bo(U32 id, U64& bb, U32& vs, U32& occ, U64& bo) const {
        U64 e0 = fused_tm[id];
        U64 e1 = fused_tm[id + 1];
        bb = e0 >> fused_bb_shift;
        U64 bb1 = e1 >> fused_bb_shift;
        vs = U32(bb1 - bb - (cfg.k_min - 1));
        U64 oc = e0 & fused_occ_mask;
        if (!occ_overflow.empty() && oc == fused_occ_mask) {
            auto it = std::lower_bound(occ_overflow.begin(), occ_overflow.end(), id,
                                       [](const auto& x, U32 v) { return x.first < v; });
            occ = it->second;
        } else {
            occ = U32(oc);
        }
        U64 rel = (e0 >> fused_occ_bits) & 0xFFFFULL;
        if (!bit_off_ovf.empty() && rel == 0xFFFFULL) {
            auto it = std::lower_bound(bit_off_ovf.begin(), bit_off_ovf.end(), id,
                                       [](const auto& x, U32 v) { return x.first < v; });
            bo = it->second;
        } else {
            bo = stream_super_off[id >> FUSED_BSH] + rel;
        }
    }

    inline void get_tile_meta(U32 id, U64& bb, U32& vs, U32& occ) const {
        U64 e0 = fused_tm[id];
        U64 e1 = fused_tm[id + 1];
        bb = e0 >> fused_bb_shift;
        U64 bb1 = e1 >> fused_bb_shift;
        vs = U32(bb1 - bb - (cfg.k_min - 1));
        U64 oc = e0 & fused_occ_mask;
        if (!occ_overflow.empty() && oc == fused_occ_mask) {
            auto it = std::lower_bound(occ_overflow.begin(), occ_overflow.end(), id,
                                       [](const auto& x, U32 v) { return x.first < v; });
            occ = it->second;
        } else {
            occ = U32(oc);
        }
    }

    inline U32 tile_occ_cnt(U32 id) const {
        U64 oc = fused_tm[id] & fused_occ_mask;
        if (!occ_overflow.empty() && oc == fused_occ_mask) {
            auto it = std::lower_bound(occ_overflow.begin(), occ_overflow.end(), id,
                                       [](const auto& x, U32 v) { return x.first < v; });
            return it->second;
        }
        return U32(oc);
    }

    inline U32 tile_valid_starts(U32 id) const {
        U64 bb0 = fused_tm[id] >> fused_bb_shift;
        U64 bb1 = fused_tm[id + 1] >> fused_bb_shift;
        return U32(bb1 - bb0 - (cfg.k_min - 1));
    }

    inline U64 tile_bases_begin(U32 id) const {
        return fused_tm[id] >> fused_bb_shift;
    }

    inline void get_group_meta(size_t g, U64& s0, U64& s1, U64& gocc) const {
        U64 e0 = group_meta.at(g);
        U64 e1 = group_meta.at(g + 1);
        s0 = e0 >> gocc_bits;
        s1 = e1 >> gocc_bits;
        U64 oc = e0 & gocc_mask;
        if (!gocc_overflow.empty() && oc == gocc_mask) {
            auto it = std::lower_bound(gocc_overflow.begin(), gocc_overflow.end(), U32(g),
                                       [](const auto& x, U32 v) { return x.first < v; });
            gocc = it->second;
        } else {
            gocc = oc;
        }
    }

    inline U64 group_occ_at(size_t g) const {
        U64 oc = group_meta.at(g) & gocc_mask;
        if (!gocc_overflow.empty() && oc == gocc_mask) {
            auto it = std::lower_bound(gocc_overflow.begin(), gocc_overflow.end(), U32(g),
                                       [](const auto& x, U32 v) { return x.first < v; });
            return it->second;
        }
        return oc;
    }

    inline void get_csg_meta(size_t g, U64& s0, U64& s1, U64& cocc) const {
        U64 e0 = csg_meta.at(g);
        U64 e1 = csg_meta.at(g + 1);
        s0 = e0 >> csg_occ_bits;
        s1 = e1 >> csg_occ_bits;
        U64 oc = e0 & csg_occ_mask;
        if (!csg_occ_overflow.empty() && oc == csg_occ_mask) {
            auto it = std::lower_bound(csg_occ_overflow.begin(), csg_occ_overflow.end(), U32(g),
                                       [](const auto& x, U32 v) { return x.first < v; });
            cocc = it->second;
        } else {
            cocc = oc;
        }
    }

    LayerBreakdown layer_breakdown() const {
        LayerBreakdown b;
        size_t rn_bytes = record_names.size() * sizeof(std::string);
        for (const auto& s : record_names) rn_bytes += s.size();
        b.l1_bytes = dna.size() * sizeof(U64)
                   + fused_tm.size() * sizeof(U64)
                   + occ_overflow.size() * sizeof(std::pair<U32, U32>)
                   + rn_bytes;
        b.l2_light_bytes = w1.l2l_ram_bytes();
        b.l2_heavy_bytes = w1.l2h_ram_bytes();
        b.l2_leg_bytes = w1.leg_ram_bytes();
        b.l3_anc_bytes = anc_starts.size() * sizeof(U64)
                       + anc_tab.byte_size()
                       + anc_tile_start.size() * sizeof(U32)
                       + tile_to_anc_bkt.size() * sizeof(U32)
                       + ab.size() * sizeof(AncBounds);
        b.l3_stream_bytes = stream_super_off.size() * sizeof(U64)
                          + bit_off_ovf.size() * sizeof(std::pair<U32, U64>)
                          + stream.size() * sizeof(U64);
        b.runcap_bytes = run_caps.byte_size();
        return b;
    }

    size_t query_ram_bytes() const { return layer_breakdown().total_bytes(); }

    Layer3Audit audit_layer3() const {
        Layer3Audit out;
        for (U32 t = 0; t < n_tiles; ++t) {
            U64 b0 = tile_bit_off(t);
            U32 imp_a = tile_implied_anc(t);
            SafeBitReader br{stream.data(), stream.size(), size_t(b0)};
            U32 mask = 0;
            if (br.get_bits(1) == 0) mask = 1u;
            else mask = (br.get_bits(1) == 0) ? 2u : 3u;
            for (U32 z = 0; z < 2; ++z) {
                if (!(mask & (1u << z))) continue;
                size_t sb = br.bit;
                ++out.total_slices;
                if (br.get_bits(1) == 0) {
                    if (br.get_bits(1) == 0) {
                        // Mode 0 (00): raw
                        ++out.mode0_slices;
                        U64 cnt = br.get_gamma();
                        for (U64 i = 0; i < cnt; ++i) {
                            (void)br.get_bits(hap_bits);
                            (void)br.get_bits(pos_bits);
                        }
                        out.mode0_occ += cnt;
                        out.total_occ += cnt;
                        out.mode0_bits += (br.bit - sb);
                    } else {
                        // Mode 2 (01): Periodic Delta-RLE
                        ++out.mode2_slices;
                        U64 P0 = br.get_gamma();
                        U64 nh = br.get_gamma() + 1;
                        U32 rb = (P0 == 0) ? U32(br.get_bits(5)) : 0u;
                        for (U64 hi = 0; hi < nh; ++hi) {
                            (void)br.get_gamma();
                            (void)br.get_bits(pos_bits);
                            U64 occ_h = 1;
                            if (P0 > 0) {
                                U64 nops = br.get_gamma();
                                for (U64 op = 0; op < nops; ++op) {
                                    if (br.get_bits(1) == 0) {
                                        occ_h += br.get_gamma() + 1;
                                    } else if (br.get_bits(1) == 0) {
                                        (void)br.get_gamma();
                                        ++occ_h;
                                    } else {
                                        (void)br.get_gamma();
                                        (void)br.get_svar();
                                        ++occ_h;
                                    }
                                }
                            } else {
                                U64 mg = br.get_gamma();
                                for (U64 gi = 0; gi < mg; ++gi) {
                                    (void)br.get_gamma();
                                    if (rb > 0) (void)br.get_bits(rb);
                                }
                                occ_h += mg;
                            }
                            out.mode2_occ += occ_h;
                            out.total_occ += occ_h;
                        }
                        out.mode2_bits += (br.bit - sb);
                    }
                } else {
                    ++out.mode1_slices;
                    U64 nb = br.get_gamma() + 1;
                    const U32 k_off = m1_k_off();
                    for (U64 bi = 0; bi < nb; ++bi) {
                        U64 a;
                        if (bi == 0 && imp_a < M) {
                            a = (br.get_bits(1) == 1) ? U64(imp_a) : br.get_bits(anc_bits);
                        } else {
                            a = br.get_bits(anc_bits);
                        }
                        U64 K_a = anc_starts[size_t(a) + 1] - anc_starts[size_t(a)];
                        (void)br.get_gamma();
                        if (k_off > 0) (void)br.get_bits(k_off);
                        if (br.get_bits(1) == 1) {
                            if (br.get_bits(1) == 1) {
                                out.total_runs += 1;
                                out.mode1_run_occ += K_a;
                                out.total_occ += K_a;
                            } else {
                                U32 is_comp = U32(br.get_bits(1));
                                (void)br.get_gamma();
                                U64 len = br.get_gamma() + 1;
                                U64 occ_b = is_comp ? (K_a - len) : len;
                                out.total_runs += (is_comp ? 2 : 1);
                                out.mode1_run_occ += occ_b;
                                out.total_occ += occ_b;
                            }
                        } else {
                            U64 nr = br.get_gamma() + 2;
                            U32 all_dev0 = U32(br.get_bits(1));
                            U32 kg = 0, kl = 0;
                            if (nr >= 4) { kg = U32(br.get_bits(3)); kl = U32(br.get_bits(3)); }
                            out.total_runs += nr;
                            for (U64 i = 0; i < nr; ++i) {
                                (void)br.get_gamma();
                                if (kg) (void)br.get_bits(kg);
                                U64 q_l = br.get_gamma();
                                U64 rem_l = kl ? br.get_bits(kl) : 0ULL;
                                U64 len = ((q_l << kl) | rem_l) + 1;
                                if (!all_dev0 && br.get_bits(1)) (void)br.get_svar();
                                out.mode1_run_occ += len;
                                out.total_occ += len;
                            }
                        }
                    }
                    U64 nfb = br.get_gamma();
                    for (U64 i = 0; i < nfb; ++i) {
                        (void)br.get_bits(hap_bits);
                        (void)br.get_bits(pos_bits);
                    }
                    out.mode1_fb_occ += nfb;
                    out.total_occ += nfb;
                    out.mode1_bits += (br.bit - sb);
                }
            }
        }
        return out;
    }

    // Shared zero-allocation SLT open-syncmer + midpoint-bisection cut engine
    static void slt_cuts_on_b4(const uint8_t* b4, U32 L, U32 k_min, U32 slt_r,
                               std::vector<U32>& sh_ring, std::vector<U32>& dq_ring,
                               std::vector<U32>& primary_cuts, std::vector<U32>& final_cuts) {
        primary_cuts.clear();
        final_cuts.clear();
        if (L < k_min) return;
#ifdef COMPACTILE_CUT_HOOK
        if (g_cut_hook) { g_cut_hook(b4, L, k_min, primary_cuts, final_cuts); return; }
#endif
        const U32 h = (k_min - 1) / 2;
        const U32 W_win = 2 * slt_r + 1;
        const U32 q_cap = U32(std::bit_ceil(size_t(W_win) + 2));
        const U32 q_mask = q_cap - 1;
        if (sh_ring.size() < q_cap) sh_ring.resize(q_cap, 0);
        if (dq_ring.size() < q_cap) dq_ring.resize(q_cap, 0);
        primary_cuts.push_back(h);
        if (L >= SLT_S + 2 * slt_r) {
            const U32 n_s = L - SLT_S + 1;
            U32 sf = 0, sr = 0;
            U32 qh = 0, qt = 0;
            const U32 st = 2 * (SLT_S - 1);
            for (U32 p = 0; p < n_s; ++p) {
                if (p == 0) {
                    for (U32 j = 0; j < SLT_S; ++j) {
                        sf = (sf << 2) | b4[j];
                        sr = (sr >> 2) | (U32(3u ^ b4[j]) << st);
                    }
                } else {
                    U32 nb = b4[p + SLT_S - 1];
                    sf = (sf << 2) | nb;
                    sr = (sr >> 2) | (U32(3u ^ nb) << st);
                }
                U32 cs = std::min(sf, sr);
                U32 hv = mix32(cs);
                if (hv == UINT32_MAX) hv = UINT32_MAX - 1u;
                // Demote period-1 (AAAA...) and period-2 (ACAC/ATAT/...) 16-mers so poly-A/dinuc tracts never shatter!
                if (cs == ((cs << 4) | (cs >> 28))) hv = UINT32_MAX;
                sh_ring[p & q_mask] = hv;
                // A1 (LP-SLT): Non-strict open syncmers (all window minima) — eliminates M_cap shattering in all periodic repeats!
                while (qt != qh && sh_ring[dq_ring[(qt - 1) & q_mask] & q_mask] >= hv) qt = (qt - 1) & q_mask;
                dq_ring[qt] = p;
                qt = (qt + 1) & q_mask;
                if (p + 1 >= W_win) {
                    U32 lo = p + 1 - W_win;
                    while (qh != qt && dq_ring[qh] < lo) qh = (qh + 1) & q_mask;
                    U32 c = lo + slt_r;
                    U32 g = c + SLT_S / 2;
                    if (g > h && g < L - h && sh_ring[c & q_mask] != UINT32_MAX && sh_ring[c & q_mask] == sh_ring[dq_ring[qh] & q_mask]) {
                        primary_cuts.push_back(g);
                    }
                }
            }
        }
        primary_cuts.push_back(L - h);
        final_cuts.push_back(primary_cuts[0]);
        for (size_t i = 0; i + 1 < primary_cuts.size(); ++i) {
            split_long_span(b4, primary_cuts[i], primary_cuts[i + 1], final_cuts);
            final_cuts.push_back(primary_cuts[i + 1]);
        }
    }

    static void slt_cuts_on_run(std::string_view run, U32 k_min, U32 slt_r,
                                std::vector<U32>& primary_cuts, std::vector<U32>& final_cuts) {
        if (run.size() >= (1ULL << 31)) throw std::runtime_error("run length >= 2^31 in slt_cuts_on_run");
        const U32 L = U32(run.size());
        if (L < k_min) { primary_cuts.clear(); final_cuts.clear(); return; }
        std::vector<uint8_t> b4(L);
        for (U32 i = 0; i < L; ++i) {
            int c = base4_safe(run[i]);
            if (c < 0) throw std::runtime_error("non-ACGT base in slt_cuts_on_run");
            b4[i] = uint8_t(c);
        }
        std::vector<U32> sh_ring, dq_ring;
        slt_cuts_on_b4(b4.data(), L, k_min, slt_r, sh_ring, dq_ring, primary_cuts, final_cuts);
    }

    // ---- Low-level branchless DNA helpers (uses guaranteed +2 trailing zero words on dna) ----
    inline U64 word_at_raw(U64 at) const {
        size_t pos = size_t(at >> 5);
        unsigned shift = unsigned(2u * (at & 31ULL));
#if defined(__SIZEOF_INT128__)
        using U128 = unsigned __int128;
        U64 top = U64(((U128(dna[pos]) << 64) | dna[pos + 1]) >> (64u - shift));
        return top >> (64u - 2u * cfg.k_min);
#else
        U64 word = dna[pos] << shift;
        if (shift > 64u - 2u * cfg.k_min) word |= dna[pos + 1] >> (64u - shift);
        return word >> (64u - 2u * cfg.k_min);
#endif
    }

    inline U64 word_at(U32 id, U32 pos) const {
        return word_at_raw(tile_bases_begin(id) + pos);
    }

    inline U64 bits_at_raw(U64 at, U32 len) const {
        if (len == 0) return 0ULL;
        size_t pos = size_t(at >> 5);
        unsigned shift = unsigned(2u * (at & 31ULL));
#if defined(__SIZEOF_INT128__)
        using U128 = unsigned __int128;
        U64 top = U64(((U128(dna[pos]) << 64) | dna[pos + 1]) >> (64u - shift));
        return top >> (64u - 2u * len);
#else
        U64 word = dna[pos] << shift;
        if (shift > 64u - 2u * len) word |= dna[pos + 1] >> (64u - shift);
        return word >> (64u - 2u * len);
#endif
    }

    inline U64 bits_at(U32 id, U32 pos, U32 len) const {
        return bits_at_raw(tile_bases_begin(id) + pos, len);
    }

    struct MinInfo { U64 anc; U32 phase; U32 q_mdir; bool q_pal; };

    static inline const std::array<U32, 4096>& mod6_lut() {
        static const std::array<U32, 4096> lut = []() {
            std::array<U32, 4096> a{};
            for (U32 x = 0; x < 4096u; ++x) {
                U32 rx = U32(rev64(U64(x), 6u));
                if (x == 0u || x == 0x555u || x == 0xAAAu || x == 0xFFFu) {
                    a[x] = UINT32_MAX;
                } else {
                    U32 hv = mix32(std::min(x, rx));
                    a[x] = (hv == UINT32_MAX) ? (UINT32_MAX - 1u) : hv;
                }
            }
            return a;
        }();
        return lut;
    }

    inline bool use_mod_min() const {
        const U32 m_len = cfg.k_min + 1 - cfg.window;
        return (m_len % cfg.window) == 6u; // exact t=6 canonical mod-minimizer (e.g. k=31, w=13, m=19)
    }

    inline MinInfo minimizer64_canon(U64 cq, U64 rcq) const {
        const U32 m_len = cfg.k_min + 1 - cfg.window;
        const U64 mask = (U64(1) << (2u * m_len)) - 1ULL;
        const U32 win = cfg.window;
        const bool maybe_pal = ((m_len & 1u) == 0u);
        if (use_mod_min()) {
            const auto& lut = mod6_lut();
            const U32 nt = cfg.k_min - 5u; // k_min - 6 + 1 (26 for k=31)
            U64 v = cq;
            U32 best_x = nt - 1u;
            U32 best_h = lut[size_t(v & 4095ULL)];
            for (U32 x = nt - 1u; x-- > 0u; ) {
                v >>= 2;
                U32 hx = lut[size_t(v & 4095ULL)];
                if (hx <= best_h) { best_h = hx; best_x = x; }
            }
            U32 phase = best_x;
            while (phase >= win) phase -= win;
            U64 fi = (cq >> (2u * (win - 1u - phase))) & mask;
            U64 ri = (rcq >> (2u * phase)) & mask;
            U64 anchor = (ri < fi) ? ri : fi;
            U32 q_mdir = (ri < fi) ? 1u : 0u;
            bool q_pal = maybe_pal && (ri == fi);
            return {anchor, phase, q_mdir, q_pal};
        }
        U32 phase = 0;
        U64 f0 = (cq >> (2u * (win - 1u))) & mask;
        U64 r0 = rcq & mask;
        U64 anchor = (r0 < f0) ? r0 : f0;
        U32 q_mdir = (r0 < f0) ? 1u : 0u;
        bool q_pal = maybe_pal && (r0 == f0);
        U64 best = mix64(anchor);
        for (U32 i = 1; i < win; ++i) {
            U64 fi = (cq >> (2u * (win - 1u - i))) & mask;
            U64 ri = (rcq >> (2u * i)) & mask;
            U64 cmi = (ri < fi) ? ri : fi;
            U64 rank = mix64(cmi);
            if (rank < best) {
                phase = i;
                anchor = cmi;
                q_mdir = (ri < fi) ? 1u : 0u;
                q_pal = maybe_pal && (ri == fi);
                best = rank;
            }
        }
        return {anchor, phase, q_mdir, q_pal};
    }

    inline size_t find_heavy_group(U64 cq) const {
        if (group_keys.empty()) return SIZE_MAX;
        size_t gb = (gk_p_bits > 0) ? size_t(cq >> (2u * cfg.k_min - gk_p_bits)) : 0u;
        U32 lo = gk_offsets[gb], hi = gk_offsets[gb + 1];
        if (hi - lo <= 32u) {
            for (U32 i = lo; i < hi; ++i) {
                if (group_keys[i] >= cq) return (group_keys[i] == cq) ? size_t(i) : SIZE_MAX;
            }
            return SIZE_MAX;
        }
        auto it = std::lower_bound(group_keys.begin() + lo, group_keys.begin() + hi, cq);
        return (it != group_keys.begin() + hi && *it == cq) ? size_t(it - group_keys.begin()) : SIZE_MAX;
    }

    inline U64 find_light_start(U64 lo, U64 end, U64 desired) const {
        if (low_bits == 0) return lo;
        if (end - lo <= 32ULL) {
            while (lo < end && flat_lows.at(size_t(lo)) < desired) ++lo;
            return lo;
        }
        U64 hi = end;
        while (lo < hi) {
            U64 mid = lo + ((hi - lo) >> 1);
            if (flat_lows.at(size_t(mid)) < desired) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    inline MinInfo minimizer64_fast(U64 cq, U64 rcq) const {
        if (__builtin_expect(fast_mod6.initialized && cfg.k_min == 31u && cfg.window == 13u, 1)) {
            MinInfo mi{};
            fast_mod6.minimizer_k31_w13(cq, rcq, mi.anc, mi.phase, mi.q_mdir, mi.q_pal);
            return mi;
        }
        return minimizer64_canon(cq, rcq);
    }

    // ---- Wave-1 Slot Verification & Emission Helpers (Unified LEG + M1b-LocalShard) ----
    inline U64 verify_slot_count_w1(U64 a, U64 cq, U64 rcq, const MinInfo& mi, U32 rev_sh) const {
        U32 sb = U32(a & 1ULL), d = mi.q_pal ? sb : (sb ^ mi.q_mdir);
        U32 mp = U32((a >> 1) & w1.pos_mask), sh = d ? rev_sh : mi.phase;
        if (mp < sh) return 0;
        U32 id = U32(a >> w1.pos_shift);
        const U32 nt = w1.leg.n_tiles;
        if (id < nt) {
            U64 bb; U32 vs, occ;
            get_tile_meta(id, bb, vs, occ);
            U32 x = mp - sh;
            return (x < vs && word_at_raw(bb + x) == (d ? rcq : cq)) ? U64(occ) : 0ULL;
        }
        U32 g = id - nt;
        U64 s0, s1, occ; U32 rid;
        if (g < w1.leg.n_zleg) {
            w1.leg.get_zmeta(g, s0, s1, occ);
            rid = U32(w1.leg.zleg_members.at(size_t(s0)));
        } else {
            w1.leg.get_dmeta(g - w1.leg.n_zleg, s0, s1, occ);
            rid = U32(w1.leg.dleg_members.at(size_t(s0)) >> 9);
        }
        U64 bb; U32 vs, tocc;
        get_tile_meta(rid, bb, vs, tocc);
        U32 rx = mp - sh;
        return (rx < vs && word_at_raw(bb + rx) == (d ? rcq : cq)) ? occ : 0ULL;
    }

    template <typename HitFn>
    inline bool emit_slot_w1(U64 a, U64 cq, U64 rcq, U32 q_is_rc, const MinInfo& mi,
                             U32 rev_sh, bool do_verify, U64 max_heavy_occ, bool& matched, HitFn&& on_hit) const {
        U32 sb = U32(a & 1ULL), d = mi.q_pal ? sb : (sb ^ mi.q_mdir);
        U32 mp = U32((a >> 1) & w1.pos_mask), sh = d ? rev_sh : mi.phase;
        if (mp < sh) return true;
        U32 id = U32(a >> w1.pos_shift), st = d ^ q_is_rc;
        U32 x0 = mp - sh;
        const U32 nt = w1.leg.n_tiles;
        if (id < nt) {
            if (do_verify) {
                U64 bb; U32 vs, occ;
                get_tile_meta(id, bb, vs, occ);
                if (x0 >= vs || word_at_raw(bb + x0) != (d ? rcq : cq)) return true;
            }
            matched = true;
            return on_hit(id, x0, st);
        }
        U32 g = id - nt;
        if (g < w1.leg.n_zleg) {
            U64 s0, s1, occ;
            w1.leg.get_zmeta(g, s0, s1, occ);
            U32 rid = U32(w1.leg.zleg_members.at(size_t(s0)));
            if (do_verify) {
                U64 bb; U32 vs, tocc;
                get_tile_meta(rid, bb, vs, tocc);
                if (x0 >= vs || word_at_raw(bb + x0) != (d ? rcq : cq)) return true;
                if (occ > max_heavy_occ) { matched = true; return false; }
            }
            matched = true;
            if (!on_hit(rid, x0, st)) return false;
            for (U64 k = s0 + 1; k < s1; ++k) {
                if (!on_hit(U32(w1.leg.zleg_members.at(size_t(k))), x0, st)) return false;
            }
            return true;
        }
        U64 s0, s1, occ;
        w1.leg.get_dmeta(g - w1.leg.n_zleg, s0, s1, occ);
        U32 rid = U32(w1.leg.dleg_members.at(size_t(s0)) >> 9);
        if (do_verify) {
            U64 bb; U32 vs, tocc;
            get_tile_meta(rid, bb, vs, tocc);
            if (x0 >= vs || word_at_raw(bb + x0) != (d ? rcq : cq)) return true;
            if (occ > max_heavy_occ) { matched = true; return false; }
        }
        matched = true;
        if (!on_hit(rid, x0, st)) return false;
        for (U64 k = s0 + 1; k < s1; ++k) {
            U64 ent = w1.leg.dleg_members.at(size_t(k));
            int delta = int(ent & 511ULL) - 256;
            if (!on_hit(U32(ent >> 9), U32(int(x0) + delta), st)) return false;
        }
        return true;
    }

    inline U64 count_heavy_at_w1(size_t ai, U64 cq, U64 rcq, const MinInfo& mi) const {
        const auto sp0 = w1.anc_spans[ai], sp1 = w1.anc_spans[ai + 1];
        U32 alo = sp0.a_lo, S = sp1.a_lo - alo;
        U32 hlo = sp0.h_lo, H = sp1.h_lo - hlo;
        U32 tot_v = S + H;
        U32 sh = (tot_v <= 16u) ? 0u : ((tot_v <= 256u) ? 1u : ((tot_v <= 65536u) ? 2u : 3u));
        U32 v = w1.lookup_shard_val(sh, cq);
        U32 rev_sh = w1.win - 1u - mi.phase;
        if (v < S) return verify_slot_count_w1(w1.anc_slots.at(size_t(alo) + size_t(v)), cq, rcq, mi, rev_sh);
        U32 lh = v - S;
        if (lh >= H) return 0;
        U64 b0, b1, occ;
        w1.get_heg_meta(hlo + lh, b0, b1, occ);
        U32 is_bm = U32(get_bits_u64(w1.heg_stream.data(), b0, 1u));
        U64 pos = b0 + 1u;
        U32 loc0 = S;
        if (is_bm) {
            for (U32 s = 0; s < S; s += 64u) {
                U64 wd = get_bits_u64(w1.heg_stream.data(), pos + s, std::min<U32>(64u, S - s));
                if (wd) { loc0 = s + U32(std::countr_zero(wd)); break; }
            }
        } else {
            U32 w_loc = bits_for(std::max<U32>(1, S - 1u));
            loc0 = U32(get_bits_u64(w1.heg_stream.data(), pos, w_loc));
        }
        if (loc0 >= S) return 0;
        return (verify_slot_count_w1(w1.anc_slots.at(size_t(alo) + size_t(loc0)), cq, rcq, mi, rev_sh) > 0) ? occ : 0ULL;
    }

    template <typename HitFn>
    inline bool for_each_heavy_at_w1(size_t ai, U64 cq, U64 rcq, U32 q_is_rc, const MinInfo& mi,
                                     U64 max_heavy_occ, HitFn&& on_hit) const {
        const auto sp0 = w1.anc_spans[ai], sp1 = w1.anc_spans[ai + 1];
        U32 alo = sp0.a_lo, S = sp1.a_lo - alo;
        U32 hlo = sp0.h_lo, H = sp1.h_lo - hlo;
        U32 tot_v = S + H;
        U32 sh = (tot_v <= 16u) ? 0u : ((tot_v <= 256u) ? 1u : ((tot_v <= 65536u) ? 2u : 3u));
        U32 v = w1.lookup_shard_val(sh, cq);
        U32 rev_sh = w1.win - 1u - mi.phase;
        bool matched = false;
        if (v < S) return emit_slot_w1(w1.anc_slots.at(size_t(alo) + size_t(v)), cq, rcq, q_is_rc, mi, rev_sh, true, max_heavy_occ, matched, on_hit);
        U32 lh = v - S;
        if (lh >= H) return true;
        U64 b0, b1, occ;
        w1.get_heg_meta(hlo + lh, b0, b1, occ);
        U32 is_bm = U32(get_bits_u64(w1.heg_stream.data(), b0, 1u));
        U64 pos = b0 + 1u;
        const U32 as_w = w1.anc_slots.width;
        const U32 nt = w1.leg.n_tiles;
        const U32 zm_w = w1.leg.zleg_meta.width, dm_w = w1.leg.dleg_meta.width;

        auto flush_loc_batch = [&](const U32* locs, U32 nb) -> bool {
            U64 slots[8];
            for (U32 b = 0; b < nb; ++b) {
                slots[b] = w1.anc_slots.at(alo + locs[b]);
                U32 id = U32(slots[b] >> w1.pos_shift);
                if (id >= nt) {
                    U32 g = id - nt;
                    if (g < w1.leg.n_zleg) __builtin_prefetch(&w1.leg.zleg_meta.words[size_t((U64(g) * zm_w) >> 6)], 0, 1);
                    else __builtin_prefetch(&w1.leg.dleg_meta.words[size_t((U64(g - w1.leg.n_zleg) * dm_w) >> 6)], 0, 1);
                }
            }
            for (U32 b = 0; b < nb; ++b) {
                if (!emit_slot_w1(slots[b], cq, rcq, q_is_rc, mi, rev_sh, false, max_heavy_occ, matched, on_hit)) return false;
            }
            return true;
        };

        if (is_bm) {
            bool first = true;
            U32 locs[8]; U32 nb = 0;
            for (U32 s = 0; s < S; s += 64u) {
                U64 wd = get_bits_u64(w1.heg_stream.data(), pos + s, std::min<U32>(64u, S - s));
                while (wd) {
                    U32 loc = s + U32(std::countr_zero(wd)); wd &= (wd - 1ULL);
                    if (first) {
                        first = false;
                        if (occ > max_heavy_occ) {
                            return (verify_slot_count_w1(w1.anc_slots.at(alo + loc), cq, rcq, mi, rev_sh) == 0);
                        }
                        if (!emit_slot_w1(w1.anc_slots.at(alo + loc), cq, rcq, q_is_rc, mi, rev_sh, true, max_heavy_occ, matched, on_hit)) return false;
                        if (!matched) return true;
                    } else {
                        locs[nb++] = loc;
                        __builtin_prefetch(&w1.anc_slots.words[size_t((U64(alo + loc) * as_w) >> 6)], 0, 1);
                        if (nb == 8u) { if (!flush_loc_batch(locs, nb)) return false; nb = 0; }
                    }
                }
            }
            if (nb > 0 && !flush_loc_batch(locs, nb)) return false;
            return true;
        }
        U32 w_loc = bits_for(std::max<U32>(1, S - 1u));
        U32 deg = U32((b1 - pos) / w_loc);
        if (deg == 0) return true;
        U32 loc0 = U32(get_bits_u64(w1.heg_stream.data(), pos, w_loc));
        if (loc0 >= S) return true;
        if (occ > max_heavy_occ) {
            return (verify_slot_count_w1(w1.anc_slots.at(alo + loc0), cq, rcq, mi, rev_sh) == 0);
        }
        if (!emit_slot_w1(w1.anc_slots.at(alo + loc0), cq, rcq, q_is_rc, mi, rev_sh, true, max_heavy_occ, matched, on_hit)) return false;
        if (!matched) return true;
        U32 locs[8];
        for (U32 j = 1; j < deg; ) {
            U32 nb = std::min<U32>(8u, deg - j);
            for (U32 b = 0; b < nb; ++b) {
                locs[b] = U32(get_bits_u64(w1.heg_stream.data(), pos + U64(j + b) * w_loc, w_loc));
                __builtin_prefetch(&w1.anc_slots.words[size_t((U64(alo + locs[b]) * as_w) >> 6)], 0, 1);
            }
            if (!flush_loc_batch(locs, nb)) return false;
            j += nb;
        }
        return true;
    }

    // ---- Unified Layer-2 Lookup (Wave-1 FlatFP8 + Unified LEG + M1b-LocalShard PTHash) ----
    template <typename HitFn>
    inline bool for_each_tile_hit(U64 q, HitFn&& on_hit, U64 max_heavy_occ = std::numeric_limits<U64>::max()) const {
        if (w1.offsets.count == 0) return true;
        U64 r = rev64(q, cfg.k_min);
        U32 q_is_rc = (r < q) ? 1u : 0u;
        U64 cq = q_is_rc ? r : q;
        U64 rcq = q_is_rc ? q : r;
        MinInfo mi = minimizer64_fast(cq, rcq);
        U64 h = w1.perm_anc(mi.anc);
        size_t b = size_t(h >> w1.bkt_shift);
        U64 off_e0 = w1.offsets.at(b);
        if (off_e0 & 1ULL) {
            size_t ai = w1.find_hv_anc(mi.anc);
            if (ai != SIZE_MAX) {
                return for_each_heavy_at_w1(ai, cq, rcq, q_is_rc, mi, max_heavy_occ, on_hit);
            }
        }
        U64 lo = off_e0 >> 1, end = w1.offsets.at(b + 1) >> 1;
        if (lo == end) return true;
        __builtin_prefetch(&w1.flat_fps[size_t(lo)], 0, 1);
        __builtin_prefetch(w1.light_slots.word_ptr(size_t(lo)), 0, 1);
        U64 fp_lo = 0, fp_hi = 0;
        if (!w1.find_fp_range(lo, end, uint8_t((h >> w1.fp_shift) & 0xFFULL), fp_lo, fp_hi)) return true;

        const U32 rev_sh = w1.win - 1u - mi.phase;
        const U64 n = fp_hi - fp_lo;
        bool matched = false;
        if (n == 1) {
            return emit_slot_w1(w1.light_slots.at(size_t(fp_lo)), cq, rcq, q_is_rc, mi, rev_sh, true, max_heavy_occ, matched, on_hit);
        }
        const U32 nt = w1.leg.n_tiles;
        for (U64 base = fp_lo; base < fp_hi; base += 8) {
            U64 nb = std::min<U64>(8, fp_hi - base);
            U64 slots[8];
            for (U64 k = 0; k < nb; ++k) {
                slots[k] = w1.light_slots.at(size_t(base + k));
                U32 id = U32(slots[k] >> w1.pos_shift);
                if (id < nt) prefetch_tile_meta_only(id);
            }
            for (U64 k = 0; k < nb; ++k) {
                if (!emit_slot_w1(slots[k], cq, rcq, q_is_rc, mi, rev_sh, true, max_heavy_occ, matched, on_hit)) return false;
            }
        }
        return true;
    }

    // ---- Layer-3 Self-Delimiting Slice Decoders (1=Mode1, 00=Mode0, 01=Mode2 Periodic Delta-RLE!) ----
    template <typename EmitFn>
    inline void decode_one_slice(CladeBitReader& br, U32 tile_rc, int64_t shift, U32 imp_a, EmitFn&& emit) const {
        if (br.get_bits(1) == 0) {
            if (br.get_bits(1) == 0) {
                U32 cnt = U32(br.get_gamma());
                for (U32 i = 0; i < cnt; ++i) {
                    U32 h = U32(br.get_bits(hap_bits));
                    U32 p = U32(br.get_bits(pos_bits));
                    emit(h, int64_t(p) + shift);
                }
            } else {
                const int64_t P0 = int64_t(br.get_gamma());
                const U32 nh = U32(br.get_gamma()) + 1u;
                const U32 rb = (P0 == 0) ? U32(br.get_bits(5)) : 0u;
                U32 h = 0;
                for (U32 hi = 0; hi < nh; ++hi) {
                    h += U32(br.get_gamma());
                    int64_t p = int64_t(br.get_bits(pos_bits));
                    emit(h, p + shift);
                    if (P0 > 0) {
                        U32 nops = U32(br.get_gamma());
                        for (U32 op = 0; op < nops; ++op) {
                            if (br.get_bits(1) == 0) {
                                U32 rlen = U32(br.get_gamma()) + 1u;
                                for (U32 j = 0; j < rlen; ++j) {
                                    p += P0;
                                    emit(h, p + shift);
                                }
                            } else if (br.get_bits(1) == 0) {
                                int64_t q = int64_t(br.get_gamma()) + 2LL;
                                p += q * P0;
                                emit(h, p + shift);
                            } else {
                                int64_t q = int64_t(br.get_gamma());
                                int64_t rem = br.get_svar();
                                p += q * P0 + rem;
                                emit(h, p + shift);
                            }
                        }
                    } else {
                        U32 mg = U32(br.get_gamma());
                        for (U32 gi = 0; gi < mg; ++gi) {
                            U64 q = br.get_gamma();
                            U64 rem = (rb > 0) ? br.get_bits(rb) : 0ULL;
                            p += int64_t(((q << rb) | rem) + 1ULL);
                            emit(h, p + shift);
                        }
                    }
                    ++h;
                }
            }
            return;
        }
        U32 nb = U32(br.get_gamma()) + 1u;
        const U32 pshift = pos_bits + 1;
        const U64 pmask = anc_pos_mask;
        const U32 k_off = m1_k_off();
        auto emit_run = [&](size_t a_base, U32 r0, U32 len, int64_t tot_off) {
            for (U32 j = 0; j < len; ++j) {
                U64 ent = anc_tab.at(a_base + r0 + j);
                U32 h = U32(ent >> pshift);
                U32 prc = U32(ent & pmask);
                int64_t sgn = ((prc & 1u) == tile_rc) ? 1LL : -1LL;
                emit(h, int64_t(prc >> 1) + sgn * tot_off + shift);
            }
        };
        for (U32 bi = 0; bi < nb; ++bi) {
            U32 a;
            if (bi == 0 && imp_a < M) {
                a = (br.get_bits(1) == 1) ? imp_a : U32(br.get_bits(anc_bits));
            } else {
                a = U32(br.get_bits(anc_bits));
            }
            const size_t a_base = size_t(anc_starts[a]);
            const U32 K_a = U32(anc_starts[a + 1] - anc_starts[a]);
            U64 q_off = br.get_gamma();
            U64 rem_off = (k_off > 0) ? br.get_bits(k_off) : 0ULL;
            U64 zz_off = (q_off << k_off) | rem_off;
            int64_t base_off = int64_t((zz_off >> 1) ^ (~(zz_off & 1ULL) + 1ULL));
            if (br.get_bits(1) == 1) {
                if (br.get_bits(1) == 1) {
                    emit_run(a_base, 0u, K_a, base_off);
                } else {
                    U32 is_comp = U32(br.get_bits(1));
                    U32 r0 = U32(br.get_gamma());
                    U32 len = U32(br.get_gamma()) + 1u;
                    if (!is_comp) {
                        emit_run(a_base, r0, len, base_off);
                    } else {
                        if (r0 > 0) emit_run(a_base, 0u, r0, base_off);
                        U32 r2 = r0 + len;
                        if (r2 < K_a) emit_run(a_base, r2, K_a - r2, base_off);
                    }
                }
            } else {
                U32 nr = U32(br.get_gamma()) + 2u;
                U32 all_dev0 = U32(br.get_bits(1));
                U32 kg = 0, kl = 0;
                if (nr >= 4u) { kg = U32(br.get_bits(3)); kl = U32(br.get_bits(3)); }
                U32 r = 0;
                for (U32 i = 0; i < nr; ++i) {
                    U64 qg = br.get_gamma();
                    U64 rg = kg ? br.get_bits(kg) : 0ULL;
                    U32 gap = U32((qg << kg) | rg) + ((all_dev0 && i > 0) ? 1u : 0u);
                    r += gap;
                    U64 ql = br.get_gamma();
                    U64 rl = kl ? br.get_bits(kl) : 0ULL;
                    U32 len = U32((ql << kl) | rl) + 1u;
                    int64_t tot_off = base_off + ((!all_dev0 && br.get_bits(1)) ? br.get_svar() : 0);
                    emit_run(a_base, r, len, tot_off);
                    r += len;
                }
            }
        }
        U32 nfb = U32(br.get_gamma());
        for (U32 i = 0; i < nfb; ++i) {
            U32 h = U32(br.get_bits(hap_bits));
            U32 p = U32(br.get_bits(pos_bits));
            emit(h, int64_t(p) + shift);
        }
    }

    inline void skip_one_slice(CladeBitReader& br, U32 imp_a = UINT32_MAX) const {
        if (br.get_bits(1) == 0) {
            if (br.get_bits(1) == 0) {
                U32 cnt = U32(br.get_gamma());
                br.bit += size_t(cnt) * size_t(hap_bits + pos_bits);
            } else {
                U64 P0 = br.get_gamma();
                U32 nh = U32(br.get_gamma()) + 1u;
                U32 rb = (P0 == 0) ? U32(br.get_bits(5)) : 0u;
                for (U32 hi = 0; hi < nh; ++hi) {
                    (void)br.get_gamma();
                    br.bit += pos_bits;
                    if (P0 > 0) {
                        U32 nops = U32(br.get_gamma());
                        for (U32 op = 0; op < nops; ++op) {
                            if (br.get_bits(1) == 0) {
                                (void)br.get_gamma();
                            } else if (br.get_bits(1) == 0) {
                                (void)br.get_gamma();
                            } else {
                                (void)br.get_gamma();
                                (void)br.get_svar();
                            }
                        }
                    } else {
                        U32 mg = U32(br.get_gamma());
                        for (U32 gi = 0; gi < mg; ++gi) {
                            (void)br.get_gamma();
                            br.bit += rb;
                        }
                    }
                }
            }
            return;
        }
        U32 nb = U32(br.get_gamma()) + 1u;
        const U32 k_off = m1_k_off();
        for (U32 bi = 0; bi < nb; ++bi) {
            if (bi == 0 && imp_a < M) {
                if (br.get_bits(1) == 0) br.bit += anc_bits;
            } else {
                br.bit += anc_bits;
            }
            (void)br.get_gamma();
            br.bit += k_off;
            if (br.get_bits(1) == 1) {
                if (br.get_bits(1) == 0) {
                    (void)br.get_bits(1);
                    (void)br.get_gamma();
                    (void)br.get_gamma();
                }
            } else {
                U32 nr = U32(br.get_gamma()) + 2u;
                U32 all_dev0 = U32(br.get_bits(1));
                U32 kg = 0, kl = 0;
                if (nr >= 4u) { kg = U32(br.get_bits(3)); kl = U32(br.get_bits(3)); }
                for (U32 i = 0; i < nr; ++i) {
                    (void)br.get_gamma(); br.bit += kg;
                    (void)br.get_gamma(); br.bit += kl;
                    if (!all_dev0 && br.get_bits(1)) (void)br.get_svar();
                }
            }
        }
        U32 nfb = U32(br.get_gamma());
        br.bit += size_t(nfb) * size_t(hap_bits + pos_bits);
    }

    template <typename Fn0, typename Fn1>
    inline void for_each_tile_slices(U32 id, int64_t shift0, int64_t shift1, Fn0&& fn0, Fn1&& fn1) const {
        CladeBitReader br{stream.data(), size_t(tile_bit_off(id))};
        U32 imp_a = tile_implied_anc(id);
        if (br.get_bits(1) == 0) {
            decode_one_slice(br, 0u, shift0, imp_a, fn0);
        } else if (br.get_bits(1) == 0) {
            decode_one_slice(br, 1u, shift1, imp_a, fn1);
        } else {
            decode_one_slice(br, 0u, shift0, imp_a, fn0);
            decode_one_slice(br, 1u, shift1, imp_a, fn1);
        }
    }

    template <typename EmitFn>
    inline void for_each_slice_origin(U32 id, U32 z, int64_t shift, EmitFn&& emit) const {
        CladeBitReader br{stream.data(), size_t(tile_bit_off(id))};
        U32 imp_a = tile_implied_anc(id);
        if (br.get_bits(1) == 0) {
            if (z == 0u) decode_one_slice(br, 0u, shift, imp_a, emit);
        } else if (br.get_bits(1) == 0) {
            if (z == 1u) decode_one_slice(br, 1u, shift, imp_a, emit);
        } else {
            if (z == 0u) {
                decode_one_slice(br, 0u, shift, imp_a, emit);
            } else {
                skip_one_slice(br, imp_a);
                decode_one_slice(br, 1u, shift, imp_a, emit);
            }
        }
    }

    // ---- Queries at k_min (Wave-1 Count + FastL3v2 Batched AVX2 Locate!) ----
    inline U64 count_both(U64 q) const {
        if (w1.offsets.count == 0) return 0;
        U64 r = rev64(q, cfg.k_min);
        U32 q_is_rc = (r < q) ? 1u : 0u;
        U64 cq = q_is_rc ? r : q;
        U64 rcq = q_is_rc ? q : r;
        MinInfo mi = minimizer64_fast(cq, rcq);
        U64 h = w1.perm_anc(mi.anc);
        size_t b = size_t(h >> w1.bkt_shift);
        U64 off_e0 = w1.offsets.at(b);
        if (off_e0 & 1ULL) {
            size_t ai = w1.find_hv_anc(mi.anc);
            if (ai != SIZE_MAX) return count_heavy_at_w1(ai, cq, rcq, mi);
        }
        U64 lo = off_e0 >> 1, end = w1.offsets.at(b + 1) >> 1;
        if (lo == end) return 0;
        __builtin_prefetch(&w1.flat_fps[size_t(lo)], 0, 1);
        __builtin_prefetch(w1.light_slots.word_ptr(size_t(lo)), 0, 1);
        U64 fp_lo = 0, fp_hi = 0;
        if (!w1.find_fp_range(lo, end, uint8_t((h >> w1.fp_shift) & 0xFFULL), fp_lo, fp_hi)) return 0;

        const U32 rev_sh = w1.win - 1u - mi.phase;
        const U64 n = fp_hi - fp_lo;
        if (n == 1) return verify_slot_count_w1(w1.light_slots.at(size_t(fp_lo)), cq, rcq, mi, rev_sh);
        U64 tot = 0;
        const U32 nt = w1.leg.n_tiles;
        for (U64 base = fp_lo; base < fp_hi; base += 8) {
            U64 nb = std::min<U64>(8, fp_hi - base);
            U64 slots[8];
            for (U64 k = 0; k < nb; ++k) {
                slots[k] = w1.light_slots.at(size_t(base + k));
                U32 id = U32(slots[k] >> w1.pos_shift);
                if (id < nt) prefetch_tile_meta_only(id);
            }
            for (U64 k = 0; k < nb; ++k) tot += verify_slot_count_w1(slots[k], cq, rcq, mi, rev_sh);
        }
        return tot;
    }

    // FastL3v2: 8-tile batched decode with Stage-2.5 landmark prefetch, 1-load peek57(), 8x unrolled anc_tab + AVX2/NT stores
    template <bool UseNT>
    static inline void store_8_hits(Hit* __restrict dst, const Hit h[8]) {
#if defined(__AVX2__)
        if constexpr (UseNT) {
            if ((reinterpret_cast<uintptr_t>(dst) & 31u) == 0u) {
                __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(h));
                __m256i v1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(reinterpret_cast<const uint8_t*>(h) + 32));
                __m256i v2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(reinterpret_cast<const uint8_t*>(h) + 64));
                _mm256_stream_si256(reinterpret_cast<__m256i*>(dst), v0);
                _mm256_stream_si256(reinterpret_cast<__m256i*>(reinterpret_cast<uint8_t*>(dst) + 32), v1);
                _mm256_stream_si256(reinterpret_cast<__m256i*>(reinterpret_cast<uint8_t*>(dst) + 64), v2);
                return;
            }
        }
        __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(h));
        __m256i v1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(reinterpret_cast<const uint8_t*>(h) + 32));
        __m256i v2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(reinterpret_cast<const uint8_t*>(h) + 64));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst), v0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(reinterpret_cast<uint8_t*>(dst) + 32), v1);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(reinterpret_cast<uint8_t*>(dst) + 64), v2);
#else
        std::memcpy(dst, h, 8 * sizeof(Hit));
#endif
    }

    template <bool UseNT>
    inline Hit* decode_one_slice_fast(FastBR57& br, U32 tile_rc, int64_t shift, U32 st, U32 imp_a, Hit* __restrict dst) const {
        const U32 hb = hap_bits, pb = pos_bits;
        const U64 hmask = (1ULL << hb) - 1ULL, pmask_only = (1ULL << pb) - 1ULL;
        if (br.get_bits(1) == 0) {
            if (br.get_bits(1) == 0) {
                U32 cnt = U32(br.get_gamma());
                if (__builtin_expect(hb + pb <= 57u, 1)) {
                    const U32 totb = hb + pb;
                    for (U32 i = 0; i < cnt; ++i) {
                        U64 wd = br.peek57();
                        br.bit += totb;
                        U32 h = U32(wd & hmask);
                        U32 p = U32((wd >> hb) & pmask_only);
                        *dst++ = Hit{h, U32(int64_t(p) + shift), st};
                    }
                } else {
                    for (U32 i = 0; i < cnt; ++i) {
                        U32 h = U32(br.get_bits(hb));
                        U32 p = U32(br.get_bits(pb));
                        *dst++ = Hit{h, U32(int64_t(p) + shift), st};
                    }
                }
            } else {
                const int64_t P0 = int64_t(br.get_gamma());
                const U32 nh = U32(br.get_gamma()) + 1u;
                const U32 rb = (P0 == 0) ? U32(br.get_bits(5)) : 0u;
                const U64 rb_mask = (rb > 0) ? ((1ULL << rb) - 1ULL) : 0ULL;
                U32 h = 0;
                for (U32 hi = 0; hi < nh; ++hi) {
                    h += U32(br.get_gamma());
                    int64_t ps = int64_t(br.get_bits(pb)) + shift;
                    *dst++ = Hit{h, U32(ps), st};
                    if (P0 > 0) {
                        U32 nops = U32(br.get_gamma());
                        for (U32 op = 0; op < nops; ++op) {
                            U64 wd = br.peek57();
                            if ((wd & 1ULL) == 0ULL) {
                                br.bit += 1u;
                                U32 rlen = U32(br.get_gamma()) + 1u;
                                U32 j = 0;
                                if constexpr (UseNT) {
                                    while (j < rlen && (reinterpret_cast<uintptr_t>(dst) & 31u) != 0u) {
                                        ps += P0; *dst++ = Hit{h, U32(ps), st}; ++j;
                                    }
                                }
                                Hit tmp8[8];
                                for (; j + 8u <= rlen; j += 8u) {
                                    tmp8[0] = Hit{h, U32(ps + P0), st};
                                    tmp8[1] = Hit{h, U32(ps + 2 * P0), st};
                                    tmp8[2] = Hit{h, U32(ps + 3 * P0), st};
                                    tmp8[3] = Hit{h, U32(ps + 4 * P0), st};
                                    tmp8[4] = Hit{h, U32(ps + 5 * P0), st};
                                    tmp8[5] = Hit{h, U32(ps + 6 * P0), st};
                                    tmp8[6] = Hit{h, U32(ps + 7 * P0), st};
                                    tmp8[7] = Hit{h, U32(ps + 8 * P0), st};
                                    ps += 8 * P0;
                                    store_8_hits<UseNT>(dst, tmp8);
                                    dst += 8;
                                }
                                for (; j < rlen; ++j) { ps += P0; *dst++ = Hit{h, U32(ps), st}; }
                            } else if ((wd & 2ULL) == 0ULL) {
                                br.bit += 2u;
                                int64_t q = int64_t(br.get_gamma()) + 2LL;
                                ps += q * P0;
                                *dst++ = Hit{h, U32(ps), st};
                            } else {
                                br.bit += 2u;
                                int64_t q = int64_t(br.get_gamma());
                                int64_t rem = br.get_svar();
                                ps += q * P0 + rem;
                                *dst++ = Hit{h, U32(ps), st};
                            }
                        }
                    } else {
                        U32 mg = U32(br.get_gamma());
                        for (U32 gi = 0; gi < mg; ++gi) {
                            U64 wd = br.peek57();
                            U32 z = U32(std::countr_zero(wd));
                            U64 q, rem;
                            if (__builtin_expect(2u * z + 1u + rb <= 57u, 1)) {
                                U64 m = (1ULL << z) - 1ULL;
                                q = ((wd >> (z + 1u)) & m) + m;
                                rem = (rb > 0) ? ((wd >> (2u * z + 1u)) & rb_mask) : 0ULL;
                                br.bit += 2u * z + 1u + rb;
                            } else {
                                q = br.get_gamma();
                                rem = (rb > 0) ? br.get_bits(rb) : 0ULL;
                            }
                            ps += int64_t(((q << rb) | rem) + 1ULL);
                            *dst++ = Hit{h, U32(ps), st};
                        }
                    }
                    ++h;
                }
            }
            return dst;
        }
        U32 nb = U32(br.get_gamma()) + 1u;
        const U32 pshift = pb + 1u;
        const U64 pmask = anc_pos_mask;
        const U32 ew = anc_tab.width;
        const U64 emask = anc_tab.val_mask;
        const uint8_t* __restrict abytes = reinterpret_cast<const uint8_t*>(anc_tab.words.data());

        auto emit_span = [&](U64 bit, U32 count, int64_t d) {
            if (__builtin_expect(ew <= 57u, 1)) {
                U32 i = 0;
                if constexpr (UseNT) {
                    while (i < count && (reinterpret_cast<uintptr_t>(dst) & 31u) != 0u) {
                        U64 raw; std::memcpy(&raw, abytes + (bit >> 3), 8);
                        U64 ent = (raw >> (bit & 7u)) & emask;
                        *dst++ = Hit{U32(ent >> pshift), U32(int64_t((ent & pmask) >> 1) + d), st};
                        bit += ew; ++i;
                    }
                }
                Hit tmp8[8];
                for (; i + 8u <= count; i += 8u) {
                    if (i + 40u <= count) __builtin_prefetch(abytes + ((bit + 32ULL * ew) >> 3), 0, 0);
#define CT_FL3_LOAD1(k) do { \
    U64 raw; std::memcpy(&raw, abytes + (bit >> 3), 8); \
    U64 ent = (raw >> (bit & 7u)) & emask; \
    tmp8[k] = Hit{U32(ent >> pshift), U32(int64_t((ent & pmask) >> 1) + d), st}; \
    bit += ew; \
} while (0)
                    CT_FL3_LOAD1(0); CT_FL3_LOAD1(1); CT_FL3_LOAD1(2); CT_FL3_LOAD1(3);
                    CT_FL3_LOAD1(4); CT_FL3_LOAD1(5); CT_FL3_LOAD1(6); CT_FL3_LOAD1(7);
#undef CT_FL3_LOAD1
                    store_8_hits<UseNT>(dst, tmp8);
                    dst += 8;
                }
                for (; i < count; ++i, bit += ew) {
                    U64 raw; std::memcpy(&raw, abytes + (bit >> 3), 8);
                    U64 ent = (raw >> (bit & 7u)) & emask;
                    *dst++ = Hit{U32(ent >> pshift), U32(int64_t((ent & pmask) >> 1) + d), st};
                }
            } else {
                size_t idx0 = size_t(bit / ew);
                for (U32 i = 0; i < count; ++i) {
                    U64 ent = anc_tab.at(idx0 + i);
                    *dst++ = Hit{U32(ent >> pshift), U32(int64_t((ent & pmask) >> 1) + d), st};
                }
            }
        };

        auto emit_r_range = [&](size_t a_base, U32 sr, U32 r0, U32 r_end, int64_t tot_off) {
            if (r0 < sr) {
                U32 e0 = std::min(r_end, sr);
                int64_t d0 = ((tile_rc == 0u) ? tot_off : -tot_off) + shift;
                emit_span(U64(a_base + r0) * ew, e0 - r0, d0);
            }
            if (r_end > sr) {
                U32 s1 = std::max(r0, sr);
                int64_t d1 = ((tile_rc == 1u) ? tot_off : -tot_off) + shift;
                emit_span(U64(a_base + s1) * ew, r_end - s1, d1);
            }
        };

        const U32 k_off = m1_k_off();
        for (U32 bi = 0; bi < nb; ++bi) {
            U32 a = (bi == 0 && imp_a < M) ? ((br.get_bits(1) == 1) ? imp_a : U32(br.get_bits(anc_bits))) : U32(br.get_bits(anc_bits));
            const size_t a_base = size_t(anc_starts[a]);
            const U32 K_a = U32(anc_starts[a + 1] - anc_starts[a]);
            const U32 sr = ab[a].split_r;
            U64 q_off = br.get_gamma();
            U64 rem_off = (k_off > 0) ? br.get_bits(k_off) : 0ULL;
            U64 zz_off = (q_off << k_off) | rem_off;
            int64_t base_off = int64_t((zz_off >> 1) ^ (~(zz_off & 1ULL) + 1ULL));
            if (br.get_bits(1) == 1) {
                if (br.get_bits(1) == 1) {
                    emit_r_range(a_base, sr, 0u, K_a, base_off);
                } else {
                    U32 is_comp = U32(br.get_bits(1));
                    U32 r0 = U32(br.get_gamma());
                    U32 len = U32(br.get_gamma()) + 1u;
                    if (!is_comp) {
                        emit_r_range(a_base, sr, r0, r0 + len, base_off);
                    } else {
                        if (r0 > 0) emit_r_range(a_base, sr, 0u, r0, base_off);
                        U32 r2 = r0 + len;
                        if (r2 < K_a) emit_r_range(a_base, sr, r2, K_a, base_off);
                    }
                }
            } else {
                U32 nr = U32(br.get_gamma()) + 2u;
                U32 all_dev0 = U32(br.get_bits(1));
                U32 kg = 0, kl = 0;
                if (nr >= 4u) { kg = U32(br.get_bits(3)); kl = U32(br.get_bits(3)); }
                U32 r = 0;
                for (U32 i = 0; i < nr; ++i) {
                    U64 qg = br.get_gamma();
                    U64 rg = kg ? br.get_bits(kg) : 0ULL;
                    r += U32((qg << kg) | rg) + ((all_dev0 && i > 0) ? 1u : 0u);
                    U64 ql = br.get_gamma();
                    U64 rl = kl ? br.get_bits(kl) : 0ULL;
                    U32 len = U32((ql << kl) | rl) + 1u;
                    int64_t tot_off = base_off + ((!all_dev0 && br.get_bits(1)) ? br.get_svar() : 0);
                    emit_r_range(a_base, sr, r, r + len, tot_off);
                    r += len;
                }
            }
        }
        U32 nfb = U32(br.get_gamma());
        for (U32 i = 0; i < nfb; ++i) {
            U32 h = U32(br.get_bits(hb));
            U32 p = U32(br.get_bits(pb));
            *dst++ = Hit{h, U32(int64_t(p) + shift), st};
        }
        return dst;
    }

    template <bool SortedMode>
    inline void drain_tile_batch_fast(const std::array<U32, 3>* batch, size_t n, FastRawBuf<Hit>& out) const {
        if (n == 0) return;
        U32 vs_arr[8], occ_arr[8], imp_arr[8];
        U64 bo_arr[8];
        U64 tot_occ = 0;
        for (size_t i = 0; i < n; ++i) prefetch_tile_meta_and_bo(batch[i][0]);
        for (size_t i = 0; i < n; ++i) {
            U64 bb;
            get_tile_meta_and_bo(batch[i][0], bb, vs_arr[i], occ_arr[i], bo_arr[i]);
            imp_arr[i] = tile_implied_anc(batch[i][0]);
            __builtin_prefetch(&stream[size_t(bo_arr[i] >> 6)], 0, 1);
            tot_occ += occ_arr[i];
        }
        if (n >= 2 && M > 0) {
            U32 a0_arr[8];
            const U32 ew = anc_tab.width;
            const uint8_t* abytes = reinterpret_cast<const uint8_t*>(anc_tab.words.data());
            for (size_t i = 0; i < n; ++i) {
                FastBR57 br{reinterpret_cast<const uint8_t*>(stream.data()), size_t(bo_arr[i])};
                if (br.get_bits(1) == 1) (void)br.get_bits(1);
                if (br.get_bits(1) == 1) {
                    (void)br.get_gamma();
                    a0_arr[i] = (imp_arr[i] < M) ? ((br.get_bits(1) == 1) ? imp_arr[i] : U32(br.get_bits(anc_bits))) : U32(br.get_bits(anc_bits));
                    __builtin_prefetch(&anc_starts[a0_arr[i]], 0, 1);
                    __builtin_prefetch(&ab[a0_arr[i]], 0, 1);
                } else a0_arr[i] = UINT32_MAX;
            }
            for (size_t i = 0; i < n; ++i) {
                if (a0_arr[i] != UINT32_MAX) {
                    U64 bit0 = anc_starts[a0_arr[i]] * ew;
                    __builtin_prefetch(abytes + (bit0 >> 3), 0, 1);
                }
            }
        }
        out.reserve_extra(size_t(tot_occ));
        Hit* dst = out.data + out.len;
        bool used_nt = false;
        const uint8_t* sbytes = reinterpret_cast<const uint8_t*>(stream.data());
        for (size_t i = 0; i < n; ++i) {
            FastBR57 br{sbytes, size_t(bo_arr[i])};
            int64_t sh0 = int64_t(batch[i][1]);
            int64_t sh1 = int64_t(vs_arr[i]) - 1LL - sh0;
            U32 st = batch[i][2];
            U32 imp_a = imp_arr[i];
            bool do_nt = (!SortedMode) && (occ_arr[i] > 16384u);
            if (do_nt) used_nt = true;
            if (br.get_bits(1) == 0) {
                dst = do_nt ? decode_one_slice_fast<true>(br, 0u, sh0, st, imp_a, dst)
                            : decode_one_slice_fast<false>(br, 0u, sh0, st, imp_a, dst);
            } else if (br.get_bits(1) == 0) {
                dst = do_nt ? decode_one_slice_fast<true>(br, 1u, sh1, st ^ 1u, imp_a, dst)
                            : decode_one_slice_fast<false>(br, 1u, sh1, st ^ 1u, imp_a, dst);
            } else {
                dst = do_nt ? decode_one_slice_fast<true>(br, 0u, sh0, st, imp_a, dst)
                            : decode_one_slice_fast<false>(br, 0u, sh0, st, imp_a, dst);
                dst = do_nt ? decode_one_slice_fast<true>(br, 1u, sh1, st ^ 1u, imp_a, dst)
                            : decode_one_slice_fast<false>(br, 1u, sh1, st ^ 1u, imp_a, dst);
            }
        }
#if defined(__AVX2__)
        if (used_nt) _mm_sfence();
#else
        (void)used_nt;
#endif
        out.len = size_t(dst - out.data);
    }

    template <bool SortedMode = false>
    inline void find_both_impl(U64 q, FastRawBuf<Hit>& out) const {
        std::array<U32, 3> batch[8];
        size_t nb = 0;
        for_each_tile_hit(q, [&](U32 id, U32 x, U32 st) -> bool {
            batch[nb++] = {id, x, st};
            if (nb == 8u) { drain_tile_batch_fast<SortedMode>(batch, nb, out); nb = 0; }
            return true;
        });
        if (nb > 0) drain_tile_batch_fast<SortedMode>(batch, nb, out);
    }

    inline void find_both(U64 q, FastRawBuf<Hit>& out) const { find_both_impl<false>(q, out); }
    inline void find_both_sorted_hint(U64 q, FastRawBuf<Hit>& out) const { find_both_impl<true>(q, out); }

    inline void find_tiles_both(U64 q, int32_t read_pos, std::vector<TileHit>& out) const {
        for_each_tile_hit(q, [&](U32 id, U32 x, U32 st) -> bool {
            int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
            out.push_back({td, id, st});
            return true;
        });
    }

    template <typename EmitFn>
    inline void emit_chain_votes(U32 id, int64_t td, U32 st, U32 weight, EmitFn&& emit) const {
        U32 vs = tile_valid_starts(id);
        for_each_tile_slices(id, td, int64_t(vs) - 1LL - td,
            [&](U32 h, int64_t d) { emit(h, d, st, weight); },
            [&](U32 h, int64_t d) { emit(h, d, st ^ 1u, weight); });
    }

    template <typename EmitFn>
    inline void vote_read(std::string_view read, U32 seed_step, U64 F_max,
                          std::vector<TileHit>& scratch_th, EmitFn&& emit) const {
        scratch_th.clear();
        if (w1.offsets.count == 0 || read.size() < cfg.k_min || seed_step == 0) return;
        const U32 k = cfg.k_min;
        const U64 kmask = (U64(1) << (2u * k)) - 1ULL;
        U64 q = 0;
        U32 valid = 0;
        for (size_t i = 0; i < read.size(); ++i) {
            int c = base4_safe(read[i]);
            if (c < 0) { valid = 0; q = 0; continue; }
            q = ((q << 2) | U64(c)) & kmask;
            if (valid < k) ++valid;
            if (valid < k) continue;
            size_t p = i + 1 - k;
            if (p % seed_step != 0) continue;
            const size_t mark = scratch_th.size();
            U64 occ = 0;
            bool ok = for_each_tile_hit(q, [&](U32 id, U32 x, U32 st) -> bool {
                occ += tile_occ_cnt(id);
                if (occ > F_max) return false;
                int64_t td = (st == 0) ? (int64_t(x) - int64_t(p)) : (int64_t(x) + int64_t(p));
                scratch_th.push_back({td, id, st});
                return true;
            }, F_max);
            if (!ok || occ > F_max) scratch_th.resize(mark);
        }
        if (scratch_th.empty()) return;
        std::sort(scratch_th.begin(), scratch_th.end(), [](const TileHit& a, const TileHit& b) {
            if (a.id != b.id) return a.id < b.id;
            if (a.diag != b.diag) return a.diag < b.diag;
            return a.strand < b.strand;
        });
        for (size_t i = 0; i < scratch_th.size(); ) {
            size_t j = i + 1;
            while (j < scratch_th.size() &&
                   scratch_th[j].id == scratch_th[i].id &&
                   scratch_th[j].diag == scratch_th[i].diag &&
                   scratch_th[j].strand == scratch_th[i].strand) {
                ++j;
            }
            emit_chain_votes(scratch_th[i].id, scratch_th[i].diag, scratch_th[i].strand,
                             U32(j - i), emit);
            i = j;
        }
    }

    // Exact 12-byte O(1) stamp-indexed top-1 haplotype caller over vote_read()
    inline std::pair<U32, std::vector<U32>> vote_top1(std::string_view read, U32 seed_step, U64 F_max,
                                                      DirectVoteScratch& sc) const {
        if (read.size() >= (1ULL << 30)) throw std::runtime_error("read length >= 2^30 in vote_top1");
        if (sc.tab.size() < n_runs) sc.tab.assign(n_runs, {});
        if (++sc.cur_stmp == 0) {
            for (auto& sl : sc.tab) sl.stmp = 0;
            sc.cur_stmp = 1;
        }
        const U32 stmp = sc.cur_stmp;
        sc.touched.clear();
        sc.ovf.clear();
        vote_read(read, seed_step, F_max, sc.th, [&](U32 h, int64_t d, U32 st, U32 w) {
            if (d < -DirectVoteScratch::DIAG_BIAS || d >= 3LL * DirectVoteScratch::DIAG_BIAS) {
                throw std::runtime_error("vote_top1 diagonal out of packable range");
            }
            auto& sl = sc.tab[h];
            U32 sb = st & 1u;
            U32 du = U32(d + DirectVoteScratch::DIAG_BIAS);
            if (sl.stmp != stmp) {
                sl.stmp = stmp;
                sl.diag = du;
                sl.sc_st = (sb << DirectVoteScratch::ST_SHIFT) | w;
                sc.touched.push_back(h);
            } else if ((sl.sc_st >> DirectVoteScratch::ST_SHIFT) == sb && sl.diag == du) {
                sl.sc_st += w;
            } else {
                U32 cur_st = sl.sc_st >> DirectVoteScratch::ST_SHIFT;
                if (cur_st < 2u) {
                    sc.ovf.emplace_back(pack_vote_key(h, int64_t(sl.diag) - DirectVoteScratch::DIAG_BIAS, cur_st),
                                        sl.sc_st & DirectVoteScratch::SC_MASK);
                    sl.sc_st = (2u << DirectVoteScratch::ST_SHIFT);
                }
                sc.ovf.emplace_back(pack_vote_key(h, d, sb), w);
            }
        });
        if (!sc.ovf.empty()) {
            std::sort(sc.ovf.begin(), sc.ovf.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            for (size_t i = 0; i < sc.ovf.size(); ) {
                U64 k0 = sc.ovf[i].first;
                U32 tw = sc.ovf[i].second;
                ++i;
                while (i < sc.ovf.size() && sc.ovf[i].first == k0) { tw += sc.ovf[i].second; ++i; }
                U32 h = U32(k0 >> 33);
                U32 cur_sc = sc.tab[h].sc_st & DirectVoteScratch::SC_MASK;
                if (tw > cur_sc) sc.tab[h].sc_st = (2u << DirectVoteScratch::ST_SHIFT) | tw;
            }
        }
        U32 max_sc = 0;
        for (U32 h : sc.touched) {
            U32 s = sc.tab[h].sc_st & DirectVoteScratch::SC_MASK;
            if (s > max_sc) max_sc = s;
        }
        std::vector<U32> winners;
        if (max_sc > 0) {
            for (U32 h : sc.touched) {
                if ((sc.tab[h].sc_st & DirectVoteScratch::SC_MASK) == max_sc) winners.push_back(h);
            }
            std::sort(winners.begin(), winners.end());
        }
        return {max_sc, winners};
    }

    // ---- Streaming Variable-Length Count & Locate (ANY l >= k_min, odd or even) ----
    static inline bool pack_pattern_2bit(std::string_view P, std::vector<U64>& fwd_w, std::vector<U64>& rc_w) {
        size_t l = P.size();
        size_t nw = (l + 31) / 32 + 2;
        fwd_w.assign(nw, 0ULL);
        rc_w.assign(nw, 0ULL);
        for (size_t i = 0; i < l; ++i) {
            int b = base4_safe(P[i]);
            if (b < 0) return false;
            fwd_w[i >> 5] |= U64(b) << (62u - 2u * U32(i & 31));
            size_t ri = l - 1 - i;
            rc_w[ri >> 5] |= U64(3 ^ b) << (62u - 2u * U32(ri & 31));
        }
        return true;
    }

    static inline U64 extract_2bit(const std::vector<U64>& w, size_t at, U32 len) {
        if (len == 0) return 0ULL;
        size_t pos = at >> 5;
        unsigned shift = unsigned(2u * (at & 31u));
#if defined(__SIZEOF_INT128__)
        using U128 = unsigned __int128;
        U64 top = U64(((U128(w[pos]) << 64) | w[pos + 1]) >> (64u - shift));
        return top >> (64u - 2u * len);
#else
        U64 v = w[pos] << shift;
        if (shift > 64u - 2u * len) v |= w[pos + 1] >> (64u - shift);
        return v >> (64u - 2u * len);
#endif
    }

    inline bool match_tile_overlap(U32 id, U64 bb, U32 tlen, int64_t s0, const std::vector<U64>& qw, U32 l,
                                   U32& q_ov_lo, U32& q_ov_hi) const {
        int64_t qlo = std::max<int64_t>(0, -s0);
        int64_t qhi = std::min<int64_t>(l, int64_t(tlen) - s0);
        if (qhi <= qlo) return false;
        U32 rem = U32(qhi - qlo);
        U32 qp = U32(qlo);
        U32 tp = U32(s0 + qlo);
        while (rem > 0) {
            U32 chunk = std::min<U32>(rem, 32u);
            if (bits_at_raw(bb + tp, chunk) != extract_2bit(qw, qp, chunk)) return false;
            qp += chunk;
            tp += chunk;
            rem -= chunk;
        }
        q_ov_lo = U32(qlo);
        q_ov_hi = U32(qhi);
        (void)id;
        return true;
    }

    // ---- Zero-Byte Exact Short-Pattern Queries (19 <= l <= 30 on k=31, w=13) via Centered mod6 Pruning ----
    template <bool EmitHits>
    U64 query_short_impl(std::string_view P, FastRawBuf<Hit>* out_hits, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        const U32 l = U32(P.size());
        if (cfg.k_min != 31u || cfg.window != 13u || l < 19u || l >= 31u)
            throw std::invalid_argument("short query requires k_min=31, window=13, 19 <= l <= 30");
        U64 fwd_Q = 0;
        for (U32 i = 0; i < l; ++i) {
            int b = base4_safe(P[i]);
            if (b < 0) { if (stats) ++stats->zero_early_exits; return 0; }
            fwd_Q = (fwd_Q << 2) | U64(b);
        }
        const U64 rc_Q = rev64(fwd_Q, l);
        const U64 l_mask = (U64(1) << (2u * l)) - 1ULL;
        const U32 Lp = (31u - l) / 2u;
        const U32 Rp = 31u - l - Lp;
        const auto& lut = mod6_lut();
        constexpr U32 m_len = 19u, win = 13u;
        constexpr U64 m_mask = (1ULL << (2u * m_len)) - 1ULL;

        sc.short_cands.clear();
        auto gen_side = [&](U64 Q, U32 cur_Lp, U32 cur_Rp, uint8_t pat_is_rc) {
            U32 best_x_in = cur_Lp, best_h_in = UINT32_MAX;
            for (U32 x = cur_Lp; x <= cur_Lp + l - 6u; ++x) {
                U32 hx = lut[size_t((Q >> (2u * (cur_Lp + l - (x + 6u)))) & 4095ULL)];
                if (hx < best_h_in) { best_h_in = hx; best_x_in = x; }
            }
            auto push19 = [&](U64 f19, U32 phase) {
                U64 r19 = rev64(f19, m_len);
                U64 anc = (r19 < f19) ? r19 : f19;
                sc.short_cands.push_back({anc, uint8_t(phase), uint8_t(r19 < f19 ? 1u : 0u), pat_is_rc});
            };
            // Case A: interior winner best_x_in
            {
                U32 ph = (best_x_in >= win) ? (best_x_in - win) : best_x_in;
                U32 need_L = (ph < cur_Lp) ? (cur_Lp - ph) : 0u;
                U32 need_R = (ph + m_len > cur_Lp + l) ? (ph + m_len - (cur_Lp + l)) : 0u;
                if (need_L == 0u && need_R == 0u) {
                    push19((Q >> (2u * (cur_Lp + l - (ph + m_len)))) & m_mask, ph);
                } else if (need_L > 0u) {
                    U32 known = m_len - need_L;
                    U64 q_pfx = (Q >> (2u * (l - known))) & ((1ULL << (2u * known)) - 1ULL);
                    U32 lim = 1u << (2u * need_L);
                    for (U32 u = 0; u < lim; ++u) {
                        U64 f19 = (U64(u) << (2u * known)) | q_pfx;
                        bool beaten = false;
                        for (U32 bx = ph; bx < cur_Lp; ++bx) {
                            if (lut[size_t((f19 >> (2u * (ph + m_len - (bx + 6u)))) & 4095ULL)] <= best_h_in) { beaten = true; break; }
                        }
                        if (!beaten) push19(f19, ph);
                    }
                } else {
                    U32 known = m_len - need_R;
                    U64 q_sfx = Q & ((1ULL << (2u * known)) - 1ULL);
                    U32 lim = 1u << (2u * need_R);
                    for (U32 v = 0; v < lim; ++v) {
                        U64 f19 = (q_sfx << (2u * need_R)) | U64(v);
                        bool beaten = false;
                        for (U32 bx = cur_Lp + l - 5u; bx <= ph + m_len - 6u; ++bx) {
                            if (lut[size_t((f19 >> (2u * (ph + m_len - (bx + 6u)))) & 4095ULL)] < best_h_in) { beaten = true; break; }
                        }
                        if (!beaten) push19(f19, ph);
                    }
                }
            }
            // Case B: left-boundary 6-mer wins
            for (U32 x = 0; x < cur_Lp; ++x) {
                U32 need_L = cur_Lp - x, known = m_len - need_L;
                U64 q_pfx = (Q >> (2u * (l - known))) & ((1ULL << (2u * known)) - 1ULL);
                U32 lim = 1u << (2u * need_L);
                for (U32 u = 0; u < lim; ++u) {
                    U64 f19 = (U64(u) << (2u * known)) | q_pfx;
                    U32 hx = lut[size_t((f19 >> (2u * (m_len - 6u))) & 4095ULL)];
                    if (hx > best_h_in) continue;
                    bool beaten = false;
                    for (U32 bx = x + 1u; bx < cur_Lp; ++bx) {
                        if (lut[size_t((f19 >> (2u * (x + m_len - (bx + 6u)))) & 4095ULL)] < hx) { beaten = true; break; }
                    }
                    if (!beaten) push19(f19, x);
                }
            }
            // Case C: right-boundary 6-mer wins
            for (U32 x = cur_Lp + l - 5u; x <= 25u; ++x) {
                U32 ph = x - win, need_R = (x + 6u) - (cur_Lp + l), known = m_len - need_R;
                U64 q_sfx = Q & ((1ULL << (2u * known)) - 1ULL);
                U32 lim = 1u << (2u * need_R);
                for (U32 v = 0; v < lim; ++v) {
                    U64 f19 = (q_sfx << (2u * need_R)) | U64(v);
                    U32 hx = lut[size_t(f19 & 4095ULL)];
                    if (hx >= best_h_in) continue;
                    bool beaten = false;
                    for (U32 bx = cur_Lp + l - 5u; bx < x; ++bx) {
                        if (lut[size_t((f19 >> (2u * (ph + m_len - (bx + 6u)))) & 4095ULL)] <= hx) { beaten = true; break; }
                    }
                    if (!beaten) push19(f19, ph);
                }
            }
            (void)cur_Rp;
        };

        gen_side(fwd_Q, Lp, Rp, 0u);
        gen_side(rc_Q,  Rp, Lp, 1u);
        std::sort(sc.short_cands.begin(), sc.short_cands.end());
        sc.short_cands.erase(std::unique(sc.short_cands.begin(), sc.short_cands.end()), sc.short_cands.end());

        U64 total = 0;
        const U32 nt = w1.leg.n_tiles;
        auto emit_tile_occ = [&](U32 tid, U32 x0, U32 d, uint8_t pat_is_rc) {
            if constexpr (!EmitHits) {
                total += tile_occ_cnt(tid);
            } else {
                U32 vs = tile_valid_starts(tid);
                U32 out_st_z0 = d ^ U32(pat_is_rc);
                int64_t sh_z0 = (out_st_z0 == 0u) ? (int64_t(x0) + int64_t(Lp)) : (int64_t(x0) + int64_t(Rp));
                int64_t sh_z1 = (out_st_z0 == 0u) ? (int64_t(vs - 1u - x0) + int64_t(Rp)) : (int64_t(vs - 1u - x0) + int64_t(Lp));
                U32 occ = tile_occ_cnt(tid);
                Hit* dst = out_hits->reserve_append(occ);
                for_each_tile_slices(tid, sh_z0, sh_z1,
                    [&](U32 h, int64_t p) { *dst++ = Hit{h, U32(p), out_st_z0}; },
                    [&](U32 h, int64_t p) { *dst++ = Hit{h, U32(p), out_st_z0 ^ 1u}; });
                total += occ;
            }
        };

        auto process_slot = [&](U64 slot, const VarLenScratch::ShortCand& ca) {
            U32 sb = U32(slot & 1ULL), d = sb ^ U32(ca.q_mdir);
            U32 mp = U32((slot >> 1) & w1.pos_mask);
            U32 sh = d ? (12u - U32(ca.phase)) : U32(ca.phase);
            if (mp < sh) return;
            U32 x0 = mp - sh;
            U32 id = U32(slot >> w1.pos_shift);
            U32 rid = id;
            U64 s0 = 0, s1 = 0, occ = 0;
            bool is_z = false, is_d = false;
            if (id >= nt) {
                U32 g = id - nt;
                if (g < w1.leg.n_zleg) { is_z = true; w1.leg.get_zmeta(g, s0, s1, occ); rid = U32(w1.leg.zleg_members.at(size_t(s0))); }
                else { is_d = true; w1.leg.get_dmeta(g - w1.leg.n_zleg, s0, s1, occ); rid = U32(w1.leg.dleg_members.at(size_t(s0)) >> 9); }
            }
            U64 bb; U32 vs, tocc;
            get_tile_meta(rid, bb, vs, tocc);
            if (x0 >= vs) return;
            U64 w31 = word_at_raw(bb + x0);
            const U32 cur_Lp = ca.pat_is_rc ? Rp : Lp;
            const U32 cur_Rp = ca.pat_is_rc ? Lp : Rp;
            const U64 cur_Q  = ca.pat_is_rc ? rc_Q : fwd_Q;
            const U64 cur_rc = ca.pat_is_rc ? fwd_Q : rc_Q;
            if (d == 0u) { if (((w31 >> (2u * cur_Rp)) & l_mask) != cur_Q) return; }
            else         { if (((w31 >> (2u * cur_Lp)) & l_mask) != cur_rc) return; }
            U64 rw31 = rev64(w31, 31u);
            U64 cq = d ? rw31 : w31, rcq = d ? w31 : rw31;
            if (cq >= rcq) return;
            auto mi = minimizer64_fast(cq, rcq);
            if (mi.anc != ca.anc || mi.phase != ca.phase || mi.q_mdir != ca.q_mdir) return;

            if (id < nt) { emit_tile_occ(id, x0, d, ca.pat_is_rc); }
            else if constexpr (!EmitHits) { total += occ; }
            else if (is_z) {
                emit_tile_occ(rid, x0, d, ca.pat_is_rc);
                for (U64 k = s0 + 1; k < s1; ++k) emit_tile_occ(U32(w1.leg.zleg_members.at(size_t(k))), x0, d, ca.pat_is_rc);
            } else if (is_d) {
                emit_tile_occ(rid, x0, d, ca.pat_is_rc);
                for (U64 k = s0 + 1; k < s1; ++k) {
                    U64 ent = w1.leg.dleg_members.at(size_t(k));
                    emit_tile_occ(U32(ent >> 9), U32(int(x0) + int(ent & 511ULL) - 256), d, ca.pat_is_rc);
                }
            }
        };

        for (size_t i = 0; i < sc.short_cands.size(); ) {
            U64 anc = sc.short_cands[i].anc;
            size_t j = i + 1;
            while (j < sc.short_cands.size() && sc.short_cands[j].anc == anc) ++j;
            U64 h = w1.perm_anc(anc);
            size_t b = size_t(h >> w1.bkt_shift);
            U64 a_off = w1.offsets.at(b);
            bool done_heavy = false;
            if (a_off & 1ULL) {
                size_t ai = w1.find_hv_anc(anc);
                if (ai != SIZE_MAX) {
                    done_heavy = true;
                    U32 alo = w1.anc_spans[ai].a_lo, ahi = w1.anc_spans[ai + 1].a_lo;
                    for (U32 s = alo; s < ahi; ++s) {
                        U64 slot = w1.anc_slots.at(s);
                        for (size_t k = i; k < j; ++k) process_slot(slot, sc.short_cands[k]);
                    }
                }
            }
            if (!done_heavy) {
                U64 lo = a_off >> 1, hi = w1.offsets.at(b + 1) >> 1, l_idx = 0, r_idx = 0;
                if (lo < hi && w1.find_fp_range(lo, hi, uint8_t((h >> w1.fp_shift) & 0xFFULL), l_idx, r_idx)) {
                    for (U64 s = l_idx; s < r_idx; ++s) {
                        U64 slot = w1.light_slots.at(size_t(s));
                        for (size_t k = i; k < j; ++k) process_slot(slot, sc.short_cands[k]);
                    }
                }
            }
            i = j;
        }
        total += run_caps.scan_uncovered<EmitHits>(P, fwd_Q, Lp, Rp, out_hits);
        if (stats) { if (total == 0) ++stats->zero_early_exits; else ++stats->single_tile_only; }
        return total;
    }

    // Filtered Mode-1 slice decoder for V5A (l >= 256): skips entire landmark blocks via AncBounds + hap_bits + pos_bins!
    template <typename EmitFn>
    inline void for_each_slice_filtered_v5a(U32 id, U32 target_rc, int64_t shift,
                                            const std::vector<U64>& hap_bits, const U64 pos_bins[4],
                                            U32 h_min, U32 h_max, U32 sp_min, U32 sp_max, EmitFn&& emit) const {
        const U32 imp_a = tile_implied_anc(id);
        CladeBitReader br{stream.data(), size_t(tile_bit_off(id))};
        auto check_emit = [&](U32 h, int64_t sp) {
            if (sp < 0) return;
            U32 usp = U32(sp);
            if (h < h_min || h > h_max || usp < sp_min || usp > sp_max) return;
            if (!((hap_bits[h >> 6] >> (h & 63u)) & 1ULL)) return;
            U32 b = std::min<U32>(255u, U32(U64(usp) >> varlen_bin_shift));
            if (!((pos_bins[b >> 6] >> (b & 63u)) & 1ULL)) return;
            emit(h, usp);
        };
        auto decode_filt = [&](U32 z) {
            if (br.get_bits(1) == 0) {
                if (br.get_bits(1) == 0) {
                    U32 cnt = U32(br.get_gamma());
                    for (U32 i = 0; i < cnt; ++i) {
                        U32 h = U32(br.get_bits(hap_bits_val()));
                        U32 p = U32(br.get_bits(pos_bits));
                        check_emit(h, int64_t(p) + shift);
                    }
                } else {
                    const int64_t P0 = int64_t(br.get_gamma());
                    const U32 nh = U32(br.get_gamma()) + 1u;
                    const U32 rb = (P0 == 0) ? U32(br.get_bits(5)) : 0u;
                    U32 h = 0;
                    for (U32 hi = 0; hi < nh; ++hi) {
                        h += U32(br.get_gamma());
                        int64_t p = int64_t(br.get_bits(pos_bits));
                        bool h_ok = (h >= h_min && h <= h_max && ((hap_bits[h >> 6] >> (h & 63u)) & 1ULL));
                        if (h_ok) check_emit(h, p + shift);
                        if (P0 > 0) {
                            U32 nops = U32(br.get_gamma());
                            for (U32 op = 0; op < nops; ++op) {
                                if (br.get_bits(1) == 0) {
                                    U32 rlen = U32(br.get_gamma()) + 1u;
                                    if (!h_ok) { p += int64_t(rlen) * P0; }
                                    else { for (U32 j = 0; j < rlen; ++j) { p += P0; check_emit(h, p + shift); } }
                                } else if (br.get_bits(1) == 0) {
                                    int64_t q = int64_t(br.get_gamma()) + 2LL;
                                    p += q * P0;
                                    if (h_ok) check_emit(h, p + shift);
                                } else {
                                    int64_t q = int64_t(br.get_gamma());
                                    int64_t rem = br.get_svar();
                                    p += q * P0 + rem;
                                    if (h_ok) check_emit(h, p + shift);
                                }
                            }
                        } else {
                            U32 mg = U32(br.get_gamma());
                            for (U32 gi = 0; gi < mg; ++gi) {
                                U64 q = br.get_gamma(), rem = rb ? br.get_bits(rb) : 0ULL;
                                p += int64_t(((q << rb) | rem) + 1ULL);
                                if (h_ok) check_emit(h, p + shift);
                            }
                        }
                        ++h;
                    }
                }
                return;
            }
            const U32 nb = U32(br.get_gamma()) + 1u;
            const U32 k_off = m1_k_off();
            const U32 pshift = pos_bits + 1u;
            const U64 pmask = anc_pos_mask;
            auto emit_run = [&](U32 a, U32 r0, U32 len, int64_t tot_off) {
                const AncBounds& bnd = ab[a];
                const size_t a_base = size_t(anc_starts[a]);
                U32 r_end = r0 + len;
                if (r0 < bnd.split_r) {
                    U32 e0 = std::min(r_end, bnd.split_r);
                    int64_t d0 = ((z == 0u) ? tot_off : -tot_off) + shift;
                    int64_t lo0 = int64_t(bnd.min_p0) + d0, hi0 = int64_t(bnd.max_p0) + d0;
                    if (hi0 >= int64_t(sp_min) && lo0 <= int64_t(sp_max)) {
                        for (U32 rr = r0; rr < e0; ++rr) {
                            U64 ent = anc_tab.at(a_base + rr);
                            check_emit(U32(ent >> pshift), int64_t((ent & pmask) >> 1) + d0);
                        }
                    }
                }
                if (r_end > bnd.split_r) {
                    U32 s1 = std::max(r0, bnd.split_r);
                    int64_t d1 = ((z == 1u) ? tot_off : -tot_off) + shift;
                    int64_t lo1 = int64_t(bnd.min_p1) + d1, hi1 = int64_t(bnd.max_p1) + d1;
                    if (hi1 >= int64_t(sp_min) && lo1 <= int64_t(sp_max)) {
                        for (U32 rr = s1; rr < r_end; ++rr) {
                            U64 ent = anc_tab.at(a_base + rr);
                            check_emit(U32(ent >> pshift), int64_t((ent & pmask) >> 1) + d1);
                        }
                    }
                }
            };
            for (U32 bi = 0; bi < nb; ++bi) {
                U32 a = (bi == 0 && imp_a < M) ? ((br.get_bits(1) == 1) ? imp_a : U32(br.get_bits(anc_bits))) : U32(br.get_bits(anc_bits));
                const U32 K_a = U32(anc_starts[a + 1] - anc_starts[a]);
                U64 q_off = br.get_gamma(), rem_off = k_off ? br.get_bits(k_off) : 0ULL;
                U64 zz_off = (q_off << k_off) | rem_off;
                int64_t base_off = int64_t((zz_off >> 1) ^ (~(zz_off & 1ULL) + 1ULL));
                if (br.get_bits(1) == 1) {
                    if (br.get_bits(1) == 1) emit_run(a, 0u, K_a, base_off);
                    else {
                        U32 is_comp = U32(br.get_bits(1));
                        U32 r0 = U32(br.get_gamma()), len = U32(br.get_gamma()) + 1u;
                        if (!is_comp) emit_run(a, r0, len, base_off);
                        else {
                            if (r0 > 0) emit_run(a, 0u, r0, base_off);
                            if (r0 + len < K_a) emit_run(a, r0 + len, K_a - (r0 + len), base_off);
                        }
                    }
                } else {
                    U32 nr = U32(br.get_gamma()) + 2u, all_dev0 = U32(br.get_bits(1));
                    U32 kg = 0, kl = 0;
                    if (nr >= 4u) { kg = U32(br.get_bits(3)); kl = U32(br.get_bits(3)); }
                    U32 r = 0;
                    for (U32 i = 0; i < nr; ++i) {
                        U64 qg = br.get_gamma(), rg = kg ? br.get_bits(kg) : 0ULL;
                        r += U32((qg << kg) | rg) + ((all_dev0 && i > 0) ? 1u : 0u);
                        U64 ql = br.get_gamma(), rl = kl ? br.get_bits(kl) : 0ULL;
                        U32 len = U32((ql << kl) | rl) + 1u;
                        int64_t tot_off = base_off + ((!all_dev0 && br.get_bits(1)) ? br.get_svar() : 0);
                        emit_run(a, r, len, tot_off);
                        r += len;
                    }
                }
            }
            U32 nfb = U32(br.get_gamma());
            for (U32 i = 0; i < nfb; ++i) {
                U32 h = U32(br.get_bits(hap_bits_val()));
                U32 p = U32(br.get_bits(pos_bits));
                check_emit(h, int64_t(p) + shift);
            }
        };
        if (br.get_bits(1) == 0) {
            if (target_rc == 0u) decode_filt(0u);
        } else if (br.get_bits(1) == 0) {
            if (target_rc == 1u) decode_filt(1u);
        } else {
            if (target_rc == 0u) decode_filt(0u);
            else { skip_one_slice(br, imp_a); decode_filt(1u); }
        }
    }
    inline U32 hap_bits_val() const { return hap_bits; }

    // Unified VarLen resolver: handles 19 <= l < k_min (short-l), l == k_min, and l > k_min (V1 <256, V5A >=256 + midpoint >=124)!
    template <bool EmitHits>
    U64 query_varlen_impl(std::string_view P, FastRawBuf<Hit>* out_hits, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        if (stats) ++stats->queries;
        if (w1.offsets.count == 0) {
            if (stats) ++stats->zero_early_exits;
            return 0;
        }
        if (P.size() >= (1ULL << 31)) throw std::invalid_argument("pattern length >= 2^31");
        const U32 l = U32(P.size());
        if (l < cfg.k_min) {
            if (cfg.k_min == 31u && cfg.window == 13u && l >= 19u) {
                return query_short_impl<EmitHits>(P, out_hits, sc, stats);
            }
            throw std::invalid_argument("pattern length < supported minimum");
        }

        if (l == cfg.k_min) {
            U64 q = 0;
            for (U32 i = 0; i < l; ++i) {
                int b = base4_safe(P[i]);
                if (b < 0) { if (stats) ++stats->zero_early_exits; return 0; }
                q = (q << 2) | U64(b);
            }
            if constexpr (!EmitHits) {
                U64 c = count_both(q);
                if (stats) { if (c == 0) ++stats->zero_early_exits; else ++stats->single_tile_only; }
                return c;
            } else {
                size_t before = out_hits->len;
                find_both(q, *out_hits);
                U64 c = U64(out_hits->len - before);
                if (stats) { if (c == 0) ++stats->zero_early_exits; else ++stats->single_tile_only; }
                return c;
            }
        }

        if (!pack_pattern_2bit(P, sc.fwd_w, sc.rc_w)) {
            if (stats) ++stats->zero_early_exits;
            return 0;
        }

        // Step 1: Adaptive tile-spanning probe cover + midpoint chimera fast-fail (l >= 124)
        sc.probes.clear();
        sc.probe_occ.clear();
        size_t np = 0;
        auto run_probe = [&](U32 pj, U32& out_min_hi, U32& out_max_lo) -> bool {
            if (sc.probe_hits.size() <= np) sc.probe_hits.emplace_back();
            auto& hits = sc.probe_hits[np];
            hits.clear();
            U64 q = extract_2bit(sc.fwd_w, pj, cfg.k_min);
            U64 occ_est = 0;
            out_min_hi = l;
            out_max_lo = 0;
            for_each_tile_hit(q, [&](U32 id, U32 x, U32 st) -> bool {
                U64 bb; U32 vs, occ;
                get_tile_meta(id, bb, vs, occ);
                U32 tlen = vs + cfg.k_min - 1;
                int64_t s0 = (st == 0) ? (int64_t(x) - int64_t(pj))
                                       : (int64_t(x) - int64_t(l - pj - cfg.k_min));
                U32 qlo = 0, qhi = 0;
                if (!match_tile_overlap(id, bb, tlen, s0, st == 0 ? sc.fwd_w : sc.rc_w, l, qlo, qhi)) return true;
                U32 plo = (st == 0) ? qlo : (l - qhi);
                U32 phi = (st == 0) ? qhi : (l - qlo);
                bool is_full = (plo == 0 && phi == l);
                hits.push_back({id, st, s0, plo, phi, is_full});
                if (phi < out_min_hi) out_min_hi = phi;
                if (plo > out_max_lo) out_max_lo = plo;
                if (!is_full) occ_est += occ;
                return true;
            });
            if (hits.empty()) return false;
            sc.probes.push_back(pj);
            sc.probe_occ.push_back(occ_est);
            ++np;
            return true;
        };

        U32 min_hi = 0, max_lo_0 = 0;
        if (!run_probe(0u, min_hi, max_lo_0)) {
            if (stats) ++stats->zero_early_exits;
            return 0;
        }
        if (min_hi < l) {
            U32 end_min_hi = 0, max_lo = 0;
            if (!run_probe(l - cfg.k_min, end_min_hi, max_lo)) {
                if (stats) ++stats->zero_early_exits;
                return 0;
            }
            if (l >= 124u && min_hi + cfg.k_min < max_lo) {
                U32 mid_p = (min_hi + max_lo - cfg.k_min) >> 1;
                U32 mid_hi = 0, mid_lo = 0;
                if (!run_probe(mid_p, mid_hi, mid_lo)) {
                    if (stats) ++stats->zero_early_exits;
                    return 0;
                }
                U32 cur_hi = min_hi;
                while (cur_hi < mid_lo) {
                    if (cur_hi + cfg.k_min > l) break;
                    U32 shi = 0, slo = 0;
                    if (!run_probe(cur_hi, shi, slo)) { if (stats) ++stats->zero_early_exits; return 0; }
                    if (shi <= cur_hi) break;
                    cur_hi = shi;
                }
                cur_hi = std::max(cur_hi, mid_hi);
                while (cur_hi < max_lo) {
                    if (cur_hi + cfg.k_min >= l) break;
                    U32 shi = 0, slo = 0;
                    if (!run_probe(cur_hi, shi, slo)) { if (stats) ++stats->zero_early_exits; return 0; }
                    if (shi <= cur_hi) break;
                    cur_hi = shi;
                }
            } else {
                while (min_hi < max_lo) {
                    U32 cur_p = min_hi;
                    if (cur_p + cfg.k_min >= l) break;
                    U32 step_hi = 0, step_lo = 0;
                    if (!run_probe(cur_p, step_hi, step_lo)) { if (stats) ++stats->zero_early_exits; return 0; }
                    min_hi = step_hi;
                }
            }
        }

        // Full-tile hits from probe 0 (unique ownership guarantees disjointness from boundary hits)
        U64 total = 0;
        for (const auto& vh : sc.probe_hits[0]) {
            if (vh.full) {
                U32 occ = tile_occ_cnt(vh.id);
                if constexpr (!EmitHits) {
                    total += occ;
                } else {
                    U32 tlen = tile_valid_starts(vh.id) + cfg.k_min - 1;
                    out_hits->reserve_extra(occ);
                    Hit* dst = out_hits->data + out_hits->len;
                    for_each_tile_slices(vh.id, vh.s0, int64_t(tlen) - vh.s0 - int64_t(l),
                        [&](U32 h, int64_t sp) { *dst++ = {h, U32(sp), vh.st}; },
                        [&](U32 h, int64_t sp) { *dst++ = {h, U32(sp), vh.st ^ 1u}; });
                    out_hits->len = size_t(dst - out_hits->data);
                    total += occ;
                }
            }
        }

        size_t piv_idx = 0;
        U64 piv_occ = sc.probe_occ[0];
        for (size_t j = 0; j < np; ++j) {
            if (sc.probe_occ[j] == 0) {
                if (stats) { if (total > 0) ++stats->single_tile_only; else ++stats->zero_early_exits; }
                return total;
            }
            if (sc.probe_occ[j] < piv_occ) { piv_occ = sc.probe_occ[j]; piv_idx = j; }
        }

        if (stats) ++stats->boundary_streamed;
        const auto& piv = sc.probe_hits[piv_idx];
        U32 common_lo = 0, common_hi = l;
        for (const auto& vh : piv) {
            if (!vh.full) {
                common_lo = std::max(common_lo, vh.p_ov_lo);
                common_hi = std::min(common_hi, vh.p_ov_hi);
            }
        }
        sc.req_order.clear();
        for (size_t j = 0; j < np; ++j) {
            if (j == piv_idx) continue;
            if (common_lo < common_hi && sc.probes[j] >= common_lo && sc.probes[j] + cfg.k_min <= common_hi) continue;
            sc.req_order.push_back(j);
        }
        std::sort(sc.req_order.begin(), sc.req_order.end(),
                  [&](size_t a, size_t b) { return sc.probe_occ[a] < sc.probe_occ[b]; });

        const bool use_v5a = (l >= 256u && !ab.empty());
        const size_t nwords = (size_t(n_runs) + 63u) / 64u;
        if (use_v5a && sc.hap_bits.size() < nwords) {
            sc.hap_bits.assign(nwords, 0ULL);
            sc.next_hap_bits.assign(nwords, 0ULL);
        }

        sc.cur_cands[0].clear();
        sc.cur_cands[1].clear();
        for (const auto& vh : piv) {
            if (vh.full) continue;
            U32 tlen = tile_valid_starts(vh.id) + cfg.k_min - 1;
            auto& dst0 = sc.cur_cands[vh.st];
            auto& dst1 = sc.cur_cands[vh.st ^ 1u];
            for_each_tile_slices(vh.id, vh.s0, int64_t(tlen) - vh.s0 - int64_t(l),
                [&](U32 h, int64_t sp) { if (sp >= 0) dst0.push_back((U64(h) << 32) | U64(U32(sp))); },
                [&](U32 h, int64_t sp) { if (sp >= 0) dst1.push_back((U64(h) << 32) | U64(U32(sp))); });
        }

        for (U32 out_st = 0; out_st < 2u; ++out_st) {
            const auto& cscal = sc.cur_cands[out_st];
            if (cscal.empty()) continue;

            size_t ht_sz = std::bit_ceil(cscal.size() * 2 + 8);
            const U32 shift_fib = 64u - U32(std::countr_zero(ht_sz));
            const size_t mask = ht_sz - 1;
            sc.cand_ht.assign(ht_sz, {0ULL, UINT32_MAX});
            U32 h_min = UINT32_MAX, h_max = 0, sp_min = UINT32_MAX, sp_max = 0;
            U64 pos_bins[4] = {0, 0, 0, 0};
            if (use_v5a) std::fill(sc.hap_bits.begin(), sc.hap_bits.end(), 0ULL);

            size_t uniq_C = 0;
            for (U64 key : cscal) {
                size_t slot = size_t((key * 11400714819323198485ULL) >> shift_fib);
                bool dup = false;
                while (sc.cand_ht[slot].stamp != UINT32_MAX) {
                    if (sc.cand_ht[slot].key == key) { dup = true; break; }
                    slot = (slot + 1) & mask;
                }
                if (!dup) {
                    sc.cand_ht[slot] = {key, 0u};
                    ++uniq_C;
                    if (use_v5a) {
                        U32 h = U32(key >> 32), usp = U32(key & 0xFFFFFFFFULL);
                        if (h < h_min) h_min = h;
                        if (h > h_max) h_max = h;
                        if (usp < sp_min) sp_min = usp;
                        if (usp > sp_max) sp_max = usp;
                        sc.hap_bits[h >> 6] |= (1ULL << (h & 63u));
                        U32 b = std::min<U32>(255u, U32(U64(usp) >> varlen_bin_shift));
                        pos_bins[b >> 6] |= (1ULL << (b & 63u));
                    }
                }
            }

            U32 cur_epoch = 0;
            size_t survived = uniq_C;
            for (size_t ri = 0; ri < sc.req_order.size() && survived > 0; ++ri) {
                const U32 next_ep = cur_epoch + 1u;
                survived = 0;
                U32 nh_min = UINT32_MAX, nh_max = 0, nsp_min = UINT32_MAX, nsp_max = 0;
                U64 nbins[4] = {0, 0, 0, 0};
                if (use_v5a) std::fill(sc.next_hap_bits.begin(), sc.next_hap_bits.end(), 0ULL);

                const auto& phs = sc.probe_hits[sc.req_order[ri]];
                for (const auto& ph : phs) {
                    if (ph.full) continue;
                    U32 prc = ph.st ^ out_st;
                    U32 ptlen = tile_valid_starts(ph.id) + cfg.k_min - 1;
                    int64_t pshift = (prc == 0) ? ph.s0 : (int64_t(ptlen) - ph.s0 - int64_t(l));
                    if (!use_v5a) {
                        for_each_slice_origin(ph.id, prc, pshift, [&](U32 h, int64_t sp) {
                            if (sp < 0) return;
                            U64 key = (U64(h) << 32) | U64(U32(sp));
                            size_t slot = size_t((key * 11400714819323198485ULL) >> shift_fib);
                            while (sc.cand_ht[slot].stamp != UINT32_MAX) {
                                if (sc.cand_ht[slot].key == key) {
                                    if (sc.cand_ht[slot].stamp == cur_epoch) {
                                        sc.cand_ht[slot].stamp = next_ep;
                                        ++survived;
                                    }
                                    break;
                                }
                                slot = (slot + 1) & mask;
                            }
                        });
                    } else {
                        for_each_slice_filtered_v5a(ph.id, prc, pshift, sc.hap_bits, pos_bins, h_min, h_max, sp_min, sp_max,
                            [&](U32 h, U32 usp) {
                                U64 key = (U64(h) << 32) | U64(usp);
                                size_t slot = size_t((key * 11400714819323198485ULL) >> shift_fib);
                                while (sc.cand_ht[slot].stamp != UINT32_MAX) {
                                    if (sc.cand_ht[slot].key == key) {
                                        if (sc.cand_ht[slot].stamp == cur_epoch) {
                                            sc.cand_ht[slot].stamp = next_ep;
                                            ++survived;
                                            if (h < nh_min) nh_min = h;
                                            if (h > nh_max) nh_max = h;
                                            if (usp < nsp_min) nsp_min = usp;
                                            if (usp > nsp_max) nsp_max = usp;
                                            sc.next_hap_bits[h >> 6] |= (1ULL << (h & 63u));
                                            U32 b = std::min<U32>(255u, U32(U64(usp) >> varlen_bin_shift));
                                            nbins[b >> 6] |= (1ULL << (b & 63u));
                                        }
                                        break;
                                    }
                                    slot = (slot + 1) & mask;
                                }
                            });
                    }
                }
                cur_epoch = next_ep;
                if (use_v5a) {
                    sc.hap_bits.swap(sc.next_hap_bits);
                    h_min = nh_min; h_max = nh_max; sp_min = nsp_min; sp_max = nsp_max;
                    std::memcpy(pos_bins, nbins, sizeof(pos_bins));
                }
            }
            if (survived == 0) continue;
            if constexpr (!EmitHits) {
                total += survived;
            } else {
                Hit* dst = out_hits->reserve_append(survived);
                for (const auto& e : sc.cand_ht) {
                    if (e.stamp == cur_epoch) *dst++ = {U32(e.key >> 32), U32(e.key & 0xFFFFFFFFULL), out_st};
                }
                total += survived;
            }
        }
        return total;
    }

    inline U64 count_short(std::string_view P, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        return query_short_impl<false>(P, nullptr, sc, stats);
    }
    inline U64 locate_short(std::string_view P, FastRawBuf<Hit>& out, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        return query_short_impl<true>(P, &out, sc, stats);
    }

    inline U64 count_varlen(std::string_view P, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        return query_varlen_impl<false>(P, nullptr, sc, stats);
    }
    inline U64 locate_varlen(std::string_view P, FastRawBuf<Hit>& out, VarLenScratch& sc, VarLenStats* stats = nullptr) const {
        return query_varlen_impl<true>(P, &out, sc, stats);
    }
    inline U64 count_varlen(std::string_view P, VarLenStats* stats = nullptr) const {
        thread_local VarLenScratch sc;
        return query_varlen_impl<false>(P, nullptr, sc, stats);
    }
    inline U64 locate_varlen(std::string_view P, FastRawBuf<Hit>& out, VarLenStats* stats = nullptr) const {
        thread_local VarLenScratch sc;
        return query_varlen_impl<true>(P, &out, sc, stats);
    }

    // ---- Exact Strand-Symmetric Distance-Constrained Pair Queries (In-Silico PCR / Paired-End Co-Location) ----
    // span = (st1 == 0) ? (pos2 + |P2| - pos1) : (pos1 + |P1| - pos2) in [min_span, max_span]
    template <bool EmitHits>
    U64 query_pair_impl(std::string_view P1, std::string_view P2, int64_t min_span, int64_t max_span,
                        bool opposite_strand, std::vector<PairHit>* out_pairs, VarLenScratch& sc) const {
        if (min_span > max_span) return 0;
        sc.pair_b1.clear();
        if (locate_varlen(P1, sc.pair_b1, sc) == 0) return 0;
        sc.pair_b2.clear();
        if (locate_varlen(P2, sc.pair_b2, sc) == 0) return 0;

        const int64_t l1 = int64_t(P1.size()), l2 = int64_t(P2.size());
        U64 total = 0;
        for (U32 st1 = 0; st1 < 2u; ++st1) {
            const U32 st2 = opposite_strand ? (st1 ^ 1u) : st1;
            sc.pair_v1.clear();
            sc.pair_v2.clear();
            for (size_t i = 0; i < sc.pair_b1.len; ++i) {
                if (sc.pair_b1.data[i][2] == st1) sc.pair_v1.push_back((U64(sc.pair_b1.data[i][0]) << 32) | sc.pair_b1.data[i][1]);
            }
            for (size_t i = 0; i < sc.pair_b2.len; ++i) {
                if (sc.pair_b2.data[i][2] == st2) sc.pair_v2.push_back((U64(sc.pair_b2.data[i][0]) << 32) | sc.pair_b2.data[i][1]);
            }
            if (sc.pair_v1.empty() || sc.pair_v2.empty()) continue;
            auto& V1 = sc.pair_v1;
            auto& V2 = sc.pair_v2;
            std::sort(V1.begin(), V1.end());
            std::sort(V2.begin(), V2.end());
            size_t i = 0, j = 0;
            while (i < V1.size() && j < V2.size()) {
                U32 h1 = U32(V1[i] >> 32), h2 = U32(V2[j] >> 32);
                if (h1 != h2) { if (h1 < h2) ++i; else ++j; continue; }
                size_t i_end = i, j_end = j;
                while (i_end < V1.size() && U32(V1[i_end] >> 32) == h1) ++i_end;
                while (j_end < V2.size() && U32(V2[j_end] >> 32) == h1) ++j_end;
                size_t jl = j;
                for (size_t u = i; u < i_end; ++u) {
                    int64_t p1 = int64_t(U32(V1[u] & 0xFFFFFFFFULL));
                    int64_t lo_p2 = (st1 == 0) ? (p1 + min_span - l2) : (p1 + l1 - max_span);
                    int64_t hi_p2 = (st1 == 0) ? (p1 + max_span - l2) : (p1 + l1 - min_span);
                    while (jl < j_end && int64_t(U32(V2[jl] & 0xFFFFFFFFULL)) < lo_p2) ++jl;
                    for (size_t v = jl; v < j_end; ++v) {
                        int64_t p2 = int64_t(U32(V2[v] & 0xFFFFFFFFULL));
                        if (p2 > hi_p2) break;
                        ++total;
                        if constexpr (EmitHits) out_pairs->push_back({h1, U32(p1), U32(p2), st1});
                    }
                }
                i = i_end;
                j = j_end;
            }
        }
        return total;
    }

    inline U64 count_pair(std::string_view P1, std::string_view P2, int64_t min_span, int64_t max_span,
                          bool opposite_strand = true) const {
        thread_local VarLenScratch sc;
        return query_pair_impl<false>(P1, P2, min_span, max_span, opposite_strand, nullptr, sc);
    }
    inline U64 locate_pair(std::string_view P1, std::string_view P2, int64_t min_span, int64_t max_span,
                           std::vector<PairHit>& out, bool opposite_strand = true) const {
        thread_local VarLenScratch sc;
        return query_pair_impl<true>(P1, P2, min_span, max_span, opposite_strand, &out, sc);
    }

    // ---- STREAMING BUILDER (4-byte RawOrig + 8-byte HTSlot + U32 CSR + OpenMP) ----
    struct RunSpan {
        U64 orig_idx; // starting index in raw_origs
        U32 run_id;
        U32 rbeg;
    };

    struct BlockedRawOrigs {
        static constexpr size_t BLK = 1u << 20; // 4 MiB/block of U32 ((tid << 1) | is_rc)
        std::vector<std::vector<U32>> blocks;
        U64 total = 0;

        inline void push_back(U32 tid_rc) {
            if (blocks.empty() || blocks.back().size() == BLK) {
                blocks.emplace_back();
                blocks.back().reserve(BLK);
            }
            blocks.back().push_back(tid_rc);
            ++total;
        }
        inline U64 size() const { return total; }
        inline void clear_free() {
            std::vector<std::vector<U32>>().swap(blocks);
            total = 0;
        }
    };

    // Byte-packed (h, pos) origins: 5 B/occ (<=40b) or 6 B/occ (<=48b) vs 8 B/occ; lazy zero-fault malloc
    struct PackedOrigins {
        uint8_t* data = nullptr; size_t len = 0; U32 pbits = 0, stride = 8; U64 pmask = 0;
        PackedOrigins() = default;
        PackedOrigins(const PackedOrigins&) = delete;
        PackedOrigins& operator=(const PackedOrigins&) = delete;
        ~PackedOrigins() { clear_free(); }
        void allocate(size_t n, U32 hbits, U32 pb) {
            clear_free(); len = n; pbits = pb; pmask = pb ? ((1ULL << pb) - 1ULL) : 0ULL;
            stride = (hbits + pb <= 40u) ? 5u : ((hbits + pb <= 48u) ? 6u : 8u);
            if (!n) return;
            data = static_cast<uint8_t*>(std::malloc(n * size_t(stride) + 8u));
            if (!data) throw std::bad_alloc();
            std::memset(data + n * size_t(stride), 0, 8u);
        }
        inline void set(size_t i, U32 h, U32 p) {
            U64 v = (U64(h) << pbits) | U64(p);
            uint8_t* d = data + i * size_t(stride);
            if (stride == 5u) std::memcpy(d, &v, 5); else if (stride == 6u) std::memcpy(d, &v, 6); else std::memcpy(d, &v, 8);
        }
        inline std::array<U32, 2> operator[](size_t i) const {
            U64 v = 0; const uint8_t* s = data + i * size_t(stride);
            if (stride == 5u) std::memcpy(&v, s, 5); else if (stride == 6u) std::memcpy(&v, s, 6); else std::memcpy(&v, s, 8);
            return {U32(v >> pbits), U32(v & pmask)};
        }
        inline size_t size() const { return len; }
        void clear_free() { std::free(data); data = nullptr; len = 0; }
    };

    static void split_long_span(const uint8_t* b4, U32 a, U32 b, std::vector<U32>& out) {
        U32 len = b - a;
        if (len <= SLT_M) return;
        U32 mid = a + (len >> 1);
        if (len & 1u) {
            bool fwd_smaller = false;
            for (U32 i = 0; i < len; ++i) {
                U32 f = b4[a + i];
                U32 rv = 3u ^ b4[a + len - 1 - i];
                if (f != rv) { fwd_smaller = (f < rv); break; }
            }
            mid = fwd_smaller ? (a + (len >> 1)) : (a + (len >> 1) + 1);
        }
        split_long_span(b4, a, mid, out);
        out.push_back(mid);
        split_long_span(b4, mid, b, out);
    }

    template <typename SeqFeeder>
    void build_streaming(SeqFeeder&& feed_all) {
        if ((cfg.k_min & 1u) == 0 || cfg.k_min < 11 || cfg.k_min > 31)
            throw std::runtime_error("k_min must be odd in [11, 31]");
        if (cfg.window < 1 || cfg.window >= cfg.k_min)
            throw std::runtime_error("bad window");
        if (2 * (cfg.k_min + 1 - cfg.window) > 56)
            throw std::runtime_error("minimizer key_bits > 56 exceeds 32-bit flat_lows + 24-bit prefix");
        if (cfg.slt_r < 1 || cfg.slt_r > (1u << 28))
            throw std::runtime_error("slt_r must be in [1, 2^28]");
        if (2 * cfg.slt_r + SLT_S < cfg.k_min + 1)
            throw std::runtime_error("requires 2*r + s >= k_min + 1");
        if (cfg.W_anc < 2 || (cfg.W_anc & 1u) != 0 || cfg.W_anc > (1u << 28))
            throw std::runtime_error("W_anc must be even and in [2, 2^28]");
        if (!std::isfinite(cfg.prop_alpha) || cfg.prop_alpha <= 0.0 || cfg.prop_alpha > 1.0)
            throw std::runtime_error("bad prop_alpha");

        dna.clear();
        total_bases = 0;
        n_tiles = 0;
        fused_tm.clear();
        stream_super_off.clear();
        bit_off_ovf.clear();
        total_stream_bits_saved = 0;
        occ_overflow.clear();
        record_names.clear();
        run_caps.clear();
        w1.clear();
        ab.clear();

        // Build-time lightweight tile metadata (freed right after packing tile_meta!)
        std::vector<U64> bld_bb;
        std::vector<uint16_t> bld_vs;

        struct HTSlot { U32 h32; U32 tid; }; // 8 B/slot (halves rehash peak RAM!)
        BlockedRawOrigs raw_origs;
        std::vector<RunSpan> run_spans;
        std::vector<HTSlot> ht(1 << 20, {0u, UINT32_MAX});
        size_t ht_mask = ht.size() - 1;
        size_t ht_cnt = 0;

        auto hash_tile = [](const uint8_t* codes, U32 len, U32 n_valid) -> U64 {
            U64 h = 14695981039346656037ULL ^ (U64(len) << 32) ^ U64(n_valid);
            U32 i = 0;
            for (; i + 8 <= len; i += 8) {
                U64 w = U64(codes[i]) | (U64(codes[i + 1]) << 8) | (U64(codes[i + 2]) << 16) | (U64(codes[i + 3]) << 24)
                      | (U64(codes[i + 4]) << 32) | (U64(codes[i + 5]) << 40) | (U64(codes[i + 6]) << 48) | (U64(codes[i + 7]) << 56);
                h = mix64(h ^ w);
            }
            if (i < len) {
                U64 w = 0;
                for (U32 j = 0; i + j < len; ++j) w |= U64(codes[i + j]) << (8u * j);
                h = mix64(h ^ w);
            }
            return h;
        };
        auto tile_equals = [&](U32 tid, const uint8_t* codes, U32 len, U32 n_valid) -> bool {
            if (bld_vs[tid] != n_valid) return false;
            U64 at = bld_bb[tid];
            for (U32 i = 0; i < len; ++i) {
                U64 b = (dna[size_t((at + i) >> 5)] >> (62u - 2u * U32((at + i) & 31ULL))) & 3ULL;
                if (b != codes[i]) return false;
            }
            return true;
        };
        auto rehash = [&]() {
            size_t nsz = ht.size() * 2;
            std::vector<HTSlot> nht(nsz, {0u, UINT32_MAX});
            size_t nm = nsz - 1;
            for (const auto& e : ht) {
                if (e.tid == UINT32_MAX) continue;
                size_t p = size_t(e.h32) & nm;
                while (nht[p].tid != UINT32_MAX) p = (p + 1) & nm;
                nht[p] = e;
            }
            ht.swap(nht);
            ht_mask = nm;
        };
        auto intern_tile = [&](const uint8_t* codes, U32 len, U32 n_valid) -> U32 {
            U64 h64 = hash_tile(codes, len, n_valid);
            U32 h32 = U32(h64 ^ (h64 >> 32));
            size_t p = size_t(h32) & ht_mask;
            while (ht[p].tid != UINT32_MAX) {
                if (ht[p].h32 == h32 && tile_equals(ht[p].tid, codes, len, n_valid)) return ht[p].tid;
                p = (p + 1) & ht_mask;
            }
            if (bld_bb.size() >= (1ULL << 31) - 1)
                throw std::runtime_error("tile count exceeds 2^31 - 1");
            if ((ht_cnt + 1) * 10 >= ht.size() * 7) {
                rehash();
                p = size_t(h32) & ht_mask;
                while (ht[p].tid != UINT32_MAX) p = (p + 1) & ht_mask;
            }
            U32 tid = U32(bld_bb.size());
            U64 bb = total_bases;
            bld_bb.push_back(bb);
            bld_vs.push_back(uint16_t(n_valid));
            size_t need_words = size_t((bb + len + 31) / 32) + 2;
            if (dna.size() < need_words) {
                dna.resize(std::max(need_words, dna.size() + dna.size() / 2 + 1024), 0ULL);
            }
            for (U32 i = 0; i < len; ++i) {
                U64 pos = bb + i;
                dna[size_t(pos >> 5)] |= U64(codes[i]) << (62u - 2u * U32(pos & 31ULL));
            }
            total_bases += len;
            ht[p] = {h32, tid};
            ++ht_cnt;
            return tid;
        };

        n_runs = 0;
        U32 max_seq_len = 0;
        const U32 h = (cfg.k_min - 1) / 2;

        int n_threads = 1;
#ifdef _OPENMP
        n_threads = (cfg.num_threads == 0) ? std::max(1, omp_get_max_threads()) : std::max(1, int(cfg.num_threads));
#endif

        if (n_threads <= 1) {
            std::vector<U32> hashes_ring, dq_ring;
            std::vector<uint8_t> b4_buf;
            std::vector<U32> cuts_buf, final_cuts_buf;
            uint8_t tile_codes[1024];
            feed_all([&](std::string_view s) {
                if (n_runs == UINT32_MAX) throw std::runtime_error("sequence count overflow");
                U32 run_id = n_runs++;
                if (s.size() >= (1ULL << 31)) throw std::runtime_error("sequence length >= 2^31");
                if (s.size() > max_seq_len) max_seq_len = U32(s.size());
                if (cfg.k_min == 31u && cfg.window == 13u) run_caps.add_sequence_runs(run_id, s);
                const U32 SL = U32(s.size());
                if (SL < cfg.k_min) return;

                U32 idx = 0;
                while (idx < SL) {
                    while (idx < SL && base4_safe(s[idx]) < 0) ++idx;
                    if (idx >= SL) break;
                    U32 rbeg = idx;
                    b4_buf.clear();
                    while (idx < SL) {
                        int b = base4_safe(s[idx]);
                        if (b < 0) break;
                        b4_buf.push_back(uint8_t(b));
                        ++idx;
                    }
                    const U32 L = U32(b4_buf.size());
                    if (L < cfg.k_min) continue;
                    const uint8_t* b4 = b4_buf.data();

                    slt_cuts_on_b4(b4, L, cfg.k_min, cfg.slt_r, hashes_ring, dq_ring, cuts_buf, final_cuts_buf);
                    if (final_cuts_buf.size() >= 2) {
                        run_spans.push_back({raw_origs.size(), run_id, rbeg});
                    }
                    for (size_t i = 0; i + 1 < final_cuts_buf.size(); ++i) {
                        U32 ca = final_cuts_buf[i], cb = final_cuts_buf[i + 1], n = cb - ca;
                        U32 ext_start = ca - h;
                        U32 ext_len = n + cfg.k_min - 1;
                        bool is_rc = false;
                        for (U32 j = 0; j < ext_len; ++j) {
                            U32 f = b4[ext_start + j];
                            U32 rv = 3u ^ b4[ext_start + ext_len - 1 - j];
                            if (f != rv) { is_rc = (rv < f); break; }
                        }
                        if (!is_rc) {
                            for (U32 j = 0; j < ext_len; ++j) tile_codes[j] = b4[ext_start + j];
                        } else {
                            for (U32 j = 0; j < ext_len; ++j) tile_codes[j] = uint8_t(3u ^ b4[ext_start + ext_len - 1 - j]);
                        }
                        U32 tid = intern_tile(tile_codes, ext_len, n);
                        raw_origs.push_back((tid << 1) | U32(is_rc ? 1u : 0u));
                    }
                }
            });
        } else {
            // Bounded-RAM deterministic parallel SLT ingestion with thread-local dedup + size_t off (no U32 wrap!)
            struct LocTile { U32 h32; size_t off; uint16_t len; uint16_t n_valid; };
            struct ThreadChunk {
                std::vector<uint8_t> codes;
                std::vector<LocTile> ltiles;
                std::vector<U32> origs;
                std::vector<RunSpan> spans;
            };
            const size_t max_batch_bytes = std::min<size_t>(256ULL << 20, std::max<size_t>(16ULL << 20, size_t(n_threads) * (16ULL << 20)));
            const size_t max_batch_seqs = 8192;
            std::vector<std::string> batch_seqs;
            std::vector<U32> batch_ids;
            size_t batch_bytes = 0;

            auto flush_batch = [&]() {
                if (batch_seqs.empty()) return;
                const size_t B = batch_seqs.size();
                const int P = int(std::min<size_t>(size_t(n_threads), B));
                std::vector<size_t> cuts(static_cast<size_t>(P) + 1, B);
                cuts[0] = 0;
                U64 tot_b = 0;
                for (const auto& s : batch_seqs) tot_b += s.size();
                U64 acc_b = 0;
                size_t cur_p = 1;
                for (size_t i = 0; i < B && cur_p < size_t(P); ++i) {
                    acc_b += batch_seqs[i].size();
                    while (cur_p < size_t(P) && acc_b * U64(P) >= tot_b * U64(cur_p)) cuts[cur_p++] = i + 1;
                }
                cuts[P] = B;

                std::vector<ThreadChunk> chunks(static_cast<size_t>(P));
#ifdef _OPENMP
                #pragma omp parallel for schedule(static, 1) num_threads(P)
#endif
                for (int pi = 0; pi < P; ++pi) {
                    const size_t s0 = cuts[size_t(pi)], s1 = cuts[size_t(pi) + 1];
                    if (s0 >= s1) continue;
                    auto& ch = chunks[size_t(pi)];
                    std::vector<HTSlot> lht(1 << 16, {0u, UINT32_MAX});
                    size_t lmask = lht.size() - 1;
                    size_t lcnt = 0;
                    auto l_intern = [&](const uint8_t* tc, U32 len, U32 n_val) -> U32 {
                        U64 hv = hash_tile(tc, len, n_val);
                        U32 h32 = U32(hv ^ (hv >> 32));
                        size_t p = size_t(h32) & lmask;
                        while (lht[p].tid != UINT32_MAX) {
                            U32 lt = lht[p].tid;
                            if (lht[p].h32 == h32 && ch.ltiles[lt].n_valid == n_val && ch.ltiles[lt].len == len &&
                                std::equal(tc, tc + len, ch.codes.data() + ch.ltiles[lt].off)) {
                                return lt;
                            }
                            p = (p + 1) & lmask;
                        }
                        if ((lcnt + 1) * 10 >= lht.size() * 7) {
                            size_t nsz = lht.size() * 2;
                            std::vector<HTSlot> nht(nsz, {0u, UINT32_MAX});
                            size_t nm = nsz - 1;
                            for (const auto& e : lht) {
                                if (e.tid == UINT32_MAX) continue;
                                size_t np = size_t(e.h32) & nm;
                                while (nht[np].tid != UINT32_MAX) np = (np + 1) & nm;
                                nht[np] = e;
                            }
                            lht.swap(nht);
                            lmask = nm;
                            p = size_t(h32) & lmask;
                            while (lht[p].tid != UINT32_MAX) p = (p + 1) & lmask;
                        }
                        U32 lt = U32(ch.ltiles.size());
                        size_t off = ch.codes.size();
                        ch.codes.insert(ch.codes.end(), tc, tc + len);
                        ch.ltiles.push_back({h32, off, uint16_t(len), uint16_t(n_val)});
                        lht[p] = {h32, lt};
                        ++lcnt;
                        return lt;
                    };

                    std::vector<U32> hashes_ring, dq_ring;
                    std::vector<uint8_t> b4_buf;
                    std::vector<U32> cuts_buf, final_cuts_buf;
                    uint8_t tile_codes[1024];

                    for (size_t bi = s0; bi < s1; ++bi) {
                        const std::string& s = batch_seqs[bi];
                        const U32 run_id = batch_ids[bi];
                        const U32 SL = U32(s.size());
                        if (SL < cfg.k_min) continue;
                        U32 idx = 0;
                        while (idx < SL) {
                            while (idx < SL && base4_safe(s[idx]) < 0) ++idx;
                            if (idx >= SL) break;
                            U32 rbeg = idx;
                            b4_buf.clear();
                            while (idx < SL) {
                                int b = base4_safe(s[idx]);
                                if (b < 0) break;
                                b4_buf.push_back(uint8_t(b));
                                ++idx;
                            }
                            const U32 L = U32(b4_buf.size());
                            if (L < cfg.k_min) continue;
                            const uint8_t* b4 = b4_buf.data();
                            slt_cuts_on_b4(b4, L, cfg.k_min, cfg.slt_r, hashes_ring, dq_ring, cuts_buf, final_cuts_buf);
                            if (final_cuts_buf.size() >= 2) {
                                ch.spans.push_back({U64(ch.origs.size()), run_id, rbeg});
                            }
                            for (size_t i = 0; i + 1 < final_cuts_buf.size(); ++i) {
                                U32 ca = final_cuts_buf[i], cb = final_cuts_buf[i + 1], n = cb - ca;
                                U32 ext_start = ca - h;
                                U32 ext_len = n + cfg.k_min - 1;
                                bool is_rc = false;
                                for (U32 j = 0; j < ext_len; ++j) {
                                    U32 f = b4[ext_start + j];
                                    U32 rv = 3u ^ b4[ext_start + ext_len - 1 - j];
                                    if (f != rv) { is_rc = (rv < f); break; }
                                }
                                if (!is_rc) {
                                    for (U32 j = 0; j < ext_len; ++j) tile_codes[j] = b4[ext_start + j];
                                } else {
                                    for (U32 j = 0; j < ext_len; ++j) tile_codes[j] = uint8_t(3u ^ b4[ext_start + ext_len - 1 - j]);
                                }
                                U32 ltid = l_intern(tile_codes, ext_len, n);
                                ch.origs.push_back((ltid << 1) | U32(is_rc ? 1u : 0u));
                            }
                        }
                    }
                }

                // Deterministic serial merge in exact thread order 0..P-1
                std::vector<U32> l2g;
                for (int pi = 0; pi < P; ++pi) {
                    auto& ch = chunks[size_t(pi)];
                    l2g.resize(ch.ltiles.size());
                    for (size_t lt = 0; lt < ch.ltiles.size(); ++lt) {
                        const auto& tinfo = ch.ltiles[lt];
                        l2g[lt] = intern_tile(ch.codes.data() + tinfo.off, tinfo.len, tinfo.n_valid);
                    }
                    const U64 base_oi = raw_origs.size();
                    for (const auto& sp : ch.spans) {
                        run_spans.push_back({base_oi + sp.orig_idx, sp.run_id, sp.rbeg});
                    }
                    for (U32 trc : ch.origs) {
                        raw_origs.push_back((l2g[trc >> 1] << 1) | (trc & 1u));
                    }
                    std::vector<uint8_t>().swap(ch.codes);
                    std::vector<LocTile>().swap(ch.ltiles);
                    std::vector<U32>().swap(ch.origs);
                    std::vector<RunSpan>().swap(ch.spans);
                }
                batch_seqs.clear();
                batch_ids.clear();
                batch_bytes = 0;
            };

            feed_all([&](std::string_view s) {
                if (n_runs == UINT32_MAX) throw std::runtime_error("sequence count overflow");
                U32 run_id = n_runs++;
                if (s.size() >= (1ULL << 31)) throw std::runtime_error("sequence length >= 2^31");
                if (s.size() > max_seq_len) max_seq_len = U32(s.size());
                if (cfg.k_min == 31u && cfg.window == 13u) run_caps.add_sequence_runs(run_id, s);
                batch_seqs.emplace_back(s);
                batch_ids.push_back(run_id);
                batch_bytes += s.size();
                if (batch_bytes >= max_batch_bytes || batch_seqs.size() >= max_batch_seqs) flush_batch();
            });
            flush_batch();
        }
        if (cfg.k_min == 31u && cfg.window == 13u) run_caps.finalize();

        std::vector<HTSlot>().swap(ht);
        dna.resize(size_t((total_bases + 31) / 32) + 2);
        dna.shrink_to_fit();

        // L1-P2 (TUC): Lossless 1-to-1 Co-Occurrence Tile Compaction (bidirected unitig dual, M_cap = SLT_M = 244)
        // Strict invariants: cuts_TUC subset cuts_LP-SLT; canonical (dna, vs) orientation -> exact RC invariance & 1t==4t determinism.
        if (!bld_bb.empty()) {
            const U32 T_old = U32(bld_bb.size());
            const U32 k_ov = cfg.k_min - 1u;
            const U32 TUC_NONE = UINT32_MAX;
            const U32 TUC_MULTI = UINT32_MAX - 1u;
            if (T_old >= 0x7fffffffu) throw std::overflow_error("TUC oriented ID limit");
            std::vector<U32> succ(size_t(T_old) * 2, TUC_NONE);

            auto add_succ = [&](U32 a, U32 b) {
                U32& cur = succ[a];
                if (cur == TUC_NONE) cur = b;
                else if (cur != b) cur = TUC_MULTI;
            };
            auto pred = [&](U32 u) -> U32 {
                U32 v = succ[u ^ 1u];
                return v >= TUC_MULTI ? v : (v ^ 1u);
            };


            // Pass 1: build bidirected tile co-occurrence graph across all ACGT runs
            {
                size_t sp_i = 0;
                U64 oi = 0;
                bool has_prev = false;
                U32 prev_u = 0;
                for (const auto& blk : raw_origs.blocks) {
                    for (U32 u : blk) {
                        bool is_start = false;
                        while (sp_i < run_spans.size() && run_spans[sp_i].orig_idx == oi) {
                            is_start = true;
                            ++sp_i;
                        }
                        if (is_start) {
                            if (has_prev) {
                                succ[prev_u] = TUC_MULTI;

                            }

                            succ[u ^ 1u] = TUC_MULTI;
                        } else if (has_prev) {
                            add_succ(prev_u, u);

                            add_succ(u ^ 1u, prev_u ^ 1u);

                        }
                        prev_u = u;
                        has_prev = true;
                        ++oi;
                    }
                }
                if (has_prev) {
                    succ[prev_u] = TUC_MULTI;

                }
            }

            // Exclude exact DNA-palindrome tiles from merging to preserve strict 2-orientation bijection
            auto get_old_base = [&](U64 pos) -> uint8_t {
                return uint8_t((dna[size_t(pos >> 5)] >> (62u - 2u * U32(pos & 31ULL))) & 3ULL);
            };
            std::vector<U64> seen((U64(T_old) + 63) / 64, 0);
            auto done = [&](U32 t) { return (seen[t / 64] >> (t % 64)) & 1ULL; };
            auto mark = [&](U32 t) { seen[t / 64] |= 1ULL << (t % 64); };
            auto is_mergeable = [&](U32 u, U32 v) -> bool {
                return u < TUC_MULTI && v < TUC_MULTI && (u >> 1) != (v >> 1) && succ[u] == v && pred(v) == u;

            };
            for (U32 t = 0; t < T_old; ++t) {
                U32 u0 = t << 1, u1 = u0 | 1u;
                bool touched = succ[u0] < TUC_MULTI || succ[u1] < TUC_MULTI;
                if (!touched) continue;
                U32 len = U32(bld_vs[t]) + k_ov;
                if (len & 1u) continue; // odd-length tiles cannot be DNA palindromes
                U64 bb = bld_bb[t];
                bool pal = true;
                for (U32 i = 0; i < len / 2u; ++i) {
                    if (get_old_base(bb + i) != uint8_t(3u ^ get_old_base(bb + len - 1u - i))) { pal = false; break; }
                }
                if (pal) {
                    succ[u0] = succ[u1] = TUC_MULTI;
                }
            }

            // Pass 2: trace maximal 1-to-1 chains, orient canonically, chunk to <= SLT_M, and intern new tiles


            std::vector<U64> new_dna;
            std::vector<U64> new_bb;
            std::vector<uint16_t> new_vs;
            U64 new_total_bases = 0;
            new_bb.reserve(T_old / 2 + 1024);
            new_vs.reserve(T_old / 2 + 1024);
            new_dna.reserve(dna.size());

            size_t nht_sz = std::max<size_t>(1u << 14, std::bit_ceil(size_t(T_old) / 2 + 16));
            std::vector<HTSlot> nht(nht_sz, {0u, UINT32_MAX});
            size_t nht_mask = nht_sz - 1;
            size_t nht_cnt = 0;

            auto new_tile_eq = [&](U32 tid, const uint8_t* codes, U32 len, U32 n_valid) -> bool {
                if (new_vs[tid] != n_valid) return false;
                U64 at = new_bb[tid];
                for (U32 i = 0; i < len; ++i) {
                    U64 b = (new_dna[size_t((at + i) >> 5)] >> (62u - 2u * U32((at + i) & 31ULL))) & 3ULL;
                    if (b != codes[i]) return false;
                }
                return true;
            };
            auto nrehash = [&]() {
                size_t nsz = nht.size() * 2;
                std::vector<HTSlot> tmp(nsz, {0u, UINT32_MAX});
                size_t nm = nsz - 1;
                for (const auto& e : nht) {
                    if (e.tid == UINT32_MAX) continue;
                    size_t p = size_t(e.h32) & nm;
                    while (tmp[p].tid != UINT32_MAX) p = (p + 1) & nm;
                    tmp[p] = e;
                }
                nht.swap(tmp);
                nht_mask = nm;
            };
            auto intern_new = [&](const uint8_t* codes, U32 len, U32 n_valid) -> U32 {
                U64 h64 = hash_tile(codes, len, n_valid);
                U32 h32 = U32(h64 ^ (h64 >> 32));
                size_t p = size_t(h32) & nht_mask;
                while (nht[p].tid != UINT32_MAX) {
                    if (nht[p].h32 == h32 && new_tile_eq(nht[p].tid, codes, len, n_valid)) return nht[p].tid;
                    p = (p + 1) & nht_mask;
                }
                if ((nht_cnt + 1) * 10 >= nht.size() * 7) {
                    nrehash();
                    p = size_t(h32) & nht_mask;
                    while (nht[p].tid != UINT32_MAX) p = (p + 1) & nht_mask;
                }
                U32 tid = U32(new_bb.size());
                U64 bb = new_total_bases;
                new_bb.push_back(bb);
                new_vs.push_back(uint16_t(n_valid));
                size_t need_w = size_t((bb + len + 31) / 32) + 2;
                if (new_dna.size() < need_w) {
                    new_dna.resize(std::max(need_w, new_dna.size() + new_dna.size() / 2 + 1024), 0ULL);
                }
                for (U32 i = 0; i < len; ++i) {
                    U64 pos = bb + i;
                    new_dna[size_t(pos >> 5)] |= U64(codes[i]) << (62u - 2u * U32(pos & 31ULL));
                }
                new_total_bases += len;
                nht[p] = {h32, tid};
                ++nht_cnt;
                return tid;
            };

            auto extract_oriented = [&](U32 u, uint8_t* dst) {
                U32 t = u >> 1, rc = u & 1u;
                U32 len = U32(bld_vs[t]) + k_ov;
                U64 bb = bld_bb[t];
                if (!rc) {
                    for (U32 i = 0; i < len; ++i) dst[i] = get_old_base(bb + i);
                } else {
                    for (U32 i = 0; i < len; ++i) dst[i] = uint8_t(3u ^ get_old_base(bb + len - 1u - i));
                }
            };

            std::vector<U32> chain;
            std::vector<uint8_t> chain_dna, chunk_buf(SLT_M + 64);
            uint8_t single_buf[1024];

            auto emit_unmerged = [&](U32 t) {
                mark(t);
                U32 vs = bld_vs[t], len = vs + k_ov;
                U64 bb = bld_bb[t];
                for (U32 i = 0; i < len; ++i) single_buf[i] = get_old_base(bb + i);
                U32 ntid = intern_new(single_buf, len, vs);
                succ[t << 1] = ntid << 1;
                succ[(t << 1) | 1u] = (ntid << 1) | 1u;

            };

            for (U32 u0 = 0; u0 < T_old * 2u; ++u0) {
                U32 t0 = u0 >> 1;
                if (done(t0)) continue;
                U32 p0 = pred(u0);
                if (p0 < TUC_MULTI && !done(p0 >> 1) && is_mergeable(p0, u0)) continue;
                U32 s0 = succ[u0];
                if (s0 >= TUC_MULTI || done(s0 >> 1) || !is_mergeable(u0, s0)) {


                    // Isolated tile (no outgoing merge edge from u0, no incoming into u0)
                    // Check if reverse orientation has a chain; if not, emit unmerged!
                    U32 ru0 = u0 ^ 1u;
                    U32 s = succ[ru0], p = pred(ru0);
                    if ((s < TUC_MULTI && !done(s >> 1) && is_mergeable(ru0, s)) ||
                        (p < TUC_MULTI && !done(p >> 1) && is_mergeable(p, ru0))) continue;
                    emit_unmerged(t0);
                    continue;
                }
                chain.clear();
                U32 cur = u0;
                while (true) {
                    chain.push_back(cur);
                    mark(cur >> 1);
                    U32 nxt = succ[cur];
                    if (nxt >= TUC_MULTI || done(nxt >> 1) || !is_mergeable(cur, nxt)) break;
                    cur = nxt;
                }
                if (chain.size() == 1) {
                    emit_unmerged(t0);
                    continue;
                }
                // Build full oriented DNA of chain
                size_t total_vs = 0;
                for (U32 u : chain) total_vs += bld_vs[u >> 1];
                chain_dna.resize(total_vs + k_ov);
                extract_oriented(chain[0], chain_dna.data());
                size_t wr = size_t(bld_vs[chain[0] >> 1]) + k_ov;
                for (size_t i = 1; i < chain.size(); ++i) {
                    U32 u = chain[i], t = u >> 1, rc = u & 1u;
                    U32 vs = bld_vs[t], len = vs + k_ov;
                    U64 bb = bld_bb[t];
                    if (!rc) {
                        for (U32 j = k_ov; j < len; ++j) chain_dna[wr++] = get_old_base(bb + j);
                    } else {
                        for (U32 j = k_ov; j < len; ++j) chain_dna[wr++] = uint8_t(3u ^ get_old_base(bb + len - 1u - j));
                    }
                }
                // Strict total-order canonical orientation: (dna, vs_seq) vs (rc_dna, rev_vs_seq)
                int cmp = 0;
                for (size_t i = 0; i < chain_dna.size(); ++i) {
                    uint8_t f = chain_dna[i];
                    uint8_t rv = uint8_t(3u ^ chain_dna[chain_dna.size() - 1u - i]);
                    if (f != rv) { cmp = (rv < f) ? 1 : -1; break; }
                }
                if (cmp == 0) {
                    for (size_t i = 0; i < chain.size(); ++i) {
                        U32 vf = bld_vs[chain[i] >> 1];
                        U32 vr = bld_vs[chain[chain.size() - 1u - i] >> 1];
                        if (vf != vr) { cmp = (vr < vf) ? 1 : -1; break; }
                    }
                }
                if (cmp > 0) {
                    std::reverse(chain.begin(), chain.end());
                    for (U32& u : chain) u ^= 1u;
                    std::reverse(chain_dna.begin(), chain_dna.end());
                    for (uint8_t& b : chain_dna) b ^= 3u;
                }
                for (U32 u : chain) succ[u] = succ[u ^ 1u] = TUC_NONE;
                size_t dna_off = 0;
                for (size_t a = 0; a < chain.size(); ) {
                    size_t b = a;
                    U32 sum_vs = 0;
                    while (b < chain.size() && sum_vs + bld_vs[chain[b] >> 1] <= SLT_M) {
                        sum_vs += bld_vs[chain[b] >> 1];
                        ++b;
                    }
                    if (b == a) { sum_vs = bld_vs[chain[a] >> 1]; b = a + 1; }
                    U32 clen_bases = sum_vs + k_ov;
                    bool is_rc = false;
                    for (U32 j = 0; j < clen_bases; ++j) {
                        uint8_t f = chain_dna[dna_off + j];
                        uint8_t rv = uint8_t(3u ^ chain_dna[dna_off + clen_bases - 1u - j]);
                        if (f != rv) { is_rc = (rv < f); break; }
                    }
                    if (!is_rc) {
                        std::copy_n(chain_dna.data() + dna_off, clen_bases, chunk_buf.data());
                    } else {
                        for (U32 j = 0; j < clen_bases; ++j) chunk_buf[j] = uint8_t(3u ^ chain_dna[dna_off + clen_bases - 1u - j]);
                    }
                    U32 ntid = intern_new(chunk_buf.data(), clen_bases, sum_vs);
                    succ[chain[a]] = (ntid << 1) | U32(is_rc);
                    succ[chain[b - 1] ^ 1u] = (ntid << 1) | U32(!is_rc);


                    dna_off += sum_vs;
                    a = b;
                }
            }
            for (U32 t = 0; t < T_old; ++t) {
                if (!done(t)) emit_unmerged(t);
            }
            std::vector<U64>().swap(seen);
            std::vector<HTSlot>().swap(nht);
            BlockedRawOrigs new_raw_origs;
            size_t span_idx = 0;
            U64 oi = 0;
            for (auto& blk : raw_origs.blocks) {
                for (U32 u : blk) {
                    U32 mapped = succ[u];
                    while (span_idx < run_spans.size() && run_spans[span_idx].orig_idx == oi) {
                        if (mapped == TUC_NONE) throw std::runtime_error("interior at run start");
                        run_spans[span_idx++].orig_idx = new_raw_origs.size();
                    }
                    if (mapped != TUC_NONE) new_raw_origs.push_back(mapped);
                    ++oi;
                }
                std::vector<U32>().swap(blk);
            }
            raw_origs.clear_free();
            raw_origs = std::move(new_raw_origs);
            std::vector<U32>().swap(succ);


            new_dna.resize(size_t((new_total_bases + 31) / 32) + 2);
            new_dna.shrink_to_fit();
            dna.swap(new_dna);
            bld_bb.swap(new_bb);
            bld_vs.swap(new_vs);
            total_bases = new_total_bases;
        }

        // 2-pass compact CSR scatter (U32 per-tile counts & relative cursors -> 50% less CSR scratch!)
        const U32 T = U32(bld_bb.size());
        n_tiles = T;
        std::vector<U32> fwd_cnt(T, 0), rc_cnt(T, 0);
        for (const auto& blk : raw_origs.blocks) {
            for (U32 trc : blk) {
                U32 tid = trc >> 1;
                if (trc & 1u) {
                    if (rc_cnt[tid] == UINT32_MAX) throw std::overflow_error("tile multiplicity exceeds 2^32 - 1");
                    ++rc_cnt[tid];
                } else {
                    if (fwd_cnt[tid] == UINT32_MAX) throw std::overflow_error("tile multiplicity exceeds 2^32 - 1");
                    ++fwd_cnt[tid];
                }
            }
        }
        std::vector<U64> origins_begin(size_t(T) + 1), origins_rc_off(T);
        U64 acc = 0; U32 max_occ = 0;
        for (U32 t = 0; t < T; ++t) {
            U64 tot = U64(fwd_cnt[t]) + U64(rc_cnt[t]);
            if (tot > std::numeric_limits<U32>::max()) throw std::overflow_error("tile multiplicity exceeds 2^32 - 1");
            origins_begin[t] = acc; origins_rc_off[t] = U64(fwd_cnt[t]);
            acc += tot;
            if (U32(tot) > max_occ) max_occ = U32(tot);
        }
        origins_begin[T] = acc;
        pack_tile_meta(bld_bb, fwd_cnt, rc_cnt, max_occ);
        std::vector<U64>().swap(bld_bb); std::vector<U32>().swap(fwd_cnt); std::vector<U32>().swap(rc_cnt);

        PackedOrigins origins;
        origins.allocate(size_t(acc), bits_for(n_runs > 0 ? n_runs - 1 : 0), bits_for(max_seq_len));
        std::vector<U64> cf(T, 0), cr = origins_rc_off;
        size_t sp_idx = 0; U64 global_oi = 0; U32 cur_run = 0, cur_pos = 0;
        for (auto& blk : raw_origs.blocks) {
            for (U32 trc : blk) {
                while (sp_idx < run_spans.size() && run_spans[sp_idx].orig_idx == global_oi) {
                    cur_run = run_spans[sp_idx].run_id; cur_pos = run_spans[sp_idx].rbeg; ++sp_idx;
                }
                U32 tid = trc >> 1;
                origins.set(size_t(origins_begin[tid] + ((trc & 1u) ? cr[tid]++ : cf[tid]++)), cur_run, cur_pos);
                cur_pos += bld_vs[tid]; ++global_oi;
            }
            std::vector<U32>().swap(blk);
        }
        raw_origs.clear_free(); std::vector<RunSpan>().swap(run_spans);
        std::vector<uint16_t>().swap(bld_vs); std::vector<U64>().swap(cf); std::vector<U64>().swap(cr);

        // Layer 3 first (frees origins/origins_begin/origins_rc_off early before bit-stream merge!)
        build_layer3_consume(origins, origins_begin, origins_rc_off);

        // Layer 2 (canonical m-mers + multi-pass bucket-parallel light & heavy!)
        build_layer2();
    }

    std::string seq_name(U32 h) const {
        if (h < record_names.size() && !record_names[h].empty()) return record_names[h];
        return "seq" + std::to_string(h);
    }

    static bool probe_fasta_is_gzip(const std::string& fasta_path) {
        if (fasta_path == "-") return false;
        std::ifstream probe(fasta_path, std::ios::binary);
        if (!probe) throw std::runtime_error("cannot open " + fasta_path);
        unsigned char m[6] = {};
        probe.read(reinterpret_cast<char*>(m), 6);
        std::streamsize g = probe.gcount();
        if (g >= 2 && m[0] == 0x1Fu && m[1] == 0x8Bu) return true;
        if ((g >= 3 && m[0] == 'B' && m[1] == 'Z' && m[2] == 'h') ||
            (g >= 6 && m[0] == 0xFDu && m[1] == '7' && m[2] == 'z' && m[3] == 'X' && m[4] == 'Z' && m[5] == 0x00u) ||
            (g >= 4 && m[0] == 0x28u && m[1] == 0xB5u && m[2] == 0x2Fu && m[3] == 0xFDu) ||
            (g >= 4 && m[0] == 'P' && m[1] == 'K' && m[2] == 0x03u && m[3] == 0x04u))
            throw std::runtime_error("unsupported compressed input; use plain FASTA, .fa.gz, or stdin (-): " + fasta_path);
        return false;
    }

    void build_from_fasta(const std::string& fasta_path) {
        bool is_gz = probe_fasta_is_gzip(fasta_path);
        std::vector<std::string> names;
        build_streaming([&](auto&& emit_seq) {
            std::string line, seq, cur_name; seq.reserve(2500000); bool in_rec = false;
            auto flush = [&]() {
                if (!in_rec) return;
                names.push_back(std::move(cur_name)); cur_name.clear();
                emit_seq(seq); seq.clear(); in_rec = false;
            };
            auto handle = [&](std::string_view sv) {
                if (!sv.empty() && sv.back() == '\r') sv.remove_suffix(1);
                if (!sv.empty() && sv[0] == '>') {
                    flush(); size_t a = 1;
                    while (a < sv.size() && (sv[a] == ' ' || sv[a] == '\t')) ++a;
                    size_t b = a;
                    while (b < sv.size() && sv[b] != ' ' && sv[b] != '\t') ++b;
                    cur_name.assign(sv.substr(a, b - a)); in_rec = true;
                } else if (in_rec) seq.append(sv);
            };
            if (is_gz) {
#ifndef _WIN32
                int pfd[2];
                if (pipe(pfd) != 0) throw std::runtime_error("pipe() failed");
                pid_t pid = fork();
                if (pid < 0) { close(pfd[0]); close(pfd[1]); throw std::runtime_error("fork() failed"); }
                if (pid == 0) {
                    dup2(pfd[1], STDOUT_FILENO);
                    int dn = open("/dev/null", O_WRONLY); if (dn >= 0) { dup2(dn, STDERR_FILENO); close(dn); }
                    close(pfd[0]); close(pfd[1]);
                    char* av[] = {const_cast<char*>("gzip"), const_cast<char*>("-dc"), const_cast<char*>(fasta_path.c_str()), nullptr};
                    execvp("gzip", av); _exit(127);
                }
                close(pfd[1]);
                FILE* fp = fdopen(pfd[0], "rb");
                if (!fp) { close(pfd[0]); waitpid(pid, nullptr, 0); throw std::runtime_error("fdopen failed"); }
                char buf[65536];
                while (std::fgets(buf, sizeof(buf), fp)) {
                    size_t n = std::strlen(buf);
                    if (n > 0 && buf[n - 1] == '\n') { line.append(buf, n - 1); handle(line); line.clear(); }
                    else line.append(buf, n);
                }
                if (!line.empty()) handle(line);
                std::fclose(fp);
                int st = 0; waitpid(pid, &st, 0);
                if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) throw std::runtime_error("gzip decompression failed: " + fasta_path);
#else
                throw std::runtime_error("gzip streaming requires POSIX; decompress " + fasta_path);
#endif
            } else if (fasta_path == "-") {
                while (std::getline(std::cin, line)) handle(line);
            } else {
                std::ifstream in(fasta_path);
                if (!in) throw std::runtime_error("cannot open " + fasta_path);
                while (std::getline(in, line)) handle(line);
            }
            flush();
        });
        if (names.empty()) throw std::runtime_error("no FASTA records found in " + fasta_path);
        record_names = std::move(names);
    }

    void build_from_vec(const std::vector<std::string>& seqs) {
        build_streaming([&](auto&& emit_seq) {
            for (const auto& s : seqs) emit_seq(s);
        });
    }

private:
    void pack_tile_meta(const std::vector<U64>& bb, const std::vector<U32>& fc, const std::vector<U32>& rc, U32 max_occ) {
        const U32 T = U32(bb.size());
        U32 bb_bits = bits_for(total_bases);
        U32 need_occ_bits = bits_for(max_occ);
        occ_overflow.clear();
        U32 avail_occ = (bb_bits + 16u < 63u) ? (64u - bb_bits - 16u) : 1u;
        fused_occ_bits = std::min(need_occ_bits, avail_occ);
        fused_occ_mask = PackedWords64::make_mask(fused_occ_bits);
        fused_bb_shift = 16u + fused_occ_bits;
        tile_occ_bits = fused_occ_bits;
        tile_occ_mask = fused_occ_mask;
        fused_tm.assign(size_t(T) + 1, 0ULL);
        const bool can_ovf = (need_occ_bits > fused_occ_bits);
        for (U32 t = 0; t < T; ++t) {
            U32 occ = fc[t] + rc[t];
            if (can_ovf && U64(occ) >= fused_occ_mask) {
                occ_overflow.emplace_back(t, occ);
                fused_tm[t] = (bb[t] << fused_bb_shift) | fused_occ_mask;
            } else {
                fused_tm[t] = (bb[t] << fused_bb_shift) | U64(occ);
            }
        }
        fused_tm[T] = total_bases << fused_bb_shift;
    }

    void pack_fused_bit_off(const std::vector<U64>& tmp_bo, U64 tot_bits) {
        const U32 T = n_tiles;
        total_stream_bits_saved = tot_bits;
        const size_t n_sb = (size_t(T) >> FUSED_BSH) + 2;
        stream_super_off.assign(n_sb, 0ULL);
        bit_off_ovf.clear();
        const U64 clr_mask = ~(0xFFFFULL << fused_occ_bits);
        for (size_t sb = 0; (sb << FUSED_BSH) <= size_t(T); ++sb) {
            stream_super_off[sb] = tmp_bo[sb << FUSED_BSH];
        }
        for (U32 t = 0; t < T; ++t) {
            U64 base = stream_super_off[t >> FUSED_BSH];
            U64 rel = tmp_bo[t] - base;
            fused_tm[t] &= clr_mask;
            if (rel >= 0xFFFFULL) {
                bit_off_ovf.emplace_back(t, tmp_bo[t]);
                fused_tm[t] |= (0xFFFFULL << fused_occ_bits);
            } else {
                fused_tm[t] |= (rel << fused_occ_bits);
            }
        }
        fused_tm[T] &= clr_mask;
    }

    void build_lot_bkt() {
        if (M == 0 || n_tiles == 0) {
            lot_bkt_sh = 0;
            tile_to_anc_bkt.assign(1, 0u);
            return;
        }
        U32 target_bkt = std::max<U32>(1024u, 2u * M);
        U32 sh = 0;
        while ((n_tiles >> sh) > target_bkt && sh < 24u) ++sh;
        lot_bkt_sh = sh;
        size_t nb = size_t(n_tiles >> sh) + 2;
        tile_to_anc_bkt.assign(nb, M);
        U32 a = 0;
        for (size_t b = 0; b < nb; ++b) {
            U32 t_start = U32(b << sh);
            while (a < M && anc_tile_start[a + 1] <= t_start) ++a;
            tile_to_anc_bkt[b] = a;
        }
    }

    void build_gk_offsets() {
        const size_t ngk = group_keys.size();
        if (ngk == 0) {
            gk_p_bits = 0;
            gk_offsets.clear();
            return;
        }
        U32 pb = 0;
        while (pb < 20u && pb < 2u * cfg.k_min && (size_t(1ULL << pb) * 4ULL) < ngk) ++pb;
        gk_p_bits = pb;
        const size_t n_gb = size_t(1ULL << pb);
        gk_offsets.assign(n_gb + 1, 0u);
        const U32 shift = 2u * cfg.k_min - pb;
        for (size_t i = 0; i < ngk; ++i) {
            size_t gb = (pb > 0) ? size_t(group_keys[i] >> shift) : 0u;
            ++gk_offsets[gb + 1];
        }
        for (size_t i = 1; i <= n_gb; ++i) gk_offsets[i] += gk_offsets[i - 1];
    }

    // ---- Layer 2: Canonical m-mer Minimizers + Bit-Tight Arrays + Multi-Pass Bucket-Parallel Heavy ----
    void build_layer2() {
        const U32 k_min = cfg.k_min;
        const U32 win = cfg.window;
        const U32 m_len = k_min + 1 - win;
        const U32 key_bits = 2 * m_len;
        const U32 T = n_tiles;

        U64 sum_starts = 0;
        U32 max_vs = 0;
        for (U32 id = 0; id < T; ++id) {
            U32 vs = tile_valid_starts(id);
            sum_starts += vs;
            if (vs > max_vs) max_vs = vs;
        }
        // Tightened light_pos_bits: max mpos is (max_vs - 1) + (win - 1) = max_vs + win - 2!
        U32 max_mpos = (max_vs > 0) ? (max_vs + win - 2u) : 0u;
        // Also must hold x < max_vs for heavy group_addresses -> max(max_mpos, max_vs - 1) == max_mpos (since win >= 1)
        light_pos_bits = bits_for(max_mpos);
        const U32 id_bits = bits_for(T > 0 ? T - 1 : 0);
        const U32 slot_width = id_bits + light_pos_bits + 1;
        const U32 pos_shift = light_pos_bits + 1;

        // Canonical m-mers emit ~2.1 / (w+1) postings per valid start (vs ~3.4 directed)
        U64 est_light = (sum_starts * 3ULL) / (U64(win) + 1ULL) + 1ULL;
        U32 min_p = (key_bits > 32) ? (key_bits - 32) : 0u;
        U32 p_bits = std::max(min_p, std::min<U32>(14u, key_bits));
        while (p_bits < 24 && p_bits < key_bits && (1ULL << p_bits) * 16ULL < est_light) ++p_bits;
        p_bits_val = p_bits;
        low_bits = (key_bits > p_bits) ? (key_bits - p_bits) : 0u;
        const U64 lmask = (low_bits == 0) ? 0ULL : ((U64(1) << low_bits) - 1ULL);
        const size_t nb = size_t(1ULL << p_bits);

        U32 pass_bits = cfg.force_pass_bits;
        if (pass_bits == 0) {
            if (T > 80000000u) pass_bits = 4;
            else if (T > 30000000u) pass_bits = 3;
            else if (T > 2000000u) pass_bits = 2;
        }
        pass_bits = std::min(pass_bits, p_bits);
        const U32 n_passes = 1u << pass_bits;
        const U32 pass_shift = key_bits - pass_bits;

        const U64 kmask = (U64(1) << (2u * k_min)) - 1ULL;
        const U32 k_rshift = 2u * (k_min - 1u);
        const U64 mmask = (U64(1) << (2u * m_len)) - 1ULL;
        const U32 m_rshift = 2u * (m_len - 1u);
        const bool maybe_pal = ((m_len & 1u) == 0u);

        const bool do_mod_min = use_mod_min();

        // O(1) canonical m-mer (or t=6 mod-minimizer) monotonic-deque scanner
        auto scan_tile_canon = [&](U32 id, auto&& emit_kmer) {
            U64 bb; U32 n, occ;
            get_tile_meta(id, bb, n, occ);
            if (n == 0) return;
            const U32 L = n + k_min - 1; // guaranteed <= SLT_M + 30 = 286 <= 512
            uint8_t b[512];
            for (U32 i = 0; i < L; ++i) {
                U64 pos = bb + i;
                b[i] = uint8_t((dna[size_t(pos >> 5)] >> (62u - 2u * U32(pos & 31ULL))) & 3ULL);
            }
            const U32 nm = n + win - 1;
            U64 cm[512];
            uint8_t cdir[512]; // 0=fwd, 1=rc, 2=palindrome
            U64 fcur = 0, rcur = 0;
            for (U32 i = 0; i < m_len; ++i) {
                fcur = (fcur << 2) | U64(b[i]);
                rcur = (rcur >> 2) | (U64(3u ^ b[i]) << m_rshift);
            }
            cm[0] = (rcur < fcur) ? rcur : fcur;
            cdir[0] = (maybe_pal && rcur == fcur) ? 2u : uint8_t(rcur < fcur ? 1u : 0u);
            for (U32 q = 1; q < nm; ++q) {
                U64 nb_b = U64(b[q + m_len - 1]);
                fcur = ((fcur << 2) | nb_b) & mmask;
                rcur = (rcur >> 2) | ((3ULL ^ nb_b) << m_rshift);
                cm[q] = (rcur < fcur) ? rcur : fcur;
                cdir[q] = (maybe_pal && rcur == fcur) ? 2u : uint8_t(rcur < fcur ? 1u : 0u);
            }
            if (do_mod_min) {
                const auto& lut = mod6_lut();
                const U32 nt = k_min - 5u;
                const U32 n6 = L - 5u;
                U32 h6[512];
                U32 cur6 = 0;
                for (U32 i = 0; i < 6u; ++i) cur6 = (cur6 << 2) | U32(b[i]);
                h6[0] = lut[cur6];
                for (U32 t = 1; t < n6; ++t) {
                    cur6 = ((cur6 << 2) | U32(b[t + 5u])) & 4095u;
                    h6[t] = lut[cur6];
                }
                U32 dqf[512], dqr[512];
                U32 f_hd = 0, f_tl = 0, r_hd = 0, r_tl = 0;
                for (U32 t = 0; t + 1 < nt; ++t) {
                    while (f_tl > f_hd && h6[dqf[f_tl - 1]] > h6[t]) --f_tl;
                    dqf[f_tl++] = t;
                    while (r_tl > r_hd && h6[dqr[r_tl - 1]] >= h6[t]) --r_tl;
                    dqr[r_tl++] = t;
                }
                U64 fw = 0, rw = 0;
                for (U32 i = 0; i < k_min; ++i) {
                    fw = (fw << 2) | U64(b[i]);
                    rw = (rw >> 2) | (U64(3u ^ b[i]) << k_rshift);
                }
                for (U32 x = 0; x < n; ++x) {
                    if (x > 0) {
                        U64 nb_b = U64(b[x + k_min - 1]);
                        fw = ((fw << 2) | nb_b) & kmask;
                        rw = (rw >> 2) | ((3ULL ^ nb_b) << k_rshift);
                    }
                    U32 t = x + nt - 1u;
                    while (f_tl > f_hd && h6[dqf[f_tl - 1]] > h6[t]) --f_tl;
                    dqf[f_tl++] = t;
                    while (dqf[f_hd] < x) ++f_hd;
                    while (r_tl > r_hd && h6[dqr[r_tl - 1]] >= h6[t]) --r_tl;
                    dqr[r_tl++] = t;
                    while (dqr[r_hd] < x) ++r_hd;

                    U32 dir = (rw < fw) ? 1u : 0u;
                    U32 best_x = dir ? (t - dqr[r_hd]) : (dqf[f_hd] - x);
                    U32 phase = best_x % win;
                    U32 qmin = dir ? (x + win - 1u - phase) : (x + phase);
                    U64 anc = cm[qmin];
                    U32 sbit = (cdir[qmin] == 2u) ? dir : U32(cdir[qmin]);
                    U64 cw = dir ? rw : fw;
                    emit_kmer(x, cw, dir, anc, qmin, sbit);
                }
                return;
            }
            U64 ch[512];
            for (U32 q = 0; q < nm; ++q) ch[q] = mix64(cm[q]);
            U32 dqf[512], dqr[512];
            U32 f_hd = 0, f_tl = 0, r_hd = 0, r_tl = 0;
            for (U32 q = 0; q + 1 < win; ++q) {
                while (f_tl > f_hd && ch[dqf[f_tl - 1]] > ch[q]) --f_tl;
                dqf[f_tl++] = q;
                while (r_tl > r_hd && ch[dqr[r_tl - 1]] >= ch[q]) --r_tl;
                dqr[r_tl++] = q;
            }
            U64 fw = 0, rw = 0;
            for (U32 i = 0; i < k_min; ++i) {
                fw = (fw << 2) | U64(b[i]);
                rw = (rw >> 2) | (U64(3u ^ b[i]) << k_rshift);
            }
            for (U32 x = 0; x < n; ++x) {
                if (x > 0) {
                    U64 nb_b = U64(b[x + k_min - 1]);
                    fw = ((fw << 2) | nb_b) & kmask;
                    rw = (rw >> 2) | ((3ULL ^ nb_b) << k_rshift);
                }
                U32 q = x + win - 1;
                while (f_tl > f_hd && ch[dqf[f_tl - 1]] > ch[q]) --f_tl;
                dqf[f_tl++] = q;
                while (dqf[f_hd] < x) ++f_hd;
                while (r_tl > r_hd && ch[dqr[r_tl - 1]] >= ch[q]) --r_tl;
                dqr[r_tl++] = q;
                while (dqr[r_hd] < x) ++r_hd;

                U32 dir = (rw < fw) ? 1u : 0u;
                U32 qmin = dir ? dqr[r_hd] : dqf[f_hd];
                U64 anc = cm[qmin];
                U32 sbit = (cdir[qmin] == 2u) ? dir : U32(cdir[qmin]);
                U64 cw = dir ? rw : fw;
                emit_kmer(x, cw, dir, anc, qmin, sbit);
            }
        };

        int n_threads = 1;
#ifdef _OPENMP
        n_threads = (cfg.num_threads == 0) ? std::max(1, omp_get_max_threads()) : std::max(1, int(cfg.num_threads));
#endif

        std::vector<U64> heavy;
        const size_t est_res = size_t(std::min<U64>(est_light, (sum_starts * 2ULL) / (U64(win) + 1ULL) + 1024ULL));
        flat_lows.reset_for_append(low_bits, est_res);
        std::vector<U64> tmp_lslots; tmp_lslots.reserve(est_res);
        std::vector<U64> tmp_offsets(nb + 1, 0);

        // CSG (Canonical Super-k-mer Equivalence Group) temporary buffers
        csg_meta.clear();
        csg_occ_overflow.clear();
        csg_members.clear();
        std::vector<U64> tmp_csg_starts;
        tmp_csg_starts.push_back(0);
        std::vector<U64> tmp_csg_occ;
        const U32 csg_mem_width = id_bits + light_pos_bits;
        csg_members.reset_for_append(csg_mem_width, 0);

        struct CsgEntry {
            U64 w0;
            U64 w1;
            U32 meta; // (sbit << 16) | (sh_lo << 8) | sh_hi
            U32 id;
            U32 mpos;
            bool same_class(const CsgEntry& o) const {
                return meta == o.meta && w0 == o.w0 && w1 == o.w1;
            }
            bool operator<(const CsgEntry& o) const {
                if (meta != o.meta) return meta < o.meta;
                if (w0 != o.w0) return w0 < o.w0;
                if (w1 != o.w1) return w1 < o.w1;
                if (id != o.id) return id < o.id;
                return mpos < o.mpos;
            }
        };
        std::vector<CsgEntry> csg_buf;
        const U64 lpos_mask = (U64(1) << light_pos_bits) - 1ULL;
        static constexpr size_t CSG_MIN_CLASS = 4;

        auto emit_anc_group = [&](U64 full_anc, auto&& get_triple, size_t G) {
            if (G >= CSG_MIN_CLASS) {
                csg_buf.resize(G);
                for (size_t idx = 0; idx < G; ++idx) {
                    U32 id = 0, mpos = 0, sbit = 0;
                    get_triple(idx, id, mpos, sbit);
                    U64 bb; U32 vs, occ;
                    get_tile_meta(id, bb, vs, occ);
                    U32 sh_lo = (mpos >= vs) ? (mpos - vs + 1u) : 0u;
                    U32 sh_hi = std::min<U32>(win - 1u, mpos);
                    U32 span_start = mpos - sh_hi;
                    U32 span_len = (sh_hi - sh_lo) + k_min;
                    U32 l0 = std::min<U32>(span_len, 32u);
                    U32 l1 = span_len - l0;
                    U64 w0 = bits_at_raw(bb + span_start, l0);
                    U64 w1 = (l1 > 0u) ? bits_at_raw(bb + span_start + 32u, l1) : 0ULL;
                    U32 meta = (sbit << 16) | (sh_lo << 8) | sh_hi;
                    csg_buf[idx] = {w0, w1, meta, id, mpos};
                }
                std::sort(csg_buf.begin(), csg_buf.end());
                size_t n_slots = 0;
                for (size_t a = 0; a < G; ) {
                    size_t b = a + 1;
                    while (b < G && csg_buf[b].same_class(csg_buf[a])) ++b;
                    n_slots += (b - a < CSG_MIN_CLASS) ? (b - a) : 1;
                    a = b;
                }
                if (n_slots > cfg.heavy_thresh) {
                    heavy.push_back(full_anc);
                    return;
                }
                size_t bkt = size_t(full_anc >> low_bits);
                tmp_offsets[bkt + 1] += U64(n_slots);
                U64 low_val = full_anc & lmask;
                for (size_t a = 0; a < G; ) {
                    size_t b = a + 1;
                    while (b < G && csg_buf[b].same_class(csg_buf[a])) ++b;
                    U32 sbit = csg_buf[a].meta >> 16;
                    if (b - a < CSG_MIN_CLASS) {
                        for (size_t q = a; q < b; ++q) {
                            flat_lows.push_back(low_val);
                            tmp_lslots.push_back(LightSlot::pack(csg_buf[q].id, csg_buf[q].mpos, sbit));
                        }
                    } else {
                        flat_lows.push_back(low_val);
                        U64 gid = U64(T) + U64(tmp_csg_occ.size());
                        if (gid >= (1ULL << 32)) throw std::runtime_error("T + n_csg exceeds UINT32_MAX");
                        U64 cocc = 0;
                        for (size_t q = a; q < b; ++q) {
                            cocc += tile_occ_cnt(csg_buf[q].id);
                            csg_members.push_back((U64(csg_buf[q].id) << light_pos_bits) | U64(csg_buf[q].mpos));
                        }
                        tmp_csg_occ.push_back(cocc);
                        tmp_csg_starts.push_back(csg_members.count);
                        tmp_lslots.push_back(LightSlot::pack(U32(gid), csg_buf[a].mpos, sbit));
                    }
                    a = b;
                }
                return;
            }
            if (G > cfg.heavy_thresh) {
                heavy.push_back(full_anc);
                return;
            }
            size_t bkt = size_t(full_anc >> low_bits);
            tmp_offsets[bkt + 1] += U64(G);
            U64 low_val = full_anc & lmask;
            for (size_t idx = 0; idx < G; ++idx) {
                U32 id = 0, mpos = 0, sbit = 0;
                get_triple(idx, id, mpos, sbit);
                flat_lows.push_back(low_val);
                tmp_lslots.push_back(LightSlot::pack(id, mpos, sbit));
            }
        };

        U32 bkt_bits = (n_threads > 1 && key_bits > pass_bits + 6u) ? 6u : 0u;
        if (slot_width <= 63u && key_bits > pass_bits && (key_bits - pass_bits - bkt_bits) + slot_width > 64u) {
            U32 need = (key_bits - pass_bits) + slot_width - 64u;
            if (need <= 8u && key_bits > pass_bits + need) bkt_bits = std::max(bkt_bits, need);
        }
        const U32 n_bkts = 1u << bkt_bits;
        const U32 bkt_shift = (bkt_bits > 0) ? (key_bits - pass_bits - bkt_bits) : 0u;
        const U32 bkt_mask = n_bkts - 1u;

        // Single-U64 light posting optimization (stays active up to T >= 100M whole human genomes!)
        const U32 rem_anc_bits = key_bits - pass_bits - bkt_bits;
        const bool use_u64_post = (rem_anc_bits + slot_width <= 64u) && (slot_width <= 63u);
        const U64 rem_anc_mask = (rem_anc_bits == 64u) ? ~U64(0) : ((U64(1) << rem_anc_bits) - 1ULL);
        const U64 slot_mask = PackedWords64::make_mask(slot_width);

        if (use_u64_post) {
            std::vector<std::vector<U64>> bkts(n_bkts);
            for (U32 pass = 0; pass < n_passes; ++pass) {
                for (auto& bv : bkts) bv.clear();
                if (n_threads <= 1 || T < 4096) {
                    for (U32 id = 0; id < T; ++id) {
                        U32 last_pos = UINT32_MAX, last_bit = 2u;
                        U64 last_anc = 0;
                        scan_tile_canon(id, [&](U32, U64, U32, U64 anc, U32 mpos, U32 sbit) {
                            if (pass_bits > 0 && U32(anc >> pass_shift) != pass) return;
                            if (mpos != last_pos || anc != last_anc || sbit != last_bit) {
                                U32 bi = (bkt_bits > 0) ? (U32(anc >> bkt_shift) & bkt_mask) : 0u;
                                U64 pslot = (U64(id) << pos_shift) | (U64(mpos) << 1) | U64(sbit);
                                bkts[bi].push_back(((anc & rem_anc_mask) << slot_width) | pslot);
                                last_pos = mpos; last_anc = anc; last_bit = sbit;
                            }
                        });
                    }
                } else {
                    std::vector<std::vector<std::vector<U64>>> t_bkts(
                        static_cast<size_t>(n_threads), std::vector<std::vector<U64>>(n_bkts));
#ifdef _OPENMP
                    #pragma omp parallel num_threads(n_threads)
                    {
                        int tid = omp_get_thread_num();
                        auto& my_b = t_bkts[size_t(tid)];
                        #pragma omp for schedule(dynamic, 1024)
                        for (U32 id = 0; id < T; ++id) {
                            U32 last_pos = UINT32_MAX, last_bit = 2u;
                            U64 last_anc = 0;
                            scan_tile_canon(id, [&](U32, U64, U32, U64 anc, U32 mpos, U32 sbit) {
                                if (pass_bits > 0 && U32(anc >> pass_shift) != pass) return;
                                if (mpos != last_pos || anc != last_anc || sbit != last_bit) {
                                    U32 bi = (bkt_bits > 0) ? (U32(anc >> bkt_shift) & bkt_mask) : 0u;
                                    U64 pslot = (U64(id) << pos_shift) | (U64(mpos) << 1) | U64(sbit);
                                    my_b[bi].push_back(((anc & rem_anc_mask) << slot_width) | pslot);
                                    last_pos = mpos; last_anc = anc; last_bit = sbit;
                                }
                            });
                        }
                    }
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
                    for (U32 bi = 0; bi < n_bkts; ++bi) {
                        size_t tot = 0;
                        for (int t = 0; t < n_threads; ++t) tot += t_bkts[size_t(t)][bi].size();
                        bkts[bi].reserve(tot);
                        for (int t = 0; t < n_threads; ++t) {
                            auto& src = t_bkts[size_t(t)][bi];
                            bkts[bi].insert(bkts[bi].end(), src.begin(), src.end());
                            std::vector<U64>().swap(src);
                        }
                    }
#endif
                }
#ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1 && n_bkts > 1)
#endif
                for (U32 bi = 0; bi < n_bkts; ++bi) {
                    auto& post = bkts[bi];
                    std::sort(post.begin(), post.end());
                    post.erase(std::unique(post.begin(), post.end()), post.end());
                }
                for (U32 bi = 0; bi < n_bkts; ++bi) {
                    const U64 anc_hi = (pass_bits > 0 ? (U64(pass) << pass_shift) : 0ULL)
                                     | (bkt_bits > 0 ? (U64(bi) << bkt_shift) : 0ULL);
                    const auto& post = bkts[bi];
                    for (size_t i = 0; i < post.size(); ) {
                        U64 rem_k = post[i] >> slot_width;
                        size_t j = i + 1;
                        while (j < post.size() && (post[j] >> slot_width) == rem_k) ++j;
                        U64 full_anc = anc_hi | rem_k;
                        emit_anc_group(full_anc, [&](size_t idx, U32& id, U32& mpos, U32& sbit) {
                            U64 ps = post[i + idx] & slot_mask;
                            sbit = U32(ps & 1ULL);
                            mpos = U32((ps >> 1) & lpos_mask);
                            id = U32(ps >> pos_shift);
                        }, j - i);
                        i = j;
                    }
                }
            }
        } else {
            std::vector<std::vector<std::pair<U64, U64>>> bkts(n_bkts);
            for (U32 pass = 0; pass < n_passes; ++pass) {
                for (auto& bv : bkts) bv.clear();
                if (n_threads <= 1 || T < 4096) {
                    for (U32 id = 0; id < T; ++id) {
                        U32 last_pos = UINT32_MAX, last_bit = 2u;
                        U64 last_anc = 0;
                        scan_tile_canon(id, [&](U32, U64, U32, U64 anc, U32 mpos, U32 sbit) {
                            if (pass_bits > 0 && U32(anc >> pass_shift) != pass) return;
                            if (mpos != last_pos || anc != last_anc || sbit != last_bit) {
                                U32 bi = (bkt_bits > 0) ? (U32(anc >> bkt_shift) & bkt_mask) : 0u;
                                bkts[bi].push_back({anc, LightSlot::pack(id, mpos, sbit)});
                                last_pos = mpos; last_anc = anc; last_bit = sbit;
                            }
                        });
                    }
                } else {
                    std::vector<std::vector<std::vector<std::pair<U64, U64>>>> t_bkts(
                        static_cast<size_t>(n_threads), std::vector<std::vector<std::pair<U64, U64>>>(n_bkts));
#ifdef _OPENMP
                    #pragma omp parallel num_threads(n_threads)
                    {
                        int tid = omp_get_thread_num();
                        auto& my_b = t_bkts[size_t(tid)];
                        #pragma omp for schedule(dynamic, 1024)
                        for (U32 id = 0; id < T; ++id) {
                            U32 last_pos = UINT32_MAX, last_bit = 2u;
                            U64 last_anc = 0;
                            scan_tile_canon(id, [&](U32, U64, U32, U64 anc, U32 mpos, U32 sbit) {
                                if (pass_bits > 0 && U32(anc >> pass_shift) != pass) return;
                                if (mpos != last_pos || anc != last_anc || sbit != last_bit) {
                                    U32 bi = (bkt_bits > 0) ? (U32(anc >> bkt_shift) & bkt_mask) : 0u;
                                    my_b[bi].push_back({anc, LightSlot::pack(id, mpos, sbit)});
                                    last_pos = mpos; last_anc = anc; last_bit = sbit;
                                }
                            });
                        }
                    }
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
                    for (U32 bi = 0; bi < n_bkts; ++bi) {
                        size_t tot = 0;
                        for (int t = 0; t < n_threads; ++t) tot += t_bkts[size_t(t)][bi].size();
                        bkts[bi].reserve(tot);
                        for (int t = 0; t < n_threads; ++t) {
                            auto& src = t_bkts[size_t(t)][bi];
                            bkts[bi].insert(bkts[bi].end(), src.begin(), src.end());
                            std::vector<std::pair<U64, U64>>().swap(src);
                        }
                    }
#endif
                }
#ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1 && n_bkts > 1)
#endif
                for (U32 bi = 0; bi < n_bkts; ++bi) {
                    auto& post = bkts[bi];
                    std::sort(post.begin(), post.end());
                    post.erase(std::unique(post.begin(), post.end()), post.end());
                }
                for (U32 bi = 0; bi < n_bkts; ++bi) {
                    const auto& post = bkts[bi];
                    for (size_t i = 0; i < post.size(); ) {
                        size_t j = i + 1;
                        while (j < post.size() && post[j].first == post[i].first) ++j;
                        emit_anc_group(post[i].first, [&](size_t idx, U32& id, U32& mpos, U32& sbit) {
                            U64 a = post[i + idx].second;
                            id = LightSlot::id(a);
                            mpos = LightSlot::pos(a);
                            sbit = LightSlot::bit(a);
                        }, j - i);
                        i = j;
                    }
                }
            }
        }
        flat_lows.shrink_to_exact();
        csg_members.shrink_to_exact();
        pack_csg_meta(tmp_csg_starts, tmp_csg_occ);
        const U64 n_csg = U64(tmp_csg_occ.size());
        const U32 lslot_id_bits = bits_for((U64(T) + n_csg > 0) ? (U64(T) + n_csg - 1ULL) : 0ULL);
        const U32 light_slot_width = lslot_id_bits + light_pos_bits + 1u;
        light_slots.allocate(tmp_lslots.size(), light_slot_width);
        for (size_t i = 0; i < tmp_lslots.size(); ++i) {
            U64 a = tmp_lslots[i];
            light_slots.set(i, (U64(LightSlot::id(a)) << pos_shift)
                             | (U64(LightSlot::pos(a)) << 1)
                             | U64(LightSlot::bit(a)));
        }
        std::vector<U64>().swap(tmp_lslots);

        for (size_t i = 1; i <= nb; ++i) tmp_offsets[i] += tmp_offsets[i - 1];
        const U64 n_light = tmp_offsets[nb];
        std::vector<uint64_t> has_hv_bits((nb + 63) / 64, 0);
        for (U64 hk : heavy) {
            size_t b = size_t(hk >> low_bits);
            has_hv_bits[b >> 6] |= 1ULL << (b & 63);
        }
        offsets.allocate(nb + 1, bits_for(n_light) + 1u);
        for (size_t b = 0; b < nb; ++b) {
            U64 hv = (has_hv_bits[b >> 6] >> (b & 63)) & 1ULL;
            offsets.set(b, (tmp_offsets[b] << 1) | hv);
        }
        offsets.set(nb, n_light << 1);
        std::vector<U64>().swap(tmp_offsets);

        // Multi-pass 64-bucket parallel Heavy CSR (eliminates 20-29 GB OOM bomb & serial sort!)
        group_keys.clear();
        gk_offsets.clear();
        group_meta.clear();
        gocc_overflow.clear();
        group_addresses.clear();
        if (!heavy.empty()) {
            const U32 h_pass_bits = (T > 50000000u && heavy.size() > 1024) ? 4u
                                  : (T > 30000000u && heavy.size() > 1024) ? 3u
                                  : (T > 2000000u && heavy.size() > 1024) ? 2u : 0u;
            const U32 n_hpasses = 1u << h_pass_bits;
            const U32 h_pass_shift = 2u * k_min - h_pass_bits;
            const U32 hbkt_bits = (n_threads > 1) ? 6u : 0u;
            const U32 n_hbkts = 1u << hbkt_bits;
            const U32 hbkt_shift = 2u * k_min - h_pass_bits - hbkt_bits;
            const U32 hbkt_mask = n_hbkts - 1u;

            std::vector<U64> tmp_gs, tmp_gocc;
            tmp_gs.push_back(0);
            group_addresses.reset_for_append(slot_width, 0);
            std::vector<std::vector<std::pair<U64, U64>>> hbkts(n_hbkts);

            for (U32 hpass = 0; hpass < n_hpasses; ++hpass) {
                for (auto& bv : hbkts) bv.clear();
                auto is_heavy_anc = [&](U64 anc) -> bool {
                    size_t b = size_t(anc >> low_bits);
                    if (!((has_hv_bits[b >> 6] >> (b & 63)) & 1ULL)) return false;
                    return std::binary_search(heavy.begin(), heavy.end(), anc);
                };
                if (n_threads <= 1 || T < 4096) {
                    for (U32 id = 0; id < T; ++id) {
                        U64 last_anc = ~U64(0);
                        bool last_hv = false;
                        scan_tile_canon(id, [&](U32 x, U64 cw, U32 dir, U64 anc, U32, U32) {
                            if (anc != last_anc) { last_anc = anc; last_hv = is_heavy_anc(anc); }
                            if (!last_hv) return;
                            if (h_pass_bits > 0 && U32(cw >> h_pass_shift) != hpass) return;
                            U32 bi = (hbkt_bits > 0) ? (U32(cw >> hbkt_shift) & hbkt_mask) : 0u;
                            hbkts[bi].push_back({cw, LightSlot::pack(id, x, dir)});
                        });
                    }
                } else {
                    std::vector<std::vector<std::vector<std::pair<U64, U64>>>> thb(
                        static_cast<size_t>(n_threads), std::vector<std::vector<std::pair<U64, U64>>>(n_hbkts));
#ifdef _OPENMP
                    #pragma omp parallel num_threads(n_threads)
                    {
                        int tid = omp_get_thread_num();
                        auto& my_b = thb[size_t(tid)];
                        #pragma omp for schedule(dynamic, 1024)
                        for (U32 id = 0; id < T; ++id) {
                            U64 last_anc = ~U64(0);
                            bool last_hv = false;
                            scan_tile_canon(id, [&](U32 x, U64 cw, U32 dir, U64 anc, U32, U32) {
                                if (anc != last_anc) { last_anc = anc; last_hv = is_heavy_anc(anc); }
                                if (!last_hv) return;
                                if (h_pass_bits > 0 && U32(cw >> h_pass_shift) != hpass) return;
                                U32 bi = (hbkt_bits > 0) ? (U32(cw >> hbkt_shift) & hbkt_mask) : 0u;
                                my_b[bi].push_back({cw, LightSlot::pack(id, x, dir)});
                            });
                        }
                    }
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
                    for (U32 bi = 0; bi < n_hbkts; ++bi) {
                        size_t tot = 0;
                        for (int t = 0; t < n_threads; ++t) tot += thb[size_t(t)][bi].size();
                        hbkts[bi].reserve(tot);
                        for (int t = 0; t < n_threads; ++t) {
                            auto& src = thb[size_t(t)][bi];
                            hbkts[bi].insert(hbkts[bi].end(), src.begin(), src.end());
                            std::vector<std::pair<U64, U64>>().swap(src);
                        }
                    }
#endif
                }
#ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1 && n_hbkts > 1)
#endif
                for (U32 bi = 0; bi < n_hbkts; ++bi) {
                    auto& hp = hbkts[bi];
                    std::sort(hp.begin(), hp.end());
                    hp.erase(std::unique(hp.begin(), hp.end()), hp.end());
                }
                for (U32 bi = 0; bi < n_hbkts; ++bi) {
                    const auto& hp = hbkts[bi];
                    for (size_t i = 0; i < hp.size(); ) {
                        size_t j = i + 1;
                        while (j < hp.size() && hp[j].first == hp[i].first) ++j;
                        group_keys.push_back(hp[i].first);
                        U64 gocc = 0;
                        for (size_t q = i; q < j; ++q) {
                            U64 a = hp[q].second;
                            U32 hid = LightSlot::id(a);
                            gocc += tile_occ_cnt(hid);
                            group_addresses.push_back((U64(hid) << pos_shift)
                                                    | (U64(LightSlot::pos(a)) << 1)
                                                    | U64(LightSlot::bit(a)));
                        }
                        tmp_gocc.push_back(gocc);
                        tmp_gs.push_back(group_addresses.count);
                        i = j;
                    }
                }
            }
            group_addresses.shrink_to_exact();
            group_keys.shrink_to_fit();
            pack_group_meta(tmp_gs, tmp_gocc);
        }
        build_wave1_from_legacy(n_threads);
        fast_mod6.init(mod6_lut());
        clear_legacy_l2();
    }

    // ---- Native Wave-1 L2 Builder (Unified LEG + HashFP8Light + M1b-LocalShard Partitioned PTHash) ----
    void build_wave1_from_legacy(int n_threads) {
        w1.clear();
        w1.klen = cfg.k_min;
        w1.win = cfg.window;
        w1.pos_bits = light_pos_bits;
        w1.pos_shift = w1.pos_bits + 1u;
        w1.pos_mask = (U64(1) << w1.pos_bits) - 1ULL;
        w1.m_bits = 2u * (w1.klen + 1u - w1.win);
        w1.mask_m = (U64(1) << w1.m_bits) - 1ULL;
        const U32 nt = n_tiles;
        const U32 tid_bits = bits_for(nt > 0 ? nt - 1u : 0u);
        w1.leg.n_tiles = nt;
        w1.leg.tid_bits = tid_bits;

        const size_t ngk = group_keys.size();
        w1.n_heavy_keys = ngk;
        std::vector<std::pair<U64, U64>> hv_pairs;
        if (ngk > 0) {
            size_t dedup_thr = 1u << 24;
            for (size_t g = 0; g < ngk; ++g) {
                U64 cq = group_keys[g], rcq = rev64(cq, w1.klen);
                auto mi = minimizer64_canon(cq, rcq);
                U32 rev_sh = w1.win - 1u - mi.phase;
                U64 s0, s1, gocc;
                get_group_meta(g, s0, s1, gocc);
                for (U64 i = s0; i < s1; ++i) {
                    U64 a = group_addresses.at(size_t(i));
                    U32 d = U32(a & 1ULL), pos = U32((a >> 1) & w1.pos_mask), tid = U32(a >> w1.pos_shift);
                    U32 mp = pos + (d ? rev_sh : mi.phase), sb = mi.q_pal ? d : (d ^ mi.q_mdir);
                    hv_pairs.push_back({mi.anc, (U64(tid) << w1.pos_shift) | (U64(mp) << 1) | U64(sb)});
                }
                if (hv_pairs.size() >= dedup_thr) {
                    std::sort(hv_pairs.begin(), hv_pairs.end());
                    hv_pairs.erase(std::unique(hv_pairs.begin(), hv_pairs.end()), hv_pairs.end());
                    dedup_thr = std::max<size_t>(1u << 24, hv_pairs.size() * 2);
                }
            }
            std::sort(hv_pairs.begin(), hv_pairs.end());
            hv_pairs.erase(std::unique(hv_pairs.begin(), hv_pairs.end()), hv_pairs.end());
            hv_pairs.shrink_to_fit();
        }

        w1.hv_ancs.clear();
        std::vector<U64> hv_pair_off;
        for (size_t i = 0; i < hv_pairs.size(); ) {
            w1.hv_ancs.push_back(hv_pairs[i].first);
            hv_pair_off.push_back(i);
            size_t j = i + 1;
            while (j < hv_pairs.size() && hv_pairs[j].first == hv_pairs[i].first) ++j;
            i = j;
        }
        hv_pair_off.push_back(hv_pairs.size());
        w1.rebuild_hv_anc_off();

        // Unified LEG candidate map (c >= 2 across BOTH L2_L and L2_H)
        struct CandGrp { U64 mem_off; U32 len, ref_l, ref_h; uint8_t is_zero; U32 assigned_id; };
        std::vector<CandGrp> cands;
        std::vector<U64> cand_mems;
        size_t ht_cap = 1u << 16;
        std::vector<U32> ht(ht_cap, 0u);
        size_t ht_mask = ht_cap - 1;

        auto hash_key = [](const U64* p, U32 len, uint8_t isz) -> U64 {
            U64 h = 14695981039346656037ULL ^ (U64(len) << 1) ^ U64(isz);
            for (U32 i = 0; i < len; ++i) h = (h ^ p[i]) * 1099511628211ULL;
            return mix64(h);
        };
        auto rehash_ht = [&]() {
            size_t ncap = ht_cap * 2;
            std::vector<U32> nht(ncap, 0u);
            size_t nmask = ncap - 1;
            for (size_t ci = 0; ci < cands.size(); ++ci) {
                const auto& g = cands[ci];
                U64 h = hash_key(cand_mems.data() + g.mem_off, g.len, g.is_zero);
                size_t p = size_t(h) & nmask;
                while (nht[p] != 0u) p = (p + 1) & nmask;
                nht[p] = U32(ci + 1);
            }
            ht.swap(nht); ht_cap = ncap; ht_mask = nmask;
        };
        auto find_or_add = [&](const std::vector<U64>& key, uint8_t isz, bool is_heavy) -> U32 {
            if ((cands.size() + 1) * 2 >= ht_cap) rehash_ht();
            U32 len = U32(key.size());
            U64 h = hash_key(key.data(), len, isz);
            size_t p = size_t(h) & ht_mask;
            while (ht[p] != 0u) {
                U32 ci = ht[p] - 1u;
                auto& g = cands[ci];
                if (g.len == len && g.is_zero == isz &&
                    std::memcmp(cand_mems.data() + g.mem_off, key.data(), len * sizeof(U64)) == 0) {
                    if (is_heavy) ++g.ref_h; else ++g.ref_l;
                    return ci;
                }
                p = (p + 1) & ht_mask;
            }
            U32 ci = U32(cands.size());
            U64 off = cand_mems.size();
            cand_mems.insert(cand_mems.end(), key.begin(), key.end());
            cands.push_back({off, len, is_heavy ? 0u : 1u, is_heavy ? 1u : 0u, isz, UINT32_MAX});
            ht[p] = ci + 1u;
            return ci;
        };
        auto find_only = [&](const std::vector<U64>& key, uint8_t isz) -> U32 {
            U32 len = U32(key.size());
            U64 h = hash_key(key.data(), len, isz);
            size_t p = size_t(h) & ht_mask;
            while (ht[p] != 0u) {
                U32 ci = ht[p] - 1u;
                const auto& g = cands[ci];
                if (g.len == len && g.is_zero == isz &&
                    std::memcmp(cand_mems.data() + g.mem_off, key.data(), len * sizeof(U64)) == 0) {
                    return ci;
                }
                p = (p + 1) & ht_mask;
            }
            return UINT32_MAX;
        };

        struct CsgRec {
            U64 w0, w1_v; U32 meta, tid, mp; U64 tms;
            bool same_cls(const CsgRec& o) const { return meta == o.meta && w0 == o.w0 && w1_v == o.w1_v; }
            bool operator<(const CsgRec& o) const {
                if (meta != o.meta) return meta < o.meta;
                if (w0 != o.w0) return w0 < o.w0;
                if (w1_v != o.w1_v) return w1_v < o.w1_v;
                if (tid != o.tid) return tid < o.tid;
                return mp < o.mp;
            }
        };
        std::vector<CsgRec> cbuf;
        std::vector<U64> raw_tms, key_buf;

        auto make_key = [&](size_t a, size_t b, uint8_t& isz) -> bool {
            U32 mp0 = cbuf[a].mp;
            isz = 1u;
            for (size_t q = a + 1; q < b; ++q) if (cbuf[q].mp != mp0) { isz = 0u; break; }
            key_buf.clear();
            key_buf.reserve(b - a);
            if (isz) {
                for (size_t q = a; q < b; ++q) key_buf.push_back(U64(cbuf[q].tid));
                return true;
            }
            for (size_t q = a; q < b; ++q) {
                int d = int(cbuf[q].mp) - int(mp0);
                if (d < -256 || d > 255) return false;
                key_buf.push_back((U64(cbuf[q].tid) << 9) | U64(d + 256));
            }
            return true;
        };

        auto classify_raw = [&](const std::vector<U64>& tms_list) {
            cbuf.clear();
            cbuf.reserve(tms_list.size());
            for (U64 tms : tms_list) {
                U32 sb = U32(tms & 1ULL), mp = U32((tms >> 1) & w1.pos_mask), tid = U32(tms >> w1.pos_shift);
                U64 bb; U32 vs, occ;
                get_tile_meta(tid, bb, vs, occ);
                U32 sh_lo = (mp >= vs) ? (mp - vs + 1u) : 0u;
                U32 sh_hi = std::min<U32>(w1.win - 1u, mp);
                U32 sstart = mp - sh_hi, slen = (sh_hi - sh_lo) + w1.klen;
                U32 l0 = std::min<U32>(slen, 32u), l1 = slen - l0;
                U64 w0 = bits_at_raw(bb + sstart, l0);
                U64 w1v = (l1 > 0) ? bits_at_raw(bb + sstart + 32u, l1) : 0ULL;
                U32 meta = (sb << 16) | (sh_lo << 8) | sh_hi;
                cbuf.push_back({w0, w1v, meta, tid, mp, tms});
            }
            std::sort(cbuf.begin(), cbuf.end());
        };

        // Pass A1: stream L2_L minimizers
        U64 total_raw_light = 0;
        const size_t old_nb = (offsets.count > 0) ? size_t(offsets.count - 1) : 0;
        for (size_t ob = 0; ob < old_nb; ++ob) {
            U64 lo = offsets.at(ob) >> 1, hi = offsets.at(ob + 1) >> 1;
            for (U64 i = lo; i < hi; ) {
                U64 lv = low_bits ? flat_lows.at(size_t(i)) : 0ULL;
                U64 j = i + 1;
                while (j < hi && (low_bits == 0 || flat_lows.at(size_t(j)) == lv)) ++j;
                if (j - i == 1) {
                    U64 a = light_slots.at(size_t(i));
                    if (U32(a >> w1.pos_shift) < nt) { ++total_raw_light; i = j; continue; }
                }
                raw_tms.clear();
                for (U64 p = i; p < j; ++p) {
                    U64 a = light_slots.at(size_t(p));
                    U32 sb = U32(a & 1ULL), id = U32(a >> w1.pos_shift);
                    if (id < nt) {
                        raw_tms.push_back(a);
                    } else {
                        U64 s0, s1, cocc;
                        get_csg_meta(size_t(id - nt), s0, s1, cocc);
                        for (U64 mi = s0; mi < s1; ++mi) {
                            U64 mem = csg_members.at(size_t(mi));
                            U32 mid = U32(mem >> w1.pos_bits), mmp = U32(mem & w1.pos_mask);
                            raw_tms.push_back((U64(mid) << w1.pos_shift) | (U64(mmp) << 1) | U64(sb));
                        }
                    }
                }
                total_raw_light += raw_tms.size();
                if (raw_tms.size() >= 2) {
                    classify_raw(raw_tms);
                    for (size_t a = 0; a < cbuf.size(); ) {
                        size_t b = a + 1;
                        while (b < cbuf.size() && cbuf[b].same_cls(cbuf[a])) ++b;
                        if (b - a >= 2) {
                            uint8_t isz = 1;
                            if (make_key(a, b, isz)) find_or_add(key_buf, isz, false);
                        }
                        a = b;
                    }
                }
                i = j;
            }
        }

        // Pass A2: stream L2_H minimizers
        U64 total_raw_heavy = hv_pairs.size();
        for (size_t ai = 0; ai < w1.hv_ancs.size(); ++ai) {
            U64 p0 = hv_pair_off[ai], p1 = hv_pair_off[ai + 1];
            if (p1 - p0 < 2) continue;
            raw_tms.clear();
            raw_tms.reserve(size_t(p1 - p0));
            for (U64 p = p0; p < p1; ++p) raw_tms.push_back(hv_pairs[size_t(p)].second);
            classify_raw(raw_tms);
            for (size_t a = 0; a < cbuf.size(); ) {
                size_t b = a + 1;
                while (b < cbuf.size() && cbuf[b].same_cls(cbuf[a])) ++b;
                if (b - a >= 2) {
                    uint8_t isz = 1;
                    if (make_key(a, b, isz)) find_or_add(key_buf, isz, true);
                }
                a = b;
            }
        }

        // Pass B: Exact MDL + Power-of-2 Headroom Guard
        const U32 slot_w_base = tid_bits + w1.pos_shift;
        std::vector<std::pair<U64, U32>> accepted;
        U64 est_slots_saved = 0;
        for (U32 ci = 0; ci < cands.size(); ++ci) {
            const auto& g = cands[ci];
            U64 mem_w = g.is_zero ? U64(tid_bits) : U64(tid_bits + 9u);
            U64 sav = U64(g.ref_l) * (g.len - 1u) * (slot_w_base + 8ULL)
                    + U64(g.ref_h) * (g.len - 1u) * slot_w_base;
            U64 cost = U64(g.len) * mem_w + 32ULL;
            if (sav > cost) {
                accepted.push_back({sav - cost, ci});
                est_slots_saved += U64(g.ref_l + g.ref_h) * (g.len - 1u);
            }
        }
        U64 headroom = (U64(1) << tid_bits) - U64(nt);
        if (accepted.size() > headroom) {
            std::sort(accepted.begin(), accepted.end(),
                      [](const auto& a, const auto& b) { return (a.first != b.first) ? (a.first > b.first) : (a.second < b.second); });
            U64 extra_gain = 0;
            for (size_t i = size_t(headroom); i < accepted.size(); ++i) extra_gain += accepted[i].first;
            U64 est_surviving = (total_raw_light + total_raw_heavy > est_slots_saved)
                              ? (total_raw_light + total_raw_heavy - est_slots_saved) : 0ULL;
            if (extra_gain <= est_surviving) accepted.resize(size_t(headroom));
        }

        std::vector<U32> z_list, d_list;
        for (const auto& kv : accepted) {
            if (cands[kv.second].is_zero) z_list.push_back(kv.second);
            else d_list.push_back(kv.second);
        }
        w1.leg.n_zleg = U32(z_list.size());
        w1.leg.n_dleg = U32(d_list.size());
        if (U64(nt) + U64(w1.leg.n_zleg) + U64(w1.leg.n_dleg) >= (1ULL << 32))
            throw std::runtime_error("nt + n_leg exceeds UINT32_MAX");

        // Pack zleg
        {
            std::vector<U64> z_starts(size_t(w1.leg.n_zleg) + 1, 0), z_occs(w1.leg.n_zleg, 0), z_mems;
            for (U32 g = 0; g < w1.leg.n_zleg; ++g) {
                auto& cg = cands[z_list[g]];
                cg.assigned_id = nt + g;
                z_starts[g] = z_mems.size();
                U64 oc = 0;
                for (U32 k = 0; k < cg.len; ++k) {
                    U32 tid = U32(cand_mems[size_t(cg.mem_off + k)]);
                    oc += tile_occ_cnt(tid);
                    z_mems.push_back(tid);
                }
                z_occs[g] = oc;
            }
            z_starts[w1.leg.n_zleg] = z_mems.size();
            if (w1.leg.n_zleg > 0) {
                U32 st_b = bits_for(std::max<U64>(1, z_mems.size()));
                U32 max_ob = (st_b < 63u) ? (64u - st_b) : 1u;
                w1.leg.zocc_bits = choose_opt_occ_bits(z_occs, max_ob);
                w1.leg.zocc_mask = (1ULL << w1.leg.zocc_bits) - 1ULL;
                w1.leg.zleg_occ_ov.clear();
                w1.leg.zleg_meta.allocate(size_t(w1.leg.n_zleg) + 1, st_b + w1.leg.zocc_bits);
                for (U32 g = 0; g < w1.leg.n_zleg; ++g) {
                    U64 oc = z_occs[g];
                    if (oc >= w1.leg.zocc_mask) {
                        w1.leg.zleg_occ_ov.push_back({g, oc}); oc = w1.leg.zocc_mask;
                    }
                    w1.leg.zleg_meta.set(g, (z_starts[g] << w1.leg.zocc_bits) | oc);
                }
                w1.leg.zleg_meta.set(w1.leg.n_zleg, z_starts[w1.leg.n_zleg] << w1.leg.zocc_bits);
                w1.leg.zleg_members.allocate(z_mems.size(), tid_bits);
                for (size_t i = 0; i < z_mems.size(); ++i) w1.leg.zleg_members.set(i, z_mems[i]);
            }
        }
        // Pack dleg
        {
            std::vector<U64> d_starts(size_t(w1.leg.n_dleg) + 1, 0), d_occs(w1.leg.n_dleg, 0), d_mems;
            for (U32 g = 0; g < w1.leg.n_dleg; ++g) {
                auto& cg = cands[d_list[g]];
                cg.assigned_id = nt + w1.leg.n_zleg + g;
                d_starts[g] = d_mems.size();
                U64 oc = 0;
                for (U32 k = 0; k < cg.len; ++k) {
                    U64 ent = cand_mems[size_t(cg.mem_off + k)];
                    U32 tid = U32(ent >> 9);
                    oc += tile_occ_cnt(tid);
                    d_mems.push_back(ent);
                }
                d_occs[g] = oc;
            }
            d_starts[w1.leg.n_dleg] = d_mems.size();
            if (w1.leg.n_dleg > 0) {
                U32 st_b = bits_for(std::max<U64>(1, d_mems.size()));
                U32 max_ob = (st_b < 63u) ? (64u - st_b) : 1u;
                w1.leg.docc_bits = choose_opt_occ_bits(d_occs, max_ob);
                w1.leg.docc_mask = (1ULL << w1.leg.docc_bits) - 1ULL;
                w1.leg.dleg_occ_ov.clear();
                w1.leg.dleg_meta.allocate(size_t(w1.leg.n_dleg) + 1, st_b + w1.leg.docc_bits);
                for (U32 g = 0; g < w1.leg.n_dleg; ++g) {
                    U64 oc = d_occs[g];
                    if (oc >= w1.leg.docc_mask) {
                        w1.leg.dleg_occ_ov.push_back({g, oc}); oc = w1.leg.docc_mask;
                    }
                    w1.leg.dleg_meta.set(g, (d_starts[g] << w1.leg.docc_bits) | oc);
                }
                w1.leg.dleg_meta.set(w1.leg.n_dleg, d_starts[w1.leg.n_dleg] << w1.leg.docc_bits);
                w1.leg.dleg_members.allocate(d_mems.size(), tid_bits + 9u);
                for (size_t i = 0; i < d_mems.size(); ++i) w1.leg.dleg_members.set(i, d_mems[i]);
            }
        }

        // Emit collapsed L2_L directly into HashFP8Light via 2-pass streaming (zero new_light/tmp_slots!)
        const U32 max_id_all = nt + w1.leg.n_zleg + w1.leg.n_dleg;
        const U32 new_slot_w = bits_for(max_id_all > 0 ? max_id_all - 1u : 0u) + w1.pos_shift;
        {
            U64 nl_exact = total_raw_light;
            for (const auto& kv : accepted) nl_exact -= U64(cands[kv.second].ref_l) * U64(cands[kv.second].len - 1u);
            const size_t nl = size_t(nl_exact);
            w1.p_bits = std::min<U32>(1u, w1.m_bits);
            while (w1.p_bits < 26u && w1.p_bits < w1.m_bits && (1ULL << w1.p_bits) * 16ULL < nl) ++w1.p_bits;
            w1.bkt_shift = w1.m_bits - w1.p_bits;
            w1.fp_shift = (w1.bkt_shift >= 8u) ? (w1.bkt_shift - 8u) : 0u;
            const size_t nb = size_t(1ULL << w1.p_bits);

            auto stream_w1_light = [&](auto&& on_slot) {
                for (size_t ob = 0; ob < old_nb; ++ob) {
                    U64 lo = offsets.at(ob) >> 1, hi = offsets.at(ob + 1) >> 1, hi_part = U64(ob) << low_bits;
                    for (U64 i = lo; i < hi; ) {
                        U64 lv = low_bits ? flat_lows.at(size_t(i)) : 0ULL, j = i + 1;
                        while (j < hi && (low_bits == 0 || flat_lows.at(size_t(j)) == lv)) ++j;
                        U64 h_anc = w1.perm_anc(hi_part | lv);
                        if (j - i == 1) {
                            U64 a = light_slots.at(size_t(i));
                            if (U32(a >> w1.pos_shift) < nt) { on_slot(h_anc, a); i = j; continue; }
                        }
                        raw_tms.clear();
                        for (U64 p = i; p < j; ++p) {
                            U64 a = light_slots.at(size_t(p)); U32 sb = U32(a & 1ULL), id = U32(a >> w1.pos_shift);
                            if (id < nt) raw_tms.push_back(a);
                            else {
                                U64 s0, s1, cocc; get_csg_meta(size_t(id - nt), s0, s1, cocc);
                                for (U64 mi = s0; mi < s1; ++mi) {
                                    U64 mem = csg_members.at(size_t(mi));
                                    raw_tms.push_back((U64(mem >> w1.pos_bits) << w1.pos_shift) | (U64(mem & w1.pos_mask) << 1) | U64(sb));
                                }
                            }
                        }
                        if (raw_tms.size() == 1) on_slot(h_anc, raw_tms[0]);
                        else {
                            classify_raw(raw_tms);
                            for (size_t a = 0; a < cbuf.size(); ) {
                                size_t b = a + 1;
                                while (b < cbuf.size() && cbuf[b].same_cls(cbuf[a])) ++b;
                                U32 aid = UINT32_MAX; uint8_t isz = 1;
                                if (b - a >= 2 && make_key(a, b, isz)) {
                                    U32 ci = find_only(key_buf, isz);
                                    if (ci != UINT32_MAX) aid = cands[ci].assigned_id;
                                }
                                if (aid != UINT32_MAX) on_slot(h_anc, (U64(aid) << w1.pos_shift) | (U64(cbuf[a].mp) << 1) | U64(cbuf[a].meta >> 16));
                                else for (size_t q = a; q < b; ++q) on_slot(h_anc, cbuf[q].tms);
                                a = b;
                            }
                        }
                        i = j;
                    }
                }
            };
            std::vector<U32> cnt(nb, 0);
            stream_w1_light([&](U64 h_anc, U64) { ++cnt[size_t(h_anc >> w1.bkt_shift)]; });
            std::vector<U64> boff(nb + 1, 0);
            for (size_t b = 0; b < nb; ++b) boff[b + 1] = boff[b] + cnt[b];
            std::vector<U32>().swap(cnt);
            if (boff[nb] != nl_exact) throw std::runtime_error("Wave1 L2_L slot count mismatch");

            std::vector<uint8_t> has_hv_b(nb, 0);
            for (U64 a : w1.hv_ancs) has_hv_b[size_t(w1.perm_anc(a) >> w1.bkt_shift)] = 1;
            w1.offsets.allocate(nb + 1, bits_for(std::max<U64>(1, nl)) + 1u);
            for (size_t b = 0; b < nb; ++b) w1.offsets.set(b, (boff[b] << 1) | U64(has_hv_b[b]));
            w1.offsets.set(nb, boff[nb] << 1);
            std::vector<uint8_t>().swap(has_hv_b);

            w1.flat_fps.resize(nl); w1.light_slots.allocate(nl, new_slot_w);
            std::vector<U64> cur = boff;
            stream_w1_light([&](U64 h_anc, U64 slot) {
                U64 pos = cur[size_t(h_anc >> w1.bkt_shift)]++;
                w1.flat_fps[size_t(pos)] = uint8_t((h_anc >> w1.fp_shift) & 0xFFULL);
                w1.light_slots.set(size_t(pos), slot);
            });
            std::vector<U64>().swap(cur);
            offsets.clear(); flat_lows.clear(); light_slots.clear(); csg_meta.clear(); csg_members.clear();
            std::vector<std::pair<U32, U64>>().swap(csg_occ_overflow);

            std::vector<std::pair<uint8_t, U64>> tmp;
            for (size_t b = 0; b < nb; ++b) {
                U64 lo = boff[b], hi = boff[b + 1];
                if (hi - lo <= 1) continue;
                tmp.clear();
                for (U64 i = lo; i < hi; ++i) tmp.push_back({w1.flat_fps[size_t(i)], w1.light_slots.at(size_t(i))});
                std::sort(tmp.begin(), tmp.end(), [](const auto& x, const auto& y) {
                    return (x.first != y.first) ? (x.first < y.first) : (x.second < y.second);
                });
                for (size_t k = 0; k < tmp.size(); ++k) {
                    w1.flat_fps[size_t(lo + k)] = tmp[k].first;
                    w1.light_slots.assign_at(size_t(lo + k), tmp[k].second);
                }
            }
        }

        // Build M1b-LocalShard over L2_H using Unified LEG
        w1.anc_spans.assign(w1.hv_ancs.size() + 1, {0u, 0u});
        if (ngk > 0) {
            struct PendingHSlot {
                U32 rep_tid, rep_mp, sb;
                U64 slot_val;
                U32 mem_off, mem_cnt;
                bool operator<(const PendingHSlot& o) const {
                    if (rep_tid != o.rep_tid) return rep_tid < o.rep_tid;
                    if (rep_mp != o.rep_mp) return rep_mp < o.rep_mp;
                    return sb < o.sb;
                }
            };
            std::vector<U64> flat_anc_slots;
            std::vector<std::vector<std::pair<U64, U32>>> tms_to_loc(w1.hv_ancs.size());
            std::vector<PendingHSlot> pslots;
            std::vector<U64> tmp_mem_tms;

            for (size_t ai = 0; ai < w1.hv_ancs.size(); ++ai) {
                w1.anc_spans[ai].a_lo = U32(flat_anc_slots.size());
                U64 p0 = hv_pair_off[ai], p1 = hv_pair_off[ai + 1];
                raw_tms.clear();
                raw_tms.reserve(size_t(p1 - p0));
                for (U64 p = p0; p < p1; ++p) raw_tms.push_back(hv_pairs[size_t(p)].second);
                classify_raw(raw_tms);
                pslots.clear();
                tmp_mem_tms.clear();
                for (size_t a = 0; a < cbuf.size(); ) {
                    size_t b = a + 1;
                    while (b < cbuf.size() && cbuf[b].same_cls(cbuf[a])) ++b;
                    U32 aid = UINT32_MAX;
                    if (b - a >= 2) {
                        uint8_t isz = 1;
                        if (make_key(a, b, isz)) {
                            U32 ci = find_only(key_buf, isz);
                            if (ci != UINT32_MAX) aid = cands[ci].assigned_id;
                        }
                    }
                    if (aid != UINT32_MAX) {
                        U32 mo = U32(tmp_mem_tms.size());
                        for (size_t q = a; q < b; ++q) tmp_mem_tms.push_back(cbuf[q].tms);
                        U64 sv = (U64(aid) << w1.pos_shift) | (U64(cbuf[a].mp) << 1) | U64(cbuf[a].meta >> 16);
                        pslots.push_back({cbuf[a].tid, cbuf[a].mp, cbuf[a].meta >> 16, sv, mo, U32(b - a)});
                    } else {
                        for (size_t q = a; q < b; ++q) {
                            U32 mo = U32(tmp_mem_tms.size());
                            tmp_mem_tms.push_back(cbuf[q].tms);
                            pslots.push_back({cbuf[q].tid, cbuf[q].mp, cbuf[q].meta >> 16, cbuf[q].tms, mo, 1u});
                        }
                    }
                    a = b;
                }
                std::sort(pslots.begin(), pslots.end());
                auto& mvec = tms_to_loc[ai];
                mvec.reserve(size_t(p1 - p0));
                for (U32 loc = 0; loc < pslots.size(); ++loc) {
                    flat_anc_slots.push_back(pslots[loc].slot_val);
                    for (U32 q = 0; q < pslots[loc].mem_cnt; ++q)
                        mvec.push_back({tmp_mem_tms[pslots[loc].mem_off + q], loc});
                }
                std::sort(mvec.begin(), mvec.end());
            }
            w1.anc_spans[w1.hv_ancs.size()].a_lo = U32(flat_anc_slots.size());
            w1.anc_slots.allocate(flat_anc_slots.size(), new_slot_w);
            for (size_t i = 0; i < flat_anc_slots.size(); ++i) w1.anc_slots.set(i, flat_anc_slots[i]);
            std::vector<U64>().swap(flat_anc_slots);
            std::vector<std::pair<U64, U64>>().swap(hv_pairs);
            std::vector<U64>().swap(hv_pair_off);
            std::vector<CandGrp>().swap(cands);
            std::vector<U64>().swap(cand_mems);
            std::vector<U32>().swap(ht);

            struct KeyItem { U32 ai; U32 g; };
            std::vector<KeyItem> kitems(ngk);
            for (size_t g = 0; g < ngk; ++g) {
                U64 cq = group_keys[g], rcq = rev64(cq, w1.klen);
                auto mi = minimizer64_canon(cq, rcq);
                kitems[g] = {U32(w1.find_hv_anc(mi.anc)), U32(g)};
            }
            std::sort(kitems.begin(), kitems.end(), [](const KeyItem& a, const KeyItem& b) {
                return (a.ai != b.ai) ? (a.ai < b.ai) : (a.g < b.g);
            });

            std::vector<U32> heg_ai, heg_locs, key_local_v(ngk, 0u), tmp_locs;
            std::vector<U64> heg_occ, heg_off(1, 0ULL);
            struct VecHash {
                size_t operator()(const std::vector<U32>& v) const noexcept {
                    U64 h = 14695981039346656037ULL ^ v.size();
                    for (U32 x : v) h = (h ^ x) * 1099511628211ULL;
                    return size_t(h);
                }
            };
            std::unordered_map<std::vector<U32>, U32, VecHash> loc_heg_map;
            size_t ki = 0;
            for (size_t ai = 0; ai < w1.hv_ancs.size(); ++ai) {
                w1.anc_spans[ai].h_lo = U32(heg_ai.size());
                U32 alo = w1.anc_spans[ai].a_lo, S_ai = w1.anc_spans[ai + 1].a_lo - alo;
                const auto& mvec = tms_to_loc[ai];
                loc_heg_map.clear();
                U32 h_base = U32(heg_ai.size());
                while (ki < ngk && kitems[ki].ai == ai) {
                    U32 g = kitems[ki].g;
                    U64 cq = group_keys[g], rcq = rev64(cq, w1.klen);
                    auto mi = minimizer64_canon(cq, rcq);
                    U32 rev_sh = w1.win - 1u - mi.phase;
                    U64 s0, s1, gocc; get_group_meta(g, s0, s1, gocc);
                    tmp_locs.clear();
                    for (U64 i = s0; i < s1; ++i) {
                        U64 a = group_addresses.at(size_t(i));
                        U32 d = U32(a & 1ULL), pos = U32((a >> 1) & w1.pos_mask), tid = U32(a >> w1.pos_shift);
                        U32 mp = pos + (d ? rev_sh : mi.phase), sb = mi.q_pal ? d : (d ^ mi.q_mdir);
                        U64 tms = (U64(tid) << w1.pos_shift) | (U64(mp) << 1) | U64(sb);
                        auto it = std::lower_bound(mvec.begin(), mvec.end(), tms,
                                                   [](const std::pair<U64, U32>& x, U64 v) { return x.first < v; });
                        tmp_locs.push_back(it->second);
                    }
                    std::sort(tmp_locs.begin(), tmp_locs.end());
                    tmp_locs.erase(std::unique(tmp_locs.begin(), tmp_locs.end()), tmp_locs.end());
                    if (tmp_locs.size() == 1) key_local_v[g] = tmp_locs[0];
                    else {
                        auto it = loc_heg_map.find(tmp_locs);
                        U32 lh;
                        if (it == loc_heg_map.end()) {
                            lh = U32(heg_ai.size()) - h_base; loc_heg_map.emplace(tmp_locs, lh);
                            heg_ai.push_back(U32(ai)); heg_occ.push_back(gocc);
                            heg_locs.insert(heg_locs.end(), tmp_locs.begin(), tmp_locs.end());
                            heg_off.push_back(heg_locs.size());
                        } else lh = it->second;
                        key_local_v[g] = S_ai + lh;
                    }
                    ++ki;
                }
                std::vector<std::pair<U64, U32>>().swap(tms_to_loc[ai]);
            }
            w1.anc_spans[w1.hv_ancs.size()].h_lo = U32(heg_ai.size());
            std::vector<std::vector<std::pair<U64, U32>>>().swap(tms_to_loc);
            group_meta.clear(); group_addresses.clear(); std::vector<std::pair<U32, U64>>().swap(gocc_overflow);

            // Encode HEG stream & free flat CSR hegs BEFORE PTHash allocates!
            w1.n_hegs = heg_ai.size();
            if (w1.n_hegs > 0) {
                CladeBitWriter bw; std::vector<U64> boffs(w1.n_hegs + 1, 0);
                for (size_t i = 0; i < w1.n_hegs; ++i) {
                    boffs[i] = bw.nbits;
                    U32 ai = heg_ai[i], alo = w1.anc_spans[ai].a_lo, S = w1.anc_spans[ai + 1].a_lo - alo;
                    U32 w_loc = bits_for(std::max<U32>(1, S - 1u));
                    U32* lptr = heg_locs.data() + size_t(heg_off[i]);
                    U32 deg = U32(heg_off[i + 1] - heg_off[i]);
                    if (U64(S) < U64(deg) * U64(w_loc)) {
                        bw.put_bits(1u, 1u); size_t lp = 0;
                        for (U32 s = 0; s < S; ++s) {
                            if (lp < deg && lptr[lp] == s) { bw.put_bits(1u, 1u); ++lp; } else bw.put_bits(0u, 1u);
                        }
                    } else {
                        bw.put_bits(0u, 1u); size_t best_j = 0;
                        for (size_t j = 0; j < deg; ++j)
                            if (U32(w1.anc_slots.at(size_t(alo) + size_t(lptr[j])) >> w1.pos_shift) < nt) { best_j = j; break; }
                        if (best_j != 0) std::swap(lptr[0], lptr[best_j]);
                        for (U32 j = 0; j < deg; ++j) bw.put_bits(lptr[j], w_loc);
                    }
                }
                boffs[w1.n_hegs] = bw.nbits;
                std::vector<U32>().swap(heg_ai); std::vector<U32>().swap(heg_locs); std::vector<U64>().swap(heg_off);
                bw.trim_to_exact(2); w1.heg_stream = std::move(bw.words);

                size_t n_sb = (w1.n_hegs + 31) / 32; w1.heg_super_boff.assign(n_sb + 1, 0ULL);
                U64 max_rel = 1;
                for (size_t sb = 0; sb < n_sb; ++sb) {
                    size_t h0 = sb * 32, h1 = std::min(w1.n_hegs, h0 + 32);
                    w1.heg_super_boff[sb] = boffs[h0];
                    for (size_t h = h0; h <= h1; ++h) max_rel = std::max(max_rel, boffs[h] - boffs[h0]);
                }
                w1.heg_super_boff[n_sb] = boffs[w1.n_hegs];
                w1.heg_rel_bits = bits_for(max_rel);
                w1.heg_occ_bits = choose_opt_occ_bits(heg_occ, (w1.heg_rel_bits < 63u) ? (64u - w1.heg_rel_bits) : 1u);
                w1.heg_occ_mask = (1ULL << w1.heg_occ_bits) - 1ULL;
                w1.heg_occ_ov.clear();
                w1.heg_meta.allocate(w1.n_hegs + 1, w1.heg_rel_bits + w1.heg_occ_bits);
                for (size_t h = 0; h < w1.n_hegs; ++h) {
                    U64 rel = boffs[h] - w1.heg_super_boff[h >> 5], oc = heg_occ[h];
                    if (oc >= w1.heg_occ_mask) { w1.heg_occ_ov.push_back({U32(h), oc}); oc = w1.heg_occ_mask; }
                    w1.heg_meta.set(h, (rel << w1.heg_occ_bits) | oc);
                }
                w1.heg_meta.set(w1.n_hegs, (boffs[w1.n_hegs] - w1.heg_super_boff[w1.n_hegs >> 5]) << w1.heg_occ_bits);
                std::vector<U64>().swap(heg_occ);
            }

            std::vector<U64> skeys[4]; std::vector<U32> svals[4];
            for (const auto& item : kitems) {
                U32 ai = item.ai, g = item.g;
                U32 tot_v = (w1.anc_spans[ai + 1].a_lo - w1.anc_spans[ai].a_lo) + (w1.anc_spans[ai + 1].h_lo - w1.anc_spans[ai].h_lo);
                U32 sh = (tot_v <= 16u) ? 0u : ((tot_v <= 256u) ? 1u : ((tot_v <= 65536u) ? 2u : 3u));
                skeys[sh].push_back(group_keys[g]); svals[sh].push_back(key_local_v[g]);
            }
            std::vector<U64>().swap(group_keys); std::vector<KeyItem>().swap(kitems); std::vector<U32>().swap(key_local_v);

            for (U32 sh = 0; sh < 4u; ++sh) {
                if (skeys[sh].empty()) continue;
                w1.phf[sh].build(skeys[sh], 3.8, 0.985, n_threads);
                if (sh == 0u) {
                    w1.val4.assign((skeys[0].size() + 1) / 2, 0u);
                    for (size_t i = 0; i < skeys[0].size(); ++i) {
                        U64 pos = w1.phf[0].lookup(skeys[0][i]);
                        w1.val4[size_t(pos >> 1)] |= uint8_t((svals[0][i] & 0xFu) << ((pos & 1ULL) << 2));
                    }
                } else if (sh == 1u) {
                    w1.val8.assign(skeys[1].size(), 0u);
                    for (size_t i = 0; i < skeys[1].size(); ++i) w1.val8[size_t(w1.phf[1].lookup(skeys[1][i]))] = uint8_t(svals[1][i]);
                } else if (sh == 2u) {
                    w1.val16.assign(skeys[2].size(), 0u);
                    for (size_t i = 0; i < skeys[2].size(); ++i) w1.val16[size_t(w1.phf[2].lookup(skeys[2][i]))] = uint16_t(svals[2][i]);
                } else {
                    U32 mx = 1; for (U32 v : svals[3]) mx = std::max(mx, v);
                    w1.val_wide.allocate(skeys[3].size(), bits_for(mx));
                    for (size_t i = 0; i < skeys[3].size(); ++i) w1.val_wide.set(size_t(w1.phf[3].lookup(skeys[3][i])), svals[3][i]);
                }
                std::vector<U64>().swap(skeys[sh]); std::vector<U32>().swap(svals[sh]);
            }
        }
    }

    void pack_group_meta(const std::vector<U64>& gs, const std::vector<U64>& gocc) {
        const size_t ngk = gocc.size();
        if (ngk > std::numeric_limits<U32>::max()) throw std::runtime_error("group_keys count exceeds UINT32_MAX");
        gocc_overflow.clear();
        if (ngk == 0) { group_meta.clear(); gocc_bits = 1; gocc_mask = 1; return; }
        U64 max_gs = gs[ngk];
        U64 max_go = 0;
        for (U64 v : gocc) if (v > max_go) max_go = v;
        U32 gs_bits = bits_for(max_gs);
        U32 need_go_bits = bits_for(max_go);
        if (gs_bits + need_go_bits <= 64u) {
            gocc_bits = need_go_bits;
            gocc_mask = PackedWords64::make_mask(gocc_bits);
            group_meta.allocate(ngk + 1, gs_bits + gocc_bits);
            for (size_t i = 0; i < ngk; ++i) group_meta.set(i, (gs[i] << gocc_bits) | gocc[i]);
            group_meta.set(ngk, gs[ngk] << gocc_bits);
        } else {
            gocc_bits = (gs_bits < 63u) ? (64u - gs_bits) : 1u;
            gocc_mask = PackedWords64::make_mask(gocc_bits);
            group_meta.allocate(ngk + 1, gs_bits + gocc_bits);
            for (size_t i = 0; i < ngk; ++i) {
                if (gocc[i] >= gocc_mask) {
                    gocc_overflow.emplace_back(U32(i), gocc[i]);
                    group_meta.set(i, (gs[i] << gocc_bits) | gocc_mask);
                } else {
                    group_meta.set(i, (gs[i] << gocc_bits) | gocc[i]);
                }
            }
            group_meta.set(ngk, gs[ngk] << gocc_bits);
        }
    }

    void pack_csg_meta(const std::vector<U64>& cs, const std::vector<U64>& cocc) {
        const size_t ncg = cocc.size();
        if (ncg > std::numeric_limits<U32>::max()) throw std::runtime_error("csg count exceeds UINT32_MAX");
        csg_occ_overflow.clear();
        if (ncg == 0) { csg_meta.clear(); csg_occ_bits = 1; csg_occ_mask = 1; return; }
        U64 max_cs = cs[ncg];
        U64 max_co = 0;
        for (U64 v : cocc) if (v > max_co) max_co = v;
        U32 cs_bits = bits_for(max_cs);
        U32 need_co_bits = bits_for(max_co);
        if (cs_bits + need_co_bits <= 64u) {
            csg_occ_bits = need_co_bits;
            csg_occ_mask = PackedWords64::make_mask(csg_occ_bits);
            csg_meta.allocate(ncg + 1, cs_bits + csg_occ_bits);
            for (size_t i = 0; i < ncg; ++i) csg_meta.set(i, (cs[i] << csg_occ_bits) | cocc[i]);
            csg_meta.set(ncg, cs[ncg] << csg_occ_bits);
        } else {
            csg_occ_bits = (cs_bits < 63u) ? (64u - cs_bits) : 1u;
            csg_occ_mask = PackedWords64::make_mask(csg_occ_bits);
            csg_meta.allocate(ncg + 1, cs_bits + csg_occ_bits);
            for (size_t i = 0; i < ncg; ++i) {
                if (cocc[i] >= csg_occ_mask) {
                    csg_occ_overflow.emplace_back(U32(i), cocc[i]);
                    csg_meta.set(i, (cs[i] << csg_occ_bits) | csg_occ_mask);
                } else {
                    csg_meta.set(i, (cs[i] << csg_occ_bits) | cocc[i]);
                }
            }
            csg_meta.set(ncg, cs[ncg] << csg_occ_bits);
        }
    }

public:
    // Public compatibility overload (preserves caller vectors, converts absolute rc_split -> relative U64 offsets)
    void build_layer3(const std::vector<std::array<U32, 2>>& origins,
                      const std::vector<U64>& origins_begin,
                      const std::vector<U64>& origins_rc_split) {
        auto o_copy = origins; auto ob_copy = origins_begin;
        std::vector<U64> orc(origins_rc_split.size()); U32 mxp = 0;
        for (size_t t = 0; t < orc.size(); ++t) {
            orc[t] = origins_rc_split[t] - origins_begin[t];
            std::sort(o_copy.begin() + ptrdiff_t(origins_begin[t]), o_copy.begin() + ptrdiff_t(origins_rc_split[t]));
            std::sort(o_copy.begin() + ptrdiff_t(origins_rc_split[t]), o_copy.begin() + ptrdiff_t(origins_begin[t + 1]));
        }
        for (const auto& o : o_copy) if (o[1] > mxp) mxp = o[1];
        PackedOrigins po; po.allocate(o_copy.size(), bits_for(n_runs > 0 ? n_runs - 1 : 0), bits_for(mxp));
        for (size_t i = 0; i < o_copy.size(); ++i) po.set(i, o_copy[i][0], o_copy[i][1]);
        std::vector<std::array<U32, 2>>().swap(o_copy);
        build_layer3_consume(po, ob_copy, orc);
    }

    // ---- Layer 3: Bucket-Queue Set Cover + Multi-Copy Shield + Bit-Packed anc_tab + Self-Delimiting Stream ----
    void build_layer3_consume(PackedOrigins& origins,
                              std::vector<U64>& origins_begin,
                              std::vector<U64>& origins_rc_off) {
        const U32 T = n_tiles;
        const U32 N = n_runs;
        U32 max_pos = 0;
        for (size_t i = 0; i < origins.size(); ++i) { U32 p = origins[i][1]; if (p > max_pos) max_pos = p; }
        if (max_pos >= (1u << 31)) throw std::runtime_error("pos >= 2^31");
        hap_bits = bits_for(N > 0 ? N - 1 : 0);
        pos_bits = bits_for(max_pos);
        anc_pos_mask = PackedWords64::make_mask(pos_bits + 1u);

        // 1. O(1) Integer Bucket-Queue Proportional-Gain Set Cover (replaces priority_queue!)
        const U32 min_abs_gain = 4u;
        std::vector<U64> hap_mark(N, 0);
        U64 mark_epoch = 0;
        auto mark_single_haps = [&](U32 t) -> U32 {
            U64 b0 = origins_begin[t], b1 = origins_begin[t + 1];
            mark_epoch += 2;
            U64 m1 = mark_epoch, m2 = mark_epoch + 1;
            U32 n_single = 0;
            for (U64 j = b0; j < b1; ++j) {
                U32 h = origins[size_t(j)][0];
                if (hap_mark[h] < m1) { hap_mark[h] = m1; ++n_single; }
                else if (hap_mark[h] == m1) { hap_mark[h] = m2; --n_single; }
            }
            return n_single;
        };

        std::vector<std::vector<U32>> bq(size_t(N) + 1);
        U32 cur_max_g = 0;
        for (U32 t = 0; t < T; ++t) {
            U64 Kt = origins_begin[t + 1] - origins_begin[t];
            if (Kt < min_abs_gain) continue;
            U32 ks = mark_single_haps(t);
            if (ks >= min_abs_gain && U64(ks) * 10ULL >= Kt * 9ULL) {
                bq[ks].push_back(t);
                if (ks > cur_max_g) cur_max_g = ks;
            }
        }

        const U32 half_W = cfg.W_anc / 2;
        std::vector<U32> hap_maxp(N, 0);
        for (size_t i = 0; i < origins.size(); ++i) { auto o = origins[i]; if (o[1] > hap_maxp[o[0]]) hap_maxp[o[0]] = o[1]; }
        struct Bkt { U32 min_p = UINT32_MAX; U32 max_p = 0; };
        std::vector<std::vector<Bkt>> hap_bkt(N);
        for (U32 h = 0; h < N; ++h) hap_bkt[h].resize(hap_maxp[h] / half_W + 2);
        auto is_cov = [&](U32 h, U32 p) -> bool {
            U32 b = p / half_W;
            const auto& v = hap_bkt[h];
            if (v[b].min_p != UINT32_MAX) return true;
            if (b > 0 && v[b - 1].min_p != UINT32_MAX && p - v[b - 1].max_p < half_W) return true;
            if (b + 1 < v.size() && v[b + 1].min_p != UINT32_MAX && v[b + 1].min_p - p < half_W) return true;
            return false;
        };

        std::vector<U32> selected;
        std::vector<uint8_t> is_ril; // 0 = single-copy Phase 1a, 1 = multi-copy RIL Phase 1b (exact Lemma 1'!)
        std::vector<uint8_t> tile_sel(T, 0);
        while (cur_max_g >= min_abs_gain) {
            while (cur_max_g >= min_abs_gain && bq[cur_max_g].empty()) --cur_max_g;
            if (cur_max_g < min_abs_gain) break;
            U32 est = cur_max_g;
            U32 t = bq[est].back();
            bq[est].pop_back();
            U64 b0 = origins_begin[t], b1 = origins_begin[t + 1];
            U32 Ks = mark_single_haps(t);
            U64 m1 = mark_epoch;
            U32 req_gain = std::max<U32>(min_abs_gain, U32(std::ceil(cfg.prop_alpha * double(Ks))));
            if (est < req_gain) continue;
            U32 gain = 0;
            for (U64 j = b0; j < b1; ++j) {
                U32 h = origins[size_t(j)][0];
                if (hap_mark[h] == m1 && !is_cov(h, origins[size_t(j)][1])) ++gain;
            }
            if (gain < req_gain) continue;
            if (gain < est) {
                U32 next_top = est;
                while (next_top > gain && bq[next_top].empty()) --next_top;
                if (next_top > gain) {
                    bq[gain].push_back(t);
                    cur_max_g = next_top;
                    continue;
                }
            }
            selected.push_back(t);
            is_ril.push_back(0u);
            tile_sel[t] = 1u;
            for (U64 j = b0; j < b1; ++j) {
                U32 h = origins[size_t(j)][0], p = origins[size_t(j)][1];
                if (hap_mark[h] != m1) continue;
                auto& bk = hap_bkt[h][p / half_W];
                if (p < bk.min_p) bk.min_p = p;
                if (p > bk.max_p) bk.max_p = p;
            }
        }
        std::vector<std::vector<U32>>().swap(bq);

        // Phase 1b (A2 — RIL Multi-Copy Repeat-Instance Landmarks on the SAME hap_bkt -> Exact Lemma 1' bound!)
        {
            U64 max_total_slots = 0;
            for (U32 h = 0; h < N; ++h) max_total_slots += U64(hap_maxp[h] / half_W) + 1ULL;
            std::vector<U32> hp_buf;
            auto compute_hsep_gain = [&](U32 t) -> U32 {
                U64 tb0 = origins_begin[t], tbs = tb0 + origins_rc_off[t], tb1 = origins_begin[t + 1];
                U64 i0 = tb0, i1 = tbs;
                U32 gain = 0;
                while (i0 < tbs || i1 < tb1) {
                    U32 h = (i1 >= tb1 || (i0 < tbs && origins[size_t(i0)][0] <= origins[size_t(i1)][0]))
                          ? origins[size_t(i0)][0] : origins[size_t(i1)][0];
                    U64 j0 = i0; while (j0 < tbs && origins[size_t(j0)][0] == h) ++j0;
                    U64 j1 = i1; while (j1 < tb1 && origins[size_t(j1)][0] == h) ++j1;
                    if (j1 == i1) {
                        int64_t last = -int64_t(half_W) - 10;
                        for (U64 q = i0; q < j0; ++q) {
                            U32 p = origins[size_t(q)][1];
                            if (int64_t(p) - last >= int64_t(half_W) && !is_cov(h, p)) { ++gain; last = int64_t(p); }
                        }
                    } else if (j0 == i0) {
                        int64_t last = -int64_t(half_W) - 10;
                        for (U64 q = i1; q < j1; ++q) {
                            U32 p = origins[size_t(q)][1];
                            if (int64_t(p) - last >= int64_t(half_W) && !is_cov(h, p)) { ++gain; last = int64_t(p); }
                        }
                    } else {
                        hp_buf.clear();
                        U64 a = i0, b = i1;
                        while (a < j0 && b < j1) {
                            if (origins[size_t(a)][1] <= origins[size_t(b)][1]) hp_buf.push_back(origins[size_t(a++)][1]);
                            else hp_buf.push_back(origins[size_t(b++)][1]);
                        }
                        while (a < j0) hp_buf.push_back(origins[size_t(a++)][1]);
                        while (b < j1) hp_buf.push_back(origins[size_t(b++)][1]);
                        int64_t last = -int64_t(half_W) - 10;
                        for (U32 p : hp_buf) {
                            if (int64_t(p) - last >= int64_t(half_W) && !is_cov(h, p)) { ++gain; last = int64_t(p); }
                        }
                    }
                    i0 = j0; i1 = j1;
                }
                return gain;
            };

            std::priority_queue<std::pair<U32, U32>> pq;
            for (U32 t = 0; t < T; ++t) {
                if (tile_sel[t]) continue;
                U64 Kt = origins_begin[t + 1] - origins_begin[t];
                if (Kt < min_abs_gain || Kt > (1ULL << 30)) continue;
                U32 req = std::max<U32>(min_abs_gain, U32(std::ceil(cfg.prop_alpha * double(Kt))));
                if (U64(req) > max_total_slots) continue; // instantly skips 5-bp HSat3 tiles!
                U32 g = compute_hsep_gain(t);
                if (g >= req) pq.emplace(g, t);
            }
            while (!pq.empty()) {
                auto [est, t] = pq.top();
                pq.pop();
                U64 b0 = origins_begin[t], b1 = origins_begin[t + 1];
                U64 Kt = b1 - b0;
                U32 req = std::max<U32>(min_abs_gain, U32(std::ceil(cfg.prop_alpha * double(Kt))));
                if (est < req) continue;
                U32 g = compute_hsep_gain(t);
                if (g < req) continue;
                if (!pq.empty() && g < pq.top().first) {
                    pq.emplace(g, t);
                    continue;
                }
                selected.push_back(t);
                is_ril.push_back(1u);
                tile_sel[t] = 1u;
                for (U64 j = b0; j < b1; ++j) {
                    U32 h = origins[size_t(j)][0], p = origins[size_t(j)][1];
                    auto& bk = hap_bkt[h][p / half_W];
                    if (p < bk.min_p) bk.min_p = p;
                    if (p > bk.max_p) bk.max_p = p;
                }
            }
        }
        std::vector<std::vector<Bkt>>().swap(hap_bkt);
        std::vector<U32>().swap(hap_maxp);
        std::vector<uint8_t>().swap(tile_sel);

        if (selected.size() >= (1ULL << 31)) throw std::runtime_error("landmark count M >= 2^31");
        M = U32(selected.size());
        anc_bits = bits_for(M > 0 ? M - 1 : 0);

        struct HAnc { U32 pos; U32 len; U32 a; };
        std::vector<std::vector<HAnc>> hap_ancs(N);
        for (U32 a = 0; a < M; ++a) {
            U32 t = selected[a];
            U64 b0 = origins_begin[t], b1 = origins_begin[t + 1];
            U32 tlen = tile_valid_starts(t) + cfg.k_min - 1;
            if (is_ril[a] == 0u) {
                mark_single_haps(t);
                U64 m1 = mark_epoch;
                for (U64 j = b0; j < b1; ++j) {
                    U32 h = origins[size_t(j)][0];
                    if (hap_mark[h] == m1) hap_ancs[h].push_back({origins[size_t(j)][1], tlen, a});
                }
            } else {
                for (U64 j = b0; j < b1; ++j) {
                    hap_ancs[origins[size_t(j)][0]].push_back({origins[size_t(j)][1], tlen, a});
                }
            }
        }
        for (U32 h = 0; h < N; ++h) {
            std::sort(hap_ancs[h].begin(), hap_ancs[h].end(),
                      [](const HAnc& x, const HAnc& y) { return x.pos < y.pos; });
        }

        int n_threads = 1;
#ifdef _OPENMP
        n_threads = (cfg.num_threads == 0) ? std::max(1, omp_get_max_threads()) : std::max(1, int(cfg.num_threads));
#endif

        // 2. Uncapped linear-merge strand-symmetric candidate landmark discovery (captures rDNA, HORs, and multi-copy segdups!)
#ifndef COMPACTILE_MAX_SLICE_BLOCKS
#define COMPACTILE_MAX_SLICE_BLOCKS 6u
#endif
        static constexpr U32 MAX_SLICE_CANDS = COMPACTILE_MAX_SLICE_BLOCKS;
        std::vector<U32> sc_first(2 * size_t(T), UINT32_MAX), sc_extra; // 8 B/tile vs 56 B/tile!
        std::vector<std::vector<U32>> t_sc_extra(static_cast<size_t>(std::max(1, n_threads)));
        const int64_t max_vote_dist = int64_t(cfg.W_anc) * 16LL;
#ifdef _OPENMP
        #pragma omp parallel num_threads(n_threads) if(n_threads > 1 && T >= 1024)
#endif
        {
            int tid_omp = 0;
#ifdef _OPENMP
            tid_omp = omp_get_thread_num();
#endif
            auto& my_ex = t_sc_extra[size_t(tid_omp)];
            std::vector<U32> votes; std::vector<std::pair<U32, U32>> cnt_a;
#ifdef _OPENMP
            #pragma omp for schedule(dynamic, 256)
#endif
            for (U32 t = 0; t < T; ++t) {
                U64 tb0 = origins_begin[t], tbs = tb0 + origins_rc_off[t], tb1 = origins_begin[t + 1];
                for (U32 s = 0; s < 2; ++s) {
                    U64 b0 = (s == 0) ? tb0 : tbs, b1 = (s == 0) ? tbs : tb1;
                    if (b1 - b0 == 0) continue;
                    const size_t si = 2 * size_t(t) + s;
                    if (b1 - b0 == 1) {
                        auto o0 = origins[size_t(b0)]; U32 h = o0[0], p = o0[1];
                        const auto& va = hap_ancs[h];
                        if (!va.empty()) {
                            auto it = std::lower_bound(va.begin(), va.end(), p, [](const HAnc& x, U32 v) { return x.pos < v; });
                            int64_t bd = max_vote_dist + 1; U32 ba = M;
                            if (it != va.end()) { int64_t d = int64_t(it->pos) - int64_t(p); if (d < bd) { bd = d; ba = it->a; } }
                            if (it != va.begin()) { int64_t d = int64_t(p) - int64_t((it - 1)->pos); if (d < bd) { bd = d; ba = (it - 1)->a; } }
                            if (ba < M) sc_first[si] = ba;
                        }
                        continue;
                    }
                    votes.clear();
                    for (U64 j = b0; j < b1; ) {
                        U32 h = origins[size_t(j)][0]; U64 j2 = j + 1;
                        while (j2 < b1 && origins[size_t(j2)][0] == h) ++j2;
                        const auto& va = hap_ancs[h];
                        if (!va.empty()) {
                            if (j2 - j <= 8) {
                                for (U64 q = j; q < j2; ++q) {
                                    U32 p = origins[size_t(q)][1];
                                    auto it = std::lower_bound(va.begin(), va.end(), p, [](const HAnc& x, U32 v) { return x.pos < v; });
                                    if (it != va.end() && it->pos == p) votes.push_back(it->a);
                                    else {
                                        if (it != va.begin() && int64_t(p) - int64_t((it - 1)->pos) <= max_vote_dist) votes.push_back((it - 1)->a);
                                        if (it != va.end() && int64_t(it->pos) - int64_t(p) <= max_vote_dist) votes.push_back(it->a);
                                    }
                                }
                            } else {
                                size_t ai = 0, m_a = va.size();
                                for (U64 q = j; q < j2; ++q) {
                                    U32 p = origins[size_t(q)][1];
                                    while (ai < m_a && va[ai].pos < p) ++ai;
                                    if (ai < m_a && va[ai].pos == p) votes.push_back(va[ai].a);
                                    else {
                                        if (ai > 0 && int64_t(p) - int64_t(va[ai - 1].pos) <= max_vote_dist) votes.push_back(va[ai - 1].a);
                                        if (ai < m_a && int64_t(va[ai].pos) - int64_t(p) <= max_vote_dist) votes.push_back(va[ai].a);
                                    }
                                }
                            }
                        }
                        j = j2;
                    }
                    if (votes.empty()) continue;
                    std::sort(votes.begin(), votes.end()); cnt_a.clear();
                    for (size_t i = 0; i < votes.size(); ) {
                        size_t j = i + 1; while (j < votes.size() && votes[j] == votes[i]) ++j;
                        if (j - i >= 2) cnt_a.emplace_back(U32(j - i), votes[i]);
                        i = j;
                    }
                    std::sort(cnt_a.begin(), cnt_a.end(), [](const auto& x, const auto& y) {
                        return (x.first != y.first) ? (x.first > y.first) : (x.second < y.second);
                    });
                    U32 nc = U32(std::min<size_t>(cnt_a.size(), MAX_SLICE_CANDS));
                    if (nc == 1u) sc_first[si] = cnt_a[0].second;
                    else if (nc >= 2u) {
                        my_ex.push_back(t); my_ex.push_back((s << 16) | nc);
                        for (U32 k = 0; k < nc; ++k) my_ex.push_back(cnt_a[k].second);
                    }
                }
            }
        }
        for (auto& ex : t_sc_extra) {
            for (size_t p = 0; p < ex.size(); ) {
                U32 t = ex[p], hdr = ex[p + 1], s = hdr >> 16, nc = hdr & 0xFFFFu;
                size_t off = sc_extra.size();
                if (off >= (1ULL << 31)) throw std::overflow_error("sc_extra overflow");
                sc_first[2 * size_t(t) + s] = 0x80000000u | U32(off);
                sc_extra.push_back(nc);
                for (U32 k = 0; k < nc; ++k) sc_extra.push_back(ex[p + 2 + k]);
                p += 2 + nc;
            }
            std::vector<U32>().swap(ex);
        }
        std::vector<std::vector<U32>>().swap(t_sc_extra);
        auto get_sc = [&](size_t si, U32 out_a[MAX_SLICE_CANDS]) -> U32 {
            U32 v = sc_first[si];
            if (v == UINT32_MAX) return 0u;
            if ((v & 0x80000000u) == 0u) { out_a[0] = v; return 1u; }
            size_t off = size_t(v & 0x7FFFFFFFu); U32 nc = sc_extra[off];
            for (U32 k = 0; k < nc; ++k) out_a[k] = sc_extra[off + 1 + k];
            return nc;
        };
        std::vector<std::vector<U32>> bin_tiles(M);
        for (U32 t = 0; t < T; ++t) {
            for (U32 s = 0; s < 2; ++s) {
                U64 tb0 = origins_begin[t], tbs = tb0 + origins_rc_off[t], tb1 = origins_begin[t + 1];
                if (((s == 0) ? (tbs - tb0) : (tb1 - tbs)) < 2) continue;
                U32 sc_a[MAX_SLICE_CANDS], nc = get_sc(2 * size_t(t) + s, sc_a);
                for (U32 k = 0; k < nc; ++k) bin_tiles[size_t(sc_a[k])].push_back(t);
            }
        }

        // 3. Disjoint-slice projected MAF tree (size_t offsets + fr.pool/2 reserve) + OpenMP parallel landmarks + packed anc_tab
        struct MafFrame {
            U32 lo, hi;
            std::vector<U32> pool;
            std::vector<size_t> t_off;
        };
        auto run_maf_disjoint = [](std::vector<U32>& perm, std::vector<U64>& split_stamp, U64& cur_split,
                                   U32 root_lo, U32 root_hi, std::vector<U32>&& init_pool, std::vector<size_t>&& init_off) {
            if (root_hi - root_lo <= 2 || init_off.size() <= 1) return;
            std::vector<MafFrame> stk;
            stk.push_back({root_lo, root_hi, std::move(init_pool), std::move(init_off)});
            while (!stk.empty()) {
                MafFrame fr = std::move(stk.back());
                stk.pop_back();
                const U32 lo = fr.lo, hi = fr.hi, m = hi - lo;
                const size_t nt = (fr.t_off.size() > 0) ? (fr.t_off.size() - 1) : 0;
                if (m <= 2 || nt == 0) continue;

                size_t best_i = SIZE_MAX;
                U32 best_maf = 0;
                for (size_t i = 0; i < nt; ++i) {
                    U32 cnt = U32(fr.t_off[i + 1] - fr.t_off[i]);
                    U32 maf = std::min(cnt, m - cnt);
                    if (maf > best_maf) { best_maf = maf; best_i = i; }
                }
                if (best_i == SIZE_MAX || best_maf == 0) continue;

                ++cur_split;
                for (size_t p = fr.t_off[best_i]; p < fr.t_off[best_i + 1]; ++p) {
                    split_stamp[fr.pool[p]] = cur_split;
                }
                auto mid_it = std::stable_partition(perm.begin() + lo, perm.begin() + hi,
                                                    [&](U32 idx) { return split_stamp[idx] != cur_split; });
                U32 mid = U32(mid_it - perm.begin());
                if (mid == lo || mid == hi) continue;

                const U32 ml = mid - lo, mr = hi - mid;
                std::vector<U32> lp, rp;
                std::vector<size_t> loff, roff;
                if (ml > 2) { lp.reserve(fr.pool.size() / 2 + 16); loff.reserve(nt + 1); loff.push_back(0); }
                if (mr > 2) { rp.reserve(fr.pool.size() / 2 + 16); roff.reserve(nt + 1); roff.push_back(0); }

                for (size_t i = 0; i < nt; ++i) {
                    if (i == best_i) continue;
                    const size_t pb = fr.t_off[i], pe = fr.t_off[i + 1];
                    const size_t l_mark = lp.size(), r_mark = rp.size();
                    for (size_t p = pb; p < pe; ++p) {
                        U32 s = fr.pool[p];
                        if (split_stamp[s] != cur_split) {
                            if (ml > 2) lp.push_back(s);
                        } else {
                            if (mr > 2) rp.push_back(s);
                        }
                    }
                    if (ml > 2) {
                        U32 cl = U32(lp.size() - l_mark);
                        if (cl > 0 && cl < ml) loff.push_back(lp.size());
                        else lp.resize(l_mark);
                    }
                    if (mr > 2) {
                        U32 cr = U32(rp.size() - r_mark);
                        if (cr > 0 && cr < mr) roff.push_back(rp.size());
                        else rp.resize(r_mark);
                    }
                }
                std::vector<U32>().swap(fr.pool);
                std::vector<size_t>().swap(fr.t_off);
                if (mr > 2 && roff.size() > 1) { rp.shrink_to_fit(); stk.push_back({mid, hi, std::move(rp), std::move(roff)}); }
                if (ml > 2 && loff.size() > 1) { stk.push_back({lo, mid, std::move(lp), std::move(loff)}); }
            }
        };

        std::vector<U32> global_rank;
        if ((cfg.order_mode == OrderMode::GLOBAL_RECURSIVE || cfg.order_mode == OrderMode::OGAP_GLOBAL) && N > 0) {
            std::vector<U32> order(N);
            for (U32 h = 0; h < N; ++h) order[h] = h;
            std::vector<U64> maf_stamp(N, 0), split_stamp(N, 0);
            U64 cur_stamp = 0, cur_split = 0;
            std::vector<U32> init_pool;
            std::vector<size_t> init_off;
            init_off.push_back(0);
            for (U32 t = 0; t < T; ++t) {
                U64 tb0 = origins_begin[t], tb1 = origins_begin[t + 1];
                if (tb1 - tb0 < 2) continue;
                ++cur_stamp;
                size_t mark = init_pool.size();
                for (U64 j = tb0; j < tb1; ++j) {
                    U32 h = origins[size_t(j)][0];
                    if (maf_stamp[h] != cur_stamp) { maf_stamp[h] = cur_stamp; init_pool.push_back(h); }
                }
                U32 cnt = U32(init_pool.size() - mark);
                if (cnt > 0 && cnt < N) init_off.push_back(init_pool.size());
                else init_pool.resize(mark);
            }
            run_maf_disjoint(order, split_stamp, cur_split, 0, N, std::move(init_pool), std::move(init_off));
            global_rank.assign(N, 0);
            for (U32 r = 0; r < N; ++r) global_rank[order[r]] = r;
        }

        const bool use_ogap = (cfg.order_mode == OrderMode::LOCAL_TREE ||
                               cfg.order_mode == OrderMode::OGAP_ONLY ||
                               cfg.order_mode == OrderMode::OGAP_GLOBAL);

        struct AncEnt { U32 h, pos, rc; int64_t ogap; };
        std::vector<std::vector<AncEnt>> anc_ents(M);

#ifdef _OPENMP
        #pragma omp parallel num_threads(n_threads) if(n_threads > 1 && M > 1)
#endif
        {
            std::vector<U64> t_hmark(N, 0), t_mstamp(N, 0), t_sstamp;
            std::vector<U32> t_hslot(N, UINT32_MAX);
            U64 t_mepoch = 0, t_cstamp = 0, t_csplit = 0;

#ifdef _OPENMP
            #pragma omp for schedule(dynamic, 1)
#endif
            for (U32 a = 0; a < M; ++a) {
                U32 t = selected[a];
                U64 b0 = origins_begin[t], bs = b0 + origins_rc_off[t], b1 = origins_begin[t + 1];
                const bool ril = (is_ril[a] != 0u);
                U32 K = 0;
                U64 m1 = 0;
                if (!ril) {
                    t_mepoch += 2;
                    m1 = t_mepoch;
                    U64 m2 = t_mepoch + 1;
                    for (U64 j = b0; j < b1; ++j) {
                        U32 h = origins[size_t(j)][0];
                        if (t_hmark[h] < m1) { t_hmark[h] = m1; ++K; }
                        else if (t_hmark[h] == m1) { t_hmark[h] = m2; --K; }
                    }
                } else {
                    K = U32(b1 - b0);
                }
                std::vector<AncEnt> ents;
                ents.reserve(K);
                for (U64 j = b0; j < b1; ++j) {
                    U32 h = origins[size_t(j)][0], p = origins[size_t(j)][1];
                    if (!ril && t_hmark[h] != m1) continue;
                    U32 is_rc = (j >= bs) ? 1u : 0u;
                    int64_t ogap = (1LL << 60);
                    if (use_ogap) {
                        const auto& va = hap_ancs[h];
                        auto it = std::lower_bound(va.begin(), va.end(), p,
                                                   [](const HAnc& x, U32 val) { return x.pos < val; });
                        if (it != va.end() && it->pos == p) {
                            if (is_rc == 0) {
                                if (it + 1 != va.end()) ogap = int64_t((it + 1)->pos) - int64_t(p + it->len);
                            } else {
                                if (it != va.begin()) ogap = int64_t(p) - int64_t((it - 1)->pos + (it - 1)->len);
                            }
                        }
                    }
                    ents.push_back({h, p, is_rc, ogap});
                }
                K = U32(ents.size());

                if (cfg.order_mode == OrderMode::LOCAL_TREE) {
                    std::sort(ents.begin(), ents.end(), [](const AncEnt& x, const AncEnt& y) {
                        if (x.rc != y.rc) return x.rc < y.rc;
                        if (x.ogap != y.ogap) return x.ogap < y.ogap;
                        if (x.h != y.h) return x.h < y.h;
                        return x.pos < y.pos;
                    });
                    auto& bt = bin_tiles[a];
                    std::sort(bt.begin(), bt.end());
                    bt.erase(std::unique(bt.begin(), bt.end()), bt.end());

                    std::vector<U32> perm(K);
                    for (U32 i = 0; i < K; ++i) perm[i] = i;

                    std::vector<std::pair<U32, U32>> groups;
                    std::vector<U32> slot_grp(K, UINT32_MAX);
                    for (U32 g0 = 0; g0 < K; ) {
                        U32 g1 = g0 + 1;
                        while (g1 < K && ents[g1].rc == ents[g0].rc && ents[g1].ogap == ents[g0].ogap) ++g1;
                        if (g1 - g0 > 2) {
                            U32 gid = U32(groups.size());
                            groups.emplace_back(g0, g1);
                            for (U32 i = g0; i < g1; ++i) slot_grp[i] = gid;
                        }
                        g0 = g1;
                    }

                    if (!groups.empty() && !bt.empty()) {
                        const size_t G = groups.size();
                        std::vector<std::vector<U32>> g_pool(G);
                        std::vector<std::vector<size_t>> g_off(G);
                        for (size_t gi = 0; gi < G; ++gi) g_off[gi].push_back(0);
                        std::vector<U32> touched_g;

                        if (!ril) {
                            for (U32 i = 0; i < K; ++i) t_hslot[ents[i].h] = i;
                            for (U32 bt_id : bt) {
                                if (bt_id == t) continue;
                                U64 tb0 = origins_begin[bt_id], tb1 = origins_begin[bt_id + 1];
                                ++t_cstamp;
                                touched_g.clear();
                                for (U64 j = tb0; j < tb1; ++j) {
                                    U32 h = origins[size_t(j)][0];
                                    U32 sl = t_hslot[h];
                                    if (sl != UINT32_MAX && t_mstamp[h] != t_cstamp) {
                                        t_mstamp[h] = t_cstamp;
                                        U32 gi = slot_grp[sl];
                                        if (gi != UINT32_MAX) {
                                            if (g_pool[gi].size() == g_off[gi].back()) touched_g.push_back(gi);
                                            g_pool[gi].push_back(sl);
                                        }
                                    }
                                }
                                for (U32 gi : touched_g) {
                                    U32 m_g = groups[gi].second - groups[gi].first;
                                    U32 cnt = U32(g_pool[gi].size() - g_off[gi].back());
                                    if (cnt > 0 && cnt < m_g) g_off[gi].push_back(g_pool[gi].size());
                                    else g_pool[gi].resize(g_off[gi].back());
                                }
                            }
                            for (U32 i = 0; i < K; ++i) t_hslot[ents[i].h] = UINT32_MAX;
                        } else {
                            // Copy-instance local MAF tree for multi-copy RIL landmarks!
                            struct InstSlot { U32 h, pos, sl; };
                            std::vector<InstSlot> islots(K);
                            for (U32 i = 0; i < K; ++i) islots[i] = {ents[i].h, ents[i].pos, i};
                            std::sort(islots.begin(), islots.end(), [](const InstSlot& x, const InstSlot& y) {
                                if (x.h != y.h) return x.h < y.h;
                                return x.pos < y.pos;
                            });
                            std::vector<std::pair<U32, U32>> hrange(N, {0u, 0u});
                            for (U32 i = 0; i < K; ) {
                                U32 j = i + 1;
                                while (j < K && islots[j].h == islots[i].h) ++j;
                                hrange[islots[i].h] = {i, j};
                                i = j;
                            }
                            if (t_mstamp.size() < K) t_mstamp.assign(K, 0);
                            const int64_t max_inst_d = int64_t(cfg.W_anc) * 2LL;
                            for (U32 bt_id : bt) {
                                if (bt_id == t) continue;
                                U64 tb0 = origins_begin[bt_id], tb1 = origins_begin[bt_id + 1];
                                ++t_cstamp;
                                touched_g.clear();
                                for (U64 j = tb0; j < tb1; ) {
                                    U32 h = origins[size_t(j)][0];
                                    U64 j2 = j + 1;
                                    while (j2 < tb1 && origins[size_t(j2)][0] == h) ++j2;
                                    auto [r0, r1] = hrange[h];
                                    if (r0 < r1) {
                                        U32 ai = r0;
                                        for (U64 q = j; q < j2; ++q) {
                                            U32 p = origins[size_t(q)][1];
                                            while (ai + 1 < r1 && islots[ai + 1].pos <= p) ++ai;
                                            U32 best_ai = ai;
                                            int64_t d0 = std::abs(int64_t(p) - int64_t(islots[ai].pos));
                                            if (ai + 1 < r1) {
                                                int64_t d1 = std::abs(int64_t(islots[ai + 1].pos) - int64_t(p));
                                                if (d1 < d0) { d0 = d1; best_ai = ai + 1; }
                                            }
                                            if (d0 <= max_inst_d) {
                                                U32 sl = islots[best_ai].sl;
                                                if (t_mstamp[sl] != t_cstamp) {
                                                    t_mstamp[sl] = t_cstamp;
                                                    U32 gi = slot_grp[sl];
                                                    if (gi != UINT32_MAX) {
                                                        if (g_pool[gi].size() == g_off[gi].back()) touched_g.push_back(gi);
                                                        g_pool[gi].push_back(sl);
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    j = j2;
                                }
                                for (U32 gi : touched_g) {
                                    U32 m_g = groups[gi].second - groups[gi].first;
                                    U32 cnt = U32(g_pool[gi].size() - g_off[gi].back());
                                    if (cnt > 0 && cnt < m_g) g_off[gi].push_back(g_pool[gi].size());
                                    else g_pool[gi].resize(g_off[gi].back());
                                }
                            }
                            if (t_mstamp.size() < N) t_mstamp.assign(N, 0);
                        }

                        if (t_sstamp.size() < K) t_sstamp.assign(K, 0);
                        for (size_t gi = 0; gi < G; ++gi) {
                            if (g_off[gi].size() > 1) {
                                run_maf_disjoint(perm, t_sstamp, t_csplit,
                                                 groups[gi].first, groups[gi].second,
                                                 std::move(g_pool[gi]), std::move(g_off[gi]));
                            }
                        }
                    }

                    std::vector<AncEnt> reord(K);
                    for (U32 i = 0; i < K; ++i) reord[i] = ents[perm[i]];
                    ents.swap(reord);
                } else if (cfg.order_mode == OrderMode::OGAP_ONLY) {
                    std::sort(ents.begin(), ents.end(), [](const AncEnt& x, const AncEnt& y) {
                        if (x.rc != y.rc) return x.rc < y.rc;
                        if (x.ogap != y.ogap) return x.ogap < y.ogap;
                        if (x.h != y.h) return x.h < y.h;
                        return x.pos < y.pos;
                    });
                } else if (cfg.order_mode == OrderMode::OGAP_GLOBAL) {
                    std::sort(ents.begin(), ents.end(), [&](const AncEnt& x, const AncEnt& y) {
                        if (x.rc != y.rc) return x.rc < y.rc;
                        if (x.ogap != y.ogap) return x.ogap < y.ogap;
                        if (global_rank[x.h] != global_rank[y.h]) return global_rank[x.h] < global_rank[y.h];
                        if (x.h != y.h) return x.h < y.h;
                        return x.pos < y.pos;
                    });
                } else if (cfg.order_mode == OrderMode::GLOBAL_RECURSIVE) {
                    std::sort(ents.begin(), ents.end(), [&](const AncEnt& x, const AncEnt& y) {
                        if (x.rc != y.rc) return x.rc < y.rc;
                        if (global_rank[x.h] != global_rank[y.h]) return global_rank[x.h] < global_rank[y.h];
                        if (x.h != y.h) return x.h < y.h;
                        return x.pos < y.pos;
                    });
                } else {
                    std::sort(ents.begin(), ents.end(), [](const AncEnt& x, const AncEnt& y) {
                        if (x.rc != y.rc) return x.rc < y.rc;
                        if (x.h != y.h) return x.h < y.h;
                        return x.pos < y.pos;
                    });
                }
                anc_ents[a] = std::move(ents);
                std::vector<U32>().swap(bin_tiles[a]);
            }
        }

        // Pack bit-tight anc_tab directly + parallel flat_rank_map sorted by (h, pos) for multi-copy RIL matching!
        anc_starts.assign(size_t(M) + 1, 0);
        U64 tot_anc_ent = 0;
        for (U32 a = 0; a < M; ++a) {
            anc_starts[a] = tot_anc_ent;
            tot_anc_ent += anc_ents[a].size();
        }
        anc_starts[M] = tot_anc_ent;
        const U32 at_width = hap_bits + pos_bits + 1u;
        anc_tab.allocate(static_cast<size_t>(tot_anc_ent), at_width);
        struct RMEnt { U32 h, pos, r; };
        std::vector<RMEnt> flat_rank_map(static_cast<size_t>(tot_anc_ent));
        for (U32 a = 0; a < M; ++a) {
            const auto& ents = anc_ents[a];
            const size_t base = size_t(anc_starts[a]);
            const U32 K = U32(ents.size());
            for (U32 i = 0; i < K; ++i) {
                U64 prc = (U64(ents[i].pos) << 1) | U64(ents[i].rc);
                anc_tab.set(base + i, (U64(ents[i].h) << (pos_bits + 1u)) | prc);
                flat_rank_map[base + i] = {ents[i].h, ents[i].pos, i};
            }
            std::vector<AncEnt>().swap(anc_ents[a]);
        }
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_threads > 1 && M > 1)
#endif
        for (U32 a = 0; a < M; ++a) {
            const size_t base = size_t(anc_starts[a]);
            const size_t end = size_t(anc_starts[a + 1]);
            std::sort(flat_rank_map.begin() + ptrdiff_t(base), flat_rank_map.begin() + ptrdiff_t(end),
                      [](const RMEnt& x, const RMEnt& y) {
                          if (x.h != y.h) return x.h < y.h;
                          return x.pos < y.pos;
                      });
        }
        std::vector<std::vector<AncEnt>>().swap(anc_ents);
        std::vector<std::vector<HAnc>>().swap(hap_ancs);
        std::vector<std::vector<U32>>().swap(bin_tiles);
        std::vector<uint8_t>().swap(is_ril);

        // 3.5 (LOT): Locus-Ordered Tiles permutation by (primary_a, primary_pos, old_tid)!
        std::vector<U32> lot_perm(T);
        {
            struct LotKey { U32 pa, ppos, ot; };
            std::vector<LotKey> lkeys(T);
            for (U32 ot = 0; ot < T; ++ot) {
                U64 tb0 = origins_begin[ot], tbs = tb0 + origins_rc_off[ot], tb1 = origins_begin[ot + 1];
                U64 c0 = tbs - tb0, c1 = tb1 - tbs;
                U32 sc0_a[MAX_SLICE_CANDS], sc1_a[MAX_SLICE_CANDS];
                U32 sc0_n = get_sc(2 * size_t(ot), sc0_a), sc1_n = get_sc(2 * size_t(ot) + 1, sc1_a);
                U32 pa = M, ppos = 0;
                if (sc0_n > 0 && (sc1_n == 0 || c0 >= c1)) { pa = sc0_a[0]; ppos = origins[size_t(tb0)][1]; }
                else if (sc1_n > 0) { pa = sc1_a[0]; ppos = origins[size_t(tbs)][1]; }
                else if (tb0 < tb1) ppos = origins[size_t(tb0)][1];
                lkeys[ot] = {pa, ppos, ot};
            }
            std::sort(lkeys.begin(), lkeys.end(), [](const LotKey& x, const LotKey& y) {
                if (x.pa != y.pa) return x.pa < y.pa;
                if (x.ppos != y.ppos) return x.ppos < y.ppos;
                return x.ot < y.ot;
            });
            anc_tile_start.assign(size_t(M) + 1, 0u);
            U32 cur_a = 0;
            for (U32 nt_i = 0; nt_i < T; ++nt_i) {
                lot_perm[nt_i] = lkeys[nt_i].ot;
                U32 pa = lkeys[nt_i].pa;
                while (cur_a < pa) anc_tile_start[++cur_a] = nt_i;
            }
            while (cur_a < M) anc_tile_start[++cur_a] = T;
            build_lot_bkt();
        }

        // 4. Occurrence-balanced chunked parallel tile-level encoding (zero-copy pre-sorted origins, self-delimiting!)
        std::vector<U64> tmp_bit_off(size_t(T) + 1, 0);
        const U32 n_chunks = (n_threads <= 1 || T < 1024) ? 1u : std::min<U32>(T, U32(n_threads) * 4u);
        std::vector<CladeBitWriter> chunk_bw(n_chunks);
        std::vector<U32> chunk_beg(size_t(n_chunks) + 1, T);
        chunk_beg[0] = 0;
        const U64 tot_occs = origins_begin[T];
        if (n_chunks > 1 && tot_occs > 0) {
            U32 cur_c = 1;
            U64 run_occ = 0;
            for (U32 t = 0; t < T && cur_c < n_chunks; ++t) {
                U32 ot = lot_perm[t];
                run_occ += (origins_begin[ot + 1] - origins_begin[ot]);
                while (cur_c < n_chunks && run_occ * U64(n_chunks) >= tot_occs * U64(cur_c)) {
                    chunk_beg[cur_c++] = t + 1;
                }
            }
            chunk_beg[n_chunks] = T;
        } else {
            for (U32 c = 0; c <= n_chunks; ++c) chunk_beg[c] = U32((U64(c) * U64(T)) / U64(n_chunks));
        }

#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_chunks > 1)
#endif
        for (U32 ci_chunk = 0; ci_chunk < n_chunks; ++ci_chunk) {
            CladeBitWriter& cbw = chunk_bw[ci_chunk];
            std::vector<std::pair<U32, int64_t>> coded;
            std::vector<uint8_t> used;
            std::vector<U32> marked, best_marked;
            std::vector<int64_t> offs;
            struct RunR { U32 r_gap, len; int64_t dev; };
            std::vector<RunR> runs;
            CladeBitWriter trial_w, best_w, mode2_w, mode2_trial;
            CladeBitWriter chosen_blocks[MAX_SLICE_CANDS];
            std::vector<U32> gaps_buf;
            struct M2Op { uint8_t kind; U32 a; int64_t b; }; // 0: run(a), 1: skip(a=q-2), 2: jump(a=q, b=rem)
            std::vector<M2Op> m2_ops;
            std::vector<std::pair<U32, int64_t>> best_match_q;
            std::vector<std::array<U32, 2>> slice_buf;

            const U64 pmask = anc_pos_mask;
            const U32 raw_ent_bits = hap_bits + pos_bits;

            auto gamma_len = [](U64 x) -> size_t {
                return 2 * size_t(bits_for(x + 1ULL)) - 1;
            };

            auto encode_mode2_into = [&](CladeBitWriter& cw, const std::array<U32, 2>* origs, size_t cnt) -> bool {
                if (cnt < 3) return false;
                cw.clear();
                gaps_buf.clear();
                U32 n_haps = 0;
                for (size_t i = 0; i < cnt; ) {
                    size_t j = i + 1;
                    while (j < cnt && origs[j][0] == origs[i][0]) ++j;
                    ++n_haps;
                    for (size_t q = i + 1; q < j; ++q) {
                        U32 d = origs[q][1] - origs[q - 1][1];
                        if (d > 0) gaps_buf.push_back(d);
                    }
                    i = j;
                }
                U32 P0 = 0;
                if (gaps_buf.size() >= 2) {
                    std::sort(gaps_buf.begin(), gaps_buf.end());
                    U32 g1 = 0, c1 = 0, g2 = 0, c2 = 0;
                    for (size_t i = 0; i < gaps_buf.size(); ) {
                        size_t j = i + 1;
                        while (j < gaps_buf.size() && gaps_buf[j] == gaps_buf[i]) ++j;
                        U32 c = U32(j - i), g = gaps_buf[i];
                        if (c > c1) { g2 = g1; c2 = c1; g1 = g; c1 = c; }
                        else if (c > c2) { g2 = g; c2 = c; }
                        i = j;
                    }
                    U32 g_gcd = (g2 > 0) ? std::gcd(g1, g2) : g1;
                    bool use_gcd = (g_gcd >= 5u && g_gcd != g1 && (g1 / g_gcd) <= 4u && (g2 / g_gcd) <= 4u);
                    U32 cands[2] = {g1, use_gcd ? g_gcd : 0u};
                    size_t best_hit = 0;
                    for (int ci = 0; ci < 2; ++ci) {
                        U32 cand = cands[ci];
                        if (cand < 2u || cand > 65536u) continue;
                        const int64_t tol = (cand >= 12u) ? 2 : 0;
                        size_t hits = 0;
                        for (U32 d : gaps_buf) {
                            U32 q = (d + cand / 2u) / cand;
                            int64_t r = int64_t(d) - int64_t(q) * int64_t(cand);
                            if (q >= 1u && std::abs(r) <= tol) ++hits;
                        }
                        if (hits * 100 >= gaps_buf.size() * 35 && hits > best_hit) {
                            best_hit = hits;
                            P0 = cand;
                        }
                    }
                }
                if (P0 == 0 && gaps_buf.empty()) return false; // single-copy per hap: Mode 1/0 wins
                U32 rb = 0;
                if (P0 == 0) {
                    U64 sum_d = 0;
                    for (U32 d : gaps_buf) sum_d += d;
                    double avg_d = std::max(1.0, double(sum_d) / double(gaps_buf.size()));
                    rb = std::min<U32>(31u, U32(std::max(0.0, std::floor(std::log2(avg_d)))));
                }
                cw.put_bits(0, 1);
                cw.put_bits(1, 1); // 01 = Mode 2
                cw.put_gamma(P0);
                cw.put_gamma(n_haps - 1u);
                if (P0 == 0) cw.put_bits(rb, 5);
                const U64 rb_mask = (rb == 0) ? 0ULL : ((U64(1) << rb) - 1ULL);
                U32 prev_h = 0;
                for (size_t i = 0; i < cnt; ) {
                    size_t j = i + 1;
                    while (j < cnt && origs[j][0] == origs[i][0]) ++j;
                    U32 h = origs[i][0];
                    cw.put_gamma(h - prev_h);
                    prev_h = h + 1u;
                    cw.put_bits(origs[i][1], pos_bits);
                    if (P0 > 0) {
                        m2_ops.clear();
                        U32 p = origs[i][1];
                        for (size_t q = i + 1; q < j; ) {
                            U32 d = origs[q][1] - p;
                            if (d == P0) {
                                U32 rlen = 0;
                                while (q < j && origs[q][1] - p == P0) { p = origs[q][1]; ++q; ++rlen; }
                                m2_ops.push_back({0u, rlen - 1u, 0});
                            } else if ((d % P0) == 0 && d / P0 >= 2u) {
                                m2_ops.push_back({1u, d / P0 - 2u, 0});
                                p = origs[q][1];
                                ++q;
                            } else {
                                U32 quot = (d + P0 / 2u) / P0;
                                int64_t rem = int64_t(d) - int64_t(quot) * int64_t(P0);
                                m2_ops.push_back({2u, quot, rem});
                                p = origs[q][1];
                                ++q;
                            }
                        }
                        cw.put_gamma(m2_ops.size());
                        for (const auto& op : m2_ops) {
                            if (op.kind == 0u) {
                                cw.put_bits(0, 1);
                                cw.put_gamma(op.a);
                            } else if (op.kind == 1u) {
                                cw.put_bits(1, 1);
                                cw.put_bits(0, 1);
                                cw.put_gamma(op.a);
                            } else {
                                cw.put_bits(1, 1);
                                cw.put_bits(1, 1);
                                cw.put_gamma(op.a);
                                cw.put_svar(op.b);
                            }
                        }
                    } else {
                        cw.put_gamma(j - i - 1);
                        U32 p = origs[i][1];
                        for (size_t q = i + 1; q < j; ++q) {
                            U64 d = U64(origs[q][1] - p) - 1ULL;
                            p = origs[q][1];
                            cw.put_gamma(d >> rb);
                            if (rb > 0) cw.put_bits(d & rb_mask, rb);
                        }
                    }
                    i = j;
                }
                return true;
            };

            auto encode_block_into = [&](CladeBitWriter& cw, U32 a, U32 s,
                                         const std::array<U32, 2>* origs, size_t cnt,
                                         const std::vector<uint8_t>& u_arr, std::vector<U32>& out_marked,
                                         bool is_first_block, U32 imp_a) -> bool {
                cw.clear();
                out_marked.clear();
                const auto* rm_beg = flat_rank_map.data() + size_t(anc_starts[a]);
                const auto* rm_end = flat_rank_map.data() + size_t(anc_starts[a + 1]);
                const size_t a_base = size_t(anc_starts[a]);
                coded.clear();
                const auto* rm_it = rm_beg;
                const bool use_bsearch = (cnt * 8 < size_t(rm_end - rm_beg));
                for (size_t i = 0; i < cnt; ) {
                    size_t j = i + 1;
                    while (j < cnt && origs[j][0] == origs[i][0]) ++j;
                    U32 h = origs[i][0];
                    if (use_bsearch) {
                        rm_it = std::lower_bound(rm_it, rm_end, h,
                                                 [](const RMEnt& x, U32 val) { return x.h < val; });
                    } else {
                        while (rm_it < rm_end && rm_it->h < h) ++rm_it;
                    }
                    if (rm_it < rm_end && rm_it->h == h) {
                        const auto* rm_e = rm_it + 1;
                        while (rm_e < rm_end && rm_e->h == h) ++rm_e;
                        const size_t m_a = size_t(rm_e - rm_it);
                        if (m_a == 1) {
                            U32 r = rm_it->r;
                            U32 prc = U32(anc_tab.at(a_base + r) & pmask);
                            int64_t apos = int64_t(prc >> 1);
                            size_t q_best = SIZE_MAX;
                            int64_t best_dist = std::numeric_limits<int64_t>::max();
                            for (size_t q = i; q < j; ++q) {
                                if (u_arr[q]) continue;
                                int64_t dist = std::abs(int64_t(origs[q][1]) - apos);
                                if (dist < best_dist) { best_dist = dist; q_best = q; }
                            }
                            if (q_best != SIZE_MAX) {
                                int64_t sgn = ((prc & 1u) == s) ? 1LL : -1LL;
                                coded.push_back({r, sgn * (int64_t(origs[q_best][1]) - apos)});
                                out_marked.push_back(U32(q_best));
                            }
                        } else {
                            // 1-to-1 nearest-instance matching for multi-copy RIL landmarks (O(m_a + m_t)!)
                            best_match_q.assign(m_a, {UINT32_MAX, std::numeric_limits<int64_t>::max()});
                            size_t ai = 0;
                            for (size_t q = i; q < j; ++q) {
                                if (u_arr[q]) continue;
                                U32 p = origs[q][1];
                                while (ai + 1 < m_a && rm_it[ai + 1].pos <= p) ++ai;
                                size_t best_ai = ai;
                                int64_t d0 = std::abs(int64_t(p) - int64_t(rm_it[ai].pos));
                                if (ai + 1 < m_a) {
                                    int64_t d1 = std::abs(int64_t(rm_it[ai + 1].pos) - int64_t(p));
                                    if (d1 < d0) { d0 = d1; best_ai = ai + 1; }
                                }
                                if (d0 < best_match_q[best_ai].second) {
                                    best_match_q[best_ai] = {U32(q), d0};
                                }
                            }
                            for (size_t k = 0; k < m_a; ++k) {
                                U32 qb = best_match_q[k].first;
                                if (qb == UINT32_MAX) continue;
                                U32 r = rm_it[k].r;
                                U32 prc = U32(anc_tab.at(a_base + r) & pmask);
                                int64_t apos = int64_t(prc >> 1);
                                int64_t sgn = ((prc & 1u) == s) ? 1LL : -1LL;
                                coded.push_back({r, sgn * (int64_t(origs[qb][1]) - apos)});
                                out_marked.push_back(qb);
                            }
                        }
                        rm_it = rm_e;
                    }
                    i = j;
                }
                if (coded.empty()) return false;
                std::sort(coded.begin(), coded.end());
                offs.resize(coded.size());
                for (size_t i = 0; i < coded.size(); ++i) offs[i] = coded[i].second;
                std::sort(offs.begin(), offs.end());
                int64_t base_off = offs[0];
                U32 best_c = 0;
                for (size_t i = 0; i < offs.size(); ) {
                    size_t j = i + 1;
                    while (j < offs.size() && offs[j] == offs[i]) ++j;
                    U32 c = U32(j - i);
                    if (c > best_c) { best_c = c; base_off = offs[i]; }
                    i = j;
                }
                runs.clear();
                U32 prev_end = 0;
                for (size_t i = 0; i < coded.size(); ) {
                    size_t j = i + 1;
                    while (j < coded.size() && coded[j].first == coded[j - 1].first + 1 &&
                           coded[j].second == coded[i].second) ++j;
                    runs.push_back({coded[i].first - prev_end, U32(j - i), coded[i].second - base_off});
                    prev_end = coded[j - 1].first + 1;
                    i = j;
                }
                if (is_first_block && imp_a < M) {
                    if (a == imp_a) { cw.put_bits(1, 1); }
                    else { cw.put_bits(0, 1); cw.put_bits(a, anc_bits); }
                } else {
                    cw.put_bits(a, anc_bits);
                }
                const U32 k_off = m1_k_off();
                const U64 zz_off = (U64(base_off) << 1) ^ U64(base_off >> 63);
                cw.put_gamma(zz_off >> k_off);
                if (k_off > 0) cw.put_bits(zz_off & ((1ULL << k_off) - 1ULL), k_off);
                const U32 K_a = U32(anc_starts[a + 1] - anc_starts[a]);
                if (runs.size() == 1) {
                    cw.put_bits(1, 1); // is_1run = 1
                    if (runs[0].r_gap == 0 && runs[0].len == K_a && runs[0].dev == 0) {
                        cw.put_bits(1, 1); // is_full = 1 (2 bits total!)
                    } else {
                        cw.put_bits(0, 1); // is_full = 0
                        cw.put_bits(0, 1); // is_comp = 0
                        cw.put_gamma(runs[0].r_gap);
                        cw.put_gamma(runs[0].len - 1u);
                    }
                } else {
                    bool all_dev0 = true;
                    for (const auto& rn : runs) if (rn.dev != 0) { all_dev0 = false; break; }
                    // Check complement 1-run shortcut (e.g. 441 of 442 haps present!)
                    bool use_comp = false;
                    U32 comp_r0 = 0, comp_len = 0;
                    if (all_dev0 && runs.size() == 2 && runs[0].r_gap == 0 &&
                        runs[0].len + runs[1].r_gap + runs[1].len == K_a &&
                        runs[0].len > 0 && runs[1].r_gap > 0 && runs[1].len > 0) {
                        comp_r0 = runs[0].len;
                        comp_len = runs[1].r_gap;
                        size_t comp_bits = 3 + gamma_len(comp_r0) + gamma_len(comp_len - 1u);
                        size_t norm_bits = 1 + gamma_len(0) + 1
                                         + gamma_len(0) + gamma_len(runs[0].len - 1u)
                                         + gamma_len(runs[1].r_gap - 1u) + gamma_len(runs[1].len - 1u);
                        if (comp_bits < norm_bits) use_comp = true;
                    }
                    if (use_comp) {
                        cw.put_bits(1, 1); // is_1run = 1
                        cw.put_bits(0, 1); // is_full = 0
                        cw.put_bits(1, 1); // is_comp = 1
                        cw.put_gamma(comp_r0);
                        cw.put_gamma(comp_len - 1u);
                    } else {
                        const U32 nr = U32(runs.size());
                        cw.put_bits(0, 1); // is_1run = 0
                        cw.put_gamma(nr - 2u);
                        cw.put_bits(all_dev0 ? 1u : 0u, 1);
                        U32 kg = 0, kl = 0;
                        if (nr >= 4u) {
                            size_t best_gb = std::numeric_limits<size_t>::max();
                            size_t best_lb = std::numeric_limits<size_t>::max();
                            for (U32 k = 0; k < 8u; ++k) {
                                size_t gb = 0, lb = 0;
                                for (U32 ri = 0; ri < nr; ++ri) {
                                    U32 gv = (all_dev0 && ri > 0) ? (runs[ri].r_gap - 1u) : runs[ri].r_gap;
                                    gb += gamma_len(gv >> k) + k;
                                    lb += gamma_len((runs[ri].len - 1u) >> k) + k;
                                }
                                if (gb < best_gb) { best_gb = gb; kg = k; }
                                if (lb < best_lb) { best_lb = lb; kl = k; }
                            }
                            cw.put_bits(kg, 3);
                            cw.put_bits(kl, 3);
                        }
                        const U32 gm = (1u << kg) - 1u;
                        const U32 lm = (1u << kl) - 1u;
                        for (U32 ri = 0; ri < nr; ++ri) {
                            U32 gv = (all_dev0 && ri > 0) ? (runs[ri].r_gap - 1u) : runs[ri].r_gap;
                            cw.put_gamma(gv >> kg);
                            if (kg) cw.put_bits(gv & gm, kg);
                            U32 lv = runs[ri].len - 1u;
                            cw.put_gamma(lv >> kl);
                            if (kl) cw.put_bits(lv & lm, kl);
                            if (!all_dev0) {
                                if (runs[ri].dev == 0) cw.put_bits(0, 1);
                                else { cw.put_bits(1, 1); cw.put_svar(runs[ri].dev); }
                            }
                        }
                    }
                }
                return true;
            };

            const U32 t_beg = chunk_beg[ci_chunk], t_end = chunk_beg[ci_chunk + 1];
            for (U32 t = t_beg; t < t_end; ++t) {
                tmp_bit_off[t] = cbw.nbits;
                const U32 ot = lot_perm[t];
                const U32 imp_a = tile_implied_anc(t);
                U64 tb0 = origins_begin[ot], tbs = tb0 + origins_rc_off[ot], tb1 = origins_begin[ot + 1];
                if (tb0 == tb1) throw std::runtime_error("empty tile in build_layer3_consume");
                bool has0 = (tbs > tb0), has1 = (tb1 > tbs);
                if (has0 && !has1) cbw.put_bits(0, 1);
                else if (!has0 && has1) { cbw.put_bits(1, 1); cbw.put_bits(0, 1); }
                else { cbw.put_bits(1, 1); cbw.put_bits(1, 1); }

                for (U32 s = 0; s < 2; ++s) {
                    U64 b0 = (s == 0) ? tb0 : tbs, b1 = (s == 0) ? tbs : tb1, cnt = b1 - b0;
                    if (cnt == 0) continue;
                    size_t raw_bits = 2 + gamma_len(cnt) + size_t(cnt) * raw_ent_bits;
                    slice_buf.resize(size_t(cnt));
                    for (size_t q = 0; q < size_t(cnt); ++q) slice_buf[q] = origins[size_t(b0) + q];
                    const std::array<U32, 2>* slice_ptr = slice_buf.data();
                    U32 n_chosen = 0; size_t chosen_bits_sum = 0, rem_cnt = size_t(cnt);
                    U32 sc_a[MAX_SLICE_CANDS], sc_n = get_sc(2 * size_t(ot) + s, sc_a);
                    if (sc_n > 0) {
                        used.assign(size_t(cnt), 0); bool cand_dead[MAX_SLICE_CANDS]{};
                        for (U32 iter = 0; iter < MAX_SLICE_CANDS && rem_cnt >= 1; ++iter) {
                            int64_t best_gain = 0; best_marked.clear();
                            for (U32 ci = 0; ci < sc_n; ++ci) {
                                if (cand_dead[ci]) continue;
                                if (!encode_block_into(trial_w, sc_a[ci], s, slice_ptr, size_t(cnt), used, marked, n_chosen == 0, imp_a)) {
                                    cand_dead[ci] = true;
                                    continue;
                                }
                                int64_t gain = int64_t(marked.size()) * int64_t(raw_ent_bits) - int64_t(trial_w.nbits);
                                if (gain > best_gain) {
                                    best_gain = gain;
                                    std::swap(best_w, trial_w);
                                    std::swap(best_marked, marked);
                                }
                            }
                            if (best_gain <= 0) break;
                            // Exact MDL check for adding block #(n_chosen + 1)
                            if (n_chosen > 0) {
                                int64_t hdr_delta = int64_t(gamma_len(n_chosen)) - int64_t(gamma_len(n_chosen - 1));
                                int64_t fb_delta = int64_t(gamma_len(rem_cnt - best_marked.size())) - int64_t(gamma_len(rem_cnt));
                                if (best_gain <= hdr_delta + fb_delta) break;
                            }
                            chosen_blocks[n_chosen] = std::move(best_w);
                            chosen_bits_sum += chosen_blocks[n_chosen].nbits;
                            ++n_chosen;
                            for (U32 q : best_marked) used[q] = 1;
                            rem_cnt -= best_marked.size();
                        }
                    }

                    size_t mode1_bits = (n_chosen > 0)
                        ? (1 + gamma_len(n_chosen - 1) + chosen_bits_sum + gamma_len(rem_cnt) + rem_cnt * raw_ent_bits)
                        : std::numeric_limits<size_t>::max();
                    size_t mode2_bits = encode_mode2_into(mode2_w, slice_ptr, size_t(cnt))
                        ? mode2_w.nbits : std::numeric_limits<size_t>::max();
                    if (mode1_bits <= mode2_bits && mode1_bits < raw_bits) {
                        cbw.put_bits(1, 1); cbw.put_gamma(n_chosen - 1);
                        for (U32 bi = 0; bi < n_chosen; ++bi) {
                            const auto& src = chosen_blocks[bi]; size_t nf = src.nbits >> 6;
                            for (size_t w = 0; w < nf; ++w) cbw.put_bits(src.words[w], 64);
                            if (unsigned r = unsigned(src.nbits & 63)) cbw.put_bits(src.words[nf], r);
                        }
                        cbw.put_gamma(rem_cnt);
                        for (size_t q = 0; q < size_t(cnt); ++q)
                            if (!used[q]) { cbw.put_bits(slice_buf[q][0], hap_bits); cbw.put_bits(slice_buf[q][1], pos_bits); }
                    } else if (mode2_bits < raw_bits) {
                        size_t nf = mode2_w.nbits >> 6;
                        for (size_t w = 0; w < nf; ++w) cbw.put_bits(mode2_w.words[w], 64);
                        if (unsigned r = unsigned(mode2_w.nbits & 63)) cbw.put_bits(mode2_w.words[nf], r);
                    } else {
                        cbw.put_bits(0, 1); cbw.put_bits(0, 1); cbw.put_gamma(cnt);
                        for (size_t q = 0; q < size_t(cnt); ++q) { cbw.put_bits(slice_buf[q][0], hap_bits); cbw.put_bits(slice_buf[q][1], pos_bits); }
                    }
                }
            }
        }

        origins.clear_free();
        std::vector<U64>().swap(origins_begin); std::vector<U64>().swap(origins_rc_off);
        std::vector<U32>().swap(sc_first); std::vector<U32>().swap(sc_extra);
        std::vector<RMEnt>().swap(flat_rank_map);

        CladeBitWriter bw;
        if (n_chunks == 1) {
            bw = std::move(chunk_bw[0]);
        } else {
            U64 total_bits = 0;
            for (U32 c = 0; c < n_chunks; ++c) total_bits += chunk_bw[c].nbits;
            bw.words.reserve(size_t((total_bits + 63) / 64) + 2);
            U64 bit_prefix = 0;
            for (U32 c = 0; c < n_chunks; ++c) {
                for (U32 t = chunk_beg[c]; t < chunk_beg[c + 1]; ++t) tmp_bit_off[t] += bit_prefix;
                const auto& src = chunk_bw[c];
                size_t n_full = src.nbits >> 6;
                for (size_t w = 0; w < n_full; ++w) bw.put_bits(src.words[w], 64);
                unsigned rem = unsigned(src.nbits & 63);
                if (rem) bw.put_bits(src.words[n_full], rem);
                bit_prefix += src.nbits;
                std::vector<U64>().swap(chunk_bw[c].words);
            }
        }
        tmp_bit_off[T] = bw.nbits;
        // Reorder Layer-1 dna + tile_meta by lot_perm AFTER freeing origins/slice_cands/flat_rank_map!
        {
            std::vector<U64> new_dna(dna.size(), 0ULL);
            std::vector<U64> new_bb(T, 0ULL);
            std::vector<U32> new_occ(T, 0u), zeros(T, 0u);
            U64 cur_bb = 0;
            U32 max_occ = 0;
            for (U32 nt_i = 0; nt_i < T; ++nt_i) {
                U32 ot = lot_perm[nt_i];
                U64 obb; U32 ovs, oocc;
                get_tile_meta(ot, obb, ovs, oocc);
                new_bb[nt_i] = cur_bb;
                new_occ[nt_i] = oocc;
                if (oocc > max_occ) max_occ = oocc;
                U32 len = ovs + cfg.k_min - 1u;
                U32 off = 0;
                while (off < len) {
                    U32 chunk = std::min<U32>(32u, len - off);
                    U64 bits = bits_at_raw(obb + off, chunk);
                    // Write `chunk` MSB-first 2-bit bases at new_dna[cur_bb + off]
                    U64 dst_pos = cur_bb + off;
                    size_t wi = size_t(dst_pos >> 5);
                    U32 rem_in_w = 32u - U32(dst_pos & 31ULL);
                    if (chunk <= rem_in_w) {
                        new_dna[wi] |= bits << (2u * (rem_in_w - chunk));
                    } else {
                        U32 lo_n = chunk - rem_in_w;
                        new_dna[wi] |= bits >> (2u * lo_n);
                        new_dna[wi + 1] |= (bits & ((1ULL << (2u * lo_n)) - 1ULL)) << (2u * (32u - lo_n));
                    }
                    off += chunk;
                }
                cur_bb += len;
            }
            dna.swap(new_dna);
            pack_tile_meta(new_bb, new_occ, zeros, max_occ);
            std::vector<U32>().swap(lot_perm);
        }
        pack_fused_bit_off(tmp_bit_off, bw.nbits);
        std::vector<U64>().swap(tmp_bit_off);
        bw.trim_to_exact(2);
        stream = std::move(bw.words);
        build_anc_bounds();
    }

public:
    // ---- CTV3 Serialization (Real Compressed Wave-1 L2 + Front-Coded Names + RunCaps + 64-bit Whole-File Checksum) ----
    size_t save(const std::string& path) const {
        if (w1.offsets.count == 0) throw std::runtime_error("cannot save unbuilt index");
        size_t payload_bytes = 0;
        {
            std::ofstream f(path, std::ios::binary);
            f.exceptions(std::ios::badbit | std::ios::failbit);

            put_val(f, TLV_MAGIC);
            put_val(f, cfg.k_min);
            put_val(f, cfg.window);
            put_val(f, cfg.slt_r);
            put_val(f, cfg.W_anc);
            put_val(f, light_pos_bits);
            put_val(f, n_runs);
            put_val(f, total_bases);
            put_val(f, M);
            put_val(f, hap_bits);
            put_val(f, pos_bits);
            put_val(f, anc_bits);

            // Front-coded FASTA record names
            put_val(f, U64(record_names.size()));
            if (!record_names.empty()) {
                std::vector<uint8_t> name_blob;
                auto put_vu = [&](U32 v) {
                    while (v >= 0x80u) { name_blob.push_back(uint8_t((v & 0x7Fu) | 0x80u)); v >>= 7; }
                    name_blob.push_back(uint8_t(v));
                };
                std::string prev;
                for (const auto& s : record_names) {
                    U32 lcp = 0;
                    U32 lim = U32(std::min(prev.size(), s.size()));
                    while (lcp < lim && prev[lcp] == s[lcp]) ++lcp;
                    put_vu(lcp);
                    put_vu(U32(s.size() - lcp));
                    name_blob.insert(name_blob.end(), s.begin() + ptrdiff_t(lcp), s.end());
                    prev = s;
                }
                dump_vec(f, name_blob);
            }

            // Deduplicated run-boundary caps for exact l < k queries
            run_caps.save(f);

            // Layer 1 (vs_bytes + gamma tile_occ + 2-bit DNA)
            const U32 T = n_tiles;
            put_val(f, T);
            if (T > 0) {
                std::vector<uint8_t> vs_bytes(T);
                CladeBitWriter occ_w;
                for (U32 t = 0; t < T; ++t) {
                    U64 bb; U32 vs, occ;
                    get_tile_meta(t, bb, vs, occ);
                    vs_bytes[t] = uint8_t(vs - 1u);
                    occ_w.put_gamma(occ - 1u);
                }
                dump_vec(f, vs_bytes);
                occ_w.trim_to_exact(2);
                dump_vec(f, occ_w.words);
            }
            dump_vec(f, dna);

            // Layer 2 (Real Compressed Wave-1 Directory)
            w1.save(f);

            // Layer 3 (LOT + M1-Lite + bit-packed anc_tab + self-delimiting stream)
            put_val(f, anc_tab.count);
            if (M > 0) {
                U64 max_ak = 0;
                for (U32 a = 0; a < M; ++a) max_ak = std::max(max_ak, anc_starts[a + 1] - anc_starts[a]);
                PackedWords64 akp;
                akp.allocate(M, bits_for(max_ak));
                for (U32 a = 0; a < M; ++a) akp.set(a, anc_starts[a + 1] - anc_starts[a]);
                akp.save(f);
                anc_tab.save(f);
                CladeBitWriter ltw;
                for (U32 a = 0; a < M; ++a) ltw.put_gamma(anc_tile_start[a + 1] - anc_tile_start[a]);
                ltw.trim_to_exact(2);
                dump_vec(f, ltw.words);
            }
            put_val(f, total_stream_bits_saved);
            dump_vec(f, stream);
            payload_bytes = size_t(f.tellp());
        }
        U64 csum = compute_file_checksum_u64(path, U64(payload_bytes));
        {
            std::ofstream f(path, std::ios::binary | std::ios::app);
            f.exceptions(std::ios::badbit | std::ios::failbit);
            put_val(f, csum);
        }
        return payload_bytes + sizeof(U64);
    }

    void load(const std::string& path) {
        CompacTile tmp;
        tmp.load_into_self(path);
        *this = std::move(tmp);
    }

private:
    void load_into_self(const std::string& path) {
        // 0. Verify whole-file 64-bit integrity checksum BEFORE allocating any index structures!
        U64 file_size = 0;
        {
            std::ifstream cf(path, std::ios::binary | std::ios::ate);
            if (!cf) throw std::runtime_error("cannot open index file: " + path);
            auto sz = cf.tellg();
            if (sz < 16) throw std::runtime_error("truncated CTV3 index file");
            file_size = U64(sz);
            cf.seekg(std::streamoff(file_size - sizeof(U64)), std::ios::beg);
            U64 stored_csum = 0;
            cf.read(reinterpret_cast<char*>(&stored_csum), sizeof(U64));
            if (!cf) throw std::runtime_error("cannot read index checksum trailer");
            U64 calc_csum = compute_file_checksum_u64(path, file_size - sizeof(U64));
            if (calc_csum != stored_csum) {
                throw std::runtime_error("CTV3 checksum mismatch (corrupted index file)");
            }
        }

        std::ifstream f(path, std::ios::binary);
        f.exceptions(std::ios::badbit | std::ios::failbit);

        U32 magic = 0;
        get_val(f, magic);
        if (magic != TLV_MAGIC) throw std::runtime_error("bad CTV3 magic");
        get_val(f, cfg.k_min);
        get_val(f, cfg.window);
        get_val(f, cfg.slt_r);
        get_val(f, cfg.W_anc);
        if (cfg.W_anc < 2 || (cfg.W_anc & 1u) != 0 || cfg.W_anc > (1u << 28)) {
            throw std::runtime_error("corrupt CTV3 W_anc");
        }
        get_val(f, light_pos_bits);
        get_val(f, n_runs);
        get_val(f, total_bases);
        get_val(f, M);
        get_val(f, hap_bits);
        get_val(f, pos_bits);
        get_val(f, anc_bits);

        if ((cfg.k_min & 1u) == 0 || cfg.k_min < 11 || cfg.k_min > 31 ||
            cfg.window < 1 || cfg.window >= cfg.k_min ||
            cfg.slt_r < 1 || cfg.slt_r > (1u << 28) || 2 * cfg.slt_r + SLT_S < cfg.k_min + 1 ||
            light_pos_bits == 0 || light_pos_bits > 10 ||
            hap_bits == 0 || hap_bits > 32 || pos_bits == 0 || pos_bits > 31 ||
            anc_bits == 0 || anc_bits > 32 || M >= (1u << 31)) {
            throw std::runtime_error("corrupt CTV3 header");
        }
        anc_pos_mask = PackedWords64::make_mask(pos_bits + 1u);

        auto checked_add = [](U64 a, U64 b, const char* msg) -> U64 {
            if (b > std::numeric_limits<U64>::max() - a) throw std::runtime_error(msg);
            return a + b;
        };

        // Front-coded record names
        U64 n_names = 0;
        get_val(f, n_names);
        if (n_names != 0 && n_names != n_runs) throw std::runtime_error("corrupt record_names count");
        record_names.clear();
        if (n_names > 0) {
            std::vector<uint8_t> name_blob;
            take_vec(f, name_blob);
            record_names.resize(size_t(n_names));
            size_t p = 0;
            auto get_vu = [&]() -> U32 {
                U32 v = 0, sh = 0;
                while (true) {
                    if (p >= name_blob.size() || sh >= 32u) throw std::runtime_error("corrupt record_names varint");
                    uint8_t b = name_blob[p++];
                    v |= U32(b & 0x7Fu) << sh;
                    if (!(b & 0x80u)) break;
                    sh += 7u;
                }
                return v;
            };
            std::string prev;
            for (size_t i = 0; i < size_t(n_names); ++i) {
                U32 lcp = get_vu();
                U32 slen = get_vu();
                if (lcp > prev.size() || slen > name_blob.size() - p)
                    throw std::runtime_error("corrupt record_names payload");
                std::string cur;
                cur.reserve(size_t(lcp) + size_t(slen));
                cur.append(prev.data(), lcp);
                cur.append(reinterpret_cast<const char*>(name_blob.data() + p), slen);
                p += slen;
                prev = cur;
                record_names[i] = std::move(cur);
            }
        }

        // Run-boundary cap table
        run_caps.load(f, n_runs);

        // Layer 1
        U32 T = 0;
        get_val(f, T);
        if (T >= (1u << 31)) throw std::runtime_error("corrupt tile count >= 2^31");
        n_tiles = T;
        if (T > 0) {
            std::vector<uint8_t> vs_bytes;
            take_vec(f, vs_bytes);
            if (vs_bytes.size() != T) throw std::runtime_error("corrupt vs_bytes length");
            std::vector<U64> occ_w;
            take_vec(f, occ_w);
            SafeBitReader obr{occ_w.data(), occ_w.size(), 0};
            std::vector<U32> occs(T), zeros(T, 0);
            std::vector<U64> bbs(T);
            U64 bb = 0;
            U32 max_occ = 0;
            for (U32 t = 0; t < T; ++t) {
                U32 vs = U32(vs_bytes[t]) + 1u;
                if (vs > SLT_M) throw std::runtime_error("corrupt valid_starts > SLT_M");
                U64 occ_raw = checked_add(obr.get_gamma(), 1ULL, "corrupt tile_occ overflow");
                if (occ_raw > std::numeric_limits<U32>::max()) throw std::runtime_error("corrupt tile_occ > UINT32_MAX");
                bbs[t] = bb;
                occs[t] = U32(occ_raw);
                if (U32(occ_raw) > max_occ) max_occ = U32(occ_raw);
                bb = checked_add(bb, U64(vs) + cfg.k_min - 1ULL, "corrupt total_bases overflow");
            }
            if (bb != total_bases) throw std::runtime_error("corrupt total_bases mismatch");
            pack_tile_meta(bbs, occs, zeros, max_occ);
        } else {
            if (total_bases != 0) throw std::runtime_error("corrupt total_bases != 0 for T==0");
            tile_occ_bits = 1;
            tile_occ_mask = 1;
            fused_occ_bits = 1;
            fused_occ_mask = 1;
            fused_bb_shift = 17;
            fused_tm.assign(1, 0ULL);
        }

        take_vec(f, dna);
        if (dna.size() < size_t((total_bases + 31) / 32) + 2) {
            throw std::runtime_error("truncated dna buffer");
        }

        // Layer 2: Native Wave-1 Directory
        w1.load(f, T, [&](U32 tid) -> U64 { return tile_occ_cnt(tid); });
        if (w1.klen != cfg.k_min || w1.win != cfg.window || w1.pos_bits != light_pos_bits)
            throw std::runtime_error("corrupt Wave1Directory parameter mismatch");
        fast_mod6.init(mod6_lut());

        // Layer 3 (zero-unpack anc_tab + member AncBounds + O(1)/run envelope validation + Fused-TMB bit_off!)
        U64 nat = 0;
        get_val(f, nat);
        anc_starts.clear();
        anc_tab.clear();
        ab.clear();
        U32 max_p_global = 1u;
        if (M > 0) {
            {
                PackedWords64 akp;
                akp.load(f, M);
                anc_starts.assign(size_t(M) + 1, 0);
                for (U32 a = 0; a < M; ++a) {
                    U64 ka = akp.at(a);
                    if (ka == 0 || ka > std::numeric_limits<U32>::max()) {
                        throw std::runtime_error("corrupt empty or oversized landmark");
                    }
                    anc_starts[a + 1] = checked_add(anc_starts[a], ka, "corrupt anc_starts overflow");
                }
                if (anc_starts[M] != nat) throw std::runtime_error("corrupt anc_starts sum");
            }
            anc_tab.load(f, size_t(nat));
            if (anc_tab.width != hap_bits + pos_bits + 1u) throw std::runtime_error("corrupt anc_tab width");
            ab.assign(M, {0u, UINT32_MAX, 0u, UINT32_MAX, 0u});
            const U32 pshift = pos_bits + 1u;
            const U64 pmask = anc_pos_mask;
            for (U32 a = 0; a < M; ++a) {
                const U64 a0 = anc_starts[a], a1 = anc_starts[a + 1];
                U32 prev_rc = 0, sp_r = U32(a1 - a0);
                U32 mn0 = UINT32_MAX, mx0 = 0, mn1 = UINT32_MAX, mx1 = 0;
                for (U64 i = a0; i < a1; ++i) {
                    U64 p = anc_tab.at(size_t(i));
                    U64 h_raw = p >> pshift;
                    U64 prc_raw = p & pmask;
                    U32 rc = U32(prc_raw) & 1u;
                    if (h_raw >= n_runs || prc_raw >= (1ULL << 32) || rc < prev_rc) {
                        throw std::runtime_error("corrupt anc_tab entry or rc order");
                    }
                    U32 pos = U32(prc_raw >> 1);
                    if (pos > max_p_global) max_p_global = pos;
                    if (rc == 0u) {
                        if (pos < mn0) mn0 = pos;
                        if (pos > mx0) mx0 = pos;
                    } else {
                        if (prev_rc == 0u) sp_r = U32(i - a0);
                        if (pos < mn1) mn1 = pos;
                        if (pos > mx1) mx1 = pos;
                    }
                    prev_rc = rc;
                }
                ab[a] = {sp_r, mn0, mx0, mn1, mx1};
            }
            std::vector<U64> ltw;
            take_vec(f, ltw);
            SafeBitReader lbr{ltw.data(), ltw.size(), 0};
            anc_tile_start.assign(size_t(M) + 1, 0u);
            U64 acc_t = 0;
            for (U32 a = 0; a < M; ++a) {
                acc_t = checked_add(acc_t, lbr.get_gamma(), "corrupt anc_tile_start overflow");
                if (acc_t > T) throw std::runtime_error("corrupt anc_tile_start > T");
                anc_tile_start[a + 1] = U32(acc_t);
            }
            build_lot_bkt();
        } else if (nat != 0) {
            throw std::runtime_error("corrupt nat > 0 when M == 0");
        } else {
            anc_starts.assign(1, 0);
            anc_tile_start.assign(1, 0u);
            build_lot_bkt();
        }
        varlen_bin_shift = 0u;
        while ((U64(max_p_global) >> varlen_bin_shift) >= 256ULL && varlen_bin_shift < 24u) ++varlen_bin_shift;

        U64 total_stream_bits = 0;
        get_val(f, total_stream_bits);
        take_vec(f, stream);
        if (total_stream_bits > std::numeric_limits<U64>::max() - 63ULL) {
            throw std::runtime_error("corrupt Layer-3 total_stream_bits overflow");
        }
        size_t need_sw = (total_stream_bits == 0) ? 0 : size_t((total_stream_bits + 63ULL) / 64ULL) + 2;
        if (stream.size() < need_sw) {
            throw std::runtime_error("truncated Layer-3 stream (missing padding words)");
        }
        if (U64(f.tellg()) != file_size - sizeof(U64)) {
            throw std::runtime_error("unexpected trailing bytes before CTV3 checksum");
        }

        // Single-pass validation + upfront bit_off / Fused-TMB population (O(1)/run envelope check, exact fallback on boundary!)
        std::vector<U64> tmp_bo(size_t(T) + 1, 0ULL);
        SafeBitReader sbr{stream.data(), stream.size(), 0};
        constexpr int64_t MAX_OFF = (1LL << 31);
        constexpr int64_t MAX_DEV = (1LL << 32);
        const U64 pmask = anc_pos_mask;
        const U32 k_off = m1_k_off();

        for (U32 t = 0; t < T; ++t) {
            tmp_bo[t] = U64(sbr.bit);
            const U32 imp_a = tile_implied_anc(t);
            U32 mask = 0;
            if (sbr.get_bits(1) == 0) mask = 1u;
            else mask = (sbr.get_bits(1) == 0) ? 2u : 3u;
            U64 t_occ = 0;
            for (U32 z = 0; z < 2; ++z) {
                if (!(mask & (1u << z))) continue;
                if (sbr.get_bits(1) == 0) {
                    if (sbr.get_bits(1) == 0) {
                        U64 cnt = sbr.get_gamma();
                        for (U64 i = 0; i < cnt; ++i) {
                            U64 h = sbr.get_bits(hap_bits);
                            U64 p = sbr.get_bits(pos_bits);
                            if (h >= n_runs || p >= U64(MAX_OFF)) throw std::runtime_error("corrupt mode-0 hap/pos");
                        }
                        t_occ = checked_add(t_occ, cnt, "corrupt slice occ overflow");
                    } else {
                        U64 P0 = sbr.get_gamma();
                        if (P0 > 65536ULL) throw std::runtime_error("corrupt mode-2 P0 > 65536");
                        U64 nh = checked_add(sbr.get_gamma(), 1ULL, "corrupt mode-2 nh overflow");
                        U32 rb = (P0 == 0) ? U32(sbr.get_bits(5)) : 0u;
                        U64 h = 0;
                        for (U64 hi = 0; hi < nh; ++hi) {
                            h = checked_add(h, sbr.get_gamma(), "corrupt mode-2 h overflow");
                            if (h >= n_runs) throw std::runtime_error("corrupt mode-2 h >= n_runs");
                            int64_t p = int64_t(sbr.get_bits(pos_bits));
                            if (p >= MAX_OFF) throw std::runtime_error("corrupt mode-2 start pos");
                            t_occ = checked_add(t_occ, 1ULL, "corrupt slice occ overflow");
                            if (P0 > 0) {
                                U64 nops = sbr.get_gamma();
                                for (U64 op = 0; op < nops; ++op) {
                                    if (sbr.get_bits(1) == 0) {
                                        U64 rlen = checked_add(sbr.get_gamma(), 1ULL, "corrupt mode-2 rlen");
                                        if (rlen > U64(MAX_OFF) / P0) throw std::runtime_error("corrupt mode-2 run pos overflow");
                                        p += int64_t(rlen * P0);
                                        if (p < 0 || p >= MAX_OFF) throw std::runtime_error("corrupt mode-2 run pos");
                                        t_occ = checked_add(t_occ, rlen, "corrupt slice occ overflow");
                                    } else if (sbr.get_bits(1) == 0) {
                                        U64 q = checked_add(sbr.get_gamma(), 2ULL, "corrupt mode-2 skip q");
                                        if (q > U64(MAX_OFF) / P0) throw std::runtime_error("corrupt mode-2 skip overflow");
                                        p += int64_t(q * P0);
                                        if (p < 0 || p >= MAX_OFF) throw std::runtime_error("corrupt mode-2 skip pos");
                                        t_occ = checked_add(t_occ, 1ULL, "corrupt slice occ overflow");
                                    } else {
                                        U64 q = sbr.get_gamma();
                                        int64_t rem = sbr.get_svar();
                                        if (q > U64(MAX_OFF) / P0 || rem <= -MAX_OFF || rem >= MAX_OFF) throw std::runtime_error("corrupt mode-2 jump");
                                        p += int64_t(q * P0) + rem;
                                        if (p < 0 || p >= MAX_OFF) throw std::runtime_error("corrupt mode-2 jump pos");
                                        t_occ = checked_add(t_occ, 1ULL, "corrupt slice occ overflow");
                                    }
                                }
                            } else {
                                U64 mg = sbr.get_gamma();
                                for (U64 gi = 0; gi < mg; ++gi) {
                                    U64 q = sbr.get_gamma();
                                    if (q > (U64(MAX_OFF) >> rb)) throw std::runtime_error("corrupt mode-2 delta shift");
                                    U64 rem = (rb > 0) ? sbr.get_bits(rb) : 0ULL;
                                    p += int64_t(((q << rb) | rem) + 1ULL);
                                    if (p < 0 || p >= MAX_OFF) throw std::runtime_error("corrupt mode-2 delta pos");
                                }
                                t_occ = checked_add(t_occ, mg, "corrupt slice occ overflow");
                            }
                            ++h;
                        }
                    }
                } else {
                    U64 nb = checked_add(sbr.get_gamma(), 1ULL, "corrupt mode-1 nblocks overflow");
                    if (nb > 64) throw std::runtime_error("corrupt mode-1 nblocks > 64");
                    for (U64 bi = 0; bi < nb; ++bi) {
                        U64 a;
                        if (bi == 0 && imp_a < M) {
                            a = (sbr.get_bits(1) == 1) ? U64(imp_a) : sbr.get_bits(anc_bits);
                        } else {
                            a = sbr.get_bits(anc_bits);
                        }
                        if (a >= M) throw std::runtime_error("corrupt mode-1 landmark id");
                        U64 a0 = anc_starts[size_t(a)];
                        U64 K_a = anc_starts[size_t(a) + 1] - a0;
                        const AncBounds& bnd = ab[size_t(a)];
                        auto validate_span = [&](U64 r_beg, U64 len, int64_t tot_off) {
                            if (len == 0) return;
                            if (r_beg > K_a || len > K_a - r_beg) throw std::runtime_error("corrupt mode-1 run bounds");
                            bool env_ok = true;
                            if (r_beg < bnd.split_r) {
                                int64_t d0 = (z == 0u) ? tot_off : -tot_off;
                                if (int64_t(bnd.min_p0) + d0 < 0 || int64_t(bnd.max_p0) + d0 >= MAX_OFF) env_ok = false;
                            }
                            if (env_ok && r_beg + len > bnd.split_r) {
                                int64_t d1 = (z == 1u) ? tot_off : -tot_off;
                                if (int64_t(bnd.min_p1) + d1 < 0 || int64_t(bnd.max_p1) + d1 >= MAX_OFF) env_ok = false;
                            }
                            if (!env_ok) {
                                for (U64 j = 0; j < len; ++j) {
                                    U32 prc = U32(anc_tab.at(size_t(a0 + r_beg + j)) & pmask);
                                    int64_t sgn = ((prc & 1u) == z) ? 1LL : -1LL;
                                    int64_t rec_pos = int64_t(prc >> 1) + sgn * tot_off;
                                    if (rec_pos < 0 || rec_pos >= MAX_OFF) throw std::runtime_error("corrupt mode-1 reconstructed coordinate");
                                }
                            }
                            t_occ = checked_add(t_occ, len, "corrupt slice occ overflow");
                        };
                        U64 q_off = sbr.get_gamma();
                        if (k_off > 0 && q_off > (std::numeric_limits<U64>::max() >> k_off)) {
                            throw std::runtime_error("corrupt mode-1 base_off shift overflow");
                        }
                        U64 rem_off = (k_off > 0) ? sbr.get_bits(k_off) : 0ULL;
                        U64 zz_off = (q_off << k_off) | rem_off;
                        int64_t base_off = int64_t((zz_off >> 1) ^ (~(zz_off & 1ULL) + 1ULL));
                        if (base_off <= -MAX_OFF || base_off >= MAX_OFF) {
                            throw std::runtime_error("corrupt mode-1 base_off out of range");
                        }
                        if (sbr.get_bits(1) == 1) {
                            if (sbr.get_bits(1) == 1) {
                                validate_span(0, K_a, base_off);
                            } else {
                                U32 is_comp = U32(sbr.get_bits(1));
                                U64 r0 = sbr.get_gamma();
                                U64 len = checked_add(sbr.get_gamma(), 1ULL, "corrupt mode-1 len");
                                if (r0 > K_a || len > K_a - r0) throw std::runtime_error("corrupt mode-1 1run bounds");
                                if (!is_comp) {
                                    validate_span(r0, len, base_off);
                                } else {
                                    validate_span(0, r0, base_off);
                                    validate_span(r0 + len, K_a - (r0 + len), base_off);
                                }
                            }
                        } else {
                            U64 nr = checked_add(sbr.get_gamma(), 2ULL, "corrupt mode-1 nr");
                            U32 all_dev0 = U32(sbr.get_bits(1));
                            U32 kg = 0, kl = 0;
                            if (nr >= 4ULL) { kg = U32(sbr.get_bits(3)); kl = U32(sbr.get_bits(3)); }
                            U64 r = 0;
                            for (U64 i = 0; i < nr; ++i) {
                                U64 qg = sbr.get_gamma();
                                if (kg > 0 && qg > (K_a >> kg) + 1ULL) throw std::runtime_error("corrupt mode-1 gap overflow");
                                U64 rg = kg ? sbr.get_bits(kg) : 0ULL;
                                U64 gap = ((qg << kg) | rg) + ((all_dev0 && i > 0) ? 1ULL : 0ULL);
                                if (gap > K_a || r > K_a - gap) throw std::runtime_error("corrupt mode-1 run start");
                                r += gap;
                                U64 ql = sbr.get_gamma();
                                if (kl > 0 && ql > (K_a >> kl) + 1ULL) throw std::runtime_error("corrupt mode-1 len overflow");
                                U64 rl = kl ? sbr.get_bits(kl) : 0ULL;
                                U64 len = ((ql << kl) | rl) + 1ULL;
                                int64_t tot_off = base_off;
                                if (!all_dev0 && sbr.get_bits(1)) {
                                    int64_t dev = sbr.get_svar();
                                    if (dev <= -MAX_DEV || dev >= MAX_DEV) throw std::runtime_error("corrupt mode-1 dev out of range");
                                    tot_off = base_off + dev;
                                    if (tot_off <= -MAX_OFF || tot_off >= MAX_OFF) throw std::runtime_error("corrupt mode-1 tot_off out of range");
                                }
                                validate_span(r, len, tot_off);
                                r += len;
                            }
                        }
                    }
                    U64 nfb = sbr.get_gamma();
                    for (U64 i = 0; i < nfb; ++i) {
                        U64 h = sbr.get_bits(hap_bits);
                        U64 p = sbr.get_bits(pos_bits);
                        if (h >= n_runs || p >= U64(MAX_OFF)) throw std::runtime_error("corrupt mode-1 fb hap/pos");
                    }
                    t_occ = checked_add(t_occ, nfb, "corrupt slice occ overflow");
                }
            }
            if (t_occ != tile_occ_cnt(t)) throw std::runtime_error("corrupt tile_occ_cnt mismatch");
        }
        if (U64(sbr.bit) != total_stream_bits) throw std::runtime_error("corrupt Layer-3 total_stream_bits mismatch");
        tmp_bo[T] = total_stream_bits;
        pack_fused_bit_off(tmp_bo, total_stream_bits);
    }
};

} // namespace compactile
