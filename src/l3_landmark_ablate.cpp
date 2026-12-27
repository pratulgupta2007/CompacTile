// Exact fixed-order Layer-3 coding ablation on any serialized .ct index.
// Holds L1, L2, and tile ordering 100% byte-identical and measures exact
// serialized L3 disk bytes (landmark table + self-delimiting stream) vs:
//   1. Raw (hap_bits + pos_bits) per occurrence
//   2. Per-orientation sorted Elias-Gamma delta coding
//   3. Per-orientation sorted optimal per-slice Golomb-Rice (6-bit k, exact)
//   4. Per-orientation sorted Elias-Fano (exact bit count)
// Also reports Mode-0 / Mode-1 / Mode-2 breakdown from audit_layer3().
#include "compactile.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace compactile;

static inline U32 bit_width_u64(U64 x) {
    if (x == 0) return 0;
    return 64u - U32(__builtin_clzll(x));
}

static inline U64 elias_gamma1_bits(U64 v) {
    U32 bw = bit_width_u64(v);
    return U64(2u * (bw - 1u) + 1u);
}

struct SliceCosts {
    U64 raw_bits = 0;
    U64 gamma_bits_tot = 0;
    U64 rice_bits = 0;
    U64 ef_bits = 0;
};

static void accumulate_orient_slice(const std::vector<U64>& keys, U32 key_bits, SliceCosts& sc) {
    if (keys.empty()) return;
    const size_t n = keys.size();
    sc.raw_bits += U64(n) * U64(key_bits);
    sc.gamma_bits_tot += key_bits;
    sc.rice_bits += key_bits;

    if (n > 1) {
        std::vector<U64> dm1(n - 1);
        U64 max_dm1 = 0;
        for (size_t i = 1; i < n; ++i) {
            if (keys[i] <= keys[i - 1]) {
                throw std::runtime_error("non-strictly-increasing key in orientation slice");
            }
            U64 d = keys[i] - keys[i - 1];
            sc.gamma_bits_tot += elias_gamma1_bits(d);
            dm1[i - 1] = d - 1ULL;
            if (dm1[i - 1] > max_dm1) max_dm1 = dm1[i - 1];
        }
        U32 max_k = std::min<U32>(63u, bit_width_u64(max_dm1));
        U64 best_rice = UINT64_MAX;
        const U64 g = U64(n - 1);
        for (U32 k = 0; k <= max_k; ++k) {
            U64 base = g * U64(k + 1u);
            if (base >= best_rice) break;
            U64 tot = base;
            for (U64 v : dm1) {
                tot += (v >> k);
                if (tot >= best_rice) break;
            }
            if (tot < best_rice) best_rice = tot;
        }
        sc.rice_bits += 6ULL + best_rice;
    }

    if (n == 1) {
        sc.ef_bits += key_bits;
    } else {
        U64 U = keys.back() - keys.front();
        U32 l = 0;
        if (U >= U64(n)) l = bit_width_u64(U / U64(n)) - 1u;
        U64 ef = U64(key_bits) + 6ULL + U64(n) * U64(l) + U64(n) + (U >> l);
        sc.ef_bits += std::min<U64>(ef, U64(n) * U64(key_bits));
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s <index.ct>\n", argv[0]);
        return 2;
    }
    const std::string path = argv[1];
    CompacTile ct;
    ct.load(path);
    const U64 disk_bytes = std::filesystem::file_size(path);

    U64 l3_anc_disk = sizeof(U64);
    if (ct.M > 0) {
        U64 max_ak = 0;
        for (U32 a = 0; a < ct.M; ++a) max_ak = std::max(max_ak, ct.anc_starts[a + 1] - ct.anc_starts[a]);
        PackedWords64 akp;
        akp.allocate(ct.M, bits_for(max_ak));
        l3_anc_disk += sizeof(U32) + sizeof(U64) + akp.words.size() * sizeof(U64);
        l3_anc_disk += sizeof(U32) + sizeof(U64) + ct.anc_tab.words.size() * sizeof(U64);
        CladeBitWriter ltw;
        for (U32 a = 0; a < ct.M; ++a) ltw.put_gamma(ct.anc_tile_start[a + 1] - ct.anc_tile_start[a]);
        ltw.trim_to_exact(2);
        l3_anc_disk += sizeof(U64) + ltw.words.size() * sizeof(U64);
    }
    U64 l3_stream_disk = sizeof(U64) + sizeof(U64) + ct.stream.size() * sizeof(U64);
    U64 l3_total_disk = l3_anc_disk + l3_stream_disk;
    U64 l1_l2_hdr_disk = disk_bytes - l3_total_disk;

    const Layer3Audit aud = ct.audit_layer3();
    const U32 key_bits = ct.hap_bits + ct.pos_bits;

    SliceCosts sc{};
    U64 total_occ = 0;
    std::vector<U64> k0, k1;
    for (U32 t = 0; t < ct.n_tiles; ++t) {
        k0.clear();
        k1.clear();
        ct.for_each_tile_slices(
            t, 0, 0,
            [&](U32 h, int64_t p) { k0.push_back((U64(h) << ct.pos_bits) | U64(p)); },
            [&](U32 h, int64_t p) { k1.push_back((U64(h) << ct.pos_bits) | U64(p)); }
        );
        U64 n_occ = U64(k0.size() + k1.size());
        total_occ += n_occ;
        U32 split_bits = bit_width_u64(n_occ);
        sc.raw_bits += split_bits;
        sc.gamma_bits_tot += split_bits;
        sc.rice_bits += split_bits;
        sc.ef_bits += split_bits;

        if (!k0.empty()) { std::sort(k0.begin(), k0.end()); accumulate_orient_slice(k0, key_bits, sc); }
        if (!k1.empty()) { std::sort(k1.begin(), k1.end()); accumulate_orient_slice(k1, key_bits, sc); }
    }
    if (total_occ != aud.total_occ) throw std::runtime_error("decoded total_occ != audit_layer3 total_occ");

    auto bits_to_bytes = [](U64 b) -> U64 { return (b + 7ULL) / 8ULL; };
    const U64 raw_B = bits_to_bytes(sc.raw_bits) + 24ULL;
    const U64 gamma_B = bits_to_bytes(sc.gamma_bits_tot) + 24ULL;
    const U64 rice_B = bits_to_bytes(sc.rice_bits) + 24ULL;
    const U64 ef_B = bits_to_bytes(sc.ef_bits) + 24ULL;

    std::printf(
        "{\"path\":\"%s\",\"n_runs\":%u,\"n_tiles\":%u,\"M\":%u,\"anc_rows\":%llu,"
        "\"hap_bits\":%u,\"pos_bits\":%u,\"total_occ\":%llu,"
        "\"disk_B\":%llu,\"l1_l2_hdr_B\":%llu,"
        "\"l3_disk_B\":%llu,\"l3_anc_disk_B\":%llu,\"l3_stream_disk_B\":%llu,"
        "\"l3_bits_per_occ\":%.4f,"
        "\"raw_l3_B\":%llu,\"raw_ratio_l3\":%.3f,\"raw_total_disk_B\":%llu,\"raw_ratio_total\":%.3f,"
        "\"gamma_l3_B\":%llu,\"gamma_ratio_l3\":%.3f,\"gamma_total_disk_B\":%llu,\"gamma_ratio_total\":%.3f,"
        "\"rice_l3_B\":%llu,\"rice_ratio_l3\":%.3f,\"rice_total_disk_B\":%llu,\"rice_ratio_total\":%.3f,"
        "\"ef_l3_B\":%llu,\"ef_ratio_l3\":%.3f,\"ef_total_disk_B\":%llu,\"ef_ratio_total\":%.3f,"
        "\"m0_occ\":%llu,\"m1_occ\":%llu,\"m2_occ\":%llu}\n",
        path.c_str(), ct.n_runs, ct.n_tiles, ct.M, (unsigned long long)ct.anc_tab.count,
        ct.hap_bits, ct.pos_bits, (unsigned long long)total_occ,
        (unsigned long long)disk_bytes, (unsigned long long)l1_l2_hdr_disk,
        (unsigned long long)l3_total_disk, (unsigned long long)l3_anc_disk, (unsigned long long)l3_stream_disk,
        (8.0 * double(l3_total_disk)) / std::max<double>(1.0, double(total_occ)),
        (unsigned long long)raw_B, double(raw_B) / double(l3_total_disk),
        (unsigned long long)(l1_l2_hdr_disk + raw_B), double(l1_l2_hdr_disk + raw_B) / double(disk_bytes),
        (unsigned long long)gamma_B, double(gamma_B) / double(l3_total_disk),
        (unsigned long long)(l1_l2_hdr_disk + gamma_B), double(l1_l2_hdr_disk + gamma_B) / double(disk_bytes),
        (unsigned long long)rice_B, double(rice_B) / double(l3_total_disk),
        (unsigned long long)(l1_l2_hdr_disk + rice_B), double(l1_l2_hdr_disk + rice_B) / double(disk_bytes),
        (unsigned long long)ef_B, double(ef_B) / double(l3_total_disk),
        (unsigned long long)(l1_l2_hdr_disk + ef_B), double(l1_l2_hdr_disk + ef_B) / double(disk_bytes),
        (unsigned long long)aud.mode0_occ,
        (unsigned long long)(aud.mode1_run_occ + aud.mode1_fb_occ),
        (unsigned long long)aud.mode2_occ
    );
    return 0;
}
