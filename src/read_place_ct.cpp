// CompacTile Chromosome-Scale Seed-and-Vote Read Placement Harness
// Uses identical seeding (step, k=31), occurrence cap F_max, vote-table semantics,
// and 64-bit PLACE_DIGEST as src/read_place_mover.cpp.
#include "compactile.hpp"
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using namespace compactile;
using Clock = std::chrono::steady_clock;

static double now_s() { return std::chrono::duration<double>(Clock::now().time_since_epoch()).count(); }

static double vmrss_mib() {
    std::ifstream f("/proc/self/status");
    std::string ln;
    while (std::getline(f, ln)) {
        if (ln.rfind("VmHWM:", 0) == 0) {
            size_t i = 6;
            while (i < ln.size() && (ln[i] == ' ' || ln[i] == '\t')) ++i;
            return std::stod(ln.substr(i)) / 1024.0;
        }
    }
    return 0.0;
}

static inline U64 mix_step(U64 acc, U64 x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return (acc ^ x) * 1099511628211ULL;
}

struct ReadRec {
    std::string hdr;
    std::string seq;
    int32_t true_h = -1;
    int64_t true_pos = -1;
    int32_t true_st = -1;
};

static std::vector<ReadRec> load_reads_fa(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open reads: " + path);
    std::vector<ReadRec> out;
    std::string ln, hdr, seq;
    auto flush = [&]() {
        if (seq.empty()) return;
        ReadRec r;
        r.hdr = hdr;
        r.seq = seq;
        auto parse_kv = [&](const char* key) -> int64_t {
            size_t p = hdr.find(key);
            if (p == std::string::npos) return -1;
            return std::stoll(hdr.substr(p + std::strlen(key)));
        };
        r.true_h = int32_t(parse_kv("h="));
        r.true_pos = parse_kv("pos=");
        r.true_st = int32_t(parse_kv("st="));
        out.push_back(std::move(r));
        seq.clear();
    };
    while (std::getline(f, ln)) {
        if (!ln.empty() && ln.back() == '\r') ln.pop_back();
        if (ln.empty()) continue;
        if (ln[0] == '>') { flush(); hdr = ln.substr(1); }
        else seq += ln;
    }
    flush();
    return out;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s <idx.ct> <reads.fa> <step> <fmax> [reps=3] [--nogroup] [--band-shift B]\n", argv[0]);
        return 2;
    }
    std::string idx_p = argv[1], rd_p = argv[2];
    U32 step = U32(std::stoul(argv[3]));
    U64 fmax = std::stoull(argv[4]);
    if (step == 0 || fmax == 0) {
        std::fprintf(stderr, "Error: step and fmax must be > 0\n");
        return 2;
    }
    int reps = 3;
    bool nogroup = false;
    U32 band_shift = 0;
    for (int i = 5; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--nogroup") nogroup = true;
        else if (a == "--band-shift" && i + 1 < argc) band_shift = U32(std::stoul(argv[++i]));
        else reps = std::max(1, std::stoi(a));
    }

    double t0 = now_s();
    CompacTile idx;
    idx.load(idx_p);
    double load_s = now_s() - t0;
    auto reads = load_reads_fa(rd_p);

    struct VoteTab {
        std::vector<U64> keys;
        std::vector<U32> vals;
        std::vector<U32> touched;
        U64 mask = 0;
        void init(size_t cap_pow2) {
            keys.assign(cap_pow2, UINT64_MAX);
            vals.assign(cap_pow2, 0u);
            touched.reserve(4096);
            mask = cap_pow2 - 1u;
        }
        void grow() {
            size_t ncap = keys.size() * 2;
            std::vector<U64> nk(ncap, UINT64_MAX);
            std::vector<U32> nv(ncap, 0u);
            U64 nm = ncap - 1u;
            std::vector<U32> nt;
            nt.reserve(touched.size());
            for (U32 idx_s : touched) {
                U64 k = keys[idx_s];
                U32 v = vals[idx_s];
                size_t p = size_t(mix64(k)) & size_t(nm);
                while (nk[p] != UINT64_MAX) p = (p + 1) & size_t(nm);
                nk[p] = k; nv[p] = v;
                nt.push_back(U32(p));
            }
            keys.swap(nk); vals.swap(nv); touched.swap(nt); mask = nm;
        }
        inline void add(U64 k, U32 w) {
            if ((touched.size() + 1) * 2 >= keys.size()) grow();
            size_t p = size_t(mix64(k)) & size_t(mask);
            while (keys[p] != UINT64_MAX && keys[p] != k) p = (p + 1) & size_t(mask);
            if (keys[p] == UINT64_MAX) { keys[p] = k; vals[p] = w; touched.push_back(U32(p)); }
            else vals[p] += w;
        }
        inline void clear() {
            for (U32 p : touched) { keys[p] = UINT64_MAX; vals[p] = 0u; }
            touched.clear();
        }
    };

    VoteTab vt;
    vt.init(1u << 16);
    std::vector<TileHit> scratch_th;
    FastRawBuf<Hit> ungrp_buf;
    constexpr int64_t DIAG_BIAS = (1LL << 30);
    const U32 klen = idx.cfg.k_min;
    const U64 kmask = (klen == 32u) ? ~0ULL : ((1ULL << (2u * klen)) - 1ULL);

    const int64_t pos_tol = (band_shift == 0) ? 32LL : int64_t(1LL << band_shift);
    auto add_vote = [&](U32 h, int64_t diag, U32 st, U32 w) {
        if (band_shift == 0) {
            vt.add(pack_vote_key(h, diag, st, DIAG_BIAS), w);
        } else {
            int64_t b = diag + DIAG_BIAS;
            U32 b0 = U32((b >> band_shift) << 1);
            U32 b1 = U32((((b + (1LL << (band_shift - 1))) >> band_shift) << 1) | 1LL);
            vt.add((U64(h) << 33) | (U64(b0) << 1) | U64(st & 1u), w);
            vt.add((U64(h) << 33) | (U64(b1) << 1) | U64(st & 1u), w);
        }
    };
    auto decode_key_pos = [&](U64 k) -> int64_t {
        U32 raw = U32((k >> 1) & 0xFFFFFFFFULL);
        if (band_shift == 0) return int64_t(raw) - DIAG_BIAS;
        U32 grid = raw & 1u;
        int64_t bbin = int64_t(raw >> 1);
        int64_t half = 1LL << (band_shift - 1);
        return (bbin << band_shift) + (grid ? 0LL : half) - DIAG_BIAS;
    };

    auto run_once = [&](bool collect_stats, double& elapsed_s, U64& digest,
                        U64& placed_ge1, U64& placed_ge3, U64& placed_ge5,
                        U64& det_top1_hap, U64& strict_uniq_hap, U64& strict_uniq_key,
                        U64& tie_le3_hap, U64& any_tie_true, U64& sum_tie_haps,
                        U64& sum_best_score, U64& total_proj, U64& total_groups) {
        double ta = now_s();
        digest = 14695981039346656037ULL;
        placed_ge1 = placed_ge3 = placed_ge5 = 0;
        det_top1_hap = strict_uniq_hap = strict_uniq_key = tie_le3_hap = any_tie_true = sum_tie_haps = 0;
        sum_best_score = total_proj = total_groups = 0;
        std::vector<U32> win_haps;

        for (const auto& rd : reads) {
            vt.clear();
            if (!nogroup) {
                idx.vote_read(rd.seq, step, fmax, scratch_th, [&](U32 h, int64_t diag, U32 st, U32 w) {
                    ++total_proj;
                    add_vote(h, diag, st, w);
                });
                total_groups += scratch_th.size();
            } else {
                U64 fw = 0;
                U32 valid = 0;
                for (size_t i = 0; i < rd.seq.size(); ++i) {
                    int b = base4_safe(rd.seq[i]);
                    if (b < 0) { valid = 0; fw = 0; continue; }
                    fw = ((fw << 2) | U64(b)) & kmask;
                    if (valid < klen) ++valid;
                    if (valid < klen) continue;
                    size_t p = i + 1 - klen;
                    if (p % step != 0) continue;
                    U64 cnt = idx.count_both(fw);
                    if (cnt == 0 || cnt > fmax) continue;
                    ungrp_buf.clear();
                    idx.find_both(fw, ungrp_buf);
                    for (size_t j = 0; j < ungrp_buf.len; ++j) {
                        const Hit& h = ungrp_buf.data[j];
                        int64_t diag = h[2] ? (int64_t(h[1]) + int64_t(p)) : (int64_t(h[1]) - int64_t(p));
                        ++total_proj;
                        add_vote(h[0], diag, h[2], 1u);
                    }
                }
            }
            U32 best_sc = 0;
            U64 best_key = UINT64_MAX;
            for (U32 p : vt.touched) {
                U32 sc = vt.vals[p];
                U64 k = vt.keys[p];
                if (sc > best_sc || (sc == best_sc && k < best_key)) {
                    best_sc = sc;
                    best_key = k;
                }
            }
            if (best_sc > 0) {
                digest = mix_step(digest, (U64(best_sc) << 40) ^ best_key);
                if (collect_stats) {
                    ++placed_ge1;
                    if (best_sc >= 3u) ++placed_ge3;
                    if (best_sc >= 5u) ++placed_ge5;
                    sum_best_score += best_sc;
                    U32 n_max_keys = 0;
                    win_haps.clear();
                    bool hit_tie = false;
                    for (U32 p : vt.touched) {
                        if (vt.vals[p] == best_sc) {
                            ++n_max_keys;
                            U64 k = vt.keys[p];
                            U32 th = U32(k >> 33);
                            win_haps.push_back(th);
                            if (rd.true_h >= 0 && !hit_tie) {
                                int64_t tpos = decode_key_pos(k);
                                U32 tst = U32(k & 1ULL);
                                if (int32_t(th) == rd.true_h && int32_t(tst) == rd.true_st && std::llabs(tpos - rd.true_pos) <= pos_tol) {
                                    hit_tie = true;
                                }
                            }
                        }
                    }
                    std::sort(win_haps.begin(), win_haps.end());
                    win_haps.erase(std::unique(win_haps.begin(), win_haps.end()), win_haps.end());
                    U32 n_win_haps = U32(win_haps.size());
                    sum_tie_haps += n_win_haps;
                    if (rd.true_h >= 0) {
                        U32 bh = U32(best_key >> 33);
                        int64_t bpos = decode_key_pos(best_key);
                        U32 bst = U32(best_key & 1ULL);
                        bool det_ok = (int32_t(bh) == rd.true_h && int32_t(bst) == rd.true_st && std::llabs(bpos - rd.true_pos) <= pos_tol);
                        if (det_ok) ++det_top1_hap;
                        if (hit_tie) {
                            ++any_tie_true;
                            if (n_win_haps == 1u) ++strict_uniq_hap;
                            if (n_max_keys == 1u) ++strict_uniq_key;
                            if (n_win_haps <= 3u) ++tie_le3_hap;
                        }
                    }
                }
            } else {
                digest = mix_step(digest, 0ULL);
            }
        }
        elapsed_s = now_s() - ta;
    };

    double e0 = 0; U64 dig0 = 0, g1 = 0, g3 = 0, g5 = 0, dh = 0, suh = 0, suk = 0, tl3 = 0, at = 0, sth = 0, sbs = 0, tp = 0, tg = 0;
    run_once(true, e0, dig0, g1, g3, g5, dh, suh, suk, tl3, at, sth, sbs, tp, tg);
    std::vector<double> ts;
    for (int r = 0; r < reps; ++r) {
        double er = 0; U64 dr = 0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12;
        run_once(false, er, dr, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12);
        if (dr != dig0) { std::fprintf(stderr, "NON-DETERMINISTIC PLACE_DIGEST!\n"); return 3; }
        ts.push_back(er);
    }
    std::sort(ts.begin(), ts.end());
    double med = ts[ts.size() / 2];
    double nr = std::max<double>(1.0, double(reads.size()));
    std::printf("{\"engine\":\"%s\",\"reads\":%zu,\"step\":%u,\"fmax\":%llu,\"nogroup\":%d,\"band_shift\":%u,"
                "\"load_s\":%.4f,\"vote_s\":%.4f,\"us_per_read\":%.3f,\"reads_per_s\":%.1f,"
                "\"peak_hwm_mib\":%.2f,\"placed_ge1_pct\":%.2f,\"placed_ge3_pct\":%.2f,\"placed_ge5_pct\":%.2f,"
                "\"mean_top1_score\":%.3f,\"mean_tie_haps\":%.2f,"
                "\"det_top1_pct\":%.2f,\"strict_uniq_hap_pct\":%.2f,\"strict_uniq_key_pct\":%.2f,"
                "\"tie_le3_pct\":%.2f,\"true_hap_tie_pct\":%.2f,"
                "\"proj_ops\":%llu,\"groups\":%llu,\"place_digest\":\"0x%llx\"}\n",
                nogroup ? "compactile_nogroup" : "compactile",
                reads.size(), step, (unsigned long long)fmax, nogroup ? 1 : 0, band_shift,
                load_s, med, med * 1e6 / nr, nr / std::max(1e-9, med),
                vmrss_mib(), 100.0 * double(g1) / nr, 100.0 * double(g3) / nr, 100.0 * double(g5) / nr,
                double(sbs) / nr, g1 ? double(sth) / double(g1) : 0.0,
                100.0 * double(dh) / nr, 100.0 * double(suh) / nr, 100.0 * double(suk) / nr,
                100.0 * double(tl3) / nr, 100.0 * double(at) / nr,
                (unsigned long long)tp, (unsigned long long)tg, (unsigned long long)dig0);
    return 0;
}
