// Unitig-vs-SLT ablation on the CURRENT CompacTile encoder.
// The only change between the two indexes is where tiles are cut:
//   slt  : the released LP-SLT cuts (no hook)
//   cdbg : cuts at node-centric compacted de Bruijn graph unitig boundaries over ALL input haplotypes
//          (break between consecutive k-mers x_i, x_{i+1} iff outdeg(x_i) != 1 or indeg(x_{i+1}) != 1),
//          then the same SLT_M=244 bisection the released code applies to long spans.
// Layer 1/2/3 encoders, landmark selection, ordering and serialization are untouched.
#define COMPACTILE_CUT_HOOK 1
#include "compactile.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <random>
#include <omp.h>
using namespace compactile;

static uint64_t* KEYS = nullptr;
static uint8_t* VALS = nullptr;
static uint64_t CAPM = 0;
static constexpr uint64_t EMPTY = ~0ULL;
static uint32_t K = 31;
static std::atomic<uint64_t> g_prim_occ{0}, g_fin_occ{0}, g_missing{0}, g_selfloop{0};

static inline uint64_t umix64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
}
static inline uint64_t ins(uint64_t k, uint64_t& newc) {
    uint64_t i = umix64(k) & CAPM;
    for (;;) {
        uint64_t cur = __atomic_load_n(&KEYS[i], __ATOMIC_ACQUIRE);
        if (cur == k) return i;
        if (cur == EMPTY) {
            uint64_t exp = EMPTY;
            if (__atomic_compare_exchange_n(&KEYS[i], &exp, k, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) { ++newc; return i; }
            if (exp == k) return i;
        }
        i = (i + 1) & CAPM;
    }
}
static inline uint64_t fnd(uint64_t k) {
    uint64_t i = umix64(k) & CAPM;
    for (;;) {
        uint64_t cur = KEYS[i];
        if (cur == k) return i;
        if (cur == EMPTY) return EMPTY;
        i = (i + 1) & CAPM;
    }
}
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

template <class F> static void for_each_record(const std::string& fa, F&& f) {
    std::ifstream in(fa);
    if (!in) throw std::runtime_error("cannot open " + fa);
    std::string line, seq;
    bool have = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') { if (have) f(seq); seq.clear(); have = true; }
        else seq += line;
    }
    if (have) f(seq);
}

// bits 0..3: canonical node's right-side successor bases; bits 4..7: left-side predecessor bases
static uint64_t pass1(const std::string& fa) {
    const uint64_t mask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1);
    const uint32_t sh = 2 * (K - 1);
    uint64_t total_new = 0, nrec = 0;
    for_each_record(fa, [&](const std::string& s) {
        struct Job { uint64_t rb, L, i0, i1; };
        std::vector<Job> jobs;
        const uint64_t SL = s.size();
        uint64_t idx = 0;
        while (idx < SL) {
            while (idx < SL && base4_safe(s[idx]) < 0) ++idx;
            uint64_t rb = idx;
            while (idx < SL && base4_safe(s[idx]) >= 0) ++idx;
            uint64_t L = idx - rb;
            if (L < K) continue;
            uint64_t n = L - K + 1;
            for (uint64_t a = 0; a < n; a += (1u << 20)) jobs.push_back({rb, L, a, std::min(n, a + (1u << 20))});
        }
        uint64_t newc = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : newc)
        for (size_t j = 0; j < jobs.size(); ++j) {
            const Job jb = jobs[j];
            const char* r = s.data() + jb.rb;
            uint64_t fw = 0, rc = 0;
            for (uint32_t t = 0; t + 1 < K; ++t) {
                uint64_t b = uint64_t(base4_safe(r[jb.i0 + t]));
                fw = ((fw << 2) | b) & mask; rc = (rc >> 2) | ((3ULL ^ b) << sh);
            }
            for (uint64_t i = jb.i0; i < jb.i1; ++i) {
                uint64_t b = uint64_t(base4_safe(r[i + K - 1]));
                fw = ((fw << 2) | b) & mask; rc = (rc >> 2) | ((3ULL ^ b) << sh);
                const bool isf = fw < rc;
                const uint64_t c = isf ? fw : rc;
                uint8_t bits = 0;
                if (i + K < jb.L) { uint32_t nb = uint32_t(base4_safe(r[i + K])); bits |= isf ? uint8_t(1u << nb) : uint8_t(1u << (4 + (3 ^ nb))); }
                if (i > 0) { uint32_t pb = uint32_t(base4_safe(r[i - 1])); bits |= isf ? uint8_t(1u << (4 + pb)) : uint8_t(1u << (3 ^ pb)); }
                uint64_t slot = ins(c, newc);
                if ((__atomic_load_n(&VALS[slot], __ATOMIC_RELAXED) & bits) != bits) __atomic_fetch_or(&VALS[slot], bits, __ATOMIC_RELAXED);
            }
        }
        total_new += newc;
        ++nrec;
        if (double(total_new) > 0.80 * double(CAPM + 1)) throw std::runtime_error("hash table over 80% full; raise log2cap");
        if (nrec % 50 == 0) std::fprintf(stderr, "pass1 rec=%llu distinct_kmers=%llu\n", (unsigned long long)nrec, (unsigned long long)total_new);
    });
    return total_new;
}

static void split_long(const uint8_t* b4, uint32_t a, uint32_t b, std::vector<uint32_t>& out) {  // identical to CompacTile::split_long_span
    uint32_t len = b - a;
    if (len <= CompacTile::SLT_M) return;
    uint32_t mid = a + (len >> 1);
    if (len & 1u) {
        bool fwd_smaller = false;
        for (uint32_t i = 0; i < len; ++i) {
            uint32_t f = b4[a + i], rv = 3u ^ b4[a + len - 1 - i];
            if (f != rv) { fwd_smaller = (f < rv); break; }
        }
        mid = fwd_smaller ? (a + (len >> 1)) : (a + (len >> 1) + 1);
    }
    split_long(b4, a, mid, out);
    out.push_back(mid);
    split_long(b4, mid, b, out);
}

static void unitig_cuts(const uint8_t* b4, uint32_t L, uint32_t k, std::vector<uint32_t>& prim, std::vector<uint32_t>& fin) {
    const uint32_t h = (k - 1) / 2;
    const uint64_t mask = ((1ULL << (2 * k)) - 1);
    const uint32_t sh = 2 * (k - 1);
    prim.push_back(h);
    uint64_t fw = 0, rc = 0, prev_c = EMPTY;
    int prev_out = -1;
    uint64_t miss = 0, selfl = 0;
    for (uint32_t t = 0; t + 1 < k; ++t) { fw = ((fw << 2) | b4[t]) & mask; rc = (rc >> 2) | (uint64_t(3u ^ b4[t]) << sh); }
    for (uint32_t i = 0; i + k <= L; ++i) {
        uint64_t b = b4[i + k - 1];
        fw = ((fw << 2) | b) & mask; rc = (rc >> 2) | ((3ULL ^ b) << sh);
        const bool isf = fw < rc;
        const uint64_t c = isf ? fw : rc;
        uint64_t slot = fnd(c);
        int outd = 2, ind = 2;
        if (slot == EMPTY) ++miss;
        else {
            uint8_t v = VALS[slot];
            int r = std::popcount(unsigned(v & 15u)), l = std::popcount(unsigned(v >> 4));
            outd = isf ? r : l; ind = isf ? l : r;
        }
        if (i > 0) {
            bool brk = (prev_out != 1) || (ind != 1);
            if (!brk && c == prev_c) { brk = true; ++selfl; }
            if (brk) prim.push_back(i + h);
        }
        prev_out = outd; prev_c = c;
    }
    prim.push_back(L - h);
    fin.push_back(prim[0]);
    for (size_t i = 0; i + 1 < prim.size(); ++i) { split_long(b4, prim[i], prim[i + 1], fin); fin.push_back(prim[i + 1]); }
    g_prim_occ += prim.size() - 1; g_fin_occ += fin.size() - 1;
    if (miss) g_missing += miss;
    if (selfl) g_selfloop += selfl;
}

static void report(CompacTile& idx, const std::string& tag, size_t disk, double t_build) {
    auto br = idx.layer_breakdown();
    uint64_t occ = 0, vs = 0;
    for (U32 t = 0; t < idx.num_tiles(); ++t) { occ += idx.tile_occ_cnt(t); vs += idx.tile_valid_starts(t); }
    std::printf("{\"mode\":\"%s\",\"tiles\":%zu,\"occurrences\":%llu,\"sum_tile_kmers\":%llu,\"disk_bytes\":%zu,"
                "\"l1\":%zu,\"l2_light\":%zu,\"l2_heavy\":%zu,\"l2_leg\":%zu,\"l3_anc\":%zu,\"l3_stream\":%zu,\"build_s\":%.1f",
                tag.c_str(), idx.num_tiles(), (unsigned long long)occ, (unsigned long long)vs, disk,
                br.l1_bytes, br.l2_light_bytes, br.l2_heavy_bytes, br.l2_leg_bytes, br.l3_anc_bytes, br.l3_stream_bytes, t_build);
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    if (argc < 2) { std::fprintf(stderr, "usage: slt|cdbg <fa> <out.idx> <threads> [log2cap] | cmp <idxA> <idxB> <fa> <nq>\n"); return 2; }
    std::string mode = argv[1];
    if (mode == "slt" || mode == "cdbg") {
        std::string fa = argv[2], out = argv[3];
        int thr = std::stoi(argv[4]);
        omp_set_num_threads(thr);
        Config cfg; cfg.k_min = 31; cfg.window = 13; cfg.slt_r = 23; cfg.num_threads = U32(thr);
        K = cfg.k_min;
        uint64_t distinct = 0; double t_p1 = 0;
        if (mode == "cdbg") {
            int lg = std::stoi(argv[5]);
            uint64_t cap = 1ULL << lg; CAPM = cap - 1;
            KEYS = static_cast<uint64_t*>(std::malloc(cap * 8)); VALS = static_cast<uint8_t*>(std::calloc(cap, 1));
            if (!KEYS || !VALS) throw std::runtime_error("alloc");
#pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < cap; ++i) KEYS[i] = EMPTY;
            double t0 = now();
            distinct = pass1(fa);
            t_p1 = now() - t0;
            std::fprintf(stderr, "pass1 done: distinct canonical %u-mers=%llu in %.1fs\n", K, (unsigned long long)distinct, t_p1);
            g_cut_hook = &unitig_cuts;
        }
        CompacTile idx; idx.cfg = cfg;
        double t0 = now();
        idx.build_from_fasta(fa);
        double tb = now() - t0;
        size_t disk = idx.save(out);
        report(idx, mode, disk, tb);
        if (mode == "cdbg") {
            uint64_t d = 0; for (uint64_t i = 0; i <= CAPM; ++i) d += (KEYS[i] != EMPTY);
            std::printf(",\"distinct_kmers\":%llu,\"unitig_occ_before_cap\":%llu,\"occ_after_cap\":%llu,\"missing_lookups\":%llu,\"selfloop_breaks\":%llu,\"pass1_s\":%.1f",
                        (unsigned long long)d, (unsigned long long)g_prim_occ.load(), (unsigned long long)g_fin_occ.load(),
                        (unsigned long long)g_missing.load(), (unsigned long long)g_selfloop.load(), t_p1);
        }
        std::printf("}\n");
        return 0;
    }
    if (mode == "cmp") {
        CompacTile A, B;
        A.load(argv[2]); B.load(argv[3]);
        const uint32_t k = A.cfg.k_min;
        size_t nq = std::stoul(argv[5]);
        std::vector<uint64_t> qs;
        std::mt19937_64 rng(42);
        const uint64_t mask = (1ULL << (2 * k)) - 1;
        for_each_record(argv[4], [&](const std::string& s) {
            for (int t = 0; t < 200 && qs.size() < nq; ++t) {
                if (s.size() < k) break;
                uint64_t p = rng() % (s.size() - k + 1), q = 0; bool ok = true;
                for (uint32_t j = 0; j < k; ++j) { int b = base4_safe(s[p + j]); if (b < 0) { ok = false; break; } q = ((q << 2) | uint64_t(b)) & mask; }
                if (ok) qs.push_back(q);
            }
        });
        FastRawBuf<Hit> ba, bb;
        uint64_t mism = 0, hits = 0;
        auto key = [](const Hit& x) { return std::tuple<uint64_t, uint64_t, uint64_t>(x[0], x[1], x[2]); };
        for (uint64_t q : qs) {
            ba.clear(); bb.clear();
            A.find_both(q, ba); B.find_both(q, bb);
            std::vector<Hit> va(ba.data, ba.data + ba.len), vb(bb.data, bb.data + bb.len);
            auto lt = [&](const Hit& x, const Hit& y) { return key(x) < key(y); };
            std::sort(va.begin(), va.end(), lt); std::sort(vb.begin(), vb.end(), lt);
            bool eq = va.size() == vb.size();
            for (size_t i = 0; eq && i < va.size(); ++i) eq = key(va[i]) == key(vb[i]);
            if (!eq) ++mism;
            hits += va.size();
        }
        std::printf("{\"cmp_queries\":%zu,\"hits\":%llu,\"mismatched_queries\":%llu}\n", qs.size(), (unsigned long long)hits, (unsigned long long)mism);
        return 0;
    }
    return 2;
}
