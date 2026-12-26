// Large-scale checks with the shipped header (results archived in results/):
//   locality <trials> <seed>  : Theorem 1(iii) on primary and final cuts, with bisection forced at r = 150 and 400
//   roundtrip <fa> <idx> <nq> <threads> : build, save, load, and compare sorted Locate hits on nq random present k-mers
#include "compactile.hpp"
#include <cstdio>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace compactile;

static const char* ACGT = "ACGT";
struct Res { uint64_t n = 0, prim_ok = 0, fin_cond = 0, fin_ok = 0, fin_bis = 0, fin_bis_ok = 0; uint64_t max_prop = 0; };

// keep cuts strictly outside the edit window, mapping run-1 coordinates to run-2 coordinates
static std::vector<int64_t> outside(const std::vector<U32>& c, int64_t lo, int64_t hi1, int64_t shift) {
    std::vector<int64_t> o;
    for (U32 g : c) { if (int64_t(g) <= lo) o.push_back(g); else if (int64_t(g) >= hi1) o.push_back(int64_t(g) + shift); }
    return o;
}

static void one(std::mt19937_64& rng, U32 L, U32 r, int cls, Res& R) {
    const U32 k = 31, s = 16;
    std::string a(L, 'A');
    if (cls == 1) { std::string m(37, 'A'); for (char& c : m) c = ACGT[rng() & 3]; for (U32 i = 0; i < L; ++i) a[i] = m[i % 37]; }
    else if (cls == 2) { std::string m(171, 'A'); for (char& c : m) c = ACGT[rng() & 3]; for (U32 i = 0; i < L; ++i) a[i] = m[i % 171]; if (rng() & 1) for (int t = 0; t < 5; ++t) a[rng() % L] = ACGT[rng() & 3]; }
    else for (char& c : a) c = ACGT[rng() & 3];
    U32 p = L / 4 + U32(rng() % (L / 2));
    U32 d = U32(rng() % 21), ins = U32(rng() % 21);
    if (d == 0 && ins == 0) ins = 1;
    std::string rep(ins, 'A'); for (char& c : rep) c = ACGT[rng() & 3];
    std::string b = a.substr(0, p) + rep + a.substr(p + d);
    std::vector<U32> p1, f1, p2, f2;
    CompacTile::slt_cuts_on_run(a, k, r, p1, f1);
    CompacTile::slt_cuts_on_run(b, k, r, p2, f2);
    const int64_t shift = int64_t(ins) - int64_t(d);
    const int64_t lo = int64_t(p) - int64_t(r + s / 2);
    const int64_t hi1 = int64_t(p + d + r + s / 2), hi2 = int64_t(p + ins + r + s / 2);
    ++R.n;
    // primary cuts: exact statement of Theorem 1(iii); sentinels near the run ends are outside the window by construction
    auto o1 = outside(p1, lo, hi1, shift), o2 = outside(p2, lo, hi2, 0);
    if (o1 == o2) ++R.prim_ok;
    // final cuts: theorem applies when no primary interval touching the window exceeds SLT_M in either run
    auto touches_long = [&](const std::vector<U32>& pc, int64_t hi) {
        for (size_t i = 0; i + 1 < pc.size(); ++i)
            if (int64_t(pc[i + 1]) > lo && int64_t(pc[i]) < hi && pc[i + 1] - pc[i] > CompacTile::SLT_M) return true;
        return false;
    };
    bool bis = touches_long(p1, hi1) || touches_long(p2, hi2);
    auto q1 = outside(f1, lo, hi1, shift), q2 = outside(f2, lo, hi2, 0);
    bool ok = (q1 == q2);
    if (!bis) { ++R.fin_cond; if (ok) ++R.fin_ok; }
    else {
        ++R.fin_bis; if (ok) ++R.fin_bis_ok;
        else {  // how far from the edit window do final cuts differ?
            std::vector<int64_t> x; std::set_symmetric_difference(q1.begin(), q1.end(), q2.begin(), q2.end(), std::back_inserter(x));
            for (int64_t g : x) { uint64_t dist = uint64_t(g <= lo ? lo - g : g - hi2); if (dist > R.max_prop) R.max_prop = dist; }
        }
    }
}

int main(int argc, char** argv) {
    std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "locality") {
        uint64_t T = std::stoull(argv[2]); std::mt19937_64 rng(std::stoull(argv[3]));
        struct Cfg { const char* name; U32 L, r; int cls; };
        Cfg cfgs[] = {{"random_600_r23", 600, 23, 0}, {"random_20k_r23", 20000, 23, 0}, {"period37_5k_r23", 5000, 23, 1},
                      {"alpha171_5k_r23", 5000, 23, 2}, {"random_20k_r150", 20000, 150, 0}, {"random_20k_r400", 20000, 400, 0}};
        int fails = 0;
        for (auto& c : cfgs) {
            Res R;
            for (uint64_t t = 0; t < T; ++t) one(rng, c.L, c.r, c.cls, R);
            std::printf("{\"case\":\"%s\",\"edits\":%llu,\"primary_ok\":%llu,\"final_theorem_cases\":%llu,\"final_theorem_ok\":%llu,"
                        "\"bisection_cases\":%llu,\"bisection_still_local\":%llu,\"bisection_max_propagation_bp\":%llu}\n",
                        c.name, (unsigned long long)R.n, (unsigned long long)R.prim_ok, (unsigned long long)R.fin_cond,
                        (unsigned long long)R.fin_ok, (unsigned long long)R.fin_bis, (unsigned long long)R.fin_bis_ok, (unsigned long long)R.max_prop);
            if (R.prim_ok != R.n || R.fin_ok != R.fin_cond) ++fails;
        }
        std::printf("{\"LOCALITY_RESULT\":\"%s\"}\n", fails ? "FAIL" : "PASS");
        return fails ? 1 : 0;
    }
    if (mode == "roundtrip") {
        std::string fa = argv[2], ip = argv[3]; size_t nq = std::stoul(argv[4]); int thr = std::stoi(argv[5]);
#ifdef _OPENMP
        omp_set_num_threads(thr);
#endif
        Config cfg; cfg.num_threads = U32(thr);
        CompacTile A; A.cfg = cfg;
        A.build_from_fasta(fa);
        size_t disk = A.save(ip);
        CompacTile B; B.load(ip);
        // queries: random present k-mers read from the FASTA
        std::ifstream in(fa); std::string line, seq; std::vector<std::string> recs; uint64_t bases = 0;
        while (std::getline(in, line)) { if (!line.empty() && line[0] == '>') { if (!seq.empty()) recs.push_back(std::move(seq)); seq.clear(); } else seq += line; }
        if (!seq.empty()) recs.push_back(std::move(seq));
        for (auto& r : recs) bases += r.size();
        std::mt19937_64 rng(7); uint64_t mism = 0, hits = 0, done = 0; const uint64_t mask = (1ULL << 62) - 1;
        FastRawBuf<Hit> ba, bb;
        while (done < nq) {
            auto& r = recs[rng() % recs.size()];
            if (r.size() < 31) continue;
            uint64_t p = rng() % (r.size() - 31 + 1), q = 0; bool ok = true;
            for (int j = 0; j < 31; ++j) { int b = base4_safe(r[p + j]); if (b < 0) { ok = false; break; } q = ((q << 2) | uint64_t(b)) & mask; }
            if (!ok) continue;
            ba.clear(); bb.clear(); A.find_both(q, ba); B.find_both(q, bb);
            std::vector<std::tuple<uint64_t, uint64_t, uint64_t>> va, vb;
            for (size_t i = 0; i < ba.len; ++i) va.emplace_back(ba.data[i][0], ba.data[i][1], ba.data[i][2]);
            for (size_t i = 0; i < bb.len; ++i) vb.emplace_back(bb.data[i][0], bb.data[i][1], bb.data[i][2]);
            std::sort(va.begin(), va.end()); std::sort(vb.begin(), vb.end());
            if (va != vb || va.empty()) ++mism;
            hits += va.size(); ++done;
        }
        std::printf("{\"ROUNDTRIP\":\"%s\",\"input_gbp\":%.3f,\"disk_bytes\":%zu,\"queries\":%llu,\"hits\":%llu,\"mismatched_or_empty\":%llu}\n",
                    mism ? "FAIL" : "PASS", bases / 1e9, disk, (unsigned long long)done, (unsigned long long)hits, (unsigned long long)mism);
        return mism ? 1 : 0;
    }
    std::fprintf(stderr, "usage: locality <trials> <seed> | roundtrip <fa> <idx> <nq> <threads>\n");
    return 2;
}
