// Move-r (locate-move / locate-rlzsa) Seed-and-Vote Read Placement Harness
// Exact same seeding (step, k=31), occurrence cap F_max, L2-resident page mapper,
// and bit-identical 64-bit PLACE_DIGEST as src/read_place_ct.cpp.
#ifndef MOVER_SUPPORT_MODE
#define MOVER_SUPPORT_MODE _locate_move
#endif
#include <move_r/move_r.hpp>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U32 = uint32_t;
using U64 = uint64_t;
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

static inline U64 mix64(U64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline U64 mix_step(U64 acc, U64 x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return (acc ^ x) * 1099511628211ULL;
}

static inline U64 pack_vote_key(U32 h, int64_t diag, U32 strand, int64_t diag_bias = (1LL << 30)) {
    return (U64(h) << 33) | (U64(U32(diag + diag_bias)) << 1) | U64(strand & 1u);
}

static inline int base4_safe(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static std::string rc_str(std::string_view s) {
    std::string r(s.size(), 'A');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        r[i] = (c == 'A' || c == 'a') ? 'T' : (c == 'C' || c == 'c') ? 'G' : (c == 'G' || c == 'g') ? 'C' : 'A';
    }
    return r;
}

struct ReadRec {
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
        std::fprintf(stderr, "Usage: %s <mover.idx> <reads.fa> <step> <fmax> [reps=1] [--band-shift B]\n", argv[0]);
        return 2;
    }
    std::string idx_p = argv[1], rd_p = argv[2];
    U32 step = U32(std::stoul(argv[3]));
    U64 fmax = std::stoull(argv[4]);
    if (step == 0 || fmax == 0) {
        std::fprintf(stderr, "Error: step and fmax must be > 0\n");
        return 2;
    }
    int reps = 1;
    U32 band_shift = 0;
    for (int i = 5; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--band-shift" && i + 1 < argc) band_shift = U32(std::stoul(argv[++i]));
        else reps = std::max(1, std::stoi(a));
    }

    double t0 = now_s();
    move_r<MOVER_SUPPORT_MODE> index;
    {
        std::ifstream io(idx_p, std::ios::binary);
        io.exceptions(std::ios::badbit | std::ios::failbit);
        index.load(io);
    }
    std::vector<U64> starts;
    {
        std::ifstream bo(idx_p + ".bounds64", std::ios::binary | std::ios::ate);
        bo.exceptions(std::ios::badbit | std::ios::failbit);
        starts.resize(size_t(bo.tellg()) / sizeof(U64));
        bo.seekg(0);
        bo.read(reinterpret_cast<char*>(starts.data()), std::streamsize(starts.size() * sizeof(U64)));
    }
    const U64 text_len = starts.back();
    U32 page_shift = 10u;
    while ((text_len >> page_shift) > 65536ULL && page_shift < 30u) ++page_shift;
    std::vector<U32> pages(size_t(text_len >> page_shift) + 2, 0u);
    {
        U32 cur = 0;
        const U32 nseq = U32(starts.size() - 1);
        for (size_t b = 0; b < pages.size(); ++b) {
            U64 off = U64(b) << page_shift;
            while (cur + 1 < nseq && starts[cur + 1] <= off) ++cur;
            pages[b] = cur;
        }
    }
    const U32* pages_ptr = pages.data();
    const U64* starts_ptr = starts.data();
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
    constexpr int64_t DIAG_BIAS = (1LL << 30);
    constexpr U32 k = 31u;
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

    auto run_once = [&](double& elapsed_s, U64& digest, U64& g1, U64& g3, U64& g5, U64& tp) {
        double ta = now_s();
        digest = 14695981039346656037ULL;
        g1 = g3 = g5 = tp = 0;
        std::string qf(k, 'A'), qr(k, 'A');
        for (const auto& rd : reads) {
            vt.clear();
            const size_t rlen = rd.seq.size();
            U32 valid = 0;
            for (size_t i = 0; i < rlen; ++i) {
                if (base4_safe(rd.seq[i]) < 0) { valid = 0; continue; }
                if (valid < k) ++valid;
                if (valid < k) continue;
                size_t p = i + 1 - k;
                if (p % step != 0) continue;
                for (U32 j = 0; j < k; ++j) {
                    char c = rd.seq[p + j];
                    if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
                    qf[j] = c;
                }
                qr = rc_str(qf);
                auto qctx_f = index.query();
                bool ok_f = true;
                for (int j = int(k) - 1; j >= 0; --j) {
                    if (!qctx_f.prepend(qf[size_t(j)])) { ok_f = false; break; }
                }
                U64 cf = ok_f ? qctx_f.num_occ() : 0ULL;
                if (cf > fmax) continue;
                auto qctx_r = index.query();
                bool ok_r = true;
                for (int j = int(k) - 1; j >= 0; --j) {
                    if (!qctx_r.prepend(qr[size_t(j)])) { ok_r = false; break; }
                }
                U64 cr = ok_r ? qctx_r.num_occ() : 0ULL;
                if (cf + cr == 0 || cf + cr > fmax) continue;
                if (cf > 0) {
                    for (U64 oi = 0; oi < cf; ++oi) {
                        U64 pos = qctx_f.next_occ();
                        U32 id = pages_ptr[pos >> page_shift];
                        while (starts_ptr[id + 1] <= pos) ++id;
                        int64_t diag = int64_t(pos - starts_ptr[id]) - int64_t(p);
                        add_vote(id, diag, 0u, 1u);
                        ++tp;
                    }
                }
                if (cr > 0) {
                    for (U64 oi = 0; oi < cr; ++oi) {
                        U64 pos = qctx_r.next_occ();
                        U32 id = pages_ptr[pos >> page_shift];
                        while (starts_ptr[id + 1] <= pos) ++id;
                        int64_t diag = int64_t(pos - starts_ptr[id]) + int64_t(p);
                        add_vote(id, diag, 1u, 1u);
                        ++tp;
                    }
                }
            }
            U32 best_sc = 0;
            U64 best_key = UINT64_MAX;
            for (U32 s : vt.touched) {
                U32 sc = vt.vals[s];
                U64 key = vt.keys[s];
                if (sc > best_sc || (sc == best_sc && key < best_key)) { best_sc = sc; best_key = key; }
            }
            if (best_sc > 0) {
                digest = mix_step(digest, (U64(best_sc) << 40) ^ best_key);
                ++g1;
                if (best_sc >= 3u) ++g3;
                if (best_sc >= 5u) ++g5;
            } else {
                digest = mix_step(digest, 0ULL);
            }
        }
        elapsed_s = now_s() - ta;
    };

    U64 dig0 = 0, g1 = 0, g3 = 0, g5 = 0, tp = 0;
    std::vector<double> ts;
    for (int r = 0; r < reps; ++r) {
        double er = 0; U64 dr = 0;
        run_once(er, dr, g1, g3, g5, tp);
        if (r == 0) dig0 = dr;
        else if (dr != dig0) return 3;
        ts.push_back(er);
    }
    std::sort(ts.begin(), ts.end());
    double med = ts[ts.size() / 2];
    double nr = std::max<double>(1.0, double(reads.size()));
    const char* ename = (MOVER_SUPPORT_MODE == _locate_rlzsa) ? "mover_rlzsa" : "mover_move";
    std::printf("{\"engine\":\"%s\",\"reads\":%zu,\"step\":%u,\"fmax\":%llu,\"band_shift\":%u,"
                "\"load_s\":%.4f,\"vote_s\":%.4f,\"us_per_read\":%.3f,\"reads_per_s\":%.1f,"
                "\"peak_hwm_mib\":%.2f,\"placed_ge1_pct\":%.2f,\"placed_ge3_pct\":%.2f,\"placed_ge5_pct\":%.2f,"
                "\"proj_ops\":%llu,\"place_digest\":\"0x%llx\"}\n",
                ename, reads.size(), step, (unsigned long long)fmax, band_shift,
                load_s, med, med * 1e6 / nr, nr / std::max(1e-9, med),
                vmrss_mib(), 100.0 * double(g1) / nr, 100.0 * double(g3) / nr, 100.0 * double(g5) / nr,
                (unsigned long long)tp, (unsigned long long)dig0);
    return 0;
}
