// CompacTile v3 — Publication Benchmark, Query, & Cross-Tool Oracle CLI
// Compile: g++ -O3 -march=native -std=c++20 -fopenmp -Wall -Wextra -Werror compactile_bench.cpp -o compactile_bench

#include "compactile.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <string_view>
#include <vector>

using namespace compactile;
using Clock = std::chrono::steady_clock;

static double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}
static double median_vec(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return (n & 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static std::string rc_dna(std::string_view s) {
    std::string out(s.size(), 'A');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        out[i] = (c == 'A') ? 'T' : (c == 'T') ? 'A' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : 'N';
    }
    return out;
}

static bool encode_kmer(std::string_view s, U32 k, U64& out) {
    if (s.size() < k) return false;
    U64 v = 0;
    for (U32 i = 0; i < k; ++i) {
        int b = base4_safe(s[i]);
        if (b < 0) return false;
        v = (v << 2) | U64(b);
    }
    out = v;
    return true;
}

static std::vector<U64> load_kmer_file(const std::string& path, U32 k) {
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "Cannot open kmer file: %s\n", path.c_str()); std::exit(2); }
    std::vector<U64> out;
    std::string line;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '>') continue;
        U64 v = 0;
        if (encode_kmer(line, k, v)) out.push_back(v);
    }
    return out;
}

static std::vector<std::string> load_string_lines(const std::string& path) {
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "Cannot open pattern file: %s\n", path.c_str()); std::exit(2); }
    std::vector<std::string> out;
    std::string line;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '>') continue;
        out.push_back(std::move(line));
    }
    return out;
}

static std::vector<std::string> load_fastq_reads(const std::string& path, size_t max_reads) {
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "Cannot open fastq/fasta: %s\n", path.c_str()); std::exit(2); }
    std::vector<std::string> reads;
    std::string line;
    if (!std::getline(f, line)) return reads;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (!line.empty() && line[0] == '@') {
        // FASTQ
        while (reads.size() < max_reads) {
            std::string seq, plus, qual;
            if (!std::getline(f, seq)) break;
            if (!std::getline(f, plus)) break;
            if (!std::getline(f, qual)) break;
            if (!seq.empty() && seq.back() == '\r') seq.pop_back();
            reads.push_back(std::move(seq));
            if (!std::getline(f, line)) break;
        }
    } else if (!line.empty() && line[0] == '>') {
        // FASTA
        std::string cur;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (!cur.empty()) { reads.push_back(std::move(cur)); cur.clear(); if (reads.size() >= max_reads) break; }
            } else cur += line;
        }
        if (!cur.empty() && reads.size() < max_reads) reads.push_back(std::move(cur));
    }
    return reads;
}

static void print_index_stats_json(const CompacTile& idx, double build_ms, double load_ms, size_t disk_bytes) {
    auto lb = idx.layer_breakdown();
    auto aud = idx.audit_layer3();
    U64 n_leg = U64(idx.w1.leg.n_zleg) + U64(idx.w1.leg.n_dleg);
    U64 n_leg_mem = idx.w1.leg.zleg_members.count + idx.w1.leg.dleg_members.count;
    double l3_bpo = (aud.total_occ > 0)
                  ? double((lb.l3_anc_bytes + lb.l3_stream_bytes) * 8ULL) / double(aud.total_occ)
                  : 0.0;
    double cov_pct = (aud.total_occ > 0)
                   ? 100.0 * double(aud.mode1_run_occ + aud.mode2_occ) / double(aud.total_occ)
                   : 0.0;
    std::printf("{\"k_min\":%u,\"window\":%u,\"slt_r\":%u,\"W_anc\":%u,"
                "\"n_runs\":%u,\"n_tiles\":%u,\"M\":%u,\"anc_tab_entries\":%llu,"
                "\"light_slots\":%llu,\"leg_groups\":%llu,\"leg_members\":%llu,"
                "\"zleg_groups\":%u,\"dleg_groups\":%u,\"heavy_keys\":%zu,\"hv_ancs\":%zu,\"hegs\":%zu,"
                "\"build_ms\":%.3f,\"load_ms\":%.3f,\"disk_bytes\":%zu,\"payload_bytes\":%zu,"
                "\"l1_bytes\":%zu,\"l2_light_bytes\":%zu,\"l2_heavy_bytes\":%zu,\"l2_leg_bytes\":%zu,"
                "\"l3_anc_bytes\":%zu,\"l3_stream_bytes\":%zu,\"runcap_bytes\":%zu,"
                "\"l3_bpo\":%.4f,\"cov_pct\":%.3f,"
                "\"total_occ\":%llu,\"m0_occ\":%llu,\"m1_run_occ\":%llu,\"m1_fb_occ\":%llu,"
                "\"m2_occ\":%llu,\"m2_slices\":%llu}\n",
                idx.cfg.k_min, idx.cfg.window, idx.cfg.slt_r, idx.cfg.W_anc,
                idx.n_runs, idx.n_tiles, idx.M, (unsigned long long)idx.anc_tab_size(),
                (unsigned long long)idx.w1.light_slots.count, (unsigned long long)n_leg,
                (unsigned long long)n_leg_mem,
                idx.w1.leg.n_zleg, idx.w1.leg.n_dleg, idx.w1.n_heavy_keys, idx.w1.hv_ancs.size(), idx.w1.n_hegs,
                build_ms, load_ms, disk_bytes, lb.total_bytes(),
                lb.l1_bytes, lb.l2_light_bytes, lb.l2_heavy_bytes, lb.l2_leg_bytes,
                lb.l3_anc_bytes, lb.l3_stream_bytes, lb.runcap_bytes,
                l3_bpo, cov_pct,
                (unsigned long long)aud.total_occ, (unsigned long long)aud.mode0_occ,
                (unsigned long long)aud.mode1_run_occ, (unsigned long long)aud.mode1_fb_occ,
                (unsigned long long)aud.mode2_occ, (unsigned long long)aud.mode2_slices);
}

static int cmd_build(int argc, char** argv) {
    std::string fa, out;
    Config cfg;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--fa" && i + 1 < argc) fa = argv[++i];
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
        else if (a == "-k" && i + 1 < argc) cfg.k_min = U32(std::stoul(argv[++i]));
        else if (a == "-w" && i + 1 < argc) cfg.window = U32(std::stoul(argv[++i]));
        else if (a == "-r" && i + 1 < argc) cfg.slt_r = U32(std::stoul(argv[++i]));
        else if (a == "--w-anc" && i + 1 < argc) cfg.W_anc = U32(std::stoul(argv[++i]));
        else if (a == "--prop-alpha" && i + 1 < argc) cfg.prop_alpha = std::stod(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) cfg.num_threads = U32(std::stoul(argv[++i]));
        else if (a == "--pass-bits" && i + 1 < argc) cfg.force_pass_bits = U32(std::stoul(argv[++i]));
        else if (a == "--order-mode" && i + 1 < argc) cfg.order_mode = static_cast<OrderMode>(std::stoul(argv[++i]));
        else { std::fprintf(stderr, "Unknown or incomplete option: %s\n", a.c_str()); return 2; }
    }
    if (fa.empty() || out.empty()) {
        std::fprintf(stderr, "Usage: build --fa <in.fa> --out <idx.ctv3> [-k 31 -w 13 -r 23 --w-anc 4096 --prop-alpha 0.35 --threads 0 --order-mode 0]\n");
        return 2;
    }
    auto t0 = Clock::now();
    CompacTile idx;
    idx.cfg = cfg;
    idx.build_from_fasta(fa);
    double build_ms = ms_since(t0);
    size_t disk = idx.save(out);
    print_index_stats_json(idx, build_ms, 0.0, disk);
    return 0;
}

static inline U64 hit_digest_step(U64 acc, const Hit& h) {
    U64 k = (U64(h[0]) << 33) | (U64(h[1]) << 1) | U64(h[2] & 1u);
    k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27; k *= 0x94d049bb133111ebULL;
    k ^= k >> 31;
    return (acc ^ k) * 1099511628211ULL;
}

// Identical 10-bit LSD radix sort used by Move-r, VLBT, and PF2 harnesses
static void order_hits_span(Hit* data, size_t n, std::vector<Hit>& scratch) {
    if (n <= 1) return;
    if (n < 512) { std::sort(data, data + n); return; }
    scratch.resize(n);
    auto key_of = [](const Hit& h) -> U64 { return (U64(h[0]) << 33) | (U64(h[1]) << 1) | U64(h[2] & 1u); };
    U64 all_or = 0, first_k = key_of(data[0]);
    for (size_t i = 1; i < n; ++i) all_or |= (key_of(data[i]) ^ first_k);
    if (!all_or) return;
    Hit *src = data, *dst = scratch.data();
    for (int sh = 0; sh < 64; sh += 10) {
        if (((all_or >> sh) & 1023ULL) == 0) continue;
        size_t cnt[1024] = {};
        for (size_t i = 0; i < n; ++i) ++cnt[(key_of(src[i]) >> sh) & 1023ULL];
        size_t sum = 0;
        for (size_t b = 0; b < 1024; ++b) { size_t c = cnt[b]; cnt[b] = sum; sum += c; }
        for (size_t i = 0; i < n; ++i) dst[cnt[(key_of(src[i]) >> sh) & 1023ULL]++] = src[i];
        std::swap(src, dst);
    }
    if (src != data) std::memcpy(data, src, n * sizeof(Hit));
}

static int cmd_query(int argc, char** argv) {
    std::string idx_path, pos_path, abs_path, loc_path, oracle_out;
    int reps = 5;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--idx" && i + 1 < argc) idx_path = argv[++i];
        else if (a == "--pos" && i + 1 < argc) pos_path = argv[++i];
        else if (a == "--abs" && i + 1 < argc) abs_path = argv[++i];
        else if (a == "--loc" && i + 1 < argc) loc_path = argv[++i];
        else if (a == "--reps" && i + 1 < argc) reps = std::max(1, std::stoi(argv[++i]));
        else if (a == "--oracle-out" && i + 1 < argc) oracle_out = argv[++i];
        else { std::fprintf(stderr, "Unknown or incomplete option: %s\n", a.c_str()); return 2; }
    }
    if (idx_path.empty()) {
        std::fprintf(stderr, "Usage: query --idx <idx.tlv8> [--pos p.q] [--abs a.q] [--loc l.q] [--reps 5] [--oracle-out o.tsv]\n");
        return 2;
    }
    CompacTile idx;
    auto tl0 = Clock::now();
    idx.load(idx_path);
    double load_ms = ms_since(tl0);
    std::ifstream szf(idx_path, std::ios::binary | std::ios::ate);
    size_t disk = szf ? size_t(szf.tellg()) : 0;

    U32 k = idx.cfg.k_min;
    double cnt_ns = 0.0, abs_ns = 0.0, locu_ns_occ = 0.0, locs_ns_occ = 0.0;
    double locu_us_q = 0.0, locs_us_q = 0.0;
    U64 pos_sum = 0, abs_sum = 0, loc_hits = 0;
    size_t n_pos = 0, n_abs = 0, n_loc = 0;

    if (!pos_path.empty()) {
        auto qp = load_kmer_file(pos_path, k);
        n_pos = qp.size();
        U64 sink = 0;
        for (U64 q : qp) sink += idx.count_both(q); // warmup
        pos_sum = sink;
        std::vector<double> ts;
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 s = 0;
            for (U64 q : qp) s += idx.count_both(q);
            double dt = ms_since(t0);
            if (s != pos_sum) { std::fprintf(stderr, "NON-DETERMINISM!\n"); return 3; }
            ts.push_back(dt * 1e6 / std::max<double>(1.0, double(n_pos)));
        }
        cnt_ns = median_vec(ts);
    }

    if (!abs_path.empty()) {
        auto qa = load_kmer_file(abs_path, k);
        n_abs = qa.size();
        U64 sink = 0;
        for (U64 q : qa) sink += idx.count_both(q); // warmup
        abs_sum = sink;
        std::vector<double> ts;
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 s = 0;
            for (U64 q : qa) s += idx.count_both(q);
            double dt = ms_since(t0);
            if (s != abs_sum) { std::fprintf(stderr, "NON-DETERMINISM!\n"); return 3; }
            ts.push_back(dt * 1e6 / std::max<double>(1.0, double(n_abs)));
        }
        abs_ns = median_vec(ts);
    }

    if (!loc_path.empty()) {
        auto ql = load_kmer_file(loc_path, k);
        n_loc = ql.size();
        FastRawBuf<Hit> buf;
        std::vector<Hit> rscratch;
        U64 hits = 0;
        U64 global_digest = 14695981039346656037ULL;
        for (U64 q : ql) {
            buf.clear();
            idx.find_both(q, buf);
            order_hits_span(buf.data, buf.len, rscratch);
            for (size_t j = 0; j < buf.len; ++j) global_digest = hit_digest_step(global_digest, buf.data[j]);
            hits += buf.len;
        } // warmup + exact cross-tool hit_digest!
        loc_hits = hits;

        if (!oracle_out.empty()) {
            std::ofstream of(oracle_out);
            of << "total_hits=" << loc_hits << " hit_digest=0x" << std::hex << global_digest << std::dec << '\n';
        }

        std::vector<double> tu, ts;
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 h = 0;
            for (U64 q : ql) { buf.clear(); idx.find_both(q, buf); h += buf.len; }
            double dt = ms_since(t0);
            if (h != loc_hits) return 3;
            tu.push_back(dt);
        }
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 h = 0;
            for (U64 q : ql) {
                buf.clear();
                idx.find_both_sorted_hint(q, buf);
                order_hits_span(buf.data, buf.len, rscratch);
                h += buf.len;
            }
            double dt = ms_since(t0);
            if (h != loc_hits) return 3;
            ts.push_back(dt);
        }
        double mu = median_vec(tu);
        double ms = median_vec(ts);
        locu_us_q = mu * 1e3 / std::max<double>(1.0, double(n_loc));
        locs_us_q = ms * 1e3 / std::max<double>(1.0, double(n_loc));
        locu_ns_occ = mu * 1e6 / std::max<double>(1.0, double(loc_hits));
        locs_ns_occ = ms * 1e6 / std::max<double>(1.0, double(loc_hits));
        std::fprintf(stderr, "HIT_DIGEST=0x%llx TOTAL_HITS=%llu\n",
                     (unsigned long long)global_digest, (unsigned long long)loc_hits);
    }

    auto lb = idx.layer_breakdown();
    auto aud = idx.audit_layer3();
    std::printf("{\"load_ms\":%.3f,\"disk_bytes\":%zu,\"payload_bytes\":%zu,"
                "\"l1_bytes\":%zu,\"l2_light_bytes\":%zu,\"l2_heavy_bytes\":%zu,\"l2_leg_bytes\":%zu,"
                "\"l3_anc_bytes\":%zu,\"l3_stream_bytes\":%zu,\"runcap_bytes\":%zu,\"total_occ\":%llu,"
                "\"n_pos\":%zu,\"pos_sum\":%llu,\"count_ns\":%.3f,"
                "\"n_abs\":%zu,\"abs_sum\":%llu,\"abs_ns\":%.3f,"
                "\"n_loc\":%zu,\"loc_hits\":%llu,\"locu_us_q\":%.4f,\"locs_us_q\":%.4f,"
                "\"locu_ns_occ\":%.4f,\"locs_ns_occ\":%.4f}\n",
                load_ms, disk, lb.total_bytes(),
                lb.l1_bytes, lb.l2_light_bytes, lb.l2_heavy_bytes, lb.l2_leg_bytes,
                lb.l3_anc_bytes, lb.l3_stream_bytes, lb.runcap_bytes, (unsigned long long)aud.total_occ,
                n_pos, (unsigned long long)pos_sum, cnt_ns,
                n_abs, (unsigned long long)abs_sum, abs_ns,
                n_loc, (unsigned long long)loc_hits, locu_us_q, locs_us_q,
                locu_ns_occ, locs_ns_occ);
    return 0;
}

static int cmd_locate(int argc, char** argv) {
    std::string idx_path, pat_path, out_path;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--idx" && i + 1 < argc) idx_path = argv[++i];
        else if (a == "--pats" && i + 1 < argc) pat_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else { std::fprintf(stderr, "Unknown or incomplete option: %s\n", a.c_str()); return 2; }
    }
    if (idx_path.empty() || pat_path.empty()) {
        std::fprintf(stderr, "Usage: locate --idx <idx.ctv3> --pats <pats.q> [--out <hits.tsv>]\n");
        return 2;
    }
    CompacTile idx;
    idx.load(idx_path);
    auto pats = load_string_lines(pat_path);
    std::ofstream of;
    if (!out_path.empty()) {
        of.open(out_path);
        if (!of) { std::fprintf(stderr, "Cannot open output: %s\n", out_path.c_str()); return 2; }
    }
    std::ostream& os = out_path.empty() ? std::cout : of;
    os << "query_idx\tseq_name\tpos\tstrand\n";
    VarLenScratch sc;
    FastRawBuf<Hit> buf;
    std::vector<Hit> rscratch;
    for (size_t qi = 0; qi < pats.size(); ++qi) {
        buf.clear();
        idx.locate_varlen(pats[qi], buf, sc, nullptr);
        order_hits_span(buf.data, buf.len, rscratch);
        for (size_t j = 0; j < buf.len; ++j) {
            const Hit& h = buf.data[j];
            os << qi << '\t' << idx.seq_name(h[0]) << '\t' << h[1] << '\t' << (h[2] ? '-' : '+') << '\n';
        }
    }
    return 0;
}

static int cmd_short_l(int argc, char** argv) {
    std::string idx_path, pos_path, abs_path;
    size_t n_pos = 1000, n_abs = 1000;
    int reps = 3;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--idx" && i + 1 < argc) idx_path = argv[++i];
        else if (a == "--pos" && i + 1 < argc) pos_path = argv[++i];
        else if (a == "--abs" && i + 1 < argc) abs_path = argv[++i];
        else if (a == "--n-pos" && i + 1 < argc) n_pos = std::stoull(argv[++i]);
        else if (a == "--n-abs" && i + 1 < argc) n_abs = std::stoull(argv[++i]);
        else if (a == "--reps" && i + 1 < argc) reps = std::max(1, std::stoi(argv[++i]));
        else { std::fprintf(stderr, "Unknown or incomplete option: %s\n", a.c_str()); return 2; }
    }
    if (idx_path.empty() || pos_path.empty() || abs_path.empty()) {
        std::fprintf(stderr, "Usage: short-l --idx <idx.ctv3> --pos <pos31.q> --abs <abs31.q> [--n-pos 1000 --n-abs 1000 --reps 3]\n");
        return 2;
    }
    CompacTile idx;
    idx.load(idx_path);
    auto pos_raw = load_string_lines(pos_path);
    auto abs_raw = load_string_lines(abs_path);
    if (pos_raw.size() > n_pos) pos_raw.resize(n_pos);
    if (abs_raw.size() > n_abs) abs_raw.resize(n_abs);
    VarLenScratch sc;
    FastRawBuf<Hit> buf;
    std::vector<Hit> rscratch;
    for (U32 L : {29u, 27u, 25u, 23u, 21u}) {
        std::vector<std::string> qp, qa;
        qp.reserve(pos_raw.size());
        for (const auto& s : pos_raw) if (s.size() >= L) qp.push_back(s.substr((s.size() - L) / 2, L));
        qa.reserve(abs_raw.size());
        for (const auto& s : abs_raw) if (s.size() >= L) qa.push_back(s.substr((s.size() - L) / 2, L));
        if (qp.empty() || qa.empty()) {
            std::fprintf(stderr, "short-l: input queries shorter than L=%u (got %zu pos, %zu abs)\n", L, qp.size(), qa.size());
            return 2;
        }

        U64 p_sum = 0, a_sum = 0, loc_hits = 0;
        U64 digest = 14695981039346656037ULL;
        for (const auto& s : qp) p_sum += idx.count_short(s, sc);
        for (const auto& s : qa) a_sum += idx.count_short(s, sc);
        for (const auto& s : qp) {
            buf.clear();
            idx.locate_short(s, buf, sc);
            order_hits_span(buf.data, buf.len, rscratch);
            for (size_t j = 0; j < buf.len; ++j) digest = hit_digest_step(digest, buf.data[j]);
            loc_hits += buf.len;
        }
        if (loc_hits != p_sum) { std::fprintf(stderr, "SHORT_L COUNT/LOCATE MISMATCH at L=%u!\n", L); return 3; }

        std::vector<double> per_p(qp.size()), per_a(qa.size());
        for (size_t i = 0; i < qp.size(); ++i) {
            auto t0 = Clock::now();
            volatile U64 c = idx.count_short(qp[i], sc); (void)c;
            per_p[i] = ms_since(t0) * 1e3;
        }
        for (size_t i = 0; i < qa.size(); ++i) {
            auto t0 = Clock::now();
            volatile U64 c = idx.count_short(qa[i], sc); (void)c;
            per_a[i] = ms_since(t0) * 1e3;
        }
        std::vector<double> tp, ta, tl;
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 s = 0; for (const auto& q : qp) s += idx.count_short(q, sc);
            if (s != p_sum) return 3;
            tp.push_back(ms_since(t0) * 1e3 / std::max<double>(1.0, double(qp.size())));
        }
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 s = 0; for (const auto& q : qa) s += idx.count_short(q, sc);
            if (s != a_sum) return 3;
            ta.push_back(ms_since(t0) * 1e3 / std::max<double>(1.0, double(qa.size())));
        }
        for (int r = 0; r < reps; ++r) {
            auto t0 = Clock::now();
            U64 s = 0; for (const auto& q : qp) { buf.clear(); idx.locate_short(q, buf, sc); s += buf.len; }
            if (s != loc_hits) return 3;
            tl.push_back(ms_since(t0) * 1e6 / std::max<double>(1.0, double(loc_hits)));
        }
        std::printf("{\"L\":%u,\"n_pos\":%zu,\"n_abs\":%zu,\"pos_hits\":%llu,\"abs_hits\":%llu,"
                    "\"pos_mean_us\":%.3f,\"pos_p50_us\":%.3f,\"abs_mean_us\":%.3f,\"abs_p50_us\":%.3f,"
                    "\"loc_ns_occ\":%.3f,\"hit_digest\":\"0x%llx\"}\n",
                    L, qp.size(), qa.size(), (unsigned long long)p_sum, (unsigned long long)a_sum,
                    median_vec(tp), median_vec(per_p), median_vec(ta), median_vec(per_a),
                    median_vec(tl), (unsigned long long)digest);
    }
    return 0;
}

static int cmd_varlen(int argc, char** argv) {
    std::string idx_path, pat_path;
    int reps = 3;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--idx" && i + 1 < argc) idx_path = argv[++i];
        else if (a == "--pats" && i + 1 < argc) pat_path = argv[++i];
        else if (a == "--reps" && i + 1 < argc) reps = std::max(1, std::stoi(argv[++i]));
    }
    if (idx_path.empty() || pat_path.empty()) return 2;
    CompacTile idx;
    idx.load(idx_path);
    auto pats = load_string_lines(pat_path);
    VarLenScratch sc;
    FastRawBuf<Hit> buf;
    VarLenStats st;
    U64 csum = 0, lsum = 0;
    for (const auto& p : pats) csum += idx.count_varlen(p, sc, &st);
    for (const auto& p : pats) { buf.clear(); idx.locate_varlen(p, buf, sc, nullptr); lsum += buf.len; }
    std::vector<double> tc, tl;
    for (int r = 0; r < reps; ++r) {
        auto t0 = Clock::now();
        U64 s = 0;
        for (const auto& p : pats) s += idx.count_varlen(p, sc, nullptr);
        if (s != csum) return 3;
        tc.push_back(ms_since(t0) * 1e3 / std::max<double>(1.0, double(pats.size())));
    }
    for (int r = 0; r < reps; ++r) {
        auto t0 = Clock::now();
        U64 s = 0;
        for (const auto& p : pats) { buf.clear(); idx.locate_varlen(p, buf, sc, nullptr); s += buf.len; }
        if (s != lsum) return 3;
        tl.push_back(ms_since(t0) * 1e3 / std::max<double>(1.0, double(pats.size())));
    }
    std::printf("{\"n_pats\":%zu,\"pat_len\":%zu,\"count_sum\":%llu,\"loc_sum\":%llu,"
                "\"count_us\":%.4f,\"loc_us\":%.4f,\"single_tile_pct\":%.2f,\"zero_early_pct\":%.2f}\n",
                pats.size(), pats.empty() ? 0 : pats[0].size(),
                (unsigned long long)csum, (unsigned long long)lsum,
                median_vec(tc), median_vec(tl),
                100.0 * double(st.single_tile_only) / std::max<double>(1.0, double(st.queries)),
                100.0 * double(st.zero_early_exits) / std::max<double>(1.0, double(st.queries)));
    return 0;
}

static int cmd_vote(int argc, char** argv) {
    std::string idx_path, fq_path;
    U32 step = 5;
    U64 fmax = 10000;
    size_t max_reads = 1000000;
    int reps = 3;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--idx" && i + 1 < argc) idx_path = argv[++i];
        else if (a == "--fq" && i + 1 < argc) fq_path = argv[++i];
        else if (a == "--step" && i + 1 < argc) step = U32(std::stoul(argv[++i]));
        else if (a == "--fmax" && i + 1 < argc) fmax = std::stoull(argv[++i]);
        else if (a == "--max-reads" && i + 1 < argc) max_reads = std::stoull(argv[++i]);
        else if (a == "--reps" && i + 1 < argc) reps = std::max(1, std::stoi(argv[++i]));
    }
    if (idx_path.empty() || fq_path.empty()) return 2;
    CompacTile idx;
    idx.load(idx_path);
    auto reads = load_fastq_reads(fq_path, max_reads);
    DirectVoteScratch sc;
    U64 score_sum = 0, win_sum = 0, zero_reads = 0;
    for (const auto& rd : reads) {
        auto [scv, ws] = idx.vote_top1(rd, step, fmax, sc);
        score_sum += scv; win_sum += ws.size(); if (scv == 0) ++zero_reads;
    }
    std::vector<double> ts;
    for (int r = 0; r < reps; ++r) {
        auto t0 = Clock::now();
        U64 ss = 0;
        for (const auto& rd : reads) ss += idx.vote_top1(rd, step, fmax, sc).first;
        if (ss != score_sum) return 3;
        ts.push_back(ms_since(t0));
    }
    double med = median_vec(ts);
    std::printf("{\"n_reads\":%zu,\"step\":%u,\"fmax\":%llu,\"med_ms\":%.3f,\"reads_per_s\":%.1f,"
                "\"score_sum\":%llu,\"win_sum\":%llu,\"zero_reads\":%llu}\n",
                reads.size(), step, (unsigned long long)fmax, med,
                double(reads.size()) * 1000.0 / std::max(1e-9, med),
                (unsigned long long)score_sum, (unsigned long long)win_sum, (unsigned long long)zero_reads);
    return 0;
}

static int cmd_gen_queries(int argc, char** argv) {
    std::string fa, out_prefix;
    U32 k = 31;
    size_t n_pos = 1000000, n_abs = 1000000, n_loc = 100000;
    U64 seed = 20261222ULL;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--fa" && i + 1 < argc) fa = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_prefix = argv[++i];
        else if (a == "-k" && i + 1 < argc) k = U32(std::stoul(argv[++i]));
        else if (a == "--n-pos" && i + 1 < argc) n_pos = std::stoull(argv[++i]);
        else if (a == "--n-abs" && i + 1 < argc) n_abs = std::stoull(argv[++i]);
        else if (a == "--n-loc" && i + 1 < argc) n_loc = std::stoull(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
    }
    if (fa.empty() || out_prefix.empty()) return 2;
    std::ifstream f(fa);
    if (!f) { std::fprintf(stderr, "Cannot open %s\n", fa.c_str()); return 2; }
    std::vector<std::string> seqs;
    std::string line, cur;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') { if (!cur.empty()) { seqs.push_back(std::move(cur)); cur.clear(); } }
        else for (char c : line) { char u = char(std::toupper((unsigned char)c)); cur.push_back((u=='A'||u=='C'||u=='G'||u=='T')?u:'N'); }
    }
    if (!cur.empty()) seqs.push_back(std::move(cur));
    std::vector<U64> cum(seqs.size() + 1, 0);
    for (size_t i = 0; i < seqs.size(); ++i) cum[i + 1] = cum[i] + (seqs[i].size() >= k ? (seqs[i].size() - k + 1) : 0);
    if (cum.back() == 0) { std::fprintf(stderr, "No valid kmers in %s\n", fa.c_str()); return 2; }

    std::mt19937_64 rng(seed);
    auto sample_pos = [&](size_t cnt, const std::string& pth) {
        std::ofstream of(pth);
        size_t got = 0;
        while (got < cnt) {
            U64 pick = rng() % cum.back();
            size_t h = size_t(std::upper_bound(cum.begin(), cum.end(), pick) - cum.begin()) - 1;
            size_t off = size_t(pick - cum[h]);
            std::string_view sv(seqs[h].data() + off, k);
            U64 dummy = 0;
            if (!encode_kmer(sv, k, dummy)) continue;
            if (rng() & 1) of << rc_dna(sv) << '\n';
            else of << sv << '\n';
            ++got;
        }
    };
    sample_pos(n_pos, out_prefix + ".pos.q");
    sample_pos(n_loc, out_prefix + ".loc.q");
    {
        static const char A[4] = {'A', 'C', 'G', 'T'};
        std::ofstream of(out_prefix + ".abs.q");
        std::string s(k, 'A');
        for (size_t i = 0; i < n_abs; ++i) {
            for (U32 j = 0; j < k; ++j) s[j] = A[rng() & 3];
            of << s << '\n';
        }
    }
    std::printf("{\"seqs\":%zu,\"valid_kmers\":%llu,\"n_pos\":%zu,\"n_loc\":%zu,\"n_abs\":%zu}\n",
                seqs.size(), (unsigned long long)cum.back(), n_pos, n_loc, n_abs);
    return 0;
}

static int cmd_rss(int argc, char** argv) {
    // Apples-to-apples standalone Query Peak RSS (identical to bench_vlbt/bench_mover_64 rss mode: load + 50k locate!)
    if (argc < 4) { std::fprintf(stderr, "Usage: rss <idx.tlv8> <queries.q>\n"); return 2; }
    CompacTile idx;
    idx.load(argv[2]);
    auto ql = load_kmer_file(argv[3], idx.cfg.k_min);
    FastRawBuf<Hit> buf;
    std::vector<Hit> rscratch;
    U64 hits = 0;
    for (U64 q : ql) {
        buf.clear();
        idx.find_both_sorted_hint(q, buf);
        order_hits_span(buf.data, buf.len, rscratch);
        hits += buf.len;
    }
    auto lb = idx.layer_breakdown();
    std::printf("RSS_DONE payload_mib=%.3f hits=%llu\n", lb.total_bytes() / 1048576.0, (unsigned long long)hits);
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s <build|query|locate|rss|varlen|short-l|vote|gen-queries> ...\n", argv[0]);
        return 2;
    }
    std::string cmd = argv[1];
    try {
        if (cmd == "build") return cmd_build(argc, argv);
        if (cmd == "query") return cmd_query(argc, argv);
        if (cmd == "locate") return cmd_locate(argc, argv);
        if (cmd == "rss") return cmd_rss(argc, argv);
        if (cmd == "varlen") return cmd_varlen(argc, argv);
        if (cmd == "short-l") return cmd_short_l(argc, argv);
        if (cmd == "vote") return cmd_vote(argc, argv);
        if (cmd == "gen-queries") return cmd_gen_queries(argc, argv);
        std::fprintf(stderr, "Unknown command: %s\n", cmd.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "ERROR: %s\n", e.what());
        return 1;
    }
}
