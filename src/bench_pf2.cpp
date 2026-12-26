// Standalone Pufferfish2 dense k-mer positional query benchmark (k <= 31, 2-bit u64 FFI)
// Links against libpufferfish_fair_u64.a built by scripts/build_fair_pf2.sh.
// Uses identical 12-byte (ref_id, pos, strand) hits, shared radix sort, and 64-bit sorted hit digest as CompacTile.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using namespace std;
using U = uint32_t;
using V = uint64_t;
using Hit = array<U, 3>;

extern "C" {
void* dense_open(const char* path);
void dense_close(void* pi);
size_t dense_count_u64_k(const void* pi, uint64_t fw_u64, size_t klen);
void dense_buffer_u64_k(
    const void* pi, uint64_t fw_u64, size_t klen, void* ctx,
    uint32_t* (*allocate)(void*, size_t));
}

static double now_s() {
    return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
}

static double proc_status_mib(const char* field) {
    ifstream f("/proc/self/status");
    string ln;
    size_t flen = strlen(field);
    while (getline(f, ln)) {
        if (ln.compare(0, flen, field) == 0) {
            size_t i = flen;
            while (i < ln.size() && (ln[i] == ' ' || ln[i] == '\t')) ++i;
            return stod(ln.substr(i)) / 1024.0;
        }
    }
    return -1.0;
}

// Match COMBINE-lab/kmers Kmer::from_u64 (LSB-first 2-bit base order, identical to src/hla_genotype_pf2.cpp)
static inline V code64_pf2(string_view s) {
    V x = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        V b = (c == 'A' || c == 'a') ? 0ULL :
              (c == 'C' || c == 'c') ? 1ULL :
              (c == 'G' || c == 'g') ? 2ULL : 3ULL;
        x |= (b << (2u * i));
    }
    return x;
}

static inline V hit_digest_step(V acc, const Hit& h) {
    V k = (V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2] & 1u);
    k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27; k *= 0x94d049bb133111ebULL;
    k ^= k >> 31;
    return (acc ^ k) * 1099511628211ULL;
}

static void order_hits_span(Hit* data, size_t n, vector<Hit>& scratch) {
    if (n <= 1) return;
    if (n < 512) { sort(data, data + n); return; }
    scratch.resize(n);
    auto key_of = [](const Hit& h) -> V { return (V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2] & 1u); };
    V all_or = 0, first_k = key_of(data[0]);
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
        swap(src, dst);
    }
    if (src != data) memcpy(data, src, n * sizeof(Hit));
}

struct HitBuf {
    vector<Hit> v;
    size_t len = 0;
};

static uint32_t* alloc_hits_pf(void* ctx, size_t n) {
    auto* b = static_cast<HitBuf*>(ctx);
    if (b->v.size() < n) b->v.resize(n);
    b->len = n;
    return reinterpret_cast<uint32_t*>(b->v.data());
}

static vector<string> read_lines(const string& p) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> out;
    string ln;
    while (getline(f, ln)) {
        if (!ln.empty() && ln.back() == '\r') ln.pop_back();
        if (!ln.empty()) out.push_back(ln);
    }
    return out;
}

static double median_val(vector<double> v) {
    sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "usage:\n"
             << "  bench_pf2 rss <pf2_dir> <k> <loc.q>\n"
             << "  bench_pf2 query <pf2_dir> <k> <loc.q> [pos.q_or_none] [abs.q_or_none] [reps=3]\n";
        return 2;
    }
    string op = argv[1], pf2_dir = argv[2];
    size_t klen = stoull(argv[3]);
    auto loc_qs = read_lines(argv[4]);

    double t0 = now_s();
    void* pf = dense_open(pf2_dir.c_str());
    double load_s = now_s() - t0;
    double load_rss = proc_status_mib("VmRSS:");

    vector<V> loc_codes;
    loc_codes.reserve(loc_qs.size());
    for (const auto& q : loc_qs) loc_codes.push_back(code64_pf2(q));

    if (op == "rss") {
        HitBuf buf;
        vector<Hit> scratch;
        V tot = 0;
        double t1 = now_s();
        for (V c : loc_codes) {
            buf.len = 0;
            dense_buffer_u64_k(pf, c, klen, &buf, alloc_hits_pf);
            order_hits_span(buf.v.data(), buf.len, scratch);
            tot += buf.len;
        }
        double dt = now_s() - t1;
        cout << fixed << setprecision(6)
             << "PF2_RSS load_s=" << load_s
             << " load_rss_mib=" << setprecision(3) << load_rss
             << " peak_hwm_mib=" << proc_status_mib("VmHWM:")
             << setprecision(6) << " query_s=" << dt << " hits=" << tot << "\n";
        dense_close(pf);
        return 0;
    }

    string pos_p = (argc >= 6) ? argv[5] : "none";
    string abs_p = (argc >= 7) ? argv[6] : "none";
    int reps = (argc >= 8) ? stoi(argv[7]) : 3;

    vector<V> pos_codes, abs_codes;
    if (pos_p != "none") {
        for (const auto& q : read_lines(pos_p)) pos_codes.push_back(code64_pf2(q));
    }
    if (abs_p != "none") {
        for (const auto& q : read_lines(abs_p)) {
            V c = code64_pf2(q);
            if (dense_count_u64_k(pf, c, klen) == 0) abs_codes.push_back(c);
        }
    }

    HitBuf buf;
    vector<Hit> scratch;

    // 1 untimed warmup + digest check
    V digest = 14695981039346656037ULL, tot_hits = 0;
    for (V c : loc_codes) {
        buf.len = 0;
        dense_buffer_u64_k(pf, c, klen, &buf, alloc_hits_pf);
        order_hits_span(buf.v.data(), buf.len, scratch);
        tot_hits += buf.len;
        for (size_t i = 0; i < buf.len; ++i) digest = hit_digest_step(digest, buf.v[i]);
    }

    vector<double> t_locu, t_locs, t_cnt, t_abs;
    V chk_sum = 0;
    for (int r = 0; r < reps; ++r) {
        double s0 = now_s();
        for (V c : loc_codes) {
            buf.len = 0;
            dense_buffer_u64_k(pf, c, klen, &buf, alloc_hits_pf);
            chk_sum += buf.len;
        }
        t_locu.push_back(now_s() - s0);

        s0 = now_s();
        for (V c : loc_codes) {
            buf.len = 0;
            dense_buffer_u64_k(pf, c, klen, &buf, alloc_hits_pf);
            order_hits_span(buf.v.data(), buf.len, scratch);
            chk_sum += buf.len;
        }
        t_locs.push_back(now_s() - s0);

        if (!pos_codes.empty()) {
            s0 = now_s();
            for (V c : pos_codes) chk_sum += dense_count_u64_k(pf, c, klen);
            t_cnt.push_back(now_s() - s0);
        }
        if (!abs_codes.empty()) {
            s0 = now_s();
            for (V c : abs_codes) chk_sum += dense_count_u64_k(pf, c, klen);
            t_abs.push_back(now_s() - s0);
        }
    }

    double med_u = median_val(t_locu);
    double med_s = median_val(t_locs);
    double locu_ns_occ = (tot_hits > 0) ? (med_u * 1e9 / double(tot_hits)) : 0.0;
    double locs_ns_occ = (tot_hits > 0) ? (med_s * 1e9 / double(tot_hits)) : 0.0;
    double locu_us_q = med_u * 1e6 / double(loc_codes.size());
    double cnt_ns = pos_codes.empty() ? 0.0 : (median_val(t_cnt) * 1e9 / double(pos_codes.size()));
    double abs_ns = abs_codes.empty() ? 0.0 : (median_val(t_abs) * 1e9 / double(abs_codes.size()));

    cout << fixed << setprecision(4)
         << "PF2_QUERY queries=" << loc_codes.size()
         << " total_hits=" << tot_hits
         << " hit_digest=" << hex << digest << dec
         << " load_s=" << load_s
         << " load_rss_mib=" << setprecision(2) << load_rss
         << " peak_hwm_mib=" << proc_status_mib("VmHWM:")
         << " count_ns=" << cnt_ns
         << " abs_ns=" << abs_ns
         << " locu_ns_occ=" << setprecision(3) << locu_ns_occ
         << " locs_ns_occ=" << locs_ns_occ
         << " locu_us_q=" << locu_us_q
         << " abs_kept=" << abs_codes.size()
         << " chk=" << chk_sum << "\n";
    dense_close(pf);
    return 0;
}
