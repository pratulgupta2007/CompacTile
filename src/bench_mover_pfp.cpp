// Fast Move-r (locate-move / locate-rlzsa) query harness with L2-resident O(1) page mapper
// Also times raw linear-offset locate (zero seq_id conversion) so harness overhead is explicitly isolated!
#ifndef MOVER_SUPPORT_MODE
#define MOVER_SUPPORT_MODE _locate_move
#endif
#include <move_r/move_r.hpp>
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
#include <vector>

using namespace std;
using U = uint32_t;
using V = uint64_t;
using Hit = array<U, 3>;

static double now_s() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

static double current_vmrss_mib() {
    ifstream f("/proc/self/status"); string ln;
    while (getline(f, ln)) {
        if (ln.rfind("VmRSS:", 0) == 0) {
            size_t i = 6; while (i < ln.size() && (ln[i] == ' ' || ln[i] == '\t')) ++i;
            return stod(ln.substr(i)) / 1024.0;
        }
    }
    return -1.0;
}

static inline V hit_digest_step(V acc, const Hit& x) {
    V k = (V(x[0]) << 33) | (V(x[1]) << 1) | V(x[2] & 1u);
    k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27; k *= 0x94d049bb133111ebULL;
    k ^= k >> 31;
    return (acc ^ k) * 1099511628211ULL;
}

static string rc_str(const string& s) {
    string r(s.size(), 'A');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : 'A';
    }
    return r;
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

static vector<string> read_lines(const string& p) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> out; string ln;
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
    if (argc < 4) {
        cerr << "usage: bench_mover_fast query <idx> <loc.q> [pos.q_or_none] [abs.q_or_none] [reps=3]\n";
        return 2;
    }
    string op = argv[1], idx_p = argv[2];
    if (op != "query") throw runtime_error("only query supported");
    auto qs = read_lines(argv[3]);
    vector<string> pos_qs, abs_qs;
    if (argc >= 5 && string(argv[4]) != "none") pos_qs = read_lines(argv[4]);
    if (argc >= 6 && string(argv[5]) != "none") abs_qs = read_lines(argv[5]);
    int reps = (argc >= 7) ? stoi(argv[6]) : 3;

    double t0 = now_s();
    move_r<MOVER_SUPPORT_MODE> index;
    ifstream io(idx_p, ios::binary); io.exceptions(ios::badbit | ios::failbit); index.load(io);
    ifstream bo(idx_p + ".bounds64", ios::binary | ios::ate); bo.exceptions(ios::badbit | ios::failbit);
    vector<V> starts(size_t(bo.tellg()) / sizeof(V)); bo.seekg(0);
    bo.read((char*)starts.data(), streamsize(starts.size() * sizeof(V)));

    // Build L2-resident coarse page table: <= 65,536 entries (<= 256 KiB)!
    const V text_len = starts.back();
    U page_shift = 10u;
    while ((text_len >> page_shift) > 65536ULL && page_shift < 30u) ++page_shift;
    vector<U> pages(size_t(text_len >> page_shift) + 2, 0u);
    {
        U cur = 0;
        const U nseq = U(starts.size() - 1);
        for (size_t b = 0; b < pages.size(); ++b) {
            V off = V(b) << page_shift;
            while (cur + 1 < nseq && starts[cur + 1] <= off) ++cur;
            pages[b] = cur;
        }
    }
    const U* pages_ptr = pages.data();
    const V* starts_ptr = starts.data();

    double load_s = now_s() - t0;
    double load_rss = current_vmrss_mib();

    vector<string> rc_qs; rc_qs.reserve(qs.size());
    for (const auto& q : qs) rc_qs.push_back(rc_str(q));
    vector<string> rc_pos; rc_pos.reserve(pos_qs.size());
    for (const auto& q : pos_qs) rc_pos.push_back(rc_str(q));
    vector<string> rc_abs; rc_abs.reserve(abs_qs.size());
    for (const auto& q : abs_qs) rc_abs.push_back(rc_str(q));

    auto lookup_fast = [&](const string& q, U st, vector<Hit>& out) {
        index.locate(q, [&](uint64_t, uint64_t pos) {
            U id = pages_ptr[pos >> page_shift];
            while (starts_ptr[id + 1] <= pos) ++id;
            out.push_back({id, U(pos - starts_ptr[id]), st});
        });
    };

    auto lookup_raw = [&](const string& q, U st, vector<pair<V, U>>& out) {
        index.locate(q, [&](uint64_t, uint64_t pos) {
            out.push_back({pos, st});
        });
    };

    // Warmup + exact hit_digest check (skip redundant full warmup when reps==1 on multi-billion-hit sets)
    vector<Hit> hits, scratch;
    vector<pair<V, U>> raw_hits;
    V total_hits = 0, digest = 14695981039346656037ULL;
    if (reps > 1) {
        for (size_t i = 0; i < qs.size(); ++i) {
            hits.clear();
            lookup_fast(qs[i], 0, hits);
            lookup_fast(rc_qs[i], 1, hits);
            order_hits_span(hits.data(), hits.size(), scratch);
            for (const auto& h : hits) digest = hit_digest_step(digest, h);
            total_hits += hits.size();
        }
    }
    cout << fixed << setprecision(6)
         << "MOVERFAST_LOAD load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss
         << " page_shift=" << page_shift << " page_kib=" << setprecision(1) << (pages.size() * 4.0 / 1024.0)
         << " queries=" << qs.size() << " total_hits=" << total_hits
         << " hit_digest=" << hex << digest << dec << "\n" << flush;

    auto run_t = [&](const string& task) {
        vector<double> ts; V tot = 0;
        for (int r = 0; r < reps; ++r) {
            double ta = now_s(); V sum = 0;
            if (task == "locate_raw") {
                for (size_t i = 0; i < qs.size(); ++i) {
                    raw_hits.clear();
                    lookup_raw(qs[i], 0, raw_hits);
                    lookup_raw(rc_qs[i], 1, raw_hits);
                    sum += raw_hits.size();
                }
            } else if (task == "locate_unsorted" || task == "locate_sorted") {
                bool ds = (task == "locate_sorted");
                for (size_t i = 0; i < qs.size(); ++i) {
                    hits.clear();
                    lookup_fast(qs[i], 0, hits);
                    lookup_fast(rc_qs[i], 1, hits);
                    if (ds) order_hits_span(hits.data(), hits.size(), scratch);
                    sum += hits.size();
                }
            } else if (task == "count") {
                for (size_t i = 0; i < pos_qs.size(); ++i) sum += index.count(pos_qs[i]) + index.count(rc_pos[i]);
            } else if (task == "absent") {
                for (size_t i = 0; i < abs_qs.size(); ++i) sum += index.count(abs_qs[i]) + index.count(rc_abs[i]);
            }
            ts.push_back(now_s() - ta); tot = sum;
        }
        if (reps == 1 && task == "locate_sorted") {
            digest = 14695981039346656037ULL;
            for (size_t i = 0; i < min<size_t>(qs.size(), 1000); ++i) {
                hits.clear();
                lookup_fast(qs[i], 0, hits);
                lookup_fast(rc_qs[i], 1, hits);
                order_hits_span(hits.data(), hits.size(), scratch);
                for (const auto& h : hits) digest = hit_digest_step(digest, h);
            }
            cout << "MOVERFAST_DIGEST1K hit_digest_1k=" << hex << digest << dec << "\n" << flush;
        }
        double med = median_val(ts);
        double ns_occ = tot ? (med * 1e9 / double(tot)) : 0.0;
        size_t denom = (task == "count") ? pos_qs.size() : (task == "absent") ? abs_qs.size() : qs.size();
        cout << fixed << setprecision(6)
             << "MOVERFAST_SUMMARY task=" << task << " median_s=" << med
             << " ns_per_q=" << setprecision(2) << (med * 1e9 / max<size_t>(1, denom))
             << " ns_per_occ=" << setprecision(4) << ns_occ
             << " hits=" << tot << "\n" << flush;
    };

    run_t("locate_raw");
    run_t("locate_unsorted");
    run_t("locate_sorted");
    if (!pos_qs.empty()) run_t("count");
    if (!abs_qs.empty()) run_t("absent");
    return 0;
}
