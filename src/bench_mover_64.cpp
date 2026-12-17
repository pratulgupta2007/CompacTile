// 64-bit Move-r standalone benchmark (supports _locate_move or _locate_rlzsa via -DMOVER_LOCATE_MODE)
// Zero-bloat reusable rc_buf, standalone 50k-only rss subcommand matching bench_clade rss,
// uppercase FASTA reader, 1 un-timed warmup pass, and 64-bit sorted-hit digest verification.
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

#ifndef MOVER_LOCATE_MODE
#define MOVER_LOCATE_MODE _locate_move
#endif

using namespace std;
using U = uint32_t;
using V = uint64_t;
using Hit = array<U, 3>;

static double now_s() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

static double proc_status_mib(const char* field) {
    ifstream f("/proc/self/status"); string ln; size_t flen = strlen(field);
    while (getline(f, ln)) {
        if (ln.compare(0, flen, field) == 0) {
            size_t i = flen; while (i < ln.size() && (ln[i] == ' ' || ln[i] == '\t')) ++i;
            return stod(ln.substr(i)) / 1024.0;
        }
    }
    return -1.0;
}
static double current_vmrss_mib() { return proc_status_mib("VmRSS:"); }
static double peak_vmhwm_mib() { return proc_status_mib("VmHWM:"); }

static inline void fill_rc(const string& s, string& r) {
    const size_t n = s.size();
    r.resize(n);
    for (size_t i = 0; i < n; ++i) {
        char c = s[n - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : 'A';
    }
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

static vector<string> read_fasta(const string& p) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> seqs; string ln, cur; bool in_rec = false;
    while (getline(f, ln)) {
        if (!ln.empty() && ln.back() == '\r') ln.pop_back();
        if (ln.empty()) continue;
        if (ln[0] == '>') { if (in_rec) { seqs.push_back(move(cur)); cur.clear(); } in_rec = true; }
        else { for (char& c : ln) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A'); cur += ln; }
    }
    if (in_rec) seqs.push_back(move(cur));
    return seqs;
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
        cerr << "usage:\n  bench_mover_64 build <out.idx> <ref.fa>\n"
             << "  bench_mover_64 rss <idx> <queries.txt>\n"
             << "  bench_mover_64 query <idx> <queries.txt> <absent.txt_or_none> [reps=3]\n";
        return 2;
    }
    string op = argv[1], idx_p = argv[2];
    if (op == "build") {
        auto refs = read_fasta(argv[3]);
        double t0 = now_s();
        vector<V> starts;
        V tot = 0; for (const auto& s : refs) tot += s.size() + 1;
        string text; text.reserve(tot);
        for (const auto& s : refs) { starts.push_back(text.size()); text += s; text += '|'; }
        starts.push_back(text.size());
        vector<string>().swap(refs);
        ofstream bo(idx_p + ".bounds64", ios::binary); bo.exceptions(ios::badbit | ios::failbit);
        bo.write((const char*)starts.data(), starts.size() * sizeof(V)); bo.close();
        move_r<MOVER_LOCATE_MODE> index(text, {.num_threads = 1});
        ofstream io(idx_p, ios::binary); io.exceptions(ios::badbit | ios::failbit);
        index.serialize(io); io.close();
        double dt = now_s() - t0;
        ifstream f1(idx_p, ios::binary | ios::ate), f2(idx_p + ".bounds64", ios::binary | ios::ate);
        V bytes = V(f1.tellg()) + V(f2.tellg());
        cout << fixed << setprecision(6)
             << "MOVER64_BUILD build_s=" << dt << " text_bp=" << starts.back()
             << " bytes=" << bytes << " bytes_mib=" << setprecision(4) << (double(bytes) / 1048576.0)
             << " build_hwm_mib=" << setprecision(3) << peak_vmhwm_mib() << "\n";
        return 0;
    }
    if (op == "rss") {
        auto qs = read_lines(argv[3]);
        double t0 = now_s();
        move_r<MOVER_LOCATE_MODE> index;
        ifstream io(idx_p, ios::binary); io.exceptions(ios::badbit | ios::failbit); index.load(io);
        ifstream bo(idx_p + ".bounds64", ios::binary | ios::ate); bo.exceptions(ios::badbit | ios::failbit);
        vector<V> starts(size_t(bo.tellg()) / sizeof(V)); bo.seekg(0);
        bo.read((char*)starts.data(), starts.size() * sizeof(V));
        vector<U> pages; pages.reserve(starts.back() / 4096 + 1);
        for (V off = 0; off < starts.back(); off += 4096)
            pages.push_back(U(upper_bound(starts.begin(), starts.end(), off) - starts.begin() - 1));
        double load_s = now_s() - t0;
        double load_rss = current_vmrss_mib();
        auto lookup = [&](const string& q, U st, vector<Hit>& out) {
            index.locate(q, [&](uint64_t, uint64_t pos) {
                U id = pages[pos >> 12];
                while (starts[id + 1] <= pos) ++id;
                out.push_back({id, U(pos - starts[id]), st});
            });
        };
        double t1 = now_s();
        vector<Hit> hits, scratch; string rc_buf; V total_hits = 0;
        for (const auto& q : qs) {
            hits.clear();
            lookup(q, 0, hits);
            fill_rc(q, rc_buf);
            lookup(rc_buf, 1, hits);
            order_hits_span(hits.data(), hits.size(), scratch);
            total_hits += hits.size();
        }
        double query_s = now_s() - t1;
        cout << fixed << setprecision(6)
             << "RSS_RUN arm=mover64 load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss
             << " peak_hwm_mib=" << peak_vmhwm_mib()
             << setprecision(6) << " query_s=" << query_s << " hits=" << total_hits << "\n";
        return 0;
    }
    if (op == "query") {
        auto qs = read_lines(argv[3]);
        string abs_p = (argc >= 5) ? argv[4] : "none";
        vector<string> abs_qs;
        if (abs_p != "none") abs_qs = read_lines(abs_p);
        int reps = (argc >= 6) ? stoi(argv[5]) : 3;

        double t0 = now_s();
        move_r<MOVER_LOCATE_MODE> index;
        ifstream io(idx_p, ios::binary); io.exceptions(ios::badbit | ios::failbit); index.load(io);
        ifstream bo(idx_p + ".bounds64", ios::binary | ios::ate); bo.exceptions(ios::badbit | ios::failbit);
        vector<V> starts(size_t(bo.tellg()) / sizeof(V)); bo.seekg(0);
        bo.read((char*)starts.data(), starts.size() * sizeof(V));
        vector<U> pages; pages.reserve(starts.back() / 4096 + 1);
        for (V off = 0; off < starts.back(); off += 4096)
            pages.push_back(U(upper_bound(starts.begin(), starts.end(), off) - starts.begin() - 1));
        double load_s = now_s() - t0;
        double load_rss = current_vmrss_mib();

        auto lookup = [&](const string& q, U st, vector<Hit>& out) {
            index.locate(q, [&](uint64_t, uint64_t pos) {
                U id = pages[pos >> 12];
                while (starts[id + 1] <= pos) ++id;
                out.push_back({id, U(pos - starts[id]), st});
            });
        };

        // Filter absent queries consistently (drop non-absent so all engines see identical sets)
        string rc_buf;
        size_t abs_kept = 0;
        if (!abs_qs.empty()) {
            vector<string> clean; clean.reserve(abs_qs.size());
            for (const auto& q : abs_qs) {
                fill_rc(q, rc_buf);
                if (index.count(q) + index.count(rc_buf) == 0) clean.push_back(q);
            }
            abs_qs = move(clean);
            abs_kept = abs_qs.size();
        }

        // Exact 64-bit sorted-hit digest verification (also serves as warmup for Locate!)
        vector<Hit> hits, scratch;
        V verify_hits = 0, hit_digest = 14695981039346656037ULL;
        for (const auto& q : qs) {
            hits.clear();
            lookup(q, 0, hits);
            fill_rc(q, rc_buf);
            lookup(rc_buf, 1, hits);
            order_hits_span(hits.data(), hits.size(), scratch);
            for (const auto& h : hits) hit_digest = hit_digest_step(hit_digest, h);
            verify_hits += hits.size();
        }
        cout << fixed << setprecision(6)
             << "MOVER64_LOAD load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss
             << " queries=" << qs.size() << " abs_clean=" << abs_kept
             << " total_hits=" << verify_hits << " hit_digest=" << hex << hit_digest << dec << "\n";

        auto run_t = [&](const string& task) {
            // 1 un-timed warmup pass
            V warm = 0;
            if (task == "locate_sorted" || task == "locate_unsorted") {
                bool ds = (task == "locate_sorted");
                for (const auto& q : qs) {
                    hits.clear(); lookup(q, 0, hits); fill_rc(q, rc_buf); lookup(rc_buf, 1, hits);
                    if (ds) order_hits_span(hits.data(), hits.size(), scratch);
                    warm += hits.size();
                }
            } else if (task == "count") {
                for (const auto& q : qs) { fill_rc(q, rc_buf); warm += index.count(q) + index.count(rc_buf); }
            } else if (task == "absent") {
                for (const auto& q : abs_qs) { fill_rc(q, rc_buf); warm += index.count(q) + index.count(rc_buf); }
                if (warm != 0) throw runtime_error("MOVER64 absent nonzero in warmup!");
            }
            if (task != "absent" && warm != verify_hits) throw runtime_error("MOVER64 hit count mismatch in warmup!");

            vector<double> ts; V tot = 0;
            for (int r = 0; r < reps; ++r) {
                double ta = now_s(); V sum = 0;
                if (task == "locate_sorted" || task == "locate_unsorted") {
                    bool ds = (task == "locate_sorted");
                    for (const auto& q : qs) {
                        hits.clear(); lookup(q, 0, hits); fill_rc(q, rc_buf); lookup(rc_buf, 1, hits);
                        if (ds) order_hits_span(hits.data(), hits.size(), scratch);
                        sum += hits.size();
                    }
                } else if (task == "count") {
                    for (const auto& q : qs) { fill_rc(q, rc_buf); sum += index.count(q) + index.count(rc_buf); }
                } else if (task == "absent") {
                    for (const auto& q : abs_qs) { fill_rc(q, rc_buf); sum += index.count(q) + index.count(rc_buf); }
                    if (sum != 0) throw runtime_error("MOVER64 absent nonzero!");
                }
                ts.push_back(now_s() - ta); tot = sum;
            }
            double med = median_val(ts);
            size_t nq = max<size_t>(1, task == "absent" ? abs_qs.size() : qs.size());
            cout << fixed << setprecision(6)
                 << "MOVER64_SUMMARY task=" << task << " median_s=" << med
                 << " ns_per_q=" << setprecision(2) << (med * 1e9 / double(nq)) << " hits=" << tot << "\n";
        };
        run_t("locate_sorted");
        run_t("locate_unsorted");
        run_t("count");
        if (!abs_qs.empty()) run_t("absent");
        return 0;
    }
    throw runtime_error("unknown op: " + op);
}
