// VLBT (Variable-Length Blocking Trees) sr-index (valid areas) standalone benchmark
// Reference: Díaz-Domínguez & Mäkinen (2026), github.com/ddiazdom/VLBT
// Builds BigBWT-format (.bwt, .ssa, .esa) directly from FASTA via libsais64 (same forward-only
// concatenation with '|' separator as Move-r), builds vlbt_sri_va<4096, 4096> with configurable
// subsampling s (default s=4, paper default), and benchmarks standalone 50k RSS + Locate-S/U/Count/Absent
// with reusable rc_buf, zero per-query vector allocation, absent-query safety guard, 1 un-timed warmup,
// and exact 64-bit sorted-hit digest verification against TessLocate & Move-r!
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "libsais64.h"
#include "vlbt_build_bwt.h"
#include "vlbt_build_sr_index.h"
#include "vlbt_sr_index.h"

using namespace std;
using U = uint32_t;
using V = uint64_t;
using Hit = array<U, 3>;

static constexpr size_t VLBT_BLOCK_SIZE = 4096;
using SriType = vlbt_sri_va<VLBT_BLOCK_SIZE, VLBT_BLOCK_SIZE>;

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

// Safe count helper (returns 0 cleanly when pattern is absent, l > r)
static inline uint64_t vlbt_count_safe(const SriType& sri, const string& pat) {
    auto [l, r] = sri.count(pat);
    if (l > r) return 0;
    return r - l + 1;
}

// Zero-alloc locate helper avoiding upstream vlbt_sr_index.h:47 missing-return bug & per-query vector alloc
static inline void vlbt_locate_append(
    const SriType& sri, const string& pat, U st,
    const vector<V>& starts, const vector<U>& pages, vector<Hit>& out
) {
    auto [lu, ru, sa_u] = sri.count_with_head(pat);
    if (lu > ru) return;
    const int64_t l = int64_t(lu), r = int64_t(ru);
    const int64_t n_occ = r - l + 1;
    auto push_pos = [&](uint64_t pos) {
        U id = pages[pos >> 12];
        while (starts[id + 1] <= pos) ++id;
        out.push_back({id, U(pos - starts[id]), st});
    };
    int64_t prev_sa = int64_t(sa_u);
    push_pos(uint64_t(prev_sa));
    for (int64_t i = 1; i < n_occ; ++i) {
        int64_t sa_val = sri.phi(uint64_t(prev_sa));
        if (sa_val < 0) sa_val = sri.bwt.decode_sa(uint64_t(l + i));
        push_pos(uint64_t(sa_val));
        prev_sa = sa_val;
    }
}

static inline void write_le5(vector<uint8_t>& buf, uint64_t v) {
    for (int b = 0; b < 5; ++b) buf.push_back(uint8_t((v >> (8 * b)) & 0xFFu));
}

int main(int argc, char** argv) {
    if (argc < 4) {
        cerr << "usage:\n  bench_vlbt build <out.sri_vlt> <ref.fa> [samp=4] [tmp_dir=/tmp]\n"
             << "  bench_vlbt rss <idx.sri_vlt> <queries.txt>\n"
             << "  bench_vlbt query <idx.sri_vlt> <queries.txt> <absent.txt_or_none> [reps=3]\n";
        return 2;
    }
    string op = argv[1], idx_p = argv[2];
    if (op == "build") {
        auto refs = read_fasta(argv[3]);
        size_t samp = (argc >= 5) ? stoull(argv[4]) : 4;
        string tmp_dir = (argc >= 6) ? argv[5] : "/tmp";

        double t0 = now_s();
        vector<V> starts;
        V tot = 0; for (const auto& s : refs) tot += s.size() + 1;
        // Trailing 0x00 sentinel byte makes SA[0] = n - 1 cleanly!
        vector<uint8_t> text; text.reserve(tot + 1);
        for (const auto& s : refs) {
            starts.push_back(text.size());
            text.insert(text.end(), s.begin(), s.end());
            text.push_back(uint8_t('|'));
        }
        starts.push_back(text.size());
        text.push_back(uint8_t(0));
        vector<string>().swap(refs);
        const int64_t n = int64_t(text.size());

        ofstream bo(idx_p + ".bounds64", ios::binary); bo.exceptions(ios::badbit | ios::failbit);
        bo.write((const char*)starts.data(), starts.size() * sizeof(V)); bo.close();

        // Build SA via single-threaded libsais64 (same exact suffix-sorting primitive as Move-r!)
        vector<int64_t> sa(static_cast<size_t>(n));
        int64_t rc = libsais64(text.data(), sa.data(), n, 0, nullptr);
        if (rc != 0) throw runtime_error("libsais64 failed: " + to_string(rc));

        string pfx = idx_p + ".rawtmp";
        {
            ofstream fbwt(pfx + ".bwt", ios::binary); fbwt.exceptions(ios::badbit | ios::failbit);
            ofstream fssa(pfx + ".ssa", ios::binary); fssa.exceptions(ios::badbit | ios::failbit);
            ofstream fesa(pfx + ".esa", ios::binary); fesa.exceptions(ios::badbit | ios::failbit);
            vector<uint8_t> bwt_buf; bwt_buf.reserve(4 * 1024 * 1024);
            vector<uint8_t> ssa_buf, esa_buf; ssa_buf.reserve(4 * 1024 * 1024); esa_buf.reserve(4 * 1024 * 1024);
            uint8_t prev_c = 0;
            uint64_t prev_sa = 0;
            for (int64_t i = 0; i < n; ++i) {
                int64_t s = sa[size_t(i)];
                uint8_t c = (s == 0) ? uint8_t(0) : text[size_t(s - 1)];
                bwt_buf.push_back(c);
                if (bwt_buf.size() >= 4 * 1024 * 1024) {
                    fbwt.write((const char*)bwt_buf.data(), bwt_buf.size());
                    bwt_buf.clear();
                }
                if (i == 0 || c != prev_c) {
                    if (i > 0) {
                        write_le5(esa_buf, uint64_t(i - 1));
                        write_le5(esa_buf, prev_sa);
                    }
                    write_le5(ssa_buf, uint64_t(i));
                    write_le5(ssa_buf, uint64_t(s));
                    if (ssa_buf.size() >= 4 * 1024 * 1024) {
                        fssa.write((const char*)ssa_buf.data(), ssa_buf.size()); ssa_buf.clear();
                        fesa.write((const char*)esa_buf.data(), esa_buf.size()); esa_buf.clear();
                    }
                    prev_c = c;
                }
                prev_sa = uint64_t(s);
            }
            write_le5(esa_buf, uint64_t(n - 1));
            write_le5(esa_buf, prev_sa);
            if (!bwt_buf.empty()) fbwt.write((const char*)bwt_buf.data(), bwt_buf.size());
            if (!ssa_buf.empty()) fssa.write((const char*)ssa_buf.data(), ssa_buf.size());
            if (!esa_buf.empty()) fesa.write((const char*)esa_buf.data(), esa_buf.size());
        }
        vector<int64_t>().swap(sa);
        vector<uint8_t>().swap(text);

        SriType sri;
        build_sr_index<uint64_t>(sri, pfx, PLAIN, samp, tmp_dir);
        store_to_file(idx_p, sri);
        double dt = now_s() - t0;

        // Clean raw intermediate files
        error_code ec;
        filesystem::remove(pfx + ".bwt", ec);
        filesystem::remove(pfx + ".ssa", ec);
        filesystem::remove(pfx + ".esa", ec);

        ifstream f1(idx_p, ios::binary | ios::ate), f2(idx_p + ".bounds64", ios::binary | ios::ate);
        V bytes = V(f1.tellg()) + V(f2.tellg());
        cout << fixed << setprecision(6)
             << "VLBT_BUILD samp=" << samp << " block=" << VLBT_BLOCK_SIZE
             << " build_s=" << dt << " text_bp=" << starts.back()
             << " bwt_runs=" << sri.tot_runs()
             << " bytes=" << bytes << " bytes_mib=" << setprecision(4) << (double(bytes) / 1048576.0)
             << " build_hwm_mib=" << setprecision(3) << peak_vmhwm_mib() << "\n";
        return 0;
    }
    if (op == "rss") {
        auto qs = read_lines(argv[3]);
        double t0 = now_s();
        SriType sri;
        load_from_file(idx_p, sri);
        ifstream bo(idx_p + ".bounds64", ios::binary | ios::ate); bo.exceptions(ios::badbit | ios::failbit);
        vector<V> starts(size_t(bo.tellg()) / sizeof(V)); bo.seekg(0);
        bo.read((char*)starts.data(), starts.size() * sizeof(V));
        vector<U> pages; pages.reserve(starts.back() / 4096 + 1);
        for (V off = 0; off < starts.back(); off += 4096)
            pages.push_back(U(upper_bound(starts.begin(), starts.end(), off) - starts.begin() - 1));
        double load_s = now_s() - t0;
        double load_rss = current_vmrss_mib();

        double t1 = now_s();
        vector<Hit> hits, scratch; string rc_buf; V total_hits = 0;
        for (const auto& q : qs) {
            hits.clear();
            vlbt_locate_append(sri, q, 0, starts, pages, hits);
            fill_rc(q, rc_buf);
            vlbt_locate_append(sri, rc_buf, 1, starts, pages, hits);
            order_hits_span(hits.data(), hits.size(), scratch);
            total_hits += hits.size();
        }
        double query_s = now_s() - t1;
        cout << fixed << setprecision(6)
             << "RSS_RUN arm=vlbt load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss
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
        SriType sri;
        load_from_file(idx_p, sri);
        ifstream bo(idx_p + ".bounds64", ios::binary | ios::ate); bo.exceptions(ios::badbit | ios::failbit);
        vector<V> starts(size_t(bo.tellg()) / sizeof(V)); bo.seekg(0);
        bo.read((char*)starts.data(), starts.size() * sizeof(V));
        vector<U> pages; pages.reserve(starts.back() / 4096 + 1);
        for (V off = 0; off < starts.back(); off += 4096)
            pages.push_back(U(upper_bound(starts.begin(), starts.end(), off) - starts.begin() - 1));
        double load_s = now_s() - t0;
        double load_rss = current_vmrss_mib();

        string rc_buf;
        size_t abs_kept = 0;
        if (!abs_qs.empty()) {
            vector<string> clean; clean.reserve(abs_qs.size());
            for (const auto& q : abs_qs) {
                fill_rc(q, rc_buf);
                if (vlbt_count_safe(sri, q) + vlbt_count_safe(sri, rc_buf) == 0) clean.push_back(q);
            }
            abs_qs = move(clean);
            abs_kept = abs_qs.size();
        }

        // Exact 64-bit sorted-hit digest verification (matches bench_clade & bench_mover_64!)
        vector<Hit> hits, scratch;
        V verify_hits = 0, hit_digest = 14695981039346656037ULL;
        for (const auto& q : qs) {
            hits.clear();
            vlbt_locate_append(sri, q, 0, starts, pages, hits);
            fill_rc(q, rc_buf);
            vlbt_locate_append(sri, rc_buf, 1, starts, pages, hits);
            order_hits_span(hits.data(), hits.size(), scratch);
            for (const auto& h : hits) hit_digest = hit_digest_step(hit_digest, h);
            verify_hits += hits.size();
        }
        cout << fixed << setprecision(6)
             << "VLBT_LOAD load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss
             << " queries=" << qs.size() << " abs_clean=" << abs_kept
             << " total_hits=" << verify_hits << " hit_digest=" << hex << hit_digest << dec << "\n";

        auto run_t = [&](const string& task) {
            // 1 un-timed warmup pass (locate_sorted already warmed by exact verify pass above)
            if (task != "locate_sorted") {
                V warm = 0;
                if (task == "locate_unsorted") {
                    for (const auto& q : qs) {
                        hits.clear();
                        vlbt_locate_append(sri, q, 0, starts, pages, hits);
                        fill_rc(q, rc_buf);
                        vlbt_locate_append(sri, rc_buf, 1, starts, pages, hits);
                        warm += hits.size();
                    }
                } else if (task == "count") {
                    for (const auto& q : qs) { fill_rc(q, rc_buf); warm += vlbt_count_safe(sri, q) + vlbt_count_safe(sri, rc_buf); }
                } else if (task == "absent") {
                    for (const auto& q : abs_qs) { fill_rc(q, rc_buf); warm += vlbt_count_safe(sri, q) + vlbt_count_safe(sri, rc_buf); }
                    if (warm != 0) throw runtime_error("VLBT absent nonzero in warmup!");
                }
                if (task != "absent" && warm != verify_hits) throw runtime_error("VLBT hit count mismatch in warmup!");
            }

            vector<double> ts; V tot = 0;
            for (int r = 0; r < reps; ++r) {
                double ta = now_s(); V sum = 0;
                if (task == "locate_sorted" || task == "locate_unsorted") {
                    bool ds = (task == "locate_sorted");
                    for (const auto& q : qs) {
                        hits.clear();
                        vlbt_locate_append(sri, q, 0, starts, pages, hits);
                        fill_rc(q, rc_buf);
                        vlbt_locate_append(sri, rc_buf, 1, starts, pages, hits);
                        if (ds) order_hits_span(hits.data(), hits.size(), scratch);
                        sum += hits.size();
                    }
                } else if (task == "count") {
                    for (const auto& q : qs) { fill_rc(q, rc_buf); sum += vlbt_count_safe(sri, q) + vlbt_count_safe(sri, rc_buf); }
                } else if (task == "absent") {
                    for (const auto& q : abs_qs) { fill_rc(q, rc_buf); sum += vlbt_count_safe(sri, q) + vlbt_count_safe(sri, rc_buf); }
                    if (sum != 0) throw runtime_error("VLBT absent nonzero!");
                }
                ts.push_back(now_s() - ta); tot = sum;
            }
            double med = median_val(ts);
            size_t nq = max<size_t>(1, task == "absent" ? abs_qs.size() : qs.size());
            cout << fixed << setprecision(6)
                 << "VLBT_SUMMARY task=" << task << " median_s=" << med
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
