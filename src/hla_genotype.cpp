// Full-Gene HLA Diploid Genotyping Benchmark for CompacTile TLV8 (28,533 IPD-IMGT/HLA v3.66 alleles)
// Uses identical diagonal voting -> base verification -> paired-end EM calling as v1 hla_vote_genotype.cpp.
#include "compactile.hpp"
#include <cstdlib>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;
using namespace compactile;

static double now_s() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

static inline U64 pack_key_u64(U32 ref_id, int32_t diag, U32 strand) {
    return (U64(ref_id) << 33) | (U64(U32(diag + 0x40000000)) << 1) | U64(strand & 1u);
}
static inline U32 unpack_ref(U64 key) { return U32(key >> 33); }
static inline int32_t unpack_diag(U64 key) { return int32_t(U32((key >> 1) & 0xFFFFFFFFULL)) - 0x40000000; }
static inline U32 unpack_strand(U64 key) { return U32(key & 1ULL); }

struct HashVoteAgg {
    struct Slot { U64 key; U32 count; U32 stamp; };
    vector<Slot> tab;
    vector<U32> touched;
    U32 gen = 1, mask = 0;
    HashVoteAgg(size_t init_cap = 1 << 16) { tab.assign(init_cap, {0, 0, 0}); mask = U32(init_cap - 1); touched.reserve(8192); }
    static inline U64 smix64(U64 x) {
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    void grow() {
        size_t nc = tab.size() * 2;
        vector<Slot> nt(nc, {0, 0, 0});
        U32 nm = U32(nc - 1);
        vector<U32> ntouched; ntouched.reserve(touched.size() * 2);
        for (U32 idx : touched) {
            Slot s = tab[idx];
            U32 p = U32(smix64(s.key)) & nm;
            while (nt[p].stamp == gen) p = (p + 1) & nm;
            nt[p] = s; ntouched.push_back(p);
        }
        tab.swap(nt); touched.swap(ntouched); mask = nm;
    }
    inline void reset() {
        touched.clear();
        if (++gen == 0) { for (auto& s : tab) s.stamp = 0; gen = 1; }
    }
    inline void add_one(U64 key, U32 w) {
        if (touched.size() * 2 >= tab.size()) grow();
        U32 p = U32(smix64(key)) & mask;
        while (tab[p].stamp == gen) {
            if (tab[p].key == key) { tab[p].count += w; return; }
            p = (p + 1) & mask;
        }
        tab[p] = {key, w, gen};
        touched.push_back(p);
    }
};

static inline string revcomp_str(const string& s) {
    string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : (c == 'T') ? 'A' : 'N';
    }
    return r;
}

static vector<string> load_fasta(const string& path) {
    ifstream in(path); if (!in) throw runtime_error("open fasta: " + path);
    vector<string> out; string l, cur; bool in_rec = false;
    while (getline(in, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        if (l[0] == '>') { if (in_rec) { out.push_back(move(cur)); cur.clear(); } in_rec = true; }
        else { for (char& c : l) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A'); cur += l; }
    }
    if (in_rec) out.push_back(move(cur));
    return out;
}

static vector<string> load_fastq(const string& path) {
    ifstream f(path); if (!f) throw runtime_error("open fq: " + path);
    vector<string> out; string l1, l2, l3, l4;
    while (getline(f, l1) && getline(f, l2) && getline(f, l3) && getline(f, l4)) {
        if (!l2.empty() && l2.back() == '\r') l2.pop_back();
        for (char& c : l2) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
        out.push_back(move(l2));
    }
    return out;
}

static double peak_rss_mib() {
    struct rusage ru{}; getrusage(RUSAGE_SELF, &ru);
    return double(ru.ru_maxrss) / 1024.0;
}

static int hamming_clipped(const string& ref, int32_t pos, const string& qry, int max_mm) {
    int L = int(qry.size()), R = int(ref.size());
    if (pos < 0 || pos + L > R) return max_mm + 1;
    int mm = 0;
    const char* a = ref.data() + pos;
    const char* b = qry.data();
    for (int i = 0; i < L; ++i) {
        if (a[i] != b[i]) { if (++mm > max_mm) return mm; }
    }
    return mm;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        cerr << "usage: hla_vote_tlv8 <idx.tlv8> <ref.fa> <ids> <Allelelist.txt> <r1.fq> <r2.fq> <seed_step=1> [fmax=0]\n";
        return 2;
    }
    string idx_path = argv[1], ref_p = argv[2], ids_p = argv[3], alist_p = argv[4], r1_p = argv[5], r2_p = argv[6];
    U32 seed_step = U32(stoul(argv[7]));
    U64 fmax = (argc >= 9 && stoull(argv[8]) > 0) ? stoull(argv[8]) : numeric_limits<U64>::max();

    auto refs = load_fasta(ref_p);
    unordered_map<string, string> id2name;
    {
        ifstream f(alist_p); string l;
        while (getline(f, l)) {
            if (l.empty() || l[0] == '#') continue;
            auto c = l.find(',');
            if (c != string::npos) {
                string k = l.substr(0, c), v = l.substr(c + 1);
                if (!v.empty() && v.back() == '\r') v.pop_back();
                id2name[k] = v;
            }
        }
    }
    vector<string> allele_gene(refs.size()), allele_2f(refs.size());
    {
        ifstream f(ids_p); string l; size_t idx = 0;
        while (getline(f, l) && idx < refs.size()) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            auto it = id2name.find(l);
            string nm = (it != id2name.end()) ? it->second : l;
            auto st = nm.find('*');
            allele_gene[idx] = (st != string::npos) ? ("HLA-" + nm.substr(0, st)) : "UNK";
            string f2 = nm;
            size_t c1 = nm.find(':');
            if (c1 != string::npos) {
                size_t c2 = nm.find(':', c1 + 1);
                if (c2 != string::npos) f2 = nm.substr(0, c2);
            }
            allele_2f[idx] = "HLA-" + f2;
            ++idx;
        }
    }
    auto r1 = load_fastq(r1_p);
    auto r2 = load_fastq(r2_p);
    size_t npairs = min(r1.size(), r2.size());

    double t0 = now_s();
    CompacTile idx;
    idx.load(idx_path);
    double t_load = now_s() - t0;
    const U32 klen = idx.cfg.k_min;

    vector<TileHit> thits; thits.reserve(4096);
    HashVoteAgg agg1, agg2;
    double t_vote = 0.0, t_verify = 0.0;
    uint64_t total_proj_ops = 0;
    uint64_t total_chains = 0;
    const bool sb02_nogroup = (getenv("SB02_NOGROUP") != nullptr);
    const bool sb02_instr = sb02_nogroup || (getenv("SB02_INSTR") != nullptr);

    struct Cand { U32 h; int32_t pos; uint8_t strand; int mm; };
    vector<Cand> c1, c2;
    vector<vector<U32>> pair_compat; pair_compat.reserve(npairs);
    const int MAX_MM = 4;
    const U32 MIN_V_ABS = (klen == 15) ? 21 : 8;

    auto vote_one_read = [&](const string& r, HashVoteAgg& agg) {
        double tv0 = now_s();
        agg.reset();
        auto emit = [&](U32 h, int64_t d, U32 st, U32 w) {
            agg.add_one(pack_key_u64(h, int32_t(d), st), w);
            ++total_proj_ops;
        };
        if (!sb02_instr) {
            idx.vote_read(r, seed_step, fmax, thits, emit);
        } else {
            // Replica of Index::vote_read (compactile_v2.hpp) with a chain counter and an optional
            // per-seed-hit (ungrouped) projection mode. Grouped mode must reproduce the original digest.
            thits.clear();
            const U32 k = idx.cfg.k_min;
            if (idx.w1.offsets.count != 0 && r.size() >= k && seed_step != 0) {
                const U64 kmask = (U64(1) << (2u * k)) - 1ULL;
                U64 q = 0; U32 valid = 0;
                for (size_t i = 0; i < r.size(); ++i) {
                    int c = base4_safe(r[i]);
                    if (c < 0) { valid = 0; q = 0; continue; }
                    q = ((q << 2) | U64(c)) & kmask;
                    if (valid < k) ++valid;
                    if (valid < k) continue;
                    size_t p = i + 1 - k;
                    if (p % seed_step != 0) continue;
                    const size_t mark = thits.size();
                    U64 occ = 0;
                    bool ok = idx.for_each_tile_hit(q, [&](U32 id, U32 x, U32 st) -> bool {
                        occ += idx.tile_occ_cnt(id);
                        if (occ > fmax) return false;
                        int64_t td = (st == 0) ? (int64_t(x) - int64_t(p)) : (int64_t(x) + int64_t(p));
                        thits.push_back({td, id, st});
                        return true;
                    }, fmax);
                    if (!ok || occ > fmax) thits.resize(mark);
                }
                std::sort(thits.begin(), thits.end(), [](const TileHit& a, const TileHit& b) {
                    if (a.id != b.id) return a.id < b.id;
                    if (a.diag != b.diag) return a.diag < b.diag;
                    return a.strand < b.strand;
                });
                for (size_t i = 0; i < thits.size(); ) {
                    size_t j = i + 1;
                    while (!sb02_nogroup && j < thits.size() && thits[j].id == thits[i].id &&
                           thits[j].diag == thits[i].diag && thits[j].strand == thits[i].strand) ++j;
                    ++total_chains;
                    idx.emit_chain_votes(thits[i].id, thits[i].diag, thits[i].strand, U32(j - i), emit);
                    i = j;
                }
            }
        }
        t_vote += now_s() - tv0;
    };

    auto verify_read = [&](const string& r, const HashVoteAgg& agg, vector<Cand>& out) {
        double tf0 = now_s();
        out.clear();
        U32 max_v = 0;
        for (U32 slot : agg.touched) if (agg.tab[slot].count > max_v) max_v = agg.tab[slot].count;
        if (max_v < MIN_V_ABS) { t_verify += now_s() - tf0; return; }
        U32 thresh = (max_v > 2 * klen) ? max(MIN_V_ABS, max_v - 2 * klen) : MIN_V_ABS;
        string r_rc; bool have_rc = false;
        int L = int(r.size());
        int best_mm = MAX_MM + 1;
        for (U32 slot : agg.touched) {
            if (agg.tab[slot].count < thresh) continue;
            U64 key = agg.tab[slot].key;
            U32 h = unpack_ref(key);
            int32_t diag = unpack_diag(key);
            U32 st = unpack_strand(key);
            int32_t pos = (st == 0) ? diag : (diag - L + int32_t(klen));
            const string& q = (st == 0) ? r : (have_rc ? r_rc : (have_rc = true, r_rc = revcomp_str(r)));
            int cap_mm = min(MAX_MM, best_mm + 1);
            int mm = hamming_clipped(refs[h], pos, q, cap_mm);
            if (mm <= cap_mm) {
                if (mm < best_mm) best_mm = mm;
                out.push_back({h, pos, uint8_t(st), mm});
            }
        }
        if (best_mm <= MAX_MM) {
            int keep_mm = min(MAX_MM, best_mm + 1);
            out.erase(remove_if(out.begin(), out.end(), [&](const Cand& c) { return c.mm > keep_mm; }), out.end());
        } else {
            out.clear();
        }
        t_verify += now_s() - tf0;
    };

    unordered_map<U32, tuple<int32_t, uint8_t, int>> r1_map;
    r1_map.reserve(2048);
    vector<U32> compat;
    uint64_t assign_digest = 14695981039346656037ULL;
    size_t assigned_pairs = 0;
    uint64_t total_assigned_alleles = 0;

    for (size_t i = 0; i < npairs; ++i) {
        vote_one_read(r1[i], agg1);
        vote_one_read(r2[i], agg2);
        verify_read(r1[i], agg1, c1);
        verify_read(r2[i], agg2, c2);

        double tf0 = now_s();
        compat.clear();
        if (!c1.empty() && !c2.empty()) {
            r1_map.clear();
            for (const auto& x : c1) {
                auto it = r1_map.find(x.h);
                if (it == r1_map.end() || x.mm < get<2>(it->second)) r1_map[x.h] = {x.pos, x.strand, x.mm};
            }
            int best_pmm = 2 * MAX_MM + 1;
            for (const auto& y : c2) {
                auto it = r1_map.find(y.h);
                if (it != r1_map.end() && get<1>(it->second) != y.strand && abs(y.pos - get<0>(it->second)) <= 1000) {
                    int pmm = get<2>(it->second) + y.mm;
                    if (pmm < best_pmm) { best_pmm = pmm; compat.clear(); }
                    if (pmm == best_pmm) compat.push_back(y.h);
                }
            }
        }
        if (compat.empty()) {
            int b1 = MAX_MM + 1, b2 = MAX_MM + 1;
            for (const auto& x : c1) b1 = min(b1, x.mm);
            for (const auto& y : c2) b2 = min(b2, y.mm);
            if (b1 <= MAX_MM && (b2 > MAX_MM || b1 < b2)) {
                for (const auto& x : c1) if (x.mm == b1) compat.push_back(x.h);
            } else if (b2 <= MAX_MM && (b1 > MAX_MM || b2 < b1)) {
                for (const auto& y : c2) if (y.mm == b2) compat.push_back(y.h);
            }
        }
        if (!compat.empty()) {
            sort(compat.begin(), compat.end());
            compat.erase(unique(compat.begin(), compat.end()), compat.end());
            ++assigned_pairs;
            total_assigned_alleles += compat.size();
            for (U32 h : compat) assign_digest = HashVoteAgg::smix64(assign_digest ^ (U64(i) * 1000003ULL + h));
            pair_compat.push_back(compat);
        }
        t_verify += now_s() - tf0;
    }

    // Standard EM at 2-field allele resolution
    double te0 = now_s();
    unordered_map<string, U32> f2_to_id;
    vector<string> id_to_f2, id_to_gene;
    vector<U32> hap_to_f2(refs.size(), 0);
    for (size_t h = 0; h < refs.size(); ++h) {
        auto it = f2_to_id.find(allele_2f[h]);
        if (it == f2_to_id.end()) {
            U32 gid = U32(id_to_f2.size());
            f2_to_id[allele_2f[h]] = gid;
            id_to_f2.push_back(allele_2f[h]);
            id_to_gene.push_back(allele_gene[h]);
            hap_to_f2[h] = gid;
        } else {
            hap_to_f2[h] = it->second;
        }
    }
    size_t M2 = id_to_f2.size();
    vector<vector<U32>> pair_2f; pair_2f.reserve(pair_compat.size());
    vector<double> abund(M2, 0.0), next_ab(M2, 0.0);
    vector<U32> active;
    vector<uint8_t> is_act(M2, 0);
    vector<U32> tmp2;
    for (const auto& vc : pair_compat) {
        tmp2.clear();
        for (U32 h : vc) tmp2.push_back(hap_to_f2[h]);
        sort(tmp2.begin(), tmp2.end());
        tmp2.erase(unique(tmp2.begin(), tmp2.end()), tmp2.end());
        double w = 1.0 / double(tmp2.size());
        for (U32 g : tmp2) {
            abund[g] += w;
            if (!is_act[g]) { is_act[g] = 1; active.push_back(g); }
        }
        pair_2f.push_back(tmp2);
    }
    int em_iters = 0;
    for (int it = 0; it < 1000; ++it) {
        em_iters = it + 1;
        for (U32 g : active) next_ab[g] = 0.0;
        for (const auto& vc : pair_2f) {
            double s = 0.0;
            for (U32 g : vc) s += abund[g];
            if (s <= 0.0) continue;
            double inv = 1.0 / s;
            for (U32 g : vc) next_ab[g] += abund[g] * inv;
        }
        double diff = 0.0;
        for (U32 g : active) { diff += fabs(next_ab[g] - abund[g]); abund[g] = next_ab[g]; }
        if (diff < 1e-4) break;
    }
    map<string, map<string, double>> gene_2f;
    for (U32 g : active) {
        if (abund[g] > 0.01) gene_2f[id_to_gene[g]][id_to_f2[g]] += abund[g];
    }
    double t_em = now_s() - te0;
    double t_total = now_s() - t0;

    cout << fixed << setprecision(4)
         << "GENOTYPE_RESULT mode=tlv8 k=" << klen << " step=" << seed_step
         << " npairs=" << npairs << " assigned=" << assigned_pairs
         << " avg_alleles=" << (assigned_pairs ? double(total_assigned_alleles) / assigned_pairs : 0.0)
         << " em_iters=" << em_iters
         << " load_s=" << t_load << " vote_s=" << t_vote << " verify_s=" << t_verify << " em_s=" << t_em
         << " total_s=" << t_total << " rss_mib=" << peak_rss_mib()
         << " proj_ops=" << total_proj_ops << " chains=" << total_chains << " nogroup=" << sb02_nogroup
         << " digest=" << hex << assign_digest << dec << "\n";

    for (const string g : {"HLA-A", "HLA-B", "HLA-C"}) {
        auto it = gene_2f.find(g);
        if (it == gene_2f.end()) { cout << "  CALL " << g << ": NONE\n"; continue; }
        vector<pair<double, string>> v;
        for (const auto& kv : it->second) v.push_back({kv.second, kv.first});
        sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        string c1s = v[0].second;
        string c2s = (v.size() >= 2 && v[1].first >= 0.15 * v[0].first) ? v[1].second : v[0].second;
        cout << "  CALL " << g << ": " << c1s << " " << c2s << " (top1=" << setprecision(1) << v[0].first;
        if (v.size() >= 2) cout << ", top2=" << v[1].second << ":" << v[1].first;
        cout << ")" << setprecision(4) << "\n";
    }
    return 0;
}
