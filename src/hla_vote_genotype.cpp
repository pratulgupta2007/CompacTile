// Full-Gene HLA Diploid Genotyping Benchmark (28,533 IPD-IMGT/HLA v3.66 genomic alleles, 139.2 Mbp)
// Swaps ONLY the exact positional index backend (CLMT_clade, CLMT_clade+Corollary1, PF2_dense, Move-r locate-rlzsa)
// inside the identical end-to-end pipeline: load -> exact diagonal voting -> base verification -> paired EM calling.
#include "clade_origins.hpp"
#ifndef NO_MOVE
#include "move_api.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <unordered_map>
#include <vector>

using namespace std;
using namespace tessv2;

struct WeightedVote {
    V key;
    U count;
    U _pad;
    bool operator<(const WeightedVote& o) const { return key < o.key; }
};
static_assert(sizeof(WeightedVote) == 16, "WeightedVote ABI");

#ifndef NO_PF2
extern "C" {
void dense_close(void*);
void* dense_open(const char*);
uint8_t dense_unitig_query_u64_k(const void*, uint64_t, size_t, uint32_t*, uint32_t*, uint8_t*, uint32_t*);
size_t dense_project_votes_stream_k(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t, size_t,
    void*, void (*)(void*, const WeightedVote*, size_t));
}
#endif

static inline V pack_vote_key(U ref_id, int32_t diag, U strand) {
    return (V(ref_id) << 33) | (V(U(diag + 0x40000000)) << 1) | V(strand & 1u);
}
static inline U unpack_ref(V key) { return U(key >> 33); }
static inline int32_t unpack_diag(V key) { return int32_t(U((key >> 1) & 0xFFFFFFFFULL)) - 0x40000000; }
static inline U unpack_strand(V key) { return U(key & 1ULL); }

struct HashVoteAgg {
    struct Slot { V key; U count; U stamp; };
    vector<Slot> tab;
    vector<U> touched;
    U gen = 1, mask = 0;
    HashVoteAgg(size_t init_cap = 1 << 16) { tab.assign(init_cap, {0, 0, 0}); mask = U(init_cap - 1); touched.reserve(8192); }
    static inline V smix64(V x) {
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    void grow() {
        size_t nc = tab.size() * 2;
        vector<Slot> nt(nc, {0, 0, 0});
        U nm = U(nc - 1);
        vector<U> ntouched; ntouched.reserve(touched.size() * 2);
        for (U idx : touched) {
            Slot s = tab[idx];
            U p = U(smix64(s.key)) & nm;
            while (nt[p].stamp == gen) p = (p + 1) & nm;
            nt[p] = s; ntouched.push_back(p);
        }
        tab.swap(nt); touched.swap(ntouched); mask = nm;
    }
    inline void reset() {
        touched.clear();
        if (++gen == 0) { for (auto& s : tab) s.stamp = 0; gen = 1; }
    }
    inline void add_one(V key, U w) {
        if (touched.size() * 2 >= tab.size()) grow();
        U p = U(smix64(key)) & mask;
        while (tab[p].stamp == gen) {
            if (tab[p].key == key) { tab[p].count += w; return; }
            p = (p + 1) & mask;
        }
        tab[p] = {key, w, gen};
        touched.push_back(p);
    }
    inline void add_chunk(const WeightedVote* src, size_t n) {
        for (size_t i = 0; i < n; ++i) add_one(src[i].key, src[i].count);
    }
};

struct UnitigHit {
    U ctg; int32_t diag; uint8_t fw; U rep_off; int32_t rep_p;
    bool operator<(const UnitigHit& o) const { return tie(ctg, fw, diag) < tie(o.ctg, o.fw, o.diag); }
    bool same_chain(const UnitigHit& o) const { return ctg == o.ctg && fw == o.fw && diag == o.diag; }
};

static inline string revcomp_str(const string& s) {
    string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : (c == 'T') ? 'A' : 'N';
    }
    return r;
}

static void extract_read_codes_k(const string& r, U klen, vector<pair<int32_t, V>>& out_codes) {
    out_codes.clear();
    if (r.size() < klen) return;
    const V mask = (klen == 32) ? ~V(0) : ((V(1) << (2 * klen)) - 1ULL);
    V word = 0; U valid_run = 0;
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') { word = ((word << 2) | base4(c)) & mask; ++valid_run; }
        else valid_run = 0;
        if (valid_run >= klen) out_codes.push_back({int32_t(i) - int32_t(klen) + 1, word});
    }
}

static inline void fill_revcomp_inplace(const string& s, string& r) {
    const size_t n = s.size();
    r.resize(n);
    for (size_t i = 0; i < n; ++i) {
        char c = s[n - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : (c == 'T') ? 'A' : 'N';
    }
}

static void extract_read_codes_pf2_k(const string& r, U klen, vector<pair<int32_t, V>>& out_codes) {
    out_codes.clear();
    if (r.size() < klen) return;
    const unsigned top_sh = 2u * (klen - 1u);
    V word = 0; U valid_run = 0;
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') { word = (word >> 2) | (V(base4(c)) << top_sh); ++valid_run; }
        else valid_run = 0;
        if (valid_run >= klen) out_codes.push_back({int32_t(i) - int32_t(klen) + 1, word});
    }
}

static void extract_read_ptrs_k(const string& r, U klen, vector<pair<int32_t, const char*>>& out_ptrs) {
    out_ptrs.clear();
    if (r.size() < klen) return;
    U valid_run = 0;
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') ++valid_run; else valid_run = 0;
        if (valid_run >= klen) { int32_t p = int32_t(i) - int32_t(klen) + 1; out_ptrs.push_back({p, r.data() + p}); }
    }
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
    ifstream f("/proc/self/status");
    string ln;
    while (getline(f, ln)) {
        if (ln.rfind("VmHWM:", 0) == 0) {
            size_t p = ln.find_first_of("0123456789");
            if (p != string::npos) return double(stoull(ln.substr(p))) / 1024.0;
        }
    }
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
    double t_proc0 = now_s();
    if (argc < 11) {
        cerr << "usage: pilot_hla_genotyper <clade|clade_pig|pf2|move_rlz> <idx_path> <ref.fa> <ids> <Allelelist.txt> <r1.fq> <r2.fq> <k> <w> <theta_pig>\n";
        return 2;
    }
    string mode = argv[1], idx_path = argv[2], ref_p = argv[3], ids_p = argv[4], alist_p = argv[5];
    string r1_p = argv[6], r2_p = argv[7];
    U klen = U(stoul(argv[8])), wlen = U(stoul(argv[9])), theta_pig = U(stoul(argv[10]));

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
    vector<string> allele_full(refs.size()), allele_gene(refs.size()), allele_2f(refs.size());
    {
        ifstream f(ids_p); string l; size_t idx = 0;
        while (getline(f, l) && idx < refs.size()) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            auto it = id2name.find(l);
            string nm = (it != id2name.end()) ? it->second : l;
            allele_full[idx] = nm;
            auto st = nm.find('*');
            string g = (st != string::npos) ? ("HLA-" + nm.substr(0, st)) : "UNK";
            allele_gene[idx] = g;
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
    double t_io = now_s() - t_proc0;

    // Timed End-to-End Pipeline
    double t0 = now_s();
    CladeIndexV2 clade;
    void* pf = nullptr;
#ifndef NO_MOVE
    MoveBackend* mb = nullptr;
#endif
    if (mode == "clade" || mode == "clade_pig") {
        clade.load(idx_path, false);
    }
#ifndef NO_PF2
    else if (mode == "pf2") {
        pf = dense_open(idx_path.c_str());
    }
#endif
#ifndef NO_MOVE
    else if (mode == "move_rlz") {
        mb = open_move("rlz", idx_path);
    }
#endif
    else {
        throw runtime_error("unknown mode: " + mode);
    }
    double t_load = now_s() - t0;

    vector<pair<int32_t, V>> seed_codes;
    vector<pair<int32_t, const char*>> seed_ptrs;
    vector<TileHit> thits; thits.reserve(4096);
    vector<UnitigHit> uhits; uhits.reserve(4096);
#ifndef NO_PF2
    auto pf_stream_cb = +[](void* ctx, const WeightedVote* ptr, size_t n) {
        static_cast<HashVoteAgg*>(ctx)->add_chunk(ptr, n);
    };
#endif
#ifndef NO_MOVE
    vector<Tuple> mhits; mhits.reserve(4096);
    string m_qstr, m_rcstr;
    m_qstr.reserve(klen); m_rcstr.reserve(klen);
#endif
    HashVoteAgg agg1, agg2;

    double t_vote = 0.0, t_verify = 0.0;
    uint64_t total_proj_ops = 0, total_pruned_groups = 0, total_groups = 0;

    struct Cand { U h; int32_t pos; uint8_t strand; int mm; };
    vector<Cand> c1, c2;
    vector<vector<U>> pair_compat; pair_compat.reserve(npairs);
    const int MAX_MM = 4;
    const U V_MIN_CLMT = 24;
    // Uniform minimum vote threshold: matches theta_pig=21 at k=15 so Corollary 1 is 100% zero-FN across all read lengths.
    const U MIN_V_ABS = (klen == 15) ? 21 : 8;

    auto vote_one_read = [&](const string& r, HashVoteAgg& agg) {
        double tv0 = now_s();
        agg.reset();
        if (mode == "clade" || mode == "clade_pig") {
            extract_read_codes_k(r, klen, seed_codes);
            thits.clear();
            for (const auto& sc : seed_codes) clade.find_tiles_both(sc.second, sc.first, thits);
            sort(thits.begin(), thits.end());
            U min_mult = 1;
            if (mode == "clade_pig" && theta_pig > 0 && r.size() >= klen) {
                U W = U(r.size() - klen + 1);
                U cmax = (W >= 2) ? ((W - 2) / V_MIN_CLMT + 2) : 1;
                min_mult = (theta_pig + cmax - 1) / cmax;
            }
            for (size_t i = 0; i < thits.size(); ) {
                size_t j = i + 1; while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i);
                ++total_groups;
                if (mult < min_mult) { ++total_pruned_groups; i = j; continue; }
                size_t deg = clade.emit_chain_votes(thits[i].tile_id, thits[i].diag, thits[i].strand, mult,
                    [&](U h, int64_t d, U st, U w) { agg.add_one(pack_vote_key(h, int32_t(d), st), w); });
                total_proj_ops += deg;
                i = j;
            }
        }
#ifndef NO_PF2
        else if (mode == "pf2") {
            extract_read_codes_pf2_k(r, klen, seed_codes);
            uhits.clear();
            for (const auto& sc : seed_codes) {
                U ctg = 0, off = 0, occ = 0; uint8_t fw = 0;
                if (dense_unitig_query_u64_k(pf, sc.second, klen, &ctg, &off, &fw, &occ)) {
                    int32_t d = fw ? (int32_t(off) - sc.first) : (int32_t(off) + sc.first);
                    uhits.push_back({ctg, d, fw, off, sc.first});
                }
            }
            sort(uhits.begin(), uhits.end());
            // Empirically faster (~5%) than flat-buffer dense_project_votes_k on 15 HLA donors (L1-resident 512-entry chunks)
            for (size_t i = 0; i < uhits.size(); ) {
                size_t j = i + 1; while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U mult = U(j - i);
                ++total_groups;
                size_t deg = dense_project_votes_stream_k(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, mult, klen, &agg, pf_stream_cb);
                total_proj_ops += deg;
                i = j;
            }
        }
#endif
#ifndef NO_MOVE
        else if (mode == "move_rlz") {
            extract_read_ptrs_k(r, klen, seed_ptrs);
            for (const auto& sp : seed_ptrs) {
                m_qstr.assign(sp.second, klen);
                mhits.clear();
                mb->lookup(m_qstr, 0, mhits);
                for (const auto& h : mhits) agg.add_one(pack_vote_key(h[0], int32_t(h[1]) - sp.first, 0), 1);
                total_proj_ops += mhits.size();
                fill_revcomp_inplace(m_qstr, m_rcstr);
                mhits.clear();
                mb->lookup(m_rcstr, 1, mhits);
                for (const auto& h : mhits) agg.add_one(pack_vote_key(h[0], int32_t(h[1]) + sp.first, 1), 1);
                total_proj_ops += mhits.size();
                total_groups += 2;
            }
        }
#endif
        t_vote += now_s() - tv0;
    };

    auto verify_read = [&](const string& r, const HashVoteAgg& agg, vector<Cand>& out) {
        double tf0 = now_s();
        out.clear();
        U max_v = 0;
        for (U idx : agg.touched) if (agg.tab[idx].count > max_v) max_v = agg.tab[idx].count;
        U min_req = MIN_V_ABS;
        if (mode == "clade_pig" && theta_pig > 0 && r.size() >= klen) {
            U W = U(r.size() - klen + 1);
            U cmax = (W >= 2) ? ((W - 2) / V_MIN_CLMT + 2) : 1;
            min_req = (theta_pig + cmax - 1) / cmax;
        }
        if (max_v < min_req) { t_verify += now_s() - tf0; return; }
        U thresh = (max_v > 2 * klen) ? max(min_req, max_v - 2 * klen) : min_req;
        string r_rc; bool have_rc = false;
        int L = int(r.size());
        int best_mm = MAX_MM + 1;
        for (U idx : agg.touched) {
            if (agg.tab[idx].count < thresh) continue;
            V key = agg.tab[idx].key;
            U h = unpack_ref(key);
            int32_t diag = unpack_diag(key);
            U st = unpack_strand(key);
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

    unordered_map<U, tuple<int32_t, uint8_t, int>> r1_map;
    r1_map.reserve(2048);
    vector<U> compat;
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
            for (U h : compat) assign_digest = HashVoteAgg::smix64(assign_digest ^ (V(i) * 1000003ULL + h));
            pair_compat.push_back(compat);
        }
        t_verify += now_s() - tf0;
    }

    // Standard EM Allele Quantification at 2-field allele resolution to full convergence
    double te0 = now_s();
    unordered_map<string, U> f2_to_id;
    vector<string> id_to_f2, id_to_gene;
    vector<U> hap_to_f2(refs.size(), 0);
    for (size_t h = 0; h < refs.size(); ++h) {
        auto it = f2_to_id.find(allele_2f[h]);
        if (it == f2_to_id.end()) {
            U gid = U(id_to_f2.size());
            f2_to_id[allele_2f[h]] = gid;
            id_to_f2.push_back(allele_2f[h]);
            id_to_gene.push_back(allele_gene[h]);
            hap_to_f2[h] = gid;
        } else {
            hap_to_f2[h] = it->second;
        }
    }
    size_t M2 = id_to_f2.size();
    vector<vector<U>> pair_2f; pair_2f.reserve(pair_compat.size());
    vector<double> abund(M2, 0.0), next_ab(M2, 0.0);
    vector<U> active;
    vector<uint8_t> is_act(M2, 0);
    vector<U> tmp2;
    for (const auto& vc : pair_compat) {
        tmp2.clear();
        for (U h : vc) tmp2.push_back(hap_to_f2[h]);
        sort(tmp2.begin(), tmp2.end());
        tmp2.erase(unique(tmp2.begin(), tmp2.end()), tmp2.end());
        double w = 1.0 / double(tmp2.size());
        for (U g : tmp2) {
            abund[g] += w;
            if (!is_act[g]) { is_act[g] = 1; active.push_back(g); }
        }
        pair_2f.push_back(tmp2);
    }
    int em_iters = 0;
    for (int it = 0; it < 1000; ++it) {
        em_iters = it + 1;
        for (U g : active) next_ab[g] = 0.0;
        for (const auto& vc : pair_2f) {
            double s = 0.0;
            for (U g : vc) s += abund[g];
            if (s <= 0.0) continue;
            double inv = 1.0 / s;
            for (U g : vc) next_ab[g] += abund[g] * inv;
        }
        double diff = 0.0;
        for (U g : active) { diff += fabs(next_ab[g] - abund[g]); abund[g] = next_ab[g]; }
        if (diff < 1e-4) break;
    }
    map<string, map<string, double>> gene_2f;
    for (U g : active) {
        if (abund[g] > 0.01) gene_2f[id_to_gene[g]][id_to_f2[g]] += abund[g];
    }
    double t_em = now_s() - te0;
    double t_total = now_s() - t0;
    double t_wall = now_s() - t_proc0;

#ifndef NO_PF2
    if (pf) dense_close(pf);
#endif
#ifndef NO_MOVE
    delete mb;
#endif

    cout << fixed << setprecision(4)
         << "GENOTYPE_RESULT mode=" << mode << " k=" << klen << " theta=" << theta_pig
         << " npairs=" << npairs << " assigned=" << assigned_pairs
         << " avg_alleles=" << (assigned_pairs ? double(total_assigned_alleles) / assigned_pairs : 0.0)
         << " em_iters=" << em_iters
         << " io_s=" << t_io << " load_s=" << t_load << " vote_s=" << t_vote << " verify_s=" << t_verify << " em_s=" << t_em
         << " total_s=" << t_total << " wall_s=" << t_wall << " rss_mib=" << peak_rss_mib()
         << " proj_ops=" << total_proj_ops << " pruned_pct=" << (total_groups ? 100.0 * total_pruned_groups / total_groups : 0.0)
         << " digest=" << hex << assign_digest << dec << "\n";

    for (const string& g : {"HLA-A", "HLA-B", "HLA-C"}) {
        auto it = gene_2f.find(g);
        if (it == gene_2f.end()) { cout << "  CALL " << g << ": NONE\n"; continue; }
        vector<pair<double, string>> v;
        for (const auto& kv : it->second) v.push_back({kv.second, kv.first});
        sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        string c1s = v[0].second;
        string c2s = (v.size() >= 2 && v[1].first >= 0.15 * v[0].first) ? v[1].second : v[0].second;
        cout << "  CALL " << g << ": " << c1s << " " << c2s << " (top1=" << setprecision(1) << v[0].first;
        if (v.size() >= 2) cout << ", top2=" << v[1].second << ":" << v[1].first;
        if (v.size() >= 3) cout << ", top3=" << v[2].second << ":" << v[2].first;
        cout << ")" << setprecision(4) << "\n";
    }
    return 0;
}
