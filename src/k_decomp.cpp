// Exact k in {15, 21, 31} single-haplotype vs. pooled de Bruijn unitig occurrence & read-level
// deferred projection (rho) counter vs. CLMT (r=23, s=16) on arbitrary FASTA + FASTQ inputs.
#include <algorithm>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using u32 = uint32_t;
using u64 = uint64_t;

static inline u64 b4(char c) {
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: throw runtime_error("non-ACGT"); }
}
static inline u32 mix32(u32 x) { x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; return x ^ (x >> 16); }

static inline u64 rc_bits(u64 w, int k) {
    u64 r = 0;
    for (int i = 0; i < k; ++i) { r = (r << 2) | (3ULL ^ (w & 3ULL)); w >>= 2; }
    return r;
}

static vector<string> read_fasta(const string& p) {
    ifstream f(p);
    if (!f) throw runtime_error("cannot open " + p);
    vector<string> out; string ln, cur;
    while (getline(f, ln)) {
        if (!ln.empty() && ln.back() == '\r') ln.pop_back();
        if (ln.empty()) continue;
        if (ln[0] == '>') { if (!cur.empty()) { out.push_back(move(cur)); cur.clear(); } }
        else cur += ln;
    }
    if (!cur.empty()) out.push_back(move(cur));
    return out;
}

static vector<string> read_fastq(const vector<string>& paths, size_t max_r) {
    vector<string> out;
    for (const auto& p : paths) {
        ifstream f(p);
        if (!f) throw runtime_error("cannot open " + p);
        string h1, seq, h3, q;
        while (getline(f, h1) && getline(f, seq) && getline(f, h3) && getline(f, q)) {
            if (!seq.empty() && seq.back() == '\r') seq.pop_back();
            out.push_back(move(seq));
            if (max_r && out.size() >= max_r) return out;
        }
    }
    return out;
}

// Count canonical edge-centric compacted dBG unitig occurrences for a set of sequences
struct DBGStats {
    u64 occs = 0;
    u64 direct_proj = 0;
    u64 deferred_proj = 0;
};

static u64 count_unitig_occs_single_seq(const string& s, int k) {
    if (s.size() < size_t(k)) return 0;
    u64 kmask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
    u64 mmask = (1ULL << (2 * (k - 1))) - 1ULL;
    // Canonical (k-1)-mer oriented out/in degrees (bidirected dBG, matching TwoPaCo / Cuttlefish / Pufferfish)
    unordered_map<u64, uint8_t> node_adj; // bit 0..3: outgoing on fwd side, bit 4..7: outgoing on rev side
    node_adj.reserve(s.size() * 2);
    u64 cur = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        cur = ((cur << 2) | b4(s[i])) & kmask;
        if (i + 1 >= size_t(k)) {
            u64 u = cur >> 2, v = cur & mmask;
            u64 ru = rc_bits(u, k - 1), rv = rc_bits(v, k - 1);
            u64 cu = min(u, ru); bool fu = (u <= ru);
            u64 cv = min(v, rv); bool fv = (v <= rv);
            uint8_t b_out = uint8_t(cur & 3ULL);
            uint8_t b_in = uint8_t(cur >> (2 * (k - 1)));
            node_adj[cu] |= uint8_t(1u << (fu ? b_out : (4 + (3 ^ b_out))));
            node_adj[cv] |= uint8_t(1u << (fv ? (4 + b_in) : (3 ^ b_in)));
        }
    }
    auto pop4 = [](uint8_t x) { return __builtin_popcount(x & 15u); };
    // Walk sequence: break between k-mer i-1 and k-mer i iff shared (k-1)-mer branches on either side (or self-loop/palindrome)
    u64 occs = 1;
    cur = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        cur = ((cur << 2) | b4(s[i])) & kmask;
        if (i + 1 > size_t(k)) {
            u64 mid = (cur >> 2) & mmask;
            u64 rmid = rc_bits(mid, k - 1);
            u64 cm = min(mid, rmid);
            uint8_t adj = node_adj[cm];
            if (mid == rmid || pop4(adj) > 1 || pop4(adj >> 4) > 1) ++occs;
        }
    }
    return occs;
}

// Compute CLMT cuts (r=23, s=16, M=256) for arbitrary odd k!
static vector<u32> clmt_cuts_k(const string& s, int k, u32 r = 23, u32 cs = 16, u32 M = 256) {
    if (s.size() < size_t(k)) return {};
    if (M < 2) throw runtime_error("clmt_cuts_k requires M >= 2");
    if (cs == 0 || (cs & 1u) || cs > 16) throw runtime_error("clmt_cuts_k requires even cs in [2,16]");
    u32 N = u32(s.size()), h = u32((k - 1) / 2), sh = cs / 2;
    vector<u32> cuts; cuts.push_back(h);
    if (N >= cs) {
        u32 ng = N - cs + 1;
        vector<u32> hs(ng);
        u32 fw = 0, rcw = 0, st = 2 * (cs - 1);
        u32 fw_mask = (cs == 16) ? ~u32(0) : ((1u << (2 * cs)) - 1u);
        for (u32 i = 0; i < N; ++i) {
            u32 b = u32(b4(s[i]));
            fw = ((fw << 2) | b) & fw_mask;
            rcw = (rcw >> 2) | ((3u ^ b) << st);
            if (i + 1 >= cs) hs[i + 1 - cs] = mix32(min(fw, rcw));
        }
        if (ng > 2 * r) {
            u32 W = 2 * r + 1; deque<u32> dq;
            for (u32 right = 0; right < ng; ++right) {
                while (!dq.empty() && hs[dq.back()] > hs[right]) dq.pop_back();
                dq.push_back(right);
                if (right + 1 >= W) {
                    u32 left = right + 1 - W;
                    while (dq.front() < left) dq.pop_front();
                    u32 ctr = left + r;
                    if (dq.front() == ctr && (dq.size() == 1 || hs[dq[1]] > hs[ctr])) {
                        u32 gp = ctr + sh;
                        if (gp > h && gp < N - h) cuts.push_back(gp);
                    }
                }
            }
        }
    }
    cuts.push_back(N - h);
    auto split_long = [&](auto&& self, u32 a, u32 b, vector<u32>& out) -> void {
        if (b - a <= M) return;
        u32 len = b - a, mid;
        if ((len & 1u) == 0) mid = a + len / 2;
        else {
            bool rlt = false;
            for (u32 i = 0; i < len; ++i) {
                u32 cf = u32(b4(s[a + i])), cr = 3u ^ u32(b4(s[b - 1 - i]));
                if (cr != cf) { rlt = (cr < cf); break; }
            }
            mid = a + (rlt ? (len / 2 + 1) : (len / 2));
        }
        self(self, a, mid, out);
        out.push_back(mid);
        self(self, mid, b, out);
    };
    vector<u32> fc; fc.push_back(cuts[0]);
    for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        split_long(split_long, cuts[i], cuts[i + 1], fc);
        fc.push_back(cuts[i + 1]);
    }
    return fc;
}

int main(int argc, char** argv) {
    if (argc < 4) { cerr << "usage: k_decomp <ref.fa> <k> <max_reads> [fq1 ...]\n"; return 2; }
    auto seqs = read_fasta(argv[1]);
    int k = stoi(argv[2]);
    if ((k & 1) == 0 || k < 11 || k > 31) { cerr << "k must be odd in [11,31]\n"; return 2; }
    size_t max_r = stoull(argv[3]);
    vector<string> fqs;
    for (int i = 4; i < argc; ++i) fqs.push_back(argv[i]);
    auto reads = fqs.empty() ? vector<string>{} : read_fastq(fqs, max_r);

    u64 kmask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
    u64 mmask = (1ULL << (2 * (k - 1))) - 1ULL;

    // 1. Single-haplotype unitig occurrences (sampled every 20th if >5000 seqs like HLA, exact if <=1000)
    u64 solo_sum = 0, solo_n = 0;
    size_t stride_solo = (seqs.size() > 2000) ? 20 : 1;
    for (size_t i = 0; i < seqs.size(); i += stride_solo) {
        solo_sum += count_unitig_occs_single_seq(seqs[i], k);
        ++solo_n;
    }
    double solo_est_total = double(solo_sum) * (double(seqs.size()) / double(solo_n));

    // 2. Pooled dBG node adjacency
    unordered_map<u64, uint8_t> node_adj;
    node_adj.reserve(1 << 20);
    for (const auto& s : seqs) {
        if ((int)s.size() < k) continue;
        u64 cur = 0;
        for (int i = 0; i < (int)s.size(); ++i) {
            cur = ((cur << 2) | b4(s[i])) & kmask;
            if (i + 1 >= k) {
                u64 u = cur >> 2, v = cur & mmask;
                u64 ru = rc_bits(u, k - 1), rv = rc_bits(v, k - 1);
                u64 cu = min(u, ru); bool fu = (u <= ru);
                u64 cv = min(v, rv); bool fv = (v <= rv);
                uint8_t b_out = uint8_t(cur & 3ULL);
                uint8_t b_in = uint8_t(cur >> (2 * (k - 1)));
                node_adj[cu] |= uint8_t(1u << (fu ? b_out : (4 + (3 ^ b_out))));
                node_adj[cv] |= uint8_t(1u << (fv ? (4 + b_in) : (3 ^ b_in)));
            }
        }
    }
    auto pop4 = [](uint8_t x) { return __builtin_popcount(x & 15u); };
    auto is_branch = [&](u64 mid) {
        u64 rmid = rc_bits(mid, k - 1);
        if (mid == rmid) return true;
        uint8_t adj = node_adj[min(mid, rmid)];
        return pop4(adj) > 1 || pop4(adj >> 4) > 1;
    };

    // Walk pooled sequences to assign canonical unitigs + counts + k-mer -> list of (unitig_id, offset, fw)
    unordered_map<u64, vector<pair<u32, u32>>> kmer_to_u; // canon_kmer -> list of (uid, (off<<1)|fw)
    vector<u32> u_occ_cnt;
    unordered_map<string, u32> u_str_id;
    u64 pooled_u_occs = 0;
    for (const auto& s : seqs) {
        if ((int)s.size() < k) continue;
        int n_km = (int)s.size() - k + 1;
        vector<int> starts; starts.push_back(0);
        u64 cur = 0;
        for (int i = 0; i < (int)s.size(); ++i) {
            cur = ((cur << 2) | b4(s[i])) & kmask;
            if (i + 1 > k) {
                u64 mid = (cur >> 2) & mmask;
                if (is_branch(mid)) starts.push_back(i + 1 - k);
            }
        }
        starts.push_back(n_km);
        pooled_u_occs += starts.size() - 1;
        if (!reads.empty()) {
            for (size_t j = 0; j + 1 < starts.size(); ++j) {
                int a = starts[j], b = starts[j + 1]; // owns k-mers [a, b)
                string sub = s.substr(a, (b - a) + k - 1);
                string rsub = sub; reverse(rsub.begin(), rsub.end());
                for (char& c : rsub) c = "TGCA"[b4(c)];
                bool flip = (rsub < sub);
                string key = flip ? move(rsub) : move(sub);
                auto [it, added] = u_str_id.try_emplace(key, u32(u_occ_cnt.size()));
                if (added) {
                    u32 uid = it->second;
                    u_occ_cnt.push_back(0);
                    const string& ks = it->first;
                    u64 w = 0, rw = 0; int ts = 2 * (k - 1);
                    for (int p = 0; p < (int)ks.size(); ++p) {
                        u64 bb = b4(ks[p]);
                        w = ((w << 2) | bb) & kmask;
                        rw = (rw >> 2) | ((3ULL ^ bb) << ts);
                        if (p + 1 >= k) {
                            u32 off = u32(p + 1 - k);
                            bool is_fw = (w <= rw);
                            kmer_to_u[min(w, rw)].push_back({uid, (off << 1) | (is_fw ? 1u : 0u)});
                        }
                    }
                }
                ++u_occ_cnt[it->second];
            }
        }
    }

    // CLMT tile origins & k-mer -> tile hits for reads
    u64 clmt_origins = 0;
    unordered_map<string, u32> t_str_id;
    vector<u32> t_occ_cnt;
    unordered_map<u64, vector<pair<u32, u32>>> kmer_to_t; // canon_kmer -> list of (tid, (off<<1)|fw)
    int h = (k - 1) / 2;
    for (const auto& s : seqs) {
        if ((int)s.size() < k) continue;
        auto cuts = clmt_cuts_k(s, k);
        clmt_origins += cuts.size() - 1;
        if (!reads.empty()) {
            for (size_t j = 0; j + 1 < cuts.size(); ++j) {
                u32 ca = cuts[j], cb = cuts[j + 1], n = cb - ca;
                string sub = s.substr(ca - h, n + k - 1);
                string rsub = sub; reverse(rsub.begin(), rsub.end());
                for (char& c : rsub) c = "TGCA"[b4(c)];
                bool flip = (rsub < sub);
                string key = flip ? move(rsub) : move(sub);
                auto [it, added] = t_str_id.try_emplace(key, u32(t_occ_cnt.size()));
                if (added) {
                    u32 tid = it->second;
                    t_occ_cnt.push_back(0);
                    const string& ks = it->first;
                    u64 w = 0, rw = 0; int ts = 2 * (k - 1);
                    for (int p = 0; p < (int)ks.size(); ++p) {
                        u64 bb = b4(ks[p]);
                        w = ((w << 2) | bb) & kmask;
                        rw = (rw >> 2) | ((3ULL ^ bb) << ts);
                        if (p + 1 >= k) {
                            u32 off = u32(p + 1 - k);
                            bool is_fw = (w <= rw);
                            kmer_to_t[min(w, rw)].push_back({tid, (off << 1) | (is_fw ? 1u : 0u)});
                        }
                    }
                }
                ++t_occ_cnt[it->second];
            }
        }
    }

    // Exact read-level step=1 deferred projections (Unitig vs CLMT)
    u64 u_dir = 0, u_def = 0, t_dir = 0, t_def = 0;
    if (!reads.empty()) {
        vector<tuple<u32, int32_t, uint8_t>> ug, tg;
        for (const auto& r : reads) {
            ug.clear(); tg.clear();
            u64 w = 0, rw = 0; int ts = 2 * (k - 1), vrun = 0;
            for (int i = 0; i < (int)r.size(); ++i) {
                char c = r[i];
                if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                    u64 bb = b4(c);
                    w = ((w << 2) | bb) & kmask;
                    rw = (rw >> 2) | ((3ULL ^ bb) << ts);
                    if (++vrun >= k) {
                        int32_t p = i + 1 - k;
                        bool q_fw = (w <= rw);
                        u64 ck = q_fw ? w : rw;
                        auto iu = kmer_to_u.find(ck);
                        if (iu != kmer_to_u.end()) {
                            for (auto [uid, code_off] : iu->second) {
                                u32 off = code_off >> 1;
                                bool u_fw = (code_off & 1u) != 0;
                                uint8_t sgn = (q_fw == u_fw) ? 0 : 1;
                                int32_t d = (sgn == 0) ? (int32_t(off) - p) : (int32_t(off) + p);
                                ug.push_back({uid, d, sgn});
                            }
                        }
                        auto it = kmer_to_t.find(ck);
                        if (it != kmer_to_t.end()) {
                            for (auto [tid, code_off] : it->second) {
                                u32 off = code_off >> 1;
                                bool t_fw = (code_off & 1u) != 0;
                                uint8_t sgn = (q_fw == t_fw) ? 0 : 1;
                                int32_t d = (sgn == 0) ? (int32_t(off) - p) : (int32_t(off) + p);
                                tg.push_back({tid, d, sgn});
                            }
                        }
                    }
                } else vrun = 0;
            }
            sort(ug.begin(), ug.end());
            for (size_t i = 0; i < ug.size(); ) {
                size_t j = i + 1; while (j < ug.size() && ug[j] == ug[i]) ++j;
                u64 c = u_occ_cnt[get<0>(ug[i])];
                u_def += c; u_dir += u64(j - i) * c;
                i = j;
            }
            sort(tg.begin(), tg.end());
            for (size_t i = 0; i < tg.size(); ) {
                size_t j = i + 1; while (j < tg.size() && tg[j] == tg[i]) ++j;
                u64 c = t_occ_cnt[get<0>(tg[i])];
                t_def += c; t_dir += u64(j - i) * c;
                i = j;
            }
        }
    }

    if (!reads.empty() && u_dir != t_dir) {
        throw runtime_error("direct projection mismatch: u_dir=" + to_string(u_dir) + " != t_dir=" + to_string(t_dir));
    }
    double solo_share = pooled_u_occs ? (solo_est_total / double(pooled_u_occs)) : 0.0;
    double u_rho = u_def ? (double(u_dir) / double(u_def)) : 0.0;
    double t_rho = t_def ? (double(t_dir) / double(t_def)) : 0.0;
    double work_ratio = t_def ? (double(u_def) / double(t_def)) : 0.0;
    cout << fixed << setprecision(4)
         << "K_DECOMP k=" << k << " seqs=" << seqs.size()
         << " pooled_u_occs=" << pooled_u_occs << " solo_u_occs_est=" << u64(solo_est_total + 0.5)
         << " solo_share=" << solo_share << " clmt_origins=" << clmt_origins
         << " occ_ratio=" << (clmt_origins ? double(pooled_u_occs) / double(clmt_origins) : 0.0)
         << " u_dir=" << u_dir << " u_def=" << u_def << " u_rho=" << u_rho
         << " t_dir=" << t_dir << " t_def=" << t_def << " t_rho=" << t_rho
         << " work_ratio=" << work_ratio << "\n";
    return 0;
}
